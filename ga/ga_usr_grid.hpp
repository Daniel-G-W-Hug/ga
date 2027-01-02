#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm>   // std::clamp
#include <array>       // std::array
#include <cmath>       // std::isfinite
#include <cstddef>     // std::size_t, std::ptrdiff_t
#include <functional>  // std::function (the boundary data)
#include <stdexcept>   // std::invalid_argument
#include <string>      // std::to_string (the refusal messages)
#include <type_traits> // std::conditional_t, std::remove_cvref_t
#include <utility>     // std::index_sequence (the components of a staggered field)
#include <vector>      // std::vector

#include "ga_usr_fd.hpp"    // central_scheme, scheme_at (grid_derivative)
#include "ga_usr_types.hpp" // vec2d, vec3d
#include "ga_value_t.hpp"   // value_t

// Force a function inline: the grid sweeps call their per-entry and per-axis work once
// per entry, and left out of line it passes its state through memory (measured: clang's
// staggered sweep 2.5x slower, MSVC's Maxwell steps 4 - 5x). So that work is written as
// function templates and function objects, never as lambdas, which MSVC cannot force
// inline. MSVC spells it __forceinline; an unknown attribute would be fatal under /WX.
#if defined(_MSC_VER) && !defined(__clang__)
#define HD_GA_GRID_FORCE_INLINE __forceinline
#else
#define HD_GA_GRID_FORCE_INLINE [[gnu::always_inline]] inline
#endif

/////////////////////////////////////////////////////////////////////////////////////////
// A regular grid of values in one, two or three dimensions: the storage a discretized
// field lives in. Algebra-independent like ga_usr_fd.hpp -- the value type is generic,
// so a scalar field and a multivector field are stored alike -- but its positions are
// the ega vectors, so one callable f(r) both samples a grid and is handed to the
// calculus operators of ga_ega{2,3}d_ops_calculus.hpp.
//
// THE GRID. Along axis a there are n[a] nodes, h[a] apart, the first at origin[a]; node
// i sits at origin[a] + i h[a].
//
// THE BOUNDARY CONDITIONS are set per END of an axis, by the boundary kinds the field is
// built with -- the constructor's last argument, one axis_boundary per axis (all periodic
// when it is left out). A single kind means both ends of its axis; different ends are
// written as a pair {lower, upper}:
//
//     grid_field<vec3d, 3> E({n, n, n}, {h, h, h}, {},
//                            {grid_boundary::conducting,    // x: walls at both ends
//                             grid_boundary::conducting,    // y: walls at both ends
//                             grid_boundary::periodic});    // z: a period
//
//     grid_field<scalar2d, 2> u({n, n}, {h, h}, {},
//                               {axis_boundary{grid_boundary::dirichlet,   // x = 0: held
//                                              grid_boundary::neumann},    // x = L: flux
//                                grid_boundary::dirichlet});               // y: held
//
// A field made from another (grid_like, grid_map, the operators' results) keeps its
// boundary kinds, and every operator and time step reads them from the field; a field
// pair (E and B) must share them. One kind does not carry over: a first derivative's
// result (grid_derivative with d = 1, nabla, nabla_contract, nabla_wdg) has a BOUNDED end
// where its operand had a neumann one. There u's normal derivative is prescribed, not
// that of its gradient, and an operator applied to the gradient would take it as zero.
// A second derivative (laplacian) keeps the kinds, so the part of its result with the
// grade of u can be the right-hand side of grid_poisson_solve on the same walls. What a
// condition PRESCRIBES is the kind; the DATA -- the value at a dirichlet end, the normal
// derivative at a neumann end -- are a grid_boundary_data, apart from the field (zero
// where none are given). The five kinds:
//
//     periodic    the field repeats with the period n[a] h[a]; node n[a] is node 0 again
//                 and is not stored, and ANY integer index is taken modulo n[a]. The
//                 derivatives are centered everywhere, their samples taken across the
//                 period.
//
//     bounded     an open end on either side: the nodes 0 .. n[a] - 1 span the length
//                 (n[a] - 1) h[a], and an index outside them is refused. Near an end the
//                 derivatives close one-sidedly, at the same order. That is a numerical
//                 end, not a physical condition: nothing is imposed there, and nothing
//                 absorbs a wave that reaches it. The Maxwell steps refuse it -- the
//                 closures make them unstable (ga_usr_maxwell.hpp, "BOUNDARIES").
//
//     conducting  a perfect electric conductor at either end, the walls through node 0
//                 and node n[a] - 1; the nodes and the length as for bounded. The field
//                 continues past a wall as its IMAGE, -R(f), R the reflection in the
//                 wall: a component keeps its sign if its blade spans the axis and
//                 changes it if not (e1, e31, e12 keep theirs across a wall normal to
//                 e1; 1, e2, e3, e23 change). So on the wall e_a ^ f = 0 -- no tangential
//                 E, no normal b, no scalar potential -- and the derivatives are centered
//                 everywhere, their samples beyond a wall taken from the image: the
//                 scheme is the periodic one on the domain doubled by its mirror image.
//                 The signs come from the table of the graded EGA2D / EGA3D types
//                 (detail::grid_blades: each component's blade), so only a field of
//                 such a type can lie on a conducting axis; a full multivector or a
//                 plain number has no entry there and is refused.
//
//     dirichlet   the VALUE is prescribed at the end: the end's wall node holds it
//                 (set_dirichlet_values writes it from the data). The derivatives close
//                 one-sidedly there exactly as at a bounded end, at every order.
//
//     neumann     the outward NORMAL DERIVATIVE d_n u = n . nabla u is prescribed (n =
//                 -e_a at the lower end), so at the wall node one derivative is known
//                 beside the values: the first derivative there is the datum itself, and
//                 every other row near the wall takes the datum in the place of one
//                 value. At order 2 that is the ghost-node row for the second derivative
//                 at the wall node; the other rows are the centered ones.
//
//                 A dirichlet and a neumann end act on every component alike, so any
//                 value type takes them; the staggered placement and the Maxwell steps
//                 do not. A conducting wall is, component by component, a homogeneous
//                 dirichlet wall (blade without e_a) or neumann wall (blade with e_a).
//                 Periodic and conducting come in pairs; bounded, dirichlet and neumann
//                 combine freely. A boundary-value problem with these conditions is
//                 solved by grid_poisson_solve (ga_usr_poisson.hpp).
//
// THE STORAGE. One value per node in one std::vector, axis 0 fastest: the node (i, j, k)
// is entry i + n[0] (j + n[1] k). A field is an array of its values (one multivector per
// node), not one array per component.
//
// THE POSITION of an index is origin + index h, NOT wrapped: on a periodic axis the
// index -1 is the node n[a] - 1 and its value, but its position lies one spacing before
// the origin, where a stencil centered on node 0 needs it.
//
// THE PLACEMENT. A grid_field<T, D> holds every value AT its node. A staggered field,
// grid_field<T, D, grid_placement::staggered> = staggered_field<T, D> (D = 2, 3, T a
// graded EGA2D / EGA3D type), stores one value per node too, but places each of its
// components at the CENTER OF THE CELL ITS BLADE SPANS, half a spacing past the node
// along every axis of the blade:
//
//     scalar   at the node              e_i      on the edge along axis i
//     e_ij     on the face of i and j   e123     in the cell
//
// That is Yee's lattice: an electric field E on the edges, the magnetic bivector
// B = dual(b) on the faces. On a bounded axis the half position past the last node lies
// outside the grid, so a component staggered along that axis has n[a] - 1 values: its
// last entry is not part of the field, never read, and written as zero.
//
// provides:
//
// - grid_boundary                   : periodic, bounded, conducting, dirichlet, neumann
// - axis_boundary                   : the kinds at the two ends of an axis {lo, hi}
// - grid_side                       : lo or hi, an end of an axis
// - grid_boundary_data<T, D>        : per end the prescribed value or normal derivative
// - set_dirichlet_values(u, data)   : the dirichlet ends' wall nodes set from the data
// - grid_placement                  : nodes, or staggered (each blade at its cell)
// - grid_field<T, D[, P]>           : the grid of values of type T, D = 1, 2, 3
// - staggered_field<T, D>           : grid_field<T, D, grid_placement::staggered>
// - grid_field::operator()(i, ...)  : the value at a node (wrapped / checked)
// - grid_field::point(index)        : its position, value_t / vec2d / vec3d
// - grid_field::point(index, half)  : the position half a spacing on along `half`'s axes
// - grid_field::holds(index, half)  : whether that position lies on the grid
// - grid_field::linear(index)       : the storage entry of a node
// - grid_field::index_of(entry)     : the node of a storage entry
// - grid_field::sample(f)           : every value set from f at its own position
// - grid_like<U>(g)                 : a grid of U values with g's geometry, all zero
// - grid_map(g, fn)                 : the grid of fn(value), node by node
// - grid_derivative(g, axis, d, p)  : the d-th derivative along an axis, order p
// - grid_derivative(g, axis, d, p, data) : the same with a neumann end's data
// - to_nodes(s, p)                  : a staggered field interpolated to the nodes
// - to_staggered(g, p)              : a field at the nodes interpolated to its cells
// - grid_integral(g, lo, hi, p)     : the integral over the box lo .. hi, order p
// - grid_integral(s, lo, hi)        : a staggered scalar over the nodes' cells (midpoint)
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga {

enum class grid_boundary { periodic, bounded, conducting, dirichlet, neumann };

// the two ends of an axis: the lower (index 0) and the upper (index n - 1)
enum class grid_side { lo, hi };

// The boundary kinds at the two ends of one axis. A single kind means both ends, so
// {grid_boundary::conducting, grid_boundary::periodic} gives a 2D grid walls in x and a
// period in y; different ends are written out, axis_boundary{grid_boundary::dirichlet,
// grid_boundary::neumann}. A period has no ends and an image needs two walls of one
// kind, so periodic and conducting come only in pairs (the constructor refuses one of
// them at one end). Comparing with a single kind asks for both ends.
struct axis_boundary {
    grid_boundary lo{grid_boundary::periodic};
    grid_boundary hi{grid_boundary::periodic};

    constexpr axis_boundary() = default;
    constexpr axis_boundary(grid_boundary both) : lo{both}, hi{both} {}
    constexpr axis_boundary(grid_boundary lower, grid_boundary upper) :
        lo{lower}, hi{upper}
    {
    }

    constexpr grid_boundary at(grid_side s) const
    {
        return (s == grid_side::lo) ? lo : hi;
    }
    // whether either end has the kind
    constexpr bool has(grid_boundary k) const { return lo == k || hi == k; }

    friend constexpr bool operator==(axis_boundary const&,
                                     axis_boundary const&) = default;
};

enum class grid_placement {
    nodes,    // every value at its node
    staggered // each component at the center of the cell its blade spans
};

namespace detail {

// The components of the types a STAGGERED field holds, each with the axes its blade
// spans (bit a = axis a), which fix where the component sits. A type without an entry
// here cannot be staggered: the graded EGA2D and EGA3D types only.
template <typename T> struct grid_blades;

template <typename T> struct grid_blades<Scalar2d<T>> {
    static constexpr std::array<unsigned, 1> axes{0u};
    HD_GA_GRID_FORCE_INLINE static constexpr T get(Scalar2d<T> const& v, std::size_t)
    {
        return T(v);
    }
    HD_GA_GRID_FORCE_INLINE static constexpr void set(Scalar2d<T>& v, std::size_t, T x)
    {
        v = Scalar2d<T>(x);
    }
};
template <typename T> struct grid_blades<Vec2d<T>> {
    static constexpr std::array<unsigned, 2> axes{1u, 2u}; // e1, e2
    HD_GA_GRID_FORCE_INLINE static constexpr T get(Vec2d<T> const& v, std::size_t c)
    {
        return (c == 0) ? v.x : v.y;
    }
    HD_GA_GRID_FORCE_INLINE static constexpr void set(Vec2d<T>& v, std::size_t c, T x)
    {
        ((c == 0) ? v.x : v.y) = x;
    }
};
template <typename T> struct grid_blades<PScalar2d<T>> {
    static constexpr std::array<unsigned, 1> axes{3u}; // e12
    HD_GA_GRID_FORCE_INLINE static constexpr T get(PScalar2d<T> const& v, std::size_t)
    {
        return T(v);
    }
    HD_GA_GRID_FORCE_INLINE static constexpr void set(PScalar2d<T>& v, std::size_t, T x)
    {
        v = PScalar2d<T>(x);
    }
};
template <typename T> struct grid_blades<Scalar3d<T>> {
    static constexpr std::array<unsigned, 1> axes{0u};
    HD_GA_GRID_FORCE_INLINE static constexpr T get(Scalar3d<T> const& v, std::size_t)
    {
        return T(v);
    }
    HD_GA_GRID_FORCE_INLINE static constexpr void set(Scalar3d<T>& v, std::size_t, T x)
    {
        v = Scalar3d<T>(x);
    }
};
template <typename T> struct grid_blades<Vec3d<T>> {
    static constexpr std::array<unsigned, 3> axes{1u, 2u, 4u}; // e1, e2, e3
    HD_GA_GRID_FORCE_INLINE static constexpr T get(Vec3d<T> const& v, std::size_t c)
    {
        return (c == 0) ? v.x : ((c == 1) ? v.y : v.z);
    }
    HD_GA_GRID_FORCE_INLINE static constexpr void set(Vec3d<T>& v, std::size_t c, T x)
    {
        ((c == 0) ? v.x : ((c == 1) ? v.y : v.z)) = x;
    }
};
template <typename T> struct grid_blades<BiVec3d<T>> {
    static constexpr std::array<unsigned, 3> axes{6u, 5u, 3u}; // e23, e31, e12
    HD_GA_GRID_FORCE_INLINE static constexpr T get(BiVec3d<T> const& v, std::size_t c)
    {
        return (c == 0) ? v.x : ((c == 1) ? v.y : v.z);
    }
    HD_GA_GRID_FORCE_INLINE static constexpr void set(BiVec3d<T>& v, std::size_t c, T x)
    {
        ((c == 0) ? v.x : ((c == 1) ? v.y : v.z)) = x;
    }
};
template <typename T> struct grid_blades<PScalar3d<T>> {
    static constexpr std::array<unsigned, 1> axes{7u}; // e123
    HD_GA_GRID_FORCE_INLINE static constexpr T get(PScalar3d<T> const& v, std::size_t)
    {
        return T(v);
    }
    HD_GA_GRID_FORCE_INLINE static constexpr void set(PScalar3d<T>& v, std::size_t, T x)
    {
        v = PScalar3d<T>(x);
    }
};

} // namespace detail

template <typename T, std::size_t D, grid_placement P = grid_placement::nodes>
    requires(D >= 1 && D <= 3 && (P == grid_placement::nodes || D >= 2))
class grid_field {

  public:

    using value_type = T;
    static constexpr grid_placement placement = P;
    using index = std::array<std::ptrdiff_t, D>;
    // the position of a node: value_t on a line, an ega vector in the plane and in space
    using point_type =
        std::conditional_t<D == 1, value_t, std::conditional_t<D == 2, vec2d, vec3d>>;

    // n nodes per axis, h apart, the first at origin; every axis periodic unless given
    grid_field(std::array<std::size_t, D> const& n, std::array<value_t, D> const& h,
               std::array<value_t, D> const& origin = {},
               std::array<axis_boundary, D> const& boundary = all_periodic()) :
        n_{n}, h_{h}, origin_{origin}, boundary_{boundary}
    {
        std::size_t total = 1;
        for (std::size_t a = 0; a < D; ++a) {
            check_ends(a);
            if (n_[a] == 0) {
                throw std::invalid_argument("grid_field: axis " + std::to_string(a) +
                                            " has no nodes");
            }
            if (!(h_[a] > 0.0) || !std::isfinite(h_[a])) {
                throw std::invalid_argument("grid_field: the spacing of axis " +
                                            std::to_string(a) +
                                            " must be positive and finite");
            }
            total *= n_[a];
        }
        values_.assign(total, T{});
    }

    // the same from an array of single kinds, each for both ends of its axis (a braced
    // list goes to the constructor above, which takes single kinds and pairs alike; this
    // one is for an array already built, which does not convert element by element)
    template <typename K>
        requires std::is_same_v<K, grid_boundary>
    grid_field(std::array<std::size_t, D> const& n, std::array<value_t, D> const& h,
               std::array<value_t, D> const& origin, std::array<K, D> const& boundary) :
        grid_field(n, h, origin, both_ends(boundary))
    {
    }

    std::size_t size() const { return values_.size(); }
    std::size_t extent(std::size_t a) const { return n_[a]; }
    value_t spacing(std::size_t a) const { return h_[a]; }
    value_t origin(std::size_t a) const { return origin_[a]; }
    // the kinds at the two ends of axis a (comparing with one kind asks for both ends)
    axis_boundary boundary(std::size_t a) const { return boundary_[a]; }
    // the period of a periodic axis, the distance from the first to the last node of a
    // bounded one
    value_t length(std::size_t a) const
    {
        return boundary_[a] == grid_boundary::periodic ? value_t(n_[a]) * h_[a]
                                                       : value_t(n_[a] - 1) * h_[a];
    }

    std::vector<T>& values() { return values_; }
    std::vector<T> const& values() const { return values_; }

    // the storage entry of a node: a periodic axis wraps the index, a bounded axis
    // refuses one outside 0 .. n - 1
    std::size_t linear(index const& idx) const
    {
        std::size_t lin = 0, stride = 1;
        for (std::size_t a = 0; a < D; ++a) {
            lin += wrap(a, idx[a]) * stride;
            stride *= n_[a];
        }
        return lin;
    }

    // the node of a storage entry, each index in 0 .. n - 1
    index index_of(std::size_t lin) const
    {
        if (lin >= values_.size()) {
            throw std::invalid_argument("grid_field::index_of: entry " +
                                        std::to_string(lin) + " is past the grid's " +
                                        std::to_string(values_.size()));
        }
        index idx{};
        for (std::size_t a = 0; a < D; ++a) {
            idx[a] = std::ptrdiff_t(lin % n_[a]);
            lin /= n_[a];
        }
        return idx;
    }

    T& operator()(index const& idx) { return values_[linear(idx)]; }
    T const& operator()(index const& idx) const { return values_[linear(idx)]; }

    template <typename... I>
        requires(sizeof...(I) == D)
    T& operator()(I... i)
    {
        return values_[linear(index{std::ptrdiff_t(i)...})];
    }
    template <typename... I>
        requires(sizeof...(I) == D)
    T const& operator()(I... i) const
    {
        return values_[linear(index{std::ptrdiff_t(i)...})];
    }

    // origin + index h, not wrapped (see the header comment)
    point_type point(index const& idx) const
    {
        auto x = [&](std::size_t a) { return origin_[a] + value_t(idx[a]) * h_[a]; };
        if constexpr (D == 1) {
            return x(0);
        }
        else if constexpr (D == 2) {
            return vec2d{x(0), x(1)};
        }
        else {
            return vec3d{x(0), x(1), x(2)};
        }
    }

    // the position half a spacing past the node idx along the axes in `half` (bit a =
    // axis a): where a staggered component of a blade spanning those axes sits
    point_type point(index const& idx, unsigned half) const
    {
        auto x = [&](std::size_t a) {
            value_t const shift = ((half >> a) & 1u) ? value_t(0.5) : value_t(0.0);
            return origin_[a] + (value_t(idx[a]) + shift) * h_[a];
        };
        if constexpr (D == 1) {
            return x(0);
        }
        else if constexpr (D == 2) {
            return vec2d{x(0), x(1)};
        }
        else {
            return vec3d{x(0), x(1), x(2)};
        }
    }

    // whether point(idx, half) lies on the grid: past the last node of a bounded axis
    // it does not (a periodic axis wraps, so there it always does)
    bool holds(index const& idx, unsigned half) const
    {
        for (std::size_t a = 0; a < D; ++a) {
            if (((half >> a) & 1u) && boundary_[a] != grid_boundary::periodic &&
                wrap(a, idx[a]) + 1 >= n_[a]) {
                return false;
            }
        }
        return true;
    }

    // every value set from f at its own position: at the node, or for a staggered field
    // each component from f at its blade's cell (zero where that lies off the grid)
    template <typename F> void sample(F&& f)
    {
        if constexpr (P == grid_placement::nodes) {
            for (std::size_t lin = 0; lin < values_.size(); ++lin)
                values_[lin] = f(point(index_of(lin)));
        }
        else {
            using B = detail::grid_blades<T>;
            for (std::size_t lin = 0; lin < values_.size(); ++lin) {
                index const idx = index_of(lin);
                T v{};
                for (std::size_t c = 0; c < B::axes.size(); ++c) {
                    if (holds(idx, B::axes[c]))
                        B::set(v, c, B::get(T(f(point(idx, B::axes[c]))), c));
                }
                values_[lin] = v;
            }
        }
    }

  private:

    static std::array<axis_boundary, D>
    both_ends(std::array<grid_boundary, D> const& kinds)
    {
        std::array<axis_boundary, D> b{};
        for (std::size_t a = 0; a < D; ++a)
            b[a] = kinds[a];
        return b;
    }

    static std::array<axis_boundary, D> all_periodic()
    {
        std::array<axis_boundary, D> b{};
        b.fill(grid_boundary::periodic);
        return b;
    }

    // periodic and conducting come in pairs; a staggered field takes neither a dirichlet
    // nor a neumann end (its components off the nodes have no wall node to hold a value)
    void check_ends(std::size_t a) const
    {
        axis_boundary const b = boundary_[a];
        for (grid_boundary const k :
             {grid_boundary::periodic, grid_boundary::conducting}) {
            if ((b.lo == k) != (b.hi == k)) {
                throw std::invalid_argument(
                    "grid_field: axis " + std::to_string(a) + " is " +
                    (k == grid_boundary::periodic ? "periodic" : "conducting") +
                    " at one end only -- a period, and the walls of an image, take "
                    "both ends");
            }
        }
        if constexpr (P == grid_placement::staggered) {
            if (b.has(grid_boundary::dirichlet) || b.has(grid_boundary::neumann)) {
                throw std::invalid_argument(
                    "grid_field: a staggered field takes periodic, bounded and "
                    "conducting axes; axis " +
                    std::to_string(a) + " has a dirichlet or neumann end");
            }
        }
    }

    std::size_t wrap(std::size_t a, std::ptrdiff_t i) const
    {
        std::ptrdiff_t const n = std::ptrdiff_t(n_[a]);
        if (boundary_[a] == grid_boundary::periodic)
            return std::size_t(((i % n) + n) % n);
        if (i < 0 || i >= n) {
            throw std::invalid_argument("grid_field: index " + std::to_string(i) +
                                        " is outside the bounded axis " +
                                        std::to_string(a) + " (0 .. " +
                                        std::to_string(n - 1) + ")");
        }
        return std::size_t(i);
    }

    std::array<std::size_t, D> n_;
    std::array<value_t, D> h_;
    std::array<value_t, D> origin_;
    std::array<axis_boundary, D> boundary_;
    std::vector<T> values_;
};

template <typename T, std::size_t D>
using staggered_field = grid_field<T, D, grid_placement::staggered>;

namespace detail {

// a grid of U values with the geometry of g and the placement Q, every value U{}
template <typename U, grid_placement Q, typename T, std::size_t D, grid_placement P>
inline grid_field<U, D, Q> grid_like_as(grid_field<T, D, P> const& g)
{
    std::array<std::size_t, D> n{};
    std::array<value_t, D> h{}, origin{};
    std::array<axis_boundary, D> boundary{};
    for (std::size_t a = 0; a < D; ++a) {
        n[a] = g.extent(a);
        h[a] = g.spacing(a);
        origin[a] = g.origin(a);
        boundary[a] = g.boundary(a);
    }
    return grid_field<U, D, Q>(n, h, origin, boundary);
}

// the same grid for a first derivative of g: a neumann end becomes a bounded one (what is
// prescribed there is the normal derivative of g, not of g's derivative)
template <typename U, typename T, std::size_t D>
inline grid_field<U, D> grid_like_derivative(grid_field<T, D> const& g)
{
    std::array<std::size_t, D> n{};
    std::array<value_t, D> h{}, origin{};
    std::array<axis_boundary, D> boundary{};
    auto open = [](grid_boundary b) {
        return (b == grid_boundary::neumann) ? grid_boundary::bounded : b;
    };
    for (std::size_t a = 0; a < D; ++a) {
        n[a] = g.extent(a);
        h[a] = g.spacing(a);
        origin[a] = g.origin(a);
        boundary[a] = axis_boundary{open(g.boundary(a).lo), open(g.boundary(a).hi)};
    }
    return grid_field<U, D>(n, h, origin, boundary);
}

} // namespace detail

// a grid of U values with the geometry of g (extents, spacings, origin, boundary
// kinds) and its placement, every value U{}
template <typename U, typename T, std::size_t D, grid_placement P>
inline grid_field<U, D, P> grid_like(grid_field<T, D, P> const& g)
{
    return detail::grid_like_as<U, P>(g);
}

// the grid of fn(value) at every node, with the geometry of g. On a staggered field fn
// must keep the type: a component's position is its blade's, so a map that changed the
// grade would leave every component at a position that is not its own.
template <typename T, std::size_t D, grid_placement P, typename F>
inline auto grid_map(grid_field<T, D, P> const& g, F&& fn)
{
    using U = std::remove_cvref_t<decltype(fn(g.values()[0]))>;
    static_assert(P == grid_placement::nodes || std::is_same_v<U, T>,
                  "grid_map: a map of a staggered field must keep its type");
    grid_field<U, D, P> out = grid_like<U>(g);
    for (std::size_t lin = 0; lin < g.size(); ++lin)
        out.values()[lin] = fn(g.values()[lin]);
    return out;
}

// The DATA of the boundary conditions: per axis and end a function of the position on
// the wall, the same callable form sample() takes. Its meaning is the end's kind: the
// prescribed value at a dirichlet end, the prescribed OUTWARD normal derivative
// d_n u = n . nabla u at a neumann end (n = -e_a at the lower end, +e_a at the upper).
// An end without a function is homogeneous: value or normal derivative zero. The data
// are held apart from the field, since grid_like and the operators' results take over a
// field's kinds, while the data belong to one quantity only.
//
//     grid_boundary_data<scalar2d, 2> bc;
//     bc.set(0, grid_side::lo, [](vec2d const& r) { return scalar2d(std::sin(r.y)); });
//
// A dirichlet end's values live in the field itself, at its wall nodes, where
// set_dirichlet_values() writes them from the data (and grid_poisson_solve() does); the
// operators read a neumann end's data (grid_derivative(g, axis, d, p, data)).
template <typename T, std::size_t D> class grid_boundary_data {

  public:

    using point_type = typename grid_field<T, D>::point_type;
    using wall_function = std::function<T(point_type const&)>;

    grid_boundary_data& set(std::size_t axis, grid_side side, wall_function f)
    {
        if (axis >= D) {
            throw std::invalid_argument("grid_boundary_data: axis " +
                                        std::to_string(axis) + " of a grid with " +
                                        std::to_string(D) + " axes");
        }
        fn_[axis][slot(side)] = std::move(f);
        return *this;
    }

    bool has(std::size_t axis, grid_side side) const
    {
        return axis < D && bool(fn_[axis][slot(side)]);
    }

    // the datum at the wall position r; zero at a homogeneous end
    T operator()(std::size_t axis, grid_side side, point_type const& r) const
    {
        wall_function const& f = fn_[axis][slot(side)];
        return f ? f(r) : T{};
    }

  private:

    static std::size_t slot(grid_side s) { return (s == grid_side::lo) ? 0 : 1; }

    std::array<std::array<wall_function, 2>, D> fn_{};
};

namespace detail {

// f(entry) for the nodes of one end of an axis, in the order of their storage (the lowest
// other axis fastest)
template <typename T, std::size_t D, typename F>
inline void for_wall_nodes(grid_field<T, D> const& g, std::size_t axis, grid_side side,
                           F&& f)
{
    std::size_t stride = 1;
    for (std::size_t a = 0; a < axis; ++a)
        stride *= g.extent(a);
    std::size_t const n = g.extent(axis);
    std::size_t const wall = (side == grid_side::lo) ? 0 : (n - 1) * stride;
    for (std::size_t base = 0; base < g.size(); base += n * stride) {
        for (std::size_t s = 0; s < stride; ++s)
            f(base + s + wall);
    }
}

} // namespace detail

// Writes the prescribed values into the wall nodes of every dirichlet end of u, from the
// data (zero at an end without a function). A node on two dirichlet walls -- a corner --
// takes the value of the lower axis's wall, and on one axis the lower end's. The other
// nodes are left as they are.
template <typename T, std::size_t D>
inline void set_dirichlet_values(grid_field<T, D>& u,
                                 grid_boundary_data<T, D> const& data)
{
    std::vector<unsigned char> done(u.size(), 0);
    for (std::size_t a = 0; a < D; ++a) {
        for (grid_side const side : {grid_side::lo, grid_side::hi}) {
            if (u.boundary(a).at(side) != grid_boundary::dirichlet) continue;
            detail::for_wall_nodes(u, a, side, [&](std::size_t lin) {
                if (done[lin]) return; // a corner: the lower axis's wall has set it
                u.values()[lin] = data(a, side, u.point(u.index_of(lin)));
                done[lin] = 1;
            });
        }
    }
}

namespace detail {

// One axis's difference rows, in the form the loops over a grid read them: the entry at
// position t along the axis takes the weights w[q] of the samples at storage offsets
// off[q] from it, q = start[t] .. start[t + 1] - 1. The offsets carry the axis's stride
// and are wrapped once across a periodic axis (folded through the walls of a conducting
// one), so a sample is one addition away; an empty row is a result past the end of a
// bounded or conducting axis, which is zero.
struct axis_rows {
    std::vector<std::size_t> start{0};
    std::vector<double> w;
    std::vector<std::ptrdiff_t> off;
    // the rows' common form, the middle row's: um weights uw at the offsets uoff. Every
    // row of a periodic axis and the inside of a bounded one has its weights (level 1),
    // and those away from a wrap or an end its offsets too (level 2); the sweeps apply
    // such a row with a fixed count, its weights and offsets in registers
    std::size_t um{0};
    std::vector<double> uw;
    std::vector<std::ptrdiff_t> uoff;
    std::vector<unsigned char> uniform;

    void add(double weight, std::ptrdiff_t offset)
    {
        w.push_back(weight);
        off.push_back(offset);
    }
    void end_row() { start.push_back(w.size()); }
    // after the last row
    void find_common_form()
    {
        std::size_t const n = start.size() - 1;
        uniform.assign(n, 0);
        if (n == 0) return;
        std::size_t const mid = n / 2;
        um = start[mid + 1] - start[mid];
        uw.assign(w.begin() + std::ptrdiff_t(start[mid]),
                  w.begin() + std::ptrdiff_t(start[mid + 1]));
        uoff.assign(off.begin() + std::ptrdiff_t(start[mid]),
                    off.begin() + std::ptrdiff_t(start[mid + 1]));
        for (std::size_t t = 0; t < n; ++t) {
            bool same_w = (start[t + 1] - start[t] == um);
            for (std::size_t q = 0; q < um && same_w; ++q)
                same_w = (w[start[t] + q] == uw[q]);
            bool same_o = same_w;
            for (std::size_t q = 0; q < um && same_o; ++q)
                same_o = (off[start[t] + q] == uoff[q]);
            uniform[t] = same_o ? 2 : (same_w ? 1 : 0);
        }
    }
};

// A CONDUCTING axis (walls through its first and last node, n >= 2) continues a field
// past a wall by the field's image: on the domain doubled by its mirror image, of period
// 2 (n - 1), the entries n .. 2 n - 3 are the mirror of n - 2 .. 1. mirror_node gives the
// entry that holds node j's value and whether j lies in an image (there a sample counts
// with its component's sign); mirror_half the same for the half position j + 1/2.
struct mirror_entry {
    std::ptrdiff_t index;
    bool flipped;
};

inline mirror_entry mirror_node(std::ptrdiff_t j, std::ptrdiff_t n)
{
    std::ptrdiff_t const period = 2 * (n - 1);
    std::ptrdiff_t const jj = ((j % period) + period) % period;
    if (jj <= n - 1) return {jj, false};
    return {period - jj, true};
}

inline mirror_entry mirror_half(std::ptrdiff_t j, std::ptrdiff_t n)
{
    std::ptrdiff_t const period = 2 * (n - 1);
    std::ptrdiff_t const jj = ((j % period) + period) % period;
    if (jj < n - 1) return {jj, false};
    return {period - jj - 1, true};
}

// a row's samples (entry, weight) on a conducting axis, already folded through the
// walls, appended to r: samples that land on one entry are combined and exact zeros left
// out -- so the first derivative on a wall of a component that keeps its sign there is
// zero, to the bit
inline void add_folded(axis_rows& r,
                       std::vector<std::pair<std::ptrdiff_t, double>> const& samples,
                       std::ptrdiff_t t, std::ptrdiff_t stride)
{
    std::vector<std::pair<std::ptrdiff_t, double>> merged;
    for (auto const& [j, w] : samples) {
        bool found = false;
        for (auto& [mj, mw] : merged) {
            if (mj == j) {
                mw += w;
                found = true;
                break;
            }
        }
        if (!found) merged.push_back({j, w});
    }
    for (auto const& [j, w] : merged) {
        if (w != 0.0) r.add(w, (j - t) * stride);
    }
}

// The row of the deriv-th derivative at node i near a NEUMANN end (i counted inward from
// the wall node 0, i < order / 2), where the outward normal derivative q is prescribed:
// d_a u = -q at the lower end (the outward normal is -e_a), +q at the upper one. The
// datum is a known derivative beside the known values, and it takes the place of one of
// them: a row that a bounded end closes on order + deriv values needs order + deriv - 1
// and the datum, for the same order and a smaller error (a Hermite row). The first
// derivative at the wall node IS the condition: no values, the datum alone.
//
// At order 2 one row is left, the second derivative at the wall node, and it takes one
// value fewer still -- the wall node and its inner neighbour:
//
//     d_a^2 u  =  2 (u_1 - u_0) / h^2  +  2 q / h        (at either end)
//
// the ghost-node row, the image u_-1 = u_1 - 2 h d_a u put into the centered scheme. It
// is of order 1 at that one node; a solve built on it keeps order 2, and it is the row
// grid_poisson_solve() applies there (ga_usr_poisson.hpp).
//
// w[k] weighs the sample k spacings inward from the wall; wq weighs q.
struct neumann_row {
    std::vector<double> w;
    double wq{0.0};
};

inline neumann_row neumann_near_row(std::size_t i, int deriv, int order, double h,
                                    grid_side side)
{
    double const out = (side == grid_side::lo) ? -1.0 : 1.0; // d_a u = out * q
    if (deriv == 1 && i == 0) return {{}, out};
    auto x = [&](std::size_t k) { return (k == 0) ? 0.0 : double(k) * (-out * h); };
    std::vector<double> nodes(std::size_t((order == 2) ? 2 : order + deriv - 1));
    for (std::size_t k = 0; k < nodes.size(); ++k)
        nodes[k] = x(k);
    if (deriv == 2) { // the datum as supplied data of the other derivative order
        fd_scheme const sc = make_scheme(x(i), 2, nodes, {x(i)}, {0.0});
        return {sc.weights, sc.aux_weights[0] * out};
    }
    // the datum is of the sought order: the relation between d_a u at node i and at the
    // wall, solved for the first
    fd_scheme const sc = make_scheme(x(i), 1, nodes, {x(i), 0.0});
    neumann_row r{sc.weights, -sc.lhs_weights[1] / sc.lhs_weights[0] * out};
    for (double& w : r.w)
        w /= sc.lhs_weights[0];
    return r;
}

// The rows of the deriv-th derivative (1 or 2), of the given even order, at the nodes of
// an axis of n nodes h apart: the centered scheme central_scheme(deriv, order) across a
// periodic axis and away from the ends of any other; on a conducting axis the centered
// scheme everywhere, its samples past a wall taken from the image with the sign `parity`
// (+1 for a component whose blade spans the axis, -1 for one whose blade does not). Near
// a bounded or a dirichlet end, scheme_at()'s one-sided closures of the same order
// (order + deriv nodes); near a neumann end the rows of neumann_near_row(), which take
// the prescribed derivative in the place of one value (its term is not in these rows).
// The weights carry 1/h^deriv; the exact zeros of a centered scheme (the middle weight of
// a first derivative) are left out.
inline axis_rows node_axis_rows(std::size_t n, axis_boundary b, int deriv, int order,
                                double h, std::size_t stride, int parity = 1)
{
    std::ptrdiff_t const nn = std::ptrdiff_t(n);
    std::ptrdiff_t const m = order / 2;
    std::ptrdiff_t const st = std::ptrdiff_t(stride);
    bool const periodic = (b.lo == grid_boundary::periodic);
    fd_scheme const sc = central_scheme(deriv, order);
    double const scale = (deriv == 1) ? 1.0 / h : 1.0 / (h * h);
    std::vector<double> x; // the coordinates of an axis with ends, for its closures
    if (!periodic && b.lo != grid_boundary::conducting) {
        x.resize(n);
        for (std::size_t i = 0; i < n; ++i)
            x[i] = double(i) * h;
    }
    axis_rows r;
    if (b.lo == grid_boundary::conducting) {
        std::vector<std::pair<std::ptrdiff_t, double>> samples;
        for (std::ptrdiff_t i = 0; i < nn; ++i) {
            samples.clear();
            for (std::size_t k = 0; k < sc.nodes.size(); ++k) {
                if (sc.weights[k] == 0.0) continue;
                mirror_entry const mj = mirror_node(i + std::ptrdiff_t(sc.nodes[k]), nn);
                double const w = scale * sc.weights[k];
                samples.push_back({mj.index, (mj.flipped && parity < 0) ? -w : w});
            }
            add_folded(r, samples, i, st);
            r.end_row();
        }
        r.find_common_form();
        return r;
    }
    for (std::ptrdiff_t i = 0; i < nn; ++i) {
        if (periodic || (i >= m && i + m < nn)) {
            for (std::size_t k = 0; k < sc.nodes.size(); ++k) {
                if (sc.weights[k] == 0.0) continue;
                std::ptrdiff_t j = i + std::ptrdiff_t(sc.nodes[k]);
                if (periodic) j = ((j % nn) + nn) % nn;
                r.add(scale * sc.weights[k], (j - i) * st);
            }
        }
        else if (b.at((i < m) ? grid_side::lo : grid_side::hi) ==
                 grid_boundary::neumann) {
            grid_side const side = (i < m) ? grid_side::lo : grid_side::hi;
            std::ptrdiff_t const wall = (i < m) ? 0 : nn - 1;
            std::ptrdiff_t const inward = (i < m) ? 1 : -1;
            neumann_row const nr =
                neumann_near_row(std::size_t((i - wall) * inward), deriv, order, h, side);
            for (std::size_t k = 0; k < nr.w.size(); ++k) {
                if (nr.w[k] != 0.0)
                    r.add(nr.w[k], (wall + std::ptrdiff_t(k) * inward - i) * st);
            }
        }
        else {
            fd_scheme const s =
                scheme_at(x, std::size_t(i), deriv, fd_kind::explicit_fd, order);
            for (std::size_t k = 0; k < s.nodes.size(); ++k) {
                if (s.weights[k] == 0.0) continue;
                r.add(s.weights[k], (std::ptrdiff_t(s.node0 + k) - i) * st);
            }
        }
        r.end_row();
    }
    r.find_common_form();
    return r;
}

// what a derivative along an axis of n nodes needs, refused otherwise
inline void require_derivative_axis(std::size_t n, axis_boundary kind, std::size_t axis,
                                    int deriv, int order)
{
    if (deriv != 1 && deriv != 2) {
        throw std::invalid_argument("grid_derivative: deriv must be 1 or 2");
    }
    if (order < 2 || order % 2 != 0) {
        throw std::invalid_argument("grid_derivative: the order must be even and >= 2");
    }
    // the centered stencil's width across a period (a conducting axis's doubled one); a
    // one-sided closure's at an end
    std::size_t const needed =
        (kind == grid_boundary::periodic)
            ? std::size_t(order) + 1
            : ((kind == grid_boundary::conducting) ? std::size_t(order / 2 + 2)
                                                   : std::size_t(order + deriv));
    if (n < needed) {
        throw std::invalid_argument("grid_derivative: axis " + std::to_string(axis) +
                                    " has " + std::to_string(n) + " nodes, order " +
                                    std::to_string(order) + " needs " +
                                    std::to_string(needed));
    }
}

// The prescribed normal derivative of an axis's neumann ends, in the rows near them:
// add(at, wq, q) for every entry `at` whose row takes the datum q with the weight wq.
template <typename T, std::size_t D, typename Add>
inline void for_neumann_data(grid_field<T, D> const& g, std::size_t axis, int deriv,
                             int order, grid_boundary_data<T, D> const& data, Add&& add)
{
    std::size_t const n = g.extent(axis);
    axis_boundary const kind = g.boundary(axis);
    std::size_t stride = 1;
    for (std::size_t a = 0; a < axis; ++a)
        stride *= g.extent(a);
    std::size_t const lines = g.size() / n;
    for (grid_side const side : {grid_side::lo, grid_side::hi}) {
        if (kind.at(side) != grid_boundary::neumann || !data.has(axis, side)) continue;
        std::ptrdiff_t const inward =
            ((side == grid_side::lo) ? 1 : -1) * std::ptrdiff_t(stride);
        std::size_t const wall = (side == grid_side::lo) ? 0 : n - 1;
        std::vector<value_t> wq(std::size_t(order / 2));
        for (std::size_t i = 0; i < wq.size(); ++i)
            wq[i] = value_t(neumann_near_row(i, deriv, order, g.spacing(axis), side).wq);
        for (std::size_t line = 0; line < lines; ++line) {
            std::size_t const at =
                (line / stride) * stride * n + line % stride + wall * stride;
            T const q = data(axis, side, g.point(g.index_of(at)));
            for (std::size_t i = 0; i < wq.size(); ++i) {
                add(std::size_t(std::ptrdiff_t(at) + std::ptrdiff_t(i) * inward), wq[i],
                    q);
            }
        }
    }
}

} // namespace detail

// the deriv-th derivative (1 or 2) of the field along one axis, by explicit difference
// schemes of the given (even) order:
//
//     periodic axis   the centered scheme central_scheme(deriv, order) at every node,
//                     its neighbours taken across the period
//     bounded end     the same centered scheme inside, scheme_at()'s one-sided closures
//                     of the same order (order + deriv nodes) near the end
//     dirichlet end   as a bounded end: the wall nodes hold the prescribed values
//     neumann end     the prescribed normal derivative is known beside the values: the
//                     first derivative at the wall node is the datum, and the other rows
//                     near the end take it in the place of one value
//                     (detail::neumann_near_row)
//     conducting axis the centered scheme at every node, its samples past a wall taken
//                     from the field's image -- component by component, with the sign
//                     its blade gives it (so only a graded type, see grid_boundary)
//
// The data of a neumann end come from `data` (grid_boundary_data); without them, and in
// the overload without data, the end is homogeneous (d_n u = 0). A first derivative is
// returned with a bounded end in the place of a neumann one. The result has the
// scheme's order everywhere, with one exception: at order 2 the second derivative at a
// neumann wall node is of order 1 (a solve keeps order 2) -- the derivative's gates
// measure both (ga_stencil_test).
template <typename T, std::size_t D>
inline grid_field<T, D> grid_derivative(grid_field<T, D> const& g, std::size_t axis,
                                        int deriv, int order,
                                        grid_boundary_data<T, D> const& data)
{
    if (axis >= D) {
        throw std::invalid_argument("grid_derivative: axis " + std::to_string(axis) +
                                    " of a grid with " + std::to_string(D) + " axes");
    }
    std::size_t const n = g.extent(axis);
    axis_boundary const kind = g.boundary(axis);
    detail::require_derivative_axis(n, kind, axis, deriv, order);
    // along lines of the axis, entry (.., i, ..) = base + i stride
    std::size_t stride = 1;
    for (std::size_t a = 0; a < axis; ++a)
        stride *= g.extent(a);
    grid_field<T, D> out =
        (deriv == 1) ? detail::grid_like_derivative<T>(g) : grid_like<T>(g);
    std::size_t const lines = g.size() / n;
    T const* in = g.values().data();
    T* res = out.values().data();
    if (kind == grid_boundary::conducting) {
        if constexpr (requires { detail::grid_blades<T>::axes; }) {
            using B = detail::grid_blades<T>;
            // the image's sign per component: + if its blade spans the axis
            std::array<detail::axis_rows, 2> const rows{
                detail::node_axis_rows(n, kind, deriv, order, g.spacing(axis), stride,
                                       -1),
                detail::node_axis_rows(n, kind, deriv, order, g.spacing(axis), stride,
                                       1)};
            unsigned const bit = 1u << axis;
            for (std::size_t line = 0; line < lines; ++line) {
                std::size_t const base = (line / stride) * stride * n + line % stride;
                for (std::size_t i = 0; i < n; ++i) {
                    std::size_t const at = base + i * stride;
                    T acc{};
                    for (std::size_t c = 0; c < B::axes.size(); ++c) {
                        detail::axis_rows const& r = rows[(B::axes[c] & bit) ? 1 : 0];
                        double sum = 0.0;
                        for (std::size_t q = r.start[i]; q < r.start[i + 1]; ++q)
                            sum += r.w[q] *
                                   double(B::get(in[std::ptrdiff_t(at) + r.off[q]], c));
                        B::set(acc, c, value_t(sum));
                    }
                    res[at] = acc;
                }
            }
            return out;
        }
        else {
            throw std::invalid_argument(
                "grid_derivative: on a conducting axis a field continues as its image, "
                "whose sign each component takes from its blade -- a type the blade "
                "table does not hold (a full multivector, a plain number) is refused "
                "there");
        }
    }
    detail::axis_rows const rows =
        detail::node_axis_rows(n, kind, deriv, order, g.spacing(axis), stride);
    for (std::size_t line = 0; line < lines; ++line) {
        std::size_t const base = (line / stride) * stride * n + line % stride;
        for (std::size_t i = 0; i < n; ++i) {
            std::size_t const at = base + i * stride;
            T acc{};
            for (std::size_t q = rows.start[i]; q < rows.start[i + 1]; ++q)
                acc = acc + rows.w[q] * in[std::ptrdiff_t(at) + rows.off[q]];
            res[at] = acc;
        }
    }
    detail::for_neumann_data(
        g, axis, deriv, order, data,
        [&](std::size_t at, value_t wq, T const& q) { res[at] = res[at] + wq * q; });
    return out;
}

// the same with every neumann end homogeneous
template <typename T, std::size_t D>
inline grid_field<T, D> grid_derivative(grid_field<T, D> const& g, std::size_t axis,
                                        int deriv, int order = 2)
{
    return grid_derivative(g, axis, deriv, order, grid_boundary_data<T, D>{});
}

////////////////////////////////////////////////////////////////////////////////
// the staggered operations, along one axis at a time
////////////////////////////////////////////////////////////////////////////////
//
// Along an axis a staggered component sits either at the nodes or half a spacing past
// them, depending on whether its blade spans the axis. A derivative or an interpolation
// along the axis takes its samples where the component sits and delivers the result
// half a spacing away, at the other kind of position -- exactly where the blade with
// that axis added or removed sits. So the derivatives of Yee's scheme need no
// interpolation at all, and the interpolation to the nodes is needed only for output.
//
// The weights: inside, and across a periodic axis, staggered_scheme(deriv, order) on
// `order` samples, centered on the result; near an end of a bounded axis a one-sided
// window of the same order -- order + deriv samples, the result off its nodes -- from
// make_scheme. Every weight comes from stencil_t.

namespace detail {

// one result entry along an axis: the source entries first .. first + w.size() - 1 and
// their weights (empty where the result lies past the end of a bounded or conducting
// axis)
struct stagger_row {
    std::ptrdiff_t first{0};
    std::vector<double> w;
};

// the rows of the derivative (deriv 1) or the interpolation (deriv 0) along an axis of
// n entries and spacing h, for samples at the half positions (src_half) or at the nodes
inline std::vector<stagger_row> stagger_rows(std::size_t n, grid_boundary b,
                                             bool src_half, int deriv, int order,
                                             double h)
{
    std::ptrdiff_t const nn = std::ptrdiff_t(n);
    bool const periodic = (b == grid_boundary::periodic);
    // centered everywhere: across a period, or past a conducting wall into the image
    // (whose indices the caller folds back, see mirror_node / mirror_half)
    bool const centered_all = periodic || (b == grid_boundary::conducting);
    std::ptrdiff_t const width = centered_all ? order : order + deriv;
    // the last valid source and result: a half position past the end does not exist
    std::ptrdiff_t const s_hi = (periodic || !src_half) ? nn - 1 : nn - 2;
    std::ptrdiff_t const t_hi = (periodic || src_half) ? nn - 1 : nn - 2;
    if (b == grid_boundary::conducting) {
        if (2 * (nn - 1) < width) {
            throw std::invalid_argument("staggered grid: a conducting axis with " +
                                        std::to_string(n) + " nodes, order " +
                                        std::to_string(order) + " needs " +
                                        std::to_string(width / 2 + 1) +
                                        " (the doubled domain holds the samples)");
        }
    }
    else if (s_hi + 1 < width) {
        throw std::invalid_argument("staggered grid: an axis with " + std::to_string(n) +
                                    " nodes holds " + std::to_string(s_hi + 1) +
                                    " samples, order " + std::to_string(order) +
                                    " needs " + std::to_string(width));
    }
    double const scale = (deriv == 1) ? 1.0 / h : 1.0;
    fd_scheme const centered = staggered_scheme(deriv, order);
    std::ptrdiff_t const m = order / 2;

    std::vector<stagger_row> rows(n);
    for (std::ptrdiff_t t = 0; t <= t_hi; ++t) {
        stagger_row& r = rows[std::size_t(t)];
        // the centered window: samples at the result +- 1/2, +- 3/2, ...
        std::ptrdiff_t const c_first = src_half ? t - m : t - m + 1;
        if (centered_all || (c_first >= 0 && c_first + order - 1 <= s_hi)) {
            r.first = c_first;
            for (double const w : centered.weights)
                r.w.push_back(w * scale);
            continue;
        }
        // one-sided, near an end of a bounded axis: the result's offset from each
        // sample in spacings, the result itself off the nodes
        std::ptrdiff_t const first =
            std::clamp(c_first, std::ptrdiff_t(0), s_hi - width + 1);
        double const x_t = double(t) + (src_half ? 0.0 : 0.5);
        std::vector<double> nodes;
        for (std::ptrdiff_t k = 0; k < width; ++k)
            nodes.push_back(double(first + k) + (src_half ? 0.5 : 0.0) - x_t);
        fd_scheme const sc = make_scheme(0.0, deriv, std::move(nodes), {0.0});
        r.first = first;
        for (double const w : sc.weights)
            r.w.push_back(w * scale);
    }
    return rows;
}

// The derivative (deriv 1) or the interpolation (deriv 0) along `axis` of the components
// of f that `pick` selects by their blade's axes; each result lands half a spacing along
// the axis from its samples. `where(axes)` gives a component's present position from its
// blade's axes (the blade's own for a field, another while to_nodes / to_staggered move
// it axis by axis). The components not picked are copied (keep) or zero, and a result
// past the end of a bounded or conducting axis is zero: the samples there are never
// read. Only components whose blade spans the axis are picked (both callers move a
// component along the axes of its blade), so across a conducting wall each takes its
// image's value unchanged in sign: the mirror's entry alone.
template <grid_placement Q, typename T, std::size_t D, grid_placement P, typename Pick,
          typename Where>
inline grid_field<T, D, Q> stagger_axis(grid_field<T, D, P> const& f, std::size_t axis,
                                        int deriv, int order, Pick&& pick, Where&& where,
                                        bool keep)
{
    using B = grid_blades<T>;
    if (axis >= D) {
        throw std::invalid_argument("staggered grid: axis " + std::to_string(axis) +
                                    " of a grid with " + std::to_string(D) + " axes");
    }
    if (order < 2 || order % 2 != 0) {
        throw std::invalid_argument("staggered grid: the order must be even and >= 2");
    }
    std::array<std::vector<stagger_row>, 2> const rows{
        stagger_rows(f.extent(axis), f.boundary(axis).lo, false, deriv, order,
                     f.spacing(axis)),
        stagger_rows(f.extent(axis), f.boundary(axis).lo, true, deriv, order,
                     f.spacing(axis))};
    unsigned const bit = 1u << axis;
    std::size_t const n = f.extent(axis);
    std::ptrdiff_t const nn = std::ptrdiff_t(n);
    bool const periodic = (f.boundary(axis) == grid_boundary::periodic);
    bool const conducting = (f.boundary(axis) == grid_boundary::conducting);

    // The work runs along lines of the axis: entry (.., i, ..) of a line is base + i
    // stride. The rows' source indices are wrapped once here (they leave 0 .. n - 1 only
    // across a periodic axis), and whether a result lies on the grid along the OTHER
    // axes is a property of the line; along the axis an empty row marks a result past
    // a bounded end. The sum is the same, term for term, as an entry-by-entry one.
    // on a conducting axis a sample past a wall is the image's: the source entry its
    // mirror, with the sign of a component that spans the axis (unchanged)
    std::array<std::vector<std::vector<std::size_t>>, 2> src;
    for (std::size_t hh = 0; hh < 2; ++hh) {
        src[hh].resize(n);
        for (std::size_t t = 0; t < n; ++t) {
            for (std::size_t k = 0; k < rows[hh][t].w.size(); ++k) {
                std::ptrdiff_t j = rows[hh][t].first + std::ptrdiff_t(k);
                if (periodic) j = ((j % nn) + nn) % nn;
                if (conducting) {
                    // rows[1] holds the samples at the half positions
                    j = ((hh == 1) ? mirror_half(j, nn) : mirror_node(j, nn)).index;
                }
                src[hh][t].push_back(std::size_t(j));
            }
        }
    }
    std::size_t stride = 1;
    for (std::size_t a = 0; a < axis; ++a)
        stride *= f.extent(a);
    std::size_t const outer = f.size() / (stride * n);

    grid_field<T, D, Q> out = grid_like_as<T, Q>(f);
    auto const& in = f.values();
    auto& res = out.values();
    auto component = [&](auto cc) {
        constexpr std::size_t c = decltype(cc)::value;
        unsigned const at = where(B::axes[c]);
        if (!pick(B::axes[c])) {
            if (keep) {
                for (std::size_t lin = 0; lin < res.size(); ++lin)
                    B::set(res[lin], c, B::get(in[lin], c));
            }
            return;
        }
        unsigned const others = (at ^ bit) & ~bit; // the result's half axes but this one
        std::size_t const hh = (at & bit) ? 1 : 0;
        for (std::size_t o = 0; o < outer; ++o) {
            for (std::size_t i0 = 0; i0 < stride; ++i0) {
                std::size_t const base = o * stride * n + i0;
                if (!f.holds(f.index_of(base), others)) continue; // off the grid
                for (std::size_t t = 0; t < n; ++t) {
                    std::vector<double> const& w = rows[hh][t].w;
                    std::vector<std::size_t> const& sj = src[hh][t];
                    if (w.empty()) continue; // past the end
                    double acc = 0.0;
                    for (std::size_t k = 0; k < w.size(); ++k)
                        acc += w[k] * double(B::get(in[base + sj[k] * stride], c));
                    B::set(res[base + t * stride], c, value_t(acc));
                }
            }
        }
    };
    [&]<std::size_t... C>(std::index_sequence<C...>) {
        (component(std::integral_constant<std::size_t, C>{}), ...);
    }(std::make_index_sequence<B::axes.size()>{});
    return out;
}

// the rows of stagger_rows() in the form the sweeps read them (axis_rows): the offsets
// from each result to its samples, the stride included, wrapped once across a period, or
// on a conducting axis folded through the walls with the sign `parity` (+1 for
// components whose blade spans the axis, -1 for the others)
inline axis_rows stagger_axis_rows(std::size_t n, grid_boundary b, bool src_half,
                                   int deriv, int order, double h, std::size_t stride,
                                   int parity = 1)
{
    std::ptrdiff_t const nn = std::ptrdiff_t(n);
    bool const periodic = (b == grid_boundary::periodic);
    axis_rows r;
    auto const rows = stagger_rows(n, b, src_half, deriv, order, h);
    if (b == grid_boundary::conducting) {
        std::vector<std::pair<std::ptrdiff_t, double>> samples;
        for (std::size_t t = 0; t < n; ++t) {
            samples.clear();
            for (std::size_t k = 0; k < rows[t].w.size(); ++k) {
                std::ptrdiff_t const j = rows[t].first + std::ptrdiff_t(k);
                mirror_entry const mj =
                    src_half ? mirror_half(j, nn) : mirror_node(j, nn);
                double const w = rows[t].w[k];
                samples.push_back({mj.index, (mj.flipped && parity < 0) ? -w : w});
            }
            add_folded(r, samples, std::ptrdiff_t(t), std::ptrdiff_t(stride));
            r.end_row();
        }
        r.find_common_form();
        return r;
    }
    for (std::size_t t = 0; t < n; ++t) {
        for (std::size_t k = 0; k < rows[t].w.size(); ++k) {
            std::ptrdiff_t j = rows[t].first + std::ptrdiff_t(k);
            if (periodic) j = ((j % nn) + nn) % nn;
            r.add(rows[t].w[k], (j - std::ptrdiff_t(t)) * std::ptrdiff_t(stride));
        }
        r.end_row();
    }
    r.find_common_form();
    return r;
}

// THE PRODUCT WITH A BASIS VECTOR AS WHAT IT IS. The grid operators sum, over the axes
// i, products of the basis vector e_i with a derivative: e_i ^ d, or the lower grade of
// e_i * d. Each is a signed permutation of the components -- e1 ^ (x e1 + y e2 + z e3)
// = y e12 - z e31 -- but the generic product also multiplies by e_i's zeros, which IEEE
// arithmetic must carry out (0 * x is not 0 for an infinite x, and adding it is not free
// either). Op(axis, blade) is the library's own product; evaluated at compile time on
// each unit blade of T, it gives the table of the permutation (entries -1, 0, +1, any
// other value refused), and add_basis_product applies it to a value: one addition or
// subtraction per term, nothing for a zero. The values are those of the generic product,
// term for term (a result component of exactly zero may differ in its sign).
template <typename R, typename T, std::size_t A, typename Op>
consteval auto basis_product_table()
{
    using BT = grid_blades<T>;
    using BR = grid_blades<R>;
    std::array<std::array<int, BT::axes.size()>, BR::axes.size()> m{};
    for (std::size_t i = 0; i < BT::axes.size(); ++i) {
        T blade{};
        BT::set(blade, i, 1);
        R const r = Op{}(std::integral_constant<std::size_t, A>{}, blade);
        for (std::size_t o = 0; o < BR::axes.size(); ++o) {
            auto const v = BR::get(r, o);
            if (v != 0 && v != 1 && v != -1) {
                throw "basis_product_table: the product is not a signed permutation";
            }
            m[o][i] = int(v);
        }
    }
    return m;
}

template <typename R, typename T, std::size_t A, typename Op>
inline constexpr auto basis_table_v = basis_product_table<R, T, A, Op>();

template <std::size_t A, typename Op, std::size_t O, typename R, typename T,
          std::size_t... I>
HD_GA_GRID_FORCE_INLINE void add_basis_row(R& acc, T const& d, std::index_sequence<I...>)
{
    using BT = grid_blades<T>;
    using BR = grid_blades<R>;
    constexpr auto const& m = basis_table_v<R, T, A, Op>;
    ((m[O][I] == 1    ? BR::set(acc, O, BR::get(acc, O) + BT::get(d, I))
      : m[O][I] == -1 ? BR::set(acc, O, BR::get(acc, O) - BT::get(d, I))
                      : void()),
     ...);
}
template <std::size_t A, typename Op, typename R, typename T, std::size_t... O>
HD_GA_GRID_FORCE_INLINE void add_basis_rows(R& acc, T const& d, std::index_sequence<O...>)
{
    (add_basis_row<A, Op, O>(acc, d,
                             std::make_index_sequence<grid_blades<T>::axes.size()>{}),
     ...);
}
template <std::size_t A, typename Op, typename R, typename T>
HD_GA_GRID_FORCE_INLINE void add_basis_product(R& acc, T const& d)
{
    // the component indices are template constants: every zero entry folds away
    add_basis_rows<A, Op>(acc, d,
                          std::make_index_sequence<grid_blades<R>::axes.size()>{});
}

// Per sweep, the axes' common row forms: their length M if every axis has the same one
// and it is one the sweeps unroll (2, 4, 6, 8: the first derivatives of order 2 - 8; 3,
// 5, 7: the second ones of order 2 - 6), else 0; and each axis's common weights, copied
// where the compiler keeps them in registers.
template <std::size_t D>
inline std::size_t common_row_length(std::array<axis_rows, D> const& rows)
{
    std::size_t const m = rows[0].um;
    for (std::size_t a = 1; a < D; ++a) {
        if (rows[a].um != m) return 0;
    }
    if (m < 2 || m > 8) return 0;
    if (m % 2 == 1) { // the laplacian adds the samples up and down before their weight
        for (axis_rows const& r : rows) {
            for (std::size_t q = 0; q < m / 2; ++q) {
                if (r.uw[q] != r.uw[m - 1 - q]) return 0;
            }
        }
    }
    return m;
}

template <std::size_t M, std::size_t D>
inline std::array<std::array<double, M>, D>
common_weights(std::array<axis_rows, D> const& rows)
{
    std::array<std::array<double, M>, D> wu{};
    if constexpr (M > 0) {
        for (std::size_t a = 0; a < D; ++a) {
            for (std::size_t q = 0; q < M; ++q)
                wu[a][q] = rows[a].uw[q];
        }
    }
    return wu;
}

// the components of T that an axis A differentiates: those whose blade spans it
// (WithAxis) or does not. A function, not a lambda called on the spot: cppcheck's parser
// stopped at that one, and with it in every file that includes this header
template <typename T, std::size_t A, bool WithAxis> consteval auto pick_components()
{
    using B = grid_blades<T>;
    std::array<bool, B::axes.size()> p{};
    for (std::size_t c = 0; c < B::axes.size(); ++c)
        p[c] = (((B::axes[c] >> A) & 1u) != 0u) == WithAxis;
    return p;
}
template <typename T, std::size_t A, bool WithAxis>
inline constexpr auto picked_components = pick_components<T, A, WithAxis>();

// one sample's contribution to the derivatives of the picked components
template <typename T, std::size_t A, bool WithAxis, std::size_t NC, std::size_t... C>
HD_GA_GRID_FORCE_INLINE void add_sample_c(std::array<double, NC>& s, T const& v,
                                          double wq, std::index_sequence<C...>)
{
    using B = grid_blades<T>;
    constexpr auto picked = picked_components<T, A, WithAxis>;
    ((picked[C] ? void(s[C] += wq * double(B::get(v, C))) : void()), ...);
}
template <typename T, std::size_t A, bool WithAxis, std::size_t NC>
HD_GA_GRID_FORCE_INLINE void add_sample(std::array<double, NC>& s, T const& v, double wq)
{
    add_sample_c<T, A, WithAxis>(s, v, wq, std::make_index_sequence<NC>{});
}

// one axis's derivative of the picked components at the entry lin, by the row q = qs ..
// qe - 1 -- with M fixed, the common weights wu and the offsets oc where the row has its
// axis's common form (level 2 on axis 0; level 1 or 2 on the others, whose offsets the
// line copies into oc)
template <std::size_t A, bool WithAxis, std::size_t M, bool Common, typename T,
          typename Src>
HD_GA_GRID_FORCE_INLINE auto
row_sum(Src const& in, std::ptrdiff_t lin, std::size_t qs, std::size_t qe,
        double const* w, std::ptrdiff_t const* off, std::array<double, M> const& wu,
        std::array<std::ptrdiff_t, M> const& oc, unsigned char level)
{
    constexpr std::size_t NC = grid_blades<T>::axes.size();
    std::array<double, NC> s{};
    if constexpr (M > 0 && Common) { // known to have the common form: no test
        for (std::size_t q = 0; q < M; ++q)
            add_sample<T, A, WithAxis>(s, in(lin + oc[q]), wu[q]);
        return s;
    }
    if constexpr (M > 0) {
        if (level == 2 || (A > 0 && level == 1)) {
            for (std::size_t q = 0; q < M; ++q)
                add_sample<T, A, WithAxis>(s, in(lin + oc[q]), wu[q]);
            return s;
        }
        if (level == 1) {
            for (std::size_t q = 0; q < M; ++q)
                add_sample<T, A, WithAxis>(s, in(lin + off[qs + q]), wu[q]);
            return s;
        }
    }
    for (std::size_t q = qs; q < qe; ++q)
        add_sample<T, A, WithAxis>(s, in(lin + off[q]), w[q]);
    return s;
}

// the picked components of a derivative as a value of T (a component off the grid of a
// staggered field along another bounded or conducting axis -- a bit of at_last -- is
// zero), its product with e_A added to acc
template <std::size_t A, bool WithAxis, grid_placement P, typename T, std::size_t NC,
          std::size_t... C>
HD_GA_GRID_FORCE_INLINE void fill_axis_term(T& d, std::array<double, NC> const& s,
                                            unsigned at_last, std::index_sequence<C...>)
{
    using B = grid_blades<T>;
    constexpr auto picked = picked_components<T, A, WithAxis>;
    // a component off the grid of a staggered field (see add_axis_term) stays zero
    ((picked[C] && !(P == grid_placement::staggered &&
                     (B::axes[C] & at_last & ~(1u << A)) != 0u)
          ? B::set(d, C, value_t(s[C]))
          : void()),
     ...);
}
template <std::size_t A, bool WithAxis, grid_placement P, typename Op, typename T,
          typename R, std::size_t NC>
HD_GA_GRID_FORCE_INLINE void add_axis_term(R& acc, std::array<double, NC> const& s,
                                           unsigned at_last)
{
    T d{};
    fill_axis_term<A, WithAxis, P>(d, s, at_last, std::make_index_sequence<NC>{});
    add_basis_product<A, Op>(acc, d);
}

// The sources of a sweep: the values of a grid field, or one member of each entry of an
// array of pairs (a stage input that keeps two fields together per node, read as one
// stream) -- entry i at base + i Stride bytes, the stride a constant.
template <typename T, std::size_t Stride> struct strided_source {
    using value_type = T;
    char const* base;
    HD_GA_GRID_FORCE_INLINE T const& operator()(std::ptrdiff_t i) const
    {
        return *reinterpret_cast<T const*>(base + i * std::ptrdiff_t(Stride));
    }
};

template <typename T> inline auto field_source(T const* p)
{
    return strided_source<T, sizeof(T)>{reinterpret_cast<char const*>(p)};
}
template <typename Pair> inline auto pair_first(Pair const* p)
{
    return strided_source<decltype(Pair::first), sizeof(Pair)>{
        reinterpret_cast<char const*>(&p->first)};
}
template <typename Pair> inline auto pair_second(Pair const* p)
{
    return strided_source<decltype(Pair::second), sizeof(Pair)>{
        reinterpret_cast<char const*>(&p->second)};
}

// The state of one line of a sweep: each axis's row bounds and level (the rows' common
// form, see axis_rows), the offsets a row of that form takes (axis 0's common ones; the
// others' copied per line), and the bounded axes at their last node.
template <std::size_t M, std::size_t D> struct sweep_line {
    std::array<std::size_t, D> qs{}, qe{};
    std::array<unsigned char, D> level{};
    std::array<std::array<std::ptrdiff_t, M>, D> oc{};
};

// one entry of a sweep: the line's state completed for position t along axis 0, then
// node.entry<Fast>(lin, line, at_last)
template <bool Fast, std::size_t M, std::size_t D, typename Node>
HD_GA_GRID_FORCE_INLINE void sweep_entry(Node& node, sweep_line<M, D>& ln, std::size_t t,
                                         std::size_t base, std::size_t const* start0,
                                         unsigned char const* uni0, unsigned last,
                                         bool bounded0, std::size_t n0)
{
    ln.level[0] = uni0[t];
    ln.qs[0] = start0[t];
    ln.qe[0] = start0[t + 1];
    unsigned const at_last = last | ((bounded0 && t + 1 == n0) ? 1u : 0u);
    node.template entry<Fast>(std::ptrdiff_t(base + t), ln, at_last);
}

// An entry at one of the line's two ends, where axis 0's row is not the inside's. On a
// periodic axis it has the common weights and only wraps (level 1), so a laplacian, whose
// general path neither pairs the samples nor knows their number, takes the fast one with
// the row's own offsets: the ends of a line had cost as much as thirty entries inside, a
// tenth of the sweep over 32^3 nodes. A first derivative (M even) does not gain by it.
template <std::size_t M, std::size_t D, typename Node>
HD_GA_GRID_FORCE_INLINE void
sweep_end_entry(Node& node, sweep_line<M, D>& ln, std::size_t t, std::size_t base,
                axis_rows const& row0, unsigned last, bool bounded0, std::size_t n0,
                [[maybe_unused]] bool others)
{
    std::size_t const* start0 = row0.start.data();
    unsigned char const* uni0 = row0.uniform.data();
    if constexpr (M % 2 == 1) {
        if (others && uni0[t] != 0) {
            for (std::size_t q = 0; q < M; ++q)
                ln.oc[0][q] = row0.off[start0[t] + q];
            sweep_entry<true>(node, ln, t, base, start0, uni0, last, bounded0, n0);
            for (std::size_t q = 0; q < M; ++q)
                ln.oc[0][q] = row0.uoff[q];
            return;
        }
    }
    sweep_entry<false>(node, ln, t, base, start0, uni0, last, bounded0, n0);
}

// The loop of a sweep over the entries of the grid g, along lines of axis 0, whose rows
// along the other axes are fixed. Per entry it calls node.entry<Fast>(lin, line,
// at_last), Fast true where every axis's row is known to have the common form -- the
// inside of a line whose other rows have it. The node and the update it calls are
// function objects, not lambdas: their work is forced inline, which MSVC grants a
// function but not a lambda (measured: the lambdas left out of line cost MSVC 4 - 5x,
// where GCC and clang on the same machine inlined them).
template <std::size_t M, typename G, std::size_t D, grid_placement P, typename Node>
HD_GA_GRID_FORCE_INLINE void sweep_entries(grid_field<G, D, P> const& g,
                                           std::array<axis_rows, D> const& rows,
                                           Node& node)
{
    std::array<std::size_t, D> n{};
    std::array<bool, D> bounded{};
    for (std::size_t a = 0; a < D; ++a) {
        n[a] = g.extent(a);
        bounded[a] = (g.boundary(a) != grid_boundary::periodic); // past the last node
    }
    std::size_t const* start0 = rows[0].start.data();
    unsigned char const* uni0 = rows[0].uniform.data();
    sweep_line<M, D> ln{};
    if constexpr (M > 0) {
        for (std::size_t q = 0; q < M; ++q)
            ln.oc[0][q] = rows[0].uoff[q];
    }
    // the range of level-2 rows around the middle of axis 0
    std::size_t lo0 = n[0] / 2, hi0 = n[0] / 2;
    while (lo0 > 0 && uni0[lo0 - 1] == 2)
        --lo0;
    while (hi0 < n[0] && uni0[hi0] == 2)
        ++hi0;
    std::size_t const n0 = n[0];
    std::size_t const lines = g.size() / n0;
    std::array<std::size_t, D> k{}; // the line's position along axes 1 .. D - 1
    for (std::size_t line = 0; line < lines; ++line) {
        unsigned last = 0u; // non-periodic axes at their last node (bit a = axis a)
        for (std::size_t a = 1; a < D; ++a) {
            ln.qs[a] = rows[a].start[k[a]];
            ln.qe[a] = rows[a].start[k[a] + 1];
            ln.level[a] = rows[a].uniform[k[a]];
            if constexpr (M > 0) {
                if (ln.level[a] != 0) {
                    for (std::size_t q = 0; q < M; ++q)
                        ln.oc[a][q] = rows[a].off[ln.qs[a] + q];
                }
            }
            if (bounded[a] && k[a] + 1 == n[a]) last |= 1u << a;
        }
        std::size_t const base = line * n0;
        // the entries t0 .. t1 - 1 along axis 0 whose rows have the common form and its
        // offsets (level 2), with the other axes' rows of the common form too, take the
        // fast path known at compile time; the rest test each row
        bool others = (M > 0);
        for (std::size_t a = 1; a < D; ++a)
            others = others && ln.level[a] != 0;
        std::size_t const t0 = others ? lo0 : n0, t1 = others ? hi0 : n0;
        for (std::size_t t = 0; t < t0; ++t)
            sweep_end_entry(node, ln, t, base, rows[0], last, bounded[0], n0, others);
        for (std::size_t t = t0; t < t1; ++t)
            sweep_entry<true>(node, ln, t, base, start0, uni0, last, bounded[0], n0);
        for (std::size_t t = std::max(t0, t1); t < n0; ++t)
            sweep_end_entry(node, ln, t, base, rows[0], last, bounded[0], n0, others);
        for (std::size_t a = 1; a < D; ++a) { // the next line
            if (++k[a] < n[a]) break;
            k[a] = 0;
        }
    }
}

// THE SWEEP: in one pass over the entries of f, the sum over the axes i of the products
// Op(e_i, D_i f) -- D_i f the derivative along axis i by rows[i] of the components whose
// blade spans the axis (WithAxis) or does not (otherwise), the others zero -- handed to
// finish(entry, sum). Per entry and axis every picked component is summed in one pass
// over the samples, in double, in the rows' order. On a staggered field a component whose
// position lies past the end of another, bounded or conducting axis is off the grid and
// counts zero (along the axis itself its row is empty). nabla_wdg and nabla_contract on a
// staggered field are this sweep with finish storing the sum; a time step's finish
// updates the field instead, so no derivative grid is ever stored. finish is a function
// object whose operator() should be forced inline (see sweep_entries).
template <bool WithAxis, typename R, typename Op, std::size_t M, typename T,
          std::size_t D, grid_placement P, typename Finish, typename Src>
struct sweep_node {
    Src in;
    std::array<double const*, D> w;
    std::array<std::ptrdiff_t const*, D> off;
    std::array<std::array<double, M>, D> wu;
    Finish& finish;

    template <bool Fast>
    HD_GA_GRID_FORCE_INLINE void entry(std::ptrdiff_t lin, sweep_line<M, D> const& ln,
                                       unsigned at_last)
    {
        R acc{};
        axis<0, Fast>(acc, lin, ln, at_last);
        if constexpr (D >= 2) axis<1, Fast>(acc, lin, ln, at_last);
        if constexpr (D >= 3) axis<2, Fast>(acc, lin, ln, at_last);
        finish(std::size_t(lin), acc);
    }

    template <std::size_t A, bool Fast>
    HD_GA_GRID_FORCE_INLINE void axis(R& acc, std::ptrdiff_t lin,
                                      sweep_line<M, D> const& ln, unsigned at_last)
    {
        auto const s = row_sum<A, WithAxis, M, Fast, T>(
            in, lin, ln.qs[A], ln.qe[A], w[A], off[A], wu[A], ln.oc[A], ln.level[A]);
        add_axis_term<A, WithAxis, P, Op, T>(acc, s, at_last);
    }
};

// the sweep over the values the source `in` reads, on the grid g (its geometry and
// placement; the values of T)
template <bool WithAxis, typename R, typename Op, std::size_t M, typename G,
          std::size_t D, grid_placement P, typename Src, typename Finish>
inline void axis_sweep_m(grid_field<G, D, P> const& g, Src const& in,
                         std::array<axis_rows, D> const& rows, Finish& finish)
{
    using T = typename Src::value_type;
    sweep_node<WithAxis, R, Op, M, T, D, P, Finish, Src> node{
        in, {}, {}, common_weights<M>(rows), finish};
    for (std::size_t a = 0; a < D; ++a) {
        node.w[a] = rows[a].w.data();
        node.off[a] = rows[a].off.data();
    }
    sweep_entries<M>(g, rows, node);
}

template <bool WithAxis, typename R, typename Op, typename G, std::size_t D,
          grid_placement P, typename Src, typename Finish>
inline void axis_sweep_from(grid_field<G, D, P> const& g, Src const& in,
                            std::array<axis_rows, D> const& rows, Finish&& finish)
{
    switch (common_row_length(rows)) {
        case 2:
            return axis_sweep_m<WithAxis, R, Op, 2>(g, in, rows, finish);
        case 4:
            return axis_sweep_m<WithAxis, R, Op, 4>(g, in, rows, finish);
        case 6:
            return axis_sweep_m<WithAxis, R, Op, 6>(g, in, rows, finish);
        case 8:
            return axis_sweep_m<WithAxis, R, Op, 8>(g, in, rows, finish);
        default:
            return axis_sweep_m<WithAxis, R, Op, 0>(g, in, rows, finish);
    }
}

// the sweep over the field f's own values
template <bool WithAxis, typename R, typename Op, typename T, std::size_t D,
          grid_placement P, typename Finish>
inline void axis_sweep(grid_field<T, D, P> const& f, std::array<axis_rows, D> const& rows,
                       Finish&& finish)
{
    axis_sweep_from<WithAxis, R, Op>(f, field_source(f.values().data()), rows, finish);
}

// TWO SWEEPS IN ONE, over two fields a and b at the NODES of the grid g (the rows are
// shared), read through the sources in_a and in_b: per entry the sum of OpA(e_i, D_i a)
// over the components of a that WA picks and that of OpB(e_i, D_i b), handed to
// finish(entry, sum_a, sum_b). Each sum is the one axis_sweep gives, term for term; the
// pass reads every sample's offset once for both.
template <bool WA, typename RA, typename OpA, bool WB, typename RB, typename OpB,
          std::size_t M, std::size_t D, typename SA, typename SB, typename Finish>
struct sweep_pair_node {
    using TA = typename SA::value_type;
    using TB = typename SB::value_type;
    static constexpr std::size_t NA = grid_blades<TA>::axes.size();
    static constexpr std::size_t NB = grid_blades<TB>::axes.size();
    SA in_a;
    SB in_b;
    std::array<double const*, D> w;
    std::array<std::ptrdiff_t const*, D> off;
    std::array<std::array<double, M>, D> wu;
    Finish& finish;

    template <bool Fast>
    HD_GA_GRID_FORCE_INLINE void entry(std::ptrdiff_t lin, sweep_line<M, D> const& ln,
                                       unsigned)
    {
        RA acc_a{};
        RB acc_b{};
        axis<0, Fast>(acc_a, acc_b, lin, ln);
        if constexpr (D >= 2) axis<1, Fast>(acc_a, acc_b, lin, ln);
        if constexpr (D >= 3) axis<2, Fast>(acc_a, acc_b, lin, ln);
        finish(std::size_t(lin), acc_a, acc_b);
    }

    // the sample at entry i, in both sources
    template <std::size_t A>
    HD_GA_GRID_FORCE_INLINE void both(std::array<double, NA>& sa,
                                      std::array<double, NB>& sb, std::ptrdiff_t i,
                                      double wq) const
    {
        add_sample<TA, A, WA>(sa, in_a(i), wq);
        add_sample<TB, A, WB>(sb, in_b(i), wq);
    }

    template <std::size_t A, bool Fast>
    HD_GA_GRID_FORCE_INLINE void axis(RA& acc_a, RB& acc_b, std::ptrdiff_t lin,
                                      sweep_line<M, D> const& ln) const
    {
        std::array<double, NA> sa{};
        std::array<double, NB> sb{};
        // the row's common form as in row_sum, else the row itself
        bool done = false;
        if constexpr (M > 0 && Fast) {
            for (std::size_t q = 0; q < M; ++q)
                both<A>(sa, sb, lin + ln.oc[A][q], wu[A][q]);
            done = true;
        }
        else if constexpr (M > 0) {
            if (ln.level[A] == 2 || (A > 0 && ln.level[A] == 1)) {
                for (std::size_t q = 0; q < M; ++q)
                    both<A>(sa, sb, lin + ln.oc[A][q], wu[A][q]);
                done = true;
            }
            else if (ln.level[A] == 1) {
                for (std::size_t q = 0; q < M; ++q)
                    both<A>(sa, sb, lin + off[A][ln.qs[A] + q], wu[A][q]);
                done = true;
            }
        }
        if (!done) {
            for (std::size_t q = ln.qs[A]; q < ln.qe[A]; ++q)
                both<A>(sa, sb, lin + off[A][q], w[A][q]);
        }
        add_axis_term<A, WA, grid_placement::nodes, OpA, TA>(acc_a, sa, 0u);
        add_axis_term<A, WB, grid_placement::nodes, OpB, TB>(acc_b, sb, 0u);
    }
};

template <bool WA, typename RA, typename OpA, bool WB, typename RB, typename OpB,
          std::size_t M, typename G, std::size_t D, typename SA, typename SB,
          typename Finish>
inline void axis_sweep_pair_m(grid_field<G, D> const& g, SA const& in_a, SB const& in_b,
                              std::array<axis_rows, D> const& rows, Finish& finish)
{
    sweep_pair_node<WA, RA, OpA, WB, RB, OpB, M, D, SA, SB, Finish> node{
        in_a, in_b, {}, {}, common_weights<M>(rows), finish};
    for (std::size_t a = 0; a < D; ++a) {
        node.w[a] = rows[a].w.data();
        node.off[a] = rows[a].off.data();
    }
    sweep_entries<M>(g, rows, node);
}

template <bool WA, typename RA, typename OpA, bool WB, typename RB, typename OpB,
          typename G, std::size_t D, typename SA, typename SB, typename Finish>
inline void axis_sweep_pair(grid_field<G, D> const& g, SA const& in_a, SB const& in_b,
                            std::array<axis_rows, D> const& rows, Finish&& finish)
{
    switch (common_row_length(rows)) {
        case 2:
            return axis_sweep_pair_m<WA, RA, OpA, WB, RB, OpB, 2>(g, in_a, in_b, rows,
                                                                  finish);
        case 4:
            return axis_sweep_pair_m<WA, RA, OpA, WB, RB, OpB, 4>(g, in_a, in_b, rows,
                                                                  finish);
        case 6:
            return axis_sweep_pair_m<WA, RA, OpA, WB, RB, OpB, 6>(g, in_a, in_b, rows,
                                                                  finish);
        case 8:
            return axis_sweep_pair_m<WA, RA, OpA, WB, RB, OpB, 8>(g, in_a, in_b, rows,
                                                                  finish);
        default:
            return axis_sweep_pair_m<WA, RA, OpA, WB, RB, OpB, 0>(g, in_a, in_b, rows,
                                                                  finish);
    }
}

// the rows of the first derivative along every axis of a staggered field, for the
// components whose blade spans the axis (src_half) or does not
template <typename T, std::size_t D>
inline std::array<axis_rows, D> stagger_rows_all(staggered_field<T, D> const& f,
                                                 bool src_half, int order)
{
    if (order < 2 || order % 2 != 0) {
        throw std::invalid_argument("staggered grid: the order must be even and >= 2");
    }
    std::array<axis_rows, D> rows;
    std::size_t stride = 1;
    for (std::size_t a = 0; a < D; ++a) {
        // the components a sweep picks span the axis exactly when they sit at its half
        // positions, so their image's sign is + then and - otherwise
        rows[a] = stagger_axis_rows(f.extent(a), f.boundary(a).lo, src_half, 1, order,
                                    f.spacing(a), stride, src_half ? 1 : -1);
        stride *= f.extent(a);
    }
    return rows;
}

// a sweep's finish that stores each entry's sum, as M
template <typename R, typename M = R> struct store_sum {
    M* res;
    HD_GA_GRID_FORCE_INLINE void operator()(std::size_t i, R const& acc) const
    {
        res[i] = M(acc);
    }
};

// THE OPERATORS AT THE NODES. nabla, its two parts and the laplacian of a collocated
// field of one grade run on the same sweeps: one pass, no derivative grid stored, no
// component formed that the result does not have. Until 2026-12-24 they stored one
// derivative grid per axis and multiplied full multivectors at every node, 3 - 20 times
// the cost of the classical loop. A field of mixed grades still takes that form.

// the derivative's rows along every axis; parity as for node_axis_rows
template <typename T, std::size_t D>
inline std::array<axis_rows, D> node_rows_all(grid_field<T, D> const& f, int deriv,
                                              int order, int parity)
{
    std::array<axis_rows, D> rows;
    std::size_t stride = 1;
    for (std::size_t a = 0; a < D; ++a) {
        require_derivative_axis(f.extent(a), f.boundary(a), a, deriv, order);
        rows[a] = node_axis_rows(f.extent(a), f.boundary(a), deriv, order, f.spacing(a),
                                 stride, parity);
        stride *= f.extent(a);
    }
    return rows;
}

template <typename T, std::size_t D>
inline bool has_conducting_axis(grid_field<T, D> const& f)
{
    for (std::size_t a = 0; a < D; ++a) {
        if (f.boundary(a) == grid_boundary::conducting) return true;
    }
    return false;
}

// add(axis A as a constant, at, wq, q) for the data of every axis's neumann ends
template <typename T, std::size_t D, typename Add, std::size_t... A>
inline void for_all_neumann_data(grid_field<T, D> const& f, int deriv, int order,
                                 grid_boundary_data<T, D> const& data, Add&& add,
                                 std::index_sequence<A...>)
{
    (for_neumann_data(f, A, deriv, order, data,
                      [&](std::size_t at, value_t wq, T const& q) {
                          add(std::integral_constant<std::size_t, A>{}, at, wq, q);
                      }),
     ...);
}

// one part of nabla: the sum over the axes of Op(e_i, d_i f), stored as M
template <typename M, typename R, bool WithAxis, typename Op, typename T, std::size_t D>
inline grid_field<M, D> node_part(grid_field<T, D> const& f,
                                  grid_boundary_data<T, D> const& data, int order)
{
    auto const rows = node_rows_all(f, 1, order, WithAxis ? 1 : -1);
    grid_field<M, D> out = grid_like_derivative<M>(f);
    M* const res = out.values().data();
    axis_sweep<WithAxis, R, Op>(f, rows, store_sum<R, M>{res});
    for_all_neumann_data(
        f, 1, order, data,
        [&](auto axis, std::size_t at, value_t wq, T const& q) {
            res[at] = res[at] + M(R(wq * Op{}(axis, q)));
        },
        std::make_index_sequence<D>{});
    return out;
}

// a paired sweep's finish that stores join(a, b)
template <typename M, typename Join> struct store_joined {
    M* res;
    template <typename A, typename B>
    HD_GA_GRID_FORCE_INLINE void operator()(std::size_t i, A const& a, B const& b) const
    {
        res[i] = Join{}(a, b);
    }
};

// both parts of nabla in one pass, put together by Join (lower, higher) -> M
template <typename M, typename Join, typename RL, typename OpL, typename RH, typename OpH,
          typename T, std::size_t D>
inline grid_field<M, D> node_nabla(grid_field<T, D> const& f,
                                   grid_boundary_data<T, D> const& data, int order)
{
    if (has_conducting_axis(f)) { // the parts read images of opposite sign
        auto out = node_part<M, RL, true, OpL>(f, data, order);
        auto const high = node_part<M, RH, false, OpH>(f, data, order);
        for (std::size_t i = 0; i < f.size(); ++i)
            out.values()[i] = out.values()[i] + high.values()[i];
        return out;
    }
    auto const rows = node_rows_all(f, 1, order, 1);
    grid_field<M, D> out = grid_like_derivative<M>(f);
    M* const res = out.values().data();
    auto const in = field_source(f.values().data());
    axis_sweep_pair<true, RL, OpL, false, RH, OpH>(f, in, in, rows,
                                                   store_joined<M, Join>{res});
    for_all_neumann_data(
        f, 1, order, data,
        [&](auto axis, std::size_t at, value_t wq, T const& q) {
            res[at] = res[at] + Join{}(RL(wq * OpL{}(axis, q)), RH(wq * OpH{}(axis, q)));
        },
        std::make_index_sequence<D>{});
    return out;
}

// the "product" of the laplacian's sum: every component of d_i d_i f where it is
struct same_component {
    template <std::size_t A, typename T>
    constexpr T operator()(std::integral_constant<std::size_t, A>, T const& d) const
    {
        return d;
    }
};

// one entry of the laplacian: every component alike, the middle value once for all axes
template <typename T, std::size_t L, std::size_t D> struct laplacian_node {
    static constexpr std::size_t NC = grid_blades<T>::axes.size();
    T const* in;
    T* res;
    std::array<double const*, D> w;
    std::array<std::ptrdiff_t const*, D> off;
    std::array<std::array<double, L>, D> wu;
    double middle;

    template <std::size_t... C>
    HD_GA_GRID_FORCE_INLINE static void add(std::array<double, NC>& s, double wq,
                                            T const& v, std::index_sequence<C...>)
    {
        ((s[C] += wq * double(grid_blades<T>::get(v, C))), ...);
    }
    template <std::size_t... C>
    HD_GA_GRID_FORCE_INLINE static void add(std::array<double, NC>& s, double wq,
                                            T const& u, T const& v,
                                            std::index_sequence<C...>)
    {
        using B = grid_blades<T>;
        ((s[C] += wq * (double(B::get(u, C)) + double(B::get(v, C)))), ...);
    }
    template <std::size_t... C>
    HD_GA_GRID_FORCE_INLINE static T value(std::array<double, NC> const& s,
                                           std::index_sequence<C...>)
    {
        T v{};
        (grid_blades<T>::set(v, C, value_t(s[C])), ...);
        return v;
    }

    template <bool Fast>
    HD_GA_GRID_FORCE_INLINE void entry(std::ptrdiff_t lin, sweep_line<L, D> const& ln,
                                       unsigned)
    {
        constexpr auto all = std::make_index_sequence<NC>{};
        T const* const at = in + lin;
        std::array<double, NC> s{};
        if constexpr (L > 0 && Fast) {
            add(s, middle, *at, all);
            for (std::size_t a = 0; a < D; ++a) {
                for (std::size_t q = L / 2 + 1; q < L; ++q)
                    add(s, wu[a][q], at[ln.oc[a][q]], at[ln.oc[a][L - 1 - q]], all);
            }
        }
        else {
            for (std::size_t a = 0; a < D; ++a) {
                for (std::size_t q = ln.qs[a]; q < ln.qe[a]; ++q)
                    add(s, w[a][q], at[off[a][q]], all);
            }
        }
        res[lin] = value(s, all);
    }
};

template <std::size_t L, typename T, std::size_t D>
inline void laplacian_sweep(grid_field<T, D> const& f,
                            std::array<axis_rows, D> const& rows, T* res)
{
    laplacian_node<T, L, D> node{f.values().data(),       res, {}, {},
                                 common_weights<L>(rows), 0.0};
    for (std::size_t a = 0; a < D; ++a) {
        node.w[a] = rows[a].w.data();
        node.off[a] = rows[a].off.data();
        if constexpr (L > 0) node.middle += rows[a].uw[L / 2];
    }
    sweep_entries<L>(f, rows, node);
}

// the sum over the axes of the second derivatives, of the grade of f
template <typename T, std::size_t D>
inline grid_field<T, D> node_laplacian(grid_field<T, D> const& f,
                                       grid_boundary_data<T, D> const& data, int order)
{
    using S = same_component;
    auto const rows = node_rows_all(f, 2, order, 1);
    grid_field<T, D> out = grid_like<T>(f);
    T* const res = out.values().data();
    if (has_conducting_axis(f)) { // the image's sign differs between the components
        auto const odd = node_rows_all(f, 2, order, -1);
        std::vector<T> across(f.size());
        axis_sweep<false, T, S>(f, odd, store_sum<T>{across.data()});
        axis_sweep<true, T, S>(f, rows, store_sum<T>{res});
        for (std::size_t i = 0; i < f.size(); ++i)
            res[i] = res[i] + across[i];
    }
    else {
        switch (common_row_length(rows)) {
            case 3:
                laplacian_sweep<3>(f, rows, res);
                break;
            case 5:
                laplacian_sweep<5>(f, rows, res);
                break;
            case 7:
                laplacian_sweep<7>(f, rows, res);
                break;
            default:
                laplacian_sweep<0>(f, rows, res);
        }
    }
    for_all_neumann_data(
        f, 2, order, data,
        [&](auto, std::size_t at, value_t wq, T const& q) {
            res[at] = res[at] + T(wq * q);
        },
        std::make_index_sequence<D>{});
    return out;
}

// The staggered field of the sum over the axes of Op(e_i, D_i f) (see axis_sweep):
// nabla_wdg (WithAxis false, Op the outer product) and nabla_contract (WithAxis true, Op
// the lower grade of the geometric product) on a staggered field.
template <typename R, bool WithAxis, typename Op, typename T, std::size_t D>
inline staggered_field<R, D> stagger_sum(staggered_field<T, D> const& f, int order)
{
    auto const rows = stagger_rows_all(f, WithAxis, order);
    staggered_field<R, D> out = grid_like<R>(f);
    axis_sweep<WithAxis, R, Op>(f, rows, store_sum<R>{out.values().data()});
    return out;
}

} // namespace detail

// a staggered field interpolated to the nodes, each component along the axes of its
// blade by staggered_scheme(0, order) (one-sided closures of the same order at the
// ends of a bounded axis): the collocated field, for output and comparison only
template <typename T, std::size_t D>
inline grid_field<T, D> to_nodes(staggered_field<T, D> const& s, int order = 2)
{
    staggered_field<T, D> cur = s;
    for (std::size_t a = 0; a < D; ++a) {
        unsigned const done = (1u << a) - 1u; // the axes already at the nodes
        cur = detail::stagger_axis<grid_placement::staggered>(
            cur, a, 0, order, [a](unsigned ax) { return ((ax >> a) & 1u) != 0u; },
            [done](unsigned ax) { return ax & ~done; }, true);
    }
    grid_field<T, D> out = detail::grid_like_as<T, grid_placement::nodes>(s);
    out.values() = std::move(cur.values());
    return out;
}

// a field at the nodes interpolated to the staggered positions, each component to the
// cell of its blade: the way in for nodal data (an analytic field is better sampled at
// the staggered positions directly, by sample())
template <typename T, std::size_t D>
inline staggered_field<T, D> to_staggered(grid_field<T, D> const& g, int order = 2)
{
    staggered_field<T, D> cur = detail::grid_like_as<T, grid_placement::staggered>(g);
    cur.values() = g.values();
    for (std::size_t a = 0; a < D; ++a) {
        unsigned const done = (1u << a) - 1u; // the axes already moved off the nodes
        cur = detail::stagger_axis<grid_placement::staggered>(
            cur, a, 0, order, [a](unsigned ax) { return ((ax >> a) & 1u) != 0u; },
            [done](unsigned ax) { return ax & done; }, true);
    }
    return cur;
}

////////////////////////////////////////////////////////////////////////////////
// integrals over a box of nodes
////////////////////////////////////////////////////////////////////////////////

namespace detail {

// The weights of the integral over [x_0, x_{n-1}] of data at n equispaced nodes, spacing
// h, at the given even order: each cell [x_i, x_{i+1}] integrated by make_quadrature on
// the `order` nodes around it -- centered on the cell inside, shifted into the range at
// its ends -- and the cells' weights summed. That is the trapezoid rule at order 2 and a
// Gregory-type rule above it (interior weights h, corrected near the ends), for any n of
// at least `order` nodes; the cell rules depend only on where their window sits, so each
// kind is built once.
inline std::vector<double> grid_axis_weights(std::size_t n, double h, int order)
{
    if (order < 2 || order % 2 != 0) {
        throw std::invalid_argument("grid_integral: the order must be even and >= 2");
    }
    if (n < std::size_t(order)) {
        throw std::invalid_argument("grid_integral: an axis of " + std::to_string(n) +
                                    " nodes, order " + std::to_string(order) + " needs " +
                                    std::to_string(order));
    }
    std::ptrdiff_t const nn = std::ptrdiff_t(n), p = order;
    std::vector<double> w(n, 0.0);
    std::vector<std::vector<double>> by_shift(static_cast<std::size_t>(p)); // per window
    for (std::ptrdiff_t i = 0; i + 1 < nn; ++i) {
        std::ptrdiff_t const first = std::clamp(i - p / 2 + 1, std::ptrdiff_t(0), nn - p);
        std::vector<double>& cell = by_shift[std::size_t(i - first)];
        if (cell.empty()) {
            std::vector<double> nodes; // the window's nodes, relative to the cell [0, 1]
            for (std::ptrdiff_t k = 0; k < p; ++k)
                nodes.push_back(double(first + k - i));
            cell = make_quadrature(0.0, 1.0, std::move(nodes)).weights;
        }
        for (std::ptrdiff_t k = 0; k < p; ++k)
            w[std::size_t(first + k)] += h * cell[std::size_t(k)];
    }
    return w;
}

} // namespace detail

// The integral of a field over the box of nodes lo .. hi (inclusive, hi > lo along every
// axis; a periodic axis may run across its period): the tensor product of the per-axis
// rules of the given even order, at the box's own nodes -- the trapezoid rule at order 2.
template <typename T, std::size_t D>
inline T grid_integral(grid_field<T, D> const& f,
                       typename grid_field<T, D>::index const& lo,
                       typename grid_field<T, D>::index const& hi, int order = 2)
{
    std::array<std::vector<double>, D> w;
    for (std::size_t a = 0; a < D; ++a) {
        if (hi[a] <= lo[a]) {
            throw std::invalid_argument("grid_integral: the box is empty along axis " +
                                        std::to_string(a));
        }
        w[a] = detail::grid_axis_weights(std::size_t(hi[a] - lo[a] + 1), f.spacing(a),
                                         order);
    }
    T acc{};
    typename grid_field<T, D>::index idx = lo;
    while (true) {
        double wt = 1.0;
        for (std::size_t a = 0; a < D; ++a)
            wt *= w[a][std::size_t(idx[a] - lo[a])];
        acc = acc + value_t(wt) * f(idx);
        std::size_t a = 0;
        for (; a < D; ++a) {
            if (++idx[a] <= hi[a]) break;
            idx[a] = lo[a];
        }
        if (a == D) break;
    }
    return acc;
}

// The integral of a staggered SCALAR field -- it sits at the nodes -- over the cells of
// the nodes lo .. hi, each node's cell reaching half a spacing to either side (the dual
// box): the midpoint rule, of order 2. It is the volume a staggered field's divergence is
// summed over in the discrete Gauss law (grid_flux of a staggered field).
template <typename T, std::size_t D>
inline T grid_integral(staggered_field<T, D> const& f,
                       typename staggered_field<T, D>::index const& lo,
                       typename staggered_field<T, D>::index const& hi)
{
    static_assert(detail::grid_blades<T>::axes.size() == 1 &&
                      detail::grid_blades<T>::axes[0] == 0u,
                  "grid_integral: a staggered field is integrated over the nodes' cells "
                  "only where it sits at the nodes (a scalar)");
    double cell = 1.0;
    for (std::size_t a = 0; a < D; ++a) {
        if (hi[a] < lo[a]) {
            throw std::invalid_argument("grid_integral: the box is empty along axis " +
                                        std::to_string(a));
        }
        cell *= f.spacing(a);
    }
    T acc{};
    typename staggered_field<T, D>::index idx = lo;
    while (true) {
        acc = acc + value_t(cell) * f(idx);
        std::size_t a = 0;
        for (; a < D; ++a) {
            if (++idx[a] <= hi[a]) break;
            idx[a] = lo[a];
        }
        if (a == D) break;
    }
    return acc;
}

namespace detail {

// The faces of the box of nodes lo .. hi, for the integrals over a box's surface that the
// calculus headers build on it (grid_flux, grid_surface_integral). For each axis a, and
// for each node of the face normal to it, it calls
//
//     visit(a, wt, up, down)
//
// with `up` the node on the face through hi[a], `down` the node opposite it on the face
// through lo[a], and wt the node's weight in grid_integral's rule of the given order over
// the face: the product of the per-axis weights of the face's own axes (the trapezoid
// rule at order 2). The callers' sums run in this order. A periodic axis may run across
// its period (the grid wraps the nodes when the visitor reads them); `name` is the
// caller's, for its refusal of a box that is empty along an axis. D = 2 or 3.
template <typename T, std::size_t D, typename Visit>
inline void grid_box_faces(grid_field<T, D> const& g,
                           typename grid_field<T, D>::index const& lo,
                           typename grid_field<T, D>::index const& hi, int order,
                           char const* name, Visit&& visit)
{
    static_assert(D == 2 || D == 3, "grid_box_faces: a box of 2 or 3 axes");
    using index = typename grid_field<T, D>::index;
    std::array<std::vector<double>, D> w;
    for (std::size_t a = 0; a < D; ++a) {
        if (hi[a] <= lo[a]) {
            throw std::invalid_argument(
                std::string(name) + ": the box is empty along axis " + std::to_string(a));
        }
        w[a] = grid_axis_weights(std::size_t(hi[a] - lo[a] + 1), g.spacing(a), order);
    }
    for (std::size_t a = 0; a < D; ++a) {
        if constexpr (D == 2) {
            std::size_t const b = 1 - a;
            for (std::ptrdiff_t j = lo[b]; j <= hi[b]; ++j) {
                value_t const wt = value_t(w[b][std::size_t(j - lo[b])]);
                index up{}, down{};
                up[a] = hi[a];
                down[a] = lo[a];
                up[b] = down[b] = j;
                visit(a, wt, up, down);
            }
        }
        else {
            std::size_t const b = (a + 1) % 3, c = (a + 2) % 3;
            for (std::ptrdiff_t j = lo[b]; j <= hi[b]; ++j) {
                for (std::ptrdiff_t k = lo[c]; k <= hi[c]; ++k) {
                    value_t const wt = value_t(w[b][std::size_t(j - lo[b])] *
                                               w[c][std::size_t(k - lo[c])]);
                    index up{}, down{};
                    up[a] = hi[a];
                    down[a] = lo[a];
                    up[b] = down[b] = j;
                    up[c] = down[c] = k;
                    visit(a, wt, up, down);
                }
            }
        }
    }
}

} // namespace detail

} // namespace hd::ga
