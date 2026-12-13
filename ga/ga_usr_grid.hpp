#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm>   // std::clamp
#include <array>       // std::array
#include <cmath>       // std::isfinite
#include <cstddef>     // std::size_t, std::ptrdiff_t
#include <stdexcept>   // std::invalid_argument
#include <string>      // std::to_string (the refusal messages)
#include <type_traits> // std::conditional_t, std::remove_cvref_t
#include <utility>     // std::index_sequence (the components of a staggered field)
#include <vector>      // std::vector

#include "ga_usr_fd.hpp"    // central_scheme, scheme_at (grid_derivative)
#include "ga_usr_types.hpp" // vec2d, vec3d
#include "ga_value_t.hpp"   // value_t

/////////////////////////////////////////////////////////////////////////////////////////
// A regular grid of values in one, two or three dimensions: the storage a discretized
// field lives in. Algebra-independent like ga_usr_fd.hpp -- the value type is generic,
// so a scalar field and a multivector field are stored alike -- but its positions are
// the ega vectors, so one callable f(r) both samples a grid and is handed to the
// calculus operators of ga_ega{2,3}d_ops_calculus.hpp.
//
// THE GRID. Along axis a there are n[a] nodes, h[a] apart, the first at origin[a]; node
// i sits at origin[a] + i h[a]. Each axis has its own boundary kind:
//
//     periodic   the field repeats with the period n[a] h[a]; node n[a] is node 0 again
//                and is not stored, and ANY integer index is taken modulo n[a]
//     bounded    the nodes 0 .. n[a] - 1 span the length (n[a] - 1) h[a]; an index
//                outside them is refused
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
// - grid_boundary                   : periodic or bounded, per axis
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
// - to_nodes(s, p)                  : a staggered field interpolated to the nodes
// - to_staggered(g, p)              : a field at the nodes interpolated to its cells
// - grid_integral(g, lo, hi, p)     : the integral over the box of nodes lo .. hi, order
// p
// - grid_integral(s, lo, hi)        : a staggered scalar over the nodes' cells (midpoint)
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga {

enum class grid_boundary { periodic, bounded };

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
    static T get(Scalar2d<T> const& v, std::size_t) { return T(v); }
    static void set(Scalar2d<T>& v, std::size_t, T x) { v = Scalar2d<T>(x); }
};
template <typename T> struct grid_blades<Vec2d<T>> {
    static constexpr std::array<unsigned, 2> axes{1u, 2u}; // e1, e2
    static T get(Vec2d<T> const& v, std::size_t c) { return (c == 0) ? v.x : v.y; }
    static void set(Vec2d<T>& v, std::size_t c, T x) { ((c == 0) ? v.x : v.y) = x; }
};
template <typename T> struct grid_blades<PScalar2d<T>> {
    static constexpr std::array<unsigned, 1> axes{3u}; // e12
    static T get(PScalar2d<T> const& v, std::size_t) { return T(v); }
    static void set(PScalar2d<T>& v, std::size_t, T x) { v = PScalar2d<T>(x); }
};
template <typename T> struct grid_blades<Scalar3d<T>> {
    static constexpr std::array<unsigned, 1> axes{0u};
    static T get(Scalar3d<T> const& v, std::size_t) { return T(v); }
    static void set(Scalar3d<T>& v, std::size_t, T x) { v = Scalar3d<T>(x); }
};
template <typename T> struct grid_blades<Vec3d<T>> {
    static constexpr std::array<unsigned, 3> axes{1u, 2u, 4u}; // e1, e2, e3
    static T get(Vec3d<T> const& v, std::size_t c)
    {
        return (c == 0) ? v.x : ((c == 1) ? v.y : v.z);
    }
    static void set(Vec3d<T>& v, std::size_t c, T x)
    {
        ((c == 0) ? v.x : ((c == 1) ? v.y : v.z)) = x;
    }
};
template <typename T> struct grid_blades<BiVec3d<T>> {
    static constexpr std::array<unsigned, 3> axes{6u, 5u, 3u}; // e23, e31, e12
    static T get(BiVec3d<T> const& v, std::size_t c)
    {
        return (c == 0) ? v.x : ((c == 1) ? v.y : v.z);
    }
    static void set(BiVec3d<T>& v, std::size_t c, T x)
    {
        ((c == 0) ? v.x : ((c == 1) ? v.y : v.z)) = x;
    }
};
template <typename T> struct grid_blades<PScalar3d<T>> {
    static constexpr std::array<unsigned, 1> axes{7u}; // e123
    static T get(PScalar3d<T> const& v, std::size_t) { return T(v); }
    static void set(PScalar3d<T>& v, std::size_t, T x) { v = PScalar3d<T>(x); }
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
               std::array<grid_boundary, D> const& boundary = all_periodic()) :
        n_{n}, h_{h}, origin_{origin}, boundary_{boundary}
    {
        std::size_t total = 1;
        for (std::size_t a = 0; a < D; ++a) {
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

    std::size_t size() const { return values_.size(); }
    std::size_t extent(std::size_t a) const { return n_[a]; }
    value_t spacing(std::size_t a) const { return h_[a]; }
    value_t origin(std::size_t a) const { return origin_[a]; }
    grid_boundary boundary(std::size_t a) const { return boundary_[a]; }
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
            if (((half >> a) & 1u) && boundary_[a] == grid_boundary::bounded &&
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

    static std::array<grid_boundary, D> all_periodic()
    {
        std::array<grid_boundary, D> b{};
        b.fill(grid_boundary::periodic);
        return b;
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
    std::array<grid_boundary, D> boundary_;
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
    std::array<grid_boundary, D> boundary{};
    for (std::size_t a = 0; a < D; ++a) {
        n[a] = g.extent(a);
        h[a] = g.spacing(a);
        origin[a] = g.origin(a);
        boundary[a] = g.boundary(a);
    }
    return grid_field<U, D, Q>(n, h, origin, boundary);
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

// the deriv-th derivative (1 or 2) of the field along one axis, by explicit difference
// schemes of the given (even) order:
//
//     periodic axis   the centered scheme central_scheme(deriv, order) at every node,
//                     its neighbours taken across the period
//     bounded axis    scheme_at() per node: the centered scheme inside, a one-sided
//                     closure of the same order (order + deriv nodes) at either end
//
// Either way the result has the scheme's order everywhere, which the derivative's
// gate measures (ga_stencil_test).
template <typename T, std::size_t D>
inline grid_field<T, D> grid_derivative(grid_field<T, D> const& g, std::size_t axis,
                                        int deriv, int order = 2)
{
    if (axis >= D) {
        throw std::invalid_argument("grid_derivative: axis " + std::to_string(axis) +
                                    " of a grid with " + std::to_string(D) + " axes");
    }
    if (deriv != 1 && deriv != 2) {
        throw std::invalid_argument("grid_derivative: deriv must be 1 or 2");
    }
    if (order < 2 || order % 2 != 0) {
        throw std::invalid_argument("grid_derivative: the order must be even and >= 2");
    }
    std::size_t const n = g.extent(axis);
    // the centered stencil's width across a period; a one-sided closure's at an end
    std::size_t const needed =
        std::size_t(order) + (g.boundary(axis) == grid_boundary::periodic
                                  ? std::size_t(1)
                                  : std::size_t(deriv));
    if (n < needed) {
        throw std::invalid_argument("grid_derivative: axis " + std::to_string(axis) +
                                    " has " + std::to_string(n) + " nodes, order " +
                                    std::to_string(order) + " needs " +
                                    std::to_string(needed));
    }
    grid_field<T, D> out = grid_like<T>(g);
    double const h = g.spacing(axis);
    // along lines of the axis, entry (.., i, ..) = base + i stride (see stagger_axis);
    // the sums are the same, term for term, as an entry-by-entry one
    std::size_t stride = 1;
    for (std::size_t a = 0; a < axis; ++a)
        stride *= g.extent(a);
    std::size_t const lines = g.size() / n;
    auto const& in = g.values();
    auto& res = out.values();
    auto base_of = [stride, n](std::size_t line) {
        return (line / stride) * stride * n + line % stride;
    };

    if (g.boundary(axis) == grid_boundary::periodic) {
        fd_scheme const sc = central_scheme(deriv, order);
        double const scale = (deriv == 1) ? 1.0 / h : 1.0 / (h * h);
        // the neighbours of node i across the period, wrapped once
        std::ptrdiff_t const nn = std::ptrdiff_t(n);
        std::vector<std::vector<std::size_t>> src(n);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t k = 0; k < sc.nodes.size(); ++k) {
                std::ptrdiff_t const j = std::ptrdiff_t(i) + std::ptrdiff_t(sc.nodes[k]);
                src[i].push_back(std::size_t(((j % nn) + nn) % nn));
            }
        }
        for (std::size_t line = 0; line < lines; ++line) {
            std::size_t const base = base_of(line);
            for (std::size_t i = 0; i < n; ++i) {
                T acc{};
                for (std::size_t k = 0; k < sc.nodes.size(); ++k) {
                    if (sc.weights[k] == 0.0) continue;
                    acc = acc + (scale * sc.weights[k]) * in[base + src[i][k] * stride];
                }
                res[base + i * stride] = acc;
            }
        }
        return out;
    }

    // bounded: the schemes depend only on the position along the axis -- build each once
    std::vector<double> x(n);
    for (std::size_t i = 0; i < n; ++i)
        x[i] = double(i) * h;
    std::vector<fd_scheme> per_node;
    per_node.reserve(n);
    for (std::size_t i = 0; i < n; ++i)
        per_node.push_back(scheme_at(x, i, deriv, fd_kind::explicit_fd, order));
    for (std::size_t line = 0; line < lines; ++line) {
        std::size_t const base = base_of(line);
        for (std::size_t i = 0; i < n; ++i) {
            fd_scheme const& sc = per_node[i];
            T acc{};
            for (std::size_t k = 0; k < sc.nodes.size(); ++k) {
                if (sc.weights[k] == 0.0) continue;
                acc = acc + sc.weights[k] * in[base + (sc.node0 + k) * stride];
            }
            res[base + i * stride] = acc;
        }
    }
    return out;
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
// their weights (empty where the result lies past the end of a bounded axis)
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
    std::ptrdiff_t const width = periodic ? order : order + deriv;
    // the last valid source and result: a half position past the end does not exist
    std::ptrdiff_t const s_hi = (periodic || !src_half) ? nn - 1 : nn - 2;
    std::ptrdiff_t const t_hi = (periodic || src_half) ? nn - 1 : nn - 2;
    if (s_hi + 1 < width) {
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
        if (periodic || (c_first >= 0 && c_first + order - 1 <= s_hi)) {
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
// past the end of a bounded axis is zero: the samples there are never read.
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
        stagger_rows(f.extent(axis), f.boundary(axis), false, deriv, order,
                     f.spacing(axis)),
        stagger_rows(f.extent(axis), f.boundary(axis), true, deriv, order,
                     f.spacing(axis))};
    unsigned const bit = 1u << axis;
    std::size_t const n = f.extent(axis);
    std::ptrdiff_t const nn = std::ptrdiff_t(n);
    bool const periodic = (f.boundary(axis) == grid_boundary::periodic);

    // The work runs along lines of the axis: entry (.., i, ..) of a line is base + i
    // stride. The rows' source indices are wrapped once here (they leave 0 .. n - 1 only
    // across a periodic axis), and whether a result lies on the grid along the OTHER
    // axes is a property of the line; along the axis an empty row marks a result past
    // a bounded end. The sum is the same, term for term, as an entry-by-entry one.
    std::array<std::vector<std::vector<std::size_t>>, 2> src;
    for (std::size_t hh = 0; hh < 2; ++hh) {
        src[hh].resize(n);
        for (std::size_t t = 0; t < n; ++t) {
            for (std::size_t k = 0; k < rows[hh][t].w.size(); ++k) {
                std::ptrdiff_t j = rows[hh][t].first + std::ptrdiff_t(k);
                if (periodic) j = ((j % nn) + nn) % nn;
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
                    if (w.empty()) continue; // past a bounded end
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

// The sum over the axes of op(i, D_i f), node by node in one pass: D_i f holds, for the
// components whose blade spans the axis i (with_axis) or does not (otherwise), the
// derivative along i at the place its result sits, and zero in the other components --
// the per-axis result of stagger_axis -- and the sum runs in the axis order. A result off
// the grid along another bounded axis is zero, as is one past a bounded end of the axis
// itself (an empty row). nabla_wdg and nabla_dot on a staggered field are this sum; the
// source of each sample is an index difference, wrapped once per axis.
template <typename R, typename T, std::size_t D, typename Op>
inline staggered_field<R, D> stagger_sum(staggered_field<T, D> const& f, int order,
                                         bool with_axis, Op&& op)
{
    using B = grid_blades<T>;
    if (order < 2 || order % 2 != 0) {
        throw std::invalid_argument("staggered grid: the order must be even and >= 2");
    }
    std::array<std::size_t, D> n{}, stride{};
    std::array<bool, D> bounded{};
    std::size_t st = 1;
    for (std::size_t a = 0; a < D; ++a) {
        n[a] = f.extent(a);
        stride[a] = st;
        st *= n[a];
        bounded[a] = (f.boundary(a) == grid_boundary::bounded);
    }
    // per axis and target: the weights, and the offsets of the samples from the target
    std::array<std::vector<std::vector<double>>, D> w;
    std::array<std::vector<std::vector<std::ptrdiff_t>>, D> dl;
    for (std::size_t a = 0; a < D; ++a) {
        auto const rows =
            stagger_rows(n[a], f.boundary(a), with_axis, 1, order, f.spacing(a));
        std::ptrdiff_t const nn = std::ptrdiff_t(n[a]);
        w[a].resize(n[a]);
        dl[a].resize(n[a]);
        for (std::size_t t = 0; t < n[a]; ++t) {
            w[a][t] = rows[t].w;
            for (std::size_t k = 0; k < rows[t].w.size(); ++k) {
                std::ptrdiff_t j = rows[t].first + std::ptrdiff_t(k);
                if (!bounded[a]) j = ((j % nn) + nn) % nn;
                dl[a][t].push_back((j - std::ptrdiff_t(t)) * std::ptrdiff_t(stride[a]));
            }
        }
    }

    staggered_field<R, D> out = grid_like<R>(f);
    auto const& in = f.values();
    auto& res = out.values();
    std::array<std::size_t, D> k{};
    for (std::size_t lin = 0; lin < in.size(); ++lin) {
        R acc{};
        for (std::size_t a = 0; a < D; ++a) {
            T d{};
            std::vector<double> const& wt = w[a][k[a]];
            std::vector<std::ptrdiff_t> const& dt = dl[a][k[a]];
            if (!wt.empty()) {
                [&]<std::size_t... C>(std::index_sequence<C...>) {
                    auto one = [&](auto cc) {
                        constexpr std::size_t c = decltype(cc)::value;
                        unsigned const mask = B::axes[c];
                        if ((((mask >> a) & 1u) != 0u) != with_axis) return;
                        for (std::size_t b = 0; b < D; ++b) { // off the grid elsewhere
                            if (b != a && ((mask >> b) & 1u) && bounded[b] &&
                                k[b] + 1 >= n[b]) {
                                return;
                            }
                        }
                        double s = 0.0;
                        for (std::size_t q = 0; q < wt.size(); ++q) {
                            s += wt[q] *
                                 double(B::get(
                                     in[std::size_t(std::ptrdiff_t(lin) + dt[q])], c));
                        }
                        B::set(d, c, value_t(s));
                    };
                    (one(std::integral_constant<std::size_t, C>{}), ...);
                }(std::make_index_sequence<B::axes.size()>{});
            }
            acc = acc + op(a, d);
        }
        res[lin] = acc;
        for (std::size_t a = 0; a < D; ++a) { // the next node, axis 0 fastest
            if (++k[a] < n[a]) break;
            k[a] = 0;
        }
    }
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

} // namespace hd::ga
