#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <array>       // std::array
#include <cmath>       // std::isfinite
#include <cstddef>     // std::size_t, std::ptrdiff_t
#include <stdexcept>   // std::invalid_argument
#include <string>      // std::to_string (the refusal messages)
#include <type_traits> // std::conditional_t, std::remove_cvref_t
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
// provides:
//
// - grid_boundary                   : periodic or bounded, per axis
// - grid_field<T, D>                : the grid of values of type T, D = 1, 2, 3
// - grid_field::operator()(i, ...)  : the value at a node (wrapped / checked)
// - grid_field::point(index)        : its position, value_t / vec2d / vec3d
// - grid_field::linear(index)       : the storage entry of a node
// - grid_field::index_of(entry)     : the node of a storage entry
// - grid_field::sample(f)           : every node set to f(point(node))
// - grid_like<U>(g)                 : a grid of U values with g's geometry, all zero
// - grid_map(g, fn)                 : the grid of fn(value), node by node
// - grid_derivative(g, axis, d, p)  : the d-th derivative along an axis, order p
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga {

enum class grid_boundary { periodic, bounded };

template <typename T, std::size_t D>
    requires(D >= 1 && D <= 3)
class grid_field {

  public:

    using value_type = T;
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

    // every node set to f(point(node))
    template <typename F> void sample(F&& f)
    {
        for (std::size_t lin = 0; lin < values_.size(); ++lin)
            values_[lin] = f(point(index_of(lin)));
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

// a grid of U values with the geometry of g (extents, spacings, origin, boundary
// kinds), every value U{}
template <typename U, typename T, std::size_t D>
inline grid_field<U, D> grid_like(grid_field<T, D> const& g)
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
    return grid_field<U, D>(n, h, origin, boundary);
}

// the grid of fn(value) at every node, with the geometry of g
template <typename T, std::size_t D, typename F>
inline auto grid_map(grid_field<T, D> const& g, F&& fn)
{
    using U = std::remove_cvref_t<decltype(fn(g.values()[0]))>;
    grid_field<U, D> out = grid_like<U>(g);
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

    if (g.boundary(axis) == grid_boundary::periodic) {
        fd_scheme const sc = central_scheme(deriv, order);
        double const scale = (deriv == 1) ? 1.0 / h : 1.0 / (h * h);
        for (std::size_t lin = 0; lin < g.size(); ++lin) {
            auto idx = g.index_of(lin);
            std::ptrdiff_t const i = idx[axis];
            T acc{};
            for (std::size_t k = 0; k < sc.nodes.size(); ++k) {
                if (sc.weights[k] == 0.0) continue;
                idx[axis] = i + std::ptrdiff_t(sc.nodes[k]); // integer offsets
                acc = acc + (scale * sc.weights[k]) * g(idx);
            }
            out.values()[lin] = acc;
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
    for (std::size_t lin = 0; lin < g.size(); ++lin) {
        auto idx = g.index_of(lin);
        fd_scheme const& sc = per_node[std::size_t(idx[axis])];
        T acc{};
        for (std::size_t k = 0; k < sc.nodes.size(); ++k) {
            if (sc.weights[k] == 0.0) continue;
            idx[axis] = std::ptrdiff_t(sc.node0 + k);
            acc = acc + sc.weights[k] * g(idx);
        }
        out.values()[lin] = acc;
    }
    return out;
}

} // namespace hd::ga
