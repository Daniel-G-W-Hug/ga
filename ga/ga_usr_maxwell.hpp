#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <array>       // std::array (whole_grid)
#include <cmath>       // std::cbrt, std::isfinite
#include <cstddef>     // std::size_t
#include <stdexcept>   // std::invalid_argument
#include <string>      // std::to_string (the refusal messages)
#include <type_traits> // std::is_same_v, std::remove_cvref_t
#include <utility>     // std::index_sequence
#include <vector>      // std::vector

#include "ega/ga_ega2d_ops_calculus.hpp" // nabla, nabla_wdg, nabla_dot (EGA2D grid fields)
#include "ega/ga_ega3d_ops_calculus.hpp" // the same in EGA3D
#include "ga_usr_grid.hpp"               // grid_field, staggered_field, grid_integral
#include "ga_value_t.hpp"                // value_t

/////////////////////////////////////////////////////////////////////////////////////////
// Maxwell's equations on grid fields: the source-free time step.
//
// In EGA3D the electromagnetic field is ONE multivector, f = E/c + B -- the electric
// field a vector, the magnetic induction its bivector B = dual(b) -- and without sources
// the four Maxwell equations are one:
//
//     (1/c) d_t f + nabla f = 0
//
// Its grades are Gauss's law (0: nabla . E = 0), Ampere's law (1), Faraday's law (2) and
// the absence of monopoles (3: nabla ^ B = 0). Grades 1 and 2 evolve the field; grades 0
// and 3 are constraints, and the evolution keeps them, because the divergence of a curl
// vanishes, on a grid as in the continuum. In EGA2D the transverse electric field
// f = E/c + B_z e12 obeys the same equation.
//
// Two discretizations, on the fields of ga_usr_grid.hpp:
//
//     collocated   f at every node, its derivatives by central schemes of even order
//                  (4 by default), the time by the classical RK4:
//
//                      d_t f = -c <nabla f>_{1,2}
//
//     staggered    E on the edges and B on the faces (Yee's lattice, staggered_field),
//     the
//                  derivatives by staggered schemes of even order, the time by the
//                  symmetric leapfrog (kick, drift, kick)
//
//                      B -= (dt/2) nabla ^ E,   E -= c^2 dt nabla . B,   B -= (dt/2)
//                      nabla ^ E
//
//                  or by Yoshida's fourth-order composition of three such steps
//                  (time_order 4)
//
// The energy is (1/(2 mu0)) times the integral of <f rev(f)>_0 = |E/c|^2 + |B|^2;
// maxwell_energy returns it times mu0. The speed of light is an argument: the grid tier
// is run in natural units (c = 1) as often as in SI.
//
// provides:
//
// - maxwell_step(f, dt, c, order)                 one RK4 step of a collocated field
// - maxwell_step(E, B, dt, c, order, time_order)  one leapfrog (or Yoshida) step of a
//                                                 staggered pair
// - maxwell_energy(f), maxwell_energy(E, B, c)    the field energy, times mu0
//
// each in EGA2D (the transverse electric field) and EGA3D.
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::detail {

inline void maxwell_check(value_t dt, value_t c, char const* op)
{
    if (!std::isfinite(dt)) {
        throw std::invalid_argument(std::string(op) + ": the time step must be finite");
    }
    if (!(c > value_t(0.0)) || !std::isfinite(c)) {
        throw std::invalid_argument(std::string(op) +
                                    ": the speed of light must be positive and finite");
    }
}

// the classical RK4 step of d_t f = rhs(f) for a grid field
template <typename M, std::size_t D, typename Rhs>
inline void grid_rk4(grid_field<M, D>& f, value_t dt, Rhs&& rhs)
{
    auto stage = [&f](grid_field<M, D> const& k, value_t s) {
        grid_field<M, D> y = f;
        for (std::size_t lin = 0; lin < y.size(); ++lin)
            y.values()[lin] = y.values()[lin] + s * k.values()[lin];
        return y;
    };
    auto const k1 = rhs(f);
    auto const k2 = rhs(stage(k1, value_t(0.5) * dt));
    auto const k3 = rhs(stage(k2, value_t(0.5) * dt));
    auto const k4 = rhs(stage(k3, dt));
    value_t const w = dt / value_t(6.0);
    for (std::size_t lin = 0; lin < f.size(); ++lin) {
        f.values()[lin] =
            f.values()[lin] + w * (k1.values()[lin] + value_t(2.0) * k2.values()[lin] +
                                   value_t(2.0) * k3.values()[lin] + k4.values()[lin]);
    }
}

// the symmetric leapfrog of a staggered pair, or Yoshida's composition of three
template <typename E_t, typename B_t, std::size_t D>
inline void yee_step(staggered_field<E_t, D>& E, staggered_field<B_t, D>& B, value_t dt,
                     value_t c, int order, int time_order)
{
    if (time_order != 2 && time_order != 4) {
        throw std::invalid_argument(
            "maxwell_step: the time order must be 2 (leapfrog) or "
            "4 (Yoshida)");
    }
    for (std::size_t a = 0; a < D; ++a) {
        if (E.extent(a) != B.extent(a) || E.spacing(a) != B.spacing(a) ||
            E.boundary(a) != B.boundary(a)) {
            throw std::invalid_argument("maxwell_step: E and B must share one grid");
        }
    }
    auto leapfrog = [&](value_t tau) {
        auto kick = [&](value_t s) {
            auto const W = ega::nabla_wdg(E, order);
            for (std::size_t lin = 0; lin < B.size(); ++lin)
                B.values()[lin] = B.values()[lin] - s * W.values()[lin];
        };
        kick(value_t(0.5) * tau);
        auto const Dv = ega::nabla_dot(B, order);
        value_t const s = c * c * tau;
        for (std::size_t lin = 0; lin < E.size(); ++lin)
            E.values()[lin] = E.values()[lin] - s * Dv.values()[lin];
        kick(value_t(0.5) * tau);
    };
    if (time_order == 2) {
        leapfrog(dt);
        return;
    }
    // Yoshida: w1, w0, w1 with 2 w1 + w0 = 1 and 2 w1^3 + w0^3 = 0
    value_t const cr = std::cbrt(value_t(2.0));
    value_t const w1 = value_t(1.0) / (value_t(2.0) - cr);
    value_t const w0 = -cr * w1;
    leapfrog(w1 * dt);
    leapfrog(w0 * dt);
    leapfrog(w1 * dt);
}

// the box of every node of a grid, for grid_integral over the whole domain: a periodic
// axis runs to n (node n is node 0 again, so the trapezoid weights sum to the period)
template <typename T, std::size_t D, grid_placement P>
inline std::array<typename grid_field<T, D, P>::index, 2>
whole_grid(grid_field<T, D, P> const& g)
{
    typename grid_field<T, D, P>::index lo{}, hi{};
    for (std::size_t a = 0; a < D; ++a) {
        hi[a] = std::ptrdiff_t(g.extent(a)) -
                (g.boundary(a) == grid_boundary::periodic ? 0 : 1);
    }
    return {lo, hi};
}

// The first derivative along each axis of a collocated grid, as grid_derivative takes it:
// per axis and node the nonzero weights (1/h included) and the offsets of their samples,
// wrapped once across a periodic axis -- the central scheme inside and across a period,
// scheme_at's one-sided closures at a bounded end.
template <typename T, std::size_t D>
inline void collocated_rows(grid_field<T, D> const& g, int order,
                            std::array<std::vector<std::vector<double>>, D>& w,
                            std::array<std::vector<std::vector<std::ptrdiff_t>>, D>& off)
{
    std::size_t stride = 1;
    for (std::size_t a = 0; a < D; ++a) {
        std::size_t const n = g.extent(a);
        double const h = g.spacing(a);
        // a first derivative: order + 1 nodes, centered across a period or one-sided
        std::size_t const needed = std::size_t(order) + 1;
        if (order < 2 || order % 2 != 0 || n < needed) {
            throw std::invalid_argument("maxwell_step: axis " + std::to_string(a) +
                                        " has " + std::to_string(n) + " nodes, order " +
                                        std::to_string(order) + " needs " +
                                        std::to_string(needed));
        }
        w[a].assign(n, {});
        off[a].assign(n, {});
        if (g.boundary(a) == grid_boundary::periodic) {
            fd_scheme const sc = central_scheme(1, order);
            double const scale = 1.0 / h;
            std::ptrdiff_t const nn = std::ptrdiff_t(n);
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t k = 0; k < sc.nodes.size(); ++k) {
                    if (sc.weights[k] == 0.0) continue;
                    std::ptrdiff_t const j0 =
                        std::ptrdiff_t(i) + std::ptrdiff_t(sc.nodes[k]);
                    std::ptrdiff_t const j = ((j0 % nn) + nn) % nn;
                    w[a][i].push_back(scale * sc.weights[k]);
                    off[a][i].push_back((j - std::ptrdiff_t(i)) * std::ptrdiff_t(stride));
                }
            }
        }
        else {
            std::vector<double> x(n);
            for (std::size_t i = 0; i < n; ++i)
                x[i] = double(i) * h;
            for (std::size_t i = 0; i < n; ++i) {
                fd_scheme const sc = scheme_at(x, i, 1, fd_kind::explicit_fd, order);
                for (std::size_t k = 0; k < sc.nodes.size(); ++k) {
                    if (sc.weights[k] == 0.0) continue;
                    std::ptrdiff_t const j = std::ptrdiff_t(sc.node0 + k);
                    w[a][i].push_back(sc.weights[k]);
                    off[a][i].push_back((j - std::ptrdiff_t(i)) * std::ptrdiff_t(stride));
                }
            }
        }
        stride *= n;
    }
}

// The right-hand side -c <nabla f>_{1,2} of a collocated field, from the grades it needs:
// grade 1 is the lower part of e_i * d_i B (Ampere), grade 2 is e_i ^ d_i (E/c)
// (Faraday), so only the vector and the bivector part are differentiated and only those
// two products formed -- where the full product of nabla with f would also carry the
// constraint grades the step discards. Vec is the vector type, Biv the bivector part
// (the pseudoscalar e12 in 2D), get_v / get_b read them from a multivector.
template <typename M, std::size_t D, typename Vec, typename Biv, typename Basis>
inline grid_field<M, D> graded_maxwell_rhs(grid_field<M, D> const& g, value_t c,
                                           int order, Basis&& basis)
{
    using namespace hd::ga::ega; // the products: the types live in hd::ga, not in ega
    std::array<std::vector<std::vector<double>>, D> w;
    std::array<std::vector<std::vector<std::ptrdiff_t>>, D> off;
    collocated_rows(g, order, w, off);
    using BV = grid_blades<Vec>;
    using BB = grid_blades<Biv>;
    grid_field<M, D> out = grid_like<M>(g);
    auto const& in = g.values();
    auto& res = out.values();
    std::array<std::size_t, D> k{};
    for (std::size_t lin = 0; lin < in.size(); ++lin) {
        Vec gv{};
        Biv gb{};
        for (std::size_t a = 0; a < D; ++a) {
            std::vector<double> const& wt = w[a][k[a]];
            std::vector<std::ptrdiff_t> const& ot = off[a][k[a]];
            Vec dv{};
            Biv db{};
            [&]<std::size_t... C>(std::index_sequence<C...>) {
                auto one_v = [&](auto cc) {
                    constexpr std::size_t comp = decltype(cc)::value;
                    double acc = 0.0;
                    for (std::size_t q = 0; q < wt.size(); ++q) {
                        acc =
                            acc +
                            wt[q] * double(BV::get(
                                        gr1(in[std::size_t(std::ptrdiff_t(lin) + ot[q])]),
                                        comp));
                    }
                    BV::set(dv, comp, value_t(acc));
                };
                (one_v(std::integral_constant<std::size_t, C>{}), ...);
            }(std::make_index_sequence<BV::axes.size()>{});
            [&]<std::size_t... C>(std::index_sequence<C...>) {
                auto one_b = [&](auto cc) {
                    constexpr std::size_t comp = decltype(cc)::value;
                    double acc = 0.0;
                    for (std::size_t q = 0; q < wt.size(); ++q) {
                        acc =
                            acc +
                            wt[q] * double(BB::get(
                                        gr2(in[std::size_t(std::ptrdiff_t(lin) + ot[q])]),
                                        comp));
                    }
                    BB::set(db, comp, value_t(acc));
                };
                (one_b(std::integral_constant<std::size_t, C>{}), ...);
            }(std::make_index_sequence<BB::axes.size()>{});
            Vec const e = basis(int(a));
            auto const lower = e * db; // grade 1 and 3 in 3D, a vector in 2D
            if constexpr (std::is_same_v<std::remove_cvref_t<decltype(lower)>, Vec>) {
                gv = gv + lower;
            }
            else {
                gv = gv + gr1(lower);
            }
            gb = gb + wdg(e, dv);
        }
        res[lin] = -c * (M(gv) + M(gb));
        for (std::size_t a = 0; a < D; ++a) { // the next node, axis 0 fastest
            if (++k[a] < g.extent(a)) break;
            k[a] = 0;
        }
    }
    return out;
}

} // namespace hd::ga::detail

namespace hd::ga::ega {

////////////////////////////////////////////////////////////////////////////////
// collocated: f at every node, RK4
////////////////////////////////////////////////////////////////////////////////

inline void maxwell_step(grid_field<MVec3d<value_t>, 3>& f, value_t dt, value_t c,
                         int order = 4)
{
    detail::maxwell_check(dt, c, "maxwell_step");
    detail::grid_rk4(f, dt, [c, order](grid_field<MVec3d<value_t>, 3> const& g) {
        return detail::graded_maxwell_rhs<MVec3d<value_t>, 3, Vec3d<value_t>,
                                          BiVec3d<value_t>>(
            g, c, order, [](int i) { return detail::ega3d_basis<value_t>(i); });
    });
}

inline void maxwell_step(grid_field<MVec2d<value_t>, 2>& f, value_t dt, value_t c,
                         int order = 4)
{
    detail::maxwell_check(dt, c, "maxwell_step");
    detail::grid_rk4(f, dt, [c, order](grid_field<MVec2d<value_t>, 2> const& g) {
        return detail::graded_maxwell_rhs<MVec2d<value_t>, 2, Vec2d<value_t>,
                                          PScalar2d<value_t>>(
            g, c, order, [](int i) { return detail::ega2d_basis<value_t>(i); });
    });
}

// the energy, times mu0: (1/2) integral <f rev(f)>_0 dV over the whole grid (the
// trapezoid rule; across a periodic axis the plain sum over one period)
inline value_t maxwell_energy(grid_field<MVec3d<value_t>, 3> const& f)
{
    auto const u =
        grid_map(f, [](MVec3d<value_t> const& m) { return value_t(nrm_sq(m)); });
    auto const box = detail::whole_grid(u);
    return value_t(0.5) * grid_integral(u, box[0], box[1], 2);
}

inline value_t maxwell_energy(grid_field<MVec2d<value_t>, 2> const& f)
{
    auto const u =
        grid_map(f, [](MVec2d<value_t> const& m) { return value_t(nrm_sq(m)); });
    auto const box = detail::whole_grid(u);
    return value_t(0.5) * grid_integral(u, box[0], box[1], 2);
}

////////////////////////////////////////////////////////////////////////////////
// staggered: E on the edges, B on the faces, the leapfrog
////////////////////////////////////////////////////////////////////////////////

inline void maxwell_step(staggered_field<Vec3d<value_t>, 3>& E,
                         staggered_field<BiVec3d<value_t>, 3>& B, value_t dt, value_t c,
                         int order = 2, int time_order = 2)
{
    detail::maxwell_check(dt, c, "maxwell_step");
    detail::yee_step(E, B, dt, c, order, time_order);
}

inline void maxwell_step(staggered_field<Vec2d<value_t>, 2>& E,
                         staggered_field<PScalar2d<value_t>, 2>& B, value_t dt, value_t c,
                         int order = 2, int time_order = 2)
{
    detail::maxwell_check(dt, c, "maxwell_step");
    detail::yee_step(E, B, dt, c, order, time_order);
}

// the energy, times mu0: (1/2) sum (|E/c|^2 + |B|^2) over every component at its own
// position, each standing for one cell (a component past the end of a bounded axis is
// zero and counts nothing)
template <typename E_t, typename B_t, std::size_t D>
inline value_t maxwell_energy(staggered_field<E_t, D> const& E,
                              staggered_field<B_t, D> const& B, value_t c)
{
    detail::maxwell_check(value_t(0.0), c, "maxwell_energy");
    value_t cell = 1.0;
    for (std::size_t a = 0; a < D; ++a)
        cell *= E.spacing(a);
    value_t sum = 0.0;
    for (std::size_t lin = 0; lin < E.size(); ++lin) {
        sum +=
            value_t(nrm_sq(E.values()[lin])) / (c * c) + value_t(nrm_sq(B.values()[lin]));
    }
    return value_t(0.5) * cell * sum;
}

} // namespace hd::ga::ega
