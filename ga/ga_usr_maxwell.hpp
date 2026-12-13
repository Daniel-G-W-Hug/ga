#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <array>     // std::array (whole_grid, the rows)
#include <cmath>     // std::cbrt, std::isfinite
#include <cstddef>   // std::size_t
#include <stdexcept> // std::invalid_argument
#include <string>    // std::to_string (the refusal messages)
#include <utility>   // std::pair (the workspace)
#include <vector>    // std::vector (the workspace)

#include "ega/ga_ega2d_ops_calculus.hpp" // ega2d_basis_wdg / _lower (the EGA2D products)
#include "ega/ga_ega3d_ops_calculus.hpp" // the same in EGA3D
#include "ga_usr_grid.hpp"               // grid_field, staggered_field, axis_sweep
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
// The steps hold f by its grades, E and B, each in a grid field of its own type, so no
// zero grade is stored or computed. Grade 1 of the equation moves E, grade 2 moves B:
//
//     d_t E = -c^2 <nabla B>_1 = -c^2 sum_i <e_i d_i B>_1
//     d_t B = -nabla ^ E       = -sum_i e_i ^ d_i E
//
// Two discretizations, on the fields of ga_usr_grid.hpp:
//
//     collocated   E and B at every node, the derivatives by central schemes of even
//                  order (4 by default), the time by the classical RK4
//
//     staggered    E on the edges and B on the faces (Yee's lattice, staggered_field),
//                  the derivatives by staggered schemes of even order, the time by the
//                  symmetric leapfrog (kick, drift, kick)
//
//                      B -= (dt/2) nabla ^ E
//                      E -= c^2 dt nabla . B
//                      B -= (dt/2) nabla ^ E
//
//                  or by Yoshida's fourth-order composition of three such steps
//                  (time_order 4)
//
// Each sum over the axes is one sweep over the grid (detail::axis_sweep): per node and
// axis it differentiates only the components the product with e_i takes, and applies
// that product as the signed permutation it is, read off the library's own product at
// compile time; the sweep's sum goes straight into the update, so no derivative grid is
// stored. The collocated RK4 runs each stage as one sweep for both grades (E's and B's
// neighbours read in one pass), the stage's input, the sum of the rates and the update
// fused; its work arrays (the difference rows, the sum of the rates and two stage inputs,
// E and B together per node) live in a maxwell_workspace the caller may keep between
// steps. Measured against hand-written classical code of the same schemes
// (ga_bench_maxwell_grid): the staggered step as fast as the GA loop of the classical
// update, the collocated one within 1.0 - 1.4x of the classical order-4 kernel on grids
// of 60 - 128 nodes per axis.
//
// The energy is (1/(2 mu0)) times the integral of <f rev(f)>_0 = |E/c|^2 + |B|^2;
// maxwell_energy returns it times mu0. The speed of light is an argument: the grid tier
// is run in natural units (c = 1) as often as in SI.
//
// provides:
//
// - maxwell_workspace{2,3}d                       the work arrays of the collocated step
// - maxwell_step(E, B, dt, c, order[, work])      one RK4 step of a collocated pair
// - maxwell_step(E, B, dt, c, order, time_order)  one leapfrog (or Yoshida) step of a
//                                                 staggered pair
// - maxwell_energy(E, B, c)                       the field energy, times mu0
//
// each in EGA2D (the transverse electric field) and EGA3D.
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::ega {

// The work arrays of the collocated maxwell_step: the first-derivative rows of every
// axis, the sum of the stage rates and two stage inputs. Each holds E and B together per
// node, so a stage reads its input as one stream (kept apart, the two arrays' neighbours
// fell into the same cache sets on grids of 64 or 128 nodes per axis: 2x slower there). A
// step fills it on first use and again whenever the grid or the order change, so a run
// that keeps it allocates them once; it holds no state of the field between steps.
template <typename E_t, typename B_t, std::size_t D> struct maxwell_workspace {
    std::array<std::size_t, D> n{};
    std::array<value_t, D> h{};
    std::array<grid_boundary, D> boundary{};
    int order{0};
    std::array<detail::axis_rows, D> rows;
    std::vector<std::pair<E_t, B_t>> k, y1, y2; // the rate sum, the two stage inputs
};

using maxwell_workspace3d = maxwell_workspace<Vec3d<value_t>, BiVec3d<value_t>, 3>;
using maxwell_workspace2d = maxwell_workspace<Vec2d<value_t>, PScalar2d<value_t>, 2>;

} // namespace hd::ga::ega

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

template <typename E_t, typename B_t, std::size_t D, grid_placement P>
inline void maxwell_same_grid(grid_field<E_t, D, P> const& E,
                              grid_field<B_t, D, P> const& B, char const* op)
{
    for (std::size_t a = 0; a < D; ++a) {
        if (E.extent(a) != B.extent(a) || E.spacing(a) != B.spacing(a) ||
            E.boundary(a) != B.boundary(a)) {
            throw std::invalid_argument(std::string(op) +
                                        ": E and B must share one grid");
        }
    }
}

// the workspace for E's grid and the order: kept if it was made for them, else rebuilt
template <typename E_t, typename B_t, std::size_t D>
inline void maxwell_prepare(ega::maxwell_workspace<E_t, B_t, D>& ws,
                            grid_field<E_t, D> const& E, int order)
{
    bool same = (ws.order == order) && (ws.k.size() == E.size());
    for (std::size_t a = 0; a < D && same; ++a) {
        same = ws.n[a] == E.extent(a) && ws.h[a] == E.spacing(a) &&
               ws.boundary[a] == E.boundary(a);
    }
    if (same) return;
    std::size_t stride = 1;
    for (std::size_t a = 0; a < D; ++a) {
        std::size_t const n = E.extent(a);
        // a first derivative: order + 1 nodes, centered across a period or one-sided
        std::size_t const needed = std::size_t(order) + 1;
        if (order < 2 || order % 2 != 0 || n < needed) {
            throw std::invalid_argument("maxwell_step: axis " + std::to_string(a) +
                                        " has " + std::to_string(n) + " nodes, order " +
                                        std::to_string(order) + " needs " +
                                        std::to_string(needed));
        }
        ws.rows[a] = node_axis_rows(n, E.boundary(a), 1, order, E.spacing(a), stride);
        stride *= n;
        ws.n[a] = n;
        ws.h[a] = E.spacing(a);
        ws.boundary[a] = E.boundary(a);
    }
    ws.k.assign(E.size(), {});
    ws.y1.assign(E.size(), {});
    ws.y2.assign(E.size(), {});
    ws.order = order;
}

// The classical RK4 step of the collocated pair, d_t E = s_E g_E with g_E the sum over
// the axes of the lower grade of e_i * d_i B (OpL) and s_E = -c^2, d_t B = s_B g_B with
// g_B the sum of e_i ^ d_i E (OpW) and s_B = -1. Each stage is one sweep that gives both
// sums (axis_sweep_pair), and its finish fuses what the textbook form does in separate
// passes: the stage's rate goes into the sum K = g_1 + 2 g_2 + 2 g_3 and into the next
// stage's input X + a s g, and the last stage's into X + (dt/6) s (K + g_4) -- the same
// step, since the rate is linear in g. The stage inputs alternate between two arrays, as
// a stage reads its input's neighbours while it writes the next one.
template <typename OpW, typename OpL, typename E_t, typename B_t, std::size_t D>
inline void collocated_rk4(grid_field<E_t, D>& E, grid_field<B_t, D>& B, value_t dt,
                           value_t c, int order, ega::maxwell_workspace<E_t, B_t, D>& ws)
{
    using P = std::pair<E_t, B_t>;
    maxwell_same_grid(E, B, "maxwell_step");
    maxwell_prepare(ws, E, order);
    auto const& rows = ws.rows;
    E_t* e = E.values().data();
    B_t* b = B.values().data();
    P* k = ws.k.data();
    P* y1 = ws.y1.data();
    P* y2 = ws.y2.data();

    value_t const se = -c * c, sb = value_t(-1.0);
    value_t const half = value_t(0.5) * dt, sixth = dt / value_t(6.0);
    value_t const two = value_t(2.0);
    value_t const e_half = half * se, e_full = dt * se, e_last = sixth * se;
    value_t const b_half = half * sb, b_full = dt * sb, b_last = sixth * sb;

    // one sweep per stage: from the stage's input the sums g_E (the lower grade of
    // e_i * d_i B, from B's samples) and g_B (e_i ^ d_i E, from E's), handed to the
    // update
    auto stage = [&](auto in_b, auto in_e, auto&& update) {
        axis_sweep_pair<true, E_t, OpL, false, B_t, OpW>(E, in_b, in_e, rows, update);
    };
    stage(field_source(b), field_source(e), // from (E, B)
          [=](std::size_t i, E_t const& ge, B_t const& gb) HD_GA_GRID_INLINE_LAMBDA {
              k[i].first = ge;
              y1[i].first = e[i] + e_half * ge;
              k[i].second = gb;
              y1[i].second = b[i] + b_half * gb;
          });
    stage(pair_second(y1), pair_first(y1),
          [=](std::size_t i, E_t const& ge, B_t const& gb) HD_GA_GRID_INLINE_LAMBDA {
              k[i].first = k[i].first + two * ge;
              y2[i].first = e[i] + e_half * ge;
              k[i].second = k[i].second + two * gb;
              y2[i].second = b[i] + b_half * gb;
          });
    // the third stage's input goes where the first one's was
    stage(pair_second(y2), pair_first(y2),
          [=](std::size_t i, E_t const& ge, B_t const& gb) HD_GA_GRID_INLINE_LAMBDA {
              k[i].first = k[i].first + two * ge;
              y1[i].first = e[i] + e_full * ge;
              k[i].second = k[i].second + two * gb;
              y1[i].second = b[i] + b_full * gb;
          });
    // the last stage, into the field: it reads only the inputs, never E or B themselves
    stage(pair_second(y1), pair_first(y1),
          [=](std::size_t i, E_t const& ge, B_t const& gb) HD_GA_GRID_INLINE_LAMBDA {
              e[i] = e[i] + e_last * (k[i].first + ge);
              b[i] = b[i] + b_last * (k[i].second + gb);
          });
}

// The symmetric leapfrog of a staggered pair, or Yoshida's composition of three: each
// kick and drift one sweep, its sum subtracted in place (the sweep reads one grade and
// writes the other).
template <typename OpW, typename OpL, typename E_t, typename B_t, std::size_t D>
inline void yee_step(staggered_field<E_t, D>& E, staggered_field<B_t, D>& B, value_t dt,
                     value_t c, int order, int time_order)
{
    if (time_order != 2 && time_order != 4) {
        throw std::invalid_argument(
            "maxwell_step: the time order must be 2 (leapfrog) or "
            "4 (Yoshida)");
    }
    maxwell_same_grid(E, B, "maxwell_step");
    // E's components are differentiated along the axes their blades do not span, B's
    // along those they do
    auto const rows_e = stagger_rows_all(E, false, order);
    auto const rows_b = stagger_rows_all(B, true, order);
    E_t* e = E.values().data();
    B_t* b = B.values().data();
    auto leapfrog = [&](value_t tau) {
        auto kick = [&](value_t s) {
            axis_sweep<false, B_t, OpW>(
                E, rows_e, [b, s](std::size_t i, B_t const& g) HD_GA_GRID_INLINE_LAMBDA {
                    b[i] = b[i] - s * g;
                });
        };
        kick(value_t(0.5) * tau);
        value_t const s = c * c * tau;
        axis_sweep<true, E_t, OpL>(B, rows_b,
                                   [e, s](std::size_t i, E_t const& g)
                                       HD_GA_GRID_INLINE_LAMBDA { e[i] = e[i] - s * g; });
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

} // namespace hd::ga::detail

namespace hd::ga::ega {

////////////////////////////////////////////////////////////////////////////////
// collocated: E and B at every node, RK4
////////////////////////////////////////////////////////////////////////////////

inline void maxwell_step(grid_field<Vec3d<value_t>, 3>& E,
                         grid_field<BiVec3d<value_t>, 3>& B, value_t dt, value_t c,
                         int order, maxwell_workspace3d& work)
{
    detail::maxwell_check(dt, c, "maxwell_step");
    detail::collocated_rk4<detail::ega3d_basis_wdg, detail::ega3d_basis_lower>(
        E, B, dt, c, order, work);
}

inline void maxwell_step(grid_field<Vec3d<value_t>, 3>& E,
                         grid_field<BiVec3d<value_t>, 3>& B, value_t dt, value_t c,
                         int order = 4)
{
    maxwell_workspace3d work;
    maxwell_step(E, B, dt, c, order, work);
}

inline void maxwell_step(grid_field<Vec2d<value_t>, 2>& E,
                         grid_field<PScalar2d<value_t>, 2>& B, value_t dt, value_t c,
                         int order, maxwell_workspace2d& work)
{
    detail::maxwell_check(dt, c, "maxwell_step");
    detail::collocated_rk4<detail::ega2d_basis_wdg, detail::ega2d_basis_lower>(
        E, B, dt, c, order, work);
}

inline void maxwell_step(grid_field<Vec2d<value_t>, 2>& E,
                         grid_field<PScalar2d<value_t>, 2>& B, value_t dt, value_t c,
                         int order = 4)
{
    maxwell_workspace2d work;
    maxwell_step(E, B, dt, c, order, work);
}

// the energy, times mu0: (1/2) integral (|E/c|^2 + |B|^2) dV over the whole grid (the
// trapezoid rule; across a periodic axis the plain sum over one period)
template <typename E_t, typename B_t, std::size_t D>
inline value_t maxwell_energy(grid_field<E_t, D> const& E, grid_field<B_t, D> const& B,
                              value_t c)
{
    detail::maxwell_check(value_t(0.0), c, "maxwell_energy");
    detail::maxwell_same_grid(E, B, "maxwell_energy");
    grid_field<value_t, D> u = grid_like<value_t>(E);
    value_t const cc = c * c;
    for (std::size_t lin = 0; lin < E.size(); ++lin) {
        u.values()[lin] =
            value_t(nrm_sq(E.values()[lin])) / cc + value_t(nrm_sq(B.values()[lin]));
    }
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
    detail::yee_step<detail::ega3d_basis_wdg, detail::ega3d_basis_lower>(
        E, B, dt, c, order, time_order);
}

inline void maxwell_step(staggered_field<Vec2d<value_t>, 2>& E,
                         staggered_field<PScalar2d<value_t>, 2>& B, value_t dt, value_t c,
                         int order = 2, int time_order = 2)
{
    detail::maxwell_check(dt, c, "maxwell_step");
    detail::yee_step<detail::ega2d_basis_wdg, detail::ega2d_basis_lower>(
        E, B, dt, c, order, time_order);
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
