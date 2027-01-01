#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm>   // std::max, std::min (the stability limit)
#include <array>       // std::array (whole_grid, the rows)
#include <cmath>       // std::cbrt, std::isfinite
#include <cstddef>     // std::size_t
#include <limits>      // std::numeric_limits (the stability limit's slack)
#include <numbers>     // std::numbers::pi (the stability limit)
#include <stdexcept>   // std::invalid_argument
#include <string>      // std::to_string (the refusal messages)
#include <type_traits> // std::is_same_v, std::remove_cvref_t (a step with a source)
#include <utility>     // std::pair (the workspace)
#include <vector>      // std::vector (the workspace)

#include "ega/ga_ega2d_ops_calculus.hpp" // ega2d_basis_wdg / _lower (the EGA2D products)
#include "ega/ga_ega3d_ops_calculus.hpp" // the same in EGA3D
#include "ga_usr_fd.hpp"                 // central_scheme, staggered_scheme (the limit)
#include "ga_usr_grid.hpp"               // grid_field, staggered_field, axis_sweep
#include "ga_value_t.hpp"                // value_t

/////////////////////////////////////////////////////////////////////////////////////////
// Maxwell's equations on grid fields: the time step, without and with a source.
//
// In EGA3D the electromagnetic field is ONE multivector, f = E/c + B -- the electric
// field a vector, the magnetic induction its bivector B = dual(b) -- and without sources
// the four Maxwell equations are one:
//
//     (1/c) d_t f + nabla f = 0
//
// Its grades are Gauss's law (0: nabla . E = 0), Ampere's law (1), Faraday's law (2) and
// the absence of monopoles (3: nabla_^ B = 0). Grades 1 and 2 evolve the field; grades 0
// and 3 are constraints, and the evolution keeps them, because the divergence of a curl
// vanishes, on a grid as in the continuum. In EGA2D the transverse electric field
// f = E/c + B_z e12 obeys the same equation.
//
// The steps hold f by its grades, E and B, each in a grid field of its own type, so no
// zero grade is stored or computed. Grade 1 of the equation moves E, grade 2 moves B:
//
//     d_t E = -c^2 <nabla B>_1 = -c^2 sum_i <e_i d_i B>_1
//     d_t B = -nabla_^ E       = -sum_i e_i ^ d_i E
//
// A SOURCE. With a charge density rho and a current density J the equation reads
//
//     (1/c) d_t f + nabla f = mu0 (c rho - J)
//
// Grade 1 takes the current, d_t E = -c^2 (<nabla B>_1 + mu0 J); grade 0 is Gauss's law,
// nabla . E = rho / eps0, and needs no term of its own: since the divergence of the curl
// part vanishes, a step changes the grid's nabla . E (with the step's own derivatives,
// nabla_contract of the same order) by exactly -c^2 times the integrator's quadrature of
// nabla . (mu0 J) over the step. That is the discrete continuity equation, d_t rho +
// nabla . J = 0 with eps0 nabla . E as the grid's charge: the charge a current carries
// in or out is conserved by the step to rounding, and Gauss's law holds as long as it
// held at the start. A source is a callable, source(t, J), that sets the field J -- E's
// grid, E's type and placement -- to mu0 J at the time t; RK4 asks for t, t + dt/2 (once
// for both middle stages) and t + dt, the leapfrog for each drift's midpoint. The
// magnetic field takes no source (no monopoles).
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
//                      B -= (dt/2) nabla_^ E
//                      E -= c^2 dt <nabla B>_1
//                      B -= (dt/2) nabla_^ E
//
//                  or by Yoshida's fourth-order composition of three such steps
//                  (time_order 4)
//
// BOUNDARIES are set per axis by the grid the fields live on -- the boundary kinds a
// grid_field is built with (ga_usr_grid.hpp) -- and nowhere else: E, B and a source share
// one grid, and a step reads the kinds from E. A waveguide along z, walls in x and y:
//
//     grid_field<vec3d, 3> E({nx, ny, nz}, {hx, hy, hz}, origin,
//                            {grid_boundary::conducting, grid_boundary::conducting,
//                             grid_boundary::periodic});
//     auto B = grid_like<bivec3d>(E);        // the same grid, so the same walls
//
// (a staggered_field<vec3d, 3> takes the same arguments). A step takes two of the
// grid's three kinds:
//
//     periodic     the field repeats with the period n h -- no boundary at all
//
//     conducting   a perfect electric conductor through the axis's first and last node:
//                  no tangential E and no normal b on the walls, e_a ^ f = 0. Past a
//                  wall the field continues as its image, so every derivative is the
//                  centered scheme up to the wall, and the step IS the periodic step on
//                  the domain doubled by the mirror: its energy, its constraints and its
//                  order are those of the periodic step. A step sets the wall components
//                  to zero before its first update -- after the source's first values,
//                  so a refused source leaves the field untouched -- and a source's
//                  current along the wall too; its derivatives keep them zero.
//
//     bounded      REFUSED by the steps (std::invalid_argument, before they write
//                  anything). The field would end at the first and last node, nothing
//                  imposed and nothing absorbed, the derivatives there one-sided
//                  closures -- and those are not stable under these steps: a pulse that
//                  reaches such an end grows without bound, on 32 nodes past 10^6 times
//                  its start energy after 8.4 (order 4) and 1.6 (order 6) crossing times
//                  of the axis, collocated, and after 5.5 staggered at order 4, the same
//                  at dt = h/(2c), h/(4c) and h/(8c) -- the closures, not the time step.
//                  At order 2 the energy stays bounded, but on the staggered layout it
//                  rises (to 1.75 times its start within 40 crossings), so no order is
//                  taken. The operators of
//                  ga_usr_grid.hpp and maxwell_energy still take a bounded axis.
//
// An absorbing boundary (a perfectly matched layer) is not provided.
//
// THE TIME STEP is bounded by the scheme's stability limit, c dt sqrt(sum_a (K / h_a)^2)
// <= Lambda (detail, "THE STABILITY LIMIT"): on equal spacings h, in units of h / c,
//
//                           2D     3D
//     collocated 2 + RK4    2.00   1.63
//     collocated 4 + RK4    1.46   1.19
//     collocated 6 + RK4    1.26   1.03
//     staggered 2, leapfrog 0.707  0.577    (Yee's limit)
//     staggered 4, leapfrog 0.606  0.495
//     staggered 2, Yoshida  0.556  0.454
//     staggered 4, Yoshida  0.477  0.389
//
// maxwell_max_dt gives it for any grid, and a step above it is refused before it writes
// anything: above the limit the mode where every axis takes its largest wavenumber grows
// at every step (measured on grids of noise, the staggered limits to three digits).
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
// update, the collocated one within 1.0 - 1.55x of the classical order-4 kernel on grids
// of 60 - 128 nodes per axis -- with clang on arm64, GCC and clang on x86-64 and MSVC
// (whose code needs every loop over a value's components written as a fold, see
// detail::add_sample).
//
// The energy is (1/(2 mu0)) times the integral of <f rev(f)>_0 = |E/c|^2 + |B|^2;
// maxwell_energy returns it times mu0. The speed of light is an argument: the grid tier
// is run in natural units (c = 1) as often as in SI.
//
// provides:
//
// - maxwell_workspace{2,3}d                       the work arrays of the collocated step
// - maxwell_step(E, B, dt, c, order[, work])      one RK4 step of a collocated pair
// - maxwell_step(E, B, dt, c, order, work, source, t)  the same with a source from t
// - maxwell_step(E, B, dt, c, order, time_order)  one leapfrog (or Yoshida) step of a
//                                                 staggered pair
// - maxwell_step(E, B, dt, c, order, time_order, source, t)  the same with a source
// - maxwell_energy(E, B, c)                       the field energy, times mu0
// - maxwell_max_dt(E, c, order[, time_order])    the largest stable time step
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
    std::array<axis_boundary, D> boundary{};
    int order{0};
    std::array<detail::axis_rows, D> rows;     // for components spanning the axis
    std::array<detail::axis_rows, D> rows_odd; // for the others (differ at a wall only)
    bool walls{false};                         // a conducting axis
    double kbound{0.0}; // sqrt(sum_a (K / h_a)^2), K the scheme's largest wavenumber
    std::vector<std::pair<E_t, B_t>> k, y1, y2; // the rate sum, the two stage inputs
    std::vector<grid_field<E_t, D>> j;          // a source's values (sourced steps only)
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

// a step's axes are periodic or conducting: an open (bounded) end differentiates
// one-sidedly, and those closures make both steps unstable -- measured above order 2, a
// pulse that reaches the end grows without bound after the same physical time at every
// dt; at order 2 the energy stays bounded, but on the staggered layout it rises (to 1.75
// times its start within 40 crossings). A dirichlet or neumann end prescribes the same
// value or normal derivative on every component, which is not the condition of a wall
// in Maxwell's equations (the conducting wall prescribes the tangential E and the normal
// b, and with them the normal derivatives of the rest). Refused before the step writes
// anything.
template <typename T, std::size_t D, grid_placement P>
inline void maxwell_no_open_axis(grid_field<T, D, P> const& E, char const* op)
{
    for (std::size_t a = 0; a < D; ++a) {
        axis_boundary const b = E.boundary(a);
        if (b.has(grid_boundary::bounded)) {
            throw std::invalid_argument(
                std::string(op) + ": axis " + std::to_string(a) +
                " is bounded (an open end), which the step cannot keep stable -- "
                "make it periodic or conducting");
        }
        if (b.has(grid_boundary::dirichlet) || b.has(grid_boundary::neumann)) {
            throw std::invalid_argument(std::string(op) + ": axis " + std::to_string(a) +
                                        " has a dirichlet or neumann end, which is not "
                                        "a wall of Maxwell's equations -- make it "
                                        "periodic or conducting");
        }
    }
}

// THE STABILITY LIMIT. On a periodic grid a field mode of wavenumber k moves with the
// frequency c |kt|, kt the wavenumber the spatial scheme sees: along axis a, kt_a h_a =
// sum_j w_j exp(i theta x_j) for the scheme's weights w_j at the offsets x_j and theta =
// k_a h_a. A time integrator follows such a mode stably while c |kt| dt stays inside its
// stability interval on the imaginary axis, which ends at Lambda: 2 sqrt 2 for RK4, 2 for
// the leapfrog, 1.5734 for Yoshida's composition of three leapfrogs. With K the largest
// |kt_a h_a| over 0 <= theta <= pi the step is therefore stable for
//
//     c |dt| sqrt(sum_a (K / h_a)^2) <= Lambda ,
//
// and above it the mode where every axis takes its K grows at every step. K is 1, 1.3722
// and 1.5860 for the central first derivative of order 2, 4, 6 (taken inside the band)
// and the sum of the absolute weights, 2, 7/3 and 2.4833, for the staggered one (taken at
// theta = pi). Between conducting walls the step is the periodic one on the doubled
// domain, the same bound. On a grid of few nodes the worst wavenumber may not exist, so
// the bound can be slightly conservative; measured on 24^2 and 12^3 grids of noise, the
// staggered limits agree to three digits.

// the largest |kt h| of a first-derivative scheme over the band, sampled and refined
inline double max_modified_wavenumber(fd_scheme const& s)
{
    auto at = [&s](double th) {
        double re = 0.0, im = 0.0;
        for (std::size_t j = 0; j < s.nodes.size(); ++j) {
            re += s.weights[j] * std::cos(th * s.nodes[j]);
            im += s.weights[j] * std::sin(th * s.nodes[j]);
        }
        return std::sqrt(re * re + im * im);
    };
    double const pi_d = std::numbers::pi;
    int const n = 512;
    int best = 0;
    double best_v = 0.0;
    for (int i = 0; i <= n; ++i) {
        double const v = at(pi_d * i / n);
        if (v > best_v) {
            best_v = v;
            best = i;
        }
    }
    // golden section around the best sample
    double a = pi_d * std::max(best - 1, 0) / n, b = pi_d * std::min(best + 1, n) / n;
    double const g = 0.5 * (std::sqrt(5.0) - 1.0);
    for (int it = 0; it < 60; ++it) {
        double const x1 = b - g * (b - a), x2 = a + g * (b - a);
        if (at(x1) < at(x2)) a = x1;
        else b = x2;
    }
    return std::max(best_v, at(0.5 * (a + b)));
}

// K of the scheme a step uses: the central first derivative of the given order (the
// collocated step), or the staggered one, whose response peaks at theta = pi where its
// terms add: the sum of the absolute weights
inline double maxwell_wavenumber_bound(int order, bool staggered)
{
    if (!staggered) return max_modified_wavenumber(central_scheme(1, order));
    fd_scheme const s = staggered_scheme(1, order);
    double k = 0.0;
    for (double const w : s.weights)
        k += std::abs(w);
    return k;
}

// the end Lambda of an integrator's stability interval on the imaginary axis: RK4 (0),
// the leapfrog (2) or Yoshida's composition (4). The composition's end is where the trace
// of its 2 x 2 step matrix for a harmonic mode, x'' = -Omega^2 x with y = Omega dt, first
// leaves [-2, 2]: found once by bisection, 1.5734
inline double maxwell_stability_interval(int time_order)
{
    if (time_order == 0) return 2.0 * std::sqrt(2.0);
    if (time_order == 2) return 2.0;
    static double const yoshida = [] {
        double const cr = std::cbrt(2.0);
        double const w1 = 1.0 / (2.0 - cr), w0 = -cr * w1;
        // one kick-drift-kick of length y, on (x, v / Omega)
        auto leap = [](double y, std::array<double, 4> const& m) {
            std::array<double, 4> r = m; // row-major 2 x 2
            auto kick = [y](std::array<double, 4> q) {
                return std::array<double, 4>{q[0], q[1], q[2] - 0.5 * y * q[0],
                                             q[3] - 0.5 * y * q[1]};
            };
            r = kick(r);
            r = {r[0] + y * r[2], r[1] + y * r[3], r[2], r[3]};
            return kick(r);
        };
        auto trace = [&](double y) {
            std::array<double, 4> m{1.0, 0.0, 0.0, 1.0};
            m = leap(w1 * y, m);
            m = leap(w0 * y, m);
            m = leap(w1 * y, m);
            return m[0] + m[3];
        };
        double lo = 0.0, hi = 0.0;
        for (double y = 1.0e-3; y < 4.0; y += 1.0e-3) {
            if (std::abs(trace(y)) > 2.0) {
                hi = y;
                lo = y - 1.0e-3;
                break;
            }
        }
        for (int it = 0; it < 80; ++it) {
            double const mid = 0.5 * (lo + hi);
            (std::abs(trace(mid)) > 2.0 ? hi : lo) = mid;
        }
        return lo;
    }();
    return yoshida;
}

// sqrt(sum_a (K / h_a)^2) of a grid
template <typename T, std::size_t D, grid_placement P>
inline double maxwell_kbound(grid_field<T, D, P> const& E, double K)
{
    double s = 0.0;
    for (std::size_t a = 0; a < D; ++a) {
        double const q = K / double(E.spacing(a));
        s += q * q;
    }
    return std::sqrt(s);
}

// a step above its stability limit is refused before it writes anything
inline void maxwell_dt_check(value_t dt, value_t c, double kbound, double lambda,
                             char const* op)
{
    // a dt equal to maxwell_max_dt is taken: the comparison allows its rounding to
    // value_t
    double const lhs = double(c) * std::abs(double(dt)) * kbound;
    double const slack = 8.0 * double(std::numeric_limits<value_t>::epsilon());
    if (lhs > lambda * (1.0 + slack)) {
        throw std::invalid_argument(
            std::string(op) + ": the time step " + std::to_string(double(dt)) +
            " exceeds the stability limit " +
            std::to_string(lambda / (double(c) * kbound)) +
            " of this grid, order and integrator (maxwell_max_dt)");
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
        // a first derivative: order + 1 nodes, centered across a period or one-sided; a
        // conducting axis holds its samples in the domain doubled by the image
        std::size_t const needed = (E.boundary(a) == grid_boundary::conducting)
                                       ? std::size_t(order / 2 + 2)
                                       : std::size_t(order) + 1;
        if (order < 2 || order % 2 != 0 || n < needed) {
            throw std::invalid_argument("maxwell_step: axis " + std::to_string(a) +
                                        " has " + std::to_string(n) + " nodes, order " +
                                        std::to_string(order) + " needs " +
                                        std::to_string(needed));
        }
        ws.rows[a] = node_axis_rows(n, E.boundary(a), 1, order, E.spacing(a), stride, 1);
        ws.rows_odd[a] =
            node_axis_rows(n, E.boundary(a), 1, order, E.spacing(a), stride, -1);
        stride *= n;
        ws.n[a] = n;
        ws.h[a] = E.spacing(a);
        ws.boundary[a] = E.boundary(a);
    }
    ws.walls = false;
    for (std::size_t a = 0; a < D; ++a)
        ws.walls = ws.walls || (E.boundary(a) == grid_boundary::conducting);
    ws.kbound = maxwell_kbound(E, maxwell_wavenumber_bound(order, false));
    ws.k.assign(E.size(), {});
    ws.y1.assign(E.size(), {});
    ws.y2.assign(E.size(), {});
    ws.order = order;
}

// a step without a source
struct no_source {};

// THE WALL CONDITION. On the walls of a conducting axis a (its first and last node) the
// components whose blade does not span the axis are zero: e_a ^ f = 0, no tangential E,
// no normal b (and no tangential current). A step sets them so before it starts -- an
// analytic field sampled on the far wall holds sin(k L) for k L = m pi, ~1e-16 and not 0
// -- and its mirrored derivatives keep them there exactly. On a staggered field these
// components sit at the axis's nodes, so the rule and the entries are the same.
template <typename T, std::size_t D, grid_placement P>
inline void maxwell_zero_walls(grid_field<T, D, P>& f)
{
    using B = grid_blades<T>;
    std::size_t stride = 1;
    for (std::size_t a = 0; a < D; ++a) {
        std::size_t const n = f.extent(a);
        if (f.boundary(a) == grid_boundary::conducting) {
            unsigned const bit = 1u << a;
            std::size_t const outer = f.size() / (stride * n);
            for (std::size_t o = 0; o < outer; ++o) {
                for (std::size_t i0 = 0; i0 < stride; ++i0) {
                    for (std::size_t wall : {std::size_t(0), n - 1}) {
                        T& v = f.values()[o * stride * n + wall * stride + i0];
                        for (std::size_t c = 0; c < B::axes.size(); ++c) {
                            if ((B::axes[c] & bit) == 0u) B::set(v, c, 0);
                        }
                    }
                }
            }
        }
        stride *= n;
    }
}

// The source's field at the time t: source(t, J) sets J -- E's grid, E's type and
// placement -- to mu0 J; a source that changes J's grid is refused.
template <typename Src, typename F>
inline auto const* maxwell_source_at(Src& source, value_t t, F& J)
{
    std::size_t const n = J.size();
    source(t, J);
    if (J.size() != n) {
        throw std::invalid_argument(
            "maxwell_step: the source must keep its field's grid");
    }
    maxwell_zero_walls(J); // a conducting wall carries no tangential current
    return J.values().data();
}

// the workspace's two source fields, made with E's geometry (the source samples their
// positions) on first use and whenever that geometry changes
template <typename E_t, typename B_t, std::size_t D>
inline void maxwell_prepare_source(ega::maxwell_workspace<E_t, B_t, D>& ws,
                                   grid_field<E_t, D> const& E)
{
    bool same = (ws.j.size() == 2);
    for (std::size_t a = 0; a < D && same; ++a) {
        same = ws.j[0].extent(a) == E.extent(a) && ws.j[0].spacing(a) == E.spacing(a) &&
               ws.j[0].origin(a) == E.origin(a) && ws.j[0].boundary(a) == E.boundary(a);
    }
    if (same) return;
    ws.j.clear();
    ws.j.push_back(grid_like<E_t>(E));
    ws.j.push_back(grid_like<E_t>(E));
}

// The updates the sweeps finish with, as function objects whose operator() is forced
// inline (a lambda cannot be on MSVC; see sweep_entries). An RK4 stage: the sum g_E (the
// source added, if any) and g_B into the rate sum and the next input, or the last one
// into the field.
template <int Stage, bool Sourced, typename E_t, typename B_t> struct rk4_update {
    E_t* e;
    B_t* b;
    std::pair<E_t, B_t>* k;
    std::pair<E_t, B_t>* y; // the next stage's input (not used by the last)
    E_t const* j;           // the source at the stage's time (Sourced only)
    value_t ce, cb, two;    // the stage's coefficients of g_E and g_B

    // the grade-1 part: E's rate sum and next input, or E itself
    HD_GA_GRID_FORCE_INLINE void on_e(std::size_t i, E_t const& g) const
    {
        E_t ge = g;
        if constexpr (Sourced) ge = E_t(g + j[i]);
        if constexpr (Stage == 1) {
            k[i].first = ge;
            y[i].first = e[i] + ce * ge;
        }
        else if constexpr (Stage == 2 || Stage == 3) {
            k[i].first = k[i].first + two * ge;
            y[i].first = e[i] + ce * ge;
        }
        else {
            e[i] = e[i] + ce * (k[i].first + ge);
        }
    }

    // the grade-2 part, the same for B
    HD_GA_GRID_FORCE_INLINE void on_b(std::size_t i, B_t const& gb) const
    {
        if constexpr (Stage == 1) {
            k[i].second = gb;
            y[i].second = b[i] + cb * gb;
        }
        else if constexpr (Stage == 2 || Stage == 3) {
            k[i].second = k[i].second + two * gb;
            y[i].second = b[i] + cb * gb;
        }
        else {
            b[i] = b[i] + cb * (k[i].second + gb);
        }
    }

    HD_GA_GRID_FORCE_INLINE void operator()(std::size_t i, E_t const& g,
                                            B_t const& gb) const
    {
        on_e(i, g);
        on_b(i, gb);
    }
};

// one grade's half of an RK4 update, for a sweep over that grade alone
template <typename U> struct rk4_update_e {
    U const* u;
    template <typename X>
    HD_GA_GRID_FORCE_INLINE void operator()(std::size_t i, X const& g) const
    {
        u->on_e(i, g);
    }
};

template <typename U> struct rk4_update_b {
    U const* u;
    template <typename X>
    HD_GA_GRID_FORCE_INLINE void operator()(std::size_t i, X const& g) const
    {
        u->on_b(i, g);
    }
};

// a leapfrog's kick (x -= s g) or drift (with a source x -= s (g + j))
template <bool Sourced, typename X> struct leap_update {
    X* x;
    X const* j;
    value_t s;

    HD_GA_GRID_FORCE_INLINE void operator()(std::size_t i, X const& g) const
    {
        if constexpr (Sourced) {
            x[i] = x[i] - s * (g + j[i]);
        }
        else {
            x[i] = x[i] - s * g;
        }
    }
};

// The classical RK4 step of the collocated pair, d_t E = s_E g_E with g_E the sum over
// the axes of the lower grade of e_i * d_i B (OpL) and s_E = -c^2, d_t B = s_B g_B with
// g_B the sum of e_i ^ d_i E (OpW) and s_B = -1. Each stage is one sweep that gives both
// sums (axis_sweep_pair), and its finish fuses what the textbook form does in separate
// passes: the stage's rate goes into the sum K = g_1 + 2 g_2 + 2 g_3 and into the next
// stage's input X + a s g, and the last stage's into X + (dt/6) s (K + g_4) -- the same
// step, since the rate is linear in g. The stage inputs alternate between two arrays, as
// a stage reads its input's neighbours while it writes the next one.
//
// With a source the sum g_E takes mu0 J at the stage's time (t, t + dt/2 twice, t + dt;
// the middle one evaluated once): d_t E = -c^2 (<nabla B>_1 + mu0 J).
template <typename OpW, typename OpL, typename E_t, typename B_t, std::size_t D,
          typename Src = no_source>
inline void collocated_rk4(grid_field<E_t, D>& E, grid_field<B_t, D>& B, value_t dt,
                           value_t c, int order, ega::maxwell_workspace<E_t, B_t, D>& ws,
                           Src&& source = {}, value_t t = 0.0)
{
    using P = std::pair<E_t, B_t>;
    constexpr bool sourced = !std::is_same_v<std::remove_cvref_t<Src>, no_source>;
    maxwell_same_grid(E, B, "maxwell_step");
    maxwell_no_open_axis(E, "maxwell_step");
    maxwell_prepare(ws, E, order);
    maxwell_dt_check(dt, c, ws.kbound, maxwell_stability_interval(0), "maxwell_step");
    E_t const* j0 = nullptr; // the source at the first and last stage
    E_t const* j1 = nullptr; // at the middle two
    if constexpr (sourced) {
        maxwell_prepare_source(ws, E);
        j0 = maxwell_source_at(source, t, ws.j[0]);
    }
    // the wall condition after the source's first values: a refused source leaves the
    // field untouched
    if (ws.walls) {
        maxwell_zero_walls(E);
        maxwell_zero_walls(B);
    }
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
    // update. Near a conducting wall the two grades' rows differ (the image's sign: B's
    // components there span the axis, E's do not), so with a wall one sweep per grade.
    auto stage = [&](auto in_b, auto in_e, auto const& update) {
        if (!ws.walls) {
            axis_sweep_pair<true, E_t, OpL, false, B_t, OpW>(E, in_b, in_e, rows, update);
            return;
        }
        using U = std::remove_cvref_t<decltype(update)>;
        axis_sweep_from<true, E_t, OpL>(E, in_b, ws.rows, rk4_update_e<U>{&update});
        axis_sweep_from<false, B_t, OpW>(E, in_e, ws.rows_odd, rk4_update_b<U>{&update});
    };
    stage(field_source(b), field_source(e), // from (E, B)
          rk4_update<1, sourced, E_t, B_t>{e, b, k, y1, j0, e_half, b_half, two});
    if constexpr (sourced) j1 = maxwell_source_at(source, t + half, ws.j[1]);
    stage(pair_second(y1), pair_first(y1),
          rk4_update<2, sourced, E_t, B_t>{e, b, k, y2, j1, e_half, b_half, two});
    // the third stage's input goes where the first one's was
    stage(pair_second(y2), pair_first(y2),
          rk4_update<3, sourced, E_t, B_t>{e, b, k, y1, j1, e_full, b_full, two});
    // the last stage, into the field: it reads only the inputs, never E or B themselves
    if constexpr (sourced) j0 = maxwell_source_at(source, t + dt, ws.j[0]);
    stage(pair_second(y1), pair_first(y1),
          rk4_update<4, sourced, E_t, B_t>{e, b, k, nullptr, j0, e_last, b_last, two});
}

// The symmetric leapfrog of a staggered pair, or Yoshida's composition of three: each
// kick and drift one sweep, its sum subtracted in place (the sweep reads one grade and
// writes the other). With a source the drift takes mu0 J at its midpoint time,
// E -= c^2 tau (<nabla B>_1 + mu0 J).
template <typename OpW, typename OpL, typename E_t, typename B_t, std::size_t D,
          typename Src = no_source>
inline void yee_step(staggered_field<E_t, D>& E, staggered_field<B_t, D>& B, value_t dt,
                     value_t c, int order, int time_order, Src&& source = {},
                     value_t t = 0.0)
{
    constexpr bool sourced = !std::is_same_v<std::remove_cvref_t<Src>, no_source>;
    if (time_order != 2 && time_order != 4) {
        throw std::invalid_argument(
            "maxwell_step: the time order must be 2 (leapfrog) or "
            "4 (Yoshida)");
    }
    maxwell_same_grid(E, B, "maxwell_step");
    maxwell_no_open_axis(E, "maxwell_step");
    if (order < 2 || order % 2 != 0) {
        throw std::invalid_argument("maxwell_step: the order must be even and >= 2");
    }
    maxwell_dt_check(dt, c, maxwell_kbound(E, maxwell_wavenumber_bound(order, true)),
                     maxwell_stability_interval(time_order), "maxwell_step");
    // E's components are differentiated along the axes their blades do not span, B's
    // along those they do (and on a conducting axis they change sign across a wall, B's
    // keep it)
    auto const rows_e = stagger_rows_all(E, false, order);
    auto const rows_b = stagger_rows_all(B, true, order);
    E_t* e = E.values().data();
    B_t* b = B.values().data();
    std::vector<staggered_field<E_t, D>> J; // the source's field (sourced steps only)
    if constexpr (sourced) J.push_back(grid_like<E_t>(E));
    auto leapfrog = [&](value_t tau, value_t t0) {
        auto kick = [&](value_t s) {
            axis_sweep<false, B_t, OpW>(E, rows_e,
                                        leap_update<false, B_t>{b, nullptr, s});
        };
        // the source first: one that changes its field's grid is refused before the
        // leapfrog writes anything
        E_t const* j = nullptr;
        if constexpr (sourced) {
            j = maxwell_source_at(source, t0 + value_t(0.5) * tau, J[0]);
        }
        else {
            (void)t0;
        }
        // a conducting axis: e_a ^ f = 0 on its walls -- set after the source, so a
        // refused one leaves the field untouched; once set, the step keeps it exactly,
        // so Yoshida's second and third leapfrogs write zeros onto zeros
        maxwell_zero_walls(E);
        maxwell_zero_walls(B);
        kick(value_t(0.5) * tau);
        axis_sweep<true, E_t, OpL>(B, rows_b,
                                   leap_update<sourced, E_t>{e, j, c * c * tau});
        kick(value_t(0.5) * tau);
    };
    if (time_order == 2) {
        leapfrog(dt, t);
        return;
    }
    // Yoshida: w1, w0, w1 with 2 w1 + w0 = 1 and 2 w1^3 + w0^3 = 0
    value_t const cr = std::cbrt(value_t(2.0));
    value_t const w1 = value_t(1.0) / (value_t(2.0) - cr);
    value_t const w0 = -cr * w1;
    leapfrog(w1 * dt, t);
    leapfrog(w0 * dt, t + w1 * dt);
    leapfrog(w1 * dt, t + (w1 + w0) * dt);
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

// with a source: from the time t, source(t', J) setting J (E's grid, E's type) to mu0 J
// at the times the stages ask for -- d_t E = -c^2 (<nabla B>_1 + mu0 J)
template <typename Source>
inline void maxwell_step(grid_field<Vec3d<value_t>, 3>& E,
                         grid_field<BiVec3d<value_t>, 3>& B, value_t dt, value_t c,
                         int order, maxwell_workspace3d& work, Source&& source, value_t t)
{
    detail::maxwell_check(dt, c, "maxwell_step");
    detail::collocated_rk4<detail::ega3d_basis_wdg, detail::ega3d_basis_lower>(
        E, B, dt, c, order, work, source, t);
}

template <typename Source>
inline void maxwell_step(grid_field<Vec2d<value_t>, 2>& E,
                         grid_field<PScalar2d<value_t>, 2>& B, value_t dt, value_t c,
                         int order, maxwell_workspace2d& work, Source&& source, value_t t)
{
    detail::maxwell_check(dt, c, "maxwell_step");
    detail::collocated_rk4<detail::ega2d_basis_wdg, detail::ega2d_basis_lower>(
        E, B, dt, c, order, work, source, t);
}

// the largest time step maxwell_step takes on this grid at this order: c dt sqrt(sum_a
// (K / h_a)^2) <= Lambda (detail, "THE STABILITY LIMIT"), K the central scheme's largest
// wavenumber and Lambda = 2 sqrt 2 for RK4; a step above it is refused. On equal spacings
// h in D dimensions this is 2 sqrt 2 / (K sqrt D) h / c: 2.00, 1.46, 1.26 h / c in 2D and
// 1.63, 1.19, 1.03 h / c in 3D at the orders 2, 4, 6
template <typename E_t, std::size_t D>
inline value_t maxwell_max_dt(grid_field<E_t, D> const& E, value_t c, int order = 4)
{
    detail::maxwell_check(value_t(0.0), c, "maxwell_max_dt");
    if (order < 2 || order % 2 != 0) {
        throw std::invalid_argument("maxwell_max_dt: the order must be even and >= 2");
    }
    double const kb =
        detail::maxwell_kbound(E, detail::maxwell_wavenumber_bound(order, false));
    return value_t(detail::maxwell_stability_interval(0) / (double(c) * kb));
}

// the same for the staggered step: K the staggered scheme's, Lambda = 2 for the leapfrog
// (time_order 2) and 1.5734 for Yoshida's composition (4). On equal spacings: the
// leapfrog 0.707, 0.606 h / c in 2D and 0.577, 0.495 h / c in 3D at the orders 2, 4,
// Yoshida's composition 0.556, 0.477 and 0.454, 0.389
template <typename E_t, std::size_t D>
inline value_t maxwell_max_dt(staggered_field<E_t, D> const& E, value_t c, int order = 2,
                              int time_order = 2)
{
    detail::maxwell_check(value_t(0.0), c, "maxwell_max_dt");
    if (order < 2 || order % 2 != 0) {
        throw std::invalid_argument("maxwell_max_dt: the order must be even and >= 2");
    }
    if (time_order != 2 && time_order != 4) {
        throw std::invalid_argument(
            "maxwell_max_dt: the time order must be 2 (leapfrog) or 4 (Yoshida)");
    }
    double const kb =
        detail::maxwell_kbound(E, detail::maxwell_wavenumber_bound(order, true));
    return value_t(detail::maxwell_stability_interval(time_order) / (double(c) * kb));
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

// with a source: from the time t, source(t', J) setting J (a staggered field of E's type,
// on the edges with E) to mu0 J at each drift's midpoint time
template <typename Source>
inline void maxwell_step(staggered_field<Vec3d<value_t>, 3>& E,
                         staggered_field<BiVec3d<value_t>, 3>& B, value_t dt, value_t c,
                         int order, int time_order, Source&& source, value_t t)
{
    detail::maxwell_check(dt, c, "maxwell_step");
    detail::yee_step<detail::ega3d_basis_wdg, detail::ega3d_basis_lower>(
        E, B, dt, c, order, time_order, source, t);
}

template <typename Source>
inline void maxwell_step(staggered_field<Vec2d<value_t>, 2>& E,
                         staggered_field<PScalar2d<value_t>, 2>& B, value_t dt, value_t c,
                         int order, int time_order, Source&& source, value_t t)
{
    detail::maxwell_check(dt, c, "maxwell_step");
    detail::yee_step<detail::ega2d_basis_wdg, detail::ega2d_basis_lower>(
        E, B, dt, c, order, time_order, source, t);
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
