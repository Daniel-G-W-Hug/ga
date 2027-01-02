// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// the Kepler problem's conserved eccentricity (Laplace-Runge-Lenz) vector as a
// gate of an integrator's phase error (Hestenes, New Foundations for Classical
// Mechanics), and the Kepler problem in spinor (Kustaanheimo-Stiefel) form (the same,
// section 8-4)
/////////////////////////////////////////////////////////////////////////////////////////

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <type_traits>
#include <vector>

#include "doctest/doctest.h"

#include "ga/ga_ega.hpp" // with ga/ga_usr_utilities.hpp

namespace integrator_literature {

using hd::ga::bivec3d;
using hd::ga::value_t;
using hd::ga::vec3d;
using hd::ga::ega::normalize;
using hd::ga::ega::nrm;
using hd::ga::ega::nrm_sq;
using hd::ga::ega::wdg;
using hd::ga::ega::operator*;
using hd::ga::ega::operator<<;
using hd::ga::ega::operator>>;

// the Kepler problem m r'' = -k r_hat / r^2 (Hestenes, NFCM (4-3.1)); state u = (r, v)
struct kepler {
    value_t k, m;

    void operator()(value_t, std::vector<value_t> const& u,
                    std::vector<value_t>& du) const
    {
        vec3d const r{u[0], u[1], u[2]};
        value_t const n = nrm(r);
        vec3d const acc = (-k / (m * n * n * n)) * r;
        du[0] = u[3];
        du[1] = u[4];
        du[2] = u[5];
        du[3] = acc.x;
        du[4] = acc.y;
        du[5] = acc.z;
    }
};

// the conserved quantities of a state: energy, angular momentum L = m r ^ v, and the
// eccentricity vector from L v = k (r_hat + eps), with Hestenes' L v = (v << L); the
// other contraction, (L >> v) = -(v << L), is the wrong translation
struct kepler_state {
    value_t E;
    bivec3d L;
    vec3d eps;
    vec3d eps_wrong;
};

inline kepler_state conserved(kepler const& K, std::vector<value_t> const& u)
{
    vec3d const r{u[0], u[1], u[2]}, v{u[3], u[4], u[5]};
    bivec3d const L = K.m * wdg(r, v);
    value_t const E = value_t(0.5) * K.m * nrm_sq(v) - K.k / nrm(r);
    value_t const k_inv = value_t(1.0) / K.k;
    return {E, L, k_inv * (v << L) - normalize(r), k_inv * (L >> v) - normalize(r)};
}

// the largest drift over a run, each relative to its initial size, and the largest
// residual of Hestenes' (4-3.5), eps^2 - 1 = 2 L^2 E / (m k^2)
struct kepler_drift {
    value_t eps, E, L, eps_wrong, eq35;
};

// a bound orbit in a tilted plane, |eps| = 0.4425, period T = 12.22, integrated over
// three periods with n steps per period
template <typename Integ> kepler_drift integrate_orbit(int n)
{
    kepler const K{1.0, 1.0};
    std::vector<value_t> u{1.0, 0.2, 0.1, 0.1, 1.1, 0.3};
    kepler_state const s0 = conserved(K, u);
    value_t const a = -K.k / (2.0 * s0.E); // semi-major axis, (4-3.4) and (4-3.6)
    value_t const T = 2.0 * std::numbers::pi * std::sqrt(K.m * a * a * a / K.k);
    value_t const dt = T / value_t(n);
    Integ integ(6);
    kepler_drift d{0.0, 0.0, 0.0, 0.0, 0.0};
    value_t t = 0.0;
    for (int i = 0; i < 3 * n; ++i) {
        t = integ.step(K, u, t, dt);
        kepler_state const s = conserved(K, u);
        d.eps = std::max(d.eps, nrm(s.eps - s0.eps) / nrm(s0.eps));
        d.E = std::max(d.E, std::abs(s.E - s0.E) / std::abs(s0.E));
        d.L = std::max(d.L, nrm(s.L - s0.L) / nrm(s0.L));
        d.eps_wrong =
            std::max(d.eps_wrong, nrm(s.eps_wrong - s0.eps_wrong) / nrm(s0.eps_wrong));
        value_t const lhs = nrm_sq(s.eps) - value_t(1.0);
        value_t const rhs = value_t(2.0) * nrm_sq(s.L) * s.E / (K.m * K.k * K.k);
        d.eq35 = std::max(d.eq35, std::abs(lhs - rhs));
    }
    return d;
}

} // namespace integrator_literature

TEST_SUITE("integrators: Kepler's eccentricity vector")
{

    TEST_CASE("Kepler orbit: the eccentricity vector L v = k (r_hat + eps) -- Hestenes, "
              "New Foundations for Classical Mechanics (4-3.3), (4-3.5)")
    {
        // Hestenes, NFCM section 4-3, writes the Kepler problem with the bivector
        // angular momentum L = m r ^ v. Since L ^ v = 0, L v is a vector, and
        //
        //     L v = k (r_hat + eps)                                           (4-3.3)
        //
        // defines the eccentricity (Laplace-Runge-Lenz) vector eps, conserved by the
        // exact 1/r^2 law. Hestenes' L v is the library's (v << L); then
        //
        //     eps^2 - 1 = 2 L^2 E / (m k^2),   L^2 = L L^dagger = nrm_sq(L)      (4-3.5)
        //
        // holds for ANY state (r, v), so it holds to rounding along a numerical orbit
        // too. Measured (with / without fused multiply-add contraction): the trivector
        // part of L v 6.9e-19 / 0 and its vector part against (v << L) 0 / 0, relative
        // to |L| |v|; (4-3.5) over three periods of an RK4 orbit 6.7e-16 / 8.9e-16.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace integrator_literature;
        using hd::ga::mvec3d;
        kepler const K{1.0, 1.0};
        vec3d const r{1.0, 0.2, 0.1}, v{0.1, 1.1, 0.3};
        bivec3d const L = K.m * wdg(r, v);
        // L v by the geometric product: no trivector part, and its vector part is
        // (v << L)
        mvec3d const Lv = mvec3d(L) * mvec3d(v);
        value_t const r_tri = std::abs(value_t(gr3(Lv))) / (nrm(L) * nrm(v));
        value_t const r_vec = nrm(vec3d(gr1(Lv) - (v << L))) / (nrm(L) * nrm(v));
        CHECK(r_tri < 1.0e-15);
        CHECK(r_vec < 1.0e-15);
        kepler_drift const d = integrate_orbit<hd::ga::rk4_integrator>(400);
        CHECK(d.eq35 < 1.0e-14);
        // FALSIFICATION: (4-3.5) with the other contraction, (L >> v), misses by 4.9
        std::vector<value_t> const u{r.x, r.y, r.z, v.x, v.y, v.z};
        kepler_state const s = conserved(K, u);
        value_t const miss = std::abs((nrm_sq(s.eps_wrong) - 1.0) -
                                      2.0 * nrm_sq(s.L) * s.E / (K.m * K.k * K.k));
        CHECK(miss > 0.1);
    }

    TEST_CASE("Kepler orbit: the drift of the eccentricity vector falls at the "
              "integrator's order -- Hestenes, New Foundations for Classical Mechanics "
              "(4-3.3)")
    {
        // eps is conserved only by the exact 1/r^2 law, and its direction is the
        // perihelion's: a numerical orbit precesses, which neither the energy nor the
        // angular momentum can see. Integrated over three periods with the library's
        // integrators (rk4_integrator wraps rk4_step); the largest drift of eps, E and L
        // over the run, relative to their sizes, the same to four digits with and
        // without fused multiply-add contraction:
        //
        //     steps per period     200       400       800
        //     RK4   eps            8.70e-6   5.42e-7   3.38e-8   (ratios 16.06, 16.01)
        //           E              1.06e-6   3.32e-8   1.29e-9
        //           L              1.96e-7   6.12e-9   1.91e-10
        //
        //     steps per period     800       1600      3200
        //     ABM2  eps            1.18e-3   2.93e-4   7.32e-5   (ratios 4.01, 4.00)
        //
        // At 800 steps the energy drifts 0.04 and the angular momentum 0.006 of what
        // eps does.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace integrator_literature;
        kepler_drift const r1 = integrate_orbit<hd::ga::rk4_integrator>(200);
        kepler_drift const r2 = integrate_orbit<hd::ga::rk4_integrator>(400);
        kepler_drift const r3 = integrate_orbit<hd::ga::rk4_integrator>(800);
        kepler_drift const a1 = integrate_orbit<hd::ga::abm2_integrator>(800);
        kepler_drift const a2 = integrate_orbit<hd::ga::abm2_integrator>(1600);
        kepler_drift const a3 = integrate_orbit<hd::ga::abm2_integrator>(3200);
        // RK4: the drift falls 16x per halving
        CHECK(r3.eps < 1.0e-7);
        CHECK(r1.eps / r2.eps > 15.0);
        CHECK(r1.eps / r2.eps < 17.0);
        CHECK(r2.eps / r3.eps > 15.0);
        CHECK(r2.eps / r3.eps < 17.0);
        // ... while the energy and the angular momentum stay flat
        CHECK(r3.E < 0.1 * r3.eps);
        CHECK(r3.L < 0.02 * r3.eps);
        // ABM2: 4x per halving
        CHECK(a1.eps / a2.eps > 3.8);
        CHECK(a1.eps / a2.eps < 4.2);
        CHECK(a2.eps / a3.eps > 3.8);
        CHECK(a2.eps / a3.eps < 4.2);
        // FALSIFICATION: the vector built with (L >> v) is not conserved by the exact
        // flow; its drift is 1.77 at every step size (ratio 1.0000)
        CHECK(r3.eps_wrong > 1.0);
        CHECK(r2.eps_wrong / r3.eps_wrong < 1.5);
        CHECK(a3.eps_wrong > 1.0);
        CHECK(a2.eps_wrong / a3.eps_wrong < 1.5);
    }

} // TEST_SUITE("integrators: Kepler's eccentricity vector")


/////////////////////////////////////////////////////////////////////////////////////////
// the Kepler problem in spinor form (Kustaanheimo-Stiefel; Hestenes, NFCM section 8-4),
// written in the library's order: the position is x = U e1 rev(U), the sandwich of
// rotate(), so U here is the REVERSE of NFCM's U (NFCM writes U^dagger sigma_1 U). With
// Sundman's fictitious time s, dt = r ds, and ' = d/ds:
//
//     x = U e1 U~,   r = U U~,   U' = v U e1 / 2   (the free turn about e1 fixed)
//     2 U'' - E U = f x U,   E' = r v . f,   t' = r                      (8-4.30),
//     (8-4.31)
//
// E = v^2 / 2 - gm / r the Kepler energy per unit mass, f the perturbing force per unit
// mass. The state is (U, U', E, t), ten numbers.
/////////////////////////////////////////////////////////////////////////////////////////

namespace ks_spinor {

using hd::ga::gr0;
using hd::ga::gr1;
using hd::ga::gr3;
using hd::ga::mvec3d_e;
using hd::ga::value_t;
using hd::ga::vec3d;
using hd::ga::ega::dot;
using hd::ga::ega::e12_3d;
using hd::ga::ega::e1_3d;
using hd::ga::ega::e23_3d;
using hd::ga::ega::e2_3d;
using hd::ga::ega::e3_3d;
using hd::ga::ega::exp;
using hd::ga::ega::normalize;
using hd::ga::ega::nrm;
using hd::ga::ega::nrm_sq;
using hd::ga::ega::reject_from;
using hd::ga::ega::rev;
using hd::ga::ega::sqrt;
using hd::ga::ega::operator*;
using state = std::vector<value_t>;

// the oblateness of a central body of radius re, its zonal coefficient j2, z = x . e3:
//
//     f = -(3/2) gm j2 re^2 / r^5 [ (1 - 5 z^2/r^2) x + 2 z e3 ]
//
struct oblate_body {
    value_t gm, j2, re;
};

inline vec3d oblateness(oblate_body const& b, vec3d const& x)
{
    value_t const r2 = nrm_sq(x);
    value_t const r = std::sqrt(r2);
    value_t const k = value_t(-1.5) * b.gm * b.j2 * b.re * b.re / (r2 * r2 * r);
    return k * ((value_t(1.0) - value_t(5.0) * x.z * x.z / r2) * x +
                value_t(2.0) * x.z * e3_3d);
}

// the right-hand side in s; j2 == 0 is the unperturbed problem (gm then enters only
// through the energy E of the start)
struct ks_rhs {
    oblate_body body{1.0, 0.0, 1.0};
    bool swapped{false}; // FALSIFIER: x f U in the place of f x U

    void operator()(value_t, state const& y, state& d) const
    {
        mvec3d_e const U{y[0], y[1], y[2], y[3]}, Up{y[4], y[5], y[6], y[7]};
        value_t const r = nrm_sq(U);
        vec3d const x = gr1(U * e1_3d * rev(U));
        vec3d const f = (body.j2 == value_t(0.0)) ? vec3d{} : oblateness(body, x);
        mvec3d_e const fxU = swapped ? mvec3d_e((x * f) * U) : mvec3d_e((f * x) * U);
        mvec3d_e const Upp = value_t(0.5) * (y[8] * U + fxU);
        vec3d const w = gr1(Up * e1_3d * rev(U)); // = r v / 2
        d = {Up.c0,  Up.c1,  Up.c2,
             Up.c3,  Upp.c0, Upp.c1,
             Upp.c2, Upp.c3, value_t(2.0) * value_t(dot(w, f)),
             r};
    }
};

// the start, NFCM (8-4.36) reversed: U = sqrt(r) sqrt(xh e1), the size in front, since
// sqrt() returns the unit rotor of the rotation it is given. At xh = -e1 the root is not
// unique and sqrt(-1) == 1, which lands on +e1; for x1 < 0 the split start turns -xh
// onto e1 and adds the half turn e12, -e1 = e12 e1 e21 (Stiefel and Scheifele split on
// the sign of x1 too). U' = v U e1 / 2 makes U' e1 U~ = r v / 2 a vector.
inline state ks_start(value_t gm, vec3d const& x, vec3d const& v, bool split = true)
{
    value_t const r = nrm(x);
    vec3d const xh = (value_t(1.0) / r) * x;
    mvec3d_e const U =
        (!split || x.x >= value_t(0.0))
            ? mvec3d_e(std::sqrt(r) * sqrt(mvec3d_e(xh * e1_3d)))
            : mvec3d_e(std::sqrt(r) * (sqrt(mvec3d_e(-xh * e1_3d)) * e12_3d));
    mvec3d_e const Up = value_t(0.5) * mvec3d_e(v * U * e1_3d);
    value_t const E = value_t(0.5) * nrm_sq(v) - gm / r;
    return {U.c0, U.c1, U.c2, U.c3, Up.c0, Up.c1, Up.c2, Up.c3, E, value_t(0.0)};
}

inline mvec3d_e spinor(state const& y) { return mvec3d_e{y[0], y[1], y[2], y[3]}; }
inline mvec3d_e spinor_rate(state const& y) { return mvec3d_e{y[4], y[5], y[6], y[7]}; }

inline vec3d ks_position(state const& y)
{
    mvec3d_e const U = spinor(y);
    return gr1(U * e1_3d * rev(U));
}

inline vec3d ks_velocity(state const& y)
{
    mvec3d_e const U = spinor(y);
    return (value_t(2.0) / value_t(nrm_sq(U))) * gr1(spinor_rate(y) * e1_3d * rev(U));
}

// the free turn about e1 is fixed while the trivector part of U' e1 U~ vanishes;
// relative to |U| |U'|
inline value_t ks_gauge(state const& y)
{
    mvec3d_e const U = spinor(y), Up = spinor_rate(y);
    return std::abs(value_t(gr3(Up * e1_3d * rev(U)))) / (nrm(U) * nrm(Up));
}

// the physical acceleration the derivatives of a state describe: x' = 2 <U' e1 U~>_1,
// r' = 2 <U' U~>_0, and with d/dt = (1/r) d/ds, xdd = x''/r^2 - r' x'/r^3
inline vec3d ks_acceleration(ks_rhs const& K, state const& y)
{
    state d(10);
    K(0.0, y, d);
    mvec3d_e const U = spinor(y), Up = spinor_rate(y);
    mvec3d_e const Upp{d[4], d[5], d[6], d[7]};
    value_t const r = nrm_sq(U);
    vec3d const xp = value_t(2.0) * gr1(Up * e1_3d * rev(U));
    vec3d const xpp = value_t(2.0) * gr1(Upp * e1_3d * rev(U)) +
                      value_t(2.0) * gr1(Up * e1_3d * rev(Up));
    value_t const rp = value_t(2.0) * value_t(gr0(Up * rev(U)));
    return (value_t(1.0) / (r * r)) * xpp - (rp / (r * r * r)) * xp;
}

// the matrix form of Stiefel and Scheifele, u in R^4, the same state layout:
//
//            | u1 -u2 -u3  u4 |
//     L(u) = | u2  u1 -u4 -u3 |     x = L(u) u,   u'' = (E/2) u + (r/2) L(u)^T f,
//            | u3  u4  u1  u2 |     E' = 2 (L(u) u') . f,   t' = r
//            | u4 -u3  u2 -u1 |
//
// with f padded by a zero; the spinor of the same state is U = u1 - u4 e23 + u3 e31 -
// u2 e12 (the reverse of NFCM's u1 + u4 e23 - u3 e31 + u2 e12)
struct ks_matrix_rhs {
    oblate_body body{1.0, 0.0, 1.0};

    void operator()(value_t, state const& y, state& d) const
    {
        value_t const u1 = y[0], u2 = y[1], u3 = y[2], u4 = y[3];
        value_t const p1 = y[4], p2 = y[5], p3 = y[6], p4 = y[7];
        value_t const r = u1 * u1 + u2 * u2 + u3 * u3 + u4 * u4;
        vec3d const x{u1 * u1 - u2 * u2 - u3 * u3 + u4 * u4,
                      value_t(2.0) * (u1 * u2 - u3 * u4),
                      value_t(2.0) * (u1 * u3 + u2 * u4)};
        vec3d const f = (body.j2 == value_t(0.0)) ? vec3d{} : oblateness(body, x);
        value_t const lf1 = u1 * f.x + u2 * f.y + u3 * f.z; // L(u)^T f
        value_t const lf2 = -u2 * f.x + u1 * f.y + u4 * f.z;
        value_t const lf3 = -u3 * f.x - u4 * f.y + u1 * f.z;
        value_t const lf4 = u4 * f.x - u3 * f.y + u2 * f.z;
        value_t const w1 = u1 * p1 - u2 * p2 - u3 * p3 + u4 * p4; // L(u) u'
        value_t const w2 = u2 * p1 + u1 * p2 - u4 * p3 - u3 * p4;
        value_t const w3 = u3 * p1 + u4 * p2 + u1 * p3 + u2 * p4;
        value_t const hE = value_t(0.5) * y[8], hr = value_t(0.5) * r;
        d = {p1,
             p2,
             p3,
             p4,
             hE * u1 + hr * lf1,
             hE * u2 + hr * lf2,
             hE * u3 + hr * lf3,
             hE * u4 + hr * lf4,
             value_t(2.0) * (w1 * f.x + w2 * f.y + w3 * f.z),
             r};
    }
};

// a spinor state in the matrix form's coordinates, u = (U.c0, -U.c3, U.c2, -U.c1) and the
// same for U'; applied to a derivative it maps that too, since the map is linear
inline state to_matrix_coords(state const& y)
{
    return {y[0], -y[3], y[2], -y[1], y[4], -y[7], y[6], -y[5], y[8], y[9]};
}

// FALSIFIER: NFCM's map u1 + u4 e23 - u3 e31 + u2 e12 taken for the library's U, without
// the reversal
inline state to_matrix_coords_unreversed(state const& y)
{
    return {y[0], y[3], -y[2], y[1], y[4], y[7], -y[6], y[5], y[8], y[9]};
}

// the position of a matrix-form state, x = L(u) u
inline vec3d matrix_position(state const& u)
{
    return vec3d{u[0] * u[0] - u[1] * u[1] - u[2] * u[2] + u[3] * u[3],
                 value_t(2.0) * (u[0] * u[1] - u[2] * u[3]),
                 value_t(2.0) * (u[0] * u[2] + u[1] * u[3])};
}

// Newton's equation in t and in Sundman's s (dt = r ds), unperturbed
struct newton_t {
    value_t gm;

    void operator()(value_t, state const& y, state& d) const
    {
        vec3d const x{y[0], y[1], y[2]};
        value_t const r = nrm(x);
        vec3d const a = (-gm / (r * r * r)) * x;
        d = {y[3], y[4], y[5], a.x, a.y, a.z};
    }
};

struct newton_s {
    value_t gm;

    void operator()(value_t, state const& y, state& d) const
    {
        vec3d const x{y[0], y[1], y[2]};
        value_t const r = nrm(x);
        vec3d const a = (-gm / (r * r)) * x; // r xdd
        d = {r * y[3], r * y[4], r * y[5], a.x, a.y, a.z, r};
    }
};

// n RK4 steps of ds with rk4_integrator
template <typename RHS> state run_rk4(RHS const& f, state y, value_t ds, int n)
{
    hd::ga::rk4_integrator rk(y.size());
    value_t s = 0.0;
    for (int i = 0; i < n; ++i) {
        s = rk.step(f, y, s, ds);
    }
    return y;
}

} // namespace ks_spinor

TEST_SUITE("integrators: Kepler's problem in spinor form")
{
    TEST_CASE("Kepler orbit as a spinor: the map, its free turn and the start")
    {
        // NFCM (8-4.2), (8-4.17), (8-4.36) in the library's order. Measured, the largest
        // with or without fused multiply-add contraction: the start's x and v back to
        // 2.7e-16 and 2.4e-16 relative, the gauge 5.0e-17, r = U U~ = |x| to 4.0e-16; a
        // turn by 0.7 rad about e1 leaves x to 3.5e-16 while U moves by 0.35 of its size,
        // the same turn about e3 moves x by 0.69 (FALSIFICATION). At xh = -e1, and 1e-9
        // off it, sqrt(-1) == 1 lands the plain start on +e1, a miss of 2 |x|; the split
        // start 1.7e-16.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ks_spinor;
        vec3d const v0{0.2, 0.9, 0.35};
        for (vec3d const x0 : {vec3d{1.1, 0.4, -0.3}, vec3d{-0.8, 0.5, 0.6}}) {
            state const y = ks_start(1.0, x0, v0);
            CHECK(nrm(ks_position(y) - x0) / nrm(x0) < 2.0e-15);
            CHECK(nrm(ks_velocity(y) - v0) / nrm(v0) < 2.0e-15);
            CHECK(ks_gauge(y) < 1.0e-15);
            CHECK(std::abs(value_t(nrm_sq(spinor(y))) - nrm(x0)) / nrm(x0) < 2.0e-15);
            // the free turn: U S with S a rotor about e1 gives the same x
            mvec3d_e const U = spinor(y);
            mvec3d_e const U1 = U * exp(value_t(-0.35) * e23_3d);
            mvec3d_e const U3 = U * exp(value_t(-0.35) * e12_3d);
            CHECK(nrm(vec3d(gr1(U1 * e1_3d * rev(U1))) - x0) / nrm(x0) < 2.0e-15);
            CHECK(nrm(mvec3d_e(U1 - U)) / nrm(U) > 0.3);
            // FALSIFICATION: a turn about e3 moves x
            CHECK(nrm(vec3d(gr1(U3 * e1_3d * rev(U3))) - x0) / nrm(x0) > 0.5);
        }
        // the far start
        for (vec3d const x0 : {vec3d{-1.3, 0.0, 0.0}, vec3d{-1.3, 1.3e-9, 0.0}}) {
            value_t const plain = nrm(ks_position(ks_start(1.0, x0, v0, false)) - x0);
            value_t const split = nrm(ks_position(ks_start(1.0, x0, v0, true)) - x0);
            CHECK(plain / nrm(x0) > 1.9);
            CHECK(split / nrm(x0) < 2.0e-15);
        }
    }

    TEST_CASE("Kepler orbit as a spinor: the equation is Newton's, with J2")
    {
        // NFCM (8-4.30), (8-4.31), in the library's order 2 U'' - E U = f x U, with the
        // earth's J2 in units gm = re = 1. At 20 states along 4 units of s of an inclined
        // orbit (|f| up to 1.1e-3 of the Kepler term), the physical acceleration the
        // derivatives describe is Newton's -gm x / r^3 + f to 2.0e-14 relative (x f U in
        // the place of f x U misses by 2.0 |f|: FALSIFICATION); E' is r v . f to 1.7e-16;
        // because x x = r^2 and x U = r U e1, the J2 term closes in U,
        //
        //     f x U = -(3/2) gm j2 re^2 / r^4 [ (1 - 5 z^2/r^2) r U + 2 z e3 U e1 ]
        //
        // to 6.7e-16 (e1 U e3 misses by 2.2: FALSIFICATION); the gauge, started at zero,
        // is 5.1e-16 at the end. All with or without fused multiply-add contraction.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ks_spinor;
        oblate_body const earth{1.0, 1.08263e-3, 1.0};
        ks_rhs const K{earth, false};
        ks_rhs const K_swapped{earth, true};
        state y = ks_start(1.0, vec3d{1.15, 0.2, 0.1}, vec3d{-0.1, 0.85, 0.7});
        hd::ga::rk4_integrator rk(10);
        value_t newton = 0.0, swapped = 0.0, energy = 0.0, closed = 0.0, mirrored = 0.0;
        for (int i = 0; i < 400; ++i) {
            rk.step(K, y, 0.0, 0.01);
            if (i % 20 != 19) continue;
            vec3d const x = ks_position(y), v = ks_velocity(y);
            value_t const r = nrm(x);
            vec3d const f = oblateness(earth, x);
            vec3d const a = (value_t(-1.0) / (r * r * r)) * x + f;
            newton = std::max(newton, nrm(ks_acceleration(K, y) - a) / nrm(a));
            swapped = std::max(swapped, nrm(ks_acceleration(K_swapped, y) - a) / nrm(f));
            state d(10);
            K(0.0, y, d);
            energy = std::max(energy, std::abs(d[8] - r * value_t(dot(v, f))) /
                                          (r * nrm(v) * nrm(f)));
            mvec3d_e const U = spinor(y);
            mvec3d_e const direct = (f * x) * U;
            value_t const c = value_t(-1.5) * earth.j2 / (r * r * r * r);
            value_t const radial =
                (value_t(1.0) - value_t(5.0) * x.z * x.z / (r * r)) * r;
            mvec3d_e const closed_form =
                c * (radial * U + value_t(2.0) * x.z * mvec3d_e(e3_3d * U * e1_3d));
            mvec3d_e const other_order =
                c * (radial * U + value_t(2.0) * x.z * mvec3d_e(e1_3d * U * e3_3d));
            closed = std::max(closed, nrm(mvec3d_e(closed_form - direct)) / nrm(direct));
            mirrored =
                std::max(mirrored, nrm(mvec3d_e(other_order - direct)) / nrm(direct));
        }
        CHECK(newton < 1.0e-13);
        CHECK(swapped > 1.0);
        CHECK(energy < 1.0e-14);
        CHECK(closed < 1.0e-14);
        CHECK(mirrored > 1.0);
        CHECK(ks_gauge(y) < 1.0e-14);
    }

    TEST_CASE("Kepler orbit as a spinor: one expression in the plane and in space")
    {
        // The map x = U e1 U~ and the equation 2 U'' - E U = f x U, written once and
        // evaluated in EGA2D and in EGA3D. The acceleration that U, U' and the equation's
        // U'' describe is compared with Newton's -gm x / r^3 + f. In the plane it is
        // Newton's for ANY U', in space for a U' without a turn about e1, that is without
        // a trivector part of U' e1 U~. In the plane e1 U~ = U e1, so x = U^2 e1, the
        // square of the complex number u0 - i u12 (Levi-Civita's regularization).
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ks_spinor;
        using hd::ga::mvec2d_e;
        using hd::ga::pscalar2d;
        using hd::ga::scalar2d;
        using hd::ga::vec2d;
        using hd::ga::ega::e1_2d;

        // the vector part of an odd product: the product itself in the plane
        auto vec_part = [](auto const& p) {
            if constexpr (requires { gr1(p); }) {
                return gr1(p);
            }
            else {
                return p;
            }
        };
        // |a - a_Newton| / |a_Newton|, with f x U or (swapped) x f U
        auto miss = [&](auto const& U, auto const& Up, auto const& e1, auto const& f,
                        bool swapped) {
            value_t const gm = 1.0;
            auto const x = vec_part(U * e1 * rev(U));
            value_t const r = nrm(x);
            auto const xp = vec_part(Up * e1 * rev(U)) + vec_part(U * e1 * rev(Up));
            auto const v = (value_t(1.0) / r) * xp;
            value_t const E = value_t(0.5) * value_t(dot(v, v)) - gm / r;
            auto const Upp =
                value_t(0.5) * (E * U + (swapped ? (x * f) * U : (f * x) * U));
            auto const xpp = vec_part(Upp * e1 * rev(U)) +
                             value_t(2.0) * vec_part(Up * e1 * rev(Up)) +
                             vec_part(U * e1 * rev(Upp));
            value_t const rp = value_t(dot(x, v)); // r' = r dr/dt = x . v
            auto const a = (value_t(1.0) / (r * r)) * (xpp - rp * v);
            auto const newton = (-gm / (r * r * r)) * x + f;
            return nrm(a - newton) / nrm(newton);
        };

        // the plane: any U'
        mvec2d_e const U2(scalar2d(0.83), pscalar2d(-0.41));
        mvec2d_e const Up2(scalar2d(-0.27), pscalar2d(0.36));
        vec2d const f2{0.21, 0.13};
        CHECK(miss(U2, Up2, e1_2d, f2, false) < 1.0e-14);
        CHECK(miss(U2, Up2, e1_2d, f2, true) > 0.05); // FALSIFICATION: x f U
        std::complex<value_t> const z{U2.c0, -U2.c1};
        vec2d const x2 = U2 * e1_2d * rev(U2);
        CHECK(nrm(x2 - U2 * U2 * e1_2d) < 1.0e-15);
        CHECK(nrm(x2 - vec2d((z * z).real(), (z * z).imag())) < 1.0e-15);

        // space: U' = 1/2 v U e1 has no turn about e1
        mvec3d_e const U3(hd::ga::scalar3d(0.83), hd::ga::bivec3d(0.3, -0.52, -0.41));
        vec3d const v3{0.37, -0.92, 0.55};
        vec3d const f3{0.21, 0.13, -0.3};
        mvec3d_e const Up3 = value_t(0.5) * (v3 * (U3 * e1_3d));
        CHECK(miss(U3, Up3, e1_3d, f3, false) < 1.0e-14);
        CHECK(miss(U3, Up3, e1_3d, f3, true) > 0.05);
        // the trivector part of U' e1 U~ is the matrix form's bilinear relation, here for
        // a U' that violates it; (u1, u2, u3, u4) = (c0, -c3, c2, -c1)
        mvec3d_e const Uq(hd::ga::scalar3d(-0.27), hd::ga::bivec3d(0.36, 0.11, -0.72));
        value_t const u1 = U3.c0, u2 = -U3.c3, u3 = U3.c2, u4 = -U3.c1;
        value_t const q1 = Uq.c0, q2 = -Uq.c3, q3 = Uq.c2, q4 = -Uq.c1;
        value_t const bilinear = u4 * q1 - u3 * q2 + u2 * q3 - u1 * q4;
        CHECK(std::abs(value_t(gr3(Uq * e1_3d * rev(U3))) - bilinear) < 1.0e-15);
        CHECK(std::abs(bilinear) > 0.05);
        // FALSIFICATION: with a turn about e1 added to U' it is no longer Newton's
        CHECK(miss(U3, mvec3d_e(Up3 + value_t(0.2) * (U3 * e23_3d)), e1_3d, f3, false) >
              0.05);
    }

    TEST_CASE("Kepler orbit as a spinor: the matrix form is the same equation")
    {
        // Stiefel and Scheifele's u in R^4 and the spinor U = u1 - u4 e23 + u3 e31 -
        // u2 e12 of the same state: at the 20 states of the case above, with J2, the
        // positions L(u) u and U e1 U~ agree to 1.8e-16 relative and the two right-hand
        // sides to 4.4e-16 of their largest component (2.96). The reverse of this spinor,
        // u1 + u4 e23 - u3 e31 + u2 e12, belongs to NFCM's order U~ e1 U. Put into
        // U e1 U~ it keeps x1 and r and turns the rest of x about e1 by an angle that
        // changes along the orbit: its positions miss by 0.45 of |x| or more
        // (FALSIFICATION). It is the orbit turned by a half turn, (x1, -x2, -x3), only
        // where u4 = 0, for an orbit whose plane contains e1. The same with and without
        // fused multiply-add contraction.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ks_spinor;
        oblate_body const earth{1.0, 1.08263e-3, 1.0};
        ks_rhs const K{earth, false};
        ks_matrix_rhs const L{earth};
        state y = ks_start(1.0, vec3d{1.15, 0.2, 0.1}, vec3d{-0.1, 0.85, 0.7});
        hd::ga::rk4_integrator rk(10);
        value_t same = 0.0, scale = 0.0, position = 0.0, unreversed = 1.0;
        for (int i = 0; i < 400; ++i) {
            rk.step(K, y, 0.0, 0.01);
            if (i % 20 != 19) continue;
            state dg(10), dm(10);
            K(0.0, y, dg);
            L(0.0, to_matrix_coords(y), dm);
            state const dgm = to_matrix_coords(dg);
            for (size_t k = 0; k < 10; ++k) {
                same = std::max(same, std::abs(dgm[k] - dm[k]));
                scale = std::max(scale, std::abs(dm[k]));
            }
            vec3d const x = ks_position(y);
            position = std::max(position,
                                nrm(matrix_position(to_matrix_coords(y)) - x) / nrm(x));
            unreversed = std::min(
                unreversed,
                nrm(matrix_position(to_matrix_coords_unreversed(y)) - x) / nrm(x));
        }
        CHECK(same / scale < 1.0e-14);
        CHECK(position < 1.0e-15);
        CHECK(unreversed > 0.3);
    }

    TEST_CASE("Kepler orbit as a spinor: without perturbation a harmonic oscillator")
    {
        // gm = 1, the perigee x0 = e1, e = 0.6, the orbit in the e12 plane: E = -0.2,
        // omega = sqrt(-E/2) = sqrt(0.1), U0 = 1, U0' = -(sqrt(1.6)/2) e12, so
        //
        //     U(s) = cos(omega s) - 2 sin(omega s) e12
        //
        // an ellipse with semi-axes sqrt(r_p) = 1 and sqrt(r_a) = 2 in the plane of 1
        // and e12; x = U e1 U~ is its square, the Kepler ellipse r_p = 1, r_a = 4 with
        // the focus at the origin. At omega s = k pi/8 the position is (u0^2 - w^2,
        // 2 u0 w, 0) with u0 = cos(k pi/8), w = 2 sin(k pi/8): (1, 0), (0.268, 1.414),
        // (-1.5, 2), (-3.268, 1.414), (-4, 0) for k = 0..4 -- the angle of x is twice
        // that of U; at omega s = pi, half the oscillator's period, U = -1 and the orbit
        // is back at its perigee after one period T = 2 pi a^(3/2) = 24.84, a = 2.5.
        // RK4, 1600 steps over omega s in [0, pi]: U to 7.8e-13 of the closed form, x to
        // 1.6e-12, t to 2.4e-13 of T, with or without fused multiply-add contraction.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ks_spinor;
        value_t const vp = std::sqrt(1.6);
        state y = ks_start(1.0, e1_3d, vp * e2_3d);
        mvec3d_e const U0 = spinor(y), Up0 = spinor_rate(y);
        CHECK(nrm(mvec3d_e(U0 - mvec3d_e{1.0, 0.0, 0.0, 0.0})) < 1.0e-15);
        CHECK(nrm(mvec3d_e(Up0 - mvec3d_e{0.0, 0.0, 0.0, -0.5 * vp})) < 1.0e-15);
        CHECK(std::abs(y[8] + 0.2) < 1.0e-15);
        value_t const omega = std::sqrt(0.1);
        value_t const half_turn = std::numbers::pi;
        int const n = 1600;
        value_t const ds = half_turn / (omega * n);
        ks_rhs const K{};
        value_t spin = 0.0, pos = 0.0;
        for (int k = 1; k <= 8; ++k) {
            y = run_rk4(K, y, ds, n / 8);
            value_t const th = k * half_turn / 8.0;
            mvec3d_e const Uc = std::cos(th) * U0 + (std::sin(th) / omega) * Up0;
            value_t const u0 = std::cos(th), w = 2.0 * std::sin(th);
            vec3d const xc{u0 * u0 - w * w, 2.0 * u0 * w, 0.0};
            spin = std::max(spin, nrm(mvec3d_e(spinor(y) - Uc)));
            pos = std::max(pos, nrm(ks_position(y) - xc));
        }
        CHECK(spin < 1.0e-11);
        CHECK(pos < 1.0e-11);
        // after half the oscillator's period: U = -U0, x at the perigee, t = T
        CHECK(nrm(mvec3d_e(spinor(y) + U0)) < 1.0e-11);
        CHECK(nrm(ks_position(y) - e1_3d) < 1.0e-11);
        value_t const T = 2.0 * half_turn * std::pow(2.5, 1.5);
        CHECK(std::abs(y[9] - T) / T < 1.0e-12);
    }

    TEST_CASE("Kepler orbit as a spinor: one orbit at e = 0.95 with fixed RK4 steps")
    {
        // NFCM (p. 586, after Stiefel and Scheifele): the regularization makes orbits
        // that pass close to the center accurate to integrate. gm = 1, e = 0.95, perigee
        // distance 0.7, a = 14, T = 329.1; one orbit with 1600 RK4 steps
        // (rk4_integrator), measured (with / without fused multiply-add contraction):
        //
        //     spinor, 1600 equal steps of s over one revolution     |x - x0| 3.40e-12
        //     Newton in Sundman's time, the same steps of s                  2.91e-6
        //     Newton in t, 1600 equal steps of t                             4.99
        //
        // a factor of about 1e6 between the first two, from fixed steps through a
        // perigee; |t - T| of the spinor 6.3e-11, its gauge below 8.0e-16, its error
        // 8.7e-10 / 5.4e-11 / 3.4e-12 at 400 / 800 / 1600 steps (16.0 per halving). The
        // same with and without fused multiply-add contraction.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ks_spinor;
        value_t const gm = 1.0, ecc = 0.95;
        vec3d const x0{0.6, 0.3, 0.2};
        value_t const r0 = nrm(x0);
        vec3d const t_dir = normalize(reject_from(vec3d{0.1, 0.2, 1.0}, x0));
        vec3d const v0 = std::sqrt(gm * (1.0 + ecc) / r0) * t_dir;
        value_t const E0 = 0.5 * nrm_sq(v0) - gm / r0;
        value_t const a = -gm / (2.0 * E0);
        value_t const half_turn = std::numbers::pi;
        value_t const T = 2.0 * half_turn * std::sqrt(a * a * a / gm);
        value_t const s_rev =
            half_turn / std::sqrt(-E0 / 2.0); // half the oscillator's period
        ks_rhs const K{};
        auto ks_error = [&](int steps) {
            state const y = run_rk4(K, ks_start(gm, x0, v0), s_rev / steps, steps);
            return nrm(ks_position(y) - x0);
        };
        int const n = 1600;
        state y = ks_start(gm, x0, v0);
        hd::ga::rk4_integrator rk(10);
        value_t gauge = 0.0;
        for (int i = 0; i < n; ++i) {
            rk.step(K, y, 0.0, s_rev / n);
            gauge = std::max(gauge, ks_gauge(y));
        }
        value_t const e_spinor = nrm(ks_position(y) - x0);
        state const ys = run_rk4(
            newton_s{gm}, state{x0.x, x0.y, x0.z, v0.x, v0.y, v0.z, 0.0}, s_rev / n, n);
        value_t const e_sundman = nrm(vec3d{ys[0], ys[1], ys[2]} - x0);
        state const yt =
            run_rk4(newton_t{gm}, state{x0.x, x0.y, x0.z, v0.x, v0.y, v0.z}, T / n, n);
        value_t const e_newton = nrm(vec3d{yt[0], yt[1], yt[2]} - x0);
        CHECK(e_spinor < 1.0e-11);
        CHECK(std::abs(y[9] - T) < 1.0e-9);
        CHECK(gauge < 1.0e-14);
        CHECK(e_sundman > 1.0e-6);
        CHECK(e_sundman < 1.0e-5);
        CHECK(std::abs(e_newton / r0 - 7.0) < 0.5); // in perigee distances
        // the spinor's error falls at RK4's order
        value_t const q = ks_error(800) / e_spinor;
        CHECK(q > 15.0);
        CHECK(q < 17.0);
    }

} // TEST_SUITE("integrators: Kepler's problem in spinor form")
