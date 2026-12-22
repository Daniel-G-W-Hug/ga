// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// the Kepler problem's conserved eccentricity (Laplace-Runge-Lenz) vector as a
// gate of an integrator's phase error (Hestenes, New Foundations for Classical Mechanics)
/////////////////////////////////////////////////////////////////////////////////////////

#include <algorithm>
#include <cmath>
#include <numbers>
#include <type_traits>
#include <vector>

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
