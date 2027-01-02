// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// dop853_integrator (ga/ga_usr_utilities.hpp): the Dormand-Prince 8(5,3) method with
// step control and a compensated update. The tableau's literals are checked against all
// 200 Runge-Kutta order conditions, in exact arithmetic, by
// ga_test/utilities/check_dop853_tableau.py; the cases here check the implementation --
// the order, the error norm's order, the stage times, the adaptive accuracy against the
// tolerance and against RK4, the compensated update, the reuse of the first stage, the
// landing on t_end and the refusals.
//
// "measured" gives the values with and without fused multiply-add contraction (the same
// to the digits stated, unless two are given).
/////////////////////////////////////////////////////////////////////////////////////////

#include "doctest/doctest.h"

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "ga/ga_ega.hpp" // with ga/ga_usr_utilities.hpp

namespace dop853_cases {

using hd::ga::dop853_integrator;
using hd::ga::rk4_integrator;
using hd::ga::value_t;
using state = std::vector<value_t>;

// planar Kepler motion, gm = 1, a = 1 (period 2 pi); counts its evaluations if asked
struct kepler2d {
    long* calls{nullptr};

    void operator()(value_t, state const& u, state& d) const
    {
        if (calls) ++*calls;
        value_t const r2 = u[0] * u[0] + u[1] * u[1];
        value_t const r3 = r2 * std::sqrt(r2);
        d[0] = u[2];
        d[1] = u[3];
        d[2] = -u[0] / r3;
        d[3] = -u[1] / r3;
    }
};

// the start at perigee for the eccentricity ecc
inline state kepler_start(value_t ecc)
{
    return {value_t(1.0) - ecc, 0.0, 0.0,
            std::sqrt((value_t(1.0) + ecc) / (value_t(1.0) - ecc))};
}

// how far the position is from the start's (after whole periods)
inline value_t miss(state const& u, state const& u0)
{
    return std::hypot(u[0] - u0[0], u[1] - u0[1]);
}

// u' = cos(t): a right-hand side that depends on t alone, u = sin(t)
inline void cosine(value_t t, state const&, state& d) { d[0] = std::cos(t); }

} // namespace dop853_cases

TEST_SUITE("integrators: dop853_integrator")
{
    TEST_CASE("dop853_integrator: eighth order with fixed steps, and the stage times")
    {
        // Fixed steps (step_fixed). A circular orbit over one period with n = 8, 16, 32,
        // 64 steps: the error falls 236, 242, 248x per halving (order 8: 256). u' =
        // cos(t) over [0, 10] with n = 4, 8, 16, 32: 274, 254, 313x, a quadrature (f does
        // not depend on u); FALSIFICATION: with every stage evaluated at the step's start
        // it converges at first order (2.0x). u' = cos(t) u, u = exp(sin t), where t and
        // u interact, with n = 16, 32, 64: 316, 376x. This one sees a single wrong stage
        // time: with stage 1 evaluated at t instead of t + c_1 h it falls 30, 88x, while
        // the quadrature cannot see it (stage 1 has no weight in the final sum).
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace dop853_cases;
        value_t const period = 2.0 * std::numbers::pi;
        std::vector<value_t> circle, cosines, frozen, coupled;
        for (int n : {8, 16, 32, 64}) {
            dop853_integrator dp(4);
            state u = kepler_start(0.0);
            value_t t = 0.0;
            for (int i = 0; i < n; ++i)
                t = dp.step_fixed(kepler2d{}, u, t, period / n);
            circle.push_back(miss(u, kepler_start(0.0)));
            CHECK(dp.evaluations() == size_t(12 * n + 1)); // FSAL: 12 per step, 1 first
        }
        for (int n : {4, 8, 16, 32}) {
            dop853_integrator dp(1), df(1);
            state u{0.0}, uf{0.0};
            value_t t = 0.0, tf = 0.0, t_frozen = 0.0;
            auto at_start = [&t_frozen](value_t, state const&, state& d) {
                d[0] = std::cos(t_frozen);
            };
            for (int i = 0; i < n; ++i) {
                t = dp.step_fixed(cosine, u, t, value_t(10.0) / n);
                t_frozen = tf;
                tf = df.step_fixed(at_start, uf, tf, value_t(10.0) / n);
            }
            cosines.push_back(std::abs(u[0] - std::sin(value_t(10.0))));
            frozen.push_back(std::abs(uf[0] - std::sin(value_t(10.0))));
        }
        for (int n : {16, 32, 64}) {
            dop853_integrator dp(1);
            state u{1.0};
            value_t t = 0.0;
            auto const growth = [](value_t tt, state const& y, state& d) {
                d[0] = std::cos(tt) * y[0];
            };
            for (int i = 0; i < n; ++i)
                t = dp.step_fixed(growth, u, t, value_t(10.0) / n);
            coupled.push_back(std::abs(u[0] - std::exp(std::sin(value_t(10.0)))));
        }
        for (size_t k = 1; k < coupled.size(); ++k) {
            CHECK(coupled[k - 1] / coupled[k] > 200.0);
            CHECK(coupled[k - 1] / coupled[k] < 600.0);
        }
        for (size_t k = 1; k < circle.size(); ++k) {
            CHECK(circle[k - 1] / circle[k] > 200.0);
            CHECK(circle[k - 1] / circle[k] < 300.0);
            CHECK(cosines[k - 1] / cosines[k] > 200.0);
            CHECK(cosines[k - 1] / cosines[k] < 350.0);
            CHECK(frozen[k - 1] / frozen[k] < 3.0); // FALSIFICATION
        }
    }

    TEST_CASE("dop853_integrator: the error norm falls like h^8")
    {
        // dop853.f's combination of the 5th- and 3rd-order estimates is of order 8 in the
        // step. One step (step_fixed with err_out) from t = 1 on u' = cos(t), h = 0.4,
        // 0.2, 0.1, 0.05: the norm falls 271, 261, 258, 257x per halving; one step on the
        // circular orbit: 229, 255, 258, 257x.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace dop853_cases;
        std::vector<value_t> on_cos, on_circle;
        for (value_t const h : {0.8, 0.4, 0.2, 0.1, 0.05}) {
            dop853_integrator dp1(1), dp4(4);
            state u1{std::sin(value_t(1.0))};
            state u4 = kepler_start(0.0);
            value_t e1 = 0.0, e4 = 0.0;
            dp1.step_fixed(cosine, u1, 1.0, h, 1.0e-12, 1.0e-12, &e1);
            dp4.step_fixed(kepler2d{}, u4, 0.0, h, 1.0e-12, 1.0e-12, &e4);
            on_cos.push_back(e1);
            on_circle.push_back(e4);
        }
        for (size_t k = 2; k < on_cos.size(); ++k) {
            CHECK(on_cos[k - 1] / on_cos[k] > 240.0);
            CHECK(on_cos[k - 1] / on_cos[k] < 280.0);
            CHECK(on_circle[k - 1] / on_circle[k] > 240.0);
            CHECK(on_circle[k - 1] / on_circle[k] < 280.0);
        }
    }

    TEST_CASE("dop853_integrator: the adaptive error follows the tolerance")
    {
        // A Kepler orbit with e = 0.5 over 10 periods, integrate() with atol = rtol, the
        // first step estimated (dt0 = 0):
        //
        //     rtol     1e-6     1e-8     1e-10    1e-12    1e-13
        //     error    2.5e-3   4.6e-5   3.5e-7   2.2e-9   2.4e-10
        //     evals    2166     3378     5641     8123     10013
        //
        // the error between 2.2e3 and 4.6e3 times rtol, and integrate() lands on t_end
        // exactly. RK4 with fixed steps reaches 3.5e-9 with 3200 steps per period, 128000
        // evaluations: 16x DOP853's at rtol 1e-12, for a larger error (checked: more than
        // 12x).
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace dop853_cases;
        value_t const t_end = 10.0 * 2.0 * std::numbers::pi;
        state const u0 = kepler_start(0.5);
        value_t prev = 1.0;
        size_t evals_1e12 = 0;
        value_t err_1e12 = 0.0;
        for (value_t const tol : {1.0e-6, 1.0e-8, 1.0e-10, 1.0e-12, 1.0e-13}) {
            CAPTURE(tol);
            dop853_integrator dp(4);
            state u = u0;
            value_t const t = dp.integrate(kepler2d{}, u, 0.0, t_end, 0.0, tol, tol);
            value_t const e = miss(u, u0);
            CHECK(t == t_end);
            CHECK(e < prev);
            CHECK(e / tol > 1.0e3);
            CHECK(e / tol < 1.0e4);
            prev = e;
            if (tol == value_t(1.0e-12)) {
                evals_1e12 = dp.evaluations();
                err_1e12 = e;
            }
        }
        long calls = 0;
        rk4_integrator rk(4);
        state u = u0;
        value_t t = 0.0;
        int const n = 3200;
        for (int i = 0; i < 10 * n; ++i)
            t = rk.step(kepler2d{&calls}, u, t, value_t(2.0) * std::numbers::pi / n);
        CHECK(miss(u, u0) > err_1e12);
        CHECK(double(calls) > 12.0 * double(evals_1e12));
    }

    TEST_CASE("dop853_integrator: the compensated update")
    {
        // u' = 0.1 with 1e5 steps of 0.1 (step_fixed): an increment that repeats, which
        // summed plainly rounds the same way every step. The compensated u is 1e5 times
        // one step's increment to its last unit (measured: exactly), the time 1e4 to its
        // last unit (exactly). FALSIFICATION: the same increments summed plainly are
        // 7.7e-10 and 1.9e-8 off.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace dop853_cases;
        auto const rate = [](value_t, state const&, state& d) { d[0] = 0.1; };
        dop853_integrator dp(1);
        state u{0.0};
        value_t t = dp.step_fixed(rate, u, 0.0, 0.1);
        value_t const inc = u[0]; // one step's increment, exactly
        value_t plain_u = inc, plain_t = 0.1;
        int const steps = 100000;
        for (int i = 1; i < steps; ++i) {
            t = dp.step_fixed(rate, u, t, 0.1);
            plain_u += inc;
            plain_t += 0.1;
        }
        value_t const want_u = value_t(steps) * inc;
        value_t const want_t = value_t(steps) * value_t(0.1);
        CHECK(std::abs(u[0] - want_u) <= std::nextafter(want_u, 2.0 * want_u) - want_u);
        CHECK(std::abs(t - want_t) <= std::nextafter(want_t, 2.0 * want_t) - want_t);
        CHECK(std::abs(plain_u - want_u) > 1.0e-10); // FALSIFICATION
        CHECK(std::abs(plain_t - want_t) > 1.0e-9);
    }

    TEST_CASE("dop853_integrator: the first stage after a change of the state")
    {
        // The first stage is the last step's final evaluation only while u and t are the
        // ones that step left. After 20 steps on a Kepler orbit the velocity is changed
        // (a manoeuvre): the next step equals a fresh integrator's from the changed
        // state, bit for bit (a stale first stage would be the derivative before the
        // change). A per-component atol with equal entries gives the scalar's result, bit
        // for bit.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace dop853_cases;
        dop853_integrator dp(4);
        state u = kepler_start(0.5);
        value_t dt = 0.01, t = 0.0;
        for (int i = 0; i < 20; ++i)
            t = dp.step(kepler2d{}, u, t, dt, 1.0e-10, 1.0e-10);
        u[3] *= 1.01;
        state u_fresh = u;
        value_t dt_fresh = dt;
        value_t const t1 = dp.step(kepler2d{}, u, t, dt, 1.0e-10, 1.0e-10);
        dop853_integrator fresh(4);
        value_t const t2 = fresh.step(kepler2d{}, u_fresh, t, dt_fresh, 1.0e-10, 1.0e-10);
        CHECK(u == u_fresh);
        CHECK(t1 == t2);
        CHECK(dt == dt_fresh);

        dop853_integrator ds(4), dv(4);
        state us = kepler_start(0.5), uv = kepler_start(0.5);
        value_t const period = 2.0 * std::numbers::pi;
        ds.integrate(kepler2d{}, us, 0.0, period, 0.0, 1.0e-9, 1.0e-9);
        dv.integrate(kepler2d{}, uv, 0.0, period, 0.0, state(4, 1.0e-9), 1.0e-9);
        CHECK(us == uv);
        CHECK(ds.evaluations() == dv.evaluations());
    }

    TEST_CASE("dop853_integrator: the counters, and reset")
    {
        // The counters say what was done: an orbit of eccentricity 0.6 from perigee with
        // a first step far too large, which is rejected.
        using namespace dop853_cases;
        long calls = 0;
        state u = kepler_start(0.6);
        value_t t = 0.0, dt = 3.0;
        value_t off = 0.0; // the largest difference of last_dt() from the time stepped
        size_t taken = 0;
        dop853_integrator dp(4);
        CHECK(dp.accepted() == 0);
        CHECK(dp.rejected() == 0);
        CHECK(dp.evaluations() == 0);
        while (t < value_t(3.0)) {
            value_t const before = t;
            t = dp.step(kepler2d{&calls}, u, t, dt, value_t(1.0e-6), value_t(1.0e-6));
            ++taken;
            off = std::max(off, std::abs(dp.last_dt() - (t - before)));
        }
        CHECK(off < value_t(32.0) * std::numeric_limits<value_t>::epsilon());
        CHECK(dp.accepted() == taken);
        CHECK(dp.rejected() > 0);
        CHECK(dp.evaluations() == size_t(calls));

        // A changed state or time is noticed by itself; a changed right-hand side at the
        // same state and time is not, and the first stage is still the old one's. reset()
        // is for that: the step then is a fresh integrator's, bit for bit.
        auto const braked = [](value_t s, state const& y, state& dy) {
            kepler2d{}(s, y, dy);
            dy[2] -= value_t(0.5) * y[2];
            dy[3] -= value_t(0.5) * y[3];
        };
        auto const next = [&](dop853_integrator in) {
            state v = u;
            in.step_fixed(braked, v, t, value_t(0.125));
            return v;
        };
        state const fresh = next(dop853_integrator(4));
        CHECK(next(dp) != fresh); // FALSIFICATION: without the reset
        dp.reset();
        CHECK(dp.accepted() == 0);
        CHECK(dp.rejected() == 0);
        CHECK(dp.evaluations() == 0);
        CHECK(next(dp) == fresh);
    }

    TEST_CASE("dop853_integrator: refusals and a singularity")
    {
        // Refused with std::invalid_argument: a negative tolerance, both zero, an atol
        // vector of another size, a state of another size, dt_max <= 0, t_end < t0, and
        // step_fixed with dt <= 0. u' = u^2 from u(0) = 1 blows up at t = 1; integrated
        // to t = 2 the step shrinks below the resolution of t and std::runtime_error is
        // thrown, not a result.
        using namespace dop853_cases;
        auto const growth = [](value_t, state const& y, state& d) { d[0] = y[0] * y[0]; };
        dop853_integrator dp(1);
        state u{1.0};
        value_t dt = 0.1;
        CHECK_THROWS_AS(dp.step(growth, u, 0.0, dt, -1.0, 1.0e-6), std::invalid_argument);
        CHECK_THROWS_AS(dp.step(growth, u, 0.0, dt, 1.0e-6, -1.0), std::invalid_argument);
        CHECK_THROWS_AS(dp.step(growth, u, 0.0, dt, 0.0, 0.0), std::invalid_argument);
        CHECK_THROWS_AS(dp.step(growth, u, 0.0, dt, state(2, 1.0e-6), 1.0e-6),
                        std::invalid_argument);
        state wrong(2, 1.0);
        CHECK_THROWS_AS(dp.step(growth, wrong, 0.0, dt, 1.0e-6, 1.0e-6),
                        std::invalid_argument);
        CHECK_THROWS_AS(dop853_integrator(1, 0.0), std::invalid_argument);
        CHECK_THROWS_AS(dp.integrate(growth, u, 1.0, 0.5, 0.1, 1.0e-6, 1.0e-6),
                        std::invalid_argument);
        CHECK_THROWS_AS(dp.step_fixed(growth, u, 0.0, 0.0), std::invalid_argument);
        state v{1.0};
        dop853_integrator ds(1);
        CHECK_THROWS_AS(ds.integrate(growth, v, 0.0, 2.0, 0.0, 1.0e-10, 1.0e-10),
                        std::runtime_error);
    }

} // TEST_SUITE("integrators: dop853_integrator")
