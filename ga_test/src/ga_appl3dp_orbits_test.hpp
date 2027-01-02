// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <cmath>
#include <numbers>
#include <type_traits>
#include <vector>

#include "ga/ga_ega.hpp"
#include "ga/ga_pga.hpp"

/////////////////////////////////////////////////////////////////////////////////////////
// satellite orbits (ga/ga_usr_orbits.hpp): the spinor and back, the propagator against
// Kepler's motion over 100 revolutions, the oblateness's secular drift against its
// first-order theory, the earth's rotation, the Kepler elements both ways, a ground track
// and a station's look angles. "measured" gives the values with and without fused
// multiply-add contraction (the same to the digits stated unless two are given).
/////////////////////////////////////////////////////////////////////////////////////////

namespace orbit_cases {

using hd::ga::earth_gm;
using hd::ga::kepler_elements;
using hd::ga::mvec3d_e;
using hd::ga::orbit_state;
using hd::ga::value_t;
using hd::ga::vec3d;

inline value_t degrees(value_t r) { return r * value_t(180.0) / std::numbers::pi; }
inline value_t radians(value_t d) { return d * std::numbers::pi / value_t(180.0); }

// the period of a bound orbit of semi-major axis a [s]
inline value_t period_of(value_t a)
{
    return 2.0 * std::numbers::pi * std::sqrt(a * a * a / earth_gm);
}

// five earth orbits: circular low, navigation, Molniya, transfer, e = 0.95
inline std::vector<kepler_elements> five_orbits()
{
    value_t const re = hd::ga::wgs84.r_equator;
    value_t const rp_gto = re + 250e3, ra_gto = re + 35786e3;
    return {
        {7000e3, 0.0, radians(51.6), radians(30.0), 0.0, radians(10.0)},
        {26560e3, 0.01, radians(55.0), radians(120.0), radians(40.0), radians(200.0)},
        {26600e3, 0.74, radians(63.4), radians(250.0), radians(270.0), 0.0},
        {0.5 * (rp_gto + ra_gto), (ra_gto - rp_gto) / (ra_gto + rp_gto), radians(6.0),
         radians(10.0), radians(178.0), 0.0},
        {(re + 500e3) / (1.0 - 0.95), 0.95, radians(30.0), radians(80.0), radians(45.0),
         0.0},
    };
}

} // namespace orbit_cases

TEST_SUITE("PGA3DP: satellite orbits")
{
    TEST_CASE("orbits: the spinor of a state and back")
    {
        // ks_to_state(ks_from_state(s)) returns x and v to 2.7e-16 and 1.4e-16 relative
        // and t exactly, at two generic states, at x_hat = -e1 and 1e-9 rad from it --
        // where the plain start sqrt(r) sqrt(x_hat e1) lands on +e1, a miss of 2 |x|
        // (FALSIFICATION), and the split start does not.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: an orbit in float resolves 0.5 m");
            return;
        }
        using namespace orbit_cases;
        vec3d const v0{1.0e3, 6.5e3, 2.0e3};
        for (vec3d const x0 : {vec3d{7.1e6, 1.2e6, -0.9e6}, vec3d{-5.0e6, 3.0e6, 4.0e6},
                               vec3d{-7.0e6, 0.0, 0.0}, vec3d{-7.0e6, 7.0e-3, 0.0}}) {
            CAPTURE(x0);
            orbit_state const s{x0, v0, 1234.5};
            orbit_state const b = ks_to_state(ks_from_state(s));
            CHECK(hd::ga::ega::nrm(b.x - s.x) / hd::ga::ega::nrm(s.x) < 1.0e-15);
            CHECK(hd::ga::ega::nrm(b.v - s.v) / hd::ga::ega::nrm(s.v) < 1.0e-15);
            CHECK(b.t == s.t);
        }
        // FALSIFICATION: the plain start at -e1
        using namespace hd::ga::ega;
        vec3d const xm{-7.0e6, 0.0, 0.0};
        value_t const r = nrm(xm);
        mvec3d_e const U = std::sqrt(r) * sqrt(mvec3d_e((value_t(1.0) / r) * xm * e1_3d));
        vec3d const back = gr1(U * e1_3d * rev(U));
        CHECK(nrm(back - xm) / r > 1.9);
    }

    TEST_CASE("orbits: Kepler's motion over 100 revolutions")
    {
        // Unperturbed, a bound orbit returns to its start after whole periods.
        // ks_propagator to t = 100 periods from the five orbits (the low circular one to
        // e = 0.95), the distance from the start [m] and the evaluations per revolution:
        //
        //     rtol    LEO       GNSS      Molniya   GTO       e = 0.95   evals/rev
        //     1e-9    1.07      3.9       8.9       9.4       100        76-80
        //     1e-12   1.1e-3    3.9e-3    8.9e-3    9.4e-3    9.5e-2     180-188
        //
        // the error falling with the tolerance, 1000x for 1000x; the state lands on t
        // exactly. With the time element 1 m on the low orbit takes 76 evaluations per
        // revolution; an integrated t needs about 1.5x as many. 37 landings on the way to
        // 10 periods give the state one run to 10 periods gives, to 7e-7 m (LEO) ... 8e-4
        // m (e = 0.95), within that run's own error.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: an orbit in float resolves 0.5 m");
            return;
        }
        using namespace orbit_cases;
        using hd::ga::ega::nrm;
        for (auto const& el : five_orbits()) {
            CAPTURE(el.e);
            orbit_state const s0 = state_from_elements(el);
            value_t const T = 100.0 * period_of(elements_from_state(s0).a);
            hd::ga::ks_propagator coarse(s0, earth_gm, {}, 1.0e-9);
            hd::ga::ks_propagator fine(s0, earth_gm, {}, 1.0e-12);
            orbit_state const sc = coarse.propagate_to(T);
            orbit_state const sf = fine.propagate_to(T);
            CHECK(sc.t == T);
            CHECK(sf.t == T);
            value_t const ec = nrm(sc.x - s0.x), ef = nrm(sf.x - s0.x);
            CHECK(ec < 200.0);
            CHECK(ef < 0.2);
            CHECK(ec / ef > 500.0);
            CHECK(ec / ef < 2000.0);
            CHECK(coarse.evaluations() < 100 * 90);
            CHECK(fine.evaluations() < 100 * 200);
            // the landing: the spinor's own time is the requested one (measured: exactly)
            value_t const t_spinor = hd::ga::ks_to_state(fine.ks()).t;
            CHECK(std::abs(t_spinor - T) <= 4.0 * (std::nextafter(T, 2.0 * T) - T));
            // landing on the way changes nothing beyond the run's own error
            hd::ga::ks_propagator many(s0), one(s0);
            value_t const T10 = 10.0 * period_of(elements_from_state(s0).a);
            for (int k = 1; k <= 37; ++k)
                many.propagate_to(T10 * k / 37.0);
            CHECK(nrm(many.state().x - one.propagate_to(T10).x) < 1.0e-3);
        }
    }

    TEST_CASE("orbits: the oblateness turns the node and the perigee at the first-order "
              "rates")
    {
        // With j2_acceleration over 100 revolutions, the drift of the node and of the
        // perigee against the first-order secular rates (n the mean motion, p = a (1 -
        // e^2), re the equatorial radius):
        //
        //     d raan / dt = -(3/2) n J2 (re/p)^2 cos i
        //
        //     d argp / dt = (3/4) n J2 (re/p)^2 (5 cos^2 i - 1)
        //
        //     orbit                       node: drift (ratio)     perigee: drift (ratio)
        //     LEO, e 0.001, i 51.6        -30.26 deg (1.0038)     --
        //     a 10000 km, e 0.1, i 30     -21.06 deg (1.0024)     33.56 deg (1.0059)
        //     a 10000 km, e 0.1, i 100    4.22 deg (1.0022)       -10.30 deg (1.00002)
        //     Molniya, i 55               -9.36 deg (0.9938)      5.26 deg (0.9932)
        //     Molniya, i 63.435 (crit.)   -7.29 deg (0.9931)      -0.0064 deg
        //
        // all within 1 % of the theory, whose rates hold for mean elements (the start's
        // osculating ones stand in for them); at the critical inclination, where 5 cos^2
        // i = 1, the perigee stays. Without the oblateness the node does not move (to
        // 1e-9 rad): the drift is the force's (FALSIFICATION).
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: an orbit in float resolves 0.5 m");
            return;
        }
        using namespace orbit_cases;
        auto const j2 = [](vec3d const& x, vec3d const&, value_t) {
            return hd::ga::j2_acceleration(x);
        };
        struct drift {
            value_t raan, argp, raan_theory, argp_theory;
        };
        auto const measure = [&j2](kepler_elements const& el, bool with_j2) {
            orbit_state const s0 = state_from_elements(el);
            kepler_elements const e0 = elements_from_state(s0);
            value_t const T = 100.0 * period_of(e0.a);
            hd::ga::ks_propagator p(s0, earth_gm,
                                    with_j2 ? hd::ga::ks_propagator::force_fn(j2)
                                            : hd::ga::ks_propagator::force_fn{});
            kepler_elements const e1 = elements_from_state(p.propagate_to(T));
            value_t const n = std::sqrt(earth_gm / (e0.a * e0.a * e0.a));
            value_t const q = hd::ga::wgs84.r_equator / (e0.a * (1.0 - e0.e * e0.e));
            value_t const k = n * hd::ga::earth_j2 * q * q * T;
            value_t const ci = std::cos(e0.i);
            return drift{std::remainder(e1.raan - e0.raan, 2.0 * std::numbers::pi),
                         std::remainder(e1.argp - e0.argp, 2.0 * std::numbers::pi),
                         -1.5 * k * ci, 0.75 * k * (5.0 * ci * ci - 1.0)};
        };
        drift const leo = measure(
            {7000e3, 0.001, radians(51.6), radians(30.0), radians(10.0), 0.0}, true);
        CHECK(std::abs(leo.raan / leo.raan_theory - 1.0) < 0.01);
        for (value_t const inc : {30.0, 100.0}) {
            CAPTURE(inc);
            drift const d = measure(
                {10000e3, 0.1, radians(inc), radians(30.0), radians(10.0), 0.0}, true);
            CHECK(std::abs(d.raan / d.raan_theory - 1.0) < 0.01);
            CHECK(std::abs(d.argp / d.argp_theory - 1.0) < 0.01);
        }
        drift const m55 = measure(
            {26600e3, 0.74, radians(55.0), radians(250.0), radians(270.0), 0.0}, true);
        CHECK(std::abs(m55.raan / m55.raan_theory - 1.0) < 0.01);
        CHECK(std::abs(m55.argp / m55.argp_theory - 1.0) < 0.01);
        drift const crit = measure({26600e3, 0.74, std::acos(std::sqrt(0.2)),
                                    radians(250.0), radians(270.0), 0.0},
                                   true);
        CHECK(std::abs(crit.raan / crit.raan_theory - 1.0) < 0.01);
        CHECK(std::abs(degrees(crit.argp)) < 0.02);
        CHECK(std::abs(degrees(m55.argp)) > 5.0);
        // FALSIFICATION: without the oblateness the node and the perigee stay
        drift const none = measure(
            {10000e3, 0.1, radians(30.0), radians(30.0), radians(10.0), 0.0}, false);
        CHECK(std::abs(none.raan) < 1.0e-9);
        CHECK(std::abs(none.argp) < 1.0e-9);
    }

    TEST_CASE("orbits: with the oblateness against Newton's equations")
    {
        // The propagator with j2_acceleration (rtol 1e-13) against Newton's equations
        // with the same force, integrated in t by dop853_integrator (rtol 1e-14), over 10
        // revolutions: the positions agree to 2.4e-5 m on the low orbit (e 0.001) and
        // 3.2e-2 m on Molniya (e 0.74), where the spinor needs 2786 and 6707 evaluations
        // and Newton's equation 9386 and 15518. This sees the time element's force terms:
        // without its E' term the two are 100 m and 324 km apart.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: an orbit in float resolves 0.5 m");
            return;
        }
        using namespace orbit_cases;
        auto const j2 = [](vec3d const& x, vec3d const&, value_t) {
            return hd::ga::j2_acceleration(x);
        };
        auto const newton = [](value_t, std::vector<value_t> const& y,
                               std::vector<value_t>& d) {
            vec3d const x{y[0], y[1], y[2]};
            value_t const r = hd::ga::ega::nrm(x);
            vec3d const acc = (-earth_gm / (r * r * r)) * x + hd::ga::j2_acceleration(x);
            d[0] = y[3];
            d[1] = y[4];
            d[2] = y[5];
            d[3] = acc.x;
            d[4] = acc.y;
            d[5] = acc.z;
        };
        for (kepler_elements const& el :
             {kepler_elements{7000e3, 0.001, radians(51.6), radians(30.0), radians(10.0),
                              0.0},
              kepler_elements{26600e3, 0.74, radians(63.4), radians(250.0),
                              radians(270.0), 0.0}}) {
            CAPTURE(el.e);
            orbit_state const s0 = state_from_elements(el);
            value_t const T = 10.0 * period_of(elements_from_state(s0).a);
            hd::ga::ks_propagator p(s0, earth_gm, j2, 1.0e-13);
            orbit_state const sk = p.propagate_to(T);
            value_t const sx = hd::ga::ega::nrm(s0.x), sv = hd::ga::ega::nrm(s0.v);
            std::vector<value_t> y{s0.x.x, s0.x.y, s0.x.z, s0.v.x, s0.v.y, s0.v.z};
            std::vector<value_t> const atol{1e-14 * sx, 1e-14 * sx, 1e-14 * sx,
                                            1e-14 * sv, 1e-14 * sv, 1e-14 * sv};
            hd::ga::dop853_integrator dp(6);
            dp.integrate(newton, y, 0.0, T, 0.0, atol, 1.0e-14);
            CHECK(hd::ga::ega::nrm(sk.x - vec3d{y[0], y[1], y[2]}) < 0.1);
            CHECK(p.evaluations() < dp.evaluations());
        }
    }

    TEST_CASE("orbits: the earth's rotation as a rotor")
    {
        // ECEF = R ECI R~ with R = get_rotor(e12, -(theta0 + earth_omega t)): a point on
        // e1 after a quarter sidereal day lies at longitude -90 deg (exactly, measured)
        // and keeps its height; the ECEF velocity v - cmt(x, Omega), turned, matches a
        // central difference of the ECEF position along a navigation orbit to 2.8e-6 m/s
        // (the difference's own error); earth_rotation_angle at J2000.0 is 2 pi
        // 0.7790572732640 (280.460618375 deg) and advances 0.98561228808 deg per day
        // past a full turn. FALSIFICATION: the reverse rotor puts the point at +90 deg.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: an orbit in float resolves 0.5 m");
            return;
        }
        using namespace orbit_cases;
        using hd::ga::ega::nrm;
        value_t const tq = 0.5 * std::numbers::pi / hd::ga::earth_omega;
        orbit_state const s{vec3d{hd::ga::wgs84.r_equator + 1000.0, 0.0, 0.0}, vec3d{},
                            tq};
        hd::ga::geo_pos const g = subsatellite_point(s);
        CHECK(std::abs(degrees(g.lon) + 90.0) < 1.0e-9);
        CHECK(std::abs(g.lat) < 1.0e-12);
        CHECK(std::abs(g.height - 1000.0) < 1.0e-6);
        auto const R = hd::ga::ecef_rotor(tq);
        vec3d const wrong = hd::ga::ega::rotate(s.x, hd::ga::ega::rev(R));
        // FALSIFICATION: the reverse rotor puts the point at +90 deg, y > 0
        CHECK(wrong.y > 0.5 * s.x.x);
        CHECK(std::abs(degrees(hd::ga::earth_rotation_angle(2451545.0)) - 280.460618375) <
              1.0e-8);
        value_t const day = degrees(hd::ga::earth_rotation_angle(2451546.0)) -
                            degrees(hd::ga::earth_rotation_angle(2451545.0));
        CHECK(std::abs(day - 0.98561228808) < 1.0e-9);

        orbit_state const s0 = state_from_elements(five_orbits()[1]);
        hd::ga::ks_propagator p(s0);
        value_t const tt = 5000.0, hh = 0.5;
        orbit_state const sm = p.propagate_to(tt - hh), sc = p.propagate_to(tt),
                          sp = p.propagate_to(tt + hh);
        vec3d const vd = (1.0 / (2.0 * hh)) * (to_ecef(sp, 0.3).x - to_ecef(sm, 0.3).x);
        CHECK(nrm(to_ecef(sc, 0.3).v - vd) < 1.0e-5);
        CHECK(nrm(sc.v - vd) > 100.0); // the inertial velocity is not the ECEF one
    }

    TEST_CASE("orbits: the Kepler elements both ways")
    {
        // elements -> state -> elements -> state at generic elements, a circular inclined
        // orbit (argp = 0, nu from the node), an equatorial one (raan = 0, argp from e1),
        // a circular equatorial one, e = 0.95 retrograde, and an equatorial retrograde
        // one: every element back to 1.7e-14 (a relative), the state to 1.5e-15. The
        // eccentricity vector (v << L) / gm - x_hat has the classical (v x h) / gm -
        // x_hat's length exactly, and the line of nodes e3 << L is the classical e3 x h.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: an orbit in float resolves 0.5 m");
            return;
        }
        using namespace orbit_cases;
        using namespace hd::ga::ega;
        for (kepler_elements const el :
             {kepler_elements{8000e3, 0.3, radians(40.0), radians(100.0), radians(70.0),
                              radians(200.0)},
              kepler_elements{8000e3, 0.0, radians(40.0), radians(100.0), 0.0,
                              radians(200.0)},
              kepler_elements{8000e3, 0.3, 0.0, 0.0, radians(70.0), radians(200.0)},
              kepler_elements{8000e3, 0.0, 0.0, 0.0, 0.0, radians(200.0)},
              kepler_elements{8000e3, 0.95, radians(120.0), radians(300.0), radians(10.0),
                              radians(30.0)},
              kepler_elements{8000e3, 0.3, std::numbers::pi, 0.0, radians(70.0),
                              radians(200.0)}}) {
            CAPTURE(el.e);
            CAPTURE(el.i);
            orbit_state const s = state_from_elements(el);
            kepler_elements const b = elements_from_state(s);
            auto const ang = [](value_t d) {
                return std::abs(std::remainder(d, 2.0 * std::numbers::pi));
            };
            CHECK(std::abs(b.a - el.a) / el.a < 1.0e-13);
            CHECK(std::abs(b.e - el.e) < 1.0e-14);
            CHECK(ang(b.i - el.i) < 1.0e-14);
            CHECK(ang(b.raan - el.raan) < 1.0e-14);
            CHECK(ang(b.argp - el.argp) < 1.0e-14);
            CHECK(ang(b.nu - el.nu) < 1.0e-14);
            CHECK(nrm(state_from_elements(b).x - s.x) / nrm(s.x) < 1.0e-14);
            vec3d const h = cross(s.x, s.v);
            vec3d const e_classical =
                (1.0 / earth_gm) * cross(s.v, h) - (1.0 / nrm(s.x)) * s.x;
            CHECK(std::abs(b.e - nrm(e_classical)) < 1.0e-14);
            CHECK(nrm(vec3d(e3_3d << wdg(s.x, s.v)) - cross(e3_3d, h)) <=
                  1.0e-6 * nrm(h));
        }
        CHECK_THROWS_AS(
            elements_from_state(orbit_state{vec3d{7e6, 0, 0}, vec3d{2e4, 0, 0}, 0.0}),
            std::invalid_argument); // along the position
        CHECK_THROWS_AS(
            elements_from_state(orbit_state{vec3d{7e6, 0, 0}, vec3d{0, 2e4, 0}, 0.0}),
            std::invalid_argument); // not bound
        CHECK_THROWS_AS(state_from_elements(kepler_elements{8000e3, 1.0, 0, 0, 0, 0}),
                        std::invalid_argument); // e = 1
        CHECK_THROWS_AS(hd::ga::ks_from_state(orbit_state{vec3d{}, vec3d{0, 1, 0}, 0.0}),
                        std::invalid_argument); // the center
    }

    TEST_CASE("orbits: a ground track and a station's look angles")
    {
        // Molniya (i 63.4, argp 270) at apogee lies at 63.421 deg N, 39923 km up. A
        // geostationary satellite above 10 deg E seen from 10 deg E at latitudes 30,
        // 52.5, 70 deg: azimuth 180 deg (due south), elevation 55.0540988, 30.0027933,
        // 11.5048366 deg, range 36772.838, 38603.213, 40419.717 km -- the same to 1e-9
        // deg and 1 mm as a 2D computation in the station's meridian plane (the station
        // at (N cos phi, N (1 - e^2) sin phi), no ENU frame). From the equator below it:
        // elevation 90 deg, range r - re. FALSIFICATION: a spherical earth (the
        // geocentric latitude as the vertical) misses the elevation at 52.5 deg N by more
        // than 0.1 deg.
        if constexpr (!std::is_same_v<hd::ga::value_t, double>) {
            MESSAGE("skipped with value_t = float: an orbit in float resolves 0.5 m");
            return;
        }
        using namespace orbit_cases;
        orbit_state const s0 = state_from_elements(five_orbits()[2]); // at perigee
        hd::ga::ks_propagator p(s0);
        orbit_state const apogee =
            p.propagate_to(0.5 * period_of(elements_from_state(s0).a));
        hd::ga::geo_pos const g = subsatellite_point(apogee);
        CHECK(std::abs(degrees(g.lat) - 63.421) < 0.01);
        CHECK(std::abs(g.height / 1e3 - 39923.0) < 2.0);

        hd::ga::ellipsoid const& el = hd::ga::wgs84;
        value_t const a_geo =
            std::cbrt(earth_gm / (hd::ga::earth_omega * hd::ga::earth_omega));
        value_t const lam = radians(10.0);
        orbit_state const geo =
            state_from_elements(kepler_elements{a_geo, 0.0, 0.0, 0.0, 0.0, lam});
        hd::ga::look_angle const zen = look_angles(geo, hd::ga::geo_pos{0.0, lam, 0.0});
        CHECK(std::abs(degrees(zen.elevation) - 90.0) < 1.0e-9);
        CHECK(std::abs(zen.range - (a_geo - el.r_equator)) < 1.0e-3);
        for (value_t const lat : {30.0, 52.5, 70.0}) {
            CAPTURE(lat);
            hd::ga::look_angle const la =
                look_angles(geo, hd::ga::geo_pos{radians(lat), lam, 0.0});
            value_t const phi = radians(lat);
            value_t const rho = el.N(phi) * std::cos(phi);
            value_t const z = el.N(phi) * (1.0 - el.e_sq()) * std::sin(phi);
            value_t const dx = a_geo - rho, dz = -z;
            value_t const el_meridian =
                std::asin((dx * std::cos(phi) + dz * std::sin(phi)) / std::hypot(dx, dz));
            CHECK(std::abs(degrees(la.azimuth) - 180.0) < 1.0e-9);
            CHECK(std::abs(degrees(la.elevation - el_meridian)) < 1.0e-9);
            CHECK(std::abs(la.range - std::hypot(dx, dz)) < 1.0e-3);
            if (lat == 52.5) { // FALSIFICATION: the geocentric latitude as the vertical
                value_t const psi = el.geocentric_lat(phi);
                value_t const el_sphere = std::asin(
                    (dx * std::cos(psi) + dz * std::sin(psi)) / std::hypot(dx, dz));
                CHECK(std::abs(degrees(el_sphere - la.elevation)) > 0.1);
            }
        }
    }

} // TEST_SUITE("PGA3DP: satellite orbits")
