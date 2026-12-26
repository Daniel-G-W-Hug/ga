#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <cmath>      // std::sqrt, std::atan2, std::fmod
#include <functional> // std::function (the perturbing force)
#include <limits>     // std::numeric_limits
#include <numbers>    // std::numbers::pi
#include <stdexcept>  // std::invalid_argument, std::runtime_error
#include <vector>     // the integrator's state

#include "ega/ga_ega3d_ops.hpp"  // the spinor: products, rev, sqrt, get_rotor, rotate
#include "ga_usr_geodesics.hpp"  // wgs84, geo_pos, ecef_to_geo, geo_to_ecef, enu_at
#include "ga_usr_utilities.hpp"  // dop853_integrator
#include "pga/ga_pga3dp_ops.hpp" // the ECEF points of the geodesy header

/////////////////////////////////////////////////////////////////////////////////////////
// Satellite orbits on the earth's frames: Kepler elements, the earth's rotation as a
// rotor, ground tracks and look angles, the oblateness J2, and a propagator built on the
// Kustaanheimo-Stiefel spinor with Stiefel and Scheifele's time element (ga_docu.pdf,
// "Kepler orbits with a spinor"), integrated by dop853_integrator.
//
// The INERTIAL frame (ECI here) is the earth-fixed frame (ECEF) at the epoch t = 0,
// turned by the earth rotation angle theta0 then: x_ecef = R x_eci R~ with
// R = get_rotor(e12, -(theta0 + earth_omega t)). Precession, nutation and polar motion
// are not modelled, so ECI is not the celestial frame GCRS; drag, the sun and the moon,
// two-line elements and SGP4 are not here either. Bound orbits only (energy < 0).
// Positions in m, velocities in m/s, times in s, angles in rad.
//
// provides in namespace hd::ga:
//
// - earth_gm, earth_omega, earth_j2 : the earth's gravitational parameter, rotation rate
//                                     and second zonal coefficient (WGS84; the radius is
//                                     wgs84.r_equator)
// - orbit_state                     : position, velocity and time
// - kepler_elements                 : a, e, i, raan, argp, nu (true anomaly)
// - state_from_elements() / elements_from_state() : both directions, with the
//                                     conventional fall-backs for circular and
//                                     equatorial orbits
// - earth_rotation_angle()          : the angle from a UT1 Julian date (IERS 2010)
// - ecef_rotor()                    : the rotor taking ECI to ECEF at time t
// - to_ecef()                       : a state's position and velocity in ECEF
// - subsatellite_point()            : geodetic latitude, longitude and height
// - look_angles()                   : azimuth, elevation and range from a station
// - j2_acceleration()               : the perturbing acceleration of the oblateness
// - ks_state, ks_from_state(), ks_to_state() : the spinor of a state and back
// - ks_propagator                   : the propagator (see its comment)
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga {

// the earth (WGS84): GM including the atmosphere [m^3/s^2], the rotation rate [rad/s];
// J2, the second zonal coefficient of the gravity field, rounded to six digits
inline constexpr value_t earth_gm = value_t(3.986004418e14);
inline constexpr value_t earth_omega = value_t(7.292115e-5);
inline constexpr value_t earth_j2 = value_t(1.08263e-3);

struct orbit_state {

    vec3d x{};   // position [m]
    vec3d v{};   // velocity [m/s]
    value_t t{}; // time since the epoch [s]
};

// a [m], e, the inclination i, the right ascension of the ascending node raan, the
// argument of periapsis argp and the true anomaly nu [rad]
struct kepler_elements {

    value_t a{};
    value_t e{};
    value_t i{};
    value_t raan{};
    value_t argp{};
    value_t nu{};
};

// The state of a bound orbit from its elements (e in [0, 1), a > 0): the perifocal
// position and velocity, turned by ONE rotor that composes the three classical turns,
//
//     R = get_rotor(e12, raan) get_rotor(e23, i) get_rotor(e12, argp),
//
// the right-most acting first: argp in the orbit's plane, i about the line of nodes,
// raan about the earth's axis.
inline orbit_state state_from_elements(kepler_elements const& el, value_t gm = earth_gm,
                                       value_t t = 0.0)
{
    using namespace ega; // the ega products, contractions and basis vectors
    if (!(el.a > value_t(0.0)) || !(el.e >= value_t(0.0)) || !(el.e < value_t(1.0)))
        throw std::invalid_argument(
            "state_from_elements: a bound orbit needs a > 0 and 0 <= e < 1");
    if (!(gm > value_t(0.0)))
        throw std::invalid_argument("state_from_elements: gm must be positive");
    value_t const p = el.a * (value_t(1.0) - el.e * el.e);
    value_t const c = std::cos(el.nu), s = std::sin(el.nu);
    value_t const r = p / (value_t(1.0) + el.e * c);
    value_t const w = std::sqrt(gm / p);
    vec3d const x_pf{r * c, r * s, 0.0};
    vec3d const v_pf{-w * s, w * (el.e + c), 0.0};
    auto const R = ega::get_rotor(e12_3d, el.raan) * ega::get_rotor(e23_3d, el.i) *
                   ega::get_rotor(e12_3d, el.argp);
    return orbit_state{ega::rotate(x_pf, R), ega::rotate(v_pf, R), t};
}

// The elements of a bound orbit, from the angular momentum bivector L = x ^ v and the
// eccentricity vector (v << L) / gm - x_hat (Hestenes, NFCM 4-3: L v = gm (x_hat + e)).
// The line of nodes is n = e3 << L, in L's plane and in the equator's; each angle is
// read in L's orientation, sin from dot(wdg(p, q), L) and cos from dot(p, q).
//
// The fall-backs (an angle the orbit does not define): below e = 1e-11 argp = 0 and nu
// is counted from the node (the argument of latitude); below sin(i) = 1e-11 raan = 0
// and argp is counted from e1 (the longitude of periapsis), nu from e1 when both apply.
// state_from_elements() takes them back to the same state. Refused: x = 0, L = 0 (a
// fall through the center) and energy >= 0.
inline kepler_elements elements_from_state(orbit_state const& s, value_t gm = earth_gm)
{
    using namespace ega; // the ega products, contractions and basis vectors
    if (!(gm > value_t(0.0)))
        throw std::invalid_argument("elements_from_state: gm must be positive");
    value_t const r = ega::nrm(s.x);
    if (!(r > value_t(0.0)))
        throw std::invalid_argument("elements_from_state: the position is the center");
    bivec3d const L = ega::wdg(s.x, s.v);
    value_t const h = ega::nrm(L);
    if (!(h > value_t(1.0e-12) * r * ega::nrm(s.v)))
        throw std::invalid_argument(
            "elements_from_state: no orbital plane (velocity along the position)");
    value_t const energy = value_t(0.5) * ega::nrm_sq(s.v) - gm / r;
    if (!(energy < value_t(0.0)))
        throw std::invalid_argument(
            "elements_from_state: not a bound orbit (energy >= 0)");
    vec3d const ecc = (value_t(1.0) / gm) * (s.v << L) - (value_t(1.0) / r) * s.x;
    vec3d const node = e3_3d << L; // the classical e3 x h
    // the angle from p to q in L's orientation
    auto const angle = [&L, h](vec3d const& p, vec3d const& q) {
        value_t const sn = value_t(ega::dot(ega::wdg(p, q), L)) / h;
        value_t const cs = value_t(ega::dot(p, q));
        return std::atan2(sn, cs);
    };
    auto const wrap = [](value_t ang) {
        value_t const tau = value_t(2.0) * std::numbers::pi_v<value_t>;
        return (ang < value_t(0.0)) ? ang + tau : ang;
    };
    kepler_elements el;
    el.a = -gm / (value_t(2.0) * energy);
    el.e = ega::nrm(ecc);
    el.i = std::atan2(std::sqrt(L.x * L.x + L.y * L.y), L.z);
    bool const circular = el.e < value_t(1.0e-11);
    bool const equatorial = ega::nrm(node) < value_t(1.0e-11) * h;
    vec3d const ref =
        equatorial ? e1_3d : node; // where raan's reference turns into argp's
    el.raan = equatorial ? value_t(0.0) : wrap(std::atan2(node.y, node.x));
    el.argp = circular ? value_t(0.0) : wrap(angle(ref, ecc));
    el.nu = wrap(angle(circular ? ref : ecc, s.x));
    return el;
}

// The earth rotation angle [rad, in [0, 2 pi)] at a UT1 Julian date (IERS Conventions
// 2010, (5.15)): theta = 2 pi (0.7790572732640 + 1.00273781191135448 Du), Du = jd -
// 2451545.0, the whole days split off first so that the fraction keeps its digits.
inline value_t earth_rotation_angle(value_t jd_ut1)
{
    value_t const du = jd_ut1 - value_t(2451545.0);
    value_t const frac = du - std::floor(du);
    value_t turns = frac + value_t(0.7790572732640) + value_t(0.00273781191135448) * du;
    turns -= std::floor(turns);
    return value_t(2.0) * std::numbers::pi_v<value_t> * turns;
}

// the rotor that takes ECI to ECEF at time t: x_ecef = rotate(x_eci, ecef_rotor(t))
inline mvec3d_e ecef_rotor(value_t t, value_t theta0 = 0.0)
{
    using namespace ega; // the ega products, contractions and basis vectors
    return ega::get_rotor(e12_3d, -(theta0 + earth_omega * t));
}

// A state's position and velocity in ECEF (the time is kept). The velocity relative to
// the turning frame is v - omega x x, the frame's rate in the commutator form of ga_docu
// "Motion in EGA": omega x x = cmt(x, Omega) with Omega = earth_omega e12.
inline orbit_state to_ecef(orbit_state const& s, value_t theta0 = 0.0)
{
    using namespace ega; // the ega products, contractions and basis vectors
    auto const R = ecef_rotor(s.t, theta0);
    bivec3d const Omega = earth_omega * e12_3d;
    vec3d const v_rel = s.v - ega::cmt(s.x, Omega);
    return orbit_state{ega::rotate(s.x, R), ega::rotate(v_rel, R), s.t};
}

// the point under the satellite: geodetic latitude, longitude, height above the ellipsoid
inline geo_pos subsatellite_point(orbit_state const& s, value_t theta0 = 0.0,
                                  ellipsoid const& el = wgs84)
{
    vec3d const x = to_ecef(s, theta0).x;
    return pga::ecef_to_geo(vec3dp{x.x, x.y, x.z, 1.0}, el);
}

struct look_angle {

    value_t azimuth{};   // from north towards east [rad, in [0, 2 pi)]
    value_t elevation{}; // above the station's horizon (the ellipsoid's tangent plane)
    value_t range{};     // [m]
};

// where a station on the earth sees the satellite: the line of sight in the station's
// local east / north / up frame (enu_at)
inline look_angle look_angles(orbit_state const& s, geo_pos const& station,
                              value_t theta0 = 0.0, ellipsoid const& el = wgs84)
{
    vec3d const x = to_ecef(s, theta0).x;
    vec3dp const S = pga::geo_to_ecef(station, el);
    vec3d const d{x.x - S.x / S.w, x.y - S.y / S.w, x.z - S.z / S.w};
    auto const f = pga::enu_at(station, el);
    auto const comp = [&d](vec3dp const& dir) {
        return d.x * dir.x + d.y * dir.y + d.z * dir.z;
    };
    value_t const e = comp(f.east), n = comp(f.north), u = comp(f.up);
    value_t az = std::atan2(e, n);
    if (az < value_t(0.0)) az += value_t(2.0) * std::numbers::pi_v<value_t>;
    return look_angle{az, std::atan2(u, std::sqrt(e * e + n * n)), ega::nrm(d)};
}

// The perturbing acceleration of the earth's oblateness, z = x . e3:
//
//     f = -(3/2) gm j2 re^2 / r^5 [ (1 - 5 z^2/r^2) x + 2 z e3 ]
//
inline vec3d j2_acceleration(vec3d const& x, value_t gm = earth_gm,
                             value_t re = wgs84.r_equator, value_t j2 = earth_j2)
{
    using namespace ega; // the ega products, contractions and basis vectors
    value_t const r2 = ega::nrm_sq(x);
    value_t const r = std::sqrt(r2);
    value_t const k = value_t(-1.5) * gm * j2 * re * re / (r2 * r2 * r);
    return k * ((value_t(1.0) - value_t(5.0) * x.z * x.z / r2) * x +
                value_t(2.0) * x.z * e3_3d);
}

/////////////////////////////////////////////////////////////////////////////////////////
// the Kustaanheimo-Stiefel spinor (ga_docu.pdf, "Kepler orbits with a spinor"): with the
// fictitious time s, dt = r ds, and ' = d/ds,
//
//     x = U e1 U~,   r = U U~,   U' = v U e1 / 2,   E = v^2/2 - gm/r,
//
//     2 U'' - E U = f x U = r f W  (W = U e1),   E' = r v . f,
//
// and the time element of Stiefel and Scheifele in place of t:
//
//     tau = t - <U' U~>_0 / E,
//
//     tau' = -gm / (2E) - r (f . x) / (2E) + <U' U~>_0 E' / E^2
//
// (unperturbed tau' = a, a constant: tau is the eccentric anomaly over the mean motion,
// and t = tau + <U' U~>_0 / E is Kepler's equation).
/////////////////////////////////////////////////////////////////////////////////////////

struct ks_state {

    mvec3d_e U{};  // the spinor
    mvec3d_e Up{}; // its rate in s
    value_t E{};   // the Kepler energy per unit mass [m^2/s^2]
    value_t tau{}; // the time element [s]
};

// The spinor of a state, U = sqrt(r) sqrt(x_hat e1) for x1 >= 0 and sqrt(r) sqrt(-x_hat
// e1) e12 otherwise: sqrt() returns the unit rotor of the rotation it is given, so the
// size goes in front, and at x_hat = -e1 its root is not unique (sqrt(-1) == 1, which
// would land on +e1); -x_hat turned onto e1 and the half turn e12 cover that side.
// Refused: x = 0 and an orbit that is not bound.
inline ks_state ks_from_state(orbit_state const& s, value_t gm = earth_gm)
{
    using namespace ega; // the ega products, contractions and basis vectors
    value_t const r = ega::nrm(s.x);
    if (!(r > value_t(0.0)))
        throw std::invalid_argument("ks_from_state: the position is the center");
    value_t const E = value_t(0.5) * ega::nrm_sq(s.v) - gm / r;
    if (!(E < value_t(0.0)))
        throw std::invalid_argument("ks_from_state: not a bound orbit (energy >= 0)");
    vec3d const xh = (value_t(1.0) / r) * s.x;
    mvec3d_e const U =
        (s.x.x >= value_t(0.0))
            ? mvec3d_e(std::sqrt(r) * ega::sqrt(mvec3d_e(xh * e1_3d)))
            : mvec3d_e(std::sqrt(r) * (ega::sqrt(mvec3d_e(-xh * e1_3d)) * e12_3d));
    mvec3d_e const Up = value_t(0.5) * mvec3d_e(s.v * U * e1_3d);
    value_t const uu = value_t(gr0(Up * ega::rev(U)));
    return ks_state{U, Up, E, s.t - uu / E};
}

// the state of a spinor: x = <W U~>_1, v = (2/r) <U' e1 U~>_1, t = tau + <U' U~>_0 / E
inline orbit_state ks_to_state(ks_state const& k)
{
    using namespace ega; // the ega products, contractions and basis vectors
    auto const Ur = ega::rev(k.U);
    value_t const r = ega::nrm_sq(k.U);
    vec3d const x = gr1(k.U * e1_3d * Ur);
    vec3d const v = (value_t(2.0) / r) * gr1(k.Up * e1_3d * Ur);
    value_t const t = k.tau + value_t(gr0(k.Up * Ur)) / k.E;
    return orbit_state{x, v, t};
}

/////////////////////////////////////////////////////////////////////////////////////////
// ks_propagator: the orbit propagated as the spinor with the time element, by
// dop853_integrator in the fictitious time s (the update summed compensated).
//
// Measured on five earth orbits over 100 revolutions (the low orbit to e = 0.95): the
// time element needs about 1.5x fewer evaluations than an integrated t without the
// oblateness, 1.4x on near-circular orbits with it, and never more; the compensated
// update keeps the rounding of the summed state at the last digits. The tolerance rtol
// applies to every component, scaled by its size at the start (the spinor, its rate,
// the energy, and the time element by the orbit's period).
//
// propagate_to(t) steps forward and lands on t: the last step's length is found by
// Newton's method on the time element's t, and the position is carried the remaining
// rounding-level time by its velocity. Forward only. The force is the perturbing
// acceleration f(x, v, t) in ECI (none: Kepler's motion; j2_acceleration for the
// oblateness). Throws std::runtime_error if the orbit stops being bound.
/////////////////////////////////////////////////////////////////////////////////////////
class ks_propagator {

  public:

    using force_fn = std::function<vec3d(vec3d const& x, vec3d const& v, value_t t)>;

    explicit ks_propagator(orbit_state const& s0, value_t gm = earth_gm,
                           force_fn force = {}, value_t rtol = value_t(1.0e-12)) :
        gm_(gm), force_(std::move(force)), rtol_(rtol), integ_(10), y_(10), atol_(10)
    {
        if (!(gm > value_t(0.0)))
            throw std::invalid_argument("ks_propagator: gm must be positive");
        if (!(rtol > value_t(0.0)))
            throw std::invalid_argument("ks_propagator: rtol must be positive");
        ks_state const k = ks_from_state(s0, gm);
        store(k);
        value_t const a = -gm / (value_t(2.0) * k.E);
        value_t const period =
            value_t(2.0) * std::numbers::pi_v<value_t> * std::sqrt(a * a * a / gm);
        value_t const su = ega::nrm(k.U), sp = ega::nrm(k.Up);
        for (size_t i = 0; i < 4; ++i) {
            atol_[i] = rtol * su;
            atol_[4 + i] = rtol * sp;
        }
        atol_[8] = rtol * std::abs(k.E);
        atol_[9] = rtol * period;
        s_rev_ = value_t(2.0) * std::numbers::pi_v<value_t> * std::sqrt(a / gm);
        ds_ = s_rev_ / value_t(100.0);
        t_ = s0.t;
    }

    // the state at time t (>= the current one)
    orbit_state propagate_to(value_t t)
    {
        if (t < t_) throw std::invalid_argument("ks_propagator: propagates forward only");
        auto f = [this](value_t, std::vector<value_t> const& y, std::vector<value_t>& d) {
            rhs(y, d);
        };
        std::vector<value_t> y_prev(10);
        for (;;) {
            value_t const tc = time(y_), r = dtds(y_), rp = d2tds2(y_);
            if (tc + ds_ * (r + value_t(0.5) * ds_ * rp) >= t) break;
            y_prev = y_;
            value_t const s_prev = s_;
            s_ = integ_.step(f, y_, s_, ds_, atol_, rtol_);
            check_bound();
            if (time(y_) > t) { // the step went past t: back to its start
                y_ = y_prev;
                s_ = s_prev;
                break;
            }
        }
        land(f, t);
        t_ = t;
        return state();
    }

    // the current state, at the time of the last propagate_to (or the start)
    orbit_state state() const
    {
        orbit_state s = ks_to_state(ks());
        s.x = s.x + (t_ - s.t) * s.v; // the rounding-level rest of the landing
        s.t = t_;
        return s;
    }

    ks_state ks() const
    {
        return ks_state{mvec3d_e{y_[0], y_[1], y_[2], y_[3]},
                        mvec3d_e{y_[4], y_[5], y_[6], y_[7]}, y_[8], y_[9]};
    }

    size_t evaluations() const { return integ_.evaluations(); }

  private:

    void store(ks_state const& k)
    {
        y_ = {k.U.c0,  k.U.c1,  k.U.c2,  k.U.c3, k.Up.c0,
              k.Up.c1, k.Up.c2, k.Up.c3, k.E,    k.tau};
    }

    static value_t uu(std::vector<value_t> const& y)
    {
        return y[0] * y[4] + y[1] * y[5] + y[2] * y[6] + y[3] * y[7];
    }
    static value_t dtds(std::vector<value_t> const& y)
    {
        return y[0] * y[0] + y[1] * y[1] + y[2] * y[2] + y[3] * y[3];
    }
    static value_t d2tds2(std::vector<value_t> const& y) { return value_t(2.0) * uu(y); }
    static value_t time(std::vector<value_t> const& y) { return y[9] + uu(y) / y[8]; }

    void check_bound() const
    {
        if (!(y_[8] < value_t(0.0)))
            throw std::runtime_error(
                "ks_propagator: the orbit is no longer bound (energy >= 0)");
    }

    // the product U e1, a rearrangement of U's components: through operator* the zeros of
    // e1 are multiplied as well, a few percent of the right-hand side
    static mvec3d_u times_e1(mvec3d_e const& U)
    {
        return mvec3d_u{U.c0, -U.c3, U.c2, U.c1};
    }

    // the right-hand side in s, the shared-W form of the spinor equation
    void rhs(std::vector<value_t> const& y, std::vector<value_t>& d) const
    {
        using namespace ega; // the ega products, contractions and basis vectors
        mvec3d_e const U{y[0], y[1], y[2], y[3]}, Up{y[4], y[5], y[6], y[7]};
        value_t const E = y[8];
        mvec3d_e Upp = (value_t(0.5) * E) * U;
        value_t dE = 0.0;
        value_t dtau = -gm_ / (value_t(2.0) * E);
        if (force_) {
            value_t const r = ega::nrm_sq(U);
            auto const Ur = ega::rev(U);
            auto const W = times_e1(U);
            vec3d const x = gr1(W * Ur);
            vec3d const w = gr1(times_e1(Up) * Ur); // r v / 2
            value_t const u_u = uu(y);
            vec3d const fx = force_(x, (value_t(2.0) / r) * w, y[9] + u_u / E);
            Upp = Upp + (value_t(0.5) * r) * mvec3d_e(fx * W);
            dE = value_t(2.0) * value_t(ega::dot(w, fx));
            dtau +=
                -r * value_t(ega::dot(fx, x)) / (value_t(2.0) * E) + u_u * dE / (E * E);
        }
        d[0] = Up.c0;
        d[1] = Up.c1;
        d[2] = Up.c2;
        d[3] = Up.c3;
        d[4] = Upp.c0;
        d[5] = Upp.c1;
        d[6] = Upp.c2;
        d[7] = Upp.c3;
        d[8] = dE;
        d[9] = dtau;
    }

    // the last step: its length by Newton's method on t(s), from the quadratic guess
    template <typename F> void land(F& f, value_t t)
    {
        std::vector<value_t> const y0 = y_;
        value_t const s0 = s_;
        value_t const D = t - time(y0);
        if (!(D > value_t(0.0))) return;
        value_t const r = dtds(y0), rp = d2tds2(y0);
        value_t const disc = r * r + value_t(2.0) * rp * D;
        value_t ds =
            (disc > value_t(0.0)) ? value_t(2.0) * D / (r + std::sqrt(disc)) : D / r;
        value_t const tol =
            value_t(4.0) * std::numeric_limits<value_t>::epsilon() * std::abs(t);
        for (int it = 0; it < 8; ++it) {
            y_ = y0;
            s_ = integ_.step_fixed(f, y_, s0, ds);
            value_t const err = t - time(y_);
            if (std::abs(err) <= tol) break;
            ds += err / dtds(y_);
        }
        check_bound();
    }

    value_t gm_;
    force_fn force_;
    value_t rtol_;
    dop853_integrator integ_;
    std::vector<value_t> y_;    // U, U', E, tau
    std::vector<value_t> atol_; // rtol times each component's size at the start
    value_t s_{0.0};            // the fictitious time
    value_t s_rev_{0.0};        // its length for one revolution
    value_t ds_{0.0};           // the step the integrator suggests next
    value_t t_{0.0};            // the time of the current state
};

} // namespace hd::ga

// Printing support for the types above -- at the very end, as in ga_usr_geodesics.hpp:
// ga_fmt_orbits.hpp includes this header back, and its specialisations need the types.
#include "detail/fmt/ga_fmt_orbits.hpp"
