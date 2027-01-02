#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <vector>

#include "doctest/doctest.h"

#include "ga/ga_usr_motion_curves.hpp"
#include "ga/ga_usr_motion_laws.hpp"

#include "ga/ga_pga.hpp"
#include "ga_test_tolerance.hpp" // scaled_tol, value_t_is_double

/////////////////////////////////////////////////////////////////////////////////////////
// motion_curve2dp / motion_curve3dp (ga/ga_usr_motion_curves.hpp): the smooth motion
// through given poses. Every property is checked in the plane and in space by the same
// function; motion_space<D> says what differs.
/////////////////////////////////////////////////////////////////////////////////////////

namespace motion_curves {

using namespace hd::ga;
using namespace hd::ga::pga;

template <int D> struct motion_space;

template <> struct motion_space<2> {
    using curve = motion_curve2dp;
    using motor = mvec2dp_u;
    using twist = vec2dp;
    static motor shift(value_t x, value_t y, value_t)
    {
        return get_motor(vec2dp(x, y, 0));
    }
    static motor turn(value_t angle, vec3d const&) { return get_motor(O_2dp, angle); }
    static std::array<value_t, 2> split(twist const& w) // the turning part, the other
    {
        return {std::abs(w.z), std::hypot(w.x, w.y)};
    }
    static vec2dp origin(motor const& M) { return move2dp(O_2dp, M); }
    static vec2dp velocity(twist const& w, motor const& M, vec2dp const& X)
    {
        return rcmt(move2dp(w, M), move2dp(X, M));
    }
    static vec2dp moved(vec2dp const& X, motor const& M) { return move2dp(X, M); }
    static vec2dp point() { return {0.3, -0.2, 1.0}; }
    static value_t length(vec2dp const& v) { return std::hypot(v.x, v.y); }
};

template <> struct motion_space<3> {
    using curve = motion_curve3dp;
    using motor = mvec3dp_e;
    using twist = bivec3dp;
    static motor shift(value_t x, value_t y, value_t z)
    {
        return get_motor(vec3dp(x, y, z, 0));
    }
    static motor turn(value_t angle, vec3d const& axis)
    {
        return get_motor(unitize(join(O_3dp, vec3dp(axis, 0.0))), angle);
    }
    static std::array<value_t, 2> split(twist const& w)
    {
        return {std::hypot(w.vx, w.vy, w.vz), std::hypot(w.mx, w.my, w.mz)};
    }
    static vec3dp origin(motor const& M) { return move3dp(O_3dp, M); }
    static vec3dp velocity(twist const& w, motor const& M, vec3dp const& X)
    {
        return rcmt(move3dp(w, M), move3dp(X, M));
    }
    static vec3dp moved(vec3dp const& X, motor const& M) { return move3dp(X, M); }
    static vec3dp point() { return {0.3, -0.2, 0.5, 1.0}; }
    static value_t length(vec3dp const& v) { return std::hypot(v.x, v.y, v.z); }
};

// the size of a twist, a unit of length weighed as a radian
template <int D> value_t size(typename motion_space<D>::twist const& w)
{
    auto const s = motion_space<D>::split(w);
    return std::hypot(s[0], s[1]);
}

// how far apart two poses are, as a twist's size; a motor and its negative are one pose
template <int D>
value_t apart(typename motion_space<D>::motor const& A,
              typename motion_space<D>::motor const& B)
{
    return size<D>(motion_error_body(A, B));
}

struct draw {
    std::mt19937_64 gen;
    explicit draw(std::uint64_t seed) : gen(seed) {}
    value_t operator()() // on [-1, 1), the same on every platform
    {
        return value_t(2.0 * (double(gen() >> 11) * 0x1.0p-53) - 1.0);
    }
};

// poses a random shift and a turn of up to `turn` degrees apart, their times 0.5 to 1
template <int D> struct journey {
    std::vector<value_t> times{0.0};
    std::vector<typename motion_space<D>::motor> poses;

    journey(draw& u, std::size_t n, double turn, value_t unit = 1.0)
    {
        using space = motion_space<D>;
        auto M = space::shift(0, 0, 0);
        for (std::size_t k = 0; k < n; ++k) {
            poses.push_back(M);
            vec3d const axis(u(), u(), value_t(1.5) + u());
            value_t const x = u(), y = u(), z = u();
            M = unitize(rgpr(M, rgpr(space::shift(unit * x, unit * y, unit * z),
                                     space::turn(deg2rad(value_t(turn)) * u(), axis))));
            if (k + 1 < n) times.push_back(times.back() + value_t(0.75) + u() / 4);
        }
    }
};

} // namespace motion_curves

TEST_SUITE("PGA motion curves")
{
    using namespace motion_curves;

    // runs a check for the plane and for space
    auto const in_both = [](auto check) {
        check.template operator()<2>();
        check.template operator()<3>();
    };

    TEST_CASE("motion_curve: through every pose, velocity and acceleration continuous")
    {
        in_both([]<int D>() {
            using space = motion_space<D>;
            CAPTURE(D);
            draw u(11);
            value_t off = 0, jump_v = 0, jump_a = 0, at_end = 0, kink = 0;
            for (int run = 0; run < 60; ++run) {
                journey<D> const j(u, std::size_t(2 + run % 9), 30.0 + 15.0 * (run % 10));
                bool const rest = (run % 2 == 0);
                typename space::curve const c(
                    j.times, j.poses, rest ? curve_ends::at_rest : curve_ends::free);
                value_t most = 0;
                for (value_t const t : j.times)
                    most =
                        std::max({most, size<D>(c.at(t).twist), size<D>(c.at(t).accel)});
                for (std::size_t k = 0; k < j.times.size(); ++k) {
                    auto const here = c.at(j.times[k]);
                    off = std::max(off, apart<D>(j.poses[k], here.pose));
                    if (k == 0 || k + 1 == j.times.size()) {
                        at_end = std::max(at_end,
                                          size<D>(rest ? here.twist : here.accel) / most);
                        continue;
                    }
                    // the end of the segment before the pose
                    auto const before = c.at(std::nextafter(j.times[k], value_t(-1.0)));
                    jump_v = std::max(jump_v, size<D>(before.twist - here.twist) / most);
                    jump_a = std::max(jump_a, size<D>(before.accel - here.accel) / most);
                    // the motion it replaces: one screw per segment
                    auto const in = motion_error_body(j.poses[k - 1], j.poses[k]);
                    auto const out = motion_error_body(j.poses[k], j.poses[k + 1]);
                    kink = std::max(kink, size<D>(in - out));
                }
            }
            CHECK(off < scaled_tol(1e-13));
            CHECK(jump_v < scaled_tol(1e-13));
            CHECK(jump_a < scaled_tol(2e-12));
            CHECK(at_end < scaled_tol(2e-12));
            CHECK(kink > 1.0); // there the velocity does jump
        });
    }

    TEST_CASE("motion_curve: twist and accel are the derivatives of the pose")
    {
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: central differences");
            return;
        }
        in_both([]<int D>() {
            using space = motion_space<D>;
            CAPTURE(D);
            draw u(12);
            journey<D> const j(u, 5, 120.0);
            typename space::curve const c(j.times, j.poses, curve_ends::free);
            auto const X = space::point();
            // the differences approach the values at their order, two
            std::array<value_t, 3> off_v{}, off_a{}, off_p{};
            std::array<value_t, 3> const steps{4e-3, 2e-3, 1e-3};
            for (std::size_t n = 0; n < 3; ++n) {
                value_t const d = steps[n];
                for (std::size_t k = 0; k + 1 < j.times.size(); ++k) {
                    for (value_t const s : {0.1, 0.45, 0.8}) {
                        value_t const t = j.times[k] + s * (j.times[k + 1] - j.times[k]);
                        auto const now = c.at(t), a = c.at(t - d), b = c.at(t + d);
                        off_v[n] = std::max(
                            off_v[n],
                            size<D>((0.5 / d) * motion_error_body(a.pose, b.pose) -
                                    now.twist));
                        off_a[n] =
                            std::max(off_a[n], size<D>((0.5 / d) * (b.twist - a.twist) -
                                                       now.accel));
                        // and the velocity of a point of the body
                        off_p[n] = std::max(
                            off_p[n],
                            space::length((0.5 / d) * (space::moved(X, b.pose) -
                                                       space::moved(X, a.pose)) -
                                          space::velocity(now.twist, now.pose, X)));
                    }
                }
            }
            for (auto const& off : {off_v, off_a, off_p}) {
                CHECK(off[0] / off[1] == doctest::Approx(4.0).epsilon(0.02));
                CHECK(off[1] / off[2] == doctest::Approx(4.0).epsilon(0.02));
                CHECK(off[2] < 1e-3);
            }
        });
    }

    TEST_CASE(
        "motion_curve: the closed forms -- a screw, the cubic spline, a start and stop")
    {
        in_both([]<int D>() {
            using space = motion_space<D>;
            CAPTURE(D);
            // poses on one screw motion at a constant rate, at uneven times: the motion
            auto const L = rlog_shortest(
                rgpr(space::shift(0.4, -0.2, 0.3), space::turn(0.7, vec3d(0.2, 0.1, 1))));
            auto const M0 = rgpr(space::shift(1, 2, 3), space::turn(0.4, vec3d(1, 0, 1)));
            auto const on_screw = [&](value_t t) { return rgpr(M0, rexp(t * L)); };
            std::vector<value_t> const times{0.0, 0.7, 1.0, 2.2, 3.0};
            std::vector<typename space::motor> poses;
            for (value_t const t : times)
                poses.push_back(on_screw(t));
            typename space::curve const screw(times, poses, curve_ends::free);
            for (value_t const t : {0.0, 0.3, 0.9, 1.7, 2.9, 3.0}) {
                auto const s = screw.at(t);
                CHECK(apart<D>(on_screw(t), s.pose) < scaled_tol(1e-14));
                CHECK(size<D>(s.twist - value_t(2.0) * L) < scaled_tol(1e-13));
                CHECK(size<D>(s.accel) < scaled_tol(1e-12));
            }

            // translations alone: the natural cubic spline through 0, 1, 0, which is
            // 3/2 t - t^3/2 on [0, 1]
            std::vector<typename space::motor> const hop{
                space::shift(0, 0, 0), space::shift(1, 0, 0), space::shift(0, 0, 0)};
            typename space::curve const spline({0, 1, 2}, hop, curve_ends::free);
            auto const x = [&](value_t t) { return space::origin(spline.at(t).pose).x; };
            auto const v = [&](value_t t) {
                auto const s = spline.at(t);
                return space::velocity(s.twist, s.pose, space::origin(hop[0])).x;
            };
            CHECK(x(0.5) == doctest::Approx(0.6875));
            CHECK(x(1.5) == doctest::Approx(0.6875));
            CHECK(v(0.0) == doctest::Approx(1.5));
            CHECK(std::abs(v(1.0)) < scaled_tol(1e-14));
            CHECK(v(0.5) == doctest::Approx(1.125));

            // from rest to rest between two poses: the shortest motion, 3 s^2 - 2 s^3 of
            // it
            std::vector<typename space::motor> const two{M0, on_screw(1.0)};
            typename space::curve const stop({1, 3}, two, curve_ends::at_rest);
            CHECK(apart<D>(on_screw(0.15625), stop.at(1.5).pose) < scaled_tol(1e-14));
            CHECK(apart<D>(on_screw(0.5), stop.at(2.0).pose) < scaled_tol(1e-14));
            CHECK(size<D>(stop.at(1.0).twist) == 0.0);
            CHECK(size<D>(stop.at(3.0).twist) < scaled_tol(1e-15));
            CHECK(size<D>(stop.at(2.0).twist - value_t(1.5) * L) < scaled_tol(1e-14));
        });
    }

    TEST_CASE("motion_curve: independent of the world frame and of the body's point")
    {
        in_both([]<int D>() {
            using space = motion_space<D>;
            CAPTURE(D);
            draw u(13);
            journey<D> const j(u, 5, 110.0);
            auto const G = rgpr(space::shift(3, -2, 5), space::turn(2.5, vec3d(1, 2, 3)));
            std::vector<typename space::motor> world, body, points, turns, body_points;
            auto const only_point = [](typename space::motor const& M) {
                auto const P = unitize(space::origin(M));
                if constexpr (D == 2) return space::shift(P.x, P.y, 0);
                else return space::shift(P.x, P.y, P.z);
            };
            for (auto const& M : j.poses) {
                world.push_back(rgpr(G, M));
                body.push_back(rgpr(M, G));
                // the same poses as a position and an orientation, of two body points
                points.push_back(only_point(M));
                turns.push_back(rgpr(rrev(points.back()), M));
                body_points.push_back(only_point(body.back()));
            }
            using curve = typename space::curve;
            auto const rest = curve_ends::at_rest;
            curve const c(j.times, j.poses, rest), cw(j.times, world, rest),
                cb(j.times, body, rest), cp(j.times, points, rest),
                ct(j.times, turns, rest), cbp(j.times, body_points, rest);
            value_t off_world = 0, off_body = 0, off_twist = 0, off_two = 0;
            for (value_t t = 0; t <= j.times.back(); t += value_t(0.11)) {
                auto const s = c.at(t);
                off_world = std::max(off_world, apart<D>(rgpr(G, s.pose), cw.at(t).pose));
                off_body = std::max(off_body, apart<D>(rgpr(s.pose, G), cb.at(t).pose));
                // a body twist does not see the world frame
                off_twist = std::max(off_twist, size<D>(s.twist - cw.at(t).twist));
                // two curves, for the position of a body point and for the orientation:
                // where the one for the first point puts the second, and where the curve
                // through the second's own positions has it
                auto const two = rgpr(cp.at(t).pose, ct.at(t).pose);
                off_two = std::max(off_two,
                                   space::length(unitize(space::origin(rgpr(two, G))) -
                                                 unitize(space::origin(cbp.at(t).pose))));
            }
            CHECK(off_world < scaled_tol(1e-12));
            CHECK(off_twist < scaled_tol(1e-12));
            CHECK(off_body < scaled_tol(1e-12));
            CHECK(off_two > 0.05);
        });
    }

    TEST_CASE("motion_curve: through samples of a motion, its order")
    {
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: orders of convergence");
            return;
        }
        in_both([]<int D>() {
            using space = motion_space<D>;
            CAPTURE(D);
            auto const motion = [](value_t t) {
                return rgpr(space::shift(std::sin(t), 0.5 * t * t, std::cos(2 * t)),
                            rgpr(space::turn(1.5 * std::sin(0.8 * t), vec3d(0, 0, 1)),
                                 space::turn(t, vec3d(1, 0.3, 0))));
            };
            auto const rate = [&](value_t t) {
                value_t const d = 1e-3; // Richardson, to about 1e-12
                auto const r = [&](value_t e) {
                    return (0.5 / e) * motion_error_body(motion(t - e), motion(t + e));
                };
                return (1.0 / 3.0) * (4.0 * r(0.5 * d) - r(d));
            };
            std::array<value_t, 3> with_all{}, with_ends{}, twist_of{};
            for (std::size_t n = 0; n < 3; ++n) {
                std::size_t const N = std::size_t(8) << n;
                std::vector<value_t> times;
                std::vector<typename space::motor> poses;
                std::vector<typename space::twist> twists;
                for (std::size_t k = 0; k <= N; ++k) {
                    times.push_back(2.0 * value_t(k) / value_t(N));
                    poses.push_back(motion(times.back()));
                    twists.push_back(rate(times.back()));
                }
                typename space::curve const all(times, poses, twists);
                typename space::curve const ends(times, poses, twists.front(),
                                                 twists.back());
                for (value_t t = 0.01; t < 2.0; t += 0.0137) {
                    with_all[n] =
                        std::max(with_all[n], apart<D>(motion(t), all.at(t).pose));
                    with_ends[n] =
                        std::max(with_ends[n], apart<D>(motion(t), ends.at(t).pose));
                    twist_of[n] =
                        std::max(twist_of[n], size<D>(ends.at(t).twist - rate(t)));
                }
            }
            auto const order = [](std::array<value_t, 3> const& e) {
                return std::log2(e[1] / e[2]);
            };
            CHECK(order(with_all) == doctest::Approx(4.0).epsilon(0.05));
            CHECK(order(with_ends) == doctest::Approx(4.0).epsilon(0.05));
            CHECK(order(twist_of) == doctest::Approx(3.0).epsilon(0.07));
            CHECK(with_ends[2] < 1e-5);
        });
    }

    TEST_CASE("motion_curve: twists given at every pose")
    {
        in_both([]<int D>() {
            using space = motion_space<D>;
            CAPTURE(D);
            draw u(14);
            journey<D> const j(u, 6, 90.0);
            typename space::curve const c(j.times, j.poses, curve_ends::free);
            // its own twists give the curve again
            typename space::curve const again(j.times, j.poses, c.twists());
            for (value_t t = 0; t <= j.times.back(); t += value_t(0.17)) {
                CHECK(apart<D>(c.at(t).pose, again.at(t).pose) < scaled_tol(1e-14));
            }
            // one pose moved: with the twists kept, only its two segments move
            auto poses = j.poses;
            poses[3] = rgpr(poses[3], space::shift(0.1, 0.2, 0.0));
            typename space::curve const local(j.times, poses, c.twists());
            typename space::curve const global(j.times, poses, curve_ends::free);
            value_t const early = value_t(0.5) * (j.times[0] + j.times[1]);
            value_t const beside = value_t(0.5) * (j.times[2] + j.times[3]);
            CHECK(apart<D>(c.at(early).pose, local.at(early).pose) < scaled_tol(1e-14));
            CHECK(apart<D>(c.at(early).pose, global.at(early).pose) > 1e-4);
            CHECK(apart<D>(c.at(beside).pose, local.at(beside).pose) > 1e-2);
            // the velocity is continuous and as given, the acceleration is not
            value_t const t = j.times[3];
            auto const before = local.at(std::nextafter(t, value_t(0.0)));
            CHECK(size<D>(local.at(t).twist - c.twists()[3]) < scaled_tol(1e-13));
            CHECK(size<D>(before.twist - c.twists()[3]) < scaled_tol(1e-13));
            CHECK(size<D>(before.accel - local.at(t).accel) > 0.1);
        });
    }

    TEST_CASE("motion_curve: many poses, far turns, any unit of length")
    {
        in_both([]<int D>() {
            using space = motion_space<D>;
            CAPTURE(D);
            draw u(15);
            value_t off = 0, jump = 0;
            for (int run = 0; run < 80; ++run) {
                // up to 175 degrees from pose to pose; lengths in units of 1e-6, 1 and
                // 1e6
                value_t const unit = value_t(std::array{1e-6, 1.0, 1e6}[run % 3]);
                std::size_t const n = (run % 20 == 0) ? 150 : std::size_t(3 + run % 8);
                journey<D> const j(u, n, 175.0, unit);
                typename space::curve const c(
                    j.times, j.poses, run % 2 ? curve_ends::free : curve_ends::at_rest);
                auto const weigh = [&](typename space::twist const& w) {
                    auto const s = space::split(w);
                    return std::hypot(s[0], s[1] / unit);
                };
                value_t most = 0;
                for (value_t const t : j.times)
                    most = std::max(most, weigh(c.at(t).accel));
                for (std::size_t k = 1; k + 1 < n; ++k) {
                    auto const a = c.at(std::nextafter(j.times[k], value_t(-1.0)));
                    auto const b = c.at(j.times[k]);
                    jump = std::max(jump, weigh(a.accel - b.accel) / most);
                    off = std::max(off, weigh(motion_error_body(j.poses[k], b.pose)));
                }
            }
            CHECK(off < scaled_tol(1e-12));
            CHECK(jump < scaled_tol(1e-12));
        });
    }

    TEST_CASE("motion_curve: the sign of a motor, the motors of the curve continuous")
    {
        in_both([]<int D>() {
            using space = motion_space<D>;
            CAPTURE(D);
            draw u(16);
            journey<D> const j(u, 9, 140.0);
            auto mixed = j.poses;
            for (std::size_t k = 0; k < mixed.size(); k += 2)
                mixed[k] = value_t(-3.0) * mixed[k]; // the same pose, not even unit
            typename space::curve const c(j.times, j.poses, curve_ends::free);
            typename space::curve const m(j.times, mixed, curve_ends::free);
            auto last = m.at(0).pose;
            bool continuous = true;
            for (value_t t = 0; t <= j.times.back(); t += value_t(0.01)) {
                auto const s = m.at(t);
                CHECK(apart<D>(c.at(t).pose, s.pose) < scaled_tol(1e-13));
                // neighbors on one sheet: their relative motor is near one, not minus one
                auto const step = rgpr(rrev(last), s.pose);
                if constexpr (D == 2) continuous = continuous && step.c3 > 0.9;
                else continuous = continuous && step.c7 > 0.9;
                last = s.pose;
            }
            CHECK(continuous);
        });
    }

    TEST_CASE("motion_curve2dp: a body through five poses, as the documentation draws it")
    {
        // ga_docu.pdf, "Reading an angle off a motor": position and angle, a pose at
        // every full second, at rest at both ends
        std::vector<std::array<value_t, 3>> const given{
            {0, 0, 0}, {2.2, 0.3, 20}, {3.6, 1.9, 95}, {2.6, 3.6, 170}, {0.4, 3.4, 200}};
        std::vector<mvec2dp_u> poses;
        for (auto const& g : given) {
            poses.push_back(
                rgpr(get_motor(vec2dp(g[0], g[1], 0)), get_motor(O_2dp, deg2rad(g[2]))));
        }
        motion_curve2dp const c({0, 1, 2, 3, 4}, poses, curve_ends::at_rest);
        // one screw motion per segment turns at 20, 75, 75 and 30 degrees per second
        std::array<value_t, 4> const screws{20, 75, 75, 30};
        for (std::size_t k = 0; k < 4; ++k) {
            CHECK(motion_error_body(poses[k], poses[k + 1]).z ==
                  doctest::Approx(deg2rad(screws[k])));
        }
        // the curve's turning rate, continuous, at the poses and at its largest
        std::array<double, 5> const rates{0.0, 0.870, 1.496, 1.000, 0.0};
        for (std::size_t k = 0; k < 5; ++k)
            CHECK(std::abs(c.at(value_t(k)).twist.z - rates[k]) < 1e-3);
        value_t top = 0;
        for (value_t t = 0; t < 4; t += value_t(0.01))
            top = std::max(top, c.at(t).twist.z);
        CHECK(std::abs(top - 1.502) < 1e-3);
        auto const P = unitize(move2dp(O_2dp, c.at(value_t(2.6)).pose));
        CHECK(std::hypot(P.x - 3.358, P.y - 3.062) < 1e-3);
    }

    TEST_CASE(
        "motion_curve3dp: an aircraft in a climbing turn, as the documentation draws it")
    {
        // ga_docu.pdf, "Reading an angle off a motor": position, then heading, climb and
        // bank in degrees, the left wing down; a pose at every full second, free ends
        std::vector<std::array<value_t, 6>> const given{{0, 0, 0, 0, 8, 5},
                                                        {2.1, 0.35, 0.45, 24, 14, 35},
                                                        {3.6, 2, 1.15, 88, 16, 50},
                                                        {2.4, 3.75, 1.85, 155, 14, 35},
                                                        {0.3, 4.2, 2.3, 176, 8, 5}};
        auto about = [](vec3dp const& axis, value_t degrees) {
            return get_motor(join(O_3dp, axis), deg2rad(degrees));
        };
        std::vector<mvec3dp_e> poses;
        for (auto const& g : given) {
            auto const turned =
                rgpr(about(z_dir_3dp, g[3]),
                     rgpr(about(y_dir_3dp, -g[4]), about(x_dir_3dp, -g[5])));
            poses.push_back(rgpr(get_motor(vec3dp(g[0], g[1], g[2], 0)), turned));
        }
        motion_curve3dp const c({0, 1, 2, 3, 4}, poses, curve_ends::free);
        // the bank, read off the left wing and the up direction
        auto bank = [&c](value_t t) {
            auto const M = c.at(t).pose;
            auto const left = move3dp(y_dir_3dp, M);
            auto const up = move3dp(z_dir_3dp, M);
            return rad2deg(std::atan2(-left.z, up.z));
        };
        for (std::size_t k = 0; k < given.size(); ++k)
            CHECK(std::abs(bank(value_t(k)) - given[k][5]) < 1e-3);

        value_t least = 90, most = -90, lean = 90, turn = 90;
        for (int i = 0; i <= 400; ++i) {
            value_t const t = value_t(i) / 100;
            auto const s = c.at(t);
            least = std::min(least, bank(t));
            most = std::max(most, bank(t));
            // seen from above: the path turns left, and the up direction leans to the
            // left
            auto const v = velocity_at(s, O_3dp);
            auto const a = acceleration_at(s, O_3dp);
            auto const up = move3dp(z_dir_3dp, s.pose);
            value_t const speed = std::hypot(v.x, v.y);
            turn = std::min(turn, (v.x * a.y - v.y * a.x) / (speed * speed));
            lean = std::min(lean, rad2deg(std::asin((v.x * up.y - v.y * up.x) / speed)));
        }
        CHECK(least > 4.999);
        CHECK(most < 50.1);
        CHECK(lean > 4.3);  // 4.39 degrees at the end, to the side of the path
        CHECK(turn > 0.02); // 0.025 rad/s at the least: a left turn all along
    }

    TEST_CASE("motion_curve: a closed curve runs on, lap after lap")
    {
        in_both([]<int D>() {
            using space = motion_space<D>;
            using curve = typename space::curve;
            CAPTURE(D);
            draw u(17);
            for (int run = 0; run < 12; ++run) {
                CAPTURE(run);
                // 2 to 7 different poses and the first again, in half the runs as its
                // negative
                std::size_t const n = std::size_t(2 + run % 6);
                journey<D> const j(u, n + 1, 100.0);
                auto poses = j.poses;
                poses.back() = value_t(run % 2 ? -1.0 : 1.0) * poses.front();
                curve const c(j.times, poses, curve_ends::closed);
                CHECK(c.is_closed());
                value_t const T = c.t_end() - c.t_begin();

                // through every pose, and nothing jumps, at the first pose neither
                value_t most = 0, jump = 0, off = 0;
                for (value_t const t : j.times)
                    most =
                        std::max({most, size<D>(c.at(t).twist), size<D>(c.at(t).accel)});
                for (std::size_t k = 0; k <= n; ++k) {
                    value_t const t = j.times[k] + value_t(2.0) * T;
                    auto const a = c.at(t - value_t(1e-15) * T), b = c.at(t);
                    auto const before = c.at(std::nextafter(j.times[k] + T, value_t(0)));
                    off = std::max(off, apart<D>(poses[k], b.pose));
                    jump = std::max(jump, size<D>(before.twist - b.twist) / most);
                    jump = std::max(jump, size<D>(before.accel - b.accel) / most);
                    off = std::max(off, apart<D>(a.pose, b.pose));
                }
                CHECK(off < scaled_tol(1e-12));
                CHECK(jump < scaled_tol(1e-11));

                // the same loop begun at its second pose is the same motion
                std::vector<value_t> times;
                std::vector<typename space::motor> turned;
                for (std::size_t k = 1; k <= n; ++k) {
                    times.push_back(j.times[k]);
                    turned.push_back(poses[k]);
                }
                times.push_back(j.times[1] + T);
                turned.push_back(poses[1]);
                curve const d(times, turned, curve_ends::closed);
                value_t other = 0;
                for (value_t t = value_t(-1.5) * T; t < value_t(2.0) * T; t += T / 23) {
                    other = std::max(other, apart<D>(c.at(t).pose, d.at(t).pose));
                    other =
                        std::max(other, size<D>(c.at(t).accel - d.at(t).accel) / most);
                }
                CHECK(other < scaled_tol(1e-11));

                // over the laps the motors are continuous
                auto last = c.at(-T).pose;
                bool continuous = true;
                for (value_t t = -T; t < value_t(3.0) * T; t += T / 97) {
                    auto const M = c.at(t).pose;
                    auto const step = rgpr(rrev(last), M);
                    if constexpr (D == 2) continuous = continuous && step.c3 > 0.9;
                    else continuous = continuous && step.c7 > 0.9;
                    last = M;
                }
                CHECK(continuous);
            }

            // once round a circle: a lap turns the body, and its motor comes back
            // negative
            std::vector<value_t> times;
            std::vector<typename space::motor> round;
            auto const axis = vec3d(0, 0, 1);
            for (int k = 0; k <= 6; ++k) {
                times.push_back(value_t(k));
                round.push_back(
                    rgpr(space::turn(value_t(k) * pi / 3, axis), space::shift(2, 0, 0)));
            }
            curve const circle(times, round, curve_ends::closed);
            for (value_t t = -7; t < 20; t += value_t(0.37)) {
                auto const at =
                    rgpr(space::turn(t * pi / 3, axis), space::shift(2, 0, 0));
                CHECK(apart<D>(at, circle.at(t).pose) < scaled_tol(1e-12));
                CHECK(size<D>(circle.at(t).accel) < scaled_tol(1e-12));
            }
            auto const lap = rgpr(rrev(circle.at(1).pose), circle.at(7).pose);
            if constexpr (D == 2) CHECK(lap.c3 == doctest::Approx(-1.0));
            else CHECK(lap.c7 == doctest::Approx(-1.0));

            CHECK_THROWS_WITH_AS(
                curve({0, 1, 2}, {round[0], round[1], round[2]}, curve_ends::closed),
                "motion_curve: the last pose of a closed curve must be "
                "the first",
                std::invalid_argument);
            CHECK_THROWS_AS(curve({0, 1}, {round[0], round[0]}, curve_ends::closed),
                            std::invalid_argument);
            value_t const nan = std::numeric_limits<value_t>::quiet_NaN();
            CHECK_THROWS_AS((void)circle.at(nan), std::invalid_argument);
        });
    }

    TEST_CASE("motion_curve: what it refuses")
    {
        in_both([]<int D>() {
            using space = motion_space<D>;
            using curve = typename space::curve;
            CAPTURE(D);
            auto const A = space::shift(0, 0, 0), B = space::shift(1, 0, 0);
            auto const ends = curve_ends::free;
            CHECK_THROWS_WITH_AS(curve({0.0}, {A}, ends),
                                 "motion_curve: needs at least two poses",
                                 std::invalid_argument);
            CHECK_THROWS_WITH_AS(curve({0, 1, 2}, {A, B}, ends),
                                 "motion_curve: 3 times for 2 poses",
                                 std::invalid_argument);
            CHECK_THROWS_WITH_AS(curve({0, 1, 1}, {A, B, A}, ends),
                                 "motion_curve: the times must increase, time 2 does not",
                                 std::invalid_argument);
            value_t const nan = std::numeric_limits<value_t>::quiet_NaN();
            CHECK_THROWS_AS(curve({0, nan}, {A, B}, ends), std::invalid_argument);
            CHECK_THROWS_WITH_AS(
                curve({0, 1}, {A, B}, std::vector<typename space::twist>(3)),
                "motion_curve: 3 twists for 2 poses", std::invalid_argument);
            CHECK_THROWS_WITH_AS(
                curve({0, 1}, {A, typename space::motor{}}, ends),
                "motion_curve: pose 1 is a motor without weight, no pose",
                std::invalid_argument);

            // a time outside; rounding at the ends is not
            curve const c({1, 2}, {A, B}, ends);
            CHECK_THROWS_AS((void)c.at(0.9), std::invalid_argument);
            CHECK_THROWS_AS((void)c.at(2.1), std::invalid_argument);
            CHECK_THROWS_AS((void)c.at(nan), std::invalid_argument);
            CHECK(apart<D>(c.at(std::nextafter(value_t(2.0), value_t(3.0))).pose, B) <
                  scaled_tol(1e-15));
            CHECK(c.t_begin() == 1.0);
            CHECK(c.t_end() == 2.0);

            // a quick half turn, then a hundred times as long for the next: the body
            // would have to spin on and back
            auto const T = space::turn(3.0, vec3d(0, 0, 1));
            CHECK_THROWS_AS(curve({0, 0.01, 1.01, 2.01}, {A, T, rgpr(T, T), A}, ends),
                            std::runtime_error);
        });
    }
}
