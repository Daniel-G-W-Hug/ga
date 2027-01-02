// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "ga/ga_usr_motion_laws.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

/////////////////////////////////////////////////////////////////////////////////////////
// Motions built from parts with their own laws of time, and a curve by the distance
// travelled (ga/ga_usr_motion_laws.hpp), in the plane and in space by the same functions.
// Included after ga_pga_motion_curve_test.hpp, whose motion_space, apart, size, draw and
// journey it uses.
/////////////////////////////////////////////////////////////////////////////////////////

namespace motion_curves {

// the part of a turn about an axis through Q (in the plane: about Q)
template <int D> auto turn_part(vec3d const& Q, vec3d const& axis, law_state const& u)
{
    if constexpr (D == 2) {
        (void)axis;
        return turning(vec2dp(Q.x, Q.y, 1.0), u);
    }
    else {
        return turning(wdg(vec3dp(Q, 1.0), vec3dp(axis, 0.0)), u);
    }
}
template <int D> auto shift_part(vec3d const& d, law_state const& u)
{
    if constexpr (D == 2) return shifting(vec2dp(d.x, d.y, 0.0), u);
    else return shifting(vec3dp(d, 0.0), u);
}

// a position by a formula: x, its two derivatives, and y with a constant rate
template <int D> auto located_part(value_t x, value_t v, value_t a, value_t y, value_t w)
{
    if constexpr (D == 2) return located(vec2d(x, y), vec2d(v, w), vec2d(a, 0));
    else return located(vec3d(x, y, 2 * y), vec3d(v, w, 2 * w), vec3d(a, 0, 0));
}

template <int D> auto body_origin()
{
    if constexpr (D == 2) return vec2dp(0, 0, 1);
    else return vec3dp(0, 0, 0, 1);
}

// how far twist and accel of a motion are from central differences of its pose and twist,
// at steps d and d/2: the ratio is 4 where they are its derivatives
template <int D, typename Motion>
std::array<value_t, 4> difference_ratios(Motion const& motion, value_t from, value_t to)
{
    std::array<value_t, 2> off_v{}, off_a{};
    for (int n = 0; n < 2; ++n) {
        value_t const d = n ? 1e-3 : 2e-3;
        for (int k = 1; k < 20; ++k) {
            value_t const t = from + (to - from) * value_t(k) / 20 + value_t(0.0031);
            auto const now = motion(t), a = motion(t - d), b = motion(t + d);
            off_v[n] =
                std::max(off_v[n], size<D>((0.5 / d) * motion_error_body(a.pose, b.pose) -
                                           now.twist));
            off_a[n] =
                std::max(off_a[n], size<D>((0.5 / d) * (b.twist - a.twist) - now.accel));
        }
    }
    return {off_v[0] / off_v[1], off_a[0] / off_a[1], off_v[1], off_a[1]};
}

} // namespace motion_curves

TEST_SUITE("PGA motion laws")
{
    using namespace motion_curves;

    auto const in_both = [](auto check) {
        check.template operator()<2>();
        check.template operator()<3>();
    };

    TEST_CASE("time_law: from standstill to standstill")
    {
        auto const L = time_law::in_time(-3.0, 2.0);
        CHECK(L.duration() == 2.0);
        CHECK(L.at(1.0).value == doctest::Approx(-1.5));
        CHECK(L.at(1.0).rate == doctest::Approx(-3.0 / 2.0 * 15.0 / 8.0));
        CHECK(std::abs(L.at(1.0).accel) < scaled_tol(1e-14));

        // 10 at the speed 2, half a second to reach it and to leave it
        auto const S = time_law::at_speed(10.0, 2.0, 0.5);
        CHECK(S.duration() == doctest::Approx(5.5));
        CHECK(S.at(0.5).value == doctest::Approx(0.5)); // half of speed times ramp
        for (value_t const t : {value_t(0.5), value_t(2.0), value_t(4.99)}) {
            CHECK(S.at(t).rate == doctest::Approx(2.0));
            CHECK(S.at(t).accel == 0.0);
        }
        CHECK(S.at(3.0).value == doctest::Approx(5.5));
        CHECK(S.at(0.25).accel == doctest::Approx(15.0 / 8.0 * 2.0 / 0.5)); // the most
        CHECK(S.at(5.25).accel == doctest::Approx(-15.0 / 8.0 * 2.0 / 0.5));
        // backwards the same with the other sign
        auto const B = time_law::at_speed(-10.0, 2.0, 0.5);
        for (value_t t = 0; t < 6; t += value_t(0.13)) {
            CHECK(B.at(t).value == -S.at(t).value);
            CHECK(B.at(t).rate == -S.at(t).rate);
            CHECK(B.at(t).accel == -S.at(t).accel);
        }
        // too short to reach the speed: two ramps, at the speed that takes
        auto const C = time_law::at_speed(0.6, 2.0, 0.5);
        CHECK(C.duration() == doctest::Approx(1.0));
        CHECK(C.at(0.5).rate == doctest::Approx(1.2));
        CHECK(C.at(0.5).value == doctest::Approx(0.3));
        // without a ramp, and nowhere to go
        CHECK(time_law::at_speed(4.0, 2.0, 0.0).at(1.0).value == doctest::Approx(2.0));
        CHECK(time_law::at_speed(4.0, 2.0, 0.0).duration() == doctest::Approx(2.0));
        CHECK(time_law::at_speed(0.0, 2.0, 0.5).duration() == 0.0);
        CHECK(time_law::at_speed(0.0, 2.0, 0.0).at(1.0).value == 0.0);

        for (auto const& law : {L, S, B, C}) {
            // held before and after, and nothing jumps where the pieces meet
            CHECK(law.at(-1.0).value == 0.0);
            CHECK(law.at(-1.0).rate == 0.0);
            CHECK(law.at(law.duration() + 1).value == law.distance());
            CHECK(law.at(law.duration() + 1).rate == 0.0);
            value_t const e = per_precision(1e-9, 1e-4);
            for (value_t const t : {value_t(0.0), value_t(0.5),
                                    law.duration() - value_t(0.5), law.duration()}) {
                auto const a = law.at(t - e), b = law.at(t + e);
                CHECK(std::abs(a.value - b.value) < per_precision(1e-8, 1e-3));
                CHECK(std::abs(a.rate - b.rate) < per_precision(1e-7, 1e-2));
                CHECK(std::abs(a.accel - b.accel) < per_precision(1e-6, 3e-1));
            }
            if constexpr (value_t_is_double) {
                // rate and acceleration are the derivatives
                value_t const d = 1e-5;
                for (value_t t = 0.0137; t < law.duration(); t += 0.0731) {
                    auto const a = law.at(t - d), b = law.at(t + d), m = law.at(t);
                    CHECK(std::abs((b.value - a.value) / (2 * d) - m.rate) < 1e-7);
                    CHECK(std::abs((b.rate - a.rate) / (2 * d) - m.accel) < 1e-7);
                }
            }
        }
        CHECK(L.at(1.0).offset_by(5.0).value == doctest::Approx(3.5));
        CHECK(L.at(1.0).offset_by(5.0).rate == L.at(1.0).rate);

        value_t const inf = std::numeric_limits<value_t>::infinity();
        CHECK_THROWS_AS(time_law::in_time(1.0, 0.0), std::invalid_argument);
        CHECK_THROWS_AS(time_law::in_time(inf, 1.0), std::invalid_argument);
        CHECK_THROWS_AS(time_law::at_speed(1.0, 0.0, 1.0), std::invalid_argument);
        CHECK_THROWS_AS(time_law::at_speed(1.0, -2.0, 1.0), std::invalid_argument);
        CHECK_THROWS_AS(time_law::at_speed(1.0, 1.0, -1.0), std::invalid_argument);
    }

    TEST_CASE("turning, shifting, compose: three turns along a straight line")
    {
        in_both([]<int D>() {
            using space = motion_space<D>;
            CAPTURE(D);
            auto const angle = time_law::at_speed(3 * 2 * pi, 4.0, 0.5);
            auto const way = time_law::in_time(0.8, angle.duration());
            auto const X = space::point();
            vec3d const along(0.6, 0.8, 0.0), up(0, 0, 1);
            value_t turned = 0;
            auto last = space::turn(0, up);
            value_t const T = angle.duration();
            int const steps = 400;
            for (int k = 0; k <= steps; ++k) {
                value_t const t = T * value_t(k) / steps;
                auto const s = compose(shift_part<D>(along, way.at(t)),
                                       turn_part<D>(vec3d{}, up, angle.at(t)));
                // the origin on the line, where the law says, at its speed
                auto const P = unitize(space::origin(s.pose));
                CHECK(P.x == doctest::Approx(0.6 * way.at(t).value));
                CHECK(P.y == doctest::Approx(0.8 * way.at(t).value));
                auto const v = velocity_at(s, body_origin<D>());
                CHECK(v.x == doctest::Approx(0.6 * way.at(t).rate));
                CHECK(v.y == doctest::Approx(0.8 * way.at(t).rate));
                // another point goes round it besides: speed rate * r across, and the
                // centripetal acceleration
                auto const w = velocity_at(s, X) - v;
                CHECK(space::length(w) ==
                      doctest::Approx(angle.at(t).rate * std::hypot(X.x, X.y)));
                auto const c =
                    acceleration_at(s, X) - acceleration_at(s, body_origin<D>());
                CHECK(space::length(c) ==
                      doctest::Approx(std::hypot(angle.at(t).accel,
                                                 angle.at(t).rate * angle.at(t).rate) *
                                      std::hypot(X.x, X.y)));
                // the turns add up, read from step to step
                turned += space::split(motion_error_body(last, s.pose))[0];
                last = s.pose;
            }
            CHECK(turned == doctest::Approx(3 * 2 * pi).epsilon(1e-4));
            // at the end: shifted, and turned back to where it was
            CHECK(apart<D>(space::shift(0.48, 0.64, 0), last) < scaled_tol(1e-13));
        });
    }

    TEST_CASE("compose, timed: the derivatives of what they build")
    {
        in_both([]<int D>() {
            using space = motion_space<D>;
            CAPTURE(D);
            draw u(21);
            journey<D> const j(u, 5, 100.0), i(u, 4, 80.0);
            typename space::curve const c(j.times, j.poses, curve_ends::free);
            typename space::curve const e(i.times, i.poses, curve_ends::at_rest);
            auto const law = time_law::in_time(i.times.back(), 2.0);
            auto const spin = time_law::at_speed(9.0, 5.0, 0.3);
            auto const motion = [&](value_t t) {
                auto const q = law.at(t);
                return compose(
                    compose(turn_part<D>(vec3d(1, 2, 0), vec3d(1, 1, 2), spin.at(t)),
                            c.at(t)),
                    compose(timed(e.at(q.value), q),
                            located_part<D>(std::sin(3 * t), 3 * std::cos(3 * t),
                                            -9 * std::sin(3 * t), 0.5 * t, 0.5)));
            };
            // in whatever order they are put together
            auto const a = turn_part<D>(vec3d(1, 2, 0), vec3d(1, 1, 2), spin.at(0.7));
            auto const b = c.at(0.7), d = e.at(0.7);
            auto const left = compose(compose(a, b), d),
                       right = compose(a, compose(b, d));
            CHECK(apart<D>(left.pose, right.pose) < scaled_tol(1e-13));
            CHECK(size<D>(left.twist - right.twist) < scaled_tol(1e-12));
            CHECK(size<D>(left.accel - right.accel) < scaled_tol(1e-11));
            // a resting pose in front is another world frame, behind it another body
            // frame
            auto const G = rgpr(space::shift(1, 2, 3), space::turn(0.8, vec3d(1, 2, 2)));
            CHECK(size<D>(compose(resting(G), b).twist - b.twist) < scaled_tol(1e-14));
            auto const X = space::point();
            auto const same = velocity_at(b, unitize(space::moved(X, G))) -
                              velocity_at(compose(b, resting(G)), X);
            CHECK(space::length(same) < scaled_tol(1e-12));

            if constexpr (value_t_is_double) {
                auto const r = difference_ratios<D>(motion, 0.0, 2.0);
                CHECK(r[0] == doctest::Approx(4.0).epsilon(0.03));
                CHECK(r[1] == doctest::Approx(4.0).epsilon(0.03));
                CHECK(r[2] < 1e-2);
                CHECK(r[3] < 1e-1);
                // and the velocity and acceleration of a point
                auto const P = [&](value_t t) {
                    return unitize(space::moved(X, motion(t).pose));
                };
                for (value_t t = 0.11; t < 1.9; t += 0.17) {
                    value_t const h = 1e-4;
                    auto const s = motion(t);
                    auto const v = (0.5 / h) * (P(t + h) - P(t - h));
                    auto const acc = (1 / (h * h)) * (P(t + h) - 2.0 * P(t) + P(t - h));
                    CHECK(space::length(v - velocity_at(s, X)) < 1e-4);
                    CHECK(space::length(acc - acceleration_at(s, X)) < 1e-2);
                }
            }
        });
    }

    TEST_CASE("motion_path: a constant speed along the way")
    {
        in_both([]<int D>() {
            using space = motion_space<D>;
            using path = motion_path<D>;
            CAPTURE(D);
            draw u(22);
            for (int run = 0; run < 6; ++run) {
                journey<D> const j(u, std::size_t(3 + run), 90.0);
                auto const X = (run % 2) ? space::point() : body_origin<D>();
                path const p(typename space::curve(j.times, j.poses, curve_ends::free),
                             X);

                // the length, against a polygon through many points of the way
                value_t polygon = 0;
                auto const at_time = [&](value_t t) {
                    return unitize(space::moved(X, p.curve().at(t).pose));
                };
                int const N = 4000;
                for (int k = 0; k < N; ++k) {
                    value_t const T = j.times.back();
                    polygon += space::length(at_time(T * value_t(k + 1) / N) -
                                             at_time(T * value_t(k) / N));
                }
                CHECK(p.length() == doctest::Approx(polygon).epsilon(1e-5));

                // by the distance the point moves at the speed one
                value_t off = 0;
                for (int k = 0; k <= 200; ++k) {
                    auto const s = p.at(p.length() * value_t(k) / 200);
                    off = std::max(off, std::abs(space::length(velocity_at(s, X)) - 1));
                }
                CHECK(off < scaled_tol(1e-13));
                // the way from s to s + d is d long, to the chord's second order: at most
                // 2.0e-3 of d here, where the way bends most, and a quarter of it with
                // half of d. In float the table of times is good to 5e-4 of the length,
                // and a thousandth of it comes out up to 6 % off
                value_t const chord_tol = per_precision(3e-3, 0.1);
                for (int k = 0; k < 50; ++k) {
                    value_t const s = p.length() * value_t(k) / 50, d = p.length() / 1000;
                    value_t const chord =
                        space::length(at_time(p.time_at(s + d)) - at_time(p.time_at(s)));
                    CHECK(chord == doctest::Approx(d).epsilon(chord_tol).scale(0.0));
                }
                CHECK(p.time_at(0) == j.times.front());
                CHECK(p.time_at(p.length()) == j.times.back());

                // run by a law: from rest to rest, at the speed stated in between
                auto const law = time_law::at_speed(p.length(), 0.5, 0.3);
                for (value_t const t : {value_t(0.3), value_t(0.9), law.duration() / 2}) {
                    auto const s = p.at(law.at(t));
                    CHECK(space::length(velocity_at(s, X)) == doctest::Approx(0.5));
                }
                CHECK(size<D>(p.at(law.at(0)).twist) == 0.0);
                CHECK(size<D>(p.at(law.at(law.duration())).twist) == 0.0);
                CHECK(apart<D>(j.poses.back(), p.at(law.at(law.duration())).pose) <
                      scaled_tol(1e-12));
                if constexpr (value_t_is_double) {
                    auto const r =
                        difference_ratios<D>([&](value_t t) { return p.at(law.at(t)); },
                                             0.05, law.duration() - 0.1);
                    CHECK(r[2] < 1e-3);
                    CHECK(r[3] < 1e-1);
                }
            }
        });
    }

    TEST_CASE("motion_path: a circle, and laps without a stop")
    {
        in_both([]<int D>() {
            using space = motion_space<D>;
            CAPTURE(D);
            // round a circle of radius 2, the poses at uneven angles and uneven times
            std::vector<value_t> const times{0, 1, 2.5, 3.5, 5, 6};
            std::vector<value_t> const angles{0, 50, 130, 200, 290, 360};
            std::vector<typename space::motor> poses;
            for (value_t const a : angles)
                poses.push_back(
                    rgpr(space::turn(deg2rad(a), vec3d(0, 0, 1)), space::shift(2, 0, 0)));
            motion_path<D> const p(
                typename space::curve(times, poses, curve_ends::closed));
            CHECK(p.length() == doctest::Approx(2 * 2 * pi)); // it is the circle

            value_t const speed = 1.5;
            auto const law = time_law::at_speed(3 * p.length(), speed, 0.4);
            CHECK(law.duration() == doctest::Approx(12 * pi / 1.5 + 0.4));
            auto const O = body_origin<D>();
            value_t off_speed = 0, off_bend = 0, off_place = 0;
            for (value_t t = value_t(0.4); t < law.duration() - value_t(0.41);
                 t += value_t(0.05)) {
                auto const s = p.at(law.at(t));
                // the speed and the centripetal acceleration v^2 / r, through the start
                // too
                off_speed = std::max(off_speed,
                                     std::abs(space::length(velocity_at(s, O)) - speed));
                off_bend =
                    std::max(off_bend, std::abs(space::length(acceleration_at(s, O)) -
                                                speed * speed / 2));
                auto const P = unitize(space::origin(s.pose));
                value_t const phi = law.at(t).value / 2;
                off_place = std::max(off_place, std::hypot(P.x - 2 * std::cos(phi),
                                                           P.y - 2 * std::sin(phi)));
            }
            CHECK(off_speed < scaled_tol(1e-12));
            CHECK(off_bend < scaled_tol(1e-9));
            CHECK(off_place < scaled_tol(1e-9));
            // three laps, back at the start, on the other sheet
            auto const end = p.at(law.at(law.duration())).pose;
            CHECK(apart<D>(poses.front(), end) < scaled_tol(1e-11));
            auto const turns = rgpr(rrev(poses.front()), end);
            if constexpr (D == 2) CHECK(turns.c3 == doctest::Approx(-1.0));
            else CHECK(turns.c7 == doctest::Approx(-1.0));
        });
    }

    TEST_CASE("motion laws: what is refused")
    {
        in_both([]<int D>() {
            using space = motion_space<D>;
            using curve = typename space::curve;
            CAPTURE(D);
            auto const A = space::shift(0, 0, 0), B = space::shift(1, 0, 0);
            // a curve at rest has no way at its ends to go by
            CHECK_THROWS_WITH_AS(
                motion_path<D>(curve({0, 1}, {A, B}, curve_ends::at_rest)),
                doctest::Contains("the point stands still"), std::invalid_argument);
            // a point that only turns about itself has none at all
            CHECK_THROWS_AS(
                motion_path<D>(
                    curve({0, 1}, {A, space::turn(1, vec3d(0, 0, 1))}, curve_ends::free)),
                std::invalid_argument);
            motion_path<D> const p(curve({0, 1}, {A, B}, curve_ends::free));
            CHECK(p.length() == doctest::Approx(1.0));
            CHECK_THROWS_AS((void)p.at(value_t(1.1)), std::invalid_argument);
            CHECK_THROWS_AS((void)p.at(value_t(-0.1)), std::invalid_argument);
            CHECK_THROWS_AS((void)shift_part<D>(vec3d{}, law_state{1, 0, 0}),
                            std::invalid_argument);
        });
        CHECK_THROWS_AS((void)turning(vec2dp(1, 0, 0), law_state{1, 0, 0}),
                        std::invalid_argument);
        CHECK_THROWS_AS((void)turning(bivec3dp(0, 0, 0, 1, 0, 0), law_state{1, 0, 0}),
                        std::invalid_argument);
    }
}
