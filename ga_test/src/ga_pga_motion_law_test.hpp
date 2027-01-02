// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "doctest/doctest.h"

#include "ga/ga_usr_motion_laws.hpp"

#include "ga/ga_pga.hpp"
#include "ga_pga_motion_curve_test.hpp" // motion_space, apart, size, draw, journey
#include "ga_test_tolerance.hpp"        // scaled_tol, per_precision, value_t_is_double

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::pga; // use specific operations of PGA (Projective GA)

/////////////////////////////////////////////////////////////////////////////////////////
// Motions built from parts with their own laws of time, and a curve by the distance
// travelled (ga/ga_usr_motion_laws.hpp), in the plane and in space by the same functions.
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
                // half of d. In float the table of times adds its 2e-6 of the length, of
                // which d is a thousandth
                value_t const chord_tol = per_precision(3e-3, 6e-3);
                for (int k = 0; k < 50; ++k) {
                    value_t const s = p.length() * value_t(k) / 50, d = p.length() / 1000;
                    value_t const chord =
                        space::length(at_time(p.time_at(s + d)) - at_time(p.time_at(s)));
                    CHECK(chord == doctest::Approx(d).epsilon(chord_tol).scale(0.0));
                }
                // time_at(s): the distance travelled until then is s, to 1e-12 of the
                // length, in float to some 16 roundings of it. The distance by Gauss's
                // rule over 128 parts of every segment: where the point nearly stops, its
                // speed turns sharply, and 32 parts give it to 3e-11 only
                auto const& gauss = hd::ga::detail::gauss_legendre12();
                // (the parts in double: a time's rounding would be a share of a part)
                auto const travelled = [&](value_t until) {
                    double sum = 0;
                    for (std::size_t k = 0; k + 1 < j.times.size(); ++k) {
                        double const t = double(j.times[k]);
                        double const part = (double(j.times[k + 1]) - t) / 128;
                        for (int i = 0; i < 128; ++i) {
                            double const a = t + i * part;
                            double const half =
                                (std::min(a + part, double(until)) - a) / 2;
                            if (!(half > 0)) return sum;
                            for (std::size_t q = 0; q < gauss.x.size(); ++q) {
                                value_t const at =
                                    value_t(a + half * (double(gauss.x[q]) + 1));
                                sum += half * double(gauss.w[q]) *
                                       double(space::length(
                                           velocity_at(p.curve().at(at), X)));
                            }
                        }
                    }
                    return sum;
                };
                double missed = 0;
                for (int k = 0; k <= 20; ++k) {
                    value_t const s = p.length() * value_t(k) / 20;
                    missed =
                        std::max(missed, std::abs(travelled(p.time_at(s)) - double(s)));
                }
                CHECK(missed < double(per_precision(2e-12, 4e-6) * p.length()));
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

    TEST_CASE("motion_path: times far from zero")
    {
        // A curve that starts late, in seconds since some date say, is the same way. Its
        // times are known to a rounding of theirs, epsilon * t0, and so is the place the
        // point has reached at a distance; the table asks for no more than that.
        in_both([]<int D>() {
            using space = motion_space<D>;
            CAPTURE(D);
            draw u(27);
            auto const X = space::point();
            for (int run = 0; run < 20; ++run) {
                journey<D> const j(u, 5, 90.0);
                auto const from = [&](value_t t0) {
                    auto times = j.times;
                    for (value_t& t : times)
                        t = t0 + std::round(16 * t) / 16; // exact at every t0 below
                    return motion_path<D>(
                        typename space::curve(times, j.poses, curve_ends::free), X);
                };
                auto const p = from(0);
                // a day and a half, and 68 years, in seconds; in float a minute and an
                // hour
                for (value_t const t0 : {per_precision(131072.0, 64.0),
                                         per_precision(2147483648.0, 4096.0)}) {
                    CAPTURE(t0);
                    auto const q = from(t0);
                    value_t const known = std::numeric_limits<value_t>::epsilon() * t0;
                    CHECK(std::abs(q.length() - p.length()) <
                          16 * known + per_precision(1e-11, 1e-5));
                    value_t apart_most = 0;
                    for (int k = 0; k <= 50; ++k) {
                        value_t const part = value_t(k) / 50;
                        auto const at = [&](motion_path<D> const& way) {
                            return unitize(
                                space::moved(X, way.at(part * way.length()).pose));
                        };
                        apart_most = std::max(apart_most, space::length(at(q) - at(p)));
                    }
                    CHECK(apart_most < 32 * known + per_precision(1e-11, 1e-5));
                }
            }
        });
    }

    TEST_CASE("motion_path: a point that nearly stops on a long way")
    {
        // The body turns about a place close to the point for a moment, so the point, 100
        // from the body's origin, all but stops, and the table's panels there become
        // shorter than a rounding of the whole length in float. Poses found by a search
        // (2D: x, y and angle in 1/1024)
        struct way {
            std::vector<value_t> times;
            std::vector<std::array<int, 3>> poses;
        };
        std::vector<way> const ways{{{0, 0.625, 1.625, 2.75, 3.375, 4.5},
                                     {{{627, -58, -872}},
                                      {{-660, -570, 551}},
                                      {{-187, 598, 989}},
                                      {{121, -859, 206}},
                                      {{-447, 611, 754}},
                                      {{254, -270, 613}}}},
                                    {{0, 0.875, 1.875, 2.875, 3.875, 4.625},
                                     {{{716, -768, -810}},
                                      {{-854, -832, -450}},
                                      {{-450, -550, -115}},
                                      {{254, -366, -993}},
                                      {{-450, -235, 210}},
                                      {{-682, 596, -211}}}},
                                    {{0, 1.375, 2.375, 3.375, 4.875, 6.375},
                                     {{{-863, 956, -117}},
                                      {{320, 779, 141}},
                                      {{-117, 1024, 860}},
                                      {{-267, 31, 241}},
                                      {{-415, 846, 22}},
                                      {{-540, 992, -225}}}}};
        for (auto const& w : ways) {
            std::vector<mvec2dp_u> poses;
            for (auto const& q : w.poses)
                poses.push_back(motor_from_pose2dp(
                    pose2dp{vec2dp(value_t(q[0]) / 1024, value_t(q[1]) / 1024, 1),
                            value_t(q[2]) / 1024}));
            motion_path2dp const p(motion_curve2dp(w.times, poses, curve_ends::free),
                                   vec2dp(100, 0, 1));
            CAPTURE(p.length());
            CHECK(p.point() == vec2dp(100, 0, 1));
            value_t last = w.times.front();
            bool forward = true;
            for (int k = 0; k <= 2000; ++k) {
                value_t const t = p.time_at(p.length() * value_t(k) / 2000);
                forward = forward && t >= last; // false for a NaN
                last = t;
            }
            CHECK(forward);
            CHECK(last == w.times.back());
        }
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
            // measured by the body's origin unless told otherwise, and by a point of
            // weight one whatever weight it is given with
            CHECK(p.point() == body_origin<D>());
            CHECK(motion_path<D>(p.curve(), value_t(2) * body_origin<D>()).point() ==
                  p.point());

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
