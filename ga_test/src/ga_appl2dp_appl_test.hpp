// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <tuple>
#include <vector>

#include "fmt/chrono.h"  // chrono support
#include "fmt/format.h"  // formatting
#include "fmt/ostream.h" // ostream support
#include "fmt/ranges.h"  // support printing of (nested) containers & tuples

// include functions to be tested
#include "ga/ga_pga.hpp"

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::pga; // use specific operations of PGA (Projective GA)


/////////////////////////////////////////////////////////////////////////////////////////
// projective geometric algebra pga2dp application tests
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("PGA2DP: application tests")
{

    TEST_CASE("pga2dp: application tests - Ackermann steering angle application")
    {
        fmt::println("pga2dp: application tests - Ackermann steering angle application");

        // wheel positions rear (pr) and front (pf)
        constexpr double track = 2.0;
        constexpr double wheelbase = 3.0;
        // wheel positions (r: rear, f: front, l:left, r:right )
        auto p_rl = point2dp{-0.5 * track, 0, 1};
        auto p_rr = point2dp{0.5 * track, 0, 1};
        auto p_fl = point2dp{-0.5 * track, wheelbase, 1};
        auto p_fr = point2dp{0.5 * track, wheelbase, 1};

        // rear axis - connecting left and right rear wheels
        auto axis_r = unitize(join(p_rl, p_rr));

        const int step_max = 10;
        const double max_angle_deg = 25;

        // right front wheel direction defines turning angle
        for (int n = -step_max; n <= step_max; ++n) {

            // steering angle phi_fr of right front wheel
            double phi_fr = n * deg2rad(max_angle_deg) / step_max;

            // axis of right front wheel defined by postion and direction
            auto axis_fr = unitize(wdg(p_fr, vec2dp(cos(phi_fr), sin(phi_fr), 0)));

            // turning center is intersection point of both axis
            auto turn_ctr = rwdg(axis_r, axis_fr);
            // unitize to get projective point for phi_fr != 0 (i.e. not at infinity)
            if (abs(turn_ctr.z) > eps) {
                turn_ctr = unitize(turn_ctr);
            }

            // now create axis_fl from turning point and position of left front wheel
            auto axis_fl = unitize(join(turn_ctr, p_fl));

            // steering angle of the left front wheel, positive to the left as phi_fr
            double const phi_fl = angle(axis_r, axis_fl) - (phi_fr <= 0.0 ? pi : 0.0);

            fmt::print("n = {:>3}", n);
            fmt::print(", phi_fl = {:>-5.1f}°", rad2deg(phi_fl));
            fmt::print(", phi_fr = {:>-5.1f}°", rad2deg(phi_fr));
            fmt::println(", turn_ctr = {:>-8.3f}", turn_ctr);

            if (n == 0) { // straight on: the axes are parallel, their point at infinity
                CHECK(std::abs(turn_ctr.z) < eps);
                CHECK(std::abs(turn_ctr.y) < eps);
                CHECK(std::abs(phi_fl) < eps);
                continue;
            }
            // from the right triangles of a drawing: the center on the rear axis, and
            // Ackermann's condition, cot(phi_fr) - cot(phi_fl) = track / wheelbase
            CHECK(is_close(turn_ctr,
                           vec2dp{0.5 * track - wheelbase / std::tan(phi_fr), 0, 1}));
            CHECK(1.0 / std::tan(phi_fr) - 1.0 / std::tan(phi_fl) ==
                  doctest::Approx(track / wheelbase).epsilon(1e-12));
        }
        fmt::println("");
    }

    TEST_CASE("pga2dp: application tests - Four wheel steering angle application")
    {
        fmt::println("pga2dp: application tests - Four wheel steering angle application");

        // wheel positions rear (pr) and front (pf)
        constexpr double track = 2.0;
        constexpr double wheelbase = 3.0;
        // wheel positions (r: rear, f: front, l:left, r:right )
        auto p_rl = point2dp{-0.5 * track, 0, 1};
        auto p_rr = point2dp{0.5 * track, 0, 1};
        auto p_fl = point2dp{-0.5 * track, wheelbase, 1};
        auto p_fr = point2dp{0.5 * track, wheelbase, 1};

        // rear axis - virtually set to 20% of wheelbase in front of rear wheels
        auto axis_r = unitize(wdg(point2dp{0, 0.2 * wheelbase, 1}, vec2dp{1, 0, 0}));

        const int step_max = 10;
        const double max_angle_deg = 25;

        // right front wheel direction defines turning angle
        for (int n = -step_max; n <= step_max; ++n) {

            // steering angle phi_fr of right front wheel
            double phi_fr = n * deg2rad(max_angle_deg) / step_max;

            // axis of right front wheel defined by postion and direction
            auto axis_fr = unitize(wdg(p_fr, vec2dp(cos(phi_fr), sin(phi_fr), 0)));

            // turning center is intersection point of both axis
            auto turn_ctr = rwdg(axis_r, axis_fr);
            // unitize to get projective point for phi_fr != 0 (i.e. not at infinity)
            if (abs(turn_ctr.z) > eps) {
                turn_ctr = unitize(turn_ctr);
            }

            // now create axis from turning point and position of remaining wheels
            auto axis_fl = unitize(join(turn_ctr, p_fl));
            auto axis_rl = unitize(join(turn_ctr, p_rl));
            auto axis_rr = unitize(join(turn_ctr, p_rr));

            // steering angles, positive to the left
            double const half_turn = phi_fr <= 0.0 ? pi : 0.0;
            double const phi_fl = angle(axis_r, axis_fl) - half_turn;
            double const phi_rl = half_turn - angle(axis_r, axis_rl);
            double const phi_rr = half_turn - angle(axis_r, axis_rr);

            fmt::print("n = {:>3}", n);
            fmt::print(", phi_fl = {:>-5.1f}°", rad2deg(phi_fl));
            fmt::print(", phi_fr = {:>-5.1f}°", rad2deg(phi_fr));
            fmt::println(", turn_ctr = {:>-8.3f}", turn_ctr);

            fmt::print("         phi_rl = {:>-5.1f}°", rad2deg(phi_rl));
            fmt::println(", phi_rr = {:>-5.1f}°", rad2deg(phi_rr));

            if (n == 0) { // straight on: the axes are parallel, their point at infinity
                CHECK(std::abs(turn_ctr.z) < eps);
                CHECK(std::abs(phi_fl) < eps);
                CHECK(std::abs(phi_rl) < eps);
                CHECK(std::abs(phi_rr) < eps);
                continue;
            }
            // from the right triangles of a drawing: the center on the virtual rear axis,
            // and every wheel's axis pointing at it
            double const xc = 0.5 * track - 0.8 * wheelbase / std::tan(phi_fr);
            double const yc = 0.2 * wheelbase;
            CHECK(is_close(turn_ctr, vec2dp{xc, yc, 1}));
            CHECK(std::tan(phi_fl) ==
                  doctest::Approx((p_fl.y - yc) / (p_fl.x - xc)).epsilon(1e-12));
            CHECK(std::tan(phi_rl) ==
                  doctest::Approx((p_rl.y - yc) / (p_rl.x - xc)).epsilon(1e-12));
            CHECK(std::tan(phi_rr) ==
                  doctest::Approx((p_rr.y - yc) / (p_rr.x - xc)).epsilon(1e-12));
            // the rear wheels turn against the front ones
            CHECK(phi_rl * phi_fr < 0.0);
            CHECK(phi_rr * phi_fr < 0.0);
        }
        fmt::println("");
    }

    TEST_CASE("pga2dp: application tests - turning circle with rear wheel steering")
    {
        fmt::println(
            "pga2dp: application tests - turning circle with rear wheel steering");

        // How much smaller does the turning circle of a car get when its rear wheels turn
        // by up to 5 degrees against the front wheels, at the same largest steering angle
        // of the front wheels?
        //
        // Every wheel rolls perpendicular to its axle, so the car turns about the point
        // in which all axles meet. Two of them determine it: the inner front wheel's,
        // which reaches the largest steering angle first, and the rear one, taken at the
        // middle between the rear wheels. The turning circle (curb to curb) is the circle
        // of the wheel farthest from that point, the outer front wheel.
        //
        // The car is a typical passenger car: x points to the right, y forward, the
        // origin is the middle between the rear wheels, and it turns left.
        constexpr double track = 1.6;
        constexpr double wheelbase = 2.9;
        auto const p_rl = point2dp{-0.5 * track, 0, 1};
        auto const p_rr = point2dp{0.5 * track, 0, 1};
        auto const p_fl = point2dp{-0.5 * track, wheelbase, 1}; // the inner front wheel
        auto const p_fr = point2dp{0.5 * track, wheelbase, 1};  // the outer front wheel

        // the axle of a wheel at P with the steering angle phi, positive to the left
        auto const axle = [](point2dp const& P, double phi) {
            return wdg(P, vec2dp{cos(phi), sin(phi), 0});
        };
        // the turning center, a point at infinity (weight zero) when the axles are
        // parallel: the car then moves straight on, without a case of its own
        auto const turn_center = [&](double phi_front, double phi_rear) {
            return rwdg(axle(p_fl, phi_front), axle(O_2dp, phi_rear));
        };
        auto const turning_circle = [&](double phi_front, double phi_rear) {
            auto const ctr = unitize(turn_center(phi_front, phi_rear));
            double radius = 0.0;
            for (auto const& wheel : {p_rl, p_rr, p_fl, p_fr}) {
                radius = std::max(radius, double(to_val(bulk_nrm(wheel - ctr))));
            }
            return 2.0 * radius;
        };
        // the same from the two right triangles of a drawing, without the algebra; it
        // divides by zero where the axles are parallel
        auto const turning_circle_ref = [&](double phi_front, double phi_rear) {
            double const tf = std::tan(phi_front);
            double const tr = std::tan(phi_rear);
            double const x =
                (wheelbase + 0.5 * track * tf) / (tf - tr); // left of the car
            double const y = -x * tr;                       // ahead of the rear wheels
            return 2.0 * std::hypot(x + 0.5 * track, wheelbase - y);
        };

        double const phi_front = deg2rad(40.0); // the largest angle of the front wheels
        double const phi_rear = deg2rad(5.0);   // the largest angle of the rear wheels

        double const classical = turning_circle(phi_front, 0.0);
        double const opposite = turning_circle(phi_front, -phi_rear);
        double const same = turning_circle(phi_front, phi_rear);
        fmt::println("    front wheels {:.0f}°, rear wheels fixed:             {:5.2f} m",
                     rad2deg(phi_front), classical);
        fmt::println(
            "    front wheels {:.0f}°, rear wheels {:.0f}° the other way:  {:5.2f} m",
            rad2deg(phi_front), rad2deg(phi_rear), opposite);
        fmt::println(
            "    front wheels {:.0f}°, rear wheels {:.0f}° the same way:   {:5.2f} m",
            rad2deg(phi_front), rad2deg(phi_rear), same);

        // one meter less against the front wheels, which is what a car does when it is
        // parked; more with them, which is what it does at high speed
        CHECK(std::abs(classical - 11.66) < 0.005);
        CHECK(std::abs(opposite - 10.63) < 0.005);
        CHECK(std::abs(same - 12.93) < 0.005);

        // the rear wheels bring the turning center closer to the car and move it forward
        auto const ctr_classical = unitize(turn_center(phi_front, 0.0));
        auto const ctr_opposite = unitize(turn_center(phi_front, -phi_rear));
        fmt::println("    turning center: {:.3f} -> {:.3f}", ctr_classical, ctr_opposite);
        CHECK(std::abs(ctr_classical.x + 4.256) < 0.0005);
        CHECK(std::abs(ctr_classical.y) < eps);
        CHECK(std::abs(ctr_opposite.x + 3.854) < 0.0005);
        CHECK(std::abs(ctr_opposite.y - 0.337) < 0.0005);

        // The other wheels follow: the axle of each is its join with the turning center.
        // The outer front wheel turns less than the inner one, the inner rear wheel more
        // than the outer one.
        auto const steering_angle = [&](point2dp const& P, vec2dp const& ctr) {
            auto const a = att(join(ctr, P)); // from the center to the wheel
            return rad2deg(std::atan2(a.y, a.x));
        };
        double const deg_fl = steering_angle(p_fl, ctr_opposite);
        double const deg_fr = steering_angle(p_fr, ctr_opposite);
        double const deg_rl = steering_angle(p_rl, ctr_opposite);
        double const deg_rr = steering_angle(p_rr, ctr_opposite);
        fmt::println("    steering angles: front {:.1f}° and {:.1f}°, rear {:.1f}° and "
                     "{:.1f}°",
                     deg_fl, deg_fr, deg_rl, deg_rr);
        CHECK(std::abs(deg_fl - 40.0) < 1.0e-10);
        CHECK(deg_fr < deg_fl);
        CHECK(deg_rl < -5.0);
        CHECK(deg_rr > -5.0);

        // the smaller the largest angle of the front wheels, the more the rear ones help
        fmt::println("    front   rear fixed   rear {:.0f}°   smaller by",
                     rad2deg(phi_rear));
        double last_gain = std::numeric_limits<double>::max();
        for (int deg = 20; deg <= 50; deg += 5) {
            double const phi = deg2rad(double(deg));
            double const d0 = turning_circle(phi, 0.0);
            double const d5 = turning_circle(phi, -phi_rear);
            fmt::println("    {:>4}°   {:7.2f} m   {:5.2f} m   {:.2f} m, {:4.1f} %", deg,
                         d0, d5, d0 - d5, 100.0 * (1.0 - d5 / d0));
            CHECK(std::abs(d0 - turning_circle_ref(phi, 0.0)) < 1.0e-12);
            CHECK(std::abs(d5 - turning_circle_ref(phi, -phi_rear)) < 1.0e-12);
            CHECK(d0 - d5 > 0.0);
            CHECK(d0 - d5 < last_gain);
            last_gain = d0 - d5;
        }

        // All wheels at the same angle: the axles are parallel, and their meet is the
        // point at infinity in the axles' direction. The car moves sideways without
        // turning. Straight ahead is the same case with the angle zero.
        for (double const phi : {0.0, phi_rear}) {
            auto const ctr = turn_center(phi, phi);
            CHECK(std::abs(ctr.z) < eps);
            CHECK(is_congruent(ctr, vec2dp{cos(phi), sin(phi), 0}));
        }
        fmt::println("");
    }

    TEST_CASE("pga2dp: application tests - force and moment")
    {
        fmt::println("pga2dp: application tests - force and moment");

        // a line modelling a force and its moment w.r.t. an arbitrary point:
        // ------------------------------------------------------------------

        // point P the force is acting at (position as projective point)
        auto P = vec2dp{2, 1, 1};

        // force vector (contains direction and magnitude)
        auto f = vec2dp{3, 1, 0};
        f = f / to_val(bulk_nrm(f)) * 2.0; // force of 2 N in direction of f

        // resulting force line L modelling force and moment (bivector = bound line)
        auto L = wdg(P, f);

        // reference point R for moment calculation
        auto R = vec2dp{4, 0.5, 1};

        // a free bivector modelling a free moment of 4 Nm, e.g. generated by a force pair
        auto B = bivec2dp(0, 0, 4);

        // operations to retrieve the force f from force line L:
        // -----------------------------------------------------

        auto F = att(L); // direction and magnitude of force

        // moment of force line at reference point R, just from line and reference point
        // distance of R to L calculated from orthogonal projection of R onto L
        // moment = force ^ lever arm
        auto d = ortho_proj2dp(R, L) - R;
        auto M_LR = wdg(d, F); // lever arm ^ force

        // alternative approach: calculate moment from support point D and f
        // => L = P ^ f = |P|*sin(P,f)*|f| = |D|*|f| = D ^ f
        //                                   (with D as perpendicular distance to point)
        // However, this needs a known point D on the line (best option if D is known)
        // or D could be obtained from: L = D ^ f via the inverse of f = f^(-1)
        // => D = L * f^(-1) = gr1(L * inv(att(L))
        //    D is the support, if R is the origin, but R can be an arbitrary point
        //
        // The resulting moment on the point R is M = d ^ f = (D - R) ^ att(L)
        //
        auto M_LR_calc = wdg(gr1(L * inv(F)) - R, F);

        fmt::println("point P = {}", P);
        fmt::println("f       = {}", f);
        fmt::println("force line L = {}", L);
        fmt::println("sup(L) = {}", sup(L));
        fmt::println("");
        fmt::println("reference point R  = {}", R);
        fmt::println("distance to line d = {}", d);
        fmt::println("");
        fmt::println("retrieved force F  = att(L) = {}", F);
        fmt::println("retrieved force F  = rwdg(L, H_2dp) = {}", rwdg(L, H_2dp));
        fmt::println("retrieved D = L*inv(att(L)) = {}", L * inv(att(L)));
        fmt::println("retrieved D = gr1(L*inv(att(L))) = {}", gr1(L * inv(att(L))));
        fmt::println("retrieved d = to_val(bulk_nrm(D)) = {}",
                     to_val(bulk_nrm(gr1(L * inv(att(L))))));
        fmt::println("");
        fmt::println("moment at R:  M_LR = (proj(R, L) - R) ^ F = {}", M_LR);
        fmt::println("altern. calc. M_LR_calc                   = {}", M_LR_calc);
        fmt::println("");
        double M_LR_calc_free = 0.0;
        if (att(B) == vec2dp{}) { // identified a free moment, which acts on any point
            M_LR_calc_free = B.z;
        }
        fmt::println("calc. of free moment at R from bivector B = {}", M_LR_calc_free);


        CHECK(gr0(f * inv(f)) == scalar2dp{1});
        CHECK(gr2(f * inv(f)) == bivec2dp{});

        CHECK(f == F);
#if defined(_HD_GA_FAST_PROJECTION_ON_UNITIZED)
        // the right-hand side is scale-invariant in L, sup() in this build is not (it is
        // ortho_proj2dp(origin, L) and inherits its "the target is unitized"
        // precondition), so the line is unitized here
        CHECK(sup(bivec2dp(unitize(L))) == gr1(L * inv(att(L))));
#else
        CHECK(sup(L) == gr1(L * inv(att(L))));
#endif
        CHECK(pscalar2dp{0.0} == gr3(L * inv(att(L))));

        fmt::println("");
    }

} // PGA 2DP Application Tests