// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// The numbers of the tutorial, ga_docu/ga_tutorial.pdf: every value its text, figures and
// code lines state, one test case per section, in the order of the text.
//
// shown(x) is the object as the tutorial prints it, rounded to four digits: it pins the
// type's name as well as the values. Where rounding leaves a 1e-16 in the place of a
// zero, the objects are compared instead. The second suite checks what the text states in
// general, beyond its example. The tutorial's program is checked separately, by the
// target ga_tutorial (see CMakeLists.txt).
/////////////////////////////////////////////////////////////////////////////////////////

#include <array>
#include <cmath>
#include <string>
#include <utility>

#include "doctest/doctest.h"
#include "fmt/format.h"

#include "ga/ga_ega.hpp"
#include "ga/ga_pga.hpp"

namespace tutorial {

template <class X> std::string shown(X const& x) { return fmt::format("{:.4g}", x); }

// vectors, or the coordinates of points, in general position
inline constexpr std::array<std::pair<double, double>, 6> samples{
    {{2, 1}, {2, 4}, {-1, 3}, {0.5, -2}, {-3, -1.7}, {6, -0.4}}};

} // namespace tutorial

TEST_SUITE("the tutorial's numbers")
{
    using doctest::Approx;
    using tutorial::shown;

    TEST_CASE("tutorial: two vectors span an area")
    {
        using namespace hd::ga;
        using namespace hd::ga::ega;
        vec2d const a{2, 1}, b{2, 4};

        CHECK(wdg(e1_2d, e2_2d) == e12_2d);
        CHECK(wdg(e2_2d, e1_2d) == -e12_2d);
        CHECK(shown(wdg(a, b)) == "PScalar2d(6)");
        CHECK(shown(wdg(b, a)) == "PScalar2d(-6)");
        CHECK(shown(b + a) == "Vec2d(4,5)");
        CHECK(shown(wdg(a, b + a)) == "PScalar2d(6)");
        // try it: the corners (0,0), (1,3), (4,1)
        CHECK(shown(wdg(vec2d{1, 3}, vec2d{4, 1})) == "PScalar2d(-11)");
    }

    TEST_CASE("tutorial: one product with both")
    {
        using namespace hd::ga;
        using namespace hd::ga::ega;
        vec2d const a{2, 1}, b{2, 4};

        CHECK(double(dot(a, b)) == Approx(8));
        CHECK(double(nrm(a)) * double(nrm(b)) == Approx(10));
        CHECK(rad2deg(std::atan2(6.0, 8.0)) == Approx(36.87).epsilon(1e-4));
        CHECK(double(dot(a, b)) == Approx(10 * std::cos(std::atan2(6.0, 8.0))));
        CHECK(shown(a * b) == "MVec2d_E(8,6)");
        CHECK(shown(b * a) == "MVec2d_E(8,-6)");

        // the product table, row by row
        CHECK(shown(e1_2d * e1_2d) == "MVec2d_E(1,0)");
        CHECK(shown(e1_2d * e2_2d) == "MVec2d_E(0,1)");
        CHECK(e1_2d * e12_2d == e2_2d);
        CHECK(shown(e2_2d * e1_2d) == "MVec2d_E(0,-1)");
        CHECK(shown(e2_2d * e2_2d) == "MVec2d_E(1,0)");
        CHECK(e2_2d * e12_2d == -e1_2d);
        CHECK(e12_2d * e1_2d == -e2_2d);
        CHECK(e12_2d * e2_2d == e1_2d);
        CHECK(double(e12_2d * e12_2d) == Approx(-1));

        CHECK(shown(a * e12_2d) == "Vec2d(-1,2)");
        CHECK(a * e12_2d * e12_2d == -a);
        CHECK(shown(inv(a)) == "Vec2d(0.4,0.2)");
        CHECK(shown(inv(a) * (a * b)) == "Vec2d(2,4)");
        CHECK(shown(e12_2d * a) == "Vec2d(1,-2)"); // try it
    }

    TEST_CASE("tutorial: split, mirror, turn")
    {
        using namespace hd::ga;
        using namespace hd::ga::ega;
        vec2d const a{2, 1}, b{2, 4};

        CHECK(shown(project_onto(b, a)) == "Vec2d(3.2,1.6)");
        CHECK(shown(reject_from(b, a)) == "Vec2d(-1.2,2.4)");
        CHECK(shown(double(dot(b, a)) * inv(a)) == "Vec2d(3.2,1.6)");
        CHECK(shown(wdg(b, a) * inv(a)) == "Vec2d(-1.2,2.4)");
        CHECK(shown(b * a * inv(b)) == "Vec2d(-0.4,2.2)"); // a mirrored in the line of b
        // the mirror by its normal, as the documentation gives it
        vec2d const n = normalize(vec2d{-4, 2}); // perpendicular to b
        CHECK(-n * a * n == b * a * inv(b));

        // two mirrors 45 degrees apart turn by 90 degrees
        vec2d const m1{1, 0}, m2 = normalize(vec2d{1, 1});
        CHECK(shown(m1 * a * m1) == "Vec2d(2,-1)");
        CHECK(shown(m2 * (m1 * a * m1) * m2) == "Vec2d(-1,2)");
        auto const R = get_rotor(e12_2d, deg2rad(90));
        CHECK(m2 * m1 == R);
        CHECK(rev(R) == m1 * m2);
        CHECK(shown(R) == "MVec2d_E(0.7071,-0.7071)");
        CHECK(shown(a - e12_2d * a) == "Vec2d(1,3)"); // (1 - e12) a, the step by hand
        CHECK(shown(rotate(a, R)) == "Vec2d(-1,2)");
        CHECK(shown(R * a * rev(R)) == "Vec2d(-1,2)");
        CHECK(get_rotor(e12_2d, deg2rad(60)) * get_rotor(e12_2d, deg2rad(30)) == R);
        // try it: half a turn
        CHECK(double(gr0(get_rotor(e12_2d, pi))) == Approx(0));
        CHECK(double(gr2(get_rotor(e12_2d, pi))) == Approx(-1));
        CHECK(rotate(a, get_rotor(e12_2d, pi)) == -a);
    }

    TEST_CASE("tutorial: giving vectors a place")
    {
        using namespace hd::ga;
        using namespace hd::ga::pga;
        point2dp const A{1, 1, 1}, B{3, 2, 1}, C{3, 5, 1};

        CHECK(shown(A + B) == "Vec2dp(4,3,2)");
        CHECK(shown(unitize(A + B)) == "Vec2dp(2,1.5,1)");
        CHECK(shown(B - A) == "Vec2dp(2,1,0)");
        CHECK(shown(A + B + C) == "Vec2dp(7,8,3)");
        CHECK(shown(unitize(A + B + C)) == "Vec2dp(2.333,2.667,1)");
        CHECK(double(gr0(e3_2dp * e3_2dp)) == Approx(0)); // the new axis has no length
        CHECK(double(dot(A, B)) ==
              Approx(1 * 3 + 1 * 2)); // the third components drop out
        // try it: a third of the way from A to B
        CHECK(shown(2.0 * A + B) == "Vec2dp(5,4,3)");
        CHECK(unitize(2.0 * A + B) == A + (B - A) / 3.0);
    }

    TEST_CASE("tutorial: join and meet")
    {
        using namespace hd::ga;
        using namespace hd::ga::pga;
        point2dp const A{1, 1, 1}, B{3, 2, 1}, C{3, 5, 1};
        auto const AB = join(A, B), BC = join(B, C);

        CHECK(shown(AB) == "BiVec2dp(2,1,-1)");
        CHECK(shown(BC) == "BiVec2dp(0,3,9)");
        // the distances from the origin, the sign telling the side
        CHECK(double(AB.z) / double(weight_nrm(AB)) == Approx(-1 / std::sqrt(5.0)));
        CHECK(double(BC.z) / double(weight_nrm(BC)) == Approx(3));
        // X ^ A ^ B = (x - 2 y + 1) e321, at a few points
        for (auto const& [x, y] :
             {std::pair{0.0, 0.0}, std::pair{4.0, -1.0}, std::pair{5.0, 3.0}})
            CHECK(double(wdg(vec2dp{x, y, 1}, AB)) == Approx(x - 2 * y + 1));
        CHECK(double(wdg(AB, C)) == Approx(-6));
        CHECK(wdg(e3_2dp, wdg(e2_2dp, e1_2dp)) == I_2dp);

        // the complement table
        CHECK(cmpl(e1_2dp) == e32_2dp);
        CHECK(cmpl(e2_2dp) == -e31_2dp);
        CHECK(cmpl(e3_2dp) == -e12_2dp);
        CHECK(cmpl(e31_2dp) == -e2_2dp);
        CHECK(cmpl(e32_2dp) == e1_2dp);
        CHECK(cmpl(e12_2dp) == -e3_2dp);
        CHECK(shown(cmpl(AB)) == "Vec2dp(1,-2,1)"); // the line's equation
        CHECK(shown(cmpl(BC)) == "Vec2dp(3,0,-9)");

        // the meet by hand
        CHECK(shown(wdg(cmpl(AB), cmpl(BC))) == "BiVec2dp(12,-18,6)");
        CHECK(meet(AB, BC) == cmpl(wdg(cmpl(AB), cmpl(BC))));
        CHECK(meet(AB, BC) == -6.0 * B);
        CHECK(unitize(meet(AB, BC)) == B);

        // the medians
        auto const L_A = join(A, B + C), L_B = join(B, C + A);
        CHECK(shown(L_A) == "BiVec2dp(4,5,1)");
        CHECK(shown(L_B) == "BiVec2dp(-2,2,10)");
        CHECK(shown(meet(L_A, L_B)) == "Vec2dp(-42,-48,-18)");
        CHECK(unitize(meet(L_A, L_B)) == unitize(A + B + C));

        // parallel lines, and a line with itself
        CHECK(shown(join(C, B - A)) == "BiVec2dp(2,1,-7)");
        CHECK(meet(AB, join(C, B - A)) == 6.0 * (B - A));
        CHECK(meet(AB, AB) == vec2dp{});
        CHECK_THROWS(unitize(meet(AB, join(C, B - A))));
        CHECK_THROWS(unitize(vec2dp{1, 2, 1e-17})); // a weight of 0 up to rounding
        // try it: the horizontal line through B
        CHECK(shown(meet(join(B, e1_2dp), join(C, A))) == "Vec2dp(6,8,4)");
        CHECK(shown(unitize(meet(join(B, e1_2dp), join(C, A)))) == "Vec2dp(1.5,2,1)");
    }

    TEST_CASE("tutorial: distance and foot of a perpendicular")
    {
        using namespace hd::ga;
        using namespace hd::ga::pga;
        point2dp const A{1, 1, 1}, B{3, 2, 1}, C{3, 5, 1};
        auto const L = join(A, B);

        CHECK(shown(wdg(C, unitize(L))) == "PScalar2dp(-2.683)");
        CHECK(double(wdg(C, unitize(L))) == Approx(-6 / std::sqrt(5.0)));
        CHECK(double(wdg(O_2dp, unitize(L))) == Approx(1 / std::sqrt(5.0)));
        CHECK(wdg(e3_2dp, e12_2dp) == -I_2dp); // why it is the reverse of L.z
        vec2dp const n{1, -2, 0};              // from the line's equation
        CHECK(shown(join(C, n)) == "BiVec2dp(1,-2,-11)");
        CHECK(shown(meet(L, join(C, n))) == "Vec2dp(21,13,5)");
        CHECK(shown(project_onto(C, L)) == "Vec2dp(4.2,2.6,1)");
        CHECK(unitize(meet(L, join(C, n))) == project_onto(C, L));
        // try it: the origin onto BC
        CHECK(shown(project_onto(O_2dp, join(B, C))) == "Vec2dp(3,0,1)");
        CHECK(std::abs(double(wdg(O_2dp, unitize(join(B, C))))) == Approx(3));
    }

    TEST_CASE("tutorial: one object for every motion")
    {
        using namespace hd::ga;
        using namespace hd::ga::pga;
        point2dp const A{1, 1, 1}, B{3, 2, 1}, C{3, 5, 1};
        double const r2 = std::sqrt(2.0);

        // two mirrors through B, 45 degrees apart
        auto const L1 = join(B, e1_2dp), L2 = unitize(join(B, vec2dp{1, 1, 0}));
        CHECK(shown(cmpl(L1)) == "Vec2dp(0,-1,2)");
        CHECK(cmpl(L2) == vec2dp{1, -1, -1} / r2);
        auto const D = get_motor(B, deg2rad(90));
        CHECK(rgpr(L2, L1) == D);
        CHECK(cmpl(cmpl(L2) * cmpl(L1)) == D);
        CHECK(gr1(D) == B / r2);
        CHECK(double(gr3(D)) == Approx(1 / r2));
        CHECK(meet(L2, L1) == gr1(D)); // its outer part is the meet
        CHECK(double(gr3(D)) == Approx(double(dot(cmpl(L2), cmpl(L1))))); // the cosine
        CHECK(shown(r2 * (cmpl(L2) * cmpl(L1))) == "MVec2dp_E(1,-2,3,-1)");
        CHECK(shown(reflect_on(A, L1)) == "Vec2dp(1,3,1)"); // after the first mirror
        CHECK(move2dp(A, D) == point2dp{4, 0, 1});
        CHECK(move2dp(C, D) == point2dp{0, 2, 1});
        // about the origin the motor is the complement of the rotor
        for (double const theta : {0.3, 1.2, deg2rad(90)}) {
            auto const D0 = get_motor(O_2dp, theta);
            CHECK(cmpl(mvec2dp_e(scalar2dp(std::cos(theta / 2)),
                                 -std::sin(theta / 2) * e12_2dp)) == D0);
        }

        // two parallel mirrors at the distance 1: x = 3, then x = 4
        auto const L3 = join(vec2dp{3, 0, 1}, e2_2dp), L4 = join(vec2dp{4, 0, 1}, e2_2dp);
        auto const T = get_motor(vec2dp{2, 0, 0});
        CHECK(rgpr(L4, L3) == T);
        CHECK(gr1(T) == e2_2dp);
        CHECK(double(gr3(T)) == Approx(1));
        CHECK(shown(gr1(get_motor(vec2dp{3, 5, 0}))) == "Vec2dp(-2.5,1.5,0)");
        // the shift by hand
        CHECK(shown(cmpl(T)) == "MVec2dp_E(1,-1,0,0)");
        CHECK(shown(cmpl(A)) == "BiVec2dp(-1,1,-1)");
        CHECK(shown(cmpl(rrev(T))) == "MVec2dp_E(1,1,0,0)");
        auto const by_hand = cmpl(T) * cmpl(A) * cmpl(rrev(T));
        CHECK(shown(gr2(by_hand)) == "BiVec2dp(-1,3,-1)");
        CHECK(gr2(by_hand) == cmpl(point2dp{3, 1, 1}));
        CHECK(move2dp(A, T) == point2dp{3, 1, 1});

        // both motions
        auto const M = rgpr(T, D);
        CHECK(shown(r2 * gr1(M)) == "Vec2dp(4,3,1)");
        CHECK(double(gr3(M)) == Approx(1 / r2));
        CHECK(move2dp(A, M) == point2dp{6, 0, 1});
        CHECK(shown(move2dp(B, M)) == "Vec2dp(5,2,1)");
        CHECK(shown(move2dp(C, M)) == "Vec2dp(2,2,1)");
        CHECK(shown(move2dp(join(A, B), M)) == "BiVec2dp(-1,2,12)");
        CHECK(shown(unitize(gr1(rgpr(D, T)))) == "Vec2dp(2,3,1)"); // the other order

        // try it: half a turn about A, then about B
        auto const H = rgpr(get_motor(B, pi), get_motor(A, pi));
        CHECK(double(gr1(H).z) == Approx(0));
        CHECK(gr1(H) == vec2dp{1, -2, 0});
        CHECK(double(gr3(H)) == Approx(-1));
        CHECK(-H == get_motor(vec2dp{4, 2, 0}));
        CHECK(shown(move2dp(C, H)) == "Vec2dp(7,7,1)"); // C + (4, 2)
    }

    TEST_CASE("tutorial: points, lines and planes in space")
    {
        using namespace hd::ga;
        using namespace hd::ga::pga;
        point3dp const A{1, 1, 0, 1}, B{3, 2, 0, 1}, C{3, 5, 3, 1};
        point3dp const P{3, 1, 1, 1}, Q{-1, 5, -1, 1};
        auto const L = join(P, Q);
        auto const E = join(join(A, B), C);

        CHECK(shown(join(A, B)) == "BiVec3dp(2,1,0,0,0,-1)");
        CHECK(shown(E) == "TriVec3dp(3,-6,6,3)");
        CHECK(E == wdg(wdg(A, B), C));
        CHECK(double(weight_nrm(E)) == Approx(9)); // twice the area
        CHECK(shown(meet(L, E)) == "Vec3dp(96,96,24,48)");
        CHECK(shown(unitize(meet(L, E))) == "Vec3dp(2,2,0.5,1)");

        // the classical way, beside it
        double const num = E.x * P.x + E.y * P.y + E.z * P.z + E.w;
        double const den = E.x * (Q.x - P.x) + E.y * (Q.y - P.y) + E.z * (Q.z - P.z);
        CHECK(-num / den == Approx(0.25));
        CHECK(P + (Q - P) * 0.25 == unitize(meet(L, E)));

        // a parallel line, a line in the plane
        CHECK(shown(meet(join(P, B - A), E)) == "Vec3dp(24,12,0,0)");
        CHECK(meet(join(A, B), E) == vec3dp{});
        // try it: the vertical line through (2, 2, 0)
        auto const V = meet(join(point3dp{2, 2, 0, 1}, e3_3dp), E);
        CHECK(shown(V) == "Vec3dp(-12,-12,-3,-6)");
        CHECK(shown(unitize(V)) == "Vec3dp(2,2,0.5,1)");

        // from the plane to space
        CHECK(double(wdg(P, unitize(E))) == Approx(num / 9)); // the distance from a plane
        CHECK(l_cmpl(P) == -r_cmpl(P));
        CHECK(l_cmpl(E) == -r_cmpl(E));
        CHECK(l_cmpl(L) == r_cmpl(L));
        // the way back is the left complement; a second right one reverses the sign
        CHECK(meet(L, E) == l_cmpl(wdg(r_cmpl(L), r_cmpl(E))));
        CHECK(meet(L, E) == -r_cmpl(wdg(r_cmpl(L), r_cmpl(E))));
        CHECK(l_cmpl(r_cmpl(P)) == P);
        CHECK(l_cmpl(r_cmpl(L)) == L);
        CHECK(l_cmpl(r_cmpl(E)) == E);
        CHECK(wdg(P, r_cmpl(e4_3dp)) == I_3dp); // P has the weight 1
        CHECK(wdg(l_cmpl(e4_3dp), P) == I_3dp);
        // a screw about the z axis: a quarter turn and a shift by 2 along it
        auto const axis = join(O_3dp, e3_3dp);
        CHECK(move3dp(P, get_motor(axis, deg2rad(90), 2.0)) == point3dp{-1, 3, 3, 1});
        CHECK(move3dp(P, get_motor(axis, deg2rad(90))) == point3dp{-1, 3, 1, 1});
    }
}

// The rules the text states in general, each on more operands than its example and
// against plain arithmetic or a second route, not against the formula itself.
TEST_SUITE("the tutorial's rules")
{
    using doctest::Approx;
    using tutorial::samples;
    using tutorial::shown;

    TEST_CASE("tutorial rules: the outer product is the area with its sense")
    {
        using namespace hd::ga;
        using namespace hd::ga::ega;
        CHECK(double(wdg(e1_2d, e1_2d)) == 0.0);
        CHECK(double(wdg(e2_2d, e2_2d)) == 0.0);
        CHECK(double(8.0 * wdg(e1_2d, e2_2d) + 2.0 * wdg(e2_2d, e1_2d)) == 6.0);

        for (auto const& [ax, ay] : samples) {
            for (auto const& [bx, by] : samples) {
                vec2d const a{ax, ay}, b{bx, by};
                CHECK(double(wdg(a, b)) == Approx(ax * by - ay * bx));
                CHECK(double(wdg(a, b)) == Approx(-double(wdg(b, a))));
                CHECK(double(wdg(a, b + a)) == Approx(double(wdg(a, b)))); // the shear
                // the lengths and the angle from a to b, measured from the x axis
                double const la = std::hypot(ax, ay), lb = std::hypot(bx, by);
                double const theta = std::atan2(by, bx) - std::atan2(ay, ax);
                CHECK(double(dot(a, b)) == Approx(la * lb * std::cos(theta)));
                CHECK(double(wdg(a, b)) == Approx(la * lb * std::sin(theta)));
            }
            // parallel vectors
            CHECK(double(wdg(vec2d{ax, ay}, vec2d{-3 * ax, -3 * ay})) == Approx(0));
        }
        // the areas of the two triangles from their corners alone (the shoelace formula)
        auto const shoelace = [](double x1, double y1, double x2, double y2, double x3,
                                 double y3) {
            return 0.5 * (x1 * (y2 - y3) + x2 * (y3 - y1) + x3 * (y1 - y2));
        };
        CHECK(shoelace(1, 1, 3, 2, 3, 5) == Approx(3)); // positive: counterclockwise
        CHECK(shoelace(0, 0, 1, 3, 4, 1) == Approx(-5.5));
    }

    TEST_CASE("tutorial rules: the geometric product, division and the quarter turn")
    {
        using namespace hd::ga;
        using namespace hd::ga::ega;
        // many vectors have the dot product 8 with a
        CHECK(double(dot(vec2d{2, 1}, vec2d{4, 0})) == Approx(8));
        // regrouping: e1 (e1 e2) = (e1 e1) e2
        CHECK(e1_2d * (e1_2d * e2_2d) == e1_2d * e12_2d);

        for (auto const& [ax, ay] : samples) {
            vec2d const a{ax, ay};
            CHECK(double(gr0(a * a)) == Approx(ax * ax + ay * ay));
            CHECK(double(gr2(a * a)) == Approx(0));
            CHECK(is_close(a * e12_2d, vec2d{-ay, ax})); // counterclockwise
            CHECK(is_close(e12_2d * a, vec2d{ay, -ax})); // clockwise
            CHECK(is_close(inv(a), a / (ax * ax + ay * ay)));
            for (auto const& [bx, by] : samples) {
                vec2d const b{bx, by};
                CHECK(double(gr0(a * b)) == Approx(ax * bx + ay * by));
                CHECK(double(gr2(a * b)) == Approx(ax * by - ay * bx));
                CHECK(double(gr0(b * a)) == Approx(double(gr0(a * b))));
                CHECK(double(gr2(b * a)) == Approx(-double(gr2(a * b))));
                CHECK(is_close(inv(a) * (a * b), b));
            }
        }
    }

    TEST_CASE("tutorial rules: split, mirror and turn")
    {
        using namespace hd::ga;
        using namespace hd::ga::ega;
        for (auto const& [ax, ay] : samples) {
            for (auto const& [bx, by] : samples) {
                vec2d const a{ax, ay}, b{bx, by};
                // b split along a
                auto const par = project_onto(b, a), perp = reject_from(b, a);
                double const t = (ax * bx + ay * by) / (ax * ax + ay * ay);
                CHECK(is_close((b * a) * inv(a), b));
                CHECK(is_close(par, vec2d{t * ax, t * ay}));
                CHECK(is_close(par + perp, b));
                CHECK(double(dot(perp, a)) == Approx(0));
                CHECK(is_close(wdg(b, a) * inv(a), perp));

                // the mirror in the line of b: the parts of a keep and change their sign
                auto const a_par = project_onto(a, b), a_perp = reject_from(a, b);
                CHECK(is_close(b * a_par, a_par * b));
                CHECK(is_close(b * a_perp, -(a_perp * b)));
                CHECK(is_close(b * a * inv(b), a_par - a_perp));
            }
            vec2d const m = normalize(vec2d{ax, ay});
            CHECK(is_close(inv(m), m));
        }

        // two mirrors at the angle theta / 2 turn by theta, given by their directions or
        // by their normals; the rotor is the formula, and the turn is the classical one
        vec2d const a{2, 1};
        for (double const start : {0.0, 0.7, -2.1}) {
            for (double const theta : {-2.4, -0.5, 0.3, 1.2, 2.9}) {
                double const end = start + theta / 2;
                double const c = std::cos(theta), s = std::sin(theta);
                vec2d const m1{std::cos(start), std::sin(start)};
                vec2d const m2{std::cos(end), std::sin(end)};
                vec2d const n1{-m1.y, m1.x}, n2{-m2.y, m2.x};
                vec2d const turned{c * a.x - s * a.y, s * a.x + c * a.y};
                mvec2d_e const R(scalar2d(std::cos(theta / 2)),
                                 pscalar2d(-std::sin(theta / 2)));

                CHECK(is_close(m2 * (m1 * a * m1) * m2, turned));
                CHECK(is_close(-n2 * (-n1 * a * n1) * n2, turned));
                CHECK(is_close(m2 * m1, R));
                CHECK(is_close(m1 * m2, rev(R)));
                CHECK(is_close(get_rotor(e12_2d, theta), R));
                CHECK(is_close(R * a * rev(R), turned));
                CHECK(is_close(rotate(a, R), turned));
                CHECK(is_close(get_rotor(e12_2d, start) * R,
                               get_rotor(e12_2d, start + theta)));
            }
        }
        // the last step of the turn by hand
        CHECK(shown(0.5 * (vec2d{1, 3} + vec2d{1, 3} * e12_2d)) == "Vec2d(-1,2)");
    }

    TEST_CASE("tutorial rules: the vectors' calls in space")
    {
        using namespace hd::ga;
        using namespace hd::ga::ega;
        vec3d const a{2, 1, 0}, b{2, 4, 0};
        CHECK(double(nrm(wdg(a, b))) == Approx(6)); // the area
        CHECK(double(dot(a, b)) == Approx(8));
        CHECK(is_close(project_onto(b, a), vec3d{3.2, 1.6, 0}));
        CHECK(is_close(reject_from(b, a), vec3d{-1.2, 2.4, 0}));
        CHECK(is_close(gr1(inv(a) * (a * b)), b));
        CHECK(is_close(rotate(a, get_rotor(e12_3d, deg2rad(90))), vec3d{-1, 2, 0}));

        // a product of two rotors about different axes is one turn about one axis
        auto const R1 = get_rotor(e12_3d, deg2rad(90)); // about z, x to y
        auto const R2 = get_rotor(e23_3d, deg2rad(90)); // about x, y to z
        auto const R = R2 * R1;
        vec3d const v{1, 2, 3};
        CHECK(is_close(rotate(v, R1), vec3d{-2, 1, 3}));
        CHECK(is_close(rotate(vec3d{-2, 1, 3}, R2), vec3d{-2, -3, 1}));
        CHECK(is_close(rotate(v, R), vec3d{-2, -3, 1})); // first R1, then R2
        // the axis keeps its place: x -> z, y -> -x, z -> -y, so it is (1, -1, 1), and
        // the trace 1 + 2 cos(theta) = 0 of the matrix gives 120 degrees
        CHECK(is_close(rotate(vec3d{1, -1, 1}, R), vec3d{1, -1, 1}));
        CHECK(2 * std::acos(double(gr0(R))) == Approx(deg2rad(120)));
    }

    TEST_CASE("tutorial rules: points, weights and directions")
    {
        using namespace hd::ga;
        using namespace hd::ga::pga;
        point2dp const A{1, 1, 1}, B{3, 2, 1};
        CHECK(vec2dp(A) == e1_2dp + e2_2dp + e3_2dp);
        CHECK(vec2dp(B - A) == 2.0 * e1_2dp + e2_2dp);
        CHECK(O_2dp == vec2dp{0, 0, 1});
        for (double const k : {-3.0, 0.2, 7.0})
            CHECK(is_close(unitize(vec2dp(k * A)), vec2dp(A)));
        CHECK(double(wdg(2.0 * A + B, join(A, B))) == Approx(0)); // 2 A + B is on AB
        CHECK(is_close(unitize(vec2dp(2.0 * A + B)), vec2dp{5.0 / 3, 4.0 / 3, 1}));
    }

    TEST_CASE("tutorial rules: join, complement and meet")
    {
        using namespace hd::ga;
        using namespace hd::ga::pga;
        CHECK(wdg(e3_2dp, e1_2dp) == e31_2dp);
        CHECK(wdg(e3_2dp, e2_2dp) == e32_2dp);
        CHECK(wdg(e1_2dp, e2_2dp) == e12_2dp);
        // for all six elements of the table u ^ cmpl(u) = e321, and in the plane the
        // complement from the other side, cmpl(u) ^ u = e321, is the same and leads back
        for (auto const& u : {e1_2dp, e2_2dp, e3_2dp}) {
            CHECK(wdg(u, cmpl(u)) == I_2dp);
            CHECK(wdg(cmpl(u), u) == I_2dp);
            CHECK(cmpl(cmpl(u)) == u);
        }
        for (auto const& u : {e31_2dp, e32_2dp, e12_2dp}) {
            CHECK(wdg(u, cmpl(u)) == I_2dp);
            CHECK(wdg(cmpl(u), u) == I_2dp);
            CHECK(cmpl(cmpl(u)) == u);
        }

        for (auto const& [ax, ay] : samples) {
            for (auto const& [bx, by] : samples) {
                if (ax == bx && ay == by) continue;
                point2dp const A{ax, ay, 1}, B{bx, by, 1};
                auto const L1 = join(A, B);
                // the direction, and the area spanned by the arrows to A and B
                CHECK(double(L1.x) == Approx(bx - ax));
                CHECK(double(L1.y) == Approx(by - ay));
                CHECK(double(L1.z) == Approx(ax * by - ay * bx));
                CHECK(double(weight_nrm(L1)) == Approx(std::hypot(bx - ax, by - ay)));
                // the complement holds the coefficients of the line's equation
                auto const eq = cmpl(L1);
                point2dp const X{0.3, -1.7, 1};
                CHECK(double(wdg(X, L1)) == Approx(eq.x * X.x + eq.y * X.y + eq.z));
                CHECK(eq.x * ax + eq.y * ay + eq.z == Approx(0));
                CHECK(eq.x * bx + eq.y * by + eq.z == Approx(0));

                // the meet with the line x + 2 y = 4 against Cramer's rule
                auto const L2 = join(point2dp{4, 0, 1}, point2dp{0, 2, 1});
                double const det = eq.x * 2 - eq.y * 1;
                auto const S = meet(L1, L2);
                CHECK(is_close(S, cmpl(wdg(cmpl(L1), cmpl(L2)))));
                CHECK(is_close(unitize(S), vec2dp{(-eq.z * 2 - eq.y * 4) / det,
                                                  (eq.x * 4 + eq.z * 1) / det, 1}));
                // the meet with a parallel is their direction, with the weight 0
                vec2dp const dir{bx - ax, by - ay, 0};
                auto const at_infinity = meet(L1, join(X, dir));
                CHECK(double(at_infinity.z) == Approx(0));
                CHECK(at_infinity.x * dir.y == Approx(at_infinity.y * dir.x));
                CHECK(std::abs(at_infinity.x) + std::abs(at_infinity.y) > 0.1);
            }
        }
        // the weight of a sum of two points is 2
        CHECK(double((point2dp{3, 2, 1} + point2dp{3, 5, 1}).z) == 2.0);
    }

    TEST_CASE("tutorial rules: side, distance and foot")
    {
        using namespace hd::ga;
        using namespace hd::ga::pga;
        point2dp const A{1, 1, 1}, B{3, 2, 1};
        auto const L = join(A, B);
        CHECK(double(wdg(point2dp{2, 1.5, 1}, L)) == Approx(0));
        for (auto const& [x, y] : samples) {
            point2dp const X{x, y, 1};
            // the point's position across and along the edge a = (2, 1), y up: left
            double const left = (2 * (y - 1) - 1 * (x - 1)) / std::sqrt(5.0);
            double const along = (2 * (x - 1) + 1 * (y - 1)) / 5.0;
            vec2dp const foot{1 + 2 * along, 1 + along, 1};
            CHECK(double(wdg(X, unitize(L))) == Approx(-left));
            CHECK(is_close(vec2dp(project_onto(X, L)), foot));
            CHECK(is_close(vec2dp(unitize(meet(L, join(X, vec2dp{1, -2, 0})))), foot));
            CHECK(std::hypot(x - foot.x, y - foot.y) == Approx(std::abs(left)));
            // the projection of section 3 with the place A added
            vec2d const p = ega::project_onto(vec2d{x - 1, y - 1}, vec2d{2, 1});
            CHECK(is_close(vec2dp(project_onto(X, L)), vec2dp{1 + p.x, 1 + p.y, 1}));
        }
    }

    TEST_CASE("tutorial rules: two mirrors turn or shift")
    {
        using namespace hd::ga;
        using namespace hd::ga::pga;
        // a point turned by theta about P and shifted, by plain arithmetic
        auto const turned = [](double x, double y, double theta, vec2dp const& P) {
            double const c = std::cos(theta), s = std::sin(theta);
            return vec2dp{P.x + c * (x - P.x) - s * (y - P.y),
                          P.y + s * (x - P.x) + c * (y - P.y), 1};
        };
        CHECK(shown(cmpl(scalar2dp(1.0))) == "PScalar2dp(1)");
        for (auto const& u : {e31_2dp, e32_2dp}) {
            for (auto const& v : {e31_2dp, e32_2dp})
                CHECK(shown(u * v) == "MVec2dp_E(0,0,0,0)"); // e3 twice
        }
        CHECK(shown(rrev(mvec2dp_u(vec2dp{3, 2, 1}, pscalar2dp(5.0)))) ==
              shown(mvec2dp_u(vec2dp{-3, -2, -1}, pscalar2dp(5.0))));

        for (auto const& [px, py] : samples) {
            vec2dp const P{px, py, 1};
            for (double const theta : {-2.4, -0.5, 0.3, 1.2, 2.9}) {
                // the mirrors through P, theta / 2 apart
                double const s1 = 0.4, s2 = s1 + theta / 2;
                auto const L1 = join(P, vec2dp{std::cos(s1), std::sin(s1), 0});
                auto const L2 = join(P, vec2dp{std::cos(s2), std::sin(s2), 0});
                mvec2dp_u const M(std::sin(theta / 2) * P,
                                  pscalar2dp(std::cos(theta / 2)));
                CHECK(is_close(rgpr(L2, L1), M));
                CHECK(is_close(rgpr(L1, L2), rrev(M))); // the opposite order
                CHECK(is_close(cmpl(cmpl(L2) * cmpl(L1)), M));
                CHECK(is_close(get_motor(P, theta), M));
                CHECK(is_close(unitize(gr1(M)), P));
                for (auto const& [x, y] : samples) {
                    vec2dp const X{x, y, 1};
                    auto const X2 = turned(x, y, theta, P);
                    CHECK(is_close(reflect_on(reflect_on(X, L1), L2), X2));
                    CHECK(is_close(gr1(rgpr(rgpr(M, X), rrev(M))), X2));
                    CHECK(is_close(move2dp(X, M), X2));
                    CHECK(is_close(move2dp(X, -M), X2)); // -M is the same motion
                }
            }
        }

        for (auto const& [tx, ty] : samples) {
            // two mirrors across the shift, half of it apart, the first through (1, 1)
            auto const L3 = unitize(join(vec2dp{1, 1, 1}, vec2dp{-ty, tx, 0}));
            auto const L4 =
                unitize(join(vec2dp{1 + tx / 2, 1 + ty / 2, 1}, vec2dp{-ty, tx, 0}));
            mvec2dp_u const T(vec2dp{-ty / 2, tx / 2, 0}, pscalar2dp(1.0));
            CHECK(is_close(rgpr(L4, L3), T));
            CHECK(is_close(rgpr(L3, L4), rrev(T)));
            CHECK(is_close(get_motor(vec2dp{tx, ty, 0}), T));
            for (auto const& [x, y] : samples) {
                vec2dp const X{x, y, 1}, X2{x + tx, y + ty, 1};
                CHECK(is_close(reflect_on(reflect_on(X, L3), L4), X2));
                CHECK(is_close(gr1(rgpr(rgpr(T, X), rrev(T))), X2));
                CHECK(is_close(move2dp(X, T), X2));
            }
            CHECK(is_close(move2dp(vec2dp{2, 1, 0}, T), vec2dp{2, 1, 0})); // a direction
        }

        // the example: the turn about B, then the shift, and the single turn about (4, 3)
        auto const D = get_motor(vec2dp{3, 2, 1}, deg2rad(90));
        auto const T = get_motor(vec2dp{2, 0, 0});
        auto const M = rgpr(T, D);
        CHECK(is_close(M, get_motor(vec2dp{4, 3, 1}, deg2rad(90))));
        CHECK(is_close(rgpr(D, T), get_motor(vec2dp{2, 3, 1}, deg2rad(90))));
        for (auto const& [x, y] : samples) {
            auto const X1 = turned(x, y, deg2rad(90), vec2dp{3, 2, 1});
            CHECK(is_close(move2dp(vec2dp{x, y, 1}, M), X1 + vec2dp{2, 0, 0}));
            for (auto const& [u, v] : samples) {
                if (x == u && y == v) continue;
                // a line moves to the line through the moved points, by the same formula
                vec2dp const X{x, y, 1}, Y{u, v, 1};
                auto const moved = join(move2dp(X, M), move2dp(Y, M));
                CHECK(is_close(move2dp(join(X, Y), M), moved));
                CHECK(is_close(gr2(rgpr(rgpr(M, join(X, Y)), rrev(M))), moved));
            }
        }
        CHECK(is_close(move2dp(vec2dp{2, 1, 0}, M), vec2dp{-1, 2, 0})); // the edge a

        // the triangle after the first mirror, in both panels of the figure
        auto const L1 = join(vec2dp{3, 2, 1}, e1_2dp);
        auto const L3 = join(vec2dp{3, 0, 1}, e2_2dp);
        CHECK(is_close(reflect_on(vec2dp{1, 1, 1}, L1), vec2dp{1, 3, 1}));
        CHECK(is_close(reflect_on(vec2dp{3, 2, 1}, L1), vec2dp{3, 2, 1}));
        CHECK(is_close(reflect_on(vec2dp{3, 5, 1}, L1), vec2dp{3, -1, 1}));
        CHECK(is_close(reflect_on(vec2dp{4, 0, 1}, L3), vec2dp{2, 0, 1}));
        CHECK(is_close(reflect_on(vec2dp{3, 2, 1}, L3), vec2dp{3, 2, 1}));
        CHECK(is_close(reflect_on(vec2dp{0, 2, 1}, L3), vec2dp{6, 2, 1}));
    }

    TEST_CASE("tutorial rules: planes, and what carries over to space")
    {
        using namespace hd::ga;
        using namespace hd::ga::pga;
        vec3dp const A{1, 1, 0, 1}, B{3, 2, 0, 1}, C{3, 5, 3, 1};
        vec3dp const P{3, 1, 1, 1}, Q{-1, 5, -1, 1};
        CHECK(wdg(e4_3dp, wdg(e2_3dp, e3_3dp)) == e423_3dp);
        CHECK(wdg(e4_3dp, wdg(e3_3dp, e1_3dp)) == e431_3dp);
        CHECK(wdg(e4_3dp, wdg(e1_3dp, e2_3dp)) == e412_3dp);
        CHECK(wdg(e3_3dp, wdg(e2_3dp, e1_3dp)) == e321_3dp);
        auto const E = join(join(A, B), C);
        CHECK(E == 3.0 * e423_3dp - 6.0 * e431_3dp + 6.0 * e412_3dp + 3.0 * e321_3dp);
        CHECK(join(A, B) == 2.0 * e41_3dp + e42_3dp - e12_3dp);

        // the plane by the cross product (B - A) x (C - A) = (2, 1, 0) x (2, 4, 3)
        double const nx = 1 * 3 - 0 * 4, ny = 0 * 2 - 2 * 3, nz = 2 * 4 - 1 * 2;
        double const d = -(nx * 1 + ny * 1 + nz * 0);
        CHECK(E == trivec3dp{nx, ny, nz, d});
        CHECK(std::hypot(nx, ny, nz) == Approx(9));
        // the area from the triangle's sides alone (Heron)
        double const sa = std::sqrt(5.0), sb = std::sqrt(29.0), sc = std::sqrt(18.0);
        double const h = (sa + sb + sc) / 2;
        CHECK(2 * std::sqrt(h * (h - sa) * (h - sb) * (h - sc)) == Approx(9));
        auto const plane = [](double x, double y, double z) {
            return 3 * x - 6 * y + 6 * z + 3;
        };
        CHECK(plane(1, 1, 0) == 0.0);
        CHECK(plane(3, 2, 0) == 0.0);
        CHECK(plane(3, 5, 3) == 0.0);
        CHECK(double(wdg(P, E)) == Approx(plane(3, 1, 1)));
        CHECK(double(wdg(Q, E)) == Approx(plane(-1, 5, -1)));
        CHECK(plane(3, 1, 1) > 0); // P in front, Q behind the plane
        CHECK(plane(-1, 5, -1) < 0);
        CHECK(plane(2, 2, 0.5) == 0.0);
        // S = A + u a + v b with (u, v) = (1/3, 1/6): inside the triangle
        CHECK(is_close(A + (B - A) / 3.0 + (C - A) / 6.0, unitize(meet(join(P, Q), E))));
        CHECK(nx * 2 + ny * 1 + nz * 0 == 0.0); // the line parallel to AB

        // two planes meet in a line, here in the ground z = 0: the line AB
        auto const ground = join(join(O_3dp, e1_3dp), e2_3dp);
        CHECK(is_congruent(meet(E, ground), join(A, B)));
        // two planes as mirrors: a turn about their common line by twice their angle
        auto const upright = join(join(O_3dp, e3_3dp), e1_3dp);
        auto const diagonal = join(join(O_3dp, e3_3dp), unitize(vec3dp{1, 1, 0, 1}));
        CHECK(is_close(reflect_on(reflect_on(P, upright), unitize(diagonal)),
                       vec3dp{-1, 3, 1, 1})); // (3, 1) turned by 90 degrees

        // the axis of a motor, a shift, a plane moved
        auto const axis = join(vec3dp{4, 3, 0, 1}, e3_3dp);
        auto const M = get_motor(axis, deg2rad(90));
        CHECK(is_close(unitize(gr2(M)), axis));
        CHECK(is_close(move3dp(C, M), vec3dp{2, 2, 3, 1})); // as in the plane, z kept
        CHECK(is_close(rgpr(get_motor(vec3dp{2, 0, 0, 0}),
                            get_motor(join(vec3dp{3, 2, 0, 1}, e3_3dp), deg2rad(90))),
                       M));
        CHECK(is_close(move3dp(E, M),
                       join(join(move3dp(A, M), move3dp(B, M)), move3dp(C, M))));
        CHECK(is_close(unitize(meet(join(P, vec3dp{nx, ny, nz, 0}), E)),
                       project_onto(P, E)));

        // the regressive product: right complements in, the left one back; with a second
        // right one the product of a motor and a point has the wrong sign
        CHECK(is_close(l_cmpl(r_cmpl(M) * r_cmpl(C)), rgpr(M, C)));
        CHECK(is_close(r_cmpl(r_cmpl(M) * r_cmpl(C)), -rgpr(M, C)));
        CHECK(is_close(l_cmpl(r_cmpl(E) * r_cmpl(ground)), rgpr(E, ground)));
        // the way back reverses the sign for points and planes, not for lines
        CHECK(l_cmpl(C) == -r_cmpl(C));
        CHECK(l_cmpl(E) == -r_cmpl(E));
        CHECK(l_cmpl(axis) == r_cmpl(axis));
        CHECK(is_close(wdg(P, unitize(E)), pscalar3dp(plane(3, 1, 1) / 9)));
    }

    TEST_CASE("tutorial rules: the motors of space")
    {
        using namespace hd::ga;
        using namespace hd::ga::pga;
        auto const at = [](vec3d const& p) { return vec3dp(p, 1.0); };
        // Rodrigues' formula: x turned by theta about the axis through p with direction u
        auto const turned = [](vec3d const& x, vec3d const& p, vec3d const& u,
                               double th) {
            vec3d const r = x - p;
            vec3d const k{u.y * r.z - u.z * r.y, u.z * r.x - u.x * r.z,
                          u.x * r.y - u.y * r.x};
            double const h = u.x * r.x + u.y * r.y + u.z * r.z;
            return p + std::cos(th) * r + std::sin(th) * k + (1 - std::cos(th)) * h * u;
        };
        std::array<vec3d, 4> const points{vec3d{0, 0, 0}, vec3d{3, 1, 1},
                                          vec3d{-1, 5, -1}, vec3d{0.5, -2, 4}};
        std::array<vec3d, 3> const dirs{vec3d{0, 0, 1}, vec3d{1.0 / 3, 2.0 / 3, 2.0 / 3},
                                        vec3d{-0.6, 0, 0.8}};
        vec3d const t{2, -3, 5};

        // the shift
        mvec3dp_e const T(scalar3dp(0.0),
                          0.5 * (t.x * e23_3dp + t.y * e31_3dp + t.z * e12_3dp),
                          pscalar3dp(1.0));
        CHECK(is_close(get_motor(vec3dp(t, 0.0)), T));
        for (auto const& x : points)
            CHECK(is_close(move3dp(at(x), T), at(x + t)));

        for (auto const& p : points) {
            for (auto const& u : dirs) {
                for (double const th : {-2.4, -0.5, 1.2, 2.9}) {
                    // the turn
                    auto const L = join(at(p), vec3dp(u, 0.0));
                    mvec3dp_e const M(scalar3dp(0.0), std::sin(th / 2) * L,
                                      pscalar3dp(std::cos(th / 2)));
                    CHECK(is_close(get_motor(L, th), M));
                    CHECK(is_close(unitize(gr2(M)), th > 0 ? L : -L));
                    // turn and shift along the axis, in either order
                    double const delta = 1.5;
                    auto const S = get_motor(vec3dp(delta * u, 0.0));
                    CHECK(is_close(get_motor(L, th, delta), rgpr(S, M)));
                    CHECK(is_close(rgpr(S, M), rgpr(M, S)));
                    // a turn and any shift: again a turn and a shift along one axis
                    auto const any = rgpr(T, M);
                    auto const s = screw_axis(any);
                    CHECK(is_same_motion(get_motor(s.axis, s.angle, s.dist), any));
                    for (auto const& x : points) {
                        auto const x2 = turned(x, p, u, th);
                        CHECK(is_close(move3dp(at(x), M), at(x2)));
                        CHECK(is_close(move3dp(at(x), rgpr(S, M)), at(x2 + delta * u)));
                        CHECK(is_close(move3dp(at(x), any), at(x2 + t)));
                    }
                }
            }
        }
    }
}
