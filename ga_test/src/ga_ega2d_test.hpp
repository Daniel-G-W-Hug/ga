// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <iostream>
#include <random>
#include <string_view>
#include <tuple>
#include <variant>
#include <vector>

#include "fmt/chrono.h"  // chrono support
#include "fmt/format.h"  // formatting
#include "fmt/ostream.h" // ostream support
#include "fmt/ranges.h"  // support printing of (nested) containers & tuples

// include functions to be tested
#include "ga/ga_ega.hpp"

#include "ga_test_de_morgan.hpp"         // wedge and regressive wedge by complements
#include "ga_test_dual_identities.hpp"   // the duals, the wedge and the dot products
#include "ga_test_dual_products.hpp"     // the duals as products with I and with 1
#include "ga_test_foundations.hpp"       // the defining properties of the operations
#include "ga_test_polynomial_fields.hpp" // fields the differences reproduce
#include "ga_test_tolerance.hpp"         // scaled_tol, per_precision, value_t_is_double

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::ega; // use specific operations of EGA (Euclidean GA)


/////////////////////////////////////////////////////////////////////////////////////////
// Euclideon geometric algebra of two-dimensional space: ega2d
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("EGA 2D Tests")
{

    TEST_CASE("G<2,0,0>: ega2d")
    {
        fmt::println("G<2,0,0>: ega2d");
        // 2d euklidean geometric algebra
        const algebra<2> alg;
        CHECK(alg.p() == 2);
        CHECK(alg.q() == 0);
        CHECK(alg.r() == 0);
        CHECK(alg.dim_space() == 2);                 // dim_space == p+q+r
        CHECK(alg.num_components() == 4);            // num_components == 2^dim
        CHECK(alg.num_components_grade.size() == 3); // == dim_space + 1
        fmt::println("   ega2d: dim_grade = {}",
                     fmt::join(alg.num_components_grade, ", "));
        fmt::println("   ega2d: basis_name = {}", fmt::join(alg.basis_name, ", "));
        fmt::println("");
    }

    TEST_CASE("Scalar2d: comparison")
    {
        fmt::println("Scalar2d: comparison");
        scalar2d s1{3.0};
        scalar2d s2{3.0};

        // fmt::println("   s1 = {}", s1);
        // fmt::println("   s2 = {}", s2);

        // same tag comparisons should work
        CHECK(s1 == s2);
        CHECK(s1 != scalar2d{4.0});
        CHECK(s1 < scalar2d{4.0});
        CHECK(s1 <= scalar2d{3.0});
        CHECK(scalar2d{4.0} > s1);
        CHECK(scalar2d{3.0} >= s1);

        // different floating point types with same tag should work
        Scalar_t<float, scalar2d_tag> sf{3.0f};
        CHECK(s1 == sf); // double vs float with same tag

        // different tags must NOT compile (these lines must cause compilation errors):
        // pscalar2d ps{3.0};
        // CHECK(s1 == ps); // scalar2d vs pscalar2d (different tags)
        // scalar3d s3{3.0};
        // CHECK(s1 == s3); // scalar2d vs scalar3d (different tags)
    }

    ////////////////////////////////////////////////////////////////////////////////
    // Vec2d<T> basic test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("Vec2d: default init")
    {
        fmt::println("Vec2d: default init");
        vec2d v;
        // fmt::println("   v = {}", v);
        CHECK(abs(v.x) < eps);
        CHECK(abs(v.y) < eps);
    }
    TEST_CASE("Vec2d: with curly braced intializer")
    {
        fmt::println("Vec2d: with curly braced intializer");
        vec2d v{};
        // fmt::println("   v = {}", v);
        CHECK(abs(v.x) < eps);
        CHECK(abs(v.y) < eps);
    }
    TEST_CASE("Vec2d: cp ctor & cp assign incl. type deduction")
    {
        fmt::println("Vec2d: cp ctor & cp assign incl. type deduction");
        vec2d v1{1.0, 2.0}; // init with double (type deduction)
        vec2d v2{v1};       // cp ctor
        vec2d v3 = v2;      // cp assign
        vec2d v4 = -v2;     // cp assign with unary minus

        // fmt::println("   v1 = {}", v1);
        // fmt::println("   v2 = {}", v2);
        // fmt::println("   v3 = {}", v3);
        // fmt::println("   v4 = {}", v4);

        CHECK(abs(v1.x - 1.0) < eps);
        CHECK(abs(v1.y - 2.0) < eps);
        CHECK(abs(v2.x - 1.0) < eps);
        CHECK(abs(v2.y - 2.0) < eps);
        CHECK(abs(v3.x - 1.0) < eps);
        CHECK(abs(v3.y - 2.0) < eps);
        CHECK(v4 == -v2);

        // check direct assignment operators (sequence of tests decisive!)
        CHECK((v3 += v2) == 2.0 * v1);
        CHECK((v3 -= v1) == v1);
        CHECK((v3 *= 2.0) == 2.0 * v1);
        CHECK((v3 /= 2.0) == v1);
    }


    TEST_CASE("Vec2d: fmt & cout printing")
    {
        fmt::println("Vec2d: fmt & cout printing:\n");

        vec2d pf{1.0f, 2.00001f};
        vec2d pd{1.0, 2.00001};

        std::cout << "       cout: pf = " << pf << std::endl;
        fmt::println("       fmt:  pf = {}", pf);
        fmt::println("       fmt:  pf = {:.4f}", pf);
        fmt::println("");

        std::cout << "       cout: pd = " << pd << std::endl;
        fmt::println("       fmt:  pd = {}", pd);
        fmt::println("       fmt:  pd = {:.4f}", pd);
        fmt::println("");

        std::vector<Vec2d<double>> vp1{{1.0, 1.0}, {1.5, 2.0}};
        fmt::println("       fmt: vp1 = {}", fmt::join(vp1, ", "));
        fmt::println("       fmt: vp1 = {:g}", fmt::join(vp1, ", "));
        fmt::println("");

        CHECK(nrm_sq(pf - pd) < eps);
    }

    TEST_CASE("G<2,0,0>: Scalar2d and PScalar2d formatting tests")
    {
        fmt::println("G<2,0,0>: Scalar2d and PScalar2d formatting tests");

        // Test Scalar2d formatting
        Scalar2d<double> scalar_val{3.14159};

        // Basic output
        std::string scalar_basic = fmt::format("{}", scalar_val);
        CHECK(scalar_basic == "Scalar2d(3.14159)");

        // Two decimal places
        std::string scalar_two_decimals = fmt::format("{:.2f}", scalar_val);
        CHECK(scalar_two_decimals == "Scalar2d(3.14)");

        // Scientific notation
        std::string scalar_scientific = fmt::format("{:.2e}", scalar_val);
        CHECK(scalar_scientific == "Scalar2d(3.14e+00)");

        // Contextual usage
        std::string scalar_contextual = fmt::format("Value: {:.3f}", scalar_val);
        CHECK(scalar_contextual == "Value: Scalar2d(3.142)");

        // Test PScalar2d formatting
        PScalar2d<double> pscalar_val{2.71828};

        // Basic output
        std::string pscalar_basic = fmt::format("{}", pscalar_val);
        CHECK(pscalar_basic == "PScalar2d(2.71828)");

        // Two decimal places
        std::string pscalar_two_decimals = fmt::format("{:.2f}", pscalar_val);
        CHECK(pscalar_two_decimals == "PScalar2d(2.72)");

        // Scientific notation
        std::string pscalar_scientific = fmt::format("{:.2e}", pscalar_val);
        CHECK(pscalar_scientific == "PScalar2d(2.72e+00)");

        // Contextual usage
        std::string pscalar_contextual = fmt::format("Area: {:.3f}", pscalar_val);
        CHECK(pscalar_contextual == "Area: PScalar2d(2.718)");

        fmt::println("   Scalar2d basic: {}", scalar_basic);
        fmt::println("   Scalar2d 2-decimal: {}", scalar_two_decimals);
        fmt::println("   Scalar2d scientific: {}", scalar_scientific);
        fmt::println("   Scalar2d contextual: {}", scalar_contextual);

        fmt::println("   PScalar2d basic: {}", pscalar_basic);
        fmt::println("   PScalar2d 2-decimal: {}", pscalar_two_decimals);
        fmt::println("   PScalar2d scientific: {}", pscalar_scientific);
        fmt::println("   PScalar2d contextual: {}", pscalar_contextual);
    }

    TEST_CASE("Vec2d: comprehensive format specifier tests with pre-computed values")
    {
        fmt::println(
            "Vec2d: comprehensive format specifier tests with pre-computed values:\n");

        // Test with precise values for predictable output
        vec2d vd{3.14159, 2.71828};
        Vec2d<float> vf{3.14159f, 2.71828f};

        // Test default formatting and verify expected output
        std::string default_vd = fmt::format("{}", vd);
        std::string default_vf = fmt::format("{}", vf);
        fmt::println("   Default vd:      '{}'", default_vd);
        fmt::println("   Default vf:      '{}'", default_vf);

        // Expected patterns (will contain Vec2d(x, y) structure)
        CHECK(default_vd.find("Vec2d(") == 0); // Should start with Vec2d(
        CHECK(default_vd.find(",") !=
              std::string::npos);        // Should contain comma separator
        CHECK(default_vd.back() == ')'); // Should end with )

        // Test precision formatting with expected outputs
        std::string two_decimals = fmt::format("{:.2f}", vd);
        std::string expected_2f = "Vec2d(3.14,2.72)";
        fmt::println("   2 decimals:      '{}' (expected: '{}')", two_decimals,
                     expected_2f);
        CHECK(two_decimals == expected_2f);

        std::string four_decimals = fmt::format("{:.4f}", vd);
        std::string expected_4f = "Vec2d(3.1416,2.7183)";
        fmt::println("   4 decimals:      '{}' (expected: '{}')", four_decimals,
                     expected_4f);
        CHECK(four_decimals == expected_4f);

        // Test scientific notation
        std::string scientific = fmt::format("{:.2e}", vd);
        fmt::println("   Scientific .2e:  '{}'", scientific);
        CHECK(scientific.find("Vec2d(") == 0);
        bool has_scientific = (scientific.find("e+") != std::string::npos ||
                               scientific.find("e-") != std::string::npos);
        CHECK(has_scientific);

        // Test width formatting
        std::string width_10_2f = fmt::format("{:10.2f}", vd);
        fmt::println("   Width 10.2f:     '{}'", width_10_2f);
        CHECK(width_10_2f.length() >= expected_2f.length()); // Should be at least as long

        // Test with different precision for float type
        std::string float_3f = fmt::format("{:.3f}", vf);
        std::string expected_float_3f = "Vec2d(3.142,2.718)";
        fmt::println("   Float .3f:       '{}' (expected: '{}')", float_3f,
                     expected_float_3f);
        CHECK(float_3f == expected_float_3f);

        // Test contextual usage like in the reference example
        std::string position_log = fmt::format("Position: {:.2f}", vd);
        std::string expected_log = "Position: Vec2d(3.14,2.72)";
        fmt::println("   Context usage:   '{}' (expected: '{}')", position_log,
                     expected_log);
        CHECK(position_log == expected_log);

        std::string velocity_str = fmt::format("Velocity: {:.3f}", vf);
        std::string expected_vel = "Velocity: Vec2d(3.142,2.718)";
        fmt::println("   Context float:   '{}' (expected: '{}')", velocity_str,
                     expected_vel);
        CHECK(velocity_str == expected_vel);

        fmt::println("");
        fmt::println("   All Vec2d format tests passed with expected values!");
    }

    TEST_CASE("Vec2d: comparison float")
    {
        fmt::println("Vec2d: comparison float");

        Vec2d<float> v1f{1.0f, 2.0f};
        Vec2d<float> v2f{2.0f, 4.0f};
        Vec2d<float> v3f{1.0f, 2.0000001f};
        Vec2d<float> v4f{v1f};

        // fmt::println("   v1f = {}", v1f);
        // fmt::println("   v2f = {}", v2f);
        // fmt::println("   v3f = {}", v3f);
        // fmt::println("   v4f = {}", v4f);

        // fmt::println("    fmt: eps = {}", std::numeric_limits<float>::epsilon());

        CHECK(v1f == v4f);           // comparison (equality)
        CHECK(v1f != v2f);           // comparison (inequality)
        CHECK(nrm(v1f) < nrm(v2f));  // comparison (less than)
        CHECK(nrm(v2f) >= nrm(v1f)); // comparison (greater than or equal)
        CHECK(v3f == v1f);           // comparison (eqality)
    }

    TEST_CASE("Vec2d: comparison double")
    {
        fmt::println("Vec2d: comparison double");

        Vec2d<double> v1d{1.0, 2.0};
        Vec2d<double> v2d{2.0, 4.0};
        Vec2d<double> v3d{1.0, 2.0000000000000001};
        Vec2d<double> v4d{v1d};

        // fmt::println("   v1d = {}", v1d);
        // fmt::println("   v2d = {}", v2d);
        // fmt::println("   v3d = {}", v3d);
        // fmt::println("   v4d = {}", v4d);

        // fmt::println("    fmt: eps = {}", std::numeric_limits<double>::epsilon());

        CHECK(v1d == v4d);           // comparison (equality)
        CHECK(v1d != v2d);           // comparison (inequality)
        CHECK(nrm(v1d) < nrm(v2d));  // comparison norm
        CHECK(nrm(v2d) >= nrm(v1d)); // comparison norm
        CHECK(v3d == v1d);           // comparison (eqality)
    }

    TEST_CASE("Vec2d: vector space and linearity tests")
    {
        fmt::println("Vec2d: vector space and linearity tests");

        // a vector space has scalar multiplication and vector addition defined
        // and is closed under these operations
        //
        // a (linear) vector space fulfills operations tested against below:

        vec2d p0;
        vec2d p1{1.0, 2.0};
        vec2d p2{2.0, 4.0};
        vec2d p3{3.0, 6.0};
        vec2d p4 = -p1; // assignment using unary minus
        double s = 2.35;
        double t = -1.3;

        CHECK(p1 + p1 == p2); // addition is defined

        // vector addition
        CHECK(p2 + p1 == p1 + p2);               // addition is commutative
        CHECK((p1 + p2) + p3 == p1 + (p2 + p3)); // addition is associative
        CHECK(p1 + p0 == p1);                    // zero is the additive identity
        CHECK(p1 * 0.0 == p0); // scalar multplication with null creates the null vector

        // scalar multiplication
        CHECK(p1 * 1.0 == p1);                   // 1.0 is the multiplicative identity
        CHECK((s * t) * p1 == s * (t * p1));     // is associative w.r.t. multiplication
        CHECK(s * (p1 + p2) == s * p1 + s * p2); // scalar multiplication distributes
        CHECK((p1 + p2) * s == p1 * s + p2 * s); // over vector addition
        CHECK((s + t) * p1 == s * p1 + t * p1);  // and is associative w.r.t. addition

        // additional tests
        CHECK(p1 + (-p1) == p0); // there is an inverse element with respect to addition
        CHECK(p1 + p2 == p3);    // component wise addition
        CHECK(p1 * 2.0 == p2);   // component wise multiplication
        CHECK(p4 == -p1);
    }

    TEST_CASE("Vec2d: inner product properties")
    {
        fmt::println("Vec2d: inner product properties");

        double a = 2.35;
        vec2d u{1.0, 2.0};
        vec2d v{-0.5, 3.0};
        vec2d w{3.0, 6.0};

        CHECK(dot(a * u, v) == a * dot(u, v));
        CHECK(dot(u + v, w) == dot(u, w) + dot(v, w));
        CHECK(dot(u, v) == dot(v, u));
    }

    ////////////////////////////////////////////////////////////////////////////////
    // Vec2d<T> operations test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("Vec2d: operations - norm, inverse, dot")
    {
        fmt::println("Vec2d: operations - norm, inverse, dot");

        scalar2d s1{3.2};

        vec2d v1{2.0, 1.0};
        vec2d v2{normalize(v1)};

        vec2d v3{2.0, 6.0};
        vec2d v4{inv(v3)};

        pscalar2d ps1{-4.7};
        mvec2d_e mve1{s1, ps1};
        mvec2d mv1{s1, v1, ps1};

        // fmt::println("v1 = {: .4f}, nrm(v1) = {: .4f}", v1, nrm(v1));
        // fmt::println("v2 = normalize(v1) = {: .4f}, nrm(v2) = {: .4f}", v2, nrm(v2));

        CHECK(std::abs(nrm_sq(v1) - 5.0) < eps);
        CHECK(std::abs(nrm_sq(v2) - 1.0) < eps);
        CHECK(abs(value_t(dot(v4, v3)) - 1.0) < eps);

        auto m = vec2d{13.0, 5.0};
        auto prd = m * inv(m);
        CHECK(abs(value_t(gr0(prd)) - 1.0) < eps);
        CHECK(abs(value_t(gr2(prd)) - 0.0) < eps);

        // check inverses - scalar
        // fmt::println("");
        // fmt::println("s1 * inv(s1) = {}", s1 * inv(s1)); // s
        CHECK(abs(nrm(s1 * inv(s1)) - 1) < eps);
        CHECK(abs(value_t(inv(s1) - rev(s1) / nrm_sq(s1))) < eps);

        // check inverses - vector
        // fmt::println("v1 * inv(v1) = {}", v1 * inv(v1)); // mv_e
        CHECK(abs(nrm(gr0(v1 * inv(v1))) - 1) < eps);
        CHECK(abs(nrm(gr2(v1 * inv(v1))) - 0) < eps);
        CHECK(abs(nrm(inv(v1) - rev(v1) / nrm_sq(v1))) < eps);

        // check inverses - pseudoscalar
        // fmt::println("ps1 * inv(ps1) = {}", ps1 * inv(ps1)); // s
        CHECK(abs(nrm(ps1 * inv(ps1)) - 1) < eps);
        CHECK(abs(nrm(inv(ps1) - rev(ps1) / nrm_sq(ps1))) < eps);

        // check inverses - even-grade multivector
        // fmt::println("mve1 * inv(mve1) = {}", mve1 * inv(mve1)); // mv_e
        CHECK(abs(nrm(gr0(mve1 * inv(mve1))) - 1) < eps);
        CHECK(abs(nrm(gr2(mve1 * inv(mve1))) - 0) < eps);
        CHECK(abs(nrm(inv(mve1) - rev(mve1) / nrm_sq(mve1))) < eps);

        // check inverses - multivector
        // fmt::println("mv1 * inv(mv1) = {}", mv1 * inv(mv1)); // mv
        CHECK(abs(nrm(gr0(mv1 * inv(mv1))) - 1) < eps);
        CHECK(abs(nrm(gr1(mv1 * inv(mv1))) - 0) < eps);
        CHECK(abs(nrm(gr2(mv1 * inv(mv1))) - 0) < eps);
        CHECK(abs(nrm(gr0(inv(mv1) * mv1)) - 1) < eps); // left and right inverse
                                                        // are equal
        // fmt::println("");
    }

    TEST_CASE("Vec2d: operations - angle")
    {
        fmt::println("Vec2d: operations - angle");

        std::vector<std::tuple<double, Vec2d<double>>> v1;
        std::vector<std::tuple<double, Vec2d<double>>> v2;
        std::vector<std::tuple<double, Vec2d<double>>> v3;

        for (int i = -12; i <= 12; ++i) {
            double phi = i * pi / 12;
            auto c = Vec2d<double>(std::cos(phi), std::sin(phi));
            v1.emplace_back(std::make_tuple(phi, c));
            // fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .3f},"
            //              " angle={: .4f}",
            //              i, phi, rad2deg(phi), c, angle(e1_2d, c));
        }
        // fmt::println("");

        for (int i = -12; i <= 12; ++i) {
            double phi = i * pi / 12;
            auto c = Vec2d<double>(std::cos(phi + pi / 2), std::sin(phi + pi / 2));
            v2.emplace_back(std::make_tuple(phi, c));
            // fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .3f},"
            //              " angle={: .4f}",
            //              i, phi, rad2deg(phi), c, angle(e2_2d, c));
        }
        // fmt::println("");

        for (int i = -12; i <= 12; ++i) {
            double phi = i * pi / 12;
            auto c = Vec2d<double>(std::cos(phi + pi / 4), std::sin(phi + pi / 4));
            v3.emplace_back(std::make_tuple(phi, c));
            // fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .3f},"
            //              " angle={: .4f}",
            //              i, phi, rad2deg(phi), c, angle(e1_2d + e2_2d, c));
        }
        // fmt::println("");

        for (auto const& [phi, c] : v1) {
            CHECK(abs(phi - angle(e1_2d, c)) < eps);
        }
        for (auto const& [phi, c] : v2) {
            CHECK(abs(phi - angle(e2_2d, c)) < eps);
        }
        auto ref_vec = normalize(e1_2d + e2_2d);
        for (auto const& [phi, c] : v3) {
            CHECK(abs(phi - angle(ref_vec, c)) < eps);
        }

        // auto v = Vec2d<double>{1.0, 0.0};
        // // auto v = Vec2d<double>{1.0, 1.0};
        // for (auto const& [phi, c] : v1) {
        //     auto u1 = v * c;
        //     auto u2 = c * v;
        //     fmt::println("   phi={: .4f}, phi={:> 4.0f}°, c={: .3f},"
        //                  "  u1={: .3f}, u2={: .3f}",
        //                  phi, phi * 180 / pi, c, u1, u2);
        // }
        // fmt::println("");
    }

    TEST_CASE("Vec2d: operations - wedge")
    {
        fmt::println("Vec2d: operations - wedge");

        std::vector<std::tuple<double, Vec2d<double>>> v;

        for (int i = -12; i <= 12; ++i) {
            double phi = i * pi / 12;
            auto c = Vec2d<double>(std::cos(phi), std::sin(phi));
            v.emplace_back(std::make_tuple(phi, c));
            // fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .3f},"
            //              " angle={: .4f}",
            //              i, phi, rad2deg(phi), c, angle(e1_2d, c));
        }
        // fmt::println("");

        for (auto const& [phi, c] : v) {
            CHECK(abs(value_t(wdg(e1_2d, c)) - sin(angle(e1_2d, c))) < eps);
        }
    }

    TEST_CASE("Vec2d: operations - project / reject / reflect")
    {
        fmt::println("Vec2d: operations - project / reject / reflect");

        vec2d v1{1.5, 4.0};
        vec2d v2{3.0, 1.5};

        vec2d v3{project_onto(v1, v2)};
        vec2d v4{reject_from(v1, v2)};
        vec2d v5{v3 + v4};

        // fmt::println("v1  = {: .4f}, nrm(v1) = {: .4f}", v1, nrm(v1));
        // fmt::println("v2  = {: .4f}, nrm(v2) = {: .4f}", v2, nrm(v2));
        // fmt::println("v2u = {: .4f}, nrm(v2) = {: .4f}", v2u, nrm(v2u));
        // fmt::println("");
        // fmt::println("v3 = project_onto(v1, v2) = {: .4f},"
        //              " nrm(v3) = {: .4f}",
        //              v3, nrm(v3));
        // fmt::println("v4 = reject_from(v1, v2)  = {: .4f},"
        //              " nrm(v4) = {: .4f}",
        //              v4, nrm(v4));
        // fmt::println("v5 = v3 + v4              = {: .4f},"
        //              " nrm(v5) = {: .4f}",
        //              v5, nrm(v5));
        // fmt::println("");

        vec2d v{1.0, 3.0};
        vec2d b{e1_2d + e2_2d};

        // fmt::println("v  = {}", v);
        // fmt::println("b  = {}", b);
        // fmt::println("reflect_on_vec(v,b)  = {}", reflect_on_vec(v, b));
        // fmt::println("reflect_on(v,b)  = {}", reflect_on(v, b));
        // fmt::println("");


        CHECK(v3 + v4 == v5);
        CHECK(abs(value_t(dot(v3, v4))) < eps);
        CHECK(v5 == v1);

        CHECK(inv(v2) * wdg(v2, v1) == wdg(v1, v2) * inv(v2));

        CHECK(reflect_on_vec(v, b).x == 3);
        CHECK(reflect_on_vec(v, b).y == 1);
        CHECK(reflect_on(v, b).x == -3);
        CHECK(reflect_on(v, b).y == -1);

        // checking time required
        //
        // auto start = std::chrono::system_clock::now();
        // for (size_t i = 0; i < 10000000; ++i) {
        //     vec2d v = reject_from(v1, v2);
        // }
        // auto end = std::chrono::system_clock::now();
        // auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(end -
        // start); fmt::println("The measurement took {}", elapsed);

        // point reflected on a vector
        vec2d p{4, 1};
        CHECK(reflect_on_vec(p, x_dir_2d) == vec2d{4, -1});

        // coordinate axis reflected on perpendicular axis yield their negatives
        CHECK(reflect_on_vec(y_dir_2d, x_dir_2d) == -y_dir_2d);
        CHECK(reflect_on_vec(x_dir_2d, y_dir_2d) == -x_dir_2d);

        // coordinate axis reflected on itself remains itself (identity)
        CHECK(reflect_on_vec(x_dir_2d, x_dir_2d) == x_dir_2d);
        CHECK(reflect_on_vec(y_dir_2d, y_dir_2d) == y_dir_2d);

        // point reflected on a hyperplane that the vector is a normal to
        // the hyperplane can be created by taking the dual (or the rcmpl) of the normal
        CHECK(reflect_on(p, r_dual(x_dir_2d)) == vec2d{4, -1});

        // coordinate axis reflected on perpendicular axis yield their negatives
        CHECK(reflect_on(y_dir_2d, r_dual(x_dir_2d)) == -y_dir_2d);
        CHECK(reflect_on(x_dir_2d, r_dual(y_dir_2d)) == -x_dir_2d);

        // coordinate axis reflected on itself remains itself (identity)
        CHECK(reflect_on(x_dir_2d, r_dual(x_dir_2d)) == x_dir_2d);
        CHECK(reflect_on(y_dir_2d, r_dual(y_dir_2d)) == y_dir_2d);
    }

    TEST_CASE("Vec2d: operations - rotations")
    {
        fmt::println("Vec2d: operations - rotations");


        std::vector<std::tuple<double, Vec2d<double>>> v;

        // fmt::println("");
        for (int i = -12; i <= 12; ++i) {
            double phi = i * pi / 12;
            auto c = vec2d(std::cos(phi), std::sin(phi));
            v.emplace_back(std::make_tuple(phi, c));
            // fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .3f},"
            //              " angle={: .4f}",
            //              i, phi, rad2deg(phi), c, angle(e1_2d, c));
            CHECK(c == rotate(e1_2d, get_rotor(I_2d, phi)));

            // rotation of a ega2d multivector is to rotate the vector part exclusively
            auto mv_rev = mvec2d{scalar2d{4.0}, e1_2d, pscalar2d{-2.0}};
            auto mv_rot = mvec2d{scalar2d{4.0}, c, pscalar2d{-2.0}};
            CHECK(mv_rot == rotate(mv_rev, get_rotor(I_2d, phi)));
        }


        // check same rotation applied to many points
        std::vector<Vec2d<double>> vec_ref(100);
        std::vector<Vec2d<double>> vec_rot(100);
        std::vector<Vec2d<double>> vec_rot_calc(100);

        // prepare for checking vector-based rotation (after the loop)
        double phi = pi / 12;
        for (size_t i = 0; i < 100; ++i) {
            vec_ref.push_back(e1_2d);
            vec_rot.emplace_back(rotate(e1_2d, get_rotor(I_2d, phi)));
        }

        vec_rot_calc = rotate(vec_ref, get_rotor(I_2d, phi));
        for (size_t i = 0; i < 100; ++i) {
            CHECK(vec_rot_calc[i] == vec_rot[i]);
        }

        // fmt::println("");
    }

    ////////////////////////////////////////////////////////////////////////////////
    // Vec2d<T> Gram-Schmidt-Orthogonalization
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("Vec2d: Gram-Schmidt-Orthogonalization")
    {
        fmt::println("Vec2d: Gram-Schmidt-Orthogonalization");

        vec2d v1{2.0, 2.0};
        vec2d v2{-1.5, 2.5};
        vec2d v3{1.5, -2.5};

        std::vector<vec2d> og12 = gs_orthogonal(v1, v2);
        std::vector<vec2d> og13 = gs_orthogonal(v1, v3);

        std::vector<vec2d> on12 = gs_orthonormal(v1, v2);
        std::vector<vec2d> on13 = gs_orthonormal(v1, v3);

        // fmt::println("v1  = {: .4f}, nrm(v1) = {: .4f}, angle = {: .2f}°", v1, nrm(v1),
        //              rad2deg(angle(e1_2d, v1)));
        // fmt::println("v2  = {: .4f}, nrm(v2) = {: .4f}, angle = {: .2f}°", v2, nrm(v2),
        //              rad2deg(angle(e1_2d, v2)));
        // fmt::println("v3  = {: .4f}, nrm(v2) = {: .4f}, angle = {: .2f}°", v3, nrm(v3),
        //              rad2deg(angle(e1_2d, v3)));
        // fmt::println("");
        // fmt::println("og12[0]  = {: .4f}, nrm(og12[0]) = {: .4f}, angle = {: .2f}°",
        //              og12[0], nrm(og12[0]), rad2deg(angle(e1_2d, og12[0])));
        // fmt::println("og12[1]  = {: .4f}, nrm(og12[1]) = {: .4f}, angle = {: .2f}°",
        //              og12[1], nrm(og12[1]), rad2deg(angle(e1_2d, og12[1])));
        // fmt::println("on12[0]  = {: .4f}, nrm(on12[0]) = {: .4f}, angle = {: .2f}°",
        //              on12[0], nrm(on12[0]), rad2deg(angle(e1_2d, on12[0])));
        // fmt::println("on12[1]  = {: .4f}, nrm(on12[1]) = {: .4f}, angle = {: .2f}°",
        //              on12[1], nrm(on12[1]), rad2deg(angle(e1_2d, on12[1])));
        // fmt::println("");
        // fmt::println("og13[0]  = {: .4f}, nrm(og13[0]) = {: .4f}, angle = {: .2f}°",
        //              og13[0], nrm(og13[0]), rad2deg(angle(e1_2d, og13[0])));
        // fmt::println("og13[1]  = {: .4f}, nrm(og13[1]) = {: .4f}, angle = {: .2f}°",
        //              og13[1], nrm(og13[1]), rad2deg(angle(e1_2d, og13[1])));
        // fmt::println("on13[0]  = {: .4f}, nrm(on13[0]) = {: .4f}, angle = {: .2f}°",
        //              on13[0], nrm(on13[0]), rad2deg(angle(e1_2d, on13[0])));
        // fmt::println("on13[1]  = {: .4f}, nrm(on13[1]) = {: .4f}, angle = {: .2f}°",
        //              on13[1], nrm(on13[1]), rad2deg(angle(e1_2d, on13[1])));
        // fmt::println("");
        // fmt::println(
        //     "sign(wdg(on12[0],on12[1])/I_2d) = {} (+1: right-handed, -1: left-handed)",
        //     sign(wdg(on12[0], on12[1]) / I_2d));
        // fmt::println(
        //     "sign(wdg(on13[0],on13[1])/I_2d) = {} (+1: right-handed, -1: left-handed)",
        //     sign(wdg(on13[0], on13[1]) / I_2d));
        // fmt::println("");

        CHECK(abs(value_t(dot(og12[0], og12[1]))) < eps);
        CHECK(abs(value_t(dot(on12[0], on12[1]))) < eps);
        CHECK(abs(nrm(on12[0]) - 1.0) < eps);
        CHECK(abs(nrm(on12[1]) - 1.0) < eps);
        CHECK(abs(value_t(dot(og13[0], og13[1]))) < eps);
        CHECK(abs(value_t(dot(on13[0], on13[1]))) < eps);
        CHECK(abs(nrm(on13[0]) - 1.0) < eps);
        CHECK(abs(nrm(on13[1]) - 1.0) < eps);
    }

    TEST_CASE("Vec2d: vector ratio")
    {
        fmt::println("Vec2d: vector ratio");

        auto v1 = vec2d{1, 0};
        auto v2 = vec2d{2, 2};
        auto v3 = vec2d{0, 2};

        // x : v3 = v2 : v1 => x * inv(v3) = v2 * inv(v1)
        //                  => x = v2 * inv(v1) * v3
        //
        // should be same angle between v3 and x as between v1 and v2
        // should be same factor of norms between x and v3 as between v2 and v1

        auto Rs = v2 * inv(v1);
        auto x = Rs * v3;

        // fmt::println("");
        // fmt::println("v1 = {}", v1);
        // fmt::println("v2 = {}", v2);
        // fmt::println("v3 = {}", v3);
        // fmt::println("x  = {}", x);
        // fmt::println("");
        // fmt::println("Rs = {}", Rs);
        // fmt::println("");

        CHECK(abs(angle(v1, v2) - angle(v3, x)) < eps);
        CHECK(abs(nrm(v2) / nrm(v1) - nrm(x) / nrm(v3)) < eps);
    }

    ////////////////////////////////////////////////////////////////////////////////
    // MVec2d<T> basic test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("MVec2d: default init")
    {
        fmt::println("MVec2d: default init");
        // default initialization
        mvec2d v;
        // fmt::println("   v = {}", v);
        CHECK(abs(v.c0) < eps);
        CHECK(abs(v.c1) < eps);
        CHECK(abs(v.c2) < eps);
        CHECK(abs(v.c3) < eps);
    }
    TEST_CASE("MVec2d: with curly braced intializer")
    {
        fmt::println("MVec2d: with curly braced intializer");
        // default initialization
        mvec2d v{0.0, 1.0, 2.0, 3.0};
        // fmt::println("   v = {}", v);
        CHECK(abs(v.c0 - 0.0) < eps);
        CHECK(abs(v.c1 - 1.0) < eps);
        CHECK(abs(v.c2 - 2.0) < eps);
        CHECK(abs(v.c3 - 3.0) < eps);
    }

    TEST_CASE("MVec2d: cp ctor & cp assign incl. type deduction")
    {
        fmt::println("MVec2d: cp ctor & cp assign incl. type deduction");
        // default initialization
        mvec2d v1{0.0, 1.0, 2.0, 3.0}; // init with double (type deduction)
        mvec2d v2{v1};                 // cp ctor
        mvec2d v3 = v2;                // cp assign
        mvec2d v4 = -v3;               // cp assign with unary minus

        // fmt::println("   v1 = {}", v1);
        // fmt::println("   v2 = {}", v2);
        // fmt::println("   v3 = {}", v3);
        // fmt::println("   v4 = {}", v4);

        CHECK(abs(v2.c0 - 0.0) < eps);
        CHECK(abs(v2.c1 - 1.0) < eps);
        CHECK(abs(v2.c2 - 2.0) < eps);
        CHECK(abs(v2.c3 - 3.0) < eps);
        CHECK(abs(v3.c0 - 0.0) < eps);
        CHECK(abs(v3.c1 - 1.0) < eps);
        CHECK(abs(v3.c2 - 2.0) < eps);
        CHECK(abs(v3.c3 - 3.0) < eps);
        CHECK(v4 == -v3);

        // check direct assignment operators (sequence of tests decisive!)
        CHECK((v3 += v2) == 2.0 * v1);
        CHECK((v3 -= v1) == v1);
        CHECK((v3 *= 2.0) == 2.0 * v1);
        CHECK((v3 /= 2.0) == v1);
    }

    TEST_CASE("MVec2d: defining basic types and ctor checks")
    {
        fmt::println("MVec2d: defining basic types and ctor checks");

        auto s = scalar2d(5.0);
        auto v = vec2d{1.0, 2.0};
        auto ps = pscalar2d(-5.0);

        auto mv1 = mvec2d{s};
        auto mv2 = mvec2d{v};
        auto mv3 = mvec2d{ps};
        auto mv4 = mvec2d{s, ps};
        auto mv5 = mvec2d_e{s};
        auto mv6 = mvec2d_e{ps};
        auto mv7 = mvec2d_e{s, ps};
        auto mv8 = mvec2d{mv7};
        auto mv9 = mvec2d{s, v, ps};

        // fmt::println("   mv1 = {}", mv1);
        // fmt::println("   mv2 = {}", mv2);
        // fmt::println("   mv3 = {}", mv3);
        // fmt::println("   mv4 = {}", mv4);
        // fmt::println("   mv5 = {}", mv5);
        // fmt::println("   mv6 = {}", mv6);
        // fmt::println("   mv7 = {}", mv7);
        // fmt::println("   mv8 = {}", mv8);
        // fmt::println("   mv9 = {}", mv9);

        CHECK(gr0(mv1) == s);
        CHECK(gr1(mv2) == v);
        CHECK(gr2(mv3) == ps);

        CHECK(gr0(mv4) == s);
        CHECK(gr2(mv4) == ps);

        CHECK(gr0(mv5) == s);
        CHECK(gr2(mv6) == ps);

        CHECK(gr0(mv7) == s);
        CHECK(gr2(mv7) == ps);

        CHECK(gr0(mv8) == s);
        CHECK(gr2(mv8) == ps);

        CHECK(gr0(mv9) == s);
        CHECK(gr1(mv9) == v);
        CHECK(gr2(mv9) == ps);

        CHECK(gr(s) == 0);
        CHECK(gr(v) == 1);
        CHECK(gr(ps) == 2);
    }

    TEST_CASE("MVec2d: fmt & cout printing")
    {
        fmt::println("MVec2d: fmt & cout printing:\n");

        mvec2d pf{1.0f, 2.00001f, 0.0f, 3.0f};
        mvec2d pd{1.0, 2.00001, 0.0, 3.0};

        std::cout << "   cout: pf = " << pf << std::endl;
        fmt::println("    fmt: pf = {}", pf);
        fmt::println("    fmt: pf = {:.4f}", pf);
        fmt::println("");

        std::cout << "   cout: pd = " << pd << std::endl;
        fmt::println("    fmt: pd = {}", pd);
        fmt::println("    fmt: pd = {:.4f}", pd);
        fmt::println("");

        std::vector<MVec2d<double>> vp1{{1.0, 1.0, 1.0, 2.0}, {0.5, 1.5, 2.0, 2.5}};
        fmt::println("    fmt: vp1 = {}", fmt::join(vp1, ", "));
        fmt::println("    fmt: vp1 = {:g}", fmt::join(vp1, ", "));
        fmt::println("");

        CHECK(nrm_sq(pf - pd) < eps);
    }

    TEST_CASE("MVec2d: vector space and linearity tests")
    {
        fmt::println("MVec2d: vector space and linearity tests");

        // a vector space has scalar multiplication and vector addition defined
        // and is closed under these operations
        //
        // a (linear) vector space fulfills operations tested against below:

        mvec2d p0;
        mvec2d p1{0.0, 1.0, 2.0, 3.0};
        mvec2d p2{0.0, 2.0, 4.0, 6.0};
        mvec2d p3{0.0, 3.0, 6.0, 9.0};
        mvec2d p4 = -p1; // assignment using unary minus
        double s = 2.35;
        double t = -1.3;

        CHECK(p1 + p1 == p2); // addition is defined

        // vector addition
        CHECK(p2 + p1 == p1 + p2);               // addition is commutative
        CHECK((p1 + p2) + p3 == p1 + (p2 + p3)); // addition is associative
        CHECK(p1 + p0 == p1);                    // zero is the additive identity
        CHECK(p1 * 0.0 == p0); // scalar multplication with null creates the null vector

        // scalar multiplication
        CHECK(p1 * 1.0 == p1);                   // 1.0 is the multiplicative identity
        CHECK((s * t) * p1 == s * (t * p1));     // is associative w.r.t. multiplication
        CHECK(s * (p1 + p2) == s * p1 + s * p2); // scalar multiplication distributes
        CHECK((p1 + p2) * s == p1 * s + p2 * s); // over vector addition
        CHECK((s + t) * p1 == s * p1 + t * p1);  // and is associative w.r.t. addition

        // additional tests
        CHECK(p1 + (-p1) == p0); // there is an inverse element with respect to addition
        CHECK(p1 + p2 == p3);    // component wise addition
        CHECK(p1 * 2.0 == p2);   // component wise multiplication
        CHECK(p4 == -p1);
    }

    ////////////////////////////////////////////////////////////////////////////////
    // MVec2d<T> operations test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("MVec2d: wedge product - basic properties")
    {
        fmt::println("MVec2d: wedge product - basic properties");

        vec2d v1{1.0, 2.0};
        vec2d v2{0.5, 3.0};
        vec2d v3{-2.0, 6.0};

        value_t sd = 2.3;
        value_t st = -5.1;
        auto s = scalar2d{sd};
        auto t = scalar2d{st};

        CHECK(wdg(v1, v1) == pscalar2d{});                    // wdg=0 for collin. vectors
        CHECK(wdg(v1, v2) == -wdg(v2, v1));                   // anticommutative for vect.
        CHECK(wdg(wdg(v1, v2), v3) == wdg(v1, wdg(v2, v3)));  // wdg is associative
        CHECK(wdg(v1, v2 + v3) == wdg(v1, v2) + wdg(v1, v3)); // wdg distributes over add.
        CHECK(wdg(v1 + v2, v3) == wdg(v1, v3) + wdg(v2, v3)); // wdg distributes over add.
        CHECK(wdg(sd * v1, v2) == wdg(v1, sd * v2)); // scalars can be factored out of wdg
        CHECK(wdg(sd * v1, v2) == sd * wdg(v1, v2)); // scalars can be factored out of wdg
        CHECK(wdg(s, t) == wdg(t, s));   // wdg between scalars equivalent to scalar mult.
        CHECK(wdg(s, v1) == wdg(v1, s)); // wdg between scalar and vector
        CHECK(wdg(s, v1) == sd * v1);    // wdg between scalar and vector
    }

    TEST_CASE("MVec2d: geometric product - basic properties")
    {
        fmt::println("MVec2d: geometric product - basic properties");

        vec2d v1{1.0, 2.0};
        vec2d v2{0.5, 3.0};
        vec2d v3{-2.0, 6.0};
        pscalar2d B1{-4};

        value_t sd = 2.3;
        value_t st = -5.1;
        auto s = scalar2d{sd};
        auto t = scalar2d{st};

        // nrm_sq(v1) = dot(v1,v1)  for every vector
        CHECK(nrm_sq(v1) == value_t(dot(v1, v1)));

        CHECK(v1 * v2 == dot(v1, v2) + wdg(v1, v2)); // valid for vectors only
        CHECK(v1 * v2 == (v2 >> v1) + wdg(v1, v2));  // contraction = dot for same grades

        // valid also for gr(B1) != gr(v1)
        CHECK(v1 * B1 == gr1((B1 >> v1) + wdg(v1, B1)));
        CHECK(B1 * v1 == gr1((v1 << B1) + wdg(B1, v1)));

        // only valid for vectors (!):
        // dot = gpr symmetric part
        CHECK(dot(v1, v2) == gr0(0.5 * (v1 * v2 + v2 * v1)));
        // wdg = gpr anti-symmetric part
        CHECK(wdg(v1, v2) == gr2(0.5 * (v1 * v2 - v2 * v1)));

        // mathematical characteristics
        CHECK((v1 * v2) * v3 == v1 * (v2 * v3));    // gpr is associative
        CHECK(v1 * (v2 + v3) == v1 * v2 + v1 * v3); // gpr distributes over addition
        CHECK((v1 + v2) * v3 == v1 * v3 + v2 * v3); // wdg distributes over addition
        CHECK((sd * v1) * v2 == v1 * (sd * v2));    // scalars can be factored out of gpr
        CHECK((sd * v1) * v2 == sd * (v1 * v2));    // scalars can be factored out of gpr
        CHECK(s * t == t * s);    // gpr between scalars equivalent to scalar mult.
        CHECK(s * v1 == v1 * s);  // gpr between scalar and vector
        CHECK(s * v1 == sd * v1); // gpr between scalar and vector

        CHECK((e12_2d >> e1_2d) == e2_2d);
        CHECK((e12_2d >> e2_2d) == -e1_2d);
        CHECK((e1_2d << e12_2d) == -e2_2d);
        CHECK((e2_2d << e12_2d) == e1_2d);
        CHECK((e12_2d >> (2.0 * e1_2d - 3.0 * e2_2d)) == 3.0 * e1_2d + 2.0 * e2_2d);
        CHECK(((2.0 * e1_2d - 3.0 * e2_2d) << e12_2d) == -3.0 * e1_2d - 2.0 * e2_2d);
    }

    TEST_CASE("MVec2d: one_2d as geometric-product identity")
    {
        fmt::println("MVec2d: one_2d as geometric-product identity");

        auto v = vec2d{1.0, 2.0};
        auto ps = pscalar2d{-3.0};
        auto mv = mvec2d{scalar2d{4.0}, v, ps};
        auto mv_e = mvec2d_e{scalar2d{4.0}, ps};

        // scalar one_2d is the geometric-product unit
        CHECK(one_2d * v == v);
        CHECK(v * one_2d == v);

        // one_2d_mv is the unit of the full geometric product
        CHECK(one_2d_mv * mv == mv);
        CHECK(mv * one_2d_mv == mv);

        // one_2d_mv_e is the unit of the even-grade geometric product
        CHECK(one_2d_mv_e * mv_e == mv_e);
        CHECK(mv_e * one_2d_mv_e == mv_e);
    }

    TEST_CASE("MVec2d: geometric product tests")
    {
        fmt::println("MVec2d: geometric product tests");

        auto v1 = vec2d{1.0, 2.0};
        auto v2 = vec2d{0.5, 3.0};
        auto d12 = dot(v1, v2);
        auto w12 = wdg(v1, v2);

        mvec2d mv1{v1};
        mvec2d mv2{v2};
        auto wdp = 0.5 * (v1 * v2 + v2 * v1);
        auto wdp_mv12 = 0.5 * (mv1 * mv2 + mv2 * mv1);
        auto wdm = 0.5 * (v1 * v2 - v2 * v1);
        auto wdm_mv12 = 0.5 * (mv1 * mv2 - mv2 * mv1);

        // fmt::println("");
        // fmt::println("   v1 = {}", v1);
        // fmt::println("   v2 = {}", v2);
        // fmt::println("   dot(v1,v2) = {}", d12);
        // fmt::println("   wdg(v1,v2) = {}", w12);
        // fmt::println("");
        // fmt::println("   mv1 = {}", mv1);
        // fmt::println("   mv2 = {}", mv2);
        // fmt::println("   wdp      = 0.5*(v1 * v2 + v2 * v1)     = {}", wdp);
        // fmt::println("   gr0(wdp)                               = {}", gr0(wdp));
        // fmt::println("   wdp_mv12 = 0.5*(mv1 * mv2 + mv2 * mv1) = {}", wdp_mv12);
        // fmt::println("   wdm      = 0.5*(v1 * v2 - v2 * v1)     = {}", wdm);
        // fmt::println("   gr2(wdm)                               = {}", gr2(wdm));
        // fmt::println("   wdm_mv12 = 0.5*(mv1 * mv2 - mv2 * mv1) = {}", wdm_mv12);
        // fmt::println("");
        // fmt::println("   gr0(wdp_mv12) = {}", gr0(wdp_mv12));
        // fmt::println("   gr1(wdp_mv12) = {}", gr1(wdp_mv12));
        // fmt::println("   gr2(wdp_mv12) = {}", gr2(wdp_mv12));
        // fmt::println("");
        // fmt::println("   gr0(wdm_mv12) = {}", gr0(wdm_mv12));
        // fmt::println("   gr1(wdm_mv12) = {}", gr1(wdm_mv12));
        // fmt::println("   gr2(wdm_mv12) = {}", gr2(wdm_mv12));
        // fmt::println("");

        CHECK(d12 == gr0(0.5 * (v1 * v2 + v2 * v1)));
        CHECK(d12 == gr0(0.5 * (mv1 * mv2 + mv2 * mv1)));
        CHECK(w12 == gr2(0.5 * (v1 * v2 - v2 * v1)));
        CHECK(w12 == gr2(0.5 * (mv1 * mv2 - mv2 * mv1)));
        // redundant checks (just do avoid unused variable warnings)
        CHECK(d12 == gr0(wdp_mv12));
        CHECK(w12 == gr2(wdm_mv12));
        CHECK(d12 == gr0(wdp));
        CHECK(w12 == gr2(wdm));
    }

    TEST_CASE("MVec2d: geometric product - combinatorial tests")
    {
        fmt::println("MVec2d: geometric product - combinatorial tests");

        scalar2d s1{3.0};
        scalar2d s2{-1.5};
        vec2d v1{1.0, 2.0};
        vec2d v2{0.5, 3.0};
        pscalar2d ps1{-5.0};
        pscalar2d ps2{2.0};

        // fmt::println("s1  = {}", s1);
        // fmt::println("s2  = {}", s2);
        // fmt::println("v1  = {}", v1);
        // fmt::println("v2  = {}", v2);
        // fmt::println("ps1 = {}", ps1);
        // fmt::println("ps2 = {}", ps2);

        // checks all ctor combinations and equivalence of simplified products with
        // geometric product of a fully populated multivector
        //
        // assumption: the geometric product of a fully populated multivector serves as
        //             reference and is correctly implemented
        //             results are relative to full geometric product

        // MVec2d_E * MVec2d
        CHECK(mvec2d{s1, ps1} * mvec2d{s1, v1, ps1} ==
              mvec2d{mvec2d_e{s1, ps1} * mvec2d{s1, v1, ps1}});

        // MVec2d * MVec2d_E
        CHECK(mvec2d{s1, v1, ps1} * mvec2d{s1, ps1} ==
              mvec2d{mvec2d{s1, v1, ps1} * mvec2d_e{s1, ps1}});

        // MVec2d_E * MVec2d_E
        CHECK(mvec2d{s1, ps1} * mvec2d{s2, ps2} ==
              mvec2d{mvec2d_e{s1, ps1} * mvec2d_e{s2, ps2}});

        // MVec2d_E * Vec2d
        CHECK(mvec2d{s1, ps1} * mvec2d{v2} == mvec2d{mvec2d_e{s1, ps1} * v2});

        // Vec2d * MVec2d_E
        CHECK(mvec2d{v1} * mvec2d{s2, ps2} == mvec2d{v1 * mvec2d_e{s2, ps2}});

        // Vec2d * Vec2d
        CHECK(mvec2d{v1} * mvec2d{v2} == mvec2d{v1 * v2});

        // PScalar2d * MVec2d
        CHECK(mvec2d{ps1} * mvec2d{s2, v2, ps2} == mvec2d{ps1 * mvec2d{s2, v2, ps2}});

        // MVec2d * Pscalar2d
        CHECK(mvec2d{s1, v1, ps1} * mvec2d{ps2} == mvec2d{mvec2d{s1, v1, ps1} * ps2});

        // PScalar2d * MVec2d_E
        CHECK(mvec2d{ps1} * mvec2d{s2, ps2} == mvec2d{ps1 * mvec2d_e{s2, ps2}});

        // MVec2d_E * Pscalar2d
        CHECK(mvec2d{s1, ps1} * mvec2d{ps2} == mvec2d{mvec2d_e{s1, ps1} * ps2});

        // PScalar2d * Vec2d
        CHECK(mvec2d{ps1} * mvec2d{v2} == mvec2d{ps1 * v2});

        // Vec2d * Pscalar2d
        CHECK(mvec2d{v1} * mvec2d{ps2} == mvec2d{v1 * ps2});

        // Pscalar2d * Pscalar2d
        CHECK(mvec2d{ps1} * mvec2d{ps2} == mvec2d{ps1 * ps2});

        // Scalar * Scalar
        CHECK(mvec2d{s1} * mvec2d{s2} == mvec2d{s1 * s2});
    }

    TEST_CASE("MVec2d geometric product tests - recovering vectors from the "
              "geometric product")
    {
        fmt::println("MVec2d: geometric product tests - recovering vectors from the "
                     "geometric product");

        // Two multivectors mv1 and mv2 formed from vectors v1 and v2.
        // (gr0(mv1)==0 && gr1(mv1) != 0 && gr2(mv1)==0 &&
        //  gr0(mv2)==0 && gr1(mv2) != 0 && gr2(mv2)==0 )
        //
        // They are multiplied by the geometric product to form a multivector C
        // C = mv1(v1) * mv2(v2) = mv1 * mv2
        //
        // C contains a scalar part and a bivector part exclusively,
        // the remaining components are zero.
        // (gr0(C) != 0 && gr1(C)==0 && gr2(C) !=0)
        //
        // The scalar part of C represents the parts of v1 and v2
        // that are parallel to each other.
        // The bivector part of C represents the parts of v1 and v2
        // that are perpendicular to each other.
        //
        // multiply C from the right with inv(v2) recovers v1
        // multiply C from the left the the inv(v1) recovers v2

        vec2d a{1.0, 2.0};
        vec2d b{0.5, 3.0};
        mvec2d C{scalar2d(dot(a, b)), pscalar2d(wdg(a, b))};
        mvec2d gpr_right = C * mvec2d{inv(b)};
        mvec2d gpr_left = mvec2d{inv(a)} * C;

        // fmt::println("   a  = {}", a);
        // fmt::println("   b  = {}", b);
        // fmt::println("   C = a * b = {}", C);
        // fmt::println("");
        // fmt::println("   C * bi = gpr_right = {}", gpr_right);
        // fmt::println("   ai * C = gpr_left  = {}", gpr_left);
        // fmt::println("   gr1(gpr_right) = a = {}", gr1(gpr_right));
        // fmt::println("   gr1(gpr_left)  = b = {}", gr1(gpr_left));

        CHECK(a == gr1(gpr_right));
        CHECK(b == gr1(gpr_left));
    }

    TEST_CASE("MVec2d: geometric product - link to inner and outer products")
    {
        fmt::println("MVec2d: geometric product - link to inner and outer products");
        vec2d u{1.0, 2.0};

        scalar2d s{3};
        vec2d v{-3.0, 2.5};
        pscalar2d ps{4.0};

        // fmt::println("");
        // fmt::println("u = {}", u);
        // fmt::println("s = {}", s);
        // fmt::println("v = {}", v);
        // fmt::println("ps = {}", ps);
        // fmt::println("");

        // fmt::println("");
        // fmt::println("scalar case: ");
        CHECK(u * s == gr1((s >> u) + wdg(u, s)));
        CHECK(u * s == gr1(rwdg(s, r_dual(u)) + wdg(u, s)));

        // fmt::println("");
        // fmt::println("u * s = {}", u * s);
        // fmt::println("");
        // fmt::println("(s >> u) = {}", (s >> u));
        // fmt::println("wdg(u, s) = {}", wdg(u, s));
        // fmt::println("(s >> u) + wdg(u, s) = {}", (s >> u) + wdg(u, s));
        // fmt::println("gr1((s >> u) + wdg(u, s)) = {}", gr1((s >> u) + wdg(u, s)));
        // fmt::println("");
        // fmt::println("r_dual(u) = {}", r_dual(u));
        // fmt::println("rwdg(s,r_dual(u))= {}", rwdg(s, r_dual(u)));
        // fmt::println("wdg(u, s) = {}", wdg(u, s));
        // fmt::println("rwdg(s,r_dual(u)) + wdg(u, s) = {}",
        //              rwdg(s, r_dual(u)) + wdg(u, s));
        // fmt::println("gr1(rwdg(s,r_dual(u)) + wdg(u, s)) = {}",
        //              gr1(rwdg(s, r_dual(u)) + wdg(u, s)));
        // fmt::println("");

        CHECK(s * u == gr1((u << s) + wdg(s, u)));
        CHECK(s * u == gr1(rwdg(l_dual(u), s) + wdg(s, u)));

        // fmt::println("");
        // fmt::println("s * u = {}", s * u);
        // fmt::println("");
        // fmt::println("(u << s) = {}", (u << s));
        // fmt::println("wdg(s, u) = {}", wdg(s, u));
        // fmt::println("(u << s) + wdg(s, u) = {}", (u << s) + wdg(s, u));
        // fmt::println("gr1((u << s) + wdg(s, u)) = {}", gr1((u << s) + wdg(s, u)));
        // fmt::println("");
        // fmt::println("l_dual(u) = {}", l_dual(u));
        // fmt::println("rwdg(l_dual(u), s)= {}", rwdg(l_dual(u), s));
        // fmt::println("wdg(s, u) = {}", wdg(s, u));
        // fmt::println("rwdg(l_dual(u), s) + wdg(s, u) = {}",
        //              rwdg(l_dual(u), s) + wdg(s, u));
        // fmt::println("gr1(rwdg(l_dual(u), s) + wdg(s, u)) = {}",
        //              gr1(rwdg(l_dual(u), s) + wdg(s, u)));
        // fmt::println("");

        // fmt::println("");
        // fmt::println("vector case: ");
        CHECK(u * v == (v >> u) + wdg(u, v));
        CHECK(u * v == rwdg(v, r_dual(u)) + wdg(u, v));

        // fmt::println("");
        // fmt::println("u * v = {}", u * v);
        // fmt::println("");
        // fmt::println("(v >> u) = {}", (v >> u));
        // fmt::println("wdg(u, v) = {}", wdg(u, v));
        // fmt::println("(v >> u) + wdg(u, v) = {}", (v >> u) + wdg(u, v));
        // fmt::println("");
        // fmt::println("r_dual(u) = {}", r_dual(u));
        // fmt::println("rwdg(v,r_dual(u))= {}", rwdg(v, r_dual(u)));
        // fmt::println("wdg(u, v) = {}", wdg(u, v));
        // fmt::println("rwdg(v,r_dual(u)) + wdg(u, v) = {}",
        //              rwdg(v, r_dual(u)) + wdg(u, v));
        // fmt::println("");

        CHECK(v * u == (u << v) + wdg(v, u));
        CHECK(v * u == rwdg(l_dual(u), v) + wdg(v, u));

        // fmt::println("");
        // fmt::println("v * u = {}", v * u);
        // fmt::println("");
        // fmt::println("(u << v) = {}", (u << v));
        // fmt::println("wdg(v, u) = {}", wdg(v, u));
        // fmt::println("(u << v) + wdg(v, u) = {}", (u << v) + wdg(v, u));
        // fmt::println("");
        // fmt::println("l_dual(u) = {}", l_dual(u));
        // fmt::println("rwdg(l_dual(u), v)= {}", rwdg(l_dual(u), v));
        // fmt::println("wdg(v, u) = {}", wdg(v, u));
        // fmt::println("rwdg(l_dual(u), v) + wdg(v, u) = {}",
        //              rwdg(l_dual(u), v) + wdg(v, u));
        // fmt::println("");

        // fmt::println("");
        // fmt::println("pscalar case: ");
        CHECK(u * ps == gr1((ps >> u) + wdg(u, ps)));
        CHECK(u * ps == gr1(rwdg(ps, r_dual(u)) + wdg(u, ps)));

        // fmt::println("");
        // fmt::println("u * ps = {}", u * ps);
        // fmt::println("");
        // fmt::println("(ps >> u) = {}", (ps >> u));
        // fmt::println("wdg(u, ps) = {}", wdg(u, ps));
        // fmt::println("(ps >> u) + wdg(u, ps) = {}", (ps >> u) + wdg(u, ps));
        // fmt::println("gr1((ps >> u) + wdg(u, ps)) = {}", gr1((ps >> u) + wdg(u, ps)));
        // fmt::println("");
        // fmt::println("r_dual(u) = {}", r_dual(u));
        // fmt::println("rwdg(ps,r_dual(u))= {}", rwdg(ps, r_dual(u)));
        // fmt::println("wdg(u, ps) = {}", wdg(u, ps));
        // fmt::println("rwdg(ps,r_dual(u)) + wdg(u, ps) = {}",
        //              rwdg(ps, r_dual(u)) + wdg(u, ps));
        // fmt::println("gr1(rwdg(ps,r_dual(u)) + wdg(u, ps)) = {}",
        //              gr1(rwdg(ps, r_dual(u)) + wdg(u, ps)));
        // fmt::println("");

        CHECK(ps * u == gr1((u << ps) + wdg(ps, u)));
        CHECK(ps * u == gr1(rwdg(l_dual(u), ps) + wdg(ps, u)));

        // fmt::println("");
        // fmt::println("ps * u = {}", ps * u);
        // fmt::println("");
        // fmt::println("(u << ps) = {}", (u << ps));
        // fmt::println("wdg(ps, u) = {}", wdg(ps, u));
        // fmt::println("(u << ps) + wdg(ps, u) = {}", (u << ps) + wdg(ps, u));
        // fmt::println("gr1((u << ps) + wdg(ps, u)) = {}", gr1((u << ps) + wdg(ps, u)));
        // fmt::println("");
        // fmt::println("l_dual(u) = {}", l_dual(u));
        // fmt::println("rwdg(l_dual(u), ps)= {}", rwdg(l_dual(u), ps));
        // fmt::println("wdg(ps, u) = {}", wdg(ps, u));
        // fmt::println("rwdg(l_dual(u), ps) + wdg(ps, u) = {}",
        //              rwdg(l_dual(u), ps) + wdg(ps, u));
        // fmt::println("gr1(rwdg(l_dual(u), ps) + wdg(ps, u)) = {}",
        //              gr1(rwdg(l_dual(u), ps) + wdg(ps, u)));
        // fmt::println("");

        // fmt::println("");
    }

    TEST_CASE("MVec2d: geometric product tests - equivalence tests")
    {
        fmt::println("MVec2d: geometric product tests - equivalence tests");

        vec2d a{1.0, 2.0};
        vec2d b{0.5, 3.0};
        mvec2d mva{a};
        mvec2d mvb{b};

        auto dot_ab = dot(a, b);
        auto wdg_ab = wdg(a, b);

        mvec2d ab = a * b;
        mvec2d abm = mva * mvb;
        mvec2d abd{scalar2d(dot_ab), wdg_ab};

        // fmt::println("   a                                = {}", a);
        // fmt::println("   mva                              = {}", mva);
        // fmt::println("   b                                = {}", b);
        // fmt::println("   mvb                              = {}", mvb);
        // fmt::println("   ab  = a * b                      = {}", ab);
        // fmt::println("   abm = mva * mvb                  = {}", abm);
        // fmt::println("   abd = MVec2d(dot(a,b), wdg(a,b)) = {}", abd);

        CHECK(ab == abm);
        CHECK(ab == abd);
    }

    TEST_CASE("MVec2d: assignment tests")
    {
        fmt::println("MVec2d: assignment tests");

        vec2d v1{1.0, 2.0};
        vec2d v2{0.5, 3.0};

        mvec2d mv1{0.0, 1.0, 2.0, 0.0};
        mvec2d mv2{0.0, 0.5, 3.0, 0.0};
        mvec2d mv3{v1};
        mvec2d mv4 = v2;


        // fmt::println("   v1 = {}", v1);
        // fmt::println("   v2 = {}", v2);
        // fmt::println("");
        // fmt::println("   mv1 = {}", mv1);
        // fmt::println("   mv2 = {}", mv2);
        // fmt::println("   mv3 = {}", mv3);
        // fmt::println("   mv4 = {}", mv4);
        // mvec2d mv5(scalar2d(5.0));
        // mvec2d mv6(pscalar2d(6.0));
        // fmt::println("   mv5 = {}", mv5);
        // fmt::println("   mv6 = {}", mv6);
        // fmt::println("");
        // fmt::println("   gr1(mv1) = {}", gr1(mv1));
        // fmt::println("   gr1(mv2) = {}", gr1(mv2));
        // fmt::println("   gr1(mv3) = {}", gr1(mv3));
        // fmt::println("   gr1(mv3) = {}", gr1(mv4));

        CHECK(gr1(mv1) == v1);
        CHECK(gr1(mv2) == v2);
        CHECK(gr1(mv3) == v1);
        CHECK(gr1(mv4) == v2);
        CHECK(mv1 == mv3);
        CHECK(mv4 == mv2);
    }

    TEST_CASE("MVec2d: modeling complex numbers")
    {
        fmt::println("MVec2d: modeling complex numbers");

        vec2d v1{1.0, -1.0};
        mvec2d v1m{v1}; // full 2d multivector

        // multiplying with e1 from the left should make it a complex number
        // i.e. a multivector with a scalar (=Re) and a bivector part (=Im)
        // (for test purposes here, the even subalgebra would be sufficient)
        auto vc = e1_2d * v1;
        auto vcm = e1_2d_mv * v1m; // full gpr

        // multiplying with I2 from the right should rotate by +90°
        auto vr = vc * I_2d;
        auto vrm = vcm * I_2d_mv; // full gpr

        // multiplying with I2 from the left should rotate by -90°
        auto vl = I_2d * vc;
        auto vlm = I_2d_mv * vcm; // full gpr

        // defining a complex number in all three forms
        auto u = vec2d{1.0, 0.0};
        auto v = vec2d(std::cos(pi / 6.0), std::sin(pi / 6.0)); // unit vec +30%
        auto angle_uv = angle(u, v);

        auto uv = u * v; // complex number with real part and bivector part
        auto a = gr0(uv);
        auto b = gr2(uv);
        auto r = sqrt(value_t(a * a + b * b));

        // fmt::println("   I_2d          = {}", I_2d);
        // fmt::println("   I_2d_mv         = {}", I_2d_mv);
        // fmt::println("   I_2d * I_2d   = {}", I_2d * I_2d);
        // fmt::println("   I_2d_mv * I_2d_mv = {}", I_2d_mv * I_2d_mv);
        // fmt::println("");
        // fmt::println("   e1_2d  = {}", e1_2d);
        // fmt::println("   e1_2d_mv = {}", e1_2d_mv);
        // fmt::println("   e2_2d  = {}", e2_2d);
        // fmt::println("   e2_2d_mv = {}", e2_2d_mv);
        // fmt::println("");
        // fmt::println("   vc   = {}", vc);
        // fmt::println("   vcm  = {}", vcm);
        // fmt::println("   vr   = {}", vr);
        // fmt::println("   vrm  = {}", vrm);
        // fmt::println("   vl   = {}", vl);
        // fmt::println("   vlm  = {}", vlm);
        // fmt::println("");
        // fmt::println("   v1         = {}", v1);
        // fmt::println("   v1 * I_2d  = {}", v1 * I_2d);
        // fmt::println("   I_2d * v1  = {}", I_2d * v1);
        // fmt::println("");
        // fmt::println("   u        = {}", u);
        // fmt::println("   v        = {}", v);
        // fmt::println("   angle_uv = {:.3}°", angle_uv * 180 / pi);
        // fmt::println("");
        // fmt::println("   uv                  = {}", uv);
        // fmt::println("   a = gr0(uv)         = {}", a);
        // fmt::println("   b = gr2(uv)         = {}", b);
        // fmt::println("   r = sqrt(a^2 + b^2) = {}", r);
        // fmt::println("   r exp(angle_uv) = {}", r *
        // exp(pscalar2d(angle_uv))); HINT:declaring angle_uv a PScalar2d
        // makes it a bivector angle, i.e. a multiple of the bivector I_2d ATTENTION:
        // if you don't declare it as such, the normal exponential function
        //            will be called, resulting in a scalar result!

        CHECK(abs(angle_uv - pi / 6.0) < eps);
        CHECK(abs(r - 0.5 * std::sqrt(2.0)) < eps);
        CHECK(gr0(vc) == gr0(vcm));
        CHECK(gr2(vc) == gr2(vcm));
        CHECK(gr0(vr) == gr0(vrm));
        CHECK(gr2(vr) == gr2(vrm));
        CHECK(gr0(vl) == gr0(vlm));
        CHECK(gr2(vl) == gr2(vlm));
        CHECK(v1.x == (v1 * I_2d).y); // rotation +90°
        CHECK(v1.y == -(v1 * I_2d).x);
        CHECK(v1.x == -(I_2d * v1).y); // rotation -90°
        CHECK(v1.y == (I_2d * v1).x);
        CHECK(abs(nrm(vc) - std::sqrt(2.0)) < eps);
    }

    ////////////////////////////////////////////////////////////////////////////////
    // MVec2d_E<T> operations test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("MVec2d_E: modelling complex numbers - basics")
    {
        fmt::println("MVec2d_E: modelling complex numbers - basics");

        // defining a complex number in all three forms as multivector
        auto u = vec2d{1.0, 0.0};
        auto v = vec2d(std::cos(pi / 6.0), std::sin(pi / 6.0)); // unit vec +30°

        auto angle_uv = angle(u, v);

        auto uv = u * v; // complex number with real part and bivector part
        auto v2 = rotate(u, exp(value_t(-0.5) * angle_uv * I_2d));
        auto re = gr0(uv);
        auto im = gr2(uv);
        auto r = sqrt(value_t(re * re + im * im));

        mvec2d_e a{1.0, 0.0};
        mvec2d_e b{1.0, 1.0};
        mvec2d_e c{a + b};
        mvec2d_e d{a - b};
        mvec2d_e e{2.0 * b};
        mvec2d_e f{b * 2.0};
        mvec2d_e g{-e};
        mvec2d_e h{0.0, 1.0};
        mvec2d_e as = a * a;
        mvec2d_e hs = h * h;

        mvec2d_e j = b * c;
        auto k = I_2d;
        mvec2d n = I_2d_mv;
        // fmt::println("   Multivector form of complex numbers:");
        // fmt::println("   u                     = {}", u);
        // fmt::println("   v                     = {}", v);
        // fmt::println("   angle(u,v)            = {:.3}°", angle_uv * 180 / pi);
        // fmt::println("   uv = u * v            = {}", uv);
        // fmt::println("   re = gr0(uv)          = {}", re);
        // fmt::println("   im = gr2(uv)          = {}", im);
        // fmt::println("   r = sqrt(re^2 + im^2) = {}", r);
        // fmt::println("");
        // fmt::println("   Using the even subalgebra only (std form of complex
        // numbers):");
        // // declaring angle_uv a PScalar2d makes it a bivector angle,
        // // i.e. a multiple of the bivector I_2d
        // // ATTENTION: if you don't declare it as such, the normal exponential
        // function
        // //            will be called, resulting in a scalar result!
        // fmt::println("   v2=exp(angle_uv*I_2d) = {}", v2);
        // fmt::println("");
        // fmt::println("   a         = {}", a);
        // fmt::println("   b         = {}", b);
        // fmt::println("   c = a+b   = {}", c);
        // fmt::println("   d = a-b   = {}", d);
        // fmt::println("   e = 2.0*b = {}", e);
        // fmt::println("   f = b*2.0 = {}", f);
        // fmt::println("   g = -e    = {}", g);
        // fmt::println("");
        // fmt::println("   h =           = {}", h);
        // fmt::println("   as = a * a    = {}", as);
        // fmt::println("   hs = h * h    = {}", hs);
        // fmt::println("   b * h         = {}", b * h);
        // fmt::println("   h * b         = {}", h * b);
        // fmt::println("");
        // fmt::println("   j = b * c     = {}", j);
        // fmt::println("");
        // fmt::println("   k = I_2d                         = {}", k);
        // fmt::println("   n = I_2d_mv                        = {}", n);

        CHECK(abs(r - 0.5 * std::sqrt(2.0)) < eps);
        CHECK(c == a + b);
        CHECK(d == a - b);
        CHECK(e == 2.0 * b);
        CHECK(f == b * 2.0);
        CHECK(g == -e);
        CHECK(as == a);
        CHECK(hs == mvec2d_e(-1.0, 0.0));
        CHECK(j == b * c);
        CHECK(k == I_2d);
        CHECK(v.x == v2.x);
        CHECK(v.y == v2.y);
        CHECK(b * h ==
              h * b); // the 2d pseudoscalar commutes commutes with complex numbers
        CHECK(n == I_2d_mv);
        CHECK(rev(b + c) == rev(b) + rev(c));
        CHECK(rev(b * c) == rev(b) * rev(c));
        CHECK(nrm(b * c) == nrm(b) * nrm(c));
        CHECK(b * c == c * b);

        CHECK(abs(nrm_sq(mvec2d_e{1.0, 1.0}) - 2.0) < eps);
        CHECK(abs(nrm(mvec2d_e{1.0, 1.0}) - std::sqrt(2.0)) < eps);
        CHECK(rev(mvec2d_e{1.0, 1.0}) == mvec2d_e{1.0, -1.0});
        CHECK(abs(nrm(mvec2d_e{scalar2d(1.0), pscalar2d(1.0)}) - std::sqrt(2.0)) < eps);

        CHECK(mvec2d_e{-1.0, 1.0} * inv(mvec2d_e{-1.0, 1.0}) == mvec2d_e{1.0, 0.0});
        CHECK(abs(value_t(gr0(mvec2d_e{-1.0, 1.0} * rev(mvec2d_e{-1.0, 1.0}))) -
                  nrm_sq(mvec2d_e{-1.0, 1.0})) < eps);
        CHECK(abs(value_t(gr2(mvec2d_e{-1.0, 1.0} * rev(mvec2d_e{-1.0, 1.0})))) < eps);

        CHECK(abs(angle_to_re(mvec2d_e{1.0, 0.0}) - 0.0) < eps);
        CHECK(abs(angle_to_re(mvec2d_e{1.0, 1.0}) - pi / 4.0) < eps);
        CHECK(abs(angle_to_re(mvec2d_e{0.0, 1.0}) - pi / 2.0) < eps);
        CHECK(abs(angle_to_re(mvec2d_e{-1.0, 1.0}) - pi * 3.0 / 4.0) < eps);
        CHECK(abs(angle_to_re(mvec2d_e{-1.0, 0.0}) - pi) < eps);
        CHECK(abs(angle_to_re(mvec2d_e{1.0, -1.0}) - (-pi / 4.0)) < eps);
        CHECK(abs(angle_to_re(mvec2d_e{0.0, -1.0}) - (-pi / 2.0)) < eps);
        CHECK(abs(angle_to_re(mvec2d_e{-1.0, -1.0}) - (-pi * 3.0 / 4.0)) < eps);

        CHECK(vec2d{1.0, 0.0} * vec2d{1.1, 1.1} ==
              rev(vec2d{1.1, 1.1} * vec2d{1.0, 0.0}));
        CHECK(exp(I_2d * pi / 4.0) == rev(exp(I_2d * (-pi / 4.0))));
        CHECK(exp(I_2d * (-angle_uv)) * u ==
              u * exp(I_2d * angle_uv)); // 2d rotation direct
        CHECK(rotate(u, get_rotor(I_2d, angle_uv)) ==
              v); // 2d rotation with double product
                  // completely as in the 3d case
                  // more effort computationally,
                  // but independent of dimension of
                  // space
    }

    TEST_CASE("MVec2d_E: modelling complex numbers - products")
    {
        fmt::println("MVec2d_E: modelling complex numbers - products");

        // std::vector<std::tuple<double, MVec2d_E<double>>> c_v;
        // for (int i = -12; i <= 12; ++i) {
        //     double phi = i * pi / 12;
        //     mvec2d_e c = exp(pscalar2d(phi));
        //     c_v.push_back(std::make_tuple(phi, c));
        //     fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .3f},"
        //                  " angle={: .4f}",
        //                  i, phi, phi * 180 / pi, c, angle(c));
        // }
        // fmt::println("");

        // auto v = Vec2d<double>{1.0, 0.0};
        // // auto v = Vec2d<double>{1.0, 1.0};
        // for (auto const& [phi, c] : c_v) {
        //     auto u1 = v * c;
        //     auto u2 = c * v;
        //     fmt::println("   phi={: .4f}, phi={:> 4.0f}°, c={: .3f},"
        //                  "  u1={: .3f}, u2={: .3f}",
        //                  phi, phi * 180 / pi, c, u1, u2);
        // }
        // fmt::println("");


        CHECK(mvec2d_e{2.0, 3.0} * mvec2d{-1.0, 1.5, -2.0, -3.0} ==
              mvec2d{2.0, 0.0, 0.0, 3.0} * mvec2d{-1.0, 1.5, -2.0, -3.0});
        CHECK(mvec2d_e{2.0, 3.0} * vec2d{1.5, -2.0} ==
              gr1(mvec2d{2.0, 0.0, 0.0, 3.0} * mvec2d{0.0, 1.5, -2.0, 0.0}));

        CHECK(gr0(vec2d{1.5, -2.0} * vec2d{2.0, 3.0}) ==
              gr0(mvec2d{0.0, 1.5, -2.0, 0.0} * mvec2d{0.0, 2.0, 3.0, 0.0}));
        CHECK(gr2(vec2d{1.5, -2.0} * vec2d{2.0, 3.0}) ==
              gr2(mvec2d{0.0, 1.5, -2.0, 0.0} * mvec2d{0.0, 2.0, 3.0, 0.0}));

        // multiply from left
        CHECK(pscalar2d(1.5) * mvec2d{-1.0, 1.5, -2.0, -3.0} ==
              mvec2d{0.0, 0.0, 0.0, 1.5} * mvec2d{-1.0, 1.5, -2.0, -3.0});

        CHECK(mvec2d(pscalar2d(1.5) * mvec2d_e{-1.0, -3.0}) ==
              mvec2d{0.0, 0.0, 0.0, 1.5} * mvec2d{-1.0, 0.0, 0.0, -3.0});

        CHECK(mvec2d(pscalar2d(1.5) * vec2d{-1.0, -3.0}) ==
              mvec2d{0.0, 0.0, 0.0, 1.5} * mvec2d{0.0, -1.0, -3.0, 0.0});

        // multiply from right
        CHECK(mvec2d{-1.0, 1.5, -2.0, -3.0} * pscalar2d(1.5) ==
              mvec2d{-1.0, 1.5, -2.0, -3.0} * mvec2d{0.0, 0.0, 0.0, 1.5});

        CHECK(mvec2d_e{-1.0, -3.0} * mvec2d(pscalar2d(1.5)) ==
              mvec2d{-1.0, 0.0, 0.0, -3.0} * mvec2d{0.0, 0.0, 0.0, 1.5});

        CHECK(mvec2d(vec2d{-1.0, -3.0} * pscalar2d(1.5)) ==
              mvec2d{0.0, -1.0, -3.0, 0.0} * mvec2d{0.0, 0.0, 0.0, 1.5});

        // two bivectors
        CHECK(mvec2d(scalar2d(pscalar2d(1.5) * pscalar2d(3.0))) ==
              mvec2d{0.0, 0.0, 0.0, 1.5} * mvec2d{0.0, 0.0, 0.0, 3.0});

        // mvec2d_e tests multiply from left
        CHECK(mvec2d_e{-1.0, -3.0} * mvec2d(-1.0, 1.5, -2.0, -3.0) ==
              mvec2d{-1.0, 0.0, 0.0, -3.0} * mvec2d{-1.0, 1.5, -2.0, -3.0});

        CHECK(mvec2d(mvec2d_e{-1.0, -3.0} * vec2d(1.5, -2.0)) ==
              mvec2d{-1.0, 0.0, 0.0, -3.0} * mvec2d{0.0, 1.5, -2.0, 0.0});

        // mvec2d_e tests multiply from right
        CHECK(mvec2d(-1.0, 1.5, -2.0, -3.0) * mvec2d_e{-1.0, -3.0} ==
              mvec2d{-1.0, 1.5, -2.0, -3.0} * mvec2d{-1.0, 0.0, 0.0, -3.0});

        CHECK(mvec2d(vec2d(1.5, -2.0) * mvec2d_e{-1.0, -3.0}) ==
              mvec2d{0.0, 1.5, -2.0, 0.0} * mvec2d{-1.0, 0.0, 0.0, -3.0});

        // multiply two mvec2d_e
        CHECK(mvec2d(mvec2d_e(-3.0, 2.0) * mvec2d_e{-1.0, -3.0}) ==
              mvec2d{-3.0, 0.0, 0.0, 2.0} * mvec2d{-1.0, 0.0, 0.0, -3.0});

        auto m = mvec2d_e{13.0, 5.0};
        auto prd = m * inv(m);
        CHECK(abs(value_t(gr0(prd)) - 1.0) < eps);
        CHECK(abs(value_t(gr2(prd)) - 0.0) < eps);
    }


    TEST_CASE("MVec2d: dualization")
    {
        fmt::println("MVec2d: dualization");

        vec2d v{1.0, 2.0};                    // 2d vector
        mvec2d vm{10.0, 1.0, 2.0, 30.0};      // full 2d multivector
        mvec2d vm2{-7.0, 3.0, -42.0, 5.0};    // full 2d multivector
        mvec2d vm_even{10.0, 0.0, 0.0, 30.0}; // full 2d multivector - even content
        mvec2d_e vm_E{10.0, 30.0};            // even-grade 2d multivector

        ////////////////////////////////////////////////////////////////////////////////
        // duality (as defined in Lengyel, "PGA illuminated"):
        ////////////////////////////////////////////////////////////////////////////////
        //
        // dual(A) = cmpl(A) in spaces of odd dimension
        //         = r_cmpl(A) in spaces of even dimension
        //

        auto vm_dual_manual = rev(vm) * I_2d_mv;
        auto vm_dual = r_dual(vm);

        auto vm_dual_even_manual = rev(vm_even) * I_2d_mv;
        auto vm_dual_even = r_dual(vm_even);

        auto vm_dual_manual_E = rev(vm_E) * I_2d_mv_e;
        auto vm_dual_E = r_dual(vm_E);

        auto v_dual_manual = rev(v) * I_2d;
        auto v_dual = r_dual(v);

        // fmt::println("   I_2d               = {}", I_2d);
        // fmt::println("   I_2d_mv              = {}", I_2d_mv);
        // fmt::println("   I_2d_mv_e            = {}", I_2d_mv_e);
        // fmt::println("");
        // fmt::println("   vm                 = {}", vm);
        // fmt::println("   vm*rev(I_2d_mv)      = {}", vm_dual_manual);
        // fmt::println("   dual(vm)           = {}", vm_dual);
        // fmt::println("");
        // fmt::println("   vm_even            = {}", vm_even);
        // fmt::println("   vm_even*rev(I_2d_mv) = {}", vm_dual_even_manual);
        // fmt::println("   dual(vm_even)      = {}", vm_dual_even);
        // fmt::println("");
        // fmt::println("   vm_E               = {}", vm_E);
        // fmt::println("   vm_E*rev(I_2d_mv_e)  = {}", vm_dual_manual_E);
        // fmt::println("   dual(vm_E)         = {}", vm_dual_E);
        // fmt::println("");
        // fmt::println("   v                  = {}", v);
        // fmt::println("   v*rev(I_2d)        = {}", v_dual_manual);
        // fmt::println("   dual(v)            = {}", v_dual);

        CHECK(vm_dual == vm_dual_manual);
        CHECK(vm_dual_even == vm_dual_even_manual);
        CHECK(vm_dual_E == vm_dual_manual_E);
        CHECK(v_dual == v_dual_manual);
        CHECK(r_dual(scalar2d(5)) == pscalar2d(5));
        CHECK(r_dual(pscalar2d(5)) == scalar2d(5));
        CHECK(r_dual(I_2d) == 1);

        // dual properties (A. Macdonald, p. 110):
        //
        // a) dual(aA) = a dual(A)
        // b) dual(A + B) = dual(A) + dual(B)
        // c) dual(dual(A)) = (-1)^(n*(n-1)/2) A   (with n as dimension of the (sub)space)
        // d) |dual(B)| = |B|
        // e) if B is a j-blade then dual(B) is an (n-j)-blade
        // f) if A is a j-vector then dual(A) is an (n-j)-vector
        //    (remember: a j-vector is a sum of j-blades, which are outer products)

        CHECK(r_dual(3.0 * vm) == 3.0 * r_dual(vm));
        CHECK(r_dual(vm + vm2) == r_dual(vm) + r_dual(vm2));
        CHECK(r_dual(I_2d) == 1);
        CHECK(r_dual(v) == (vec2d(-v.y, v.x))); // = r_cmpl(v)

        // inner and outer products are in G^n are dual (A. Macdonald, p. 111):
        //
        // dual(dot(A,B)) = wdg(A,dual(B)), dual(wdg(A,B)) = dot(A,dual(B))

        auto a = vec2d{5.0, 1.0};
        auto b = vec2d{3.0, 3.0};

        // fmt::println("   a                 = {}", a);
        // fmt::println("   b                 = {}", b);
        // fmt::println("   dual(b)           = {}", r_dual(b));
        // fmt::println("   dot(a, b)         = {}", dot(a, b));
        // fmt::println("   wdg(a, b)         = {}", wdg(a, b));
        // fmt::println("");
        // fmt::println("   dual(dot(a, b))   = {}", r_dual(dot(a, b)));
        // fmt::println("   wdg(a, dual(b))   = {}", wdg(a, r_dual(b)));
        // fmt::println("");
        // fmt::println("   dual(wdg(a, b))   = {}", r_dual(wdg(a, b)));
        // fmt::println("   dot(a, dual(b))   = {}", dot(a, r_dual(b)));

        CHECK(r_dual(scalar2d(dot(a, b))) == wdg(a, r_dual(b)));
        CHECK(wdg(a, r_dual(b)) == dot(a, b) * I_2d);
    }

    TEST_CASE("MVec2d: metric / antimetric exomorphisms (G, rG) - comparison table")
    {
        fmt::println(
            "MVec2d: metric / antimetric exomorphisms (G, rG) - comparison table");
        fmt::println("");

        ////////////////////////////////////////////////////////////////////////////////
        // Exomorphism comparison table for ega2d = G(2,0,0), det(metric) = +1.
        //
        // Following Lengyel ("PGA Illuminated"), a metric algebra carries TWO
        // exomorphisms tied to the metric:
        //   - the metric      G : a WEDGE exomorphism
        //         G(wdg(a,b))   == wdg(G(a),G(b))
        //   - the antimetric rG : an ANTIWEDGE exomorphism
        //         rG(rwdg(a,b)) == rwdg(rG(a),rG(b))
        // related by the matrix product  G * rG = det(metric) * I. For ega2d det = +1
        // and the metric is the identity, so rG == G == I here -- the exomorphisms are
        // trivial, but this section is the template the other algebras follow.
        //
        // For each basis blade e_S (product of the vectors in index set S) two scalars:
        //   P(e_S) = prod_{i in S} m_i   (pure product of the vector squares)
        //   Q(e_S) = sigma(k) * P        (the blade square e_S . e_S),
        //            sigma(k) = (-1)^(k(k-1)/2)
        // and the value actually STORED in ega2d_metric (ga_usr_consts.hpp), read here
        // straight from the array's diagonal -- not transcribed.
        //
        // A diagonal metric is a genuine WEDGE exomorphism iff it is multiplicative:
        //   g_{S u T} == g_S * g_T  for disjoint S,T.
        // P is multiplicative by construction, and EGA stores P, so the stored metric
        // IS a wedge exomorphism (verified below). P and Q differ only by the reversion
        // sign sigma(k): here only e12 (k=2) shows P=+1 vs Q=-1, and the stored value
        // follows P, not Q.
        ////////////////////////////////////////////////////////////////////////////////

        // vector signature m_i (e1^2, e2^2) and basis-blade index sets as bitmasks over
        // {e1=bit0, e2=bit1}; for this basis ordering the bitmask equals the array index.
        int const m[2] = {1, 1};
        char const* nm[4] = {"1", "e1", "e2", "e12"};
        int const full = 0b11; // pseudoscalar mask
        auto const grade = [](int mask) {
            int k = 0;
            for (int i = 0; i < 2; ++i)
                k += (mask >> i) & 1;
            return k;
        };
        auto const Pof = [&](int mask) {
            int p = 1;
            for (int i = 0; i < 2; ++i)
                if (mask & (1 << i)) p *= m[i];
            return p;
        };
        auto const sigma = [](int k) { return ((k * (k - 1) / 2) & 1) ? -1 : 1; };
        auto const Gv = ega2d_metric_view();
        auto const stored = [&](int idx) { return Gv[idx, idx]; };

        int const det = Pof(full); // product of all vector squares = det(metric)

        fmt::println("   blade |  k |  P |  Q | g_S | rG_S | g_S*rG_S(=det={:+})", det);
        fmt::println("   ------+----+----+----+-----+------+-------------------");
        for (int mask = 0; mask < 4; ++mask) {
            int const k = grade(mask);
            int const P = Pof(mask);
            int const Q = sigma(k) * P;
            int const g = stored(mask);
            int const rg = stored(mask ^ full); // rG_S = g_{S^c} = prod_{i not in S} m_i
            fmt::println(
                "   {:>5} | {:>2} | {:>+2} | {:>+2} | {:>+3} | {:>+4} | {:>+12}  {}",
                nm[mask], k, P, Q, g, rg, g * rg, (g == P ? "" : "[g_S != P!]"));
        }
        fmt::println("");

        // Two multiplicativity verdicts -- both exomorphism criteria, printed explicitly.
        // WEDGE: stored metric g is a wedge exomorphism iff  g_{S u T} == g_S * g_T  for
        // disjoint S,T (S & T == 0).
        bool wedge_exo = true;
        for (int a2 = 0; a2 < 4; ++a2)
            for (int b2 = 0; b2 < 4; ++b2)
                if ((a2 & b2) == 0 && stored(a2 | b2) != stored(a2) * stored(b2))
                    wedge_exo = false;
        // ANTIWEDGE (regressive wedge): rwdg(e_S,e_T) != 0 iff S u T == full (complements
        // S^c, T^c disjoint), with result blade e_{S n T}. So the antimetric rG_S = g_Sc
        // is an antiwedge exomorphism iff  rG_{S n T} == rG_S * rG_T  on those pairs.
        auto const rGof = [&](int mask) { return stored(mask ^ full); };
        bool antiwedge_exo = true;
        for (int a2 = 0; a2 < 4; ++a2)
            for (int b2 = 0; b2 < 4; ++b2)
                if ((a2 | b2) == full && rGof(a2 & b2) != rGof(a2) * rGof(b2))
                    antiwedge_exo = false;
        fmt::println("   stored metric g    multiplicative (WEDGE     exomorphism): {}",
                     wedge_exo ? "YES" : "NO");
        fmt::println("   antimetric rG=g_Sc multiplicative (ANTIWEDGE exomorphism): {}",
                     antiwedge_exo ? "YES" : "NO");
        fmt::println("");

        CHECK(wedge_exo);     // EGA stores P -> multiplicative -> wedge exomorphism
        CHECK(antiwedge_exo); // and rG = g_Sc multiplicative -> antiwedge exomorphism
        CHECK(det == 1);

        ////////////////////////////////////////////////////////////////////////////////
        // Library handles, identical across all algebras:
        //   Gx  = l_cmpl o r_dual            -- the stored metric (reproduces the array)
        //   rGx = r_cmpl o Gx o l_cmpl       -- the antimetric; on a blade e_S this is
        //                                       g_{S^c} * e_S (stored metric of the
        //                                       complementary blade = complement product)
        ////////////////////////////////////////////////////////////////////////////////
        auto const Gx = [](auto const& X) { return l_cmpl(r_dual(X)); };
        auto const rGx = [&Gx](auto const& X) { return r_cmpl(Gx(l_cmpl(X))); };

        auto const s = scalar2d{2.0};
        auto const v = vec2d{3.0, 5.0};
        auto const ps = pscalar2d{7.0};

        // G * rG = det * I, det = +1  =>  rGx(Gx(X)) == X at every grade
        CHECK(rGx(Gx(s)) == s);
        CHECK(rGx(Gx(v)) == v);
        CHECK(rGx(Gx(ps)) == ps);
        // det = +1 with identity metric => rG == G here
        CHECK(rGx(v) == Gx(v));

        // (a) Gx is a WEDGE exomorphism: Gx(wdg(a,b)) == wdg(Gx(a),Gx(b))
        CHECK(Gx(wdg(e1_2d, e2_2d)) == wdg(Gx(e1_2d), Gx(e2_2d))); // vec ^ vec -> ps
        // (b) rGx is an ANTIWEDGE exomorphism: rGx(rwdg(a,b)) == rwdg(rGx(a),rGx(b))
        CHECK(rGx(rwdg(I_2d, e1_2d)) == rwdg(rGx(I_2d), rGx(e1_2d)));   // ps v vec -> vec
        CHECK(rGx(rwdg(e1_2d, e2_2d)) == rwdg(rGx(e1_2d), rGx(e2_2d))); // vec v vec -> s
    }

    TEST_CASE("MVec2d: product tests")
    {
        fmt::println("MVec2d: product tests");
        // tests based on "The inner products of geometric algebra", Leo Dorst

        auto s1 = scalar2d{2.0};
        auto v1 = vec2d{1.0, -3.0};
        auto ps1 = pscalar2d{-2.0};
        auto mv1 = mvec2d{s1, v1, ps1};

        auto s2 = scalar2d{-1.0};
        auto v2 = vec2d{2.0, 1.5};
        auto ps2 = pscalar2d{3.0};
        auto mv2 = mvec2d{s2, v2, ps2};

        auto s3 = scalar2d{-10.0};
        auto v3 = vec2d{-2.0, 4.0};
        auto ps3 = pscalar2d{-12.0};
        auto mv3 = mvec2d{s3, v3, ps3};

        auto V1 = mvec2d{v1};
        auto V2 = mvec2d{v2};
        auto V3 = mvec2d{v3};
        auto B = mvec2d{wdg(v1, v2)};

        CHECK(gr1(V1) == v1);
        CHECK(gr1(V2) == v2);
        CHECK(gr1(V3) == v3);
        CHECK(gr2(B) == wdg(v1, v2));

        // show values
        // fmt::println("\n   mv1      = {}, nrm_sq = {}, nrm = {}", mv1, nrm_sq(mv1),
        //              nrm(mv1));
        // fmt::println("   gr0(mv1) = {}, nrm_sq = {}, nrm = {}", gr0(mv1), nrm_sq(s1),
        //              nrm(s1));
        // fmt::println("   gr1(mv1) = {}, nrm_sq = {}, nrm = {}", gr1(mv1), nrm_sq(v1),
        //              nrm(v1));
        // fmt::println("   gr2(mv1) = {}, nrm_sq = {}, nrm = {}", gr2(mv1), nrm_sq(ps1),
        //              nrm(ps1));
        // fmt::println("");
        // fmt::println("   mv2      = {}, nrm_sq = {}, nrm = {}", mv2, nrm_sq(mv2),
        //              nrm(mv2));
        // fmt::println("   gr0(mv2) = {}, nrm_sq = {}, nrm = {}", gr0(mv2), nrm_sq(s2),
        //              nrm(s2));
        // fmt::println("   gr1(mv2) = {}, nrm_sq = {}, nrm = {}", gr1(mv2), nrm_sq(v2),
        //              nrm(v2));
        // fmt::println("   gr2(mv2) = {}, nrm_sq = {}, nrm = {}", gr2(mv2), nrm_sq(ps2),
        //              nrm(ps2));
        // fmt::println("");

        // scalar product
        // fmt::println("   gr0(gr0(mv1)*gr0(mv2))={}, gr0(gr0(mv1)*gr1(mv2))={}, "
        //              "gr0(gr0(mv1)*gr2(mv2))={}",
        //              gr0(mvec2d{gr0(mv1) * gr0(mv2)}), gr0(mvec2d{gr0(mv1) *
        //              gr1(mv2)}), gr0(mvec2d{gr0(mv1) * gr2(mv2)}));
        // fmt::println("   gr0(gr1(mv1)*gr0(mv2))={}, gr0(gr1(mv1)*gr1(mv2))={}, "
        //              "gr0(gr1(mv1)*gr2(mv2))={}",
        //              gr0(mvec2d{gr1(mv1) * gr0(mv2)}), gr0(mvec2d{gr1(mv1) *
        //              gr1(mv2)}), gr0(mvec2d{gr1(mv1) * gr2(mv2)}));
        // fmt::println("   gr0(gr2(mv1)*gr0(mv2))={}, gr0(gr2(mv1)*gr1(mv2))={}, "
        //              "gr0(gr2(mv1)*gr2(mv2))={}",
        //              gr0(mvec2d{gr2(mv1) * gr0(mv2)}), gr0(mvec2d{gr2(mv1) *
        //              gr1(mv2)}), gr0(mvec2d{gr2(mv1) * gr2(mv2)}));
        // fmt::println("");
        CHECK(nrm_sq(mv1) == nrm_sq(s1) + nrm_sq(v1) + nrm_sq(ps1));
        CHECK(nrm_sq(mv2) == nrm_sq(s2) + nrm_sq(v2) + nrm_sq(ps2));

        CHECK(dot(mv1, mv2) == dot(s1, s2) + dot(v1, v2) + dot(ps1, ps2));
        CHECK(dot(mv1, mv1) == nrm_sq(mv1));
        CHECK(dot(mv2, mv2) == nrm_sq(mv2));

        // wedge product
        CHECK(wdg(v1, v2) == gr2(wdg(mvec2d(v1), mvec2d(v2))));
        // check full permissible range of arguments, even the ones delivering 0)
        CHECK(wdg(v1, ps1) == scalar2d(0.0));
        CHECK(wdg(ps1, v1) == scalar2d(0.0));
        CHECK(wdg(ps1, ps1) == scalar2d(0.0));

        // contractions and comparison with other products
        // fmt::println("   V1      = {}", V1);
        // fmt::println("   V2      = {}", V2);
        // fmt::println("   B       = {}", B);
        // fmt::println("");
        // fmt::println("   V1 << B = {}", V1 << B);
        // fmt::println("   V2 << B = {}", V2 << B);
        // fmt::println("   B << V1 = {}", B << V1);
        // fmt::println("   B << V2 = {}", B << V2);
        // fmt::println("");
        // fmt::println("   B >> V1 = {}", B >> V1);
        // fmt::println("   B >> V2 = {}", B >> V2);
        // fmt::println("   V1 >> B = {}", V1 >> B);
        // fmt::println("   V2 >> B = {}", V2 >> B);
        // fmt::println("");
        // fmt::println("   V1 << V1      = {}", V1 << V1);
        // fmt::println("   V1 >> V1      = {}", V1 >> V1);
        // fmt::println("   V1 >> rev(V1) = {}", V1 >> rev(V1));
        // fmt::println("");
        // fmt::println("   B << B        = {}", B << B);
        // fmt::println("   B >> B        = {}", B >> B);
        // fmt::println("   B >> rev(B)   = {}", B >> rev(B));
        // fmt::println("");
        // fmt::println("   dot(V1,V2)    = {}", dot(V1, V2));
        // fmt::println("   dot(V2,V1)    = {}", dot(V2, V1));
        // fmt::println("   V1 << V2      = {}", V1 << V2);
        // fmt::println("   V2 << V1      = {}", V2 << V1);
        // fmt::println("   V1 >> V2      = {}", V1 >> V2);
        // fmt::println("   V2 >> V2      = {}", V2 >> V1);
        // fmt::println("");
        // fmt::println("   V1 << I_2d_mv   = {}", V1 << I_2d_mv);
        // fmt::println("   I_2d_mv >> V1   = {}", I_2d_mv >> V2);
        // fmt::println("   B << Im2d     = {}", B << I_2d_mv);
        // fmt::println("   Im2d >> B     = {}", I_2d_mv >> B);
        // fmt::println("");

        // connection between products (2.2.5)
        CHECK(dot(wdg(mv1, mv2), mv3) == dot(mv1, mv2 << mv3));
        CHECK(dot(mv3, wdg(mv2, mv1)) == dot(mv3 >> mv2, mv1));
        CHECK(rev(mv1 >> mv2) == rev(mv2) << rev(mv1));
        CHECK((V1 >> B) == mvec2d{});
        CHECK(dot(V1, B) == 0);

        // understanding the contraction (2.3.1)
        // fmt::println("   s1                = {}", s1);
        // fmt::println("   mv2               = {}", mv2);
        // fmt::println("   mvec2d(s1) << mv2 = {}", mvec2d{s1} << mv2);
        // fmt::println("   value_t(s1) * mv2 = {}", value_t(s1) * mv2);
        // fmt::println("");
        CHECK((mvec2d{s1} << mv2) == value_t(s1) * mv2);

        CHECK((mvec2d{s2, v2, pscalar2d{0.0}} << mvec2d{s1}) ==
              mvec2d{value_t(s1 * s2), 0.0, 0.0, 0.0});
        CHECK((mvec2d{v2} << mvec2d{s1}) == mvec2d{});

        CHECK((wdg(v2, v3) >> v1) == wdg(v1 << v2, v3) + wdg(gr_inv(v2), v1 << v3));
        // CHECK((wdg(v1, v2) << v3) == (v1 << scalar2d(v2 << v3)));

        // contractions - check full permissible range of arguments, even the ones
        // delivering 0 as a result
        CHECK((ps1 << s1) == 0.0);
        CHECK((ps1 << v1) == 0.0);
        CHECK((v1 << s1) == 0.0);
        //
        CHECK((s1 >> ps1) == 0.0);
        CHECK((v1 >> ps1) == 0.0);
        CHECK((s1 >> v1) == 0.0);

        // 2.3.2
        CHECK(V1 * mv2 == (mv2 >> V1) + wdg(V1, mv2));
        CHECK(mv2 * V1 == (V1 << mv2) + wdg(mv2, V1));
        CHECK((mv2 >> V1) == -(V1 << gr_inv(mv2))); // replacing the right contraction
        CHECK(V1 * mv2 == -(V1 << gr_inv(mv2)) + wdg(V1, mv2)); // yep, replacing works

        // express contraction and wedge product through the geometric product
        CHECK((mv2 >> V1) == 0.5 * (V1 * mv2 - gr_inv(mv2) * V1));
        CHECK(wdg(V1, mv2) == 0.5 * (V1 * mv2 + gr_inv(mv2) * V1));
        CHECK(wdg(mv2, V1) == 0.5 * (mv2 * V1 + V1 * gr_inv(mv2)));

        // cross-check direct implementation of rwdg by comparing with wdg
        CHECK(rwdg(mv1, mv2) == l_cmpl(wdg(r_cmpl(mv1), r_cmpl(mv2))));

        // commutator and contraction are equal for a specific case with bivectors
        CHECK(cmt(v1, ps1) == (ps1 >> v1));
        CHECK(cmt(ps1, v1) == (v1 << ps1));
        CHECK(cmt(v1, ps1) == -cmt(ps1, v1));
    }

    TEST_CASE("MVec2d: simple applications & complements")
    {
        fmt::println("MVec2d: simple applications & complements");

        auto s1 = scalar2d{2.0};
        auto v1 = vec2d{1.0, -3.0};
        auto ps1 = pscalar2d{-2.0};
        auto mv1 = mvec2d{s1, v1, ps1};

        // simple projections
        auto v = vec2d{4.0, 3.5};
        auto u = vec2d{-1.0, 2.3};

        auto v_in_u = project_onto(v, u);
        auto v_perp_u = reject_from(v, u);

        // fmt::println("   v         = {:.3f}", v);
        // fmt::println("   u         = {:.3f}", u);
        // fmt::println("");
        // fmt::println("   v_in_u    = {:.3f}", v_in_u);
        // fmt::println("   v_perp_u  = {:.3f}", v_perp_u);
        // fmt::println("");

        // x^B = 0 for every point x in B
        CHECK(nrm_sq(wdg(v_in_u, u)) < eps);

        // v_perp_u should be proportional to the normal vector n of u
        // n = r_dual(u) or n = cmpl(u)
        // thus, wdg(v_perp_B, n) == 0 is required
        CHECK(nrm_sq(wdg(v_perp_u, r_dual(u))) < eps);
        CHECK(nrm_sq(wdg(v_perp_u, r_cmpl(u))) < eps);
        CHECK(nrm_sq(wdg(l_cmpl(u), v_perp_u)) < eps);

        // v_in_B and v_perp_B should be perpendicular to each other
        CHECK(nrm_sq(dot(v_in_u, v_perp_u)) < eps);

        // v should be the sum of v_in_B and v_perp_B
        CHECK(v == v_in_u + v_perp_u);

        // check complements
        // fmt::println("");
        // auto s = scalar2d(1);
        // auto e1 = e1_2d;
        // auto e2 = e2_2d;
        // auto ps = I_2d;
        // fmt::println("   u:  s, e1, e2, ps \n"
        //              "   = {:.3f}: {:.3f}, {:.3f}, {:.3f}",
        //              s, e1, e2, ps);
        // fmt::println("");
        // fmt::println("   r_cmpl(u):  r_cmpl(s), r_cmpl(e1), r_cmpl(e2), r_cmpl(ps) \n"
        //              "   = {:.3f}: {:.3f}, {:.3f}, {:.3f}",
        //              r_cmpl(s), r_cmpl(e1), r_cmpl(e2), r_cmpl(ps));
        // fmt::println("");
        // fmt::println(
        //     "   rev(u)*I_2d:  rev(s)*I_2d, rev(e1)*I_2d, rev(e2)*I_2d, rev(ps)*I_2d \n"
        //     "   = {:.3f}: {:.3f}, {:.3f}, {:.3f}",
        //     rev(s) * I_2d, rev(e1) * I_2d, rev(e2) * I_2d, rev(ps) * I_2d);
        // fmt::println("");
        // fmt::println("   l_cmpl(u):  l_cmpl(s), l_cmpl(e1), l_cmpl(e2), l_cmpl(ps) \n"
        //              "   = {:.3f}: {:.3f}, {:.3f}, {:.3f}",
        //              l_cmpl(s), l_cmpl(e1), l_cmpl(e2), l_cmpl(ps));
        // fmt::println("");
        // fmt::println(
        //     "   I_2d*rev(u):  I_2d*rev(s), I_2d*rev(e1), I_2d*rev(e2), I_2d*rev(ps) \n"
        //     "   = {:.3f}: {:.3f}, {:.3f}, {:.3f}",
        //     I_2d * rev(s), I_2d * rev(e1), I_2d * rev(e2), I_2d * rev(ps));
        // fmt::println("");

        CHECK(r_cmpl(scalar2d(1.0)) == I_2d);
        CHECK(r_cmpl(scalar2d(1.0)) == rev(scalar2d(1.0)) * I_2d);
        CHECK(l_cmpl(scalar2d(1.0)) == I_2d);
        CHECK(l_cmpl(scalar2d(1.0)) == I_2d * rev(scalar2d(1.0)));
        CHECK(r_cmpl(e1_2d) == e2_2d);
        CHECK(r_cmpl(e1_2d) == rev(e1_2d) * I_2d);
        CHECK(l_cmpl(e1_2d) == -e2_2d);
        CHECK(l_cmpl(e1_2d) == I_2d * rev(e1_2d));
        CHECK(r_cmpl(e2_2d) == -e1_2d);
        CHECK(r_cmpl(e2_2d) == rev(e2_2d) * I_2d);
        CHECK(l_cmpl(e2_2d) == e1_2d);
        CHECK(l_cmpl(e2_2d) == I_2d * rev(e2_2d));
        CHECK(r_cmpl(I_2d) == scalar2d(1.0));
        CHECK(r_cmpl(I_2d) == rev(I_2d) * I_2d);
        CHECK(l_cmpl(I_2d) == scalar2d(1.0));
        CHECK(l_cmpl(I_2d) == I_2d * rev(I_2d));
        //
        CHECK(l_cmpl(r_cmpl(mv1)) == mv1);
        CHECK(l_cmpl(r_cmpl(mvec2d_e(s1, ps1))) == mvec2d_e(s1, ps1));

        // complements are defined for basis elements only
        // => magnitude has to be covered separately for non-normalized elements

        // left complements
        CHECK(wdg(l_cmpl(s1), s1) / nrm_sq(s1) == I_2d);
        CHECK(wdg(l_cmpl(v1), v1) / nrm_sq(v1) == I_2d);
        CHECK(wdg(l_cmpl(ps1), ps1) / nrm_sq(ps1) == I_2d);

        // right complements
        CHECK(wdg(s1, r_cmpl(s1)) / nrm_sq(s1) == I_2d);
        CHECK(wdg(v1, r_cmpl(v1)) / nrm_sq(v1) == I_2d);
        CHECK(wdg(ps1, r_cmpl(ps1)) / nrm_sq(ps1) == I_2d);

        // correspondence of complements with geometric products:
        // left and right duals correspond to left and right complements in ega2d
        // (non-degenerate metric = identity in ega2d)
        CHECK((I_2d * rev(s1)) == l_dual(s1));
        CHECK((I_2d * rev(v1)) == l_dual(v1));
        CHECK((I_2d * rev(ps1)) == l_dual(ps1));

        CHECK((rev(s1) * I_2d) == r_dual(s1));
        CHECK((rev(v1) * I_2d) == r_dual(v1));
        CHECK((rev(ps1) * I_2d) == r_dual(ps1));
    }

    TEST_CASE("EGA2D: congruence tests")
    {
        fmt::println("EGA2D: congruence tests");

        // Test scalars
        scalar2d s1{5.0};
        scalar2d s2{-3.0}; // different sign
        scalar2d s3{2.5};  // same sign as s1
        scalar2d s_zero{0.0};

        CHECK(is_congruent(s1, s2) == true);         // different signs are congruent
        CHECK(is_congruent(s1, s3) == true);         // same signs are congruent
        CHECK(is_congruent(s1, s_zero) == false);    // zero vs non-zero
        CHECK(is_congruent(s_zero, s_zero) == true); // zero vs zero

        // Test vectors
        vec2d v1{1.0, 0.0};  // x-axis
        vec2d v2{0.0, 1.0};  // y-axis (perpendicular)
        vec2d v3{2.0, 0.0};  // parallel to v1
        vec2d v4{-1.5, 0.0}; // antiparallel to v1
        vec2d v_zero{};

        CHECK(is_congruent(v1, v2) == false);        // perpendicular vectors
        CHECK(is_congruent(v1, v3) == true);         // parallel vectors
        CHECK(is_congruent(v1, v4) == true);         // antiparallel vectors
        CHECK(is_congruent(v1, v_zero) == false);    // zero vs non-zero
        CHECK(is_congruent(v_zero, v_zero) == true); // zero vs zero

        // Test pseudoscalars (max grade in EGA2D)
        pscalar2d p1{1.0};
        pscalar2d p2{2.0};  // different magnitude
        pscalar2d p3{-1.0}; // opposite sign
        pscalar2d p_zero{0.0};

        CHECK(is_congruent(p1, p2) == true);      // all non-zero pseudoscalars congruent
        CHECK(is_congruent(p1, p3) == true);      // different signs still congruent
        CHECK(is_congruent(p1, p_zero) == false); // zero vs non-zero
        CHECK(is_congruent(p_zero, p_zero) == true); // zero vs zero

        // fmt::println("   All EGA2D congruence tests passed");
    }


    TEST_CASE("G<2,0,0>: ega2d - trial transwedge product")
    {
        fmt::println("G<2,0,0>: ega2d - trial transwedge product");
        // fmt::println("");

        scalar2d s{3.0};
        vec2d v{1.0, 2.0};
        pscalar2d ps{4.0};

        // template:
        // tr_wdg(k,a,b) = wdg(rwdg(l_cmpl(c),a),rwdg(b,r_dual(c)))
        // with c from B_k = {{1},{e1,e2},{e12}} for ega2d

        // c = e12, a = e12
        {
            auto a = e12_2d;
            auto b = s;
            auto c = e12_2d;

            CHECK(wdg(rwdg(l_cmpl(c), a), rwdg(b, r_dual(c))) == 0.0);
        }
        {
            auto a = e12_2d;
            auto b = v;
            auto c = e12_2d;

            CHECK(wdg(rwdg(l_cmpl(c), a), rwdg(b, r_dual(c))) == 0.0);
        }
        {
            auto a = e12_2d;
            auto b = ps;
            auto c = e12_2d;

            CHECK(value_t(wdg(rwdg(l_cmpl(c), a), rwdg(b, r_dual(c)))) == value_t(b));
        }

        // component extraction by using the left complement (e.g. for twdg)

        // transwedge for k = 0: wdg( rwdg(l_cmpl(c),a), rwdg(b,r_dual(c)) )
        // scalar c = s
        CHECK(rwdg(l_cmpl(e1_2d), s) == 0.0); // zero (left contraction)
        CHECK(rwdg(l_cmpl(e2_2d), s) == 0.0); // zero (left contraction)

        CHECK(rwdg(s, r_cmpl(e1_2d)) == 0.0); // zero (right contraction)
        CHECK(rwdg(s, r_cmpl(e2_2d)) == 0.0); // zero (right contraction)

        CHECK(rwdg(l_cmpl(e1_2d), v) == 1.0); // extract v.x - remove e1 (left contr.)
        CHECK(rwdg(l_cmpl(e2_2d), v) == 2.0); // extract v.y - remove e2 (left contr.)

        CHECK(rwdg(v, r_cmpl(e1_2d)) == 1.0); // extract v.x - remove e1 (right contr.)
        CHECK(rwdg(v, r_cmpl(e2_2d)) == 2.0); // extract v.y - remove e2 (right contr.)

        CHECK(rwdg(l_cmpl(e1_2d), ps) == -4.0 * e2_2d); // remove e1 (left contr.)
        CHECK(rwdg(l_cmpl(e2_2d), ps) == 4.0 * e1_2d);  // remove e2 (left contr.)

        CHECK(rwdg(ps, r_cmpl(e1_2d)) == 4.0 * e2_2d);  // remove e1 (right contr.)
        CHECK(rwdg(ps, r_cmpl(e2_2d)) == -4.0 * e1_2d); // remove e2 (right contr.)


        CHECK(rwdg(scalar2d(1), I_2d) == 1); // identity for pseudoscalar
        CHECK(rwdg(I_2d, scalar2d(1)) == 1); // identity for pseudoscalar

        CHECK(rwdg(scalar2d(1), 3.0 * I_2d) == 3.0); // scalar factored out
        CHECK(rwdg(3.0 * I_2d, scalar2d(1)) == 3.0); // scalar factored out

        CHECK(wdg(rwdg(scalar2d(1), 2.0 * I_2d), rwdg(3.0 * I_2d, scalar2d(1))) == 6.0);

        // fmt::println("");
    }

    TEST_CASE("G<2,0,0>: ega2d - multivector basis trial")
    {

        fmt::println("G<2,0,0>: ega2d - multivector basis trial");

        // multivector basis components
        const std::vector<std::string> mv2d_basis_str = {"1", "e1", "e2", "e12"};

        // multivector k_basis components
        // => strings representing scalar2d, vec2d, and pscalar2d
        const std::vector<std::vector<std::string>> k_basis_str = {
            {"1"}, {"e1", "e2"}, {"e12"}};


        fmt::println("mvec_coeff = {}", mv2d_basis_str);
        fmt::println("");

        fmt::println("k_basis_str = {}", k_basis_str);
        fmt::println("");
        for (size_t k = 0; k < k_basis_str.size(); ++k) {
            fmt::println("k_basis_str[{}] = {}", k, k_basis_str.at(k));
        }

        // the library's multivector has its coefficients in this order: the i-th one
        // alone is the element named i-th, and of the grade whose list holds that name
        std::vector<mvec2d> const element{mvec2d(scalar2d(1.0)), mvec2d(e1_2d),
                                          mvec2d(e2_2d), mvec2d(e12_2d)};
        REQUIRE(mv2d_basis_str.size() == element.size());
        for (size_t i = 0; i < element.size(); ++i) {
            CAPTURE(mv2d_basis_str[i]);
            auto const c = [i](size_t n) { return value_t(n == i ? 1.0 : 0.0); };
            mvec2d const M(c(0), c(1), c(2), c(3));
            CHECK(M == element[i]);
            std::vector<value_t> const of_grade{value_t(nrm_sq(gr0(M))),
                                                value_t(nrm_sq(gr1(M))),
                                                value_t(nrm_sq(gr2(M)))};
            REQUIRE(k_basis_str.size() == of_grade.size());
            for (size_t k = 0; k < of_grade.size(); ++k) {
                bool const named = std::find(k_basis_str[k].begin(), k_basis_str[k].end(),
                                             mv2d_basis_str[i]) != k_basis_str[k].end();
                CHECK(of_grade[k] == (named ? 1.0 : 0.0));
            }
        }
        // fmt::println("");
    }

    TEST_CASE("G<2,0,0>: ega2d - multivector variant trial")
    {

        fmt::println("G<2,0,0>: ega2d - multivector variant trial");
        fmt::println("");

        // Experimental multivector2d variant type (mv2d)
        using mv2d = std::variant<scalar2d, vec2d, pscalar2d, mvec2d_e, mvec2d>;

        // Helper function to get type name for variant
        auto get_type_name = [](const mv2d& v) -> std::string {
            return std::visit(
                [](const auto& arg) -> std::string {
                    using T = std::decay_t<decltype(arg)>;
                    if constexpr (std::is_same_v<T, scalar2d>) return "scalar2d";
                    else if constexpr (std::is_same_v<T, vec2d>) return "vec2d";
                    else if constexpr (std::is_same_v<T, pscalar2d>) return "pscalar2d";
                    else if constexpr (std::is_same_v<T, mvec2d_e>) return "mvec2d_e";
                    else if constexpr (std::is_same_v<T, mvec2d>) return "mvec2d";
                    else return "unknown";
                },
                v);
        };

        // Test creation of different types
        mv2d mv_scalar = scalar2d{2.5};
        mv2d mv_vector = vec2d{1.0, 2.0};
        mv2d mv_pscalar = pscalar2d{3.14};
        mv2d mv_even = mvec2d_e{1.0, 2.0};         // scalar + bivector
        mv2d mv_full = mvec2d{1.0, 2.0, 3.0, 4.0}; // scalar + vector + bivector

        mv2d mv_even2 = scalar2d{7.0} + pscalar2d{12.0};

        fmt::println("mv2d variant type tests:");
        fmt::println("mv_scalar: {} (type: {})", mv_scalar.index(),
                     get_type_name(mv_scalar));
        fmt::println("mv_vector: {} (type: {})", mv_vector.index(),
                     get_type_name(mv_vector));
        fmt::println("mv_pscalar: {} (type: {})", mv_pscalar.index(),
                     get_type_name(mv_pscalar));
        fmt::println("mv_even: {} (type: {})", mv_even.index(), get_type_name(mv_even));
        fmt::println("mv_full: {} (type: {})", mv_full.index(), get_type_name(mv_full));
        fmt::println("");

        // Test visitor pattern for operations
        auto print_value = [](const mv2d& v) {
            std::visit([](const auto& arg) { fmt::println("Value: {}", arg); }, v);
        };

        fmt::println("Values:");
        print_value(mv_scalar);
        print_value(mv_vector);
        print_value(mv_pscalar);
        print_value(mv_even);
        print_value(mv_full);
        fmt::println("");

        print_value(mv_even2);
        // fmt::println("");

        // Test type checking with std::holds_alternative
        CHECK(std::holds_alternative<scalar2d>(mv_scalar));
        CHECK(std::holds_alternative<vec2d>(mv_vector));
        CHECK(std::holds_alternative<pscalar2d>(mv_pscalar));
        CHECK(std::holds_alternative<mvec2d_e>(mv_even));
        CHECK(std::holds_alternative<mvec2d>(mv_full));

        // Test std::get access
        CHECK(to_val(std::get<scalar2d>(mv_scalar)) == doctest::Approx(2.5).epsilon(eps));
        CHECK(std::get<vec2d>(mv_vector).x == doctest::Approx(1.0).epsilon(eps));
        CHECK(std::get<vec2d>(mv_vector).y == doctest::Approx(2.0).epsilon(eps));
        CHECK(to_val(std::get<pscalar2d>(mv_pscalar)) ==
              doctest::Approx(3.14).epsilon(eps));

        // Test mvec2d_e and mvec2d component access
        CHECK(std::get<mvec2d_e>(mv_even).c0 ==
              doctest::Approx(1.0).epsilon(eps)); // scalar part
        CHECK(std::get<mvec2d_e>(mv_even).c1 ==
              doctest::Approx(2.0).epsilon(eps)); // bivector part
        CHECK(std::get<mvec2d>(mv_full).c0 ==
              doctest::Approx(1.0).epsilon(eps)); // scalar
        CHECK(std::get<mvec2d>(mv_full).c1 == doctest::Approx(2.0).epsilon(eps)); // e1
        CHECK(std::get<mvec2d>(mv_full).c2 == doctest::Approx(3.0).epsilon(eps)); // e2
        CHECK(std::get<mvec2d>(mv_full).c3 == doctest::Approx(4.0).epsilon(eps)); // e12

        fmt::println("mv2d variant type trial implementation complete");
        fmt::println("");
    }

    TEST_CASE("G<2,0,0>: MVec2d_E and MVec2d formatting tests")
    {
        fmt::println("G<2,0,0>: MVec2d_E and MVec2d formatting tests");

        // Test MVec2d_E formatting (MVec2_t with 2 components: c0, c1)
        MVec2d_E<double> mvec2d_e_val{3.14159, 2.71828};

        // Basic output
        std::string mvec2d_e_basic = fmt::format("{}", mvec2d_e_val);
        CHECK(mvec2d_e_basic == "MVec2d_E(3.14159,2.71828)");

        // Two decimal places
        std::string mvec2d_e_two_decimals = fmt::format("{:.2f}", mvec2d_e_val);
        CHECK(mvec2d_e_two_decimals == "MVec2d_E(3.14,2.72)");

        // Scientific notation
        std::string mvec2d_e_scientific = fmt::format("{:.2e}", mvec2d_e_val);
        CHECK(mvec2d_e_scientific == "MVec2d_E(3.14e+00,2.72e+00)");

        // Contextual usage
        std::string mvec2d_e_contextual = fmt::format("Even MV: {:.2f}", mvec2d_e_val);
        CHECK(mvec2d_e_contextual == "Even MV: MVec2d_E(3.14,2.72)");

        // Test MVec2d formatting (MVec4_t with 4 components: c0,c1,c2,c3)
        MVec2d<double> mvec2d_val{1.0, 2.0, 3.0, 4.0};

        // Basic output
        std::string mvec2d_basic = fmt::format("{}", mvec2d_val);
        CHECK(mvec2d_basic == "MVec2d(1,2,3,4)");

        // Two decimal places
        std::string mvec2d_two_decimals = fmt::format("{:.2f}", mvec2d_val);
        CHECK(mvec2d_two_decimals == "MVec2d(1.00,2.00,3.00,4.00)");

        // Scientific notation
        std::string mvec2d_scientific = fmt::format("{:.2e}", mvec2d_val);
        CHECK(mvec2d_scientific == "MVec2d(1.00e+00,2.00e+00,3.00e+00,4.00e+00)");

        // Contextual usage
        std::string mvec2d_contextual = fmt::format("Full MV: {:.1f}", mvec2d_val);
        CHECK(mvec2d_contextual == "Full MV: MVec2d(1.0,2.0,3.0,4.0)");

        fmt::println("   MVec2d_E basic: {}", mvec2d_e_basic);
        fmt::println("   MVec2d_E 2-decimal: {}", mvec2d_e_two_decimals);
        fmt::println("   MVec2d_E scientific: {}", mvec2d_e_scientific);
        fmt::println("   MVec2d_E contextual: {}", mvec2d_e_contextual);

        fmt::println("   MVec2d basic: {}", mvec2d_basic);
        fmt::println("   MVec2d 2-decimal: {}", mvec2d_two_decimals);
        fmt::println("   MVec2d scientific: {}", mvec2d_scientific);
        fmt::println("   MVec2d contextual: {}", mvec2d_contextual);
    }

    TEST_CASE("G<2,0,0>: transwedge and regressive transwedge products")
    {
        fmt::println("G<2,0,0>: transwedge and regressive transwedge products");

        auto s = scalar2d{4.0};
        auto v = vec2d{1.0, 2.0};
        auto v2 = vec2d{-1.0, 3.0};
        auto ps = pscalar2d{-3.0};

        // check identities of transwedge product
        CHECK(twdg1(ps, v) == ps * v);
        CHECK(twdg1(ps, v) == (v << ps));
        CHECK(twdg1(ps, v) == -(ps >> v));
        CHECK(twdg1(ps, v) ==
              -rwdg(ps, r_dual(v))); // contraction expressed as rwdg prod.

        CHECK(twdg1(ps, v) == -twdg1(v, ps));

        CHECK(twdg1(v, ps) == v * ps);
        CHECK(twdg1(v, ps) == (ps >> v));
        CHECK(twdg1(v, ps) == -(v << ps));
        CHECK(twdg1(v, ps) ==
              -rwdg(l_dual(v), ps)); // contraction expressed as rwdg prod.

        CHECK(twdg1(v, v2) == dot(v, v2));
        CHECK(twdg1(v, v2) == dot(v2, v));

        // check identities of regressive transwedge product
        CHECK(rtwdg1(v, v2) == pscalar2d(value_t(dot(v, v2))));
        CHECK(rtwdg1(v, v2) == pscalar2d(value_t(dot(v2, v))));

        CHECK(rtwdg1(v, s) == wdg(s, r_dual(v))); // expansion expressed as wdg prod.
        CHECK(rtwdg1(s, v) == -rtwdg1(v, s));     // vector and scalar anticommute!
        CHECK(rtwdg1(s, v) == wdg(l_dual(v), s)); // expansion expressed as wdg prod.
    }

    TEST_CASE("G<2,0,0>: wegde and gpr inverse combined")
    {
        fmt::println("G<2,0,0>: wegde and gpr inverse combined");

        auto u = vec2d{3, 1};
        auto v = vec2d{2, 5};
        auto uv = wdg(u, v);

        fmt::println("u   = {}, nrm(u)  = {}", u, nrm(u));
        fmt::println("v   = {}, nrm(v)  = {}", v, nrm(v));
        fmt::println("u^v = {}, nrm(uv) = {}", uv, nrm(uv));
        fmt::println("");
        fmt::println("d = (u^v) * inv(v) = {}, nrm((u^v) * inv(v)) = {}", uv * inv(v),
                     nrm(uv * inv(v)));
        fmt::println("h = inv(u) * (u^v) = {}, nrm(inv(u) * (u^v)) = {}", inv(u) * uv,
                     nrm(inv(u) * uv));
        fmt::println("");

        // d is the part of u perpendicular to v, h the part of v perpendicular to u: the
        // heights of the parallelogram, its area (here 13) over the base
        auto const d = uv * inv(v), h = inv(u) * uv;
        CHECK(is_close(d, u - value_t(11.0 / 29.0) * v)); // u . v = 11, |v|^2 = 29
        CHECK(is_close(h, v - value_t(11.0 / 10.0) * u)); // |u|^2 = 10
        CHECK(is_close(d, reject_from(u, v)));
        CHECK(is_close(h, reject_from(v, u)));
        CHECK(to_val(uv) == doctest::Approx(13.0));
        CHECK(nrm(d) == doctest::Approx(13.0 / std::sqrt(29.0)));
        CHECK(nrm(h) == doctest::Approx(13.0 / std::sqrt(10.0)));
    }

    TEST_CASE("utilities: test user utilities test")
    {
        fmt::println("utilities: test user utilities test");

        CHECK(sign(3.0) == 1.0);
        CHECK(sign(-3.0) == -1.0);
        CHECK(sign(0.0) == 1.0);

        // signum() is the classical three-valued one and differs from sign()
        // exactly at zero
        CHECK(signum(3.0) == 1.0);
        CHECK(signum(-3.0) == -1.0);
        CHECK(signum(0.0) == 0.0);
        CHECK(signum(-0.0) == 0.0);
        CHECK(signum(scalar2d(2.5)) == 1.0);
        CHECK(signum(scalar2d(-2.5)) == -1.0);
        CHECK(signum(scalar2d(0.0)) == 0.0);

        CHECK(is_even(2));
        CHECK(is_odd(3));

        CosSin val{pi / 12.};

        CHECK(val.c() == std::cos(pi / 12.));
        CHECK(val.s() == std::sin(pi / 12.));
    }

    ////////////////////////////////////////////////////////////////////////////////
    // Dual Mathematical Properties Tests
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("G<2,0,0>: dual composition properties")
    {
        fmt::println("G<2,0,0>: dual composition properties");

        // For even-dimensional algebras: l_dual(r_dual(u)) =
        // r_dual(l_dual(u)) = u This follows from
        // l_cmpl(r_cmpl(u)) = u

        scalar2d s{3.0};
        vec2d v{2.0, 5.0};
        pscalar2d ps{7.0};
        mvec2d_e M_e{scalar2d{1.0}, pscalar2d{2.0}};
        mvec2d M{scalar2d{1.0}, vec2d{2.0, 3.0}, pscalar2d{4.0}};

        // l_dual(r_dual(u)) = u
        CHECK(l_dual(r_dual(s)) == s);
        CHECK(l_dual(r_dual(v)) == v);
        CHECK(l_dual(r_dual(ps)) == ps);
        CHECK(l_dual(r_dual(M_e)) == M_e);
        CHECK(l_dual(r_dual(M)) == M);

        // r_dual(l_dual(u)) = u
        CHECK(r_dual(l_dual(s)) == s);
        CHECK(r_dual(l_dual(v)) == v);
        CHECK(r_dual(l_dual(ps)) == ps);
        CHECK(r_dual(l_dual(M_e)) == M_e);
        CHECK(r_dual(l_dual(M)) == M);

        fmt::println("l_dual(r_dual(u)) = r_dual(l_dual(u)) = u");
    }

    TEST_CASE("G<2,0,0>: complement-dual relationship")
    {
        fmt::println("G<2,0,0>: complement-dual relationship");

        // For EGA2D with identity metric: dual = complement
        scalar2d s{3.0};
        vec2d v{2.0, 5.0};
        pscalar2d ps{7.0};
        mvec2d_e M_e{scalar2d{1.0}, pscalar2d{2.0}};
        mvec2d M{scalar2d{1.0}, vec2d{2.0, 3.0}, pscalar2d{4.0}};

        // l_dual = l_cmpl (identity metric)
        CHECK(l_dual(s) == l_cmpl(s));
        CHECK(l_dual(v) == l_cmpl(v));
        CHECK(l_dual(ps) == l_cmpl(ps));
        CHECK(l_dual(M_e) == l_cmpl(M_e));
        CHECK(l_dual(M) == l_cmpl(M));

        // r_dual = r_cmpl (identity metric)
        CHECK(r_dual(s) == r_cmpl(s));
        CHECK(r_dual(v) == r_cmpl(v));
        CHECK(r_dual(ps) == r_cmpl(ps));
        CHECK(r_dual(M_e) == r_cmpl(M_e));
        CHECK(r_dual(M) == r_cmpl(M));

        fmt::println("dual = complement for Euclidean algebras with identity metric");
    }

    TEST_CASE("G<2,0,0>: left-right complement composition")
    {
        fmt::println("G<2,0,0>: left-right complement composition");

        // For even-dimensional algebras: l_cmpl(r_cmpl(u)) = u
        scalar2d s{3.0};
        vec2d v{2.0, 5.0};
        pscalar2d ps{7.0};
        mvec2d_e M_e{scalar2d{1.0}, pscalar2d{2.0}};
        mvec2d M{scalar2d{1.0}, vec2d{2.0, 3.0}, pscalar2d{4.0}};

        CHECK(l_cmpl(r_cmpl(s)) == s);
        CHECK(l_cmpl(r_cmpl(v)) == v);
        CHECK(l_cmpl(r_cmpl(ps)) == ps);
        CHECK(l_cmpl(r_cmpl(M_e)) == M_e);
        CHECK(l_cmpl(r_cmpl(M)) == M);

        // Also test r_cmpl(l_cmpl(u)) = u
        CHECK(r_cmpl(l_cmpl(s)) == s);
        CHECK(r_cmpl(l_cmpl(v)) == v);
        CHECK(r_cmpl(l_cmpl(ps)) == ps);
        CHECK(r_cmpl(l_cmpl(M_e)) == M_e);
        CHECK(r_cmpl(l_cmpl(M)) == M);

        fmt::println("l_cmpl(r_cmpl(u)) = r_cmpl(l_cmpl(u)) = u for even-dimensional");
    }

    TEST_CASE("G<2,0,0>: extended metric matrix validation")
    {
        fmt::println("G<2,0,0>: extended metric matrix validation");

        // Get the extended metric matrix from stored constants
        auto G = ega2d_metric_view();

        // Verify all diagonal elements are +1 (Euclidean signature)
        // Basis order: 1, e1, e2, e12
        CHECK(G[0, 0] == 1); // scalar
        CHECK(G[1, 1] == 1); // e1
        CHECK(G[2, 2] == 1); // e2
        CHECK(G[3, 3] == 1); // e12

        // Verify off-diagonal elements are zero (orthogonal basis)
        for (size_t i = 0; i < 4; ++i) {
            for (size_t j = 0; j < 4; ++j) {
                if (i != j) {
                    CHECK(G[i, j] == 0);
                }
            }
        }

        fmt::println("Extended metric matrix is identity (all diagonal = 1, "
                     "off-diagonal = 0)");
    }

    TEST_CASE("G<2,0,0>: extended metric recursive extraction via wedge products")
    {
        fmt::println("G<2,0,0>: extended metric recursive extraction via wedge products");

        auto G = ega2d_metric_view();

        // Level 0: Scalar (always 1)
        CHECK(G[0, 0] == 1);

        // Level 1: Vectors (extract from dot products)
        value_t g_e1 = value_t(dot(e1_2d, e1_2d));
        value_t g_e2 = value_t(dot(e2_2d, e2_2d));
        CHECK(abs(g_e1 - value_t(G[1, 1])) < eps);
        CHECK(abs(g_e2 - value_t(G[2, 2])) < eps);

        // Level 2: Bivectors/Pseudoscalar (extract from wedge products + dot)
        // Create bivector from wedge product of basis vectors
        auto e12_constructed = wdg(e1_2d, e2_2d);
        value_t g_e12 = value_t(dot(e12_constructed, e12_constructed));
        CHECK(abs(g_e12 - value_t(G[3, 3])) < eps);

        // Verify the constructed bivector matches the canonical one
        CHECK(e12_constructed == e12_2d);

        fmt::println("Recursive extraction: scalar → vectors → bivectors all match");
    }

    TEST_CASE("G<2,0,0>: extended metric vs dot products")
    {
        fmt::println("G<2,0,0>: extended metric vs dot products");

        // The extended metric diagonal should match dot(basis, basis)
        auto G = ega2d_metric_view();

        // Scalars: always 1
        CHECK(G[0, 0] == 1);

        // Vectors: e1·e1, e2·e2
        CHECK(abs(value_t(dot(e1_2d, e1_2d)) - value_t(G[1, 1])) < eps);
        CHECK(abs(value_t(dot(e2_2d, e2_2d)) - value_t(G[2, 2])) < eps);

        // Pseudoscalar (bivector in 2D): e12·e12
        CHECK(abs(value_t(dot(e12_2d, e12_2d)) - value_t(G[3, 3])) < eps);

        fmt::println(
            "Extended metric diagonal matches dot products for all basis elements");
    }

    TEST_CASE("G<2,0,0>: exponential function R = exp(bivec)")
    {
        fmt::println("G<2,0,0>: exponential function R = exp(bivec)");

        // defining a complex number in all three forms as multivector
        auto u = vec2d{1.0, 0.0};
        auto v = vec2d(std::cos(pi / 6.0), std::sin(pi / 6.0)); // unit vec +30°
        auto r = nrm(u) * nrm(v);

        auto angle_uv = angle(u, v);
        auto B = -0.5 * angle_uv * e12_2d;

        auto angle_vu = angle(v, u);

        auto uv = u * v; // rotor: 1st reflect on v and then on u (u after v)
        auto vu = v * u; // rotor: 1st reflect on u and then on v (v after u)

        auto R = get_rotor(e12_2d, deg2rad(30));
        auto R2 = exp(B);
        auto R3 = sqrt(vu);

        auto v2 = rotate(u, R);
        auto v3 = R2 * u * rev(R2);
        auto v4 = R3 * u * rev(R3);

        fmt::println("u                  = {}", u);
        fmt::println("v                  = {}", v);
        fmt::println("u*v                = {}", uv);
        fmt::println("v*u                = {}", vu);
        fmt::println("(u,v) = {}, (u,v)° = {}", angle_uv, rad2deg(angle_uv));
        fmt::println("(v,u) = {}, (v,u)° = {}", angle_vu, rad2deg(angle_vu));
        fmt::println("");
        fmt::println("B = -0.5*(u,v)*e12 = {}", B);
        fmt::println("R = {}, R*rev(R)   = {}", R, R * rev(R));
        fmt::println("R2 = exp(B)        = {}", R2);
        fmt::println("R3 = sqrt(v*u)     = {}", R3);
        fmt::println("");
        fmt::println("v2 (by rotor R)    = {}", v2);
        fmt::println("v3 (by rotor R2)   = {}", v3);
        fmt::println("v4 (by rotor R3)   = {}", v4);

        CHECK(r == 1.0);
        CHECK(v == v2); // +30° rotation confirmed
        CHECK(v == v3); // +30° rotation confirmed
        CHECK(v == v4); // +30° rotation confirmed

        // we have a rotor R
        CHECK(gr0(R * rev(R)) == 1.0);
        CHECK(std::abs(to_val(gr2(R * rev(R)))) <= eps);

        // we have a rotor R2
        CHECK(gr0(R2 * rev(R2)) == 1.0);
        CHECK(std::abs(to_val(gr2(R2 * rev(R2)))) <= eps);

        // we have a rotor R3
        CHECK(gr0(R3 * rev(R3)) == 1.0);
        CHECK(std::abs(to_val(gr2(R3 * rev(R3)))) <= eps);

        CHECK(uv == r * exp(I_2d * angle_uv));
        CHECK(vu == r * exp(-I_2d * angle_uv));

        // only valid in 2D: express rotation by exp(bivector angle) directly,
        // not by sandwich product with half_angle formulas
        CHECK(v == u * exp(angle_uv * I_2d));
        CHECK(v == exp(-angle_uv * I_2d) * u);

        CHECK(u == v * exp(-angle_uv * I_2d));
        CHECK(u == exp(angle_uv * I_2d) * v);

        CHECK(exp(e12_2d * pi) == mvec2d_e{scalar2d{-1.0}});

        fmt::println("");
    }

    TEST_CASE("G<2,0,0>: exponential function R = exp(bivec) for 24 angles")
    {
        fmt::println("G<2,0,0>: exponential function R = exp(bivec) for 24 angles");

        // test exp() for 24 uniformly distributed angles in [-pi, pi)
        int const n_angles = 24;
        for (int k = 0; k < n_angles; ++k) {

            value_t const phi = -pi + k * (2.0 * pi / n_angles); // step: pi/12 = 15°
            auto const B = -0.5 * phi * e12_2d;

            auto const R = exp(B);
            auto const R_ref = get_rotor(e12_2d, phi);

            // exp(B) must be a valid rotor: R * rev(R) == 1 (scalar), 0 (bivector)
            CHECK(std::abs(to_val(gr0(R * rev(R))) - 1.0) <= eps);
            CHECK(std::abs(to_val(gr2(R * rev(R)))) <= eps);

            // exp(phi * e12_2d) must match get_rotor(e12_2d, phi) component-wise
            CHECK(std::abs(to_val(gr0(R) - gr0(R_ref))) <= eps);
            CHECK(std::abs(to_val(gr2(R) - gr2(R_ref))) <= eps);

            // rotating e1 by R must give (cos(phi), sin(phi))
            auto const v_rot = rotate(vec2d{1.0, 0.0}, R);
            CHECK(std::abs(v_rot.x - std::cos(phi)) <= eps);
            CHECK(std::abs(v_rot.y - std::sin(phi)) <= eps);
        }

        fmt::println("");
    }

    TEST_CASE("G<2,0,0>: square root function S = sqrt(rotor) for 24 angles")
    {
        fmt::println("G<2,0,0>: square root function S = sqrt(rotor) for 24 angles");

        // test sqrt() for 24 uniformly distributed angles in [-pi, pi)
        // R = get_rotor(e12_2d, phi) = exp(-phi/2 * e12_2d) encodes rotation by phi.
        // sqrt() uses normalize(1 + M), which halves the half-angle:
        //   sqrt(R) = exp(-phi/4 * e12_2d) = get_rotor(e12_2d, phi/2)
        // => sqrt(R) encodes rotation by phi/2.
        int const n_angles = 24;
        for (int k = 0; k < n_angles; ++k) {

            value_t const phi = -pi + k * (2.0 * pi / n_angles); // step: pi/12 = 15°
            auto const R = get_rotor(e12_2d, phi);               // exp(-phi/2 * e12_2d)
            auto const S = sqrt(R);
            auto const S_ref = get_rotor(e12_2d, phi / 2.0); // exp(-phi/4 * e12_2d)

            // sqrt(R) must be a valid rotor: S * rev(S) == 1 (scalar), 0 (bivector)
            CHECK(std::abs(to_val(gr0(S * rev(S))) - 1.0) <= eps);
            CHECK(std::abs(to_val(gr2(S * rev(S)))) <= eps);

            // sqrt(exp(-phi/2 * e12_2d)) must equal exp(-phi/4 * e12_2d) component-wise
            CHECK(std::abs(to_val(gr0(S)) - to_val(gr0(S_ref))) <= eps);
            CHECK(std::abs(to_val(gr2(S)) - to_val(gr2(S_ref))) <= eps);

            // rotating e1 by S = exp(-phi/4 * e12_2d) must give (cos(phi/2), sin(phi/2))
            auto const v_rot = rotate(vec2d{1.0, 0.0}, S);
            CHECK(std::abs(v_rot.x - std::cos(phi / 2.0)) <= eps);
            CHECK(std::abs(v_rot.y - std::sin(phi / 2.0)) <= eps);
        }

        fmt::println("");
    }

    TEST_CASE("G<2,0,0>: logarithm function B = log(rotor) for 24 angles")
    {
        fmt::println("G<2,0,0>: logarithm function B = log(rotor) for 24 angles");

        // log() is the inverse of exp(): log(exp(B)) == B (within the principal range
        // (-pi, pi)) and exp(log(R)) == R. Tested over 24 angles avoiding the +-pi
        // endpoints (where the rotation angle wraps).
        int const n_angles = 24;
        for (int k = 0; k < n_angles; ++k) {

            value_t const phi = -pi + (k + 0.5) * (2.0 * pi / n_angles); // in (-pi, pi)
            auto const B = phi * e12_2d;
            auto const R = exp(B);
            auto const B_back = log(R);

            // log recovers the generator angle
            CHECK(std::abs(to_val(B_back) - phi) <= eps);

            // exp(log(R)) reproduces R component-wise
            auto const R_back = exp(B_back);
            CHECK(std::abs(to_val(gr0(R_back)) - to_val(gr0(R))) <= eps);
            CHECK(std::abs(to_val(gr2(R_back)) - to_val(gr2(R))) <= eps);
        }

        fmt::println("");
    }

    TEST_CASE("MVec2d: dualization - complement vs. pseudoscalar-multiplication")
    {
        fmt::println("MVec2d: dualization - complement vs. pseudoscalar-multiplication");
        fmt::println("");

        ////////////////////////////////////////////////////////////////////////////////
        // Two schools of thought for dualizing a blade / multivector A in ega2d.
        // ega2d is an EVEN-dimensional algebra, so (unlike the odd-dimensional ega3d)
        // the left and right complement / dual do NOT coincide for odd-grade elements:
        //
        //   (1) THIS LIBRARY (metric + complement):
        //       l_dual(A) = l_cmpl(A) = I_2d * rev(A)   (left dual,  pseudoscalar left)
        //       r_dual(A) = r_cmpl(A) = rev(A) * I_2d   (right dual, pseudoscalar right)
        //       They differ by a sign for the (odd-grade) vector and agree for the
        //       even-grade scalar and pseudoscalar. The round trip therefore needs the
        //       OPPOSITE-handed dual (NOT dual applied twice):
        //           l_dual(r_dual(A)) == r_dual(l_dual(A)) == A
        //
        //   (2) OTHER SCHOOL (multiplication by the pseudoscalar):
        //       to_dual(A)   = A * I_2d        (right-multiply by the pseudoscalar)
        //       from_dual(A) = A * inv(I_2d)   (divide by the pseudoscalar)
        //       Here NO reversion is applied to A; with inv(I_2d) == -I_2d the round
        //       trip is (A * I_2d) * inv(I_2d) == A.
        //
        // Comparison with ega3d (odd dim): there a single dual() exists, it IS an
        // involution (dual(dual(A)) == A), and A*I_3d == dual(A) up to the reversion
        // sign of grade k. Here A*I_2d == r_dual(A) up to the SAME reversion sign:
        //
        //       grade k        0    1    2
        //       (-1)^(k(k-1)/2) +    +    -     (= reversion sign)
        //
        // => scalar (k=0) and vector (k=1) agree with r_dual; pseudoscalar (k=2) flips.
        //
        // FORWARD dualization (primal A -> dual) for every basis element:
        //
        //   primal A   grade   l_dual(A)   r_dual(A)   theirs: A*I_2d   note
        //   --------   -----   ---------   ---------   --------------
        //   --------------------
        //      1         0        e12         e12          e12          all three equal
        //      e1        1       -e2          e2           e2           l_dual = -r_dual
        //      e2        1        e1         -e1          -e1           l_dual = -r_dual
        //      e12       2        1           1           -1            theirs = -r_dual
        ////////////////////////////////////////////////////////////////////////////////

        auto const s = scalar2d{3.0};
        auto const v = vec2d{1.0, 2.0};
        auto const ps = pscalar2d{4.0};

        // The GA formatters use fmt::nested_formatter, so a width spec would pad the
        // nested number, not the whole "Scalar2d(...)" token. Stringify first, then pad.
        auto const sf = [](auto const& x) { return fmt::format("{}", x); };

        // one row of the forward comparison table (l_dual | r_dual | theirs)
        auto const fwd_row = [&sf](std::string_view grade, auto const& a, auto const& ld,
                                   auto const& rd, auto const& th,
                                   std::string_view note) {
            fmt::println("   {:^5} | {:<12} | {:<15} | {:<15} | {:<14} | {}", grade,
                         sf(a), sf(ld), sf(rd), sf(th), note);
        };
        auto const rule = [] { fmt::println("   {:-<92}", ""); };

        fmt::println("   FORWARD dualization (primal A -> dual)  [even dim: l_dual != "
                     "r_dual]:");
        rule();
        fmt::println("   {:^5} | {:<12} | {:<15} | {:<15} | {:<14} | {}", "grade",
                     "primal A", "ours: l_dual(A)", "ours: r_dual(A)", "theirs: A*I_2d",
                     "note");
        rule();
        fwd_row("0", s, l_dual(s), r_dual(s), s * I_2d, "all three equal");
        fwd_row("1", v, l_dual(v), r_dual(v), v * I_2d, "l_dual=-r_dual; theirs=r_dual");
        fwd_row("2", ps, l_dual(ps), r_dual(ps), ps * I_2d, "theirs = -r_dual");
        fmt::println("");

        // theirs A*I_2d matches r_dual for grades 0,1 and is negated at grade 2:
        CHECK(s * I_2d == r_dual(s));
        CHECK(v * I_2d == r_dual(v));
        CHECK(ps * I_2d == -r_dual(ps));

        // l_dual vs r_dual: equal for even grades, opposite for the (odd) vector:
        CHECK(l_dual(s) == r_dual(s));
        CHECK(l_dual(v) == -r_dual(v));
        CHECK(l_dual(ps) == r_dual(ps));

        // explicit forward results for every basis element (the FORWARD table above):
        CHECK(l_dual(one_2d) == I_2d);
        CHECK(r_dual(one_2d) == I_2d);
        CHECK(one_2d * I_2d == I_2d);
        CHECK(l_dual(e1_2d) == -e2_2d);
        CHECK(r_dual(e1_2d) == e2_2d);
        CHECK(e1_2d * I_2d == e2_2d);
        CHECK(l_dual(e2_2d) == e1_2d);
        CHECK(r_dual(e2_2d) == -e1_2d);
        CHECK(e2_2d * I_2d == -e1_2d);
        CHECK(l_dual(I_2d) == one_2d);
        CHECK(r_dual(I_2d) == one_2d);
        CHECK(I_2d * I_2d == -one_2d);

        ////////////////////////////////////////////////////////////////////////////////
        // full multivector. r_dual() maps grade k -> grade (2-k); A*I_2d agrees with
        // r_dual on the images of the input scalar (-> gr2) and input vector (-> gr1),
        // and flips the image of the input pseudoscalar (-> gr0).
        ////////////////////////////////////////////////////////////////////////////////

        auto const M = mvec2d{3.0, 1.0, 2.0, 4.0}; // {scalar, e1, e2, e12}
        auto const M_rdual = r_dual(M);
        auto const M_ldual = l_dual(M);
        auto const M_mul = M * I_2d_mv;

        fmt::println("   full multivector  M = {}:", M);
        fmt::println("     {:<22} = {}", "ours : l_dual(M)", sf(M_ldual));
        fmt::println("     {:<22} = {}", "ours : r_dual(M)", sf(M_rdual));
        fmt::println("     {:<22} = {}", "them : M * I_2d_mv", sf(M_mul));
        fmt::println("     (theirs vs r_dual: gr0 flips; gr1, gr2 agree)");
        fmt::println("");

        CHECK(gr0(M_mul) == -gr0(M_rdual));
        CHECK(gr1(M_mul) == gr1(M_rdual));
        CHECK(gr2(M_mul) == gr2(M_rdual));

        ////////////////////////////////////////////////////////////////////////////////
        // inverse dualization (from dual) and the structural consequence for even dim:
        //
        //   - the complement-based dual is NOT a self-involution here. Applying r_dual
        //     twice does NOT recover the input (it negates the odd-grade vector):
        //         r_dual(r_dual(v)) == -v
        //     Instead the inverse of r_dual is l_dual (and vice versa):
        //         l_dual(r_dual(A)) == r_dual(l_dual(A)) == A
        //
        //   - right-multiplication by the pseudoscalar is likewise not an involution
        //     (I_2d * I_2d == -1), so the other school divides by I_2d to undualize:
        //         (A * I_2d) * inv(I_2d) == A,    with inv(I_2d) == -I_2d == rev(I_2d).
        ////////////////////////////////////////////////////////////////////////////////

        fmt::println("   pseudoscalar facts (why a second forward dual does not undo):");
        fmt::println("     {:<18} = {:<13} ({})", "I_2d * I_2d", sf(I_2d * I_2d),
                     "I_2d^2 = -1  =>  not an involution");
        fmt::println("     {:<18} = {:<13} ({})", "inv(I_2d)", sf(inv(I_2d)),
                     "== rev(I_2d) for the unit pseudoscalar");
        fmt::println("     {:<18} = {}", "rev(I_2d)", sf(rev(I_2d)));
        fmt::println("     {:<18} = {:<13} ({})", "r_dual(r_dual(v))",
                     sf(r_dual(r_dual(v))), "= -v  (NOT v: dual is not a self-inverse)");
        fmt::println("");

        CHECK(inv(I_2d) == rev(I_2d));
        CHECK(inv(I_2d) == -I_2d);
        CHECK(I_2d * I_2d == -one_2d);
        CHECK(r_dual(r_dual(v)) == -v); // NOT v -> contrast with odd-dim ega3d

        // ours: the round trip uses the opposite-handed dual (both orders work)
        CHECK(l_dual(r_dual(s)) == s);
        CHECK(r_dual(l_dual(s)) == s);
        CHECK(l_dual(r_dual(v)) == v);
        CHECK(r_dual(l_dual(v)) == v);
        CHECK(l_dual(r_dual(ps)) == ps);
        CHECK(r_dual(l_dual(ps)) == ps);

        // theirs: the round trip multiplies by inv(I_2d)
        CHECK((s * I_2d) * inv(I_2d) == s);
        CHECK((v * I_2d) * inv(I_2d) == v);
        CHECK((ps * I_2d) * inv(I_2d) == ps);

        ////////////////////////////////////////////////////////////////////////////////
        // concrete round trips for all grades: forward then backward recovers input.
        //   ours : forward = r_dual, backward = l_dual (the opposite-handed dual)
        //   them : forward = *I_2d , backward = *inv(I_2d)
        ////////////////////////////////////////////////////////////////////////////////

        auto const rt_row = [&sf](std::string_view input, std::string_view school,
                                  auto const& fwd, auto const& bwd) {
            fmt::println("   {:<16} | {:<6} | {:<14} | {}", input, school, sf(fwd),
                         sf(bwd));
        };
        fmt::println("   concrete round trips (forward, then backward recovers input):");
        fmt::println("   {:-<66}", "");
        fmt::println("   {:<16} | {:<6} | {:<14} | {}", "input", "school",
                     "forward (dual)", "backward (-> input)");
        fmt::println("   {:-<66}", "");
        rt_row(fmt::format("s={}", sf(s)), "ours", r_dual(s), l_dual(r_dual(s)));
        rt_row("", "them", s * I_2d, (s * I_2d) * inv(I_2d));
        rt_row(fmt::format("v={}", sf(v)), "ours", r_dual(v), l_dual(r_dual(v)));
        rt_row("", "them", v * I_2d, (v * I_2d) * inv(I_2d));
        rt_row(fmt::format("ps={}", sf(ps)), "ours", r_dual(ps), l_dual(r_dual(ps)));
        rt_row("", "them", ps * I_2d, (ps * I_2d) * inv(I_2d));
        fmt::println("");

        // scalar s=3 (grade 0): forward duals agree, both schools round-trip to s
        CHECK(r_dual(s) == pscalar2d{3.0});
        CHECK(s * I_2d == pscalar2d{3.0});
        CHECK(l_dual(r_dual(s)) == scalar2d{3.0});
        CHECK((s * I_2d) * inv(I_2d) == scalar2d{3.0});

        // vector v=(1,2) (grade 1): forward duals agree (theirs == r_dual), round-trip to
        // v
        CHECK(r_dual(v) == vec2d{-2.0, 1.0});
        CHECK(v * I_2d == vec2d{-2.0, 1.0});
        CHECK(l_dual(r_dual(v)) == vec2d{1.0, 2.0});
        CHECK((v * I_2d) * inv(I_2d) == vec2d{1.0, 2.0});

        // pseudoscalar ps=4 (grade 2): forward duals have opposite sign, round-trip to ps
        CHECK(r_dual(ps) == scalar2d{4.0});
        CHECK(ps * I_2d == scalar2d{-4.0});
        CHECK(l_dual(r_dual(ps)) == pscalar2d{4.0});
        CHECK((ps * I_2d) * inv(I_2d) == pscalar2d{4.0});
    }


    TEST_CASE("ega2d: is_close and is_same_rotation")
    {
        fmt::println("ega2d: is_close and is_same_rotation");

        auto const big = vec2d{1.0e6, 2.0e6};
        // operator== is relative: one ulp apart at 1e6 IS equal (5-10 ulps of budget)
        auto const big_1ulp = vec2d{std::nextafter(big.x, value_t(1e9)), big.y};
        CHECK(big == big_1ulp);
        CHECK(is_close(big, big_1ulp));
        // 100 ulps apart is not -- the tolerance scales, it does not disappear
        CHECK(big != vec2d{big.x + value_t(100.0) * (big_1ulp.x - big.x), big.y});
        CHECK(!is_close(big, vec2d{value_t(big.x * (1.0 + scaled_tol(1e-9))), big.y}));

        // rotors double-cover the rotations here too
        auto const R = exp(-e12_2d * 0.6);
        auto const R_neg = mvec2d_e{-R};
        auto const v = vec2d{1.0, 2.0};

        CHECK(R != R_neg);
        CHECK(is_same_rotation(R, R_neg));
        CHECK(rotate(v, R) == rotate(v, R_neg));
        CHECK(is_same_rotation(exp(-e12_2d * pi), mvec2d_e{Scalar2d<double>(1.0)}));
        CHECK(!is_same_rotation(R, exp(-e12_2d * 0.7)));

        fmt::println("");
    }


    TEST_CASE("MVec2d: is_close for the full multivector")
    {
        fmt::println("MVec2d: is_close for the full multivector");

        auto A = mvec2d{1.0, 2.0, 3.0, 4.0};
        auto B = A;
        CHECK(is_close(A, B));

        // a perturbation well beyond eps_congruent is NOT close
        B.c0 += scaled_tol(1.0e-6);
        CHECK(!is_close(A, B));

        // the threshold is RELATIVE: at a large scale a small absolute difference is
        // still close, while operator== (absolute eps) already says different
        auto big = mvec2d{1.0e9, 2.0e9, 3.0e9, 4.0e9};
        // NOT named `near`: on MSVC <windows.h> arrives via doctest's implementation
        // section and defines the legacy `near`/`far` memory-model keywords as EMPTY
        // macros, so `auto near = ...` would expand to `auto = ...`.
        auto nearby = big;
        nearby.c3 += scaled_tol(1.0e-4);
        CHECK(is_close(big, nearby));
        CHECK(!(big == nearby));
    }

    TEST_CASE("MVec2d: exp, cos and sin of a general multivector")
    {
        fmt::println("MVec2d: exp, cos and sin of a general multivector");

        // reference: the defining power series, summed far enough to converge
        auto one = []() { return mvec2d{scalar2d(1.0)}; };
        auto series_exp = [&](mvec2d const& Z) {
            mvec2d acc = one(), term = one();
            for (int m = 1; m <= 80; ++m) {
                term = term * Z * (1.0 / m);
                acc = acc + term;
            }
            return acc;
        };
        auto series_trig = [&](mvec2d const& Z, bool sine) {
            mvec2d acc{}, p = one();
            double f = 1.0;
            for (int m = 0; m <= 80; ++m) {
                if (m > 0) {
                    p = p * Z;
                    f *= m;
                }
                bool const take = sine ? (m % 2 == 1) : (m % 2 == 0);
                if (take) {
                    int const k = sine ? (m - 1) / 2 : m / 2;
                    acc = acc + ((k % 2 ? -1.0 : 1.0) / f) * p;
                }
            }
            return acc;
        };

        // W^2 = |v|^2 - p^2 selects the branch: hyperbolic, circular or null
        auto hyp = mvec2d{scalar2d(0.2), vec2d{1.3, 0.4}, pscalar2d(0.1)}; // W^2 > 0
        auto cir = mvec2d{scalar2d(0.2), vec2d{0.1, 0.2}, pscalar2d(1.4)}; // W^2 < 0
        auto nul = mvec2d{scalar2d(0.3), vec2d{0.9, 0.0}, pscalar2d(0.9)}; // W^2 = 0
        auto zero = mvec2d{};

        for (auto const& Z : {hyp, cir, nul, zero}) {
            CHECK(is_close(exp(Z), series_exp(Z)));
            CHECK(is_close(cos(Z), series_trig(Z, false)));
            CHECK(is_close(sin(Z), series_trig(Z, true)));
        }

        // consistent with the pseudoscalar overload (which is the 2d rotor)
        CHECK(is_close(exp(mvec2d{pscalar2d(0.63)}), mvec2d{exp(pscalar2d(0.63))}));

        // identities
        CHECK(is_close(exp(zero), one()));
        CHECK(is_close(cos(zero), one()));
        CHECK(nrm(sin(zero)) < eps);
        CHECK(is_close(exp(hyp) * exp(-hyp), one()));
    }


    TEST_CASE("ega2d calculus: the derivative types, identities and schemes")
    {
        fmt::println("ega2d calculus: the derivative types, identities and schemes");

        auto r0 = vec2d{0.37, -0.62};
        auto phi = [](vec2d const& r) {
            return scalar2d(std::sin(r.x) * r.y * r.y + r.x);
        };
        auto A = [](vec2d const& r) { return vec2d{r.y * r.y, std::sin(r.x) * r.y}; };
        auto P = [](vec2d const& r) { return pscalar2d(std::cos(r.x) + r.y * r.y); };

        // scalar field: the outer derivative is the gradient, the inner one vanishes
        // a default step balances truncation against round-off: ~1e-10 in double, ~1e-5
        // in float, hence the bound per precision
        value_t const fd_tol = per_precision(1.0e-6, 1.0e-4);
        CHECK(nrm(nabla_wdg(phi, r0) - vec2d{value_t(std::cos(r0.x) * r0.y * r0.y + 1.0),
                                             2 * std::sin(r0.x) * r0.y}) < fd_tol);
        CHECK(std::abs(value_t(nabla_contract(phi, r0))) < eps);

        // vector field: inner = div; outer = the SCALAR curl, carried by the
        // pseudoscalar -- the grade ladder is one rung shorter than in 3d
        CHECK(std::abs(value_t(nabla_contract(A, r0)) - std::sin(r0.x)) < fd_tol);
        CHECK(std::abs(value_t(nabla_wdg(A, r0)) - (std::cos(r0.x) * r0.y - 2 * r0.y)) <
              fd_tol);

        // pseudoscalar field: inner derivative is a vector, outer one vanishes (no grade
        // 3)
        CHECK(nrm(nabla_contract(P, r0)) > 1.0e-6);
        CHECK(std::abs(value_t(nabla_wdg(P, r0))) < eps);

        // curl(grad) = 0, and div(grad phi) = laplacian phi
        auto g = [&](vec2d const& q) { return nabla_wdg(phi, q, 1.0e-3); };
        CHECK(std::abs(value_t(nabla_wdg(g, r0, 1.0e-3))) < 1.0e-4);
        if constexpr (value_t_is_double) { // h = 1e-3 twice over: round-off 0.1 in float
            CHECK(std::abs(value_t(nabla_contract(g, r0, 1.0e-3)) -
                           value_t(gr0(laplacian(phi, r0, 1.0e-3)))) < 1.0e-4);
        }
        // the Laplacian is a scalar operator: it preserves the grade
        CHECK(nrm(gr1(laplacian(phi, r0))) < 1.0e-6);

        // nabla f' = (nabla f)': rotation covariant in 2d as well
        auto R = exp(pscalar2d(0.4));
        auto fr = [&](vec2d const& q) { return rotate(A(rotate(q, rev(R))), R); };
        auto N = nabla(A, rotate(r0, rev(R)));
        CHECK(std::abs(value_t(gr0(nabla(fr, r0))) - value_t(gr0(N))) < fd_tol);
        CHECK(std::abs(value_t(gr2(nabla(fr, r0))) - value_t(gr2(N))) < fd_tol);

        // the shared scheme layer applies here too
        auto Aex = [](vec2d const& r) {
            return vec2d{std::sin(3 * r.x) * r.y, value_t(std::exp(0.4 * r.y))};
        };
        auto div_exact = [](vec2d const& r) {
            return 3 * std::cos(3 * r.x) * r.y + 0.4 * std::exp(0.4 * r.y);
        };
        double const e2 = std::abs(
            value_t(gr0(nabla(Aex, r0, central_scheme(1, 2), 0.05))) - div_exact(r0));
        double const e4 = std::abs(
            value_t(gr0(nabla(Aex, r0, central_scheme(1, 4), 0.05))) - div_exact(r0));
        CHECK(e4 < e2 / 50.0);

        // compact schemes are implicit here too, and the grid layer is shared
        CHECK_THROWS_AS(nabla(phi, r0, compact_scheme(1)), std::invalid_argument);

        // a scheme for another derivative than the operator's is refused: it used to be
        // applied all the same, its weights scaled by the wrong power of h
        CHECK_THROWS_WITH_AS(
            (void)laplacian(phi, r0, central_scheme(1, 2)),
            doctest::Contains("laplacian: needs a scheme for derivative 2"),
            std::invalid_argument);
        CHECK_THROWS_WITH_AS((void)nabla(phi, r0, central_scheme(2, 2)),
                             doctest::Contains("nabla: needs a scheme for derivative 1"),
                             std::invalid_argument);
        CHECK_NOTHROW((void)laplacian(phi, r0, central_scheme(2, 2)));

        std::vector<double> x;
        for (int i = 0; i < 41; ++i)
            x.push_back(double(i) / 40.0);
        std::vector<mvec2d> mf;
        for (auto s : x) {
            mf.push_back(mvec2d(scalar2d(std::sin(3 * s))) +
                         mvec2d(std::cos(2 * s) * e1_2d));
        }
        auto md = fd_derivative(x, mf, 1, fd_kind::compact_fd);
        double mm = 0.0;
        for (std::size_t i = 2; i + 2 < x.size(); ++i) {
            mm = std::max(mm, std::abs(value_t(gr0(md[i])) - 3 * std::cos(3 * x[i])));
            mm = std::max(mm, nrm(gr1(md[i]) - (-2 * std::sin(2 * x[i])) * e1_2d));
        }
        CHECK(mm < 1.0e-5);
    }


    // The worked example of ga_docu.pdf, "Curvilinear coordinates" and "The integral
    // theorem and the Green's function": reciprocal frames, polar coordinates, one field
    // equation on two frames, the integral theorem and the Green's function. One case
    // per step, each printing the numbers the text and its figures quote; all run with
    //
    //     -tc='ega2d calculus: polar example*'
    //
    // The field of the example: a uniform source s0 = 1 and a uniform vorticity
    // w0 = 2 in a core of radius a = 1, i.e. nabla v = J = s0 + w0 e12 for r <= a and
    // nabla v = 0 outside. Its solution is v = x J / 2 in the core and
    // v = a^2 x^{-1} J / 2 outside.
    namespace polar_example {

    // the polar coordinate frame at (r, theta): e_r = dx/dr (unit length) and
    // e_theta = dx/dtheta (length r)
    inline vec2d frame_r(value_t th) { return vec2d{std::cos(th), std::sin(th)}; }
    inline vec2d frame_th(value_t r, value_t th)
    {
        return vec2d{-r * std::sin(th), r * std::cos(th)};
    }
    inline vec2d position(value_t r, value_t th) { return r * frame_r(th); }
    inline value_t from_deg(value_t d) { return d * value_t(pi) / value_t(180.0); }
    inline double to_deg(vec2d const& v) { return std::atan2(v.y, v.x) * 180.0 / pi; }

    // the core: its density J = s0 + w0 e12, its radius, and the closed-form field
    inline mvec2d_e core_density() { return mvec2d_e{scalar2d(1.0), pscalar2d(2.0)}; }
    inline value_t core_radius() { return value_t(1.0); }
    inline vec2d core_field(vec2d const& x)
    {
        value_t const rc = core_radius();
        if (value_t(nrm_sq(x)) <= rc * rc)
            return vec2d(value_t(0.5) * x * core_density());
        return vec2d(value_t(0.5) * rc * rc * inv(x) * core_density());
    }

    // the Green's function of the vector derivative: the field of a unit point source
    inline vec2d green(vec2d const& x) { return vec2d(inv(x) / value_t(2.0 * pi)); }

    // oint n f ds, counter-clockwise around the rectangle [x0, x1] x [y0, y1] with the
    // outward normal n, midpoint rule with n_seg segments per edge, summed in double;
    // returns {grade 0, grade 2}
    template <typename F>
    std::array<double, 2> rectangle_sum(F const& f, value_t x0, value_t x1, value_t y0,
                                        value_t y1, int n_seg)
    {
        std::array<double, 2> acc{0.0, 0.0};
        auto edge = [&](vec2d const& p, vec2d const& q, vec2d const& n) {
            value_t const ds = nrm(q - p) / value_t(n_seg);
            for (int k = 0; k < n_seg; ++k) {
                vec2d const x =
                    p + ((value_t(k) + value_t(0.5)) / value_t(n_seg)) * (q - p);
                mvec2d_e const nf = n * f(x);
                acc[0] += double(value_t(gr0(nf))) * double(ds);
                acc[1] += double(value_t(gr2(nf))) * double(ds);
            }
        };
        edge(vec2d{x0, y0}, vec2d{x1, y0}, -e2_2d);
        edge(vec2d{x1, y0}, vec2d{x1, y1}, e1_2d);
        edge(vec2d{x1, y1}, vec2d{x0, y1}, e2_2d);
        edge(vec2d{x0, y1}, vec2d{x0, y0}, -e1_2d);
        return acc;
    }

    // oint n f ds around the circle of radius R about the origin, n_seg segments
    template <typename F>
    std::array<double, 2> circle_sum(F const& f, value_t R, int n_seg)
    {
        std::array<double, 2> acc{0.0, 0.0};
        for (int k = 0; k < n_seg; ++k) {
            value_t const th =
                (value_t(k) + value_t(0.5)) * value_t(2.0 * pi) / value_t(n_seg);
            mvec2d_e const nf = frame_r(th) * f(position(R, th));
            double const ds = 2.0 * pi * double(R) / n_seg;
            acc[0] += double(value_t(gr0(nf))) * ds;
            acc[1] += double(value_t(gr2(nf))) * ds;
        }
        return acc;
    }

    // int G(x - x') J dA' over the core (kernel on the left) or int J G(x - x') dA'
    // (kernel on the right), midpoint rule on an n x n polar grid about the origin,
    // summed in double
    inline std::array<double, 2> core_superposition(vec2d const& x, bool kernel_left,
                                                    int n)
    {
        mvec2d_e const J = core_density();
        value_t const rc = core_radius();
        std::array<double, 2> acc{0.0, 0.0};
        for (int i = 0; i < n; ++i) {
            value_t const r = (value_t(i) + value_t(0.5)) * rc / value_t(n);
            double const dA = double(r) * double(rc) / n * (2.0 * pi / n);
            for (int k = 0; k < n; ++k) {
                value_t const th =
                    (value_t(k) + value_t(0.5)) * value_t(2.0 * pi) / value_t(n);
                vec2d const G = green(x - position(r, th));
                vec2d const c = kernel_left ? vec2d(G * J) : vec2d(J * G);
                acc[0] += double(c.x) * dA;
                acc[1] += double(c.y) * dA;
            }
        }
        return acc;
    }

    // int G(x - x') J dA' over the core for x INSIDE it, on a polar grid centred on x:
    // x' = x + rho u(phi), so the area element rho drho dphi cancels the kernel's
    // 1/rho; every ray leaves the core once, at
    // rho_max(phi) = -x.u + sqrt((x.u)^2 - |x|^2 + a^2)
    inline std::array<double, 2> centered_superposition(vec2d const& x, int n)
    {
        mvec2d_e const J = core_density();
        value_t const rc = core_radius();
        std::array<double, 2> acc{0.0, 0.0};
        for (int k = 0; k < n; ++k) {
            value_t const ph =
                (value_t(k) + value_t(0.5)) * value_t(2.0 * pi) / value_t(n);
            vec2d const u = frame_r(ph);
            value_t const xu = value_t(dot(x, u));
            value_t const rho_max =
                -xu + std::sqrt(xu * xu - value_t(nrm_sq(x)) + rc * rc);
            for (int i = 0; i < n; ++i) {
                value_t const rho = (value_t(i) + value_t(0.5)) * rho_max / value_t(n);
                double const dA = double(rho) * double(rho_max) / n * (2.0 * pi / n);
                vec2d const xp = x + rho * u;
                vec2d const c = vec2d(green(x - xp) * J);
                acc[0] += double(c.x) * dA;
                acc[1] += double(c.y) * dA;
            }
        }
        return acc;
    }

    } // namespace polar_example


    TEST_CASE("ega2d calculus: the inner derivative is a sum of contractions")
    {
        fmt::println("ega2d calculus: the inner derivative is a sum of contractions");

        // nabla multiplies like a vector, v * X = (X >> v) + (v ^ X), term by term with
        // the reciprocal vector e^i for v and the partial derivative d_i X for X:
        //
        //     nabla_contract(X) = sum_i (d_i X) >> e^i,    nabla_wdg(X) = sum_i e^i ^
        //     (d_i X)
        //
        // for a field of any grade. The fields are linear, X = sum_i x_i D_i, so that the
        // D_i are their partial derivatives.
        auto const r0 = vec2d{0.37, -0.62};
        auto const off = [](auto const& a, auto const& b) {
            return std::sqrt(
                double(value_t(hd::ga::detail::coeff_sq(mvec2d(a) - mvec2d(b)))));
        };
        double const tol = per_precision(1.0e-8, 1.0e-4);
        auto const check = [&](auto const& D1, auto const& D2) {
            auto const X = [&](vec2d const& r) { return r.x * D1 + r.y * D2; };
            CHECK(off(nabla_contract(X, r0), (D1 >> e1_2d) + (D2 >> e2_2d)) < tol);
            CHECK(off(nabla_wdg(X, r0), wdg(e1_2d, D1) + wdg(e2_2d, D2)) < tol);
        };
        check(scalar2d(0.7), scalar2d(-1.3));
        check(vec2d{0.7, -0.2}, vec2d{-0.5, 0.9});
        check(pscalar2d(0.7), pscalar2d(-1.3));
    }

    TEST_CASE("ega2d calculus: a field's length in the place of the step")
    {
        // far from the origin, or for a field that changes over a short length, the
        // default step h0 max(1, |r|) is too large and the derivative wrong without an
        // error. Given the length L the step is h0 L max(1, |r| / L)^(1/(p+d)): a plane
        // wave of length L at a million times that length, by every operator that takes a
        // step
        fmt::println("ega2d calculus: a field's length in the place of the step");
        double const ratio = per_precision(1.0e6, 1.0e3);
        for (double const L : {0.01, 1.0, 50.0}) {
            CAPTURE(L);
            field_length const len(L);
            vec2d const k{1.0, 0.5}, dir{0.3, 0.6};
            vec2d const r = value_t(L * ratio) * vec2d{0.4, 0.7};
            auto const phase = [&](vec2d const& q) {
                return double(k.x) * double(q.x) + double(k.y) * double(q.y);
            };
            auto const phi = [&](vec2d const& q) {
                return scalar2d(value_t(std::sin(phase(q) / L)));
            };
            auto const A = [&](vec2d const& q) {
                return vec2d(value_t(std::sin(phase(q) / L)) * dir);
            };
            value_t const c = value_t(std::cos(phase(r) / L)),
                          s = value_t(std::sin(phase(r) / L)), l = value_t(L);
            // nabla of the wave, times L: the wave vector times cos
            vec2d const g = c * k;
            mvec2d const gA = mvec2d(g) * mvec2d(dir);
            auto const off = [](auto const& a, mvec2d const& b) {
                return std::sqrt(
                    double(value_t(hd::ga::detail::coeff_sq(mvec2d(a) - b))));
            };
            double const tol1 = per_precision(3.0e-6, 2.0e-2),
                         tol2 = per_precision(3.0e-4, 1.0e-1);
            CHECK(off(l * nabla(phi, r, len), mvec2d(g)) < tol1);
            CHECK(off(l * nabla(A, r, len), gA) < tol1);
            CHECK(off(l * nabla<4>(A, r, len), gA) < tol1);
            CHECK(off(l * nabla(A, r, central_scheme(1, 4), len), gA) < tol1);
            CHECK(off(l * nabla(A, r, staggered_scheme(1, 4), len), gA) < tol1);
            CHECK(off(l * mvec2d(nabla_contract(A, r, len)) +
                          l * mvec2d(nabla_wdg(A, r, len)),
                      gA) < tol1);
            CHECK(off(l * nabla([&](vec2d const& q) { return mvec2d(A(q)); }, r, len),
                      gA) < tol1);
            mvec2d const lA = (value_t(-(1.0 + 0.25)) * s) * mvec2d(dir);
            CHECK(off(l * l * laplacian(A, r, len), lA) < tol2);
            CHECK(off(l * l * laplacian<4>(A, r, len), lA) < tol2);
            CHECK(off(l * l * laplacian(A, r, central_scheme(2, 4), len), lA) < tol2);
            // the time over which a wave passes, at a late time
            vec2d const r0{0.1, 0.2};
            value_t const t = value_t(L * ratio);
            auto const moving = [&](vec2d const& q, value_t at) {
                return vec2d(value_t(std::sin((phase(q) + 1.5 * double(at)) / L)) * dir);
            };
            double const pt = (phase(r0) + 1.5 * double(t)) / L;
            CHECK(off(l * d_dt(moving, r0, t, len),
                      value_t(1.5 * std::cos(pt)) * mvec2d(dir)) < tol1);
            CHECK(off(l * d_dt<4>(moving, r0, t, len),
                      value_t(1.5 * std::cos(pt)) * mvec2d(dir)) < tol1);
            CHECK(off(l * l * d_dt(moving, r0, t, central_scheme(2, 2), len),
                      value_t(-2.25 * std::sin(pt)) * mvec2d(dir)) < tol2);
            CHECK(off(l * nabla([&](vec2d const& q, value_t) { return A(q); }, r, t, len),
                      gA) < tol1);
            // FALSIFICATION: the default step
            CHECK(off(l * nabla(A, r), gA) > 0.1);
            CHECK(off(l * l * laplacian(A, r), lA) > 0.1);
        }
        // a step still is a step, and none the default
        auto const f = [](vec2d const& q) { return scalar2d(q.x * q.x * q.y); };
        vec2d const r{0.5, -1.5};
        value_t const h0 =
            value_t(fd_step(central_scheme(1, 2),
                            std::sqrt(double(value_t(hd::ga::detail::coeff_sq(r))))));
        CHECK(nabla(f, r) == nabla(f, r, h0));
        CHECK(nabla(f, r, value_t(-1.0)) == nabla(f, r));
        CHECK(nabla(f, r, 1) == nabla(f, r, value_t(1.0)));
    }

    TEST_CASE("ega2d calculus: a field of one grade, by its components")
    {
        // the 2D twin of the ega3d case: scalar, vector and pseudoscalar fields against
        // the general form, which a field handed over as a full multivector takes
        auto const check = [](auto const& f, auto low, auto high) {
            using T = std::remove_cvref_t<decltype(f(vec2d{}))>;
            auto const as_mv = [&](vec2d const& r) { return mvec2d(f(r)); };
            static_assert(std::is_same_v<decltype(nabla(f, vec2d{})), mvec2d>);
            static_assert(
                std::is_same_v<decltype(nabla_contract(f, vec2d{})), decltype(low)>);
            static_assert(
                std::is_same_v<decltype(nabla_wdg(f, vec2d{})), decltype(high)>);
            // rounding of the samples over the step, the only difference there may be
            auto const near_by = [](auto const& x, auto const& y, double step, int d) {
                double const tol = 40.0 * double(eps) / std::pow(step, d);
                return std::sqrt(double(detail::coeff_sq(mvec2d(x) - mvec2d(y)))) < tol;
            };
            for (int i = 0; i < 20; ++i) {
                double const t = 0.31 * i;
                vec2d const r{value_t(1.3 * std::cos(t)), value_t(0.2 * t - 1.0)};
                CAPTURE(i);
                for (value_t const h : {value_t(0.01), value_t(0.3)}) {
                    CHECK(near_by(nabla(f, r, h), nabla(as_mv, r, h), h, 1));
                    CHECK(near_by(nabla_contract(f, r, h) + mvec2d(nabla_wdg(f, r, h)),
                                  nabla(as_mv, r, h), h, 1));
                    for (auto const& sc : {central_scheme(1, 2), central_scheme(1, 4),
                                           staggered_scheme(1, 4)}) {
                        CHECK(near_by(nabla(f, r, sc, h), nabla(as_mv, r, sc, h), h, 1));
                    }
                    CHECK(near_by(laplacian(f, r, h), laplacian(as_mv, r, h), h, 2));
                    CHECK(near_by(laplacian(f, r, central_scheme(2, 4), h),
                                  laplacian(as_mv, r, central_scheme(2, 4), h), h, 2));
                }
                // the order as a template argument, and a scheme whose weights are not a
                // central one's any more: it is applied as it is, not recognized
                value_t const hc = value_t(0.2);
                fd_scheme changed = central_scheme(1, 4), changed2 = central_scheme(2, 2);
                changed.weights[0] *= 1.25;
                changed2.weights[1] *= 1.25;
                CHECK(near_by(nabla<4>(f, r, hc),
                              nabla(as_mv, r, central_scheme(1, 4), hc), hc, 1));
                CHECK(near_by(nabla<6>(f, r, hc),
                              nabla(as_mv, r, central_scheme(1, 6), hc), hc, 1));
                CHECK(
                    near_by(nabla_contract<4>(f, r, hc) + mvec2d(nabla_wdg<4>(f, r, hc)),
                            nabla<4>(as_mv, r, hc), hc, 1));
                CHECK(near_by(laplacian<4>(f, r, hc),
                              laplacian(as_mv, r, central_scheme(2, 4), hc), hc, 2));
                CHECK(near_by(nabla(f, r, changed, hc), nabla(as_mv, r, changed, hc), hc,
                              1));
                CHECK(near_by(laplacian(f, r, changed2, hc),
                              laplacian(as_mv, r, changed2, hc), hc, 2));
                // the time derivative of a field moving through the point
                vec2d const u{value_t(0.6), value_t(-0.8)};
                auto const moving = [&](vec2d const& q, value_t s) {
                    return f(q + s * u);
                };
                auto const moving_mv = [&](vec2d const& q, value_t s) {
                    return mvec2d(f(q + s * u));
                };
                value_t const ht = value_t(0.1), t0 = value_t(0.4);
                CHECK(
                    near_by(d_dt(moving, r, t0, ht), d_dt(moving_mv, r, t0, ht), ht, 1));
                CHECK(near_by(d_dt<4>(moving, r, t0, ht),
                              d_dt(moving_mv, r, t0, central_scheme(1, 4), ht), ht, 1));
                CHECK(near_by(d_dt(moving, r, t0, central_scheme(2, 2), ht),
                              d_dt(moving_mv, r, t0, central_scheme(2, 2), ht), ht, 2));
                // the default step, chosen by the operator: the same one
                double const h1 = fd_step(central_scheme(1, 2), nrm(r)),
                             h2 = fd_step(central_scheme(2, 2), nrm(r));
                CHECK(near_by(nabla(f, r), nabla(as_mv, r), h1, 1));
                CHECK(near_by(nabla(f, r), nabla(f, r, value_t(h1)), h1, 1));
                CHECK(near_by(laplacian(f, r), laplacian(as_mv, r), h2, 2));
            }
            // two samples per axis, and for the second derivative the point itself once,
            // at the step the operator chose
            vec2d const r0{value_t(1.5), value_t(-0.7)};
            int calls = 0;
            double reach = 0.0;
            auto const watched = [&](vec2d const& r) -> T {
                ++calls;
                reach = std::max(reach, std::sqrt(double(detail::coeff_sq(r - r0))));
                return f(r);
            };
            (void)nabla(watched, r0);
            CHECK(calls == 4);
            CHECK(std::abs(reach / fd_step(central_scheme(1, 2), nrm(r0)) - 1.0) < 1e-3);
            calls = 0;
            reach = 0.0;
            (void)laplacian(watched, r0);
            CHECK(calls == 5);
            CHECK(std::abs(reach / fd_step(central_scheme(2, 2), nrm(r0)) - 1.0) < 1e-3);
        };
        // every component depends on every coordinate, or a wrong sign in a term whose
        // derivative vanishes would pass
        auto const g = [](vec2d const& r, int k) {
            return value_t(std::sin((0.7 + 0.1 * k) * double(r.x) -
                                    (0.4 + 0.2 * k) * double(r.y) + k));
        };
        check([&](vec2d const& r) { return scalar2d(g(r, 0)); }, scalar2d{}, vec2d{});
        check([&](vec2d const& r) { return vec2d(g(r, 0), g(r, 1)); }, scalar2d{},
              pscalar2d{});
        check([&](vec2d const& r) { return pscalar2d(g(r, 0)); }, vec2d{}, pscalar2d{});
    }

    TEST_CASE("ega2d calculus: a known gradient gives the better laplacian")
    {
        // the 2D twin of the ega3d case, which states why: first differences of the
        // gradient in the place of second differences of the field
        auto const phi = [](vec2d const& r) { return scalar2d(std::exp(-nrm_sq(r))); };
        auto const grad_phi = [](vec2d const& r) {
            return vec2d(value_t(-2.0 * std::exp(-nrm_sq(r))) * r);
        };
        for (int const ord : {2, 4}) {
            CAPTURE(ord);
            double e_lap = 0.0, e_nabla = 0.0;
            for (int i = 0; i < 200; ++i) { // points on a spiral out to 1.2
                double const t = i / 200.0;
                vec2d const r{value_t(1.2 * t * std::cos(17.0 * t)),
                              value_t(1.2 * t * std::sin(17.0 * t))};
                value_t const ref =
                    value_t((4.0 * nrm_sq(r) - 4.0) * std::exp(-nrm_sq(r)));
                auto sq = [](auto x) { return double(x) * double(x); };
                e_lap +=
                    sq(value_t(gr0(laplacian(phi, r, central_scheme(2, ord)))) - ref);
                e_nabla +=
                    sq(value_t(gr0(nabla(grad_phi, r, central_scheme(1, ord)))) - ref);
            }
            double const gain = per_precision(ord == 2 ? 200.0 : 70.0, 5.0);
            CHECK(std::sqrt(e_nabla) * gain < std::sqrt(e_lap));
        }
    }

    TEST_CASE("ega2d calculus: polar example 1 - constant frames and their reciprocals")
    {
        fmt::println(
            "ega2d calculus: polar example 1 - constant frames and their reciprocals");
        using namespace polar_example;

        // the orthonormal frame is its own reciprocal
        auto const ro = reciprocal_frame(e1_2d, e2_2d);
        CHECK(is_close(ro[0], e1_2d));
        CHECK(is_close(ro[1], e2_2d));

        // an oblique frame: a1 = e1, a2 at 60 deg. Its reciprocal frame is
        // a^1 = a2 (a1 ^ a2)^{-1} = e1 - e2 / sqrt3 and a^2 = -a1 (a1 ^ a2)^{-1}
        // = 2 e2 / sqrt3: each reciprocal vector is perpendicular to the OTHER basis
        // vector, and both are longer than their basis vectors
        vec2d const a1 = e1_2d;
        vec2d const a2{value_t(0.5), value_t(std::sqrt(3.0) / 2.0)};
        auto const rf = reciprocal_frame(a1, a2);
        pscalar2d const area = wdg(a1, a2);
        CHECK(is_close(rf[0], vec2d(a2 * inv(area))));
        CHECK(is_close(rf[1], vec2d(-(a1 * inv(area)))));
        CHECK(is_close(rf[0], vec2d{value_t(1.0), value_t(-1.0 / std::sqrt(3.0))}));
        CHECK(is_close(rf[1], vec2d{value_t(0.0), value_t(2.0 / std::sqrt(3.0))}));
        value_t const tol = scaled_tol(1.0e-14);
        CHECK(std::abs(value_t(dot(rf[0], a1)) - 1) < tol);
        CHECK(std::abs(value_t(dot(rf[1], a2)) - 1) < tol);
        CHECK(std::abs(value_t(dot(rf[0], a2))) < tol); // a^1 perpendicular to a2
        CHECK(std::abs(value_t(dot(rf[1], a1))) < tol); // a^2 perpendicular to a1
        fmt::println("    oblique frame: a^1 = {}, a^2 = {}, |a^1| = |a^2| = {:.4f}",
                     rf[0], rf[1], double(nrm(rf[0])));
    }


    TEST_CASE("ega2d calculus: polar example 2 - the polar frame and its derivatives")
    {
        fmt::println(
            "ega2d calculus: polar example 2 - the polar frame and its derivatives");
        using namespace polar_example;

        // the polar-frame figure (a): P1 = (0.5, 30 deg), P2 = (1, 150 deg),
        // P3 = (2, 240 deg)
        value_t const tol = scaled_tol(1.0e-14);
        for (auto const& [r, d] : {std::pair{value_t(0.5), value_t(30.0)},
                                   std::pair{value_t(1.0), value_t(150.0)},
                                   std::pair{value_t(2.0), value_t(240.0)}}) {
            value_t const th = from_deg(d);
            vec2d const er = frame_r(th), et = frame_th(r, th);
            // the frame turns with theta: e_r = e1 exp(theta e12), e_theta = r e_r e12
            CHECK(is_close(er, vec2d(e1_2d * exp(pscalar2d(th)))));
            CHECK(is_close(et, vec2d(r * (er * pscalar2d(1.0)))));
            // orthogonal, not orthonormal: |e_r| = 1, |e_theta| = r
            CHECK(std::abs(value_t(dot(er, et))) < tol);
            CHECK(std::abs(nrm(et) - r) < tol);
            // the reciprocal frame is the inverse of each vector: e^r = e_r,
            // e^theta = e_theta^{-1} = e_theta / r^2, of length 1/r
            auto const rec = reciprocal_frame(er, et);
            CHECK(is_close(rec[0], er));
            CHECK(is_close(rec[1], inv(et)));
            CHECK(std::abs(nrm(rec[1]) - 1 / r) < tol);
            fmt::println(
                "    P = ({:.1f}, {:5.1f} deg): |e_theta| = {:.3f}, |e^theta| = {:.3f}",
                double(r), double(d), double(nrm(et)), double(nrm(rec[1])));
        }

        // the reciprocal vectors are the gradients of the coordinates, nabla q^i = b^i:
        // nabla r = e^r and nabla theta = e^theta, in any frame of coordinates, here also
        // the oblique one q^1 = r, q^2 = theta - r, whose curves of constant q^2 are
        // spirals: b_1 = e_r + e_theta, b_2 = e_theta
        auto radius = [](vec2d const& x) { return scalar2d(nrm(x)); };
        auto angle_of = [](vec2d const& x) { return scalar2d(std::atan2(x.y, x.x)); };
        auto spiral = [&](vec2d const& x) { return angle_of(x) - radius(x); };
        // measured at most 5.7e-11 (float 5.2e-4)
        double const grad_tol = per_precision(1.0e-9, 5.0e-3);
        for (auto const& [r, d] : {std::pair{value_t(0.5), value_t(30.0)},
                                   std::pair{value_t(1.0), value_t(150.0)},
                                   std::pair{value_t(2.0), value_t(240.0)}}) {
            value_t const th = from_deg(d);
            vec2d const x = position(r, th), er = frame_r(th), et = frame_th(r, th);
            auto const polar = reciprocal_frame(er, et);
            CHECK(nrm(nabla_wdg<4>(radius, x) - polar[0]) < grad_tol);
            CHECK(nrm(nabla_wdg<4>(angle_of, x) - polar[1]) < grad_tol);
            auto const oblique = reciprocal_frame(er + et, et);
            CHECK(nrm(nabla_wdg<4>(radius, x) - oblique[0]) < grad_tol);
            CHECK(nrm(nabla_wdg<4>(spiral, x) - oblique[1]) < grad_tol);
            CHECK(nrm(nabla_wdg<4>(spiral, x) - et) > value_t(0.1)); // b^2 is not b_2
        }

        // the frame derivatives at (1.2, 40 deg), central differences against the
        // products: d_theta e_r = e_r e12 = e_theta / r, d_theta e_theta = -r e_r,
        // d_r e_theta = e_theta / r, d_r e_r = 0
        value_t const r = 1.2, th = from_deg(40.0);
        value_t const h = per_precision(1.0e-5, 1.0e-2);
        value_t const fd = per_precision(1.0e-9, 1.0e-3);
        auto const dth_er = (frame_r(th + h) - frame_r(th - h)) / (2 * h);
        auto const dth_et = (frame_th(r, th + h) - frame_th(r, th - h)) / (2 * h);
        auto const dr_et = (frame_th(r + h, th) - frame_th(r - h, th)) / (2 * h);
        CHECK(nrm(dth_er - vec2d(frame_r(th) * pscalar2d(1.0))) < fd);
        CHECK(nrm(dth_er - frame_th(r, th) / r) < fd);
        CHECK(nrm(dth_et + r * frame_r(th)) < fd);
        CHECK(nrm(dr_et - frame_th(r, th) / r) < fd);

        // the polar-frame figure (b): one step of 30 deg along the circle; the
        // differences (chords) next to the derivatives times the step (tangents)
        value_t const dth = from_deg(30.0);
        vec2d const d_er = frame_r(th + dth) - frame_r(th);
        vec2d const d_et = frame_th(r, th + dth) - frame_th(r, th);
        CHECK(std::abs(nrm(d_er) - 2 * std::sin(dth / 2)) < tol);
        CHECK(std::abs(nrm(d_et) - 2 * r * std::sin(dth / 2)) < tol);
        fmt::println(
            "    step 30 deg: |d e_r| = {:.4f} (tangent {:.4f}), |d e_theta| = {:.4f} "
            "(tangent {:.4f})",
            double(nrm(d_er)), double(dth), double(nrm(d_et)), double(dth * r));
    }


    TEST_CASE("ega2d calculus: polar example 3 - the vector derivative on two frames")
    {
        fmt::println(
            "ega2d calculus: polar example 3 - the vector derivative on two frames");
        using namespace polar_example;

        value_t const fd_tol = per_precision(1.0e-6, 1.0e-3);

        // route B, the polar frame: for v = v^r(r) e_r + v^theta(r) e_theta,
        //
        //     nabla v = (1/r) d(r v^r)/dr + (1/r) d(r^2 v^theta)/dr e12
        //
        // checked on a field that is NOT a solution, v^r = r^2, v^theta = r:
        // 3r + 3r e12. Without the frame derivatives the formula would read
        // v^r' + r v^theta' e12 = 2r + r e12, which nabla refutes.
        auto vB = [](vec2d const& x) {
            value_t const r = nrm(x), th = std::atan2(x.y, x.x);
            return vec2d(r * r * frame_r(th) + r * frame_th(r, th));
        };
        for (auto const& [r, d] : {std::pair{value_t(0.5), value_t(30.0)},
                                   std::pair{value_t(1.0), value_t(150.0)},
                                   std::pair{value_t(2.0), value_t(240.0)}}) {
            auto const N = nabla(vB, position(r, from_deg(d)));
            CHECK(std::abs(value_t(gr0(N)) - 3 * r) < fd_tol);
            CHECK(std::abs(value_t(gr2(N)) - 3 * r) < fd_tol);
            // the version without the frame derivatives is wrong
            CHECK(std::abs(value_t(gr0(N)) - 2 * r) > value_t(0.4));
            CHECK(std::abs(value_t(gr2(N)) - r) > value_t(0.4));
            fmt::println(
                "    r = {:.1f}: nabla v = {:.6f} + {:.6f} e12 (polar formula {}, "
                "without frame derivatives {} + {} e12)",
                double(r), double(value_t(gr0(N))), double(value_t(gr2(N))),
                double(3 * r), double(2 * r), double(r));
        }

        // route A, the Cartesian frame: for v = x f(r) with f = f0 + f2 e12 even,
        //
        //     nabla (x f) = 2 f + r f' = (1/r) d(r^2 f)/dr
        //
        // checked on f = r + r^2 e12: (1/r) d(r^3 + r^4 e12)/dr = 3r + 4r^2 e12
        auto vA = [](vec2d const& x) {
            value_t const r = nrm(x);
            return vec2d(x * mvec2d_e{scalar2d(r), pscalar2d(r * r)});
        };
        for (value_t const r : {value_t(0.5), value_t(1.0), value_t(2.0)}) {
            auto const N = nabla(vA, position(r, from_deg(70.0)));
            CHECK(std::abs(value_t(gr0(N)) - 3 * r) < fd_tol);
            CHECK(std::abs(value_t(gr2(N)) - 4 * r * r) < fd_tol);
        }
    }


    TEST_CASE("ega2d calculus: polar example 4 - a uniform source and vortex in a core")
    {
        fmt::println(
            "ega2d calculus: polar example 4 - a uniform source and vortex in a core");
        using namespace polar_example;

        value_t const fd_tol = per_precision(1.0e-6, 1.0e-3);
        value_t const tol = scaled_tol(1.0e-14);
        mvec2d_e const J = core_density();

        // nabla of the closed form: J in the core, 0 outside
        for (auto const& [r, d] : {std::pair{value_t(0.5), value_t(35.0)},
                                   std::pair{value_t(0.8), value_t(200.0)},
                                   std::pair{value_t(1.5), value_t(125.0)},
                                   std::pair{value_t(2.0), value_t(250.0)}}) {
            vec2d const x = position(r, from_deg(d));
            auto const N = nabla(core_field, x);
            mvec2d_e const expected = (r <= core_radius()) ? J : mvec2d_e{};
            CHECK(std::abs(value_t(gr0(N)) - value_t(gr0(expected))) < fd_tol);
            CHECK(std::abs(value_t(gr2(N)) - value_t(gr2(expected))) < fd_tol);

            // the components on the polar frame: v^r and the speed along the circle
            // r v^theta, linear in the core and ~ 1/r outside (the solution figure (b))
            vec2d const v = core_field(x);
            value_t const th = from_deg(d);
            value_t const vr = value_t(dot(v, frame_r(th)));
            value_t const speed = value_t(dot(v, frame_th(r, th))) / r;
            value_t const rc = core_radius();
            value_t const vr_exp = (r <= rc) ? r / 2 : rc * rc / (2 * r);
            CHECK(std::abs(vr - vr_exp) < tol);
            CHECK(std::abs(speed - 2 * vr_exp) < tol);
            // the ratio is s0 / w0 everywhere: the streamlines are logarithmic spirals
            // r = r0 exp((theta - theta0) / 2), crossing every circle at 63.43 deg
            CHECK(std::abs(std::atan2(speed, vr) - std::atan(value_t(2.0))) < tol);
            fmt::println("    r = {:.1f}: nabla v = {:.6f} + {:.6f} e12, v^r = {:.4f}, "
                         "r v^theta = {:.4f}",
                         double(r), double(value_t(gr0(N))), double(value_t(gr2(N))),
                         double(vr), double(speed));
        }

        // continuous across the boundary of the core
        vec2d const xa = position(core_radius(), from_deg(10.0));
        CHECK(is_close(vec2d(value_t(0.5) * xa * J), vec2d(value_t(0.5) * inv(xa) * J)));
    }


    TEST_CASE("ega2d calculus: polar example 5 - the integral theorem")
    {
        fmt::println("ega2d calculus: polar example 5 - the integral theorem");
        using namespace polar_example;

        double const quad_tol = per_precision(1.0e-7, 1.0e-4);

        // the vector derivative is the boundary sum per unit area:
        // nabla v = lim (1/|A|) oint n v ds, on cells of side 0.1 and 0.01
        for (vec2d const& c : {vec2d{0.4, 0.3}, vec2d{1.2, -0.9}}) {
            auto const N = nabla(core_field, c);
            for (value_t const h : {value_t(0.1), value_t(0.01)}) {
                auto const B = rectangle_sum(core_field, c.x - h / 2, c.x + h / 2,
                                             c.y - h / 2, c.y + h / 2, 400);
                double const A = double(h) * double(h);
                CHECK(std::abs(B[0] / A - double(value_t(gr0(N)))) <
                      per_precision(1.0e-6, 1.0e-2));
                CHECK(std::abs(B[1] / A - double(value_t(gr2(N)))) <
                      per_precision(1.0e-6, 1.0e-2));
                fmt::println(
                    "    cell at {}, side {}: oint n v ds / |A| = {:.6f} + {:.6f} e12", c,
                    double(h), B[0] / A, B[1] / A);
            }
        }

        // the core field is linear inside the core and free of source and vortex
        // outside, so the ratio above is exact at every cell size. On the field
        // v^r = r^2, v^theta = r of polar example 3, nabla v = 1.5 + 1.5 e12 at
        // (0.4, 0.3), it approaches the limit with the square of the side (the error
        // h^2 / 4 in both grades, measured)
        auto vB = [](vec2d const& x) {
            value_t const r = nrm(x), th = std::atan2(x.y, x.x);
            return vec2d(r * r * frame_r(th) + r * frame_th(r, th));
        };
        vec2d const cB{0.4, 0.3};
        for (value_t const h : {value_t(0.1), value_t(0.01)}) {
            auto const B = rectangle_sum(vB, cB.x - h / 2, cB.x + h / 2, cB.y - h / 2,
                                         cB.y + h / 2, 400);
            double const A = double(h) * double(h);
            double const expected = 1.5 + A / 4;
            CHECK(std::abs(B[0] / A - expected) < per_precision(2.0e-6, 1.0e-5));
            CHECK(std::abs(B[1] / A - expected) < per_precision(2.0e-6, 1.0e-5));
            fmt::println("    curved field at {}, side {}: oint n v ds / |A| = {:.6f} + "
                         "{:.6f} e12",
                         cB, double(h), B[0] / A, B[1] / A);
        }

        // on a circle about the origin n v = v^r + r v^theta e12 is constant, and the
        // theorem is step 4's integration: outflow and circulation are the source and
        // the vorticity inside the circle, pi r^2 (1 + 2 e12) in the core, pi (1 + 2 e12)
        // outside it (the circle C of the solution figure (a), r = 2.2)
        for (value_t const R : {value_t(0.6), value_t(2.2)}) {
            auto const B = circle_sum(core_field, R, 20000);
            double const inside = pi * std::pow(std::min(double(R), 1.0), 2);
            CHECK(std::abs(B[0] - inside) < quad_tol);
            CHECK(std::abs(B[1] - 2 * inside) < quad_tol);
            fmt::println("    circle r = {}: oint n v ds = {:.6f} + {:.6f} e12",
                         double(R), B[0], B[1]);
        }

        // a region without symmetry, the square [0.3, 1.8] x [-0.5, 1.0] across the
        // boundary of the core (the integral-theorem figure (b)): nabla v = 0 outside
        // the core, so the boundary sum is the area of the square's part in the core
        // times 1 + 2 e12
        double area = 0.0;
        int const n_area = 200000;
        double const dx = (1.0 - 0.3) / n_area;
        for (int i = 0; i < n_area; ++i) {
            double const X = 0.3 + (i + 0.5) * dx, Y = std::sqrt(1.0 - X * X);
            double const top = std::min(Y, 1.0), bottom = std::max(-Y, -0.5);
            if (top > bottom) area += (top - bottom) * dx;
        }
        auto const B = rectangle_sum(core_field, value_t(0.3), value_t(1.8),
                                     value_t(-0.5), value_t(1.0), 20000);
        CHECK(std::abs(area - 0.8182667) < 1.0e-7);
        CHECK(std::abs(B[0] - area) < quad_tol);
        CHECK(std::abs(B[1] - 2 * area) < quad_tol);
        fmt::println(
            "    square: oint n v ds = {:.7f} + {:.7f} e12, area in the core {:.7f}",
            B[0], B[1], area);

        // the grades: n v = n . v + n ^ v, and n ^ v = (v . t) e12 with the
        // counter-clockwise tangent t = r_dual(n), n turned by +90 deg -- Gauss in
        // grade 0, Stokes in grade 2
        vec2d const n{value_t(0.6), value_t(0.8)};
        vec2d const t = r_dual(n);
        CHECK(is_close(t, vec2d(n * pscalar2d(1.0))));
        vec2d const v = core_field(vec2d{1.3, 0.4});
        CHECK(std::abs(value_t(gr2(n * v)) - value_t(dot(v, t))) < scaled_tol(1.0e-15));
        CHECK(std::abs(value_t(gr0(n * v)) - value_t(dot(n, v))) < scaled_tol(1.0e-15));
    }


    TEST_CASE("ega2d calculus: nabla on a grid field -- a plane wave")
    {
        // phi(r) = cos(k . r) on a periodic grid of period 1, k = 2 pi (1, 2): its
        // gradient is -sin(k . r) k, its Laplacian -|k|^2 phi; a vector field's inner
        // and outer derivative add up to nabla on the grid as they do pointwise
        value_t const tp = 2.0 * pi;
        vec2d const k{tp, value_t(2.0) * tp};
        value_t const kn = nrm(k);
        auto grad_error = [&](std::size_t N, int order) {
            grid_field<scalar2d, 2> g(
                {N, N}, {value_t(1.0) / value_t(N), value_t(1.0) / value_t(N)});
            g.sample(
                [&](vec2d const& r) { return scalar2d(std::cos(value_t(dot(k, r)))); });
            auto const G = nabla_wdg(g, order);
            auto const Z = nabla_contract(g, order);
            value_t worst = 0.0, zero = 0.0;
            for (std::size_t lin = 0; lin < g.size(); ++lin) {
                vec2d const r = g.point(g.index_of(lin));
                vec2d const want = k * (-std::sin(value_t(dot(k, r))));
                worst = std::max(worst, nrm(G.values()[lin] - want));
                zero = std::max(zero, std::abs(value_t(Z.values()[lin])));
            }
            CHECK(zero == 0.0); // a scalar has no inner derivative
            return worst;
        };
        if constexpr (value_t_is_double) {
            for (int order : {2, 4}) {
                value_t const measured =
                    std::log2(grad_error(32, order) / grad_error(64, order));
                CAPTURE(order);
                CHECK(std::abs(measured - order) < 0.1);
            }
        }
        CHECK(grad_error(32, 4) < per_precision(2.0e-3, 1.0e-2) * kn);

        // a vector field: nabla_contract + nabla_wdg = nabla, node by node, exactly
        grid_field<vec2d, 2> gA({16, 16}, {1.0 / 16.0, 1.0 / 16.0});
        gA.sample([&](vec2d const& r) {
            return vec2d{-k.y, k.x} * std::cos(value_t(dot(k, r)));
        });
        auto const N = nabla(gA, 2);
        auto const div = nabla_contract(gA, 2);
        auto const curl = nabla_wdg(gA, 2);
        value_t split = 0.0;
        for (std::size_t lin = 0; lin < gA.size(); ++lin) {
            mvec2d const sum = mvec2d{div.values()[lin]} + mvec2d{curl.values()[lin]};
            split = std::max(split, std::sqrt(value_t(nrm_sq(sum - N.values()[lin]))));
        }
        CHECK(split == 0.0);

        // the Laplacian is -|k|^2 phi
        grid_field<scalar2d, 2> gL({32, 32}, {1.0 / 32.0, 1.0 / 32.0});
        gL.sample([&](vec2d const& r) { return scalar2d(std::cos(value_t(dot(k, r)))); });
        auto const L = laplacian(gL, 4);
        value_t lap = 0.0;
        for (std::size_t lin = 0; lin < gL.size(); ++lin) {
            value_t const want = -kn * kn * value_t(gL.values()[lin]);
            lap = std::max(lap, std::abs(value_t(L.values()[lin]) - want));
        }
        CHECK(lap < per_precision(2.0e-3, 1.0e-2) * kn * kn);
    }

    TEST_CASE("ega2d calculus: the grid operators are the sum over the axes")
    {
        // on a grid field of one grade the operators run in one pass and in the field's
        // components (detail::node_part, node_nabla, node_laplacian). The reference is
        // what they stand for: the products of e_i with each axis's grid_derivative(), as
        // full multivectors. Random values, every kind of end, data at the neumann ones
        fmt::println("ega2d calculus: the grid operators are the sum over the axes");
        using B = grid_boundary;
        std::mt19937 rng(20261224u);
        std::uniform_real_distribution<double> dist(-1.0, 1.0);
        auto const u = [&] { return value_t(dist(rng)); };
        std::array<vec2d, 2> const e{e1_2d, e2_2d};
        auto const check = [&](auto const& make, auto low, auto high, auto const& lower,
                               auto const& higher,
                               std::array<axis_boundary, 2> const& kinds, int order) {
            using T = std::remove_cvref_t<decltype(make())>;
            grid_field<T, 2> g({9, 11}, {value_t(0.5), value_t(0.25)}, {}, kinds);
            for (auto& v : g.values())
                v = make();
            grid_boundary_data<T, 2> data;
            for (std::size_t a = 0; a < 2; ++a) {
                for (grid_side const side : {grid_side::lo, grid_side::hi}) {
                    if (kinds[a].at(side) != B::neumann) continue;
                    T const p = make(), q = make();
                    data.set(a, side, [p, q](vec2d const& r) {
                        return T(p + value_t(nrm(r)) * q);
                    });
                }
            }
            auto const N = nabla(g, data, order);
            auto const lo = nabla_contract(g, data, order);
            auto const hi = nabla_wdg(g, data, order);
            auto const L = laplacian(g, data, order);
            static_assert(std::is_same_v<decltype(N), grid_field<mvec2d, 2> const>);
            static_assert(
                std::is_same_v<decltype(lo), grid_field<decltype(low), 2> const>);
            static_assert(
                std::is_same_v<decltype(hi), grid_field<decltype(high), 2> const>);
            static_assert(std::is_same_v<decltype(L), grid_field<T, 2> const>);
            std::vector<mvec2d> want(g.size());
            std::vector<T> want_l(g.size());
            for (std::size_t a = 0; a < 2; ++a) {
                auto const d = grid_derivative(g, a, 1, order, data);
                auto const dd = grid_derivative(g, a, 2, order, data);
                for (std::size_t i = 0; i < g.size(); ++i) {
                    want[i] = want[i] + mvec2d(e[a]) * mvec2d(d.values()[i]);
                    want_l[i] = want_l[i] + dd.values()[i];
                }
                CHECK(N.boundary(a) == d.boundary(a));
                CHECK(lo.boundary(a) == d.boundary(a));
                CHECK(hi.boundary(a) == d.boundary(a));
                CHECK(L.boundary(a) == g.boundary(a));
            }
            double off = 0.0, off_l = 0.0;
            auto const size = [](auto const& x) {
                return std::sqrt(double(detail::coeff_sq(mvec2d(x))));
            };
            for (std::size_t i = 0; i < g.size(); ++i) {
                off = std::max({off, size(N.values()[i] - want[i]),
                                size(lo.values()[i] - decltype(low)(lower(want[i]))),
                                size(hi.values()[i] - decltype(high)(higher(want[i])))});
                off_l = std::max(off_l, size(L.values()[i] - want_l[i]));
            }
            // values of size 1 over the smallest spacing; the closures' weights reach 15
            CHECK(off < 400.0 * double(eps) / 0.25);
            CHECK(off_l < 400.0 * double(eps) / 0.0625);
        };
        std::array<axis_boundary, 6> const ends{{{B::periodic, B::periodic},
                                                 {B::conducting, B::conducting},
                                                 {B::bounded, B::bounded},
                                                 {B::dirichlet, B::neumann},
                                                 {B::neumann, B::neumann},
                                                 {B::neumann, B::bounded}}};
        for (int k = 0; k < 24; ++k) {
            // the first six the same kind on every axis, then mixed ones
            std::array<axis_boundary, 2> kinds{};
            for (std::size_t a = 0; a < 2; ++a)
                kinds[a] = ends[(k < 6) ? std::size_t(k) : std::size_t(rng() % 6u)];
            int const order = 2 + 2 * (k % 3);
            CAPTURE(k);
            CAPTURE(order);
            check([&] { return scalar2d(u()); }, scalar2d{}, vec2d{},
                  [](mvec2d const&) { return scalar2d{}; },
                  [](mvec2d const& m) { return gr1(m); }, kinds, order);
            check([&] { return vec2d(u(), u()); }, scalar2d{}, pscalar2d{},
                  [](mvec2d const& m) { return gr0(m); },
                  [](mvec2d const& m) { return gr2(m); }, kinds, order);
            check([&] { return pscalar2d(u()); }, vec2d{}, pscalar2d{},
                  [](mvec2d const& m) { return gr1(m); },
                  [](mvec2d const&) { return pscalar2d{}; }, kinds, order);
        }
    }

    TEST_CASE(
        "ega2d calculus: nabla_wdg and nabla_contract on a staggered field -- Yee's "
        "TE placement")
    {
        using B2 = grid_boundary;
        // E on the edges, B = B_z e12 on the faces, a scalar phi at the nodes; the
        // expected values as the collocated operators define them, grade k + 1 / k - 1
        // of e1 * d_x f + e2 * d_y f, sampled at each result's own position
        auto worst = [](auto const& got, auto const& want) {
            value_t w = 0.0;
            for (std::size_t lin = 0; lin < got.size(); ++lin)
                w = std::max(w, value_t(nrm(got.values()[lin] - want.values()[lin])));
            return w;
        };

        // ---- 1. exact on polynomials of degree <= the order, at every edge of a box
        // ----
        value_t exact = 0.0;
        for (int order : {2, 4, 6}) {
            auto q = [order](value_t t) {
                value_t v = 0.0, tk = 1.0;
                for (int k = 0; k <= order; ++k, tk *= t)
                    v += (value_t(1.0) + value_t(0.1) * value_t(k)) * tk;
                return v;
            };
            auto dq = [order](value_t t) {
                value_t v = 0.0, tk = 1.0;
                for (int k = 1; k <= order; ++k, tk *= t)
                    v += value_t(k) * (value_t(1.0) + value_t(0.1) * value_t(k)) * tk;
                return v;
            };
            // E = (q(y) + y q(x), q(x) y), B = q(x) q(y) e12, phi = q(x) + q(y): degree
            // `order` along each axis
            auto dE = [&](vec2d const& r) {
                return mvec2d{e1_2d} * mvec2d{vec2d{r.y * dq(r.x), dq(r.x) * r.y}} +
                       mvec2d{e2_2d} * mvec2d{vec2d{dq(r.y) + q(r.x), q(r.x)}};
            };
            auto dB = [&](vec2d const& r) {
                return mvec2d{e1_2d} * mvec2d{pscalar2d{dq(r.x) * q(r.y)}} +
                       mvec2d{e2_2d} * mvec2d{pscalar2d{q(r.x) * dq(r.y)}};
            };
            staggered_field<vec2d, 2> E({9, 11}, {0.1, 0.08}, {0.2, -0.3},
                                        {B2::bounded, B2::bounded});
            E.sample([&](vec2d const& r) {
                return vec2d{q(r.y) + r.y * q(r.x), q(r.x) * r.y};
            });
            auto B = grid_like<pscalar2d>(E);
            B.sample([&](vec2d const& r) { return pscalar2d{q(r.x) * q(r.y)}; });
            auto phi = grid_like<scalar2d>(E);
            phi.sample([&](vec2d const& r) { return scalar2d{q(r.x) + q(r.y)}; });

            auto curl = grid_like<pscalar2d>(E);
            curl.sample([&](vec2d const& r) { return gr2(dE(r)); });
            auto div = grid_like<scalar2d>(E);
            div.sample([&](vec2d const& r) { return gr0(dE(r)); });
            auto dotB = grid_like<vec2d>(E);
            dotB.sample([&](vec2d const& r) { return gr1(dB(r)); });
            auto grad = grid_like<vec2d>(E);
            grad.sample([&](vec2d const& r) { return vec2d{dq(r.x), dq(r.y)}; });

            CAPTURE(order);
            exact = std::max(exact, worst(nabla_wdg(E, order), curl));
            exact = std::max(exact, worst(nabla_contract(E, order), div));
            exact = std::max(exact, worst(nabla_contract(B, order), dotB));
            exact = std::max(exact, worst(nabla_wdg(phi, order), grad));
        }
        CHECK(exact < scaled_tol(1.0e-11)); // values to 1e2; measured 2026-12-13: 1.2e-12

        // ---- 2. the order on a periodic plane wave, E0 cos(k . r) -------------------
        value_t const tp = 2.0 * pi;
        vec2d const k{tp, value_t(2.0) * tp};
        vec2d const E0 = vec2d{-2.0, 1.0} * value_t(1.0 / std::sqrt(5.0));
        auto curl_error = [&](std::size_t N, int order) {
            staggered_field<vec2d, 2> E(
                {N, N}, {value_t(1.0) / value_t(N), value_t(1.0) / value_t(N)});
            E.sample([&](vec2d const& r) { return E0 * std::cos(value_t(dot(k, r))); });
            auto want = grid_like<pscalar2d>(E);
            want.sample([&](vec2d const& r) {
                return wdg(k, E0) * (-std::sin(value_t(dot(k, r))));
            });
            return worst(nabla_wdg(E, order), want);
        };
        if constexpr (value_t_is_double) {
            for (int order : {2, 4, 6}) {
                value_t const measured =
                    std::log2(curl_error(32, order) / curl_error(64, order));
                CAPTURE(order);
                CHECK(std::abs(measured - order) <
                      0.05); // measured 1.993 / 3.985 / 5.975
            }
        }

        // ---- 3. the divergence of a curl vanishes identically, relative to the size of
        // a second derivative the same operators produce (the curl of a curl)
        // ------------
        std::uint64_t state = 0x5eed2026u; // a portable generator: no std distribution
        auto draw = [&state]() {
            state = state * 6364136223846793005u + 1442695040888963407u;
            return value_t(double(state >> 11) * 0x1.0p-53 * 2.0 - 1.0);
        };
        // the running minimum starts at the largest value_t (1.0e300 is out of float's
        // range: undefined, and MSVC refuses it)
        value_t identity = 0.0, curl_curl = std::numeric_limits<value_t>::max();
        for (int order : {2, 4, 6}) {
            staggered_field<scalar2d, 2> phi({11, 10}, {0.1, 0.1}, {},
                                             {B2::bounded, B2::periodic});
            phi.sample([&](vec2d const&) { return scalar2d{draw()}; });
            auto E = grid_like<vec2d>(phi);
            E.sample([&](vec2d const&) { return vec2d{draw(), draw()}; });
            auto B = grid_like<pscalar2d>(phi);
            B.sample([&](vec2d const&) { return pscalar2d{draw()}; });
            auto biggest = [](auto const& g) {
                value_t w = 0.0;
                for (auto const& v : g.values())
                    w = std::max(w, value_t(nrm(v)));
                return w;
            };
            value_t const scale = biggest(nabla_contract(nabla_wdg(E, order), order));
            value_t zero =
                std::max(biggest(nabla_wdg(nabla_wdg(phi, order), order)),
                         biggest(nabla_contract(nabla_contract(B, order), order)));
            identity = std::max(identity, zero / scale);
            curl_curl = std::min(curl_curl, scale);
        }
        CHECK(identity < scaled_tol(5.0e-14)); // relative; measured 2026-12-13: 1.6e-16
        CHECK(curl_curl > 100.0);              // measured 694
    }

    TEST_CASE(
        "ega2d calculus: a derivative of a field with neumann ends has bounded ones")
    {
        fmt::println(
            "ega2d calculus: a derivative of a field with neumann ends has bounded ones");

        // At a neumann end u's normal derivative is prescribed, not that of its gradient.
        // Until the operators' results had bounded ends there, the gradient carried the
        // neumann kind on, and the divergence of the gradient took the normal derivative
        // of its normal component as zero on the wall, at every spacing. u = cos(pi x),
        // d_n u = 0 at both ends, laplacian(u) = -pi^2 u.
        using B = grid_boundary;
        double err[2], wrong[2];
        for (int j = 0; j < 2; ++j) {
            std::size_t const n = (j == 0) ? 17 : 33;
            value_t const h = value_t(1.0) / value_t(n - 1);
            grid_field<scalar2d, 2> u({n, 9}, {h, h}, {}, {B::neumann, B::periodic});
            u.sample([](vec2d const& r) { return scalar2d(std::cos(pi * r.x)); });
            auto const g = nabla_wdg(u);
            CHECK(g.boundary(0) == B::bounded);
            CHECK(g.boundary(1) == B::periodic);
            double const at_wall = -double(pi) * double(pi);
            err[j] = std::abs(double(value_t(nabla_contract(g)(0, 3))) - at_wall);
            // the second derivative of u itself, which keeps the kinds and the grade: it
            // is the right-hand side of a solve on the same walls, which gives u back
            auto const l = laplacian(u);
            CHECK(l.boundary(0) == B::neumann);
            CHECK(std::abs(double(value_t(l(0, 3))) - at_wall) < 0.05);
            auto const back = grid_poisson_solve(l);
            double apart = 0.0; // u has zero mean, like the solution returned
            for (std::size_t lin = 0; lin < u.size(); ++lin)
                apart = std::max(apart, std::abs(double(value_t(back.values()[lin]) -
                                                        value_t(u.values()[lin]))));
            CHECK(apart < per_precision(1.0e-11, 1.0e-3));
            // the falsifier: the gradient on neumann ends
            grid_field<vec2d, 2> gn({n, 9}, {h, h}, {}, {B::neumann, B::periodic});
            gn.values() = g.values();
            wrong[j] = std::abs(double(value_t(nabla_contract(gn)(0, 3))) - at_wall);
        }
        // measured: 6.1e-2, 1.6e-2; on neumann ends 9.87 at both
        CHECK(std::abs(std::log2(err[0] / err[1]) - 2.0) < 0.15);
        CHECK(wrong[1] > 9.0);

        // end by end, the other kinds carried over; a second derivative keeps them all
        grid_field<scalar2d, 2> m(
            {9, 9}, {0.1, 0.1}, {},
            {axis_boundary{B::dirichlet, B::neumann}, B::conducting});
        axis_boundary const opened{B::dirichlet, B::bounded};
        CHECK(grid_derivative(m, 0, 1, 2).boundary(0) == opened);
        CHECK(grid_derivative(m, 1, 1, 2).boundary(0) == opened);
        CHECK(grid_derivative(m, 1, 1, 2).boundary(1) == B::conducting);
        CHECK(grid_derivative(m, 0, 2, 2).boundary(0) == m.boundary(0));
        CHECK(nabla(m).boundary(0) == opened);
    }

    TEST_CASE("ega2d calculus: the discrete Gauss law -- the flux through a box of grid "
              "sides")
    {
        using B2 = grid_boundary;
        using sidx = staggered_field<vec2d, 2>::index;
        std::uint64_t state = 0x6a055u; // a portable generator: no std distribution
        auto draw = [&state]() {
            state = state * 6364136223846793005u + 1442695040888963407u;
            return value_t(double(state >> 11) * 0x1.0p-53 * 2.0 - 1.0);
        };

        // ---- 1. staggered: the divergences summed over the nodes' cells ARE the flux
        // through the dual box, for any field, at order 2; inside, and across the
        // periodic axis; the order-4 divergence does not telescope to it -------------
        staggered_field<vec2d, 2> E({11, 10}, {0.1, 0.12}, {},
                                    {B2::bounded, B2::periodic});
        E.sample([&](vec2d const&) { return vec2d{draw(), draw()}; });
        auto const div2 = nabla_contract(E, 2);
        value_t identity = 0.0;
        for (auto const& box : {std::array<sidx, 2>{sidx{1, 2}, sidx{9, 7}},
                                std::array<sidx, 2>{sidx{2, -4}, sidx{8, 3}}}) {
            identity = std::max(identity,
                                std::abs(value_t(grid_flux(E, box[0], box[1])) -
                                         value_t(grid_integral(div2, box[0], box[1]))));
        }
        CHECK(identity < scaled_tol(1.0e-14)); // measured 2026-12-13: 1.1e-16
        value_t const off =
            std::abs(value_t(grid_flux(E, {1, 2}, {9, 7})) -
                     value_t(grid_integral(nabla_contract(E, 4), {1, 2}, {9, 7})));
        CHECK(off > 1.0e-3); // measured 0.059

        // ---- 2. collocated: exact on a polynomial field; on a smooth one the gap closes
        // at the order, measured on the finest pair -------------------------------------
        grid_field<vec2d, 2> P({9, 11}, {0.1, 0.08}, {0.2, -0.3},
                               {B2::bounded, B2::bounded});
        P.sample([](vec2d const& r) { return vec2d{r.x * r.x * r.y, r.y * r.y * r.x}; });
        value_t poly = 0.0;
        for (int order : {2, 4}) {
            poly =
                std::max(poly, std::abs(value_t(grid_flux(P, {0, 0}, {8, 10}, order)) -
                                        value_t(grid_integral(nabla_contract(P, order),
                                                              {0, 0}, {8, 10}, order))));
        }
        CHECK(poly < scaled_tol(1.0e-14)); // measured 0
        auto gauss_gap = [](std::size_t N, int order) {
            std::size_t const m = N / 2 + 1;
            value_t const h = value_t(1.0) / value_t(N);
            grid_field<vec2d, 2> g({m, m}, {h, h}, {},
                                   {grid_boundary::bounded, grid_boundary::bounded});
            g.sample([](vec2d const& r) {
                return vec2d{std::sin(r.x + value_t(2.0) * r.y), std::cos(r.y - r.x)};
            });
            std::ptrdiff_t const n = std::ptrdiff_t(m) - 1;
            return std::abs(
                value_t(grid_flux(g, {0, 0}, {n, n}, order)) -
                value_t(grid_integral(nabla_contract(g, order), {0, 0}, {n, n}, order)));
        };
        if constexpr (value_t_is_double) {
            for (int order : {2, 4}) {
                value_t const measured =
                    std::log2(gauss_gap(64, order) / gauss_gap(128, order));
                CAPTURE(order);
                CHECK(std::abs(measured - order) < 0.15); // measured 1.95 / 3.91
            }
        }

        // ---- 3. Coulomb in the plane: a line charge, lambda / eps0 = 1, off
        // the nodes inside the unit square; its flux through the square is 1 at the
        // rule's order, 0 for a charge outside; its divergence and curl vanish off the
        // source --
        auto coulomb = [](vec2d const& c) {
            return [c](vec2d const& r) {
                vec2d const d = r - c;
                return d * (value_t(1.0) / (value_t(2.0) * pi * nrm_sq(d)));
            };
        };
        vec2d const inside{0.5137, 0.4729}, outside{1.4, 0.45};
        std::array<B2, 2> const box{B2::bounded, B2::bounded};
        auto square = [](std::size_t N) {
            value_t const h = value_t(1.0) / value_t(N);
            return std::array<value_t, 2>{h, h};
        };
        auto collocated_flux = [&](std::size_t N, int order, vec2d const& c) {
            grid_field<vec2d, 2> g({N + 1, N + 1}, square(N), {}, box);
            g.sample(coulomb(c));
            std::ptrdiff_t const n = std::ptrdiff_t(N);
            return value_t(grid_flux(g, {0, 0}, {n, n}, order));
        };
        auto staggered_flux = [&](std::size_t N, vec2d const& c) {
            staggered_field<vec2d, 2> g({N + 1, N + 1}, square(N), {}, box);
            g.sample(coulomb(c));
            std::ptrdiff_t const n = std::ptrdiff_t(N) - 1;
            return value_t(grid_flux(g, {1, 1}, {n, n}));
        };
        CHECK(std::abs(collocated_flux(32, 4, inside) - 1.0) <
              per_precision(1.0e-6, 1.0e-5)); // measured 2.1e-7 (float 2.4e-7)
        CHECK(std::abs(staggered_flux(32, inside) - 1.0) <
              per_precision(5.0e-4, 1.0e-3)); // measured 1.1e-4
        CHECK(std::abs(collocated_flux(32, 4, outside)) <
              per_precision(1.0e-7, 1.0e-5)); // measured 1.3e-8 (float 6.2e-8)
        CHECK(std::abs(staggered_flux(32, outside)) <
              per_precision(5.0e-4, 1.0e-3)); // measured 5.6e-5
        if constexpr (value_t_is_double) {
            for (int order : {2, 4}) {
                value_t const measured =
                    std::log2(std::abs(collocated_flux(16, order, inside) - 1.0) /
                              std::abs(collocated_flux(32, order, inside) - 1.0));
                CAPTURE(order);
                CHECK(measured > order - 0.1); // measured 2.00 / 5.39
            }
            value_t const measured =
                std::log2(std::abs(staggered_flux(16, inside) - 1.0) /
                          std::abs(staggered_flux(32, inside) - 1.0));
            CHECK(std::abs(measured - 2.0) < 0.2); // measured 2.09
        }
        // the divergence and the curl off the source: the box [0, 1/4]^2 with the charge
        // outside, on the finest pair
        auto off_source = [&](std::size_t N) {
            std::size_t const m = N / 4 + 1;
            value_t const h = value_t(1.0) / value_t(N);
            grid_field<vec2d, 2> g({m, m}, {h, h}, {}, box);
            g.sample(coulomb(outside));
            staggered_field<vec2d, 2> s({m, m}, {h, h}, {}, box);
            s.sample(coulomb(outside));
            auto biggest = [](auto const& f) {
                value_t w = 0.0;
                for (auto const& v : f.values())
                    w = std::max(w, value_t(nrm(v)));
                return w;
            };
            return std::array<value_t, 4>{
                biggest(nabla_contract(g, 4)), biggest(nabla_wdg(g, 4)),
                biggest(nabla_contract(s, 2)), biggest(nabla_wdg(s, 2))};
        };
        if constexpr (value_t_is_double) {
            auto const w64 = off_source(64);
            auto const w128 = off_source(128);
            std::array<int, 4> const orders{4, 4, 2, 2};
            for (std::size_t m = 0; m < 4; ++m) {
                value_t const measured = std::log2(w64[m] / w128[m]);
                CAPTURE(m);
                CHECK(std::abs(measured - orders[m]) < 0.3); // 3.81 / 3.95 / 1.96 / 1.98
            }
        }
    }

    TEST_CASE("ega2d: the fundamental theorem of calculus on a box -- Hestenes & Sobczyk "
              "(7-3.11)")
    {
        // int_D nabla f dA = oint n f |dl|, n the outward unit normal on the LEFT of f
        // (Hestenes & Sobczyk (7-3.9), and (7-3.11) in flat space; the plane form of the
        // ega3d case): on the unit square, grid_integral of the grid nabla over the box
        // of nodes against grid_surface_integral over its sides, and both against the
        // closed form, for a field with a vector and a pseudoscalar part,
        //
        //     f = (sin(x + 2y), x cos y) + exp(x - y) e12
        //
        //     nabla f = cos(x + 2y) - x sin y + exp(x - y) (e1 + e2)
        //               + (cos y - 2 cos(x + 2y)) e12
        //
        // whose integral over the square is, with c = (cos 1 + cos 2 - cos 3 - 1) / 2 the
        // integral of cos(x + 2y),
        //
        //     c - (1 - cos 1)/2 + (e - 2 + 1/e) (e1 + e2) + (sin 1 - 2c) e12
        //
        // Every part of f is transcendental along the sides, so no side rule is exact.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using B2 = grid_boundary;
        auto f = [](vec2d const& r) {
            return mvec2d{
                       vec2d{std::sin(r.x + value_t(2.0) * r.y), r.x * std::cos(r.y)}} +
                   mvec2d{pscalar2d{std::exp(r.x - r.y)}};
        };
        value_t const one = 1.0;
        value_t const c =
            (std::cos(one) + std::cos(2 * one) - std::cos(3 * one) - one) / 2;
        value_t const ex = std::exp(one) - 2 * one + std::exp(-one);
        mvec2d const exact(c - (one - std::cos(one)) / 2, ex, ex, std::sin(one) - 2 * c);
        // the two sides on the nodes of the unit square at the spacing 1/N
        auto sides = [&f](std::size_t N, int order) {
            value_t const h = value_t(1.0) / value_t(N);
            grid_field<mvec2d, 2> g({N + 1, N + 1}, {h, h}, {},
                                    {B2::bounded, B2::bounded});
            g.sample(f);
            std::ptrdiff_t const n = std::ptrdiff_t(N);
            return std::array<mvec2d, 2>{
                grid_integral(nabla(g, order), {0, 0}, {n, n}, order),
                grid_surface_integral(g, {0, 0}, {n, n}, order)};
        };
        value_t const scale = value_t(nrm(exact)); // 1.71
        auto rel = [scale](mvec2d const& a, mvec2d const& b) {
            return value_t(nrm(a - b)) / scale;
        };

        // The error of each side against the closed form, and the theorem's residual
        // between the two, fall by 2^p per halving of the spacing, each order on its
        // finest pair above rounding: 1/64 -> 1/128 for orders 2 and 4, 1/32 -> 1/64 for
        // order 6 (at 1/128 its residual is near rounding, 1.1e-14).
        for (int order : {2, 4, 6}) {
            std::size_t const N = (order == 6) ? 32 : 64;
            auto const coarse = sides(N, order);
            auto const fine = sides(2 * N, order);
            value_t const tol = (order == 6) ? 0.25 : 0.15;
            value_t const vol = std::log2(rel(coarse[0], exact) / rel(fine[0], exact));
            value_t const sur = std::log2(rel(coarse[1], exact) / rel(fine[1], exact));
            value_t const thm =
                std::log2(rel(coarse[0], coarse[1]) / rel(fine[0], fine[1]));
            CAPTURE(order);
            // measured 1.981 / 3.957 / 5.874 (orders 2 / 4 / 6), the same without fused
            // multiply-add
            CHECK(std::abs(vol - order) < tol);
            // measured 2.000 / 3.937 / 6.045, without fused multiply-add 6.047 at order 6
            CHECK(std::abs(sur - order) < tol);
            // measured 1.976 / 3.962 / 5.872, without fused multiply-add 5.873 at order 6
            CHECK(std::abs(thm - order) < tol);
            // both sides at the finer spacing: measured 1.8e-5 / 2.7e-10 / 6.1e-13
            // (volume) and 5.1e-6 / 6.2e-11 / 1.1e-13 (surface), relative, the same
            // without fused multiply-add
            value_t const bound = (order == 2)   ? 3.0e-5
                                  : (order == 4) ? 5.0e-10
                                                 : 1.2e-12;
            CHECK(rel(fine[0], exact) < bound);
            CHECK(rel(fine[1], exact) < bound);
        }

        // n on the right of f: for a field of grades 1 and 2, f n is the Clifford
        // conjugate of n f at every node, so the conjugate of the surface integral is the
        // integral with n on the right; it misses the closed form by 3.4, 1.99 relative
        // (measured, with and without fused multiply-add)
        CHECK(rel(conj(sides(64, 2)[1]), exact) > 1.5);
    }

    TEST_CASE(
        "ega2d: grid_surface_integral -- grid_flux's outflow, a box across a period, "
        "the refusals")
    {
        using B2 = grid_boundary;
        using idx = grid_field<vec2d, 2>::index;
        std::uint64_t state = 0x5f1a7u; // a portable generator: no std distribution
        auto draw = [&state]() {
            state = state * 6364136223846793005u + 1442695040888963407u;
            return value_t(double(state >> 11) * 0x1.0p-53 * 2.0 - 1.0);
        };

        // ---- 1. the scalar part of n E is n . E, so for a vector field
        // grid_flux(E) == I gr0(grid_surface_integral(E)), as in 3d, at every order, on a
        // box inside the grid and on one across its periodic axis; n E has no vector part
        grid_field<vec2d, 2> E({11, 10}, {0.1, 0.12}, {}, {B2::bounded, B2::periodic});
        E.sample([&](vec2d const&) { return vec2d{draw(), draw()}; });
        value_t flux_gap = 0.0, odd = 0.0;
        for (int order : {2, 4, 6}) {
            for (auto const& box : {std::array<idx, 2>{idx{0, 0}, idx{10, 9}},
                                    std::array<idx, 2>{idx{1, -4}, idx{9, 5}}}) {
                pscalar2d const flux = grid_flux(E, box[0], box[1], order);
                mvec2d const S = grid_surface_integral(E, box[0], box[1], order);
                flux_gap = std::max(flux_gap, value_t(nrm(flux - I_2d * gr0(S))) /
                                                  value_t(nrm(flux)));
                odd = std::max(odd, value_t(nrm(gr1(S))));
            }
        }
        // measured 0, with and without fused multiply-add and in float
        CHECK(flux_gap <= scaled_tol(1.0e-15));
        CHECK(odd == 0.0); // measured 0

        // ---- 2. a field of each grade: the rule of order 2 is exact on a linear field,
        // so oint n f |dl| = |D| nabla f with nabla f constant -- |D| = 0.36 here:
        //
        //     phi = 2x - 3y + 1           : |D| (2 e1 - 3 e2)
        //     v   = (x + 2y, 3x - y)      : |D| e12   (no outflow, a circulation)
        //     p   = x e12                 : |D| e2
        //
        grid_field<scalar2d, 2> phi({8, 7}, {0.1, 0.12}, {0.2, -0.3},
                                    {B2::bounded, B2::bounded});
        phi.sample([](vec2d const& r) {
            return scalar2d{value_t(2.0) * r.x - value_t(3.0) * r.y + value_t(1.0)};
        });
        auto v = grid_like<vec2d>(phi);
        v.sample([](vec2d const& r) {
            return vec2d{r.x + value_t(2.0) * r.y, value_t(3.0) * r.x - r.y};
        });
        auto p = grid_like<pscalar2d>(phi);
        p.sample([](vec2d const& r) { return pscalar2d{r.x}; });
        idx const lo{1, 0}, hi{7, 5};
        value_t const A = value_t(0.6 * 0.6);
        value_t const lin_phi = value_t(nrm(grid_surface_integral(phi, lo, hi) -
                                            mvec2d{A * vec2d{2.0, -3.0}})) /
                                A;
        value_t const lin_v =
            value_t(nrm(grid_surface_integral(v, lo, hi) - mvec2d{A * I_2d})) / A;
        value_t const lin_p =
            value_t(nrm(grid_surface_integral(p, lo, hi) - mvec2d{A * e2_2d})) / A;
        // measured 3.1e-16, 4.9e-16, 0 (without fused multiply-add 6.2e-16, 1.6e-16, 0;
        // float 0, 1.7e-7, 0)
        CHECK(lin_phi < scaled_tol(1.0e-14));
        CHECK(lin_v < scaled_tol(1.0e-14));
        CHECK(lin_p < scaled_tol(1.0e-14));

        // ---- 3. only the values at the nodes are read. A box across the periodic axis
        // reads the nodes it wraps to: E's values copied onto a bounded grid whose second
        // axis runs over two periods give, on the box shifted by one period, the same sum
        // bit for bit, and so do the same values on a grid of other boundary kinds ---
        grid_field<vec2d, 2> U({11, 20}, {0.1, 0.12}, {}, {B2::bounded, B2::bounded});
        for (std::size_t lin = 0; lin < U.size(); ++lin) {
            idx const i = U.index_of(lin);
            U.values()[lin] = E(idx{i[0], i[1] - 10});
        }
        grid_field<vec2d, 2> W(
            {11, 20}, {0.1, 0.12}, {},
            {B2::conducting, axis_boundary{B2::dirichlet, B2::neumann}});
        W.values() = U.values();
        value_t moved = 0.0;
        for (int order : {2, 4, 6}) {
            mvec2d const across = grid_surface_integral(E, idx{1, -4}, idx{9, 5}, order);
            mvec2d const unrolled =
                grid_surface_integral(U, idx{1, 6}, idx{9, 15}, order);
            mvec2d const kinds = grid_surface_integral(W, idx{1, 6}, idx{9, 15}, order);
            moved = std::max(moved, value_t(nrm(across - unrolled)) +
                                        value_t(nrm(kinds - unrolled)));
        }
        CHECK(moved == 0.0); // bit for bit

        // the theorem across the seam: a field of period 1 along y on a periodic axis of
        // N nodes, the box over y in [-1/4, 1/4] and x in [0, 1/2]; the residual falls at
        // the order
        auto seam = [](std::size_t N, int order) {
            value_t const h = value_t(1.0) / value_t(N), w = value_t(2.0) * pi;
            grid_field<mvec2d, 2> s({N / 2 + 1, N}, {h, h}, {},
                                    {B2::bounded, B2::periodic});
            s.sample([w](vec2d const& r) {
                return mvec2d{vec2d{std::sin(w * r.y + r.x), r.x * std::cos(w * r.y)}} +
                       mvec2d{pscalar2d{r.x * std::sin(w * r.y)}};
            });
            std::ptrdiff_t const n = std::ptrdiff_t(N);
            idx const a{0, -n / 4}, b{n / 2, n / 4};
            mvec2d const lhs = grid_integral(nabla(s, order), a, b, order);
            mvec2d const rhs = grid_surface_integral(s, a, b, order);
            return value_t(nrm(lhs - rhs)) / value_t(nrm(rhs));
        };
        if constexpr (value_t_is_double) {
            for (int order : {2, 4}) {
                value_t const measured = std::log2(seam(64, order) / seam(128, order));
                CAPTURE(order);
                // measured 1.999 / 3.990, the same without fused multiply-add
                CHECK(std::abs(measured - order) < 0.15);
            }
        }

        // ---- 4. refusals: an empty box under the caller's name, the order and the
        // axes' nodes with grid_integral's messages, a node past a bounded axis with the
        // grid's -----------------------------------------------------------------------
        CHECK_THROWS_WITH_AS(
            (void)grid_surface_integral(E, idx{0, 2}, idx{10, 2}),
            doctest::Contains("grid_surface_integral: the box is empty along axis 1"),
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)grid_surface_integral(E, idx{5, 0}, idx{4, 9}),
            doctest::Contains("grid_surface_integral: the box is empty along axis 0"),
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)grid_flux(E, idx{0, 2}, idx{10, 2}),
            doctest::Contains("grid_flux: the box is empty along axis 1"),
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)grid_surface_integral(E, idx{0, 0}, idx{10, 9}, 3),
            doctest::Contains("grid_integral: the order must be even and >= 2"),
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)grid_surface_integral(E, idx{0, 0}, idx{2, 9}, 4),
            doctest::Contains("grid_integral: an axis of 3 nodes, order 4 needs 4"),
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)grid_surface_integral(E, idx{0, 0}, idx{11, 9}),
            doctest::Contains(
                "grid_field: index 11 is outside the bounded axis 0 (0 .. 10)"),
            std::invalid_argument);
    }

    TEST_CASE("ega2d: Maxwell's equations on a grid -- the transverse electric field")
    {
        using cplx = std::complex<double>;
        double const c = 1.0, tp = 2.0 * pi;
        // f = E/c + B_z e12 as a plane wave along x, two wavelengths on the period 1:
        // F0 = e2 + e12 satisfies the vacuum condition e1 F0 = F0
        double const k = 2.0 * tp;
        mvec2d const F0 = mvec2d{e2_2d} + mvec2d{pscalar2d{1.0}};
        CHECK(is_close(mvec2d{e1_2d * F0}, F0));
        auto modified = [k](fd_scheme const& sc, double h) {
            double kt = 0.0;
            for (std::size_t j = 0; j < sc.nodes.size(); ++j)
                kt += sc.weights[j] * std::sin(k * h * sc.nodes[j]);
            return kt / h;
        };
        std::size_t const N = 32;
        int const steps = 200;
        double const h = 1.0 / double(N), dt = 0.5 * h;

        // ---- 1. collocated, central order 4 + RK4: the grid run IS the scheme's mode
        // evolution R(z)^n, z = -i c kt dt; the energy falls by exactly |R|^{2n}
        // ----------
        // the field by its grades: E = c e2 cos(k x), B = e12 cos(k x)
        grid_field<vec2d, 2> Ec({N, 6}, {value_t(h), 1.0 / 6.0});
        Ec.sample([&](vec2d const& r) { return e2_2d * value_t(c * std::cos(k * r.x)); });
        auto Bc = grid_like<pscalar2d>(Ec);
        Bc.sample([&](vec2d const& r) { return pscalar2d{value_t(std::cos(k * r.x))}; });
        double const W0 = maxwell_energy(Ec, Bc, value_t(c));
        maxwell_workspace2d work;
        for (int n = 0; n < steps; ++n)
            maxwell_step(Ec, Bc, value_t(dt), value_t(c), 4, work);
        cplx const z{0.0, -c * modified(central_scheme(1, 4), h) * dt};
        cplx const R = 1.0 + z + z * z / 2.0 + z * z * z / 6.0 + z * z * z * z / 24.0;
        cplx rho = 1.0;
        for (int n = 0; n < steps; ++n)
            rho *= R;
        double worst = 0.0;
        for (std::size_t lin = 0; lin < Ec.size(); ++lin) {
            double const x = Ec.point(Ec.index_of(lin)).x;
            value_t const re =
                value_t(rho.real() * std::cos(k * x) - rho.imag() * std::sin(k * x));
            // |f - want| with f = E/c + B_z e12
            double const d2 =
                double(nrm_sq(Ec.values()[lin] - e2_2d * value_t(c * re))) / (c * c) +
                double(nrm_sq(Bc.values()[lin] - pscalar2d{re}));
            worst = std::max(worst, std::sqrt(d2));
        }
        CHECK(worst < scaled_tol(1.0e-12)); // measured 2026-12-13: 9.3e-15
        CHECK(std::abs(maxwell_energy(Ec, Bc, value_t(c)) / W0 - std::norm(rho)) <
              scaled_tol(1.0e-12)); // measured 6.8e-15

        // ---- 2. staggered, the leapfrog and Yoshida's composition: (E_y, B_z) follow
        // the 2 x 2 complex step matrix of the staggered wavenumber K; the energy is
        // bounded
        double const cr = std::cbrt(2.0);
        double const w1 = 1.0 / (2.0 - cr), w0 = -cr * w1;
        for (auto const& [order, time_order] : {std::pair{2, 2}, std::pair{4, 4}}) {
            staggered_field<vec2d, 2> E({N, 6}, {value_t(h), 1.0 / 6.0});
            E.sample([&](vec2d const& r) { return e2_2d * value_t(std::cos(k * r.x)); });
            auto B = grid_like<pscalar2d>(E);
            B.sample(
                [&](vec2d const& r) { return pscalar2d{value_t(std::cos(k * r.x))}; });
            double const We = maxwell_energy(E, B, value_t(c));
            double drift = 0.0;
            for (int n = 0; n < steps; ++n) {
                maxwell_step(E, B, value_t(dt), value_t(c), order, time_order);
                drift = std::max(drift,
                                 std::abs(maxwell_energy(E, B, value_t(c)) / We - 1.0));
            }
            double const K = modified(staggered_scheme(1, order), h);
            cplx Eh = 1.0, Bh = 1.0;
            auto leap = [&](double tau) {
                cplx const iK{0.0, K};
                Bh -= 0.5 * tau * iK * Eh;
                Eh -= c * c * tau * iK * Bh;
                Bh -= 0.5 * tau * iK * Eh;
            };
            for (int n = 0; n < steps; ++n) {
                if (time_order == 2) {
                    leap(dt);
                }
                else {
                    leap(w1 * dt);
                    leap(w0 * dt);
                    leap(w1 * dt);
                }
            }
            double wy = 0.0;
            for (std::size_t lin = 0; lin < E.size(); ++lin) {
                auto const idx = E.index_of(lin);
                double const xe = E.point(idx, 2u).x, xb = E.point(idx, 3u).x;
                double const ee = (Eh * std::exp(cplx{0.0, k * xe})).real();
                double const bb = (Bh * std::exp(cplx{0.0, k * xb})).real();
                wy = std::max({wy, std::abs(double(E.values()[lin].y) - ee),
                               std::abs(double(E.values()[lin].x)),
                               std::abs(double(B.values()[lin]) - bb)});
            }
            CAPTURE(order);
            CHECK(wy < scaled_tol(1.0e-12)); // measured 6.9e-15 / 2.4e-14
            CHECK(drift < 1.0e-3);           // measured 4.6e-5 / 6.8e-9
        }

        // ---- 3. the constraints, on a field that is not divergence-free
        // -----------------
        auto Ef = [tp](vec2d const& r) {
            return vec2d{value_t(std::sin(tp * (r.x + r.y))),
                         value_t(std::cos(tp * (r.y - 2.0 * r.x)))};
        };
        std::size_t const M = 16;
        value_t const hm = value_t(1.0) / value_t(M), dtm = value_t(0.4) * hm;
        grid_field<vec2d, 2> Eg({M, M}, {hm, hm});
        Eg.sample(Ef);
        auto Bg = grid_like<pscalar2d>(Eg);
        Bg.sample([&](vec2d const& r) {
            return pscalar2d{value_t(std::cos(tp * (r.x - r.y)))};
        });
        auto div = [](grid_field<vec2d, 2> const& q) {
            std::vector<value_t> v;
            for (auto const& d : nabla_contract(q, 4).values())
                v.push_back(value_t(d));
            return v;
        };
        auto const before = div(Eg);
        for (int n = 0; n < 30; ++n)
            maxwell_step(Eg, Bg, dtm, value_t(1.0), 4);
        auto const after = div(Eg);
        value_t kept = 0.0, size = 0.0;
        for (std::size_t i = 0; i < before.size(); ++i) {
            kept = std::max(kept, std::abs(after[i] - before[i]));
            size = std::max(size, std::abs(before[i]));
        }
        CHECK(size > 1.0);
        CHECK(kept < scaled_tol(1.0e-13) * size); // measured 1.0e-15 relative
        staggered_field<vec2d, 2> Es({M, M}, {hm, hm});
        Es.sample(Ef);
        auto Bs = grid_like<pscalar2d>(Es);
        Bs.sample([&](vec2d const& r) {
            return pscalar2d{value_t(std::cos(tp * (r.x - r.y)))};
        });
        auto const d0 = nabla_contract(Es, 2);
        for (int n = 0; n < 30; ++n)
            maxwell_step(Es, Bs, dtm, value_t(1.0));
        auto const d1 = nabla_contract(Es, 2);
        value_t skept = 0.0, ssize = 0.0;
        for (std::size_t lin = 0; lin < Es.size(); ++lin) {
            skept =
                std::max(skept, std::abs(value_t(d1.values()[lin] - d0.values()[lin])));
            ssize = std::max(ssize, std::abs(value_t(d0.values()[lin])));
        }
        CHECK(ssize > 1.0);
        CHECK(skept < scaled_tol(1.0e-13) * ssize); // measured 2.1e-15 relative
    }

    TEST_CASE("ega2d: Maxwell's equations on a grid -- the collocated step is the RK4 "
              "of the grid operators, on any boundary")
    {
        // As in 3D: one collocated step of the transverse electric field against the
        // classical RK4 written with nabla_contract and nabla_wdg on grid fields, on
        // mixed boundaries and unequal spacings -- the same field to rounding. The step
        // zeroes the wall components first, so the reference starts from the field that
        // holds the wall condition.
        using B2 = grid_boundary;
        value_t const c = 2.0, dt = 0.015;
        auto Ef = [](vec2d const& r) {
            return vec2d{std::sin(value_t(2.0) * r.x + r.y),
                         std::cos(r.y - value_t(3.0) * r.x)};
        };
        auto Bf = [](vec2d const& r) {
            return pscalar2d{std::cos(r.x) * std::sin(value_t(2.0) * r.y)};
        };
        using EG = grid_field<vec2d, 2>;
        using BG = grid_field<pscalar2d, 2>;
        for (int order : {2, 4, 6}) {
            for (auto const& bnd : {std::array<B2, 2>{B2::conducting, B2::periodic},
                                    std::array<B2, 2>{B2::periodic, B2::conducting},
                                    std::array<B2, 2>{B2::conducting, B2::conducting}}) {
                EG E({13, 11}, {0.1, 0.13}, {0.2, -0.1}, bnd);
                E.sample(Ef);
                BG B = grid_like<pscalar2d>(E);
                B.sample(Bf);
                hd::ga::detail::maxwell_zero_walls(E);
                hd::ga::detail::maxwell_zero_walls(B);
                auto rate = [&](EG const& e, BG const& b) {
                    EG ke = nabla_contract(b, order);
                    BG kb = nabla_wdg(e, order);
                    for (std::size_t i = 0; i < e.size(); ++i) {
                        ke.values()[i] = (-c * c) * ke.values()[i];
                        kb.values()[i] = value_t(-1.0) * kb.values()[i];
                    }
                    return std::pair{ke, kb};
                };
                auto stage = [&](auto const& k, value_t a) {
                    EG e = E;
                    BG b = B;
                    for (std::size_t i = 0; i < E.size(); ++i) {
                        e.values()[i] = e.values()[i] + a * k.first.values()[i];
                        b.values()[i] = b.values()[i] + a * k.second.values()[i];
                    }
                    return std::pair{e, b};
                };
                auto const k1 = rate(E, B);
                auto const y2 = stage(k1, value_t(0.5) * dt);
                auto const k2 = rate(y2.first, y2.second);
                auto const y3 = stage(k2, value_t(0.5) * dt);
                auto const k3 = rate(y3.first, y3.second);
                auto const y4 = stage(k3, dt);
                auto const k4 = rate(y4.first, y4.second);
                EG Er = E;
                BG Br = B;
                for (std::size_t i = 0; i < E.size(); ++i) {
                    auto sum = [&](auto const& f) {
                        return f(k1) + value_t(2.0) * f(k2) + value_t(2.0) * f(k3) +
                               f(k4);
                    };
                    Er.values()[i] =
                        Er.values()[i] + (dt / value_t(6.0)) * sum([&](auto const& k) {
                                             return k.first.values()[i];
                                         });
                    Br.values()[i] =
                        Br.values()[i] + (dt / value_t(6.0)) * sum([&](auto const& k) {
                                             return k.second.values()[i];
                                         });
                }
                maxwell_step(E, B, dt, c, order);
                value_t worst = 0.0, size = 0.0, moved = 0.0;
                for (std::size_t i = 0; i < E.size(); ++i) {
                    worst = std::max(
                        {worst, value_t(nrm(E.values()[i] - Er.values()[i])),
                         std::abs(value_t(B.values()[i]) - value_t(Br.values()[i]))});
                    size = std::max(size, value_t(nrm(Er.values()[i])));
                    moved = std::max(
                        moved, value_t(nrm(Er.values()[i] - Ef(E.point(E.index_of(i))))));
                }
                CAPTURE(order);
                CHECK(moved > 0.01); // the step moved the field
                CHECK(worst <
                      scaled_tol(1.0e-14) * size); // measured 2026-12-13: <= 1.6e-16
            }
        }
    }

    TEST_CASE("ega2d: Maxwell's equations on a grid -- a source: the charge it deposits "
              "and a forced field at the scheme's order")
    {
        // As in 3D, for the transverse electric field: a step changes nabla . E by
        // exactly -c^2 times the integrator's quadrature of nabla . (mu0 J), and the
        // manufactured solution E = cos(w t) sin(k x) e2, B_z = -(k / w) sin(w t) cos(k
        // x) with mu0 J = (w / c^2 - k^2 / w) sin(w t) sin(k x) e2 is met at each
        // scheme's order. Between conducting walls the step zeroes the wall components
        // of E, B and the current; the reference does the same.
        using B2 = grid_boundary;
        using hd::ga::detail::maxwell_zero_walls;
        value_t const c = 2.0;
        // ---- 1. the charge a time-dependent current deposits, node by node
        value_t const dt = 0.01, om = 7.0;
        auto current = [&](vec2d const& r, value_t t) {
            return vec2d{std::sin(value_t(2.0) * r.x + r.y) * std::cos(om * t),
                         std::cos(r.y - r.x) + std::sin(om * t)};
        };
        auto Ef = [](vec2d const& r) {
            return vec2d{std::sin(r.y), std::cos(value_t(2.0) * r.x)};
        };
        auto Bf = [](vec2d const& r) { return pscalar2d{std::cos(r.x + r.y)}; };
        auto worst_rel = [](auto const& f, auto const& g) {
            value_t d = 0.0, m = 0.0;
            for (std::size_t i = 0; i < f.size(); ++i) {
                d = std::max(d,
                             std::abs(value_t(f.values()[i]) - value_t(g.values()[i])));
                m = std::max(m, std::abs(value_t(g.values()[i])));
            }
            return d / m;
        };
        std::array<B2, 2> const bnd{B2::conducting, B2::periodic};
        {
            grid_field<vec2d, 2> E({13, 11}, {0.1, 0.13}, {0.2, -0.1}, bnd);
            E.sample(Ef);
            auto B = grid_like<pscalar2d>(E);
            B.sample(Bf);
            maxwell_zero_walls(E);
            maxwell_zero_walls(B);
            auto const d0 = nabla_contract(E, 4);
            auto expect = grid_like<scalar2d>(E);
            auto div_J = [&](value_t t) {
                auto J = grid_like<vec2d>(E);
                J.sample([&](vec2d const& r) { return current(r, t); });
                maxwell_zero_walls(J);
                return nabla_contract(J, 4);
            };
            maxwell_workspace2d work;
            auto source = [&](value_t t, grid_field<vec2d, 2>& J) {
                J.sample([&](vec2d const& r) { return current(r, t); });
            };
            for (int n = 0; n < 4; ++n) {
                value_t const t = value_t(n) * dt;
                auto const a = div_J(t), b = div_J(t + value_t(0.5) * dt),
                           d = div_J(t + dt);
                for (std::size_t i = 0; i < E.size(); ++i) {
                    expect.values()[i] =
                        expect.values()[i] -
                        (c * c * dt / value_t(6.0)) *
                            (a.values()[i] + value_t(4.0) * b.values()[i] +
                             d.values()[i]);
                }
                maxwell_step(E, B, dt, c, 4, work, source, t);
            }
            auto change = nabla_contract(E, 4);
            for (std::size_t i = 0; i < E.size(); ++i)
                change.values()[i] = change.values()[i] - d0.values()[i];
            CHECK(worst_rel(change, expect) < scaled_tol(1.0e-13)); // measured 2.0e-15
        }
        {
            staggered_field<vec2d, 2> E({13, 11}, {0.1, 0.13}, {0.2, -0.1}, bnd);
            E.sample(Ef);
            auto B = grid_like<pscalar2d>(E);
            B.sample(Bf);
            maxwell_zero_walls(E);
            maxwell_zero_walls(B);
            auto const d0 = nabla_contract(E, 2);
            auto expect = grid_like<scalar2d>(E);
            auto source = [&](value_t t, staggered_field<vec2d, 2>& J) {
                J.sample([&](vec2d const& r) { return current(r, t); });
            };
            for (int n = 0; n < 4; ++n) {
                value_t const t = value_t(n) * dt;
                auto J = grid_like<vec2d>(E);
                J.sample(
                    [&](vec2d const& r) { return current(r, t + value_t(0.5) * dt); });
                maxwell_zero_walls(J);
                auto const dj = nabla_contract(J, 2);
                for (std::size_t i = 0; i < E.size(); ++i)
                    expect.values()[i] =
                        expect.values()[i] - (c * c * dt) * dj.values()[i];
                maxwell_step(E, B, dt, c, 2, 2, source, t);
            }
            auto change = nabla_contract(E, 2);
            for (std::size_t i = 0; i < E.size(); ++i)
                change.values()[i] = change.values()[i] - d0.values()[i];
            CHECK(worst_rel(change, expect) < scaled_tol(1.0e-13)); // measured 3.3e-15
        }

        // ---- 2. the forced field at the scheme's order
        value_t const k = value_t(2.0) * pi, w = value_t(1.3) * c * k;
        value_t const T = value_t(2.0) * pi / w;
        auto Ex = [&](vec2d const& r, value_t t) {
            return vec2d{0.0, std::cos(w * t) * std::sin(k * r.x)};
        };
        auto Bx = [&](vec2d const& r, value_t t) {
            return pscalar2d{-(k / w) * std::sin(w * t) * std::cos(k * r.x)};
        };
        auto Jx = [&](vec2d const& r, value_t t) {
            return vec2d{0.0,
                         (w / (c * c) - k * k / w) * std::sin(w * t) * std::sin(k * r.x)};
        };
        auto run = [&](std::size_t N, bool staggered) {
            value_t const h = value_t(1.0) / value_t(N);
            int const steps = int(std::ceil(T / (value_t(0.5) * h / c)));
            value_t const st = T / value_t(steps);
            auto err = [&](auto const& E, auto const& B) {
                auto Ee = grid_like<vec2d>(E);
                Ee.sample([&](vec2d const& r) { return Ex(r, T); });
                auto Be = grid_like<pscalar2d>(E);
                Be.sample([&](vec2d const& r) { return Bx(r, T); });
                value_t d = 0.0;
                for (std::size_t i = 0; i < E.size(); ++i) {
                    d = std::max(
                        {d, value_t(nrm(E.values()[i] - Ee.values()[i])),
                         c * std::abs(value_t(B.values()[i]) - value_t(Be.values()[i]))});
                }
                return d;
            };
            if (!staggered) {
                grid_field<vec2d, 2> E({N, 6}, {h, value_t(1.0 / 6.0)});
                E.sample([&](vec2d const& r) { return Ex(r, 0.0); });
                auto B = grid_like<pscalar2d>(E);
                B.sample([&](vec2d const& r) { return Bx(r, 0.0); });
                maxwell_workspace2d work;
                auto source = [&](value_t t, grid_field<vec2d, 2>& J) {
                    J.sample([&](vec2d const& r) { return Jx(r, t); });
                };
                for (int s = 0; s < steps; ++s)
                    maxwell_step(E, B, st, c, 4, work, source, value_t(s) * st);
                return err(E, B);
            }
            staggered_field<vec2d, 2> E({N, 6}, {h, value_t(1.0 / 6.0)});
            E.sample([&](vec2d const& r) { return Ex(r, 0.0); });
            auto B = grid_like<pscalar2d>(E);
            B.sample([&](vec2d const& r) { return Bx(r, 0.0); });
            auto source = [&](value_t t, staggered_field<vec2d, 2>& J) {
                J.sample([&](vec2d const& r) { return Jx(r, t); });
            };
            for (int s = 0; s < steps; ++s)
                maxwell_step(E, B, st, c, 2, 2, source, value_t(s) * st);
            return err(E, B);
        };
        // measured 2026-12-13 at N = 16 / 32: collocated 2.3e-3 / 1.4e-4 (order 3.97),
        // leapfrog 8.0e-3 / 2.1e-3 (1.96)
        for (auto const& [staggered, expect, bound] :
             {std::tuple{false, 4.0, 5.0e-3}, std::tuple{true, 2.0, 2.0e-2}}) {
            CAPTURE(staggered);
            value_t const e16 = run(16, staggered);
            CHECK(e16 < value_t(bound));
            if constexpr (value_t_is_double) {
                CHECK(std::abs(std::log2(e16 / run(32, staggered)) - expect) < 0.25);
            }
        }
    }

    TEST_CASE("ega2d: Maxwell's equations on a grid -- conducting walls are the periodic "
              "scheme on the domain doubled by the image")
    {
        // As in 3D, for the transverse electric field between walls normal to x (y
        // periodic): across a wall e1 keeps its sign, e2 changes it, e12 keeps it -- so
        // on the wall E_y = 0 and B_z is free. A step on the walled grid gives what the
        // periodic grid of twice the length gives for the field extended by the image.
        using B2 = grid_boundary;
        std::uint64_t seed = 2026121302u;
        auto draw = [&seed] {
            seed = seed * 6364136223846793005u + 1442695040888963407u;
            return value_t(double(seed >> 11) * 0x1.0p-53 * 2.0 - 1.0);
        };
        std::size_t const nx = 10, ny = 8;
        value_t const h = 0.1, c = 2.0, dt = 0.01;
        std::array<B2, 2> const walls{B2::conducting, B2::periodic};
        std::array<std::size_t, 2> const nd{2 * (nx - 1), ny};
        std::ptrdiff_t const n = std::ptrdiff_t(nx);
        // (the axis's node count is `len`, not `n`: GCC's -Wshadow counts a lambda's
        // parameter as shadowing the enclosing `n`, captured or not)
        auto fold = [](std::ptrdiff_t i, std::ptrdiff_t len, bool half) {
            std::ptrdiff_t const P = 2 * (len - 1);
            if (!half)
                return (i <= len - 1) ? std::pair{i, false} : std::pair{P - i, true};
            return (i <= len - 2) ? std::pair{i, false} : std::pair{P - i - 1, true};
        };
        auto mirror_into = [&](auto const& A, auto& M, bool staggered) {
            using T = std::remove_cvref_t<decltype(A.values()[0])>;
            using G = hd::ga::detail::grid_blades<T>;
            for (std::size_t lin = 0; lin < M.size(); ++lin) {
                auto idx = M.index_of(lin);
                T v{};
                for (std::size_t q = 0; q < G::axes.size(); ++q) {
                    unsigned const ax = G::axes[q];
                    auto const [ii, flipped] = fold(idx[0], n, staggered && (ax & 1u));
                    auto ia = idx;
                    ia[0] = ii;
                    value_t const sign = (flipped && !(ax & 1u)) ? -1.0 : 1.0;
                    G::set(v, q, sign * G::get(A(ia), q));
                }
                M.values()[lin] = v;
            }
        };
        auto worst_on_A = [](auto const& A, auto const& M, bool staggered) {
            using T = std::remove_cvref_t<decltype(A.values()[0])>;
            using G = hd::ga::detail::grid_blades<T>;
            value_t d = 0.0, size = 0.0;
            for (std::size_t lin = 0; lin < A.size(); ++lin) {
                auto const idx = A.index_of(lin);
                for (std::size_t q = 0; q < G::axes.size(); ++q) {
                    if (staggered && !A.holds(idx, G::axes[q])) continue;
                    value_t const a = G::get(A.values()[lin], q);
                    d = std::max(d, std::abs(a - G::get(M(idx), q)));
                    size = std::max(size, std::abs(a));
                }
            }
            return d / size;
        };
        value_t worst = 0.0;
        for (int order : {2, 4}) {
            grid_field<vec2d, 2> E({nx, ny}, {h, h}, {}, walls);
            E.sample([&](vec2d const&) { return vec2d{draw(), draw()}; });
            auto B = grid_like<pscalar2d>(E);
            B.sample([&](vec2d const&) { return pscalar2d{draw()}; });
            hd::ga::detail::maxwell_zero_walls(E);
            grid_field<vec2d, 2> Em(nd, {h, h});
            auto Bm = grid_like<pscalar2d>(Em);
            mirror_into(E, Em, false);
            mirror_into(B, Bm, false);
            worst = std::max(worst, worst_on_A(grid_derivative(E, 0, 1, order),
                                               grid_derivative(Em, 0, 1, order), false));
            maxwell_workspace2d work, work_m;
            for (int s = 0; s < 6; ++s) {
                maxwell_step(E, B, dt, c, order, work);
                maxwell_step(Em, Bm, dt, c, order, work_m);
            }
            worst = std::max({worst, worst_on_A(E, Em, false), worst_on_A(B, Bm, false)});
            for (std::size_t j = 0; j < ny; ++j) { // E_y on both walls, to the bit
                CHECK(E(0, j).y == 0.0);
                CHECK(E(nx - 1, j).y == 0.0);
            }

            staggered_field<vec2d, 2> sE({nx, ny}, {h, h}, {}, walls);
            sE.sample([&](vec2d const&) { return vec2d{draw(), draw()}; });
            auto sB = grid_like<pscalar2d>(sE);
            sB.sample([&](vec2d const&) { return pscalar2d{draw()}; });
            hd::ga::detail::maxwell_zero_walls(sE);
            staggered_field<vec2d, 2> sEm(nd, {h, h});
            auto sBm = grid_like<pscalar2d>(sEm);
            mirror_into(sE, sEm, true);
            mirror_into(sB, sBm, true);
            for (int s = 0; s < 6; ++s) {
                maxwell_step(sE, sB, dt, c, order, order);
                maxwell_step(sEm, sBm, dt, c, order, order);
            }
            worst =
                std::max({worst, worst_on_A(sE, sEm, true), worst_on_A(sB, sBm, true),
                          worst_on_A(to_nodes(sE, order), to_nodes(sEm, order), false)});
            for (std::size_t j = 0; j < ny; ++j) {
                CHECK(sE(0, j).y == 0.0);
                CHECK(sE(nx - 1, j).y == 0.0);
            }
        }
        CHECK(worst < scaled_tol(1.0e-13)); // measured 2026-12-13: 4.9e-16
    }

    TEST_CASE("ega2d calculus: polar example 6 - the Green's function")
    {
        fmt::println("ega2d calculus: polar example 6 - the Green's function");
        using namespace polar_example;

        value_t const fd_tol = per_precision(1.0e-6, 1.0e-3);
        double const quad_tol = per_precision(1.0e-7, 1.0e-4);
        mvec2d_e const J = core_density();

        // G = x^{-1} / (2 pi): along x, of length 1 / (2 pi |x|), and the gradient of
        // the potential kernel ln|x| / (2 pi)
        vec2d const x0{0.7, 0.2};
        CHECK(std::abs(nrm(green(x0)) - 1 / (value_t(2.0 * pi) * nrm(x0))) <
              scaled_tol(1.0e-15));
        CHECK(std::abs(value_t(wdg(green(x0), x0))) < scaled_tol(1.0e-15));
        auto ln_r = [](vec2d const& x) { return scalar2d(std::log(nrm(x))); };
        CHECK(nrm(nabla_wdg(ln_r, x0) / value_t(2.0 * pi) - green(x0)) < fd_tol);

        // nabla G = delta: zero away from the origin, and a boundary sum of 1 around
        // every region that contains the origin, 0 around every other one
        for (vec2d const& p : {vec2d{0.7, 0.2}, vec2d{-1.5, 2.0}}) {
            auto const N = nabla(green, p);
            CHECK(std::abs(value_t(gr0(N))) < fd_tol);
            CHECK(std::abs(value_t(gr2(N))) < fd_tol);
        }
        for (value_t const R : {value_t(0.5), value_t(2.0)}) {
            auto const B = circle_sum(green, R, 20000);
            CHECK(std::abs(B[0] - 1.0) < quad_tol);
            CHECK(std::abs(B[1]) < quad_tol);
        }
        auto const B_in = rectangle_sum(green, value_t(-0.3), value_t(1.1), value_t(-0.6),
                                        value_t(0.4), 20000);
        auto const B_out = rectangle_sum(green, value_t(0.4), value_t(1.6), value_t(0.2),
                                         value_t(1.3), 20000);
        CHECK(std::abs(B_in[0] - 1.0) < quad_tol);
        CHECK(std::abs(B_in[1]) < quad_tol);
        CHECK(std::abs(B_out[0]) < quad_tol);
        CHECK(std::abs(B_out[1]) < quad_tol);
        fmt::println(
            "    oint n G ds: square containing O {:.7f}, square beside O {:.1e}",
            B_in[0], B_out[0]);

        // any distribution: v(x) = int G(x - x') J(x') dA'; on the polar grid about the
        // origin it reproduces the closed form outside to the quadrature's accuracy,
        // inside only to ~1e-3, since the kernel is singular at x' = x
        for (value_t const r : {value_t(1.5), value_t(0.5)}) {
            vec2d const x = position(r, value_t(0.7));
            vec2d const v = core_field(x);
            auto const L = core_superposition(x, true, 800);
            double const q_tol = (r > core_radius()) ? 1.0e-5 : 2.0e-3;
            CHECK(std::abs(L[0] - double(v.x)) < q_tol);
            CHECK(std::abs(L[1] - double(v.y)) < q_tol);
            fmt::println("    r = {}: closed form {}, kernel left ({:.5f}, {:.5f})",
                         double(r), v, L[0], L[1]);
        }
        // inside, a polar grid centred on x removes the singular point: its area element
        // rho drho dphi cancels the kernel's 1/rho (63 x 63 nodes; an odd count, so the
        // two halves of the grid do not cancel by symmetry)
        {
            vec2d const x = position(value_t(0.5), value_t(0.7));
            vec2d const v = core_field(x);
            auto const C = centered_superposition(x, 63);
            double const dev =
                std::max(std::abs(C[0] - double(v.x)), std::abs(C[1] - double(v.y)));
            CHECK(dev < per_precision(1.0e-12, 1.0e-6));
            fmt::println(
                "    r = 0.5: grid centred on x ({:.5f}, {:.5f}), deviation {:.1e}", C[0],
                C[1], dev);
        }

        // the order matters: e12 anticommutes with vectors, so J G = G rev(J), and the
        // kernel on the right computes the field of the reversed vortex s0 - w0 e12
        vec2d const g{0.51, 0.43};
        CHECK(is_close(vec2d(J * g), vec2d(g * rev(J))));
        vec2d const x = position(value_t(1.5), value_t(0.7));
        auto const R = core_superposition(x, false, 800);
        vec2d const reversed = vec2d(value_t(0.5) * inv(x) * rev(J));
        CHECK(std::abs(R[0] - double(reversed.x)) < 1.0e-5);
        CHECK(std::abs(R[1] - double(reversed.y)) < 1.0e-5);
        CHECK(std::abs(R[0] - double(core_field(x).x)) > 0.5); // not the field
        fmt::println("    r = 1.5: kernel right ({:.5f}, {:.5f}), the reversed vortex {}",
                     R[0], R[1], reversed);

        // the Green's-function figure (c): one cell at x' = (0.4, 0.3) seen from
        // x = (1.6, 1.1); the inverse, and the contribution with the kernel on either
        // side, turned by +-63.43 deg
        vec2d const xp{0.4, 0.3}, xc{1.6, 1.1};
        vec2d const di = inv(xc - xp);
        vec2d const left = vec2d(di * J), right = vec2d(J * di);
        CHECK(std::abs(nrm(di) - value_t(0.6934)) < value_t(1.0e-4));
        CHECK(std::abs(nrm(left) - std::sqrt(value_t(5.0)) * nrm(di)) <
              scaled_tol(1.0e-14));
        CHECK(std::abs(to_deg(left) - to_deg(di) - 63.43) < 0.01);
        CHECK(std::abs(to_deg(right) - to_deg(di) + 63.43) < 0.01);
        fmt::println("    Green's-function figure (c): (x - x')^-1 {:.4f} at {:.2f} deg, "
                     "G J {:.4f} at {:.2f} deg, J G at {:.2f} deg",
                     double(nrm(di)), to_deg(di), double(nrm(left)), to_deg(left),
                     to_deg(right));
    }


    TEST_CASE("ega2d calculus: the second derivatives and the product rules")
    {
        fmt::println("ega2d calculus: the second derivatives and the product rules");
        using namespace polynomial_fields;

        // ga_docu.pdf, "Identities": the outer derivative twice and the inner derivative
        // twice are zero, and the rules for the derivative of a product, written with the
        // library's right contraction. With A, B vector fields, C a bivector field and
        // (A . nabla) = sum_i A_i d_i,
        //
        //     nabla . (C >> A) = -(nabla_^ A) . C - A . (nabla_>> C)
        //     nabla_^ (A . B)  = (A . nabla) B + (B . nabla) A
        //                          - (nabla_^ A) >> B - (nabla_^ B) >> A
        //     nabla_>> (A ^ B) = B (nabla . A) - A (nabla . B)
        //                          + (A . nabla) B - (B . nabla) A
        //
        // nabla_>> is nabla_contract(), for a vector field also nabla . A, and nabla_^ is
        // nabla_wdg(). The fields are polynomials the scheme differentiates exactly.
        vec2d const x0{0.7, -0.4};
        value_t const h = coarse;
        double const tol = scaled_tol(1.0e-13);

        draws draw{0x2d01u};
        cubic<2> const c0(draw), c1(draw), c2(draw), c3(draw);
        auto phi = [&](vec2d const& r) { return scalar2d(c0({r.x, r.y})); };
        auto V = [&](vec2d const& r) { return vec2d{c1({r.x, r.y}), c2({r.x, r.y})}; };
        auto P = [&](vec2d const& r) { return pscalar2d(c3({r.x, r.y})); };

        // measured 0 and 2.2e-16, beside first derivatives of about 1
        auto grad = [&](vec2d const& r) { return nabla_wdg<4>(phi, r, h); };
        auto turned = [&](vec2d const& r) { return nabla_contract<4>(P, r, h); };
        CHECK(std::abs(double(value_t(nabla_wdg<4>(grad, x0, h)))) < tol);
        CHECK(std::abs(double(value_t(nabla_contract<4>(turned, x0, h)))) < tol);
        CHECK(std::abs(double(value_t(nabla_wdg<4>(V, x0, h)))) > 0.1);
        CHECK(std::abs(double(value_t(nabla_contract<4>(V, x0, h)))) > 0.1);

        polynomial<2> const p0(draw), p1(draw), p2(draw), p3(draw), p4(draw);
        auto A = [&](vec2d const& r) { return vec2d{p0({r.x, r.y}), p1({r.x, r.y})}; };
        auto B = [&](vec2d const& r) { return vec2d{p2({r.x, r.y}), p3({r.x, r.y})}; };
        auto C = [&](vec2d const& r) { return pscalar2d(p4({r.x, r.y})); };
        auto along = [&](vec2d const& a, auto const& f) {
            return a.x * d1([&](value_t s) { return f(x0 + s * e1_2d); }) +
                   a.y * d1([&](value_t s) { return f(x0 + s * e2_2d); });
        };
        vec2d const a = A(x0), b = B(x0);
        value_t const div_A = value_t(nabla_contract<4>(A, x0, h));
        value_t const div_B = value_t(nabla_contract<4>(B, x0, h));
        pscalar2d const wdg_A = nabla_wdg<4>(A, x0, h), wdg_B = nabla_wdg<4>(B, x0, h);
        {
            double const left = double(value_t(
                nabla_contract<4>([&](vec2d const& r) { return C(r) >> A(r); }, x0, h)));
            double const first = double(value_t(dot(wdg_A, C(x0))));
            double const second = double(value_t(dot(a, nabla_contract<4>(C, x0, h))));
            CHECK(std::abs(left - (-first - second)) < tol);
            CHECK(std::abs(left - (first - second)) > 0.1); // the sign of the first term
        }
        {
            vec2d const left =
                nabla_wdg<4>([&](vec2d const& r) { return dot(A(r), B(r)); }, x0, h);
            vec2d const both = along(a, B) + along(b, A);
            CHECK(gap(left, both - (wdg_A >> b) - (wdg_B >> a)) < tol);
            CHECK(gap(left, both + (wdg_A >> b) + (wdg_B >> a)) > 0.1);
        }
        {
            vec2d const left =
                nabla_contract<4>([&](vec2d const& r) { return wdg(A(r), B(r)); }, x0, h);
            vec2d const outer = div_A * b - div_B * a;
            CHECK(gap(left, outer + along(a, B) - along(b, A)) < tol);
            CHECK(gap(left, outer - along(a, B) + along(b, A)) > 0.1);
        }

        // ln|r| solves Laplace's equation away from the origin, |r| does not: its
        // laplacian is 1/|r|. Measured 3.1e-11 (float 2.6e-3 at the larger step)
        value_t const hl = per_precision(4.0e-3, 5.0e-2);
        auto lap = [&](auto const& f) {
            return double(value_t(gr0(mvec2d(laplacian<6>(f, x0, hl)))));
        };
        auto ln_r = [](vec2d const& r) { return scalar2d(std::log(nrm(r))); };
        auto abs_r = [](vec2d const& r) { return scalar2d(nrm(r)); };
        double const lap_tol = per_precision(1.0e-9, 2.0e-2);
        CHECK(std::abs(lap(ln_r)) < lap_tol);
        CHECK(std::abs(lap(abs_r) - 1.0 / double(nrm(x0))) < lap_tol);
    }

    TEST_CASE("ega2d calculus: polar example 1 - the reciprocal frame by the duals")
    {
        fmt::println("ega2d calculus: polar example 1 - the reciprocal frame by the "
                     "duals");
        using polynomial_fields::gap;

        // with a1 ^ a2 = A e12, a^1 = l_dual(a2) / A is a2 turned by -90 degrees and a^2
        // = r_dual(a1) / A is a1 turned by +90, each divided by the area
        double const tol = scaled_tol(1.0e-15);
        vec2d const a1{0.8, 0.3}, a2{-0.2, 1.1};
        pscalar2d const plane = wdg(a1, a2);
        value_t const area = value_t(plane);
        auto const rec = reciprocal_frame(a1, a2);
        CHECK(gap(rec[0], l_dual(a2) / area) <= tol);
        CHECK(gap(rec[1], r_dual(a1) / area) <= tol);
        CHECK(gap(rec[0], r_dual(a2) / area) > 1.0); // the other dual turns the other way
        // e12 anticommutes with every vector: the inverse on the left gives -a^1
        CHECK(gap(a2 * inv(plane), rec[0]) <= tol);
        CHECK(gap(inv(plane) * a2, -rec[0]) <= tol);

        // the outflow and the circulation of A = x (e1 + e2) edge by edge around the unit
        // cell: with the outward normal n and the counterclockwise tangent t = r_dual(n),
        // n A = n . A + (t . A) e12. The field is linear, so an edge's midpoint gives its
        // integral. From the bottom edge on: the outflow -1/2, 1, 1/2, 0, the circulation
        // 1/2, 1, -1/2, 0; in total 1 + e12 = nabla A
        auto shear = [](vec2d const& r) { return vec2d{r.x, r.x}; };
        struct edge {
            vec2d mid, normal;
            value_t outflow, circulation;
        };
        std::array<edge, 4> const edges{edge{{0.5, 0.0}, {0.0, -1.0}, -0.5, 0.5},
                                        edge{{1.0, 0.5}, {1.0, 0.0}, 1.0, 1.0},
                                        edge{{0.5, 1.0}, {0.0, 1.0}, 0.5, -0.5},
                                        edge{{0.0, 0.5}, {-1.0, 0.0}, 0.0, 0.0}};
        mvec2d_e total{};
        for (auto const& s : edges) {
            vec2d const v = shear(s.mid);
            mvec2d_e const nv = s.normal * v;
            CHECK(value_t(gr0(nv)) == s.outflow);
            CHECK(value_t(gr2(nv)) == s.circulation);
            CHECK(value_t(dot(r_dual(s.normal), v)) == s.circulation);
            total = total + nv;
        }
        CHECK(total == mvec2d_e(scalar2d(1.0), pscalar2d(1.0)));
        CHECK(gap(nabla(shear, vec2d{0.5, 0.5}), mvec2d(total)) <
              per_precision(1.0e-9, 1.0e-3));
    }

    TEST_CASE("ega2d calculus: polar example 3 - polar components returned as they are")
    {
        fmt::println(
            "ega2d calculus: polar example 3 - polar components returned as they "
            "are");
        using namespace polar_example;

        // a callable that returns the POLAR components (r^2, r) compiles, and nabla
        // differentiates the vector with these components on the fixed basis. At 30
        // degrees and r = 0.5, 1, 2 that is 1.366 + 0.366 e12, 2.232 - 0.134 e12 (quoted
        // in the document) and 3.964 - 1.134 e12, where the field itself has 3r + 3r e12
        value_t const fd_tol = per_precision(5.0e-4, 1.0e-3); // the quoted digits
        auto components = [](vec2d const& x) {
            value_t const r = nrm(x);
            return vec2d{r * r, r};
        };
        struct row {
            value_t r, scalar, plane;
        };
        for (auto const& p :
             {row{0.5, 1.366, 0.366}, row{1.0, 2.232, -0.134}, row{2.0, 3.964, -1.134}}) {
            auto const N = nabla(components, position(p.r, from_deg(30.0)));
            CHECK(std::abs(value_t(gr0(N)) - p.scalar) < fd_tol);
            CHECK(std::abs(value_t(gr2(N)) - p.plane) < fd_tol);
        }
    }

    TEST_CASE("ega2d calculus: polar example 4 - the outer field by its totals, and the "
              "core's edge")
    {
        fmt::println("ega2d calculus: polar example 4 - the outer field by its totals, "
                     "and the core's edge");
        using namespace polar_example;
        using polynomial_fields::gap;

        // outside the core the field knows only the total source S = pi r0^2 s0 and the
        // total vorticity W = pi r0^2 w0 (the document's Gamma), its circulation:
        //
        //     v = 1 / (2 pi) x^{-1} (S + W e12)
        //
        double const tol = scaled_tol(1.0e-14);
        mvec2d_e const J = core_density();
        value_t const area = value_t(pi) * core_radius() * core_radius();
        mvec2d_e const totals = area * J;
        mvec2d_e const reversed = rev(totals);
        auto by_totals = [](vec2d const& x, mvec2d_e const& T) {
            return vec2d((value_t(1.0) / value_t(2.0 * pi)) * inv(x) * T);
        };
        for (value_t const d : {value_t(20.0), value_t(130.0), value_t(290.0)}) {
            vec2d const x = position(1.7, from_deg(d));
            CHECK(gap(core_field(x), by_totals(x, totals)) < tol); // measured 1.1e-16
            CHECK(gap(core_field(x), by_totals(x, reversed)) > 0.1);
            // n v is the same all around the circle: the totals over its length
            mvec2d_e const nv = (x / nrm(x)) * core_field(x);
            CHECK(gap(value_t(2.0 * pi) * nrm(x) * nv, totals) < value_t(10.0) * tol);
        }

        // on the core's edge the samples straddle the jump of nabla v: along the radius
        // one of the two lies outside, and nabla returns the blend 0.50 + 1.00 e12
        auto const N = nabla(core_field, vec2d{1.0, 0.0});
        value_t const blend = per_precision(1.0e-4, 5.0e-2);
        CHECK(std::abs(value_t(gr0(N)) - value_t(0.5)) < blend);
        CHECK(std::abs(value_t(gr2(N)) - value_t(1.0)) < blend);
    }

    TEST_CASE("Vec2d: reciprocal_frame")
    {
        fmt::println("Vec2d: reciprocal_frame");

        auto a1 = vec2d{1.0, 0.0};
        auto a2 = vec2d{1.0, 2.0}; // skewed
        auto r = reciprocal_frame(a1, a2);
        vec2d const a[2] = {a1, a2};
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < 2; ++j) {
                CHECK(std::abs(value_t(dot(r[i], a[j])) - (i == j ? 1.0 : 0.0)) < eps);
            }
        }
        // for an orthonormal frame the reciprocal is the frame itself
        auto ro = reciprocal_frame(e1_2d, e2_2d);
        CHECK(is_close(ro[0], e1_2d));
        CHECK(is_close(ro[1], e2_2d));
        // from the metric of the skewed frame, and b^i = b_i / (b_i . b_i) = inv(b_i) for
        // an orthogonal one
        foundations::reciprocal_by_metric(
            std::array{a1, a2}, r, scaled_tol(1.0e-14),
            [](auto const& u, auto const& v) { return value_t(dot(u, v)); });
        vec2d const b1{1.5, 2.0}, b2{-0.8, 0.6};
        auto rb = reciprocal_frame(b1, b2);
        CHECK(is_close(rb[0], b1 / value_t(dot(b1, b1))));
        CHECK(is_close(rb[1], b2 / value_t(dot(b2, b2))));
        CHECK(is_close(rb[0], inv(b1)));
        CHECK(is_close(rb[1], inv(b2)));
        CHECK_THROWS_AS(reciprocal_frame(e1_2d, value_t(2.0) * e1_2d),
                        std::invalid_argument);
    }

    TEST_CASE("MVec2d: +/- closure over every type pair")
    {
        fmt::println("MVec2d: +/- closure over every type pair");

        // Every pair of ega2d types must add and subtract, and the result must
        // equal the same sum carried out in the full multivector. The operators
        // themselves keep the NARROWEST type that holds the grade union; widening
        // here is only so one reference expression can check them all.

        auto const Scalar2d_ = scalar2d(2.0);
        auto const Vec2d_ = vec2d(3.0, -4.0);
        auto const PScalar2d_ = pscalar2d(-5.0);
        auto const MVec2d_E_ = mvec2d_e(scalar2d(1.5), pscalar2d(2.5));
        auto const MVec2d_ = mvec2d(scalar2d(0.5), vec2d(1.0, 2.0), pscalar2d(3.0));

        CHECK(mvec2d(Scalar2d_ + Scalar2d_) == mvec2d(Scalar2d_) + mvec2d(Scalar2d_));
        CHECK(mvec2d(Scalar2d_ - Scalar2d_) == mvec2d(Scalar2d_) - mvec2d(Scalar2d_));
        CHECK(mvec2d(Scalar2d_ + Vec2d_) == mvec2d(Scalar2d_) + mvec2d(Vec2d_));
        CHECK(mvec2d(Scalar2d_ - Vec2d_) == mvec2d(Scalar2d_) - mvec2d(Vec2d_));
        CHECK(mvec2d(Scalar2d_ + PScalar2d_) == mvec2d(Scalar2d_) + mvec2d(PScalar2d_));
        CHECK(mvec2d(Scalar2d_ - PScalar2d_) == mvec2d(Scalar2d_) - mvec2d(PScalar2d_));
        CHECK(mvec2d(Scalar2d_ + MVec2d_E_) == mvec2d(Scalar2d_) + mvec2d(MVec2d_E_));
        CHECK(mvec2d(Scalar2d_ - MVec2d_E_) == mvec2d(Scalar2d_) - mvec2d(MVec2d_E_));
        CHECK(mvec2d(Scalar2d_ + MVec2d_) == mvec2d(Scalar2d_) + mvec2d(MVec2d_));
        CHECK(mvec2d(Scalar2d_ - MVec2d_) == mvec2d(Scalar2d_) - mvec2d(MVec2d_));
        CHECK(mvec2d(Vec2d_ + Scalar2d_) == mvec2d(Vec2d_) + mvec2d(Scalar2d_));
        CHECK(mvec2d(Vec2d_ - Scalar2d_) == mvec2d(Vec2d_) - mvec2d(Scalar2d_));
        CHECK(mvec2d(Vec2d_ + Vec2d_) == mvec2d(Vec2d_) + mvec2d(Vec2d_));
        CHECK(mvec2d(Vec2d_ - Vec2d_) == mvec2d(Vec2d_) - mvec2d(Vec2d_));
        CHECK(mvec2d(Vec2d_ + PScalar2d_) == mvec2d(Vec2d_) + mvec2d(PScalar2d_));
        CHECK(mvec2d(Vec2d_ - PScalar2d_) == mvec2d(Vec2d_) - mvec2d(PScalar2d_));
        CHECK(mvec2d(Vec2d_ + MVec2d_E_) == mvec2d(Vec2d_) + mvec2d(MVec2d_E_));
        CHECK(mvec2d(Vec2d_ - MVec2d_E_) == mvec2d(Vec2d_) - mvec2d(MVec2d_E_));
        CHECK(mvec2d(Vec2d_ + MVec2d_) == mvec2d(Vec2d_) + mvec2d(MVec2d_));
        CHECK(mvec2d(Vec2d_ - MVec2d_) == mvec2d(Vec2d_) - mvec2d(MVec2d_));
        CHECK(mvec2d(PScalar2d_ + Scalar2d_) == mvec2d(PScalar2d_) + mvec2d(Scalar2d_));
        CHECK(mvec2d(PScalar2d_ - Scalar2d_) == mvec2d(PScalar2d_) - mvec2d(Scalar2d_));
        CHECK(mvec2d(PScalar2d_ + Vec2d_) == mvec2d(PScalar2d_) + mvec2d(Vec2d_));
        CHECK(mvec2d(PScalar2d_ - Vec2d_) == mvec2d(PScalar2d_) - mvec2d(Vec2d_));
        CHECK(mvec2d(PScalar2d_ + PScalar2d_) == mvec2d(PScalar2d_) + mvec2d(PScalar2d_));
        CHECK(mvec2d(PScalar2d_ - PScalar2d_) == mvec2d(PScalar2d_) - mvec2d(PScalar2d_));
        CHECK(mvec2d(PScalar2d_ + MVec2d_E_) == mvec2d(PScalar2d_) + mvec2d(MVec2d_E_));
        CHECK(mvec2d(PScalar2d_ - MVec2d_E_) == mvec2d(PScalar2d_) - mvec2d(MVec2d_E_));
        CHECK(mvec2d(PScalar2d_ + MVec2d_) == mvec2d(PScalar2d_) + mvec2d(MVec2d_));
        CHECK(mvec2d(PScalar2d_ - MVec2d_) == mvec2d(PScalar2d_) - mvec2d(MVec2d_));
        CHECK(mvec2d(MVec2d_E_ + Scalar2d_) == mvec2d(MVec2d_E_) + mvec2d(Scalar2d_));
        CHECK(mvec2d(MVec2d_E_ - Scalar2d_) == mvec2d(MVec2d_E_) - mvec2d(Scalar2d_));
        CHECK(mvec2d(MVec2d_E_ + Vec2d_) == mvec2d(MVec2d_E_) + mvec2d(Vec2d_));
        CHECK(mvec2d(MVec2d_E_ - Vec2d_) == mvec2d(MVec2d_E_) - mvec2d(Vec2d_));
        CHECK(mvec2d(MVec2d_E_ + PScalar2d_) == mvec2d(MVec2d_E_) + mvec2d(PScalar2d_));
        CHECK(mvec2d(MVec2d_E_ - PScalar2d_) == mvec2d(MVec2d_E_) - mvec2d(PScalar2d_));
        CHECK(mvec2d(MVec2d_E_ + MVec2d_E_) == mvec2d(MVec2d_E_) + mvec2d(MVec2d_E_));
        CHECK(mvec2d(MVec2d_E_ - MVec2d_E_) == mvec2d(MVec2d_E_) - mvec2d(MVec2d_E_));
        CHECK(mvec2d(MVec2d_E_ + MVec2d_) == mvec2d(MVec2d_E_) + mvec2d(MVec2d_));
        CHECK(mvec2d(MVec2d_E_ - MVec2d_) == mvec2d(MVec2d_E_) - mvec2d(MVec2d_));
        CHECK(mvec2d(MVec2d_ + Scalar2d_) == mvec2d(MVec2d_) + mvec2d(Scalar2d_));
        CHECK(mvec2d(MVec2d_ - Scalar2d_) == mvec2d(MVec2d_) - mvec2d(Scalar2d_));
        CHECK(mvec2d(MVec2d_ + Vec2d_) == mvec2d(MVec2d_) + mvec2d(Vec2d_));
        CHECK(mvec2d(MVec2d_ - Vec2d_) == mvec2d(MVec2d_) - mvec2d(Vec2d_));
        CHECK(mvec2d(MVec2d_ + PScalar2d_) == mvec2d(MVec2d_) + mvec2d(PScalar2d_));
        CHECK(mvec2d(MVec2d_ - PScalar2d_) == mvec2d(MVec2d_) - mvec2d(PScalar2d_));
        CHECK(mvec2d(MVec2d_ + MVec2d_E_) == mvec2d(MVec2d_) + mvec2d(MVec2d_E_));
        CHECK(mvec2d(MVec2d_ - MVec2d_E_) == mvec2d(MVec2d_) - mvec2d(MVec2d_E_));
        CHECK(mvec2d(MVec2d_ + MVec2d_) == mvec2d(MVec2d_) + mvec2d(MVec2d_));
        CHECK(mvec2d(MVec2d_ - MVec2d_) == mvec2d(MVec2d_) - mvec2d(MVec2d_));
    }

    TEST_CASE("ega2d: the comparison contract")
    {
        fmt::println("ega2d: the comparison contract");

        // operator== is RELATIVE: safe_epsilon measured against the larger operand,
        // with a floor of 1. eps is 5 ulp(1), so the budget is 5 to 10 ulps of the
        // operand depending on its position in its binade -- constant in relative terms
        // at every magnitude, which an absolute tolerance cannot be: that one is 5 ulps
        // at magnitude 1 and stricter than the float grid itself above ~1e3.
        auto const ulp = [](value_t m) { return std::nextafter(m, value_t(1e30)) - m; };

        for (value_t const m : {1.0, 1.0e3, 1.0e6, 6.371e6}) {
            auto const u = ulp(m);
            CHECK(vec2d{m, m} == vec2d{m + u, m});       // 1 ulp: inside
            CHECK(vec2d{m, m} == vec2d{m + 4 * u, m});   // 4 ulps: inside
            CHECK(vec2d{m, m} != vec2d{m + 100 * u, m}); // 100 ulps: outside
        }

        // below unit scale the floor takes over, so the window stays absolute there --
        // a component that should vanish is compared against the tolerance itself
        CHECK(vec2d{1.0e-9, 1.0e-9} == vec2d{1.0e-9 + scaled_tol(5.0e-16), 1.0e-9});
        CHECK(vec2d{1.0e-9, 1.0e-9} != vec2d{1.0e-9 + scaled_tol(1.0e-13), 1.0e-9});
    }

    ////////////////////////////////////////////////////////////////////////////////
    // projection / reflection contract
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("ega2d: the projection contract")
    {
        fmt::println("ega2d: the projection contract");

        // In a non-degenerate metric the target's scale is removed by inv(), so these
        // properties hold for free -- which is the reason there was nothing to fix here.
        // They are pinned anyway: the gate is what keeps a future rewrite honest, and
        // the idempotence check is the one that sees a reversion sign slip through.

        auto const u = vec2d{3.0, 1.0};
        auto const v = vec2d{-1.0, 2.0};

        SUBCASE("target scale does not reach the result")
        {
            CHECK(is_close(project_onto(v, vec2d(0.5 * u)), project_onto(v, u)));
            CHECK(is_close(project_onto(v, vec2d(7.0 * u)), project_onto(v, u)));
            CHECK(is_close(reject_from(v, vec2d(3.0 * u)), reject_from(v, u)));
            CHECK(is_close(reflect_on(v, vec2d(3.0 * u)), reflect_on(v, u)));
            CHECK(is_close(reflect_on_vec(v, vec2d(3.0 * u)), reflect_on_vec(v, u)));
        }

        SUBCASE("a projection is linear in what is projected")
        {
            CHECK(project_onto(vec2d(3.0 * v), u) == 3.0 * project_onto(v, u));
            CHECK(reject_from(vec2d(3.0 * v), u) == 3.0 * reject_from(v, u));
        }

        SUBCASE("the split is orthogonal, and projecting twice changes nothing")
        {
            auto const par = project_onto(v, u);
            auto const rej = reject_from(v, u);
            CHECK(wdg(par, u) == pscalar2d{0.0}); // parallel to the target
            CHECK(dot(rej, u) == scalar2d{0.0});  // perpendicular to it
            CHECK(project_onto(par, u) == par);
            CHECK(reject_from(rej, u) == rej);
        }

        SUBCASE("a reflection is an involution and keeps the norm")
        {
            CHECK(is_close(reflect_on(reflect_on(v, u), u), v));
            CHECK(is_close(reflect_on_vec(reflect_on_vec(v, u), u), v));
            // nrm() returns a plain scalar here, so == on it is the EXACT float
            // comparison -- a reflection is a sandwich by an invertible versor, which
            // preserves the norm up to its own roundings, not bit for bit
            CHECK(std::abs(nrm(reflect_on(v, u)) - nrm(v)) < eps * nrm(v));
            CHECK(std::abs(nrm(reflect_on_vec(v, u)) - nrm(v)) < eps * nrm(v));
        }

        SUBCASE("a degenerate target is reported, not silently absorbed")
        {
            // unlike the projective algebras there is no weight to test here: the target
            // enters through inv(), so a zero target is a division by zero and the
            // library's division guard is what answers
            CHECK_THROWS(project_onto(v, vec2d{}));
        }
    }

    TEST_CASE("ega2d: the un-dual inverts the dual of the same handedness")
    {
        fmt::println("ega2d: the un-dual inverts the dual of the same handedness");

        auto const s = scalar2d(1.5);
        auto const v = vec2d(-2.0, 3.0);
        auto const ps = pscalar2d(-2.5);
        auto const Me = mvec2d_e(s, ps);
        auto const M = mvec2d(s, v, ps);

        // the round trip, for every typed overload and the full multivector
        CHECK(l_undual(l_dual(s)) == s);
        CHECK(r_undual(r_dual(s)) == s);
        CHECK(l_undual(l_dual(v)) == v);
        CHECK(r_undual(r_dual(v)) == v);
        CHECK(l_undual(l_dual(ps)) == ps);
        CHECK(r_undual(r_dual(ps)) == ps);
        CHECK(l_undual(l_dual(Me)) == Me);
        CHECK(r_undual(r_dual(Me)) == Me);
        CHECK(l_undual(l_dual(M)) == M);
        CHECK(r_undual(r_dual(M)) == M);

        // the relation behind it: the composition of complements and dual, which
        // with det = +1 equals the dual of the opposite handedness
        CHECK(l_undual(M) == r_cmpl(l_dual(r_cmpl(M))));
        CHECK(r_undual(M) == l_cmpl(r_dual(l_cmpl(M))));
        CHECK(l_undual(M) == r_dual(M));
        CHECK(r_undual(M) == l_dual(M));

        // falsification: the dual of the same handedness does not invert a vector
        CHECK(l_dual(l_dual(v)) == -v);
        CHECK(r_undual(l_dual(v)) != v);
    }

    TEST_CASE("ega2d: the wedge and the regressive wedge through each other")
    {
        fmt::println("ega2d: the wedge and the regressive wedge through each other");

        // on every pair of basis blades, with either complement; the equations are in
        // ga_test_de_morgan.hpp
        auto const c = de_morgan::mismatches<mvec2d, 2>(
            [](mvec2d const& x) { return l_cmpl(x); },
            [](mvec2d const& x) { return r_cmpl(x); },
            [](mvec2d const& x, mvec2d const& y) { return wdg(x, y); },
            [](mvec2d const& x, mvec2d const& y) { return rwdg(x, y); });
        de_morgan::check_identities(c, 9);

        // falsifier: the right complement on both sides has the wrong sign where the
        // result has an odd grade, on 4 of the 16 pairs
        CHECK(c.meet_one_sided == 4);
        CHECK(c.join_one_sided == 4);
    }

    TEST_CASE("ega2d: the dual as a product with the reverse")
    {
        fmt::println("ega2d: the dual as a product with the reverse");

        // on every basis blade; the equations are in ga_test_dual_products.hpp
        auto const c = dual_products::mismatches<mvec2d, 2>(
            mvec2d(I_2d), [](mvec2d const& x) { return l_dual(x); },
            [](mvec2d const& x) { return r_dual(x); },
            [](mvec2d const& x) { return rev(x); },
            [](mvec2d const& x, mvec2d const& y) { return x * y; });
        dual_products::check_identities(c, 4);
        CHECK(c.no_reverse == 1);
        CHECK(c.wrong_side == 2);
    }

    TEST_CASE("ega2d: the dual links the wedge products and the dot product")
    {
        fmt::println("ega2d: the dual links the wedge products and the dot product");

        // on every pair of basis blades; the equations are in
        // ga_test_dual_identities.hpp
        auto const c = dual_identities::mismatches<mvec2d, 2>(
            mvec2d(I_2d), [](mvec2d const& x) { return l_dual(x); },
            [](mvec2d const& x) { return r_dual(x); },
            [](mvec2d const& x, mvec2d const& y) { return wdg(x, y); },
            [](mvec2d const& x, mvec2d const& y) { return rwdg(x, y); },
            [](mvec2d const& x, mvec2d const& y) { return dot(x, y); });
        dual_identities::check_identities(c, 9, 4);
        CHECK(c.left_dual == 4);
        CHECK(c.first_unequal == 5);
        CHECK(c.second_unequal == 5);
    }

    // ega2d for the checks of ga_test_foundations.hpp: the documented basis and the
    // metric of its vectors, and the operations on the full multivector
    struct ega2d_algebra {

        using M = mvec2d;
        static constexpr std::size_t n = 2;
        static constexpr int det = 1;
        static constexpr std::array<std::string_view, 4> names{"", "1", "2", "12"};
        // orthonormal
        static constexpr int g(int i, int j) { return i == j ? 1 : 0; }

        static std::array<M, 4> constants()
        {
            return {M(one_2d), M(e1_2d), M(e2_2d), M(I_2d)};
        }
        static M parts()
        {
            return mvec2d(scalar2d(1.0), vec2d(2.0, 3.0), pscalar2d(4.0));
        }
        static auto graded()
        {
            return std::tuple(scalar2d(3.0), vec2d(2.0, -5.0), pscalar2d(-4.0));
        }
        static auto G() { return ega2d_metric_view(); }
        static constexpr auto vec_g() { return ega2d_vec_metric_view(); }
        static M one() { return M(one_2d); }
        static M I() { return M(I_2d); }

        static M lc(M const& u) { return M(ega::l_cmpl(u)); }
        static M rc(M const& u) { return M(ega::r_cmpl(u)); }
        static M ld(M const& u) { return M(ega::l_dual(u)); }
        static M rd(M const& u) { return M(ega::r_dual(u)); }
        static M gi(M const& u) { return M(ega::gr_inv(u)); }
        static M rev(M const& u) { return M(ega::rev(u)); }
        static M conj(M const& u) { return M(ega::conj(u)); }
        static value_t nrm_sq(M const& u) { return value_t(ega::nrm_sq(u)); }

        static M w(M const& a, M const& b) { return M(ega::wdg(a, b)); }
        static M rw(M const& a, M const& b) { return M(ega::rwdg(a, b)); }
        static M dot(M const& a, M const& b) { return M(ega::dot(a, b)); }
        static M gp(M const& a, M const& b) { return M(a * b); }
        static M lcon(M const& a, M const& b) { return M(a << b); }
        static M rcon(M const& b, M const& a) { return M(b >> a); }

        // the typed overloads, where a pair of types has one
        static constexpr auto twdg1 = [](auto const& a, auto const& b)
            requires requires { ega::twdg1(a, b); }
        { return M(ega::twdg1(a, b)); };
        static constexpr auto rtwdg1 = [](auto const& a, auto const& b)
            requires requires { ega::rtwdg1(a, b); }
        { return M(ega::rtwdg1(a, b)); };
        static constexpr auto project = [](auto const& a, auto const& b) {
            return ega::project_onto(a, b);
        };
        static constexpr auto reject = [](auto const& a, auto const& b) {
            return ega::reject_from(a, b);
        };
    };

    TEST_CASE("ega2d: the basis blades, their order and their squares")
    {
        fmt::println("ega2d: the basis blades, their order and their squares");

        foundations::check_basis<ega2d_algebra>(-1);
    }

    TEST_CASE("ega2d: the complements on every basis blade")
    {
        fmt::println("ega2d: the complements on every basis blade");

        foundations::check_complements<ega2d_algebra>();
    }

    TEST_CASE("ega2d: the extended metric is built from the vectors' metric")
    {
        fmt::println("ega2d: the extended metric is built from the vectors' metric");

        foundations::check_metric<ega2d_algebra>();
    }

    TEST_CASE("ega2d: a dual is the complement of the metric's image")
    {
        fmt::println("ega2d: a dual is the complement of the metric's image");

        foundations::check_duals<ega2d_algebra>();
    }

    TEST_CASE("ega2d: the reverses on every basis blade")
    {
        fmt::println("ega2d: the reverses on every basis blade");

        foundations::check_reverses<ega2d_algebra>();
    }

    TEST_CASE("ega2d: the products on every pair of basis blades")
    {
        fmt::println("ega2d: the products on every pair of basis blades");

        foundations::check_products<ega2d_algebra>();
        foundations::check_contractions<ega2d_algebra>();
    }

    TEST_CASE("ega2d: the transwedge products of every order")
    {
        fmt::println("ega2d: the transwedge products of every order");

        foundations::check_transwedge<ega2d_algebra>();
    }

    TEST_CASE("ega2d: the complements turn a vector by a quarter turn")
    {
        fmt::println("ega2d: the complements turn a vector by a quarter turn");

        // the right complement by +90 degrees, the left one by -90
        auto const u = vec2d(2.0, 1.0);
        CHECK(r_cmpl(u) == vec2d(-1.0, 2.0));
        CHECK(l_cmpl(u) == vec2d(1.0, -2.0));
        CHECK(wdg(u, r_cmpl(u)) == 5.0 * e12_2d);
        CHECK(wdg(l_cmpl(u), u) == 5.0 * e12_2d);

        // the contraction with the plane element is the same turn: e1 to e2, e2 to -e1
        CHECK((e12_2d >> e1_2d) == e2_2d);
        CHECK((e12_2d >> e2_2d) == -e1_2d);
        CHECK((e12_2d >> u) == r_cmpl(u));
        CHECK((u << e12_2d) == l_cmpl(u));
    }

    TEST_CASE("ega2d: a projection in the forms of the documentation")
    {
        fmt::println("ega2d: a projection in the forms of the documentation");

        foundations::check_projection<ega2d_algebra>(vec2d(1.0, 3.0), vec2d(2.0, -1.0));
        foundations::check_projection<ega2d_algebra>(vec2d(-2.0, 1.0), vec2d(3.0, 4.0));
    }

} // EGA 2D Tests
