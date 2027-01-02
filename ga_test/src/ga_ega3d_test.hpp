// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <array>
#include <chrono>
#include <cstddef>
#include <iostream>
#include <random>
#include <string_view>
#include <tuple>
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
using std::abs;              // bring std::abs into scope for ADL with our abs overload


/////////////////////////////////////////////////////////////////////////////////////////
// Euclideon geometric algebra of three-dimensional space: ega3d
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("EGA 3D Tests")
{

    TEST_CASE("G<3,0,0>: ega3d")
    {
        fmt::println("");
        fmt::println("G<3,0,0>: ega3d");
        // 3d euklidean geometric algebra
        const algebra<3> alg;
        CHECK(alg.p() == 3);
        CHECK(alg.q() == 0);
        CHECK(alg.r() == 0);
        CHECK(alg.dim_space() == 3);                 // dim_space == p+q+r
        CHECK(alg.num_components() == 8);            // num_components == 2^dim
        CHECK(alg.num_components_grade.size() == 4); // == dim_space + 1
        fmt::println("   ega3d: dim_grade = {}",
                     fmt::join(alg.num_components_grade, ", "));
        fmt::println("   ega3d: basis_name = {}", fmt::join(alg.basis_name, ", "));
        fmt::println("");
    }

    ////////////////////////////////////////////////////////////////////////////////
    // Vec3d<T> basic test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("Vec3d: default init")
    {
        fmt::println("Vec3d: default init");
        vec3d v;
        // fmt::println("   v = {}", v);
        CHECK(abs(v.x) < eps);
        CHECK(abs(v.y) < eps);
        CHECK(abs(v.z) < eps);
    }
    TEST_CASE("Vec3d: with curly braced intializer")
    {
        fmt::println("Vec3d: with curly braced intializer");
        vec3d v{};
        // fmt::println("   v = {}", v);
        CHECK(abs(v.x) < eps);
        CHECK(abs(v.y) < eps);
        CHECK(abs(v.z) < eps);
    }
    TEST_CASE("Vec3d: cp ctor & cp assign incl. type deduction")
    {
        fmt::println("Vec3d: cp ctor & cp assign incl. type deduction");
        vec3d v1{1.0, 2.0, 3.0}; // init with double (type deduction)
        vec3d v2{v1};            // cp ctor
        vec3d v3 = v2;           // cp assign
        vec3d v4 = -v2;          // cp assign with unary minus

        // fmt::println("   v1 = {}", v1);
        // fmt::println("   v2 = {}", v2);
        // fmt::println("   v3 = {}", v3);
        // fmt::println("   v4 = {}", v4);

        CHECK(abs(v1.x - 1.0) < eps);
        CHECK(abs(v1.y - 2.0) < eps);
        CHECK(abs(v1.z - 3.0) < eps);
        CHECK(abs(v2.x - 1.0) < eps);
        CHECK(abs(v2.y - 2.0) < eps);
        CHECK(abs(v2.z - 3.0) < eps);
        CHECK(abs(v3.x - 1.0) < eps);
        CHECK(abs(v3.y - 2.0) < eps);
        CHECK(abs(v3.z - 3.0) < eps);
        CHECK(v4 == -v2);

        // check direct assignment operators (sequence of tests decisive!)
        CHECK((v3 += v2) == 2.0 * v1);
        CHECK((v3 -= v1) == v1);
        CHECK((v3 *= 2.0) == 2.0 * v1);
        CHECK((v3 /= 2.0) == v1);
    }


    TEST_CASE("Vec3d: fmt & cout printing")
    {
        fmt::println("Vec3d: fmt & cout printing:\n");

        vec3d pf{1.0f, 2.00001f, 3.0f};
        vec3d pd{1.0, 2.00001, 3.0};

        // std::cout << "       cout: pf = " << pf << std::endl;
        fmt::println("       fmt:  pf = {}", pf);
        fmt::println("       fmt:  pf = {:.4f}", pf);
        fmt::println("");

        // std::cout << "       cout: pd = " << pd << std::endl;
        fmt::println("       fmt:  pd = {}", pd);
        fmt::println("       fmt:  pd = {:.4f}", pd);
        fmt::println("");

        std::vector<Vec3d<double>> vp1{{1.0, 1.0, 1.0}, {1.5, 2.0, 3.0}};
        fmt::println("       fmt: vp1 = {}", fmt::join(vp1, ", "));
        fmt::println("       fmt: vp1 = {:g}", fmt::join(vp1, ", "));
        fmt::println("");

        CHECK(nrm_sq(pf - pd) < eps);
    }

    TEST_CASE("G<3,0,0>: Scalar3d and PScalar3d formatting tests")
    {
        fmt::println("G<3,0,0>: Scalar3d and PScalar3d formatting tests");

        // Test Scalar3d formatting
        Scalar3d<double> scalar_val{1.41421};

        // Basic output
        std::string scalar_basic = fmt::format("{}", scalar_val);
        CHECK(scalar_basic == "Scalar3d(1.41421)");

        // Two decimal places
        std::string scalar_two_decimals = fmt::format("{:.2f}", scalar_val);
        CHECK(scalar_two_decimals == "Scalar3d(1.41)");

        // Scientific notation
        std::string scalar_scientific = fmt::format("{:.2e}", scalar_val);
        CHECK(scalar_scientific == "Scalar3d(1.41e+00)");

        // Contextual usage
        std::string scalar_contextual = fmt::format("Magnitude: {:.3f}", scalar_val);
        CHECK(scalar_contextual == "Magnitude: Scalar3d(1.414)");

        // Test PScalar3d formatting
        PScalar3d<double> pscalar_val{1.73205};

        // Basic output
        std::string pscalar_basic = fmt::format("{}", pscalar_val);
        CHECK(pscalar_basic == "PScalar3d(1.73205)");

        // Two decimal places
        std::string pscalar_two_decimals = fmt::format("{:.2f}", pscalar_val);
        CHECK(pscalar_two_decimals == "PScalar3d(1.73)");

        // Scientific notation
        std::string pscalar_scientific = fmt::format("{:.2e}", pscalar_val);
        CHECK(pscalar_scientific == "PScalar3d(1.73e+00)");

        // Contextual usage
        std::string pscalar_contextual = fmt::format("Volume: {:.3f}", pscalar_val);
        CHECK(pscalar_contextual == "Volume: PScalar3d(1.732)");

        fmt::println("   Scalar3d basic: {}", scalar_basic);
        fmt::println("   Scalar3d 2-decimal: {}", scalar_two_decimals);
        fmt::println("   Scalar3d scientific: {}", scalar_scientific);
        fmt::println("   Scalar3d contextual: {}", scalar_contextual);

        fmt::println("   PScalar3d basic: {}", pscalar_basic);
        fmt::println("   PScalar3d 2-decimal: {}", pscalar_two_decimals);
        fmt::println("   PScalar3d scientific: {}", pscalar_scientific);
        fmt::println("   PScalar3d contextual: {}", pscalar_contextual);
    }

    TEST_CASE("Vec3d: comprehensive format specifier tests with pre-computed values")
    {
        fmt::println(
            "Vec3d: comprehensive format specifier tests with pre-computed values:\n");

        // Test Vec3d and BiVec3d with precise values for predictable output
        vec3d vd{3.14159, 2.71828, 1.41421};
        Vec3d<float> vf{3.14159f, 2.71828f, 1.41421f};
        bivec3d bv{1.2, 2.3, 3.4};

        // Test default formatting and verify expected output
        std::string default_vd = fmt::format("{}", vd);
        std::string default_vf = fmt::format("{}", vf);
        std::string default_bv = fmt::format("{}", bv);
        fmt::println("   Default Vec3d:   '{}'", default_vd);
        fmt::println("   Default Vec3d<f>: '{}'", default_vf);
        fmt::println("   Default BiVec3d: '{}'", default_bv);

        // Expected patterns for Vec3d
        CHECK(default_vd.find("Vec3d(") == 0);
        CHECK(default_vd.find(",") != std::string::npos);
        CHECK(default_vd.back() == ')');

        // Expected patterns for BiVec3d
        CHECK(default_bv.find("BiVec3d(") == 0);
        CHECK(default_bv.back() == ')');

        // Test precision formatting with expected outputs for Vec3d
        std::string two_decimals = fmt::format("{:.2f}", vd);
        std::string expected_2f = "Vec3d(3.14,2.72,1.41)";
        fmt::println("   Vec3d .2f:       '{}' (expected: '{}')", two_decimals,
                     expected_2f);
        CHECK(two_decimals == expected_2f);

        std::string three_decimals = fmt::format("{:.3f}", vd);
        std::string expected_3f = "Vec3d(3.142,2.718,1.414)";
        fmt::println("   Vec3d .3f:       '{}' (expected: '{}')", three_decimals,
                     expected_3f);
        CHECK(three_decimals == expected_3f);

        // Test BiVec3d formatting
        std::string bivec_2f = fmt::format("{:.2f}", bv);
        std::string expected_bv_2f = "BiVec3d(1.20,2.30,3.40)";
        fmt::println("   BiVec3d .2f:     '{}' (expected: '{}')", bivec_2f,
                     expected_bv_2f);
        CHECK(bivec_2f == expected_bv_2f);

        // Test scientific notation
        std::string scientific = fmt::format("{:.2e}", vd);
        fmt::println("   Scientific .2e:  '{}'", scientific);
        CHECK(scientific.find("Vec3d(") == 0);
        bool has_scientific = (scientific.find("e+") != std::string::npos ||
                               scientific.find("e-") != std::string::npos);
        CHECK(has_scientific);

        // Test with float type
        std::string float_2f = fmt::format("{:.2f}", vf);
        std::string expected_float_2f = "Vec3d(3.14,2.72,1.41)";
        fmt::println("   Float .2f:       '{}' (expected: '{}')", float_2f,
                     expected_float_2f);
        CHECK(float_2f == expected_float_2f);

        // Test contextual usage like in the reference example
        std::string position_3d = fmt::format("Position: {:.2f}", vd);
        std::string expected_pos_3d = "Position: Vec3d(3.14,2.72,1.41)";
        fmt::println("   Context Vec3d:   '{}' (expected: '{}')", position_3d,
                     expected_pos_3d);
        CHECK(position_3d == expected_pos_3d);

        std::string orientation_log = fmt::format("Orientation: {:.2f}", bv);
        std::string expected_orient = "Orientation: BiVec3d(1.20,2.30,3.40)";
        fmt::println("   Context BiVec:   '{}' (expected: '{}')", orientation_log,
                     expected_orient);
        CHECK(orientation_log == expected_orient);

        fmt::println("");
        fmt::println(
            "   All Vec3d and BiVec3d format tests passed with expected values!");
    }

    TEST_CASE("Vec3d: comparison float")
    {
        fmt::println("Vec3d: comparison float");

        Vec3d<float> v1f{1.0f, 2.0f, 3.0f};
        Vec3d<float> v2f{2.0f, 4.0f, 3.0f};
        Vec3d<float> v3f{1.0f, 2.0000001f, 3.0f};
        Vec3d<float> v4f{v1f};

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

    TEST_CASE("Vec3d: comparison double")
    {
        fmt::println("Vec3d: comparison double");

        Vec3d<double> v1d{1.0, 2.0, 3.0};
        Vec3d<double> v2d{2.0, 4.0, 3.0};
        Vec3d<double> v3d{1.0, 2.0000000000000001, 3.0};
        Vec3d<double> v4d{v1d};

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

    TEST_CASE("Vec3d: vector space and linearity tests")
    {
        fmt::println("Vec3d: vector space and linearity tests");

        // a vector space has scalar multiplication and vector addition defined
        // and is closed under these operations
        //
        // a (linear) vector space fulfills operations tested against below:

        vec3d p0;
        vec3d p1{1.0, 2.0, 3.0};
        vec3d p2{2.0, 4.0, 6.0};
        vec3d p3{3.0, 6.0, 9.0};
        vec3d p4 = -p1; // assignment using unary minus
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
        CHECK((s + t) * p1 == s * p1 + t * p1);  // and is associative w.r.t.addition

        // additional tests
        CHECK(p1 + (-p1) == p0); // there is an inverse element with respect to addition
        CHECK(p1 + p2 == p3);    // component wise addition
        CHECK(p1 * 2.0 == p2);   // component wise multiplication
        CHECK(p4 == -p1);
    }

    TEST_CASE("Vec3d: inner product properties")
    {
        fmt::println("Vec3d: inner product properties");

        double a = 2.35;
        vec3d u{1.0, 2.0, 1.0};
        vec3d v{-0.5, 3.0, 0.5};
        vec3d w{3.0, 6.0, -3.0};

        CHECK(dot(a * u, v) == a * dot(u, v));
        CHECK(dot(u + v, w) == dot(u, w) + dot(v, w));
        CHECK(dot(u, v) == dot(v, u));
    }

    ////////////////////////////////////////////////////////////////////////////////
    // Vec3d<T> operations test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("Vec3d: operations - norm, inverse, dot")
    {
        fmt::println("Vec3d: operations - norm, inverse, dot");

        scalar3d s1{3.2};

        vec3d v1{2.0, 1.0, 2.0};
        vec3d v2{normalize(v1)};

        vec3d v3{2.0, 6.0, -4.0};
        vec3d v4{inv(v3)};

        bivec3d b1{-2.3, 1.2, 4.5};
        pscalar3d ps1{-4.7};
        mvec3d_e mve1{s1, b1};
        mvec3d_u mvu1{v1, ps1};
        mvec3d mv1{s1, v1, b1, ps1};

        // fmt::println("v1 = {: .4f}, nrm(v1) = {: .4f}", v1, nrm(v1));
        // fmt::println("v2 = normalize(v1) = {: .4f}, nrm(v2) = {: .4f}", v2, nrm(v2));
        // fmt::println("v3 = {: .4f}, nrm(v1) = {: .4f}", v3, nrm(v3));
        // fmt::println(
        //     "v4 = inv(v3) = {: .4f}, nrm(v3) = {: .4f}, nrm(v3)*nrm(v4) = {: .4f}", v4,
        //     nrm(v4), nrm(v3) * nrm(v4));

        CHECK(abs(nrm_sq(v1) - 9.0) < eps);
        CHECK(abs(nrm_sq(v2) - 1.0) < eps);
        CHECK(abs(value_t(dot(v4, v3)) - 1.0) < eps);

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

        // check inverses - bivector
        // fmt::println("b1 * inv(b1) = {}", b1 * inv(b1)); // mv_e
        CHECK(abs(nrm(gr0(b1 * inv(b1))) - 1) < eps);
        CHECK(abs(nrm(gr2(b1 * inv(b1))) - 0) < eps);
        CHECK(abs(nrm(inv(b1) - rev(b1) / nrm_sq(b1))) < eps);

        // check inverses - pseudoscalar
        // fmt::println("ps1 * inv(ps1) = {}", ps1 * inv(ps1)); // s
        CHECK(abs(nrm(ps1 * inv(ps1)) - 1) < eps);
        CHECK(abs(nrm(inv(ps1) - rev(ps1) / nrm_sq(ps1))) < eps);

        // check inverses - even-grade multivector
        // fmt::println("mve1 * inv(mve1) = {}", mve1 * inv(mve1)); // mv_e
        CHECK(abs(nrm(gr0(mve1 * inv(mve1))) - 1) < eps);
        CHECK(abs(nrm(gr2(mve1 * inv(mve1))) - 0) < eps);
        CHECK(abs(nrm(inv(mve1) - rev(mve1) / nrm_sq(mve1))) < eps);

        // check inverses - odd-grade multivector
        // fmt::println("mvu1 * inv(mvu1) = {}", mvu1 * inv(mvu1)); // mv_e
        CHECK(abs(nrm(gr0(mvu1 * inv(mvu1))) - 1) < eps);
        CHECK(abs(nrm(gr2(mvu1 * inv(mvu1))) - 0) < eps);
        CHECK(abs(nrm(inv(mvu1) - rev(mvu1) / nrm_sq(mvu1))) < eps);

        // check inverses - multivector
        // fmt::println("mv1 * inv(mv1) = {}", mv1 * inv(mv1)); // mv
        CHECK(abs(nrm(gr0(mv1 * inv(mv1))) - 1) < eps);
        CHECK(abs(nrm(gr1(mv1 * inv(mv1))) - 0) < eps);
        CHECK(abs(nrm(gr2(mv1 * inv(mv1))) - 0) < eps);
        CHECK(abs(nrm(gr3(mv1 * inv(mv1))) - 0) < eps);
        CHECK(abs(nrm(gr0(inv(mv1) * mv1)) - 1) < eps); // left and right inverse
                                                        // are equal

        // fmt::println("");
    }

    TEST_CASE("Vec3d: operations - angle I")
    {
        fmt::println("Vec3d: operations - angle");

        vec3d v1{1.0, 0.0, 0.0};
        vec3d v2{normalize(vec3d(1.0, 1.0, 0.0))};
        vec3d v3{0.0, 1.0, 0.0};
        vec3d v4{normalize(vec3d(-1.0, 1.0, 0.0))};
        vec3d v5{-1.0, 0.0, 0.0};
        vec3d v6{normalize(vec3d(-1.0, -1.0, 0.0))};
        vec3d v7{0.0, -1.0, 0.0};
        vec3d v8{normalize(vec3d(1.0, -1.0, 0.0))};

        // fmt::println("v1 = {: .4f}, nrm(v1) = {:.8f}, "
        //              "angle(v1,v1) = {:.8f}, {:.8f}",
        //              v1, nrm(v1), angle(v1, v1), angle(v1, v1) / pi);
        // fmt::println("v2 = {: .4f}, nrm(v2) = {:.8f}, "
        //              "angle(v1,v2) = {:.8f}, {:.8f}",
        //              v2, nrm(v2), angle(v1, v2), angle(v1, v2) / pi);
        // fmt::println("v3 = {: .4f}, nrm(v3) = {:.8f}, "
        //              "angle(v1,v3) = {:.8f}, {:.8f} ",
        //              v3, nrm(v3), angle(v1, v3), angle(v1, v3) / pi);
        // fmt::println("v4 = {: .4f}, nrm(v4) = {:.8f}, "
        //              "angle(v1,v4) = {:.8f}, {:.8f} ",
        //              v4, nrm(v4), angle(v1, v4), angle(v1, v4) / pi);
        // fmt::println("v5 = {: .4f}, nrm(v5) = {:.8f}, "
        //              "angle(v1,v5) = {:.8f}, {:.8f} ",
        //              v5, nrm(v5), angle(v1, v5), angle(v1, v5) / pi);
        // fmt::println("v6 = {: .4f}, nrm(v6) = {:.8f}, "
        //              "angle(v1,v6) = {:.8f}, {:.8f} ",
        //              v6, nrm(v6), angle(v1, v6), angle(v1, v6) / pi);
        // fmt::println("v7 = {: .4f}, nrm(v7) = {:.8f}, "
        //              "angle(v1,v7) = {:.8f}, {:.8f} ",
        //              v7, nrm(v7), angle(v1, v7), angle(v1, v7) / pi);
        // fmt::println("v8 = {: .4f}, nrm(v8) = {:.8f}, "
        //              "angle(v1,v8) = {:.8f}, {:.8f} ",
        //              v8, nrm(v8), angle(v1, v8), angle(v1, v8) / pi);

        CHECK(abs(angle(v1, v1) - 0.0) < eps);
        CHECK(abs(angle(v1, v2) - pi * 0.25) < eps);
        CHECK(abs(angle(v1, v3) - pi * 0.5) < eps);
        CHECK(abs(angle(v1, v4) - pi * 0.75) < eps);
        CHECK(abs(angle(v1, v5) - pi) < eps);

        // just to suppress unused variable warnings
        CHECK(v6 == normalize(vec3d(-1.0, -1.0, 0.0)));
        CHECK(v7 == normalize(vec3d(0.0, -1.0, 0.0)));
        CHECK(v8 == normalize(vec3d(1.0, -1.0, 0.0)));
    }

    TEST_CASE("Vec3d: operations - angle II")
    {
        fmt::println("Vec3d: operations - angle II");

        std::vector<std::tuple<double, Vec3d<double>>> v1;
        std::vector<std::tuple<double, Vec3d<double>>> v2;
        std::vector<std::tuple<double, Vec3d<double>>> v3;

        // only positive angles are easy to implement vs. the 2d case

        for (int i = 0; i <= 12; ++i) {
            double phi = i * pi / 12;
            auto c = Vec3d<double>(std::cos(phi), std::sin(phi), 0.0);
            v1.emplace_back(std::make_tuple(phi, c));
            // fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .3f},"
            //              " angle={: .4f}",
            //              i, phi, rad2deg(phi), c, angle(e1_3d, c));
        }
        // fmt::println("");

        for (int i = 0; i <= 12; ++i) {
            double phi = i * pi / 12;
            auto c = Vec3d<double>(std::cos(phi + pi / 2), std::sin(phi + pi / 2), 0.0);
            v2.emplace_back(std::make_tuple(phi, c));
            // fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .3f},"
            //              " angle={: .4f}",
            //              i, phi, rad2deg(phi), c, angle(e2_3d, c));
        }
        // fmt::println("");

        for (int i = 0; i <= 12; ++i) {
            double phi = i * pi / 12;
            auto c = Vec3d<double>(std::cos(phi + pi / 4), std::sin(phi + pi / 4), 0.0);
            v3.emplace_back(std::make_tuple(phi, c));
            // fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .3f},"
            //              " angle={: .4f}",
            //              i, phi, rad2deg(phi), c, angle(e1_3d + e2_3d, c));
        }
        // fmt::println("");

        for (auto const& [phi, c] : v1) {
            CHECK(abs(phi - angle(e1_3d, c)) < eps);
        }
        for (auto const& [phi, c] : v2) {
            CHECK(abs(phi - angle(e2_3d, c)) < eps);
        }
        auto ref_vec = normalize(e1_3d + e2_3d);
        for (auto const& [phi, c] : v3) {
            CHECK(abs(phi - angle(ref_vec, c)) < eps);
        }
    }

    TEST_CASE("Vec3d: operations - wedge")
    {
        fmt::println("Vec3d: operations - wedge");

        vec3d v1{1.0, 0.0, 0.0};
        vec3d v2{normalize(vec3d(1.0, 1.0, 0.0))};
        vec3d v3{0.0, 1.0, 0.0};
        vec3d v4{normalize(vec3d(-1.0, 1.0, 0.0))};
        vec3d v5{-1.0, 0.0, 0.0};
        vec3d v6{normalize(vec3d(-1.0, -1.0, 0.0))};
        vec3d v7{0.0, -1.0, 0.0};
        vec3d v8{normalize(vec3d(1.0, -1.0, 0.0))};

        // fmt::println("v1 = {: .4f}, wdg(v1,v1) = {: .4f}, "
        //              "angle = {: .4f}",
        //              v1, wdg(v1, v1), angle(v1, v1));
        // fmt::println("v2 = {: .4f}, wdg(v1,v2) = {: .4f}, "
        //              "angle = {: .4f}",
        //              v2, wdg(v1, v2), angle(v1, v2));
        // fmt::println("v3 = {: .4f}, wdg(v1,v3) = {: .4f}, "
        //              "angle = {: .4f}",
        //              v3, wdg(v1, v3), angle(v1, v3));
        // fmt::println("v4 = {: .4f}, wdg(v1,v4) = {: .4f}, "
        //              "angle = {: .4f}",
        //              v4, wdg(v1, v4), angle(v1, v4));
        // fmt::println("v5 = {: .4f}, wdg(v1,v5) = {: .4f}, "
        //              "angle = {: .4f}",
        //              v5, wdg(v1, v5), angle(v1, v5));
        // fmt::println("v6 = {: .4f}, wdg(v1,v6) = {: .4f}, "
        //              "angle = {: .4f}",
        //              v6, wdg(v1, v6), angle(v1, v6));
        // fmt::println("v7 = {: .4f}, wdg(v1,v7) = {: .4f}, "
        //              "angle = {: .4f}",
        //              v7, wdg(v1, v7), angle(v1, v7));
        // fmt::println("v8 = {: .4f}, wdg(v1,v8) = {: .4f}, "
        //              "angle = {: .4f}",
        //              v8, wdg(v1, v8), angle(v1, v8));

        CHECK(abs(nrm(wdg(v1, v1)) - sin(angle(v1, v1))) < eps);
        CHECK(abs(nrm(wdg(v1, v2)) - sin(angle(v1, v2))) < eps);
        CHECK(abs(nrm(wdg(v1, v3)) - sin(angle(v1, v3))) < eps);
        CHECK(abs(nrm(wdg(v1, v4)) - sin(angle(v1, v4))) < eps);
        CHECK(abs(nrm(wdg(v1, v5)) - sin(angle(v1, v5))) < eps);
        CHECK(abs(nrm(wdg(v1, v6)) - sin(angle(v1, v6))) < eps);
        CHECK(abs(nrm(wdg(v1, v7)) - sin(angle(v1, v7))) < eps);
        CHECK(abs(nrm(wdg(v1, v8)) - sin(angle(v1, v8))) < eps);
    }

    TEST_CASE("Vec3d: operations - project / reject / reflect (vector - vector)")
    {
        fmt::println("Vec3d: operations - project / reject / reflect (vector - vector)");

        vec3d v1{5.0, 1.0, 1.0};
        vec3d v2{2.0, 2.0, 1.0};

        vec3d v3{project_onto(v1, v2)};
        vec3d v4{reject_from(v1, v2)};
        vec3d v5{v3 + v4};


        // fmt::println("");
        // fmt::println("v1  = {: .4f}, nrm(v1) = {: .4f}", v1, nrm(v1));
        // fmt::println("v2  = {: .4f}, nrm(v2) = {: .4f}", v2, nrm(v2));
        // fmt::println("");
        // fmt::println("v3 = project_onto(v1, v2) = {: .4f}, nrm(v3) = {: .4f}", v3,
        //              nrm(v3));
        // fmt::println("v4 = reject_from(v1, v2)  = {: .4f}, nrm(v4) = {: .4f}", v4,
        //              nrm(v4));
        // fmt::println("v5 = v3 + v4              = {: .4f}, nrm(v5) = {: .4f}", v5,
        //              nrm(v5));
        // fmt::println("");
        // // this helps to understand, why the dot-product is sufficient
        // auto w = wdg(v1, v2);
        // auto i = inv(v2);
        // fmt::println("wdg(v1,v2)         = {: .4f}", w);
        // fmt::println("inv(v2)            = {: .4f}", i);
        // fmt::println("wdg(v1,v2)*inv(v2) = {: .4f}", w * i);
        // fmt::println("");

        vec3d v{4.0, 1.0, 1.0};
        vec3d b{e2_3d};
        auto B = bivec3d{e12_3d};

        // auto UB = bivec3d{e23_3d + e12_3d};
        // fmt::println("v   = {}", v);
        // fmt::println("b   = {}", b);
        // fmt::println("B   = {}", B);
        // fmt::println("UB  = {}", UB);
        // fmt::println("reflect_on_vec(v,b)  = {}", reflect_on_vec(v, b));
        // fmt::println("reflect_on(v,e3_3d)  = {}", reflect_on(v, e3_3d));
        // fmt::println("reflect_on(v,B)  = {}", reflect_on(v, B));
        // fmt::println("reflect_on(UB,B) = {}", reflect_on(UB, B));
        // fmt::println("");

        CHECK(v3 + v4 == v5);
        CHECK(v5 == v1);
        CHECK(std::abs(to_val(dot(v3, v4))) <= eps);

        // just to suppress unused variable warnings
        CHECK(b == e2_3d);

        CHECK(reflect_on(v, e3_3d) == reflect_on(v, B));

        // checking time required
        //
        // auto start = std::chrono::system_clock::now();
        // for (size_t i = 0; i < 10000000; ++i) {
        //     vec3d v = reject_from(v1, v2);
        // }
        // auto end = std::chrono::system_clock::now();
        // auto elapsed =
        // std::chrono::duration_cast<std::chrono::milliseconds>(end
        // -
        // start); fmt::println("The measurement took {}", elapsed);

        // point reflected on a vector
        vec3d p{4, 1, 0};
        CHECK(reflect_on_vec(p, x_dir_3d) == vec3d{4, -1, 0});

        // coordinate axis reflected on perpendicular axis yield their negatives
        CHECK(reflect_on_vec(y_dir_3d, x_dir_3d) == -y_dir_3d);
        CHECK(reflect_on_vec(z_dir_3d, x_dir_3d) == -z_dir_3d);
        CHECK(reflect_on_vec(x_dir_3d, y_dir_3d) == -x_dir_3d);
        CHECK(reflect_on_vec(z_dir_3d, y_dir_3d) == -z_dir_3d);
        CHECK(reflect_on_vec(x_dir_3d, z_dir_3d) == -x_dir_3d);
        CHECK(reflect_on_vec(y_dir_3d, z_dir_3d) == -y_dir_3d);

        // coordinate axis reflected on itself remains itself (identity)
        CHECK(reflect_on_vec(x_dir_3d, x_dir_3d) == x_dir_3d);
        CHECK(reflect_on_vec(y_dir_3d, y_dir_3d) == y_dir_3d);
        CHECK(reflect_on_vec(z_dir_3d, z_dir_3d) == z_dir_3d);

        // point reflected on a hyperplane that the vector is a normal to
        // the hyperplane can be created by taking the dual (or the rcmpl) of the normal
        CHECK(reflect_on(p, dual(y_dir_3d)) == vec3d{4, -1, 0});
        // alternatively the plane can be used directly (represented by a bivector)
        CHECK(reflect_on(p, zx_3d) == vec3d{4, -1, 0});

        // coordinate axis reflected on perpendicular base planes yield their negatives
        CHECK(reflect_on(x_dir_3d, yz_3d) == -x_dir_3d);
        CHECK(reflect_on(x_dir_3d, dual(x_dir_3d)) == -x_dir_3d);
        CHECK(reflect_on(y_dir_3d, zx_3d) == -y_dir_3d);
        CHECK(reflect_on(y_dir_3d, dual(y_dir_3d)) == -y_dir_3d);
        CHECK(reflect_on(z_dir_3d, xy_3d) == -z_dir_3d);
        CHECK(reflect_on(z_dir_3d, dual(z_dir_3d)) == -z_dir_3d);

        // a coordinate plane reflected on itself remains itself (identity)
        CHECK(reflect_on(yz_3d, yz_3d) == yz_3d);
        CHECK(reflect_on(zx_3d, zx_3d) == zx_3d);
        CHECK(reflect_on(xy_3d, xy_3d) == xy_3d);

        // reflect planes on planes directly
        CHECK(reflect_on(e23_3d + e12_3d, e12_3d) == -e23_3d + e12_3d);
    }

    TEST_CASE("Vec3d: operations - project / reject / reflect (vector - bivector)")
    {
        fmt::println(
            "Vec3d: operations - project / reject / reflect (vector - bivector)");

        vec3d v1{5.0, 3.0, 1.0};
        bivec3d v2 = wdg(vec3d{0.0, 0.0, 2.0}, vec3d{2.0, 0.0, 0.0});

        vec3d v3{project_onto(v1, v2)};
        vec3d v4{reject_from(v1, v2)};
        vec3d v5{v3 + v4};

        // fmt::println("v1  = {: .4f}, nrm(v1) = {: .4f}", v1, nrm(v1));
        // fmt::println("v2  = {: .4f}, nrm(v2) = {: .4f}", v2, nrm(v2));
        // fmt::println("");
        // fmt::println("v3 = project_onto(v1, v2) = {: .4f}, nrm(v3) = {: .4f}", v3,
        //              nrm(v3));
        // fmt::println("v4 = reject_from(v1, v2)  = {: .4f}, nrm(v4) = {: .4f}", v4,
        //              nrm(v4));
        // fmt::println("v5 = v3 + v4              = {: .4f}, nrm(v5) = {: .4f}", v5,
        //              nrm(v5));

        CHECK(v3 + v4 == v5);
        CHECK(v5 == v1);
        CHECK(project_onto(v1, e31_3d) == vec3d{5, 0, 1});
        CHECK(reject_from(v1, e31_3d) == vec3d{0, 3, 0});

        // from Macdonald, "Linear and Geometric Algebra", Exercise 7.14, p. 129
        CHECK(reflect_on(wdg(e1_3d + e3_3d, e2_3d), e12_3d) == wdg(e1_3d - e3_3d, e2_3d));
    }

    TEST_CASE("Vec3d: operations - rotations")
    {
        fmt::println("Vec3d: operations - rotations");

        // fmt::println("");

        double phi = deg2rad(30.0);
        auto c = vec3d(std::cos(phi), std::sin(phi), 0.0);
        auto d = rotate(e1_3d, get_rotor(e12_3d, phi));
        auto cm = vec3d(std::cos(-phi), std::sin(-phi), 0.0);
        auto dm = rotate(e1_3d, get_rotor(e12_3d, -phi));

        // fmt::println("c = {}", c);
        // fmt::println("d = {}", d);
        // fmt::println("cm = {}", cm);
        // fmt::println("dm = {}", dm);

        CHECK(c == d);
        CHECK(cm == dm);

        // rotations in a plane (using rotors)
        std::vector<std::tuple<double, Vec3d<double>>> v;

        // fmt::println("");
        for (int i = -12; i <= 12; ++i) {
            double angle = i * pi / 12;
            auto c_val = vec3d(std::cos(angle), std::sin(angle), 0.0);
            auto b = cmpl(c_val); // bivec, representing plane with normal cos_val
            v.emplace_back(std::make_tuple(angle, c_val));
            // fmt::println("   i={: 3}: angle={: .4f}, angle={: 4.0f}°, c_val={: .3f},"
            //              " angle={: .4f}",
            //              i, angle, rad2deg(angle), c_val, angle(e1_3d, c_val));
            CHECK(c_val == rotate(e1_3d, get_rotor(e12_3d, angle)));

            // rotation of a ega3d multivector is to rotate the vector and bivector parts
            // exclusively
            auto mv_rev = mvec3d{scalar3d{4.0}, e1_3d, e23_3d, pscalar3d{-2.0}};
            auto mv_rot = mvec3d{scalar3d{4.0}, c_val, b, pscalar3d{-2.0}};
            CHECK(mv_rot == rotate(mv_rev, get_rotor(e12_3d, angle)));
        }

        // check same rotation applied to many points
        std::vector<Vec3d<double>> vec_ref(100);
        std::vector<Vec3d<double>> vec_rot(100);
        std::vector<Vec3d<double>> vec_rot_calc(100);

        // prepare for checking vector-based rotation (after the loop)
        phi = pi / 12;
        for (size_t i = 0; i < 100; ++i) {
            vec_ref.push_back(e1_3d);
            vec_rot.emplace_back(rotate(e1_3d, get_rotor(e12_3d, phi)));
        }

        vec_rot_calc = rotate(vec_ref, get_rotor(e12_3d, phi));
        for (size_t i = 0; i < 100; ++i) {
            CHECK(vec_rot_calc[i] == vec_rot[i]);
        }

        // fmt::println("");
    }

    TEST_CASE("Vec3d: operations - simple rotation")
    {
        fmt::println("Vec3d: operations - simple rotation");

        // rotation in e31 plane, normalized rotation axis is showing in e2 direction
        auto const axis = e2_3d;
        auto const phi = deg2rad(90);
        auto const X0 = vec3d{0, 0, 2};

        auto const M_rot = get_rotor(cmpl(axis), phi);
        auto const X_rot = rotate(X0, M_rot);

        fmt::println("axis = {}", axis);
        fmt::println("phi  = {}", phi);
        fmt::println("X0   = {}", X0);
        fmt::println("");
        fmt::println("M_rot    = {}", M_rot);
        fmt::println("X_rot    = {}", X_rot);
        fmt::println("");
        auto const Xh = 0.5 * (X_rot + X0);
        fmt::println("Xh = 0.5*(X + X0) = {}", Xh);
        fmt::println("X0*Xh = {}", normalize(X0 * Xh));
        fmt::println("Xh*X0 = {}", normalize(Xh * X0));

        CHECK(X_rot == vec3d{2.0, 0.0, 0.0});

        fmt::println("");
    }

    ////////////////////////////////////////////////////////////////////////////////
    // Vec3d<T> Gram-Schmidt-Orthogonalization
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("Vec3d: Gram-Schmidt-Orthogonalization")
    {
        fmt::println("Vec3d: Gram-Schmidt-Orthogonalization - part 1 (plane)");

        vec3d v1{2.0, 2.0, 0.0};
        vec3d v2{-1.5, 2.5, 1.0};
        vec3d v3{1.5, -2.5, -1.0};

        std::vector<vec3d> og12 = gs_orthogonal(v1, v2);
        std::vector<vec3d> og13 = gs_orthogonal(v1, v3);

        std::vector<vec3d> on12 = gs_orthonormal(v1, v2);
        std::vector<vec3d> on13 = gs_orthonormal(v1, v3);

        // fmt::println("v1  = {: .4f}, nrm(v1) = {: .4f}, angle = {: .2f}°", v1,
        // nrm(v1),
        //              rad2deg(angle(e1_3d, v1)));
        // fmt::println("v2  = {: .4f}, nrm(v2) = {: .4f}, angle = {: .2f}°", v2,
        // nrm(v2),
        //              rad2deg(angle(e1_3d, v2)));
        // fmt::println("v3  = {: .4f}, nrm(v2) = {: .4f}, angle = {: .2f}°", v3,
        // nrm(v3),
        //              rad2deg(angle(e1_3d, v3)));
        // fmt::println("");
        // fmt::println("og12[0]  = {: .4f}, nrm(og12[0]) = {: .4f}, angle = {:
        // .2f}°",
        //              og12[0], nrm(og12[0]), rad2deg(angle(e1_3d, og12[0])));
        // fmt::println("og12[1]  = {: .4f}, nrm(og12[1]) = {: .4f}, angle = {:
        // .2f}°",
        //              og12[1], nrm(og12[1]), rad2deg(angle(e1_3d, og12[1])));
        // fmt::println("on12[0]  = {: .4f}, nrm(on12[0]) = {: .4f}, angle = {:
        // .2f}°",
        //              on12[0], nrm(on12[0]), rad2deg(angle(e1_3d, on12[0])));
        // fmt::println("on12[1]  = {: .4f}, nrm(on12[1]) = {: .4f}, angle = {:
        // .2f}°",
        //              on12[1], nrm(on12[1]), rad2deg(angle(e1_3d, on12[1])));
        // fmt::println("");
        // fmt::println("og13[0]  = {: .4f}, nrm(og13[0]) = {: .4f}, angle = {:
        // .2f}°",
        //              og13[0], nrm(og13[0]), rad2deg(angle(e1_3d, og13[0])));
        // fmt::println("og13[1]  = {: .4f}, nrm(og13[1]) = {: .4f}, angle = {:
        // .2f}°",
        //              og13[1], nrm(og13[1]), rad2deg(angle(e1_3d, og13[1])));
        // fmt::println("on13[0]  = {: .4f}, nrm(on13[0]) = {: .4f}, angle = {:
        // .2f}°",
        //              on13[0], nrm(on13[0]), rad2deg(angle(e1_3d, on13[0])));
        // fmt::println("on13[1]  = {: .4f}, nrm(on13[1]) = {: .4f}, angle = {:
        // .2f}°",
        //              on13[1], nrm(on13[1]), rad2deg(angle(e1_3d, on13[1])));
        // fmt::println("");

        CHECK(abs(value_t(dot(og12[0], og12[1]))) < eps);
        CHECK(abs(value_t(dot(og13[0], og13[1]))) < eps);

        CHECK(abs(value_t(dot(on12[0], on12[1]))) < eps);
        CHECK(abs(nrm(on12[0]) - 1.0) < eps);
        CHECK(abs(nrm(on12[1]) - 1.0) < eps);

        CHECK(abs(value_t(dot(on13[0], on13[1]))) < eps);
        CHECK(abs(nrm(on13[0]) - 1.0) < eps);
        CHECK(abs(nrm(on13[1]) - 1.0) < eps);

        fmt::println("Vec3d: Gram-Schmidt-Orthogonalization - part 2 (space)");

        v1 = vec3d{2.0, 2.0, 0.0};
        v2 = vec3d{-1.5, 2.5, 1.0};
        v3 = vec3d{1.5, -2.5, -6.0}; // all three vectors must be linear independent

        std::vector<vec3d> og123 = gs_orthogonal(v1, v2, v3);
        std::vector<vec3d> on123 = gs_orthonormal(v1, v2, v3);

        // fmt::println("v1  = {: .4f}, nrm(v1) = {: .4f}, angle = {: .2f}°", v1,
        // nrm(v1),
        //              rad2deg(angle(e1_3d, v1)));
        // fmt::println("v2  = {: .4f}, nrm(v2) = {: .4f}, angle = {: .2f}°", v2,
        // nrm(v2),
        //              rad2deg(angle(e1_3d, v2)));
        // fmt::println("v3  = {: .4f}, nrm(v2) = {: .4f}, angle = {: .2f}°", v3,
        // nrm(v3),
        //              rad2deg(angle(e1_3d, v3)));
        // fmt::println("");
        // fmt::println("og123[0]  = {: .4f}, nrm(og123[0]) = {: .4f}, angle = {:
        // .2f}°",
        //              og123[0], nrm(og123[0]), rad2deg(angle(e1_3d, og123[0])));
        // fmt::println("og123[1]  = {: .4f}, nrm(og123[1]) = {: .4f}, angle = {:
        // .2f}°",
        //              og123[1], nrm(og123[1]), rad2deg(angle(e1_3d, og123[1])));
        // fmt::println("og123[2]  = {: .4f}, nrm(og123[2]) = {: .4f}, angle = {:
        // .2f}°",
        //              og123[2], nrm(og123[2]), rad2deg(angle(e1_3d, og123[2])));
        // fmt::println("");
        // fmt::println("on123[0]  = {: .4f}, nrm(on123[0]) = {: .4f}, angle = {:
        // .2f}°",
        //              on123[0], nrm(on123[0]), rad2deg(angle(e1_3d, on123[0])));
        // fmt::println("on123[1]  = {: .4f}, nrm(on123[1]) = {: .4f}, angle = {:
        // .2f}°",
        //              on123[1], nrm(on123[1]), rad2deg(angle(e1_3d, on123[1])));
        // fmt::println("on123[2]  = {: .4f}, nrm(on123[2]) = {: .4f}, angle = {:
        // .2f}°",
        //              on123[2], nrm(on123[2]), rad2deg(angle(e1_3d, on123[2])));
        // fmt::println("");
        // fmt::println("sign(wdg(on123[0], wdg(on123[1], on123[2]))/I_3d) = {} "
        //              "(+1: right-handed, -1: left-handed)",
        //              sign(wdg(on123[0], wdg(on123[1], on123[2])) / I_3d));
        // fmt::println("");

        CHECK(abs(value_t(dot(og123[0], og123[1]))) < eps);
        CHECK(abs(value_t(dot(og123[1], og123[2]))) < eps);
        CHECK(abs(value_t(dot(og123[0], og123[2]))) < eps);

        CHECK(abs(value_t(dot(on123[0], on123[1]))) < eps);
        CHECK(abs(value_t(dot(on123[1], on123[2]))) < eps);
        CHECK(abs(value_t(dot(on123[0], on123[2]))) < eps);

        CHECK(abs(nrm(on123[0]) - 1.0) < eps);
        CHECK(abs(nrm(on123[1]) - 1.0) < eps);
        CHECK(abs(nrm(on123[2]) - 1.0) < eps);
    }

    TEST_CASE("Vec3d: cross-product")
    {
        fmt::println("Vec3d: cross-product");

        vec3d u{1.0, 1.0, 0.0};
        vec3d v{0.0, 1.0, 1.0};
        vec3d w{1.0, 1.0, 1.0};

        vec3d u_cross_v = cross(u, v);
        bivec3d u_wdg_v = wdg(u, v);

        CHECK(u_cross_v == dual(u_wdg_v));
        CHECK(u_wdg_v == dual(u_cross_v));

        // definitions using the pseudoscalars directly are valid independent of the
        // duality definitions

        CHECK(u_cross_v == u_wdg_v * rev(I_3d));
        CHECK(u_cross_v == rev(u_wdg_v) * I_3d);
        CHECK(u_cross_v == -I_3d * u_wdg_v);
        CHECK(u_cross_v == -u_wdg_v * I_3d);

        CHECK(wdg(u, v) == u_cross_v * I_3d);
        CHECK(wdg(u, v) == I_3d * u_cross_v);
        CHECK(wdg(u, v) == -u_cross_v * rev(I_3d));

        // double cross product identity
        CHECK(cross(u, cross(v, w)) == (u << wdg(v, w)));
        CHECK(cross(u, cross(v, w)) == (dot(u, w) * v - dot(u, v) * w));
    }

    ////////////////////////////////////////////////////////////////////////////////
    // MVec3d<T> basic test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("MVec3d: default init")
    {
        fmt::println("MVec3d: default init");
        // default initialization
        mvec3d v;
        // fmt::println("   v = {}", v);
        CHECK(abs(v.c0) < eps);
        CHECK(abs(v.c1) < eps);
        CHECK(abs(v.c2) < eps);
        CHECK(abs(v.c3) < eps);
        CHECK(abs(v.c4) < eps);
        CHECK(abs(v.c5) < eps);
        CHECK(abs(v.c6) < eps);
        CHECK(abs(v.c7) < eps);
    }

    TEST_CASE("MVec3d: with curly braced intializer")
    {
        fmt::println("MVec3d: with curly braced intializer");
        // default initialization
        mvec3d v{0.0, 1.0, 2.0, 3.0, 23.0, 31.0, 12.0, 123.0};
        // fmt::println("   v = {}", v);
        CHECK(abs(v.c0 - 0.0) < eps);
        CHECK(abs(v.c1 - 1.0) < eps);
        CHECK(abs(v.c2 - 2.0) < eps);
        CHECK(abs(v.c3 - 3.0) < eps);
        CHECK(abs(v.c4 - 23.0) < eps);
        CHECK(abs(v.c5 - 31.0) < eps);
        CHECK(abs(v.c6 - 12.0) < eps);
        CHECK(abs(v.c7 - 123.0) < eps);
    }

    TEST_CASE("MVec3d: cp ctor & cp assign incl. type deduction")
    {
        fmt::println("MVec3d: cp ctor & cp assign incl. type deduction");
        // default initialization
        mvec3d v1{0.0,  1.0,  2.0,  3.0,
                  23.0, 31.0, 12.0, 123.0}; // init with double (type deduction)
        mvec3d v2{v1};                      // cp ctor
        mvec3d v3 = v2;                     // cp assign
        mvec3d v4 = -v3;                    // cp assign with unary minus

        // fmt::println("   v1 = {}", v1);
        // fmt::println("   v2 = {}", v2);
        // fmt::println("   v3 = {}", v3);
        // fmt::println("   v4 = {}", v4);

        CHECK(abs(v2.c0 - 0.0) < eps);
        CHECK(abs(v2.c1 - 1.0) < eps);
        CHECK(abs(v2.c2 - 2.0) < eps);
        CHECK(abs(v2.c3 - 3.0) < eps);
        CHECK(abs(v2.c4 - 23.0) < eps);
        CHECK(abs(v2.c5 - 31.0) < eps);
        CHECK(abs(v2.c6 - 12.0) < eps);
        CHECK(abs(v2.c7 - 123.0) < eps);

        CHECK(abs(v3.c0 - 0.0) < eps);
        CHECK(abs(v3.c1 - 1.0) < eps);
        CHECK(abs(v3.c2 - 2.0) < eps);
        CHECK(abs(v3.c3 - 3.0) < eps);
        CHECK(abs(v3.c4 - 23.0) < eps);
        CHECK(abs(v3.c5 - 31.0) < eps);
        CHECK(abs(v3.c6 - 12.0) < eps);
        CHECK(abs(v3.c7 - 123.0) < eps);

        CHECK(v4 == -v3);

        // check direct assignment operators (sequence of tests decisive!)
        CHECK((v3 += v2) == 2.0 * v1);
        CHECK((v3 -= v1) == v1);
        CHECK((v3 *= 2.0) == 2.0 * v1);
        CHECK((v3 /= 2.0) == v1);
    }

    TEST_CASE("MVec3d: defining basic types and ctor checks")
    {
        fmt::println("MVec3d: defining basic types and ctor checks");

        auto s = scalar3d(5.0);
        auto v = vec3d{1.0, 2.0, 1.0};
        auto B = bivec3d{-1.0, 2.0, 1.0};
        auto ps = pscalar3d(-5.0);

        auto mv0 = mvec3d{s};
        auto mv1 = mvec3d{v};
        auto mv2 = mvec3d{B};
        auto mv3 = mvec3d{ps};

        auto mv5a = mvec3d{s, B};
        auto mv5b = mvec3d_e{s};
        auto mv5c = mvec3d_e{B};
        auto mv5d = mvec3d_e{s, B};
        auto mv5e = mvec3d{mv5d};

        auto mv6a = mvec3d{v, ps};
        auto mv6b = mvec3d_u{v};
        auto mv6c = mvec3d_u{ps};
        auto mv6d = mvec3d_u{v, ps};
        auto mv6e = mvec3d{mv6d};

        auto mv7 = mvec3d{s, v, B, ps};

        // fmt::println("   mv0  = {}", mv0);
        // fmt::println("   mv1  = {}", mv1);
        // fmt::println("   mv2  = {}", mv2);
        // fmt::println("   mv3  = {}", mv3);
        // fmt::println("   mv5a = {}", mv5a);
        // fmt::println("   mv5b = {}", mv5b);
        // fmt::println("   mv5c = {}", mv5c);
        // fmt::println("   mv5d = {}", mv5d);
        // fmt::println("   mv5e = {}", mv5e);
        // fmt::println("   mv6a = {}", mv6a);
        // fmt::println("   mv6b = {}", mv6b);
        // fmt::println("   mv6c = {}", mv6c);
        // fmt::println("   mv6d = {}", mv6d);
        // fmt::println("   mv6e = {}", mv6e);
        // fmt::println("   mv7  = {}", mv7);

        CHECK(gr0(mv0) == s);
        CHECK(gr1(mv1) == v);
        CHECK(gr2(mv2) == B);
        CHECK(gr3(mv3) == ps);

        CHECK(gr0(mv5a) == s);
        CHECK(gr1(mv5a) == vec3d{});
        CHECK(gr2(mv5a) == B);
        CHECK(gr3(mv5a) == pscalar3d{});

        CHECK(gr0(mv5b) == s);
        CHECK(gr2(mv5b) == bivec3d{});

        CHECK(gr0(mv5c) == scalar3d{});
        CHECK(gr2(mv5c) == B);

        CHECK(gr0(mv5d) == s);
        CHECK(gr2(mv5d) == B);

        CHECK(gr0(mv5e) == s);
        CHECK(gr1(mv5e) == vec3d{});
        CHECK(gr2(mv5e) == B);
        CHECK(gr3(mv5e) == pscalar3d{});

        CHECK(gr0(mv6a) == scalar3d{});
        CHECK(gr1(mv6a) == v);
        CHECK(gr2(mv6a) == bivec3d{});
        CHECK(gr3(mv6a) == ps);

        CHECK(gr1(mv6b) == v);
        CHECK(gr3(mv6b) == pscalar3d{});

        CHECK(gr1(mv6c) == vec3d{});
        CHECK(gr3(mv6c) == ps);

        CHECK(gr1(mv6d) == v);
        CHECK(gr3(mv6d) == ps);

        CHECK(gr0(mv6e) == scalar3d{});
        CHECK(gr1(mv6e) == v);
        CHECK(gr2(mv6e) == bivec3d{});
        CHECK(gr3(mv6e) == ps);

        CHECK(gr0(mv7) == s);
        CHECK(gr1(mv7) == v);
        CHECK(gr2(mv7) == B);
        CHECK(gr3(mv7) == ps);

        CHECK(gr(s) == 0);
        CHECK(gr(v) == 1);
        CHECK(gr(B) == 2);
        CHECK(gr(ps) == 3);
    }

    TEST_CASE("MVec3d: fmt & cout printing")
    {
        fmt::println("MVec3d: fmt & cout printing:\n");

        mvec3d pf{1.0f, 2.00001f, 0.0f, 3.0f, 1.0f, 2.00001f, 0.0f, 3.0f};
        mvec3d pd{1.0, 2.00001, 0.0, 3.0, 1.0, 2.00001, 0.0, 3.0};

        std::cout << "    cout: pf = " << pf << std::endl;
        fmt::println("    fmt:  pf = {}", pf);
        fmt::println("    fmt:  pf = {:.4f}", pf);
        fmt::println("");

        std::cout << "    cout: pd = " << pd << std::endl;
        fmt::println("    fmt:  pd = {}", pd);
        fmt::println("    fmt:  pd = {:.4f}", pd);
        fmt::println("");

        std::vector<MVec3d<double>> vp1{{1.0, 1.0, 1.0, 2.0, 1.0, 1.0, 1.0, 2.0},
                                        {0.5, 1.5, 2.0, 2.5, 1.0, 1.0, 1.0, 2.0}};
        fmt::println("    fmt: vp1 = {}", fmt::join(vp1, ", "));
        fmt::println("    fmt: vp1 = {:g}", fmt::join(vp1, ", "));
        fmt::println("");

        CHECK(nrm_sq(pf - pd) < eps);
    }

    TEST_CASE("MVec3d: vector space and linearity tests")
    {
        fmt::println("MVec3d: vector space and linearity tests");

        // a vector space has scalar multiplication and vector addition defined
        // and is closed under these operations
        //
        // a (linear) vector space fulfills operations tested against below:

        mvec3d p0;
        mvec3d p1{0.0, 1.0, 2.0, 3.0, 0.0, 1.0, 2.0, 3.0};
        mvec3d p2{0.0, 2.0, 4.0, 6.0, 0.0, 2.0, 4.0, 6.0};
        mvec3d p3{0.0, 3.0, 6.0, 9.0, 0.0, 3.0, 6.0, 9.0};
        mvec3d p4 = -p1; // assignment using unary minus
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
        CHECK((s * t) * p1 == s * (t * p1));     // is associative w.r.t.multiplication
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
    // MVec3d<T> operations test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("MVec3d: wedge product - basic properties")
    {
        fmt::println("MVec3d: wedge product - basic properties");

        vec3d v1{1.0, 2.0, 1.0};
        vec3d v2{0.5, 3.0, 2.0};
        vec3d v3{-2.0, 6.0, 3.0};
        bivec3d B{-3.4, 2.1, 0.7};
        pscalar3d ps{1.0};

        value_t sd = 2.3;
        value_t st = -5.1;
        auto s = scalar3d{sd};
        auto t = scalar3d{st};

        CHECK(wdg(wdg(v1, v2), v3) == wdg(v1, wdg(v2, v3)));  // wdg is associative
        CHECK(wdg(v1, v1) == bivec3d{});                      // wdg=0 for collin. vectors
        CHECK(wdg(v1, v2) == -wdg(v2, v1));                   // anticommutative for vect.
        CHECK(wdg(v1, v2 + v3) == wdg(v1, v2) + wdg(v1, v3)); // wdg distributes over add.
        CHECK(wdg(v1 + v2, v3) == wdg(v1, v3) + wdg(v2, v3)); // wdg distributes over add.
        CHECK(wdg(sd * v1, v2) == wdg(v1, sd * v2)); // scalars can be factored out of wdg
        CHECK(wdg(sd * v1, v2) == sd * wdg(v1, v2)); // scalars can be factored out of wdg
        CHECK(wdg(s, t) == wdg(t, s)); // wdg between scalars equivalent to scalar mult.
        CHECK(wdg(s, t) == s * t);
        CHECK(wdg(s, v1) == wdg(v1, s));       // wdg between scalar and vector
        CHECK(wdg(s, B) == wdg(B, s));         // wdg between scalar and bivector
        CHECK(wdg(scalar3d{1.0}, I_3d) == ps); // wdg between scalar and trivector
        CHECK(wdg(I_3d, scalar3d{1.0}) == ps); // (=pseudoscalar); 1.0 is neutral element
                                               // for the wedge product
        CHECK(wdg(s, v1) == sd * v1);          // wdg between scalar and vector
    }

    TEST_CASE("MVec3d: regressive wedge product - basic properties")
    {
        fmt::println("MVec3d: regressive wedge product - basic properties");

        bivec3d B1{1.0, 2.0, 1.0};
        bivec3d B2{0.5, 3.0, 2.0};
        bivec3d B3{-2.0, 6.0, 3.0};
        vec3d v1{-3.4, 2.1, 0.7};
        vec3d v2{1, 2, 3};
        vec3d z = {-2, 3, 7};
        scalar3d sc{2.0};

        value_t sd = 2.3;
        value_t st = -5.1;
        auto s = pscalar3d{sd};
        auto t = pscalar3d{st};

        CHECK(rwdg(rwdg(B1, B2), B3) == rwdg(B1, rwdg(B2, B3))); // rwdg is associative
        CHECK(rwdg(B1, B1) == vec3d{});       // wdg=0 for coplanar bivectors
        CHECK(rwdg(B1, B2) == -rwdg(B2, B1)); // rwdg is anticommutative for bivectors
        CHECK(rwdg(B1, B2 + B3) ==
              rwdg(B1, B2) + rwdg(B1, B3)); // rwdg distributes over add.
        CHECK(rwdg(B1 + B2, B3) ==
              rwdg(B1, B3) + rwdg(B2, B3)); // rwdg distributes over add.
        CHECK(rwdg(sd * B1, B2) ==
              rwdg(B1, sd * B2)); // scalars can be factored out of wdg
        CHECK(rwdg(sd * B1, B2) ==
              sd * rwdg(B1, B2));        // scalars can be factored out of wdg
        CHECK(rwdg(s, t) == rwdg(t, s)); // rwdg between pscalars equivalent to smult.
        CHECK(rwdg(s, t) == double(s) * double(t));
        CHECK(rwdg(s, B1) == rwdg(B1, s)); // rwdg between pscalar and bivector
        CHECK(rwdg(s, v1) == rwdg(v1, s)); // rwdg between pscalar and vector
        CHECK(rwdg(sc, I_3d) == sc);       // rwdg between pscalar and scalar
        CHECK(rwdg(I_3d, sc) == sc);       // (=pseudoscalar); I_3d is neutral element
                                           // for the wedge product
        CHECK(rwdg(s, B1) == sd * B1);     // rwdg between pseudoscalar and vector
        // (I_3d is neutral element: s = sd * I_3d)

        // congruence
        CHECK(is_congruent(v1, 2.3 * v1));
        CHECK(is_congruent(v1, -12.3 * v1));
        CHECK(is_congruent(wdg(v1, v2), wdg(v2, v1)));
        CHECK_FALSE(is_congruent(v1, v2));

        // common factor axiom
        auto lhs = rwdg(wdg(v1, z), wdg(v2, z));
        auto rhs = rwdg(wdg(wdg(v1, v2), z), z);
        CHECK(lhs.x == doctest::Approx(rhs.x).epsilon(eps));
        CHECK(lhs.y == doctest::Approx(rhs.y).epsilon(eps));
        CHECK(lhs.z == doctest::Approx(rhs.z).epsilon(eps));
        CHECK(is_congruent(rwdg(wdg(v1, z), wdg(v2, z)), z));
    }

    TEST_CASE("MVec3d: geometric product - basic properties")
    {
        fmt::println("MVec3d: geometric product - basic properties");

        vec3d v1{1.0, 2.0, 1.0};
        vec3d v2{0.5, 3.0, 2.0};
        vec3d v3{-2.0, 6.0, 3.0};
        bivec3d B1{-4, 2, 1};

        value_t sd = 2.3;
        value_t st = -5.1;
        auto s = scalar3d{sd};
        auto t = scalar3d{st};

        // nrm_sq(v1) = dot(v1,v1)  for every vector
        CHECK(nrm_sq(v1) == dot(v1, v1));

        CHECK(v1 * v2 == dot(v1, v2) + wdg(v1, v2)); // valid for vectors only
        CHECK(v1 * v2 == (v2 >> v1) + wdg(v1, v2));  // contraction = dot for same grades

        // valid also for gr(B1) != gr(v1)
        CHECK(v1 * B1 == (B1 >> v1) + wdg(v1, B1));
        CHECK(B1 * v1 == (v1 << B1) + wdg(B1, v1));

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
    }

    TEST_CASE("MVec3d: one_3d as geometric-product identity")
    {
        fmt::println("MVec3d: one_3d as geometric-product identity");

        auto v = vec3d{1.0, 2.0, 1.0};
        auto B = bivec3d{-4.0, 2.0, 1.0};
        auto ps = pscalar3d{-3.0};
        auto mv = mvec3d{scalar3d{4.0}, v, B, ps};
        auto mv_e = mvec3d_e{scalar3d{4.0}, B};

        // scalar one_3d is the geometric-product unit
        CHECK(one_3d * v == v);
        CHECK(v * one_3d == v);

        // one_3d_mv is the unit of the full geometric product
        CHECK(one_3d_mv * mv == mv);
        CHECK(mv * one_3d_mv == mv);

        // one_3d_mv_e is the unit of the even-grade geometric product
        CHECK(one_3d_mv_e * mv_e == mv_e);
        CHECK(mv_e * one_3d_mv_e == mv_e);
    }

    TEST_CASE("MVec3d: geometric product tests - vec * vec")
    {
        fmt::println("MVec3d: geometric product tests - vec * vec");

        // ab = dot(a,b) + wdg(a,b) = gr0(ab) + gr2(ab)
        //
        // dot(a,b) = 0.5*(ab + ba)   (symmetric part)
        // wdg(a,b) = 0.5*(ab - ba)   (antisymmetric part)

        vec3d a{1.0, 2.0, 3.0};
        vec3d b{0.5, 3.0, -2.0};
        auto dot_ab = dot(a, b);
        auto wdg_ab = wdg(a, b);

        mvec3d mva{a};
        mvec3d mvb{b};
        auto mvab = mva * mvb;
        auto mvab_sym = 0.5 * (mva * mvb + mvb * mva);
        auto mvab_asym = 0.5 * (mva * mvb - mvb * mva);

        // fmt::println("   a = {}", a);
        // fmt::println("   b = {}", b);
        // fmt::println("   dot(a,b) = {}", dot_ab);
        // fmt::println("   wdg(a,b) = {}", wdg_ab);
        // fmt::println("");
        // fmt::println("   mva  = {}", mva);
        // fmt::println("   mvb  = {}", mvb);
        // fmt::println("   mvab = {}", mvab);
        // fmt::println("   mvab_sym  = 0.5*(mva * mvb + mvb * mva) = {}", mvab_sym);
        // fmt::println("   mvab_asym = 0.5*(mva * mvb - mvb * mva) = {}", mvab_asym);
        // fmt::println("");
        // fmt::println("   gr0(mvab) = {}", gr0(mvab));
        // fmt::println("   gr1(mvab) = {}", gr1(mvab));
        // fmt::println("   gr2(mvab) = {}", gr2(mvab));
        // fmt::println("   gr3(mvab) = {}", gr3(mvab));

        CHECK(dot_ab == gr0(mvab));
        CHECK(dot_ab == gr0(mvab_sym));
        CHECK(wdg_ab == gr2(mvab));
        CHECK(wdg_ab == gr2(mvab_asym));
    }

    TEST_CASE("MVec3d: geometric product tests - bivec * vec")
    {
        fmt::println("MVec3d: geometric product tests - bivec * vec");

        // Ab = (b << A) + wdg(A,b) = gr1(Ab) + gr3(Ab)
        //
        // (b << A) = 0.5*(Ab - Aa)   (antisymmetric part)
        // wdg(A,b) = 0.5*(Ab + Aa)   (symmetric part)

        bivec3d A{1.0, 2.0, 3.0};
        vec3d b{0.5, 3.0, -2.0};
        // auto dot_ab = dot(a, b);
        auto b_onto_A = (b << A);
        auto wdg_Ab = wdg(A, b);

        mvec3d mva{A};
        mvec3d mvb{b};
        auto mvab = mva * mvb;
        auto mvab_sym = 0.5 * (mva * mvb + mvb * mva);
        auto mvab_asym = 0.5 * (mva * mvb - mvb * mva);

        // fmt::println("");
        // fmt::println("   A = {}", A);
        // fmt::println("   b = {}", b);
        // fmt::println("   (b << A) = {}, gr1(A*b) = {}", b_onto_A, gr1(A * b));
        // fmt::println("   wdg(A,b) = {}, gr3(A*b) = {}", wdg_Ab, gr3(A * b));
        // fmt::println("");
        // fmt::println("   mva  = {}", mva);
        // fmt::println("   mvb  = {}", mvb);
        // fmt::println("   mvab = {}", mvab);
        // fmt::println("   mvab_sym  = 0.5*(mva * mvb + mvb * mva) = {}", mvab_sym);
        // fmt::println("   mvab_asym = 0.5*(mva * mvb - mvb * mva) = {}", mvab_asym);
        // fmt::println("");
        // fmt::println("   gr0(mvab) = {}", gr0(mvab));
        // fmt::println("   gr1(mvab) = {}", gr1(mvab));
        // fmt::println("   gr2(mvab) = {}", gr2(mvab));
        // fmt::println("   gr3(mvab) = {}", gr3(mvab));
        // fmt::println("");

        CHECK(b_onto_A == gr1(mvab));
        CHECK(b_onto_A == gr1(mvab_asym));
        CHECK(wdg_Ab == gr3(mvab));
        CHECK(wdg_Ab == gr3(mvab_sym));
    }

    TEST_CASE("MVec3d: geometric product tests - vec * bivec")
    {
        fmt::println("MVec3d: geometric product tests - vec * bivec");

        // a*B = (B >> a) + wdg(a,B) = gr1(aB) + gr3(aB)
        //
        // (B >> a) = 0.5*(aB - Ba)   (antisymmetric part)
        // wdg(a,B) = 0.5*(aB + Ba)   (symmetric part)

        vec3d a{1.0, 2.0, 3.0};
        bivec3d B{0.5, 3.0, -2.0};
        // auto dot_ab = dot(a, b);
        auto B_by_a = (B >> a);
        auto wdg_aB = wdg(a, B);

        mvec3d mva{a};
        mvec3d mvb{B};
        auto mvab = mva * mvb;
        auto mvab_sym = 0.5 * (mva * mvb + mvb * mva);
        auto mvab_asym = 0.5 * (mva * mvb - mvb * mva);

        // fmt::println("");
        // fmt::println("   a = {}", a);
        // fmt::println("   B = {}", B);
        // fmt::println("   (B >> a) = {}", B_by_a);
        // fmt::println("   wdg(a,b) = {}", wdg_aB);
        // fmt::println("");
        // fmt::println("   mva  = {}", mva);
        // fmt::println("   mvb  = {}", mvb);
        // fmt::println("   mvab = {}", mvab);
        // fmt::println("   mvab_sym  = 0.5*(mva * mvb + mvb * mva) = {}", mvab_sym);
        // fmt::println("   mvab_asym = 0.5*(mva * mvb - mvb * mva) = {}", mvab_asym);
        // fmt::println("");
        // fmt::println("   gr0(mvab) = {}", gr0(mvab));
        // fmt::println("   gr1(mvab) = {}", gr1(mvab));
        // fmt::println("   gr2(mvab) = {}", gr2(mvab));
        // fmt::println("   gr3(mvab) = {}", gr3(mvab));
        // fmt::println("");

        CHECK(B_by_a == gr1(mvab));
        CHECK(B_by_a == gr1(mvab_asym));
        CHECK(wdg_aB == gr3(mvab));
        CHECK(wdg_aB == gr3(mvab_sym));
    }

    TEST_CASE("MVec3d: geometric product - combinatorial tests")
    {
        fmt::println("MVec3d: geometric product - combinatorial tests");

        scalar3d s1{3.0};
        scalar3d s2{-1.5};
        vec3d v1{1.0, 2.0, 3.0};
        vec3d v2{0.5, 3.0, -2.0};
        bivec3d b1{-1.0, -3.0, -5.0};
        bivec3d b2{2.0, 0.5, -4.0};
        pscalar3d ps1{-5.0};
        pscalar3d ps2{2.0};

        // checks all ctor combinations and equivalence of simplified products with
        // geometric product of a fully populated multivector
        //
        // assumption: the geometric product of a fully populated multivector serves
        // as
        //             reference and is correctly implemented
        //             results are relative to full geometric product

        // MVec3d_E * MVec3d
        CHECK(mvec3d{s1, b1} * mvec3d{s1, v1, b1, ps1} ==
              mvec3d{mvec3d_e{s1, b1} * mvec3d{s1, v1, b1, ps1}});

        // MVec3d * MVec3d_E
        CHECK(mvec3d{s1, v1, b1, ps1} * mvec3d{s1, b1} ==
              mvec3d{mvec3d{s1, v1, b1, ps1} * mvec3d_e{s1, b1}});

        // MVec3d_E * MVec3d_E
        CHECK(mvec3d{s1, b1} * mvec3d{s2, b2} ==
              mvec3d{mvec3d_e{s1, b1} * mvec3d_e{s2, b2}});

        // MVec3d_U * MVec3d_U
        CHECK(mvec3d{v1, ps1} * mvec3d{v2, ps2} ==
              mvec3d{mvec3d_u{v1, ps1} * mvec3d_u{v2, ps2}});

        // MVec3d_E * MVec3d_U
        CHECK(mvec3d{s1, b1} * mvec3d{v2, ps2} ==
              mvec3d{mvec3d_e{s1, b1} * mvec3d_u{v2, ps2}});

        // MVec3d_U * MVec3d_E
        CHECK(mvec3d{v1, ps1} * mvec3d{s2, b2} ==
              mvec3d{mvec3d_u{v1, ps1} * mvec3d_e{s2, b2}});

        // MVec3d_E * BiVec3d
        CHECK(mvec3d{s1, b1} * mvec3d{b2} == mvec3d{mvec3d_e{s1, b1} * mvec3d{b2}});

        // BiVec3d * MVec3d_E
        CHECK(mvec3d{b1} * mvec3d{s2, b2} == mvec3d{mvec3d{b1} * mvec3d_e{s2, b2}});

        // MVec3d_E * Vec3d
        CHECK(mvec3d{s1, b1} * mvec3d{v2} == mvec3d{mvec3d_e{s1, b1} * mvec3d{v2}});

        // Vec3d * MVec3d_E
        CHECK(mvec3d{v1} * mvec3d{s2, b2} == mvec3d{mvec3d{v1} * mvec3d_e{s2, b2}});

        // MVec3d_U * BiVec3d
        CHECK(mvec3d{v1, ps1} * mvec3d{b2} == mvec3d{mvec3d_u{v1, ps1} * mvec3d{b2}});

        // BiVec3d * MVec3d_U
        CHECK(mvec3d{b1} * mvec3d{v2, ps2} == mvec3d{mvec3d{b1} * mvec3d_u{v2, ps2}});

        // BiVec3d * BiVec3d
        CHECK(mvec3d{b1} * mvec3d{b2} == mvec3d{b1 * b2});

        // BiVec3d * Vec3d
        CHECK(mvec3d{b1} * mvec3d{v1} == mvec3d{b1 * v1});

        // Vec3d * BiVec3d
        CHECK(mvec3d{v1} * mvec3d{b1} == mvec3d{v1 * b1});

        // Vec3d * Vec3d
        CHECK(mvec3d{v1} * mvec3d{v2} == mvec3d{v1 * v2});

        // PScalar3d * MVec3d
        CHECK(mvec3d{ps1} * mvec3d{s2, v2, b2, ps2} ==
              mvec3d{ps1 * mvec3d{s2, v2, b2, ps2}});

        // MVec3d * Pscalar3d
        CHECK(mvec3d{s1, v1, b1, ps1} * mvec3d{ps2} ==
              mvec3d{mvec3d{s1, v1, b1, ps1} * ps2});

        // PScalar3d * MVec3d_E
        CHECK(mvec3d{ps1} * mvec3d{s2, b2} == mvec3d{ps1 * mvec3d_e{s2, b2}});

        // MVec3d_E * Pscalar3d
        CHECK(mvec3d{s1, b1} * mvec3d{ps2} == mvec3d{mvec3d_e{s1, b1} * ps2});

        // PScalar3d * MVec3d_U
        CHECK(mvec3d{ps1} * mvec3d{v2, ps2} == mvec3d{ps1 * mvec3d_u{v2, ps2}});

        // MVec3d_U * Pscalar3d
        CHECK(mvec3d{v1, ps1} * mvec3d{ps2} == mvec3d{mvec3d_u{v1, ps1} * ps2});

        // PScalar3d * BiVec3d
        CHECK(mvec3d{ps1} * mvec3d{b2} == mvec3d{ps1 * b2});

        // BiVec3d * Pscalar3d
        CHECK(mvec3d{b1} * mvec3d{ps2} == mvec3d{b1 * ps2});

        // PScalar3d * Vec3d
        CHECK(mvec3d{ps1} * mvec3d{v2} == mvec3d{ps1 * v2});

        // Vec3d * Pscalar3d
        CHECK(mvec3d{v1} * mvec3d{ps2} == mvec3d{v1 * ps2});

        // Pscalar3d * Pscalar3d
        CHECK(mvec3d{ps1} * mvec3d{ps2} == mvec3d{ps1 * ps2});

        // Scalar * Scalar
        CHECK(mvec3d{s1} * mvec3d{s2} == mvec3d{s1 * s2});
    }

    TEST_CASE("MVec3d: geometric product tests - recovering vectors from the"
              "geometric product")
    {
        fmt::println("MVec3d: geometric product tests - recovering vectors from the "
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

        vec3d a{1.0, 2.0, 3.0};
        vec3d b{0.5, 3.0, -4.0};
        mvec3d mva{a};
        mvec3d mvb{b};

        auto dot_ab = dot(a, b);
        auto wdg_ab = wdg(a, b);
        mvec3d C = a * b;
        mvec3d Cm = mva * mvb;
        mvec3d Cd{scalar3d(dot_ab), wdg_ab};

        mvec3d gpr_right = C * mvec3d{inv(b)};
        mvec3d gpr_left = mvec3d{inv(a)} * C;

        // fmt::println("   a                           = {}", a);
        // fmt::println("   b                           = {}", b);
        // fmt::println("   C  = a * b                  = {}", C);
        // fmt::println("   Cm = mva * mvb              = {}", Cm);
        // fmt::println("   Cd = mv(dot(a,b), wdg(a,b)) = {}", Cd);
        // fmt::println("");
        // fmt::println("   C * bi = gpr_right = {}", gpr_right);
        // fmt::println("   ai * C = gpr_left  = {}", gpr_left);
        // fmt::println("   gr1(gpr_right) = a = {}", gr1(gpr_right));
        // fmt::println("   gr1(gpr_left)  = b = {}", gr1(gpr_left));

        CHECK(C == Cm);
        CHECK(C == Cd);
        CHECK(a == gr1(gpr_right));
        CHECK(b == gr1(gpr_left));

        auto m = mvec2d{13.0, -27.0, 3.0, 5.0};
        auto prd = m * inv(m);
        CHECK(abs(gr0(prd) - 1.0) < eps);
        CHECK(nrm(gr1(prd)) < eps);
        CHECK(abs(gr2(prd) - 0.0) < eps);
    }


    TEST_CASE("MVec3d: geometric product - link to inner and outer products")
    {
        fmt::println("MVec3d: geometric product - link to inner and outer products");
        vec3d u{1.0, 2.0, 3.0};

        scalar3d s{3};
        vec3d v{-3.0, 2.5, -0.5};
        bivec3d B{2.5, 3.5, 1.5};
        pscalar3d ps{4.0};

        // fmt::println("");
        // fmt::println("u = {}", u);
        // fmt::println("s = {}", s);
        // fmt::println("v = {}", v);
        // fmt::println("B = {}", B);
        // fmt::println("ps = {}", ps);
        // fmt::println("");

        // fmt::println("");
        // fmt::println("scalar case: ");
        CHECK(u * s == gr1((s >> u) + wdg(u, s)));
        CHECK(u * s == gr1(rwdg(s, dual(u)) + wdg(u, s)));

        // fmt::println("");
        // fmt::println("u * s = {}", u * s);
        // fmt::println("");
        // fmt::println("(s >> u) = {}", (s >> u));
        // fmt::println("wdg(u, s) = {}", wdg(u, s));
        // fmt::println("(s >> u) + wdg(u, s) = {}", (s >> u) + wdg(u, s));
        // fmt::println("gr1((s >> u) + wdg(u, s)) = {}", gr1((s >> u) + wdg(u, s)));
        // fmt::println("");
        // fmt::println("dual(u) = {}", dual(u));
        // fmt::println("rwdg(s,dual(u))= {}", rwdg(s, dual(u)));
        // fmt::println("wdg(u, s) = {}", wdg(u, s));
        // fmt::println("rwdg(s,dual(u)) + wdg(u, s) = {}", rwdg(s, dual(u)) + wdg(u, s));
        // fmt::println("gr1(rwdg(s,dual(u)) + wdg(u, s)) = {}",
        //              gr1(rwdg(s, dual(u)) + wdg(u, s)));
        // fmt::println("");

        CHECK(s * u == gr1((u << s) + wdg(s, u)));
        CHECK(s * u == gr1(rwdg(dual(u), s) + wdg(s, u)));

        // fmt::println("");
        // fmt::println("s * u = {}", s * u);
        // fmt::println("");
        // fmt::println("(u << s) = {}", (u << s));
        // fmt::println("wdg(s, u) = {}", wdg(s, u));
        // fmt::println("(u << s) + wdg(s, u) = {}", (u << s) + wdg(s, u));
        // fmt::println("gr1((u << s) + wdg(s, u)) = {}", gr1((u << s) + wdg(s, u)));
        // fmt::println("");
        // fmt::println("dual(u) = {}", dual(u));
        // fmt::println("rwdg(dual(u), s)= {}", rwdg(dual(u), s));
        // fmt::println("wdg(s, u) = {}", wdg(s, u));
        // fmt::println("rwdg(ldual(u), s) + wdg(s, u) = {}", rwdg(dual(u), s) + wdg(s,
        // u)); fmt::println("gr1(rwdg(dual(u), s) + wdg(s, u)) = {}",
        //              gr1(rwdg(dual(u), s) + wdg(s, u)));
        // fmt::println("");

        // fmt::println("");
        // fmt::println("vector case: ");
        CHECK(u * v == (v >> u) + wdg(u, v));
        CHECK(u * v == rwdg(v, dual(u)) + wdg(u, v));

        // fmt::println("");
        // fmt::println("u * v = {}", u * v);
        // fmt::println("");
        // fmt::println("(v >> u) = {}", (v >> u));
        // fmt::println("wdg(u, v) = {}", wdg(u, v));
        // fmt::println("(v >> u) + wdg(u, v) = {}", (v >> u) + wdg(u, v));
        // fmt::println("");
        // fmt::println("dual(u) = {}", dual(u));
        // fmt::println("rwdg(v,dual(u))= {}", rwdg(v, dual(u)));
        // fmt::println("wdg(u, v) = {}", wdg(u, v));
        // fmt::println("rwdg(v,dual(u)) + wdg(u, v) = {}", rwdg(v, dual(u)) + wdg(u, v));
        // fmt::println("");

        CHECK(v * u == (u << v) + wdg(v, u));
        CHECK(v * u == rwdg(dual(u), v) + wdg(v, u));

        // fmt::println("");
        // fmt::println("v * u = {}", v * u);
        // fmt::println("");
        // fmt::println("(u << v) = {}", (u << v));
        // fmt::println("wdg(v, u) = {}", wdg(v, u));
        // fmt::println("(u << v) + wdg(v, u) = {}", (u << v) + wdg(v, u));
        // fmt::println("");
        // fmt::println("dual(u) = {}", dual(u));
        // fmt::println("rwdg(dual(u), v)= {}", rwdg(dual(u), v));
        // fmt::println("wdg(v, u) = {}", wdg(v, u));
        // fmt::println("rwdg(dual(u), v) + wdg(v, u) = {}", rwdg(dual(u), v) + wdg(v,
        // u)); fmt::println("");

        // fmt::println("");
        // fmt::println("bivector case: ");
        CHECK(u * B == (B >> u) + wdg(u, B));
        CHECK(u * B == rwdg(B, dual(u)) + wdg(u, B));

        // fmt::println("");
        // fmt::println("u * B = {}", u * B);
        // fmt::println("");
        // fmt::println("(B >> u) = {}", (B >> u));
        // fmt::println("wdg(u, B) = {}", wdg(u, B));
        // fmt::println("(B >> u) + wdg(u, B) = {}", (B >> u) + wdg(u, B));
        // fmt::println("");
        // fmt::println("dual(u) = {}", dual(u));
        // fmt::println("rwdg(B,dual(u))= {}", rwdg(B, dual(u)));
        // fmt::println("wdg(u, B) = {}", wdg(u, B));
        // fmt::println("rwdg(B,dual(u)) + wdg(u, B) = {}", rwdg(B, dual(u)) + wdg(u, B));
        // fmt::println("");

        CHECK(B * u == (u << B) + wdg(B, u));
        CHECK(B * u == rwdg(dual(u), B) + wdg(B, u));

        // fmt::println("");
        // fmt::println("B * u = {}", B * u);
        // fmt::println("");
        // fmt::println("(u << B) = {}", (u << B));
        // fmt::println("wdg(B, u) = {}", wdg(B, u));
        // fmt::println("(u << B) + wdg(B, u) = {}", (u << B) + wdg(B, u));
        // fmt::println("");
        // fmt::println("dual(u) = {}", dual(u));
        // fmt::println("rwdg(dual(u), B)= {}", rwdg(dual(u), B));
        // fmt::println("wdg(B, u) = {}", wdg(B, u));
        // fmt::println("rwdg(dual(u), B) + wdg(B, u) = {}", rwdg(dual(u), B) + wdg(B,
        // u)); fmt::println("");

        // fmt::println("");
        // fmt::println("pscalar case: ");
        CHECK(u * ps == gr2((ps >> u) + wdg(u, ps)));
        CHECK(u * ps == gr2(rwdg(ps, dual(u)) + wdg(u, ps)));

        // fmt::println("");
        // fmt::println("u * ps = {}", u * ps);
        // fmt::println("");
        // fmt::println("(ps >> u) = {}", (ps >> u));
        // fmt::println("wdg(u, ps) = {}", wdg(u, ps));
        // fmt::println("(ps >> u) + wdg(u, ps) = {}", (ps >> u) + wdg(u, ps));
        // fmt::println("gr1((ps >> u) + wdg(u, ps)) = {}", gr2((ps >> u) + wdg(u, ps)));
        // fmt::println("");
        // fmt::println("dual(u) = {}", dual(u));
        // fmt::println("rwdg(ps,dual(u))= {}", rwdg(ps, dual(u)));
        // fmt::println("wdg(u, ps) = {}", wdg(u, ps));
        // fmt::println("rwdg(ps,dual(u)) + wdg(u, ps) = {}",
        //              rwdg(ps, dual(u)) + wdg(u, ps));
        // fmt::println("gr2(rwdg(ps,dual(u)) + wdg(u, ps)) = {}",
        //              gr2(rwdg(ps, dual(u)) + wdg(u, ps)));
        // fmt::println("");

        CHECK(ps * u == gr2((u << ps) + wdg(ps, u)));
        CHECK(ps * u == gr2(rwdg(dual(u), ps) + wdg(ps, u)));

        // fmt::println("");
        // fmt::println("ps * u = {}", ps * u);
        // fmt::println("");
        // fmt::println("(u << ps) = {}", (u << ps));
        // fmt::println("wdg(ps, u) = {}", wdg(ps, u));
        // fmt::println("(u << ps) + wdg(ps, u) = {}", (u << ps) + wdg(ps, u));
        // fmt::println("gr1((u << ps) + wdg(ps, u)) = {}", gr2((u << ps) + wdg(ps, u)));
        // fmt::println("");
        // fmt::println("dual(u) = {}", dual(u));
        // fmt::println("rwdg(dual(u), ps)= {}", rwdg(dual(u), ps));
        // fmt::println("wdg(ps, u) = {}", wdg(ps, u));
        // fmt::println("rwdg(dual(u), ps) + wdg(ps, u) = {}",
        //              rwdg(dual(u), ps) + wdg(ps, u));
        // fmt::println("gr2(rwdg(dual(u), ps) + wdg(ps, u)) = {}",
        //              gr2(rwdg(dual(u), ps) + wdg(ps, u)));
        // fmt::println("");

        // fmt::println("");
    }

    TEST_CASE("MVec3d: geometric product tests - equivalence tests")
    {
        fmt::println("MVec3d: geometric product tests - equivalence tests");

        vec3d a{1.0, 2.0, 3.0};
        vec3d b{0.5, 3.0, -4.0};
        mvec3d mva{a};
        mvec3d mvb{b};

        bivec3d A{1.0, 2.0, 3.0};
        bivec3d B{0.5, 3.0, -4.0};
        mvec3d mvA{A};
        mvec3d mvB{B};

        auto dot_ab = dot(a, b);
        auto wdg_ab = wdg(a, b);

        auto b_onto_A = (b << A);
        auto wdg_Ab = wdg(A, b);

        auto B_by_a = (B >> a);
        auto wdg_aB = wdg(a, B);

        mvec3d_e ab = a * b;
        mvec3d abm = mva * mvb;
        mvec3d abd{scalar3d{dot_ab}, wdg_ab};

        mvec3d_u Ab = A * b;
        mvec3d Abm = mvA * mvb;
        mvec3d Abd{b_onto_A, wdg_Ab};

        mvec3d_u aB = a * B;
        mvec3d aBm = mva * mvB;
        mvec3d aBd{B_by_a, wdg_aB};

        // fmt::println("");
        // fmt::println("   a                                = {}", a);
        // fmt::println("   mva                              = {}", mva);
        // fmt::println("   b                                = {}", b);
        // fmt::println("   mvb                              = {}", mvb);
        // fmt::println("   ab  = mvec3d_e(a * b)            = {}", ab);
        // fmt::println("   abm = mva * mvb                  = {}", abm);
        // fmt::println("   abd = mvec3d(dot(a,b), wdg(a,b)) = {}", abd);
        // fmt::println("");
        // fmt::println("   A                                = {}", A);
        // fmt::println("   mvA                              = {}", mvA);
        // fmt::println("   b                                = {}", b);
        // fmt::println("   mvb                              = {}", mvb);
        // fmt::println("   Ab  = mvec3d_u(A * b)            = {}", Ab);
        // fmt::println("   Abm = mvA * mvb                  = {}", Abm);
        // fmt::println("   Abd = mvec3d((b << A), wdg(A,b)) = {}", Abd);
        // fmt::println("");
        // fmt::println("   a                                = {}", a);
        // fmt::println("   mva                              = {}", mva);
        // fmt::println("   B                                = {}", B);
        // fmt::println("   mvB                              = {}", mvB);
        // fmt::println("   aB  = mvec3d_u(a * B)            = {}", aB);
        // fmt::println("   aBm = mva * mvB                  = {}", aBm);
        // fmt::println("   aBd = mvec3d((B >> a), wdg(a,B)) = {}", aBd);
        // fmt::println("");

        CHECK(gr0(ab) == gr0(abm));
        CHECK(gr1(abm) == vec3d{});
        CHECK(gr2(ab) == gr2(abm));
        CHECK(gr3(abm) == pscalar3d{0.0});

        CHECK(gr0(ab) == gr0(abd));
        CHECK(gr1(abd) == vec3d{});
        CHECK(gr2(ab) == gr2(abd));
        CHECK(gr3(abd) == pscalar3d{0.0});

        CHECK(gr0(Abm) == 0);
        CHECK(gr1(Ab) == gr1(Abm));
        CHECK(gr2(Abm) == bivec3d{});
        CHECK(gr3(Ab) == gr3(Abm));

        CHECK(gr0(Abd) == 0);
        CHECK(gr1(Ab) == gr1(Abd));
        CHECK(gr2(Abd) == bivec3d{});
        CHECK(gr3(Ab) == gr3(Abd));

        CHECK(gr0(aBm) == 0);
        CHECK(gr1(aB) == gr1(aBm));
        CHECK(gr2(aBm) == bivec3d{});
        CHECK(gr3(aB) == gr3(aBm));

        CHECK(gr0(aBd) == 0);
        CHECK(gr1(aB) == gr1(aBd));
        CHECK(gr2(aBd) == bivec3d{});
        CHECK(gr3(aB) == gr3(aBd));
    }

    TEST_CASE("MVec3d: assignment tests")
    {
        fmt::println("MVec3d: assignment tests");

        vec3d v1{1.0, 2.0, 3.0};
        vec3d v2{0.5, 1.0, 1.5};
        vec3d v3{0.5, 1.0, -4.5};
        bivec3d b1{1.0, 2.0, 3.0};

        mvec3d mv1{0.0, 1.0, 2.0, 3.0, 23.0, 31.0, 12.0, 123.0};
        mvec3d mv2{0.0, 0.5, 1.0, 1.5, 11.5, 15.5, 6.0, 61.5};
        mvec3d mv3{mv1};
        mvec3d mv4 = mv2;

        mvec3d mv5(scalar3d(5.0));
        mvec3d mv6(pscalar3d(6.0));
        mvec3d mv7{v1};
        mvec3d mv8{b1};
        mvec3d mv9{scalar3d{dot(v1, v3)}, wdg(v1, v3)};

        mvec3d mv10{v1, pscalar3d(10.0)};
        // This must not compile! Implict conversion to vec3d possible
        // possible solution: explicitly deleted constructor for MVec3d
        // mvec3d mv11{b1, pscalar3d_t(10.0)};

        // this does not compile (which is fine, a base cannot convert to derived)
        // mvec3d mv12{scalar3d(10.0), v1};

        // fmt::println("   v1 = {}", v1);
        // fmt::println("   v2 = {}", v2);
        // fmt::println("");
        // fmt::println("   mv1 = {}", mv1);
        // fmt::println("   mv2 = {}", mv2);
        // fmt::println("   mv3 = {}", mv3);
        // fmt::println("   mv4 = {}", mv4);
        // fmt::println("   mv5 = {}", mv5);
        // fmt::println("   mv6 = {}", mv6);
        // fmt::println("");
        // fmt::println("   gr1(mv1) = {}", gr1(mv1));
        // fmt::println("   gr1(mv2) = {}", gr1(mv2));
        // fmt::println("   gr1(mv3) = {}", gr1(mv3));
        // fmt::println("   gr1(mv3) = {}", gr1(mv4));
        // fmt::println("");
        // fmt::println("   v1 = {}", v1);
        // fmt::println("   mv7 = v1 = {}", mv7);
        // fmt::println("   b1 = {}", b1);
        // fmt::println("   mv8 = b1 = {}", mv8);
        // fmt::println("");
        // fmt::println("   mv9 = {}", mv9);
        // fmt::println("   mv10 = {}", mv10);

        CHECK(gr1(mv1) == v1);
        CHECK(gr1(mv2) == v2);
        CHECK(gr1(mv3) == v1);
        CHECK(gr1(mv4) == v2);
        CHECK(gr0(mv5) == 5.0);
        CHECK(gr3(mv6) == 6.0);
        CHECK(mv1 == mv3);
        CHECK(mv4 == mv2);
        CHECK(gr1(mv7) == v1);
        CHECK(gr2(mv8) == b1);
        CHECK(gr0(mv9) == dot(v1, v3));
        CHECK(gr2(mv9) == wdg(v1, v3));
        CHECK(gr1(mv10) == v1);
        CHECK(gr3(mv10) == 10.0);
    }

    TEST_CASE("MVec3d: bivector product properties")
    {
        fmt::println("MVec3d: bivector product properties");

        bivec3d b1{1.0, 2.0, 3.0};
        mvec3d mb1{b1};
        bivec3d b2{-3.0, 1.0, 2.0};
        mvec3d mb2{b2};

        auto gpr12_m = mb1 * mb2;
        auto gpr21_m = mb2 * mb1;
        auto gpr12_m_sym = 0.5 * (gpr12_m + gpr21_m);
        auto gpr12_m_asym = 0.5 * (gpr12_m - gpr21_m);

        auto gpr12_d = b1 * b2;
        auto gpr21_d = b2 * b1;
        auto gpr12_d_sym = 0.5 * (gpr12_d + gpr21_d);
        auto gpr12_d_asym = 0.5 * (gpr12_d - gpr21_d);

        // fmt::println("   b1  = {}", b1);
        // fmt::println("   mb1 = {}", mb1);
        // fmt::println("   b2  = {}", b2);
        // fmt::println("   mb2 = {}", mb2);
        // fmt::println("");
        // fmt::println("   dot(b1, b2) = {}", dot(b1, b2));
        // fmt::println("   cmt(b1, b2) = {}", cmt(b1, b2));
        // fmt::println("   dot(b2, b1) = {}", dot(b2, b1));
        // fmt::println("   cmt(b2, b1) = {}", cmt(b2, b1));
        // fmt::println("");
        // fmt::println("   gpr12_m = mb1 * mb2 = {}", gpr12_m);
        // fmt::println("   gpr21_m = mb2 * mb1 = {}", gpr21_m);
        // fmt::println("   gpr12_m_sym  = 0.5*(gpr12_d + gpr21_d) = {}",
        // gpr12_m_sym); fmt::println("   gpr12_m_asym = 0.5*(gpr12_m - gpr21_m) =
        // {}", gpr12_m_asym); fmt::println(""); fmt::println("   gpr12_d = b1 * b2 =
        // {} ", gpr12_d); fmt::println("   gpr21_d = b2 * b1) = {} ", gpr21_d);
        // fmt::println("   gpr12_d_sym  = 0.5*(gpr12_d + gpr21_d) = {}",
        // gpr12_d_sym); fmt::println("   gpr12_d_asym = 0.5*(gpr12_d - gpr21_d) =
        // {}", gpr12_d_asym); fmt::println("");

        CHECK(gr2(mb1) == b1);

        // just to silence unused variable warnings
        CHECK(gpr12_m_sym == 0.5 * (gpr12_m + gpr21_m));
        CHECK(gpr12_m_asym == 0.5 * (gpr12_m - gpr21_m));
        CHECK(gpr12_d_sym == 0.5 * (gpr12_d + gpr21_d));
        CHECK(gpr12_d_asym == 0.5 * (gpr12_d - gpr21_d));
    }

    ////////////////////////////////////////////////////////////////////////////////
    // MVec3d_E<T> and MVec3d_U<T> operations test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("MVec3d_E/_U: modelling even and odd parts of 3d algebra - basics")
    {
        fmt::println("MVec3d_E/_U: modelling even and odd parts of 3d algebra - basics");

        // defining a complex number in all three forms as multivector
        auto u = normalize(vec3d{1.0, 0.0, 0.0});
        auto v =
            normalize(vec3d(std::cos(pi / 12), std::sin(pi / 12), 0.0)); // unit vec +15%
        auto angle_uv = angle(u, v);
        auto B = wdg(u, v); // normalized bivector describing the plane spanned by u and v

        auto my_exp = exp(-B * angle_uv);
        auto my_rot = get_rotor(B, 2.0 * angle_uv);

        // definition of rotor used here: B = u^v
        // => B determines the meaning of the positive sign of the rotation
        //
        auto R_m =
            mvec3d(exp(-B * angle_uv)); // Rotor formed by u and v (normalized bivector)
        auto Rr_m = mvec3d(rev(R_m));   // and its reverse

        auto c = vec3d{1.0, 1.0, 1.0};
        auto c_m = mvec3d{c};

        auto c_tmp_m = R_m * c_m;
        auto c_rot_m = c_tmp_m * Rr_m;

        auto R = exp(-B * angle_uv); // Rotor formed by u and v (normalized bivector)
        auto Rr = rev(R);            // and its reverse

        auto c_tmp_l = R * c;
        auto c_rot_u_l = c_tmp_l * Rr;
        auto c_rot_l = gr1(c_rot_u_l);
        // due to symmetry of R and Rr the gr3(c_rot) part will be zero
        // and thus can be assumed to be zero for further computations

        auto c_tmp_r = c * Rr;
        auto c_rot_u_r = R * c_tmp_r;
        auto c_rot_r = gr1(c_rot_u_r);
        // due to symmetry of R and Rr the gr3(c_rot) part will be zero
        // and thus can be assumed to be zero for further computations

        auto angle_c_c_rot = angle(c, c_rot_l); // not that easy in 3D!
        // (angle in plane of both vectors is not the angle in the plane
        // represented by the bivector!)
        // => requires projection of vectors onto plane and then taking
        // the angle between the projected vectors to be correct (bivector angle!)

        auto c_proj = project_onto(c, B);
        auto c_rot_proj = project_onto(c_rot_l, B);
        auto angle_proj = angle(c_proj, c_rot_proj);

        // fmt::println("   u                     = {: .3}", u);
        // fmt::println("   v                     = {: .3}", v);
        // fmt::println("   B = u^v = wdg(u,v)    = {: .3}", B);
        // fmt::println("   angle(u,v)            = {: .3}°", rad2deg(angle_uv));
        // fmt::println("   sin(angle(u,v))       = {: .3}", std::sin(angle_uv));
        // fmt::println("");
        // fmt::println("   c                     = {: .3}", c);
        // fmt::println("");
        // fmt::println("Implemented as full multivector operation:");
        // fmt::println("   R_m  = mvec3d(exp(-B,angle_uv))  = {: .3}", R_m);
        // fmt::println("   Rr_m = rev(R_m)                  = {: .3}", Rr_m);
        // fmt::println("   Rr_m*R_m                         = {: .3}", Rr_m * R_m);
        // fmt::println("   c_m                              = {: .3}", c_m);
        // fmt::println("   c_tmp_m = R_m*c_m                = {: .3}", c_tmp_m);
        // fmt::println("   c_rot_m = c_tmp_m*Rr_m           = {: .3}", c_rot_m);
        // fmt::println("   gr1(c_rot_m)                     = {: .3}", gr1(c_rot_m));
        // fmt::println("");
        // fmt::println("Implemented as reduced grade multivector operation:");
        // fmt::println("   R  = exp(-B,angle_uv)            = {: .3}", R);
        // fmt::println("   Rr = rev(R)                      = {: .3}", Rr);
        // fmt::println("   my_exp = exp(-B, angle_uv)       = {: .3}", my_exp);
        // fmt::println("   my_rot = get_rotor(B, 2*angle_uv)    = {: .3}", my_rot);
        // fmt::println("");
        // fmt::println("Left multiplication of rotor first:");
        // fmt::println("   c_tmp_l = R*c            = {: .3}", c_tmp_l);
        // fmt::println("   c_rot_u_l = c_tmp_l*Rr   = {: .3}", c_rot_u_l);
        // fmt::println("   c_rot_l = gr1(c_rot_u_l) = {: .3}", c_rot_l);
        // fmt::println("");
        // fmt::println("Right multiplication of rotor first:");
        // fmt::println("   c_tmp_r = c*Rr           = {: .3}", c_tmp_r);
        // fmt::println("   c_rot_u_r = R*c_tmp_r    = {: .3}", c_rot_u_r);
        // fmt::println("   c_rot_r = gr1(c_rot_u_r) = {: .3}", c_rot_r);
        // fmt::println("");
        // fmt::println("   angle(c, c_rot_l) = {: .3}°", rad2deg(angle_c_c_rot));
        // fmt::println("   angle(projected)  = {: .3}°", rad2deg(angle_proj));
        // fmt::println("");
        // fmt::println("direct calclulation:");
        // fmt::println("   c_rot = rotate(c,R)          = {: .3}", rotate(c, R));

        CHECK(std::abs(nrm(rotate(c, R)) - nrm(c)) < eps * nrm(c));
        auto const rot_c = rotate(c, R);
        auto const rot_c_m = gr1(c_rot_m);
        auto const rot_c_list = rotate(std::vector{c}, R)[0]; // (by the matrix of R)
        CHECK(std::abs(rot_c_m.x - rot_c.x) < eps * nrm(rot_c));
        CHECK(std::abs(rot_c_m.y - rot_c.y) < eps * nrm(rot_c));
        CHECK(std::abs(rot_c_m.z - rot_c.z) < eps * nrm(rot_c));
        CHECK(std::abs(rot_c_list.x - rot_c.x) < eps * nrm(rot_c));
        CHECK(std::abs(rot_c_list.y - rot_c.y) < eps * nrm(rot_c));
        CHECK(std::abs(rot_c_list.z - rot_c.z) < eps * nrm(rot_c));
        // using I_3d approach:
        auto const rot_x_I =
            rotate(vec3d{1.0, 0.0, 0.0}, get_rotor(e3_3d * I_3d, pi / 4));
        auto const ref_xy = normalize(vec3d{1.0, 1.0, 0.0});
        CHECK(std::abs(rot_x_I.x - ref_xy.x) < eps * nrm(ref_xy));
        CHECK(std::abs(rot_x_I.y - ref_xy.y) < eps * nrm(ref_xy));
        CHECK(std::abs(rot_x_I.z - ref_xy.z) < eps * nrm(ref_xy));
        // using a bivector directly:
        auto const rot_x_bv = rotate(vec3d{1.0, 0.0, 0.0}, get_rotor(e12_3d, pi / 4));
        CHECK(std::abs(rot_x_bv.x - ref_xy.x) < eps * nrm(ref_xy));
        CHECK(std::abs(rot_x_bv.y - ref_xy.y) < eps * nrm(ref_xy));
        CHECK(std::abs(rot_x_bv.z - ref_xy.z) < eps * nrm(ref_xy));

        // direct rotation of a bivector
        auto const rot_bv = rotate(bivec3d{0.0, 0.0, 1.0}, get_rotor(e23_3d, pi / 2));
        CHECK(std::abs(rot_bv.x - (-e31_3d).x) < eps * nrm(-e31_3d));
        CHECK(std::abs(rot_bv.y - (-e31_3d).y) < eps * nrm(-e31_3d));
        CHECK(std::abs(rot_bv.z - (-e31_3d).z) < eps * nrm(-e31_3d));

        // example see Macdonald "Linear and Geometric Algebra", Exercise 7.12, p. 127
        auto Bv =
            wdg(e2_3d, e1_3d + std::sqrt(3.0) * e3_3d); // bivector describing the plane
        CHECK(abs(nrm(Bv) - 2.0) < eps * 2.0);
        auto const rot_Bv = rotate(Bv, get_rotor(e31_3d, pi / 3));
        auto const ref_Bv = -2.0 * e12_3d;
        CHECK(std::abs(rot_Bv.x - ref_Bv.x) < eps * nrm(ref_Bv));
        CHECK(std::abs(rot_Bv.y - ref_Bv.y) < eps * nrm(ref_Bv));
        CHECK(std::abs(rot_Bv.z - ref_Bv.z) < eps * nrm(ref_Bv));
        auto const rot_Bv_list = rotate(std::vector{Bv}, get_rotor(e31_3d, pi / 3))[0];
        CHECK(std::abs(rot_Bv_list.x - rot_Bv.x) < eps * nrm(rot_Bv));
        CHECK(std::abs(rot_Bv_list.y - rot_Bv.y) < eps * nrm(rot_Bv));
        CHECK(std::abs(rot_Bv_list.z - rot_Bv.z) < eps * nrm(rot_Bv));

        // just to silence unused variable warnings
        CHECK(my_exp == exp(-B * angle_uv));
        CHECK(my_rot == get_rotor(B, 2.0 * angle_uv));
        CHECK(c_rot_r == gr1(c_rot_u_r));
        CHECK(angle_c_c_rot == angle(c, c_rot_l));
        CHECK(angle_proj == angle(c_proj, c_rot_proj));
    }

    TEST_CASE("MVec3d: dualization")
    {
        fmt::println("MVec3d: dualization");

        vec3d v{1.0, 2.0, 3.0};                                   // 3d vector
        bivec3d B{10.0, 20.0, 30.0};                              // 3d bivector
        mvec3d vm{100.0, 1.0, 2.0, 3.0, 10.0, 20.0, 30.0, 300.0}; // full 3d multivector
        mvec3d vm2{-20.0, 3.0,  7.0,    -4.0,
                   -1.0,  40.0, -330.0, -70.0}; // full 3d multivector

        // full 3d multivector - even content
        mvec3d vm_even{100.0, 0.0, 0.0, 0.0, 10.0, 20.0, 30.0, 0.0};
        // even-grade 3d multivector
        mvec3d_e vm_E{100.0, 10.0, 20.0, 30.0};

        // full 3d multivector - odd content
        mvec3d vm_odd{0.0, 1.0, 2.0, 3.0, 0.0, 0.0, 0.0, 300.0};
        // odd-grade 3d multivector
        mvec3d_u vm_U{1.0, 2.0, 3.0, 300.0};

        ////////////////////////////////////////////////////////////////////////////////
        // duality (as defined in Lengyel, "PGA illuminated"):
        ////////////////////////////////////////////////////////////////////////////////
        //
        // dual(A) = cmpl(A) in spaces of odd dimension
        //         = r_cmpl(A) in spaces of even dimension
        //

        auto vm_dual_manual = rev(vm) * I_3d_mv;
        auto vm_dual = dual(vm);

        auto vm_dual_even_manual = rev(vm_even) * I_3d_mv;
        auto vm_dual_even = dual(vm_even);

        auto vm_dual_odd_manual = rev(vm_odd) * I_3d_mv;
        auto vm_dual_odd = dual(vm_odd);

        // result is odd, naming chosen for consistency
        auto vm_dual_manual_E = rev(vm_E) * I_3d;
        auto vm_dual_E = dual(vm_E);

        // result is even, naming chosen for consistency
        auto vm_dual_manual_U = rev(vm_U) * I_3d_mv_u;
        auto vm_dual_U = dual(vm_U);

        auto v_dual_manual = rev(v) * I_3d;
        auto v_dual = dual(v);

        auto B_dual_manual = rev(B) * I_3d;
        auto B_dual = dual(B);

        // fmt::println("");
        // fmt::println("   I_3d                   = {}", I_3d);
        // fmt::println("   I_3d_mv                  = {}", I_3d_mv);
        // fmt::println("   I_3d_mv_u                = {}", I_3d_mv_u);
        // fmt::println("");
        // fmt::println("   v                      = {}", v);
        // fmt::println("   B                      = {}", B);
        // fmt::println("");
        // fmt::println("   vm                     = {}", vm);
        // fmt::println("   rev(vm) * I_3d_mv        = {}", vm_dual_manual);
        // fmt::println("   dual(vm)               = {}", vm_dual);
        // fmt::println("");
        // fmt::println("   vm_even                = {}", vm_even);
        // fmt::println("   rev(vm_even) * I_3d_mv   = {}", vm_dual_even_manual);
        // fmt::println("   dual(vm_even)          = {}", vm_dual_even);
        // fmt::println("");
        // fmt::println("   vm_E                   = {}", vm_E);
        // fmt::println("   rev(vm_E) * I_3d       = {}", vm_dual_manual_E);
        // fmt::println("   dual(vm_E)             = {}", vm_dual_E);
        // fmt::println("");
        // fmt::println("   vm_odd              = {}", vm_odd);
        // fmt::println("   rev(vm_odd) * I_3d_mv = {}", vm_dual_odd_manual);
        // fmt::println("   dual(vm_odd)        = {}", vm_dual_odd);
        // fmt::println("");
        // fmt::println("   vm_U                   = {}", vm_U);
        // fmt::println("   rev(vm_U) * I_3d_mv_u    = {}", vm_dual_manual_U);
        // fmt::println("   dual(vm_U)             = {}", vm_dual_U);
        // fmt::println("");
        // fmt::println("   v                      = {}", v);
        // fmt::println("   rev(v)*I_3d            = {} - bivec ", v_dual_manual);
        // fmt::println("   dual(v)                = {} - bivec ", v_dual);
        // fmt::println("");
        // fmt::println("   B                      = {}", B);
        // fmt::println("   rev(B)*I_3d            = {} - vec", B_dual_manual);
        // fmt::println("   dual(B)                = {} - vec", B_dual);
        // fmt::println("");

        CHECK(vm_dual == vm_dual_manual);
        CHECK(vm_dual_even == vm_dual_even_manual);
        CHECK(vm_dual_odd == vm_dual_odd_manual);
        CHECK(vm_dual_E == vm_dual_manual_E);
        CHECK(vm_dual_U == vm_dual_manual_U);
        CHECK(dual(v) == bivec3d{1.0, 2.0, 3.0});
        CHECK(dual(B) == vec3d{10.0, 20.0, 30.0});
        CHECK(dual(scalar3d(5)) == pscalar3d(5));
        CHECK(dual(pscalar3d(6)) == scalar3d(6));

        // dual properties
        CHECK(dual(3.0 * vm) == 3.0 * dual(vm));
        CHECK(dual(vm + vm2) == dual(vm) + dual(vm2));
        CHECK(dual(dual(vm)) == vm);
        CHECK(dual(I_3d) == 1);
        CHECK(dual(v) == bivec3d(1.0, 2.0, 3.0));

        // inner and outer products are in G^n are dual (A. Macdonald, p. 111):
        //
        // dual(dot(A,B)) = wdg(A,dual(B)), dual(wdg(A,B)) = dot(A,dual(B))

        auto a = vec3d{2.0, -3.0, 2.0};
        auto b = vec3d{-5.0, 1.0, -7.0};

        // fmt::println("   a                 = {}", a);
        // fmt::println("   b                 = {}", b);
        // fmt::println("   dual(b)           = {}", dual(b));
        // fmt::println("   dot(a, b)         = {}", dot(a, b));
        // fmt::println("   wdg(a, b)         = {}", wdg(a, b));
        // fmt::println("");
        // fmt::println("   dual(dot(a, b))   = {}", dual(dot(a, b)));
        // fmt::println("   wdg(a, dual(b))   = {}", wdg(a, dual(b)));
        // fmt::println("");
        // fmt::println("   dual(wdg(a, b))   = {}", dual(wdg(a, b)));
        // fmt::println("   dot(a, dual(b))   = {}", dot(a, dual(b)));

        CHECK(dual(scalar3d{dot(a, b)}) == wdg(a, dual(b)));
        CHECK(dual(scalar3d(dot(a, b))) == wdg(a, dual(b)));
        // CHECK(dual(wdg(a, b)) == dot(a, dual(b)));
        CHECK(wdg(a, dual(b)) == dot(a, b) * I_3d);

        // just to silence unused variable warning
        CHECK(v_dual_manual == rev(v) * I_3d);
        CHECK(v_dual == dual(v));
        CHECK(B_dual_manual == rev(B) * I_3d);
        CHECK(B_dual == dual(B));
    }

    TEST_CASE("MVec3d: metric / antimetric exomorphisms (G, rG) - comparison table")
    {
        fmt::println(
            "MVec3d: metric / antimetric exomorphisms (G, rG) - comparison table");
        fmt::println("");

        ////////////////////////////////////////////////////////////////////////////////
        // Exomorphism comparison table for ega3d = G(3,0,0), det(metric) = +1.
        //
        // A metric algebra carries TWO exomorphisms (Lengyel, "PGA Illuminated"):
        //   - the metric      G : a WEDGE exomorphism
        //         G(wdg(a,b))   == wdg(G(a),G(b))
        //   - the antimetric rG : an ANTIWEDGE exomorphism
        //         rG(rwdg(a,b)) == rwdg(rG(a),rG(b))
        // related by  G * rG = det(metric) * I. For ega3d det = +1 and the metric is the
        // identity, so rG == G == I; both verdicts are trivially YES.
        //
        // For each basis blade e_S (vectors in index set S):
        //   P(e_S) = prod_{i in S} m_i   (pure product of the vector squares)
        //   Q(e_S) = sigma(k) * P        (the blade square e_S . e_S),
        //            sigma(k) = (-1)^(k(k-1)/2)
        // and g_S = the value STORED in ega3d_metric (ga_usr_consts.hpp), read straight
        // off the array diagonal. EGA stores P, so g_S follows P at every grade; Q now
        // diverges from P at BOTH grade 2 (e23,e31,e12) and grade 3 (e123).
        ////////////////////////////////////////////////////////////////////////////////

        int const m[3] = {1, 1, 1}; // e1^2, e2^2, e3^2
        char const* nm[8] = {"1", "e1", "e2", "e3", "e23", "e31", "e12", "e123"};
        int const msk[8] = {0, 1, 2, 4, 6, 5, 3, 7}; // bitmask of each basis blade
        int const full = 0b111;
        auto const grade = [](int mask) {
            int k = 0;
            for (int i = 0; i < 3; ++i)
                k += (mask >> i) & 1;
            return k;
        };
        auto const Pof = [&](int mask) {
            int p = 1;
            for (int i = 0; i < 3; ++i)
                if (mask & (1 << i)) p *= m[i];
            return p;
        };
        auto const sigma = [](int k) { return ((k * (k - 1) / 2) & 1) ? -1 : 1; };
        auto const idx_of = [&](int mask) {
            for (int i = 0; i < 8; ++i)
                if (msk[i] == mask) return i;
            return 0;
        };
        auto const Gv = ega3d_metric_view();
        auto const storedM = [&](int mask) {
            int const i = idx_of(mask);
            return Gv[i, i];
        };

        int const det = Pof(full);

        fmt::println("   blade |  k |  P |  Q | g_S | rG_S | g_S*rG_S(=det={:+})", det);
        fmt::println("   ------+----+----+----+-----+------+-------------------");
        for (int i = 0; i < 8; ++i) {
            int const k = grade(msk[i]);
            int const P = Pof(msk[i]);
            int const Q = sigma(k) * P;
            int const g = storedM(msk[i]);
            int const rg = storedM(msk[i] ^ full); // rG_S = g_{S^c}
            fmt::println(
                "   {:>5} | {:>2} | {:>+2} | {:>+2} | {:>+3} | {:>+4} | {:>+12}  {}",
                nm[i], k, P, Q, g, rg, g * rg, (g == P ? "" : "[g_S != P!]"));
        }
        fmt::println("");

        // WEDGE verdict: g multiplicative iff g_{S u T} == g_S * g_T for disjoint S,T.
        bool wedge_exo = true;
        for (int a2 = 0; a2 <= full; ++a2)
            for (int b2 = 0; b2 <= full; ++b2)
                if ((a2 & b2) == 0 && storedM(a2 | b2) != storedM(a2) * storedM(b2))
                    wedge_exo = false;
        // ANTIWEDGE verdict: rwdg(e_S,e_T) != 0 iff S u T == full; result e_{S n T}.
        // rG_S = g_{S^c} is an antiwedge exomorphism iff rG_{S n T} == rG_S * rG_T there.
        auto const rGof = [&](int mask) { return storedM(mask ^ full); };
        bool antiwedge_exo = true;
        for (int a2 = 0; a2 <= full; ++a2)
            for (int b2 = 0; b2 <= full; ++b2)
                if ((a2 | b2) == full && rGof(a2 & b2) != rGof(a2) * rGof(b2))
                    antiwedge_exo = false;
        fmt::println("   stored metric g    multiplicative (WEDGE     exomorphism): {}",
                     wedge_exo ? "YES" : "NO");
        fmt::println("   antimetric rG=g_Sc multiplicative (ANTIWEDGE exomorphism): {}",
                     antiwedge_exo ? "YES" : "NO");
        fmt::println("");

        CHECK(wedge_exo);
        CHECK(antiwedge_exo);
        CHECK(det == 1);

        ////////////////////////////////////////////////////////////////////////////////
        // Library handles. ega3d is odd-dimensional, so the single complement cmpl and
        // single dual stand in for the l_/r_ pair (l_cmpl == r_cmpl == cmpl here):
        //   Gx  = cmpl o dual          -- the stored metric (reproduces the array)
        //   rGx = cmpl o Gx o cmpl     -- the antimetric; on a blade e_S this is
        //                                 g_{S^c} * e_S (= complement product)
        ////////////////////////////////////////////////////////////////////////////////
        auto const Gx = [](auto const& X) { return cmpl(dual(X)); };
        auto const rGx = [&Gx](auto const& X) { return cmpl(Gx(cmpl(X))); };

        auto const s = scalar3d{2.0};
        auto const v = vec3d{3.0, 5.0, 7.0};
        auto const B = bivec3d{1.0, 2.0, 3.0};
        auto const ps = pscalar3d{4.0};

        // G * rG = det * I, det = +1  =>  rGx(Gx(X)) == X at every grade
        CHECK(rGx(Gx(s)) == s);
        CHECK(rGx(Gx(v)) == v);
        CHECK(rGx(Gx(B)) == B);
        CHECK(rGx(Gx(ps)) == ps);
        CHECK(rGx(v) == Gx(v)); // identity metric => rG == G here

        // (a) Gx is a WEDGE exomorphism
        CHECK(Gx(wdg(e1_3d, e2_3d)) == wdg(Gx(e1_3d), Gx(e2_3d)));   // v ^ v -> B
        CHECK(Gx(wdg(e1_3d, e23_3d)) == wdg(Gx(e1_3d), Gx(e23_3d))); // v ^ B -> ps
        // (b) rGx is an ANTIWEDGE exomorphism
        CHECK(rGx(rwdg(e23_3d, e31_3d)) == rwdg(rGx(e23_3d), rGx(e31_3d))); // B v B -> v
        CHECK(rGx(rwdg(I_3d, e12_3d)) == rwdg(rGx(I_3d), rGx(e12_3d)));     // ps v B -> B
    }

    TEST_CASE("MVec3d: product tests")
    {
        fmt::println("MVec3d: product tests");
        // tests based on "The inner products of geometric algebra", Leo Dorst


        auto s1 = scalar3d{2.0};
        auto v1 = vec3d{1.0, -3.0, 2.0};
        auto b1 = bivec3d{2.0, -4.0, 1.0};
        auto ps1 = pscalar3d{-2.0};
        auto M1 = mvec3d{s1, v1, b1, ps1};

        auto s2 = scalar3d{-1.0};
        auto v2 = vec3d{2.0, 1.5, -1.0};
        auto b2 = bivec3d{-2.0, 10.5, 3.0};
        auto ps2 = pscalar3d{3.0};
        auto M2 = mvec3d{s2, v2, b2, ps2};

        auto s3 = scalar3d{-10.0};
        auto v3 = vec3d{-2.0, 4.0, -10.0};
        auto b3 = bivec3d{1.0, -2.0, 3.0};
        auto ps3 = pscalar3d{-12.0};
        auto M3 = mvec3d{s3, v3, b3, ps3};

        auto V1 = mvec3d{v1};
        auto V2 = mvec3d{v2};
        auto V3 = mvec3d{v3};
        auto B12 = mvec3d{wdg(v1, v2)};

        CHECK(gr1(V1) == v1);
        CHECK(gr1(V2) == v2);
        CHECK(gr1(V3) == v3);
        CHECK(gr2(B12) == wdg(v1, v2));

        CHECK(nrm_sq(M1) == nrm_sq(s1) + nrm_sq(v1) + nrm_sq(b1) + nrm_sq(ps1));
        CHECK(nrm_sq(M2) == nrm_sq(s2) + nrm_sq(v2) + nrm_sq(b2) + nrm_sq(ps2));
        CHECK(nrm_sq(M3) == nrm_sq(s3) + nrm_sq(v3) + nrm_sq(b3) + nrm_sq(ps3));

        CHECK(dot(M1, M2) == dot(s1, s2) + dot(v1, v2) + dot(b1, b2) + dot(ps1, ps2));
        CHECK(dot(M1, M1) == nrm_sq(M1));
        CHECK(dot(M2, M2) == nrm_sq(M2));
        CHECK(dot(M3, M3) == nrm_sq(M3));

        // wedge product
        CHECK(wdg(v1, v2) == gr2(wdg(mvec3d(v1), mvec3d(v2))));
        // check full permissible range of arguments, even the ones delivering 0)
        CHECK(wdg(b1, b2) == scalar3d(0.0));
        CHECK(wdg(v1, ps1) == scalar3d(0.0));
        CHECK(wdg(ps1, v1) == scalar3d(0.0));
        CHECK(wdg(b1, ps1) == scalar3d(0.0));
        CHECK(wdg(ps1, b1) == scalar3d(0.0));
        CHECK(wdg(ps1, ps1) == scalar3d(0.0));
        CHECK(wdg(b1, b2) == nrm_sq(b1 * b2 - cmt(b1, b2) + dot(b1, b2)));
        CHECK(wdg(v1, ps1) == nrm_sq(0.5 * (v1 * ps1 + rev(ps1) * v1)));
        CHECK(wdg(ps1, v1) == nrm_sq(0.5 * (ps1 * v1 + v1 * rev(ps1))));


        CHECK((mvec3d{s2, v2, b2, pscalar3d{0.0}} << mvec3d{s1}) ==
              mvec3d{value_t(s1 * s2), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0});

        CHECK((mvec3d{v2} << mvec3d{s1}) == mvec3d{});

        CHECK((wdg(v2, v3) >> v1) == wdg(v1 << v2, v3) + wdg(gr_inv(v2), v1 << v3));
        CHECK((wdg(v1, v2) << b1) == (v1 << (v2 << b1)));

        // contractions - check full permissible range of arguments, even the ones
        // delivering 0 as a result
        CHECK((ps1 << s1) == 0.0);
        CHECK((ps1 << v1) == 0.0);
        CHECK((ps1 << b1) == 0.0);
        CHECK((b1 << s1) == 0.0);
        CHECK((b1 << v1) == 0.0);
        CHECK((v1 << s1) == 0.0);
        //
        CHECK((s1 >> ps1) == 0.0);
        CHECK((v1 >> ps1) == 0.0);
        CHECK((b1 >> ps1) == 0.0);
        CHECK((s1 >> b1) == 0.0);
        CHECK((v1 >> b1) == 0.0);
        CHECK((s1 >> v1) == 0.0);

        // 2.3.2
        // 1st with vectors lifted to full multivectors
        CHECK(V1 * M2 == (M2 >> V1) + wdg(V1, M2));
        CHECK(M2 * V1 == (V1 << M2) + wdg(M2, V1));
        CHECK((M2 >> V1) == -(V1 << gr_inv(M2))); // replacing the right contraction
        CHECK(V1 * M2 == -(V1 << gr_inv(M2)) + wdg(V1, M2)); // yep, replacing works

        // 2nd with vectors and multivectors directly
        CHECK(v1 * M2 == (M2 >> v1) + wdg(v1, M2));
        CHECK(M2 * v1 == (v1 << M2) + wdg(M2, v1));
        CHECK((M2 >> v1) == -(v1 << gr_inv(M2)));
        CHECK(wdg(v1, M2) == 0.5 * (v1 * M2 + gr_inv(M2) * v1));
        CHECK(wdg(M2, v1) == 0.5 * (M2 * v1 + v1 * gr_inv(M2)));

        // 3rd with vectors and bivectors directly
        CHECK(v1 * b1 == (b1 >> v1) + wdg(v1, b1));
        CHECK(b1 * v1 == (v1 << b1) + wdg(b1, v1));
        CHECK((b1 >> v1) == -(v1 << gr_inv(b1)));


        // express contraction and wedge product through the geometric product
        CHECK(wdg(V1, M2) == 0.5 * (V1 * M2 + gr_inv(M2) * V1));
        CHECK(wdg(M2, V1) == 0.5 * (M2 * V1 + V1 * gr_inv(M2)));

        // product dualities
        CHECK(dual((v1 << v2)) == wdg(v1, dual(v2)));
        CHECK(dual(wdg(v1, v2)) == (v1 << dual(v2)));
        CHECK(dual((M1 << M2)) == wdg(M1, dual(M2)));
        CHECK(dual(wdg(M1, M2)) == (M1 << dual(M2)));

        // cross-check direct implementation of rwdg by comparing with wdg
        CHECK(rwdg(M1, M2) == cmpl(wdg(cmpl(M1), cmpl(M2))));

        // commutator and contraction are equal for a specific case with bivectors
        CHECK(cmt(v1, b1) == (b1 >> v1));
        CHECK(cmt(b1, v1) == (v1 << b1));
        CHECK(cmt(v1, b1) == -cmt(b1, v1));
    }

    TEST_CASE("MVec3d: simple applications, complements, contraction, expansions")
    {
        fmt::println("MVec3d: simple applications, complements, contraction, expansions");

        auto s1 = scalar3d{2.0};
        auto v1 = vec3d{1.0, -3.0, 2.0};
        auto b1 = bivec3d{2.0, -4.0, 1.0};
        auto ps1 = pscalar3d{-2.0};
        auto M1 = mvec3d{s1, v1, b1, ps1};


        // simple projections
        auto v = vec3d{4.0, 3.5, 5.0};
        // auto B = e31_3d;
        auto B = e31_3d + 0.1 * e12_3d;
        // auto B = e31_3d + 0.01 * e12_3d + 0.1 * e23_3d;


        auto v_in_B = project_onto(v, B);
        auto v_perp_B = reject_from(v, B);

        // fmt::println("   v         = {:.3f}", v);
        // fmt::println("   B         = {:.3f}", B);
        // fmt::println("");
        // fmt::println("   v_in_B    = {:.3f}", v_in_B);
        // fmt::println("   v_perp_B  = {:.3f}", v_perp_B);
        // fmt::println("   v << B    = {:.3f}", v << B);
        // fmt::println("   B >> v    = {:.3f}", B >> v);
        // fmt::println("");

        // x^b = 0 for every point x in B
        CHECK(nrm_sq(wdg(v_in_B, B)) < eps);

        // v_perp_B should be proportional to the normal vector n of B
        // n = dual(B) or n = cmpl(B)
        // thus, wdg(v_perp_B, n) == 0 is required
        CHECK(nrm_sq(wdg(v_perp_B, dual(B))) < eps);
        CHECK(nrm_sq(wdg(v_perp_B, cmpl(B))) < eps);

        // v_in_B and v_perp_B should be perpendicular to each other
        CHECK(nrm_sq(dot(v_in_B, v_perp_B)) < eps);

        // v should be the sum of v_in_B and v_perp_B
        CHECK(v == v_in_B + v_perp_B);

        // check complements
        // fmt::println("");
        // auto s = scalar3d(1);
        // auto e1 = e1_3d;
        // auto e2 = e2_3d;
        // auto e3 = e3_3d;
        // auto e23 = e23_3d;
        // auto e31 = e31_3d;
        // auto e12 = e12_3d;
        // auto ps = I_3d;
        // fmt::println("   u:  s, e1, e2, e3, e23, e31, e12, ps \n"
        //              "   = {:.3f}: {:.3f}, {:.3f}, {:.3f}, \n"
        //              "{:.3f}, {:.3f}, {:.3f}, {:.3f}",
        //              s, e1, e2, e3, e23, e31, e12, ps);
        // fmt::println("");
        // fmt::println("   cmpl(u):  cmpl(s), cmpl(e1), cmpl(e2), cmpl(e3) \n"
        //              "   = {:.3f}: {:.3f}, {:.3f}, {:.3f}",
        //              cmpl(s), cmpl(e1), cmpl(e2), cmpl(e3));
        // fmt::println("");
        // fmt::println("   cmpl(u):  cmpl(e23), cmpl(e31), cmpl(e12), cmpl(ps) \n"
        //              "   = {:.3f}: {:.3f}, {:.3f}, {:.3f}",
        //              cmpl(e23), cmpl(e31), cmpl(e12), cmpl(ps));
        // fmt::println("");
        // fmt::println("   rev(u)*I_3d:  rev(s)*I_3d, rev(e1)*I_3d, rev(e2)*I_3d, "
        //              "rev(e3)*I_3d \n"
        //              "   = {:.3f}: {:.3f}, {:.3f}, {:.3f}",
        //              rev(s) * I_3d, rev(e1) * I_3d, rev(e2) * I_3d, rev(e3) *
        //              I_3d);
        // fmt::println("");
        // fmt::println("   rev(u)*I_3d:  rev(e23)*I_3d, rev(e31)*I_3d, "
        //              "rev(e12)*I_3d, rev(ps)*I_3d \n"
        //              "   = {:.3f}: {:.3f}, {:.3f}, {:.3f}",
        //              rev(e23) * I_3d, rev(e31) * I_3d, rev(e12) * I_3d, rev(ps) *
        //              I_3d);
        // fmt::println("");
        // fmt::println("   I_3d*rev(u):  I_3d*rev(s), I_3d*rev(e1), I_3d*rev(e2), "
        //              "I_3d*rev(e3) \n"
        //              "   = {:.3f}: {:.3f}, {:.3f}, {:.3f}",
        //              I_3d * rev(s), I_3d * rev(e1), I_3d * rev(e2), I_3d *
        //              rev(e3));
        // fmt::println("");
        // fmt::println("   I_3d*rev(u):  I_3d*rev(e23), I_3d*rev(e31), "
        //              "I_3d*rev(e13), I_3d*rev(ps) \n"
        //              "   = {:.3f}: {:.3f}, {:.3f}, {:.3f}",
        //              I_3d * rev(e23), I_3d * rev(e31), I_3d * rev(e12), I_3d *
        //              rev(ps));
        // fmt::println("");

        CHECK(cmpl(scalar3d(1.0)) == I_3d);
        CHECK(cmpl(scalar3d(1.0)) == rev(scalar3d(1.0)) * I_3d);
        CHECK(cmpl(e1_3d) == e23_3d);
        CHECK(cmpl(e1_3d) == rev(e1_3d) * I_3d);
        CHECK(cmpl(e2_3d) == e31_3d);
        CHECK(cmpl(e2_3d) == rev(e2_3d) * I_3d);
        CHECK(cmpl(e3_3d) == e12_3d);
        CHECK(cmpl(e3_3d) == rev(e3_3d) * I_3d);
        CHECK(cmpl(e23_3d) == e1_3d);
        CHECK(cmpl(e23_3d) == rev(e23_3d) * I_3d);
        CHECK(cmpl(e31_3d) == e2_3d);
        CHECK(cmpl(e31_3d) == rev(e31_3d) * I_3d);
        CHECK(cmpl(e12_3d) == e3_3d);
        CHECK(cmpl(e12_3d) == rev(e12_3d) * I_3d);
        CHECK(cmpl(I_3d) == scalar3d(1.0));
        CHECK(cmpl(I_3d) == rev(I_3d) * I_3d);
        //
        CHECK(cmpl(cmpl(M1)) == M1);
        CHECK(cmpl(cmpl(mvec3d_e(s1, b1))) == mvec3d_e(s1, b1));
        CHECK(cmpl(cmpl(mvec3d_u(v1, ps1))) == mvec3d_u(v1, ps1));
        //
        // complements are defined for basis elements only
        // => magnitude has to be covered separately for non-normalized elements

        // left complements = complements in spaces of odd dimension
        CHECK(wdg(cmpl(s1), s1) / nrm_sq(s1) == I_3d);
        CHECK(wdg(cmpl(v1), v1) / nrm_sq(v1) == I_3d);
        CHECK(wdg(cmpl(b1), b1) / nrm_sq(b1) == I_3d);
        CHECK(wdg(cmpl(ps1), ps1) / nrm_sq(ps1) == I_3d);

        // right complements = complements in spaces of odd dimension
        CHECK(wdg(s1, cmpl(s1)) / nrm_sq(s1) == I_3d);
        CHECK(wdg(v1, cmpl(v1)) / nrm_sq(v1) == I_3d);
        CHECK(wdg(b1, cmpl(b1)) / nrm_sq(b1) == I_3d);
        CHECK(wdg(ps1, cmpl(ps1)) / nrm_sq(ps1) == I_3d);

        // correspondence of complements with geometric products:
        // duals correspond to complements in ega3d (non-degenerate metric = identity)
        CHECK((I_3d * rev(s1)) == dual(s1));
        CHECK((I_3d * rev(v1)) == dual(v1));
        CHECK((I_3d * rev(b1)) == dual(b1));
        CHECK((I_3d * rev(ps1)) == dual(ps1));

        CHECK((rev(s1) * I_3d) == dual(s1));
        CHECK((rev(v1) * I_3d) == dual(v1));
        CHECK((rev(b1) * I_3d) == dual(b1));
        CHECK((rev(ps1) * I_3d) == dual(ps1));

        // check contractions: <<, >> and rwdg( u, compl(v) )
        // fmt::println("   v         = {:.3f}", v);
        // fmt::println("   cmpl(v)   = {:.3f}", cmpl(v));
        // fmt::println("");
        // fmt::println("   v << B = {:.3f}", v << b);
        // fmt::println("   B >> v = {:.3f}", b >> v);
        // fmt::println("");
        // fmt::println("   rwdg(b, cmpl(v))  = {:.3f}", rwdg(b, cmpl(v)));
        // fmt::println("   rwdg(cmpl(v), b)  = {:.3f}", rwdg(cmpl(v), b));
        // fmt::println("");
        CHECK((B >> v) == rwdg(B, cmpl(v)));
        CHECK((v << B) == rwdg(cmpl(v), B));

        // check expansions: v ^ cmpl(b)  and  cmpl(b) ^ v
        // (create new bivector that contains v and is perpendicular to b)
        //
        // also checks the duality correspondence:
        //      cmpl(v >> b) == v ^ cmpl(b)
        //      cmpl(v >> b) == cmpl(b) ^ v
        // fmt::println("   v      = {:.3f}", v);
        // fmt::println("   b      = {:.3f}", b);
        // fmt::println("   v << b = {:.3f}", v << b);
        // fmt::println("   b >> v = {:.3f}", b >> v);
        // fmt::println("");
        // fmt::println("   wdg(cmpl(b), v)         = {:.3f}", wdg(cmpl(b), v));
        // fmt::println("   n=cmpl(wdg(cmpl(b), v)) = {:.3f}", cmpl(wdg(cmpl(b), v)));
        // fmt::println("");
        // fmt::println("   wdg(v, cmpl(b))         = {:.3f}", wdg(v, cmpl(b)));
        // fmt::println("   n=cmpl(wdg(v, cmpl(b))) = {:.3f}", cmpl(wdg(v, cmpl(b))));
        // fmt::println("");
        // fmt::println("   v              = {:.3f}", v);
        // fmt::println("   B              = {:.3f}", B);
        // fmt::println("   l_expand(B, v) = {:.3f}", l_expand(B, v));
        // fmt::println("   r_expand(v, B) = {:.3f}", r_expand(v, B));
        // fmt::println("");

        // check l_expand an r_expand
        CHECK(l_expand(B, v) == wdg(cmpl(B), v));
        CHECK(r_expand(v, B) == wdg(v, cmpl(B)));
        // vector v is in resulting plane defined by the expansion
        CHECK(wdg(v, l_expand(B, v)) == 0.0);
        CHECK(wdg(v, r_expand(v, B)) == 0.0);
        // resulting planes (i.e. their bivectors) are perpendicular to B
        CHECK(dot(B, l_expand(B, v)) == 0.0);
        CHECK(dot(B, r_expand(v, B)) == 0.0);

        // duality of the contraction and the wedge product (based on dual)
        CHECK(dual(v << B) == wdg(v, dual(B)));
        CHECK(dual(B >> v) == wdg(dual(B), v));
        // duality of the contraction and the wedge product (based on complement)
        CHECK(cmpl(v << B) == wdg(v, cmpl(B)));
        CHECK(cmpl(B >> v) == wdg(cmpl(B), v));
    }

    TEST_CASE("EGA3D: congruence tests")
    {
        fmt::println("EGA3D: congruence tests");

        // Test scalars
        scalar3d s1{5.0};
        scalar3d s2{-3.0}; // different sign
        scalar3d s3{2.5};  // same sign as s1
        scalar3d s_zero{0.0};

        CHECK(is_congruent(s1, s2) == true);         // different signs are congruent
        CHECK(is_congruent(s1, s3) == true);         // same signs are congruent
        CHECK(is_congruent(s1, s_zero) == false);    // zero vs non-zero
        CHECK(is_congruent(s_zero, s_zero) == true); // zero vs zero

        // Test vectors
        vec3d v1{1.0, 0.0, 0.0};  // x-axis
        vec3d v2{0.0, 1.0, 0.0};  // y-axis (perpendicular)
        vec3d v3{2.0, 0.0, 0.0};  // parallel to v1
        vec3d v4{-1.5, 0.0, 0.0}; // antiparallel to v1
        vec3d v_zero{};

        CHECK(is_congruent(v1, v2) == false);        // perpendicular vectors
        CHECK(is_congruent(v1, v3) == true);         // parallel vectors
        CHECK(is_congruent(v1, v4) == true);         // antiparallel vectors
        CHECK(is_congruent(v1, v_zero) == false);    // zero vs non-zero
        CHECK(is_congruent(v_zero, v_zero) == true); // zero vs zero

        // Test bivectors
        bivec3d b1{1.0, 0.0, 0.0};  // e23 plane
        bivec3d b2{0.0, 1.0, 0.0};  // e31 plane (different)
        bivec3d b3{2.0, 0.0, 0.0};  // e23 plane (parallel to b1)
        bivec3d b4{-1.5, 0.0, 0.0}; // e23 plane (antiparallel to b1)
        bivec3d b_zero{};

        CHECK(is_congruent(b1, b2) == false);        // different planes
        CHECK(is_congruent(b1, b3) == true);         // same plane
        CHECK(is_congruent(b1, b4) == true);         // same plane, opposite orientation
        CHECK(is_congruent(b1, b_zero) == false);    // zero vs non-zero
        CHECK(is_congruent(b_zero, b_zero) == true); // zero vs zero

        // Test pseudoscalars
        pscalar3d p1{1.0};
        pscalar3d p2{2.0};  // different magnitude
        pscalar3d p3{-1.0}; // opposite sign
        pscalar3d p_zero{0.0};

        CHECK(is_congruent(p1, p2) == true);      // all non-zero pseudoscalars congruent
        CHECK(is_congruent(p1, p3) == true);      // different signs still congruent
        CHECK(is_congruent(p1, p_zero) == false); // zero vs non-zero
        CHECK(is_congruent(p_zero, p_zero) == true); // zero vs zero

        // fmt::println("   All EGA3D congruence tests passed");
    }

    TEST_CASE("G<3,0,0>: MVec3d_E, MVec3d_U, and MVec3d formatting tests")
    {
        fmt::println("G<3,0,0>: MVec3d_E, MVec3d_U, and MVec3d formatting tests");

        // Test MVec3d_E formatting (MVec4_t with 4 components: c0, c1, c2, c3)
        MVec3d_E<double> mvec3d_e_val{1.1, 2.2, 3.3, 4.4};

        // Basic output
        std::string mvec3d_e_basic = fmt::format("{}", mvec3d_e_val);
        CHECK(mvec3d_e_basic == "MVec3d_E(1.1,2.2,3.3,4.4)");

        // Two decimal places
        std::string mvec3d_e_two_decimals = fmt::format("{:.2f}", mvec3d_e_val);
        CHECK(mvec3d_e_two_decimals == "MVec3d_E(1.10,2.20,3.30,4.40)");

        // Scientific notation
        std::string mvec3d_e_scientific = fmt::format("{:.2e}", mvec3d_e_val);
        CHECK(mvec3d_e_scientific == "MVec3d_E(1.10e+00,2.20e+00,3.30e+00,4.40e+00)");

        // Contextual usage
        std::string mvec3d_e_contextual = fmt::format("Even MV: {:.2f}", mvec3d_e_val);
        CHECK(mvec3d_e_contextual == "Even MV: MVec3d_E(1.10,2.20,3.30,4.40)");

        // Test MVec3d_U formatting (MVec4_t with 4 components: c0,c1,c2,c3)
        MVec3d_U<double> mvec3d_u_val{5.5, 6.6, 7.7, 8.8};

        // Basic output
        std::string mvec3d_u_basic = fmt::format("{}", mvec3d_u_val);
        CHECK(mvec3d_u_basic == "MVec3d_U(5.5,6.6,7.7,8.8)");

        // Two decimal places
        std::string mvec3d_u_two_decimals = fmt::format("{:.2f}", mvec3d_u_val);
        CHECK(mvec3d_u_two_decimals == "MVec3d_U(5.50,6.60,7.70,8.80)");

        // Scientific notation
        std::string mvec3d_u_scientific = fmt::format("{:.2e}", mvec3d_u_val);
        CHECK(mvec3d_u_scientific == "MVec3d_U(5.50e+00,6.60e+00,7.70e+00,8.80e+00)");

        // Contextual usage
        std::string mvec3d_u_contextual = fmt::format("Odd MV: {:.2f}", mvec3d_u_val);
        CHECK(mvec3d_u_contextual == "Odd MV: MVec3d_U(5.50,6.60,7.70,8.80)");

        // Test MVec3d formatting (MVec8_t with 8 components: c0 through c7)
        MVec3d<double> mvec3d_val{1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};

        // Basic output
        std::string mvec3d_basic = fmt::format("{}", mvec3d_val);
        CHECK(mvec3d_basic == "MVec3d(1,2,3,4,5,6,7,8)");

        // Two decimal places
        std::string mvec3d_two_decimals = fmt::format("{:.2f}", mvec3d_val);
        CHECK(mvec3d_two_decimals == "MVec3d(1.00,2.00,3.00,4.00,5.00,6.00,7.00,8.00)");

        // Scientific notation
        std::string mvec3d_scientific = fmt::format("{:.2e}", mvec3d_val);
        CHECK(mvec3d_scientific == "MVec3d(1.00e+00,2.00e+00,3.00e+00,4.00e+00,"
                                   "5.00e+00,6.00e+00,7.00e+00,8.00e+00)");

        // Contextual usage
        std::string mvec3d_contextual = fmt::format("Full MV: {:.1f}", mvec3d_val);
        CHECK(mvec3d_contextual == "Full MV: MVec3d(1.0,2.0,3.0,4.0,5.0,6.0,7.0,8.0)");

        fmt::println("   MVec3d_E basic: {}", mvec3d_e_basic);
        fmt::println("   MVec3d_E 2-decimal: {}", mvec3d_e_two_decimals);
        fmt::println("   MVec3d_E scientific: {}", mvec3d_e_scientific);
        fmt::println("   MVec3d_E contextual: {}", mvec3d_e_contextual);

        fmt::println("   MVec3d_U basic: {}", mvec3d_u_basic);
        fmt::println("   MVec3d_U 2-decimal: {}", mvec3d_u_two_decimals);
        fmt::println("   MVec3d_U scientific: {}", mvec3d_u_scientific);
        fmt::println("   MVec3d_U contextual: {}", mvec3d_u_contextual);

        fmt::println("   MVec3d basic: {}", mvec3d_basic);
        fmt::println("   MVec3d 2-decimal: {}", mvec3d_two_decimals);
        fmt::println("   MVec3d scientific: {}", mvec3d_scientific);
        fmt::println("   MVec3d contextual: {}", mvec3d_contextual);
    }

    TEST_CASE("G<3,0,0>: transwedge and regressive transwedge products")
    {
        fmt::println("G<3,0,0>: transwedge and regressive transwedge products");

        auto s = scalar3d{4.0};
        auto v = vec3d{1.0, 2.0, 3.0};
        auto v2 = vec3d{-1.0, 3.0, 4.0};
        auto B = bivec3d{10.0, 20.0, 30.0};
        auto B2 = bivec3d{-20.0, -40.0, -60.0};
        auto ps = pscalar3d{-3.0};

        // check identities of transwedge product
        CHECK(twdg1(ps, v) == ps * v);
        CHECK(twdg1(ps, v) == (v << ps));
        CHECK(twdg1(ps, v) == (ps >> v));
        CHECK(twdg1(ps, v) == rwdg(ps, dual(v))); // contraction expressed as rwdg prod.

        CHECK(twdg1(ps, v) == twdg1(v, ps));

        CHECK(twdg1(v, ps) == v * ps);
        CHECK(twdg1(v, ps) == (ps >> v));
        CHECK(twdg1(v, ps) == (v << ps));
        CHECK(twdg1(v, ps) == rwdg(dual(v), ps)); // contraction expressed as rwdg prod.

        CHECK(twdg1(B, B2) == cmt(B, B2));

        CHECK(twdg1(B, v) == (v << B));
        CHECK(twdg1(v, B) == (B >> v));

        CHECK(twdg1(v, v2) == dot(v, v2));
        CHECK(twdg1(v, v2) == dot(v2, v));

        // check identities of regressive transwedge product
        CHECK(rtwdg1(B, B2) == pscalar3d(value_t(dot(B, B2))));
        CHECK(rtwdg1(B, B2) == pscalar3d(value_t(dot(B2, B))));

        CHECK(rtwdg1(B, v) == wdg(v, dual(B))); // expansion expressed as wdg prod.
        CHECK(rtwdg1(B, v) == -rtwdg1(v, B));   // vector and bivector anticommute
        CHECK(rtwdg1(v, B) == wdg(dual(B), v)); // expansion expressed as wdg prod.

        CHECK(rtwdg1(B, s) == wdg(s, dual(B))); // expansion expressed as wdg prod.
        CHECK(rtwdg1(s, B) == rtwdg1(B, s));    // bivector and scalar commute
        CHECK(rtwdg1(s, B) == wdg(dual(B), s)); // expansion expressed as wdg prod.

        CHECK(rtwdg1(v, v2) == cross(v2, v));  // identity to cross product
        CHECK(rtwdg1(v, v2) == -cross(v, v2)); // identity to cross product
    }

    ////////////////////////////////////////////////////////////////////////////////
    // Dual Mathematical Properties Tests
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("G<3,0,0>: dual involution properties")
    {
        fmt::println("G<3,0,0>: dual involution properties");

        // Test dual involution: dual(dual(u)) = ±u
        // For EGA3D (odd-dimensional, Euclidean): dual(dual(u)) = +u

        scalar3d s{3.0};
        vec3d v{2.0, 5.0, 7.0};
        bivec3d B{1.0, 2.0, 3.0};
        pscalar3d ps{11.0};
        mvec3d_e M_e{scalar3d{1.0}, bivec3d{2.0, 3.0, 4.0}};
        mvec3d M{scalar3d{1.0}, vec3d{2.0, 3.0, 4.0}, bivec3d{5.0, 6.0, 7.0},
                 pscalar3d{8.0}};

        // dual involution for odd-dimensional: dual(dual(u)) = +u
        CHECK(dual(dual(s)) == s);
        CHECK(dual(dual(v)) == v);
        CHECK(dual(dual(B)) == B);
        CHECK(dual(dual(ps)) == ps);
        CHECK(dual(dual(M_e)) == M_e);
        CHECK(dual(dual(M)) == M);

        fmt::println("dual involution: dual(dual(u)) = +u for odd-dimensional");
    }

    TEST_CASE("G<3,0,0>: complement involution properties")
    {
        fmt::println("G<3,0,0>: complement involution properties");

        // For odd-dimensional algebras: cmpl(cmpl(u)) = +u
        scalar3d s{3.0};
        vec3d v{2.0, 5.0, 7.0};
        bivec3d B{1.0, 2.0, 3.0};
        pscalar3d ps{11.0};
        mvec3d_e M_e{scalar3d{1.0}, bivec3d{2.0, 3.0, 4.0}};
        mvec3d M{scalar3d{1.0}, vec3d{2.0, 3.0, 4.0}, bivec3d{5.0, 6.0, 7.0},
                 pscalar3d{8.0}};

        CHECK(cmpl(cmpl(s)) == s);
        CHECK(cmpl(cmpl(v)) == v);
        CHECK(cmpl(cmpl(B)) == B);
        CHECK(cmpl(cmpl(ps)) == ps);
        CHECK(cmpl(cmpl(M_e)) == M_e);
        CHECK(cmpl(cmpl(M)) == M);

        fmt::println("complement involution: cmpl(cmpl(u)) = +u for odd-dimensional");
    }

    TEST_CASE("G<3,0,0>: complement-dual relationship")
    {
        fmt::println("G<3,0,0>: complement-dual relationship");

        // For EGA3D with identity metric: dual = complement
        scalar3d s{3.0};
        vec3d v{2.0, 5.0, 7.0};
        bivec3d B{1.0, 2.0, 3.0};
        pscalar3d ps{11.0};
        mvec3d_e M_e{scalar3d{1.0}, bivec3d{2.0, 3.0, 4.0}};
        mvec3d M{scalar3d{1.0}, vec3d{2.0, 3.0, 4.0}, bivec3d{5.0, 6.0, 7.0},
                 pscalar3d{8.0}};

        // dual = complement (identity metric)
        CHECK(dual(s) == cmpl(s));
        CHECK(dual(v) == cmpl(v));
        CHECK(dual(B) == cmpl(B));
        CHECK(dual(ps) == cmpl(ps));
        CHECK(dual(M_e) == cmpl(M_e));
        CHECK(dual(M) == cmpl(M));

        fmt::println("dual = complement for Euclidean algebras with identity metric");
    }

    ////////////////////////////////////////////////////////////////////////////////
    // Extended Metric Tests - Verify correctness using stored metric matrices
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("G<3,0,0>: extended metric matrix validation")
    {
        fmt::println("G<3,0,0>: extended metric matrix validation");

        // Get the extended metric matrix from stored constants
        auto G = ega3d_metric_view();

        // Basis order: 1, e1, e2, e3, e23, e31, e12, e123
        // Expected values (all +1 for Euclidean with identity metric):
        // - Scalar (1):    G[0,0] = 1
        // - Vectors:       G[1,1] = G[2,2] = G[3,3] = 1
        // - Bivectors:     G[4,4] = G[5,5] = G[6,6] = 1
        // - Pseudoscalar:  G[7,7] = 1

        fmt::println("  Extended metric diagonal values:");
        fmt::println("    G[0,0] = {} (scalar 1)", G[0, 0]);
        fmt::println("    G[1,1] = {} (e1)", G[1, 1]);
        fmt::println("    G[2,2] = {} (e2)", G[2, 2]);
        fmt::println("    G[3,3] = {} (e3)", G[3, 3]);
        fmt::println("    G[4,4] = {} (e23)", G[4, 4]);
        fmt::println("    G[5,5] = {} (e31)", G[5, 5]);
        fmt::println("    G[6,6] = {} (e12)", G[6, 6]);
        fmt::println("    G[7,7] = {} (e123)", G[7, 7]);

        // Verify all diagonal elements are +1
        CHECK(G[0, 0] == 1); // scalar
        CHECK(G[1, 1] == 1); // e1
        CHECK(G[2, 2] == 1); // e2
        CHECK(G[3, 3] == 1); // e3
        CHECK(G[4, 4] == 1); // e23
        CHECK(G[5, 5] == 1); // e31
        CHECK(G[6, 6] == 1); // e12
        CHECK(G[7, 7] == 1); // e123

        // Verify off-diagonal elements are zero (orthogonal basis)
        for (size_t i = 0; i < 8; ++i) {
            for (size_t j = 0; j < 8; ++j) {
                if (i != j) {
                    CHECK(G[i, j] == 0);
                }
            }
        }

        fmt::println("All extended metric values correct for EGA3D");
        fmt::println("Conforming property: G(eᵢ ∧ eⱼ) = G(eᵢ) · G(eⱼ) = (+1)·(+1) = +1");
    }

    TEST_CASE("G<3,0,0>: extended metric recursive extraction via wedge products")
    {
        fmt::println("G<3,0,0>: extended metric recursive extraction via wedge products");

        auto G = ega3d_metric_view();

        // Level 0: Scalar (always 1)
        CHECK(G[0, 0] == 1);

        // Level 1: Vectors (extract from dot products)
        value_t g_e1 = value_t(dot(e1_3d, e1_3d));
        value_t g_e2 = value_t(dot(e2_3d, e2_3d));
        value_t g_e3 = value_t(dot(e3_3d, e3_3d));
        CHECK(abs(g_e1 - value_t(G[1, 1])) < eps);
        CHECK(abs(g_e2 - value_t(G[2, 2])) < eps);
        CHECK(abs(g_e3 - value_t(G[3, 3])) < eps);

        // Level 2: Bivectors (extract from wedge products + dot)
        // Basis order: e23, e31, e12
        auto e23_constructed = wdg(e2_3d, e3_3d);
        auto e31_constructed = wdg(e3_3d, e1_3d);
        auto e12_constructed = wdg(e1_3d, e2_3d);

        value_t g_e23 = value_t(dot(e23_constructed, e23_constructed));
        value_t g_e31 = value_t(dot(e31_constructed, e31_constructed));
        value_t g_e12 = value_t(dot(e12_constructed, e12_constructed));

        CHECK(abs(g_e23 - value_t(G[4, 4])) < eps);
        CHECK(abs(g_e31 - value_t(G[5, 5])) < eps);
        CHECK(abs(g_e12 - value_t(G[6, 6])) < eps);

        // Verify constructed bivectors match canonical ones
        CHECK(e23_constructed == e23_3d);
        CHECK(e31_constructed == e31_3d);
        CHECK(e12_constructed == e12_3d);

        // Level 3: Trivector/Pseudoscalar (extract from wedge products + dot)
        auto e123_constructed = wdg(wdg(e1_3d, e2_3d), e3_3d);
        value_t g_e123 = value_t(dot(e123_constructed, e123_constructed));
        CHECK(abs(g_e123 - value_t(G[7, 7])) < eps);
        CHECK(e123_constructed == I_3d);

        fmt::println("Recursive extraction: scalar → vectors → bivectors → trivector "
                     "all match");
    }

    TEST_CASE("G<3,0,0>: extended metric vs dot products")
    {
        fmt::println("G<3,0,0>: extended metric vs dot products");

        // The extended metric diagonal should match dot(basis, basis)
        auto G = ega3d_metric_view();

        // Vectors
        CHECK(abs(value_t(dot(e1_3d, e1_3d)) - value_t(G[1, 1])) < eps);
        CHECK(abs(value_t(dot(e2_3d, e2_3d)) - value_t(G[2, 2])) < eps);
        CHECK(abs(value_t(dot(e3_3d, e3_3d)) - value_t(G[3, 3])) < eps);

        // Bivectors
        CHECK(abs(value_t(dot(e23_3d, e23_3d)) - value_t(G[4, 4])) < eps);
        CHECK(abs(value_t(dot(e31_3d, e31_3d)) - value_t(G[5, 5])) < eps);
        CHECK(abs(value_t(dot(e12_3d, e12_3d)) - value_t(G[6, 6])) < eps);

        // Pseudoscalar
        CHECK(abs(value_t(dot(I_3d, I_3d)) - value_t(G[7, 7])) < eps);

        fmt::println("Dot products match extended metric diagonal");
    }

    TEST_CASE("G<3,0,0>: exponential function R = exp(bivec)")
    {
        fmt::println("G<3,0,0>: exponential function R = exp(bivec)");

        // rotation by 30° in the e12 plane (e1^e2)
        auto u = vec3d{1.0, 0.0, 0.0};
        auto v = vec3d(std::cos(pi / 6.0), std::sin(pi / 6.0), 0.0); // unit vec +30°
        auto r = nrm(u) * nrm(v);

        auto angle_uv = angle(u, v);
        auto angle_vu = angle(v, u);
        auto B = -0.5 * angle_uv * e12_3d; // B = -(phi/2)*e12_3d for rotation by phi

        auto uv = u * v;
        auto vu = v * u;

        auto R = get_rotor(e12_3d, deg2rad(30));
        auto R2 = exp(B);
        auto R3 = sqrt(vu);

        auto v2 = rotate(u, R);
        auto v3 = rotate(u, R2);
        auto v4 = rotate(u, R3);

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
        CHECK(nrm(gr2(R * rev(R))) <= eps);

        // we have a rotor R2
        CHECK(gr0(R2 * rev(R2)) == 1.0);
        CHECK(nrm(gr2(R2 * rev(R2))) <= eps);

        // we have a rotor R3
        CHECK(gr0(R3 * rev(R3)) == 1.0);
        CHECK(nrm(gr2(R3 * rev(R3))) <= eps);

        CHECK(v == rotate(u, sqrt(vu)));
        CHECK(u == rotate(v, sqrt(uv)));

        CHECK(exp(e12_3d * pi) == mvec3d_e{scalar3d{-1.0}});

        fmt::println("");
    }

    TEST_CASE("G<3,0,0>: exponential function R = exp(bivec) for 24 angles")
    {
        fmt::println("G<3,0,0>: exponential function R = exp(bivec) for 24 angles");

        // test exp() for 24 uniformly distributed angles in [-pi, pi)
        // rotation plane: e12_3d (e1^e2), reference vector: e1_3d
        int const n_angles = 24;
        for (int k = 0; k < n_angles; ++k) {

            value_t const phi = -pi + k * (2.0 * pi / n_angles); // step: pi/12 = 15°
            auto const B =
                -(phi / 2.0) * e12_3d; // B = -(phi/2)*e12_3d for rotation by phi

            auto const R = exp(B);
            auto const R_ref = get_rotor(e12_3d, phi);

            // exp(B) must be a valid rotor: R * rev(R) == 1 (scalar), 0 (bivector)
            CHECK(std::abs(to_val(gr0(R * rev(R))) - 1.0) <= eps);
            CHECK(nrm(gr2(R * rev(R))) <= eps);

            // exp(-(phi/2) * e12_3d) must match get_rotor(e12_3d, phi) component-wise
            CHECK(std::abs(to_val(gr0(R)) - to_val(gr0(R_ref))) <= eps);
            CHECK(nrm(gr2(R) - gr2(R_ref)) <= eps);

            // rotating e1 by R must give (cos(phi), sin(phi), 0)
            auto const v_rot = rotate(e1_3d, R);
            CHECK(std::abs(v_rot.x - std::cos(phi)) <= eps);
            CHECK(std::abs(v_rot.y - std::sin(phi)) <= eps);
            CHECK(std::abs(v_rot.z) <= eps);
        }

        fmt::println("");
    }

    TEST_CASE("G<3,0,0>: square root function S = sqrt(rotor) for 24 angles")
    {
        fmt::println("G<3,0,0>: square root function S = sqrt(rotor) for 24 angles");

        // test sqrt() for 24 uniformly distributed angles in [-pi, pi)
        // R = get_rotor(e12_3d, phi) = exp(-phi/2 * e12_3d) encodes rotation by phi.
        // sqrt() uses normalize(1 + M), which halves the half-angle:
        //   sqrt(R) = exp(-phi/4 * e12_3d) = get_rotor(e12_3d, phi/2)
        // => sqrt(R) encodes rotation by phi/2.
        int const n_angles = 24;
        for (int k = 0; k < n_angles; ++k) {

            value_t const phi = -pi + k * (2.0 * pi / n_angles); // step: pi/12 = 15°
            auto const R = get_rotor(e12_3d, phi);               // exp(-phi/2 * e12_3d)
            auto const S = sqrt(R);
            auto const S_ref = get_rotor(e12_3d, phi / 2.0); // exp(-phi/4 * e12_3d)

            // sqrt(R) must be a valid rotor: S * rev(S) == 1 (scalar), 0 (bivector)
            CHECK(std::abs(to_val(gr0(S * rev(S))) - 1.0) <= eps);
            CHECK(nrm(gr2(S * rev(S))) <= eps);

            // sqrt(exp(-phi/2 * e12_3d)) must equal exp(-phi/4 * e12_3d) component-wise
            CHECK(std::abs(to_val(gr0(S)) - to_val(gr0(S_ref))) <= eps);
            CHECK(nrm(gr2(S) - gr2(S_ref)) <= eps);

            // rotating e1 by S = exp(-phi/4 * e12_3d) must give (cos(phi/2), sin(phi/2),
            // 0)
            auto const v_rot = rotate(e1_3d, S);
            CHECK(std::abs(v_rot.x - std::cos(phi / 2.0)) <= eps);
            CHECK(std::abs(v_rot.y - std::sin(phi / 2.0)) <= eps);
            CHECK(std::abs(v_rot.z) <= eps);
        }

        fmt::println("");
    }

    TEST_CASE("G<3,0,0>: logarithm function B = log(rotor) for 24 angles")
    {
        fmt::println("G<3,0,0>: logarithm function B = log(rotor) for 24 angles");

        // log() is the inverse of exp(): log(exp(B)) == B (within the principal range
        // |B| < pi) and exp(log(R)) == R. A tilted rotation plane exercises the full
        // bivector (all three components), over 24 angles avoiding the +-pi endpoints.
        auto const B_hat = normalize(bivec3d{1.0, -2.0, 2.0}); // unit rotation plane
        int const n_angles = 24;
        for (int k = 0; k < n_angles; ++k) {

            value_t const phi = -pi + (k + 0.5) * (2.0 * pi / n_angles); // in (-pi, pi)
            auto const B = phi * B_hat;
            auto const R = exp(B);
            auto const B_back = log(R);

            // log recovers the generator bivector
            CHECK(nrm(B_back - B) <= eps);

            // exp(log(R)) reproduces R component-wise
            auto const R_back = exp(B_back);
            CHECK(std::abs(to_val(gr0(R_back)) - to_val(gr0(R))) <= eps);
            CHECK(nrm(gr2(R_back) - gr2(R)) <= eps);
        }

        fmt::println("");
    }

    TEST_CASE("MVec3d: geometric product replacements")
    {
        fmt::println("MVec3d: geometric product replacements");

        auto s = scalar3d(5.0);
        auto v = vec3d{1.0, 2.0, 1.0};
        auto B = bivec3d{-1.0, 2.0, 1.0};
        auto ps = pscalar3d(-5.0);

        auto s1 = scalar3d(-3.0);
        auto v1 = vec3d{-3.0, -1.5, 2.0};
        auto B1 = bivec3d{-3.0, -1.5, 2.0};
        auto ps1 = pscalar3d(2.0);

        auto mv0 = mvec3d{scalar3d{}, v, B, ps}; // contains no scalar part
        auto mv1 = mvec3d{s, v, B, ps};          // contains a scalar part

        fmt::println("   mv0  = {}", mv0);
        fmt::println("   mv1  = {}", mv1);

        // all following tests must only work for vector multivector combinations
        //
        // check: v * mv == (mv >> v) + wdg(v, mv)
        // check: mv * v == (v << mv) + wdg(mv, v)
        //
        REQUIRE_FALSE(ps1 * mv0 == (mv0 >> ps1) + wdg(ps1, mv0));
        REQUIRE_FALSE(ps1 * mv1 == (mv1 >> ps1) + wdg(ps1, mv1));
        //
        REQUIRE_FALSE(B1 * mv0 == (mv0 >> B1) + wdg(B1, mv0));
        REQUIRE_FALSE(B1 * mv1 == (mv1 >> B1) + wdg(B1, mv1));
        //
        CHECK(v1 * mv0 == (mv0 >> v1) + wdg(v1, mv0));
        CHECK(v1 * mv1 == (mv1 >> v1) + wdg(v1, mv1));
        //
        REQUIRE_FALSE(s1 * mv0 == (mv0 >> s1) + wdg(s1, mv0));
        REQUIRE_FALSE(s1 * mv1 == (mv1 >> s1) + wdg(s1, mv1));
        //
        // now with reversed arguments (only for vectors)
        CHECK(mv0 * v1 == (v1 << mv0) + wdg(mv0, v1));
        CHECK(mv1 * v1 == (v1 << mv1) + wdg(mv1, v1));
    }

    TEST_CASE("MVec3d: dualization - complement vs. pseudoscalar-multiplication")
    {
        fmt::println("MVec3d: dualization - complement vs. pseudoscalar-multiplication");
        fmt::println("");

        ////////////////////////////////////////////////////////////////////////////////
        // Two schools of thought for dualizing a blade / multivector A in ega3d:
        //
        //   (1) THIS LIBRARY (metric + complement):
        //       dual(A) = cmpl(G * A), where G is the extended metric. In ega the metric
        //       is the identity, so dual(A) == cmpl(A). The complement is defined via the
        //       outer (wedge) product:  A ^ cmpl(A) = I_3d. Equivalently the right dual
        //       satisfies  dual(A) = rev(A) * I_3d  (note the reversion of A).
        //
        //   (2) OTHER SCHOOL (multiplication by the pseudoscalar):
        //       to_dual(A)   = A * I_3d           (right-multiply by the pseudoscalar)
        //       from_dual(A) = A * inv(I_3d)      (divide by the pseudoscalar,
        //                                          i.e. multiply by its inverse)
        //       Here NO reversion is applied to A before multiplying.
        //
        // The only difference between the two forward operations is the reversion of A:
        //
        //       dual(A) = rev(A) * I_3d  vs.  to_dual(A) = A * I_3d
        //
        // For a pure grade-k blade  rev(A) = (-1)^(k(k-1)/2) * A, so the two results
        // differ exactly by the reversion sign of grade k:
        //
        //       grade k        0    1    2    3
        //       (-1)^(k(k-1)/2) +    +    -    -
        //
        // => scalar (k=0) and vector (k=1) results agree, while bivector (k=2) and
        //    pseudoscalar (k=3) results have opposite signs.
        //
        // FORWARD dualization (primal -> dual) for every basis element:
        //
        //   primal A   grade   ours: dual(A)=rev(A)*I_3d   theirs: A*I_3d   sign
        //   --------   -----   ------------------------    --------------   ----
        //      1         0              e123                    e123          +
        //      e1        1              e23                     e23           +
        //      e2        1              e31                     e31           +
        //      e3        1              e12                     e12           +
        //      e23       2              e1                     -e1            -
        //      e31       2              e2                     -e2            -
        //      e12       2              e3                     -e3            -
        //      e123      3              1                      -1             -
        ////////////////////////////////////////////////////////////////////////////////

        auto const s = scalar3d{3.0};
        auto const v = vec3d{1.0, 2.0, 3.0};
        auto const B = bivec3d{1.0, 2.0, 3.0};
        auto const ps = pscalar3d{4.0};

        // forward dualization: ours (complement) vs. theirs (A * I_3d)
        auto const s_dual_ours = dual(s);   // -> pscalar3d
        auto const s_dual_mul = s * I_3d;   // -> pscalar3d
        auto const v_dual_ours = dual(v);   // -> bivec3d
        auto const v_dual_mul = v * I_3d;   // -> bivec3d
        auto const B_dual_ours = dual(B);   // -> vec3d
        auto const B_dual_mul = B * I_3d;   // -> vec3d
        auto const ps_dual_ours = dual(ps); // -> scalar3d
        auto const ps_dual_mul = ps * I_3d; // -> scalar3d

        // The GA formatters use fmt::nested_formatter, so a width spec like "{:<17}"
        // would pad the nested number, not the whole "Scalar3d(...)" token. Stringify
        // first, then pad the string, so columns line up regardless of the type printed.
        auto const sf = [](auto const& x) { return fmt::format("{}", x); };

        // one row of the forward/backward comparison table (column widths fixed)
        auto const dual_row = [&sf](std::string_view grade, auto const& operand,
                                    auto const& ours, auto const& theirs,
                                    std::string_view relation) {
            fmt::println("   {:^5} | {:<16} | {:<16} | {:<19} | {}", grade, sf(operand),
                         sf(ours), sf(theirs), relation);
        };
        auto const rule = [] { fmt::println("   {:-<82}", ""); };

        fmt::println("   FORWARD dualization  (primal A  ->  dual):");
        rule();
        fmt::println("   {:^5} | {:<16} | {:<16} | {:<19} | {}", "grade", "primal A",
                     "ours: dual(A)", "theirs: A*I_3d", "relation");
        rule();
        dual_row("0", s, s_dual_ours, s_dual_mul, "equal");
        dual_row("1", v, v_dual_ours, v_dual_mul, "equal");
        dual_row("2", B, B_dual_ours, B_dual_mul, "opposite sign");
        dual_row("3", ps, ps_dual_ours, ps_dual_mul, "opposite sign");
        fmt::println("");

        // grade 0 and grade 1: both schools agree
        CHECK(s_dual_mul == s_dual_ours);
        CHECK(v_dual_mul == v_dual_ours);
        // grade 2 and grade 3: results differ by the reversion sign (opposite signs)
        CHECK(B_dual_mul == -B_dual_ours);
        CHECK(ps_dual_mul == -ps_dual_ours);

        // explicit forward results for every basis element (the FORWARD table above):
        // grade 0 (scalar) and grade 1 (vector) -> both schools identical
        CHECK(dual(one_3d) == I_3d);
        CHECK(one_3d * I_3d == I_3d);
        CHECK(dual(e1_3d) == e23_3d);
        CHECK(e1_3d * I_3d == e23_3d);
        CHECK(dual(e2_3d) == e31_3d);
        CHECK(e2_3d * I_3d == e31_3d);
        CHECK(dual(e3_3d) == e12_3d);
        CHECK(e3_3d * I_3d == e12_3d);
        // grade 2 (bivector) and grade 3 (pseudoscalar) -> theirs is negated
        CHECK(dual(e23_3d) == e1_3d);
        CHECK(e23_3d * I_3d == -e1_3d);
        CHECK(dual(e31_3d) == e2_3d);
        CHECK(e31_3d * I_3d == -e2_3d);
        CHECK(dual(e12_3d) == e3_3d);
        CHECK(e12_3d * I_3d == -e3_3d);
        CHECK(dual(I_3d) == one_3d);
        CHECK(I_3d * I_3d == -one_3d);

        ////////////////////////////////////////////////////////////////////////////////
        // same comparison for a full multivector. dual() maps grade k -> grade (3-k),
        // so the input-grade sign table above shows up as: the result components coming
        // from the input scalar (-> gr3) and input vector (-> gr2) agree, while those
        // coming from the input bivector (-> gr1) and input pseudoscalar (-> gr0) flip.
        ////////////////////////////////////////////////////////////////////////////////

        auto const M = mvec3d{3.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0};
        auto const M_dual_ours = dual(M);    // complement based
        auto const M_dual_mul = M * I_3d_mv; // pseudoscalar multiplication based

        fmt::println("   full multivector  M = {}:", M);
        fmt::println("     {:<22} = {}", "ours : dual(M)", sf(M_dual_ours));
        fmt::println("     {:<22} = {}", "them : M * I_3d_mv", sf(M_dual_mul));
        fmt::println("     (gr0, gr1 flip sign; gr2, gr3 agree)");
        fmt::println("");

        // grade-wise: gr0 (from input ps) and gr1 (from input bivec) flip sign,
        //             gr2 (from input vec) and gr3 (from input scalar) are equal
        CHECK(gr0(M_dual_mul) == -gr0(M_dual_ours));
        CHECK(gr1(M_dual_mul) == -gr1(M_dual_ours));
        CHECK(gr2(M_dual_mul) == gr2(M_dual_ours));
        CHECK(gr3(M_dual_mul) == gr3(M_dual_ours));

        ////////////////////////////////////////////////////////////////////////////////
        // inverse dualization (from dual) and a structural consequence:
        //
        //   - our complement-based dual is an INVOLUTION in odd-dimensional ega3d:
        //         dual(dual(A)) == A
        //
        //   - right-multiplication by the pseudoscalar is NOT an involution, because
        //         I_3d * I_3d == -1   (so (A * I_3d) * I_3d == -A).
        //     Hence the other school must explicitly divide by I_3d to undualize:
        //         (A * I_3d) * inv(I_3d) == A,     with inv(I_3d) == -I_3d.
        //
        // BACKWARD dualization (dual -> primal) for every basis element:
        //   ours re-applies dual()  (involution);  theirs is A*inv(I_3d) == -(A*I_3d).
        //
        //   dual A    grade   ours: dual(A)   theirs: A*inv(I_3d)   sign
        //   ------    -----   -------------   -------------------   ----
        //      1        0          e123             -e123            -
        //      e1       1          e23              -e23             -
        //      e2       1          e31              -e31             -
        //      e3       1          e12              -e12             -
        //      e23      2          e1                e1              +
        //      e31      2          e2                e2              +
        //      e12      2          e3                e3              +
        //      e123     3          1                 1               +
        ////////////////////////////////////////////////////////////////////////////////

        fmt::println("   BACKWARD dualization  (dual A  ->  primal):");
        rule();
        fmt::println("   {:^5} | {:<16} | {:<16} | {:<19} | {}", "grade", "dual A",
                     "ours: dual(A)", "theirs: A*inv(I_3d)", "relation");
        rule();
        dual_row("0", s, dual(s), s * inv(I_3d), "opposite sign");
        dual_row("1", v, dual(v), v * inv(I_3d), "opposite sign");
        dual_row("2", B, dual(B), B * inv(I_3d), "equal");
        dual_row("3", ps, dual(ps), ps * inv(I_3d), "equal");
        fmt::println("");

        fmt::println("   pseudoscalar facts (why the two backward operations differ):");
        fmt::println("     {:<18} = {:<14} ({})", "I_3d * I_3d", sf(I_3d * I_3d),
                     "I_3d^2 = -1  =>  *I_3d is not an involution");
        fmt::println("     {:<18} = {:<14} ({})", "inv(I_3d)", sf(inv(I_3d)),
                     "== rev(I_3d) for the unit pseudoscalar");
        fmt::println("     {:<18} = {}", "rev(I_3d)", sf(rev(I_3d)));
        fmt::println("     {:<18} = {:<14} ({})", "I_3d * inv(I_3d)",
                     sf(I_3d * inv(I_3d)), "round-trip identity");
        fmt::println("");

        // check inv == rev
        CHECK(inv(I_3d) == rev(I_3d));

        // explicit backward results for every basis element (the BACKWARD table above):
        // grade 0 (scalar) and grade 1 (vector): theirs is negated relative to ours
        CHECK(dual(one_3d) == I_3d);
        CHECK(one_3d * inv(I_3d) == -I_3d);
        CHECK(dual(e1_3d) == e23_3d);
        CHECK(e1_3d * inv(I_3d) == -e23_3d);
        CHECK(dual(e2_3d) == e31_3d);
        CHECK(e2_3d * inv(I_3d) == -e31_3d);
        CHECK(dual(e3_3d) == e12_3d);
        CHECK(e3_3d * inv(I_3d) == -e12_3d);
        // grade 2 (bivector) and grade 3 (pseudoscalar): both schools identical
        CHECK(dual(e23_3d) == e1_3d);
        CHECK(e23_3d * inv(I_3d) == e1_3d);
        CHECK(dual(e31_3d) == e2_3d);
        CHECK(e31_3d * inv(I_3d) == e2_3d);
        CHECK(dual(e12_3d) == e3_3d);
        CHECK(e12_3d * inv(I_3d) == e3_3d);
        CHECK(dual(I_3d) == one_3d);
        CHECK(I_3d * inv(I_3d) == one_3d);

        // our dual undoes itself
        CHECK(dual(dual(s)) == s);
        CHECK(dual(dual(v)) == v);
        CHECK(dual(dual(B)) == B);
        CHECK(dual(dual(ps)) == ps);

        // multiplying by I_3d twice negates (I_3d^2 == -1)
        CHECK(I_3d * I_3d == scalar3d{-1.0});
        CHECK((v * I_3d) * I_3d == -v);
        CHECK((B * I_3d) * I_3d == -B);

        // the other school recovers the original by dividing by the pseudoscalar
        CHECK(inv(I_3d) == -I_3d);
        CHECK((s * I_3d) * inv(I_3d) == s);
        CHECK((v * I_3d) * inv(I_3d) == v);
        CHECK((B * I_3d) * inv(I_3d) == B);
        CHECK((ps * I_3d) * inv(I_3d) == ps);

        ////////////////////////////////////////////////////////////////////////////////
        // concrete round-trip examples, with the explicit intermediate (dual) values
        // spelled out for all four grades: s = 3, v = (1,2,3), B = (1,2,3), ps = 4.
        ////////////////////////////////////////////////////////////////////////////////

        auto const rt_row = [&sf](std::string_view input, std::string_view school,
                                  auto const& fwd, auto const& bwd) {
            fmt::println("   {:<16} | {:<6} | {:<16} | {}", input, school, sf(fwd),
                         sf(bwd));
        };
        fmt::println("   concrete round trips (forward, then backward recovers input):");
        fmt::println("   {:-<70}", "");
        fmt::println("   {:<16} | {:<6} | {:<16} | {}", "input", "school",
                     "forward (dual)", "backward (-> input)");
        fmt::println("   {:-<70}", "");
        rt_row(fmt::format("s={}", sf(s)), "ours", dual(s), dual(dual(s)));
        rt_row("", "them", s * I_3d, (s * I_3d) * inv(I_3d));
        rt_row(fmt::format("v={}", sf(v)), "ours", dual(v), dual(dual(v)));
        rt_row("", "them", v * I_3d, (v * I_3d) * inv(I_3d));
        rt_row(fmt::format("B={}", sf(B)), "ours", dual(B), dual(dual(B)));
        rt_row("", "them", B * I_3d, (B * I_3d) * inv(I_3d));
        rt_row(fmt::format("ps={}", sf(ps)), "ours", dual(ps), dual(dual(ps)));
        rt_row("", "them", ps * I_3d, (ps * I_3d) * inv(I_3d));
        fmt::println("");

        // scalar s=3: forward dual agrees, both schools round-trip to s
        CHECK(dual(s) == pscalar3d{3.0});               // ours, forward
        CHECK(s * I_3d == pscalar3d{3.0});              // theirs, forward (equal)
        CHECK(dual(dual(s)) == scalar3d{3.0});          // ours, backward -> s
        CHECK((s * I_3d) * inv(I_3d) == scalar3d{3.0}); // theirs, backward -> s

        // vector v=(1,2,3): forward dual agrees, both schools round-trip to v
        CHECK(dual(v) == bivec3d{1.0, 2.0, 3.0});              // ours, forward
        CHECK(v * I_3d == bivec3d{1.0, 2.0, 3.0});             // theirs, forward (equal)
        CHECK(dual(dual(v)) == vec3d{1.0, 2.0, 3.0});          // ours, backward -> v
        CHECK((v * I_3d) * inv(I_3d) == vec3d{1.0, 2.0, 3.0}); // theirs, backward -> v

        // bivector B=(1,2,3): forward duals have opposite sign, both round-trip to B
        CHECK(dual(B) == vec3d{1.0, 2.0, 3.0});         // ours, forward
        CHECK(B * I_3d == vec3d{-1.0, -2.0, -3.0});     // theirs, forward (negated)
        CHECK(dual(dual(B)) == bivec3d{1.0, 2.0, 3.0}); // ours, backward -> B
        CHECK((B * I_3d) * inv(I_3d) == bivec3d{1.0, 2.0, 3.0}); // theirs, backward -> B

        // pseudoscalar ps=4: forward duals have opposite sign, both round-trip to ps
        CHECK(dual(ps) == scalar3d{4.0});                 // ours, forward
        CHECK(ps * I_3d == scalar3d{-4.0});               // theirs, forward (negated)
        CHECK(dual(dual(ps)) == pscalar3d{4.0});          // ours, backward -> ps
        CHECK((ps * I_3d) * inv(I_3d) == pscalar3d{4.0}); // theirs, backward -> ps
    }


    TEST_CASE("ega3d: is_close and is_same_rotation")
    {
        fmt::println("ega3d: is_close and is_same_rotation");

        // Both comparisons are relative; they differ in budget. operator== allows five
        // ulps -- the same computation, minor rounding -- and is_close ~4500, for values
        // computed independently. At coordinates of order 1e6 one ulp is ~1.2e-10, and
        // both accept it; an ABSOLUTE tolerance would have rejected it, which is what
        // this pair of checks exists to pin.
        auto const big = vec3d{1.0e6, 2.0e6, 3.0e6};
        auto const big_1ulp = vec3d{std::nextafter(big.x, value_t(1e9)), big.y, big.z};
        CHECK(big == big_1ulp);
        CHECK(is_close(big, big_1ulp));

        // operator== is the tighter of the two: 100 ulps is past its budget, well
        // inside is_close's
        auto const big_100ulp =
            vec3d{big.x + value_t(100.0) * (big_1ulp.x - big.x), big.y, big.z};
        CHECK(big != big_100ulp);
        CHECK(is_close(big, big_100ulp));

        // not merely permissive: a relative 1e-9 is still rejected at the default
        CHECK(!is_close(big,
                        vec3d{value_t(big.x * (1.0 + scaled_tol(1e-9))), big.y, big.z}));

        // and distinct from is_congruent, which allows an arbitrary scale factor
        CHECK(is_congruent(vec3d{1.0, 2.0, 3.0}, vec3d{2.0, 4.0, 6.0}));
        CHECK(!is_close(vec3d{1.0, 2.0, 3.0}, vec3d{2.0, 4.0, 6.0}));

        // is_same_rotation: rotors DOUBLE-COVER the rotations, so R and -R rotate
        // identically while comparing unequal component by component
        auto const R = exp(-e12_3d * 0.6);
        auto const R_neg = mvec3d_e{-R};
        auto const v = vec3d{1.0, 2.0, 3.0};

        CHECK(R != R_neg);                 // representations differ ...
        CHECK(is_same_rotation(R, R_neg)); // ... the rotation does not
        CHECK(rotate(v, R) == rotate(v, R_neg));

        // a 2*pi turn is the identity rotation but returns the NEGATED rotor
        auto const R_2pi = exp(-e12_3d * pi);
        CHECK(is_same_rotation(R_2pi, mvec3d_e{Scalar3d<double>(1.0)}));
        CHECK(rotate(v, R_2pi) == v);

        // it still separates rotations that really differ
        CHECK(!is_same_rotation(R, exp(-e12_3d * 0.7)));
        CHECK(!is_same_rotation(exp(-e12_3d * 0.6), exp(-e23_3d * 0.6)));

        // a scaled rotor is not the same rotation -- the sandwich scales by |R|^2
        CHECK(!is_same_rotation(R, mvec3d_e{2.0 * R}));

        fmt::println("");
    }


    TEST_CASE("MVec3d: is_close for the odd and the full multivector")
    {
        fmt::println("MVec3d: is_close for the odd and the full multivector");

        auto A = mvec3d{1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
        auto B = A;
        CHECK(is_close(A, B));
        B.c0 += scaled_tol(1.0e-6);
        CHECK(!is_close(A, B));

        auto U = mvec3d_u{1.0, 2.0, 3.0, 4.0};
        auto V = U;
        CHECK(is_close(U, V));
        V.c0 += scaled_tol(1.0e-6);
        CHECK(!is_close(U, V));

        // relative, not absolute: cf. operator==
        auto big = mvec3d{1.0e9, 2.0e9, 3.0e9, 4.0e9, 5.0e9, 6.0e9, 7.0e9, 8.0e9};
        // NOT named `near`: on MSVC <windows.h> arrives via doctest's implementation
        // section and defines the legacy `near`/`far` memory-model keywords as EMPTY
        // macros, so `auto near = ...` would expand to `auto = ...`.
        auto nearby = big;
        nearby.c3 += scaled_tol(1.0e-4);
        CHECK(is_close(big, nearby));
        CHECK(!(big == nearby));
    }

    TEST_CASE("PScalar3d: exp of a pseudoscalar (duality rotation, NOT a rotor)")
    {
        fmt::println("PScalar3d: exp of a pseudoscalar (duality rotation, NOT a rotor)");

        auto const al = 0.63;
        auto E = exp(pscalar3d(al));

        // cos(alpha) + I sin(alpha), and nothing at grades 1 and 2
        CHECK(std::abs(value_t(gr0(E)) - std::cos(al)) < eps);
        CHECK(std::abs(value_t(gr3(E)) - std::sin(al)) < eps);
        CHECK(nrm(gr1(E)) < eps);
        CHECK(nrm(gr2(E)) < eps);

        // composes like a complex phase and has unit magnitude
        CHECK(is_close(exp(pscalar3d(al)) * exp(pscalar3d(-0.41)),
                       exp(pscalar3d(al - 0.41))));
        CHECK(std::abs(nrm(E) - 1.0) < eps);

        // I_3d is CENTRAL, so the sandwich returns its argument unchanged: this is a
        // duality rotation acting by multiplication, not a motion
        auto X = mvec3d{scalar3d(0.5), vec3d{1.0, 2.0, 3.0}, bivec3d{-2.0, 1.0, 0.5},
                        pscalar3d(1.3)};
        CHECK(is_close(E * X, X * E));
        CHECK(is_close(E * X * rev(E), X));

        // alpha = pi/2 is the Hodge map: e -> -b, b -> e
        auto ev = vec3d{0.7, -0.3, 0.5};
        auto bv = vec3d{0.2, 0.9, -0.4};
        auto f = mvec3d{ev} + mvec3d{cmpl(bv)};
        auto fd = exp(pscalar3d(0.5 * pi)) * f;
        CHECK(is_close(gr1(fd), -bv));
        CHECK(is_close(gr2(fd), cmpl(ev)));
    }

    TEST_CASE("MVec3d: exp, cos and sin of a general multivector")
    {
        fmt::println("MVec3d: exp, cos and sin of a general multivector");

        auto one = []() { return mvec3d{scalar3d(1.0)}; };
        auto series_exp = [&](mvec3d const& Z) {
            mvec3d acc = one(), term = one();
            for (int m = 1; m <= 80; ++m) {
                term = term * Z * (1.0 / m);
                acc = acc + term;
            }
            return acc;
        };
        // the reference runs in double whatever value_t is: its alternating terms grow
        // far beyond the result before they cancel, which float cannot carry
        auto series_trig = [&](mvec3d const& Z, bool sine) {
            using Mvd = MVec3d<double>;
            Mvd const Zd(Z);
            Mvd acc{}, p = Mvd(one());
            double f = 1.0;
            for (int m = 0; m <= 80; ++m) {
                if (m > 0) {
                    p = p * Zd;
                    f *= m;
                }
                bool const take = sine ? (m % 2 == 1) : (m % 2 == 0);
                if (take) {
                    int const k = sine ? (m - 1) / 2 : m / 2;
                    acc = acc + ((k % 2 ? -1.0 : 1.0) / f) * p;
                }
            }
            return mvec3d(acc);
        };

        auto gen = mvec3d{scalar3d(0.4), vec3d{1.1, -0.7, 0.9}, bivec3d{0.3, -1.2, 0.6},
                          pscalar3d(1.5)};
        // an element of the subalgebra A(n) = span{1, n, I n, I} (the plane-wave case)
        auto n = normalize(vec3d{1.0, 2.0, -0.5});
        auto An = mvec3d{scalar3d(0.4)} + mvec3d{-0.7 * n} + mvec3d{0.9 * cmpl(n)} +
                  mvec3d{pscalar3d(1.3)};
        // a null W: |v| = |B| and v ^ B = 0, so W^2 = 0 and the series terminate
        auto nul = mvec3d{e1_3d} + mvec3d{cmpl(e1_3d)};
        auto zero = mvec3d{};

        for (auto const& Z : {gen, An, nul, zero, value_t(3.7) * gen}) {
            CHECK(is_close(exp(Z), series_exp(Z)));
            CHECK(is_close(cos(Z), series_trig(Z, false)));
            CHECK(is_close(sin(Z), series_trig(Z, true)));
        }

        // consistent with the single-grade overloads
        auto B = bivec3d{0.3, -1.2, 0.6};
        CHECK(is_close(exp(mvec3d{B}), mvec3d{exp(B)}));
        CHECK(is_close(exp(mvec3d{pscalar3d(1.5)}), exp(pscalar3d(1.5))));

        // identities
        CHECK(is_close(exp(zero), one()));
        CHECK(is_close(cos(gen) * cos(gen) + sin(gen) * sin(gen), one()));
        CHECK(is_close(exp(gen) * exp(-gen), one()));
        // Euler with the CENTRAL pseudoscalar
        CHECK(is_close(exp(mvec3d{I_3d} * gen), cos(gen) + mvec3d{I_3d} * sin(gen)));
        // addition theorems hold for COMMUTING arguments
        auto A2 = mvec3d{I_3d} * An;
        CHECK(is_close(An * A2, A2 * An));
        CHECK(is_close(exp(An + A2), exp(An) * exp(A2)));
        CHECK(is_close(cos(An + A2), cos(An) * cos(A2) - sin(An) * sin(A2)));
    }


    TEST_CASE("ega3d calculus: the four derivative types of nabla")
    {
        fmt::println("ega3d calculus: the four derivative types of nabla");

        auto r0 = vec3d{0.37, -0.62, 0.81};
        auto A = [](vec3d const& r) {
            return vec3d{r.y * r.z, r.x * r.x - r.z, std::sin(r.x) * r.y};
        };
        auto Bf = [&](vec3d const& r) { return cmpl(A(r)); };
        auto phi = [](vec3d const& r) {
            return scalar3d(std::sin(r.x) * r.y * r.y + r.z * r.z);
        };
        auto Tf = [](vec3d const& r) {
            return pscalar3d(std::cos(r.x) * r.y + r.z * r.z);
        };

        // classical references, computed independently
        auto curlA = [&](vec3d const& q) {
            vec3d c{};
            double const h = per_precision(1.0e-5, 1.0e-2); // round-off vs truncation
            for (int i = 0; i < 3; ++i) {
                auto e = i == 0 ? e1_3d : (i == 1 ? e2_3d : e3_3d);
                c = c + cross(e, (A(q + h * e) - A(q - h * e)) * (1.0 / (2 * h)));
            }
            return c;
        };
        auto divA = [&](vec3d const& q) {
            double d = 0.0;
            double const h = per_precision(1.0e-5, 1.0e-2);
            for (int i = 0; i < 3; ++i) {
                auto e = i == 0 ? e1_3d : (i == 1 ? e2_3d : e3_3d);
                d += value_t(dot(e, (A(q + h * e) - A(q - h * e)) * (1.0 / (2 * h))));
            }
            return d;
        };

        // scalar field: the outer derivative is the gradient, the inner one vanishes
        // a default step balances truncation against round-off: ~1e-10 in double, ~1e-5
        // in float, hence the bound per precision
        value_t const fd_tol = per_precision(1.0e-6, 1.0e-4);
        CHECK(nrm(nabla_wdg(phi, r0) - vec3d{std::cos(r0.x) * r0.y * r0.y,
                                             2 * std::sin(r0.x) * r0.y, 2 * r0.z}) <
              fd_tol);
        CHECK(std::abs(value_t(nabla_contract(phi, r0))) < eps);

        // vector field: inner = div, outer = dual(curl)
        CHECK(std::abs(value_t(nabla_contract(A, r0)) - divA(r0)) < fd_tol);
        CHECK(nrm(nabla_wdg(A, r0) - dual(curlA(r0))) < fd_tol);

        // the relations here are pinned with dual(), the map that carries the metric and
        // so survives a port to sta4ds, where cmpl and dual differ. ega3d cannot tell
        // the two apart -- that coincidence is what this pins, so a change to either map
        // fails here rather than silently in another algebra
        CHECK(is_close(cmpl(curlA(r0)), dual(curlA(r0))));
        CHECK(is_close(cmpl(nabla_wdg(A, r0)), dual(nabla_wdg(A, r0))));

        // bivector field: inner = -curl of its dual, outer = div of its dual
        CHECK(nrm(nabla_contract(Bf, r0) - (-curlA(r0))) < fd_tol);
        CHECK(std::abs(value_t(nabla_wdg(Bf, r0)) - divA(r0)) < fd_tol);

        // trivector field: inner = dual(grad of its coeff), outer vanishes (no grade 4)
        auto gt = vec3d{-std::sin(r0.x) * r0.y, std::cos(r0.x), 2 * r0.z};
        CHECK(nrm(nabla_contract(Tf, r0) - dual(gt)) < fd_tol);
        CHECK(std::abs(value_t(nabla_wdg(Tf, r0))) < eps);

        // a scalar, a vector and a bivector field that vary along x alone, so that nabla
        // is the product with e1, (d_x X >> e1) + (e1 ^ d_x X): 0 + e1, 1 + e12, e2 +
        // e123
        auto const Sx = [](vec3d const& r) { return scalar3d(r.x); };
        auto const Ax = [](vec3d const& r) { return r.x * (e1_3d + e2_3d); };
        auto const Bx = [](vec3d const& r) { return r.x * (e12_3d + e23_3d); };
        CHECK((scalar3d(1.0) >> e1_3d) == scalar3d(0.0));
        CHECK(((e1_3d + e2_3d) >> e1_3d) == scalar3d(1.0));
        CHECK(((e12_3d + e23_3d) >> e1_3d) == e2_3d);
        CHECK(std::abs(value_t(nabla_contract(Sx, r0))) < eps);
        CHECK(nrm(nabla_wdg(Sx, r0) - e1_3d) < fd_tol);
        CHECK(std::abs(value_t(nabla_contract(Ax, r0)) - 1.0) < fd_tol);
        CHECK(nrm(nabla_wdg(Ax, r0) - e12_3d) < fd_tol);
        CHECK(nrm(nabla_contract(Bx, r0) - e2_3d) < fd_tol);
        CHECK(std::abs(value_t(nabla_wdg(Bx, r0)) - 1.0) < fd_tol);
        CHECK(nrm(nabla(Sx, r0) - mvec3d(e1_3d)) < fd_tol);
        CHECK(nrm(nabla(Ax, r0) - e1_3d * (e1_3d + e2_3d)) < fd_tol);
        CHECK(nrm(nabla(Bx, r0) - e1_3d * (e12_3d + e23_3d)) < fd_tol);

        // the Laplacian is a scalar operator: it preserves the grade of the field
        CHECK(nrm(gr0(laplacian(A, r0))) < fd_tol);
        CHECK(nrm(gr2(laplacian(A, r0))) < fd_tol);
    }

    TEST_CASE("ega3d calculus: the inner derivative is a sum of contractions")
    {
        fmt::println("ega3d calculus: the inner derivative is a sum of contractions");

        // nabla multiplies like a vector, v * X = (X >> v) + (v ^ X), term by term with
        // the reciprocal vector e^i for v and the partial derivative d_i X for X:
        //
        //     nabla_contract(X) = sum_i (d_i X) >> e^i,    nabla_wdg(X) = sum_i e^i ^
        //     (d_i X)
        //
        // for a field of any grade. The fields are linear, X = sum_i x_i D_i, so that the
        // D_i are their partial derivatives.
        auto const r0 = vec3d{0.37, -0.62, 0.81};
        auto const off = [](auto const& a, auto const& b) {
            return std::sqrt(
                double(value_t(hd::ga::detail::coeff_sq(mvec3d(a) - mvec3d(b)))));
        };
        double const tol = per_precision(1.0e-8, 1.0e-4);
        auto const check = [&](auto const& D1, auto const& D2, auto const& D3) {
            auto const X = [&](vec3d const& r) { return r.x * D1 + r.y * D2 + r.z * D3; };
            CHECK(off(nabla_contract(X, r0),
                      (D1 >> e1_3d) + (D2 >> e2_3d) + (D3 >> e3_3d)) < tol);
            CHECK(off(nabla_wdg(X, r0),
                      wdg(e1_3d, D1) + wdg(e2_3d, D2) + wdg(e3_3d, D3)) < tol);
        };
        check(scalar3d(0.7), scalar3d(-1.3), scalar3d(0.4));
        check(vec3d{0.7, -0.2, 1.1}, vec3d{-0.5, 0.9, 0.3}, vec3d{1.2, 0.6, -0.8});
        check(bivec3d{0.7, -0.2, 1.1}, bivec3d{-0.5, 0.9, 0.3}, bivec3d{1.2, 0.6, -0.8});
        check(pscalar3d(0.7), pscalar3d(-1.3), pscalar3d(0.4));

        // for a vector field the contraction is the dot product; for a bivector field the
        // dot product is zero and the contraction is not
        CHECK((vec3d{0.7, -0.2, 1.1} >> e1_3d) == dot(e1_3d, vec3d{0.7, -0.2, 1.1}));
        CHECK(dot(mvec3d(e1_3d), mvec3d(e12_3d)) == scalar3d(0.0));
        CHECK((e12_3d >> e1_3d) == e2_3d);
    }

    TEST_CASE("ega3d calculus: nabla identities and rotation covariance")
    {
        fmt::println("ega3d calculus: nabla identities and rotation covariance");

        auto r0 = vec3d{0.37, -0.62, 0.81};
        auto A = [](vec3d const& r) {
            return vec3d{r.y * r.z, r.x * r.x - r.z, std::sin(r.x) * r.y};
        };
        auto Bf = [&](vec3d const& r) { return cmpl(A(r)); };

        // nabla_^ (nabla_^ M) = 0 and nabla_>> (nabla_>> M) = 0 -- these contain
        // curl(grad) = 0 and div(curl) = 0 as their classical cases
        auto outer = [&](vec3d const& q) { return nabla_wdg(A, q, 1.0e-3); };
        auto inner = [&](vec3d const& q) { return nabla_contract(Bf, q, 1.0e-3); };
        CHECK(std::abs(value_t(nabla_wdg(outer, r0, 1.0e-3))) < 1.0e-4);
        CHECK(std::abs(value_t(nabla_contract(inner, r0, 1.0e-3))) < 1.0e-4);

        // nabla_>> (nabla_^ X) + nabla_^ (nabla_>> X) = laplacian X: the vector
        // derivative is a square root of the Laplacian
        auto cA = [&](vec3d const& q) { return nabla_wdg(A, q, 1.0e-3); };
        auto dA = [&](vec3d const& q) { return nabla_contract(A, q, 1.0e-3); };
        if constexpr (value_t_is_double) { // h = 1e-3 twice over: round-off 0.1 in float
            CHECK(nrm(nabla_contract(cA, r0, 1.0e-3) + nabla_wdg(dA, r0, 1.0e-3) -
                      gr1(laplacian(A, r0, 1.0e-3))) < 1.0e-3);
        }

        // nabla f' = (nabla f)': the operator is rotation covariant
        auto R = exp(wdg(e1_3d, e2_3d), 0.4) * exp(wdg(e2_3d, e3_3d), 0.25);
        auto fr = [&](vec3d const& q) { return rotate(A(rotate(q, rev(R))), R); };
        auto N = nabla(A, rotate(r0, rev(R)));
        value_t const fd_tol = per_precision(1.0e-6, 1.0e-4); // a default step
        CHECK(std::abs(value_t(gr0(nabla(fr, r0))) - value_t(gr0(N))) < fd_tol);
        CHECK(nrm(gr2(nabla(fr, r0)) - rotate(gr2(N), R)) < fd_tol);

        // book problems: nabla . r = 3, nabla_^ r = 0, laplacian(1/r) = 0, nabla x_1 = e1
        auto rf = [](vec3d const& q) { return q; };
        // linear fields: exact up to rounding, which the step divides
        value_t const lin_tol = per_precision(1.0e-8, 1.0e-4);
        CHECK(std::abs(value_t(nabla_contract(rf, r0)) - 3.0) < lin_tol);
        CHECK(nrm(nabla_wdg(rf, r0)) < lin_tol);
        auto inv_r = [](vec3d const& q) { return scalar3d(1.0 / nrm(q)); };
        CHECK(std::abs(value_t(gr0(laplacian(inv_r, r0)))) <
              per_precision(1.0e-4, 2.0e-2));
        auto x1 = [](vec3d const& q) { return scalar3d(q.x); };
        CHECK(nrm(nabla_wdg(x1, r0) - e1_3d) < lin_tol);
    }

    TEST_CASE("ega3d calculus: stencil schemes deliver their advertised order")
    {
        fmt::println("ega3d calculus: stencil schemes deliver their advertised order");

        auto r0 = vec3d{0.37, -0.62, 0.81};
        auto A = [](vec3d const& r) {
            return vec3d{std::sin(r.x) * r.y, value_t(std::exp(0.3 * r.y) * r.z),
                         std::cos(r.z) * r.x};
        };
        auto div_exact = [&](vec3d const& r) {
            return std::cos(r.x) * r.y + 0.3 * std::exp(0.3 * r.y) * r.z -
                   std::sin(r.z) * r.x;
        };

        // the generator reports what it achieved -- at EVERY order, not only the low
        // ones. This used to stop at 6: order 8 and up came back reporting order 0,
        // which sent fd_step() to machine eps and made nabla wrong by ~45 % with no
        // error raised. Asking for more accuracy must never give less.
        for (int ord = 2; ord <= 12; ord += 2) {
            CAPTURE(ord);
            CHECK(central_scheme(1, ord).order == ord);
            CHECK(central_scheme(2, ord).order == ord);
        }
        // and the classical central weights come out
        auto d2 = central_scheme(2, 2);
        CHECK(std::abs(d2.weights[0] - 1.0) < eps);
        CHECK(std::abs(d2.weights[1] + 2.0) < eps);
        CHECK(std::abs(d2.weights[2] - 1.0) < eps);

        // halving h must reduce the error by 2^order -- this is what routing through
        // stencil_t buys over a hard-coded 3-point difference
        for (int ord : {2, 4, 6}) {
            auto sc = central_scheme(1, ord);
            double const h1 = 0.1, h2 = 0.05;
            double const e1 =
                std::abs(value_t(gr0(nabla(A, r0, sc, h1))) - div_exact(r0));
            double const e2 =
                std::abs(value_t(gr0(nabla(A, r0, sc, h2))) - div_exact(r0));
            double const observed = std::log2(e1 / e2);
            if constexpr (value_t_is_double) { // float's round-off hides order 6 at h2
                CHECK(observed > ord - 0.3);
                CHECK(observed < ord + 0.3);
            }
        }

        // the default step tracks the scheme's order, so a higher order is more accurate
        // at its own default step too
        double const err2 = std::abs(value_t(gr0(nabla(A, r0))) - div_exact(r0));
        double const err6 =
            std::abs(value_t(gr0(nabla(A, r0, central_scheme(1, 6)))) - div_exact(r0));
        CHECK(err6 < err2);

        // ... and that must still hold past order 6, at the DEFAULT step: this is the
        // end-to-end form of the regression above, where the divergence came back as
        // 0.83 instead of 1.50 because the step had collapsed
        for (int ord : {8, 10}) {
            CAPTURE(ord);
            double const err = std::abs(
                value_t(gr0(nabla(A, r0, central_scheme(1, ord)))) - div_exact(r0));
            CHECK(err < err2);
            CHECK(err < per_precision(1.0e-9, 1.0e-5));
        }

        // a staggered scheme samples on the half-offsets and develops between them,
        // so it never evaluates the field at r0 itself -- and still gets the answer
        double const err_stag =
            std::abs(value_t(gr0(nabla(A, r0, staggered_scheme(1, 4)))) - div_exact(r0));
        CHECK(err_stag < per_precision(1.0e-9, 1.0e-5));
    }

    TEST_CASE("ega3d calculus: an operator refuses a scheme for another derivative")
    {
        fmt::println(
            "ega3d calculus: an operator refuses a scheme for another derivative");

        // a scheme for the wrong derivative used to be applied all the same, its weights
        // scaled by the wrong power of h: laplacian() with a first-derivative scheme
        // returned the sum of the first derivatives, nabla() with a second-derivative
        // one the second derivatives, both without an error
        auto r0 = vec3d{0.37, -0.62, 0.81};
        auto phi = [](vec3d const& r) {
            return scalar3d(std::sin(r.x) * std::exp(r.y) * r.z);
        };
        CHECK_THROWS_WITH_AS(
            (void)laplacian(phi, r0, central_scheme(1, 2)),
            doctest::Contains("laplacian: needs a scheme for derivative 2"),
            std::invalid_argument);
        CHECK_THROWS_WITH_AS((void)nabla(phi, r0, central_scheme(2, 2)),
                             doctest::Contains("nabla: needs a scheme for derivative 1"),
                             std::invalid_argument);
        CHECK_NOTHROW((void)laplacian(phi, r0, central_scheme(2, 4)));
        CHECK_NOTHROW((void)nabla(phi, r0, central_scheme(1, 4)));

        // d_dt is the exception: its scheme chooses the time derivative, first or second
        auto wave = [](vec3d const& r, value_t t) { return scalar3d(std::sin(r.x - t)); };
        CHECK_NOTHROW((void)d_dt(wave, r0, value_t(0.2), central_scheme(2, 2)));
        CHECK_NOTHROW((void)d_dt(wave, r0, value_t(0.2), central_scheme(1, 2)));
    }

    TEST_CASE("ega3d calculus: a field's length in the place of the step")
    {
        // far from the origin, or for a field that changes over a short length, the
        // default step h0 max(1, |r|) is too large and the derivative wrong without an
        // error. Given the length L the step is h0 L max(1, |r| / L)^(1/(p+d)): a plane
        // wave of length L at a million times that length, by every operator that takes a
        // step
        fmt::println("ega3d calculus: a field's length in the place of the step");
        double const ratio = per_precision(1.0e6, 1.0e3);
        for (double const L : {0.01, 1.0, 50.0}) {
            CAPTURE(L);
            field_length const len(L);
            vec3d const k{1.0, 0.5, -0.8}, dir{0.3, 0.6, -0.4};
            vec3d const r = value_t(L * ratio) * vec3d{0.6, -0.7, 0.4};
            auto const phase = [&](vec3d const& q) {
                return double(k.x) * double(q.x) + double(k.y) * double(q.y) +
                       double(k.z) * double(q.z);
            };
            auto const phi = [&](vec3d const& q) {
                return scalar3d(value_t(std::sin(phase(q) / L)));
            };
            auto const A = [&](vec3d const& q) {
                return vec3d(value_t(std::sin(phase(q) / L)) * dir);
            };
            value_t const c = value_t(std::cos(phase(r) / L)),
                          s = value_t(std::sin(phase(r) / L)), l = value_t(L);
            // nabla of the wave, times L: the wave vector times cos
            vec3d const g = c * k;
            mvec3d const gA = mvec3d(g) * mvec3d(dir);
            auto const off = [](auto const& a, mvec3d const& b) {
                return std::sqrt(
                    double(value_t(hd::ga::detail::coeff_sq(mvec3d(a) - b))));
            };
            double const tol1 = per_precision(3.0e-6, 2.0e-2),
                         tol2 = per_precision(3.0e-4, 1.0e-1);
            CHECK(off(l * nabla(phi, r, len), mvec3d(g)) < tol1);
            CHECK(off(l * nabla(A, r, len), gA) < tol1);
            CHECK(off(l * nabla<4>(A, r, len), gA) < tol1);
            CHECK(off(l * nabla(A, r, central_scheme(1, 4), len), gA) < tol1);
            CHECK(off(l * nabla(A, r, staggered_scheme(1, 4), len), gA) < tol1);
            CHECK(off(l * mvec3d(nabla_contract(A, r, len)) +
                          l * mvec3d(nabla_wdg(A, r, len)),
                      gA) < tol1);
            CHECK(off(l * nabla([&](vec3d const& q) { return mvec3d(A(q)); }, r, len),
                      gA) < tol1);
            mvec3d const lA = (value_t(-(1.0 + 0.25 + 0.64)) * s) * mvec3d(dir);
            CHECK(off(l * l * laplacian(A, r, len), lA) < tol2);
            CHECK(off(l * l * laplacian<4>(A, r, len), lA) < tol2);
            CHECK(off(l * l * laplacian(A, r, central_scheme(2, 4), len), lA) < tol2);
            // the time over which a wave passes, at a late time
            vec3d const r0{0.1, 0.2, 0.3};
            value_t const t = value_t(L * ratio);
            auto const moving = [&](vec3d const& q, value_t at) {
                return vec3d(value_t(std::sin((phase(q) + 1.5 * double(at)) / L)) * dir);
            };
            double const pt = (phase(r0) + 1.5 * double(t)) / L;
            CHECK(off(l * d_dt(moving, r0, t, len),
                      value_t(1.5 * std::cos(pt)) * mvec3d(dir)) < tol1);
            CHECK(off(l * d_dt<4>(moving, r0, t, len),
                      value_t(1.5 * std::cos(pt)) * mvec3d(dir)) < tol1);
            CHECK(off(l * l * d_dt(moving, r0, t, central_scheme(2, 2), len),
                      value_t(-2.25 * std::sin(pt)) * mvec3d(dir)) < tol2);
            CHECK(off(l * nabla([&](vec3d const& q, value_t) { return A(q); }, r, t, len),
                      gA) < tol1);
            // FALSIFICATION: the default step
            CHECK(off(l * nabla(A, r), gA) > 0.1);
            CHECK(off(l * l * laplacian(A, r), lA) > 0.1);
        }
        // a step still is a step, and none the default
        auto const f = [](vec3d const& q) { return scalar3d(q.x * q.x * q.y); };
        vec3d const r{0.5, -1.5, 0.25};
        value_t const h0 =
            value_t(fd_step(central_scheme(1, 2),
                            std::sqrt(double(value_t(hd::ga::detail::coeff_sq(r))))));
        CHECK(nabla(f, r) == nabla(f, r, h0));
        CHECK(nabla(f, r, value_t(-1.0)) == nabla(f, r));
        CHECK(nabla(f, r, 1) == nabla(f, r, value_t(1.0)));
    }

    TEST_CASE("ega3d calculus: a field of one grade, by its components")
    {
        // nabla of a scalar, vector, bivector or trivector field is written out in its
        // components (detail::ega3d_partials); a field handed over as a full multivector
        // takes the general form, products with e_i of full multivectors. Both are the
        // same sums of the same samples, here at every grade, scheme and step
        fmt::println("ega3d calculus: a field of one grade, by its components");
        auto const check = [](auto const& f, auto low, auto high) {
            using T = std::remove_cvref_t<decltype(f(vec3d{}))>;
            auto const as_mv = [&](vec3d const& r) { return mvec3d(f(r)); };
            static_assert(std::is_same_v<decltype(nabla(f, vec3d{})), mvec3d>);
            static_assert(
                std::is_same_v<decltype(nabla_contract(f, vec3d{})), decltype(low)>);
            static_assert(
                std::is_same_v<decltype(nabla_wdg(f, vec3d{})), decltype(high)>);
            // rounding of the samples over the step, the only difference there may be
            auto const near_by = [](auto const& x, auto const& y, double step, int d) {
                double const tol = 40.0 * double(eps) / std::pow(step, d);
                return std::sqrt(double(detail::coeff_sq(mvec3d(x) - mvec3d(y)))) < tol;
            };
            for (int i = 0; i < 20; ++i) {
                double const t = 0.31 * i;
                vec3d const r{value_t(std::cos(t)), value_t(0.7 * std::sin(2.0 * t)),
                              value_t(0.2 * t - 1.0)};
                CAPTURE(i);
                for (value_t const h : {value_t(0.01), value_t(0.3)}) {
                    CHECK(near_by(nabla(f, r, h), nabla(as_mv, r, h), h, 1));
                    CHECK(near_by(nabla_contract(f, r, h) + mvec3d(nabla_wdg(f, r, h)),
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
                    near_by(nabla_contract<4>(f, r, hc) + mvec3d(nabla_wdg<4>(f, r, hc)),
                            nabla<4>(as_mv, r, hc), hc, 1));
                CHECK(near_by(laplacian<4>(f, r, hc),
                              laplacian(as_mv, r, central_scheme(2, 4), hc), hc, 2));
                CHECK(near_by(nabla(f, r, changed, hc), nabla(as_mv, r, changed, hc), hc,
                              1));
                CHECK(near_by(laplacian(f, r, changed2, hc),
                              laplacian(as_mv, r, changed2, hc), hc, 2));
                // the time derivative of a field moving through the point
                vec3d const u{value_t(0.3), value_t(-0.8), value_t(0.5)};
                auto const moving = [&](vec3d const& q, value_t s) {
                    return f(q + s * u);
                };
                auto const moving_mv = [&](vec3d const& q, value_t s) {
                    return mvec3d(f(q + s * u));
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
            vec3d const r0{value_t(1.5), value_t(-0.7), value_t(2.0)};
            int calls = 0;
            double reach = 0.0;
            auto const watched = [&](vec3d const& r) -> T {
                ++calls;
                reach = std::max(reach, std::sqrt(double(detail::coeff_sq(r - r0))));
                return f(r);
            };
            (void)nabla(watched, r0);
            CHECK(calls == 6);
            CHECK(std::abs(reach / fd_step(central_scheme(1, 2), nrm(r0)) - 1.0) < 1e-3);
            calls = 0;
            reach = 0.0;
            (void)laplacian(watched, r0);
            CHECK(calls == 7);
            CHECK(std::abs(reach / fd_step(central_scheme(2, 2), nrm(r0)) - 1.0) < 1e-3);
        };
        // every component depends on every coordinate, or a wrong sign in a term whose
        // derivative vanishes would pass
        auto const g = [](vec3d const& r, int k) {
            return value_t(std::sin((0.7 + 0.1 * k) * double(r.x) -
                                    (0.4 + 0.2 * k) * double(r.y) +
                                    (0.9 - 0.13 * k) * double(r.z) + k));
        };
        check([&](vec3d const& r) { return scalar3d(g(r, 0)); }, scalar3d{}, vec3d{});
        check([&](vec3d const& r) { return vec3d(g(r, 0), g(r, 1), g(r, 2)); },
              scalar3d{}, bivec3d{});
        check([&](vec3d const& r) { return bivec3d(g(r, 0), g(r, 1), g(r, 2)); }, vec3d{},
              pscalar3d{});
        check([&](vec3d const& r) { return pscalar3d(g(r, 0)); }, bivec3d{}, pscalar3d{});
    }

    TEST_CASE("ega3d calculus: a known gradient gives the better laplacian")
    {
        // nabla (nabla f) = laplacian f for a field of any grade: where G = nabla f is a
        // function, nabla(G) replaces second differences (rounding 1/h^2) by first ones
        // (1/h). This is why the operators on functions take no scheme with supplied
        // derivative values: that one still takes second differences, and at its best
        // step it is no better than the plain scheme of its order (measured 2026-12-24)
        fmt::println("ega3d calculus: a known gradient gives the better laplacian");
        auto const phi = [](vec3d const& r) { return scalar3d(std::exp(-nrm_sq(r))); };
        auto const grad_phi = [](vec3d const& r) {
            return vec3d(value_t(-2.0 * std::exp(-nrm_sq(r))) * r);
        };
        vec3d const k{0.3, -0.5, 0.8}; // a vector field phi k: nabla of it is grad(phi) k
        auto const A = [&](vec3d const& r) { return vec3d(value_t(phi(r)) * k); };
        auto const nabla_A = [&](vec3d const& r) {
            return mvec3d(grad_phi(r)) * mvec3d(k); // a scalar and a bivector
        };
        std::mt19937 rng(20261224u);
        std::uniform_real_distribution<double> u(-1.2, 1.2);
        for (int const ord : {2, 4}) {
            CAPTURE(ord);
            fd_scheme const first = central_scheme(1, ord),
                            second = central_scheme(2, ord);
            double e_lap = 0.0, e_nabla = 0.0, v_lap = 0.0, v_nabla = 0.0;
            for (int i = 0; i < 200; ++i) {
                vec3d const r{value_t(u(rng)), value_t(u(rng)), value_t(u(rng))};
                value_t const ref =
                    value_t((4.0 * nrm_sq(r) - 6.0) * std::exp(-nrm_sq(r)));
                auto sq = [](auto x) { return double(x) * double(x); };
                e_lap += sq(value_t(gr0(laplacian(phi, r, second))) - ref);
                e_nabla += sq(value_t(gr0(nabla(grad_phi, r, first))) - ref);
                // every grade of the result: ref k, and no trivector left over
                v_lap += double(nrm_sq(laplacian(A, r, second) - mvec3d(vec3d(ref * k))));
                v_nabla +=
                    double(nrm_sq(nabla(nabla_A, r, first) - mvec3d(vec3d(ref * k))));
            }
            fmt::println("    order {}: rms error {:.1e} -> {:.1e} (a scalar field), "
                         "{:.1e} -> {:.1e} (a vector field)",
                         ord, std::sqrt(e_lap / 200.0), std::sqrt(e_nabla / 200.0),
                         std::sqrt(v_lap / 200.0), std::sqrt(v_nabla / 200.0));
            // measured 680 and 230 in double, 24 and 15 in float
            double const gain = per_precision(ord == 2 ? 200.0 : 70.0, 5.0);
            CHECK(std::sqrt(e_nabla) * gain < std::sqrt(e_lap));
            CHECK(std::sqrt(v_nabla) * gain < std::sqrt(v_lap));
        }

        // the refusal names that way; the scheme is f'' from f and f' at three points
        fd_scheme hermite = make_scheme(0.0, 2, {-1.0, 0.0, 1.0}, {0.0}, {-1.0, 1.0});
        hermite.offset = true;
        CHECK(hermite.order == 4);
        CHECK_THROWS_WITH_AS((void)laplacian(phi, k, hermite),
                             doctest::Contains("laplacian f = nabla of its gradient"),
                             std::invalid_argument);
    }

    TEST_CASE("ega3d calculus: the single Maxwell equation on a plane wave")
    {
        fmt::println("ega3d calculus: the single Maxwell equation on a plane wave");

        // a vacuum plane wave as the electromagnetic multivector f = e + I b, with
        // e along e1, b along e2 and propagation along e3 (natural units, sqrt(eps mu) =
        // 1)
        double const w = 1.3, E0 = 0.8;
        auto wave = [&](vec3d const& q, double t) {
            double const ph = w * (q.z - t);
            return mvec3d(E0 * std::cos(ph) * e1_3d) +
                   mvec3d(cmpl(E0 * std::cos(ph) * e2_3d));
        };
        auto r0 = vec3d{0.37, -0.62, 0.81};
        double const t0 = 0.29;

        // D f = (nabla + sqrt(eps mu) d/dt) f = 0
        auto Df = nabla(wave, r0, t0, 1.0e-5) + d_dt(wave, r0, t0, 1.0e-5);
        CHECK(nrm(Df) < 1.0e-7);

        // the wave equation follows: box f = laplacian f - eps mu d2f/dt2 = 0
        auto lap = laplacian([&](vec3d const& q) { return wave(q, t0); }, r0, 1.0e-3);
        auto d2t = d_dt(wave, r0, t0, central_scheme(2, 2), 1.0e-3);
        CHECK(nrm(lap - d2t) < 1.0e-4);
    }

    TEST_CASE("ega3d: Griffiths -- the Gibbs dictionary in one algebra")
    {
        fmt::println("ega3d: Griffiths -- the Gibbs dictionary in one algebra");

        // The translation table between classical vector algebra (Griffiths,
        // Introduction to Electrodynamics 4th ed., ch. 1) and this library. Every row
        // is checked against a reference written out by hand, not against another
        // library call.
        vec3d const a{1.3, -0.7, 2.1}, b{-0.4, 1.9, 0.6}, c{0.8, 0.5, -1.7};
        auto cross_ref = [](vec3d const& u, vec3d const& v) {
            return vec3d{u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z,
                         u.x * v.y - u.y * v.x};
        };

        // (1.4)/(1.12)/(1.14): the cross product is the DUAL of the wedge. Both
        // spellings exist; wdg is the primitive and carries the plane, cross the axis
        CHECK(nrm(cross(a, b) - cross_ref(a, b)) < eps);
        CHECK(nrm(dual(wdg(a, b)) - cross_ref(a, b)) < eps);
        CHECK(dual(wdg(e1_3d, e2_3d)) == e3_3d);
        // the magnitude |a x b| = AB sin(theta) is the AREA -- no dual involved
        CHECK(nrm(cross(a, b)) == doctest::Approx(nrm(wdg(a, b))));

        // (1.15)/(1.16): the scalar triple product is the trivector, cyclic by the
        // antisymmetry of wdg rather than by a rule to remember
        CHECK(value_t(wdg(a, wdg(b, c))) ==
              doctest::Approx(value_t(dot(a, cross_ref(b, c)))));
        CHECK(value_t(wdg(a, wdg(b, c))) == doctest::Approx(value_t(wdg(b, wdg(c, a)))));

        // (1.17) BAC-CAB is not a mnemonic but a vector contracted into a blade
        CHECK(nrm(cross_ref(a, cross_ref(b, c)) - (a << wdg(b, c))) <
              scaled_tol(1.0e-14));
        CHECK(nrm(cross_ref(a, cross_ref(b, c)) + (wdg(b, c) >> a)) <
              scaled_tol(1.0e-14));
        // and it agrees with the book's right-hand side
        CHECK(nrm((a << wdg(b, c)) - (b * value_t(dot(a, c)) - c * value_t(dot(a, b)))) <
              scaled_tol(1.0e-14));

        // (11.56): the double cross product that runs through the radiation chapters
        // is a REJECTION -- the part of X perpendicular to the line of sight
        vec3d const n = normalize(c);
        vec3d const X{0.3, 0.9, -0.2};
        CHECK(nrm(cross_ref(n, cross_ref(n, X)) + reject_from(X, n)) <
              scaled_tol(1.0e-14));

        // (3.104)/(5.89): the field of a point dipole. Griffiths sets both as
        // problems (3.36, 5.34) because the coordinate-free form is the non-obvious
        // one. The GA form is a single REFLECTION in the separation direction, and
        // this pins the identity that rewrites it, at vector grade:
        //
        //     3 (p.rhat) rhat - p  ==  1/2 (p + 3 rhat (x) p (x) rhat)
        //
        // together with the split reading that says where the "3" went: writing
        // p = p_parallel + p_perp, the bracket is just 2 p_parallel - p_perp -- twice
        // the axial part minus the equatorial one. Gibbs notation has no name for
        // p_perp, which is why it has to write 3(p.rhat)rhat and subtract all of p.
        vec3d const p{0.7, -1.3, 0.4};
        vec3d const gibbs = 3.0 * value_t(dot(p, n)) * n - p;
        CHECK(nrm(0.5 * (p + 3.0 * gr1(n * p * n)) - gibbs) < scaled_tol(1.0e-14));
        CHECK(nrm(2.0 * project_onto(p, n) - reject_from(p, n) - gibbs) <
              scaled_tol(1.0e-14));
        // the sandwich itself is the axis reflection, 2(p.rhat)rhat - p
        CHECK(nrm(gr1(n * p * n) - (2.0 * value_t(dot(p, n)) * n - p)) <
              scaled_tol(1.0e-14));
        CHECK(nrm(gr1(n * p * n) - reflect_on_vec(p, n)) < eps);

        fmt::println("Gibbs dictionary: cross = dual(wdg), triple product = trivector, "
                     "BAC-CAB = contraction, double cross = rejection");
    }

    TEST_CASE("ega3d calculus: Maxwell WITH sources, and the field invariants")
    {
        fmt::println("ega3d calculus: Maxwell WITH sources, and the field invariants");

        // The plane-wave case above solves the source-free equation. Here the sources
        // are switched on, and the FOUR GRADES of one product are Griffiths' four
        // Maxwell equations (7.40). Natural units: c = eps0 = mu0 = 1.
        //
        //   gr0(nabla f) = div E          = rho / eps0        (2.14) Gauss
        //   gr1(nabla f) = -c curl B      = -mu0 c J          (5.56) Ampere
        //   gr2(nabla f) = I curl E       = 0     (static)    (7.16) Faraday
        //   gr3(nabla f) = I c div B      = 0                 (5.50) no monopoles
        //
        // fields with hand-computable sources: E = (rho/3) r has div E = rho and no
        // curl; B = (1/2) J x r has curl B = J and no divergence
        double const rho = 0.9;
        vec3d const J{0.0, 0.0, 1.4};
        auto cross_ref = [](vec3d const& u, vec3d const& v) {
            return vec3d{u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z,
                         u.x * v.y - u.y * v.x};
        };
        auto f = [&](vec3d const& q) {
            vec3d const E = (rho / 3.0) * q;
            vec3d const B = 0.5 * cross_ref(J, q);
            return mvec3d(E) + mvec3d(dual(B)); // f = e + I b
        };
        vec3d const r0{0.6, -0.3, 0.8};
        // the fields are linear, so any step is exact up to rounding -- and float's
        // rounding, divided by the step, wants a larger one
        value_t const h = per_precision(1.0e-4, 1.0e-1);
        value_t const lin_tol = per_precision(1.0e-8, 1.0e-5);
        auto const N = nabla(f, r0, h);
        CHECK(value_t(gr0(N)) == doctest::Approx(rho)); // Gauss
        CHECK(nrm(gr1(N) + J) < lin_tol);               // Ampere
        CHECK(nrm(gr2(N)) < lin_tol);                   // Faraday (static)
        CHECK(std::abs(value_t(gr3(N))) < lin_tol);     // no magnetic monopoles

        // falsify: a field with the wrong 1/3 factor reports a different charge density
        auto fbad = [&](vec3d const& q) {
            return mvec3d(0.5 * rho * q) + mvec3d(dual(0.5 * cross_ref(J, q)));
        };
        CHECK(value_t(gr0(nabla(fbad, r0, h))) != doctest::Approx(rho));

        // ---- the two field invariants and the two energy-momentum scalars ----------
        // Griffiths Prob. 12.47 asks the reader to show that (E.B) and (E^2 - c^2 B^2)
        // are relativistically invariant; they are the two grade parts of f * f
        vec3d const E{0.3, -1.2, 0.8}, B{1.1, 0.4, -0.6};
        auto const F = mvec3d(E) + mvec3d(dual(B));
        auto const FF = F * F;
        CHECK(value_t(gr0(FF)) ==
              doctest::Approx(value_t(nrm_sq(E)) - value_t(nrm_sq(B))));
        CHECK(value_t(gr3(FF)) == doctest::Approx(2.0 * value_t(dot(E, B))));
        // and f * rev(f) carries the energy density (8.5) and the Poynting vector
        // (8.10) -- the two halves of Poynting's theorem, in one product
        auto const FR = F * rev(F);
        CHECK(value_t(gr0(FR)) ==
              doctest::Approx(value_t(nrm_sq(E)) + value_t(nrm_sq(B))));
        CHECK(nrm(gr1(FR) - 2.0 * cross_ref(E, B)) < scaled_tol(1.0e-13));

        fmt::println("nabla f = rho - J: four grades, four Maxwell equations; f*f and "
                     "f*rev(f) carry the invariants and the energy/Poynting pair");
    }

    TEST_CASE("ega3d: the Lorentz force is a contraction of the flux density's bivector")
    {
        fmt::println("ega3d: the Lorentz force is a contraction of the flux density's "
                     "bivector");

        // q (E + v x b) = q (E + (v << dual(b))): the cross product is the dual of the
        // wedge, and the dual of a wedge is the regressive wedge of the duals, which is
        // the left contraction. The reference is written out in components.
        value_t const q = -1.6;
        vec3d const E{0.7, 0.2, -1.1}, b{1.1, 0.4, -0.6}, v{0.3, -1.2, 0.8};
        vec3d const v_x_b{v.y * b.z - v.z * b.y, v.z * b.x - v.x * b.z,
                          v.x * b.y - v.y * b.x};
        value_t const tol = scaled_tol(1.0e-14);

        CHECK(nrm(dual(wdg(v, b)) - v_x_b) < tol);
        CHECK(nrm(rwdg(dual(v), dual(b)) - v_x_b) < tol);
        CHECK(nrm((v << dual(b)) - v_x_b) < tol);
        CHECK(nrm(q * (E + (v << dual(b))) - q * (E + v_x_b)) < tol);

        // the magnetic force lies in the plane of dual(b) and is perpendicular to v
        CHECK(std::abs(value_t(wdg(v << dual(b), dual(b)))) < tol);
        CHECK(std::abs(value_t(dot(v << dual(b), v))) < tol);

        // falsify: the other contraction has the opposite sign
        CHECK(nrm((dual(b) >> v) + v_x_b) < tol);
        CHECK(nrm((dual(b) >> v) - v_x_b) > 1.0);
    }

    TEST_CASE("ega3d calculus: the pointwise nabla cannot see a delta function")
    {
        fmt::println("ega3d calculus: the pointwise nabla cannot see a delta function");

        // Griffiths sect. 1.5.1 opens with the paradox that motivates the Dirac delta:
        // E = rhat/r^2 has div E = 0 EVERYWHERE it can be evaluated, yet its flux
        // through any enclosing surface is 4 pi. The resolution is (1.99),
        // div(rhat/r^2) = 4 pi delta^3(r).
        //
        // The library has no delta and needs none -- a distribution is not an element of
        // any geometric algebra, and both reference books use delta symbolically. But
        // the consequence for THIS layer is a live trap and is pinned here: a field's
        // singular sources are invisible to the pointwise operator, so a numerical Gauss
        // law must be evaluated as a FLUX, never as a volume integral of nabla_contract.
        auto E = [](vec3d const& r) { return r / std::pow(nrm(r), value_t(3.0)); };

        // (a) the pointwise divergence, summed over a ball that CONTAINS the source
        value_t const R = 1.0;
        int const N = 20;
        value_t const hc = 2.0 * R / N;
        value_t vol_sum = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                for (int k = 0; k < N; ++k) {
                    vec3d const c{value_t(-R + (i + 0.5) * hc),
                                  value_t(-R + (j + 0.5) * hc),
                                  value_t(-R + (k + 0.5) * hc)};
                    if (nrm(c) > R) continue;
                    vol_sum += value_t(nabla_contract(E, c, 1.0e-4)) * hc * hc * hc;
                }
            }
        }
        CHECK(std::abs(vol_sum) < 1.0e-2); // ... reports essentially nothing

        // (b) the flux of the same field through the bounding sphere
        int const Nt = 100, Np = 200;
        value_t flux = 0.0;
        for (int a = 0; a < Nt; ++a) {
            for (int b = 0; b < Np; ++b) {
                value_t const th = (a + 0.5) * pi / Nt, ph = (b + 0.5) * 2.0 * pi / Np;
                vec3d const n{std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph),
                              std::cos(th)};
                flux += value_t(dot(E(R * n), n)) * R * R * std::sin(th) * (pi / Nt) *
                        (2.0 * pi / Np);
            }
        }
        CHECK(flux == doctest::Approx(4.0 * pi).epsilon(1.0e-4)); // ... the whole charge

        // (c) the entire source sits in the difference -- that difference IS the delta
        CHECK(flux - vol_sum == doctest::Approx(4.0 * pi).epsilon(1.0e-3));

        // (d) and sampling AT the singularity returns a finite-difference artefact of
        // order 1/h^2, not a delta: ~3e12 for h = 1e-4. Never read it as a value.
        CHECK(std::abs(value_t(nabla_contract(E, vec3d{}, 1.0e-4))) > 1.0e10);

        fmt::println("delta trap: div = 0 pointwise, flux = 4 pi; a numerical Gauss law "
                     "must be a flux, never a volume integral of nabla_contract");
    }

    TEST_CASE("ega3d calculus: Jancewicz P28 product rules and P29")
    {
        fmt::println("ega3d calculus: Jancewicz P28 product rules and P29");

        // Jancewicz Problems 0.28 (i)-(vi) and 0.29 (pp. 66-67) -- the product rules for
        // nabla acting on products of a vector field with a vector or a bivector field.
        // A, B are vector fields; Ab, Bb are bivector fields ("hatted" in the book):
        //
        //   (i)   grad.(A.Bb) = (grad^A).Bb - A.(grad.Bb)
        //   (ii)  grad^(A.B)  = (A.grad)B + (B.grad)A - B.(grad^A) - A.(grad^B)
        //   (iii) grad.(A^B)  = B(grad.A) - A(grad.B) + (A.grad)B - (B.grad)A
        //   (iv)  grad^(Ab Bb) = (Ab^grad).Bb + (Bb^grad).Ab - Bb.(grad.Ab) -
        //   Ab.(grad.Bb) (v)   grad^(A.Bb) = Bb(grad.A) - A(grad^Bb) + (A.grad)Bb -
        //   (Bb^grad)A (vi)  grad.(A^Bb) = (A.grad)Bb + (Bb^grad)A - Bb (x) (grad^A) -
        //   A^(grad.Bb) (29)  grad(A Bb)  = (grad A)Bb - A(grad Bb) + 2(A.grad)Bb
        //
        // The book's "." is gr_{|r-s|}(X * Y), so the terms are built as graded parts of
        // a geometric product rather than through the library contractions -- those
        // differ from it by a side swap at grade 1x2 and by a reversion sign at grades
        // 2 and 3.
        //
        // (vi)'s third term, written "(x)" above, is the MINGLED product (a wedge with a
        // dot over it in the book, eq. 31) = cmt. Both operands are bivectors there, so a
        // plain wedge would be grade 4 -- identically zero in 3d -- and a dot would be a
        // scalar, while the term has to be a bivector to match the left side.
        //
        // (iv) holds on the GRADE-1 part only. Its left side differentiates a cliffor
        // carrying grade 0 and grade 2, so the result has a trivector part as well
        // (measured |gr3| = 0.98 here, not a rounding artefact) which no term on the
        // right accounts for. Assert the vector part, not the whole.

        using Mv = MVec3d<value_t>;

        auto A = [](vec3d const& r) {
            return vec3d{std::sin(r.x) * r.y, r.x * r.z * r.z,
                         value_t(std::exp(0.3 * r.z) * r.x + r.y)};
        };
        auto B = [](vec3d const& r) {
            return vec3d{std::cos(r.x) + r.z, r.x * r.y, r.y * r.y - r.z};
        };
        auto Bb = [](vec3d const& r) {
            return bivec3d{r.x * r.y + r.z, std::cos(r.z) * r.x, r.y * r.z + r.x * r.x};
        };
        auto Ab = [](vec3d const& r) {
            return bivec3d{std::sin(r.x), r.y * r.z, r.x + 2 * r.z};
        };
        vec3d const r{0.3, -0.4, 0.55};

        auto pd = [](auto&& f, vec3d const& p, int i, value_t h) {
            return detail::ega3d_axis_deriv(f, p, i,
                                            detail::cached_central_scheme<1, 2>(), h);
        };
        auto cmp = [](vec3d const& v, int i) {
            return (i == 0) ? v.x : ((i == 1) ? v.y : v.z);
        };
        auto e = [](int i) { return detail::ega3d_basis<value_t>(i); };

        // |lhs - rhs| for all seven identities at step size h
        auto residuals = [&](value_t h) {
            auto Ar = A(r);
            auto Br = B(r);
            auto Bbr = Bb(r);
            auto Abr = Ab(r);
            auto curlA = nabla_wdg(A, r, h);
            auto divA = value_t(nabla_contract(A, r, h));
            auto curlB = nabla_wdg(B, r, h);
            auto divB = value_t(nabla_contract(B, r, h));
            auto divBb = nabla_contract(Bb, r, h); // vector
            auto wdgBb = nabla_wdg(Bb, r, h);      // pseudoscalar
            auto divAb = nabla_contract(Ab, r, h);

            vec3d t1{}, t2{}, u1{}, u2{};
            bivec3d s1{};
            Mv s2{};
            for (int i = 0; i < 3; ++i) {
                t1 = t1 + cmp(Ar, i) * gr1(pd(B, r, i, h));             // (A.grad)B
                t2 = t2 + cmp(Br, i) * gr1(pd(A, r, i, h));             // (B.grad)A
                s1 = s1 + cmp(Ar, i) * gr2(pd(Bb, r, i, h));            // (A.grad)Bb
                s2 = s2 + Mv(wdg(Bbr, e(i))) * Mv(gr1(pd(A, r, i, h))); // (Bb^grad)A
                u1 = u1 +
                     gr1(Mv(wdg(Abr, e(i))) * Mv(gr2(pd(Bb, r, i, h)))); // (Ab^grad).Bb
                u2 = u2 +
                     gr1(Mv(wdg(Bbr, e(i))) * Mv(gr2(pd(Ab, r, i, h)))); // (Bb^grad).Ab
            }
            bivec3d const s2b = gr2(s2);

            auto AdotBb = [&](vec3d const& p) { return gr1(Mv(A(p)) * Mv(Bb(p))); };

            std::vector<value_t> d;
            d.push_back(
                std::abs(value_t(nabla_contract(AdotBb, r, h)) -
                         (value_t(gr0(Mv(curlA) * Mv(Bbr))) - value_t(dot(Ar, divBb)))));
            d.push_back(nrm(
                nabla_wdg(
                    [&](vec3d const& p) { return scalar3d(value_t(dot(A(p), B(p)))); }, r,
                    h) -
                (t1 + t2 - gr1(Mv(Br) * Mv(curlA)) - gr1(Mv(Ar) * Mv(curlB)))));
            d.push_back(nrm(
                nabla_contract([&](vec3d const& p) { return wdg(A(p), B(p)); }, r, h) -
                (divA * Br - divB * Ar + t1 - t2)));

            Mv lhs_iv{};
            for (int i = 0; i < 3; ++i)
                lhs_iv =
                    lhs_iv + wdg(Mv(e(i)),
                                 pd([&](vec3d const& p) { return Mv(Ab(p)) * Mv(Bb(p)); },
                                    r, i, h));
            d.push_back(nrm(gr1(lhs_iv) - (u1 + u2 - gr1(Mv(Bbr) * Mv(divAb)) -
                                           gr1(Mv(Abr) * Mv(divBb)))));

            d.push_back(nrm(nabla_wdg(AdotBb, r, h) -
                            (divA * Bbr - gr2(Mv(Ar) * Mv(wdgBb)) + s1 - s2b)));
            d.push_back(nrm(
                nabla_contract([&](vec3d const& p) { return wdg(A(p), Bb(p)); }, r, h) -
                (s1 + s2b - cmt(Bbr, curlA) - wdg(Ar, divBb))));

            Mv lhs29{}, gA{}, gB{};
            for (int i = 0; i < 3; ++i) {
                lhs29 =
                    lhs29 +
                    Mv(e(i)) *
                        pd([&](vec3d const& p) { return Mv(A(p)) * Mv(Bb(p)); }, r, i, h);
                gA = gA + Mv(e(i)) * pd(A, r, i, h);
                gB = gB + Mv(e(i)) * pd(Bb, r, i, h);
            }
            d.push_back(nrm(lhs29 - (gA * Mv(Bbr) - Mv(Ar) * gB + 2.0 * Mv(s1))));
            return d;
        };

        auto const d1 = residuals(1.0e-3);
        auto const d2 = residuals(5.0e-4);

        for (std::size_t i = 0; i < d1.size(); ++i) {
            if constexpr (!value_t_is_double)
                break; // round-off, not truncation, in float
            CHECK(d1[i] < 1.0e-5);

            // The identities are EXACT, so the residual is nothing but the 2nd-order
            // scheme's truncation error and halving h must QUARTER it. Without this the
            // threshold above is nearly vacuous: at h = 1e-3 the truncation error IS
            // ~1e-6, so scaling one term of (vi) by 1.00002 -- a relative error of 2e-5,
            // a real mistake -- leaves a residual of 1.96e-6 that sails through the
            // threshold, while this ratio collapses from 4.00 to 1.04 and catches it.
            //
            // Measured 4.00 for all seven, so the band is tight. Its detection floor is
            // around 1e-6 relative error (a 2e-6 perturbation of (vi) gives 3.74); below
            // that the perturbation is lost in the truncation error and only a smaller h
            // would separate them.
            CHECK(d1[i] / d2[i] > 3.8);
            CHECK(d1[i] / d2[i] < 4.2);
        }
    }

    TEST_CASE("ega3d calculus: Jancewicz P34-P40 -- nabla on the standard fields")
    {
        fmt::println("ega3d calculus: Jancewicz P34-P40 -- nabla on the standard fields");

        // Jancewicz Problems 0.34-0.40 (p. 67-68): the standard closed-form derivatives,
        // with a a constant vector, Bc a constant bivector and r the position field.
        // These are the reference values a reader checks a calculus layer against, and
        // they reach parts the product-rule case does not: the radial fields r^k and 1/r
        // (no polynomial, so the stencil's truncation error is live), the Laplacian, and
        // the FULL Clifford derivative nabla(f) rather than only its graded parts.
        //
        // The cases split by whether the stencil is exact for the field:
        //
        //  - a 2nd-order central difference is EXACT for polynomials of degree <= 2, so
        //    every linear/bilinear field below is reproduced to roundoff (~1e-15) and is
        //    asserted tightly. That is a property of the scheme, not a coincidence.
        //  - the radial fields are not polynomial, so their residual IS the truncation
        //    error and only its h^2 decay says the closed form is right. Same reasoning
        //    as the P28 case.

        using Mv = MVec3d<value_t>;
        vec3d const r{0.42, -0.31, 0.57};
        vec3d const a{0.7, 1.3, -0.5};
        bivec3d const Bc{0.6, -1.1, 0.35};
        value_t const h = 1.0e-3;
        auto rad = [](vec3d const& p) { return std::sqrt(value_t(dot(p, p))); };
        value_t const R = rad(r);

        // ---- exact for the scheme: polynomial fields, asserted to roundoff ----
        value_t const tight = per_precision(1.0e-10, 1.0e-3); // rounding / h

        // P34: grad(r.a) = a ; P40: grad x_j = e_j ; (a.grad)r = a is the same statement
        CHECK(nrm(nabla_wdg([&](vec3d const& p) { return scalar3d(value_t(dot(p, a))); },
                            r, h) -
                  a) < tight);
        CHECK(nrm(nabla_wdg([](vec3d const& p) { return scalar3d(p.y); }, r, h) -
                  detail::ega3d_basis<value_t>(1)) < tight);

        // P34: div(a^r) = -2a and curl(a^r) = 0 -- note div is NOT zero although a is
        // constant: the r factor carries the divergence
        auto awr = [&](vec3d const& p) { return wdg(a, p); };
        CHECK(nrm(nabla_contract(awr, r, h) - (-2.0) * a) < tight);
        CHECK(std::abs(value_t(nabla_wdg(awr, r, h))) < tight);

        // P34 with a constant BIVECTOR: div(Bc^r) = Bc and curl(r.Bc) = 2 Bc, div(r.Bc) =
        // 0. The factors 1 and 2 follow from the contraction convention; they are exact
        // rationals here, which is why they can be pinned at roundoff.
        CHECK(nrm(gr2(nabla_contract([&](vec3d const& p) { return wdg(Mv(Bc), Mv(p)); },
                                     r, h)) -
                  Bc) < tight);
        auto rdB = [&](vec3d const& p) { return gr1(Mv(p) * Mv(Bc)); };
        CHECK(nrm(nabla_wdg(rdB, r, h) - 2.0 * Bc) < tight);
        CHECK(std::abs(value_t(nabla_contract(rdB, r, h))) < tight);

        // P35: the full Clifford derivatives. grad r = 3 is the divergence of the
        // position field; grad(ar) and grad(ra) differ because a and r do not commute.
        CHECK(nrm(nabla([](vec3d const& p) { return p; }, r, h) - Mv(scalar3d(3.0))) <
              tight);
        CHECK(nrm(nabla([&](vec3d const& p) { return Mv(a) * Mv(p); }, r, h) - Mv(-a)) <
              tight);
        CHECK(nrm(nabla([&](vec3d const& p) { return Mv(p) * Mv(a); }, r, h) -
                  Mv(3.0 * a)) < tight);
        CHECK(nrm(nabla(awr, r, h) - Mv((-2.0) * a)) < tight);

        // P36: grad r^k = k r^(k-2) r -- exact for k = 2, truncation-limited otherwise
        CHECK(nrm(nabla_wdg([&](vec3d const& p) { return scalar3d(rad(p) * rad(p)); }, r,
                            h) -
                  2.0 * r) < tight);

        // ---- truncation-limited: radial fields, pinned by h^2 decay ----
        auto residuals = [&](value_t hh) {
            std::vector<value_t> d;
            // P34: grad((r.a)/r^3)
            d.push_back(nrm(
                nabla_wdg(
                    [&](vec3d const& p) {
                        return scalar3d(value_t(dot(p, a)) / std::pow(rad(p), 3));
                    },
                    r, hh) -
                (a / std::pow(R, 3) - 3.0 * value_t(dot(r, a)) / std::pow(R, 5) * r)));
            // P36: k = 3 and k = -1
            for (int k : {3, -1})
                d.push_back(nrm(nabla_wdg(
                                    [&](vec3d const& p) {
                                        return scalar3d(std::pow(rad(p), value_t(k)));
                                    },
                                    r, hh) -
                                value_t(k) * std::pow(R, value_t(k - 2)) * r));
            // P39: the Laplacian of the fundamental solution vanishes off the source
            d.push_back(std::abs(value_t(gr0(laplacian(
                [&](vec3d const& p) { return scalar3d(1.0 / rad(p)); }, r, hh)))));
            return d;
        };
        auto const d1 = residuals(1.0e-3);
        auto const d2 = residuals(5.0e-4);
        for (std::size_t i = 0; i < d1.size(); ++i) {
            if constexpr (!value_t_is_double)
                break; // round-off, not truncation, in float
            CHECK(d1[i] < 1.0e-4);
            CHECK(d1[i] / d2[i] > 3.8);
            CHECK(d1[i] / d2[i] < 4.2);
        }
    }


    TEST_CASE("ega3d calculus: compact (Pade) schemes and grid derivatives")
    {
        fmt::println("ega3d calculus: compact (Pade) schemes and grid derivatives");

        // the compact schemes on i-1, i, i+1 are the textbook Pade forms:
        //   f'_{i-1} + 4 f'_i + f'_{i+1}      = 3 (f_{i+1} - f_{i-1}) / h
        //   f''_{i-1} + 10 f''_i + f''_{i+1}  = 12 (f_{i-1} - 2 f_i + f_{i+1}) / h^2
        // normalised so the lhs weights sum to 1
        auto c1 = compact_scheme(1);
        CHECK(c1.is_compact());
        CHECK(c1.order == 4);
        CHECK(std::abs(c1.lhs_weights[0] - 1.0 / 6.0) < eps);
        CHECK(std::abs(c1.lhs_weights[1] - 2.0 / 3.0) < eps);
        CHECK(std::abs(c1.lhs_weights[2] - 1.0 / 6.0) < eps);
        CHECK(std::abs(c1.weights[0] + 0.5) < eps);
        CHECK(std::abs(c1.weights[2] - 0.5) < eps);

        auto c2 = compact_scheme(2);
        CHECK(c2.is_compact());
        CHECK(c2.order == 4);
        CHECK(std::abs(c2.lhs_weights[0] - 1.0 / 12.0) < eps);
        CHECK(std::abs(c2.lhs_weights[1] - 10.0 / 12.0) < eps);
        CHECK(std::abs(c2.weights[1] + 2.0) < eps);

        // an explicit scheme is not compact, and the point operators reject compact ones
        CHECK(!central_scheme(1, 2).is_compact());
        CHECK_THROWS_AS(nabla([](vec3d const& q) { return scalar3d(q.x); },
                              vec3d{1.0, 0.0, 0.0}, compact_scheme(1)),
                        std::invalid_argument);

        // a test function with known derivatives
        auto fn = [](double s) { return std::sin(3 * s) * std::exp(0.5 * s); };
        auto d1 = [](double s) {
            return std::exp(0.5 * s) * (3 * std::cos(3 * s) + 0.5 * std::sin(3 * s));
        };
        auto max_err = [&](std::vector<double> const& x, fd_kind kind) {
            std::vector<double> f;
            for (auto s : x)
                f.push_back(fn(s));
            auto d = fd_derivative(x, f, 1, kind, 2);
            double m = 0.0;
            for (std::size_t i = 2; i + 2 < x.size(); ++i) {
                m = std::max(m, std::abs(d[i] - d1(x[i])));
            }
            return m;
        };
        auto uniform = [](int n) {
            std::vector<double> x;
            for (int i = 0; i < n; ++i)
                x.push_back(double(i) / (n - 1));
            return x;
        };
        auto stretched = [](int n) { // smooth geometric stretching
            std::vector<double> x;
            for (int i = 0; i < n; ++i) {
                double const s = double(i) / (n - 1);
                x.push_back(s * s * (3 - 2 * s));
            }
            return x;
        };

        // EQUIDISTANT: compact reaches 4th order from a three-point footprint where the
        // explicit stencil of the same width reaches only 2nd
        double const e41 = max_err(uniform(41), fd_kind::explicit_fd);
        double const c41 = max_err(uniform(41), fd_kind::compact_fd);
        double const c81 = max_err(uniform(81), fd_kind::compact_fd);
        CHECK(c41 < e41 / 100.0);
        double const observed = std::log2(c41 / c81);
        CHECK(observed > 3.7);
        CHECK(observed < 4.3);

        // NON-EQUIDISTANT: the grid coordinates are the input, so the weights differ
        // from node to node
        auto xs = stretched(41);
        CHECK(max_err(xs, fd_kind::compact_fd) <
              max_err(xs, fd_kind::explicit_fd) / 10.0);
        auto s5 = scheme_at(xs, 5, 1, fd_kind::compact_fd);
        auto s30 = scheme_at(xs, 30, 1, fd_kind::compact_fd);
        CHECK(std::abs(s5.lhs_weights[0] - s30.lhs_weights[0]) > 1.0e-6);
        // the first-derivative compact scheme keeps 4th order on a stretched grid,
        // the second-derivative one drops to 3rd -- ask, do not assume
        CHECK(s5.order == 4);
        CHECK(scheme_at(xs, 5, 2, fd_kind::compact_fd).order == 3);

        // the grid path is value-type generic: multivector samples work unchanged
        auto xu = uniform(41);
        std::vector<mvec3d> mf;
        for (auto s : xu) {
            mf.push_back(mvec3d(scalar3d(std::sin(3 * s))) +
                         mvec3d(std::cos(2 * s) * e1_3d));
        }
        auto md = fd_derivative(xu, mf, 1, fd_kind::compact_fd);
        double mm = 0.0;
        for (std::size_t i = 2; i + 2 < xu.size(); ++i) {
            mm = std::max(mm, std::abs(value_t(gr0(md[i])) - 3 * std::cos(3 * xu[i])));
            mm = std::max(mm, nrm(gr1(md[i]) - (-2 * std::sin(2 * xu[i])) * e1_3d));
        }
        CHECK(mm < 1.0e-5);
    }


    TEST_CASE("ega3d calculus: nabla on a grid field -- a vacuum plane wave")
    {
        // f = E0 + dual(b0) (c = 1) as a plane wave on a periodic 3D grid of period 1:
        // f(r) = F0 cos(k . r), k = 2 pi (1, 2, 0), E0 perpendicular to k, b0 = k^ x E0.
        // Its exact vector derivative is -sin(k . r) k F0, and in vacuum k F0 = |k| F0,
        // which is Maxwell's (1/c) d_t f + nabla f = 0 for the wave moving along k
        value_t const tp = 2.0 * pi;
        vec3d const k{tp, value_t(2.0) * tp, 0.0};
        value_t const kn = nrm(k);
        vec3d const E0 = vec3d{-2.0, 1.0, 0.0} * value_t(1.0 / std::sqrt(5.0));
        vec3d const b0 = cross(k, E0) * (value_t(1.0) / kn); // k^ x E0
        mvec3d const F0 = mvec3d{E0} + mvec3d{dual(b0)};
        CHECK(is_close(mvec3d{k * F0}, kn * F0)); // the vacuum condition, exactly

        auto wave = [&](vec3d const& r) { return F0 * std::cos(value_t(dot(k, r))); };
        auto exact_nabla = [&](vec3d const& r) {
            return mvec3d{k * F0} * (-std::sin(value_t(dot(k, r))));
        };
        auto error = [&](std::size_t N, int order) {
            grid_field<mvec3d, 3> g({N, N, 6}, {value_t(1.0) / value_t(N),
                                                value_t(1.0) / value_t(N), 1.0 / 6.0});
            g.sample(wave);
            auto const D = nabla(g, order);
            value_t worst = 0.0;
            for (std::size_t lin = 0; lin < g.size(); ++lin) {
                mvec3d const d = D.values()[lin] - exact_nabla(g.point(g.index_of(lin)));
                worst = std::max(worst, std::sqrt(value_t(nrm_sq(d))));
            }
            return worst;
        };
        // the order measured on N = 32 -> 64 (k h = 0.79 at N = 16 is not yet
        // asymptotic for order 4); the field is constant along z
        if constexpr (value_t_is_double) {
            for (int order : {2, 4}) {
                value_t const measured = std::log2(error(32, order) / error(64, order));
                CAPTURE(order);
                CHECK(std::abs(measured - order) < 0.1);
            }
        }
        CHECK(error(32, 4) < per_precision(2.0e-3, 1.0e-2) * kn); // measured 9.8e-4 kn

        // the grade split of a vector field: nabla_contract + nabla_wdg = nabla, exactly,
        // and the divergence of the transverse E converges to zero at the order
        grid_field<vec3d, 3> gE({32, 32, 6}, {1.0 / 32.0, 1.0 / 32.0, 1.0 / 6.0});
        gE.sample([&](vec3d const& r) { return E0 * std::cos(value_t(dot(k, r))); });
        auto const DE = nabla(gE, 4);
        auto const div = nabla_contract(gE, 4);
        auto const curl = nabla_wdg(gE, 4);
        value_t split = 0.0, div_max = 0.0;
        for (std::size_t lin = 0; lin < gE.size(); ++lin) {
            mvec3d const sum = mvec3d{div.values()[lin]} + mvec3d{curl.values()[lin]};
            split = std::max(split, std::sqrt(value_t(nrm_sq(sum - DE.values()[lin]))));
            div_max = std::max(div_max, std::abs(value_t(div.values()[lin])));
        }
        CHECK(split == 0.0);
        CHECK(div_max < per_precision(1.0e-3, 1.0e-2) * kn);

        // the Laplacian is -|k|^2 f
        grid_field<mvec3d, 3> gL({32, 32, 6}, {1.0 / 32.0, 1.0 / 32.0, 1.0 / 6.0});
        gL.sample(wave);
        auto const L = laplacian(gL, 4);
        value_t lap = 0.0;
        for (std::size_t lin = 0; lin < gL.size(); ++lin) {
            auto const want = (-kn * kn) * gL.values()[lin];
            lap = std::max(lap, std::sqrt(value_t(nrm_sq(L.values()[lin] - want))));
        }
        CHECK(lap < per_precision(1.0e-3, 1.0e-2) * kn * kn);

        // a bounded grid: a quadratic vector field is differentiated exactly at order 2,
        // its one-sided closures at every face included
        grid_field<vec3d, 3> gq(
            {5, 6, 4}, {0.3, 0.2, 0.25}, {-0.4, 0.1, 0.3},
            {grid_boundary::bounded, grid_boundary::bounded, grid_boundary::bounded});
        gq.sample([](vec3d const& r) { return vec3d{r.x * r.x, r.y * r.z, r.z}; });
        auto const Dq = nabla(gq, 2);
        value_t quad = 0.0;
        for (std::size_t lin = 0; lin < gq.size(); ++lin) {
            vec3d const r = gq.point(gq.index_of(lin));
            // div = 2x + z + 1; the bivector part sum_i e_i ^ d_i A: e2^e3 y + ...
            mvec3d const want =
                mvec3d{e1_3d} * mvec3d{vec3d{value_t(2.0) * r.x, 0.0, 0.0}} +
                mvec3d{e2_3d} * mvec3d{vec3d{0.0, r.z, 0.0}} +
                mvec3d{e3_3d} * mvec3d{vec3d{0.0, r.y, 1.0}};
            quad = std::max(quad, std::sqrt(value_t(nrm_sq(Dq.values()[lin] - want))));
        }
        CHECK(quad < scaled_tol(1.0e-12));
    }

    TEST_CASE("ega3d calculus: the grid operators are the sum over the axes")
    {
        // on a grid field of one grade the operators run in one pass and in the field's
        // components (detail::node_part, node_nabla, node_laplacian). The reference is
        // what they stand for: the products of e_i with each axis's grid_derivative(), as
        // full multivectors. Random values, every kind of end, data at the neumann ones
        fmt::println("ega3d calculus: the grid operators are the sum over the axes");
        using B = grid_boundary;
        std::mt19937 rng(20261224u);
        std::uniform_real_distribution<double> dist(-1.0, 1.0);
        auto const u = [&] { return value_t(dist(rng)); };
        std::array<vec3d, 3> const e{e1_3d, e2_3d, e3_3d};
        auto const check = [&](auto const& make, auto low, auto high, auto const& lower,
                               auto const& higher,
                               std::array<axis_boundary, 3> const& kinds, int order) {
            using T = std::remove_cvref_t<decltype(make())>;
            grid_field<T, 3> g({9, 11, 10}, {value_t(0.5), value_t(0.25), value_t(0.4)},
                               {}, kinds);
            for (auto& v : g.values())
                v = make();
            grid_boundary_data<T, 3> data;
            for (std::size_t a = 0; a < 3; ++a) {
                for (grid_side const side : {grid_side::lo, grid_side::hi}) {
                    if (kinds[a].at(side) != B::neumann) continue;
                    T const p = make(), q = make();
                    data.set(a, side, [p, q](vec3d const& r) {
                        return T(p + value_t(nrm(r)) * q);
                    });
                }
            }
            auto const N = nabla(g, data, order);
            auto const lo = nabla_contract(g, data, order);
            auto const hi = nabla_wdg(g, data, order);
            auto const L = laplacian(g, data, order);
            static_assert(std::is_same_v<decltype(N), grid_field<mvec3d, 3> const>);
            static_assert(
                std::is_same_v<decltype(lo), grid_field<decltype(low), 3> const>);
            static_assert(
                std::is_same_v<decltype(hi), grid_field<decltype(high), 3> const>);
            static_assert(std::is_same_v<decltype(L), grid_field<T, 3> const>);
            std::vector<mvec3d> want(g.size());
            std::vector<T> want_l(g.size());
            for (std::size_t a = 0; a < 3; ++a) {
                auto const d = grid_derivative(g, a, 1, order, data);
                auto const dd = grid_derivative(g, a, 2, order, data);
                for (std::size_t i = 0; i < g.size(); ++i) {
                    want[i] = want[i] + mvec3d(e[a]) * mvec3d(d.values()[i]);
                    want_l[i] = want_l[i] + dd.values()[i];
                }
                CHECK(N.boundary(a) == d.boundary(a));
                CHECK(lo.boundary(a) == d.boundary(a));
                CHECK(hi.boundary(a) == d.boundary(a));
                CHECK(L.boundary(a) == g.boundary(a));
            }
            double off = 0.0, off_l = 0.0;
            auto const size = [](auto const& x) {
                return std::sqrt(double(detail::coeff_sq(mvec3d(x))));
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
            std::array<axis_boundary, 3> kinds{};
            for (std::size_t a = 0; a < 3; ++a)
                kinds[a] = ends[(k < 6) ? std::size_t(k) : std::size_t(rng() % 6u)];
            int const order = 2 + 2 * (k % 3);
            CAPTURE(k);
            CAPTURE(order);
            check([&] { return scalar3d(u()); }, scalar3d{}, vec3d{},
                  [](mvec3d const&) { return scalar3d{}; },
                  [](mvec3d const& m) { return gr1(m); }, kinds, order);
            check([&] { return vec3d(u(), u(), u()); }, scalar3d{}, bivec3d{},
                  [](mvec3d const& m) { return gr0(m); },
                  [](mvec3d const& m) { return gr2(m); }, kinds, order);
            check([&] { return bivec3d(u(), u(), u()); }, vec3d{}, pscalar3d{},
                  [](mvec3d const& m) { return gr1(m); },
                  [](mvec3d const& m) { return gr3(m); }, kinds, order);
            check([&] { return pscalar3d(u()); }, bivec3d{}, pscalar3d{},
                  [](mvec3d const& m) { return gr2(m); },
                  [](mvec3d const&) { return pscalar3d{}; }, kinds, order);
        }
    }

    TEST_CASE(
        "ega3d calculus: nabla_wdg and nabla_contract on a staggered field -- Yee's "
        "placement")
    {
        using B3 = grid_boundary;
        // the expected values as the collocated operators define them: grade k + 1
        // (nabla_wdg) and grade k - 1 (nabla_contract) of sum_i e_i * d_i f, from the
        // analytic partials, sampled at each result component's own position
        auto vec_sum = [](vec3d const& dx, vec3d const& dy, vec3d const& dz) {
            return mvec3d{e1_3d} * mvec3d{dx} + mvec3d{e2_3d} * mvec3d{dy} +
                   mvec3d{e3_3d} * mvec3d{dz};
        };
        auto biv_sum = [](bivec3d const& dx, bivec3d const& dy, bivec3d const& dz) {
            return mvec3d{e1_3d} * mvec3d{dx} + mvec3d{e2_3d} * mvec3d{dy} +
                   mvec3d{e3_3d} * mvec3d{dz};
        };
        auto worst = [](auto const& got, auto const& want) {
            value_t w = 0.0;
            for (std::size_t lin = 0; lin < got.size(); ++lin)
                w = std::max(w, value_t(nrm(got.values()[lin] - want.values()[lin])));
            return w;
        };

        // ---- 1. exact on polynomials of degree <= the order, at every face of a box
        // ---- E = (q(y) + x q(z), q(z) + y q(x), q(x) + z q(y)), B alike on e23, e31,
        // e12, a scalar phi and a pseudoscalar psi: each partial a polynomial of the
        // order's degree along its axis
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
            auto Ef = [&](vec3d const& r) {
                return vec3d{q(r.y) + r.x * q(r.z), q(r.z) + r.y * q(r.x),
                             q(r.x) + r.z * q(r.y)};
            };
            auto dE = [&](vec3d const& r) {
                return vec_sum(vec3d{q(r.z), r.y * dq(r.x), dq(r.x)},
                               vec3d{dq(r.y), q(r.x), r.z * dq(r.y)},
                               vec3d{r.x * dq(r.z), dq(r.z), q(r.y)});
            };
            auto Bf = [&](vec3d const& r) {
                return bivec3d{q(r.y) + r.z * q(r.x), q(r.z) + r.x * q(r.y),
                               q(r.x) + r.y * q(r.z)};
            };
            auto dB = [&](vec3d const& r) {
                return biv_sum(bivec3d{r.z * dq(r.x), q(r.y), dq(r.x)},
                               bivec3d{dq(r.y), r.x * dq(r.y), q(r.z)},
                               bivec3d{q(r.x), dq(r.z), r.y * dq(r.z)});
            };
            auto phif = [&](vec3d const& r) {
                return scalar3d{q(r.x) * q(r.y) + q(r.z)};
            };
            auto dphi = [&](vec3d const& r) {
                return vec3d{dq(r.x) * q(r.y), q(r.x) * dq(r.y), dq(r.z)};
            };

            staggered_field<vec3d, 3> E({9, 8, 10}, {0.1, 0.12, 0.09}, {0.2, -0.3, 0.1},
                                        {B3::bounded, B3::bounded, B3::bounded});
            E.sample(Ef);
            auto B = grid_like<bivec3d>(E);
            B.sample(Bf);
            auto phi = grid_like<scalar3d>(E);
            phi.sample(phif);

            auto curl = grid_like<bivec3d>(E);
            curl.sample([&](vec3d const& r) { return gr2(dE(r)); });
            auto div = grid_like<scalar3d>(E);
            div.sample([&](vec3d const& r) { return gr0(dE(r)); });
            auto dotB = grid_like<vec3d>(E);
            dotB.sample([&](vec3d const& r) { return gr1(dB(r)); });
            auto wdgB = grid_like<pscalar3d>(E);
            wdgB.sample([&](vec3d const& r) { return gr3(dB(r)); });
            auto grad = grid_like<vec3d>(E);
            grad.sample(dphi);

            CAPTURE(order);
            exact = std::max(exact, worst(nabla_wdg(E, order), curl));
            exact = std::max(exact, worst(nabla_contract(E, order), div));
            exact = std::max(exact, worst(nabla_contract(B, order), dotB));
            exact = std::max(exact, worst(nabla_wdg(B, order), wdgB));
            exact = std::max(exact, worst(nabla_wdg(phi, order), grad));
        }
        CHECK(exact < scaled_tol(1.0e-11)); // values to 1e2; measured 2026-12-13: 9.6e-13

        // ---- 2. the order on a periodic plane wave, E0 cos(k . r) -------------------
        value_t const tp = 2.0 * pi;
        vec3d const k{tp, value_t(2.0) * tp, 0.0};
        vec3d const E0 = vec3d{-2.0, 1.0, 0.0} * value_t(1.0 / std::sqrt(5.0));
        auto curl_error = [&](std::size_t N, int order) {
            staggered_field<vec3d, 3> E(
                {N, N, 6},
                {value_t(1.0) / value_t(N), value_t(1.0) / value_t(N), 1.0 / 6.0});
            E.sample([&](vec3d const& r) { return E0 * std::cos(value_t(dot(k, r))); });
            auto want = grid_like<bivec3d>(E);
            want.sample([&](vec3d const& r) {
                return wdg(k, E0) * (-std::sin(value_t(dot(k, r))));
            });
            return worst(nabla_wdg(E, order), want);
        };
        if constexpr (value_t_is_double) {
            for (int order : {2, 4, 6}) {
                // on N = 32 -> 64: at 16 points per wavelength order 6 is not yet
                // asymptotic (5.90 from 16 -> 32)
                value_t const measured =
                    std::log2(curl_error(32, order) / curl_error(64, order));
                CAPTURE(order);
                CHECK(std::abs(measured - order) <
                      0.05); // measured 1.993 / 3.985 / 5.975
            }
        }

        // ---- 3. the divergence of a curl vanishes identically: random fields, a box
        // with one periodic axis, every order
        // -----------------------------------------------
        std::uint64_t state = 0x5eed2026u; // a portable generator: no std distribution
        auto draw = [&state]() {
            state = state * 6364136223846793005u + 1442695040888963407u;
            return value_t(double(state >> 11) * 0x1.0p-53 * 2.0 - 1.0);
        };
        // the rounding of a second difference grows with its weights, so the identity is
        // judged against the size of a second derivative the same operators produce:
        // the curl of a curl, which is not zero
        // the running minimum starts at the largest value_t (1.0e300 is out of float's
        // range: undefined, and MSVC refuses it)
        value_t identity = 0.0, curl_curl = std::numeric_limits<value_t>::max();
        for (int order : {2, 4, 6}) {
            staggered_field<scalar3d, 3> phi({9, 10, 8}, {0.1, 0.1, 0.1}, {},
                                             {B3::bounded, B3::periodic, B3::bounded});
            phi.sample([&](vec3d const&) { return scalar3d{draw()}; });
            auto E = grid_like<vec3d>(phi);
            E.sample([&](vec3d const&) { return vec3d{draw(), draw(), draw()}; });
            auto B = grid_like<bivec3d>(phi);
            B.sample([&](vec3d const&) { return bivec3d{draw(), draw(), draw()}; });
            auto psi = grid_like<pscalar3d>(phi);
            psi.sample([&](vec3d const&) { return pscalar3d{draw()}; });

            auto biggest = [](auto const& g) {
                value_t w = 0.0;
                for (auto const& v : g.values())
                    w = std::max(w, value_t(nrm(v)));
                return w;
            };
            value_t const scale = biggest(nabla_contract(nabla_wdg(E, order), order));
            value_t zero = 0.0;
            zero = std::max(zero, biggest(nabla_wdg(nabla_wdg(phi, order), order)));
            zero = std::max(zero, biggest(nabla_wdg(nabla_wdg(E, order), order)));
            zero =
                std::max(zero, biggest(nabla_contract(nabla_contract(B, order), order)));
            zero = std::max(zero,
                            biggest(nabla_contract(nabla_contract(psi, order), order)));
            identity = std::max(identity, zero / scale);
            curl_curl = std::min(curl_curl, scale);
        }
        CHECK(identity < scaled_tol(5.0e-14)); // relative; measured 2026-12-13: 4.1e-15
        CHECK(curl_curl > 100.0);              // measured 1827
    }

    TEST_CASE("ega3d calculus: the discrete Gauss law -- the flux through a box of grid "
              "faces")
    {
        using B3 = grid_boundary;
        using sidx = staggered_field<vec3d, 3>::index;
        std::uint64_t state = 0x6a055u; // a portable generator: no std distribution
        auto draw = [&state]() {
            state = state * 6364136223846793005u + 1442695040888963407u;
            return value_t(double(state >> 11) * 0x1.0p-53 * 2.0 - 1.0);
        };

        // ---- 1. staggered: the divergences summed over the nodes' cells ARE the flux
        // through the dual box, for any field, at order 2 -- the sum telescopes. A box
        // inside the grid, and one running across the periodic axis -----------------
        staggered_field<vec3d, 3> E({10, 9, 8}, {0.1, 0.12, 0.09}, {},
                                    {B3::bounded, B3::periodic, B3::bounded});
        E.sample([&](vec3d const&) { return vec3d{draw(), draw(), draw()}; });
        auto const div2 = nabla_contract(E, 2);
        value_t identity = 0.0;
        for (auto const& box : {std::array<sidx, 2>{sidx{1, 2, 1}, sidx{8, 6, 6}},
                                std::array<sidx, 2>{sidx{2, -3, 1}, sidx{7, 4, 6}}}) {
            value_t const flux = value_t(grid_flux(E, box[0], box[1]));
            value_t const vol = value_t(grid_integral(div2, box[0], box[1]));
            identity = std::max(identity, std::abs(flux - vol));
        }
        CHECK(identity <
              scaled_tol(1.0e-14)); // measured 2026-12-13: 6.9e-17, fluxes ~0.1
        // ... while the wider stencil of order 4 does not telescope to this flux
        value_t const off =
            std::abs(value_t(grid_flux(E, {1, 2, 1}, {8, 6, 6})) -
                     value_t(grid_integral(nabla_contract(E, 4), {1, 2, 1}, {8, 6, 6})));
        CHECK(off > 1.0e-3); // measured 0.087

        // ---- 2. collocated: a polynomial field is integrated exactly, so the flux
        // equals the integral of the divergence; on a smooth field the two agree at the
        // order --
        grid_field<vec3d, 3> P({9, 8, 10}, {0.1, 0.12, 0.09}, {0.2, -0.3, 0.1},
                               {B3::bounded, B3::bounded, B3::bounded});
        P.sample([](vec3d const& r) {
            return vec3d{r.x * r.x * r.y, r.y * r.y * r.z, r.z * r.z * r.x};
        });
        value_t poly = 0.0;
        for (int order : {2, 4}) {
            value_t const flux = value_t(grid_flux(P, {0, 0, 0}, {8, 7, 9}, order));
            value_t const vol = value_t(
                grid_integral(nabla_contract(P, order), {0, 0, 0}, {8, 7, 9}, order));
            poly = std::max(poly, std::abs(flux - vol));
        }
        CHECK(poly < scaled_tol(1.0e-14)); // measured 5.0e-16
        // the gap between the two on a smooth field, over the box [0, 1/2]^3 at the
        // spacing 1/N: it closes at the order, approached from below as the one-sided
        // closures' terms fade (measured 1.78 / 1.90 / 1.95 and 3.45 / 3.79 / 3.91 from N
        // = 16 on), so it is measured on the finest pair (29 ms at N = 128)
        auto gauss_gap = [](std::size_t N, int order) {
            std::size_t const m = N / 2 + 1;
            value_t const h = value_t(1.0) / value_t(N);
            grid_field<vec3d, 3> g(
                {m, m, m}, {h, h, h}, {},
                {grid_boundary::bounded, grid_boundary::bounded, grid_boundary::bounded});
            g.sample([](vec3d const& r) {
                return vec3d{std::sin(r.x + value_t(2.0) * r.y), std::cos(r.y - r.z),
                             std::sin(r.z + r.x)};
            });
            std::ptrdiff_t const n = std::ptrdiff_t(m) - 1;
            return std::abs(value_t(grid_flux(g, {0, 0, 0}, {n, n, n}, order)) -
                            value_t(grid_integral(nabla_contract(g, order), {0, 0, 0},
                                                  {n, n, n}, order)));
        };
        if constexpr (value_t_is_double) {
            for (int order : {2, 4}) {
                value_t const measured =
                    std::log2(gauss_gap(64, order) / gauss_gap(128, order));
                CAPTURE(order);
                CHECK(std::abs(measured - order) < 0.15); // measured 1.95 / 3.91
            }
        }

        // ---- 3. Coulomb: a point charge, q / eps0 = 1, off the nodes inside
        // the unit box. Its flux through the box is 1 at the rule's order, 0 for a charge
        // outside; its divergence and curl vanish off the source at the order ----------
        auto coulomb = [](vec3d const& c) {
            return [c](vec3d const& r) {
                vec3d const d = r - c;
                value_t const n = nrm(d);
                return d * (value_t(1.0) / (value_t(4.0) * pi * n * n * n));
            };
        };
        vec3d const inside{0.5137, 0.4729, 0.5311}, outside{1.4, 0.5, 0.45};
        auto unit_box = [](std::size_t N) {
            value_t const h = value_t(1.0) / value_t(N);
            return std::array<value_t, 3>{h, h, h};
        };
        std::array<B3, 3> const box{B3::bounded, B3::bounded, B3::bounded};
        auto collocated_flux = [&](std::size_t N, int order, vec3d const& c) {
            grid_field<vec3d, 3> g({N + 1, N + 1, N + 1}, unit_box(N), {}, box);
            g.sample(coulomb(c));
            std::ptrdiff_t const n = std::ptrdiff_t(N);
            return value_t(grid_flux(g, {0, 0, 0}, {n, n, n}, order));
        };
        auto staggered_flux = [&](std::size_t N, vec3d const& c) {
            staggered_field<vec3d, 3> g({N + 1, N + 1, N + 1}, unit_box(N), {}, box);
            g.sample(coulomb(c));
            std::ptrdiff_t const n = std::ptrdiff_t(N) - 1;
            return value_t(grid_flux(g, {1, 1, 1}, {n, n, n}));
        };
        CHECK(std::abs(collocated_flux(32, 4, inside) - 1.0) <
              per_precision(2.0e-6, 1.0e-5)); // measured 4.0e-7 (float 7.2e-7)
        CHECK(std::abs(staggered_flux(32, inside) - 1.0) <
              per_precision(1.0e-3, 2.0e-3)); // measured 2.5e-4
        CHECK(std::abs(collocated_flux(32, 4, outside)) <
              per_precision(1.0e-6, 1.0e-5)); // measured 1.5e-7 (float 2.7e-7)
        CHECK(std::abs(staggered_flux(32, outside)) <
              per_precision(5.0e-4, 1.0e-3)); // measured 7.8e-5
        if constexpr (value_t_is_double) {
            // at least the rule's order: order 2 exactly, order 4 faster on this closed
            // surface (measured 5.63 / 5.72 / 6.20 from N = 8 on)
            for (int order : {2, 4}) {
                value_t const measured =
                    std::log2(std::abs(collocated_flux(16, order, inside) - 1.0) /
                              std::abs(collocated_flux(32, order, inside) - 1.0));
                CAPTURE(order);
                CHECK(measured > order - 0.1); // measured 1.9993 / 5.72
            }
            value_t const measured =
                std::log2(std::abs(staggered_flux(16, inside) - 1.0) /
                          std::abs(staggered_flux(32, inside) - 1.0));
            CHECK(std::abs(measured - 2.0) < 0.2); // measured 2.09
        }
        // the divergence and the curl off the source: the box [0, 1/4]^3 with the charge
        // outside, at least 1.15 away (near the charge the field's high derivatives keep
        // the order from settling until far finer grids), its faces' closures included --
        // truncation errors that fall at the order, approached from below (measured
        // 3.88 / 3.78 / 1.90 / 1.93 at 32 -> 64), so on the finest pair (17 ms)
        auto off_source = [&](std::size_t N) {
            std::size_t const m = N / 4 + 1;
            value_t const h = value_t(1.0) / value_t(N);
            grid_field<vec3d, 3> g({m, m, m}, {h, h, h}, {}, box);
            g.sample(coulomb(outside));
            staggered_field<vec3d, 3> s({m, m, m}, {h, h, h}, {}, box);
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
                CHECK(std::abs(measured - orders[m]) < 0.3); // 3.81 / 3.89 / 1.95 / 1.97
            }
        }
    }

    TEST_CASE("ega3d: the fundamental theorem of calculus on a box -- Hestenes & Sobczyk "
              "(7-3.11)")
    {
        // int_V nabla f dV = oint n f |dA|, n the outward unit normal on the LEFT of f
        // (Hestenes & Sobczyk (7-3.9), and (7-3.11) with N = 0 in flat space): on the
        // unit cube, grid_integral of the grid nabla over the box of nodes against
        // grid_surface_integral over its faces, and both against the closed form, for
        //
        //     f = (x y, y z^2, sin x) + z e23 + x^2 e31 - y z e12
        //
        // whose vector derivative -- the divergence and the curl of the vector part, the
        // inner and the outer derivative of the bivector part -- is
        //
        //     nabla f = y + z^2 + z e1 - e2 - 2x e3
        //               - 2yz e23 - cos(x) e31 - x e12 - y e123
        //
        // so that both sides are
        //
        //     5/6 + e1/2 - e2 - e3 - e23/2 - sin(1) e31 - e12/2 - e123/2
        //
        // With n on the right of f the boundary integral's vector and bivector parts
        // change sign, and it misses this by 3.7 in the norm.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using B3 = grid_boundary;
        auto f = [](vec3d const& r) {
            return mvec3d{vec3d{r.x * r.y, r.y * r.z * r.z, std::sin(r.x)}} +
                   mvec3d{bivec3d{r.z, r.x * r.x, -r.y * r.z}};
        };
        mvec3d const exact(value_t(5.0 / 6.0), value_t(0.5), value_t(-1.0), value_t(-1.0),
                           value_t(-0.5), -std::sin(value_t(1.0)), value_t(-0.5),
                           value_t(-0.5));
        // the two sides on the nodes of the unit cube at the spacing 1/N
        auto sides = [](auto const& field, std::size_t N, int order) {
            value_t const h = value_t(1.0) / value_t(N);
            grid_field<mvec3d, 3> g({N + 1, N + 1, N + 1}, {h, h, h}, {},
                                    {B3::bounded, B3::bounded, B3::bounded});
            g.sample(field);
            std::ptrdiff_t const n = std::ptrdiff_t(N);
            return std::array<mvec3d, 2>{
                grid_integral(nabla(g, order), {0, 0, 0}, {n, n, n}, order),
                grid_surface_integral(g, {0, 0, 0}, {n, n, n}, order)};
        };
        value_t const scale = value_t(nrm(exact)); // 2.10
        auto rel = [scale](mvec3d const& a, mvec3d const& b) {
            return value_t(nrm(a - b)) / scale;
        };

        // The error of each side against the closed form, and the theorem's residual
        // between the two, fall by 2^p per halving of the spacing, each order measured on
        // its finest pair above rounding: 1/32 -> 1/64 for orders 2 and 4, 1/16 -> 1/32
        // for order 6 (approached from below, 4.52 from 1/8; at 1/64 its residual is
        // rounding, 5.4e-13). The face rules of orders 4 and 6 integrate this f exactly
        // -- its polynomial parts are of degree two at most along a face, and sin x
        // enters the faces only as a constant (x = 0, 1) or in pairs that cancel (the y
        // and z faces) -- so there the surface side is at rounding, and the error is the
        // volume side's; the second field below has no such exactness.
        for (int order : {2, 4, 6}) {
            std::size_t const N = (order == 6) ? 16 : 32;
            auto const coarse = sides(f, N, order);
            auto const fine = sides(f, 2 * N, order);
            value_t const tol = (order == 6) ? 0.5 : 0.15;
            value_t const vol = std::log2(rel(coarse[0], exact) / rel(fine[0], exact));
            value_t const thm =
                std::log2(rel(coarse[0], coarse[1]) / rel(fine[0], fine[1]));
            CAPTURE(order);
            // measured 1.974 / 3.911 / 5.618 (orders 2 / 4 / 6), without fused
            // multiply-add 1.974 / 3.911 / 5.619
            CHECK(std::abs(vol - order) < tol);
            // measured 1.956 / 3.911 / 5.620, without fused multiply-add 1.956 / 3.911 /
            // 5.621
            CHECK(std::abs(thm - order) < tol);
            // the volume side at the finer spacing: measured 3.1e-5 / 1.1e-9 / 3.1e-12,
            // relative, with and without fused multiply-add
            CHECK(rel(fine[0], exact) < ((order == 2)   ? 5.0e-5
                                         : (order == 4) ? 2.0e-9
                                                        : 6.0e-12));
            if (order == 2) {
                value_t const sur =
                    std::log2(rel(coarse[1], exact) / rel(fine[1], exact));
                // measured 2.000, the same without fused multiply-add
                CHECK(std::abs(sur - order) < tol);
            }
            else {
                // measured 6.4e-15 and 2.7e-14 at order 4, 8.2e-16 and 5.0e-15 at order 6
                // (without fused multiply-add 6.4e-15, 2.7e-14, 6.2e-16, 5.6e-15)
                CHECK(rel(coarse[1], exact) < 1.0e-13);
                CHECK(rel(fine[1], exact) < 1.0e-13);
            }
        }

        // n on the right of f: f n is the Clifford conjugate of n f at every node for a
        // field of grades 1 and 2 (the scalar and the trivector part of the product keep
        // their sign, the vector and the bivector part change it), so the conjugate of
        // the surface integral is the integral with n on the right. It misses the closed
        // form by 3.7, 1.77 relative (measured, with and without fused multiply-add)
        CHECK(rel(conj(sides(f, 32, 2)[1]), exact) > 1.5);

        // a field that no face rule integrates exactly: the residual between the two
        // sides falls at the order all the same
        auto g = [](vec3d const& r) {
            return mvec3d{vec3d{std::sin(r.x + value_t(2.0) * r.y), std::cos(r.y - r.z),
                                std::sin(r.z + r.x)}} +
                   mvec3d{bivec3d{std::exp(r.x - r.y), std::cos(r.z + r.y),
                                  std::sin(r.x * r.z)}};
        };
        for (int order : {2, 4, 6}) {
            std::size_t const N = (order == 6) ? 16 : 32;
            auto const coarse = sides(g, N, order);
            auto const fine = sides(g, 2 * N, order);
            value_t const tol = (order == 6) ? 0.5 : 0.15;
            value_t const thm =
                std::log2(rel(coarse[0], coarse[1]) / rel(fine[0], fine[1]));
            CAPTURE(order);
            // measured 1.953 / 3.920 / 5.655, the same without fused multiply-add
            CHECK(std::abs(thm - order) < tol);
        }
    }

    TEST_CASE(
        "ega3d: grid_surface_integral -- grid_flux's outflow, a box across a period, "
        "the refusals")
    {
        using B3 = grid_boundary;
        using idx = grid_field<vec3d, 3>::index;
        std::uint64_t state = 0x5f1a7u; // a portable generator: no std distribution
        auto draw = [&state]() {
            state = state * 6364136223846793005u + 1442695040888963407u;
            return value_t(double(state >> 11) * 0x1.0p-53 * 2.0 - 1.0);
        };

        // ---- 1. the scalar part of n E is n . E, so for a vector field
        // grid_flux(E) == I gr0(grid_surface_integral(E)), at every order, on a box
        // inside the grid and on one across its periodic axis; n E has no vector and no
        // trivector part ---------------------------------------------------------------
        grid_field<vec3d, 3> E({10, 9, 8}, {0.1, 0.12, 0.09}, {},
                               {B3::bounded, B3::periodic, B3::bounded});
        E.sample([&](vec3d const&) { return vec3d{draw(), draw(), draw()}; });
        value_t flux_gap = 0.0, odd = 0.0;
        for (int order : {2, 4, 6}) {
            for (auto const& box : {std::array<idx, 2>{idx{0, 0, 0}, idx{9, 8, 7}},
                                    std::array<idx, 2>{idx{1, -3, 1}, idx{8, 5, 7}}}) {
                pscalar3d const flux = grid_flux(E, box[0], box[1], order);
                mvec3d const S = grid_surface_integral(E, box[0], box[1], order);
                flux_gap = std::max(flux_gap, value_t(nrm(flux - I_3d * gr0(S))) /
                                                  value_t(nrm(flux)));
                odd = std::max(odd, value_t(nrm(gr1(S))) + value_t(nrm(gr3(S))));
            }
        }
        // measured 0, with and without fused multiply-add and in float: the scalar part
        // of e_a (E(up) - E(down)) is its a-th component, as E ^ dA is
        CHECK(flux_gap <= scaled_tol(1.0e-15));
        CHECK(odd == 0.0); // measured 0: every other product with e_a is one with zero

        // ---- 2. a field of each grade: the rule of order 2 is exact on a linear field,
        // so oint n f |dA| = |V| nabla f with nabla f constant -- |V| = 0.0432 here:
        //
        //     phi = 2x - 3y + z/2 + 1     : |V| (2 e1 - 3 e2 + e3/2)
        //     B   = y e23 + z e31 + x e12  : |V| (e1 + e2 + e3)
        //     p   = x e123                 : |V| e23
        //
        grid_field<scalar3d, 3> phi({7, 6, 5}, {0.1, 0.12, 0.09}, {0.2, -0.3, 0.1},
                                    {B3::bounded, B3::bounded, B3::bounded});
        phi.sample([](vec3d const& r) {
            return scalar3d{value_t(2.0) * r.x - value_t(3.0) * r.y + value_t(0.5) * r.z +
                            value_t(1.0)};
        });
        auto B = grid_like<bivec3d>(phi);
        B.sample([](vec3d const& r) { return bivec3d{r.y, r.z, r.x}; });
        auto p = grid_like<pscalar3d>(phi);
        p.sample([](vec3d const& r) { return pscalar3d{r.x}; });
        idx const lo{1, 0, 1}, hi{6, 4, 3};
        value_t const V = value_t(0.5 * 0.48 * 0.18);
        value_t const lin_phi = value_t(nrm(grid_surface_integral(phi, lo, hi) -
                                            mvec3d{V * vec3d{2.0, -3.0, 0.5}})) /
                                V;
        value_t const lin_B = value_t(nrm(grid_surface_integral(B, lo, hi) -
                                          mvec3d{V * vec3d{1.0, 1.0, 1.0}})) /
                              V;
        value_t const lin_p =
            value_t(nrm(grid_surface_integral(p, lo, hi) - mvec3d{V * e23_3d})) / V;
        // measured 3.2e-16, 1.6e-16, 0, the same without fused multiply-add
        // (float 4.6e-7, 8.6e-8, 0)
        CHECK(lin_phi < scaled_tol(1.0e-14));
        CHECK(lin_B < scaled_tol(1.0e-14));
        CHECK(lin_p < scaled_tol(1.0e-14));

        // ---- 3. only the values at the nodes are read. A box across the periodic axis
        // reads the nodes it wraps to: E's values copied onto a bounded grid whose second
        // axis runs over two periods give, on the box shifted by one period, the same sum
        // bit for bit, and so do the same values on a grid of other boundary kinds ---
        grid_field<vec3d, 3> U({10, 18, 8}, {0.1, 0.12, 0.09}, {},
                               {B3::bounded, B3::bounded, B3::bounded});
        for (std::size_t lin = 0; lin < U.size(); ++lin) {
            idx const i = U.index_of(lin);
            U.values()[lin] = E(idx{i[0], i[1] - 9, i[2]});
        }
        grid_field<vec3d, 3> W(
            {10, 18, 8}, {0.1, 0.12, 0.09}, {},
            {B3::conducting, axis_boundary{B3::dirichlet, B3::neumann}, B3::bounded});
        W.values() = U.values();
        value_t moved = 0.0;
        for (int order : {2, 4, 6}) {
            mvec3d const across =
                grid_surface_integral(E, idx{1, -3, 1}, idx{8, 5, 7}, order);
            mvec3d const unrolled =
                grid_surface_integral(U, idx{1, 6, 1}, idx{8, 14, 7}, order);
            mvec3d const kinds =
                grid_surface_integral(W, idx{1, 6, 1}, idx{8, 14, 7}, order);
            moved = std::max(moved, value_t(nrm(across - unrolled)) +
                                        value_t(nrm(kinds - unrolled)));
        }
        CHECK(moved == 0.0); // bit for bit

        // the theorem across the seam: a field of period 1 along y on a periodic axis of
        // N nodes, the box over y in [-1/4, 1/4] and x, z in [0, 1/2]; the residual falls
        // at the order, approached from below as at the faces of a bounded axis
        auto seam = [](std::size_t N, int order) {
            value_t const h = value_t(1.0) / value_t(N), w = value_t(2.0) * pi;
            grid_field<mvec3d, 3> s({N / 2 + 1, N, N / 2 + 1}, {h, h, h}, {},
                                    {B3::bounded, B3::periodic, B3::bounded});
            s.sample([w](vec3d const& r) {
                return mvec3d{vec3d{std::sin(w * r.y + r.x), r.z * std::cos(w * r.y),
                                    r.x * r.x}} +
                       mvec3d{bivec3d{std::cos(w * r.y), r.x * r.z,
                                      r.z * std::sin(w * r.y)}};
            });
            std::ptrdiff_t const n = std::ptrdiff_t(N);
            idx const a{0, -n / 4, 0}, b{n / 2, n / 4, n / 2};
            mvec3d const lhs = grid_integral(nabla(s, order), a, b, order);
            mvec3d const rhs = grid_surface_integral(s, a, b, order);
            return value_t(nrm(lhs - rhs)) / value_t(nrm(rhs));
        };
        if constexpr (value_t_is_double) {
            for (int order : {2, 4}) {
                value_t const measured = std::log2(seam(32, order) / seam(64, order));
                CAPTURE(order);
                // measured 1.997 / 3.960, the same without fused multiply-add
                CHECK(std::abs(measured - order) < 0.15);
            }
        }

        // ---- 4. refusals: an empty box under the caller's name, the order and the
        // axes' nodes with grid_integral's messages, a node past a bounded axis with the
        // grid's -----------------------------------------------------------------------
        CHECK_THROWS_WITH_AS(
            (void)grid_surface_integral(E, idx{0, 2, 0}, idx{9, 2, 7}),
            doctest::Contains("grid_surface_integral: the box is empty along axis 1"),
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)grid_surface_integral(E, idx{0, 0, 5}, idx{9, 8, 4}),
            doctest::Contains("grid_surface_integral: the box is empty along axis 2"),
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)grid_flux(E, idx{0, 2, 0}, idx{9, 2, 7}),
            doctest::Contains("grid_flux: the box is empty along axis 1"),
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)grid_surface_integral(E, idx{0, 0, 0}, idx{9, 8, 7}, 3),
            doctest::Contains("grid_integral: the order must be even and >= 2"),
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)grid_surface_integral(E, idx{0, 0, 0}, idx{9, 8, 7}, 0),
            doctest::Contains("grid_integral: the order must be even and >= 2"),
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)grid_surface_integral(E, idx{0, 0, 0}, idx{2, 8, 7}, 4),
            doctest::Contains("grid_integral: an axis of 3 nodes, order 4 needs 4"),
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)grid_surface_integral(E, idx{0, 0, 0}, idx{10, 8, 7}),
            doctest::Contains(
                "grid_field: index 10 is outside the bounded axis 0 (0 .. 9)"),
            std::invalid_argument);
    }

    TEST_CASE(
        "ega3d: Maxwell's equations on a grid -- each scheme follows its dispersion "
        "relation")
    {
        using cplx = std::complex<double>;
        // c = 2, not 1: a c where c^2 belongs would survive c = 1
        double const c = 2.0, tp = 2.0 * pi;
        // a plane wave along x, two wavelengths on the period 1: f = F0 cos(k x),
        // F0 = E0 + B0, B0 = dual(k^ x E0) -- the vacuum condition k^ F0 = F0 (f = E/c +
        // B, so the electric field is c E0)
        double const k = 2.0 * tp;
        vec3d const E0 = e2_3d;
        bivec3d const B0 = dual(cross(e1_3d, E0));
        mvec3d const F0 = mvec3d{E0} + mvec3d{B0};
        CHECK(is_close(mvec3d{e1_3d * F0}, F0));

        // a first-derivative scheme's modified wavenumber: i kt for the mode e^{i k x}
        auto modified = [k](fd_scheme const& sc, double h) {
            double kt = 0.0;
            for (std::size_t j = 0; j < sc.nodes.size(); ++j)
                kt += sc.weights[j] * std::sin(k * h * sc.nodes[j]);
            return kt / h;
        };

        // ---- 1. collocated, central order 4 + RK4: per step the mode is multiplied by
        // R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24, z = -i c kt dt; the grid run IS that
        // ------
        auto rk4_factor = [&](std::size_t N, double nu) {
            double const h = 1.0 / double(N), dt = nu * h / c;
            cplx const z{0.0, -c * modified(central_scheme(1, 4), h) * dt};
            return 1.0 + z + z * z / 2.0 + z * z * z / 6.0 + z * z * z * z / 24.0;
        };
        auto rk4_run = [&](std::size_t N, int steps, double nu) {
            double const h = 1.0 / double(N), dt = nu * h / c;
            // the field by its grades: E = c E0 cos(k x), B = B0 cos(k x)
            grid_field<vec3d, 3> E({N, 6, 6}, {value_t(h), 1.0 / 6.0, 1.0 / 6.0});
            E.sample([&](vec3d const& r) { return E0 * value_t(c * std::cos(k * r.x)); });
            auto B = grid_like<bivec3d>(E);
            B.sample([&](vec3d const& r) { return B0 * value_t(std::cos(k * r.x)); });
            double const W0 = maxwell_energy(E, B, value_t(c));
            // (1/2) |F0|^2 times the mean of cos^2 over the unit volume
            CHECK(std::abs(W0 - 0.25 * double(nrm_sq(F0))) < scaled_tol(1.0e-13));
            maxwell_workspace3d work;
            for (int n = 0; n < steps; ++n)
                maxwell_step(E, B, value_t(dt), value_t(c), 4, work);
            cplx rho = 1.0;
            for (int n = 0; n < steps; ++n)
                rho *= rk4_factor(N, nu);
            double worst = 0.0;
            for (std::size_t lin = 0; lin < E.size(); ++lin) {
                double const x = E.point(E.index_of(lin)).x;
                value_t const re =
                    value_t(rho.real() * std::cos(k * x) - rho.imag() * std::sin(k * x));
                // |f - want| with f = E/c + B
                double const d2 =
                    double(nrm_sq(E.values()[lin] - E0 * value_t(c * re))) / (c * c) +
                    double(nrm_sq(B.values()[lin] - B0 * re));
                worst = std::max(worst, std::sqrt(d2));
            }
            // the energy: W_n = W_0 |R|^{2n} exactly (RK4 damps the mode by |R| < 1)
            double const energy =
                std::abs(maxwell_energy(E, B, value_t(c)) / W0 - std::norm(rho));
            return std::array<double, 2>{worst, energy};
        };
        auto const r1 = rk4_run(32, 200, 0.5); // three periods
        CHECK(r1[0] < scaled_tol(1.0e-12));    // measured 2026-12-14: 2.5e-15
        CHECK(r1[1] < scaled_tol(1.0e-12));    // measured 5.2e-15
        // the numerical frequency -arg(R) / dt against c k: order 4 in h at a fixed
        // Courant number (closed form only, so measured on the fine pair 64 -> 128;
        // 3.92 / 3.98 / 4.00 from N = 16 on)
        auto rk4_omega_error = [&](std::size_t N) {
            double const dt = 0.5 / double(N) / c;
            return std::abs(-std::arg(rk4_factor(N, 0.5)) / dt - c * k);
        };
        if constexpr (value_t_is_double) {
            CHECK(std::abs(std::log2(rk4_omega_error(64) / rk4_omega_error(128)) - 4.0) <
                  0.05); // measured 4.00
        }

        // ---- 2. staggered, leapfrog / Yoshida: the amplitudes (E_y, B_12) of the mode
        // follow a 2 x 2 complex step matrix built from the staggered wavenumber K -----
        double const cr = std::cbrt(2.0);
        double const w1 = 1.0 / (2.0 - cr), w0 = -cr * w1;
        auto mode_step = [&](cplx& Eh, cplx& Bh, double K, double dt, int time_order) {
            auto leap = [&](double tau) {
                cplx const iK{0.0, K};
                Bh -= 0.5 * tau * iK * Eh;
                Eh -= c * c * tau * iK * Bh;
                Bh -= 0.5 * tau * iK * Eh;
            };
            if (time_order == 2) {
                leap(dt);
            }
            else {
                leap(w1 * dt);
                leap(w0 * dt);
                leap(w1 * dt);
            }
        };
        auto yee_run = [&](std::size_t N, int steps, double nu, int order,
                           int time_order) {
            double const h = 1.0 / double(N), dt = nu * h / c;
            staggered_field<vec3d, 3> E({N, 6, 6}, {value_t(h), 1.0 / 6.0, 1.0 / 6.0});
            // E = c E0: with B0 = dual(k^ x E0) a pure wave along +x (b = |E| / c)
            E.sample([&](vec3d const& r) { return E0 * value_t(c * std::cos(k * r.x)); });
            auto B = grid_like<bivec3d>(E);
            B.sample([&](vec3d const& r) { return B0 * value_t(std::cos(k * r.x)); });
            double const W0 = maxwell_energy(E, B, value_t(c));
            CHECK(std::abs(W0 - 0.25 * (1.0 + double(nrm_sq(B0)))) < scaled_tol(1.0e-13));
            double drift = 0.0;
            for (int n = 0; n < steps; ++n) {
                maxwell_step(E, B, value_t(dt), value_t(c), order, time_order);
                drift = std::max(drift,
                                 std::abs(maxwell_energy(E, B, value_t(c)) / W0 - 1.0));
            }
            double const K = modified(staggered_scheme(1, order), h);
            cplx Eh = c * double(E0.y), Bh = double(B0.z);
            for (int n = 0; n < steps; ++n)
                mode_step(Eh, Bh, K, dt, time_order);
            double worst = 0.0;
            for (std::size_t lin = 0; lin < E.size(); ++lin) {
                auto const idx = E.index_of(lin);
                double const xe = E.point(idx, 2u).x, xb = E.point(idx, 3u).x;
                cplx const ee = Eh * std::exp(cplx{0.0, k * xe});
                cplx const bb = Bh * std::exp(cplx{0.0, k * xb});
                vec3d const e = E.values()[lin];
                bivec3d const b = B.values()[lin];
                worst = std::max({worst, std::abs(double(e.y) - ee.real()),
                                  std::abs(double(e.x)), std::abs(double(e.z)),
                                  std::abs(double(b.z) - bb.real()),
                                  std::abs(double(b.x)), std::abs(double(b.y))});
            }
            return std::array<double, 2>{worst, drift};
        };
        for (auto const& [order, time_order] : {std::pair{2, 2}, std::pair{4, 4}}) {
            auto const r = yee_run(32, 200, 0.5, order, time_order);
            CAPTURE(order);
            CHECK(r[0] < scaled_tol(1.0e-12)); // measured 1.0e-14 / 8.9e-15
            CHECK(r[1] < 1.0e-3); // the energy bounded: measured 4.6e-5 / 6.8e-9
        }
        // the numerical frequency from the step matrix's eigenvalue e^{i w dt}: order 2
        // for the leapfrog, 4 for Yoshida's composition with the staggered order 4, 2
        // for the staggered order 4 under the leapfrog -- whose space and time errors
        // have opposite signs and partly cancel on coarse grids (1.67 / 1.93 / 1.98 from
        // N = 16 on), so all on the fine pair 64 -> 128
        auto yee_omega_error = [&](std::size_t N, int order, int time_order) {
            double const h = 1.0 / double(N), dt = 0.5 * h / c;
            double const K = modified(staggered_scheme(1, order), h);
            cplx a = 1.0, b = 0.0, cc = 0.0, d = 1.0; // the columns of the step matrix
            mode_step(a, cc, K, dt, time_order);
            mode_step(b, d, K, dt, time_order);
            cplx const tr = a + d, det = a * d - b * cc;
            cplx const lambda = 0.5 * tr + std::sqrt(0.25 * tr * tr - det);
            return std::abs(std::abs(std::arg(lambda)) / dt - c * k);
        };
        if constexpr (value_t_is_double) {
            for (auto const& [order, time_order, expect] :
                 {std::tuple{2, 2, 2.0}, std::tuple{4, 4, 4.0}, std::tuple{4, 2, 2.0}}) {
                double const measured =
                    std::log2(yee_omega_error(64, order, time_order) /
                              yee_omega_error(128, order, time_order));
                CAPTURE(order);
                CAPTURE(time_order);
                CHECK(std::abs(measured - expect) < 0.05); // 2.00 / 4.00 / 1.98
            }
        }
    }

    TEST_CASE("ega3d: Maxwell's equations on a grid -- the constraints are kept")
    {
        // a field that is NOT divergence-free, periodic in all three axes: the
        // divergences are the constraint grades, and the evolution leaves them where
        // they were, at rounding, on both layouts
        value_t const tp = 2.0 * pi;
        auto Ef = [tp](vec3d const& r) {
            return vec3d{std::sin(tp * (r.x + r.y)), std::cos(tp * (r.y - r.z)),
                         std::sin(tp * r.z) * std::cos(tp * r.x)};
        };
        auto Bf = [tp](vec3d const& r) {
            return bivec3d{std::cos(tp * r.x) * std::sin(tp * r.y),
                           std::sin(tp * (r.z + r.x)), std::cos(tp * (r.x - r.y + r.z))};
        };
        std::size_t const N = 12;
        // c dt / h = 0.35: inside every scheme's 3D stability limit (Yoshida's
        // composition with order 4 has the smallest, 0.389; maxwell_max_dt)
        value_t const h = value_t(1.0) / value_t(N), dt = value_t(0.35) * h;

        // collocated: grade 0 of nabla f is div E / c, grade 3 is nabla_^ B
        grid_field<vec3d, 3> Ec({N, N, N}, {h, h, h});
        Ec.sample(Ef);
        auto Bc = grid_like<bivec3d>(Ec);
        Bc.sample(Bf);
        auto constraints = [](grid_field<vec3d, 3> const& e,
                              grid_field<bivec3d, 3> const& b) {
            auto const div = nabla_contract(e, 4);
            auto const mono = nabla_wdg(b, 4);
            std::vector<value_t> v;
            for (std::size_t lin = 0; lin < div.size(); ++lin) {
                v.push_back(value_t(div.values()[lin]));
                v.push_back(value_t(mono.values()[lin]));
            }
            return v;
        };
        auto const before = constraints(Ec, Bc);
        for (int n = 0; n < 30; ++n)
            maxwell_step(Ec, Bc, dt, value_t(1.0), 4);
        auto const after = constraints(Ec, Bc);
        value_t kept = 0.0, size = 0.0;
        for (std::size_t i = 0; i < before.size(); ++i) {
            kept = std::max(kept, std::abs(after[i] - before[i]));
            size = std::max(size, std::abs(before[i]));
        }
        CHECK(size > 1.0);                        // the constraints are not zero
        CHECK(kept < scaled_tol(1.0e-13) * size); // measured 8.7e-16 relative

        // staggered: nabla_contract(E) at the nodes, nabla_wdg(B) in the cells
        for (int order : {2, 4}) {
            staggered_field<vec3d, 3> E({N, N, N}, {h, h, h});
            E.sample(Ef);
            auto B = grid_like<bivec3d>(E);
            B.sample(Bf);
            auto const d0 = nabla_contract(E, order);
            auto const m0 = nabla_wdg(B, order);
            for (int n = 0; n < 30; ++n)
                maxwell_step(E, B, dt, value_t(1.0), order, order);
            auto const d1 = nabla_contract(E, order);
            auto const m1 = nabla_wdg(B, order);
            value_t skept = 0.0, ssize = 0.0;
            for (std::size_t lin = 0; lin < E.size(); ++lin) {
                skept = std::max(
                    {skept, std::abs(value_t(d1.values()[lin] - d0.values()[lin])),
                     std::abs(value_t(m1.values()[lin] - m0.values()[lin]))});
                ssize = std::max({ssize, std::abs(value_t(d0.values()[lin])),
                                  std::abs(value_t(m0.values()[lin]))});
            }
            CAPTURE(order);
            CHECK(ssize > 1.0);
            CHECK(skept < scaled_tol(1.0e-13) * ssize); // measured 2.2e-15 / 3.6e-15 rel.
        }
    }

    TEST_CASE("ega3d: Maxwell's equations on a grid -- the collocated step is the RK4 "
              "of the grid operators, on any boundary")
    {
        // One collocated step against the classical RK4 written with the operators on
        // grid fields (nabla_contract, nabla_wdg: grid_derivative's rows and the generic
        // products): the step's fused sweep -- the rows folded at conducting walls, the
        // common rows inside, each order's fixed-length path, the stage inputs kept
        // together -- gives the same field to rounding, on mixed boundaries and unequal
        // spacings. The step zeroes the wall components first (e_a ^ f = 0), so the
        // reference starts from the field that holds the wall condition.
        using B3 = grid_boundary;
        value_t const c = 2.0, dt = 0.015;
        auto Ef = [](vec3d const& r) {
            return vec3d{std::sin(value_t(2.0) * r.x + r.y),
                         std::cos(r.y - value_t(3.0) * r.z),
                         std::sin(r.z) * std::cos(value_t(2.0) * r.x)};
        };
        auto Bf = [](vec3d const& r) {
            return bivec3d{std::cos(r.x) * std::sin(value_t(2.0) * r.y),
                           std::sin(r.z + r.x), std::cos(r.x - r.y + value_t(2.0) * r.z)};
        };
        using EG = grid_field<vec3d, 3>;
        using BG = grid_field<bivec3d, 3>;
        for (int order : {2, 4, 6}) {
            for (auto const& bnd :
                 {std::array<B3, 3>{B3::conducting, B3::periodic, B3::conducting},
                  std::array<B3, 3>{B3::periodic, B3::conducting, B3::periodic},
                  std::array<B3, 3>{B3::conducting, B3::conducting, B3::conducting}}) {
                EG E({11, 9, 12}, {0.1, 0.13, 0.08}, {0.2, -0.1, 0.3}, bnd);
                E.sample(Ef);
                BG B = grid_like<bivec3d>(E);
                B.sample(Bf);
                hd::ga::detail::maxwell_zero_walls(E);
                hd::ga::detail::maxwell_zero_walls(B);
                // the reference: d_t E = -c^2 nabla_>> B, d_t B = -nabla_^ E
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
                    worst = std::max({worst, value_t(nrm(E.values()[i] - Er.values()[i])),
                                      value_t(nrm(B.values()[i] - Br.values()[i]))});
                    size = std::max(size, value_t(nrm(Er.values()[i])));
                    moved = std::max(
                        moved, value_t(nrm(Er.values()[i] - Ef(E.point(E.index_of(i))))));
                }
                CAPTURE(order);
                CHECK(moved > 0.01); // the step moved the field
                CHECK(worst <
                      scaled_tol(1.0e-14) * size); // measured 2026-12-13: <= 1.7e-16
            }
        }
    }

    TEST_CASE("ega3d: Maxwell's equations on a grid -- a kept workspace")
    {
        // A workspace kept between collocated steps gives the steps a fresh one gives,
        // to the bit, and is rebuilt when the grid or the order changes -- had it kept
        // the rows or the arrays of another grid, the second and third comparisons fail.
        using B3 = grid_boundary;
        value_t const c = 1.5, dt = 0.01;
        auto Ef = [](vec3d const& r) {
            return vec3d{std::sin(r.x + value_t(2.0) * r.z), std::cos(value_t(3.0) * r.y),
                         std::sin(r.x * r.y)};
        };
        auto Bf = [](vec3d const& r) {
            return bivec3d{std::cos(r.z), std::sin(value_t(2.0) * r.x - r.y),
                           std::cos(r.y + r.z)};
        };
        auto make = [&](std::array<std::size_t, 3> n, std::array<B3, 3> b) {
            grid_field<vec3d, 3> E(n, {0.11, 0.09, 0.1}, {}, b);
            E.sample(Ef);
            grid_field<bivec3d, 3> B = grid_like<bivec3d>(E);
            B.sample(Bf);
            return std::pair{E, B};
        };
        auto same = [](auto const& f, auto const& g) {
            bool eq = f.size() == g.size();
            for (std::size_t i = 0; eq && i < f.size(); ++i) {
                auto const& a = f.values()[i];
                auto const& b = g.values()[i];
                eq = (a.x == b.x) && (a.y == b.y) && (a.z == b.z);
            }
            return eq;
        };
        std::array<B3, 3> const per{B3::periodic, B3::periodic, B3::periodic};
        std::array<B3, 3> const mixed{B3::conducting, B3::periodic, B3::conducting};
        maxwell_workspace3d work;
        auto [E1, B1] = make({12, 12, 12}, per);
        auto [E2, B2] = make({12, 12, 12}, per);
        for (int n = 0; n < 3; ++n) {
            maxwell_step(E1, B1, dt, c, 4, work);
            maxwell_step(E2, B2, dt, c, 4);
        }
        CHECK(same(E1, E2));
        CHECK(same(B1, B2));
        auto [E3, B3f] = make({10, 8, 9}, mixed); // another grid and order, one workspace
        auto [E4, B4] = make({10, 8, 9}, mixed);
        maxwell_step(E3, B3f, dt, c, 6, work);
        maxwell_step(E4, B4, dt, c, 6);
        CHECK(same(E3, E4));
        CHECK(same(B3f, B4));
        maxwell_step(E1, B1, dt, c, 4, work); // and back
        maxwell_step(E2, B2, dt, c, 4);
        CHECK(same(E1, E2));
        CHECK(same(B1, B2));
        maxwell_step(E1, B1, dt, c, 2, work); // the same grid, another order
        maxwell_step(E2, B2, dt, c, 2);
        CHECK(same(E1, E2));
        CHECK(same(B1, B2));
        auto [E5, B5] = make({12, 12, 12}, mixed); // the same size, other boundaries
        auto [E6, B6] = make({12, 12, 12}, mixed);
        maxwell_step(E5, B5, dt, c, 2, work);
        maxwell_step(E6, B6, dt, c, 2);
        CHECK(same(E5, E6));
        CHECK(same(B5, B6));
    }

    TEST_CASE(
        "ega3d: Maxwell's equations on a grid -- the staggered step is the leapfrog "
        "of nabla_wdg and nabla_contract")
    {
        // The staggered step updates the field in place, each kick and drift one sweep
        // whose sum goes straight into the update; written out with the operators on
        // staggered fields (a derivative grid per kick) it is the same field, on
        // conducting and periodic axes, for the leapfrog and for Yoshida's composition.
        // The step zeroes the wall components first, so the reference starts from the
        // field that holds the wall condition.
        using B3 = grid_boundary;
        value_t const c = 2.0, dt = 0.01;
        auto Ef = [](vec3d const& r) {
            return vec3d{std::sin(value_t(2.0) * r.x + r.y),
                         std::cos(r.y - value_t(3.0) * r.z),
                         std::sin(r.z) * std::cos(value_t(2.0) * r.x)};
        };
        auto Bf = [](vec3d const& r) {
            return bivec3d{std::cos(r.x) * std::sin(value_t(2.0) * r.y),
                           std::sin(r.z + r.x), std::cos(r.x - r.y + value_t(2.0) * r.z)};
        };
        // Yoshida's weights in value_t, as the step computes them
        value_t const cr = std::cbrt(value_t(2.0));
        value_t const w1 = value_t(1.0) / (value_t(2.0) - cr), w0 = -cr * w1;
        for (auto const& [order, time_order] : {std::pair{2, 2}, std::pair{4, 4}}) {
            staggered_field<vec3d, 3> E({11, 9, 12}, {0.1, 0.13, 0.08}, {0.2, -0.1, 0.3},
                                        {B3::conducting, B3::periodic, B3::conducting});
            E.sample(Ef);
            auto B = grid_like<bivec3d>(E);
            B.sample(Bf);
            hd::ga::detail::maxwell_zero_walls(E);
            hd::ga::detail::maxwell_zero_walls(B);
            auto Er = E;
            auto Br = B;
            auto leap = [&](value_t tau) {
                auto kick = [&] {
                    auto const W = nabla_wdg(Er, order);
                    for (std::size_t i = 0; i < Br.size(); ++i)
                        Br.values()[i] =
                            Br.values()[i] - (value_t(0.5) * tau) * W.values()[i];
                };
                kick();
                auto const Dv = nabla_contract(Br, order);
                for (std::size_t i = 0; i < Er.size(); ++i)
                    Er.values()[i] = Er.values()[i] - (c * c * tau) * Dv.values()[i];
                kick();
            };
            for (int n = 0; n < 3; ++n) {
                maxwell_step(E, B, dt, c, order, time_order);
                if (time_order == 2) {
                    leap(dt);
                }
                else {
                    leap(w1 * dt);
                    leap(w0 * dt);
                    leap(w1 * dt);
                }
            }
            value_t worst = 0.0, size = 0.0;
            for (std::size_t i = 0; i < E.size(); ++i) {
                worst = std::max({worst, value_t(nrm(E.values()[i] - Er.values()[i])),
                                  value_t(nrm(B.values()[i] - Br.values()[i]))});
                size = std::max(size, value_t(nrm(Er.values()[i])));
            }
            CAPTURE(order);
            CHECK(size > 0.5);
            CHECK(worst <=
                  scaled_tol(1.0e-15) * size); // measured 2026-12-13: 0, to the bit
        }
    }

    TEST_CASE("ega3d: Maxwell's equations on a grid -- the charge a current deposits "
              "(discrete continuity)")
    {
        // With a source, a step changes nabla . E -- with the step's own derivatives --
        // by exactly -c^2 times the integrator's quadrature of nabla . (mu0 J): the curl
        // part has no divergence, so eps0 nabla . E is the grid's charge and the step
        // conserves it. Checked node by node from random fields, with a current that
        // varies in time (RK4 samples it at t, t + dt/2, t + dt; the leapfrog at each
        // drift's midpoint), and nabla_^ B, which takes no source, unchanged. Between
        // conducting walls the step zeroes the wall components of E, B and the current
        // (no tangential current on a conductor); the reference does the same.
        using B3 = grid_boundary;
        using hd::ga::detail::maxwell_zero_walls;
        value_t const c = 2.0, dt = 0.01, w = 7.0;
        auto J0 = [](vec3d const& r) {
            return vec3d{std::sin(value_t(2.0) * r.x + r.y), std::cos(r.z - r.y),
                         std::sin(r.x) * std::cos(value_t(3.0) * r.z)};
        };
        auto J1 = [](vec3d const& r) {
            return vec3d{std::cos(r.y), std::sin(r.z + value_t(2.0) * r.x),
                         std::cos(r.x)};
        };
        auto current = [&](vec3d const& r, value_t t) {
            return J0(r) * std::cos(w * t) + J1(r);
        };
        auto Ef = [](vec3d const& r) {
            return vec3d{std::sin(r.y), std::cos(value_t(2.0) * r.z),
                         std::sin(r.x - r.z)};
        };
        auto Bf = [](vec3d const& r) {
            return bivec3d{std::cos(r.z), std::sin(r.x + r.y),
                           std::cos(value_t(2.0) * r.y)};
        };
        auto worst_rel = [](auto const& f, auto const& g) {
            value_t d = 0.0, m = 0.0;
            for (std::size_t i = 0; i < f.size(); ++i) {
                d = std::max(d,
                             std::abs(value_t(f.values()[i]) - value_t(g.values()[i])));
                m = std::max(m, std::abs(value_t(g.values()[i])));
            }
            return d / m;
        };
        std::array<B3, 3> const bnd{B3::conducting, B3::periodic, B3::conducting};
        int const steps = 4;

        // ---- collocated, RK4: per step -c^2 dt/6 (D.J(t) + 4 D.J(t+dt/2) + D.J(t+dt))
        {
            grid_field<vec3d, 3> E({11, 9, 10}, {0.1, 0.12, 0.09}, {0.2, -0.1, 0.3}, bnd);
            E.sample(Ef);
            auto B = grid_like<bivec3d>(E);
            B.sample(Bf);
            maxwell_zero_walls(E);
            maxwell_zero_walls(B);
            auto const d0 = nabla_contract(E, 4);
            auto const m0 = nabla_wdg(B, 4);
            auto expect = grid_like<scalar3d>(E);
            auto div_J = [&](value_t t) {
                auto J = grid_like<vec3d>(E);
                J.sample([&](vec3d const& r) { return current(r, t); });
                maxwell_zero_walls(J);
                return nabla_contract(J, 4);
            };
            maxwell_workspace3d work;
            auto source = [&](value_t t, grid_field<vec3d, 3>& J) {
                J.sample([&](vec3d const& r) { return current(r, t); });
            };
            for (int n = 0; n < steps; ++n) {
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
            auto const d1 = nabla_contract(E, 4);
            auto change = grid_like<scalar3d>(E);
            for (std::size_t i = 0; i < E.size(); ++i)
                change.values()[i] = d1.values()[i] - d0.values()[i];
            CHECK(worst_rel(change, expect) < scaled_tol(1.0e-13)); // measured 2.9e-15
            CHECK(worst_rel(nabla_wdg(B, 4), m0) < scaled_tol(1.0e-13));

            // the workspace's source fields follow the grid -- here only its origin
            // moves, which the rows do not see but the source's samples do -- and a
            // source that changes its field's grid is refused before the step writes
            // anything
            grid_field<vec3d, 3> Es({11, 9, 10}, {0.1, 0.12, 0.09}, {0.7, 0.4, -0.2},
                                    bnd);
            Es.sample(Ef);
            auto Bs = grid_like<bivec3d>(Es);
            Bs.sample(Bf);
            auto Ef2 = Es;
            auto Bf2 = Bs;
            maxwell_workspace3d fresh;
            maxwell_step(Es, Bs, dt, c, 4, work, source, value_t(0.0));
            maxwell_step(Ef2, Bf2, dt, c, 4, fresh, source, value_t(0.0));
            CHECK(worst_rel(nabla_contract(Es, 4), nabla_contract(Ef2, 4)) == 0.0);
            auto const before = Es.values();
            auto resize = [](value_t, grid_field<vec3d, 3>& J) {
                J = grid_field<vec3d, 3>({5, 5, 5}, {1.0, 1.0, 1.0});
            };
            CHECK_THROWS_AS(maxwell_step(Es, Bs, dt, c, 4, work, resize, value_t(0.0)),
                            std::invalid_argument);
            CHECK(Es.values() == before);
        }

        // ---- staggered, leapfrog and Yoshida: per drift -c^2 tau D.J(t0 + tau/2)
        value_t const cr = std::cbrt(value_t(2.0));
        value_t const w1 = value_t(1.0) / (value_t(2.0) - cr), w0 = -cr * w1;
        for (auto const& [order, time_order] : {std::pair{2, 2}, std::pair{4, 4}}) {
            staggered_field<vec3d, 3> E({11, 9, 10}, {0.1, 0.12, 0.09}, {0.2, -0.1, 0.3},
                                        bnd);
            E.sample(Ef);
            auto B = grid_like<bivec3d>(E);
            B.sample(Bf);
            maxwell_zero_walls(E);
            maxwell_zero_walls(B);
            auto const d0 = nabla_contract(E, order);
            auto const m0 = nabla_wdg(B, order);
            auto expect = grid_like<scalar3d>(E);
            auto drift = [&](value_t t0, value_t tau) {
                auto J = grid_like<vec3d>(E);
                J.sample(
                    [&](vec3d const& r) { return current(r, t0 + value_t(0.5) * tau); });
                maxwell_zero_walls(J);
                auto const dj = nabla_contract(J, order);
                for (std::size_t i = 0; i < E.size(); ++i)
                    expect.values()[i] =
                        expect.values()[i] - (c * c * tau) * dj.values()[i];
            };
            auto source = [&](value_t t, staggered_field<vec3d, 3>& J) {
                J.sample([&](vec3d const& r) { return current(r, t); });
            };
            for (int n = 0; n < steps; ++n) {
                value_t const t = value_t(n) * dt;
                if (time_order == 2) {
                    drift(t, dt);
                }
                else {
                    drift(t, w1 * dt);
                    drift(t + w1 * dt, w0 * dt);
                    drift(t + (w1 + w0) * dt, w1 * dt);
                }
                maxwell_step(E, B, dt, c, order, time_order, source, t);
            }
            auto const d1 = nabla_contract(E, order);
            auto change = grid_like<scalar3d>(E);
            for (std::size_t i = 0; i < E.size(); ++i)
                change.values()[i] = d1.values()[i] - d0.values()[i];
            CAPTURE(order);
            // measured 2026-12-13 between conducting walls: 6.7e-15 (leapfrog), 1.3e-14
            // (Yoshida, whose negative middle weight makes the three drifts' sums cancel;
            // 4.3e-13 on the open box this case used before open axes were refused)
            CHECK(worst_rel(change, expect) < scaled_tol(1.0e-13));
            CHECK(worst_rel(nabla_wdg(B, order), m0) < scaled_tol(1.0e-13));
            auto const before = B.values();
            auto resize = [](value_t, staggered_field<vec3d, 3>& J) {
                J = staggered_field<vec3d, 3>({5, 5, 5}, {1.0, 1.0, 1.0});
            };
            CHECK_THROWS_AS(maxwell_step(E, B, dt, c, order, time_order, resize, 0.0),
                            std::invalid_argument);
            CHECK(B.values() == before);
        }
    }

    TEST_CASE("ega3d: Maxwell's equations on a grid -- the field a current leaves behind "
              "obeys Gauss's law")
    {
        // Gauss's law with a source: a wire carries the current I for the time T and
        // moves the charge q = I T from its start to its end. The field the step leaves
        // behind holds q / eps0 = c^2 mu0 q around the end, -q / eps0 around the start
        // and nothing around both: in the divergence summed over the nodes' cells, on
        // both layouts, and in the flux through the dual box of the staggered layout --
        // exactly, because the step deposits charge by the discrete continuity equation.
        value_t const c = 2.0, dt = 0.004, mu0I = 1.5;
        int const steps = 25;
        value_t const T = value_t(steps) * dt;
        std::size_t const n = 14;
        value_t const h = 0.1;
        std::size_t const i0 = 4, i1 = 9, jw = 7, kw = 7; // the wire along x
        value_t const charge = c * c * mu0I * T;          // q / eps0
        value_t const jx = mu0I / (h * h);                // mu0 J: the current per face
        using idx = grid_field<vec3d, 3>::index;
        auto box_sum = [&](auto const& div, idx lo, idx hi) {
            value_t s = 0.0;
            for (std::ptrdiff_t i = lo[0]; i <= hi[0]; ++i)
                for (std::ptrdiff_t j = lo[1]; j <= hi[1]; ++j)
                    for (std::ptrdiff_t k = lo[2]; k <= hi[2]; ++k)
                        s += value_t(div(i, j, k));
            return s * h * h * h;
        };
        std::ptrdiff_t const a0 = std::ptrdiff_t(i0), a1 = std::ptrdiff_t(i1),
                             w = std::ptrdiff_t(jw);
        // ---- staggered, order 2: J_x on the wire's edges i0 .. i1 - 1
        {
            staggered_field<vec3d, 3> E({n, n, n}, {h, h, h});
            auto B = grid_like<bivec3d>(E);
            auto source = [&](value_t, staggered_field<vec3d, 3>& J) {
                for (std::size_t i = i0; i < i1; ++i)
                    J(i, jw, kw) = vec3d{jx, 0.0, 0.0};
            };
            for (int s = 0; s < steps; ++s)
                maxwell_step(E, B, dt, c, 2, 2, source, value_t(s) * dt);
            auto const div = nabla_contract(E, 2);
            CHECK(std::abs(box_sum(div, {a1 - 2, w - 3, w - 3}, {a1 + 2, w + 3, w + 3}) -
                           charge) < scaled_tol(1.0e-13) * charge);
            CHECK(std::abs(box_sum(div, {a0 - 2, w - 3, w - 3}, {a0 + 2, w + 3, w + 3}) +
                           charge) < scaled_tol(1.0e-13) * charge);
            CHECK(std::abs(box_sum(div, {a0 - 2, w - 3, w - 3}, {a1 + 2, w + 3, w + 3})) <
                  scaled_tol(1.0e-13) * charge);
            value_t const flux_end =
                value_t(grid_flux(E, {a1 - 2, w - 3, w - 3}, {a1 + 2, w + 3, w + 3}));
            value_t const flux_both =
                value_t(grid_flux(E, {a0 - 2, w - 3, w - 3}, {a1 + 2, w + 3, w + 3}));
            // measured 2026-12-13: 1.9e-15 and 4e-21 relative to the charge
            CHECK(std::abs(flux_end - charge) < scaled_tol(1.0e-13) * charge);
            CHECK(std::abs(flux_both) < scaled_tol(1.0e-13) * charge);
            // the field is not trivial: it has radiated beyond the boxes' faces
            value_t spread = 0.0;
            for (auto const& v : E.values())
                spread = std::max(spread, value_t(nrm(v)));
            CHECK(spread > 0.1 * charge / (h * h));
        }
        // ---- collocated, order 4: J_x at the wire's nodes i0 .. i1; inside the wire the
        // centered divergence of a constant is zero (the weights are exactly odd), so
        // the charge sits within two nodes of either end
        {
            grid_field<vec3d, 3> E({n, n, n}, {h, h, h});
            auto B = grid_like<bivec3d>(E);
            maxwell_workspace3d work;
            auto source = [&](value_t, grid_field<vec3d, 3>& J) {
                for (std::size_t i = i0; i <= i1; ++i)
                    J(i, jw, kw) = vec3d{jx, 0.0, 0.0};
            };
            for (int s = 0; s < steps; ++s)
                maxwell_step(E, B, dt, c, 4, work, source, value_t(s) * dt);
            auto const div = nabla_contract(E, 4);
            CHECK(std::abs(box_sum(div, {a1 - 2, w - 3, w - 3}, {a1 + 2, w + 3, w + 3}) -
                           charge) < scaled_tol(1.0e-13) * charge);
            CHECK(std::abs(box_sum(div, {a0 - 2, w - 3, w - 3}, {a0 + 2, w + 3, w + 3}) +
                           charge) < scaled_tol(1.0e-13) * charge);
            CHECK(std::abs(box_sum(div, {a0 - 2, w - 3, w - 3}, {a1 + 2, w + 3, w + 3})) <
                  scaled_tol(1.0e-13) * charge);
        }
    }

    TEST_CASE("ega3d: Maxwell's equations on a grid -- a forced field at the scheme's "
              "order")
    {
        // A manufactured solution: E = cos(w t) sin(k x) e2 with B from Faraday's law,
        // B = -(k / w) sin(w t) cos(k x) e12, is a solution with the current Ampere's law
        // then demands, mu0 J = (w / c^2 - k^2 / w) sin(w t) sin(k x) e2 -- forced, w is
        // not c k. Driven by that source from the exact start, each scheme meets the
        // exact field at its order: collocated order 4 with RK4 at 4, the leapfrog at 2,
        // Yoshida's composition with order 4 at 4.
        value_t const c = 2.0, k = value_t(2.0) * pi, w = value_t(1.3) * c * k;
        value_t const T = value_t(2.0) * pi / w; // one period of the drive
        auto Ex = [&](vec3d const& r, value_t t) {
            return vec3d{0.0, std::cos(w * t) * std::sin(k * r.x), 0.0};
        };
        auto Bx = [&](vec3d const& r, value_t t) {
            return bivec3d{0.0, 0.0, -(k / w) * std::sin(w * t) * std::cos(k * r.x)};
        };
        auto Jx = [&](vec3d const& r, value_t t) {
            return vec3d{0.0,
                         (w / (c * c) - k * k / w) * std::sin(w * t) * std::sin(k * r.x),
                         0.0};
        };
        auto run = [&](std::size_t N, int scheme) { // 0 collocated, 2 leapfrog, 4 Yoshida
            value_t const h = value_t(1.0) / value_t(N);
            int const steps = int(std::ceil(T / (value_t(0.5) * h / c)));
            value_t const dt = T / value_t(steps);
            auto err = [&](auto const& E, auto const& B, auto Ee, auto Be) {
                Ee.sample([&](vec3d const& r) { return Ex(r, T); });
                Be.sample([&](vec3d const& r) { return Bx(r, T); });
                value_t d = 0.0;
                for (std::size_t i = 0; i < E.size(); ++i) {
                    d = std::max({d, value_t(nrm(E.values()[i] - Ee.values()[i])),
                                  c * value_t(nrm(B.values()[i] - Be.values()[i]))});
                }
                return d;
            };
            if (scheme == 0) {
                grid_field<vec3d, 3> E({N, 6, 6},
                                       {h, value_t(1.0 / 6.0), value_t(1.0 / 6.0)});
                E.sample([&](vec3d const& r) { return Ex(r, 0.0); });
                auto B = grid_like<bivec3d>(E);
                B.sample([&](vec3d const& r) { return Bx(r, 0.0); });
                maxwell_workspace3d work;
                auto source = [&](value_t t, grid_field<vec3d, 3>& J) {
                    J.sample([&](vec3d const& r) { return Jx(r, t); });
                };
                for (int s = 0; s < steps; ++s)
                    maxwell_step(E, B, dt, c, 4, work, source, value_t(s) * dt);
                return err(E, B, grid_like<vec3d>(E), grid_like<bivec3d>(E));
            }
            staggered_field<vec3d, 3> E({N, 6, 6},
                                        {h, value_t(1.0 / 6.0), value_t(1.0 / 6.0)});
            E.sample([&](vec3d const& r) { return Ex(r, 0.0); });
            auto B = grid_like<bivec3d>(E);
            B.sample([&](vec3d const& r) { return Bx(r, 0.0); });
            auto source = [&](value_t t, staggered_field<vec3d, 3>& J) {
                J.sample([&](vec3d const& r) { return Jx(r, t); });
            };
            int const order = (scheme == 2) ? 2 : 4;
            for (int s = 0; s < steps; ++s)
                maxwell_step(E, B, dt, c, order, scheme, source, value_t(s) * dt);
            return err(E, B, grid_like<vec3d>(E), grid_like<bivec3d>(E));
        };
        // measured 2026-12-13 at N = 16 / 32 / 64: collocated 2.3e-3 / 1.4e-4 / 9.1e-6
        // (orders 3.97, 3.99), leapfrog 8.0e-3 / 2.1e-3 / 5.0e-4 (1.96, 2.03), Yoshida
        // 7.8e-4 / 5.0e-5 / 3.2e-6 (3.98, 3.96)
        for (auto const& [scheme, expect, bound] :
             {std::tuple{0, 4.0, 5.0e-3}, std::tuple{2, 2.0, 2.0e-2},
              std::tuple{4, 4.0, 2.0e-3}}) {
            CAPTURE(scheme);
            value_t const e16 = run(16, scheme);
            CHECK(e16 < value_t(bound)); // a truncation error: the same bound in float
            if constexpr (value_t_is_double) {
                value_t const e32 = run(32, scheme);
                CHECK(std::abs(std::log2(e16 / e32) - expect) < 0.25);
            }
        }
    }

    TEST_CASE("ega3d: Maxwell's equations on a grid -- the time step is bounded by the "
              "stability limit, in 2D and 3D")
    {
        // A step is stable while c dt sqrt(sum_a (K / h_a)^2) <= Lambda: K the spatial
        // scheme's largest wavenumber (the central scheme's inside the band, the
        // staggered one's at theta = pi, the sum of its absolute weights), Lambda the
        // integrator's interval on the imaginary axis (RK4 2 sqrt 2, the leapfrog 2,
        // Yoshida 1.5734). maxwell_max_dt returns that dt, a step at it is taken and one
        // above it refused; noise stepped at 0.98 of it stays bounded, which a limit set
        // too high would not.
        using B3 = grid_boundary;
        value_t const c = 1.0;
        // K and Lambda computed independently (the sampled k~ h, the trace of the
        // composite step matrix), and the staggered K's closed form against sampling
        double const k_c2 = 1.0, k_c4 = 1.372221979803, k_c6 = 1.585978396241;
        double const k_s2 = 2.0, k_s4 = 7.0 / 3.0;
        double const l_rk4 = 2.0 * std::sqrt(2.0), l_lf = 2.0, l_yo = 1.573401947435;
        for (int p : {2, 4, 6, 8}) {
            CAPTURE(p);
            CHECK(hd::ga::detail::maxwell_wavenumber_bound(p, true) ==
                  doctest::Approx(
                      hd::ga::detail::max_modified_wavenumber(staggered_scheme(1, p)))
                      .epsilon(1.0e-12));
        }
        CHECK(hd::ga::detail::maxwell_stability_interval(4) ==
              doctest::Approx(l_yo).epsilon(1.0e-11));
        value_t const h = 0.1;
        struct Case {
            int kind, order, time_order;
            double K, lambda;
        };
        Case const cases[] = {{0, 2, 0, k_c2, l_rk4}, {0, 4, 0, k_c4, l_rk4},
                              {0, 6, 0, k_c6, l_rk4}, {1, 2, 2, k_s2, l_lf},
                              {1, 4, 2, k_s4, l_lf},  {1, 2, 4, k_s2, l_yo},
                              {1, 4, 4, k_s4, l_yo}};
        std::uint64_t seed = 2026121401u;
        auto draw = [&seed] {
            seed = seed * 6364136223846793005u + 1442695040888963407u;
            return value_t(double(seed >> 11) * 0x1.0p-53 * 2.0 - 1.0);
        };
        auto bounded = [&](auto& E, auto& B, auto&& step) {
            value_t const W0 = maxwell_energy(E, B, c);
            for (int n = 0; n < 400; ++n)
                step();
            return maxwell_energy(E, B, c) < value_t(10.0) * W0;
        };
        for (auto const& k : cases) {
            CAPTURE(k.kind);
            CAPTURE(k.order);
            CAPTURE(k.time_order);
            // equal spacings: Lambda h / (K sqrt(D) c)
            grid_field<vec3d, 3> E3({8, 8, 8}, {h, h, h});
            staggered_field<vec3d, 3> S3({8, 8, 8}, {h, h, h});
            value_t const dt3 = (k.kind == 0)
                                    ? maxwell_max_dt(E3, c, k.order)
                                    : maxwell_max_dt(S3, c, k.order, k.time_order);
            CHECK(double(dt3) ==
                  doctest::Approx(k.lambda * h / (k.K * std::sqrt(3.0) * c))
                      .epsilon(per_precision(1e-9, 2e-6)));
            grid_field<vec2d, 2> E2({16, 16}, {h, h});
            staggered_field<vec2d, 2> S2({16, 16}, {h, h});
            value_t const dt2 = (k.kind == 0)
                                    ? maxwell_max_dt(E2, c, k.order)
                                    : maxwell_max_dt(S2, c, k.order, k.time_order);
            CHECK(double(dt2) ==
                  doctest::Approx(k.lambda * h / (k.K * std::sqrt(2.0) * c))
                      .epsilon(per_precision(1e-9, 2e-6)));
            // unequal spacings: sqrt(sum_a (K / h_a)^2)
            grid_field<vec3d, 3> U({8, 8, 8}, {0.1, 0.2, 0.05});
            staggered_field<vec3d, 3> SU({8, 8, 8}, {0.1, 0.2, 0.05});
            double const ku = k.K * std::sqrt(100.0 + 25.0 + 400.0);
            CHECK(
                double((k.kind == 0) ? maxwell_max_dt(U, c, k.order)
                                     : maxwell_max_dt(SU, c, k.order, k.time_order)) ==
                doctest::Approx(k.lambda / (ku * c)).epsilon(per_precision(1e-9, 2e-6)));
            // a step at the limit is taken, one above it refused before it writes
            // anything; noise at 0.98 of it stays bounded
            if (k.kind == 0) {
                for (auto& v : E3.values())
                    v = vec3d{draw(), draw(), draw()};
                auto Bf3 = grid_like<bivec3d>(E3);
                for (auto& v : Bf3.values())
                    v = bivec3d{draw(), draw(), draw()};
                auto const e0 = E3.values();
                CHECK_THROWS_AS(maxwell_step(E3, Bf3, value_t(1.001) * dt3, c, k.order),
                                std::invalid_argument);
                CHECK(E3.values() == e0);
                CHECK_NOTHROW(maxwell_step(E3, Bf3, dt3, c, k.order));
                maxwell_workspace3d w3;
                CHECK(bounded(E3, Bf3, [&] {
                    maxwell_step(E3, Bf3, value_t(0.98) * dt3, c, k.order, w3);
                }));
                for (auto& v : E2.values())
                    v = vec2d{draw(), draw()};
                auto Bf2 = grid_like<pscalar2d>(E2);
                for (auto& v : Bf2.values())
                    v = pscalar2d{draw()};
                CHECK_THROWS_AS(maxwell_step(E2, Bf2, value_t(1.001) * dt2, c, k.order),
                                std::invalid_argument);
                maxwell_workspace2d w2;
                CHECK(bounded(E2, Bf2, [&] {
                    maxwell_step(E2, Bf2, value_t(0.98) * dt2, c, k.order, w2);
                }));
            }
            else {
                for (auto& v : S3.values())
                    v = vec3d{draw(), draw(), draw()};
                auto T3 = grid_like<bivec3d>(S3);
                for (auto& v : T3.values())
                    v = bivec3d{draw(), draw(), draw()};
                auto const s0 = S3.values();
                CHECK_THROWS_AS(
                    maxwell_step(S3, T3, value_t(1.001) * dt3, c, k.order, k.time_order),
                    std::invalid_argument);
                CHECK(S3.values() == s0);
                CHECK_NOTHROW(maxwell_step(S3, T3, dt3, c, k.order, k.time_order));
                CHECK(bounded(S3, T3, [&] {
                    maxwell_step(S3, T3, value_t(0.98) * dt3, c, k.order, k.time_order);
                }));
                for (auto& v : S2.values())
                    v = vec2d{draw(), draw()};
                auto T2 = grid_like<pscalar2d>(S2);
                for (auto& v : T2.values())
                    v = pscalar2d{draw()};
                CHECK_THROWS_AS(
                    maxwell_step(S2, T2, value_t(1.001) * dt2, c, k.order, k.time_order),
                    std::invalid_argument);
                CHECK(bounded(S2, T2, [&] {
                    maxwell_step(S2, T2, value_t(0.98) * dt2, c, k.order, k.time_order);
                }));
            }
        }
        // the message names the limit and where to get it
        grid_field<vec3d, 3> E({8, 8, 8}, {h, h, h}, {},
                               {B3::periodic, B3::conducting, B3::periodic});
        auto B = grid_like<bivec3d>(E);
        CHECK_THROWS_WITH_AS(maxwell_step(E, B, value_t(2.0) * maxwell_max_dt(E, c), c),
                             doctest::Contains("exceeds the stability limit"),
                             std::invalid_argument);
    }

    TEST_CASE(
        "ega3d: Maxwell's equations on a grid -- a bounded axis is refused, in 2D and 3D")
    {
        // An open (bounded) axis ends in one-sided differences, which make both steps
        // unstable: a pulse that reaches the end grows without bound above order 2, after
        // the same physical time at every dt, and at order 2 it gains energy too. So the
        // steps refuse an open axis -- at every order, on both placements, with and
        // without a source -- before they write anything; maxwell_energy still takes it.
        using B3 = grid_boundary;
        value_t const c = 1.0, dt = 0.01;
        char const* const msg3 = "maxwell_step: axis 2 is bounded (an open end), which "
                                 "the step cannot keep stable -- make it periodic or "
                                 "conducting";
        char const* const msg2 = "maxwell_step: axis 1 is bounded (an open end), which "
                                 "the step cannot keep stable -- make it periodic or "
                                 "conducting";
        auto Ef = [](vec3d const& r) {
            return vec3d{std::sin(r.y + r.z), std::cos(r.x), std::sin(r.x - r.y)};
        };
        auto Bf = [](vec3d const& r) {
            return bivec3d{std::cos(r.z), std::sin(r.x + r.y), std::cos(r.y)};
        };
        std::array<B3, 3> const open3{B3::periodic, B3::periodic, B3::bounded};
        for (int order : {2, 4, 6}) {
            CAPTURE(order);
            grid_field<vec3d, 3> E({10, 9, 11}, {0.1, 0.1, 0.1}, {}, open3);
            E.sample(Ef);
            auto B = grid_like<bivec3d>(E);
            B.sample(Bf);
            auto const e0 = E.values();
            auto const b0 = B.values();
            maxwell_workspace3d work;
            auto source = [](value_t, grid_field<vec3d, 3>& J) {
                J.sample([](vec3d const& r) { return vec3d{r.y, 0.0, 0.0}; });
            };
            CHECK_THROWS_WITH_AS(maxwell_step(E, B, dt, c, order), msg3,
                                 std::invalid_argument);
            CHECK_THROWS_WITH_AS(maxwell_step(E, B, dt, c, order, work), msg3,
                                 std::invalid_argument);
            CHECK_THROWS_WITH_AS(
                maxwell_step(E, B, dt, c, order, work, source, value_t(0.0)), msg3,
                std::invalid_argument);
            CHECK(E.values() == e0);
            CHECK(B.values() == b0);
            CHECK(maxwell_energy(E, B, c) > 0.0); // the energy takes an open axis
        }
        for (auto const& [order, time_order] : {std::pair{2, 2}, std::pair{4, 4}}) {
            CAPTURE(order);
            staggered_field<vec3d, 3> E({10, 9, 11}, {0.1, 0.1, 0.1}, {}, open3);
            E.sample(Ef);
            auto B = grid_like<bivec3d>(E);
            B.sample(Bf);
            auto const e0 = E.values();
            auto const b0 = B.values();
            auto source = [](value_t, staggered_field<vec3d, 3>& J) {
                J.sample([](vec3d const& r) { return vec3d{r.y, 0.0, 0.0}; });
            };
            CHECK_THROWS_WITH_AS(maxwell_step(E, B, dt, c, order, time_order), msg3,
                                 std::invalid_argument);
            CHECK_THROWS_WITH_AS(
                maxwell_step(E, B, dt, c, order, time_order, source, value_t(0.0)), msg3,
                std::invalid_argument);
            CHECK(E.values() == e0);
            CHECK(B.values() == b0);
            CHECK(maxwell_energy(E, B, c) > 0.0);
        }
        // the transverse electric field: the same rule, the same message
        std::array<B3, 2> const open2{B3::periodic, B3::bounded};
        grid_field<vec2d, 2> E2({10, 9}, {0.1, 0.1}, {}, open2);
        E2.sample([](vec2d const& r) { return vec2d{std::sin(r.y), std::cos(r.x)}; });
        auto B2 = grid_like<pscalar2d>(E2);
        B2.sample([](vec2d const& r) { return pscalar2d{std::cos(r.x + r.y)}; });
        CHECK_THROWS_WITH_AS(maxwell_step(E2, B2, dt, c, 4), msg2, std::invalid_argument);
        staggered_field<vec2d, 2> S2({10, 9}, {0.1, 0.1}, {}, open2);
        auto T2 = grid_like<pscalar2d>(S2);
        CHECK_THROWS_WITH_AS(maxwell_step(S2, T2, dt, c, 2, 2), msg2,
                             std::invalid_argument);
        // a periodic or conducting axis in its place is taken
        std::array<B3, 3> const walls3{B3::periodic, B3::periodic, B3::conducting};
        grid_field<vec3d, 3> W({10, 9, 11}, {0.1, 0.1, 0.1}, {}, walls3);
        W.sample(Ef);
        auto WB = grid_like<bivec3d>(W);
        WB.sample(Bf);
        CHECK_NOTHROW(maxwell_step(W, WB, dt, c, 4));
    }

    TEST_CASE("ega3d: Maxwell's equations on a grid -- conducting walls are the periodic "
              "scheme on the domain doubled by the image")
    {
        // A field between conducting walls (x and z; y periodic) continues past a wall as
        // its image, -R(f): a component keeps its sign across the wall if its blade spans
        // the wall's axis, and changes it if not. So a step on the walled grid must give,
        // on its nodes, what a step on the PERIODIC grid of twice the length gives for
        // the field extended by that image -- built here with the test's own index
        // arithmetic, not the library's. Both placements, every order, a source too; and
        // the wall condition e_a ^ f = 0 kept to the bit, the energy a quarter of the
        // doubled one.
        using B3 = grid_boundary;
        std::uint64_t seed = 2026121301u;
        auto draw = [&seed] {
            seed = seed * 6364136223846793005u + 1442695040888963407u;
            return value_t(double(seed >> 11) * 0x1.0p-53 * 2.0 - 1.0);
        };
        std::size_t const nx = 9, ny = 8, nz = 8;
        value_t const h = 0.1, c = 2.0, dt = 0.01;
        std::array<B3, 3> const walls{B3::conducting, B3::periodic, B3::conducting};
        // the doubled axes: 2 (n - 1) nodes, periodic
        std::array<std::size_t, 3> const nd{2 * (nx - 1), ny, 2 * (nz - 1)};
        std::array<std::ptrdiff_t, 3> const na{std::ptrdiff_t(nx), std::ptrdiff_t(ny),
                                               std::ptrdiff_t(nz)};
        // an entry of the doubled axis -> the walled grid's entry, and whether it lies in
        // the image; `half`: the component sits at the axis's half positions
        auto fold = [](std::ptrdiff_t i, std::ptrdiff_t n, bool half) {
            std::ptrdiff_t const P = 2 * (n - 1);
            if (!half) return (i <= n - 1) ? std::pair{i, false} : std::pair{P - i, true};
            return (i <= n - 2) ? std::pair{i, false} : std::pair{P - i - 1, true};
        };
        auto mirror_into = [&](auto const& A, auto& M, bool staggered) {
            using T = std::remove_cvref_t<decltype(A.values()[0])>;
            using G = hd::ga::detail::grid_blades<T>;
            for (std::size_t lin = 0; lin < M.size(); ++lin) {
                auto const idx = M.index_of(lin);
                T v{};
                for (std::size_t q = 0; q < G::axes.size(); ++q) {
                    unsigned const ax = G::axes[q];
                    auto ia = idx;
                    value_t sign = 1.0;
                    for (std::size_t a : {std::size_t(0), std::size_t(2)}) {
                        bool const half = staggered && ((ax >> a) & 1u);
                        auto const [ii, flipped] = fold(idx[a], na[a], half);
                        ia[a] = ii;
                        if (flipped && !((ax >> a) & 1u)) sign = -sign;
                    }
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
        // the wall condition: the components whose blade does not span a wall's axis
        auto on_walls = [](auto const& A) {
            using T = std::remove_cvref_t<decltype(A.values()[0])>;
            using G = hd::ga::detail::grid_blades<T>;
            value_t m = 0.0;
            for (std::size_t lin = 0; lin < A.size(); ++lin) {
                auto const idx = A.index_of(lin);
                for (std::size_t a : {std::size_t(0), std::size_t(2)}) {
                    if (idx[a] != 0 && idx[a] != std::ptrdiff_t(A.extent(a)) - 1)
                        continue;
                    for (std::size_t q = 0; q < G::axes.size(); ++q) {
                        if (((G::axes[q] >> a) & 1u) == 0u)
                            m = std::max(m, std::abs(G::get(A.values()[lin], q)));
                    }
                }
            }
            return m;
        };
        auto current = [](vec3d const& r, value_t t) {
            return vec3d{std::sin(value_t(3.0) * r.y + t),
                         std::cos(r.x - value_t(2.0) * t), std::sin(r.z) * std::cos(r.y)};
        };

        // ---- the operators: each on the walled grid as on the doubled one, for any
        // field (the image is defined whether or not the wall condition holds)
        {
            value_t ops = 0.0;
            grid_field<vec3d, 3> g({nx, ny, nz}, {h, h, h}, {}, walls);
            g.sample([&](vec3d const&) { return vec3d{draw(), draw(), draw()}; });
            auto gb = grid_like<bivec3d>(g);
            gb.sample([&](vec3d const&) { return bivec3d{draw(), draw(), draw()}; });
            grid_field<vec3d, 3> gm(nd, {h, h, h});
            auto gbm = grid_like<bivec3d>(gm);
            mirror_into(g, gm, false);
            mirror_into(gb, gbm, false);
            for (std::size_t a = 0; a < 3; ++a) {
                for (int d : {1, 2}) {
                    for (int order : {2, 4}) {
                        ops = std::max(
                            {ops,
                             worst_on_A(grid_derivative(g, a, d, order),
                                        grid_derivative(gm, a, d, order), false),
                             worst_on_A(grid_derivative(gb, a, d, order),
                                        grid_derivative(gbm, a, d, order), false)});
                    }
                }
            }
            staggered_field<vec3d, 3> sE({nx, ny, nz}, {h, h, h}, {}, walls);
            sE.sample([&](vec3d const&) { return vec3d{draw(), draw(), draw()}; });
            auto sB = grid_like<bivec3d>(sE);
            sB.sample([&](vec3d const&) { return bivec3d{draw(), draw(), draw()}; });
            staggered_field<vec3d, 3> sEm(nd, {h, h, h});
            auto sBm = grid_like<bivec3d>(sEm);
            mirror_into(sE, sEm, true);
            mirror_into(sB, sBm, true);
            for (int order : {2, 4}) {
                ops = std::max(
                    {ops, worst_on_A(nabla_wdg(sE, order), nabla_wdg(sEm, order), true),
                     worst_on_A(nabla_contract(sE, order), nabla_contract(sEm, order),
                                true),
                     worst_on_A(nabla_wdg(sB, order), nabla_wdg(sBm, order), true),
                     worst_on_A(nabla_contract(sB, order), nabla_contract(sBm, order),
                                true),
                     worst_on_A(to_nodes(sE, order), to_nodes(sEm, order), false),
                     worst_on_A(to_nodes(sB, order), to_nodes(sBm, order), false),
                     worst_on_A(to_staggered(g, order), to_staggered(gm, order), true)});
            }
            CHECK(ops < scaled_tol(1.0e-13)); // measured 2026-12-13: 2.5e-16
            // a full multivector has no blades to take the image's signs from
            grid_field<mvec3d, 3> mv({nx, ny, nz}, {h, h, h}, {}, walls);
            CHECK_THROWS_AS((void)grid_derivative(mv, 0, 1, 2), std::invalid_argument);
            CHECK_THROWS_AS((void)nabla(mv, 2), std::invalid_argument);
            CHECK_NOTHROW((void)grid_derivative(mv, 1, 1, 2)); // along the periodic axis
        }

        // ---- the step sets the wall condition itself: from a field that violates it,
        // the walls are exact zeros after one step
        {
            grid_field<vec3d, 3> E({nx, ny, nz}, {h, h, h}, {}, walls);
            E.sample([&](vec3d const&) { return vec3d{draw(), draw(), draw()}; });
            auto B = grid_like<bivec3d>(E);
            B.sample([&](vec3d const&) { return bivec3d{draw(), draw(), draw()}; });
            CHECK(on_walls(E) > 0.1);
            maxwell_step(E, B, dt, c, 4);
            CHECK(on_walls(E) == 0.0);
            CHECK(on_walls(B) == 0.0);
            staggered_field<vec3d, 3> sE({nx, ny, nz}, {h, h, h}, {}, walls);
            sE.sample([&](vec3d const&) { return vec3d{draw(), draw(), draw()}; });
            auto sB = grid_like<bivec3d>(sE);
            sB.sample([&](vec3d const&) { return bivec3d{draw(), draw(), draw()}; });
            CHECK(on_walls(sE) > 0.1);
            maxwell_step(sE, sB, dt, c, 2, 2);
            CHECK(on_walls(sE) == 0.0);
            CHECK(on_walls(sB) == 0.0);
        }

        // ---- the walls are set after a source's first values: a source the step
        // refuses (it changes its field's grid) leaves a field that violates the wall
        // condition untouched, on both placements
        {
            grid_field<vec3d, 3> E({nx, ny, nz}, {h, h, h}, {}, walls);
            E.sample([&](vec3d const&) { return vec3d{draw(), draw(), draw()}; });
            auto B = grid_like<bivec3d>(E);
            B.sample([&](vec3d const&) { return bivec3d{draw(), draw(), draw()}; });
            auto const e0 = E.values();
            auto const b0 = B.values();
            auto resize = [](value_t, grid_field<vec3d, 3>& J) {
                J = grid_field<vec3d, 3>({5, 5, 5}, {1.0, 1.0, 1.0});
            };
            maxwell_workspace3d work;
            CHECK(on_walls(E) > 0.1);
            CHECK_THROWS_AS(maxwell_step(E, B, dt, c, 4, work, resize, value_t(0.0)),
                            std::invalid_argument);
            CHECK(E.values() == e0);
            CHECK(B.values() == b0);
            staggered_field<vec3d, 3> sE({nx, ny, nz}, {h, h, h}, {}, walls);
            sE.sample([&](vec3d const&) { return vec3d{draw(), draw(), draw()}; });
            auto sB = grid_like<bivec3d>(sE);
            sB.sample([&](vec3d const&) { return bivec3d{draw(), draw(), draw()}; });
            auto const es0 = sE.values();
            auto const bs0 = sB.values();
            auto sresize = [](value_t, staggered_field<vec3d, 3>& J) {
                J = staggered_field<vec3d, 3>({5, 5, 5}, {1.0, 1.0, 1.0});
            };
            CHECK(on_walls(sE) > 0.1);
            CHECK_THROWS_AS(maxwell_step(sE, sB, dt, c, 2, 2, sresize, value_t(0.0)),
                            std::invalid_argument);
            CHECK(sE.values() == es0);
            CHECK(sB.values() == bs0);
        }

        // ---- what lies off the grid is never read: a staggered component half a
        // spacing past a wall's last node is not part of the field. Filled with garbage
        // there, the operators give the same results to the bit -- zero off the grid --
        // and a step the same held entries
        {
            auto worst_all = [](auto const& A, auto const& M) {
                using T = std::remove_cvref_t<decltype(A.values()[0])>;
                using G = hd::ga::detail::grid_blades<T>;
                value_t d = 0.0;
                for (std::size_t lin = 0; lin < A.size(); ++lin) {
                    for (std::size_t q = 0; q < G::axes.size(); ++q) {
                        d = std::max(d, std::abs(G::get(A.values()[lin], q) -
                                                 G::get(M.values()[lin], q)));
                    }
                }
                return d;
            };
            auto spoil = [](auto& A) {
                using T = std::remove_cvref_t<decltype(A.values()[0])>;
                using G = hd::ga::detail::grid_blades<T>;
                std::size_t count = 0;
                for (std::size_t lin = 0; lin < A.size(); ++lin) {
                    for (std::size_t q = 0; q < G::axes.size(); ++q) {
                        if (A.holds(A.index_of(lin), G::axes[q])) continue;
                        G::set(A.values()[lin], q, value_t(1.0e3));
                        ++count;
                    }
                }
                return count;
            };
            staggered_field<vec3d, 3> sE({nx, ny, nz}, {h, h, h}, {}, walls);
            sE.sample([&](vec3d const&) { return vec3d{draw(), draw(), draw()}; });
            auto sB = grid_like<bivec3d>(sE);
            sB.sample([&](vec3d const&) { return bivec3d{draw(), draw(), draw()}; });
            auto gE = sE;
            auto gB = sB;
            CHECK(spoil(gE) > 0);
            CHECK(spoil(gB) > 0);
            for (int order : {2, 4}) {
                CAPTURE(order);
                CHECK(worst_all(nabla_wdg(gE, order), nabla_wdg(sE, order)) == 0.0);
                CHECK(worst_all(nabla_contract(gE, order), nabla_contract(sE, order)) ==
                      0.0);
                CHECK(worst_all(nabla_wdg(gB, order), nabla_wdg(sB, order)) == 0.0);
                CHECK(worst_all(nabla_contract(gB, order), nabla_contract(sB, order)) ==
                      0.0);
            }
            maxwell_step(sE, sB, dt, c, 4, 4);
            maxwell_step(gE, gB, dt, c, 4, 4);
            CHECK(worst_on_A(gE, sE, true) == 0.0);
            CHECK(worst_on_A(gB, sB, true) == 0.0);
        }

        // ---- the nodes a conducting axis needs: its samples lie in the domain doubled
        // by the image, so it needs what that periodic axis needs, 2 (n - 1) >= order + 1
        // collocated, i.e. n >= order / 2 + 2 (a periodic axis order + 1), and 2 (n - 1)
        // >= order staggered
        for (int order : {2, 4, 6}) {
            CAPTURE(order);
            auto walled = [&](std::size_t n) {
                return grid_field<vec3d, 3>({n, ny, n}, {h, h, h}, {}, walls);
            };
            std::size_t const fit = std::size_t(order / 2 + 2);
            auto E = walled(fit);
            auto B = grid_like<bivec3d>(E);
            CHECK_NOTHROW(maxwell_step(E, B, dt, c, order));
            CHECK_NOTHROW((void)grid_derivative(E, 0, 1, order));
            CHECK_NOTHROW((void)grid_derivative(E, 2, 2, order));
            auto Es = walled(fit - 1);
            auto Bs = grid_like<bivec3d>(Es);
            CHECK_THROWS_AS(maxwell_step(Es, Bs, dt, c, order), std::invalid_argument);
            CHECK_THROWS_AS((void)grid_derivative(Es, 0, 1, order),
                            std::invalid_argument);
            CHECK_THROWS_AS((void)grid_derivative(Es, 2, 2, order),
                            std::invalid_argument);
            // a periodic axis of order nodes is refused, order + 1 taken
            grid_field<vec3d, 3> P({std::size_t(order), ny, nz}, {h, h, h});
            auto PB = grid_like<bivec3d>(P);
            CHECK_THROWS_AS(maxwell_step(P, PB, dt, c, order), std::invalid_argument);
            if (order >= 4) {
                auto stag = [&](std::size_t n) {
                    return staggered_field<vec3d, 3>({n, ny, n}, {h, h, h}, {}, walls);
                };
                std::size_t const sfit = std::size_t(order / 2 + 1);
                auto sE = stag(sfit);
                auto sB = grid_like<bivec3d>(sE);
                CHECK_NOTHROW(maxwell_step(sE, sB, dt, c, order, 2));
                auto sEs = stag(sfit - 1);
                auto sBs = grid_like<bivec3d>(sEs);
                CHECK_THROWS_AS(maxwell_step(sEs, sBs, dt, c, order, 2),
                                std::invalid_argument);
            }
        }

        // ---- collocated, RK4, orders 2 / 4 / 6, with and without a source
        for (int order : {2, 4, 6}) {
            for (bool sourced : {false, true}) {
                grid_field<vec3d, 3> E({nx, ny, nz}, {h, h, h}, {}, walls);
                E.sample([&](vec3d const&) { return vec3d{draw(), draw(), draw()}; });
                auto B = grid_like<bivec3d>(E);
                B.sample([&](vec3d const&) { return bivec3d{draw(), draw(), draw()}; });
                hd::ga::detail::maxwell_zero_walls(E); // the wall condition at the start
                hd::ga::detail::maxwell_zero_walls(B);
                grid_field<vec3d, 3> Em(nd, {h, h, h});
                auto Bm = grid_like<bivec3d>(Em);
                mirror_into(E, Em, false);
                mirror_into(B, Bm, false);
                // the source on the walled grid, and its image on the doubled one
                auto source = [&](value_t t, grid_field<vec3d, 3>& J) {
                    J.sample([&](vec3d const& r) { return current(r, t); });
                };
                auto source_m = [&](value_t t, grid_field<vec3d, 3>& J) {
                    auto JA = grid_like<vec3d>(E);
                    JA.sample([&](vec3d const& r) { return current(r, t); });
                    hd::ga::detail::maxwell_zero_walls(JA);
                    mirror_into(JA, J, false);
                };
                maxwell_workspace3d work, work_m;
                for (int n = 0; n < 6; ++n) {
                    value_t const t = value_t(n) * dt;
                    if (sourced) {
                        maxwell_step(E, B, dt, c, order, work, source, t);
                        maxwell_step(Em, Bm, dt, c, order, work_m, source_m, t);
                    }
                    else {
                        maxwell_step(E, B, dt, c, order, work);
                        maxwell_step(Em, Bm, dt, c, order, work_m);
                    }
                }
                CAPTURE(order);
                CAPTURE(sourced);
                // measured 2026-12-14: <= 2.3e-16 (fields), <= 3.1e-15 (energy)
                CHECK(worst_on_A(E, Em, false) < scaled_tol(1.0e-13));
                CHECK(worst_on_A(B, Bm, false) < scaled_tol(1.0e-13));
                CHECK(on_walls(E) == 0.0);
                CHECK(on_walls(B) == 0.0);
                value_t const W = maxwell_energy(E, B, c), Wm = maxwell_energy(Em, Bm, c);
                CHECK(std::abs(value_t(4.0) * W - Wm) < scaled_tol(1.0e-13) * Wm);
            }
        }

        // ---- staggered, the leapfrog and Yoshida's composition
        for (auto const& [order, time_order] : {std::pair{2, 2}, std::pair{4, 4}}) {
            staggered_field<vec3d, 3> E({nx, ny, nz}, {h, h, h}, {}, walls);
            E.sample([&](vec3d const&) { return vec3d{draw(), draw(), draw()}; });
            auto B = grid_like<bivec3d>(E);
            B.sample([&](vec3d const&) { return bivec3d{draw(), draw(), draw()}; });
            hd::ga::detail::maxwell_zero_walls(E);
            hd::ga::detail::maxwell_zero_walls(B);
            staggered_field<vec3d, 3> Em(nd, {h, h, h});
            auto Bm = grid_like<bivec3d>(Em);
            mirror_into(E, Em, true);
            mirror_into(B, Bm, true);
            for (int n = 0; n < 6; ++n) {
                maxwell_step(E, B, dt, c, order, time_order);
                maxwell_step(Em, Bm, dt, c, order, time_order);
            }
            CAPTURE(order);
            // measured 2026-12-14: <= 7.3e-16 (fields), <= 7.9e-16 (energy)
            CHECK(worst_on_A(E, Em, true) < scaled_tol(1.0e-13));
            CHECK(worst_on_A(B, Bm, true) < scaled_tol(1.0e-13));
            CHECK(on_walls(E) == 0.0);
            CHECK(on_walls(B) == 0.0);
            value_t const W = maxwell_energy(E, B, c), Wm = maxwell_energy(Em, Bm, c);
            CHECK(std::abs(value_t(4.0) * W - Wm) < scaled_tol(1.0e-13) * Wm);
        }
    }

    TEST_CASE("ega3d calculus: a product with a basis vector is a signed permutation")
    {
        // The grid operators sum e_i ^ d and the lower grade of e_i * d over the axes,
        // and apply each as the signed permutation of components it is, read off the
        // library's own products at compile time (detail::add_basis_product): no
        // multiplication, nothing for a zero. Pinned on every type a staggered field
        // holds and every axis against the products themselves, two tables against the
        // algebra written out, and on an infinite component, where the product's
        // multiplications by e_i's zeros give NaN (0 * inf) and the permutation does not.
        using namespace hd::ga::detail;
        auto exact = [](auto const& a, auto const& b) {
            using G = grid_blades<std::remove_cvref_t<decltype(a)>>;
            bool eq = true;
            for (std::size_t k = 0; k < G::axes.size(); ++k)
                eq = eq && (G::get(a, k) == G::get(b, k));
            return eq;
        };
        auto one = [&](auto ax, auto const& acc0, auto const& d, auto op) {
            using Op = decltype(op);
            constexpr std::size_t A = decltype(ax)::value;
            auto acc = acc0;
            add_basis_product<A, Op>(acc, d);
            return exact(acc, acc0 + op(ax, d));
        };
        auto all_axes = [&](auto const& acc0, auto const& d, auto op) {
            return one(std::integral_constant<std::size_t, 0>{}, acc0, d, op) &&
                   one(std::integral_constant<std::size_t, 1>{}, acc0, d, op) &&
                   one(std::integral_constant<std::size_t, 2>{}, acc0, d, op);
        };
        scalar3d const s{0.7};
        vec3d const v{0.3, -1.1, 2.5};
        bivec3d const b{-0.6, 1.9, 0.45};
        pscalar3d const p{-1.3};
        CHECK(all_axes(vec3d{0.2, 0.4, -0.8}, s, ega3d_basis_wdg{}));
        CHECK(all_axes(bivec3d{0.2, 0.4, -0.8}, v, ega3d_basis_wdg{}));
        CHECK(all_axes(pscalar3d{0.9}, b, ega3d_basis_wdg{}));
        CHECK(all_axes(scalar3d{0.9}, v, ega3d_basis_lower{}));
        CHECK(all_axes(vec3d{0.2, 0.4, -0.8}, b, ega3d_basis_lower{}));
        CHECK(all_axes(bivec3d{0.2, 0.4, -0.8}, p, ega3d_basis_lower{}));

        // rows the result's blades (e23, e31, e12), columns the argument's: e1 ^ e2 =
        // e12, e1 ^ e3 = -e31; e2 * e23 = e3, e2 * e12 = -e1
        constexpr auto mw = basis_product_table<bivec3d, vec3d, 0, ega3d_basis_wdg>();
        CHECK(mw ==
              std::array<std::array<int, 3>, 3>{{{0, 0, 0}, {0, 0, -1}, {0, 1, 0}}});
        constexpr auto ml = basis_product_table<vec3d, bivec3d, 1, ega3d_basis_lower>();
        CHECK(ml ==
              std::array<std::array<int, 3>, 3>{{{0, 0, -1}, {0, 0, 0}, {1, 0, 0}}});

        value_t const inf = std::numeric_limits<value_t>::infinity();
        vec3d const d{inf, 1.0, 2.0};
        CHECK(std::isnan(wdg(e1_3d, d).y));
        bivec3d acc{};
        add_basis_product<0, ega3d_basis_wdg>(acc, d);
        CHECK(exact(acc, bivec3d{0.0, -2.0, 1.0}));
    }

    // The step in space of ga_docu.pdf, "Curvilinear coordinates and the Green's function
    // in space"; the planar steps are the cases "ega2d calculus: polar example 1" to "6"
    // in ga_ega2d_test.hpp, and -tc='*polar example*' runs all seven.
    TEST_CASE("ega3d calculus: polar example 7 - an outlook to 3D")
    {
        fmt::println("ega3d calculus: polar example 7 - an outlook to 3D");

        value_t const fd_tol = per_precision(1.0e-6, 1.0e-3);
        value_t const tol = scaled_tol(1.0e-14);

        // (a) the spherical unit frame is the fixed frame turned by a rotor field,
        //
        //     u_i = R e_i rev(R),   R = R_phi R_theta,
        //
        // R_theta turning e3 toward e1 by theta, R_phi turning about e3 by phi. Along a
        // coordinate q the unit frame changes by a commutator with the rate bivector of
        // ga_docu.pdf, "Motion" (Omega_w = -2 Mdot rev(M), Xdot = cmt(X,
        // Omega_w)), q in place of the time,
        //
        //     d_q u = cmt(u, W_q),   W_q = -2 (d_q R) rev(R),
        //
        // W_phi = e12 and W_theta = R_phi e31 rev(R_phi), each the plane of the turn in
        // its sense; the coordinate frame (e_r = u_3, e_theta = r u_1, e_phi = r
        // sin(theta) u_2) adds the derivatives of its scale factors
        value_t const th = value_t(50.0 * pi / 180.0), ph = value_t(20.0 * pi / 180.0);
        auto rotor = [](value_t t, value_t p) {
            return mvec3d_e(get_rotor(e12_3d, p) * get_rotor(e31_3d, t));
        };
        auto frame = [&](value_t t, value_t p, vec3d const& e) {
            return rotate(e, rotor(t, p));
        };
        // the unit frame: e_r = R e3 rev(R), theta-hat = R e1 rev(R), phi-hat = R e2
        // rev(R)
        CHECK(is_close(frame(th, ph, e3_3d),
                       vec3d{std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph),
                             std::cos(th)}));
        value_t const h = per_precision(1.0e-5, 1.0e-2);
        value_t const fd = per_precision(1.0e-9, 1.0e-3);
        bivec3d const W_phi = e12_3d;
        bivec3d const W_theta = rotate(e31_3d, get_rotor(e12_3d, ph));
        for (vec3d const& e : {e1_3d, e2_3d, e3_3d}) {
            vec3d const u = frame(th, ph, e);
            vec3d const du_th = (frame(th + h, ph, e) - frame(th - h, ph, e)) / (2 * h);
            vec3d const du_ph = (frame(th, ph + h, e) - frame(th, ph - h, e)) / (2 * h);
            CHECK(nrm(du_th - cmt(u, W_theta)) < fd);
            CHECK(nrm(du_ph - cmt(u, W_phi)) < fd);
        }

        // (b) the planar example in any plane: a uniform source s and vorticity w in a
        // tube of radius a = 1 whose cross-section lies in the plane of the unit
        // bivector B. With P_B(x) the projection of x onto that plane,
        //
        //     v = P_B(x) J / 2 inside,   v = a^2 P_B(x)^{-1} J / 2 outside,   J = s + w
        //     B,
        //
        // solves nabla v = J inside and 0 outside -- the formula of the plane with e12
        // replaced by B. The vorticity is w B, in the plane B; the classical curl is its
        // dual, w times the axis of the tube.
        bivec3d const B = bivec3d{1.0, 2.0, 2.0} / value_t(3.0);
        mvec3d_e const J{scalar3d(1.0), value_t(2.0) * B};
        auto tube = [&](vec3d const& x) {
            vec3d const p = project_onto(x, B);
            if (value_t(nrm_sq(p)) <= value_t(1.0)) return gr1(value_t(0.5) * p * J);
            return gr1(value_t(0.5) * inv(p) * J);
        };
        vec3d const axis = dual(B);
        for (vec3d const& x : {vec3d{0.2, -0.3, 0.1}, vec3d{1.5, 0.4, -0.9}}) {
            auto const N = nabla(tube, x);
            bool const inside = value_t(nrm_sq(project_onto(x, B))) <= value_t(1.0);
            value_t const s_exp = inside ? value_t(1.0) : value_t(0.0);
            bivec3d const w_exp = inside ? bivec3d(value_t(2.0) * B) : bivec3d{};
            CHECK(std::abs(value_t(gr0(N)) - s_exp) < fd_tol);
            CHECK(nrm(gr2(N) - w_exp) < fd_tol);
            CHECK(nrm(gr3(N)) < fd_tol);
            // the field does not change along the axis
            CHECK(nrm(tube(x + value_t(0.7) * axis) - tube(x)) < tol);
            fmt::println("    tube, x = {}: nabla v = {:.6f} + {} (2 B = {})", x,
                         double(value_t(gr0(N))), gr2(N), value_t(2.0) * B);
        }
        // the classical curl from the Cartesian components, by central differences and
        // independent of dual(): w times the axis inside the tube
        {
            vec3d const x{0.2, -0.3, 0.1};
            auto dv = [&](vec3d const& e) {
                return vec3d((tube(x + h * e) - tube(x - h * e)) / (2 * h));
            };
            vec3d const d1 = dv(e1_3d), d2 = dv(e2_3d), d3 = dv(e3_3d);
            vec3d const curl{d2.z - d3.y, d3.x - d1.z, d1.y - d2.x};
            CHECK(nrm(curl - value_t(2.0) * axis) < fd_tol);
        }

        // (c) the 3D Green's function from a uniform ball, nabla v = s for r <= a = 1:
        // v = x s / 3 inside and v = S x / (4 pi |x|^3) outside, S = 4 pi a^3 s / 3 the
        // total source, i.e. the kernel G3 = x / (4 pi |x|^3) = x^{-1} / (4 pi |x|)
        auto ball = [](vec3d const& x) {
            value_t const r = nrm(x);
            if (r <= value_t(1.0)) return vec3d(x / value_t(3.0));
            return vec3d(inv(x) / (value_t(3.0) * r));
        };
        for (vec3d const& x : {vec3d{0.3, 0.2, -0.4}, vec3d{1.1, -0.8, 0.9}}) {
            auto const N = nabla(ball, x);
            value_t const s_exp = (nrm(x) <= value_t(1.0)) ? value_t(1.0) : value_t(0.0);
            CHECK(std::abs(value_t(gr0(N)) - s_exp) < fd_tol);
            CHECK(nrm(gr2(N)) < fd_tol);
            fmt::println("    ball, x = {}: nabla v = {:.6f} + {}", x,
                         double(value_t(gr0(N))), gr2(N));
        }
        vec3d const xo{1.1, -0.8, 0.9};
        value_t const S = value_t(4.0 * pi / 3.0);
        CHECK(is_close(ball(xo), vec3d(S * inv(xo) / (value_t(4.0 * pi) * nrm(xo)))));
    }


    TEST_CASE("ega3d calculus: the second derivatives and the product rules with the "
              "contraction")
    {
        fmt::println("ega3d calculus: the second derivatives and the product rules with "
                     "the contraction");
        using namespace polynomial_fields;

        // ga_docu.pdf, "Identities", in the form printed there. The case "Jancewicz P28
        // product rules" checks them on the graded parts of the geometric product; here
        // they stand with the library's right contraction and dot product. With A, B
        // vector fields, C a bivector field and (A . nabla) = sum_i A_i d_i,
        //
        //     nabla . (C >> A) = -(nabla_^ A) . C - A . (nabla_>> C)
        //     nabla_^ (A . B)  = (A . nabla) B + (B . nabla) A
        //                          - (nabla_^ A) >> B - (nabla_^ B) >> A
        //     nabla_>> (A ^ B) = B (nabla . A) - A (nabla . B)
        //                          + (A . nabla) B - (B . nabla) A
        //     nabla_>> (A ^ C) = (nabla . A) C + (A . nabla) C - A ^ (nabla_>> C)
        //                          - cmt(C, nabla_^ A) - sum_i e^i ^ (C >> d_i A)
        //
        // nabla_>> is nabla_contract(), on a vector field nabla . A; nabla_^ nabla_wdg().
        vec3d const x0{0.7, -0.4, 0.5};
        value_t const h = coarse;
        double const tol = scaled_tol(1.0e-13);
        std::array<vec3d, 3> const e{e1_3d, e2_3d, e3_3d};

        draws draw{0x3d01u};
        {
            std::vector<cubic<3>> c;
            for (int i = 0; i < 8; ++i)
                c.emplace_back(draw);
            auto at = [&](std::size_t i, vec3d const& r) {
                return c[i]({r.x, r.y, r.z});
            };
            auto phi = [&](vec3d const& r) { return scalar3d(at(0, r)); };
            auto V = [&](vec3d const& r) { return vec3d{at(1, r), at(2, r), at(3, r)}; };
            auto F = [&](vec3d const& r) {
                return bivec3d{at(4, r), at(5, r), at(6, r)};
            };
            auto P = [&](vec3d const& r) { return pscalar3d(at(7, r)); };

            // twice the outer and twice the inner derivative, at every grade that has
            // them
            auto outer_twice = [&](auto const& f) {
                return nabla_wdg<4>([&](vec3d const& r) { return nabla_wdg<4>(f, r, h); },
                                    x0, h);
            };
            auto inner_twice = [&](auto const& f) {
                return nabla_contract<4>(
                    [&](vec3d const& r) { return nabla_contract<4>(f, r, h); }, x0, h);
            };
            CHECK(nrm(outer_twice(phi)) < tol); // measured at most 9e-16
            CHECK(nrm(outer_twice(V)) < tol);
            CHECK(nrm(inner_twice(F)) < tol);
            CHECK(nrm(inner_twice(P)) < tol);
            CHECK(nrm(nabla_wdg<4>(V, x0, h)) > value_t(0.1));
            CHECK(nrm(nabla_contract<4>(F, x0, h)) > value_t(0.1));
            // so J = nabla v for a vector field v only if nabla_^ <J>_2 = 0, a condition
            // that a bivector field in general does not meet
            CHECK(nrm(nabla_wdg<4>(F, x0, h)) > value_t(0.1));
        }

        std::vector<polynomial<3>> p;
        for (int i = 0; i < 9; ++i)
            p.emplace_back(draw);
        auto at = [&](std::size_t i, vec3d const& r) { return p[i]({r.x, r.y, r.z}); };
        auto A = [&](vec3d const& r) { return vec3d{at(0, r), at(1, r), at(2, r)}; };
        auto B = [&](vec3d const& r) { return vec3d{at(3, r), at(4, r), at(5, r)}; };
        auto C = [&](vec3d const& r) { return bivec3d{at(6, r), at(7, r), at(8, r)}; };
        auto partial = [&](auto const& f, std::size_t i) {
            return d1([&](value_t s) { return f(x0 + s * e[i]); });
        };
        auto along = [&](vec3d const& a, auto const& f) {
            return a.x * partial(f, 0) + a.y * partial(f, 1) + a.z * partial(f, 2);
        };
        vec3d const a = A(x0), b = B(x0);
        bivec3d const c = C(x0);
        value_t const div_A = value_t(nabla_contract<4>(A, x0, h));
        value_t const div_B = value_t(nabla_contract<4>(B, x0, h));
        bivec3d const wdg_A = nabla_wdg<4>(A, x0, h), wdg_B = nabla_wdg<4>(B, x0, h);
        vec3d const div_C = nabla_contract<4>(C, x0, h);
        {
            double const left = double(value_t(
                nabla_contract<4>([&](vec3d const& r) { return C(r) >> A(r); }, x0, h)));
            double const first = double(value_t(dot(wdg_A, c)));
            double const second = double(value_t(dot(a, div_C)));
            CHECK(std::abs(left - (-first - second)) < tol);
            CHECK(std::abs(left - (first - second)) > 0.1); // the sign of the first term
        }
        {
            vec3d const left =
                nabla_wdg<4>([&](vec3d const& r) { return dot(A(r), B(r)); }, x0, h);
            vec3d const both = along(a, B) + along(b, A);
            CHECK(gap(left, both - (wdg_A >> b) - (wdg_B >> a)) < tol);
            CHECK(gap(left, both + (wdg_A >> b) + (wdg_B >> a)) > 0.1);
        }
        {
            vec3d const left =
                nabla_contract<4>([&](vec3d const& r) { return wdg(A(r), B(r)); }, x0, h);
            vec3d const outer = div_A * b - div_B * a;
            CHECK(gap(left, outer + along(a, B) - along(b, A)) < tol);
            CHECK(gap(left, outer - along(a, B) + along(b, A)) > 0.1);
        }
        {
            bivec3d const left =
                nabla_contract<4>([&](vec3d const& r) { return wdg(A(r), C(r)); }, x0, h);
            bivec3d sum{};
            for (std::size_t i = 0; i < 3; ++i)
                sum = sum + wdg(e[i], c >> partial(A, i));
            bivec3d const rest = div_A * c + along(a, C) - wdg(a, div_C) - sum;
            CHECK(gap(left, rest - cmt(c, wdg_A)) < tol);
            CHECK(gap(left, rest + cmt(c, wdg_A)) > 0.1);
        }
    }

    TEST_CASE(
        "ega3d calculus: the reflection of a field in a plane, and the image past a "
        "conducting wall")
    {
        fmt::println(
            "ega3d calculus: the reflection of a field in a plane, and the image "
            "past a conducting wall");
        using namespace polynomial_fields;

        // ga_docu.pdf, "Fields on a grid": the reflection in the plane with the unit
        // normal a, on a grade-k part
        //
        //     R(A_k) = (-1)^k a A_k a,
        //
        // changes the sign of a blade that contains a and keeps every other; it preserves
        // the geometric product; and the reflected field g(x) = R(f(xm)), xm the mirror
        // point of x, has nabla g(x) = R((nabla f)(xm)). The image past a conductor is
        // its negative, f(xm) = -R(f(x)), so a ^ f = 0 on the wall.
        double const tol = scaled_tol(1.0e-13);
        auto R = [](vec3d const& a, mvec3d const& M) {
            return mvec3d(mvec3d(a) * gr_inv(M) * mvec3d(a));
        };

        // the sign of every blade for a wall normal to e1, exactly
        for (auto const& kept :
             {mvec3d(scalar3d(1.0)), mvec3d(e2_3d), mvec3d(e3_3d), mvec3d(e23_3d)}) {
            CHECK(R(e1_3d, kept) == kept);
        }
        for (auto const& changed :
             {mvec3d(e1_3d), mvec3d(e31_3d), mvec3d(e12_3d), mvec3d(I_3d)}) {
            CHECK(R(e1_3d, changed) == -changed);
        }

        draws draw{0x3d02u};
        auto drawn = [&draw] {
            value_t c[8];
            for (value_t& u : c)
                u = draw();
            return mvec3d(scalar3d(c[0]), vec3d{c[1], c[2], c[3]},
                          bivec3d{c[4], c[5], c[6]}, pscalar3d(c[7]));
        };
        vec3d const a = normalize(vec3d{0.3, -0.8, 0.5}); // a wall in general position
        mvec3d const U = drawn(), V = drawn();
        CHECK(gap(R(a, U * V), R(a, U) * R(a, V)) < tol); // measured 6e-16
        CHECK(gap(R(a, U * V), R(a, V) * R(a, U)) > 0.1);

        std::vector<cubic<3>> c;
        for (int i = 0; i < 8; ++i)
            c.emplace_back(draw);
        auto f = [&](vec3d const& r) {
            auto at = [&](std::size_t i) { return c[i]({r.x, r.y, r.z}); };
            return mvec3d(scalar3d(at(0)), vec3d{at(1), at(2), at(3)},
                          bivec3d{at(4), at(5), at(6)}, pscalar3d(at(7)));
        };
        auto mirrored = [&](vec3d const& r) {
            return vec3d(r - value_t(2.0) * value_t(dot(a, r)) * a);
        };
        auto g = [&](vec3d const& r) { return R(a, f(mirrored(r))); };
        vec3d const x0{0.7, -0.4, 0.5};
        mvec3d const at_mirror = nabla<4>(f, mirrored(x0), coarse);
        CHECK(gap(nabla<4>(g, x0, coarse), R(a, at_mirror)) < tol); // measured 4e-15
        CHECK(gap(nabla<4>(g, x0, coarse), at_mirror) > 0.1);

        // a value that is its own image, f = -R(f), has no part on the blades without a
        mvec3d const on_wall = value_t(0.5) * (V - R(a, V));
        CHECK(gap(on_wall, value_t(-1.0) * R(a, on_wall)) < tol);
        CHECK(nrm(wdg(mvec3d(a), on_wall)) < tol);
        CHECK(nrm(wdg(mvec3d(a), V)) > value_t(0.1));
        // of E and dual(b): no tangential E, no normal b
        CHECK(nrm(wdg(a, gr1(on_wall))) < tol);
        CHECK(std::abs(value_t(dot(a, dual(gr2(on_wall))))) < tol);
        CHECK(nrm(gr1(on_wall)) > value_t(0.1));
        CHECK(nrm(gr2(on_wall)) > value_t(0.1));
    }

    TEST_CASE("ega3d calculus: the wave operator as two first-order factors")
    {
        fmt::println("ega3d calculus: the wave operator as two first-order factors");
        using namespace polynomial_fields;

        // ga_docu.pdf, "The spacetime derivative": for a constant speed u
        //
        //     (d_t / u + nabla)(d_t / u - nabla) = d_t^2 / u^2 - laplacian
        //
        // on a field of every grade that solves no equation, at u = 2.5: the two factors
        // in either order, and the four terms, of which the two in the middle cancel.
        value_t const u = 2.5, t0 = 0.3;
        vec3d const x0{0.7, -0.4, 0.5};
        double const tol = scaled_tol(1.0e-12);

        draws draw{0x3d03u};
        std::vector<cubic<4>> c;
        for (int i = 0; i < 8; ++i)
            c.emplace_back(draw);
        auto X = [&](vec3d const& r, value_t t) {
            auto at = [&](std::size_t i) { return c[i]({r.x, r.y, r.z, t}); };
            return mvec3d(scalar3d(at(0)), vec3d{at(1), at(2), at(3)},
                          bivec3d{at(4), at(5), at(6)}, pscalar3d(at(7)));
        };
        auto dt = [](auto const& f) {
            return [&f](vec3d const& r, value_t t) {
                return mvec3d(d1([&](value_t k) { return f(r, t + k); }));
            };
        };
        auto del = [](auto const& f) {
            return [&f](vec3d const& r, value_t t) {
                return nabla<4>([&](vec3d const& y) { return f(y, t); }, r, coarse);
            };
        };
        auto factor = [&](value_t sign, auto const& f) {
            return [&f, &dt, &del, sign, u](vec3d const& r, value_t t) {
                return mvec3d(dt(f)(r, t) / u + sign * del(f)(r, t));
            };
        };
        auto const minus = factor(-1.0, X), plus = factor(1.0, X);
        mvec3d const left = factor(1.0, minus)(x0, t0);
        mvec3d const other_order = factor(-1.0, plus)(x0, t0);
        mvec3d const squared = factor(1.0, plus)(x0, t0);

        // the right-hand side by second differences, without a product of the algebra
        mvec3d const tt = d2([&](value_t k) { return X(x0, t0 + k); });
        mvec3d lap{};
        for (vec3d const& e : {e1_3d, e2_3d, e3_3d})
            lap = lap + d2([&](value_t k) { return X(x0 + k * e, t0); });
        mvec3d const wave = tt / (u * u) - lap;
        CHECK(gap(left, wave) < tol); // measured 4e-14
        CHECK(gap(other_order, wave) < tol);
        CHECK(gap(squared, wave) > 0.1); // the same sign in both factors

        auto const dX = dt(X);
        auto const nX = del(X);
        mvec3d const dt_nabla = dt(nX)(x0, t0), nabla_dt = del(dX)(x0, t0);
        mvec3d const nabla_nabla = del(nX)(x0, t0);
        CHECK(gap(dt_nabla, nabla_dt) < tol);
        CHECK(nrm(dt_nabla) > value_t(0.1));
        CHECK(gap(left, tt / (u * u) - dt_nabla / u + nabla_dt / u - nabla_nabla) < tol);
    }

    TEST_CASE(
        "ega3d calculus: Maxwell's four laws are the four grades of one equation, in "
        "SI form")
    {
        fmt::println("ega3d calculus: Maxwell's four laws are the four grades of one "
                     "equation, in SI form");
        using namespace polynomial_fields;

        // ga_docu.pdf, "The spacetime derivative": with f = E/c + dual(b)
        //
        //     (d_t / c + nabla) f = mu0 (c rho - J) + 0 + 0
        //
        // On fields E and b of space and time that obey no law, the four grades of the
        // left side are the four classical expressions (mu0 eps0 = 1/c^2), here at c = 2:
        //
        //     grade 0   div E / c                       = mu0 c rho      Gauss
        //     grade 1   d_t E / c^2 - curl b            = -mu0 J         Ampere-Maxwell
        //     grade 2   dual(curl E + d_t b) / c        = 0              Faraday
        //     grade 3   (div b) I                       = 0              no poles
        //
        value_t const c0 = 2.0, t0 = 0.3;
        vec3d const x0{0.7, -0.4, 0.5};
        double const tol = scaled_tol(1.0e-13);
        std::array<vec3d, 3> const e{e1_3d, e2_3d, e3_3d};

        draws draw{0x3d04u};
        std::vector<cubic<4>> c;
        for (int i = 0; i < 6; ++i)
            c.emplace_back(draw);
        auto at = [&](std::size_t i, vec3d const& r, value_t t) {
            return c[i]({r.x, r.y, r.z, t});
        };
        auto E = [&](vec3d const& r, value_t t) {
            return vec3d{at(0, r, t), at(1, r, t), at(2, r, t)};
        };
        auto b = [&](vec3d const& r, value_t t) {
            return vec3d{at(3, r, t), at(4, r, t), at(5, r, t)};
        };
        auto f = [&](vec3d const& r, value_t t) {
            return mvec3d(E(r, t) / c0) + mvec3d(dual(b(r, t)));
        };
        auto left = [&](vec3d const& r, value_t t) {
            return mvec3d(d1([&](value_t k) { return f(r, t + k); }) / c0 +
                          nabla<4>([&](vec3d const& y) { return f(y, t); }, r, coarse));
        };
        // the classical side from the components alone
        auto jacobian = [&](auto const& v) {
            std::array<vec3d, 3> d;
            for (std::size_t i = 0; i < 3; ++i)
                d[i] = d1([&](value_t k) { return v(x0 + k * e[i], t0); });
            return d;
        };
        auto div = [](std::array<vec3d, 3> const& d) { return d[0].x + d[1].y + d[2].z; };
        auto curl = [](std::array<vec3d, 3> const& d) {
            return vec3d{d[1].z - d[2].y, d[2].x - d[0].z, d[0].y - d[1].x};
        };
        auto const dE = jacobian(E), db = jacobian(b);
        vec3d const E_t = d1([&](value_t k) { return E(x0, t0 + k); });
        vec3d const b_t = d1([&](value_t k) { return b(x0, t0 + k); });

        mvec3d const L = left(x0, t0);
        CHECK(std::abs(value_t(gr0(L)) - div(dE) / c0) < tol); // measured at most 1e-15
        CHECK(gap(gr1(L), E_t / (c0 * c0) - curl(db)) < tol);
        CHECK(gap(gr2(L), dual((curl(dE) + b_t) / c0)) < tol);
        CHECK(gap(gr3(L), div(db) * I_3d) < tol);
        // every term counts: the curls and the time derivatives are of size 1
        CHECK(nrm(E_t) / (c0 * c0) > value_t(0.1));
        CHECK(nrm(b_t) / c0 > value_t(0.1));
        CHECK(nrm(curl(dE)) > value_t(0.1));
        CHECK(nrm(curl(db)) > value_t(0.1));

        // the other factor applied to both sides: a wave equation for f
        mvec3d const wave =
            d1([&](value_t k) { return left(x0, t0 + k); }) / c0 -
            nabla<4>([&](vec3d const& y) { return left(y, t0); }, x0, coarse);
        mvec3d box = d2([&](value_t k) { return f(x0, t0 + k); }) / (c0 * c0);
        for (vec3d const& n : e)
            box = box - d2([&](value_t k) { return f(x0 + k * n, t0); });
        CHECK(gap(wave, box) < scaled_tol(1.0e-12)); // measured 4e-14
        CHECK(nrm(box) > value_t(0.1));
    }

    TEST_CASE("ega3d calculus: the integral theorem's surface terms in classical form")
    {
        fmt::println("ega3d calculus: the integral theorem's surface terms in classical "
                     "form");
        using polynomial_fields::gap;

        // ga_docu.pdf, "The integral theorem and the Green's function": the integrand
        // n A = n . A + n ^ A of the surface integral, whose bivector part is the dual of
        // the classical n x A, and the same with the normal on the right
        double const tol = scaled_tol(1.0e-15);
        vec3d const n = normalize(vec3d{0.4, 0.7, -0.2}), a{0.3, -1.1, 0.8};
        bivec3d const B{0.9, 0.2, -0.5};
        auto cross = [](vec3d const& u, vec3d const& v) {
            return vec3d{u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z,
                         u.x * v.y - u.y * v.x};
        };
        CHECK(gap(wdg(n, a), dual(cross(n, a))) <= tol);
        CHECK(gap(n * a, mvec3d_e(dot(n, a), wdg(n, a))) <= tol);
        CHECK(gap(a * n, mvec3d_e(dot(n, a), -wdg(n, a))) <= tol);
        // on grades one and two the normal on the right is the Clifford conjugate
        mvec3d const X = mvec3d(a) + mvec3d(B), N = mvec3d(n);
        CHECK(gap(X * N, conj(N * X)) <= tol);
        CHECK(gap(X * N, N * X) > 0.1);
        // the area element as a bivector, dA = dual(n) |dA|: E ^ dA = (E . n) I |dA|
        CHECK(gap(wdg(a, dual(n)), value_t(dot(a, n)) * I_3d) <= tol);

        // the curl theorem in its classical form on a box of the grid: the field is of
        // degree 2, on which the rules and the differences of order 4 are exact.
        // V = (y^2, z^2 + x, x y): curl V = (x - 2 z, -y, 1 - 2 y)
        using GB = grid_boundary;
        grid_field<vec3d, 3> V({7, 6, 8}, {0.25, 0.25, 0.125}, {0.5, -0.25, 0.0},
                               {GB::bounded, GB::bounded, GB::bounded});
        V.sample(
            [](vec3d const& r) { return vec3d{r.y * r.y, r.z * r.z + r.x, r.x * r.y}; });
        auto curl = grid_like<vec3d>(V);
        curl.sample([](vec3d const& r) {
            return vec3d{r.x - value_t(2.0) * r.z, -r.y,
                         value_t(1.0) - value_t(2.0) * r.y};
        });
        grid_field<vec3d, 3>::index const lo{1, 0, 2}, hi{6, 4, 7};
        vec3d const surface = dual(gr2(grid_surface_integral(V, lo, hi, 4)));
        vec3d const volume = grid_integral(curl, lo, hi, 4);
        CHECK(gap(surface, volume) < scaled_tol(1.0e-13));
        CHECK(nrm(volume) > value_t(0.1));
    }

    TEST_CASE("ega3d calculus: the rates of the spherical frame from their definition")
    {
        fmt::println("ega3d calculus: the rates of the spherical frame from their "
                     "definition");
        using polynomial_fields::d1;
        using polynomial_fields::gap;

        // ga_docu.pdf, "Curvilinear coordinates and the Green's function in space": the
        // rotor R = R_phi R_theta turns the unit frame u_i = R e_i rev(R), and
        //
        //     d_q u = cmt(u, W_q),   W_q = -2 (d_q R) rev(R):
        //     W_phi = e12,  W_theta = R_phi e31 rev(R_phi),  W_r = 0
        //
        // with the rates taken from the rotor's own derivative here. The classical form
        // is d_q u = w_q x u about the axis w_q = dual(W_q).
        value_t const r = 1.7, th = 0.9, ph = 0.5;
        value_t const h = per_precision(1.0e-3, 5.0e-2);
        double const tol = per_precision(1.0e-11, 1.0e-4); // measured 3e-13
        auto rotor = [](value_t t, value_t p) {
            return mvec3d_e(get_rotor(e12_3d, p) * get_rotor(e31_3d, t));
        };
        mvec3d_e const R = rotor(th, ph);
        auto rate = [&](auto const& along) {
            return mvec3d_e(value_t(-2.0) * (d1(along, h) * rev(R)));
        };
        mvec3d_e const W_th = rate([&](value_t k) { return rotor(th + k, ph); });
        mvec3d_e const W_ph = rate([&](value_t k) { return rotor(th, ph + k); });
        CHECK(gap(W_th, mvec3d_e(rotate(e31_3d, get_rotor(e12_3d, ph)))) < tol);
        CHECK(gap(W_ph, mvec3d_e(e12_3d)) < tol);
        CHECK(gap(W_th, mvec3d_e(e31_3d)) > 0.1);
        CHECK(gap(dual(gr2(W_ph)), e3_3d) < tol);

        auto cross = [](vec3d const& u, vec3d const& v) {
            return vec3d{u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z,
                         u.x * v.y - u.y * v.x};
        };
        for (vec3d const& e : {e1_3d, e2_3d, e3_3d}) {
            vec3d const u = rotate(e, R);
            vec3d const u_th =
                d1([&](value_t k) { return rotate(e, rotor(th + k, ph)); }, h);
            vec3d const u_ph =
                d1([&](value_t k) { return rotate(e, rotor(th, ph + k)); }, h);
            CHECK(gap(u_th, cmt(u, gr2(W_th))) < tol);
            CHECK(gap(u_ph, cmt(u, gr2(W_ph))) < tol);
            CHECK(gap(u_th, cross(dual(gr2(W_th)), u)) < tol);
            CHECK(gap(u_ph, cross(dual(gr2(W_ph)), u)) < tol);
        }

        // the coordinate frame, the derivatives of the position: e_r = u_3, e_theta = r
        // u_1, e_phi = r sin(theta) u_2, and the two of its derivatives that come from
        // the scale factors alone
        auto place = [&](value_t rr, value_t t, value_t p) {
            return vec3d(rr * rotate(e3_3d, rotor(t, p)));
        };
        auto e_th = [&](value_t rr, value_t t) {
            return vec3d(rr * rotate(e1_3d, rotor(t, ph)));
        };
        auto e_ph = [&](value_t rr, value_t t) {
            return vec3d(rr * std::sin(t) * rotate(e2_3d, rotor(t, ph)));
        };
        CHECK(gap(d1([&](value_t k) { return place(r, th + k, ph); }, h), e_th(r, th)) <
              tol);
        CHECK(gap(d1([&](value_t k) { return place(r, th, ph + k); }, h), e_ph(r, th)) <
              tol);
        CHECK(gap(d1([&](value_t k) { return e_th(r + k, th); }, h), e_th(r, th) / r) <
              tol);
        CHECK(gap(d1([&](value_t k) { return e_ph(r, th + k); }, h),
                  (std::cos(th) / std::sin(th)) * e_ph(r, th)) < tol);

        // the gradient of phi = x^2 y + z^2 from its derivatives along r, theta and phi:
        // with the reciprocal of the coordinate frame it is the gradient, with the unit
        // frame, which is its own reciprocal, it is not
        auto phi = [](vec3d const& x) { return x.x * x.x * x.y + x.z * x.z; };
        vec3d const x = place(r, th, ph);
        vec3d const grad{value_t(2.0) * x.x * x.y, x.x * x.x, value_t(2.0) * x.z};
        value_t const d_r = d1([&](value_t k) { return phi(place(r + k, th, ph)); }, h);
        value_t const d_th = d1([&](value_t k) { return phi(place(r, th + k, ph)); }, h);
        value_t const d_ph = d1([&](value_t k) { return phi(place(r, th, ph + k)); }, h);
        vec3d const u1 = rotate(e1_3d, R), u2 = rotate(e2_3d, R), u3 = rotate(e3_3d, R);
        CHECK(gap(grad, d_r * u3 + d_th * inv(e_th(r, th)) + d_ph * inv(e_ph(r, th))) <
              per_precision(1.0e-10, 1.0e-3));
        CHECK(gap(grad, d_r * u3 + d_th * u1 + d_ph * u2) > 0.1);
    }

    TEST_CASE("ega3d calculus: the split of nabla in a frame that changes from point to "
              "point")
    {
        fmt::println("ega3d calculus: the split of nabla in a frame that changes from "
                     "point to point");
        using polynomial_fields::d1;
        using polynomial_fields::gap;

        // ga_docu.pdf, "Inner and outer derivative": the split
        //
        //     nabla_>> X = sum_i (d_i X) >> b^i,    nabla_^ X = sum_i b^i ^ (d_i X)
        //
        // holds in every frame of coordinates, here the spherical one, with the
        // reciprocal vectors b^i of the point and d_i X the derivative of the whole field
        // along the coordinate q^i, basis vectors included. The fields of every grade are
        // given by their components on the frame; the library differentiates them along
        // the fixed Cartesian basis.
        using coordinates = std::array<value_t, 3>; // r, theta, phi
        auto frame = [](coordinates const& q) {
            value_t const r = q[0], st = std::sin(q[1]), ct = std::cos(q[1]);
            value_t const sp = std::sin(q[2]), cp = std::cos(q[2]);
            return std::array<vec3d, 3>{vec3d{st * cp, st * sp, ct},
                                        r * vec3d{ct * cp, ct * sp, -st},
                                        r * st * vec3d{-sp, cp, 0.0}};
        };
        auto chart = [](vec3d const& x) {
            value_t const r = nrm(x);
            return coordinates{r, std::acos(x.z / r), std::atan2(x.y, x.x)};
        };
        // each field takes its components at q and its basis vectors at p
        auto phi = [](coordinates const& q, coordinates const&) {
            return scalar3d(q[0] * q[0] * std::cos(q[1]) + q[2]);
        };
        auto A = [&](coordinates const& q, coordinates const& p) {
            auto const b = frame(p);
            return vec3d(q[0] * q[1] * b[0] + std::sin(q[2]) * b[1] + q[0] * q[2] * b[2]);
        };
        auto B = [&](coordinates const& q, coordinates const& p) {
            auto const b = frame(p);
            return bivec3d(q[1] * wdg(b[1], b[2]) + q[0] * q[2] * wdg(b[2], b[0]) +
                           std::cos(q[1]) * wdg(b[0], b[1]));
        };
        auto T = [&](coordinates const& q, coordinates const& p) {
            auto const b = frame(p);
            return pscalar3d((q[1] + q[2]) * wdg(wdg(b[0], b[1]), b[2]));
        };

        coordinates const q0{1.3, 0.9, 0.5};
        auto const b0 = frame(q0);
        auto const rec = reciprocal_frame(b0[0], b0[1], b0[2]);
        vec3d const x0 = q0[0] * b0[0];
        value_t const h = per_precision(1.0e-3, 5.0e-2);
        // measured at most 1.5e-11 (float 1.4e-4)
        double const tol = per_precision(1.0e-9, 5.0e-3);

        // the two sums; with a frame that moves along, and held at the point
        auto d_i = [&](auto const& X, std::size_t i, bool moving) {
            return d1(
                [&](value_t k) {
                    coordinates q = q0;
                    q[i] += k;
                    return X(q, moving ? q : q0);
                },
                h);
        };
        auto inner = [&](auto const& X, bool moving) {
            return (d_i(X, 0, moving) >> rec[0]) + (d_i(X, 1, moving) >> rec[1]) +
                   (d_i(X, 2, moving) >> rec[2]);
        };
        auto outer = [&](auto const& X, bool moving) {
            return wdg(rec[0], d_i(X, 0, moving)) + wdg(rec[1], d_i(X, 1, moving)) +
                   wdg(rec[2], d_i(X, 2, moving));
        };
        auto cartesian = [&](auto const& X) {
            return [&X, &chart](vec3d const& x) { return X(chart(x), chart(x)); };
        };
        auto const f = cartesian(phi);
        auto const a = cartesian(A);
        auto const b = cartesian(B);
        auto const t = cartesian(T);

        CHECK(gap(nabla_wdg<4>(f, x0), outer(phi, true)) < tol);
        CHECK(gap(nabla_contract<4>(a, x0), inner(A, true)) < tol);
        CHECK(gap(nabla_wdg<4>(a, x0), outer(A, true)) < tol);
        CHECK(gap(nabla_contract<4>(b, x0), inner(B, true)) < tol);
        CHECK(gap(nabla_wdg<4>(b, x0), outer(B, true)) < tol);
        CHECK(gap(nabla_contract<4>(t, x0), inner(T, true)) < tol);
        // without the derivatives of the basis vectors
        CHECK(gap(nabla_contract<4>(a, x0), inner(A, false)) > 0.1);
        CHECK(gap(nabla_wdg<4>(a, x0), outer(A, false)) > 0.1);
        CHECK(gap(nabla_contract<4>(b, x0), inner(B, false)) > 0.1);
        CHECK(gap(nabla_wdg<4>(b, x0), outer(B, false)) > 0.1);
        CHECK(gap(nabla_contract<4>(t, x0), inner(T, false)) > 0.1);
    }

    TEST_CASE(
        "ega3d calculus: a ball of uniform vorticity has no vector field of its own")
    {
        fmt::println("ega3d calculus: a ball of uniform vorticity has no vector field of "
                     "its own");
        using polynomial_fields::gap;

        // ga_docu.pdf, "Curvilinear coordinates and the Green's function in space": the
        // superposition of the kernel G3(x) = x / (4 pi |x|^3) with a uniform density J
        // over a ball of radius r0 is, outside, G3(x) J times the volume. For a vorticity
        // J = w0 B that is a vector and the trivector
        //
        //     4/3 pi r0^3 w0 G3(x) ^ B,
        //
        // zero only in the plane of B through the center: nabla_^ <J>_2 is not zero at
        // the ball's surface, and no vector field has this J. The integral is taken by
        // Gauss's rule in r and cos(theta) and the trapezoid rule in phi
        value_t const r0 = 0.8, w0 = 1.4;
        bivec3d const B = normalize(bivec3d{0.2, -0.5, 0.7});
        auto kernel = [](vec3d const& y) {
            value_t const d = nrm(y);
            return vec3d(y / (value_t(4.0 * pi) * d * d * d));
        };
        auto superposed = [&](vec3d const& x) {
            auto const& gl = hd::ga::detail::gauss_legendre12();
            int const N = 48;
            mvec3d_u sum{};
            for (std::size_t i = 0; i < gl.x.size(); ++i) {
                value_t const r = value_t(0.5) * r0 * (value_t(1.0) + gl.x[i]);
                for (std::size_t j = 0; j < gl.x.size(); ++j) {
                    value_t const c = gl.x[j], s = std::sqrt(value_t(1.0) - c * c);
                    vec3d ring{};
                    for (int k = 0; k < N; ++k) {
                        value_t const p = value_t(2.0 * pi * k / N);
                        ring = ring +
                               kernel(x - r * vec3d{s * std::cos(p), s * std::sin(p), c});
                    }
                    value_t const w = value_t(0.5) * r0 * gl.w[i] * gl.w[j] * r * r *
                                      value_t(2.0 * pi / N);
                    sum = sum + w * (ring * (w0 * B));
                }
            }
            return sum;
        };
        value_t const volume = value_t(4.0 * pi / 3.0) * r0 * r0 * r0;
        double const tol = per_precision(1.0e-8, 1.0e-5);
        vec3d const x{1.3, 0.9, -0.6};
        mvec3d_u const v = superposed(x);
        CHECK(gap(gr1(v), volume * w0 * (B >> kernel(x))) < tol); // measured 1.2e-10
        CHECK(gap(gr3(v), volume * w0 * wdg(kernel(x), B)) < tol);
        CHECK(std::abs(value_t(gr3(v))) > value_t(0.01)); // -0.0341
        // in the plane of B the trivector is gone and the vector is not
        mvec3d_u const flat = superposed(project_onto(x, B));
        CHECK(std::abs(value_t(gr3(flat))) < tol);
        CHECK(nrm(gr1(flat)) > value_t(0.01));
    }

    TEST_CASE("ega3d calculus: the default step and the size of the position, in numbers")
    {
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the numbers are those of double");
            return;
        }
        fmt::println("ega3d calculus: the default step and the size of the position, in "
                     "numbers");

        // ga_docu.pdf, "Evaluating the derivative numerically": the default step grows
        // with |r|, and the gradient of sin x loses its digits with it; with the length 1
        // on which the field changes it keeps them. The document prints
        //
        //     x          0.37       1000.37    1e6 + 0.37
        //     default    1.2e-11    2.9e-6     0.93
        //     length 1              2.2e-10    1.5e-7
        //
        // The errors are partly rounding, so all but the two large ones are bounded, not
        // pinned.
        auto s = [](vec3d const& r) { return scalar3d(std::sin(r.x)); };
        auto error = [&](double x, auto... step) {
            vec3d const g = nabla_wdg(s, vec3d{value_t(x), 0.0, 0.0}, step...);
            return std::abs(double(g.x) - std::cos(x));
        };
        double const x2 = 1000.37, x3 = 1.0e6 + 0.37;
        CHECK(error(0.37) < 5.0e-11);
        CHECK(std::abs(error(x2) / 2.9e-6 - 1.0) < 0.02);
        CHECK(std::abs(error(x3) - 0.93) < 0.005);
        CHECK(error(x2, field_length(1.0)) < 1.0e-9);
        CHECK(error(x3, field_length(1.0)) < 5.0e-7);
        // the steps behind them
        auto const sc = central_scheme(1, 2);
        CHECK(std::abs(fd_step(sc, x3) / 8.7 - 1.0) < 0.01);
        CHECK(std::abs(fd_step(sc, x3, field_length(1.0)) / 8.7e-4 - 1.0) < 0.01);

        // a field the differences do not reproduce, each order at its own default step --
        // measured 1.5e-11, 1.8e-13, 2.1e-14
        auto B = [](vec3d const& r) {
            return vec3d{std::sin(r.x) * r.y, r.x * r.z, std::cos(r.z)};
        };
        vec3d const r0{0.37, -0.62, 0.81};
        double const div_B = std::cos(double(r0.x)) * r0.y - std::sin(double(r0.z));
        auto at_order = [&](int order) {
            return std::abs(double(value_t(gr0(nabla(B, r0, central_scheme(1, order))))) -
                            div_B);
        };
        CHECK(at_order(2) < 1.0e-10);
        CHECK(at_order(4) < 2.0e-12);
        CHECK(at_order(6) < 3.0e-13);
        // and the document's program: the field A = x (e1 + e2), reproduced to rounding
        auto A = [](vec3d const& r) { return vec3d{r.x, r.x, 0.0}; };
        CHECK(nrm(nabla(A, r0) - mvec3d(scalar3d(1.0), vec3d{}, e12_3d, pscalar3d(0.0))) <
              1.0e-10);
        CHECK(nrm(dual(nabla_wdg(A, r0)) - e3_3d) < 1.0e-10);
    }

    TEST_CASE("Vec3d: reciprocal_frame")
    {
        fmt::println("Vec3d: reciprocal_frame");

        auto a1 = vec3d{1.0, 0.0, 0.0};
        auto a2 = vec3d{1.0, 1.0, 0.0};
        auto a3 = vec3d{0.0, 1.0, 2.0}; // skewed
        auto r = reciprocal_frame(a1, a2, a3);
        vec3d const a[3] = {a1, a2, a3};
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                CHECK(std::abs(value_t(dot(r[i], a[j])) - (i == j ? 1.0 : 0.0)) < eps);
            }
        }
        // from the metric of the frame
        foundations::reciprocal_by_metric(
            std::array{a1, a2, a3}, r, scaled_tol(1.0e-14),
            [](auto const& u, auto const& v) { return value_t(dot(u, v)); });
        // orthonormal: the reciprocal frame is the frame itself
        auto ro = reciprocal_frame(e1_3d, e2_3d, e3_3d);
        CHECK(is_close(ro[0], e1_3d));
        CHECK(is_close(ro[1], e2_3d));
        CHECK(is_close(ro[2], e3_3d));
        // merely ORTHOGONAL: the shortcut a^i = inv(a_i) must agree
        auto b1 = 2.0 * e1_3d, b2 = 3.0 * e2_3d, b3 = 0.5 * e3_3d;
        auto rb = reciprocal_frame(b1, b2, b3);
        CHECK(is_close(rb[0], inv(b1)));
        CHECK(is_close(rb[1], inv(b2)));
        CHECK(is_close(rb[2], inv(b3)));
        CHECK(is_close(rb[0], b1 / value_t(dot(b1, b1))));
        // a degenerate frame is rejected explicitly, not left to produce infinities
        CHECK_THROWS_AS(reciprocal_frame(e1_3d, e2_3d, e1_3d + e2_3d),
                        std::invalid_argument);
    }

    TEST_CASE("MVec3d: +/- closure over every type pair")
    {
        fmt::println("MVec3d: +/- closure over every type pair");

        // Every pair of ega3d types must add and subtract, and the result must
        // equal the same sum carried out in the full multivector. The operators
        // themselves keep the NARROWEST type that holds the grade union; widening
        // here is only so one reference expression can check them all.

        auto const Scalar3d_ = scalar3d(2.0);
        auto const Vec3d_ = vec3d(3.0, -4.0, 5.0);
        auto const BiVec3d_ = bivec3d(-6.0, 7.0, 8.0);
        auto const PScalar3d_ = pscalar3d(-9.0);
        auto const MVec3d_E_ = mvec3d_e(scalar3d(1.5), bivec3d(2.5, -3.5, 4.5));
        auto const MVec3d_U_ = mvec3d_u(vec3d(-1.25, 2.25, -3.25), pscalar3d(6.75));
        auto const MVec3d_ = mvec3d(scalar3d(0.5), vec3d(1.0, 2.0, 3.0),
                                    bivec3d(4.0, 5.0, 6.0), pscalar3d(7.0));

        CHECK(mvec3d(Scalar3d_ + Scalar3d_) == mvec3d(Scalar3d_) + mvec3d(Scalar3d_));
        CHECK(mvec3d(Scalar3d_ - Scalar3d_) == mvec3d(Scalar3d_) - mvec3d(Scalar3d_));
        CHECK(mvec3d(Scalar3d_ + Vec3d_) == mvec3d(Scalar3d_) + mvec3d(Vec3d_));
        CHECK(mvec3d(Scalar3d_ - Vec3d_) == mvec3d(Scalar3d_) - mvec3d(Vec3d_));
        CHECK(mvec3d(Scalar3d_ + BiVec3d_) == mvec3d(Scalar3d_) + mvec3d(BiVec3d_));
        CHECK(mvec3d(Scalar3d_ - BiVec3d_) == mvec3d(Scalar3d_) - mvec3d(BiVec3d_));
        CHECK(mvec3d(Scalar3d_ + PScalar3d_) == mvec3d(Scalar3d_) + mvec3d(PScalar3d_));
        CHECK(mvec3d(Scalar3d_ - PScalar3d_) == mvec3d(Scalar3d_) - mvec3d(PScalar3d_));
        CHECK(mvec3d(Scalar3d_ + MVec3d_E_) == mvec3d(Scalar3d_) + mvec3d(MVec3d_E_));
        CHECK(mvec3d(Scalar3d_ - MVec3d_E_) == mvec3d(Scalar3d_) - mvec3d(MVec3d_E_));
        CHECK(mvec3d(Scalar3d_ + MVec3d_U_) == mvec3d(Scalar3d_) + mvec3d(MVec3d_U_));
        CHECK(mvec3d(Scalar3d_ - MVec3d_U_) == mvec3d(Scalar3d_) - mvec3d(MVec3d_U_));
        CHECK(mvec3d(Scalar3d_ + MVec3d_) == mvec3d(Scalar3d_) + mvec3d(MVec3d_));
        CHECK(mvec3d(Scalar3d_ - MVec3d_) == mvec3d(Scalar3d_) - mvec3d(MVec3d_));
        CHECK(mvec3d(Vec3d_ + Scalar3d_) == mvec3d(Vec3d_) + mvec3d(Scalar3d_));
        CHECK(mvec3d(Vec3d_ - Scalar3d_) == mvec3d(Vec3d_) - mvec3d(Scalar3d_));
        CHECK(mvec3d(Vec3d_ + Vec3d_) == mvec3d(Vec3d_) + mvec3d(Vec3d_));
        CHECK(mvec3d(Vec3d_ - Vec3d_) == mvec3d(Vec3d_) - mvec3d(Vec3d_));
        CHECK(mvec3d(Vec3d_ + BiVec3d_) == mvec3d(Vec3d_) + mvec3d(BiVec3d_));
        CHECK(mvec3d(Vec3d_ - BiVec3d_) == mvec3d(Vec3d_) - mvec3d(BiVec3d_));
        CHECK(mvec3d(Vec3d_ + PScalar3d_) == mvec3d(Vec3d_) + mvec3d(PScalar3d_));
        CHECK(mvec3d(Vec3d_ - PScalar3d_) == mvec3d(Vec3d_) - mvec3d(PScalar3d_));
        CHECK(mvec3d(Vec3d_ + MVec3d_E_) == mvec3d(Vec3d_) + mvec3d(MVec3d_E_));
        CHECK(mvec3d(Vec3d_ - MVec3d_E_) == mvec3d(Vec3d_) - mvec3d(MVec3d_E_));
        CHECK(mvec3d(Vec3d_ + MVec3d_U_) == mvec3d(Vec3d_) + mvec3d(MVec3d_U_));
        CHECK(mvec3d(Vec3d_ - MVec3d_U_) == mvec3d(Vec3d_) - mvec3d(MVec3d_U_));
        CHECK(mvec3d(Vec3d_ + MVec3d_) == mvec3d(Vec3d_) + mvec3d(MVec3d_));
        CHECK(mvec3d(Vec3d_ - MVec3d_) == mvec3d(Vec3d_) - mvec3d(MVec3d_));
        CHECK(mvec3d(BiVec3d_ + Scalar3d_) == mvec3d(BiVec3d_) + mvec3d(Scalar3d_));
        CHECK(mvec3d(BiVec3d_ - Scalar3d_) == mvec3d(BiVec3d_) - mvec3d(Scalar3d_));
        CHECK(mvec3d(BiVec3d_ + Vec3d_) == mvec3d(BiVec3d_) + mvec3d(Vec3d_));
        CHECK(mvec3d(BiVec3d_ - Vec3d_) == mvec3d(BiVec3d_) - mvec3d(Vec3d_));
        CHECK(mvec3d(BiVec3d_ + BiVec3d_) == mvec3d(BiVec3d_) + mvec3d(BiVec3d_));
        CHECK(mvec3d(BiVec3d_ - BiVec3d_) == mvec3d(BiVec3d_) - mvec3d(BiVec3d_));
        CHECK(mvec3d(BiVec3d_ + PScalar3d_) == mvec3d(BiVec3d_) + mvec3d(PScalar3d_));
        CHECK(mvec3d(BiVec3d_ - PScalar3d_) == mvec3d(BiVec3d_) - mvec3d(PScalar3d_));
        CHECK(mvec3d(BiVec3d_ + MVec3d_E_) == mvec3d(BiVec3d_) + mvec3d(MVec3d_E_));
        CHECK(mvec3d(BiVec3d_ - MVec3d_E_) == mvec3d(BiVec3d_) - mvec3d(MVec3d_E_));
        CHECK(mvec3d(BiVec3d_ + MVec3d_U_) == mvec3d(BiVec3d_) + mvec3d(MVec3d_U_));
        CHECK(mvec3d(BiVec3d_ - MVec3d_U_) == mvec3d(BiVec3d_) - mvec3d(MVec3d_U_));
        CHECK(mvec3d(BiVec3d_ + MVec3d_) == mvec3d(BiVec3d_) + mvec3d(MVec3d_));
        CHECK(mvec3d(BiVec3d_ - MVec3d_) == mvec3d(BiVec3d_) - mvec3d(MVec3d_));
        CHECK(mvec3d(PScalar3d_ + Scalar3d_) == mvec3d(PScalar3d_) + mvec3d(Scalar3d_));
        CHECK(mvec3d(PScalar3d_ - Scalar3d_) == mvec3d(PScalar3d_) - mvec3d(Scalar3d_));
        CHECK(mvec3d(PScalar3d_ + Vec3d_) == mvec3d(PScalar3d_) + mvec3d(Vec3d_));
        CHECK(mvec3d(PScalar3d_ - Vec3d_) == mvec3d(PScalar3d_) - mvec3d(Vec3d_));
        CHECK(mvec3d(PScalar3d_ + BiVec3d_) == mvec3d(PScalar3d_) + mvec3d(BiVec3d_));
        CHECK(mvec3d(PScalar3d_ - BiVec3d_) == mvec3d(PScalar3d_) - mvec3d(BiVec3d_));
        CHECK(mvec3d(PScalar3d_ + PScalar3d_) == mvec3d(PScalar3d_) + mvec3d(PScalar3d_));
        CHECK(mvec3d(PScalar3d_ - PScalar3d_) == mvec3d(PScalar3d_) - mvec3d(PScalar3d_));
        CHECK(mvec3d(PScalar3d_ + MVec3d_E_) == mvec3d(PScalar3d_) + mvec3d(MVec3d_E_));
        CHECK(mvec3d(PScalar3d_ - MVec3d_E_) == mvec3d(PScalar3d_) - mvec3d(MVec3d_E_));
        CHECK(mvec3d(PScalar3d_ + MVec3d_U_) == mvec3d(PScalar3d_) + mvec3d(MVec3d_U_));
        CHECK(mvec3d(PScalar3d_ - MVec3d_U_) == mvec3d(PScalar3d_) - mvec3d(MVec3d_U_));
        CHECK(mvec3d(PScalar3d_ + MVec3d_) == mvec3d(PScalar3d_) + mvec3d(MVec3d_));
        CHECK(mvec3d(PScalar3d_ - MVec3d_) == mvec3d(PScalar3d_) - mvec3d(MVec3d_));
        CHECK(mvec3d(MVec3d_E_ + Scalar3d_) == mvec3d(MVec3d_E_) + mvec3d(Scalar3d_));
        CHECK(mvec3d(MVec3d_E_ - Scalar3d_) == mvec3d(MVec3d_E_) - mvec3d(Scalar3d_));
        CHECK(mvec3d(MVec3d_E_ + Vec3d_) == mvec3d(MVec3d_E_) + mvec3d(Vec3d_));
        CHECK(mvec3d(MVec3d_E_ - Vec3d_) == mvec3d(MVec3d_E_) - mvec3d(Vec3d_));
        CHECK(mvec3d(MVec3d_E_ + BiVec3d_) == mvec3d(MVec3d_E_) + mvec3d(BiVec3d_));
        CHECK(mvec3d(MVec3d_E_ - BiVec3d_) == mvec3d(MVec3d_E_) - mvec3d(BiVec3d_));
        CHECK(mvec3d(MVec3d_E_ + PScalar3d_) == mvec3d(MVec3d_E_) + mvec3d(PScalar3d_));
        CHECK(mvec3d(MVec3d_E_ - PScalar3d_) == mvec3d(MVec3d_E_) - mvec3d(PScalar3d_));
        CHECK(mvec3d(MVec3d_E_ + MVec3d_E_) == mvec3d(MVec3d_E_) + mvec3d(MVec3d_E_));
        CHECK(mvec3d(MVec3d_E_ - MVec3d_E_) == mvec3d(MVec3d_E_) - mvec3d(MVec3d_E_));
        CHECK(mvec3d(MVec3d_E_ + MVec3d_U_) == mvec3d(MVec3d_E_) + mvec3d(MVec3d_U_));
        CHECK(mvec3d(MVec3d_E_ - MVec3d_U_) == mvec3d(MVec3d_E_) - mvec3d(MVec3d_U_));
        CHECK(mvec3d(MVec3d_E_ + MVec3d_) == mvec3d(MVec3d_E_) + mvec3d(MVec3d_));
        CHECK(mvec3d(MVec3d_E_ - MVec3d_) == mvec3d(MVec3d_E_) - mvec3d(MVec3d_));
        CHECK(mvec3d(MVec3d_U_ + Scalar3d_) == mvec3d(MVec3d_U_) + mvec3d(Scalar3d_));
        CHECK(mvec3d(MVec3d_U_ - Scalar3d_) == mvec3d(MVec3d_U_) - mvec3d(Scalar3d_));
        CHECK(mvec3d(MVec3d_U_ + Vec3d_) == mvec3d(MVec3d_U_) + mvec3d(Vec3d_));
        CHECK(mvec3d(MVec3d_U_ - Vec3d_) == mvec3d(MVec3d_U_) - mvec3d(Vec3d_));
        CHECK(mvec3d(MVec3d_U_ + BiVec3d_) == mvec3d(MVec3d_U_) + mvec3d(BiVec3d_));
        CHECK(mvec3d(MVec3d_U_ - BiVec3d_) == mvec3d(MVec3d_U_) - mvec3d(BiVec3d_));
        CHECK(mvec3d(MVec3d_U_ + PScalar3d_) == mvec3d(MVec3d_U_) + mvec3d(PScalar3d_));
        CHECK(mvec3d(MVec3d_U_ - PScalar3d_) == mvec3d(MVec3d_U_) - mvec3d(PScalar3d_));
        CHECK(mvec3d(MVec3d_U_ + MVec3d_E_) == mvec3d(MVec3d_U_) + mvec3d(MVec3d_E_));
        CHECK(mvec3d(MVec3d_U_ - MVec3d_E_) == mvec3d(MVec3d_U_) - mvec3d(MVec3d_E_));
        CHECK(mvec3d(MVec3d_U_ + MVec3d_U_) == mvec3d(MVec3d_U_) + mvec3d(MVec3d_U_));
        CHECK(mvec3d(MVec3d_U_ - MVec3d_U_) == mvec3d(MVec3d_U_) - mvec3d(MVec3d_U_));
        CHECK(mvec3d(MVec3d_U_ + MVec3d_) == mvec3d(MVec3d_U_) + mvec3d(MVec3d_));
        CHECK(mvec3d(MVec3d_U_ - MVec3d_) == mvec3d(MVec3d_U_) - mvec3d(MVec3d_));
        CHECK(mvec3d(MVec3d_ + Scalar3d_) == mvec3d(MVec3d_) + mvec3d(Scalar3d_));
        CHECK(mvec3d(MVec3d_ - Scalar3d_) == mvec3d(MVec3d_) - mvec3d(Scalar3d_));
        CHECK(mvec3d(MVec3d_ + Vec3d_) == mvec3d(MVec3d_) + mvec3d(Vec3d_));
        CHECK(mvec3d(MVec3d_ - Vec3d_) == mvec3d(MVec3d_) - mvec3d(Vec3d_));
        CHECK(mvec3d(MVec3d_ + BiVec3d_) == mvec3d(MVec3d_) + mvec3d(BiVec3d_));
        CHECK(mvec3d(MVec3d_ - BiVec3d_) == mvec3d(MVec3d_) - mvec3d(BiVec3d_));
        CHECK(mvec3d(MVec3d_ + PScalar3d_) == mvec3d(MVec3d_) + mvec3d(PScalar3d_));
        CHECK(mvec3d(MVec3d_ - PScalar3d_) == mvec3d(MVec3d_) - mvec3d(PScalar3d_));
        CHECK(mvec3d(MVec3d_ + MVec3d_E_) == mvec3d(MVec3d_) + mvec3d(MVec3d_E_));
        CHECK(mvec3d(MVec3d_ - MVec3d_E_) == mvec3d(MVec3d_) - mvec3d(MVec3d_E_));
        CHECK(mvec3d(MVec3d_ + MVec3d_U_) == mvec3d(MVec3d_) + mvec3d(MVec3d_U_));
        CHECK(mvec3d(MVec3d_ - MVec3d_U_) == mvec3d(MVec3d_) - mvec3d(MVec3d_U_));
        CHECK(mvec3d(MVec3d_ + MVec3d_) == mvec3d(MVec3d_) + mvec3d(MVec3d_));
        CHECK(mvec3d(MVec3d_ - MVec3d_) == mvec3d(MVec3d_) - mvec3d(MVec3d_));
    }

    ////////////////////////////////////////////////////////////////////////////////
    // projection / reflection contract, including the bivector-onto-bivector pair
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("ega3d: inverting a small object is not inverting a degenerate one")
    {
        fmt::println("ega3d: inverting a small object is not inverting a degenerate one");

        // The guard used to compare the divisor against an ABSOLUTE epsilon, so a vector
        // of magnitude 1e-9 was rejected although its inverse (7e7) is perfectly
        // representable: the same geometry in millimetres instead of metres failed. What
        // makes a blade non-invertible is degeneracy, not size, and in a Euclidean metric
        // the squared norm IS the sum of the squared coefficients -- so the only blade
        // without an inverse is the zero one.
        for (value_t s : {1.0, 1.0e-4, 1.0e-8, 1.0e-9, 1.0e-12}) {
            auto const v = vec3d{1 * s, 2 * s, 3 * s};
            auto const B = bivec3d{1 * s, 2 * s, 3 * s};
            INFO("scale = ", s);
            CHECK(std::abs(value_t(gr0(v * inv(v))) - 1.0) < eps); // v * inv(v) == 1
            CHECK(is_close(gr2(v * inv(v)), bivec3d{}));           // and nothing else
            CHECK(std::abs(value_t(gr0(B * inv(B))) - 1.0) < eps);
            CHECK(is_close(normalize(v) * (1.0 / nrm(normalize(v))), normalize(v)));
        }

        // the zero blade has no inverse, at any type
        CHECK_THROWS(inv(vec3d{}));
        CHECK_THROWS(inv(bivec3d{}));
        CHECK_THROWS(inv(scalar3d{0.0}));
        CHECK_THROWS(normalize(vec3d{}));
    }

    TEST_CASE("ega3d: the projection contract")
    {
        fmt::println("ega3d: the projection contract");

        auto const v = vec3d{1.0, 2.0, 3.0};
        auto const u = vec3d{2.0, -1.0, 0.5};
        auto const B = bivec3d{0.0, 0.0, 2.0}; // the e12 plane, not unit
        auto const A = bivec3d{1.0, 2.0, 3.0}; // a general plane

        SUBCASE("target scale does not reach the result")
        {
            CHECK(is_close(project_onto(v, vec3d(0.5 * u)), project_onto(v, u)));
            CHECK(is_close(project_onto(v, bivec3d(7.0 * B)), project_onto(v, B)));
            CHECK(is_close(project_onto(A, bivec3d(3.0 * B)), project_onto(A, B)));
            CHECK(is_close(reject_from(v, bivec3d(3.0 * B)), reject_from(v, B)));
            CHECK(is_close(reject_from(A, bivec3d(3.0 * B)), reject_from(A, B)));
            CHECK(is_close(reflect_on(v, bivec3d(3.0 * B)), reflect_on(v, B)));
            CHECK(is_close(reflect_on(A, bivec3d(3.0 * B)), reflect_on(A, B)));
        }

        SUBCASE("a projection is linear in what is projected")
        {
            CHECK(project_onto(vec3d(3.0 * v), B) == 3.0 * project_onto(v, B));
            CHECK(project_onto(bivec3d(3.0 * A), B) == 3.0 * project_onto(A, B));
            CHECK(reject_from(bivec3d(3.0 * A), B) == 3.0 * reject_from(A, B));
        }

        SUBCASE("projecting twice changes nothing -- the sign gate")
        {
            // This is the check that distinguishes the right formula from the one that
            // differs by the source's reversion sign: with inv(B) in place of
            // B / nrm_sq(B), project_onto(A, B) returns -A_parallel, which still lies in
            // B and still satisfies both scaling contracts above. Only idempotence sees
            // it -- and projecting a target onto itself is the shortest statement of it.
            CHECK(project_onto(B, B) == B);
            CHECK(project_onto(project_onto(A, B), B) == project_onto(A, B));
            CHECK(project_onto(project_onto(v, B), B) == project_onto(v, B));
            CHECK(project_onto(project_onto(v, u), u) == project_onto(v, u));
        }

        SUBCASE("the grade-1 and grade-2 overloads are ONE family")
        {
            // a projection distributes over the wedge (it is an outermorphism), which is
            // what ties the vector and bivector overloads together -- their bodies are
            // not the same shape, so a sign or scale error in either shows up here
            auto const a = vec3d{1.0, 2.0, 3.0};
            auto const b = vec3d{-1.0, 0.5, 2.0};
            CHECK(is_close(bivec3d(wdg(project_onto(a, B), project_onto(b, B))),
                           project_onto(bivec3d(wdg(a, b)), B)));
            auto const B2 = bivec3d{1.0, -2.0, 0.5};
            CHECK(is_close(bivec3d(wdg(project_onto(a, B2), project_onto(b, B2))),
                           project_onto(bivec3d(wdg(a, b)), B2)));
        }

        SUBCASE("the bivector split is orthogonal and complete")
        {
            auto const par = project_onto(A, B);
            auto const rej = reject_from(A, B);
            CHECK(par + rej == A);               // by construction, stated for clarity
            CHECK(dot(rej, B) == scalar3d{0.0}); // the part NOT in B
            CHECK(is_congruent(par, B));         // the part in B is a multiple of it
            // in 3d a bivector is its normal: the same answer as projecting the normals
            CHECK(is_close(bivec3d(cmpl(project_onto(vec3d(cmpl(A)), vec3d(cmpl(B))))),
                           par));
            // and it is a plane again -- every bivector in 3d is simple, so this cannot
            // fail here; in 4d the same subtraction does NOT stay a blade, which is why
            // no bivector-onto-bivector pair exists there
            CHECK(nrm_sq(rej) >= 0.0);
        }

        SUBCASE("a reflection is an involution and keeps the norm")
        {
            CHECK(is_close(reflect_on(reflect_on(v, B), B), v));
            CHECK(is_close(reflect_on(reflect_on(A, B), B), A));
            // nrm() returns a plain scalar here, so == on it would be the EXACT float
            // comparison; a sandwich preserves the norm up to its own roundings
            CHECK(std::abs(nrm(reflect_on(v, B)) - nrm(v)) < eps * nrm(v));
            CHECK(std::abs(nrm(reflect_on(A, B)) - nrm(A)) < eps * nrm(A));
        }

        SUBCASE("a degenerate target is reported, not silently absorbed")
        {
            CHECK_THROWS(project_onto(v, vec3d{}));
            CHECK_THROWS(project_onto(v, bivec3d{}));
            CHECK_THROWS(project_onto(A, bivec3d{}));
        }
    }

    TEST_CASE("ega3d: the un-dual inverts the dual")
    {
        fmt::println("ega3d: the un-dual inverts the dual");

        auto const s = scalar3d(1.5);
        auto const v = vec3d(-2.0, 3.0, -4.0);
        auto const B = bivec3d(5.0, -6.0, 7.0);
        auto const ps = pscalar3d(-2.5);
        auto const Me = mvec3d_e(s, B);
        auto const Mu = mvec3d_u(v, ps);
        auto const M = mvec3d(s, v, B, ps);

        // the round trip, for every typed overload and the full multivector
        CHECK(undual(dual(s)) == s);
        CHECK(undual(dual(v)) == v);
        CHECK(undual(dual(B)) == B);
        CHECK(undual(dual(ps)) == ps);
        CHECK(undual(dual(Me)) == Me);
        CHECK(undual(dual(Mu)) == Mu);
        CHECK(undual(dual(M)) == M);

        // the relation behind it: the composition of complement and dual, which with
        // det = +1 equals the dual itself
        CHECK(undual(M) == cmpl(dual(cmpl(M))));
        CHECK(undual(M) == dual(M));

        // falsification: the negated dual (the un-dual of a Lorentzian or conformal
        // algebra) does not invert here
        CHECK(-dual(dual(v)) != v);
    }


    TEST_CASE("ega3d: Euler angles of a rotor (ZYZ, yaw-pitch-roll)")
    {
        fmt::println("ega3d: Euler angles of a rotor (ZYZ, yaw-pitch-roll)");

        auto diff = [](mvec3d_e const& a, mvec3d_e const& b) {
            return std::max({std::abs(a.c0 - b.c0), std::abs(a.c1 - b.c1),
                             std::abs(a.c2 - b.c2), std::abs(a.c3 - b.c3)});
        };
        value_t const tol = scaled_tol(1.0e-14);

        // known angles come back (inside the ranges where they are unique)
        for (auto const& [a, b, g] :
             std::vector<std::tuple<value_t, value_t, value_t>>{{0.3, 0.5, -0.7},
                                                                {-2.9, 2.2, 1.4},
                                                                {1.0, 0.0001, 2.5},
                                                                {-0.4, 3.1, 0.9}}) {
            auto const e = euler_zyz(rotor_from_euler_zyz(a, b, g));
            CHECK(std::abs(e[0] - a) + std::abs(e[1] - b) + std::abs(e[2] - g) <
                  scaled_tol(1.0e-11));
        }
        for (auto const& [y, p, r] : std::vector<std::tuple<value_t, value_t, value_t>>{
                 {0.4, -0.2, 1.1}, {-3.0, 1.5, -2.6}, {2.0, -1.4, 0.1}}) {
            auto const e = euler_zyx(rotor_from_euler_zyx(y, p, r));
            CHECK(std::abs(e[0] - y) + std::abs(e[1] - p) + std::abs(e[2] - r) <
                  scaled_tol(1.0e-11));
        }

        // the meaning of the angles: yaw = pi/2 turns e1 into e2 (right-handed about e3),
        // pitch = pi/2 turns e3 into e1, roll = pi/2 turns e2 into e3
        CHECK(nrm(rotate(e1_3d, rotor_from_euler_zyx(value_t(pi / 2), value_t(0.0),
                                                     value_t(0.0))) -
                  e2_3d) < tol);
        CHECK(nrm(rotate(e3_3d, rotor_from_euler_zyx(value_t(0.0), value_t(pi / 2),
                                                     value_t(0.0))) -
                  e1_3d) < tol);
        CHECK(nrm(rotate(e2_3d, rotor_from_euler_zyx(value_t(0.0), value_t(0.0),
                                                     value_t(pi / 2))) -
                  e3_3d) < tol);

        // a grid of rotors, both signs: the angles rebuild the ROTOR, not just its
        // rotation
        std::vector<bivec3d> const planes{bivec3d{1.0, 2.0, 2.0}, bivec3d{-0.3, 0.9, 0.1},
                                          bivec3d{0.0, 0.0, 1.0}, bivec3d{0.7, -0.7, 0.2},
                                          bivec3d{1.0, 0.0, 0.0}};
        value_t worst_zyz = 0.0;
        value_t worst_zyx = 0.0;
        for (auto const& B : planes) {
            for (value_t const t : {0.0, 0.4, 1.7, 3.0, 3.1415, 4.5, 6.2}) {
                for (value_t const sgn : {1.0, -1.0}) {
                    mvec3d_e const R = sgn * get_rotor(B, t);
                    auto const z = euler_zyz(R);
                    auto const x = euler_zyx(R);
                    worst_zyz = std::max(worst_zyz,
                                         diff(rotor_from_euler_zyz(z[0], z[1], z[2]), R));
                    worst_zyx = std::max(worst_zyx,
                                         diff(rotor_from_euler_zyx(x[0], x[1], x[2]), R));
                    CHECK(z[1] >= 0.0);
                    CHECK(z[1] <= pi);
                    CHECK(std::abs(x[1]) <= pi / 2);
                }
            }
        }
        CHECK(worst_zyz < tol);
        CHECK(worst_zyx < tol);

        // the gimbal locks: beta = 0 and pi, pitch = +-pi/2
        for (value_t const a : {-2.0, 0.3, 1.9}) {
            for (value_t const b : {value_t(0.0), value_t(pi)}) {
                mvec3d_e const R = rotor_from_euler_zyz(a, b, value_t(0.7));
                auto const z = euler_zyz(R);
                CHECK(diff(rotor_from_euler_zyz(z[0], z[1], z[2]), R) < tol);
            }
            for (value_t const p : {value_t(pi / 2), value_t(-pi / 2)}) {
                mvec3d_e const R = rotor_from_euler_zyx(a, p, value_t(0.7));
                auto const x = euler_zyx(R);
                CHECK(diff(rotor_from_euler_zyx(x[0], x[1], x[2]), R) < tol);
            }
        }
        if constexpr (value_t_is_double) {
            // close to the lock the read-off loses accuracy as eps / cos(pitch), bounded
            // by the switch to the lock formula at cos(pitch) = sqrt(eps)
            mvec3d_e const R = rotor_from_euler_zyx(0.3, pi / 2 - 1.0e-6, -1.2);
            auto const x = euler_zyx(R);
            CHECK(diff(rotor_from_euler_zyx(x[0], x[1], x[2]), R) < 1.0e-9);
        }

        // a rotor that is not normalized has the angles of its direction
        mvec3d_e const R =
            rotor_from_euler_zyx(value_t(0.4), value_t(-0.2), value_t(1.1));
        auto const x3 = euler_zyx(value_t(3.0) * R);
        CHECK(std::abs(x3[0] - 0.4) + std::abs(x3[1] + 0.2) + std::abs(x3[2] - 1.1) <
              scaled_tol(1.0e-11));

        // falsifier: the factors composed in the other order are not the rotor
        auto const z = euler_zyz(R);
        mvec3d_e const swapped =
            get_rotor(e12_3d, z[2]) * get_rotor(e31_3d, z[1]) * get_rotor(e12_3d, z[0]);
        CHECK(diff(swapped, R) > value_t(1.0e-3));

        // the zero rotor is refused
        CHECK_THROWS_AS(euler_zyz(mvec3d_e{}), std::runtime_error);
        CHECK_THROWS_AS(euler_zyx(mvec3d_e{}), std::runtime_error);
    }

    TEST_CASE("ega3d: Maxwell's equations on a grid -- a dirichlet or neumann end is "
              "refused")
    {
        // A dirichlet or neumann end prescribes the same kind of condition on every
        // component; the wall of Maxwell's equations (conducting) prescribes the
        // tangential E and the normal b, and through them the normal derivatives of the
        // rest. The steps refuse the two, before they write anything; an axis with a
        // bounded end keeps the bounded message.
        using B3 = grid_boundary;
        value_t const c = 1.0, dt = 0.01;
        auto Ef = [](vec3d const& r) {
            return vec3d{std::sin(r.y + r.z), std::cos(r.x), std::sin(r.x - r.y)};
        };
        for (axis_boundary const k :
             {axis_boundary{B3::dirichlet}, axis_boundary{B3::neumann},
              axis_boundary{B3::dirichlet, B3::neumann}}) {
            grid_field<vec3d, 3> E({10, 9, 11}, {0.1, 0.1, 0.1}, {},
                                   {k, B3::periodic, B3::conducting});
            E.sample(Ef);
            auto B = grid_like<bivec3d>(E);
            auto const e0 = E.values();
            maxwell_workspace3d work;
            CHECK_THROWS_WITH_AS(maxwell_step(E, B, dt, c, 4, work),
                                 "maxwell_step: axis 0 has a dirichlet or neumann end, "
                                 "which is not a wall of Maxwell's equations -- make it "
                                 "periodic or conducting",
                                 std::invalid_argument);
            CHECK(E.values() == e0);
        }
        grid_field<vec3d, 3> M(
            {10, 9, 11}, {0.1, 0.1, 0.1}, {},
            {B3::periodic, axis_boundary{B3::bounded, B3::dirichlet}, B3::periodic});
        auto MB = grid_like<bivec3d>(M);
        CHECK_THROWS_WITH_AS(maxwell_step(M, MB, dt, c, 2),
                             "maxwell_step: axis 1 is bounded (an open end), which the "
                             "step cannot keep stable -- make it periodic or conducting",
                             std::invalid_argument);
        grid_field<vec2d, 2> E2({10, 9}, {0.1, 0.1}, {}, {B3::periodic, B3::neumann});
        auto B2 = grid_like<pscalar2d>(E2);
        CHECK_THROWS_WITH_AS(maxwell_step(E2, B2, dt, c, 4),
                             "maxwell_step: axis 1 has a dirichlet or neumann end, "
                             "which is not a wall of Maxwell's equations -- make it "
                             "periodic or conducting",
                             std::invalid_argument);
    }

    TEST_CASE("ega3d calculus: the field of a potential at a wall that prescribes it")
    {
        // ga_docu.pdf, "Boundary conditions": for E = -nabla phi a dirichlet condition
        // phi = g fixes the tangential part of the field at the wall, n ^ E = -n ^ nabla
        // g, a neumann condition d_n phi = q the normal one, n . E = -q. On the grid: the
        // wall x = 0 with the data g(y, z), the wall x = 1 with q(y, z), both
        // inhomogeneous; the normal part is the datum to the bit, the tangential one the
        // differences of g along the wall, at the scheme's order.
        using GB = grid_boundary;
        auto phi = [](vec3d const& r) {
            return scalar3d(std::exp(value_t(0.5) * r.x) * std::sin(r.y + value_t(0.3)) *
                            std::cos(r.z));
        };
        auto q = [&](vec3d const& r) { return scalar3d(value_t(0.5) * value_t(phi(r))); };
        // the gradient of g along the wall x = 0, g = sin(y + 0.3) cos z
        auto grad_g = [](vec3d const& r) {
            return vec3d{0.0, std::cos(r.y + value_t(0.3)) * std::cos(r.z),
                         -std::sin(r.y + value_t(0.3)) * std::sin(r.z)};
        };
        auto worst = [&](std::size_t m, int order) {
            value_t const h = value_t(1.0) / value_t(m - 1);
            grid_field<scalar3d, 3> u(
                {m, m, m}, {h, h, h}, {},
                {axis_boundary{GB::dirichlet, GB::neumann}, GB::bounded, GB::bounded});
            u.sample(phi);
            grid_boundary_data<scalar3d, 3> data;
            data.set(0, grid_side::lo, phi);
            data.set(0, grid_side::hi, q);
            auto const G = nabla_wdg(u, data, order);
            std::ptrdiff_t const last = std::ptrdiff_t(m) - 1;
            double tangential = 0.0;
            int normal_off = 0;
            for (std::ptrdiff_t j = 0; j <= last; ++j) {
                for (std::ptrdiff_t k = 0; k <= last; ++k) {
                    vec3d const n_lo = -e1_3d, E_lo = -G(0, j, k);
                    bivec3d const want = -wdg(n_lo, grad_g(u.point({0, j, k})));
                    tangential =
                        std::max(tangential, double(nrm(wdg(n_lo, E_lo) - want)));
                    vec3d const E_hi = -G(last, j, k);
                    if (value_t(dot(e1_3d, E_hi)) != -value_t(q(u.point({last, j, k}))))
                        ++normal_off;
                }
            }
            CHECK(normal_off == 0);
            return tangential;
        };
        // measured 1.2e-3 at order 2 and 2.8e-6 at order 4 on 17 nodes, falling at the
        // rates 1.99 and 3.97; the tangential field itself is about 1
        CHECK(worst(17, 2) < 2.0e-3);
        CHECK(worst(17, 4) < 1.0e-5);
        if constexpr (value_t_is_double) {
            CHECK(std::abs(std::log2(worst(17, 2) / worst(33, 2)) - 2.0) < 0.1);
            CHECK(std::abs(std::log2(worst(17, 4) / worst(33, 4)) - 4.0) < 0.1);
        }
    }

    TEST_CASE("ega3d: Poisson's equation on a grid -- a charge between grounded and "
              "insulating walls, its field, and Gauss's law")
    {
        // A Gaussian charge (sigma 0.1, total 1) at the center of the unit cube, eps0 =
        // 1: laplacian(phi) = -rho, the walls x and y grounded (dirichlet, phi = 0), the
        // walls z insulating (neumann, no normal field). E = -nabla phi. The flux of E
        // through the box [0.25, 0.75]^3 equals the box's charge on the grid -- the
        // trapezoid sum of rho -- to the solver's residual: the three-point second
        // difference summed with the trapezoid weights telescopes to the central first
        // difference at the box's faces, which is what the flux sums. Against the charge
        // in the continuum, erf(0.25 / (0.1 sqrt 2))^3, the grid charge errs at order 2.
        using B3 = grid_boundary;
        double const sig = 0.1;
        double const enclosed = std::pow(std::erf(0.25 / (sig * std::sqrt(2.0))), 3);
        double err[2];
        std::size_t const ns[2] = {17, 33};
        for (int j = 0; j < 2; ++j) {
            std::size_t const n = ns[j];
            value_t const h = value_t(1.0 / double(n - 1));
            grid_field<scalar3d, 3> rho({n, n, n}, {h, h, h}, {},
                                        {B3::dirichlet, B3::dirichlet, B3::neumann});
            rho.sample([&](vec3d const& r) {
                double const d2 = (r.x - 0.5) * (r.x - 0.5) + (r.y - 0.5) * (r.y - 0.5) +
                                  (r.z - 0.5) * (r.z - 0.5);
                return scalar3d(value_t(-std::exp(-d2 / (2.0 * sig * sig)) /
                                        (std::pow(2.0 * pi, 1.5) * sig * sig * sig)));
            });
            grid_solve_report report;
            auto const phi = grid_poisson_solve(rho, {}, {}, &report);
            auto const E = grid_map(
                nabla_wdg(phi), [](vec3d const& g) { return vec3d{-g.x, -g.y, -g.z}; });
            std::ptrdiff_t const lo = std::ptrdiff_t((n - 1) / 4);
            std::ptrdiff_t const hi = std::ptrdiff_t(3 * (n - 1) / 4);
            double const flux = double(value_t(grid_flux(E, {lo, lo, lo}, {hi, hi, hi})));
            double const charge =
                -double(value_t(grid_integral(rho, {lo, lo, lo}, {hi, hi, hi})));
            // measured: 5.0e-15 / 1.0e-14 (double), 8.9e-7 / 6.6e-6 (float)
            CHECK(std::abs(flux - charge) < per_precision(1.0e-12, 2.0e-5));
            // the document's charge on 33^3 nodes: the flux it states, reached in 128
            // iterations with a residual of 2.0e-13
            if (n == 33) {
                CHECK(std::abs(flux - 0.961128539422) < per_precision(1.0e-11, 2.0e-5));
                if constexpr (value_t_is_double) {
                    CHECK(std::abs(double(report.iterations) - 128.0) < 10.0);
                    CHECK(report.residual < 1.0e-12);
                }
            }
            err[j] = std::abs(charge - enclosed);
            // the walls: no normal field on the insulating ones, no potential on the
            // grounded ones -- exactly
            int z_wall = 0, z_zero = 0, ground = 0, ground_zero = 0;
            for (std::size_t lin = 0; lin < E.size(); ++lin) {
                auto const idx = E.index_of(lin);
                if (idx[2] == 0 || idx[2] == std::ptrdiff_t(n - 1)) {
                    ++z_wall;
                    z_zero += (E.values()[lin].z == value_t(0.0)) ? 1 : 0;
                }
                if (idx[0] == 0 || idx[1] == 0) {
                    ++ground;
                    ground_zero += (value_t(phi.values()[lin]) == value_t(0.0)) ? 1 : 0;
                }
            }
            CHECK(z_zero == z_wall);
            CHECK(ground_zero == ground);
            // the operators take a neumann end's data: an outward flux 0.3 on the lower z
            // wall is d_z phi = -0.3 there, to the bit
            grid_boundary_data<scalar3d, 3> bc;
            bc.set(2, grid_side::lo, [](vec3d const&) { return scalar3d(0.3); });
            auto const gq = nabla_wdg(phi, bc);
            int z_data = 0, z_lo = 0;
            for (std::size_t lin = 0; lin < gq.size(); ++lin) {
                if (gq.index_of(lin)[2] != 0) continue;
                ++z_lo;
                z_data += (gq.values()[lin].z == value_t(-0.3)) ? 1 : 0;
            }
            CHECK(z_data == z_lo);
        }
        // measured: 8.1e-3, 2.1e-3, the order 1.973 (double and float)
        CHECK(std::abs(std::log2(err[0] / err[1]) - 2.0) < 0.05);

        // the equality is that of the three-point rows. At orders 4 and 6, every operator
        // and rule at that order, flux and charge agree to the order of the scheme only
        // -- measured 8.4e-3, 1.1e-4 and 4.0e-3, 1.2e-5 at 17 and 33 nodes
        for (int order : {4, 6}) {
            double apart[2];
            for (int j = 0; j < 2; ++j) {
                std::size_t const n = ns[j];
                value_t const h = value_t(1.0 / double(n - 1));
                grid_field<scalar3d, 3> rho({n, n, n}, {h, h, h}, {},
                                            {B3::dirichlet, B3::dirichlet, B3::neumann});
                rho.sample([&](vec3d const& r) {
                    double const d2 = double(nrm_sq(r - vec3d{0.5, 0.5, 0.5}));
                    return scalar3d(value_t(-std::exp(-d2 / (2.0 * sig * sig)) /
                                            (std::pow(2.0 * pi, 1.5) * sig * sig * sig)));
                });
                grid_solve_options opt;
                opt.order = order;
                auto const E =
                    grid_map(nabla_wdg(grid_poisson_solve(rho, {}, opt), order),
                             [](vec3d const& g) { return -g; });
                std::ptrdiff_t const lo = std::ptrdiff_t((n - 1) / 4);
                std::ptrdiff_t const hi = std::ptrdiff_t(3 * (n - 1) / 4);
                double const flux =
                    double(value_t(grid_flux(E, {lo, lo, lo}, {hi, hi, hi}, order)));
                double const charge = -double(
                    value_t(grid_integral(rho, {lo, lo, lo}, {hi, hi, hi}, order)));
                apart[j] = std::abs(flux - charge);
            }
            CAPTURE(order);
            CHECK(apart[0] > 1.0e-3);
            CHECK(apart[0] > std::pow(2.0, order) * apart[1]);
        }
    }

    TEST_CASE("ega3d: Poisson's equation on a grid -- a conducting box is a dirichlet or "
              "neumann box, component by component")
    {
        // On a conducting wall a component whose blade lacks the wall's normal vanishes
        // (dirichlet), one whose blade has it continues evenly (neumann). So a vector
        // field solved in a box conducting on every axis is, component e_i by component,
        // the scalar solve with neumann ends along axis i and dirichlet ends along the
        // others -- above order 2 as well, where the source's values and derivatives on
        // the walls enter, component by component.
        using B3 = grid_boundary;
        std::size_t const n = 13;
        value_t const h = value_t(1.0 / 12.0);
        auto src = [](vec3d const& r) {
            return vec3d{value_t(std::sin(2.0 * r.y) * std::cos(r.z) + r.x),
                         value_t(r.x * r.z - std::cos(3.0 * r.y)),
                         value_t(std::exp(r.x) * r.y)};
        };
        grid_field<vec3d, 3> rv({n, n, n}, {h, h, h}, {},
                                {B3::conducting, B3::conducting, B3::conducting});
        rv.sample(src);
        for (int order : {2, 4, 6}) {
            CAPTURE(order);
            grid_solve_options opt;
            opt.order = order;
            auto const v = grid_poisson_solve(rv, {}, opt);
            value_t worst = 0.0, scale = 0.0;
            for (std::size_t c = 0; c < 3; ++c) {
                std::array<axis_boundary, 3> k{};
                for (std::size_t a = 0; a < 3; ++a)
                    k[a] = (a == c) ? B3::neumann : B3::dirichlet;
                grid_field<scalar3d, 3> rs({n, n, n}, {h, h, h}, {}, k);
                rs.sample([&](vec3d const& r) {
                    vec3d const s = src(r);
                    return scalar3d(c == 0 ? s.x : (c == 1 ? s.y : s.z));
                });
                auto const sc = grid_poisson_solve(rs, {}, opt);
                for (std::size_t lin = 0; lin < sc.size(); ++lin) {
                    vec3d const w = v.values()[lin];
                    value_t const vc = (c == 0) ? w.x : ((c == 1) ? w.y : w.z);
                    worst = std::max(worst, std::abs(vc - value_t(sc.values()[lin])));
                    scale = std::max(scale, std::abs(vc));
                }
            }
            // measured: below 1.6e-15 (double), 1.6e-6 (float), of 0.106, at every order
            CHECK(worst < per_precision(1.0e-12, 5.0e-5) * scale);
        }
    }

    TEST_CASE("ega3d: the wedge and the regressive wedge through each other")
    {
        fmt::println("ega3d: the wedge and the regressive wedge through each other");

        // on every pair of basis blades; the equations are in ga_test_de_morgan.hpp. In
        // an odd dimension the left and the right complement are one function, so the two
        // forms of each equation coincide
        auto const c = de_morgan::mismatches<mvec3d, 3>(
            [](mvec3d const& x) { return cmpl(x); },
            [](mvec3d const& x) { return cmpl(x); },
            [](mvec3d const& x, mvec3d const& y) { return wdg(x, y); },
            [](mvec3d const& x, mvec3d const& y) { return rwdg(x, y); });
        de_morgan::check_identities(c, 27);
    }

    TEST_CASE("ega3d: the dual as a product with the reverse")
    {
        fmt::println("ega3d: the dual as a product with the reverse");

        // on every basis blade; the equations are in ga_test_dual_products.hpp. In an odd
        // dimension the left and the right dual are one function, and the product from
        // the other side gives it too (wrong_side == 0)
        auto const c = dual_products::mismatches<mvec3d, 3>(
            mvec3d(I_3d), [](mvec3d const& x) { return dual(x); },
            [](mvec3d const& x) { return dual(x); },
            [](mvec3d const& x) { return rev(x); },
            [](mvec3d const& x, mvec3d const& y) { return x * y; });
        dual_products::check_identities(c, 8);
        CHECK(c.no_reverse == 4);
        CHECK(c.wrong_side == 0);
    }

    TEST_CASE("ega3d: the dual links the wedge products and the dot product")
    {
        fmt::println("ega3d: the dual links the wedge products and the dot product");

        // on every pair of basis blades; the equations are in
        // ga_test_dual_identities.hpp. In an odd dimension the left and the right dual
        // are one function (left_dual == 0)
        auto const c = dual_identities::mismatches<mvec3d, 3>(
            mvec3d(I_3d), [](mvec3d const& x) { return dual(x); },
            [](mvec3d const& x) { return dual(x); },
            [](mvec3d const& x, mvec3d const& y) { return wdg(x, y); },
            [](mvec3d const& x, mvec3d const& y) { return rwdg(x, y); },
            [](mvec3d const& x, mvec3d const& y) { return dot(x, y); });
        dual_identities::check_identities(c, 27, 8);
        CHECK(c.left_dual == 0);
        CHECK(c.first_unequal == 19);
        CHECK(c.second_unequal == 19);
    }

    // ega3d for the checks of ga_test_foundations.hpp: the documented basis and the
    // metric of its vectors, and the operations on the full multivector
    struct ega3d_algebra {

        using M = mvec3d;
        static constexpr std::size_t n = 3;
        static constexpr int det = 1;
        static constexpr std::array<std::string_view, 8> names{"",   "1",  "2",  "3",
                                                               "23", "31", "12", "123"};
        // orthonormal
        static constexpr int g(int i, int j) { return i == j ? 1 : 0; }

        static std::array<M, 8> constants()
        {
            return {M(one_3d), M(e1_3d),  M(e2_3d),  M(e3_3d),
                    M(e23_3d), M(e31_3d), M(e12_3d), M(I_3d)};
        }
        static M parts()
        {
            return mvec3d(scalar3d(1.0), vec3d(2.0, 3.0, 4.0), bivec3d(5.0, 6.0, 7.0),
                          pscalar3d(8.0));
        }
        static auto graded()
        {
            return std::tuple(scalar3d(3.0), vec3d(2.0, -5.0, 7.0),
                              bivec3d(4.0, 3.0, -2.0), pscalar3d(-4.0));
        }
        static auto G() { return ega3d_metric_view(); }
        static constexpr auto vec_g() { return ega3d_vec_metric_view(); }
        static M one() { return M(one_3d); }
        static M I() { return M(I_3d); }

        static M lc(M const& u) { return M(ega::cmpl(u)); }
        static M rc(M const& u) { return M(ega::cmpl(u)); }
        static M ld(M const& u) { return M(ega::dual(u)); }
        static M rd(M const& u) { return M(ega::dual(u)); }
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

    TEST_CASE("ega3d: the basis blades, their order and their squares")
    {
        fmt::println("ega3d: the basis blades, their order and their squares");

        foundations::check_basis<ega3d_algebra>(-1);
    }

    TEST_CASE("ega3d: the complements on every basis blade")
    {
        fmt::println("ega3d: the complements on every basis blade");

        foundations::check_complements<ega3d_algebra>();
    }

    TEST_CASE("ega3d: the extended metric is built from the vectors' metric")
    {
        fmt::println("ega3d: the extended metric is built from the vectors' metric");

        foundations::check_metric<ega3d_algebra>();
    }

    TEST_CASE("ega3d: a dual is the complement of the metric's image")
    {
        fmt::println("ega3d: a dual is the complement of the metric's image");

        foundations::check_duals<ega3d_algebra>();
    }

    TEST_CASE("ega3d: the reverses on every basis blade")
    {
        fmt::println("ega3d: the reverses on every basis blade");

        foundations::check_reverses<ega3d_algebra>();
    }

    TEST_CASE("ega3d: the products on every pair of basis blades")
    {
        fmt::println("ega3d: the products on every pair of basis blades");

        foundations::check_products<ega3d_algebra>();
        foundations::check_contractions<ega3d_algebra>();
    }

    TEST_CASE("ega3d: the transwedge products of every order")
    {
        fmt::println("ega3d: the transwedge products of every order");

        foundations::check_transwedge<ega3d_algebra>();
    }

    TEST_CASE("ega3d: the quarter turn in a plane and the complement")
    {
        fmt::println("ega3d: the quarter turn in a plane and the complement");

        // an orthonormal frame of a plane in general position, and the plane's normal
        value_t const t = value_t(1.0) / value_t(3.0);
        auto const u = t * vec3d(1.0, 2.0, 2.0);
        auto const v = t * vec3d(2.0, 1.0, -2.0);
        auto const B = wdg(u, v);
        auto const n = cmpl(B);
        CHECK(nrm_sq(B) == doctest::Approx(1.0));
        CHECK(is_close(n, t * vec3d(-2.0, 2.0, -1.0)));

        // the right contraction turns from u to v, the left one the other way
        CHECK(is_close(vec3d(B >> u), v));
        CHECK(is_close(vec3d(B >> v), -u));
        CHECK(is_close(vec3d(u << B), -v));
        CHECK(is_close(vec3d(v << B), u));
        CHECK(is_close(vec3d(gr1(u * u * v)), v));
        CHECK(is_close(vec3d(gr1(v * u * v)), -u));

        // for any vector a of the plane they are geometric products, and the complement
        // is spanned by the turned vector and the normal
        auto const a = 2.0 * u - 3.0 * v;
        CHECK(is_close(vec3d(B >> a), vec3d(gr1(a * B))));
        CHECK(is_close(vec3d(a << B), vec3d(gr1(B * a))));
        CHECK(is_close(cmpl(a), wdg(vec3d(B >> a), n)));
        // falsifier: not for a vector that leaves the plane
        CHECK(!is_close(cmpl(vec3d(a + n)), wdg(vec3d(B >> vec3d(a + n)), n)));
    }

    TEST_CASE("ega3d: the projections in the forms of the documentation")
    {
        fmt::println("ega3d: the projections in the forms of the documentation");

        using A = ega3d_algebra;
        // v = e1 + 2 e2 + 2 e3 and the plane e12
        auto const v = vec3d(1.0, 2.0, 2.0);
        CHECK((e12_3d >> v) == vec3d(-2.0, 1.0, 0.0));
        CHECK(wdg(v, e12_3d) == 2.0 * I_3d);
        CHECK(project_onto(v, e12_3d) == vec3d(1.0, 2.0, 0.0));
        CHECK(reject_from(v, e12_3d) == vec3d(0.0, 0.0, 2.0));

        auto const B = bivec3d(2.0, -1.0, 3.0);
        foundations::check_projection<A>(v, e12_3d);
        foundations::check_projection<A>(v, vec3d(2.0, -1.0, 3.0));
        foundations::check_projection<A>(v, B);
        foundations::check_projection<A>(bivec3d(1.0, 4.0, -2.0), B);
    }

    TEST_CASE("ega3d: the transwedge orders of two bivectors")
    {
        fmt::println("ega3d: the transwedge orders of two bivectors");

        // order one is the commutator product, order two the dot product
        auto const a = bivec3d(2.0, -1.0, 3.0);
        auto const b = bivec3d(1.0, 4.0, -2.0);
        CHECK(foundations::twdg<ega3d_algebra>(mvec3d(a), mvec3d(b), 1) ==
              mvec3d(cmt(a, b)));
        CHECK(foundations::twdg<ega3d_algebra>(mvec3d(a), mvec3d(b), 2) ==
              mvec3d(dot(a, b)));
        CHECK(a * b == mvec3d_e(-dot(a, b), cmt(a, b)));
    }

} // EGA 3D Tests
