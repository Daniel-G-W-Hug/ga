// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <string_view>
#include <tuple>
#include <vector>

#include "fmt/chrono.h"  // chrono support
#include "fmt/format.h"  // formatting
#include "fmt/ostream.h" // ostream support
#include "fmt/ranges.h"  // support printing of (nested) containers & tuples

// include functions to be tested
#include "ga/ga_pga.hpp"

#include "ga/ga_ega.hpp" // for hd::ga::ega::cmpl() and hd::ga::ega::dot()

#include "ga_test_de_morgan.hpp"       // wedge and regressive wedge by complements
#include "ga_test_dual_identities.hpp" // the duals, the wedge and the dot products
#include "ga_test_dual_products.hpp"   // the duals as products with I and with 1
#include "ga_test_foundations.hpp"     // the defining properties of the operations

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::pga; // use specific operations of PGA (Projective GA)


/////////////////////////////////////////////////////////////////////////////////////////
// projective geometric algebra 3d: pga3dp (embedded in a 4d representational space)
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("PGA 3DP Tests")
{
    TEST_CASE("G<3,0,1>: pga3dp")
    {
        fmt::println("");
        fmt::println("G<3,0,1>: pga3dp");
        // 3d projective geometric algebra (3dp) models three-dimensional Euclidean
        // algebra embedding it in a four-dimensional representational space
        const algebra<3, 0, 1> alg;
        CHECK(alg.p() == 3);
        CHECK(alg.q() == 0);
        CHECK(alg.r() == 1);
        CHECK(alg.dim_space() == 4);                 // dim_space == p+q+r
        CHECK(alg.num_components() == 16);           // num_components == 2^dim
        CHECK(alg.num_components_grade.size() == 5); // == dim_space + 1
        fmt::println("   pga3dp: dim_grade = {}",
                     fmt::join(alg.num_components_grade, ", "));
        fmt::println("   pga3dp: basis_name = {}", fmt::join(alg.basis_name, ", "));
        fmt::println("");
    }

    ////////////////////////////////////////////////////////////////////////////////
    // Vec3dp<T> basic test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("Vec3dp: default init")
    {
        fmt::println("Vec3dp: default init");
        vec3dp v;
        // fmt::println("   v = {}", v);
        CHECK(abs(v.x) < eps);
        CHECK(abs(v.y) < eps);
        CHECK(abs(v.z) < eps);
        CHECK(abs(v.w) < eps);
    }

    TEST_CASE("Vec3dp: with curly braced intializer")
    {
        fmt::println("Vec3dp: with curly braced intializer");
        vec3dp v{};
        // fmt::println("   v = {}", v);
        CHECK(abs(v.x) < eps);
        CHECK(abs(v.y) < eps);
        CHECK(abs(v.z) < eps);
        CHECK(abs(v.w) < eps);
    }

    TEST_CASE("Vec3dp: cp ctor & cp assign incl. type deduction")
    {
        fmt::println("Vec3dp: cp ctor & cp assign incl. type deduction");
        vec3dp v1{1.0, 2.0, 3.0, 1.0}; // init with double (type deduction)
        vec3dp v2{v1};                 // cp ctor
        vec3dp v3 = v2;                // cp assign
        vec3dp v4 = -v2;               // cp assign with unary minus

        // fmt::println("   v1 = {}", v1);
        // fmt::println("   v2 = {}", v2);
        // fmt::println("   v3 = {}", v3);
        // fmt::println("   v4 = {}", v4);

        CHECK(abs(v1.x - 1.0) < eps);
        CHECK(abs(v1.y - 2.0) < eps);
        CHECK(abs(v1.z - 3.0) < eps);
        CHECK(abs(v1.w - 1.0) < eps);
        CHECK(abs(v2.x - 1.0) < eps);
        CHECK(abs(v2.y - 2.0) < eps);
        CHECK(abs(v2.z - 3.0) < eps);
        CHECK(abs(v2.w - 1.0) < eps);
        CHECK(abs(v3.x - 1.0) < eps);
        CHECK(abs(v3.y - 2.0) < eps);
        CHECK(abs(v3.z - 3.0) < eps);
        CHECK(abs(v3.w - 1.0) < eps);
        CHECK(v4 == -v2);

        // check direct assignment operators (sequence of tests decisive!)
        CHECK((v3 += v2) == 2.0 * v1);
        CHECK((v3 -= v1) == v1);
        CHECK((v3 *= 2.0) == 2.0 * v1);
        CHECK((v3 /= 2.0) == v1);
    }

    TEST_CASE("Vec3dp: fmt & cout printing")
    {
        fmt::println("Vec3dp: fmt & cout printing");

        vec3dp pf{1.0f, 2.00001f, 3.0f, 1.0f};
        vec3dp pd{1.0, 2.00001, 3.0, 1.0};

        fmt::println("");
        // std::cout << "       cout: pf = " << pf << std::endl;
        fmt::println("       fmt:  pf = {}", pf);
        fmt::println("       fmt:  pf = {:.8f}", pf);

        // std::cout << "       cout: pd = " << pd << std::endl;
        fmt::println("       fmt:  pd = {}", pd);
        fmt::println("       fmt:  pd = {:.8f}", pd);

        std::vector<Vec3dp<double>> vp1{{1.0, 1.0, 1.0, 1.0}, {1.5, 2.0, 3.0, 1.0}};
        fmt::println("       fmt: vp1 = {}", fmt::join(vp1, ", "));
        fmt::println("       fmt: vp1 = {:e}", fmt::join(vp1, ", "));
        fmt::println("");

        CHECK(geom_nrm_sq(pf - pd) < eps);
    }

    TEST_CASE("Vec3dp: comparison float")
    {
        fmt::println("Vec3dp: comparison float");

        Vec3dp<float> v1f{1.0f, 2.0f, 3.0f, 1.0f};
        Vec3dp<float> v2f{2.0f, 4.0f, 3.0f, 1.0f};
        Vec3dp<float> v3f{1.0f, 2.0000001f, 3.0f, 1.0f};
        Vec3dp<float> v4f{v1f};

        // fmt::println("   v1f = {}", v1f);
        // fmt::println("   v2f = {}", v2f);
        // fmt::println("   v3f = {}", v3f);
        // fmt::println("   v4f = {}", v4f);

        // fmt::println("    fmt: eps = {}", std::numeric_limits<float>::epsilon());

        CHECK(v1f == v4f);                           // comparison (equality)
        CHECK(v1f != v2f);                           // comparison (inequality)
        CHECK(bulk_nrm_sq(v1f) < bulk_nrm_sq(v2f));  // comparison (less than)
        CHECK(bulk_nrm_sq(v2f) >= bulk_nrm_sq(v1f)); // comparison (greater than or equal)
        CHECK(v3f == v1f);                           // comparison (eqality)
    }

    TEST_CASE("Vec3dp: comparison double")
    {
        fmt::println("Vec3dp: comparison double");

        Vec3dp<double> v1d{1.0, 2.0, 3.0, 1.0};
        Vec3dp<double> v2d{2.0, 4.0, 3.0, 1.0};
        Vec3dp<double> v3d{1.0, 2.0000000000000001, 3.0, 1.0};
        Vec3dp<double> v4d{v1d};

        // fmt::println("   v1d = {}", v1d);
        // fmt::println("   v2d = {}", v2d);
        // fmt::println("   v3d = {}", v3d);
        // fmt::println("   v4d = {}", v4d);

        // fmt::println("    fmt: eps = {}", std::numeric_limits<double>::epsilon());

        CHECK(v1d == v4d);                     // comparison (equality)
        CHECK(v1d != v2d);                     // comparison (inequality)
        CHECK(bulk_nrm(v1d) < bulk_nrm(v2d));  // comparison norm
        CHECK(bulk_nrm(v2d) >= bulk_nrm(v1d)); // comparison norm
        CHECK(v3d == v1d);                     // comparison (eqality)
    }

    TEST_CASE("Vec3dp: vector space and linearity tests")
    {
        fmt::println("Vec3dp: vector space and linearity tests");

        // a vector space has scalar multiplication and vector addition defined
        // and is closed under these operations
        //
        // a (linear) vector space fulfills operations tested against below:

        vec3dp p0;
        vec3dp p1{1.0, 2.0, 3.0, 1.0};
        vec3dp p2{2.0, 4.0, 6.0, 2.0};
        vec3dp p3{3.0, 6.0, 9.0, 3.0};
        vec3dp p4 = -p1; // assignment using unary minus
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

    TEST_CASE("Vec3dp: inner product properties")
    {
        fmt::println("Vec3dp: inner product properties");

        double a = 2.35;
        vec3dp u{1.0, 2.0, 1.0, 1.0};
        vec3dp v{-0.5, 3.0, 0.5, 1.0};
        vec3dp w{3.0, 6.0, -3.0, 1.0};

        CHECK(dot(a * u, v) == a * dot(u, v));
        CHECK(dot(u + v, w) == dot(u, w) + dot(v, w));
        CHECK(dot(u, v) == dot(v, u));
    }

    TEST_CASE("Vec3dp: linking inner and outer product")
    {
        fmt::println("Vec3dp: linking inner and outer product");

        auto s1 = scalar3dp{2.0};
        auto s2 = scalar3dp{3.0};
        auto v1 = vec3dp{1.0, 2.0, 3.0, 1.0};
        auto v2 = vec3dp{-1.0, 4.0, -5.0, 1.0};
        auto B1 = bivec3dp{1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        auto B2 = bivec3dp{-1.0, -2.0, -3.0, -4.0, -5.0, -6.0};
        auto t1 = trivec3dp{10.0, 20.0, 30.0, 10.0};
        auto t2 = trivec3dp{-10.0, 40.0, -50.0, 10.0};
        auto ps1 = pscalar3dp{-2.0};
        auto ps2 = pscalar3dp{4.0};

        CHECK(r_bulk_dual(wdg(v1, B1)) == rwdg(r_bulk_dual(v1), r_bulk_dual(B1)));

        fmt::println("");
        fmt::println("wdg(s1, r_bulk_dual(s2)) = {}", wdg(s1, r_bulk_dual(s2)));
        fmt::println("dot(s1, s2) ^ I_3dp = {}", wdg(dot(s1, s2), I_3dp));
        fmt::println("");
        fmt::println("wdg(v1, r_bulk_dual(v2)) = {}", wdg(v1, r_bulk_dual(v2)));
        fmt::println("dot(v1, v2) ^ I_3dp = {}", wdg(dot(v1, v2), I_3dp));
        fmt::println("");
        fmt::println("wdg(B1, r_bulk_dual(B2)) = {}", wdg(B1, r_bulk_dual(B2)));
        fmt::println("dot(B1, B2) ^ I_3dp = {}", wdg(dot(B1, B2), I_3dp));
        fmt::println("");
        fmt::println("wdg(t1, r_bulk_dual(t2)) = {}", wdg(t1, r_bulk_dual(t2)));
        fmt::println("dot(t1, t2) ^ I_3dp = {}", wdg(dot(t1, t2), I_3dp));
        fmt::println("");
        fmt::println("wdg(ps1, r_bulk_dual(ps2)) = {}", wdg(ps1, r_bulk_dual(ps2)));
        fmt::println("dot(ps1, ps2) ^ I_3dp = {}", wdg(dot(ps1, ps2), I_3dp));
        fmt::println("");

        CHECK(wdg(s1, r_bulk_dual(s2)) == wdg(dot(s1, s2), I_3dp));
        //
        CHECK(wdg(v1, r_bulk_dual(v2)) == wdg(dot(v1, v2), I_3dp));
        //
        CHECK(wdg(B1, r_bulk_dual(B2)) == wdg(dot(B1, B2), I_3dp));
        //
        CHECK(wdg(t1, r_bulk_dual(t2)) == wdg(dot(t1, t2), I_3dp));
        //
        CHECK(wdg(ps1, r_bulk_dual(ps2)) == wdg(dot(ps1, ps2), I_3dp));

        CHECK(wdg(v1, r_weight_dual(v2)) == rdot(v1, v2));

        fmt::println("");

        // zero values can always be compared (only true if the value is actually zero!)
        CHECK(to_val(r_weight_dual(rwdg(v1, B1))) ==
              to_val(wdg(r_weight_dual(v1), r_weight_dual(B1))));
        CHECK(to_val(r_weight_dual(rwdg(v1, B1))) == 0.0);
        CHECK(to_val(wdg(r_weight_dual(v1), r_weight_dual(B1))) == 0.0);
        // alternative valid way to test this in one step is to test this via conversion
        // to full multivector:
        CHECK(mvec3dp(r_weight_dual(rwdg(v1, B1))) ==
              mvec3dp(wdg(r_weight_dual(v1), r_weight_dual(B1))));

        CHECK(rwdg(v1, r_bulk_dual(v2)) == dot(v1, v2));

        fmt::println("");
        fmt::println("rwdg(s1, r_weight_dual(s2)) = {}", rwdg(s1, r_weight_dual(s2)));
        fmt::println("rwdg(rdot(s1, s2), I_3dp) = {}",
                     rwdg(rdot(s1, s2), scalar3dp{1.0}));
        fmt::println("");
        fmt::println("rwdg(v1, r_weight_dual(v2)) = {}", rwdg(v1, r_weight_dual(v2)));
        fmt::println("rwdg(rdot(v1, v2), I_3dp) = {}",
                     rwdg(rdot(v1, v2), scalar3dp{1.0}));
        fmt::println("");
        fmt::println("rwdg(B1, r_weight_dual(B2)) = {}", rwdg(B1, r_weight_dual(B2)));
        fmt::println("rwdg(rdot(B1, B2), I_3dp) = {}",
                     rwdg(rdot(B1, B2), scalar3dp{1.0}));
        fmt::println("");
        fmt::println("rwdg(t1, r_weight_dual(t2)) = {}", rwdg(t1, r_weight_dual(t2)));
        fmt::println("rwdg(rdot(t1, t2), I_3dp) = {}",
                     rwdg(rdot(t1, t2), scalar3dp{1.0}));
        fmt::println("");
        fmt::println("rwdg(ps1, r_weight_dual(ps2)) = {}", rwdg(ps1, r_weight_dual(ps2)));
        fmt::println("rwdg(rdot(ps1, ps2), I_3dp) = {}",
                     rwdg(rdot(ps1, ps2), scalar3dp{1.0}));
        fmt::println("");

        CHECK(rwdg(s1, r_weight_dual(s2)) == rwdg(rdot(s1, s2), scalar3dp{1.0}));
        //
        CHECK(rwdg(v1, r_weight_dual(v2)) == rwdg(rdot(v1, v2), scalar3dp{1.0}));
        //
        CHECK(rwdg(B1, r_weight_dual(B2)) == rwdg(rdot(B1, B2), scalar3dp{1.0}));
        //
        CHECK(rwdg(t1, r_weight_dual(t2)) == rwdg(rdot(t1, t2), scalar3dp{1.0}));
        //
        CHECK(rwdg(ps1, r_weight_dual(ps2)) == rwdg(rdot(ps1, ps2), scalar3dp{1.0}));

        fmt::println("");
    }

    ////////////////////////////////////////////////////////////////////////////////
    // Vec3dp<T> operations test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("Vec3dp: operations - norm, inverse, dot")
    {
        fmt::println("Vec3dp: operations - norm, inverse, dot");

        scalar3dp s1{3.2};

        vec3dp v1{2.0, 1.0, 2.0, -2.0};
        vec3dp v1n{bulk_normalize(v1)};
        vec3dp v1u{unitize(v1)};

        vec3dp v3{2.0, 6.0, -4.0, 2.0};
        vec3dp v4{inv(v3)};

        bivec3dp b1{-2.3, 1.2, 4.5, 4.1, -2.6, 5.2};
        trivec3dp t1{-2.0, 6.2, 4.0, -12.0};
        pscalar3dp ps1{-4.7};
        mvec3dp_e mve1{s1, b1, ps1};
        mvec3dp_u mvu1{v1, t1};
        mvec3dp mv1{s1, v1, b1, t1, ps1};

        // auto v3m = mvec3dp{v3};
        // auto v4m = mvec3dp{v4};
        // fmt::println("v1                  = {: .4f}, nrm(v1)         = {: .4f}",
        // v1,
        //              nrm(v1));
        // fmt::println("v1                  = {: .4f}, bulk_nrm(v1)    = {: .4f}",
        // v1,
        //              bulk_nrm(v1));
        // fmt::println("v1                  = {: .4f}, weight_nrm(v1)  = {: .4f}",
        // v1,
        //              weight_nrm(v1));
        // fmt::println("v1n = normalize(v1) = {: .4f}, nrm(v1n)        = {: .4f}",
        // v1n,
        //              nrm(v1n));
        // fmt::println("v1n                 = {: .4f}, bulk_nrm(v1n)   = {: .4f}",
        // v1n,
        //              bulk_nrm(v1n));
        // fmt::println("v1n                 = {: .4f}, weight_nrm(v1n) = {: .4f}",
        // v1n,
        //              weight_nrm(v1n));
        // fmt::println("v1u = unitize(v1)   = {: .4f}, nrm(v1u)        = {: .4f}",
        // v1u,
        //              nrm(v1u));
        // fmt::println("v1u                 = {: .4f}, bulk_nrm(v1u)   = {: .4f}",
        // v1u,
        //              bulk_nrm(v1u));
        // fmt::println("v1u                 = {: .4f}, weight_nrm(v1u) = {: .4f}",
        // v1u,
        //              weight_nrm(v1u));
        // fmt::println("");
        // fmt::println("v3                  = {: .4f}, nrm(v1) = {: .4f}", v3,
        // nrm(v3)); fmt::println("v4 = inv(v3)        = {: .4f}, "
        //              "nrm(v3) = {: .4f}, nrm(v3)*nrm(v4) = {: .4f}",
        //              v4, nrm(v4), nrm(v3) * nrm(v4));
        // fmt::println("");
        // fmt::println("v3m = {}, nrm(v3m) = {}", v3m, nrm(v3m));
        // fmt::println("v4m = {}, nrm(v4m) = {}", v4m, nrm(v4m));
        // fmt::println("0.5*(v3m*v4m + v4m*v3m) = {}", 0.5 * (v3m * v4m + v4m *
        // v3m)); fmt::println("0.5*(v3m*v4m - v4m*v3m) = {}", 0.5 * (v3m * v4m - v4m
        // * v3m));

        CHECK(abs(bulk_nrm_sq(v1) + weight_nrm_sq(v1) - 13) < eps);
        CHECK(abs(bulk_nrm_sq(v1) - 9) < eps);
        CHECK(abs(weight_nrm_sq(v1) - 4) < eps);

        CHECK(abs(bulk_nrm_sq(v1n) - 1) < eps); // v1n = bulk_normalize(v1)
        CHECK(abs(weight_nrm_sq(v1u) - 1) < eps);

        CHECK(abs(bulk_nrm_sq(v3) - 56) < eps);
        CHECK(abs(to_val(bulk_nrm(v4 * v3)) - 1.0) < eps);
        CHECK(abs(dot(v4, v3) - 1.0) < eps);
        CHECK(abs(to_val(bulk_nrm(wdg(v4, v3)))) < eps);

        // check inverses - scalar
        // fmt::println("");
        // fmt::println("s1 * inv(s1) = {}", s1 * inv(s1)); // s
        CHECK(abs(to_val(bulk_nrm(s1 * inv(s1))) - 1) < eps);
        CHECK(abs(inv(s1) - rev(s1) / bulk_nrm_sq(s1)) < eps);

        // check inverses - vector
        // fmt::println("v1 * inv(v1) = {}", v1 * inv(v1)); // mv_e
        CHECK(abs(to_val(bulk_nrm(gr0(v1 * inv(v1)))) - 1) < eps);
        CHECK(abs(to_val(bulk_nrm(gr2(v1 * inv(v1)))) - 0) < eps);
        CHECK(abs(to_val(bulk_nrm(gr4(v1 * inv(v1))))) < eps);
        CHECK(abs(to_val(bulk_nrm(inv(v1) - rev(v1) / bulk_nrm_sq(v1)))) < eps);

        // check inverses - bivector
        // fmt::println("b1 * inv(b1) = {}", b1 * inv(b1)); // mv_e
        CHECK(abs(to_val(bulk_nrm(gr0(b1 * inv(b1)))) - 1) < eps);
        CHECK(abs(to_val(bulk_nrm(gr2(b1 * inv(b1)))) - 0) < eps);
        CHECK(abs(to_val(bulk_nrm(gr4(b1 * inv(b1))))) < eps);

        // check inverses - trivector
        // fmt::println("t1 * inv(t1) = {}", t1 * inv(t1)); // mv_e
        CHECK(abs(to_val(bulk_nrm(gr0(t1 * inv(t1)))) - 1) < eps);
        CHECK(abs(to_val(bulk_nrm(gr2(t1 * inv(t1)))) - 0) < eps);
        CHECK(abs(to_val(bulk_nrm(gr4(t1 * inv(t1))))) < eps);


        // check inverses - pseudoscalar
        // due to the degenerate metric there is no inverse of the pseudoscalar

        // check inverses - even-grade multivector
        // fmt::println("mve1 * inv(mve1) = {}", mve1 * inv(mve1)); // mv_e
        CHECK(abs(to_val(bulk_nrm(gr0(mve1 * inv(mve1)))) - 1) < eps);
        CHECK(abs(to_val(bulk_nrm(gr2(mve1 * inv(mve1)))) - 0) < eps);
        CHECK(abs(to_val(bulk_nrm(gr4(mve1 * inv(mve1))))) < eps);

        // check inverses - odd-grade multivector
        // fmt::println("mvu1 * inv(mvu1) = {}", mvu1 * inv(mvu1)); // mv_e
        CHECK(abs(to_val(bulk_nrm(gr0(mvu1 * inv(mvu1)))) - 1) < eps);
        CHECK(abs(to_val(bulk_nrm(gr2(mvu1 * inv(mvu1)))) - 0) < eps);
        CHECK(abs(to_val(bulk_nrm(gr4(mvu1 * inv(mvu1))))) < eps);

        // check inverses - multivector
        // fmt::println("mv1 * inv(mv1) = {}", mv1 * inv(mv1)); // mv
        CHECK(abs(to_val(bulk_nrm(gr0(mv1 * inv(mv1)))) - 1) < eps);
        CHECK(abs(to_val(bulk_nrm(gr1(mv1 * inv(mv1))))) < eps);
        CHECK(abs(to_val(bulk_nrm(gr2(mv1 * inv(mv1))))) < eps);
        CHECK(abs(to_val(bulk_nrm(gr3(mv1 * inv(mv1))))) < eps);
        CHECK(abs(to_val(bulk_nrm(gr4(mv1 * inv(mv1))))) < eps);
        CHECK(abs(to_val(bulk_nrm(gr0(inv(mv1) * mv1))) - 1) < eps); // left and right
                                                                     // inverse are equal
        // fmt::println("");
    }

    TEST_CASE("Vec3dp: operations - regressive inverse rinv")
    {
        fmt::println("Vec3dp: operations - regressive inverse rinv");

        // rinv(u) is the inverse w.r.t. the regressive geometric product rgpr (= ⟇):
        //     u ⟇ rinv(u) == rinv(u) ⟇ u == I_3dp  (pseudoscalar, identity of rgpr)
        // It is the geometric inverse carried into the dual space by the complement:
        //     rinv(u) = l_cmpl(inv(r_cmpl(u))) = r_cmpl(inv(l_cmpl(u)))
        // (pga3dp is even-dim: left/right complements differ, both forms coincide).

        vec3dp v1{2.0, 1.0, 2.0, -2.0};
        bivec3dp b1{-2.3, 1.2, 4.5, 4.1, -2.6, 5.2};
        trivec3dp t1{-2.0, 6.2, 4.0, -12.0};
        pscalar3dp ps1{-4.7};
        mvec3dp_e mve1{scalar3dp{3.2}, b1, ps1};
        mvec3dp_u mvu1{v1, t1};
        mvec3dp mv1{scalar3dp{3.2}, v1, b1, t1, ps1};

        // sum of |coefficients| of (prod - I_3dp); captures all 16 components
        // (a metric-agnostic distance to the pseudoscalar, needed because the
        // degenerate metric makes bulk_nrm/weight_nrm each blind to some grades)
        auto dist_to_I = [](auto const& prod) {
            mvec3dp d = mvec3dp{prod} - I_3dp_mv;
            return std::abs(d.c0) + std::abs(d.c1) + std::abs(d.c2) + std::abs(d.c3) +
                   std::abs(d.c4) + std::abs(d.c5) + std::abs(d.c6) + std::abs(d.c7) +
                   std::abs(d.c8) + std::abs(d.c9) + std::abs(d.c10) + std::abs(d.c11) +
                   std::abs(d.c12) + std::abs(d.c13) + std::abs(d.c14) + std::abs(d.c15);
        };
        // tolerance for the summed-component distance: rounding accumulates over the
        // 16 components and the rgpr/inv flop chain, so use a bound a few orders above
        // machine eps (still ~7 orders below any real geometric signal)
        auto const tol = scaled_tol(1.0e-13);

        // scalar: no rinv (dual to the pseudoscalar having no inv under the
        // degenerate metric)

        // vector
        CHECK(dist_to_I(rgpr(v1, rinv(v1))) < tol);
        CHECK(dist_to_I(rgpr(rinv(v1), v1)) < tol);

        // bivector
        CHECK(dist_to_I(rgpr(b1, rinv(b1))) < tol);

        // trivector
        CHECK(dist_to_I(rgpr(t1, rinv(t1))) < tol);

        // pseudoscalar (has a regressive inverse: dual to the scalar's geometric inv)
        CHECK(dist_to_I(rgpr(ps1, rinv(ps1))) < tol);

        // even-grade multivector
        CHECK(dist_to_I(rgpr(mve1, rinv(mve1))) < tol);

        // odd-grade multivector
        CHECK(dist_to_I(rgpr(mvu1, rinv(mvu1))) < tol);

        // full multivector (left and right regressive inverse coincide)
        CHECK(dist_to_I(rgpr(mv1, rinv(mv1))) < tol);
        CHECK(dist_to_I(rgpr(rinv(mv1), mv1)) < tol);

        // the two even-dim forms produce the same regressive inverse
        CHECK(dist_to_I(rgpr(v1, r_cmpl(inv(l_cmpl(v1))))) < tol);
    }

    TEST_CASE("Vec3dp: operations - bulk_dual, weight_dual")
    {
        fmt::println("Vec3dp: operations - bulk_dual, weight_dual");

        auto s = scalar3dp{5.0};
        auto v = vec3dp{1.0, 2.0, 1.0, 1.0};
        auto B = bivec3dp{-1.0, 2.0, 1.0, -10.0, 20.0, 10.0};
        auto t = trivec3dp{3.0, 6.0, 3.0, 3.0};
        auto ps = pscalar3dp{-5.0};

        auto v2 = vec3dp{3.0, -2.0, 2.0, 5.0};
        auto B2 = bivec3dp{1.0, -2.0, 3.0, -10.0, -20.0, 30.0};

        CHECK(r_bulk_dual(s) == pscalar3dp(to_val(s)));
        CHECK(r_weight_dual(s) == pscalar3dp{0.0});

        CHECK(r_bulk_dual(v) == trivec3dp{1.0, 2.0, 1.0, 0.0});
        CHECK(r_weight_dual(v) == trivec3dp{0.0, 0.0, 0.0, 1.0});

        CHECK(r_bulk_dual(B) == bivec3dp{10.0, -20.0, -10.0, 0.0, 0.0, 0.0});
        CHECK(r_weight_dual(B) == bivec3dp{0.0, 0.0, 0.0, 1.0, -2.0, -1.0});

        CHECK(r_bulk_dual(t) == vec3dp{0.0, 0.0, 0.0, -3.0});
        CHECK(r_weight_dual(t) == vec3dp{-3.0, -6.0, -3.0, 0.0});

        CHECK(r_bulk_dual(ps) == scalar3dp{0.0});
        CHECK(r_weight_dual(ps) == scalar3dp(to_val(ps)));

        // duality of wdg and rwdg based on complements
        CHECK(r_bulk_dual(wdg(v, v2)) == rwdg(r_bulk_dual(v), r_bulk_dual(v2)));
        CHECK(r_bulk_dual(wdg(v, B)) == rwdg(r_bulk_dual(v), r_bulk_dual(B)));
        CHECK(r_bulk_dual(wdg(v, t)) == rwdg(r_bulk_dual(v), r_bulk_dual(t)));
        CHECK(r_bulk_dual(wdg(t, v)) == rwdg(r_bulk_dual(t), r_bulk_dual(v)));
        CHECK(r_bulk_dual(wdg(B, v)) == rwdg(r_bulk_dual(B), r_bulk_dual(v)));
        CHECK(r_bulk_dual(wdg(v, B)) == rwdg(r_bulk_dual(v), r_bulk_dual(B)));
        CHECK(r_bulk_dual(wdg(B, B2)) == rwdg(r_bulk_dual(B), r_bulk_dual(B2)));

        // contractions
        CHECK(l_bulk_contract3dp(v, v2) == rwdg(l_bulk_dual(v), v2));
        CHECK(l_bulk_contract3dp(B, B2) == rwdg(l_bulk_dual(B), B2));
        CHECK(l_bulk_contract3dp(B, v) == rwdg(l_bulk_dual(B), v));

        CHECK(l_weight_contract3dp(v, v2) == rwdg(l_weight_dual(v), v2));
        CHECK(l_weight_contract3dp(B, B2) == rwdg(l_weight_dual(B), B2));
        CHECK(l_weight_contract3dp(B, v) == rwdg(l_weight_dual(B), v));

        CHECK(r_bulk_contract3dp(v, v2) == rwdg(v, r_bulk_dual(v2)));
        CHECK(r_bulk_contract3dp(B, B2) == rwdg(B, r_bulk_dual(B2)));
        CHECK(r_bulk_contract3dp(B, v) == rwdg(B, r_bulk_dual(v)));

        CHECK(r_weight_contract3dp(v, v2) == rwdg(v, r_weight_dual(v2)));
        CHECK(r_weight_contract3dp(B, B2) == rwdg(B, r_weight_dual(B2)));
        CHECK(r_weight_contract3dp(B, v) == rwdg(B, r_weight_dual(v)));

        // expansions
        CHECK(l_weight_expand3dp(v, v2) == wdg(l_weight_dual(v), v2));
        CHECK(l_weight_expand3dp(B, B2) == wdg(l_weight_dual(B), B2));
        CHECK(l_weight_expand3dp(B, v) == wdg(l_weight_dual(B), v));

        CHECK(l_bulk_expand3dp(v, v2) == wdg(l_bulk_dual(v), v2));
        CHECK(l_bulk_expand3dp(B, B2) == wdg(l_bulk_dual(B), B2));
        CHECK(l_bulk_expand3dp(B, v) == wdg(l_bulk_dual(B), v));

        CHECK(r_weight_expand3dp(v, v2) == wdg(v, r_weight_dual(v2)));
        CHECK(r_weight_expand3dp(B, B2) == wdg(B, r_weight_dual(B2)));
        CHECK(r_weight_expand3dp(v, B) == wdg(v, r_weight_dual(B)));

        CHECK(r_bulk_expand3dp(v, v2) == wdg(v, r_bulk_dual(v2)));
        CHECK(r_bulk_expand3dp(B, B2) == wdg(B, r_bulk_dual(B2)));
        CHECK(r_bulk_expand3dp(v, B) == wdg(v, r_bulk_dual(B)));

        // equivalence to the geometric product
        CHECK(r_bulk_dual(s) == rev(s) * I_3dp);
        CHECK(r_bulk_dual(v) == rev(v) * I_3dp);
        CHECK(r_bulk_dual(B) == rev(B) * I_3dp);
        CHECK(r_bulk_dual(t) == rev(t) * I_3dp);
        CHECK(r_bulk_dual(ps) == rev(ps) * I_3dp);
        //
        CHECK(l_bulk_dual(s) == I_3dp * rev(s));
        CHECK(l_bulk_dual(v) == I_3dp * rev(v));
        CHECK(l_bulk_dual(B) == I_3dp * rev(B));
        CHECK(l_bulk_dual(t) == I_3dp * rev(t));
        CHECK(l_bulk_dual(ps) == I_3dp * rev(ps));

        // equivalence to the regressive geometric product
        CHECK(r_weight_dual(s) == rgpr(rrev(s), one_3dp));
        CHECK(r_weight_dual(v) == rgpr(rrev(v), one_3dp));
        CHECK(r_weight_dual(B) == rgpr(rrev(B), one_3dp));
        CHECK(r_weight_dual(t) == rgpr(rrev(t), one_3dp));
        CHECK(r_weight_dual(ps) == rgpr(rrev(ps), one_3dp));
        //
        CHECK(l_weight_dual(s) == rgpr(one_3dp, rrev(s)));
        CHECK(l_weight_dual(v) == rgpr(one_3dp, rrev(v)));
        CHECK(l_weight_dual(B) == rgpr(one_3dp, rrev(B)));
        CHECK(l_weight_dual(t) == rgpr(one_3dp, rrev(t)));
        CHECK(l_weight_dual(ps) == rgpr(one_3dp, rrev(ps)));
    }

    TEST_CASE("Vec3dp: operations - angle I")
    {
        fmt::println("Vec3dp: operations - angle I");

        vec3dp v1{1.0, 0.0, 0.0, 0.0};
        vec3dp v2{bulk_normalize(vec3dp(1.0, 1.0, 0.0, 0.0))};
        vec3dp v3{0.0, 1.0, 0.0, 0.0};
        vec3dp v4{bulk_normalize(vec3dp(-1.0, 1.0, 0.0, 0.0))};
        vec3dp v5{-1.0, 0.0, 0.0, 0.0};
        vec3dp v6{bulk_normalize(vec3dp(-1.0, -1.0, 0.0, 0.0))};
        vec3dp v7{0.0, -1.0, 0.0, 0.0};
        vec3dp v8{bulk_normalize(vec3dp(1.0, -1.0, 0.0, 0.0))};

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
        CHECK(v6 == bulk_normalize(vec3dp(-1.0, -1.0, 0.0, 0.0)));
        CHECK(v7 == bulk_normalize(vec3dp(0.0, -1.0, 0.0, 0.0)));
        CHECK(v8 == bulk_normalize(vec3dp(1.0, -1.0, 0.0, 0.0)));
    }

    TEST_CASE("Vec3dp: operations - angle II")
    {
        fmt::println("Vec3dp: operations - angle II");

        std::vector<std::tuple<double, Vec3dp<double>>> v1;
        std::vector<std::tuple<double, Vec3dp<double>>> v2;
        std::vector<std::tuple<double, Vec3dp<double>>> v3;

        // only positive angles are easy to implement vs. the 2d case

        for (int i = 0; i <= 12; ++i) {
            double phi = i * pi / 12;
            auto c = Vec3dp<double>(std::cos(phi), std::sin(phi), 0.0, 0.0);
            v1.emplace_back(std::make_tuple(phi, c));
            // fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .g},"
            //              " angle={: .4f}",
            //              i, phi, rad2deg(phi), c, angle(e1_3dp, c));
        }
        // fmt::println("");

        for (int i = 0; i <= 12; ++i) {
            double phi = i * pi / 12;
            auto c =
                Vec3dp<double>(std::cos(phi + pi / 2), std::sin(phi + pi / 2), 0.0, 0.0);
            v2.emplace_back(std::make_tuple(phi, c));
            // fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .g},"
            //              " angle={: .4f}",
            //              i, phi, rad2deg(phi), c, angle(e2_3dp, c));
        }
        // fmt::println("");

        for (int i = 0; i <= 12; ++i) {
            double phi = i * pi / 12;
            auto c =
                Vec3dp<double>(std::cos(phi + pi / 4), std::sin(phi + pi / 4), 0.0, 0.0);
            v3.emplace_back(std::make_tuple(phi, c));
            // fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .g},"
            //              " angle={: .4f}",
            //              i, phi, rad2deg(phi), c, angle(e1_3dp + e2_3dp, c));
        }
        // fmt::println("");

        for (auto const& [phi, c] : v1) {
            CHECK(abs(phi - angle(e1_3dp, c)) < eps);
        }
        for (auto const& [phi, c] : v2) {
            CHECK(abs(phi - angle(e2_3dp, c)) < eps);
        }
        auto ref_vec = bulk_normalize(e1_3dp + e2_3dp);
        for (auto const& [phi, c] : v3) {
            CHECK(abs(phi - angle(ref_vec, c)) < eps);
        }
    }


    TEST_CASE("Vec3dp: operations - wedge")
    {
        fmt::println("Vec3dp: operations - wedge");

        vec3dp v1{1.0, 0.0, 0.0, 0.0};
        vec3dp v2{bulk_normalize(vec3dp(1.0, 1.0, 0.0, 0.0))};
        vec3dp v3{0.0, 1.0, 0.0, 0.0};
        vec3dp v4{bulk_normalize(vec3dp(-1.0, 1.0, 0.0, 0.0))};
        vec3dp v5{-1.0, 0.0, 0.0, 0.0};
        vec3dp v6{bulk_normalize(vec3dp(-1.0, -1.0, 0.0, 0.0))};
        vec3dp v7{0.0, -1.0, 0.0, 0.0};
        vec3dp v8{bulk_normalize(vec3dp(1.0, -1.0, 0.0, 0.0))};

        value_t sd = 2.3;
        value_t st = -5.1;
        auto s = scalar3dp{sd};
        auto t = scalar3dp{st};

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

        CHECK(wdg(v1, v1) == bivec3dp{});                     // wdg=0 for collin. vectors
        CHECK(wdg(v1, v2) == -wdg(v2, v1));                   // anticommutative for vect.
        CHECK(wdg(wdg(v1, v2), v3) == wdg(v1, wdg(v2, v3)));  // wdg is associative
        CHECK(wdg(v1, v2 + v3) == wdg(v1, v2) + wdg(v1, v3)); // wdg distributes over add.
        CHECK(wdg(v1 + v2, v3) == wdg(v1, v3) + wdg(v2, v3)); // wdg distributes over add.
        CHECK(wdg(sd * v1, v2) == wdg(v1, sd * v2)); // scalars can be factored out of wdg
        CHECK(wdg(sd * v1, v2) == sd * wdg(v1, v2)); // scalars can be factored out of wdg
        CHECK(wdg(s, t) == wdg(t, s));   // wdg between scalars equivalent to scalar mult.
        CHECK(wdg(s, v1) == wdg(v1, s)); // wdg between scalar and vector
        CHECK(wdg(s, v1) == sd * v1);    // wdg between scalar and vector

        CHECK(abs(bulk_nrm(wdg(v1, v1)) - sin(angle(v1, v1))) < eps);
        CHECK(abs(bulk_nrm(wdg(v1, v2)) - sin(angle(v1, v2))) < eps);
        CHECK(abs(bulk_nrm(wdg(v1, v3)) - sin(angle(v1, v3))) < eps);
        CHECK(abs(bulk_nrm(wdg(v1, v4)) - sin(angle(v1, v4))) < eps);
        CHECK(abs(bulk_nrm(wdg(v1, v5)) - sin(angle(v1, v5))) < eps);
        CHECK(abs(bulk_nrm(wdg(v1, v6)) - sin(angle(v1, v6))) < eps);
        CHECK(abs(bulk_nrm(wdg(v1, v7)) - sin(angle(v1, v7))) < eps);
        CHECK(abs(bulk_nrm(wdg(v1, v8)) - sin(angle(v1, v8))) < eps);
    }

    TEST_CASE("Vec3dp: operations - project / reject / reflect")
    {
        fmt::println("Vec3dp: operations - project / reject / reflect");

        vec3dp v1{5, 1, 1, 0};
        vec3dp v2{2, 2, 1, 0};


        // vectors (=directions) projected and rejected
        vec3dp v3{project_onto(v1, v2)};
        vec3dp v4{reject_from(v1, v2)};
        CHECK(v3 + v4 == v1);
        CHECK(std::abs(to_val(dot(v3, v4))) <= eps);

        fmt::println("v1  = {: .4f}, bulk_nrm(v1) = {: .4f}", v1, bulk_nrm(v1));
        fmt::println("v2  = {: .4f}, bulk_nrm(v2) = {: .4f}", v2, bulk_nrm(v2));
        fmt::println("");
        fmt::println("v3 = project_onto(v1, v2) = {: .4f}, bulk_nrm(v3) = {: .4f}", v3,
                     bulk_nrm(v3));
        fmt::println("v4 = reject_from(v1, v2)  = {: .4f}, bulk_nrm(v4) = {: .4f}", v4,
                     bulk_nrm(v4));
        fmt::println("v3 + v4              = {: .4f}, bulk_nrm(v3 + v4) = {: .4f}",
                     v3 + v4, bulk_nrm(v3 + v4));
        fmt::println("");

        // points
        vec3dp p1{5, 1, 1, 1};
        vec3dp p2{2, 2, 1, 1};

        // points projected onto and rejected from line
        bivec3dp B{e41_3dp};

        vec3dp p3{project_onto(p1, B)};
        vec3dp p3v{project_onto(v1, B)};
        vec3dp v5{reject_from(p1, B)};
        CHECK(p1 == p3 + v5);
        CHECK(dot(p3, v5) == 0);

        fmt::println("p3 = project_onto(p1,B) = {: .4f}, bulk_nrm(p3)  = {: .4f}", p3,
                     bulk_nrm(p3));
        fmt::println("v5 = reject_from(p1,B)  = {: .4f}, bulk_nrm(p3)  = {: .4f}", v5,
                     bulk_nrm(v5));
        fmt::println("p3v  = {: .4f}, bulk_nrm(p3v) = {: .4f}", p3v, bulk_nrm(p3v));
        fmt::println("");

        // project a line on a plane
        auto l = unitize(wdg(vec3dp{1, 1, 1, 1}, vec3dp{1, -2, 3, 1}));

        // plane
        trivec3dp t{e431_3dp};

        auto lp = project_onto(l, t);
        fmt::println("l  = {: .4f}", l);
        fmt::println("t  = {: .4f}", t);
        fmt::println("lp = {: .4f}", lp);
        fmt::println("");


        // point to reflect
        auto v = vec3dp{1, 3, 1, 1};
        auto vr = vec3dp{1, -3, 1, 1};

        // fmt::println("");
        // fmt::println("v = {}", v);
        // fmt::println("reflect_on(v, t) = {}", reflect_on(v, t));
        // fmt::println("unitize(reflect_on(v, t)) = {}", unitize(reflect_on(v, t)));
        // fmt::println("vr = {}", vr);
        // fmt::println("");

        CHECK(reflect_on(v, t) == vr);

        // line to reflect
        p1 = vec3dp{1, 1, 0, 1};
        p2 = vec3dp{3, 2, 0, 1};
        auto p1r = vec3dp{1, -1, 0, 1};
        auto p2r = vec3dp{3, -2, 0, 1};
        auto l12 = wdg(p1, p2);
        auto l12r = wdg(p1r, p2r);
        auto lu12 = unitize(wdg(p1, p2));
        auto lu12r = unitize(wdg(p1r, p2r));

        // fmt::println("");
        // fmt::println("l12 = {}, att(l12) = {}", l12, att(l12));
        // fmt::println("l12r = {}, att(l12r) = {}", l12r, att(l12r));
        // fmt::println("lu12 = {}, att(lu12) = {}", lu12, att(lu12));
        // fmt::println("lu12r = {}, att(lu12r) = {}", lu12r, att(lu12r));
        // fmt::println("");

        CHECK(reflect_on(l12, t) == l12r);
        CHECK(reflect_on(lu12, t) == lu12r);

        // plane to reflect
        p3 = vec3dp{1, 1, 1, 1};
        auto p3r = vec3dp{1, -1, 1, 1};
        auto p123 = unitize(wdg(-l12, p3));
        auto p123r = unitize(wdg(l12r, p3r));

        // fmt::println("");
        // fmt::println("p123 = {}, att(p123) = {}", p123, att(p123));
        // fmt::println("p123r = {}, att(p123r) = {}", p123r, att(p123r));
        // fmt::println("");

        CHECK(reflect_on(p123, t) == p123r);


        // point reflected on a plane
        vec3dp p{4, 1, 1, 1};
        CHECK(reflect_on(p, zx_3dp) == vec3dp{4, -1, 1, 1});

        // coordinate axis reflected on perpendicular base planes yield their negatives
        CHECK(reflect_on(x_axis_3dp, yz_3dp) == -x_axis_3dp);
        CHECK(reflect_on(y_axis_3dp, zx_3dp) == -y_axis_3dp);
        CHECK(reflect_on(z_axis_3dp, xy_3dp) == -z_axis_3dp);

        // lines parallel to coordinate axis after reflexion:
        // remain parallel, have same orientation, but are on other side of axis
        p1 = vec3dp{0, 1, 1, 1};
        p2 = vec3dp{1, 1, 1, 1};
        l12 = unitize(wdg(p1, p2)); // l12 = BiVec3dp(1, 0, 0, 0, 1, -1)
        p1r = reflect_on(p1, zx_3dp);
        p2r = reflect_on(p2, zx_3dp);
        l12r = unitize(wdg(p1r, p2r)); // l12r = BiVec3dp(1, 0, 0, 0, 1, 1)
        auto basept = unitize(rwdg(l12, yz_3dp));
        auto baseptr = unitize(rwdg(l12r, yz_3dp));

        // fmt::println("");
        // fmt::println("p1  = {},  p2 = {}", p1, p2);
        // fmt::println("p1r = {}, p2r = {}", p1r, p2r);
        // fmt::println("");
        // fmt::println("l12 = {}, att(l12) = {}", l12, att(l12));
        // fmt::println("l12r = {}, att(l12r) = {}", l12r, att(l12r));
        // fmt::println("");
        // fmt::println("basept  = {}", basept);
        // fmt::println("baseptr = {}", baseptr);
        // fmt::println("");

        CHECK(p1r == vec3dp{0, -1, 1, 1});
        CHECK(p2r == vec3dp{1, -1, 1, 1});
        CHECK(reflect_on(l12, zx_3dp) == bivec3dp{1, 0, 0, 0, 1, 1});
        CHECK(reflect_on(l12, xy_3dp) == bivec3dp{1, 0, 0, 0, -1, -1});
        CHECK(basept == vec3dp{0, 1, 1, 1});
        CHECK(baseptr == vec3dp{0, -1, 1, 1});

        // a coordinate plane reflected on itself changes orientation, i.e. direction of
        // its normal vector!
        CHECK(reflect_on(yz_3dp, yz_3dp) == -yz_3dp);
        CHECK(reflect_on(zx_3dp, zx_3dp) == -zx_3dp);
        CHECK(reflect_on(xy_3dp, xy_3dp) == -xy_3dp);

        // a plane with a given distance to the origin, reflected on a plane parallel to
        // itself containing the origin, changes orientation and has the same distance to
        // the origin after the reflection
        p3 = {1, 1, 0, 1};
        p123 = unitize(wdg(wdg(p1, p2), p3)); // TriVec3dp(0, 1, 0, -1)
        p123r = reflect_on(p123, zx_3dp);     // TriVec3dp(-0, -1, -0, -1)

        auto s123 = sup(p123);   // point in p123 that is closest to the origin
        auto s123r = sup(p123r); // point in p123r that is closest to the origin

        // fmt::println("");
        // fmt::println("p123  = {}", p123);
        // fmt::println("p123r = {}", p123r);
        // fmt::println("att(p123)  = {}", att(p123));
        // fmt::println("att(p123r) = {}", att(p123r));
        // fmt::println("sup(p123)  = {}", s123);
        // fmt::println("sup(p123r) = {}", s123r);
        // fmt::println("");

        CHECK(p123.x == -p123r.x); // minus sign is the mirrored normal
        CHECK(p123.y == -p123r.y);
        CHECK(p123.z == -p123r.z);
        CHECK(p123.w == p123r.w);  // distance to origin is unchanged
        CHECK(s123.y == -s123r.y); // just the sign has changed
        CHECK(att(p123) == -att(p123r));

        // reflect planes on planes directly
        CHECK(reflect_on(e423_3dp + e412_3dp, e412_3dp) == e423_3dp - e412_3dp);
    }

    TEST_CASE("Vec3dp: operations - reflect in plane (=trivec)")
    {
        fmt::println("Vec3dp: operations - reflect in plane (=trivec)");

        CHECK(reflect_on(x_dir_3dp, yz_3dp) == -x_dir_3dp);
        CHECK(reflect_on(y_dir_3dp, zx_3dp) == -y_dir_3dp);
        CHECK(reflect_on(z_dir_3dp, xy_3dp) == -z_dir_3dp);

        CHECK(reflect_on(vec3dp{1, 0, 0, 1}, yz_3dp) == vec3dp{-1, 0, 0, 1});
        CHECK(reflect_on(vec3dp{0, 1, 0, 1}, zx_3dp) == vec3dp{0, -1, 0, 1});
        CHECK(reflect_on(vec3dp{0, 0, 1, 1}, xy_3dp) == vec3dp{0, 0, -1, 1});

        CHECK(reflect_on(x_axis_3dp, yz_3dp) == -x_axis_3dp);
        CHECK(reflect_on(y_axis_3dp, zx_3dp) == -y_axis_3dp);
        CHECK(reflect_on(z_axis_3dp, xy_3dp) == -z_axis_3dp);

        CHECK(reflect_on(trivec3dp{1, 0, 0, 1}, yz_3dp) == trivec3dp{-1, 0, 0, 1});
        CHECK(reflect_on(trivec3dp{0, 1, 0, 1}, zx_3dp) == trivec3dp{0, -1, 0, 1});
        CHECK(reflect_on(trivec3dp{0, 0, 1, 1}, xy_3dp) == trivec3dp{0, 0, -1, 1});
    }

    TEST_CASE("Vec3dp: operations - rotations")
    {
        fmt::println("Vec3dp: operations - rotations");

        {
            std::vector<std::tuple<double, Vec3dp<double>>> v;

            // fmt::println("");
            for (int i = -12; i <= 12; ++i) {
                double phi = i * pi / 12;
                auto c = vec3dp(std::cos(phi), std::sin(phi), 0.0, 0.0);
                auto d = move3dp(x_dir_3dp, get_motor(z_axis_3dp, phi));
                v.emplace_back(std::make_tuple(phi, c));
                // fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .3f},"
                //              " angle={: .4f}",
                //              i, phi, rad2deg(phi), c, rad2deg(angle(e1_3dp, c)));
                // fmt::println("                                  d={: .3f}", d);
                CHECK(c == d);
            }
        }

        {

            // rotations in a plane (using motors)
            std::vector<std::tuple<double, Vec3dp<double>>> v;

            // fmt::println("");
            for (int i = -12; i <= 12; ++i) {
                double phi = i * pi / 12;
                auto c = vec3dp(std::cos(phi), std::sin(phi), 0.0, 1.0);
                // auto b = bivec3dp(std::cos(phi), std::sin(phi), 0.0, 0.0, 0.0, 0.0);
                // auto t = trivec3dp(std::cos(phi), std::sin(phi), 0.0, 0.0);
                v.emplace_back(std::make_tuple(phi, c));
                // fmt::println("   i={: 3}: phi={: .4f}, phi={: 4.0f}°, c={: .3f},"
                //              " angle={: .4f}, b={: .3f}",
                //              i, phi, rad2deg(phi), c, angle(e1_3dp, c), b);
                CHECK(c == move3dp(e1_3dp + O_3dp, get_motor(e43_3dp, phi)));
                // CHECK(b == move3dp(b, get_motor(e43_3dp, phi)));
                // CHECK(t == move3dp(t, get_motor(e43_3dp, phi)));

                // check rotate optimization (use points on the projective plan)
                CHECK(move3dp(e1_3dp + O_3dp, get_motor(e43_3dp, phi)) ==
                      move3dp_opt(e1_3dp + O_3dp, get_motor(e43_3dp, phi)));

                // rotation of a ega3dp multivector is to rotate the vector and
                // trivector parts; rotation plane bivector,scalar and pscalar should be
                // unchanged

                // auto mv_rev = mvec3dp{scalar3dp{4.0}, e1_3dp + O_3dp, e41_3dp,
                // e423_3dp,
                //                       pscalar3dp{-2.0}};
                // auto mv_rot = mvec3dp{scalar3dp{4.0}, c, b, t, pscalar3dp{-2.0}};
                // CHECK(mv_rot == move3dp(mv_rev, get_motor(e43_3dp, phi)));
            }

            // check same rotation applied to many points
            std::vector<Vec3dp<double>> vec_ref(100);
            std::vector<Vec3dp<double>> vec_rot(100);
            std::vector<Vec3dp<double>> vec_rot_calc(100);

            // prepare for checking vector-based rotation (after the loop)
            double phi = pi / 12;
            for (size_t i = 0; i < 100; ++i) {
                vec_ref.push_back(e1_3dp);
                vec_rot.emplace_back(move3dp(e1_3dp, get_motor(e43_3dp, phi)));
            }

            vec_rot_calc = move3dp(vec_ref, get_motor(e43_3dp, phi));
            for (size_t i = 0; i < 100; ++i) {
                CHECK(vec_rot_calc[i] == vec_rot[i]);
            }
        }

        fmt::println("");
    }


    TEST_CASE("Vec3dp: operations - simple rotation")
    {
        fmt::println("Vec3dp: operations - simple rotation");

        // rotation in e431 plane, normalized rotation axis is showing in e2 direction
        auto const axis = unitize(wdg(vec3dp{1, 0, 1, 1}, vec3dp{1, 1, 1, 1}));
        auto const phi = deg2rad(90);
        auto const X0 = vec3dp{0, 0, 2, 1};
        auto const dx = vec3dp{1, 0, -1, 0};
        auto const nrm_dx = bulk_nrm(dx);

        auto const M_rot = get_motor(axis, phi);
        auto const M_tra = get_motor(dx);
        auto const X_rot = move3dp(X0, M_rot);
        auto const X_tra = move3dp(X0, M_tra);

        fmt::println("axis = {}", axis);
        fmt::println("phi  = {}", phi);
        fmt::println("X0   = {}", X0);
        fmt::println("");
        fmt::println("M_rot    = {}", M_rot);
        fmt::println("X_rot    = {}", X_rot);
        fmt::println("");
        fmt::println("M_tra    = {}", M_tra);
        fmt::println("X_tra    = {}", X_tra);
        fmt::println("");
        fmt::println("phi/2*I_3dp = {}", phi / 2 * I_3dp);
        fmt::println("rgpr(phi/2*I_3dp,axis) = {}", rgpr(phi / 2 * I_3dp, axis));
        fmt::println("rgpr(axis,axis) = {}", rgpr(axis, axis));
        fmt::println("");
        fmt::println("rgpr(nrm_dx/2,axis) = {}", rgpr(nrm_dx / 2.0, axis));
        fmt::println("r_weight_dual(axis) = {}", r_weight_dual(axis));
        fmt::println("");

        CHECK(X_rot == vec3dp{2.0, 0.0, 2.0, 1.0});
        CHECK(X_tra == vec3dp{1.0, 0.0, 1.0, 1.0});
        //
        CHECK(rgpr(axis, rrev(axis)) == mvec3dp_e(pscalar3dp(1.0)));
        CHECK(rgpr(axis, axis) == mvec3dp_e(pscalar3dp(-1.0)));

        fmt::println("");
    }

    TEST_CASE("Vec3dp: operations - vanishing points, plane at infinity")
    {
        fmt::println("Vec3dp: operations - vanishing points, plane at infinity");

        // simple line
        auto const line = unitize(wdg(vec3dp{1, 0, 1, 1}, vec3dp{1, 1, 1, 1}));

        // horizon = plane at infinity (H_3dp = rmpl(O_3dp) = e321_3dp)

        // vanishing point vp = intersection of line with horizon plane
        auto vp = rgpr(line, H_3dp);

        fmt::println("");
        fmt::println("vp      = {}", vp);
        fmt::println("gr1(vp) = {}", gr1(vp)); // this is what we are looking for
        fmt::println("gr3(vp) = {}", gr3(vp));

        CHECK(gr1(vp) == vec3dp{0.0, 1.0, 0.0, 0.0}); // e2 direction
        CHECK(gr3(vp) == trivec3dp{});                // no plane part

        fmt::println("");
    }

    TEST_CASE("Vec3dp: operations - different kinds of lines")
    {
        fmt::println("Vec3dp: operations - different kinds of lines");

        // simple line defined by two points in e1 direction
        auto const l1 = unitize(wdg(vec3dp{0, 1, -1, 1}, vec3dp{1, 1, -1, 1}));

        // line defined by containing the first point and the direction is identical
        // (what Dorst calls a "vanishing line", because it contains a point at infinity)
        CHECK(unitize(wdg(vec3dp{0, 1, -1, 1}, e1_3dp)) == l1);

        // simple line in e2 direction
        auto const l2 = unitize(wdg(vec3dp{1, 0, 1, 1}, vec3dp{1, 1, 1, 1}));
        CHECK(unitize(wdg(vec3dp{1, 0, 1, 1}, e2_3dp)) == l2);

        // line l1 + l2
        auto const l3 = unitize(l1 + l2);

        // let's take an non-blade bivector now
        auto const l4 = wdg(e1_3dp - e3_3dp, e2_3dp) + wdg(e4_3dp, e3_3dp);

        // horizon = plane at infinity (H_3dp = rmpl(O_3dp) = e321_3dp)
        // vanishing point vp1 = intersection of line with horizon plane
        // => results in a direction towards infinity, not a localized point!
        auto vp1 = rgpr(l1, H_3dp);
        auto vp2 = rgpr(l2, H_3dp);
        auto vp3 = rgpr(l3, H_3dp);

        fmt::println("");
        fmt::println("l1  = {: 5.3f}, att(l1) = {: 5.3f}, sup(l1) = {: 5.3f}", l1,
                     att(l1), sup(l1));
        fmt::println("l2  = {: 5.3f}, att(l2) = {: 5.3f}, sup(l2) = {: 5.3f}", l2,
                     att(l2), sup(l2));
        // l3 is the SUM of two lines, and in 4d that is not a line again: wdg(l3,l3) is
        // 2, not 0. sup() would project the origin onto a subspace that does not exist
        CHECK(!is_simple(l3));
        fmt::println(
            "l3  = {: 5.3f}, att(l3) = {: 5.3f}, sup(l3) -> rejected: not a line", l3,
            att(l3));
#if defined(_HD_GA_EXTENDED_TEST_BLADE_TARGET)
        CHECK_THROWS(sup(l3));
#endif
        // l4 is NOT a line: sup() projects the origin onto it, and there is no subspace
        // to project onto, so the blade guard rejects it (its attitude still prints)
        CHECK(!is_simple(l4));
        fmt::println(
            "l4  = {: 5.3f}, att(l4) = {: 5.3f}, sup(l4) -> rejected: not a line", l4,
            att(l4));
#if defined(_HD_GA_EXTENDED_TEST_BLADE_TARGET)
        CHECK_THROWS(sup(l4));
#endif
        fmt::println("");
        fmt::println("vp1 = {: 5.3f}", vp1);
        fmt::println("vp2 = {: 5.3f}", vp2);
        fmt::println("vp3 = {: 5.3f}", vp3);
        fmt::println("");
        fmt::println("rgpr(l1,l1) = {: 5.3f}", rgpr(l1, l1));
        fmt::println("rgpr(l1,rrev(l1)) = {: 5.3f}", rgpr(l1, rrev(l1)));
        fmt::println("rwdg(l1,l1) = {: 5.3f}", rwdg(l1, l1));
        fmt::println("rcmt(l1,l1) = {: 5.3f}", rcmt(l1, l1));
        fmt::println("rdot(l1,l1) = {: 5.3f}", rdot(l1, l1));
        fmt::println("");
        fmt::println("rgpr(l4,l4) = {: 5.3f}", rgpr(l4, l4));
        fmt::println("rgpr(l4,rrev(l4)) = {: 5.3f}", rgpr(l4, rrev(l4)));
        fmt::println("rwdg(l4,l4) = {: 5.3f}", rwdg(l4, l4));
        fmt::println("rcmt(l4,l4) = {: 5.3f}", rcmt(l4, l4));
        fmt::println("rdot(l4,l4) = {: 5.3f}", rdot(l4, l4));
        fmt::println("");

        CHECK(gr1(vp1) == e1_3dp);
        CHECK(gr1(vp2) == e2_3dp);

        fmt::println("");
    }

    TEST_CASE("Vec3dp: operations - test point lies in plane")
    {
        fmt::println("Vec3dp: operations - test point in plane");

        // plane is e431 plane (bivector of the plane is e31)
        auto const plane1 = e431_3dp;
        // plane is parallel to e431 plane (defined by three points in the new plane)
        auto const plane2 = unitize(
            wdg(wdg(vec3dp{0, 1, 0, 1}, vec3dp{1, 1, 0, 1}), vec3dp{1, 1, -1, 1}));

        // alternative way to shift the plane:
        // shift a plane with its reference point in a direction x,
        // while keeping the same orientation:
        // 1.) pl = P ^ u ^ v
        // 2.) pl_shifted = P ^ u ^ v + x ^ u ^ v = (P + x) ^ (u ^ v)
        //
        // see Browne, "Grassmann Algebra": a vector acts as carrier of points
        //                                  a bivector acts as carrier of lines
        //                                  a trivector acts as carrier of planes
        auto const x = vec3dp{0, 1, 0, 0};
        CHECK(plane2 == plane1 + wdg(x, e31_3dp));

        // point P
        auto const P1 = vec3dp{2.0, 0.0, 1.0, 1.0};
        auto const P2 = vec3dp{2.0, 1.0, 1.0, 1.0};

        // P = O + p is in plane, if wp == 0 (=> p is part of the trivector of the plane)
        auto wp11 = wdg(plane1, P1);
        auto wp12 = wdg(plane1, P2);
        auto wp21 = wdg(plane2, P1);
        auto wp22 = wdg(plane2, P2);

        fmt::println("");
        fmt::println("plane1      = {}", plane1);
        fmt::println("plane2      = {}", plane2);
        fmt::println("");
        fmt::println("P1      = {}", P1);
        fmt::println("P2      = {}", P2);
        fmt::println("");
        fmt::println("wp11      = {}", wp11);
        fmt::println("wp12      = {}", wp12);
        fmt::println("");
        fmt::println("wp21      = {}", wp21);
        fmt::println("wp22      = {}", wp22);

        CHECK(wp11 == 0.0); // == works because scalar_t can be compared to raw values
        CHECK(wp12 != 0.0);
        CHECK(wp21 != 0.0);
        CHECK(wp22 == 0.0);

        fmt::println("");
    }

    TEST_CASE("Vec3dp: operations - rotation + translation combined")
    {
        fmt::println("Vec3dp: operations - rotation + translation combined");

        // three points representing two lines l0=(p0,p1), l1 = (p0,p2)
        auto const p0 = vec3dp{0, 0, -1, 1};
        auto const p1 = vec3dp{1, 0, 1, 1};
        auto const p2 = vec3dp{0, 1, 0, 1};

        auto vp = std::vector<vec3dp>{p0, p1, p2};


        auto phi = deg2rad(15);           // turning angle
        auto B = e42_3dp + 0.5 * e43_3dp; // turning axis (a bivector)
        auto t = vec3dp{-2, 1, 1, 0};     // translation vector

        // stepwise movement: turn around turning axis by 15°, then shift by t
        auto m_rot = get_motor(B, phi);
        auto m_tra = get_motor(t);

        auto m_rt_c = rgpr(m_tra, m_rot); // concatenation: translation after rotation
        auto m_tr_c = rgpr(m_rot, m_tra); // concatenation: rotation after translation
                                          // sequence matters!

        auto vr = move3dp(vp, m_rot);
        auto vt = move3dp(vp, m_tra);
        auto vrt = move3dp(vr, m_tra);
        auto vtr = move3dp(vt, m_rot);
        auto vrt_c = move3dp(vp, m_rt_c);
        auto vtr_c = move3dp(vp, m_tr_c);

        fmt::println("m_rot  = {: 5.3f}", m_rot);
        fmt::println("m_tra  = {: 5.3f}", m_tra);
        fmt::println("m_rt_c = rgpr(m_tra,m_rot)  = {: 5.3f}", m_rt_c);
        fmt::println("m_tr_c = rgpr(m_rot,m_tra)  = {: 5.3f}", m_tr_c);
        fmt::println("");
        fmt::println("vp     = {: 5.3f}", fmt::join(vp, ", "));
        fmt::println("vr     = {: 5.3f}", fmt::join(vr, ", "));
        fmt::println("vt     = {: 5.3f}", fmt::join(vt, ", "));
        fmt::println("");
        fmt::println("vrt    = {: 5.3f}", fmt::join(vrt, ", "));
        fmt::println("vrt_c  = {: 5.3f}", fmt::join(vrt_c, ", "));
        fmt::println("");
        fmt::println("vtr    = {: 5.3f}", fmt::join(vtr, ", "));
        fmt::println("vtr_c  = {: 5.3f}", fmt::join(vtr_c, ", "));
        fmt::println("");

        CHECK(vrt == vrt_c); // same result stepwise or combined
        CHECK(vtr == vtr_c); // same result stepwise or combined

        fmt::println("m_rot                          = {: 5.3f}", m_rot);
        fmt::println("rrev(m_rot)                    = {: 5.3f}", rrev(m_rot));
        fmt::println("rgpr(m_rot, rrev(m_rot))       = {: 5.3f}",
                     rgpr(m_rot, rrev(m_rot)));
        fmt::println("gr4(rgpr(m_rot, rrev(m_rot)))  = {: 5.3f}",
                     rgpr(m_rot, rrev(m_rot)));
        fmt::println("gr4(rgpr(rrev(m_rot),m_rot))  = {: 5.3f}",
                     rgpr(rrev(m_rot), m_rot));
        // rotors in pga multiply to the pseudoscalar as neutral element of rgpr(),
        // not to 1 (which is the neutral element of gpr()) like in ega
        CHECK(gr0(rgpr(m_rot, rrev(m_rot))) == scalar3dp{});
        CHECK(gr2(rgpr(m_rot, rrev(m_rot))) == bivec3dp{});
        CHECK(gr4(rgpr(m_rot, rrev(m_rot))) == pscalar3dp{1.0});

        CHECK(gr0(rgpr(rrev(m_rot), m_rot)) == scalar3dp{});
        CHECK(gr2(rgpr(rrev(m_rot), m_rot)) == bivec3dp{});
        CHECK(gr4(rgpr(rrev(m_rot), m_rot)) == pscalar3dp{1.0});


        fmt::println("");
    }

    TEST_CASE("Vec3dp: operations - rotation + translation combined (screw motion)")
    {
        fmt::println(
            "Vec3dp: operations - rotation + translation combined (screw motion)");

        auto axis = x_axis_3dp + 0.3 * y_axis_3dp; // axis direction
        auto theta = deg2rad(180);                 // = will turn to neg. direction
        auto d = 2.0;                              // = dist d for half a turn
        auto t =
            bulk_normalize(att(axis)) * d; // vector t in direction of axis with length d

        auto vp = vec3dp{0, 1, 0, 1}; // reference point for transformation

        auto m_rot = get_motor(axis, theta);
        auto m_tra = get_motor(t);
        auto m_c = get_motor(axis, theta, d);

        auto m_rt_c = rgpr(m_tra, m_rot); // concatenation: translation after rotation
        auto m_tr_c = rgpr(m_rot, m_tra); // concatenation: rotation after translation
                                          // sequence does not matter for screw motion

        auto vr = move3dp(vp, m_rot);
        auto vt = move3dp(vp, m_tra);
        auto vrt = move3dp(vr, m_tra);
        auto vtr = move3dp(vt, m_rot);
        auto vrt_c = move3dp(vp, m_rt_c);
        auto vtr_c = move3dp(vp, m_tr_c);
        auto v_c = move3dp(vp, m_c);

        fmt::println("m_rot                      = {: 5.3f}", m_rot);
        fmt::println("m_tra                      = {: 5.3f}", m_tra);
        fmt::println("m_rt_c = rgpr(m_tra,m_rot) = {: 5.3f}", m_rt_c);
        fmt::println("m_tr_c = rgpr(m_rot,m_tra) = {: 5.3f}", m_tr_c);
        fmt::println("m_c                        = {: 5.3f}", m_c);
        fmt::println("");
        fmt::println("vp     = {: 5.3f}", vp, ", ");
        fmt::println("vr     = {: 5.3f}", vr, ", ");
        fmt::println("t      = {: 5.3f}", t, ", ");
        fmt::println("vt     = {: 5.3f}", vt, ", ");
        fmt::println("");
        fmt::println("vrt    = {: 5.3f}", vrt, ", ");
        fmt::println("vrt_c  = {: 5.3f}", vrt_c, ", ");
        fmt::println("vtr    = {: 5.3f}", vtr, ", ");
        fmt::println("vrt_c  = {: 5.3f}", vtr_c, ", ");
        fmt::println("");
        fmt::println("v_c    = {: 5.3f}", v_c, ", ");

        CHECK(vrt == vrt_c); // same result stepwise or combined
        CHECK(vtr == vtr_c); // same result stepwise or combined
        CHECK(vtr_c == v_c); // same result stepwise or combined
        CHECK(vrt_c == v_c); // same result stepwise or combined

        fmt::println("");
    }

    ////////////////////////////////////////////////////////////////////////////////
    // MVec3dp<T> basic test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("MVec3dp: default init")
    {
        fmt::println("MVec3dp: default init");
        // default initialization
        mvec3dp v;
        // fmt::println("   v = {}", v);
        CHECK(abs(v.c0) < eps);
        CHECK(abs(v.c1) < eps);
        CHECK(abs(v.c2) < eps);
        CHECK(abs(v.c3) < eps);
        CHECK(abs(v.c4) < eps);
        CHECK(abs(v.c5) < eps);
        CHECK(abs(v.c6) < eps);
        CHECK(abs(v.c7) < eps);
        CHECK(abs(v.c8) < eps);
        CHECK(abs(v.c9) < eps);
        CHECK(abs(v.c10) < eps);
        CHECK(abs(v.c11) < eps);
        CHECK(abs(v.c12) < eps);
        CHECK(abs(v.c13) < eps);
        CHECK(abs(v.c14) < eps);
        CHECK(abs(v.c15) < eps);
    }
    TEST_CASE("MVec3dp: with curly braced intializer")
    {
        fmt::println("MVec3dp: with curly braced intializer");
        // default initialization
        mvec3dp v{0.0, 1.0, 2.0, 3.0, 23.0, 31.0, 12.0, 123.0,
                  0.0, 1.0, 2.0, 3.0, 23.0, 31.0, 12.0, 123.0};
        // fmt::println("   v = {}", v);
        CHECK(abs(v.c0 - 0.0) < eps);
        CHECK(abs(v.c1 - 1.0) < eps);
        CHECK(abs(v.c2 - 2.0) < eps);
        CHECK(abs(v.c3 - 3.0) < eps);
        CHECK(abs(v.c4 - 23.0) < eps);
        CHECK(abs(v.c5 - 31.0) < eps);
        CHECK(abs(v.c6 - 12.0) < eps);
        CHECK(abs(v.c7 - 123.0) < eps);
        CHECK(abs(v.c8 - 0.0) < eps);
        CHECK(abs(v.c9 - 1.0) < eps);
        CHECK(abs(v.c10 - 2.0) < eps);
        CHECK(abs(v.c11 - 3.0) < eps);
        CHECK(abs(v.c12 - 23.0) < eps);
        CHECK(abs(v.c13 - 31.0) < eps);
        CHECK(abs(v.c14 - 12.0) < eps);
        CHECK(abs(v.c15 - 123.0) < eps);
    }

    TEST_CASE("MVec3dp: cp ctor & cp assign incl. type deduction")
    {
        fmt::println("MVec3dp: cp ctor & cp assign incl. type deduction");
        // default initialization
        mvec3dp v1{
            0.0, 1.0, 2.0, 3.0,  23.0, 31.0, 12.0, 123.0, 0.0,
            1.0, 2.0, 3.0, 23.0, 31.0, 12.0, 123.0}; // init with double (type deduction)

        mvec3dp v2{v1};   // cp ctor
        mvec3dp v3 = v2;  // cp assign
        mvec3dp v4 = -v3; // cp assign with unary minus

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
        CHECK(abs(v2.c8 - 0.0) < eps);
        CHECK(abs(v2.c9 - 1.0) < eps);
        CHECK(abs(v2.c10 - 2.0) < eps);
        CHECK(abs(v2.c11 - 3.0) < eps);
        CHECK(abs(v2.c12 - 23.0) < eps);
        CHECK(abs(v2.c13 - 31.0) < eps);
        CHECK(abs(v2.c14 - 12.0) < eps);
        CHECK(abs(v2.c15 - 123.0) < eps);

        CHECK(abs(v3.c0 - 0.0) < eps);
        CHECK(abs(v3.c1 - 1.0) < eps);
        CHECK(abs(v3.c2 - 2.0) < eps);
        CHECK(abs(v3.c3 - 3.0) < eps);
        CHECK(abs(v3.c4 - 23.0) < eps);
        CHECK(abs(v3.c5 - 31.0) < eps);
        CHECK(abs(v3.c6 - 12.0) < eps);
        CHECK(abs(v3.c7 - 123.0) < eps);
        CHECK(abs(v3.c8 - 0.0) < eps);
        CHECK(abs(v3.c9 - 1.0) < eps);
        CHECK(abs(v3.c10 - 2.0) < eps);
        CHECK(abs(v3.c11 - 3.0) < eps);
        CHECK(abs(v3.c12 - 23.0) < eps);
        CHECK(abs(v3.c13 - 31.0) < eps);
        CHECK(abs(v3.c14 - 12.0) < eps);
        CHECK(abs(v3.c15 - 123.0) < eps);

        CHECK(v4 == -v3);

        // check direct assignment operators (sequence of tests decisive!)
        CHECK((v3 += v2) == 2.0 * v1);
        CHECK((v3 -= v1) == v1);
        CHECK((v3 *= 2.0) == 2.0 * v1);
        CHECK((v3 /= 2.0) == v1);
    }

    TEST_CASE("MVec3dp: defining basic types and ctor checks")
    {
        fmt::println("MVec3dp: defining basic types and ctor checks");

        auto s = scalar3dp{5.0};
        auto v = vec3dp{1.0, 2.0, 3.0, 1.0};
        auto B = bivec3dp{-1.0, 2.0, 1.0, -10.0, 20.0, 10.0};
        auto t = trivec3dp{3.0, 6.0, 9.0, 3.0};
        auto ps = pscalar3dp{-5.0};

        auto mv0 = mvec3dp{s};
        auto mv1 = mvec3dp{v};
        auto mv2 = mvec3dp{B};
        auto mv3 = mvec3dp{t};
        auto mv4 = mvec3dp{ps};

        auto mv5a = mvec3dp{s, B, ps};
        auto mv5b = mvec3dp_e{s};
        auto mv5c = mvec3dp_e{B};
        auto mv5d = mvec3dp_e{ps};
        auto mv5e = mvec3dp_e{s, B, ps};
        auto mv5f{mv5e};           // cp assign to even-grade
        auto mv5g = mvec3dp{mv5e}; // assign to mv

        auto mv5h = mvec3dp_e{s, B};
        auto mv5i = mvec3dp_e{B, ps};
        auto mv5j = mvec3dp_e{s, ps};

        auto mv6a = mvec3dp{v, t};
        auto mv6b = mvec3dp_u{v};
        auto mv6c = mvec3dp_u{t};
        auto mv6d = mvec3dp_u{v, t};
        auto mv6e{mv6d};           // cp assign to odd-grade
        auto mv6f = mvec3dp{mv6d}; // assign to mv

        auto mv7 = mvec3dp{s, v, B, t, ps};

        // fmt::println("   mv1  = {}", mv1);
        // fmt::println("   mv2  = {}", mv2);
        // fmt::println("   mv3  = {}", mv3);
        // fmt::println("   mv4  = {}", mv4);
        // fmt::println("   mv5a = {}", mv5a);
        // fmt::println("   mv5b = {}", mv5b);
        // fmt::println("   mv5c = {}", mv5c);
        // fmt::println("   mv5d = {}", mv5d);
        // fmt::println("   mv5e = {}", mv5e);
        // fmt::println("   mv5f = {}", mv5f);
        // fmt::println("   mv5g = {}", mv5g);
        // fmt::println("   mv6a = {}", mv6a);
        // fmt::println("   mv6b = {}", mv6b);
        // fmt::println("   mv6c = {}", mv6c);
        // fmt::println("   mv6d = {}", mv6d);
        // fmt::println("   mv6e = {}", mv6e);
        // fmt::println("   mv6f = {}", mv6f);
        // fmt::println("   mv7  = {}", mv7);

        CHECK(gr0(mv0) == s);
        CHECK(gr1(mv1) == v);
        CHECK(gr2(mv2) == B);
        CHECK(gr3(mv3) == t);
        CHECK(gr4(mv4) == ps);

        CHECK(gr0(mv5a) == s);
        CHECK(gr1(mv5a) == vec3dp{});
        CHECK(gr2(mv5a) == B);
        CHECK(gr3(mv5a) == trivec3dp{});
        CHECK(gr4(mv5a) == ps);

        CHECK(gr0(mv5b) == s);
        CHECK(gr2(mv5b) == bivec3dp{});
        CHECK(gr4(mv5b) == pscalar3dp{});

        CHECK(gr0(mv5c) == scalar3dp{});
        CHECK(gr2(mv5c) == B);
        CHECK(gr4(mv5c) == pscalar3dp{});

        CHECK(gr0(mv5d) == scalar3dp{});
        CHECK(gr2(mv5d) == bivec3dp{});
        CHECK(gr4(mv5d) == ps);

        CHECK(gr0(mv5e) == s);
        CHECK(gr2(mv5e) == B);
        CHECK(gr4(mv5e) == ps);

        CHECK(mv5f == mv5e);

        CHECK(gr0(mv5g) == s);
        CHECK(gr2(mv5g) == B);
        CHECK(gr4(mv5g) == ps);

        CHECK(gr0(mv5h) == s);
        CHECK(gr2(mv5h) == B);
        CHECK(gr4(mv5h) == pscalar3dp{});

        CHECK(gr0(mv5i) == scalar3dp{});
        CHECK(gr2(mv5i) == B);
        CHECK(gr4(mv5i) == ps);

        CHECK(gr0(mv5j) == s);
        CHECK(gr2(mv5j) == bivec3dp{});
        CHECK(gr4(mv5j) == ps);

        CHECK(gr0(mv6a) == scalar3dp{});
        CHECK(gr1(mv6a) == v);
        CHECK(gr2(mv6a) == bivec3dp{});
        CHECK(gr3(mv6a) == t);
        CHECK(gr4(mv6a) == pscalar3dp{});

        CHECK(gr1(mv6b) == v);
        CHECK(gr3(mv6b) == trivec3dp{});

        CHECK(gr1(mv6c) == vec3dp{});
        CHECK(gr3(mv6c) == t);

        CHECK(gr1(mv6d) == v);
        CHECK(gr3(mv6d) == t);

        CHECK(mv6e == mv6d);

        CHECK(gr0(mv6f) == scalar3dp{});
        CHECK(gr1(mv6f) == v);
        CHECK(gr2(mv6f) == bivec3dp{});
        CHECK(gr3(mv6f) == t);
        CHECK(gr4(mv6f) == pscalar3dp{});

        CHECK(gr0(mv7) == s);
        CHECK(gr1(mv7) == v);
        CHECK(gr2(mv7) == B);
        CHECK(gr3(mv7) == t);
        CHECK(gr4(mv7) == ps);

        CHECK(gr(s) == 0);
        CHECK(gr(v) == 1);
        CHECK(gr(B) == 2);
        CHECK(gr(t) == 3);
        CHECK(gr(ps) == 4);
    }

    TEST_CASE("MVec3dp: fmt & cout printing")
    {
        fmt::println("MVec3dp: fmt & cout printing");

        mvec3dp pf{1.0f, 2.00001f, 0.0f, 3.0f, 1.0f, 2.00001f, 0.0f, 3.0f,
                   1.0f, 2.00001f, 1.0f, 3.0f, 1.0f, 2.00001f, 2.0f, 3.0f};
        mvec3dp pd{1.0, 2.00001, 0.0, 3.0, 1.0, 2.00001, 0.0, 3.0,
                   1.0, 2.00001, 1.0, 3.0, 1.0, 2.00001, 2.0, 3.0};

        fmt::println("");
        std::cout << "    cout: pf = " << pf << std::endl;
        fmt::println("    fmt:  pf = {}", pf);
        fmt::println("    fmt:  pf = {:.8f}", pf);

        std::cout << "    cout: pd = " << pd << std::endl;
        fmt::println("    fmt:  pd = {}", pd);
        fmt::println("    fmt:  pd = {:.8f}", pd);

        std::vector<MVec3dp<double>> vp1{{1.0, 1.0, 1.0, 2.0, 1.0, 1.0, 1.0, 2.0, 10.0,
                                          10.0, 10.0, 20.0, 10.0, 10.0, 10.0, 20.0},
                                         {0.5, 1.5, 2.0, 2.5, 1.0, 1.0, 1.0, 2.0, 10.5,
                                          10.5, 20.0, 20.5, 10.0, 10.0, 10.0, 20.0}};
        fmt::println("    fmt: vp1 = {}", fmt::join(vp1, ", "));
        fmt::println("    fmt: vp1 = {:e}", fmt::join(vp1, ", "));
        fmt::println("");

        CHECK(geom_nrm_sq(pf - pd) < eps);
    }

    TEST_CASE("MVec3dp: vector space and linearity tests")
    {
        fmt::println("MVec3dp: vector space and linearity tests");

        // a vector space has scalar multiplication and vector addition defined
        // and is closed under these operations
        //
        // a (linear) vector space fulfills operations tested against below:

        mvec3dp p0;
        mvec3dp p1{0.0, 1.0, 2.0, 3.0, 0.0, 1.0, 2.0, 3.0,
                   0.0, 1.0, 2.0, 3.0, 0.0, 1.0, 2.0, 3.0};
        mvec3dp p2{0.0, 2.0, 4.0, 6.0, 0.0, 2.0, 4.0, 6.0,
                   0.0, 2.0, 4.0, 6.0, 0.0, 2.0, 4.0, 6.0};
        mvec3dp p3{0.0, 3.0, 6.0, 9.0, 0.0, 3.0, 6.0, 9.0,
                   0.0, 3.0, 6.0, 9.0, 0.0, 3.0, 6.0, 9.0};
        mvec3dp p4 = -p1; // assignment using unary minus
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

    TEST_CASE("MVec3dp: wedge product - basic properties")
    {
        fmt::println("MVec3dp: wedge product - basic properties");

        vec3dp v1{1.0, 2.0, 1.0, 1.0};
        vec3dp v2{0.5, 3.0, 2.0, 1.0};
        vec3dp v3{-2.0, 6.0, 3.0, 1.0};

        value_t sd = 2.3;
        value_t st = -5.1;
        auto s = scalar3dp{sd};
        auto t = scalar3dp{st};

        CHECK(wdg(v1, v1) == bivec3dp{});                     // wdg=0 for collin. vectors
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

    TEST_CASE("MVec3dp: geometric product - basic properties")
    {
        fmt::println("MVec3dp: geometric product - basic properties");

        vec3dp v1{1.0, 2.0, 1.0, 1.0};
        vec3dp v2{0.5, 3.0, 2.0, 1.0};
        vec3dp v3{-2.0, 6.0, 3.0, 1.0};
        bivec3dp B1{-4, 2, 1, 1, -1, 2};

        value_t sd = 2.3;
        value_t st = -5.1;
        auto s = scalar3dp{sd};
        auto t = scalar3dp{st};

        // bulk_nrm_sq(v1) = dot(v1,v1)  for every projective vector
        CHECK(bulk_nrm_sq(v1) == value_t(dot(v1, v1)));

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

    TEST_CASE("MVec3dp: one_3dp as geometric-product identity")
    {
        fmt::println("MVec3dp: one_3dp as geometric-product identity");

        auto v = vec3dp{1.0, 2.0, 1.0, 1.0};
        auto B = bivec3dp{-4.0, 2.0, 1.0, 1.0, -1.0, 2.0};
        auto t = trivec3dp{1.0, -2.0, 3.0, 1.0};
        auto ps = pscalar3dp{-3.0};
        auto mv = mvec3dp{scalar3dp{4.0}, v, B, t, ps};
        auto mv_e = mvec3dp_e{scalar3dp{4.0}, B, ps};

        // scalar one_3dp is the geometric-product unit
        CHECK(one_3dp * v == v);
        CHECK(v * one_3dp == v);

        // one_3dp_mv is the unit of the full geometric product
        CHECK(one_3dp_mv * mv == mv);
        CHECK(mv * one_3dp_mv == mv);

        // one_3dp_mv_e is the unit of the even-grade geometric product
        CHECK(one_3dp_mv_e * mv_e == mv_e);
        CHECK(mv_e * one_3dp_mv_e == mv_e);
    }

    TEST_CASE("MVec3dp: I_3dp as regressive-product identity")
    {
        fmt::println("MVec3dp: I_3dp as regressive-product identity");

        // dual to one_3dp being the gpr unit: the pseudoscalar I_3dp is the
        // unit of the regressive geometric product rgpr()
        auto v = vec3dp{1.0, 2.0, 1.0, 1.0};
        auto B = bivec3dp{-4.0, 2.0, 1.0, 1.0, -1.0, 2.0};
        auto t = trivec3dp{1.0, -2.0, 3.0, 1.0};
        auto ps = pscalar3dp{-3.0};
        auto mv = mvec3dp{scalar3dp{4.0}, v, B, t, ps};
        auto mv_e = mvec3dp_e{scalar3dp{4.0}, B, ps};

        // pseudoscalar I_3dp is the regressive-product unit
        CHECK(rgpr(I_3dp, v) == v);
        CHECK(rgpr(v, I_3dp) == v);

        // I_3dp_mv is the unit of the full regressive geometric product
        CHECK(rgpr(I_3dp_mv, mv) == mv);
        CHECK(rgpr(mv, I_3dp_mv) == mv);

        // I_3dp_mv_e is the unit of the even-grade regressive geometric product
        CHECK(rgpr(I_3dp_mv_e, mv_e) == mv_e);
        CHECK(rgpr(mv_e, I_3dp_mv_e) == mv_e);
    }

    TEST_CASE("MVec3dp: geometric product - combinatorial tests")
    {
        fmt::println("MVec3dp: geometric product - combinatorial tests");

        scalar3dp s1{3.0};
        scalar3dp s2{-1.5};
        vec3dp v1{1.0, 2.0, 3.0, 4.0};
        vec3dp v2{0.5, 3.0, -2.0, 1.0};
        bivec3dp b1{-1.0, -3.0, -5.0, -10.0, -30.0, -50.0};
        bivec3dp b2{2.0, 0.5, -4.0, 20.0, 5.0, -40.0};
        trivec3dp t1{1.0, 2.0, 3.0, 4.0};
        trivec3dp t2{0.5, 3.0, -2.0, 1.0};
        pscalar3dp ps1{-5.0};
        pscalar3dp ps2{2.0};

        // checks ctor combinations and equivalence of simplified products with
        // geometric product of a fully populated multivector
        //
        // assumption: the geometric product of a fully populated multivector serves as
        //             reference and is correctly implemented
        //             results are relative to full geometric product

        // MVec3dp_E * MVec3dp
        CHECK(mvec3dp{s1, b1, ps1} * mvec3dp{s1, v1, b1, t1, ps1} ==
              mvec3dp{mvec3dp_e{s1, b1, ps1} * mvec3dp{s1, v1, b1, t1, ps1}});

        // MVec3dp * MVec3dp_E
        CHECK(mvec3dp{s1, v1, b1, t1, ps1} * mvec3dp{s1, b1, ps1} ==
              mvec3dp{mvec3dp{s1, v1, b1, t1, ps1} * mvec3dp_e{s1, b1, ps1}});

        // MVec3dp_E * MVec3dp_E
        CHECK(mvec3dp{s1, b1, ps1} * mvec3dp{s2, b2, ps2} ==
              mvec3dp{mvec3dp_e{s1, b1, ps1} * mvec3dp_e{s2, b2, ps2}});

        // MVec3dp_U * MVec3dp_U
        CHECK(mvec3dp{v1, t1} * mvec3dp{v2, t2} ==
              mvec3dp{mvec3dp_u{v1, t1} * mvec3dp_u{v2, t2}});

        // MVec3dp_E * MVec3dp_U
        CHECK(mvec3dp{s1, b1, ps1} * mvec3dp{v2, t2} ==
              mvec3dp{mvec3dp_e{s1, b1, ps1} * mvec3dp_u{v2, t2}});

        // MVec3dp_U * MVec3dp_E
        CHECK(mvec3dp{v1, t1} * mvec3dp{s2, b2, ps2} ==
              mvec3dp{mvec3dp_u{v1, t1} * mvec3dp_e{s2, b2, ps2}});

        // MVec3dp_E * TriVec3dp
        CHECK(mvec3dp{s1, b1, ps1} * mvec3dp{t2} == mvec3dp{mvec3dp_e{s1, b1, ps1} * t2});

        // MVec3dp_E * BiVec3dp
        CHECK(mvec3dp{s1, b1, ps1} * mvec3dp{b2} == mvec3dp{mvec3dp_e{s1, b1, ps1} * b2});

        // BiVec3dp * MVec3dp_E
        CHECK(mvec3dp{b1} * mvec3dp{s2, b2, ps2} ==
              mvec3dp{mvec3dp{b1} * mvec3dp_e{s2, b2, ps2}});

        // MVec3dp_E * Vec3dp
        CHECK(mvec3dp{s1, b1, ps1} * mvec3dp{v2} == mvec3dp{mvec3dp_e{s1, b1, ps1} * v2});

        // Vec3dp * MVec3dp_E
        CHECK(mvec3dp{v1} * mvec3dp{s2, b2, ps2} == mvec3dp{v1 * mvec3dp_e{s2, b2, ps2}});

        // MVec3dp_U * BiVec3dp
        CHECK(mvec3dp{v1, t1} * mvec3dp{b2} == mvec3dp{mvec3dp_u{v1, t1} * b2});

        // BiVec3dp * MVec3dp_U
        CHECK(mvec3dp{b1} * mvec3dp{v2, t2} == mvec3dp{b1 * mvec3dp_u{v2, t2}});

        // TriVec3dp * TriVec3dp
        CHECK(mvec3dp{t1} * mvec3dp{t2} == mvec3dp{t1 * t2});

        // TriVec3dp * BiVec3dp
        CHECK(mvec3dp{t1} * mvec3dp{b1} == mvec3dp{t1 * b1});

        // BiVec3dp * TriVec3dp
        CHECK(mvec3dp{b1} * mvec3dp{t1} == mvec3dp{b1 * t1});

        // TriVec3dp * Vec3dp
        CHECK(mvec3dp{t1} * mvec3dp{v1} == mvec3dp{t1 * v1});

        // Vec3dp * TriVec3dp
        CHECK(mvec3dp{v1} * mvec3dp{t1} == mvec3dp{v1 * t1});

        // BiVec3dp * BiVec3dp
        CHECK(mvec3dp{b1} * mvec3dp{b2} == mvec3dp{b1 * b2});

        // BiVec3dp * Vec3dp
        CHECK(mvec3dp{b1} * mvec3dp{v1} == mvec3dp{b1 * v1});

        // Vec3dp * BiVec3dp
        CHECK(mvec3dp{v1} * mvec3dp{b1} == mvec3dp{v1 * b1});

        // Vec3dp * Vec3dp
        CHECK(mvec3dp{v1} * mvec3dp{v2} == mvec3dp{v1 * v2});

        // PScalar3dp * MVec3dp
        CHECK(mvec3dp{ps1} * mvec3dp{s2, v2, b2, t2, ps2} ==
              ps1 * mvec3dp{s2, v2, b2, t2, ps2});

        // MVec3dp * Pscalar3dp
        CHECK(mvec3dp{s1, v1, b1, t1, ps1} * mvec3dp{ps2} ==
              mvec3dp{mvec3dp{s1, v1, b1, t1, ps1} * ps2});

        // PScalar3dp * MVec3dp_E
        CHECK(mvec3dp{ps1} * mvec3dp{s2, b2, ps2} ==
              mvec3dp{ps1 * mvec3dp_e{s2, b2, ps2}});

        // MVec3dp_E * Pscalar3dp
        CHECK(mvec3dp{s1, b1, ps1} * mvec3dp{ps2} ==
              mvec3dp{mvec3dp_e{s1, b1, ps1} * ps2});

        // PScalar3dp * MVec3dp_U
        CHECK(mvec3dp{ps1} * mvec3dp{v2, t2} == mvec3dp{ps1 * mvec3dp_u{v2, t2}});

        // MVec3dp_U * Pscalar3dp
        CHECK(mvec3dp{v1, t1} * mvec3dp{ps2} == mvec3dp{mvec3dp_u{v1, t1} * ps2});

        // TODO: add geometric products including pseudoscalars

        // // PScalar3dp * TriVec3dp
        // CHECK(mvec3dp{ps1} * mvec3dp{t2} == mvec3dp{ps1 * t2});

        // // TriVec3dp * Pscalar3dp
        // CHECK(mvec3dp{t1} * mvec3dp{ps2} == mvec3dp{t1 * ps2});

        // // PScalar3dp * BiVec3dp
        // CHECK(mvec3dp{ps1} * mvec3dp{b2} == mvec3dp{ps1 * b2});

        // // BiVec3dp * Pscalar3dp
        // CHECK(mvec3dp{b1} * mvec3dp{ps2} == mvec3dp{b1 * ps2});

        // // PScalar3dp * Vec3dp
        // CHECK(mvec3dp{ps1} * mvec3dp{v2} == mvec3dp{ps1 * v2});

        // // Vec3dp * Pscalar3dp
        // CHECK(mvec3dp{v1} * mvec3dp{ps2} == mvec3dp{v1 * ps2});

        // // Pscalar3dp * Pscalar3dp
        // CHECK(mvec3dp{ps1} * mvec3dp{ps2} == mvec3dp{ps1 * ps2});

        // Scalar * Scalar
        CHECK(mvec3dp{s1} * mvec3dp{s2} == mvec3dp{s1 * s2});
    }

    TEST_CASE("MVec3dp: geometric product tests - vec * vec")
    {
        fmt::println("MVec3dp: geometric product tests - vec * vec");

        // ab = dot(a,b) + wdg(a,b) = gr0(ab) + gr2(ab)
        //
        // dot(a,b) = 0.5*(ab + ba)   (symmetric part)
        // wdg(a,b) = 0.5*(ab - ba)   (antisymmetric part)

        vec3dp a{1, 2, 3, 1};
        vec3dp b{0.5, 3, -2, 1};
        auto dot_ab = dot(a, b);
        auto wdg_ab = wdg(a, b);

        mvec3dp mva{a};
        mvec3dp mvb{b};
        auto mvab = mva * mvb;
        auto mvab_sym = 0.5 * (mva * mvb + mvb * mva);
        auto mvab_asym = 0.5 * (mva * mvb - mvb * mva);

        CHECK(dot_ab == gr0(mvab));
        CHECK(dot_ab == gr0(mvab_sym));
        CHECK(wdg_ab == gr2(mvab));
        CHECK(wdg_ab == gr2(mvab_asym));
    }

    TEST_CASE("MVec3dp: geometric product tests - bivec * vec")
    {
        fmt::println("MVec3dp: geometric product tests - bivec * vec");

        // Ab = (b << A) + wdg(A,b) = gr1(Ab) + gr3(Ab)
        //
        // (b << A) = 0.5*(Ab - Aa)   (antisymmetric part)
        // wdg(A,b) = 0.5*(Ab + Aa)   (symmetric part)

        bivec3dp A{1.0, 2.0, 3.0, 10.0, 20.0, 30.0};
        vec3dp b{0.5, 3.0, -2.0, 1};
        auto b_onto_A = (b << A);
        auto wdg_Ab = wdg(A, b);

        mvec3dp mva{A};
        mvec3dp mvb{b};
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

    TEST_CASE("MVec3dp: geometric product tests - vec * bivec")
    {
        fmt::println("MVec3dp: geometric product tests - vec * bivec");

        // a*B = (B >> a) + wdg(a,B) = gr1(aB) + gr3(aB)
        //
        // (B >> a) = 0.5*(aB - Ba)   (antisymmetric part)
        // wdg(a,B) = 0.5*(aB + Ba)   (symmetric part)

        vec3dp a{0.5, 3.0, -2.0, 1};
        bivec3dp B{1.0, 2.0, 3.0, 10.0, 20.0, 30.0};
        auto B_by_a = (B >> a);
        auto wdg_aB = wdg(a, B);

        mvec3dp mva{a};
        mvec3dp mvb{B};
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

    TEST_CASE("MVec3dp: geometric product tests - trivec * vec")
    {
        fmt::println("MVec3dp: geometric product tests - trivec * vec");

        // old: Ab = dot(A,b) + wdg(A,b) = gr2(Ab) + gr4(Ab)
        // new: Ab = (A >> b) + wdg(A,b) = gr2(Ab) + gr4(Ab)
        //
        // dot(A,b) = 0.5*(Ab + Aa)   (symmetric part)
        // wdg(A,b) = 0.5*(Ab - Aa)   (antisymmetric part)

        trivec3dp A{1.0, 2.0, 3.0, 10.0};
        vec3dp b{0.5, 3.0, -2.0, 1};
        auto b_onto_A = (b << A);
        auto wdg_Ab = wdg(A, b);

        mvec3dp mva{A};
        mvec3dp mvb{b};
        auto mvab = mva * mvb;
        auto mvab_sym = 0.5 * (mva * mvb - mvb * mva);
        auto mvab_asym = 0.5 * (mva * mvb + mvb * mva);

        // fmt::println("   A = {}", A);
        // fmt::println("   b = {}", b);
        // fmt::println("   b_onto_A = {}, gr2(A*b) = {}", b_onto_A, gr2(A * b));
        // fmt::println("   wdg(A,b) = {}, gr4(A*b) = {}", wdg_Ab, gr4(A * b));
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
        // fmt::println("   gr4(mvab) = {}", gr4(mvab));

        CHECK(b_onto_A == gr2(mvab));
        CHECK(b_onto_A == gr2(mvab_asym));
        CHECK(wdg_Ab == gr4(mvab));
        CHECK(wdg_Ab == gr4(mvab_sym));
    }

    TEST_CASE("MVec3dp: geometric product - link to inner and outer products")
    {
        fmt::println("MVec3dp: geometric product - link to inner and outer products");
        // vec3d u{1.0, 2.0, 3.0};    // 3d vector from ega3d case
        vec3dp u{1.0, 2.0, 3.0, 1.0}; // 3d point in pga3dp

        scalar3dp s{3};
        // vec3d v{-3.0, 2.5, -0.5};    // 3d vector from ega3d case
        vec3dp v{-3.0, 2.5, -0.5, 1.0}; // 3d point in pga3dp
        // bivec3dp B{2.5, 3.5, 1.5};
        bivec3dp B{2.5, 3.5, 1.5, -2.5, -3.5, -1.5};
        trivec3dp t{-7.0, 2.0, -1.0, 2.0};
        pscalar3dp ps{4.0};

        // fmt::println("");
        // fmt::println("u = {}", u);
        // fmt::println("s = {}", s);
        // fmt::println("v = {}", v);
        // fmt::println("B = {}", B);
        // fmt::println("t = {}", t);
        // fmt::println("ps = {}", ps);
        // fmt::println("");

        // fmt::println("");
        // fmt::println("scalar case: ");
        CHECK(u * s == gr1((s >> u) + wdg(u, s)));
        CHECK(u * s == gr1(rwdg(s, r_bulk_dual(u)) + wdg(u, s)));

        // fmt::println("");
        // fmt::println("u * s = {}", u * s);
        // fmt::println("");
        // fmt::println("(s >> u) = {}", (s >> u));
        // fmt::println("wdg(u, s) = {}", wdg(u, s));
        // fmt::println("(s >> u) + wdg(u, s) = {}", (s >> u) + wdg(u, s));
        // fmt::println("gr1((s >> u) + wdg(u, s)) = {}", gr1((s >> u) + wdg(u, s)));
        // fmt::println("");
        // fmt::println("r_bulk_dual(u) = {}", r_bulk_dual(u));
        // fmt::println("rwdg(s,r_bulk_dual(u))= {}", rwdg(s, r_bulk_dual(u)));
        // fmt::println("wdg(u, s) = {}", wdg(u, s));
        // fmt::println("rwdg(s,r_bulk_dual(u)) + wdg(u, s) = {}",
        //              rwdg(s, r_bulk_dual(u)) + wdg(u, s));
        // fmt::println("gr1(rwdg(s,r_bulk_dual(u)) + wdg(u, s)) = {}",
        //              gr1(rwdg(s, r_bulk_dual(u)) + wdg(u, s)));
        // fmt::println("");

        CHECK(s * u == gr1((u << s) + wdg(s, u)));
        CHECK(s * u == gr1(rwdg(l_bulk_dual(u), s) + wdg(s, u)));

        // fmt::println("");
        // fmt::println("s * u = {}", s * u);
        // fmt::println("");
        // fmt::println("(u << s) = {}", (u << s));
        // fmt::println("wdg(s, u) = {}", wdg(s, u));
        // fmt::println("(u << s) + wdg(s, u) = {}", (u << s) + wdg(s, u));
        // fmt::println("gr1((u << s) + wdg(s, u)) = {}", gr1((u << s) + wdg(s, u)));
        // fmt::println("");
        // fmt::println("l_bulk_dual(u) = {}", l_bulk_dual(u));
        // fmt::println("rwdg(l_bulk_dual(u), s)= {}", rwdg(l_bulk_dual(u), s));
        // fmt::println("wdg(s, u) = {}", wdg(s, u));
        // fmt::println("rwdg(l_bulk_dual(u), s) + wdg(s, u) = {}",
        //              rwdg(l_bulk_dual(u), s) + wdg(s, u));
        // fmt::println("gr1(rwdg(l_bulk_dual(u), s) + wdg(s, u)) = {}",
        //              gr1(rwdg(l_bulk_dual(u), s) + wdg(s, u)));
        // fmt::println("");

        // fmt::println("");
        // fmt::println("vector case: ");
        CHECK(u * v == (v >> u) + wdg(u, v));
        CHECK(u * v == rwdg(v, r_bulk_dual(u)) + wdg(u, v));

        // fmt::println("");
        // fmt::println("u * v = {}", u * v);
        // fmt::println("");
        // fmt::println("(v >> u) = {}", (v >> u));
        // fmt::println("wdg(u, v) = {}", wdg(u, v));
        // fmt::println("(v >> u) + wdg(u, v) = {}", (v >> u) + wdg(u, v));
        // fmt::println("");
        // fmt::println("r_bulk_dual(u) = {}", r_bulk_dual(u));
        // fmt::println("rwdg(v,r_bulk_dual(u))= {}", rwdg(v, r_bulk_dual(u)));
        // fmt::println("wdg(u, v) = {}", wdg(u, v));
        // fmt::println("rwdg(v,r_bulk_dual(u)) + wdg(u, v) = {}",
        //              rwdg(v, r_bulk_dual(u)) + wdg(u, v));
        // fmt::println("");

        CHECK(v * u == (u << v) + wdg(v, u));
        CHECK(v * u == rwdg(l_bulk_dual(u), v) + wdg(v, u));

        // fmt::println("");
        // fmt::println("v * u = {}", v * u);
        // fmt::println("");
        // fmt::println("(u << v) = {}", (u << v));
        // fmt::println("wdg(v, u) = {}", wdg(v, u));
        // fmt::println("(u << v) + wdg(v, u) = {}", (u << v) + wdg(v, u));
        // fmt::println("");
        // fmt::println("l_bulk_dual(u) = {}", l_bulk_dual(u));
        // fmt::println("rwdg(l_bulk_dual(u), v)= {}", rwdg(l_bulk_dual(u), v));
        // fmt::println("wdg(v, u) = {}", wdg(v, u));
        // fmt::println("rwdg(l_bulk_dual(u), v) + wdg(v, u) = {}",
        //              rwdg(l_bulk_dual(u), v) + wdg(v, u));
        // fmt::println("");


        // fmt::println("");
        // fmt::println("bivector case: ");
        CHECK(u * B == (B >> u) + wdg(u, B));
        CHECK(u * B == rwdg(B, r_bulk_dual(u)) + wdg(u, B));

        // fmt::println("");
        // fmt::println("u * B = {}", u * B);
        // fmt::println("");
        // fmt::println("(B >> u) = {}", (B >> u));
        // fmt::println("wdg(u, B) = {}", wdg(u, B));
        // fmt::println("(B >> u) + wdg(u, B) = {}", (B >> u) + wdg(u, B));
        // fmt::println("");
        // fmt::println("r_bulk_dual(u) = {}", r_bulk_dual(u));
        // fmt::println("rwdg(B,r_bulk_dual(u))= {}", rwdg(B, r_bulk_dual(u)));
        // fmt::println("wdg(u, B) = {}", wdg(u, B));
        // fmt::println("rwdg(B,r_bulk_dual(u)) + wdg(u, B) = {}",
        //              rwdg(B, r_bulk_dual(u)) + wdg(u, B));
        // fmt::println("");

        CHECK(B * u == (u << B) + wdg(B, u));
        CHECK(B * u == rwdg(l_bulk_dual(u), B) + wdg(B, u));

        // fmt::println("");
        // fmt::println("B * u = {}", B * u);
        // fmt::println("");
        // fmt::println("(u << B) = {}", (u << B));
        // fmt::println("wdg(B, u) = {}", wdg(B, u));
        // fmt::println("(u << B) + wdg(B, u) = {}", (u << B) + wdg(B, u));
        // fmt::println("");
        // fmt::println("l_bulk_dual(u) = {}", l_bulk_dual(u));
        // fmt::println("rwdg(l_bulk_dual(u), B)= {}", rwdg(l_bulk_dual(u), B));
        // fmt::println("wdg(B, u) = {}", wdg(B, u));
        // fmt::println("rwdg(l_bulk_dual(u), B) + wdg(B, u) = {}",
        //              rwdg(l_bulk_dual(u), B) + wdg(B, u));
        // fmt::println("");

        // fmt::println("");
        // fmt::println("trivector case: ");
        CHECK(u * t == (t >> u) + wdg(u, t));
        CHECK(u * t == rwdg(t, r_bulk_dual(u)) + wdg(u, t));

        // fmt::println("");
        // fmt::println("u * t = {}", u * t);
        // fmt::println("");
        // fmt::println("(t >> u) = {}", (t >> u));
        // fmt::println("wdg(u, t) = {}", wdg(u, t));
        // fmt::println("(t >> u) + wdg(u, t) = {}", (t >> u) + wdg(u, t));
        // fmt::println("");
        // fmt::println("r_bulk_dual(u) = {}", r_bulk_dual(u));
        // fmt::println("rwdg(t,r_bulk_dual(u))= {}", rwdg(t, r_bulk_dual(u)));
        // fmt::println("wdg(u, t) = {}", wdg(u, t));
        // fmt::println("rwdg(t,r_bulk_dual(u)) + wdg(u, t) = {}",
        //              rwdg(t, r_bulk_dual(u)) + wdg(u, t));
        // fmt::println("");

        CHECK(t * u == (u << t) + wdg(t, u));
        CHECK(t * u == rwdg(l_bulk_dual(u), t) + wdg(t, u));

        // fmt::println("");
        // fmt::println("t * u = {}", t * u);
        // fmt::println("");
        // fmt::println("(u << t) = {}", (u << t));
        // fmt::println("wdg(t, u) = {}", wdg(t, u));
        // fmt::println("(u << t) + wdg(t, u) = {}", (u << t) + wdg(t, u));
        // fmt::println("");
        // fmt::println("l_bulk_dual(u) = {}", l_bulk_dual(u));
        // fmt::println("rwdg(l_bulk_dual(u), t)= {}", rwdg(l_bulk_dual(u), t));
        // fmt::println("wdg(t, u) = {}", wdg(t, u));
        // fmt::println("rwdg(l_bulk_dual(u), t) + wdg(t, u) = {}",
        //              rwdg(l_bulk_dual(u), t) + wdg(t, u));
        // fmt::println("");

        // fmt::println("");
        // fmt::println("pscalar case: ");
        CHECK(u * ps == gr3((ps >> u) + wdg(u, ps)));
        CHECK(u * ps == gr3(rwdg(ps, r_bulk_dual(u)) + wdg(u, ps)));

        // fmt::println("");
        // fmt::println("u * ps = {}", u * ps);
        // fmt::println("");
        // fmt::println("(ps >> u) = {}", (ps >> u));
        // fmt::println("wdg(u, ps) = {}", wdg(u, ps));
        // fmt::println("(ps >> u) + wdg(u, ps) = {}", (ps >> u) + wdg(u, ps));
        // fmt::println("gr3((ps >> u) + wdg(u, ps)) = {}", gr3((ps >> u) + wdg(u, ps)));
        // fmt::println("");
        // fmt::println("r_bulk_dual(u) = {}", r_bulk_dual(u));
        // fmt::println("rwdg(ps,r_bulk_dual(u))= {}", rwdg(ps, r_bulk_dual(u)));
        // fmt::println("wdg(u, ps) = {}", wdg(u, ps));
        // fmt::println("rwdg(ps,r_bulk_dual(u)) + wdg(u, ps) = {}",
        //              rwdg(ps, r_bulk_dual(u)) + wdg(u, ps));
        // fmt::println("gr3(rwdg(ps,r_bulk_dual(u)) + wdg(u, ps)) = {}",
        //              gr3(rwdg(ps, r_bulk_dual(u)) + wdg(u, ps)));
        // fmt::println("");

        CHECK(ps * u == gr3((u << ps) + wdg(ps, u)));
        CHECK(ps * u == gr3(rwdg(l_bulk_dual(u), ps) + wdg(ps, u)));

        // fmt::println("");
        // fmt::println("ps * u = {}", ps * u);
        // fmt::println("");
        // fmt::println("(u << ps) = {}", (u << ps));
        // fmt::println("wdg(ps, u) = {}", wdg(ps, u));
        // fmt::println("(u << ps) + wdg(ps, u) = {}", (u << ps) + wdg(ps, u));
        // fmt::println("gr3((u << ps) + wdg(ps, u)) = {}", gr3((u << ps) + wdg(ps, u)));
        // fmt::println("");
        // fmt::println("l_bulk_dual(u) = {}", l_bulk_dual(u));
        // fmt::println("rwdg(l_bulk_dual(u), ps)= {}", rwdg(l_bulk_dual(u), ps));
        // fmt::println("wdg(ps, u) = {}", wdg(ps, u));
        // fmt::println("rwdg(l_bulk_dual(u), ps) + wdg(ps, u) = {}",
        //              rwdg(l_bulk_dual(u), ps) + wdg(ps, u));
        // fmt::println("gr3(rwdg(l_bulk_dual(u), ps) + wdg(ps, u)) = {}",
        //              gr3(rwdg(l_bulk_dual(u), ps) + wdg(ps, u)));
        // fmt::println("");

        // fmt::println("");
    }

    TEST_CASE("MVec3dp: geometric product tests - equivalence tests")
    {
        fmt::println("MVec3dp: geometric product tests - equivalence tests");

        vec3dp a{1.0, 2.0, 3.0, 1.0};
        vec3dp b{0.5, 3.0, -4.0, 1.0};
        mvec3dp mva{a};
        mvec3dp mvb{b};

        bivec3dp A{1.0, 2.0, 3.0, 10.0, 20.0, 30.0};
        bivec3dp B{0.5, 3.0, -4.0, 5.0, 30.0, -40.0};
        mvec3dp mvA{A};
        mvec3dp mvB{B};

        auto dot_ab = dot(a, b);
        auto wdg_ab = wdg(a, b);

        auto b_onto_A = (b << A);
        auto wdg_Ab = wdg(A, b);

        auto B_by_a = (B >> a);
        auto wdg_aB = wdg(a, B);

        mvec3dp_e ab = a * b;
        mvec3dp abm = mva * mvb;
        mvec3dp abd(dot_ab, wdg_ab, pscalar3dp{});

        mvec3dp_u Ab = A * b;
        mvec3dp Abm = mvA * mvb;
        mvec3dp Abd{b_onto_A, wdg_Ab};

        mvec3dp_u aB = a * B;
        mvec3dp aBm = mva * mvB;
        mvec3dp aBd{B_by_a, wdg_aB};

        // fmt::println("");
        // fmt::println("   a                                 = {}", a);
        // fmt::println("   mva                               = {}", mva);
        // fmt::println("   b                                 = {}", b);
        // fmt::println("   mvb                               = {}", mvb);
        // fmt::println("   ab  = mvec3dp_e(a * b)            = {}", ab);
        // fmt::println("   abm = mva * mvb                   = {}", abm);
        // fmt::println("   abd = mvec3dp(dot(a,b), wdg(a,b)) = {}", abd);
        // fmt::println("");
        // fmt::println("   A                                 = {}", A);
        // fmt::println("   mvA                               = {}", mvA);
        // fmt::println("   b                                 = {}", b);
        // fmt::println("   mvb                               = {}", mvb);
        // fmt::println("   Ab  = mvec3dp_u(A * b)            = {}", Ab);
        // fmt::println("   Abm = mvA * mvb                   = {}", Abm);
        // fmt::println("   Abd = mvec3dp((b << A), wdg(A,b)) = {}", Abd);
        // fmt::println("");
        // fmt::println("   a                                 = {}", a);
        // fmt::println("   mva                               = {}", mva);
        // fmt::println("   B                                 = {}", B);
        // fmt::println("   mvB                               = {}", mvB);
        // fmt::println("   aB  = mvec3dp_u(a * B)            = {}", aB);
        // fmt::println("   aBm = mva * mvB                   = {}", aBm);
        // fmt::println("   aBd = mvec3dp((B >> a), wdg(a,B)) = {}", aBd);
        // fmt::println("");

        CHECK(gr0(ab) == gr0(abm));
        CHECK(gr1(abm) == vec3dp{});
        CHECK(gr2(ab) == gr2(abm));
        CHECK(gr3(abm) == trivec3dp{});
        CHECK(gr4(abm) == pscalar3dp{});

        CHECK(gr0(ab) == gr0(abd));
        CHECK(gr1(abd) == vec3dp{});
        CHECK(gr2(ab) == gr2(abd));
        CHECK(gr3(abd) == trivec3dp{});
        CHECK(gr4(ab) == pscalar3dp{});

        CHECK(gr0(Abm) == 0);
        CHECK(unitize(gr1(Ab)) == unitize(gr1(Abm)));
        CHECK(gr2(Abm) == bivec3dp{});
        CHECK(gr3(Ab) == gr3(Abm));
        CHECK(gr4(Abm) == pscalar3dp{});

        CHECK(gr0(Abd) == 0);
        CHECK(unitize(gr1(Ab)) == unitize(gr1(Abd)));
        CHECK(gr2(Abd) == bivec3dp{});
        CHECK(gr3(Ab) == gr3(Abd));
        CHECK(gr4(Abd) == pscalar3dp{});

        CHECK(gr0(aBm) == 0);
        CHECK(unitize(gr1(aB)) == unitize(gr1(aBm)));
        CHECK(gr2(aBm) == bivec3dp{});
        CHECK(gr3(aB) == gr3(aBm));
        CHECK(gr4(aBm) == pscalar3dp{});

        CHECK(gr0(aBd) == 0);
        CHECK(unitize(gr1(aB)) == unitize(gr1(aBd)));
        CHECK(gr2(aBd) == bivec3dp{});
        CHECK(gr3(aB) == gr3(aBd));
        CHECK(gr4(aBd) == pscalar3dp{});
    }

    TEST_CASE("MVec3dp: assignment tests")
    {
        fmt::println("MVec3dp: assignment tests");

        scalar3dp s1{5.0};
        vec3dp v1{1.0, 2.0, 3.0, 23.0};
        vec3dp v2{0.5, 1.0, 1.5, 11.5};
        vec3dp v3{0.5, 1.0, -4.5, 1.0};
        bivec3dp b1{1.0, 2.0, 3.0, 10.0, 20.0, 30.0};
        trivec3dp t1{1.5, 3.0, 4.5, 7.0};
        pscalar3dp ps1{6.0};

        mvec3dp mv1{0.0, 1.0, 2.0, 3.0, 23.0, 31.0, 12.0, 123.0,
                    0.0, 0.5, 1.0, 1.5, 11.5, 15.5, 6.0,  61.5};
        mvec3dp mv2{0.0, 0.5, 1.0, 1.5, 11.5, 15.5, 6.0,  61.5,
                    0.0, 1.0, 2.0, 3.0, 23.0, 31.0, 12.0, 123.0};
        mvec3dp mv3{mv1};
        mvec3dp mv4 = mv2;

        mvec3dp mv5(s1);
        mvec3dp mv6(ps1);
        mvec3dp mv7{v1};
        mvec3dp mv8{b1};
        mvec3dp mv9{dot(v1, v3), wdg(v1, v3), ps1};

        mvec3dp mv10{v1, t1};

        // fmt::println("");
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
        // fmt::println("   gr1(mv4) = {}", gr1(mv4));
        // fmt::println("");
        // fmt::println("   v1       = {}", v1);
        // fmt::println("   mv7 = v1 = {}", mv7);
        // fmt::println("   b1       = {}", b1);
        // fmt::println("   mv8 = b1 = {}", mv8);
        // fmt::println("");
        // fmt::println("   mv9  = {}", mv9);
        // fmt::println("   mv10 = {}", mv10);
        // fmt::println("");

        CHECK(gr1(mv1) == v1);
        CHECK(gr1(mv2) == v2);
        CHECK(gr1(mv3) == v1);
        CHECK(gr1(mv4) == v2);
        CHECK(gr0(mv5) == 5.0);
        CHECK(gr4(mv6) == 6.0);
        CHECK(mv1 == mv3);
        CHECK(mv4 == mv2);
        CHECK(gr1(mv7) == v1);
        CHECK(gr2(mv8) == b1);
        CHECK(gr0(mv9) == dot(v1, v3));
        CHECK(gr2(mv9) == wdg(v1, v3));
        CHECK(gr4(mv9) == ps1);
        CHECK(gr1(mv10) == v1);
        CHECK(gr3(mv10) == t1);
    }

    TEST_CASE("MVec3dp: bivector product properties")
    {
        fmt::println("MVec3dp: bivector product properties");

        bivec3dp b1{1.0, 2.0, 3.0, 10.0, 20.0, 30.0};
        mvec3dp mb1{b1};
        bivec3dp b2{-3.0, 1.0, 2.0, -30.0, 10.0, 20.0};
        mvec3dp mb2{b2};

        auto gpr12_m = mb1 * mb2;
        auto gpr21_m = mb2 * mb1;
        auto gpr12_m_sym = 0.5 * (gpr12_m + gpr21_m);
        auto gpr12_m_asym = 0.5 * (gpr12_m - gpr21_m);

        auto gpr12_d = b1 * b2;
        auto gpr21_d = b2 * b1;
        auto gpr12_d_sym = 0.5 * (gpr12_d + gpr21_d);
        auto gpr12_d_asym = 0.5 * (gpr12_d - gpr21_d);

        // fmt::println("");
        // fmt::println("   b1  = {}", b1);
        // fmt::println("   mb1 = {}", mb1);
        // fmt::println("   b2  = {}", b2);
        // fmt::println("   mb2 = {}", mb2);
        // fmt::println("");
        // fmt::println("   dot(b1, b2)         = {}", dot(b1, b2));
        // fmt::println("   cmt(b1, b2)         = {}", cmt(b1, b2));
        // fmt::println("   wdg(b1, b2)         = {}", wdg(b1, b2));
        // fmt::println("   gpr12_m = mb1 * mb2 = {}", gpr12_m);
        // fmt::println("");
        // fmt::println("   dot(b2, b1)         = {}", dot(b2, b1));
        // fmt::println("   cmt(b2, b1)         = {}", cmt(b2, b1));
        // fmt::println("   wdg(b2, b1)         = {}", wdg(b2, b1));
        // fmt::println("   gpr21_m = mb2 * mb1 = {}", gpr21_m);
        // fmt::println("");
        // fmt::println("   gpr12_m_sym  = 0.5*(gpr12_d + gpr21_d) = {}", gpr12_m_sym);
        // fmt::println("   gpr12_m_asym = 0.5*(gpr12_m - gpr21_m) = {}", gpr12_m_asym);
        // fmt::println("");
        // fmt::println("   gpr12_d = b1 * b2                      = {}", gpr12_d);
        // fmt::println("   gpr21_d = b2 * b1)                     = {}", gpr21_d);
        // fmt::println("   gpr12_d_sym  = 0.5*(gpr12_d + gpr21_d) = {}", gpr12_d_sym);
        // fmt::println("   gpr12_d_asym = 0.5*(gpr12_d - gpr21_d) = {}", gpr12_d_asym);
        // fmt::println("");

        CHECK(gr2(mb1) == b1);

        // just to silence unused variable warnings
        CHECK(gpr12_m_sym == 0.5 * (gpr12_m + gpr21_m));
        CHECK(gpr12_m_asym == 0.5 * (gpr12_m - gpr21_m));
        CHECK(gpr12_d_sym == 0.5 * (gpr12_d + gpr21_d));
        CHECK(gpr12_d_asym == 0.5 * (gpr12_d - gpr21_d));
    }


    ////////////////////////////////////////////////////////////////////////////////
    // MVec3dp_E<T> and MVec3dp_U<T> operations test cases
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("MVec3dp_E: product characteristics")
    {
        fmt::println("MVec3dp_E: product characteristics");

        auto s = scalar3dp{5.0};
        auto v = vec3dp{1.0, 2.0, 3.0, 1.0};
        auto B = bivec3dp{-1.0, 2.0, 1.0, -10.0, 20.0, 10.0};
        auto ps = pscalar3dp{-5.0};

        auto s2 = scalar3dp{2.5};
        // auto v2 = vec3dp{0.5, 1.0, 1.5, 2.0};
        auto B2 = bivec3dp{5.0, 10.0, 15.0, 50.0, 100.0, 150.0};
        // auto t2 = trivec3dp{1.5, 3.0, 4.5, 6.0};
        auto ps2 = pscalar3dp{-1.5};

        // scalar and bivector commute
        CHECK(s * B == B * s);

        // pscalar and bivector commute
        CHECK(ps * B == B * ps);

        // vector and bivector anti-commute
        CHECK(v * B == -rev(B * v));
        CHECK(rev(v * B) == rev(B) * rev(v));

        // scalar and pscalar parts commute while bivector anticommutes
        CHECK(B * B2 == rev(B2 * B));
        CHECK(rev(B * B2) == rev(B2) * rev(B));

        auto mv_e1 = mvec3dp_e{s, B, ps};
        auto mv_e2 = mvec3dp_e{s2, B2, ps2};
        auto mv_e3 = get_motor(
            z_axis_3dp, deg2rad(15)); // only scalar and bivector part (as in a rotor)

        CHECK(rev(mv_e1 * mv_e2) == rev(mv_e2) * rev(mv_e1));

        CHECK(rev(mv_e1 * B2) == rev(B2) * rev(mv_e1));

        // an even-grade multivector and and arbitrary bivector do not commute
        CHECK(wdg(B2, B2) != 0); // blade test, B2 is not a blade
        // CHECK(wdg(mv_e1, mv_e1) == mvec3dp_e{}); // blade test
        // fmt::println("mv_e1             = {}", mv_e1);
        // fmt::println("wdg(mv_e1, mv_e1) = {}", wdg(mv_e1, mv_e1));
        CHECK(mv_e1 * B2 != B2 * mv_e1);

        // a bivector and its motor commute
        CHECK(wdg(z_axis_3dp, z_axis_3dp) == 0); // blade test, z_axis_3dp is a blade
        // CHECK(wdg(mv_e3, mv_e3) == mvec3dp_e{}); // blade test
        // fmt::println("mv_e3             = {}", mv_e3);
        // fmt::println("wdg(mv_e3, mv_e3) = {}", wdg(mv_e3, mv_e3));
        CHECK(z_axis_3dp * mv_e3 == mv_e3 * z_axis_3dp);
        CHECK(rgpr(z_axis_3dp, mv_e3) == rgpr(mv_e3, z_axis_3dp));
    }

    TEST_CASE("MVec3dp_E/_U: reflections and motors (rotations, translations)")
    {
        fmt::println("MVec3dp_E/_U: reflections and motors (rotations, translations)");

        {
            /////////////////////////////////////////////////////////////////////////////
            // 1st: start with points use planes through the origin and reflect
            // points
            /////////////////////////////////////////////////////////////////////////////

            // define points and planes
            auto p0 = O_3dp;
            auto p1 = vec3dp{1, 0, 0, 1};
            auto p2 = vec3dp{1, 1, 0, 1};
            auto p3 = vec3dp{0, 0, 1, 1};
            auto p = vec3dp{1, -0.5, 0, 1};

            auto pl1 = unitize(wdg(wdg(p0, p3), p1));
            auto pl2 = unitize(wdg(wdg(p0, p3), p2));

            // reflect p on pl1 -> pr and reflect pr on pl2 -> prr
            auto pr = -gr1(rgpr(rgpr(pl1, p), pl1));

            auto prr = -gr1(rgpr(rgpr(pl2, pr), pl2));

            // fmt::println("");
            // fmt::println("pl1: {}, pl1u: {}, pl2: {}, pl2u: {}", pl1,
            // unitize(pl1), pl2,
            //              unitize(pl2));
            // fmt::println("pr: {}, pru: {}", pr, unitize(pr));
            // fmt::println("prr: {}, prru: {}", prr, unitize(prr));
            // fmt::println("");

            CHECK(unitize(pr) == vec3dp{1, 0.5, 0, 1});
            CHECK(unitize(prr) == vec3dp{0.5, 1, 0, 1});

            // show that prr can be obtained directly from a motor as pm
            auto motor = rgpr(pl2, pl1);

            auto pm = gr1(rgpr(rgpr(motor, p), rrev(motor)));

            // fmt::println("");
            // fmt::println("pm: {}, pmu: {}", pm, unitize(pm));
            // fmt::println("");

            CHECK(unitize(prr) == unitize(pm));

            // TODO: add inverse inv() for an even-grade multivector
            //       see paper Hitzer et.al.

            // fmt::println("");
            // fmt::println("motor: {}", motor);
            // fmt::println("rrev(motor): {}", rrev(motor));
            // // fmt::println("inv(motor): {}", inv(motor));
            // fmt::println("rrev(motor): {}", rrev(motor));
            // fmt::println("rgpr(motor, rrev(motor)): {}", rgpr(motor, rrev(motor)));
            // fmt::println("gr4(rgpr(motor, rrev(motor))): {}",
            //              gr4(rgpr(motor, rrev(motor))));
            // fmt::println("");

            // CHECK(abs(double(gr4(rgpr(motor, rrev(motor))) - I_3dp)) < eps);
            // CHECK(rrev(motor) == inv(motor));
        }

        {
            /////////////////////////////////////////////////////////////////////////////
            // 2nd: start with lines through the origin and reflect them in planes
            // through the origin
            /////////////////////////////////////////////////////////////////////////////

            // define points and planes
            auto p0 = O_3dp;
            auto p1 = vec3dp{1, 0, 0, 1};
            auto p2 = vec3dp{1, 1, 0, 1};
            auto p3 = vec3dp{0, 0, 1, 1};
            auto p = vec3dp{1, -0.5, 0, 1};

            auto pl1 = unitize(wdg(wdg(p0, p3), p1));
            auto pl2 = unitize(wdg(wdg(p0, p3), p2));

            auto l = wdg(p0, p);

            // reflect l on pl1 -> lr and reflect lr on pl2 -> lrr
            auto lr = -gr2(rgpr(rgpr(pl1, l), pl1));
            auto lrr = -gr2(rgpr(rgpr(pl2, lr), pl2));

            // fmt::println("");
            // fmt::println("l: {}, lu: {}, att(l): {}", l, unitize(l), att(l));
            // fmt::println("");
            // fmt::println("pl1: {}, pl1u: {}, att(pl1): {}", pl1, unitize(pl1),
            // att(pl1)); fmt::println("pl2: {}, pl2u: {}, att(pl2): {}", pl2,
            // unitize(pl2), att(pl2)); fmt::println(""); fmt::println("lr: {},
            // lru: {}, att(lr): {}", lr, unitize(lr), att(lr));
            // fmt::println("lrr: {}, lrru: {}, att(lrr): {}", lrr, unitize(lrr),
            // att(lrr)); fmt::println("");

            CHECK(unitize(lr) == unitize(join(p0, vec3dp{1, 0.5, 0, 1})));
            CHECK(unitize(lrr) == unitize(join(p0, vec3dp{0.5, 1, 0, 1})));

            // show that prr can be obtained directly from a rotation via a motor
            // as pm
            auto motor = rgpr(pl2, pl1);

            auto lm = gr2(rgpr(rgpr(motor, l), rrev(motor)));

            // fmt::println("");
            // fmt::println("lm: {}, lmu: {}, att(lm): {}", lm, unitize(lm),
            // att(lm)); fmt::println("");

            CHECK(lrr == lm);
            CHECK(unitize(lrr) == unitize(lm));
        }

        {
            /////////////////////////////////////////////////////////////////////////////
            // 3rd: as 1st step (reflection with points), but with the planes for
            // reflection and the center of rotation not in the origin
            /////////////////////////////////////////////////////////////////////////////

            // define points and planes
            // p0 was O_3dp, now shifted to new point
            auto p0 = vec3dp{1, 0.5, 0, 1};
            auto delta = p0 - O_3dp;
            auto p1 = vec3dp{1, 0, 0, 1} + delta;
            auto p2 = vec3dp{1, 1, 0, 1} + delta;
            auto p3 = vec3dp{0, 0, 1, 1} + delta;
            auto p = vec3dp{1, -0.5, 0, 1} + delta;

            auto pl1 = unitize(wdg(wdg(p0, p3), p1));
            auto pl2 = unitize(wdg(wdg(p0, p3), p2));

            // reflect p on pl1 -> pr and reflect pr on pl2 -> prr
            auto pr = -gr1(rgpr(rgpr(pl1, p), pl1));
            auto prr = -gr1(rgpr(rgpr(pl2, pr), pl2));

            // fmt::println("");
            // fmt::println("pl1: {}, pl1u: {}, pl2: {}, pl2u: {}", pl1,
            // unitize(pl1), pl2,
            //              unitize(pl2));
            // fmt::println("pr: {}, pru: {}", pr, unitize(pr));
            // fmt::println("prr: {}, prru: {}", prr, unitize(prr));
            // fmt::println("");

            CHECK(unitize(pr) == vec3dp{1, 0.5, 0, 1} + delta);
            CHECK(unitize(prr) == vec3dp{0.5, 1, 0, 1} + delta);

            // show that prr can be obtained directly from a movement via a motor
            // as pm
            auto motor = rgpr(pl2, pl1);
            auto pm = gr1(rgpr(rgpr(motor, p), rrev(motor)));

            // fmt::println("");
            // fmt::println("pm: {}, pmu: {}", pm, unitize(pm));
            // fmt::println("");

            CHECK(unitize(prr) == unitize(pm));
        }

        {
            /////////////////////////////////////////////////////////////////////////////
            // 4th: same at the 2nd step (reflecion of planes on planes), but with
            // planes for reflection and the center of rotation not in the origin
            /////////////////////////////////////////////////////////////////////////////

            // define points and planes
            // p0 was O_3dp, now shifted to new point
            auto p0 = vec3dp{1, 0.5, 0, 1};
            auto delta = p0 - O_3dp;
            auto p1 = vec3dp{1, 0, 0, 1} + delta;
            auto p2 = vec3dp{1, 1, 0, 1} + delta;
            auto p3 = vec3dp{0, 0, 1, 1} + delta;
            auto p = vec3dp{1, -0.5, 0, 1} + delta;

            auto pl1 = unitize(wdg(wdg(p0, p3), p1));
            auto pl2 = unitize(wdg(wdg(p0, p3), p2));

            auto l = wdg(p0, p);

            // reflect l on pl1 -> lr and reflect lr on pl2 -> lrr
            auto lr = -gr2(rgpr(rgpr(pl1, l), pl1));
            auto lrr = -gr2(rgpr(rgpr(pl2, lr), pl2));

            // fmt::println("");
            // fmt::println("l: {}, lu: {}, att(l): {}", l, unitize(l), att(l));
            // fmt::println("");
            // fmt::println("pl1: {}, pl1u: {}, att(pl1): {}", pl1, unitize(pl1),
            // att(pl1)); fmt::println("pl2: {}, pl2u: {}, att(pl2): {}", pl2,
            // unitize(pl2), att(pl2)); fmt::println(""); fmt::println("lr: {},
            // lru: {},"
            //              "att(lr): {}",
            //              lr, unitize(lr), att(lr));
            // fmt::println("lrr: {}, lrru: {}, "
            //              "att(lrr): {}",
            //              lrr, unitize(lrr), att(lrr));
            // fmt::println("");

            CHECK(unitize(lr) == unitize(join(p0, vec3dp{1, 0.5, 0, 1} + delta)));
            CHECK(unitize(lrr) == unitize(join(p0, vec3dp{0.5, 1, 0, 1} + delta)));

            // show that prr can be obtained directly from a rotation via a motor
            // as pm
            auto motor = rgpr(pl2, pl1);

            auto lm = gr2(rgpr(rgpr(motor, l), rrev(motor)));

            // fmt::println("");
            // fmt::println("lm: {}, lmu: {}, att(lm): {}", lm, unitize(lm),
            // att(lm)); fmt::println("");

            CHECK(lrr == lm);
            CHECK(unitize(lrr) == unitize(lm));
        }

        {
            /////////////////////////////////////////////////////////////////////////////
            // 5th step: do the same as above, but use the optimized motor
            // formulas
            /////////////////////////////////////////////////////////////////////////////

            // define points and planes
            // p0 was O_3dp, now shifted to that new point
            auto p0 = vec3dp{1, 0.5, 0, 1};
            auto delta = p0 - O_3dp;
            auto p1 = vec3dp{1, 0, 0, 1} + delta;
            auto p2 = vec3dp{1, 1, 0, 1} + delta;
            auto p3 = vec3dp{0, 0, 1, 1} + delta;
            auto p = vec3dp{1, -0.5, 0, 1} + delta;

            auto pl1 = unitize(wdg(wdg(p0, p3), p1));
            auto pl2 = unitize(wdg(wdg(p0, p3), p2));

            auto l = wdg(p0, p);

            auto R = get_motor_from_planes(pl1, pl2);
            CHECK(R == unitize(rgpr(pl2, pl1)));

            auto pm_manual = gr1(rgpr(rgpr(R, p), rrev(R)));
            auto pm_orig = move3dp(p, R);
            auto pm = move3dp(p, R);

            CHECK(pm_manual == pm_orig);
            CHECK(pm_manual == pm);

            auto lm_manual = gr2(rgpr(rgpr(R, l), rrev(R)));
            auto lm_orig = move3dp(l, R);
            auto lm = move3dp(l, R);

            // fmt::println("");
            // fmt::println("lm_orig: {}, lmu_orig: {}, att(lm_orig): {}",
            // lm_orig,
            //              unitize(lm_orig), att(lm_orig));
            // fmt::println("");
            // fmt::println("");
            // fmt::println("lm: {}, lmu: {}, att(lm): {}", lm, unitize(lm),
            // att(lm)); fmt::println("");

            CHECK(lm_manual == lm_orig);
            CHECK(lm_manual == lm);
        }

        //     {
        //         /////////////////////////////////////////////////////////////////////////////
        //         // 6th step: optional speed testing for the optimized motor formulas
        //         // -> advantage for debug mode, but not when enabling optimization
        //         /////////////////////////////////////////////////////////////////////////////

        //         // define points and planes
        //         // p0 was O_3dp, now shifted to that new position
        //         auto p0 = vec3dp{1, 0.5, 0, 1};
        //         auto delta = p0 - O_3dp;
        //         auto p1 = vec3dp{1, 0, 0, 1} + delta;
        //         auto p2 = vec3dp{1, 1, 0, 1} + delta;
        //         auto p3 = vec3dp{0, 0, 1, 1} + delta;
        //         auto p = vec3dp{1, -0.5, 0, 1} + delta;

        //         auto pl1 = unitize(wdg(wdg(p0, p3), p1));
        //         auto pl2 = unitize(wdg(wdg(p0, p3), p2));

        //         auto l = wdg(p0, p);
        //         auto pl = wdg(wdg(p0, p), p3);

        //         auto R = get_motor_from_planes(pl1, pl2);
        //         CHECK(R == unitize(rgpr(pl2, pl1)));

        //         // checking time required
        //         constexpr size_t steps = 10'000'000;
        //         vec3dp pm_sum_orig{};
        //         auto start = std::chrono::system_clock::now();
        //         for (size_t i = 0; i < steps; ++i) {
        //             auto pm_orig = move3dp(p, R);
        //             pm_sum_orig += pm_orig; // just to avoid replacement with opt
        //         }
        //         auto end = std::chrono::system_clock::now();
        //         auto elapsed =
        //             std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
        //         fmt::println("");
        //         fmt::println("The measurement orig for point took {}", elapsed);
        //         fmt::println("pm_sum_orig = {}", unitize(pm_sum_orig * (1.0 / steps)));

        //         vec3dp pm_sum{};
        //         start = std::chrono::system_clock::now();
        //         for (size_t i = 0; i < steps; ++i) {
        //             auto pm = move3dp_opt(p, R);
        //             pm_sum += pm; // just to avoid full replacement with opt
        //         }
        //         end = std::chrono::system_clock::now();
        //         elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(end -
        //         start); fmt::println("The measurement opt for point took {}", elapsed);
        //         fmt::println("pm_sum = {}", unitize(pm_sum * (1.0 / steps)));
        //         fmt::println("");

        //         bivec3dp lm_sum_orig{};
        //         start = std::chrono::system_clock::now();
        //         for (size_t i = 0; i < steps; ++i) {
        //             auto lm_orig = move3dp(l, R);
        //             lm_sum_orig += lm_orig; // just to avoid replacement with opt
        //         }
        //         end = std::chrono::system_clock::now();
        //         elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(end -
        //         start); fmt::println("The measurement orig for line took {}", elapsed);
        //         fmt::println("lm_sum_orig = {}", lm_sum_orig * (1.0 / steps));

        //         bivec3dp lm_sum{};
        //         start = std::chrono::system_clock::now();
        //         for (size_t i = 0; i < steps; ++i) {
        //             auto lm = move3dp(l, R);
        //             lm_sum += lm; // just to avoid replacement with opt
        //         }
        //         end = std::chrono::system_clock::now();
        //         elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(end -
        //         start); fmt::println("The measurement opt for line took {}", elapsed);
        //         fmt::println("lm_sum = {}", lm_sum * (1.0 / steps));
        //         fmt::println("");

        //         trivec3dp tm_sum_orig{};
        //         start = std::chrono::system_clock::now();
        //         for (size_t i = 0; i < steps; ++i) {
        //             auto tm_orig = move3dp(pl, R);
        //             tm_sum_orig += tm_orig; // just to avoid replacement with opt
        //         }
        //         end = std::chrono::system_clock::now();
        //         elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(end -
        //         start); fmt::println("The measurement orig for line took {}", elapsed);
        //         fmt::println("tm_sum_orig = {}", tm_sum_orig * (1.0 / steps));

        //         trivec3dp tm_sum{};
        //         start = std::chrono::system_clock::now();
        //         for (size_t i = 0; i < steps; ++i) {
        //             auto tm = move3dp(pl, R);
        //             tm_sum += tm; // just to avoid replacement with opt
        //         }
        //         end = std::chrono::system_clock::now();
        //         elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(end -
        //         start); fmt::println("The measurement opt for line took {}", elapsed);
        //         fmt::println("tm_sum = {}", tm_sum * (1.0 / steps));
        //         fmt::println("");

        //         CHECK(pm_sum_orig * (1.0 / steps) == pm_sum * (1.0 / steps));
        //         CHECK(lm_sum_orig * (1.0 / steps) == lm_sum * (1.0 / steps));
        //         CHECK(tm_sum_orig * (1.0 / steps) == tm_sum * (1.0 / steps));

        //         // summary: manual optimization brings benefit in debug-mode.
        //         //          In release-mode with -O3 optimization there is no speed
        //         delta
        //         //          => manual optimization does NOT bring benefit        }
        //     }


        {
            /////////////////////////////////////////////////////////////////////////////
            // 7th: create the motors directly
            /////////////////////////////////////////////////////////////////////////////

            // define points and planes
            // p0 was O_3dp, now shifted to that new point
            auto p0 = vec3dp{1, 0.5, 0, 1};
            auto delta = p0 - O_3dp;
            auto p1 = vec3dp{1, 0, 0, 1} + delta;
            auto p2 = vec3dp{1, 1, 0, 1} + delta;
            auto p3 = vec3dp{0, 0, 1, 1} + delta;
            auto p = vec3dp{1, -0.5, 0, 1} + delta;
            auto pt = vec3dp{0.5, 1, 0, 1} + delta; // target point after applying motor

            auto pl1 = unitize(wdg(wdg(p0, p3), p1));
            auto pl2 = unitize(wdg(wdg(p0, p3), p2));

            auto l = wdg(p0, p);

            auto lis = unitize(rwdg(pl2, pl1)); // intersection line of planes
                                                // consistent orientation of line
                                                // w.r.t to rgpr used for motor only when
                                                // using this sequence, otherwise the
                                                // attitude will be in the other direction

            auto R = get_motor_from_planes(pl1, pl2);
            CHECK(R == unitize(rgpr(pl2, pl1)));

            auto pm = gr1(rgpr(rgpr(R, p), rrev(R)));  // transformation
            auto pb = gr1(rgpr(rgpr(rrev(R), pm), R)); // reverse transformation

            // fmt::println("");
            // fmt::println("pl1:        {:.4g}", pl1);
            // fmt::println("bulk:       {:.4g}", bulk(pl1));
            // fmt::println("weight:     {:.4g}", weight(pl1));
            // fmt::println("bulk_nrm:   {:.4g}", bulk_nrm(pl1));
            // fmt::println("weight_nrm: {:.4g}", weight_nrm(pl1));
            // fmt::println("");
            // fmt::println("pl2:        {:.4g}", pl2);
            // fmt::println("bulk:       {:.4g}", bulk(pl2));
            // fmt::println("weight:     {:.4g}", weight(pl2));
            // fmt::println("bulk_nrm:   {:.4g}", bulk_nrm(pl2));
            // fmt::println("weight_nrm: {:.4g}", weight_nrm(pl2));
            // fmt::println("");
            // fmt::println("R:          {:.4g}", R);
            // fmt::println("bulk:       {:.4g}", bulk(R));
            // fmt::println("weight:     {:.4g}", weight(R));
            // fmt::println("bulk_nrm:   {:.4g}", bulk_nrm(R));
            // fmt::println("weight_nrm: {:.4g}", weight_nrm(R));
            // fmt::println("");
            // fmt::println("lis:        {:.4g}", lis);
            // fmt::println("att(lis):   {:.4g}", att(lis));
            // fmt::println("");
            // fmt::println("pt: {:.4g}, ptu: {:.4g} (target value)", pt, unitize(pt));
            // fmt::println("pm: {:.4g}, pmu: {:.4g} (after trafo)", pm, unitize(pm));
            // fmt::println("pb: {:.4g}, pbu: {:.4g} (after backtrafo)", pb, unitize(pb));
            // fmt::println("");

            CHECK(unitize(pm) == unitize(pt));
            CHECK(unitize(pb) == unitize(p));

            // now build the motor by hand
            auto S = get_motor(lis, pi / 2.); // ATTENTION: sign of turning angle depends
                                              //            on attitude of line!
            auto ps = move3dp(p, S);

            // fmt::println("");
            // fmt::println("S:          {:.4g}", S);
            // fmt::println("bulk:       {:.4g}", bulk(S));
            // fmt::println("weight:     {:.4g}", weight(S));
            // fmt::println("bulk_nrm:   {:.4g}", bulk_nrm(S));
            // fmt::println("weight_nrm: {:.4g}", weight_nrm(S));
            // fmt::println("");

            CHECK(R == S);
            CHECK(ps == pt);
            CHECK(move3dp(l, S) == wdg(p0, pt));

            auto T = get_motor(delta);
            auto pst = move3dp(p, T);
            // fmt::println("");
            // fmt::println("p: {:.4g}, pu: {:.4g}", p, unitize(p));
            // fmt::println("delta: {:.4g}", delta);
            // fmt::println("T: {:.4g}, Tu: {:.4g}", T, unitize(T));
            // fmt::println("pst: {:.4g}, pstu: {:.4g} (after trafo)", pst, unitize(pst));
            // fmt::println("");

            CHECK(pst == p + delta);
        }
    }


    TEST_CASE("MVec3dp: complement operation")
    {
        fmt::println("MVec3dp: complement operation");

        auto s = scalar3dp{5.0};
        auto v = vec3dp{1.0, 2.0, 3.0, 1.0};
        auto B = bivec3dp{-1.0, 2.0, 1.0, -10.0, 20.0, 10.0};
        auto t = trivec3dp{3.0, 6.0, 9.0, 3.0};
        auto ps = pscalar3dp{-5.0};

        auto mv = mvec3dp{s, v, B, t, ps};
        auto mv_e = mvec3dp_e{s, B, ps};
        auto mv_u = mvec3dp{v, t};

        auto s2 = scalar3dp{2.5};
        auto v2 = vec3dp{0.5, 1.0, 1.5, 2.0};
        auto B2 = bivec3dp{5.0, 10.0, 15.0, 50.0, 100.0, 150.0};
        auto t2 = trivec3dp{1.5, 3.0, 4.5, 6.0};
        auto ps2 = pscalar3dp{-1.5};

        fmt::println("s = {}, r_cmpl(s) = {}", s, r_cmpl(s));
        fmt::println("bulk_nrm_sq(s) = {}, wdg(s, r_cmpl(s)) = {}", bulk_nrm_sq(s),
                     wdg(s, r_cmpl(s)));
        fmt::println("");
        fmt::println("v = {}, r_cmpl(v) = {}", v, r_cmpl(v));
        fmt::println("bulk_nrm_sq(v) = {}", bulk_nrm_sq(v));
        fmt::println("weight_nrm_sq(v) = {}, ", weight_nrm_sq(v));
        fmt::println("geom_nrm(v) = {}", geom_nrm(v));
        fmt::println("geom_nrm_sq(v) = {}, ", geom_nrm_sq(v));
        fmt::println("wdg(v, r_cmpl(v)) = {}", wdg(v, r_cmpl(v)));
        fmt::println("");

        // following checks are only valid for blades, not for multivectors
        CHECK(wdg(s, r_cmpl(s)) == geom_nrm_sq(s) * I_3dp);
        CHECK(wdg(v, r_cmpl(v)) == geom_nrm_sq(v) * I_3dp);
        CHECK(wdg(B, r_cmpl(B)) == geom_nrm_sq(B) * I_3dp);
        CHECK(wdg(t, r_cmpl(t)) == geom_nrm_sq(t) * I_3dp);
        CHECK(wdg(ps, r_cmpl(ps)) == geom_nrm_sq(ps) * I_3dp);

        CHECK(wdg(l_cmpl(s), s) == geom_nrm_sq(s) * I_3dp);
        CHECK(wdg(l_cmpl(v), v) == geom_nrm_sq(v) * I_3dp);
        CHECK(wdg(l_cmpl(B), B) == geom_nrm_sq(B) * I_3dp);
        CHECK(wdg(l_cmpl(t), t) == geom_nrm_sq(t) * I_3dp);
        CHECK(wdg(l_cmpl(ps), ps) == geom_nrm_sq(ps) * I_3dp);

        // complement properties (right and left complements are inverse to each
        // other)
        CHECK(l_cmpl(r_cmpl(s)) == s);
        CHECK(l_cmpl(r_cmpl(v)) == v);
        CHECK(l_cmpl(r_cmpl(B)) == B);
        CHECK(l_cmpl(r_cmpl(t)) == t);
        CHECK(l_cmpl(r_cmpl(ps)) == ps);
        CHECK(l_cmpl(r_cmpl(mv)) == mv);
        CHECK(l_cmpl(r_cmpl(mv_e)) == mv_e);
        CHECK(l_cmpl(r_cmpl(mv_u)) == mv_u);

        CHECK(r_cmpl(l_cmpl(s)) == s);
        CHECK(r_cmpl(l_cmpl(v)) == v);
        CHECK(r_cmpl(l_cmpl(B)) == B);
        CHECK(r_cmpl(l_cmpl(t)) == t);
        CHECK(r_cmpl(l_cmpl(ps)) == ps);
        CHECK(r_cmpl(l_cmpl(mv)) == mv);
        CHECK(r_cmpl(l_cmpl(mv_e)) == mv_e);
        CHECK(r_cmpl(l_cmpl(mv_u)) == mv_u);

        // complement values
        CHECK(r_cmpl(scalar3dp(1.0)) == I_3dp);
        CHECK(r_cmpl(e1_3dp) == e423_3dp);
        CHECK(r_cmpl(e2_3dp) == e431_3dp);
        CHECK(r_cmpl(e3_3dp) == e412_3dp);
        CHECK(r_cmpl(e4_3dp) == e321_3dp);
        CHECK(r_cmpl(e41_3dp) == -e23_3dp);
        CHECK(r_cmpl(e42_3dp) == -e31_3dp);
        CHECK(r_cmpl(e43_3dp) == -e12_3dp);
        CHECK(r_cmpl(e23_3dp) == -e41_3dp);
        CHECK(r_cmpl(e31_3dp) == -e42_3dp);
        CHECK(r_cmpl(e12_3dp) == -e43_3dp);
        CHECK(r_cmpl(e423_3dp) == -e1_3dp);
        CHECK(r_cmpl(e431_3dp) == -e2_3dp);
        CHECK(r_cmpl(e412_3dp) == -e3_3dp);
        CHECK(r_cmpl(e321_3dp) == -e4_3dp);
        CHECK(r_cmpl(I_3dp) == scalar3dp(1.0));

        CHECK(l_cmpl(scalar3dp(1.0)) == I_3dp);
        CHECK(l_cmpl(e1_3dp) == -e423_3dp);
        CHECK(l_cmpl(e2_3dp) == -e431_3dp);
        CHECK(l_cmpl(e3_3dp) == -e412_3dp);
        CHECK(l_cmpl(e4_3dp) == -e321_3dp);
        CHECK(l_cmpl(e41_3dp) == -e23_3dp);
        CHECK(l_cmpl(e42_3dp) == -e31_3dp);
        CHECK(l_cmpl(e43_3dp) == -e12_3dp);
        CHECK(l_cmpl(e23_3dp) == -e41_3dp);
        CHECK(l_cmpl(e31_3dp) == -e42_3dp);
        CHECK(l_cmpl(e12_3dp) == -e43_3dp);
        CHECK(l_cmpl(e423_3dp) == e1_3dp);
        CHECK(l_cmpl(e431_3dp) == e2_3dp);
        CHECK(l_cmpl(e412_3dp) == e3_3dp);
        CHECK(l_cmpl(e321_3dp) == e4_3dp);
        CHECK(l_cmpl(I_3dp) == scalar3dp(1.0));


        // complements are defined for basis elements only
        // => magnitude has to be covered separately for non-normalized elements

        // left complements
        CHECK(wdg(l_cmpl(s), s) / geom_nrm_sq(s) == I_3dp);
        CHECK(wdg(l_cmpl(v), v) / geom_nrm_sq(v) == I_3dp);
        CHECK(wdg(l_cmpl(B), B) / geom_nrm_sq(B) == I_3dp);
        CHECK(wdg(l_cmpl(t), t) / geom_nrm_sq(t) == I_3dp);
        CHECK(wdg(l_cmpl(ps), ps) / geom_nrm_sq(ps) == I_3dp);

        // right complements
        CHECK(wdg(s, r_cmpl(s)) / geom_nrm_sq(s) == I_3dp);
        CHECK(wdg(v, r_cmpl(v)) / geom_nrm_sq(v) == I_3dp);
        CHECK(wdg(B, r_cmpl(B)) / geom_nrm_sq(B) == I_3dp);
        CHECK(wdg(t, r_cmpl(t)) / geom_nrm_sq(t) == I_3dp);
        CHECK(wdg(ps, r_cmpl(ps)) / geom_nrm_sq(ps) == I_3dp);

        // correspondence of complements with geometric products:
        // bulk_duals differ from complements in pga3dp (influence of degenerate metric)
        // left and right bulk duals correspond to
        // left and right complements of the bulk in pga3dp
        CHECK((I_3dp * rev(s)) == l_bulk_dual(s));
        CHECK((I_3dp * rev(v)) == l_bulk_dual(v));
        CHECK((I_3dp * rev(B)) == l_bulk_dual(B));
        CHECK((I_3dp * rev(t)) == l_bulk_dual(t));
        CHECK((I_3dp * rev(ps)) == l_bulk_dual(ps));

        CHECK((rev(s) * I_3dp) == r_bulk_dual(s));
        CHECK((rev(v) * I_3dp) == r_bulk_dual(v));
        CHECK((rev(B) * I_3dp) == r_bulk_dual(B));
        CHECK((rev(t) * I_3dp) == r_bulk_dual(t));
        CHECK((rev(ps) * I_3dp) == r_bulk_dual(ps));


        // linearity of the right and left complement operation
        double a = 2.0;
        CHECK(r_cmpl(a * s) == a * r_cmpl(s));
        CHECK(r_cmpl(a * v) == a * r_cmpl(v));
        CHECK(r_cmpl(a * B) == a * r_cmpl(B));
        CHECK(r_cmpl(a * t) == a * r_cmpl(t));
        CHECK(r_cmpl(a * ps) == a * r_cmpl(ps));

        CHECK(r_cmpl(s + s2) == r_cmpl(s) + r_cmpl(s2));
        CHECK(r_cmpl(v + v2) == r_cmpl(v) + r_cmpl(v2));
        CHECK(r_cmpl(B + B2) == r_cmpl(B) + r_cmpl(B2));
        CHECK(r_cmpl(t + t2) == r_cmpl(t) + r_cmpl(t2));
        CHECK(r_cmpl(ps + ps2) == r_cmpl(ps) + r_cmpl(ps2));

        CHECK(l_cmpl(a * s) == a * l_cmpl(s));
        CHECK(l_cmpl(a * v) == a * l_cmpl(v));
        CHECK(l_cmpl(a * B) == a * l_cmpl(B));
        CHECK(l_cmpl(a * t) == a * l_cmpl(t));
        CHECK(l_cmpl(a * ps) == a * l_cmpl(ps));

        CHECK(l_cmpl(s + s2) == l_cmpl(s) + l_cmpl(s2));
        CHECK(l_cmpl(v + v2) == l_cmpl(v) + l_cmpl(v2));
        CHECK(l_cmpl(B + B2) == l_cmpl(B) + l_cmpl(B2));
        CHECK(l_cmpl(t + t2) == l_cmpl(t) + l_cmpl(t2));
        CHECK(l_cmpl(ps + ps2) == l_cmpl(ps) + l_cmpl(ps2));

        // check regressive wedge product expressed in terms of
        // wegde product and complement operation
        CHECK(rwdg(t, t2) == l_cmpl(wdg(r_cmpl(t), r_cmpl(t2))));
        CHECK(rwdg(t, B) == l_cmpl(wdg(r_cmpl(t), r_cmpl(B))));
        CHECK(rwdg(B, t) == l_cmpl(wdg(r_cmpl(B), r_cmpl(t))));
        CHECK(rwdg(t, v) == l_cmpl(wdg(r_cmpl(t), r_cmpl(v))));
        CHECK(rwdg(v, t) == l_cmpl(wdg(r_cmpl(v), r_cmpl(t))));
        CHECK(rwdg(B, B2) == l_cmpl(wdg(r_cmpl(B), r_cmpl(B2))));

        CHECK(l_cmpl(rwdg(B, B2)) == wdg(r_cmpl(B), r_cmpl(B2)));
        CHECK(l_cmpl(wdg(v, v2)) == rwdg(r_cmpl(v), r_cmpl(v2)));

        // origin and horizon
        CHECK(H_3dp == r_cmpl(O_3dp));
        CHECK(O_3dp == l_cmpl(H_3dp));
    }

    TEST_CASE("MVec3dp: bulk and weight")
    {
        fmt::println("MVec3dp: bulk and weight");

        auto p1 = vec3dp{-2.0, 1.0, 1.0, 1.0};
        auto p2 = vec3dp{2.0, 1.0, 2.0, 2.0};
        auto p3 = vec3dp{2.0, 1.0, 1.0, 3.0};

        auto l1 = bivec3dp{2.0, 1.0, -1.0, 20.0, 10.0, -10.0};
        auto l2 = bivec3dp{-2.0, -1.0, 3.0, -20.0, -10.0, 30.0};
        auto l3 = wdg(p1, p3);

        auto t1 = trivec3dp{-6.0, 3.0, 3.0, 3.0};
        auto t2 = trivec3dp{6.0, 3.0, 6.0, 6.0};
        auto t3 = trivec3dp{6.0, 3.0, 3.0, 9.0};

        // bulk and weight
        CHECK(bulk(p1) == vec3dp{p1.x, p1.y, p1.z, 0.0});
        CHECK(weight(p1) == vec3dp{0.0, 0.0, 0.0, p1.w});
        CHECK(bulk(l1) == bivec3dp{0.0, 0.0, 0.0, l1.mx, l1.my, l1.mz});
        CHECK(weight(l1) == bivec3dp{l1.vx, l1.vy, l1.vz, 0.0, 0.0, 0.0});
        CHECK(bulk(t1) == trivec3dp{0.0, 0.0, 0.0, t1.w});
        CHECK(weight(t1) == trivec3dp{t1.x, t1.y, t1.z, 0.0});

        // bulk_nrm_sq and weight_nrm_sq
        CHECK(bulk_nrm_sq(p1) == p1.x * p1.x + p1.y * p1.y + p1.z * p1.z);
        CHECK(weight_nrm_sq(p1) == p1.w * p1.w);
        CHECK(bulk_nrm_sq(l1) == l1.mx * l1.mx + l1.my * l1.my + l1.mz * l1.mz);
        CHECK(weight_nrm_sq(l1) == l1.vx * l1.vx + l1.vy * l1.vy + l1.vz * l1.vz);
        CHECK(bulk_nrm_sq(t1) == t1.w * t1.w);
        CHECK(weight_nrm_sq(t1) == t1.x * t1.x + t1.y * t1.y + t1.z * t1.z);

        // bulk_nrm and weight_nrm
        CHECK(bulk_nrm(p1) == std::sqrt(p1.x * p1.x + p1.y * p1.y + p1.z * p1.z));
        CHECK(weight_nrm(p1) == std::sqrt(p1.w * p1.w));
        CHECK(bulk_nrm(l1) == std::sqrt(l1.mx * l1.mx + l1.my * l1.my + l1.mz * l1.mz));
        CHECK(weight_nrm(l1) == std::sqrt(l1.vx * l1.vx + l1.vy * l1.vy + l1.vz * l1.vz));
        CHECK(bulk_nrm(t1) == std::sqrt(t1.w * t1.w));
        CHECK(weight_nrm(t1) == std::sqrt(t1.x * t1.x + t1.y * t1.y + t1.z * t1.z));


        // geom_nrm
        CHECK(geom_nrm(p1).c0 == bulk_nrm(p1));
        CHECK(geom_nrm(p1).c1 == weight_nrm(p1));
        CHECK(geom_nrm(l1).c0 == bulk_nrm(l1));
        CHECK(geom_nrm(l1).c1 == weight_nrm(l1));
        CHECK(geom_nrm(t1).c0 == bulk_nrm(t1));
        CHECK(geom_nrm(t1).c1 == weight_nrm(t1));
        // the ratio is scale-free: equal to the last bit in double, to rounding in float
        if constexpr (value_t_is_double) {
            CHECK(geom_nrm(l1).c0 / geom_nrm(l1).c1 == geom_nrm(l2).c0 / geom_nrm(l2).c1);
        }
        else {
            CHECK(geom_nrm(l1).c0 / geom_nrm(l1).c1 ==
                  doctest::Approx(geom_nrm(l2).c0 / geom_nrm(l2).c1));
        }

        // attitude
        CHECK(att(p1) == p1.w);
        CHECK(att(p1) == rwdg(p1, r_cmpl(e4_3dp)));
        CHECK(att(p2) == p2.w);
        CHECK(att(p2) == rwdg(p2, r_cmpl(e4_3dp)));
        CHECK(att(l1) == vec3dp{l1.vx, l1.vy, l1.vz, 0.0});
        CHECK(att(l1) == rwdg(l1, r_cmpl(e4_3dp)));
        CHECK(att(l2) == rwdg(l2, r_cmpl(e4_3dp)));
        CHECK(att(l3) == rwdg(l3, r_cmpl(e4_3dp)));
        CHECK(att(t1) == bivec3dp{0.0, 0.0, 0.0, t1.x, t1.y, t1.z});
        CHECK(att(t1) == rwdg(t1, r_cmpl(e4_3dp)));
        CHECK(att(t2) == bivec3dp{0.0, 0.0, 0.0, t2.x, t2.y, t2.z});
        CHECK(att(t2) == rwdg(t2, r_cmpl(e4_3dp)));
        CHECK(att(t3) == bivec3dp{0.0, 0.0, 0.0, t3.x, t3.y, t3.z});
        CHECK(att(t3) == rwdg(t3, r_cmpl(e4_3dp)));
    }

    TEST_CASE("MVec3dp: euclidean distance")
    {
        fmt::println("MVec3dp: euclidean distance");

        auto p0 = O_3dp;
        auto p1 = vec3dp{0.0, 3.0, 0.0, 1.0};
        auto p2 = vec3dp{1.0, 3.0, 0.0, 1.0};
        auto p3 = vec3dp{0.0, 0.0, 1.0, 1.0};

        auto p1u = unitize(p1);
        auto p2u = unitize(p2);
        auto delta = p2u - p1u;

        // fmt::println("");
        // fmt::println("p1  = {}, p2  = {}", p1, p2);
        // fmt::println("p1u = {}, p2u = {}", p1u, p2u);
        // fmt::println("delta = {}, nrm(delta) = {}", delta, nrm(delta));
        // fmt::println("");

        auto l1 = join(p1, p2);
        auto l2 = join(p0, p3);

        auto t1 = e431_3dp;


        auto dist_p0_p1 = dist3dp(p0, p1);
        auto dist_p1_p2 = dist3dp(p1, p2);
        auto dist_p1_l1 = dist3dp(p1, l1);
        auto dist_l1_p1 = dist3dp(l1, p1);
        auto dist_p2_t1 = dist3dp(p2, t1);
        auto dist_l1_l2 = dist3dp(l1, l2);

        // fmt::println("");
        // fmt::println("dist_p1_p2 = {}, dist = {}", dist_p1_p2,
        //              dist_p1_p2.c0 / dist_p1_p2.c1);
        // fmt::println("dist_p1_l1 = {}, dist = {}", dist_p1_l1,
        //              dist_p1_l1.c0 / dist_p1_l1.c1);
        // fmt::println("dist_l1_p1 = {}, dist = {}", dist_l1_p1,
        //              dist_l1_p1.c0 / dist_l1_p1.c1);
        // fmt::println("");
        // fmt::println("dist_p1_t1 = {}, dist = {}", dist_p1_t1,
        //              dist_p1_t1.c0 / dist_p1_t1.c1);
        // fmt::println("");
        // fmt::println("dist_l1_l2 = {}, dist = {}", dist_l1_l2,
        //              dist_l1_l2.c0 / dist_l1_l2.c1);
        // fmt::println("");

        CHECK(to_val(bulk_nrm(delta)) == dist_p1_p2.c0 / dist_p1_p2.c1);
        CHECK(bulk_nrm(bulk_normalize(delta)) == dist_p1_p2.c0 / dist_p1_p2.c1);
        CHECK(dist_p1_p2.c0 / dist_p1_p2.c1 == 1);
        CHECK(dist_p1_l1 == dist_l1_p1);
        CHECK(dist_p2_t1.c0 / dist_p2_t1.c1 == 3);
        CHECK(dist_l1_l2 == dist_p0_p1);

        // auto res = rwdg(pscalar3dp(2.5), H_3dp);
        // fmt::println("res = {}", res);
    }

    TEST_CASE("MVec3dp: metric / antimetric exomorphisms (G, rG) - comparison table")
    {
        fmt::println(
            "MVec3dp: metric / antimetric exomorphisms (G, rG) - comparison table");
        fmt::println("");

        ////////////////////////////////////////////////////////////////////////////////
        // Exomorphism comparison table for pga3dp = G(3,0,1), det = 0 (degenerate).
        //
        // A metric algebra carries TWO exomorphisms (Lengyel, "PGA Illuminated"):
        //   - the metric      G : a WEDGE exomorphism
        //         G(wdg(a,b))   == wdg(G(a),G(b))
        //   - the antimetric rG : an ANTIWEDGE exomorphism
        //         rG(rwdg(a,b)) == rwdg(rG(a),rG(b))
        // related by  G * rG = det(metric) * I. pga3dp is DEGENERATE: the null vector e4
        // has m4 = 0, so det = 0 and  G * rG = 0. G and rG have DISJOINT support -- the
        // PGA bulk/weight split (bulk_dual uses G, weight_dual uses rG). The g_S * rG_S
        // column is 0 (= det) at every blade.
        //
        // For each basis blade e_S (vectors in index set S):
        //   P(e_S) = prod_{i in S} m_i   (pure product; 0 whenever e4 in S)
        //   Q(e_S) = sigma(k) * P        (the blade square e_S . e_S),
        //            sigma(k) = (-1)^(k(k-1)/2)
        // and g_S = the value STORED in pga3dp_metric (ga_usr_consts.hpp), read straight
        // off the diagonal. PGA stores P, so g_S == P at every grade. P and Q diverge at
        // e23,e31,e12 (k=2) and e321 (k=3); the pseudoscalar e1234 (k=4) holds P=Q=0.
        ////////////////////////////////////////////////////////////////////////////////

        int const m[4] = {1, 1, 1, 0}; // e1^2, e2^2, e3^2, e4^2 (e4 null)
        char const* nm[16] = {"1",    "e1",   "e2",   "e3",   "e4",  "e41",
                              "e42",  "e43",  "e23",  "e31",  "e12", "e423",
                              "e431", "e412", "e321", "e1234"};
        int const msk[16] = {0, 1, 2, 4, 8, 9, 10, 12, 6, 5, 3, 14, 13, 11, 7, 15};
        int const full = 0b1111;
        auto const grade = [](int mask) {
            int k = 0;
            for (int i = 0; i < 4; ++i)
                k += (mask >> i) & 1;
            return k;
        };
        auto const Pof = [&](int mask) {
            int p = 1;
            for (int i = 0; i < 4; ++i)
                if (mask & (1 << i)) p *= m[i];
            return p;
        };
        auto const sigma = [](int k) { return ((k * (k - 1) / 2) & 1) ? -1 : 1; };
        auto const idx_of = [&](int mask) {
            for (int i = 0; i < 16; ++i)
                if (msk[i] == mask) return i;
            return 0;
        };
        auto const Gv = pga3dp_metric_view();
        auto const storedM = [&](int mask) {
            int const i = idx_of(mask);
            return Gv[i, i];
        };

        int const det = Pof(full);

        fmt::println("   blade |  k |  P |  Q | g_S | rG_S | g_S*rG_S(=det={:+})", det);
        fmt::println("   ------+----+----+----+-----+------+-------------------");
        for (int i = 0; i < 16; ++i) {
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
        CHECK(det == 0); // degenerate

        ////////////////////////////////////////////////////////////////////////////////
        // Library handles. pga3dp is EVEN-dimensional and degenerate. The metric dual
        // splits into bulk and weight parts with left/right handedness:
        // r_bulk_dual = r_cmpl(G . A), r_weight_dual = r_cmpl(rG . A). With
        // l_cmpl o r_cmpl = id, undoing the right complement recovers the bare metrics:
        //   Gx  = l_cmpl o r_bulk_dual     -- the stored bulk metric G (= the array)
        //   rGx = l_cmpl o r_weight_dual   -- the weight antimetric rG (complement prod)
        ////////////////////////////////////////////////////////////////////////////////
        auto const Gx = [](auto const& X) { return l_cmpl(r_bulk_dual(X)); };
        auto const rGx = [](auto const& X) { return l_cmpl(r_weight_dual(X)); };

        auto const v = vec3dp{3.0, 5.0, 7.0, 9.0};
        auto const B = bivec3dp{1.0, 2.0, 3.0, 4.0, 5.0, 6.0};

        // G * rG = det * I = 0 (degenerate): bulk metric G and weight antimetric rG have
        // DISJOINT support, so the composition annihilates every element.
        CHECK(rGx(Gx(v)) == vec3dp{});
        CHECK(rGx(Gx(B)) == bivec3dp{});

        // (a) Gx (the bulk metric) is a WEDGE exomorphism -- holds through null e4 too
        CHECK(Gx(wdg(e1_3dp, e2_3dp)) == wdg(Gx(e1_3dp), Gx(e2_3dp))); // -> e12
        CHECK(Gx(wdg(e1_3dp, e4_3dp)) == wdg(Gx(e1_3dp), Gx(e4_3dp))); // null -> both 0
        // (b) rGx (the weight antimetric) is an ANTIWEDGE exomorphism
        CHECK(rGx(rwdg(e41_3dp, e423_3dp)) == rwdg(rGx(e41_3dp), rGx(e423_3dp))); // -> e4
        CHECK(rGx(rwdg(I_3dp, e4_3dp)) == rwdg(rGx(I_3dp), rGx(e4_3dp)));
    }

    TEST_CASE("MVec3dp: product tests (dot, rdot)")
    {
        fmt::println("MVec3dp: product tests (dot, rdot)");
        // tests based on "The inner products of geometric algebra", Leo Dorst


        // auto s1 = scalar3dp{2.0};
        auto v1 = vec3dp{1.0, -3.0, 0.0, 1.0};
        auto b1 = bivec3dp{2.0, -4.0, 1.0, -4.0, 8.0, -2.0};
        // auto t1 = trivec3dp{1.0, -5.0, 6.0, 7.0};
        // auto ps1 = pscalar3dp{-2.0};

        // auto s2 = scalar3dp{-1.0};
        // auto v2 = vec3dp{2.0, 1.5, 0.0};
        // // auto v2 = vec3dp{0.0, 1.0, 0.0};
        // auto b2 = bivec3dp{-2.0, 10.5, 3.0};
        // auto ps2 = pscalar3dp{3.0};

        // auto s3 = scalar3dp{-10.0};
        // auto v3 = vec3dp{-2.0, 4.0, -10.0};
        // auto b3 = bivec3dp{1.0, -2.0, 3.0};
        // auto ps3 = pscalar3dp{-12.0};

        // dot product (difference due to different definition of scalar product)
        CHECK(dot(scalar3dp(1.0), scalar3dp(1.0)) == scalar3dp(1.0));
        CHECK(dot(e1_3dp, e1_3dp) == scalar3dp(1.0));
        CHECK(dot(e2_3dp, e2_3dp) == scalar3dp(1.0));
        CHECK(dot(e3_3dp, e3_3dp) == scalar3dp(1.0));
        CHECK(dot(e4_3dp, e4_3dp) == scalar3dp(0.0));

        CHECK(dot(e41_3dp, e41_3dp) == scalar3dp(0.0));
        CHECK(dot(e42_3dp, e42_3dp) == scalar3dp(0.0));
        CHECK(dot(e43_3dp, e43_3dp) == scalar3dp(0.0));
        CHECK(dot(e23_3dp, e23_3dp) == scalar3dp(1.0));
        CHECK(dot(e31_3dp, e31_3dp) == scalar3dp(1.0));
        CHECK(dot(e12_3dp, e12_3dp) == scalar3dp(1.0));

        CHECK(dot(e423_3dp, e423_3dp) == scalar3dp(0.0));
        CHECK(dot(e431_3dp, e431_3dp) == scalar3dp(0.0));
        CHECK(dot(e412_3dp, e412_3dp) == scalar3dp(0.0));
        CHECK(dot(e321_3dp, e321_3dp) == scalar3dp(1.0));
        CHECK(dot(pscalar3dp(1.0), pscalar3dp(1.0)) == scalar3dp(0.0));

        // regressive dot product
        CHECK(rdot(scalar3dp(1.0), scalar3dp(1.0)) == pscalar3dp(0.0));
        CHECK(rdot(e1_3dp, e1_3dp) == pscalar3dp(0.0));
        CHECK(rdot(e2_3dp, e2_3dp) == pscalar3dp(0.0));
        CHECK(rdot(e3_3dp, e3_3dp) == pscalar3dp(0.0));
        CHECK(rdot(e4_3dp, e4_3dp) == pscalar3dp(1.0));
        CHECK(rdot(e41_3dp, e41_3dp) == pscalar3dp(1.0));
        CHECK(rdot(e42_3dp, e42_3dp) == pscalar3dp(1.0));
        CHECK(rdot(e43_3dp, e43_3dp) == pscalar3dp(1.0));
        CHECK(rdot(e23_3dp, e23_3dp) == pscalar3dp(0.0));
        CHECK(rdot(e31_3dp, e31_3dp) == pscalar3dp(0.0));
        CHECK(rdot(e12_3dp, e12_3dp) == pscalar3dp(0.0));
        CHECK(rdot(e423_3dp, e423_3dp) == pscalar3dp(1.0));
        CHECK(rdot(e431_3dp, e431_3dp) == pscalar3dp(1.0));
        CHECK(rdot(e412_3dp, e412_3dp) == pscalar3dp(1.0));
        CHECK(rdot(e321_3dp, e321_3dp) == pscalar3dp(0.0));
        CHECK(rdot(pscalar3dp(1.0), pscalar3dp(1.0)) == pscalar3dp(1.0));

        // commutator and contraction are equal for a specific case with bivectors
        CHECK(cmt(v1, b1) == (b1 >> v1));
        CHECK(cmt(b1, v1) == (v1 << b1));
        CHECK(cmt(v1, b1) == -cmt(b1, v1));
    }

    TEST_CASE("MVec3dp: simple applications, complements, contraction, "
              "expansions")
    {
        fmt::println("MVec3dp: simple applications, complements, contraction, "
                     "expansions");

        auto s1 = scalar3dp{2.0};
        auto v1 = vec3dp{1.0, -3.0, 0.0, 1.0};
        auto b1 = bivec3dp{2.0, -4.0, 1.0, -4.0, 8.0, -2.0};
        auto t1 = trivec3dp{1.0, -5.0, 6.0, 7.0};
        auto ps1 = pscalar3dp{-2.0};
        auto M1 = mvec3dp{s1, v1, b1, t1, ps1};

        auto s2 = scalar3dp{1.0};
        auto v2 = vec3dp{-1.0, 3.0, 2.0, 1.0};
        auto b2 = bivec3dp{-2.0, 6.0, -1.0, 12.0, 6.0, -3.0};
        auto t2 = trivec3dp{-1.0, -3.0, -1.5, 2.0};
        auto ps2 = pscalar3dp{1.0};
        auto M2 = mvec3dp{s2, v2, b2, t2, ps2};

        // connection between inner product and geometric product
        CHECK(dot(M1, M2) == gr0(M1 * rev(M2)));
        CHECK(dot(M1, M2) == gr0(M2 * rev(M1)));

        // fmt::println("");
        // fmt::println("   M1         = {:g}", M1);
        // fmt::println("   M2         = {:g}", M2);
        // fmt::println("   dot(M1,M2) = {:g}", dot(M1, M2));
        // fmt::println("   M1*rev(M2) = {:g}", M1 * rev(M2));
        // fmt::println("   M2*rev(M1) = {:g}", M2 * rev(M1));
        // fmt::println("");

        // connection between contraction and regressive wedge with dualized args
        l_bulk_contract3dp(M1, M2) = rwdg(l_cmpl(M1), M2);
        r_bulk_contract3dp(M1, M2) = rwdg(M1, r_cmpl(M2));
    }

    TEST_CASE("MVec3dp: join and meet (wdg, rwdg)")
    {
        fmt::println("MVec3dp: join and meet (wdg, rwdg)");

        auto p1 = point3d{2, 0, 1};
        auto p2 = point3d{4, 3, 1};
        auto l12 = join(p1, p2); // = wdg(p1, p2)

        auto p3 = point3d{0, 6, 1};
        auto pl123 = unitize(join(l12, p3)); // plane parallel to e12

        auto ln1 = unitize(join(point3d{0, 3, 0}, point3d{0, 3, 3}));
        auto pt12 = unitize(meet(ln1, pl123)); // should provide pt(0,3,1)

        auto pl123_2 = unitize(Plane3d(p1, p2, p3)); // check the ctor

        auto pl456 =
            unitize(Plane3d(point3d{2, 0, 3}, point3d{4, 3, 3}, point3d{0, 6, 3}));

        auto l_inf = meet(pl123, pl456); // gives a line at infinity
                                         // weighted by the distance of the planes

        // fmt::println("");
        // fmt::println("p1 = {}, p2 = {}, p3 = {}", p1, p2, p3);
        // fmt::println("l12      = {}, pl123      = {}", l12, pl123);
        // fmt::println("att(l12) = {}, att(pl123) = {}", att(l12), att(pl123));
        // fmt::println("pt12  = meet(l1, pl123)   = {}", pt12);
        // fmt::println("");
        // fmt::println("pl456 = {}", pl456);
        // fmt::println("l_inf = meet(pl123, pl456) = {}", l_inf);
        // fmt::println("att(l_inf)) = {}", att(l_inf));

        CHECK(join(p1, p2) == wdg(p1, p2));
        CHECK(pt12 == vec3dp{0, 3, 1, 1});
        CHECK(pl123 == pl123_2);
        CHECK(att(l_inf) == vec3dp{}); // line is at infinity
    }

    TEST_CASE("MVec3dp: orthogonal projections")
    {
        fmt::println("MVec3dp: orthogonal projections");

        auto pt0 = O_3dp;
        auto pt1 = vec3dp{1, 0, 0, 1};
        auto pt2 = vec3dp{1, 1, 0, 1};
        // auto pt3 = vec3dp{0, 1, 0, 1};
        // auto pt4 = vec3dp{0, 1, 1, 1};
        auto pt5 = vec3dp{0, 0, 1, 1};
        auto pt6 = vec3dp{1, 0, 1, 1};
        auto pt7 = vec3dp{1, 1, 1, 1};
        // auto pt8 = vec3dp{1, -1, 0, 1};
        auto pt9 = vec3dp{0, -1, 0, 1};

        auto ln01 = join(pt0, pt1); // line containing both points
        auto ln02 = join(pt0, pt2);
        auto ln06 = join(pt0, pt6);
        auto ln07 = join(pt0, pt7);
        auto ln09 = join(pt0, pt9);
        auto ln56 = join(pt5, pt6);

        auto a12 = angle(ln01, ln02);
        auto a21 = angle(ln02, ln01);
        auto a29 = angle(ln02, ln09);
        auto a92 = angle(ln09, ln02);
        auto a67 = angle(ln06, ln07);
        auto a256 = angle(ln02, ln56);

        auto pl = e431_3dp; // plane 31 "at the bottom" of the coordinate system
        auto pl2 = join(join(pt0, pt7), pt5);

        auto apl07 = angle(pl, ln07);
        auto apl70 = angle(ln07, pl);

        auto apl02 = angle(pl, pl2);

        // fmt::println("");
        // fmt::println("pt0  = {}, pt1  = {}, pt2  = {}, pt3  = {}", pt0, pt1,
        // pt2, pt3); fmt::println("pt4  = {}, pt5  = {}, pt6  = {}, pt7  = {}",
        // pt4, pt5, pt6, pt7); fmt::println("ln02 = {}", ln01);
        // fmt::println("ln02 = {}", ln02); fmt::println("ln07 = {}", ln07);
        // fmt::println("ln09 = {}", ln09); fmt::println("ln56 = {}", ln56);
        // fmt::println("pl = {}", pl);
        // fmt::println("pl2 = {}", pl2);
        // fmt::println("");
        // fmt::println("a12 = {}", rad2deg(a12));
        // fmt::println("a21 = {}", rad2deg(a21));
        // fmt::println("a29 = {}", rad2deg(a29));
        // fmt::println("a92 = {}", rad2deg(a92));
        // fmt::println("a67 = {}", rad2deg(a67));
        // fmt::println("a256 = {}", rad2deg(a256));
        // fmt::println("");
        // fmt::println("apl07 = {}", rad2deg(apl07));
        // fmt::println("apl70 = {}", rad2deg(apl70));
        // fmt::println("");
        // fmt::println("apl02 = {}", rad2deg(apl02));

        auto pt1p = ortho_proj3dp(pt7, pl);
        CHECK(pt1p == vec3dp{1, 0, 1, 1});

        auto pt4p = unitize(ortho_proj3dp(pt1, ln02));
        auto pt7p = unitize(ortho_proj3dp(vec3dp{1, 0, 1, 1}, ln07));
        value_t s = 0.5;
        value_t l = 2. / 3.;

        // fmt::println("pt4p  = {}", pt4p);
        // fmt::println("pt7p  = {}, dist07 = {}", pt7p, dist3dp(pt0, pt7));
        // fmt::println("dist07p = {}", dist3dp(pt0, pt7p));

        CHECK(pt4p == vec3dp{s, s, 0, 1});
        CHECK(pt7p == vec3dp{l, l, l, 1});

        auto ln67p = join(pt6, pt7p);
        auto phi = angle(ln67p, ln07);
        auto phi0607 = angle(ln06, ln07);

        // fmt::println("phi = {}", rad2deg(phi));
        // fmt::println("phi0607 = {}", rad2deg(phi0607));

        CHECK(phi0607 - std::atan(1. / std::sqrt(2.0)) < eps);

        auto ln7p = unitize(ortho_proj3dp(ln07, pl));
        CHECK(ln7p == unitize(ln06));
        CHECK(abs(phi - pi / 2) < eps);
        CHECK(apl07 == apl70);
        CHECK(a21 == a12);
        CHECK(a29 == a92);
        // signed: ln07 points along +y, to the side of e431's normal
        CHECK(apl07 == doctest::Approx(a67));
        CHECK(rad2deg(apl02) == 135);
        CHECK(a256 == a12);
    }

    TEST_CASE("MVec3dp: central projections")
    {
        fmt::println("MVec3dp: central projections");

        // central projection onto plane towards origin
        auto p1 = vec3dp{1, 0, 1, 1};
        auto p2 = vec3dp{1, 0, 0, 1};
        auto p3 = vec3dp{0, 1, 0, 1};
        auto p = vec3dp{10, 10, 0, 1};

        auto pl = join(join(p1, p2), p3);
        auto pp = unitize(central_proj3dp(p, pl));

        // fmt::println("");
        // fmt::println("pl = {}", pl);
        // fmt::println("p  = {}, pp  = {}", p, pp);
        CHECK(pp == vec3dp(0.5, 0.5, 0, 1));

        // central projection onto line towards origin
        auto ln = join(p2, p3);
        auto lpt = unitize(central_proj3dp(p, ln));

        // fmt::println("");
        // fmt::println("ln = {}", ln);
        // fmt::println("p  = {}, lpt  = {}", p, lpt);
        CHECK(lpt == vec3dp(0.5, 0.5, 0, 1));

        // central projection of line onto plane towards origin
        auto p4 = vec3dp{2, 0, 2, 1};
        auto p5 = vec3dp{0, 2, 0, 1};
        auto ln13 = unitize(join(p1, p3));
        auto ln2 = unitize(join(p4, p5));
        auto ln2p = unitize(central_proj3dp(ln2, pl));

        // fmt::println("");
        // fmt::println("pl = {}", pl);
        // fmt::println("ln2 = {}", ln2);
        // fmt::println("ln13  = {}", ln13);
        // fmt::println("ln2p  = {}", ln2p);
        CHECK(ln2p == ln13);
    }

    TEST_CASE("MVec3dp: orthogonal antiprojections")
    {
        fmt::println("MVec3dp: orthogonal antiprojections");

        // orthogonal anitprojection of a plane to a point,
        // i.e. create a new plane with the same orientation of the normal that
        // contains the point
        auto pl = e431_3dp + e423_3dp;
        auto p1 = vec3dp{7, 3, -2, 1};
        auto dist_p1_pl = dist3dp(p1, pl).c0 / dist3dp(p1, pl).c1;

        auto plp = ortho_antiproj3dp(pl, p1);
        auto dist_p1_plp = dist3dp(p1, plp).c0 / dist3dp(p1, plp).c1;

        // fmt::println("");
        // fmt::println("p1  = {}", p1);
        // fmt::println("pl  = {}, dist_p1_pl  = {}", pl, dist_p1_pl);
        // fmt::println("plp = {}, dist_p1_plp = {}", plp, dist_p1_plp);
        CHECK(weight_nrm(pl) == weight_nrm(plp)); // planes have same orientation
        CHECK(dist_p1_pl != 0.0);                 // point is not in original plane
        CHECK(dist_p1_plp == 0.0);                // point is in antiprojected plane

        // orthogonal anitprojection of a line onto a point,
        // i.e. create a new line with the same orientation that contains the
        // point
        auto p2 = vec3dp{-9, 1, -3, 1};
        auto p3 = vec3dp{1, 2, -3, 1};
        auto ln = join(p1, p2);
        auto dist_p3_ln = dist3dp(p3, ln).c0 / dist3dp(p3, ln).c1;

        auto lnp = ortho_antiproj3dp(ln, p3);
        auto dist_p3_lnp = dist3dp(p3, lnp).c0 / dist3dp(p3, lnp).c1;

        // fmt::println("");
        // fmt::println("p1  = {}", p1);
        // fmt::println("ln  = {}, dist_p1_ln  = {}", ln, dist_p1_ln);
        // fmt::println("lnp = {}, dist_p1_lnp = {}", lnp, dist_p1_lnp);
        CHECK(weight_nrm(pl) == weight_nrm(plp)); // lines have same orientation
        CHECK(dist_p3_ln != 0.0);
        CHECK(dist_p3_lnp == 0.0); // point is in antiprojected line

        auto plp2 = ortho_antiproj3dp(pl, ln);
        auto dist_p1_plp2 = dist3dp(p1, plp2).c0 / dist3dp(p1, plp2).c1;
        // fmt::println("");
        // fmt::println("pl  = {}", pl);
        // fmt::println("ln  = {}", ln);
        // fmt::println("plp2 = {}", plp2);
        CHECK(dist_p1_plp2 == 0);
    }

    TEST_CASE("G<3,0,1>: Scalar3dp and PScalar3dp formatting tests")
    {
        fmt::println("G<3,0,1>: Scalar3dp and PScalar3dp formatting tests");

        // Test scalar formatting with different format specifiers
        scalar3dp s{3.14159};
        pscalar3dp ps{2.71828};

        // Default formatting
        std::string default_scalar = fmt::format("{}", s);
        std::string default_pscalar = fmt::format("{}", ps);
        CHECK(default_scalar == "Scalar3dp(3.14159)");
        CHECK(default_pscalar == "PScalar3dp(2.71828)");

        // Two decimal places
        std::string two_decimals_scalar = fmt::format("{:.2f}", s);
        std::string two_decimals_pscalar = fmt::format("{:.2f}", ps);
        CHECK(two_decimals_scalar == "Scalar3dp(3.14)");
        CHECK(two_decimals_pscalar == "PScalar3dp(2.72)");

        // Scientific notation
        std::string scientific_scalar = fmt::format("{:.2e}", s);
        std::string scientific_pscalar = fmt::format("{:.2e}", ps);
        CHECK(scientific_scalar == "Scalar3dp(3.14e+00)");
        CHECK(scientific_pscalar == "PScalar3dp(2.72e+00)");

        // Six decimal places
        std::string six_decimals_scalar = fmt::format("{:.6f}", s);
        std::string six_decimals_pscalar = fmt::format("{:.6f}", ps);
        CHECK(six_decimals_scalar == "Scalar3dp(3.141590)");
        CHECK(six_decimals_pscalar == "PScalar3dp(2.718280)");

        fmt::println(
            "   All Scalar3dp and PScalar3dp format tests passed with expected values!");
        fmt::println("");
    }

    TEST_CASE("Vec3dp: comprehensive format specifier tests with pre-computed values")
    {
        fmt::println(
            "Vec3dp: comprehensive format specifier tests with pre-computed values:\n");

        // Test vector with specific values for predictable output
        vec3dp v{3.14159, 2.71828, 1.41421, 1.73205};

        // Default formatting - using value_t precision
        std::string default_format = fmt::format("{}", v);
        CHECK(default_format == "Vec3dp(3.14159,2.71828,1.41421,1.73205)");

        // Two decimal places
        std::string two_decimals = fmt::format("{:.2f}", v);
        CHECK(two_decimals == "Vec3dp(3.14,2.72,1.41,1.73)");

        // Scientific notation with 2 decimal places
        std::string scientific = fmt::format("{:.2e}", v);
        CHECK(scientific == "Vec3dp(3.14e+00,2.72e+00,1.41e+00,1.73e+00)");

        // Six decimal places
        std::string six_decimals = fmt::format("{:.6f}", v);
        CHECK(six_decimals == "Vec3dp(3.141590,2.718280,1.414210,1.732050)");

        // Test with different vector values for edge cases
        vec3dp v_zero{};
        vec3dp v_negative{-1.5, -2.5, -3.5, -4.5};

        std::string zero_format = fmt::format("{:.1f}", v_zero);
        std::string negative_format = fmt::format("{:.1f}", v_negative);
        CHECK(zero_format == "Vec3dp(0.0,0.0,0.0,0.0)");
        CHECK(negative_format == "Vec3dp(-1.5,-2.5,-3.5,-4.5)");

        fmt::println("   All Vec3dp format tests passed with expected values!");
        fmt::println("");
    }

    TEST_CASE("G<3,0,1>: TriVec3dp formatting tests")
    {
        fmt::println("G<3,0,1>: TriVec3dp formatting tests");

        // Test trivector formatting with different format specifiers
        trivec3dp tv{1.234, 5.678, 9.012, 2.468};

        // Default formatting
        std::string default_format = fmt::format("{}", tv);
        CHECK(default_format == "TriVec3dp(1.234,5.678,9.012,2.468)");

        // Two decimal places
        std::string two_decimals = fmt::format("{:.2f}", tv);
        CHECK(two_decimals == "TriVec3dp(1.23,5.68,9.01,2.47)");

        // Scientific notation
        std::string scientific = fmt::format("{:.2e}", tv);
        CHECK(scientific == "TriVec3dp(1.23e+00,5.68e+00,9.01e+00,2.47e+00)");

        // Four decimal places
        std::string four_decimals = fmt::format("{:.4f}", tv);
        CHECK(four_decimals == "TriVec3dp(1.2340,5.6780,9.0120,2.4680)");

        fmt::println("   All TriVec3dp format tests passed with expected values!");
        fmt::println("");
    }

    TEST_CASE("G<3,0,1>: BiVec3dp formatting tests")
    {
        fmt::println("G<3,0,1>: BiVec3dp formatting tests");

        // Test bivector formatting with different format specifiers
        bivec3dp bv{1.11, 2.22, 3.33, 4.44, 5.55, 6.66};

        // Default formatting
        std::string default_format = fmt::format("{}", bv);
        CHECK(default_format == "BiVec3dp(1.11,2.22,3.33,4.44,5.55,6.66)");

        // Two decimal places
        std::string two_decimals = fmt::format("{:.2f}", bv);
        CHECK(two_decimals == "BiVec3dp(1.11,2.22,3.33,4.44,5.55,6.66)");

        // Scientific notation
        std::string scientific = fmt::format("{:.1e}", bv);
        // 5.55 rounds to 5.5 as a double (5.5499..) and to 5.6 as a float (5.5500..)
        if constexpr (value_t_is_double) {
            CHECK(scientific ==
                  "BiVec3dp(1.1e+00,2.2e+00,3.3e+00,4.4e+00,5.5e+00,6.7e+00)");
        }

        // Three decimal places
        std::string three_decimals = fmt::format("{:.3f}", bv);
        CHECK(three_decimals == "BiVec3dp(1.110,2.220,3.330,4.440,5.550,6.660)");

        fmt::println("   All BiVec3dp format tests passed with expected values!");
        fmt::println("");
    }

    TEST_CASE("G<3,0,1>: DualNum3dp - default init")
    {
        fmt::println("G<3,0,1>: DualNum3dp - default init");
        dualnum3dp dn;
        CHECK(abs(dn.c0) < eps);
        CHECK(abs(dn.c1) < eps);
    }

    TEST_CASE("G<3,0,1>: DualNum3dp - constructor from two components")
    {
        fmt::println("G<3,0,1>: DualNum3dp - constructor from two components");
        dualnum3dp dn{2.5, 3.7};
        CHECK(abs(dn.c0 - 2.5) < eps);
        CHECK(abs(dn.c1 - 3.7) < eps);
    }

    TEST_CASE("G<3,0,1>: DualNum3dp - constructor from scalar")
    {
        fmt::println("G<3,0,1>: DualNum3dp - constructor from scalar");
        scalar3dp s{5.0};
        dualnum3dp dn{s};
        CHECK(abs(dn.c0 - 5.0) < eps);
        CHECK(abs(dn.c1) < eps);
        CHECK(gr0(dn) == s);
        CHECK(gr4(dn) == pscalar3dp{0.0});
    }

    TEST_CASE("G<3,0,1>: DualNum3dp - constructor from pseudoscalar")
    {
        fmt::println("G<3,0,1>: DualNum3dp - constructor from pseudoscalar");
        pscalar3dp ps{7.5};
        dualnum3dp dn{ps};
        CHECK(abs(dn.c0) < eps);
        CHECK(abs(dn.c1 - 7.5) < eps);
        CHECK(gr0(dn) == scalar3dp{0.0});
        CHECK(gr4(dn) == ps);
    }

    TEST_CASE("G<3,0,1>: DualNum3dp - constructor from scalar and pseudoscalar")
    {
        fmt::println("G<3,0,1>: DualNum3dp - constructor from scalar and pseudoscalar");
        scalar3dp s{3.0};
        pscalar3dp ps{4.0};
        dualnum3dp dn{s, ps};
        CHECK(abs(dn.c0 - 3.0) < eps);
        CHECK(abs(dn.c1 - 4.0) < eps);
        CHECK(gr0(dn) == s);
        CHECK(gr4(dn) == ps);
    }

    TEST_CASE("G<3,0,1>: DualNum3dp - copy constructor and assignment")
    {
        fmt::println("G<3,0,1>: DualNum3dp - copy constructor and assignment");
        dualnum3dp dn1{2.5, 3.7};
        dualnum3dp dn2{dn1};   // copy constructor
        dualnum3dp dn3 = dn1;  // copy assignment
        dualnum3dp dn4 = -dn1; // unary minus

        CHECK(abs(dn2.c0 - 2.5) < eps);
        CHECK(abs(dn2.c1 - 3.7) < eps);
        CHECK(abs(dn3.c0 - 2.5) < eps);
        CHECK(abs(dn3.c1 - 3.7) < eps);
        CHECK(abs(dn4.c0 + 2.5) < eps);
        CHECK(abs(dn4.c1 + 3.7) < eps);
    }

    TEST_CASE("G<3,0,1>: DualNum3dp - grade extraction")
    {
        fmt::println("G<3,0,1>: DualNum3dp - grade extraction");
        dualnum3dp dn{5.0, 7.0};

        scalar3dp s = gr0(dn);
        pscalar3dp ps = gr4(dn);

        CHECK(abs(value_t(s) - 5.0) < eps);
        CHECK(abs(value_t(ps) - 7.0) < eps);
    }

    TEST_CASE("G<3,0,1>: DualNum3dp - addition operations")
    {
        fmt::println("G<3,0,1>: DualNum3dp - addition operations");

        scalar3dp s{2.0};
        pscalar3dp ps{3.0};
        dualnum3dp dn1{1.0, 2.0};
        dualnum3dp dn2{3.0, 4.0};

        // scalar + pseudoscalar => dual number (explicit construction to avoid ambiguity)
        // MSVC workaround: explicit cast to value_t for cross-platform compatibility
        dualnum3dp result1{s, ps};
        CHECK(abs(result1.c0 - 2.0) < eps);
        CHECK(abs(result1.c1 - 3.0) < eps);

        // scalar + dual number
        dualnum3dp result3 = s + dn1;
        CHECK(abs(result3.c0 - 3.0) < eps);
        CHECK(abs(result3.c1 - 2.0) < eps);

        // dual number + scalar
        dualnum3dp result4 = dn1 + s;
        CHECK(abs(result4.c0 - 3.0) < eps);
        CHECK(abs(result4.c1 - 2.0) < eps);

        // pseudoscalar + dual number
        dualnum3dp result5 = ps + dn1;
        CHECK(abs(result5.c0 - 1.0) < eps);
        CHECK(abs(result5.c1 - 5.0) < eps);

        // dual number + pseudoscalar
        dualnum3dp result6 = dn1 + ps;
        CHECK(abs(result6.c0 - 1.0) < eps);
        CHECK(abs(result6.c1 - 5.0) < eps);

        // dual number + dual number (using compound assignment)
        dualnum3dp dn3 = dn1;
        dn3 += dn2;
        CHECK(abs(dn3.c0 - 4.0) < eps);
        CHECK(abs(dn3.c1 - 6.0) < eps);
    }

    TEST_CASE("G<3,0,1>: DualNum3dp - subtraction operations")
    {
        fmt::println("G<3,0,1>: DualNum3dp - subtraction operations");

        scalar3dp s{5.0};
        pscalar3dp ps{3.0};
        dualnum3dp dn1{7.0, 4.0};
        dualnum3dp dn2{2.0, 1.0};

        // scalar - dual number
        dualnum3dp result3 = s - dn1;
        CHECK(abs(result3.c0 + 2.0) < eps);
        CHECK(abs(result3.c1 + 4.0) < eps);

        // dual number - scalar
        dualnum3dp result4 = dn1 - s;
        CHECK(abs(result4.c0 - 2.0) < eps);
        CHECK(abs(result4.c1 - 4.0) < eps);

        // pseudoscalar - dual number
        dualnum3dp result5 = ps - dn1;
        CHECK(abs(result5.c0 + 7.0) < eps);
        CHECK(abs(result5.c1 + 1.0) < eps);

        // dual number - pseudoscalar
        dualnum3dp result6 = dn1 - ps;
        CHECK(abs(result6.c0 - 7.0) < eps);
        CHECK(abs(result6.c1 - 1.0) < eps);

        // dual number - dual number (using compound assignment)
        dualnum3dp dn3 = dn1;
        dn3 -= dn2;
        CHECK(abs(dn3.c0 - 5.0) < eps);
        CHECK(abs(dn3.c1 - 3.0) < eps);
    }

    TEST_CASE("G<3,0,1>: DualNum3dp - scalar multiplication and division")
    {
        fmt::println("G<3,0,1>: DualNum3dp - scalar multiplication and division");

        dualnum3dp dn{6.0, 8.0};

        // scalar multiplication
        dualnum3dp dn2 = dn;
        dn2 *= 2.0;
        CHECK(abs(dn2.c0 - 12.0) < eps);
        CHECK(abs(dn2.c1 - 16.0) < eps);

        // scalar division
        dualnum3dp dn3 = dn;
        dn3 /= 2.0;
        CHECK(abs(dn3.c0 - 3.0) < eps);
        CHECK(abs(dn3.c1 - 4.0) < eps);
    }

    TEST_CASE("G<3,0,1>: DualNum3dp - compound assignment operators")
    {
        fmt::println("G<3,0,1>: DualNum3dp - compound assignment operators");

        dualnum3dp dn1{10.0, 20.0};
        dualnum3dp dn2{3.0, 5.0};

        // test +=
        dualnum3dp result1 = dn1;
        result1 += dn2;
        CHECK(abs(result1.c0 - 13.0) < eps);
        CHECK(abs(result1.c1 - 25.0) < eps);

        // test -=
        dualnum3dp result2 = dn1;
        result2 -= dn2;
        CHECK(abs(result2.c0 - 7.0) < eps);
        CHECK(abs(result2.c1 - 15.0) < eps);

        // test *=
        dualnum3dp result3 = dn1;
        result3 *= 0.5;
        CHECK(abs(result3.c0 - 5.0) < eps);
        CHECK(abs(result3.c1 - 10.0) < eps);

        // test /=
        dualnum3dp result4 = dn1;
        result4 /= 2.0;
        CHECK(abs(result4.c0 - 5.0) < eps);
        CHECK(abs(result4.c1 - 10.0) < eps);
    }

    TEST_CASE("G<3,0,1>: DualNum3dp - mixed type operations")
    {
        fmt::println("G<3,0,1>: DualNum3dp - mixed type operations");

        // Test that operations work with different floating point types
        scalar3dp s{2.0};
        pscalar3dp ps{3.0};
        dualnum3dp dn{1.5, 2.5};

        // Test dual number operations with scalar and pseudoscalar
        dualnum3dp result2 = dn + s;
        CHECK(abs(result2.c0 - 3.5) < eps);
        CHECK(abs(result2.c1 - 2.5) < eps);

        dualnum3dp result3 = ps + dn;
        CHECK(abs(result3.c0 - 1.5) < eps);
        CHECK(abs(result3.c1 - 5.5) < eps);

        dualnum3dp result4 = dn - s;
        CHECK(abs(result4.c0 + 0.5) < eps);
        CHECK(abs(result4.c1 - 2.5) < eps);
    }

    TEST_CASE("G<3,0,1>: DualNum3dp - property: I_3dp^2 = 0")
    {
        fmt::println("G<3,0,1>: DualNum3dp - property: I_3dp^2 = 0");

        // The pseudoscalar in PGA3DP squares to zero (degenerate metric)
        // For dual numbers: (c0 + c1*I)(c0 + c1*I) = c0^2 + 2*c0*c1*I + c1^2*I^2
        // Since I^2 = 0: result = c0^2 + 2*c0*c1*I

        // Verify that I_3dp^2 = 0 through geometric product (using operator*)
        auto I_squared = I_3dp * I_3dp;
        CHECK(abs(value_t(I_squared)) < eps);

        fmt::println("I_3dp^2 = 0 (degenerate metric property verified)");
    }

    TEST_CASE("G<3,0,1>: DualNum3dp formatting tests")
    {
        fmt::println("G<3,0,1>: DualNum3dp formatting tests");

        // Test dual number formatting with different format specifiers
        dualnum3dp dn{2.5, 3.7};

        // Default formatting
        std::string default_format = fmt::format("{}", dn);
        CHECK(default_format == "DualNum3dp(2.5,3.7)");

        // Two decimal places
        std::string two_decimals = fmt::format("{:.2f}", dn);
        CHECK(two_decimals == "DualNum3dp(2.50,3.70)");

        // Scientific notation
        std::string scientific = fmt::format("{:.2e}", dn);
        CHECK(scientific == "DualNum3dp(2.50e+00,3.70e+00)");

        // Three decimal places
        std::string three_decimals = fmt::format("{:.3f}", dn);
        CHECK(three_decimals == "DualNum3dp(2.500,3.700)");

        fmt::println("   All DualNum3dp format tests passed with expected values!");
        fmt::println("");
    }

    TEST_CASE("G<3,0,1>: MVec3dp_E, MVec3dp_U, and MVec3dp formatting tests")
    {
        fmt::println("G<3,0,1>: MVec3dp_E, MVec3dp_U, and MVec3dp formatting tests");

        // Test multivector even formatting
        mvec3dp_e me{1.1, 2.2, 3.3, 4.4, 5.5, 6.6, 7.7, 8.8};
        std::string even_default = fmt::format("{}", me);
        std::string even_two_dec = fmt::format("{:.1f}", me);
        CHECK(even_default == "MVec3dp_E(1.1,2.2,3.3,4.4,5.5,6.6,7.7,8.8)");
        CHECK(even_two_dec == "MVec3dp_E(1.1,2.2,3.3,4.4,5.5,6.6,7.7,8.8)");

        // Test multivector odd formatting
        mvec3dp_u mu{1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5};
        std::string odd_default = fmt::format("{}", mu);
        std::string odd_two_dec = fmt::format("{:.1f}", mu);
        CHECK(odd_default == "MVec3dp_U(1.5,2.5,3.5,4.5,5.5,6.5,7.5,8.5)");
        CHECK(odd_two_dec == "MVec3dp_U(1.5,2.5,3.5,4.5,5.5,6.5,7.5,8.5)");

        // Test full multivector formatting (16 components)
        mvec3dp m{1.0, 2.0,  3.0,  4.0,  5.0,  6.0,  7.0,  8.0,
                  9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0};
        std::string full_default = fmt::format("{}", m);
        std::string full_scientific = fmt::format("{:.1e}", m);
        CHECK(full_default == "MVec3dp(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16)");
        CHECK(full_scientific == "MVec3dp(1.0e+00,2.0e+00,3.0e+00,4.0e+00,5.0e+00,"
                                 "6.0e+00,7.0e+00,8.0e+00,9.0e+00,1.0e+01,1.1e+01,"
                                 "1.2e+01,1.3e+01,1.4e+01,1.5e+01,1.6e+01)");

        fmt::println("   All MVec3dp format tests passed with expected values!");
        fmt::println("");
    }

    TEST_CASE("PGA3DP: congruence tests")
    {
        fmt::println("PGA3DP: congruence tests");

        // Test scalars
        scalar3dp s1{5.0};
        scalar3dp s2{-3.0}; // different sign
        scalar3dp s3{2.5};  // same sign as s1
        scalar3dp s_zero{0.0};

        CHECK(is_congruent(s1, s2) == true);         // different signs are congruent
        CHECK(is_congruent(s1, s3) == true);         // same signs are congruent
        CHECK(is_congruent(s1, s_zero) == false);    // zero vs non-zero
        CHECK(is_congruent(s_zero, s_zero) == true); // zero vs zero

        // Test vectors (points in PGA3DP)
        vec3dp v1{1.0, 0.0, 0.0, 1.0};   // point on x-axis
        vec3dp v2{0.0, 1.0, 0.0, 1.0};   // point on y-axis
        vec3dp v3{2.0, 0.0, 0.0, 2.0};   // parallel to v1
        vec3dp v4{-1.0, 0.0, 0.0, -1.0}; // antiparallel to v1
        vec3dp v_zero{};

        CHECK(is_congruent(v1, v2) == false);        // different directions
        CHECK(is_congruent(v1, v3) == true);         // parallel directions
        CHECK(is_congruent(v1, v4) == true);         // antiparallel directions
        CHECK(is_congruent(v1, v_zero) == false);    // zero vs non-zero
        CHECK(is_congruent(v_zero, v_zero) == true); // zero vs zero

        // Test bivectors (lines in PGA3DP) - use wedge product since it exists in 4D
        bivec3dp b1{1.0, 0.0, 0.0, 0.0, 0.0, 0.0};  // line in xy-plane
        bivec3dp b2{0.0, 1.0, 0.0, 0.0, 0.0, 0.0};  // different line orientation
        bivec3dp b3{2.0, 0.0, 0.0, 0.0, 0.0, 0.0};  // parallel to b1
        bivec3dp b4{-1.5, 0.0, 0.0, 0.0, 0.0, 0.0}; // antiparallel to b1
        bivec3dp b_zero{};

        CHECK(is_congruent(b1, b2) == false);        // different line orientations
        CHECK(is_congruent(b1, b3) == true);         // same line orientation
        CHECK(is_congruent(b1, b4) == true);         // same line, opposite orientation
        CHECK(is_congruent(b1, b_zero) == false);    // zero vs non-zero
        CHECK(is_congruent(b_zero, b_zero) == true); // zero vs zero

        // Test trivectors (planes in PGA3DP) - use dot product method
        trivec3dp t1{1.0, 0.0, 0.0, 0.0};  // plane
        trivec3dp t2{0.0, 1.0, 0.0, 0.0};  // different plane orientation
        trivec3dp t3{2.0, 0.0, 0.0, 0.0};  // parallel to t1
        trivec3dp t4{-1.5, 0.0, 0.0, 0.0}; // antiparallel to t1
        trivec3dp t_zero{};

        CHECK(is_congruent(t1, t2) == false);        // different plane orientations
        CHECK(is_congruent(t1, t3) == true);         // same plane orientation
        CHECK(is_congruent(t1, t4) == true);         // same plane, opposite orientation
        CHECK(is_congruent(t1, t_zero) == false);    // zero vs non-zero
        CHECK(is_congruent(t_zero, t_zero) == true); // zero vs zero

        // Test pseudoscalars (max grade in PGA3DP)
        pscalar3dp p1{1.0};
        pscalar3dp p2{2.0};  // different magnitude
        pscalar3dp p3{-1.0}; // opposite sign
        pscalar3dp p_zero{0.0};

        CHECK(is_congruent(p1, p2) == true);      // all non-zero pseudoscalars congruent
        CHECK(is_congruent(p1, p3) == true);      // different signs still congruent
        CHECK(is_congruent(p1, p_zero) == false); // zero vs non-zero
        CHECK(is_congruent(p_zero, p_zero) == true); // zero vs zero

        // fmt::println("   All PGA3DP congruence tests passed");
    }

    TEST_CASE("G<3,0,1>: transwedge and regressive transwedge products")
    {
        fmt::println("G<3,0,1>: transwedge and regressive transwedge products");

        auto s = scalar3dp{4.0};
        auto v = vec3dp{1.0, 2.0, 3.0, 1.0};
        auto v2 = vec3dp{-1.0, 3.0, -2.0, 1.0};
        auto B = bivec3dp{10.0, 20.0, 30.0, 40.0, 50.0, 60.0};
        auto B2 = bivec3dp{-20.0, -40.0, -60.0, -12.0, -15.0, -10.0};
        auto t = trivec3dp{100.0, 200.0, 300.0, 400.0};
        auto t2 = trivec3dp{-200.0, -400.0, -600.0, -120.0};
        auto ps = pscalar3dp{-3.0};

        // check identities of transwedge product
        CHECK(twdg1(ps, v) == ps * v);
        CHECK(twdg1(ps, v) == (v << ps));
        CHECK(twdg1(ps, v) ==
              rwdg(l_bulk_dual(v), ps)); // contraction expressed as rwdg prod.

        CHECK(twdg1(ps, v) == -twdg1(v, ps)); // vec and ps do not commute

        CHECK(twdg1(v, ps) == v * ps);
        CHECK(twdg1(v, ps) == (ps >> v));
        CHECK(twdg1(v, ps) ==
              rwdg(ps, r_bulk_dual(v))); // contraction expressed as rwdg prod.


        CHECK(twdg1(t, v) == (v << t));
        CHECK(twdg1(t, v) == (t >> v));

        CHECK(twdg1(t, v) == twdg1(v, t));

        CHECK(twdg1(v, t) == (t >> v));
        CHECK(twdg1(v, t) == (v << t));

        CHECK(twdg1(t, B) == cmt(t, B));
        CHECK(twdg1(B, t) == cmt(B, t));
        CHECK(twdg1(B, B2) == cmt(B, B2));
        CHECK(twdg1(B, v) == (v << B));
        CHECK(twdg1(v, B) == (B >> v));

        CHECK(twdg1(v, v2) == dot(v, v2));
        CHECK(twdg1(v, v2) == dot(v2, v));

        // check identities of regressive transwedge product
        CHECK(rtwdg1(t, t2) == rdot(t, t2));
        CHECK(rtwdg1(t, t2) == rdot(t2, t));

        CHECK(rtwdg1(t, B) == rcmt(t, B));
        CHECK(rtwdg1(B, t) == rcmt(B, t));

        CHECK(rtwdg1(t, v) == r_weight_expand3dp(v, t));
        CHECK(rtwdg1(t, v) == wdg(v, r_weight_dual(t)));
        CHECK(rtwdg1(v, t) == l_weight_expand3dp(t, v));
        CHECK(rtwdg1(v, t) == wdg(l_weight_dual(t), v));

        CHECK(rtwdg1(t, s) == r_weight_expand3dp(s, t));
        CHECK(rtwdg1(t, s) == wdg(s, r_weight_dual(t)));
        CHECK(rtwdg1(s, t) == l_weight_expand3dp(t, s));
        CHECK(rtwdg1(s, t) == wdg(l_weight_dual(t), s));

        CHECK(rtwdg1(B, B2) == rcmt(B, B2));

        CHECK(rtwdg1(B, v) == rcmt(B, v));
        CHECK(rtwdg1(B, v) == -rtwdg1(v, B)); // vector ans bivector anticommute
        CHECK(rtwdg1(v, B) == rcmt(v, B));
    }

    TEST_CASE("G<3,0,1>: adding and reducing bound vectors")
    {
        fmt::println("G<3,0,1>: adding and reducing bound vectors");

        // case taken from: "Grassmann Algebra, Vol. 1 - Foundations", John Browne, p. 177

        auto P1 = vec3dp{1, 3, -4, 1};
        auto P2 = vec3dp{2, -1, -2, 1};
        auto P3 = vec3dp{-5, 3, -6, 1};
        auto P4 = vec3dp{4, 2, -9, 1};

        auto x1 = vec3dp{1, 0, -1, 0};
        auto x2 = vec3dp{1, -1, 1, 0};
        auto x3 = vec3dp{2, 3, 0, 0};
        auto x4 = vec3dp{0, 0, 5, 0};

        auto L1 = wdg(P1, x1);
        auto L2 = wdg(P2, x2);
        auto L3 = wdg(P3, x3);
        auto L4 = wdg(P4, x4);

        auto dir_vec = x1 + x2 + x3 + x4;
        auto L = L1 + L2 + L3 + L4;
        CHECK(dir_vec == vec3dp{4, 2, 5, 0});
        CHECK(L == bivec3dp{4, 2, 5, 22, -39, -25});

        // moving a bound vector: L = O_3dp ^ dir_vec + bivec_part
        // (= first three components: direction vector; last three components: bivec part)
        // now expressed through another reference point:
        // R = O_3dp + x
        // => L = R ^ dir_vec + L - R ^ dir_vec

        fmt::println("dir_vec =   {}", dir_vec);
        fmt::println("L       = {}", L);
        fmt::println("");
    }

    TEST_CASE("MVec3dp: contraction vs. projection")
    {
        fmt::println("MVec3dp: contraction vs. projection");

        // get vector to poject into coordinate planes
        auto v = vec3dp{1, 1, 1, 0};
        auto B = e31_3dp; // bivector of e31 plane (see ga_usr_consts.hpp)

        // from v ⟑ B = B >> v + v ^ B
        // get  v = (v ⟑ B) ⟑ B^(-1) = (B >> v) ⟑ B^(-1) + (v ^ B) ⟑ B^(-1)
        //                           =      v_parallel   + v_perpendicular

        fmt::println("v = {}", v);
        fmt::println("B = {}", B);
        fmt::println("");
        fmt::println("B >> v = {}", B >> v);
        fmt::println("v ^ B = {}", wdg(v, B));
        fmt::println("");
        fmt::println("inv(B) = {}", inv(B));
        fmt::println("");
        fmt::println("v_para = (B >> v) * inv(B) = {}", gr1((B >> v) * inv(B)));
        fmt::println("v_perp = (v ^ B) * inv(B) = {}", gr1(wdg(v, B) * inv(B)));
        fmt::println("");
    }

    ////////////////////////////////////////////////////////////////////////////////
    // Complement Mathematical Properties Tests
    // Note: Dual involution tests are excluded for PGA due to degenerate metric
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("G<3,0,1>: left-right complement composition")
    {
        fmt::println("G<3,0,1>: left-right complement composition");

        // For even-dimensional algebras: l_cmpl(r_cmpl(u)) = r_cmpl(l_cmpl(u)) = u
        scalar3dp s{3.0};
        vec3dp v{2.0, 5.0, 7.0, 1.0};
        bivec3dp B{1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        trivec3dp t{1.0, 2.0, 3.0, 4.0};
        pscalar3dp ps{11.0};
        mvec3dp_e M_e{s, B, ps};
        mvec3dp_u M_u{v, t};
        mvec3dp M{s, v, B, t, ps};

        CHECK(l_cmpl(r_cmpl(s)) == s);
        CHECK(l_cmpl(r_cmpl(v)) == v);
        CHECK(l_cmpl(r_cmpl(B)) == B);
        CHECK(l_cmpl(r_cmpl(t)) == t);
        CHECK(l_cmpl(r_cmpl(ps)) == ps);
        CHECK(l_cmpl(r_cmpl(M_e)) == M_e);
        CHECK(l_cmpl(r_cmpl(M_u)) == M_u);
        CHECK(l_cmpl(r_cmpl(M)) == M);

        // Also test r_cmpl(l_cmpl(u)) = u
        CHECK(r_cmpl(l_cmpl(s)) == s);
        CHECK(r_cmpl(l_cmpl(v)) == v);
        CHECK(r_cmpl(l_cmpl(B)) == B);
        CHECK(r_cmpl(l_cmpl(t)) == t);
        CHECK(r_cmpl(l_cmpl(ps)) == ps);
        CHECK(r_cmpl(l_cmpl(M_e)) == M_e);
        CHECK(r_cmpl(l_cmpl(M)) == M);

        fmt::println("");
    }

    ////////////////////////////////////////////////////////////////////////////////
    // transcription gate: bulk/weight dual == bulk/weight metric * complement
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("G<3,0,1>: dual == metric * complement (transcription gate)")
    {
        fmt::println("G<3,0,1>: dual == metric * complement (transcription gate)");

        // The dual is "complement after multiplication with the (extended) metric".
        // For the degenerate PGA metric this splits into bulk and weight parts, each
        // with a left and right variant:
        //   l_bulk_dual(e)   = bulk_nrm_sq(e)   * l_cmpl(e)
        //   r_bulk_dual(e)   = bulk_nrm_sq(e)   * r_cmpl(e)
        //   l_weight_dual(e) = weight_nrm_sq(e) * l_cmpl(e)
        //   r_weight_dual(e) = weight_nrm_sq(e) * r_cmpl(e)
        // For a unit basis blade these must hold element-wise -- a direct guard
        // against sign-transcription errors when the complement/dual tables are
        // hand-coded from ga_prdxpr_rule_generator output. (bulk_dual is identically
        // 0 on the pseudoscalar and weight_dual on the scalar, so those overloads
        // are intentionally absent and not exercised.)
        auto bulk_gate = [](auto const& e) {
            CHECK(l_bulk_dual(e) == bulk_nrm_sq(e) * l_cmpl(e));
            CHECK(r_bulk_dual(e) == bulk_nrm_sq(e) * r_cmpl(e));
        };
        auto weight_gate = [](auto const& e) {
            CHECK(l_weight_dual(e) == weight_nrm_sq(e) * l_cmpl(e));
            CHECK(r_weight_dual(e) == weight_nrm_sq(e) * r_cmpl(e));
        };

        // bulk_dual: scalar, vectors, bivectors, trivectors
        bulk_gate(one_3dp);
        bulk_gate(e1_3dp);
        bulk_gate(e2_3dp);
        bulk_gate(e3_3dp);
        bulk_gate(e4_3dp);
        bulk_gate(e41_3dp);
        bulk_gate(e42_3dp);
        bulk_gate(e43_3dp);
        bulk_gate(e23_3dp);
        bulk_gate(e31_3dp);
        bulk_gate(e12_3dp);
        bulk_gate(e423_3dp);
        bulk_gate(e431_3dp);
        bulk_gate(e412_3dp);
        bulk_gate(e321_3dp);
        // weight_dual: vectors, bivectors, trivectors, pseudoscalar
        weight_gate(e1_3dp);
        weight_gate(e2_3dp);
        weight_gate(e3_3dp);
        weight_gate(e4_3dp);
        weight_gate(e41_3dp);
        weight_gate(e42_3dp);
        weight_gate(e43_3dp);
        weight_gate(e23_3dp);
        weight_gate(e31_3dp);
        weight_gate(e12_3dp);
        weight_gate(e423_3dp);
        weight_gate(e431_3dp);
        weight_gate(e412_3dp);
        weight_gate(e321_3dp);
        weight_gate(I_3dp);

        fmt::println("bulk/weight dual == bulk/weight metric * complement verified");
    }

    TEST_CASE("G<3,0,1>: axis definitions")
    {
        fmt::println("G<3,0,1>: axis definitions");

        CHECK(wdg(O_3dp, e1_3dp) == x_axis_3dp);
        CHECK(wdg(O_3dp, e2_3dp) == y_axis_3dp);
        CHECK(wdg(O_3dp, e3_3dp) == z_axis_3dp);
        CHECK(wdg(e2_3dp, e3_3dp) == e23_3dp);
        CHECK(wdg(e3_3dp, e1_3dp) == e31_3dp);
        CHECK(wdg(e1_3dp, e2_3dp) == e12_3dp);

        fmt::println("");
    }

    TEST_CASE("G<3,0,1>: equivalence tests")
    {
        fmt::println("G<3,0,1>: equivalence tests");

        // auto const s = scalar3dp(2);
        auto const v = vec3dp(1, 2, 3, 4);
        auto const B = bivec3dp(5, 6, 7, 8, 9, 10);
        auto const t = trivec3dp(11, 12, 13, 14);
        // auto const ps = pscalar3dp(-2);

        // grp(v,B) -> mvec3dp_u
        CHECK(v * B == (B >> v) + wdg(v, B));
        CHECK(v * B == rwdg(B, r_bulk_dual(v)) + wdg(v, B));
        CHECK(v * B == cmt(v, B) + wdg(v, B)); // only valid for vec*bivec
        // grp(B,v) -> mvec3dp_u
        CHECK(B * v == (v << B) + wdg(B, v));
        CHECK(B * v == rwdg(l_bulk_dual(v), B) + wdg(B, v));
        CHECK(B * v == cmt(B, v) + wdg(B, v));
        // rgpr(v,B) -> mvec3dp_u
        CHECK(rgpr(v, B) == -l_weight_expand3dp(B, v) + rcmt(v, B));
        CHECK(rgpr(v, B) == -wdg(l_weight_dual(B), v) + rcmt(v, B));
        //  rgpr(B,v) -> mvec3dp_u
        CHECK(rgpr(B, v) == -r_weight_expand3dp(v, B) + rcmt(B, v));
        CHECK(rgpr(B, v) == -wdg(v, r_weight_dual(B)) + rcmt(B, v));

        // grp(v,t) -> mvec3dp_e
        CHECK(v * t == (t >> v) + wdg(v, t));
        CHECK(v * t == rwdg(t, r_bulk_dual(v)) + wdg(v, t));

        fmt::println("");
    }

    TEST_CASE("G<3,0,1>: extended metric matrix validation")
    {
        fmt::println("G<3,0,1>: extended metric matrix validation");

        // Get the extended metric matrix from stored constants
        auto G = pga3dp_metric_view();

        // PGA3DP has degenerate metric: e1²=1, e2²=1, e3²=1, e4²=0
        // Basis order: 1, e1, e2, e3, e4, e41, e42, e43, e23, e31, e12, e423, e431, e412,
        // e321, e1234

        // Verify expected diagonal values
        CHECK(G[0, 0] == 1);   // scalar: always 1
        CHECK(G[1, 1] == 1);   // e1: +1 (Euclidean)
        CHECK(G[2, 2] == 1);   // e2: +1 (Euclidean)
        CHECK(G[3, 3] == 1);   // e3: +1 (Euclidean)
        CHECK(G[4, 4] == 0);   // e4: 0 (null/degenerate)
        CHECK(G[5, 5] == 0);   // e41: involves e4, so 0
        CHECK(G[6, 6] == 0);   // e42: involves e4, so 0
        CHECK(G[7, 7] == 0);   // e43: involves e4, so 0
        CHECK(G[8, 8] == 1);   // e23: both Euclidean, so +1
        CHECK(G[9, 9] == 1);   // e31: both Euclidean, so +1
        CHECK(G[10, 10] == 1); // e12: both Euclidean, so +1
        CHECK(G[11, 11] == 0); // e423: involves e4, so 0
        CHECK(G[12, 12] == 0); // e431: involves e4, so 0
        CHECK(G[13, 13] == 0); // e412: involves e4, so 0
        CHECK(G[14, 14] == 1); // e321: all Euclidean, so +1
        CHECK(G[15, 15] == 0); // e1234: involves e4, so 0

        // Verify off-diagonal elements are zero (orthogonal basis)
        for (size_t i = 0; i < 16; ++i) {
            for (size_t j = 0; j < 16; ++j) {
                if (i != j) {
                    CHECK(G[i, j] == 0);
                }
            }
        }

        fmt::println("Extended metric diagonal correct for PGA3DP (degenerate e4)");
    }

    TEST_CASE("G<3,0,1>: extended metric recursive extraction via wedge products")
    {
        fmt::println("G<3,0,1>: extended metric recursive extraction via wedge products");

        auto G = pga3dp_metric_view();

        // Level 0: Scalar (always 1)
        CHECK(G[0, 0] == 1);

        // Level 1: Vectors (extract from dot products)
        // Note: e4 is the null vector (origin in PGA3DP)
        value_t g_e1 = value_t(dot(e1_3dp, e1_3dp));
        value_t g_e2 = value_t(dot(e2_3dp, e2_3dp));
        value_t g_e3 = value_t(dot(e3_3dp, e3_3dp));
        value_t g_e4 = value_t(dot(e4_3dp, e4_3dp)); // Should be 0 (null)
        CHECK(abs(g_e1 - value_t(G[1, 1])) < eps);
        CHECK(abs(g_e2 - value_t(G[2, 2])) < eps);
        CHECK(abs(g_e3 - value_t(G[3, 3])) < eps);
        CHECK(abs(g_e4 - value_t(G[4, 4])) < eps);

        // Level 2: Bivectors (extract from wedge products + dot)
        // Basis order: e41, e42, e43, e23, e31, e12
        auto e41_constructed = wdg(e4_3dp, e1_3dp);
        auto e42_constructed = wdg(e4_3dp, e2_3dp);
        auto e43_constructed = wdg(e4_3dp, e3_3dp);
        auto e23_constructed = wdg(e2_3dp, e3_3dp);
        auto e31_constructed = wdg(e3_3dp, e1_3dp);
        auto e12_constructed = wdg(e1_3dp, e2_3dp);

        value_t g_e41 =
            value_t(dot(e41_constructed, e41_constructed)); // Should be 0 (involves e4)
        value_t g_e42 =
            value_t(dot(e42_constructed, e42_constructed)); // Should be 0 (involves e4)
        value_t g_e43 =
            value_t(dot(e43_constructed, e43_constructed)); // Should be 0 (involves e4)
        value_t g_e23 =
            value_t(dot(e23_constructed, e23_constructed)); // Should be 1 (Euclidean)
        value_t g_e31 =
            value_t(dot(e31_constructed, e31_constructed)); // Should be 1 (Euclidean)
        value_t g_e12 =
            value_t(dot(e12_constructed, e12_constructed)); // Should be 1 (Euclidean)

        CHECK(abs(g_e41 - value_t(G[5, 5])) < eps);
        CHECK(abs(g_e42 - value_t(G[6, 6])) < eps);
        CHECK(abs(g_e43 - value_t(G[7, 7])) < eps);
        CHECK(abs(g_e23 - value_t(G[8, 8])) < eps);
        CHECK(abs(g_e31 - value_t(G[9, 9])) < eps);
        CHECK(abs(g_e12 - value_t(G[10, 10])) < eps);

        // Level 3: Trivectors (extract from wedge products + dot)
        auto e423_constructed = wdg(wdg(e4_3dp, e2_3dp), e3_3dp);
        auto e431_constructed = wdg(wdg(e4_3dp, e3_3dp), e1_3dp);
        auto e412_constructed = wdg(wdg(e4_3dp, e1_3dp), e2_3dp);
        auto e321_constructed = wdg(wdg(e3_3dp, e2_3dp), e1_3dp);

        value_t g_e423 =
            value_t(dot(e423_constructed, e423_constructed)); // Should be 0 (involves e4)
        value_t g_e431 =
            value_t(dot(e431_constructed, e431_constructed)); // Should be 0 (involves e4)
        value_t g_e412 =
            value_t(dot(e412_constructed, e412_constructed)); // Should be 0 (involves e4)
        value_t g_e321 =
            value_t(dot(e321_constructed, e321_constructed)); // Should be 1 (Euclidean)

        CHECK(abs(g_e423 - value_t(G[11, 11])) < eps);
        CHECK(abs(g_e431 - value_t(G[12, 12])) < eps);
        CHECK(abs(g_e412 - value_t(G[13, 13])) < eps);
        CHECK(abs(g_e321 - value_t(G[14, 14])) < eps);

        // Level 4: Pseudoscalar (extract from wedge products + dot)
        auto e1234_constructed = wdg(wdg(wdg(e1_3dp, e2_3dp), e3_3dp), e4_3dp);
        value_t g_e1234 = value_t(
            dot(e1234_constructed, e1234_constructed)); // Should be 0 (involves e4)
        CHECK(abs(g_e1234 - value_t(G[15, 15])) < eps);

        fmt::println(
            "Recursive extraction: all levels match (including null dimension e4)");
    }

    TEST_CASE("G<3,0,1>: extended metric vs dot products")
    {
        fmt::println("G<3,0,1>: extended metric vs dot products");

        // The extended metric diagonal should match dot(basis, basis)
        auto G = pga3dp_metric_view();

        // Scalars: always 1
        CHECK(G[0, 0] == 1);

        // Vectors: e1·e1=1, e2·e2=1, e3·e3=1, e4·e4=0
        CHECK(abs(value_t(dot(e1_3dp, e1_3dp)) - value_t(G[1, 1])) < eps);
        CHECK(abs(value_t(dot(e2_3dp, e2_3dp)) - value_t(G[2, 2])) < eps);
        CHECK(abs(value_t(dot(e3_3dp, e3_3dp)) - value_t(G[3, 3])) < eps);
        CHECK(abs(value_t(dot(e4_3dp, e4_3dp)) - value_t(G[4, 4])) < eps);

        // Bivectors: e41·e41=0, e42·e42=0, e43·e43=0 (involve e4)
        //            e23·e23=1, e31·e31=1, e12·e12=1 (all Euclidean)
        CHECK(abs(value_t(dot(e41_3dp, e41_3dp)) - value_t(G[5, 5])) < eps);
        CHECK(abs(value_t(dot(e42_3dp, e42_3dp)) - value_t(G[6, 6])) < eps);
        CHECK(abs(value_t(dot(e43_3dp, e43_3dp)) - value_t(G[7, 7])) < eps);
        CHECK(abs(value_t(dot(e23_3dp, e23_3dp)) - value_t(G[8, 8])) < eps);
        CHECK(abs(value_t(dot(e31_3dp, e31_3dp)) - value_t(G[9, 9])) < eps);
        CHECK(abs(value_t(dot(e12_3dp, e12_3dp)) - value_t(G[10, 10])) < eps);

        // Trivectors: e423·e423=0, e431·e431=0, e412·e412=0 (involve e4)
        //             e321·e321=1 (all Euclidean)
        CHECK(abs(value_t(dot(e423_3dp, e423_3dp)) - value_t(G[11, 11])) < eps);
        CHECK(abs(value_t(dot(e431_3dp, e431_3dp)) - value_t(G[12, 12])) < eps);
        CHECK(abs(value_t(dot(e412_3dp, e412_3dp)) - value_t(G[13, 13])) < eps);
        CHECK(abs(value_t(dot(e321_3dp, e321_3dp)) - value_t(G[14, 14])) < eps);

        // Pseudoscalar: e1234·e1234=0 (involves null dimension e4)
        CHECK(abs(value_t(dot(e1234_3dp, e1234_3dp)) - value_t(G[15, 15])) < eps);

        fmt::println("Extended metric diagonal matches dot products (including null e4)");
    }

    TEST_CASE("G<3,0,1>: bivec3dp from a direction and a moment")
    {
        fmt::println("G<3,0,1>: bivec3dp from a direction and a moment");

        // the two halves of a line are a DIRECTION (an ega vector) and a MOMENT (an ega
        // bivector), and the ctor's argument types say which is which. It used to accept
        // any two Vec3_t, so bivec3dp(pointA, pointB) compiled and meant
        // "direction = A, moment = B" -- a bivector that is not a line at all. Two points
        // are joined with join(), which is what the second half of this case checks.
        auto const dir_in = vec3d{1, 1, 1};
        auto const mom_in = bivec3d{-1, 2, -1};

        auto const l = bivec3dp(dir_in, mom_in);

        // read the halves back; lm() returns the moment as a vec3d (handy for the
        // perpendicularity check), cmpl() turns it back into the bivector it is
        auto const lv = l.lv();
        auto const lm = l.lm();
        auto const lm_as_bivec = hd::ga::ega::cmpl(lm);

        CHECK(dir_in == lv);
        CHECK(mom_in == lm_as_bivec);
        // a line needs its direction and moment perpendicular, which these are
        CHECK(std::abs(value_t(hd::ga::ega::dot(lv, lm))) < eps);
        CHECK(is_simple(l));

        fmt::println("l           = {}", l);
        fmt::println("lv          = {}", lv);
        fmt::println("lm          = {}", lm);
        fmt::println("lm as bivec = {}", lm_as_bivec);
        fmt::println("dot(lv,lm)  = {}", hd::ga::ega::dot(lv, lm));
        fmt::println("");

        // the same two points through the ctor's old (direction, moment) reading would
        // NOT be a line -- join() is the operation that makes one
        auto const A = point3d{0.0, 0.0, 1.0};
        auto const B = point3d{1.0, 0.0, 1.0};
        auto const L = bivec3dp(join(A, B));
        CHECK(is_simple(L));
        CHECK(!is_simple(
            bivec3dp(vec3d{0, 0, 1}, bivec3d{1, 0, 1}))); // what it used to give
    }

    TEST_CASE("pga3dp: the Euclidean content of an object")
    {
        fmt::println("pga3dp: the Euclidean content of an object");

        // These are the return trip of the lift. Going in is a ctor -- Vec3dp(v, 1) for a
        // point, Vec3dp(v, 0) for a direction, BiVec3dp(dir, mom) for a line -- and
        // coming back the RETURN TYPE says which part is wanted, because each grade has
        // at most one part of each Euclidean type.
        auto const v = vec3d{1.0, 2.0, 3.0};

        SUBCASE("a point round trips through its position")
        {
            CHECK(to_vec3d(vec3dp(v, 1.0)) == v);
            // and the position does not depend on the representative: a point scaled by
            // any non-zero factor is the same point
            CHECK(to_vec3d(vec3dp(7.0 * vec3dp(v, 1.0))) == v);
            CHECK(to_vec3d(vec3dp(-0.5 * vec3dp(v, 1.0))) == v);
            // which is what makes it agree with unitize()
            auto const u = unitize(vec3dp(3.0 * vec3dp(v, 1.0)));
            CHECK(to_vec3d(vec3dp(3.0 * vec3dp(v, 1.0))) == vec3d(u.x, u.y, u.z));
        }

        SUBCASE("an ideal vector round trips through its direction")
        {
            // no division here -- an ideal vector has no weight to divide out, and its
            // magnitude is part of what it is (a force, a velocity)
            CHECK(to_vec3d(vec3dp(v, 0.0)) == v);
            CHECK(to_vec3d(vec3dp(7.0 * vec3dp(v, 0.0))) == vec3d(7.0 * v));
        }

        SUBCASE("a line round trips through its direction and its moment")
        {
            auto const dir = vec3d{0.0, 0.0, 1.0};
            auto const mom = bivec3d{2.0, 0.0, 0.0};
            auto const l = bivec3dp(dir, mom);
            CHECK(to_vec3d(l) == dir);
            CHECK(to_bivec3d(l) == mom);
            // the direction is the attitude, and the moment is the bulk
            CHECK(to_vec3d(l) == vec3d(att(l).x, att(l).y, att(l).z));
            CHECK(to_bivec3d(l) == to_bivec3d(bivec3dp(bulk(l))));
            CHECK(to_vec3d(l) == to_vec3d(bivec3dp(weight(l))));
        }

        SUBCASE("a plane round trips through its normal and its offset")
        {
            // the plane z == 3, built from three of its points
            auto const T =
                trivec3dp(join(join(point3d{0.0, 0.0, 3.0}, point3d{1.0, 0.0, 3.0}),
                               point3d{0.0, 1.0, 3.0}));
            CHECK(to_vec3d(T) == vec3d{0.0, 0.0, 1.0});
            CHECK(value_t(to_scalar3d(T)) == doctest::Approx(-3.0));
            // dot(normal, p) + offset == 0 for every point on the plane
            for (auto const& p : {vec3d{0.0, 0.0, 3.0}, vec3d{5.0, -2.0, 3.0}}) {
                CHECK(std::abs(value_t(hd::ga::ega::dot(to_vec3d(T), p)) +
                               value_t(to_scalar3d(T))) < eps);
            }
        }

        SUBCASE("the weight test is the one try_unitize uses")
        {
            // an ideal object is not "a point with a tiny weight": both agree on where
            // the boundary is, so a direction never comes back divided
            bool unitized = false;
            auto const ideal = vec3dp(v, 0.0);
            try_unitize(ideal, &unitized);
            CHECK(!unitized);
            CHECK(to_vec3d(ideal) == v); // the bulk, undivided

            auto const pt = vec3dp(v, 2.0);
            try_unitize(pt, &unitized);
            CHECK(unitized);
            CHECK(to_vec3d(pt) == vec3d(0.5 * v)); // divided
        }

        SUBCASE("a small object is not an ideal one")
        {
            // the same scale-independence the degeneracy guards have: a point expressed
            // in millimetres is still a point
            for (double s : {1.0, 1.0e-4, 1.0e-8, 1.0e-12}) {
                // the unitization floor is 5 eps: ~1e-15 in double, ~6e-7 in float
                if constexpr (!value_t_is_double) {
                    if (s < 1.0e-6) continue;
                }
                INFO("scale = ", s);
                CHECK(to_vec3d(vec3dp(vec3d(s * v), s)) == v);
            }
        }
    }

    TEST_CASE("G<3,0,1>: exponential function")
    {
        fmt::println("G<3,0,1>: exponential function");

        //////////////////////////
        // a) pure translation
        //////////////////////////
        fmt::println("\npure translation:\n");

        auto X0 = vec3dp{1, 0, 0, 1};
        auto delta = vec3dp{-2, -1, 3, 0};
        auto X = X0 + delta;

        auto B = att(r_bulk_dual(delta)); // bivector representing delta
        auto M = get_motor(delta);        // translation motor

        fmt::println("X0                   = {}", X0);
        fmt::println("delta                = {}", delta);
        fmt::println("");
        fmt::println("B_tra                = {}", B);
        fmt::println("M (from get_motor()) = {}", M);
        fmt::println("M (from rexp(0.5 * B)) = {}", rexp(0.5 * B));
        fmt::println("");
        fmt::println("X = M ⟇ X0 ⟇ rrev(m) = {}", move3dp(X0, M));
        fmt::println("X (target value)     = {}", X);
        fmt::println("");

        CHECK(X == move3dp(X0, M)); // motor moves to X
        CHECK(M == rexp(0.5 * B));  // bivector creates motor via rexp()

        //////////////////////////
        // b) pure rotation
        //////////////////////////
        fmt::println("\npure rotation:\n");

        auto Q = vec3dp{1, 0, 1, 1};
        double phi = deg2rad(90);
        auto phi_vec = phi * bulk_normalize(vec3dp{0, 1, 0, 0});
        auto l = wdg(Q, phi_vec);
        auto l_hat = unitize(l);

        X0 = vec3dp{2, 0, 1, 1};
        X = vec3dp{1, 0, 0, 1};

        B = l_hat * phi;
        M = get_motor(l, phi);

        fmt::println("X0                    = {}", X0);
        fmt::println("l                     = {}", l);
        fmt::println("l_hat                 = {}", l_hat);
        fmt::println("phi                   = {}", phi);
        fmt::println("");
        fmt::println("B_rot                 = {}", B);
        fmt::println("M (from get_motor())  = {}", M);
        fmt::println("M (from rexp(0.5 * B)) = {}", rexp(0.5 * B));
        fmt::println("");
        fmt::println("X = M ⟇ X0 ⟇ rrev(m)  = {}", move3dp(X0, M));
        fmt::println("X (target value)      = {}", X);
        fmt::println("");

        CHECK(X == move3dp(X0, M));
        CHECK(M == rexp(0.5 * B)); // bivector creates motor via rexp()

        //////////////////////////
        // c) screw motion (rotation + translation in direction of rotation axis)
        //////////////////////////
        fmt::println("\nscrew motion (rotation and translation):\n");

        // rotational part with axis l
        Q = vec3dp{1, 0, 1, 1};
        phi = deg2rad(90);
        auto phi_hat = bulk_normalize(vec3dp{0, 1, 0, 0});
        l = wdg(Q, phi_vec);
        l_hat = unitize(l);
        auto B_rot = l_hat * phi;

        // translational part with translation along l
        double dist = 1.0;
        delta = dist * phi_hat;
        auto B_tra = att(r_bulk_dual(delta)); // bivector representing delta

        // resulting bivector for screw motion
        B = B_rot + B_tra;

        // start and target point
        X0 = vec3dp{2, 0, 1, 1};
        X = vec3dp{1, 1, 0, 1};

        M = get_motor(l, phi, dist);

        fmt::println("X0                    = {}", X0);
        fmt::println("l                     = {}", l);
        fmt::println("l_hat                 = {}", l_hat);
        fmt::println("phi                   = {}", phi);
        fmt::println("dist                  = {}", dist);
        fmt::println("");
        fmt::println("B_rot                 = {}", B_rot);
        fmt::println("B_tra                 = {}", B_tra);
        fmt::println("B = B_rot + B_tra     = {}", B);
        fmt::println("M (from get_motor())  = {}", M);
        fmt::println("M (from rexp(0.5 * B)) = {}", rexp(0.5 * B));
        fmt::println("");
        fmt::println("X = M ⟇ X0 ⟇ rrev(m)  = {}", move3dp(X0, M));
        fmt::println("X (target value)      = {}", X);
        fmt::println("");

        CHECK(X == move3dp(X0, M));
        CHECK(M == rexp(0.5 * B)); // bivector creates motor via rexp()


        fmt::println("exp check:");
        fmt::println("");
        fmt::println("e41_3dp * pi = {}, bulk_nrm_sq = {}, weight_nrm_sq = {}",
                     e41_3dp * pi, bulk_nrm_sq(e41_3dp * pi),
                     weight_nrm_sq(e41_3dp * pi));
        fmt::println("e42_3dp * pi = {}, bulk_nrm_sq = {}, weight_nrm_sq = {}",
                     e42_3dp * pi, bulk_nrm_sq(e42_3dp * pi),
                     weight_nrm_sq(e42_3dp * pi));
        fmt::println("e43_3dp * pi = {}, bulk_nrm_sq = {}, weight_nrm_sq = {}",
                     e43_3dp * pi, bulk_nrm_sq(e43_3dp * pi),
                     weight_nrm_sq(e43_3dp * pi));
        fmt::println("e23_3dp * pi = {}, bulk_nrm_sq = {}, weight_nrm_sq = {}",
                     e23_3dp * pi, bulk_nrm_sq(e23_3dp * pi),
                     weight_nrm_sq(e23_3dp * pi));
        fmt::println("e31_3dp * pi = {}, bulk_nrm_sq = {}, weight_nrm_sq = {}",
                     e31_3dp * pi, bulk_nrm_sq(e31_3dp * pi),
                     weight_nrm_sq(e31_3dp * pi));
        fmt::println("e12_3dp * pi = {}, bulk_nrm_sq = {}, weight_nrm_sq = {}",
                     e12_3dp * pi, bulk_nrm_sq(e12_3dp * pi),
                     weight_nrm_sq(e12_3dp * pi));
        fmt::println("");
        fmt::println("The weight carries rotational information. "
                     "The bivector squares to -1 w.r.t. rgpr().");
        fmt::println("rgpr(e41_3dp,e41_3dp) = {}", rgpr(e41_3dp, e41_3dp));
        fmt::println("rgpr(e42_3dp,e42_3dp) = {}", rgpr(e42_3dp, e42_3dp));
        fmt::println("rgpr(e43_3dp,e43_3dp) = {}", rgpr(e43_3dp, e43_3dp));
        fmt::println("rexp(e41_3dp * pi) = {}", rexp(e41_3dp * pi));
        fmt::println("rexp(e42_3dp * pi) = {}", rexp(e42_3dp * pi));
        fmt::println("rexp(e43_3dp * pi) = {}", rexp(e43_3dp * pi));
        fmt::println("");

        CHECK(rexp(e41_3dp * pi) == mvec3dp_e{pscalar3dp{-1}});
        CHECK(rexp(e42_3dp * pi) == mvec3dp_e{pscalar3dp{-1}});
        CHECK(rexp(e43_3dp * pi) == mvec3dp_e{pscalar3dp{-1}});

        fmt::println("The bulk carries translational information. "
                     "The bivector squares to 0 w.r.t. rgpr().");
        fmt::println("rgpr(e23_3dp,e23_3dp) = {}", rgpr(e23_3dp, e23_3dp));
        fmt::println("rgpr(e31_3dp,e31_3dp) = {}", rgpr(e31_3dp, e31_3dp));
        fmt::println("rgpr(e12_3dp,e12_3dp) = {}", rgpr(e12_3dp, e12_3dp));
        fmt::println("rexp(e23_3dp * pi) = {}", rexp(e23_3dp * pi));
        fmt::println("rexp(e31_3dp * pi) = {}", rexp(e31_3dp * pi));
        fmt::println("rexp(e12_3dp * pi) = {}", rexp(e12_3dp * pi));
        fmt::println("");

        CHECK(rexp(e23_3dp * pi) == mvec3dp_e{scalar3dp{0}, e23_3dp * pi, pscalar3dp{1}});
        CHECK(rexp(e31_3dp * pi) == mvec3dp_e{scalar3dp{0}, e31_3dp * pi, pscalar3dp{1}});
        CHECK(rexp(e12_3dp * pi) == mvec3dp_e{scalar3dp{0}, e12_3dp * pi, pscalar3dp{1}});
    }

    TEST_CASE("G<3,0,1>: rsqrt(motor) function")
    {
        fmt::println("G<3,0,1>: rsqrt(motor) function");

        // how to transfer plane pl1 into plane pl2, such that pl2 = M ⟇ pl1 ⟇ rrev(M)?
        //
        // We know R = pl2 ⟇ pl1 represents two consequtive reflections across pl1 & pl2.
        // So we need "half of the transformation" M = R^{1/2} = rsqrt(R)

        // case a) rotation as defined by consequtive mirroring across intersecting planes
        fmt::println("\nG<3,0,1>: case a) rotation:\n");

        auto pl1 =
            unitize(wdg(vec3dp{0, 0, 0, 1}, wdg(vec3dp{0, 0, 1, 1}, vec3dp{1, 2, 0, 1})));
        auto pl2 =
            unitize(wdg(vec3dp{0, 0, 0, 1}, wdg(vec3dp{0, 0, 1, 1}, vec3dp{3, 2, 0, 1})));

        auto M = get_motor_from_planes(pl1, pl2);

        auto P0 = vec3dp{0, 7, 0, 1};

        auto phi = angle(pl1, pl2);
        auto l_fix = unitize(rwdg(pl1, pl2));

        auto R = rsqrt(M);

        fmt::println("pl1             = {}", pl1);
        fmt::println("pl1 ⟇ pl1       = {}", rgpr(pl1, pl1));
        fmt::println("pl1 ⟇ rrev(l1)  = {}", rgpr(pl1, rrev(pl1)));
        fmt::println("pl2             = {}", pl2);
        fmt::println("pl2 ⟇ pl2       = {}", rgpr(pl2, pl2));
        fmt::println("pl2 ⟇ rrev(pl2) = {}", rgpr(pl2, rrev(pl2)));
        fmt::println("");
        fmt::println("l_fix = {}, phi = {}°", l_fix, rad2deg(phi));
        fmt::println("l_fix ⟇ l_fix = {}", rgpr(l_fix, l_fix));
        fmt::println("");
        fmt::println("M(pl1,pl2)  = {}", M);
        fmt::println("M ⟇ rrev(M) = {}", rgpr(M, rrev(M)));
        fmt::println("");
        fmt::println("P0                    = {}", P0);
        fmt::println("P  = M ⟇ P0 ⟇ rrev(M) = {}", move3dp(P0, M));
        fmt::println("");
        fmt::println("R = rsqrt(M) = {}", R);
        fmt::println("R ⟇ rrev(R) = {}", rgpr(R, rrev(R)));
        fmt::println("");
        fmt::println("P0                    = {}", P0);
        fmt::println("P  = R ⟇ P0 ⟇ rrev(R) = {}", move3dp(P0, R));
        fmt::println("");
        fmt::println("pl1                   = {}", pl1);
        fmt::println("att(pl1)              = {}", att(pl1));
        fmt::println("l_weight_dual(pl1) = {}", l_weight_dual(pl1));
        fmt::println("");

        // case b) translation as defined by parallel planes
        fmt::println("\nG<3,0,1>: case b) translation:\n");

        pl1 =
            unitize(wdg(vec3dp{1, 0, 0, 1}, wdg(vec3dp{1, 0, 1, 1}, vec3dp{0, 0, 0, 1})));
        pl2 =
            unitize(wdg(vec3dp{1, 1, 0, 1}, wdg(vec3dp{1, 1, 1, 1}, vec3dp{0, 1, 0, 1})));

        M = get_motor_from_planes(pl1, pl2);

        P0 = vec3dp{0, 7, 0, 1};

        R = rsqrt(M);

        fmt::println("pl1             = {}", pl1);
        fmt::println("pl1 ⟇ pl1       = {}", rgpr(pl1, pl1));
        fmt::println("pl1 ⟇ rrev(l1)  = {}", rgpr(pl1, rrev(pl1)));
        fmt::println("pl2             = {}", pl2);
        fmt::println("pl2 ⟇ pl2       = {}", rgpr(pl2, pl2));
        fmt::println("pl2 ⟇ rrev(pl2) = {}", rgpr(pl2, rrev(pl2)));
        fmt::println("");
        fmt::println("M(pl1,pl2)  = {}", M);
        fmt::println("M ⟇ rrev(M) = {}", rgpr(M, rrev(M)));
        fmt::println("");
        fmt::println("P0                    = {}", P0);
        fmt::println("P  = M ⟇ P0 ⟇ rrev(M) = {}", move3dp(P0, M));
        fmt::println("");
        fmt::println("R = rsqrt(M) = {}", R);
        fmt::println("R ⟇ rrev(R) = {}", rgpr(R, rrev(R)));
        fmt::println("");
        fmt::println("P0                    = {}", P0);
        fmt::println("P  = R ⟇ P0 ⟇ rrev(R) = {}", move3dp(P0, R));
        fmt::println("");
        fmt::println("pl1                   = {}", pl1);
        fmt::println("att(pl1)              = {}", att(pl1));
        fmt::println("l_weight_dual(pl1) = {}", l_weight_dual(pl1));
        fmt::println("");

        // case c) combined rotation and translation as defined by transforming
        //         one line l1 into another line l2, if l1 and l2 are not intersecting
        fmt::println("\nG<3,0,1>: case c) combined rotation and translation:\n");

        auto l1 = x_axis_3dp;
        auto l2 = wdg(vec3dp{0, 1, 0, 1}, vec3dp{0, 1, -1, 1});
        auto l3 = rcmt(l2, rrev(l1)); // rotation axis (shortest dist between l1, l2)

        M = get_motor(l3, deg2rad(90), 1.0);
        auto M_double = rgpr(l2, rrev(l1));
        auto M_calc = rsqrt(M_double);
        auto M2 = get_motor_from_lines(l1, l2);

        P0 = vec3dp{1, 0, 0, 1};
        auto P1 = vec3dp{0, 1, -1, 1};

        fmt::println("l1 = {}", l1);
        fmt::println("l2 = {}", l2);
        fmt::println("l3 = {}", l3);
        fmt::println("");
        fmt::println("M = {}", M);
        fmt::println("M_double = {}", M_double);
        fmt::println("M_calc = {}", M_calc);
        fmt::println("M2 = {}", M2);

        CHECK(l3 == y_axis_3dp);
        CHECK(P1 == move3dp(P0, M));
        CHECK(P1 == move3dp(P0, M2));

        fmt::println("l1            = {}", l1);
        fmt::println("l1 ⟇ l1       = {}", rgpr(l1, l1));
        fmt::println("l1 ⟇ rrev(l1) = {}", rgpr(l1, rrev(l1)));
        fmt::println("l2            = {}", l2);
        fmt::println("l2 ⟇ l2       = {}", rgpr(l2, l2));
        fmt::println("l2 ⟇ rrev(l2) = {}", rgpr(l2, rrev(l2)));
        fmt::println("");
        fmt::println("M(l1,l2)    = {}", M);
        fmt::println("M ⟇ rrev(M) = {}", rgpr(M, rrev(M)));
        fmt::println("");
        fmt::println("P0                    = {}", P0);
        fmt::println("P  = M ⟇ P0 ⟇ rrev(M) = {}", move3dp(P0, M));
        fmt::println("");
        fmt::println("M2                      = {}", M2);
        fmt::println("M2 ⟇ rrev(M2)           = {}", rgpr(M2, rrev(M2)));
        fmt::println("");
        fmt::println("P0                      = {}", P0);
        fmt::println("P  = M2 ⟇ P0 ⟇ rrev(M2) = {}", move3dp(P0, M2));
        fmt::println("");
    }

    TEST_CASE("G<3,0,1>: rlog(motor) function")
    {
        fmt::println("G<3,0,1>: rlog(motor) function");

        // rlog() is the inverse of rexp(): rexp(rlog(M)) == M for every motor M,
        // recovering the full screw generator (rotation about a line + translation along
        // it). Validated as a round-trip gate over translations, rotations and general
        // screws.

        // a) pure translation: log recovers the bulk generator exactly
        {
            auto const B =
                bivec3dp{0, 0, 0, -2, 1, 3}; // translation generator (bulk only)
            auto const M = rexp(B);
            CHECK(M == rexp(rlog(M)));
            CHECK(rlog(M) == B); // exact for a pure translation
        }

        // b) pure rotation about an axis line through a point
        {
            double const phi = deg2rad(70);
            auto const l_hat = unitize(
                wdg(vec3dp{1, 0, 1, 1}, phi * bulk_normalize(vec3dp{0, 1, 0, 0})));
            auto const M = rexp(l_hat * phi);
            CHECK(M == rexp(rlog(M)));
        }

        // c) general screw: rotation about an offset axis + translation along it
        {
            auto const B = bivec3dp{0.3, -0.8, 0.5, 0.7, -0.2, 1.1};
            auto const M = rexp(B);
            CHECK(M == rexp(rlog(M)));
        }

        // d) A FULL TURN with pitch -- the degenerate branch. sin(phi) ~ 0 has two roots:
        //    phi ~ 0 (identity / pure translation) and phi ~ pi (a 2 pi turn). Both are
        //    pure translations as MOTIONS, but the second sits on the far sheet of the
        //    motor double cover, where the bulk carries the opposite sign. Treating them
        //    alike returns the translation negated -- an error of exactly twice the
        //    pitch. Cases (a)-(c) never approach this branch, which is why it went
        //    unnoticed.
        {
            value_t const isr = 1.0 / std::sqrt(3.0);
            vec3dp const q{1, 2, -1, 1}, s{isr, isr, isr, 0};
            auto const L = wdg(q, s);                         // axis line through q
            auto const Tr = bivec3dp{0, 0, 0, s.x, s.y, s.z}; // ideal line along s
            double const pitch = 0.7;
            for (double turns : {1.0, 2.0}) {
                auto const B = 0.5 * (turns * 2.0 * pi * L + pitch * Tr);
                auto const M = rexp(B);
                REQUIRE(std::abs(unitize(M).c7) > 1.0 - 1.0e-9); // on the branch
                // the MOTION is a pure translation by `pitch` along s -- the turn is
                // the identity, so compare where a point lands, not the generators
                vec3dp const P{1.7, -0.4, 0.9, 1.0};
                auto const moved = unitize(move3dp(P, rexp(rlog(M))));
                CHECK(moved.x == doctest::Approx(P.x + pitch * s.x));
                CHECK(moved.y == doctest::Approx(P.y + pitch * s.y));
                CHECK(moved.z == doctest::Approx(P.z + pitch * s.z));
            }
        }

        // e) approaching the branch is ILL-CONDITIONED on the principal branch: the
        //    generator divides by sin(phi), and the screw's translation lies along an
        //    axis the near-full turn barely defines. Within ~1e-6 rad of the full turn
        //    rlog reads -M instead, the same motion on the near sheet, where the
        //    quotient is ~1 (since 2026-10-27; until then d = 1e-8 was 1e-7 off). Just
        //    outside that window the conditioning is still visible -- a wider window
        //    would move the branch's jump, which is a question of the log's semantics,
        //    not of its accuracy.
        {
            value_t const isr = 1.0 / std::sqrt(3.0);
            auto const L = wdg(vec3dp{1, 2, -1, 1}, vec3dp{isr, isr, isr, 0});
            auto const Tr = bivec3dp{0, 0, 0, isr, isr, isr};
            vec3dp const P{1.7, -0.4, 0.9, 1.0};
            auto const err = [&](double d) {
                auto const M = rexp(0.5 * ((2.0 * pi - d) * L + 0.7 * Tr));
                auto const a = unitize(move3dp(P, M));
                auto const b = unitize(move3dp(P, rexp(rlog(M))));
                return std::sqrt((a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y) +
                                 (a.z - b.z) * (a.z - b.z));
            };
            CHECK(err(0.5) < 1.0e-12);         // far from the branch: exact
            CHECK(err(1.0e-2) < 1.0e-9);       // still exact for practical purposes
            if constexpr (value_t_is_double) { // the window is placed in double's units
                CHECK(err(2.0e-6) > 1.0e-11);  // just outside the window: still visible
                CHECK(err(2.0e-6) < 1.0e-8);
                CHECK(err(5.0e-7) < 1.0e-14); // inside it: read on the near sheet
                CHECK(err(1.0e-8) < 1.0e-14);
            }
        }
    }

    TEST_CASE("G<3,0,1>: screw conventions -- twist, wrench and the half-angle")
    {
        fmt::println("G<3,0,1>: screw conventions -- twist, wrench and the half-angle");

        // Screw theory as the robotics literature states it (Lynch & Park, Modern
        // Robotics, ch. 3) packs a twist as the six-vector V = (omega, v) and a wrench as
        // F = (m, f), and needs a separate 6x6 adjoint matrix [Ad_T] for a twist and its
        // TRANSPOSE for a wrench. This case pins the three conventions that let one
        // bivector and one sandwich stand in for all of that.

        // a) HALF-ANGLE. rexp() consumes the versor generator, which is HALF the
        // classical
        //    exponential coordinate S*theta: rexp(theta/2 * L) rotates by theta about L.
        //    Getting this wrong is a silent factor of two in every joint angle.
        {
            auto const Lz = z_axis_3dp; // z axis through the origin
            double const theta = 0.7;
            auto const P = unitize(move3dp(vec3dp{1, 0, 0, 1}, rexp(0.5 * theta * Lz)));
            CHECK(P.x == doctest::Approx(std::cos(theta)));
            CHECK(P.y == doctest::Approx(std::sin(theta)));
            CHECK(P.z == doctest::Approx(0.0));
            // the unhalved generator turns by 2*theta -- the trap, stated as a gate
            auto const Q = unitize(move3dp(vec3dp{1, 0, 0, 1}, rexp(theta * Lz)));
            CHECK(Q.x == doctest::Approx(std::cos(2.0 * theta)));
        }

        // b) SLOT ROLES, and that they are OPPOSITE for a twist and a wrench.
        //    A twist carries the angular part in the WEIGHT slots (e41,e42,e43) and the
        //    linear part in the BULK slots (e23,e31,e12). A wrench built as the force
        //    line wdg(P, f) carries the FORCE in the weight slots and the MOMENT in the
        //    bulk. That is not an inconsistency: twists and wrenches are dual, which is
        //    why they pair through the regressive product rather than a dot product (part
        //    d).
        {
            vec3dp const v{1, 2, 3, 0}, om{10, 20, 30, 0};
            auto const V = bivec3dp{om.x, om.y, om.z, v.x, v.y, v.z};
            CHECK(V.vx == 10.0); // weight slots hold omega
            CHECK(V.mx == 1.0);  // bulk slots hold v

            vec3dp const Pt{4, 0, 0, 1}, f{0, 0, 7, 0};
            auto const W = wdg(Pt, f);
            CHECK(W.vz == doctest::Approx(7.0));   // weight slots hold the force
            CHECK(W.my == doctest::Approx(-28.0)); // bulk slots hold the moment r x f
            CHECK(W.vx == doctest::Approx(0.0));
            CHECK(W.mz == doctest::Approx(0.0));
        }

        // c) ONE SANDWICH FOR ALL OF THEM. move3dp() is the adjoint for a twist, the
        //    adjoint-transpose for a wrench, and the point map -- the same operation.
        //    For a wrench this is just the outermorphism property of wdg.
        {
            auto const M =
                rgpr(get_motor(vec3dp{1, 2, 3, 0}), rexp(0.5 * 0.6 * z_axis_3dp));
            vec3dp const Pt{4, 0, 0, 1}, f{0, 0, 7, 0};
            // is_close(), not ==: the moment components are of order 30 here, where an
            // absolute-eps comparison cannot resolve a correct result (CLAUDE.md's
            // congruence note -- operator== is blind once coordinates carry a scale).
            CHECK(is_close(move3dp(wdg(Pt, f), M),
                           wdg(unitize(move3dp(Pt, M)), move3dp(f, M))));

            // a screw AXIS transports the same way: the moved z axis is the line through
            // the moved point along the moved direction
            auto const T = get_motor(vec3dp{2, 1, 0, 0});
            CHECK(move3dp(z_axis_3dp, T) == wdg(vec3dp{2, 1, 0, 1}, z_dir_3dp));
        }

        // d) THE PAIRING IS FRAME-INDEPENDENT. <xi, W> = -rwdg(xi, W) is the rate of work
        //    of a wrench under a twist; moving both by a common motor cannot change it.
        //    In the matrix formulation this identity is what FORCES the adjoint transpose
        //    on wrenches; here there is nothing left to force.
        {
            auto const M = rgpr(get_motor(vec3dp{-0.4, 1.1, 0.2, 0}),
                                rexp(0.5 * 1.3 * wdg(vec3dp{1, 0, 1, 1}, y_dir_3dp)));
            auto const V = bivec3dp{0.4, -0.2, 0.9, 1.0, 2.0, 3.0};
            auto const W = wdg(vec3dp{4, 0, 0, 1}, vec3dp{0, 0, 7, 0}) +
                           wdg(vec3dp{0, 1, 0, 1}, vec3dp{2, 0, 0, 0});
            CHECK(value_t(rwdg(V, W)) ==
                  doctest::Approx(value_t(rwdg(move3dp(V, M), move3dp(W, M)))));
        }

        // e) TWO LINES MEET IFF THEY ARE COPLANAR. rwdg of two line bivectors is the
        //    classical mutual moment of the two screws: zero exactly when the lines are
        //    parallel or intersecting, non-zero when they are skew. This is the incidence
        //    test behind the standard catalogue of kinematic singularities (collinear,
        //    coplanar-parallel and concurrent joint axes).
        {
            auto const Lz = z_axis_3dp;
            CHECK(value_t(rwdg(Lz, wdg(vec3dp{1, 0, 0, 1}, z_dir_3dp))) ==
                  doctest::Approx(0.0)); // parallel
            CHECK(value_t(rwdg(Lz, wdg(vec3dp{0, 0, 2, 1}, x_dir_3dp))) ==
                  doctest::Approx(0.0)); // intersecting
            CHECK(value_t(rwdg(Lz, wdg(vec3dp{1, 0, 0, 1}, y_dir_3dp))) !=
                  doctest::Approx(0.0)); // skew
        }
    }

    TEST_CASE("G<3,0,1>: rcmt is the se(3) bracket AND its dual on a wrench")
    {
        fmt::println("G<3,0,1>: rcmt is the se(3) bracket AND its dual on a wrench");

        // The spatial-vector literature (Lynch & Park, Modern Robotics, Def. 8.3 / 8.4)
        // needs TWO distinct 6x6 matrices here: ad_V, the Lie bracket of two twists,
        //
        //     ad_{V1}(V2) = ( [w1] w2 , [v1] w2 + [w1] v2 )
        //
        // and its transpose ad_V^T acting on a wrench F = (m, f),
        //
        //     ad_V^T(F) = ( -[w] m - [v] f , -[w] f ) .
        //
        // Both are the SAME regressive commutator here, differing only by a sign, because
        // the twist and the wrench are the two sides of one bivector. This case pins that
        // against the two classical formulas written out by hand.

        auto const cross = [](vec3dp const& a, vec3dp const& b) {
            return vec3dp{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z,
                          a.x * b.y - a.y * b.x, 0.0};
        };

        vec3dp const w1{0.3, -0.7, 1.1, 0}, v1{2.0, 0.5, -1.3, 0};
        vec3dp const w2{-1.0, 0.4, 0.2, 0}, v2{0.7, -0.9, 1.5, 0};
        vec3dp const m{0.9, 1.4, -0.2, 0}, f{-0.6, 2.2, 0.8, 0};

        auto const V1 = bivec3dp{w1.x, w1.y, w1.z, v1.x, v1.y, v1.z};
        auto const V2 = bivec3dp{w2.x, w2.y, w2.z, v2.x, v2.y, v2.z};
        // a wrench puts the FORCE in the weight slots and the MOMENT in the bulk
        auto const W = bivec3dp{f.x, f.y, f.z, m.x, m.y, m.z};

        // a) twist-twist bracket
        {
            auto const ang = cross(w1, w2);                 // [w1] w2
            auto const lin = cross(v1, w2) + cross(w1, v2); // [v1] w2 + [w1] v2
            auto const B = rcmt(V1, V2);
            CHECK(B.vx == doctest::Approx(ang.x));
            CHECK(B.vy == doctest::Approx(ang.y));
            CHECK(B.vz == doctest::Approx(ang.z));
            CHECK(B.mx == doctest::Approx(lin.x));
            CHECK(B.my == doctest::Approx(lin.y));
            CHECK(B.mz == doctest::Approx(lin.z));
        }

        // b) twist-wrench dual bracket: the SAME product, negated
        {
            auto const mom = -cross(w1, m) - cross(v1, f); // -[w] m - [v] f
            auto const frc = -cross(w1, f);                // -[w] f
            auto const D = -rcmt(V1, W);
            CHECK(D.mx == doctest::Approx(mom.x)); // moment lives in the bulk slots
            CHECK(D.my == doctest::Approx(mom.y));
            CHECK(D.mz == doctest::Approx(mom.z));
            CHECK(D.vx == doctest::Approx(frc.x)); // force lives in the weight slots
            CHECK(D.vy == doctest::Approx(frc.y));
            CHECK(D.vz == doctest::Approx(frc.z));
        }
    }

    TEST_CASE("G<3,0,1>: rcmt on the basis blades is the spatial cross-product table")
    {
        fmt::println("G<3,0,1>: rcmt on the basis blades is the spatial cross-product "
                     "table");

        // Spatial vector algebra (Featherstone, Rigid Body Dynamics Algorithms, Fig. 2.5)
        // fixes a Plucker basis on the 6D space of motions: three unit ROTATIONS about
        // the coordinate axis lines Ox, Oy, Oz, and three unit TRANSLATIONS along x, y,
        // z. Its spatial cross product is then given by a 6x6 multiplication table -- the
        // structure constants of the algebra.
        //
        // Those six basis vectors are the six bivector basis blades: the axis lines are
        // e41, e42, e43 (which this library already names x_axis_3dp, y_axis_3dp,
        // z_axis_3dp) and the translation generators are the ideal lines e23, e31, e12.
        // The whole table is therefore rcmt on those blades, with no adjustment and no
        // sign convention to reconcile. All 36 entries are asserted here, which pins the
        // structure constants completely rather than by sampling.

        std::array<bivec3dp, 6> const D{e41_3dp, e42_3dp, e43_3dp,
                                        e23_3dp, e31_3dp, e12_3dp};
        auto const O = bivec3dp{};
        // the table as printed, indexed [left operand][right operand]
        std::array<std::array<bivec3dp, 6>, 6> const T{{
            /* dOx */ {O, D[2], -D[1], O, D[5], -D[4]},
            /* dOy */ {-D[2], O, D[0], -D[5], O, D[3]},
            /* dOz */ {D[1], -D[0], O, D[4], -D[3], O},
            /* dx  */ {O, D[5], -D[4], O, O, O},
            /* dy  */ {-D[5], O, D[3], O, O, O},
            /* dz  */ {D[4], -D[3], O, O, O, O},
        }};
        for (size_t i = 0; i < 6; ++i)
            for (size_t j = 0; j < 6; ++j)
                CHECK(rcmt(D[i], D[j]) == T[i][j]);

        // and the antisymmetry the table implies, on general operands
        auto const V = bivec3dp{0.3, -0.7, 1.1, 2.0, 0.5, -1.3};
        auto const W = bivec3dp{-1.0, 0.4, 0.2, 0.7, -0.9, 1.5};
        CHECK(rcmt(V, W) + rcmt(W, V) == bivec3dp{});
        fmt::println("");
    }

    TEST_CASE("G<3,0,1>: the twist-wrench pairing is dual, not Euclidean")
    {
        fmt::println("G<3,0,1>: the twist-wrench pairing is dual, not Euclidean");

        // Featherstone (op. cit., 3.3) singles out one error as endemic in the robotics
        // literature: treating 6D vectors as Euclidean and pairing them with a dot
        // product instead of the dual (reciprocal) product, citing Duffy (1990). Motions
        // and forces are elements of DIFFERENT spaces, and only the dual pairing is
        // physically meaningful -- it is the one that gives power.
        //
        // Both spellings compile here, so this is a trap rather than an impossibility.
        // What separates them is FRAME INVARIANCE: moving a twist and a wrench by the
        // same motor cannot change the power they represent. The dual pairing has that
        // property; the Euclidean-looking one does not. The trap is asserted so it cannot
        // be reintroduced quietly.

        auto const V = bivec3dp{0.3, -0.7, 1.1, 2.0, 0.5, -1.3};    // twist
        auto const W = wdg(vec3dp{4, 0, 0, 1}, vec3dp{0, 0, 7, 0}); // wrench
        auto const M = rgpr(get_motor(vec3dp{1, 2, 3, 0}), rexp(0.5 * 0.6 * z_axis_3dp));

        // the dual pairing is invariant
        CHECK(value_t(rwdg(V, W)) ==
              doctest::Approx(value_t(rwdg(move3dp(V, M), move3dp(W, M)))));

        // the Euclidean-looking one is NOT -- it changes under the very same motor
        CHECK(value_t(dot(V, W)) !=
              doctest::Approx(value_t(dot(move3dp(V, M), move3dp(W, M)))));

        // and it is worse than merely non-invariant: the degenerate metric makes dot()
        // read the BULK slots only, so it silently ignores half of each operand. A wrench
        // carrying only weight (a pure force through the origin) pairs to exactly zero.
        auto const W_weight_only = bivec3dp{W.vx, W.vy, W.vz, 0.0, 0.0, 0.0};
        CHECK(value_t(dot(V, W_weight_only)) == doctest::Approx(0.0));
        CHECK(value_t(rwdg(V, W_weight_only)) != doctest::Approx(0.0));
        fmt::println("");
    }

    TEST_CASE("G<3,0,1>: rcmt makes the bivectors a Lie ALGEBRA, not just a bracket")
    {
        fmt::println("G<3,0,1>: rcmt makes the bivectors a Lie ALGEBRA, not just a "
                     "bracket");

        // The case above pins rcmt against the two classical bracket FORMULAS. That
        // says the coefficients are right; it does not say the operation is a Lie
        // bracket, which is a statement about the two axioms every bracket must obey
        // (Murray/Li/Sastry, A Mathematical Introduction to Robotic Manipulation,
        // Prop. 7.1):
        //
        //     skew-symmetry :  [A,B] = -[B,A]
        //     Jacobi        :  [A,[B,C]] + [C,[A,B]] + [B,[C,A]] = 0
        //
        // se(3) is the Lie algebra rigid-body kinematics actually runs on, so these are
        // worth asserting where the twists live. Both are exact identities, not
        // approximations -- the tolerance below is accumulated rounding only.
        //
        // Generic operands on purpose: any special structure (parallel axes, zero
        // pitch, a shared plane) can satisfy Jacobi for reasons that have nothing to do
        // with the bracket.

        bivec3dp const A{0.31, -0.72, 0.44, 0.18, 0.95, -0.27};
        bivec3dp const B{-0.63, 0.12, 0.87, -0.41, 0.36, 0.59};
        bivec3dp const C{0.22, 0.68, -0.15, 0.73, -0.84, 0.09};

        // guard the operands themselves: a bracket that vanishes proves nothing
        CHECK(bulk_nrm_sq(rcmt(A, B)) + weight_nrm_sq(rcmt(A, B)) > 0.1);

        auto const skew = rcmt(A, B) + rcmt(B, A);
        CHECK(skew.vx == doctest::Approx(0.0));
        CHECK(skew.vy == doctest::Approx(0.0));
        CHECK(skew.vz == doctest::Approx(0.0));
        CHECK(skew.mx == doctest::Approx(0.0));
        CHECK(skew.my == doctest::Approx(0.0));
        CHECK(skew.mz == doctest::Approx(0.0));

        auto const jac = rcmt(A, rcmt(B, C)) + rcmt(C, rcmt(A, B)) + rcmt(B, rcmt(C, A));
        CHECK(jac.vx == doctest::Approx(0.0));
        CHECK(jac.vy == doctest::Approx(0.0));
        CHECK(jac.vz == doctest::Approx(0.0));
        CHECK(jac.mx == doctest::Approx(0.0));
        CHECK(jac.my == doctest::Approx(0.0));
        CHECK(jac.mz == doctest::Approx(0.0));
        fmt::println("");
    }

    TEST_CASE("G<3,0,1>: rwdg on bivectors IS the classical reciprocal product")
    {
        fmt::println("G<3,0,1>: rwdg on bivectors IS the classical reciprocal product");

        // Screw theory calls two screws RECIPROCAL when a twist about one does no work
        // against a wrench along the other. Classically that is decided by a closed
        // form in the two screws' own geometry (Murray/Li/Sastry, eq. 2.72):
        //
        //     S1 (.) S2 = M1 M2 ( (h1 + h2) cos(alpha) - d sin(alpha) )
        //
        // with alpha the angle between the axes and d their common-perpendicular
        // distance; equivalently, in twist coordinates, v1.w2 + v2.w1.
        //
        // This is `rwdg` of the two bivectors, up to the sign convention. The value of
        // the check is that the right-hand side is built from FOUR independently
        // computed geometric quantities -- two pitches, an angle and a distance -- none
        // of which comes from the algebra, so it pins rwdg against geometry rather than
        // against another GA expression.

        auto const cross = [](vec3dp const& a, vec3dp const& b) {
            return vec3dp{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z,
                          a.x * b.y - a.y * b.x, 0.0};
        };
        auto const d3 = [](vec3dp const& a, vec3dp const& b) {
            return a.x * b.x + a.y * b.y + a.z * b.z;
        };

        // two screws given CLASSICALLY: unit axis direction, a point on the axis, a
        // pitch and a magnitude. Skew axes, opposite-signed pitches -- so that neither
        // term of the closed form can drop out unnoticed.
        vec3dp const w1{0.0, 0.0, 1.0, 0.0}, q1{};
        value_t const h1 = 0.35, M1 = 1.7;
        vec3dp w2{1.0, 0.6, -0.2, 0.0};
        w2 = w2 / std::sqrt(d3(w2, w2));
        vec3dp const q2{0.9, -0.4, 0.5, 0.0};
        value_t const h2 = -0.22, M2 = 0.8;

        // the twist of a screw: V = M ( q x w + h w , w )
        auto const v1 = M1 * (cross(q1, w1) + h1 * w1);
        auto const W1 = M1 * w1;
        auto const v2 = M2 * (cross(q2, w2) + h2 * w2);
        auto const W2 = M2 * w2;

        auto const B1 = bivec3dp{W1.x, W1.y, W1.z, v1.x, v1.y, v1.z};
        auto const B2 = bivec3dp{W2.x, W2.y, W2.z, v2.x, v2.y, v2.z};

        // a) the coordinate form
        double const coord = d3(v1, W2) + d3(v2, W1);
        CHECK(value_t(rwdg(B1, B2)) == doctest::Approx(-coord));

        // b) the classical closed form, from the axes' own geometry
        vec3dp n = cross(w1, w2);
        n = n / std::sqrt(d3(n, n)); // common perpendicular
        double const alpha = std::atan2(d3(cross(w1, w2), n), d3(w1, w2));
        double const dist = d3(q2 - q1, n); // signed, along n
        double const classical =
            M1 * M2 * ((h1 + h2) * std::cos(alpha) - dist * std::sin(alpha));
        CHECK(value_t(rwdg(B1, B2)) == doctest::Approx(-classical));

        // neither term is negligible, so (b) is not passing on one of them alone
        CHECK(std::abs((h1 + h2) * std::cos(alpha)) > 0.01);
        CHECK(std::abs(dist * std::sin(alpha)) > 0.1);

        // c) and the defining property: reciprocal means zero. Two screws on the SAME
        // axis with opposite pitches are reciprocal (alpha = 0, d = 0, h1 + h2 = 0).
        auto const pw = value_t(0.4) * w1;
        auto const Ba = bivec3dp{w1.x, w1.y, w1.z, pw.x, pw.y, pw.z};
        auto const Bb = bivec3dp{w1.x, w1.y, w1.z, -pw.x, -pw.y, -pw.z};
        CHECK(value_t(rwdg(Ba, Bb)) == doctest::Approx(0.0));
        fmt::println("");
    }

    TEST_CASE("G<3,0,1>: motor interpolation follows a CONSTANT screw axis")
    {
        fmt::println("G<3,0,1>: motor interpolation follows a CONSTANT screw axis");

        // Interpolating between two poses by M(s) = M0 (x) rexp(s * rlog(rrev(M0) (x)
        // M1)) is the motor form of the "straight line in SE(3)" used for Cartesian
        // motion (Lynch & Park, Modern Robotics, eqn. 9.6). What makes it straight is
        // that the screw axis is the SAME at every s -- so equal parameter steps are
        // equal screw steps. Endpoints and that constancy are both pinned here.

        auto const M0 =
            rgpr(get_motor(vec3dp{0.2, -0.1, 0.4, 0}), rexp(0.5 * 0.5 * z_axis_3dp));
        auto const M1 = rgpr(
            get_motor(vec3dp{1.3, 0.8, -0.2, 0}),
            rexp(0.5 * 1.9 *
                 wdg(vec3dp{0.3, 0.1, 0, 1}, bulk_normalize(vec3dp{0, 0.6, 0.8, 0}))));
        auto const B = rlog(rgpr(rrev(M0), M1)); // generator in the START frame
        auto const M_at = [&](double s) { return rgpr(M0, rexp(s * B)); };

        vec3dp const P{0.7, -0.3, 0.25, 1.0};
        CHECK(is_close(unitize(move3dp(P, M_at(0.0))), unitize(move3dp(P, M0))));
        CHECK(is_close(unitize(move3dp(P, M_at(1.0))), unitize(move3dp(P, M1))));

        // every quarter step is the same screw step: rlog of the increment is 0.25 * B
        for (double s : {0.0, 0.25, 0.5, 0.75}) {
            auto const step = rlog(rgpr(rrev(M_at(s)), M_at(s + 0.25)));
            CHECK(step == 0.25 * B);
        }
    }

    TEST_CASE("G<3,0,1>: rsqrt(motor) round-trip (simple & non-simple screw)")
    {
        fmt::println("G<3,0,1>: rsqrt(motor) round-trip (simple & non-simple screw)");

        // Defining property of sqrt w.r.t. the regressive product: rsqrt(M) ⟇ rsqrt(M) ==
        // M. Two branches must both hold: SIMPLE motors (scalar part ~ 0) and non-simple
        // SCREW motors (scalar part != 0, the closed-form Lengyel formula). The screw
        // branch guards the regressive dual-map path against a sign regression.

        auto const P0 = vec3dp{2, -1, 3, 1};

        // a) simple motor: a pure rotation (scalar part == 0)
        {
            auto const M = get_motor(
                wdg(vec3dp{1, 0, 1, 1}, deg2rad(80) * bulk_normalize(vec3dp{0, 1, 0, 0})),
                deg2rad(80));
            REQUIRE(std::abs(M.c0) < eps); // simple branch
            auto const R = rsqrt(M);
            CHECK(rgpr(R, R) == M); // rsqrt(M) ⟇ rsqrt(M) == M
            CHECK(bulk_nrm_sq(move3dp(move3dp(P0, R), R) - move3dp(P0, M)) ==
                  doctest::Approx(0.0)); // two halves == one
        }

        // b) non-simple SCREW motor: rotation about an offset axis + translation along it
        //    (scalar part != 0 -> exercises the non-simple sqrt formula)
        {
            auto const B = bivec3dp{0.3, -0.8, 0.5, 0.7, -0.2, 1.1};
            auto const M = rexp(B);
            REQUIRE(std::abs(M.c0) > eps); // non-simple branch
            auto const R = rsqrt(M);
            CHECK(rgpr(R, R) == M); // rsqrt(M) ⟇ rsqrt(M) == M
            CHECK(bulk_nrm_sq(move3dp(move3dp(P0, R), R) - move3dp(P0, M)) ==
                  doctest::Approx(0.0));     // two halves == one
            CHECK(2.0 * rlog(R) == rlog(M)); // sqrt halves the screw generator
        }

        // c) get_motor screw (explicit axis / angle / pitch) also round-trips
        {
            auto const M = get_motor(y_axis_3dp, deg2rad(110), 1.7);
            REQUIRE(std::abs(M.c0) > eps);
            auto const R = rsqrt(M);
            CHECK(rgpr(R, R) == M);
        }

        fmt::println(
            "sqrt: rsqrt(M) ⟇ rsqrt(M) == M for simple and non-simple screw motors");
    }

    TEST_CASE("Vec3dp: operations - inverses II")
    {
        fmt::println("Vec3dp: operations - inverses II");

        vec3dp v0{2, 1, 2, 0};
        vec3dp v1{2, 1, 2, 1};
        vec3dp v2{2, 1, 2, 2};

        fmt::println("v0 = {}, inv(v0) = {}, , rinv(v0) = n.a.", v0, inv(v0));
        fmt::println("v1 = {}, inv(v1) = {}, , rinv(v1) = v1 / (-v1.w * v1.w) = {}", v1,
                     inv(v1), v1 / (-v1.w * v1.w));
        fmt::println("v2 = {}, inv(v2) = {}, , rinv(v2) = v2 / (-v2.w * v2.w) = {}", v2,
                     inv(v2), v2 / (-v2.w * v2.w));
        fmt::println("");
        fmt::println("dot(v0,v0) = {}, rdot(v0,v0) = {}", dot(v0, v0), rdot(v0, v0));
        fmt::println("dot(v1,v1) = {}, rdot(v1,v1) = {}", dot(v1, v1), rdot(v1, v1));
        fmt::println("dot(v2,v2) = {}, rdot(v2,v2) = {}", dot(v2, v2), rdot(v2, v2));
        fmt::println("");
        fmt::println("v0 ⟑ v0 = {}, v0 ⟑ inv(v0) = {}", v0 * v0, v0 * inv(v0));
        fmt::println("v1 ⟑ v1 = {}, v1 ⟑ inv(v1) = {}", v1 * v1, v1 * inv(v1));
        fmt::println("v2 ⟑ v2 = {}, v2 ⟑ inv(v2) = {}", v2 * v2, v2 * inv(v2));
        fmt::println("");
        fmt::println("v0 ⟇ v0 = {}, v0 ⟇ rinv(v0) = n.a.", rgpr(v0, v0));
        fmt::println("v1 ⟇ v1 = {}, v1 ⟇ rinv(v1) = {}", rgpr(v1, v1),
                     rgpr(v1, v1 / (-v1.w * v1.w)));
        fmt::println("v2 ⟇ v2 = {}, v2 ⟇ rinv(v2) = {}", rgpr(v2, v2),
                     rgpr(v2, v2 / (-v2.w * v2.w)));
        fmt::println("");
    }

    TEST_CASE("MVec3dp: kinematics & dynamics dual lines (join, meet)")
    {
        fmt::println("MVec3dp: kinematics & dynamics dual lines (join, meet)");

        // The x-axis as bivector can either be created from point and direction and
        // or from intersecting planes, resulting in the same line (=the same bivector)
        // It creates an "around line" with only a weight and no bulk component.
        // bulk: translational information
        // weight: rotational information
        CHECK(e41_3dp == x_axis_3dp);
        CHECK(wdg(O_3dp, e1_3dp) == x_axis_3dp);
        CHECK(rwdg(e412_3dp, e431_3dp) == x_axis_3dp);
        CHECK(bulk_nrm_sq(x_axis_3dp) == 0.0);   // no translation
        CHECK(weight_nrm_sq(x_axis_3dp) != 0.0); // just rotation
        fmt::println("");

        // This delivers a rotation.
        // (since the x_axis_3dp is a non-ideal line resulting in an "around axis")
        auto arg1 = rgpr(scalar3dp(0.0), x_axis_3dp);
        auto arg2 = rgpr(0.5 * deg2rad(15) * pscalar3dp(1.0), x_axis_3dp);
        fmt::println("rotational case:");
        fmt::println("arg1 = {}", arg1);
        fmt::println("arg2 = {}", arg2);
        fmt::println("rexp(arg1 + arg2) = {}", rexp(arg1 + arg2));
        fmt::println("");
        CHECK(rexp(arg1 + arg2) == get_motor(x_axis_3dp, deg2rad(15)));

        // Now the corresponding ideal line at infinity:
        // (received from weight dualization)
        CHECK(-e23_3dp == r_weight_dual(x_axis_3dp));
        CHECK(bulk_nrm_sq(r_weight_dual(x_axis_3dp)) != 0.0);   // just translation
        CHECK(weight_nrm_sq(r_weight_dual(x_axis_3dp)) == 0.0); // no rotation


        // This delivers a translation.
        // (since -r_weight_dual(x_axis_3dp) is an ideal line resulting in an "along
        // line"), i.e. the weight dual delivers the translation direction (specifically
        // its negative normal direction) (right and left weight dual deliver identical
        // results incl. sign)
        double dist = 0.5;
        CHECK(rexp(-0.5 * r_weight_dual(x_axis_3dp) * dist) == get_motor(e1_3dp * dist));
        arg1 = rgpr(scalar3dp(0.5 * dist), x_axis_3dp);
        arg2 = rgpr(pscalar3dp(0.0), x_axis_3dp);
        fmt::println("translational case:");
        fmt::println("0.5 * dist * r_weight_dual(x_axis_3dp) = {}",
                     0.5 * dist * r_weight_dual(x_axis_3dp));
        fmt::println("arg1 = {}", arg1);
        fmt::println("arg2 = {}", arg2);
        fmt::println("rexp(arg1 + arg2) = {}", rexp(arg1 + arg2));
        fmt::println("");
        CHECK(rexp(arg1 + arg2) == get_motor(e1_3dp * dist));
    }


    TEST_CASE("MVec3dp: is_close for the odd, the full multivector and the dual number")
    {
        fmt::println(
            "MVec3dp: is_close for the odd, the full multivector, the dual number");

        auto A = mvec3dp{1.0, 2.0,  3.0,  4.0,  5.0,  6.0,  7.0,  8.0,
                         9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0};
        auto B = A;
        CHECK(is_close(A, B));
        B.c0 += scaled_tol(1.0e-6);
        CHECK(!is_close(A, B));

        auto U = mvec3dp_u{1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
        auto V = U;
        CHECK(is_close(U, V));
        V.c0 += scaled_tol(1.0e-6);
        CHECK(!is_close(U, V));

        auto D = dualnum3dp{2.0, -3.0};
        auto G = D;
        CHECK(is_close(D, G));
        G.c0 += scaled_tol(1.0e-6);
        CHECK(!is_close(D, G));
    }

    TEST_CASE("MVec3DP: +/- closure over every type pair")
    {
        fmt::println("MVec3DP: +/- closure over every type pair");

        // Every pair of pga3dp types must add and subtract, and the result must
        // equal the same sum carried out in the full multivector. The operators
        // keep the NARROWEST type that holds the grade union (scalar + bivector
        // stays even, scalar + pseudoscalar stays a dual number); widening here
        // is only so one reference expression can check them all.

        auto const scalar3dp_ = scalar3dp(2.0);
        auto const vec3dp_ = vec3dp(3.0, -4.0, 5.0, -6.0);
        auto const bivec3dp_ = bivec3dp(1.0, -2.0, 3.0, -4.0, 5.0, -6.0);
        auto const trivec3dp_ = trivec3dp(-7.0, 8.0, -9.0, 10.0);
        auto const pscalar3dp_ = pscalar3dp(-11.0);
        auto const mvec3dp_e_ = mvec3dp_e(
            scalar3dp(1.5), bivec3dp(2.0, -3.0, 4.0, -5.0, 6.0, -7.0), pscalar3dp(8.5));
        auto const mvec3dp_u_ =
            mvec3dp_u(vec3dp(-1.0, 2.0, -3.0, 4.0), trivec3dp(5.0, -6.0, 7.0, -8.0));
        auto const mvec3dp_ =
            mvec3dp(scalar3dp(0.5), vec3dp(1.0, 2.0, 3.0, 4.0),
                    bivec3dp(5.0, 6.0, 7.0, 8.0, 9.0, 10.0),
                    trivec3dp(11.0, 12.0, 13.0, 14.0), pscalar3dp(15.0));

        CHECK(mvec3dp(scalar3dp_ + scalar3dp_) ==
              mvec3dp(scalar3dp_) + mvec3dp(scalar3dp_));
        CHECK(mvec3dp(scalar3dp_ - scalar3dp_) ==
              mvec3dp(scalar3dp_) - mvec3dp(scalar3dp_));
        CHECK(mvec3dp(scalar3dp_ + vec3dp_) == mvec3dp(scalar3dp_) + mvec3dp(vec3dp_));
        CHECK(mvec3dp(scalar3dp_ - vec3dp_) == mvec3dp(scalar3dp_) - mvec3dp(vec3dp_));
        CHECK(mvec3dp(scalar3dp_ + bivec3dp_) ==
              mvec3dp(scalar3dp_) + mvec3dp(bivec3dp_));
        CHECK(mvec3dp(scalar3dp_ - bivec3dp_) ==
              mvec3dp(scalar3dp_) - mvec3dp(bivec3dp_));
        CHECK(mvec3dp(scalar3dp_ + trivec3dp_) ==
              mvec3dp(scalar3dp_) + mvec3dp(trivec3dp_));
        CHECK(mvec3dp(scalar3dp_ - trivec3dp_) ==
              mvec3dp(scalar3dp_) - mvec3dp(trivec3dp_));
        CHECK(mvec3dp(scalar3dp_ + mvec3dp_e_) ==
              mvec3dp(scalar3dp_) + mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(scalar3dp_ - mvec3dp_e_) ==
              mvec3dp(scalar3dp_) - mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(scalar3dp_ + mvec3dp_u_) ==
              mvec3dp(scalar3dp_) + mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(scalar3dp_ - mvec3dp_u_) ==
              mvec3dp(scalar3dp_) - mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(scalar3dp_ + mvec3dp_) == mvec3dp(scalar3dp_) + mvec3dp(mvec3dp_));
        CHECK(mvec3dp(scalar3dp_ - mvec3dp_) == mvec3dp(scalar3dp_) - mvec3dp(mvec3dp_));
        CHECK(mvec3dp(vec3dp_ + scalar3dp_) == mvec3dp(vec3dp_) + mvec3dp(scalar3dp_));
        CHECK(mvec3dp(vec3dp_ - scalar3dp_) == mvec3dp(vec3dp_) - mvec3dp(scalar3dp_));
        CHECK(mvec3dp(vec3dp_ + vec3dp_) == mvec3dp(vec3dp_) + mvec3dp(vec3dp_));
        CHECK(mvec3dp(vec3dp_ - vec3dp_) == mvec3dp(vec3dp_) - mvec3dp(vec3dp_));
        CHECK(mvec3dp(vec3dp_ + bivec3dp_) == mvec3dp(vec3dp_) + mvec3dp(bivec3dp_));
        CHECK(mvec3dp(vec3dp_ - bivec3dp_) == mvec3dp(vec3dp_) - mvec3dp(bivec3dp_));
        CHECK(mvec3dp(vec3dp_ + trivec3dp_) == mvec3dp(vec3dp_) + mvec3dp(trivec3dp_));
        CHECK(mvec3dp(vec3dp_ - trivec3dp_) == mvec3dp(vec3dp_) - mvec3dp(trivec3dp_));
        CHECK(mvec3dp(vec3dp_ + pscalar3dp_) == mvec3dp(vec3dp_) + mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(vec3dp_ - pscalar3dp_) == mvec3dp(vec3dp_) - mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(vec3dp_ + mvec3dp_e_) == mvec3dp(vec3dp_) + mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(vec3dp_ - mvec3dp_e_) == mvec3dp(vec3dp_) - mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(vec3dp_ + mvec3dp_u_) == mvec3dp(vec3dp_) + mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(vec3dp_ - mvec3dp_u_) == mvec3dp(vec3dp_) - mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(vec3dp_ + mvec3dp_) == mvec3dp(vec3dp_) + mvec3dp(mvec3dp_));
        CHECK(mvec3dp(vec3dp_ - mvec3dp_) == mvec3dp(vec3dp_) - mvec3dp(mvec3dp_));
        CHECK(mvec3dp(bivec3dp_ + scalar3dp_) ==
              mvec3dp(bivec3dp_) + mvec3dp(scalar3dp_));
        CHECK(mvec3dp(bivec3dp_ - scalar3dp_) ==
              mvec3dp(bivec3dp_) - mvec3dp(scalar3dp_));
        CHECK(mvec3dp(bivec3dp_ + vec3dp_) == mvec3dp(bivec3dp_) + mvec3dp(vec3dp_));
        CHECK(mvec3dp(bivec3dp_ - vec3dp_) == mvec3dp(bivec3dp_) - mvec3dp(vec3dp_));
        CHECK(mvec3dp(bivec3dp_ + bivec3dp_) == mvec3dp(bivec3dp_) + mvec3dp(bivec3dp_));
        CHECK(mvec3dp(bivec3dp_ - bivec3dp_) == mvec3dp(bivec3dp_) - mvec3dp(bivec3dp_));
        CHECK(mvec3dp(bivec3dp_ + trivec3dp_) ==
              mvec3dp(bivec3dp_) + mvec3dp(trivec3dp_));
        CHECK(mvec3dp(bivec3dp_ - trivec3dp_) ==
              mvec3dp(bivec3dp_) - mvec3dp(trivec3dp_));
        CHECK(mvec3dp(bivec3dp_ + pscalar3dp_) ==
              mvec3dp(bivec3dp_) + mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(bivec3dp_ - pscalar3dp_) ==
              mvec3dp(bivec3dp_) - mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(bivec3dp_ + mvec3dp_e_) ==
              mvec3dp(bivec3dp_) + mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(bivec3dp_ - mvec3dp_e_) ==
              mvec3dp(bivec3dp_) - mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(bivec3dp_ + mvec3dp_u_) ==
              mvec3dp(bivec3dp_) + mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(bivec3dp_ - mvec3dp_u_) ==
              mvec3dp(bivec3dp_) - mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(bivec3dp_ + mvec3dp_) == mvec3dp(bivec3dp_) + mvec3dp(mvec3dp_));
        CHECK(mvec3dp(bivec3dp_ - mvec3dp_) == mvec3dp(bivec3dp_) - mvec3dp(mvec3dp_));
        CHECK(mvec3dp(trivec3dp_ + scalar3dp_) ==
              mvec3dp(trivec3dp_) + mvec3dp(scalar3dp_));
        CHECK(mvec3dp(trivec3dp_ - scalar3dp_) ==
              mvec3dp(trivec3dp_) - mvec3dp(scalar3dp_));
        CHECK(mvec3dp(trivec3dp_ + vec3dp_) == mvec3dp(trivec3dp_) + mvec3dp(vec3dp_));
        CHECK(mvec3dp(trivec3dp_ - vec3dp_) == mvec3dp(trivec3dp_) - mvec3dp(vec3dp_));
        CHECK(mvec3dp(trivec3dp_ + bivec3dp_) ==
              mvec3dp(trivec3dp_) + mvec3dp(bivec3dp_));
        CHECK(mvec3dp(trivec3dp_ - bivec3dp_) ==
              mvec3dp(trivec3dp_) - mvec3dp(bivec3dp_));
        CHECK(mvec3dp(trivec3dp_ + trivec3dp_) ==
              mvec3dp(trivec3dp_) + mvec3dp(trivec3dp_));
        CHECK(mvec3dp(trivec3dp_ - trivec3dp_) ==
              mvec3dp(trivec3dp_) - mvec3dp(trivec3dp_));
        CHECK(mvec3dp(trivec3dp_ + pscalar3dp_) ==
              mvec3dp(trivec3dp_) + mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(trivec3dp_ - pscalar3dp_) ==
              mvec3dp(trivec3dp_) - mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(trivec3dp_ + mvec3dp_e_) ==
              mvec3dp(trivec3dp_) + mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(trivec3dp_ - mvec3dp_e_) ==
              mvec3dp(trivec3dp_) - mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(trivec3dp_ + mvec3dp_u_) ==
              mvec3dp(trivec3dp_) + mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(trivec3dp_ - mvec3dp_u_) ==
              mvec3dp(trivec3dp_) - mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(trivec3dp_ + mvec3dp_) == mvec3dp(trivec3dp_) + mvec3dp(mvec3dp_));
        CHECK(mvec3dp(trivec3dp_ - mvec3dp_) == mvec3dp(trivec3dp_) - mvec3dp(mvec3dp_));
        CHECK(mvec3dp(pscalar3dp_ + vec3dp_) == mvec3dp(pscalar3dp_) + mvec3dp(vec3dp_));
        CHECK(mvec3dp(pscalar3dp_ - vec3dp_) == mvec3dp(pscalar3dp_) - mvec3dp(vec3dp_));
        CHECK(mvec3dp(pscalar3dp_ + bivec3dp_) ==
              mvec3dp(pscalar3dp_) + mvec3dp(bivec3dp_));
        CHECK(mvec3dp(pscalar3dp_ - bivec3dp_) ==
              mvec3dp(pscalar3dp_) - mvec3dp(bivec3dp_));
        CHECK(mvec3dp(pscalar3dp_ + trivec3dp_) ==
              mvec3dp(pscalar3dp_) + mvec3dp(trivec3dp_));
        CHECK(mvec3dp(pscalar3dp_ - trivec3dp_) ==
              mvec3dp(pscalar3dp_) - mvec3dp(trivec3dp_));
        CHECK(mvec3dp(pscalar3dp_ + pscalar3dp_) ==
              mvec3dp(pscalar3dp_) + mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(pscalar3dp_ - pscalar3dp_) ==
              mvec3dp(pscalar3dp_) - mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(pscalar3dp_ + mvec3dp_e_) ==
              mvec3dp(pscalar3dp_) + mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(pscalar3dp_ - mvec3dp_e_) ==
              mvec3dp(pscalar3dp_) - mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(pscalar3dp_ + mvec3dp_u_) ==
              mvec3dp(pscalar3dp_) + mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(pscalar3dp_ - mvec3dp_u_) ==
              mvec3dp(pscalar3dp_) - mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(pscalar3dp_ + mvec3dp_) ==
              mvec3dp(pscalar3dp_) + mvec3dp(mvec3dp_));
        CHECK(mvec3dp(pscalar3dp_ - mvec3dp_) ==
              mvec3dp(pscalar3dp_) - mvec3dp(mvec3dp_));
        CHECK(mvec3dp(mvec3dp_e_ + scalar3dp_) ==
              mvec3dp(mvec3dp_e_) + mvec3dp(scalar3dp_));
        CHECK(mvec3dp(mvec3dp_e_ - scalar3dp_) ==
              mvec3dp(mvec3dp_e_) - mvec3dp(scalar3dp_));
        CHECK(mvec3dp(mvec3dp_e_ + vec3dp_) == mvec3dp(mvec3dp_e_) + mvec3dp(vec3dp_));
        CHECK(mvec3dp(mvec3dp_e_ - vec3dp_) == mvec3dp(mvec3dp_e_) - mvec3dp(vec3dp_));
        CHECK(mvec3dp(mvec3dp_e_ + bivec3dp_) ==
              mvec3dp(mvec3dp_e_) + mvec3dp(bivec3dp_));
        CHECK(mvec3dp(mvec3dp_e_ - bivec3dp_) ==
              mvec3dp(mvec3dp_e_) - mvec3dp(bivec3dp_));
        CHECK(mvec3dp(mvec3dp_e_ + trivec3dp_) ==
              mvec3dp(mvec3dp_e_) + mvec3dp(trivec3dp_));
        CHECK(mvec3dp(mvec3dp_e_ - trivec3dp_) ==
              mvec3dp(mvec3dp_e_) - mvec3dp(trivec3dp_));
        CHECK(mvec3dp(mvec3dp_e_ + pscalar3dp_) ==
              mvec3dp(mvec3dp_e_) + mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(mvec3dp_e_ - pscalar3dp_) ==
              mvec3dp(mvec3dp_e_) - mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(mvec3dp_e_ + mvec3dp_e_) ==
              mvec3dp(mvec3dp_e_) + mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(mvec3dp_e_ - mvec3dp_e_) ==
              mvec3dp(mvec3dp_e_) - mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(mvec3dp_e_ + mvec3dp_u_) ==
              mvec3dp(mvec3dp_e_) + mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(mvec3dp_e_ - mvec3dp_u_) ==
              mvec3dp(mvec3dp_e_) - mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(mvec3dp_e_ + mvec3dp_) == mvec3dp(mvec3dp_e_) + mvec3dp(mvec3dp_));
        CHECK(mvec3dp(mvec3dp_e_ - mvec3dp_) == mvec3dp(mvec3dp_e_) - mvec3dp(mvec3dp_));
        CHECK(mvec3dp(mvec3dp_u_ + scalar3dp_) ==
              mvec3dp(mvec3dp_u_) + mvec3dp(scalar3dp_));
        CHECK(mvec3dp(mvec3dp_u_ - scalar3dp_) ==
              mvec3dp(mvec3dp_u_) - mvec3dp(scalar3dp_));
        CHECK(mvec3dp(mvec3dp_u_ + vec3dp_) == mvec3dp(mvec3dp_u_) + mvec3dp(vec3dp_));
        CHECK(mvec3dp(mvec3dp_u_ - vec3dp_) == mvec3dp(mvec3dp_u_) - mvec3dp(vec3dp_));
        CHECK(mvec3dp(mvec3dp_u_ + bivec3dp_) ==
              mvec3dp(mvec3dp_u_) + mvec3dp(bivec3dp_));
        CHECK(mvec3dp(mvec3dp_u_ - bivec3dp_) ==
              mvec3dp(mvec3dp_u_) - mvec3dp(bivec3dp_));
        CHECK(mvec3dp(mvec3dp_u_ + trivec3dp_) ==
              mvec3dp(mvec3dp_u_) + mvec3dp(trivec3dp_));
        CHECK(mvec3dp(mvec3dp_u_ - trivec3dp_) ==
              mvec3dp(mvec3dp_u_) - mvec3dp(trivec3dp_));
        CHECK(mvec3dp(mvec3dp_u_ + pscalar3dp_) ==
              mvec3dp(mvec3dp_u_) + mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(mvec3dp_u_ - pscalar3dp_) ==
              mvec3dp(mvec3dp_u_) - mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(mvec3dp_u_ + mvec3dp_e_) ==
              mvec3dp(mvec3dp_u_) + mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(mvec3dp_u_ - mvec3dp_e_) ==
              mvec3dp(mvec3dp_u_) - mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(mvec3dp_u_ + mvec3dp_u_) ==
              mvec3dp(mvec3dp_u_) + mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(mvec3dp_u_ - mvec3dp_u_) ==
              mvec3dp(mvec3dp_u_) - mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(mvec3dp_u_ + mvec3dp_) == mvec3dp(mvec3dp_u_) + mvec3dp(mvec3dp_));
        CHECK(mvec3dp(mvec3dp_u_ - mvec3dp_) == mvec3dp(mvec3dp_u_) - mvec3dp(mvec3dp_));
        CHECK(mvec3dp(mvec3dp_ + scalar3dp_) == mvec3dp(mvec3dp_) + mvec3dp(scalar3dp_));
        CHECK(mvec3dp(mvec3dp_ - scalar3dp_) == mvec3dp(mvec3dp_) - mvec3dp(scalar3dp_));
        CHECK(mvec3dp(mvec3dp_ + vec3dp_) == mvec3dp(mvec3dp_) + mvec3dp(vec3dp_));
        CHECK(mvec3dp(mvec3dp_ - vec3dp_) == mvec3dp(mvec3dp_) - mvec3dp(vec3dp_));
        CHECK(mvec3dp(mvec3dp_ + bivec3dp_) == mvec3dp(mvec3dp_) + mvec3dp(bivec3dp_));
        CHECK(mvec3dp(mvec3dp_ - bivec3dp_) == mvec3dp(mvec3dp_) - mvec3dp(bivec3dp_));
        CHECK(mvec3dp(mvec3dp_ + trivec3dp_) == mvec3dp(mvec3dp_) + mvec3dp(trivec3dp_));
        CHECK(mvec3dp(mvec3dp_ - trivec3dp_) == mvec3dp(mvec3dp_) - mvec3dp(trivec3dp_));
        CHECK(mvec3dp(mvec3dp_ + pscalar3dp_) ==
              mvec3dp(mvec3dp_) + mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(mvec3dp_ - pscalar3dp_) ==
              mvec3dp(mvec3dp_) - mvec3dp(pscalar3dp_));
        CHECK(mvec3dp(mvec3dp_ + mvec3dp_e_) == mvec3dp(mvec3dp_) + mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(mvec3dp_ - mvec3dp_e_) == mvec3dp(mvec3dp_) - mvec3dp(mvec3dp_e_));
        CHECK(mvec3dp(mvec3dp_ + mvec3dp_u_) == mvec3dp(mvec3dp_) + mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(mvec3dp_ - mvec3dp_u_) == mvec3dp(mvec3dp_) - mvec3dp(mvec3dp_u_));
        CHECK(mvec3dp(mvec3dp_ + mvec3dp_) == mvec3dp(mvec3dp_) + mvec3dp(mvec3dp_));
        CHECK(mvec3dp(mvec3dp_ - mvec3dp_) == mvec3dp(mvec3dp_) - mvec3dp(mvec3dp_));

        // scalar +/- pseudoscalar is the one pair with a narrower home still:
        // it stays a dual number, which has no full-multivector ctor
        {
            auto const D = scalar3dp_ + pscalar3dp_;
            CHECK(mvec3dp(gr0(D), vec3dp{}, bivec3dp{}, trivec3dp{}, gr4(D)) ==
                  mvec3dp(scalar3dp_) + mvec3dp(pscalar3dp_));
        }
        {
            auto const D = scalar3dp_ - pscalar3dp_;
            CHECK(mvec3dp(gr0(D), vec3dp{}, bivec3dp{}, trivec3dp{}, gr4(D)) ==
                  mvec3dp(scalar3dp_) - mvec3dp(pscalar3dp_));
        }
        {
            auto const D = pscalar3dp_ + scalar3dp_;
            CHECK(mvec3dp(gr0(D), vec3dp{}, bivec3dp{}, trivec3dp{}, gr4(D)) ==
                  mvec3dp(pscalar3dp_) + mvec3dp(scalar3dp_));
        }
        {
            auto const D = pscalar3dp_ - scalar3dp_;
            CHECK(mvec3dp(gr0(D), vec3dp{}, bivec3dp{}, trivec3dp{}, gr4(D)) ==
                  mvec3dp(pscalar3dp_) - mvec3dp(scalar3dp_));
        }
    }

    ////////////////////////////////////////////////////////////////////////////////
    // projection / reflection contract (the scale of the object projected ONTO must
    // not reach the result) and try_unitize
    ////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("PGA3dp: projections do not depend on the target's scale")
    {
        fmt::println("PGA3dp: projections do not depend on the target's scale");

        // The expressions are quadratic in the target: the weight dual is linear in it
        // and the meet brings it in a second time. Without dividing that scale back out,
        // a plane scaled by 3 scaled the projection onto it by 9 -- silently, and the
        // rejection (v - projection) then mixed two different scalings and was simply
        // wrong. These checks fail the moment the division is removed again.

        auto const P = vec3dp{2.0, 1.0, 3.0, 1.0};                            // a point
        auto const L = wdg(point3d{0.3, -0.7, 0.2}, point3d{1.5, 0.9, -0.4}); // a line
        auto const T =
            wdg(wdg(point3d{-1, -1, 0}, point3d{1, -1, 1}), point3d{-1, 1, 1}); // a plane
        auto const L3 = 3.0 * L; // the SAME line, three times the representation
        auto const T3 = 3.0 * T; // the SAME plane

        // none of these is unitized -- that is the whole point
        CHECK(weight_nrm_sq(L) != 1.0);
        CHECK(weight_nrm_sq(T) != 1.0);

#if defined(_HD_GA_FAST_PROJECTION_ON_UNITIZED)
        MESSAGE("skipped: _HD_GA_FAST_PROJECTION_ON_UNITIZED promises unitized targets, "
                "so target-scale invariance is outside the contract in this build");
#else
        SUBCASE("target scale does not reach the result")
        {
            CHECK(is_close(project_onto(P, L3), project_onto(P, L)));
            CHECK(is_close(project_onto(P, T3), project_onto(P, T)));
            CHECK(is_close(project_onto(L, T3), project_onto(L, T)));
            CHECK(is_close(reject_from(P, L3), reject_from(P, L)));
            CHECK(is_close(reject_from(P, T3), reject_from(P, T)));
            CHECK(is_close(ortho_proj3dp(P, T3), ortho_proj3dp(P, T)));
            CHECK(is_close(central_proj3dp(P, T3), central_proj3dp(P, T)));
            CHECK(is_close(ortho_antiproj3dp(T, 3.0 * P), ortho_antiproj3dp(T, P)));
            CHECK(is_close(central_antiproj3dp(T, 3.0 * P), central_antiproj3dp(T, P)));
            CHECK(is_close(reflect_on(P, T3), reflect_on(P, T)));
            CHECK(is_close(reflect_on(L, T3), reflect_on(L, T)));
            CHECK(is_close(reflect_on(T, T3), reflect_on(T, T)));
            CHECK(is_close(invert_on(P, 3.0 * P), invert_on(P, P)));
            CHECK(is_close(invert_on(L, 3.0 * P), invert_on(L, P)));
            CHECK(is_close(invert_on(T, 3.0 * P), invert_on(T, P)));
        }

        SUBCASE("a projection is linear in what is projected")
        {
            // the source's scale IS meaningful and must survive: a weighted point stays
            // weighted, and the weight of a projected line is its foreshortening
            value_t const two = 2.0;
            CHECK(project_onto(two * P, T) == two * project_onto(P, T));
            CHECK(project_onto(two * L, T) == two * project_onto(L, T));
            CHECK(reflect_on(two * P, T) == two * reflect_on(P, T));
        }

        SUBCASE("projection and rejection split the input, and do it correctly")
        {
            // v + w == input is TRUE BY CONSTRUCTION (reject_from is defined as the
            // difference), so it is not the test -- these two are:
            auto const par = project_onto(P, T);
            auto const rej = reject_from(P, T);
            CHECK(wdg(par, T) == pscalar3dp{0.0});           // the part IN the plane
            CHECK(wdg(rej, r_weight_dual(T)) == bivec3dp{}); // the part ALONG the normal
        }

        SUBCASE("projecting twice changes nothing")
        {
            CHECK(project_onto(project_onto(P, T), T) == project_onto(P, T));
            CHECK(project_onto(project_onto(P, L), L) == project_onto(P, L));
            CHECK(project_onto(project_onto(L, T), T) == project_onto(L, T));
        }

        SUBCASE("an ideal target has no scale to remove and must not divide by zero")
        {
            auto const t_inf = trivec3dp{0.0, 0.0, 0.0, 1.0}; // the plane at infinity
            CHECK(weight_nrm_sq(t_inf) == 0.0);
            CHECK(project_onto(P, t_inf) == vec3dp{}); // the degenerate answer
            CHECK(reject_from(P, t_inf) == P);
        }

        SUBCASE("where a line rejected from a plane is, and which way it points")
        {
            // reject_from(line, plane) is the difference of the line and its shadow, and
            // that difference is a LINE again -- a perpendicular to the plane through the
            // point where the original line pierces it. Both halves of that sentence are
            // checked here, against the library's own constructions rather than against
            // coordinates: the meet for the point, the weight expansion for the
            // perpendicular.

            auto const par = project_onto(L, T);
            auto const rej = reject_from(L, T);

            // it is still a line: a bivector is one only if it is simple
            CHECK(wdg(rej, rej) == pscalar3dp{0.0});
            CHECK(weight_nrm(rej) > 0.1); // and a proper one, not an ideal bivector

            // it passes through the piercing point, and it does so for a structural
            // reason: the projection lies IN the plane, so it contributes nothing to the
            // meet and the whole of it is carried by the rejection.
            //
            // Those next two lines state the geometry but are WEAK as tests, and the
            // distinction is worth keeping: any projection of the form rwdg(T, ...) is
            // contained in T, so the first holds for a wrong dual as much as for the
            // right one, and the second then follows from it by linearity. Both survived
            // two mutations that the congruence below caught. They are kept as the
            // readable statement of where the rejection sits; the line after them is the
            // one with teeth.
            CHECK(rwdg(par, T) == vec3dp{});
            CHECK(rwdg(rej, T) == rwdg(L, T));

            // it is perpendicular to the plane: the same line the expansion builds
            // through that point
            auto const X = unitize(rwdg(L, T));
            CHECK(is_congruent(rej, bivec3dp(r_weight_expand3dp(vec3dp(X), T))));
            CHECK(wdg(rej, r_weight_dual(T)) == trivec3dp{});

            // a line lying in the plane rejects to zero, one already perpendicular to it
            // rejects to itself
            auto const L_in = wdg(point3d{-1, -1, 0}, point3d{1, -1, 1}); // two of T's
            CHECK(project_onto(L_in, T) == L_in);
            CHECK(reject_from(L_in, T) == bivec3dp{});
            auto const L_perp = r_weight_expand3dp(vec3dp(X), T);
            CHECK(project_onto(bivec3dp(L_perp), T) == bivec3dp{});
            CHECK(reject_from(bivec3dp(L_perp), T) == bivec3dp(L_perp));

            // a line PARALLEL to the plane has no piercing point, and the rejection
            // degenerates with it: what is left keeps the offset but loses the attitude
            auto const d = att(L_in);                  // a direction IN T
            auto const Q = vec3dp{0.0, 0.0, 5.0, 1.0}; // a point off the plane
            auto const L_par = wdg(Q, vec3dp(Q + d));
            CHECK(weight_nrm(rwdg(L_par, T)) == 0.0); // the meet is an ideal point
            CHECK(att(reject_from(L_par, T)) == vec3dp{});
            CHECK(reject_from(L_par, T) != bivec3dp{}); // but the offset survives
        }
#endif
    }

    TEST_CASE("PGA3dp: antiprojections -- orthogonal and central")
    {
        fmt::println("PGA3dp: antiprojections -- orthogonal and central");

        // An antiprojection goes the other way from a projection: it builds a new object
        // of the HIGHER grade that CONTAINS the target. The two flavours differ in what
        // they keep -- the orthogonal one the attitude, the central one the direction
        // seen from the origin -- and they complete the family
        // orthogonal/central x projection/antiprojection.

        auto const P = vec3dp{2.0, 1.0, 3.0, 1.0};
        auto const T = wdg(wdg(point3d{-1, -1, 0}, point3d{1, -1, 1}), point3d{-1, 1, 1});

        auto const t_ortho = ortho_antiproj3dp(T, P); // a plane through P
        auto const t_central = central_antiproj3dp(T, P);

        // both contain the point they were antiprojected onto
        CHECK(wdg(P, t_ortho) == pscalar3dp{0.0});
        CHECK(wdg(P, t_central) == pscalar3dp{0.0});

        // the orthogonal one keeps the plane's attitude, i.e. it is parallel to T.
        // is_congruent, not is_close: an attitude is an IDEAL bivector (weight 0, it
        // lives on the horizon), so it has no canonical scale and unitize() refuses it
        CHECK(is_congruent(att(t_ortho), att(T)));

        // and neither depends on how the point it contains happens to be scaled
#if defined(_HD_GA_FAST_PROJECTION_ON_UNITIZED)
        MESSAGE("skipped: _HD_GA_FAST_PROJECTION_ON_UNITIZED promises unitized targets, "
                "so target-scale invariance is outside the contract in this build");
#else
        CHECK(is_close(ortho_antiproj3dp(T, 5.0 * P), t_ortho));
        CHECK(is_close(central_antiproj3dp(T, 5.0 * P), t_central));
#endif
    }

    TEST_CASE("PGA3dp: the meet of a line with a plane, then the split of a direction")
    {
        fmt::println("PGA3dp: the meet of a line with a plane, then the split of a "
                     "direction");

        // Three points make a plane, two make a line, and the meet is where they
        // cross. Every number below is pinned, and none of them survives if the scale of
        // the object projected ONTO is allowed to reach the result -- which is what this
        // case exists to catch.

        auto const P1 = point3d{-1.0, -1.0, 0.0};
        auto const P2 = point3d{1.0, -1.0, 1.0};
        auto const P3 = point3d{-1.0, 1.0, 1.0};
        auto const Q1 = point3d{-1.0, 0.5, -1.5};
        auto const Q2 = point3d{1.0, 0.5, 2.5};

        auto const p = wdg(wdg(P1, P2), P3); // the plane, NOT unitized
        auto const l = wdg(Q1, Q2);          // the line

        CHECK(p == trivec3dp{-2.0, -2.0, 4.0, -4.0});
        CHECK(l == bivec3dp{2.0, 0.0, 4.0, 2.0, 1.0, -1.0});

        auto const X = rwdg(l, p); // the meet: a point, weight -12
        CHECK(X == vec3dp{-6.0, -6.0, -18.0, -12.0});
        CHECK(try_unitize(X) == vec3dp{0.5, 0.5, 1.5, 1.0});

        // the step from the crossing point up to Q2, split against the plane
        auto const v = vec3dp{Q2, 1.0} - try_unitize(X);
        CHECK(v == vec3dp{0.5, 0.0, 1.0, 0.0});

#if defined(_HD_GA_FAST_PROJECTION_ON_UNITIZED)
        MESSAGE("skipped: the split is pinned against a NON-unitized plane, which this "
                "build's caller promise excludes");
#else
        auto const v_par = project_onto(v, p);
        auto const v_perp = reject_from(v, p);
        CHECK(v_par == vec3dp{0.75, 0.25, 0.5, 0.0});
        CHECK(v_perp == vec3dp{-0.25, -0.25, 0.5, 0.0});
        CHECK(v_par + v_perp == v);

        // the same answers from the same plane written three times as large
        auto const p3 = 3.0 * p;
        CHECK(project_onto(v, p3) == v_par);
        CHECK(reject_from(v, p3) == v_perp);

        // the weight of a projected UNIT line is the foreshortening: cos of the angle
        // between the line and the plane. Unitizing the result would throw that away.
        auto const lu = unitize(wdg(point3d{0.3, -0.7, 0.2}, point3d{1.5, 0.9, -0.4}));
        auto const dir = vec3d{lu.vx, lu.vy, lu.vz};
        auto const n = vec3d{p.x, p.y, p.z};
        auto const sin_a = std::abs(value_t(ega::dot(dir, n))) /
                           (value_t(ega::nrm(dir)) * value_t(ega::nrm(n)));
        CHECK(std::abs(value_t(weight_nrm(project_onto(lu, p))) -
                       std::sqrt(1.0 - sin_a * sin_a)) < eps);
#endif
    }

    TEST_CASE("PGA3dp: try_unitize -- a canonical representative where one exists")
    {
        fmt::println(
            "PGA3dp: try_unitize -- a canonical representative where one exists");

        // unitize() asserts that its argument HAS a weight; try_unitize() is for the
        // callers to whom an ideal object is a legitimate answer rather than an error:
        // the meet of two parallel lines, a projected direction, a load-free reaction.

        bool unitized = false;

        auto const P = vec3dp{2.0, 4.0, 6.0, 2.0}; // a point of weight 2
        CHECK(try_unitize(P, &unitized) == vec3dp{1.0, 2.0, 3.0, 1.0});
        CHECK(unitized == true);

        auto const D = vec3dp{0.5, 0.0, 1.0, 0.0}; // a direction: weight 0
        CHECK(try_unitize(D, &unitized) == D);     // returned untouched
        CHECK(unitized == false);

        // the out-parameter is optional -- the common call does not ask
        CHECK(try_unitize(D) == D);

        // a line and a plane come back with unit weight
        auto const L = wdg(point3d{0.3, -0.7, 0.2}, point3d{1.5, 0.9, -0.4});
        auto const T = wdg(wdg(point3d{-1, -1, 0}, point3d{1, -1, 1}), point3d{-1, 1, 1});
        CHECK(std::abs(value_t(weight_nrm(try_unitize(L))) - 1.0) < eps);
        CHECK(std::abs(value_t(weight_nrm(try_unitize(T))) - 1.0) < eps);

        // where it earns its keep: two parallel planes meet in a line at infinity, which
        // has no canonical representative -- unitize() would throw, try_unitize() does
        // not
        auto const T_par = trivec3dp{T.x, T.y, T.z, T.w - 5}; // parallel, shifted
        auto const l_inf = rwdg(T, T_par);
        CHECK(weight_nrm_sq(l_inf) == 0.0);
        CHECK(try_unitize(l_inf, &unitized) == l_inf);
        CHECK(unitized == false);

        // the named types keep their own type through the call
        CHECK(try_unitize(point3dp{3.0, 6.0, 9.0, 3.0}) == point3dp{1.0, 2.0, 3.0, 1.0});
    }

    TEST_CASE("PGA3dp: is_simple -- is a bivector a line at all?")
    {
        fmt::println("PGA3dp: is_simple -- is a bivector a line at all?");

        // pga3dp is 4d, so a bivector is a line only if it satisfies the Pluecker
        // condition B ^ B == 0. A line built from two points always does; a bivector
        // assembled by hand need not, and then it represents no line.

        auto const L = wdg(point3d{0.3, -0.7, 0.2}, point3d{1.5, 0.9, -0.4});
        CHECK(is_simple(bivec3dp(L)));
        CHECK(is_simple(bivec3dp(wdg(point3d{0, 0, 0}, point3d{1, 0, 0}))));
        CHECK(is_simple(e41_3dp));    // a basis line
        CHECK(is_simple(bivec3dp{})); // the zero bivector, trivially

        // a sum of two blades that share no point: not a line
        auto const N = bivec3dp{1.0, 0.5, 2.0, 0.25, 3.0, 1.0};
        CHECK(value_t(wdg(N, N)) != 0.0);
        CHECK(!is_simple(N));

        SUBCASE("the answer does not depend on the scale of the coordinates")
        {
            // B ^ B grows with the components SQUARED, so an absolute bound would answer
            // false for a genuine line as soon as the coordinates carry a physical scale
            for (double s : {1.0, 1.0e3, 1.0e6, 6.371e6}) {
                auto const sc = [s](double a) { return value_t(a * s); };
                auto const Ls = wdg(point3d{sc(1.1), sc(0.37), sc(2.9)},
                                    point3d{sc(3.7), sc(1.3), sc(0.57)});
                INFO("scale = ", s, "  |B^B| = ", std::abs(value_t(wdg(Ls, Ls))));
                CHECK(is_simple(bivec3dp(Ls)));
            }
            for (double s : {1.0, 1.0e3, 1.0e6}) {
                auto const sc = [s](double a) { return value_t(a * s); };
                auto const Ns =
                    bivec3dp{sc(1.0), sc(0.5), sc(2.0), sc(0.25), sc(3.0), sc(1.0)};
                INFO("scale = ", s);
                CHECK(!is_simple(Ns));
            }
        }
    }

    TEST_CASE("PGA3dp: the comparison contract")
    {
        fmt::println("PGA3dp: the comparison contract");

        // operator== is RELATIVE: safe_epsilon measured against the larger operand,
        // with a floor of 1. eps is 5 ulp(1), so the budget is 5 to 10 ulps of the
        // operand depending on its position in its binade -- constant in relative terms
        // at every magnitude, which an absolute tolerance cannot be: that one is 5 ulps
        // at magnitude 1 and stricter than the float grid itself above ~1e3.
        auto const ulp = [](value_t m) { return std::nextafter(m, value_t(1e30)) - m; };

        for (value_t const m : {1.0, 1.0e3, 1.0e6, 6.371e6}) {
            auto const u = ulp(m);
            CHECK(vec3dp{m, m, m, 1.0} == vec3dp{m + u, m, m, 1.0});     // 1 ulp: inside
            CHECK(vec3dp{m, m, m, 1.0} == vec3dp{m + 4 * u, m, m, 1.0}); // 4 ulps: inside
            CHECK(vec3dp{m, m, m, 1.0} !=
                  vec3dp{m + 100 * u, m, m, 1.0}); // 100 ulps: outside
        }

        // below unit scale the floor takes over, so the window stays absolute there --
        // a component that should vanish is compared against the tolerance itself
        CHECK(vec3dp{1.0e-9, 1.0e-9, 0.0, 1.0} ==
              vec3dp{1.0e-9 + scaled_tol(5.0e-16), 1.0e-9, 0.0, 1.0});
        CHECK(vec3dp{1.0e-9, 1.0e-9, 0.0, 1.0} !=
              vec3dp{1.0e-9 + scaled_tol(1.0e-13), 1.0e-9, 0.0, 1.0});

        // A NaN IS CLOSE TO NOTHING AND CONGRUENT TO NOTHING (2026-10-27). Both
        // comparators rejected with `difference >= tol`, which every comparison with NaN
        // fails, so a NaN component passed -- and a vector of NaNs read as a zero one,
        // congruent to another
        value_t const nan = std::numeric_limits<value_t>::quiet_NaN();
        CHECK_FALSE(is_close(vec3dp{nan, 0.0, 0.0, 1.0}, O_3dp));
        CHECK_FALSE(is_close(O_3dp, vec3dp{nan, 0.0, 0.0, 1.0}));
        CHECK_FALSE(is_congruent(vec3dp{nan, 1.0, 0.0, 0.0}, vec3dp{0.0, 1.0, 0.0, 0.0}));
        CHECK_FALSE(
            is_congruent(vec3dp{1.0, nan, nan, 0.0}, vec3dp{1.0, 0.5, 0.25, 0.0}));
        CHECK_FALSE(is_congruent(vec3dp{nan, nan, nan, nan}, vec3dp{nan, nan, nan, nan}));
        CHECK(is_close(vec3dp{1.0, 2.0, 3.0, 1.0}, vec3dp{1.0, 2.0, 3.0, 1.0}));
        CHECK(is_congruent(vec3dp{1.0, 2.0, 3.0, 1.0}, vec3dp{2.0, 4.0, 6.0, 2.0}));
    }

    TEST_CASE("PGA3dp: the distance of two segments")
    {
        fmt::println("PGA3dp: the distance of two segments");
        auto P = [](value_t x, value_t y, value_t z) { return vec3dp{x, y, z, 1.0}; };
        // known answers: crossing; skew; beyond an end, where the unbounded lines would
        // read the skew's 0.3; parallel beside each other and one behind the other; the
        // same segment; a point and a segment; two points
        CHECK(std::abs(segment_distance(P(-1, 0, 0), P(1, 0, 0), P(0, -1, 0),
                                        P(0, 1, 0))) < scaled_tol(1.0e-15));
        CHECK(segment_distance(P(-1, 0, 0), P(1, 0, 0), P(0, -1, 0.3), P(0, 1, 0.3)) ==
              doctest::Approx(0.3).epsilon(scaled_tol(1.0e-14)));
        CHECK(segment_distance(P(-1, 0, 0), P(1, 0, 0), P(2, -1, 0.3), P(2, 1, 0.3)) ==
              doctest::Approx(std::hypot(1.0, 0.3)).epsilon(scaled_tol(1.0e-14)));
        CHECK(segment_distance(P(0, 0, 0), P(1, 0, 0), P(0.2, 0.5, 0), P(0.9, 0.5, 0)) ==
              doctest::Approx(0.5).epsilon(scaled_tol(1.0e-14)));
        CHECK(segment_distance(P(0, 0, 0), P(1, 0, 0), P(3, 0.5, 0), P(4, 0.5, 0)) ==
              doctest::Approx(std::hypot(2.0, 0.5)).epsilon(scaled_tol(1.0e-14)));
        CHECK(std::abs(segment_distance(P(0, 0, 0), P(1, 2, 3), P(0, 0, 0), P(1, 2, 3))) <
              scaled_tol(1.0e-15));
        CHECK(segment_distance(P(0.5, 0.4, 0), P(0.5, 0.4, 0), P(0, 0, 0), P(1, 0, 0)) ==
              doctest::Approx(0.4).epsilon(scaled_tol(1.0e-14)));
        CHECK(segment_distance(P(1, 2, 3), P(1, 2, 3), P(4, 6, 3), P(4, 6, 3)) ==
              doctest::Approx(5.0).epsilon(scaled_tol(1.0e-14)));
        // the points' weights do not matter
        CHECK(segment_distance(vec3dp{-2, 0, 0, 2}, vec3dp{-3, 0, 0, -3},
                               vec3dp{0, -0.5, 0.15, 0.5}, vec3dp{0, 4, 1.2, 4}) ==
              doctest::Approx(0.3).epsilon(scaled_tol(1.0e-14)));

        // AGAINST A SEARCH: seeded segments, each sampled at 201 points. The sampled
        // least distance is never below the exact one and above it by at most half a
        // sample spacing on each segment. And the distance of the two unbounded lines
        // (dist3dp) never exceeds the segments' own.
        unsigned long long state = 88172645463325252ULL;
        auto rnd = [&]() { // xorshift, uniform in [-1, 1]
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            return 2.0 * value_t(state % 1000003ULL) / 1000002.0 - 1.0;
        };
        value_t worst_above = 0.0, worst_below = 0.0, worst_line = 0.0;
        int clamped = 0;
        for (int k = 0; k < 200; ++k) {
            vec3dp const A1 = P(rnd(), rnd(), rnd()), B1 = P(rnd(), rnd(), rnd());
            vec3dp const A2 = P(rnd(), rnd(), rnd()), B2 = P(rnd(), rnd(), rnd());
            value_t const d = segment_distance(A1, B1, A2, B2);
            value_t sampled = 1.0e30;
            for (int i = 0; i <= 200; ++i)
                for (int j = 0; j <= 200; ++j) {
                    value_t const s = i / 200.0, t = j / 200.0;
                    sampled = std::min(
                        sampled,
                        std::hypot(A1.x + s * (B1.x - A1.x) - A2.x - t * (B2.x - A2.x),
                                   A1.y + s * (B1.y - A1.y) - A2.y - t * (B2.y - A2.y),
                                   A1.z + s * (B1.z - A1.z) - A2.z - t * (B2.z - A2.z)));
                }
            value_t const L1 = std::hypot(B1.x - A1.x, B1.y - A1.y, B1.z - A1.z);
            value_t const L2 = std::hypot(B2.x - A2.x, B2.y - A2.y, B2.z - A2.z);
            worst_below = std::max(worst_below, d - sampled);
            worst_above =
                std::max(worst_above, (sampled - d) / ((L1 + L2) / value_t(400.0)));
            auto const dl = dist3dp(wdg(A1, B1), wdg(A2, B2));
            value_t const lines = std::abs(value_t(dl.c0) / value_t(dl.c1));
            worst_line = std::max(worst_line, lines - d);
            if (d > lines + 1.0e-9) ++clamped;
        }
        fmt::println("    200 seeded pairs: the exact distance above the sampled one by "
                     "at most {:.1e}, the sampled one above it by at most {:.2f} of half "
                     "a spacing; {} pairs end on a segment's end (the lines are nearer)",
                     worst_below, worst_above, clamped);
        CHECK(worst_below < scaled_tol(1.0e-12));
        CHECK(worst_above <= 1.0);
        CHECK(worst_line < scaled_tol(1.0e-12));
        CHECK(clamped > 50); // the case the lines' distance cannot read is the common one
        fmt::println("");
    }

    TEST_CASE("PGA3dp: a convex region as its face planes")
    {
        fmt::println("PGA3dp: a convex region as its face planes");
        // the box 0.2 x 0.3 x 0.5 about (1, 2, 3)
        vec3dp const c{1.0, 2.0, 3.0, 1.0};
        auto const box = box_faces(value_t(0.2), value_t(0.3), value_t(0.5), c);
        auto P = [&](value_t x, value_t y, value_t z) {
            return vec3dp{c.x + x, c.y + y, c.z + z, 1.0};
        };
        size_t face = 99;
        // beside a face the value is the Euclidean distance, and names the face
        CHECK(convex_distance(box, P(0.35, 0.0, 0.0), &face) ==
              doctest::Approx(0.25).epsilon(scaled_tol(1.0e-14)));
        CHECK(face == 0); // +x
        CHECK(convex_distance(box, P(0.0, -0.45, 0.1), &face) ==
              doctest::Approx(0.30).epsilon(scaled_tol(1.0e-14)));
        CHECK(face == 3); // -y
        // inside it is negative: minus the depth below the nearest face
        CHECK(convex_distance(box, P(0.0, 0.0, 0.0)) ==
              doctest::Approx(-0.1).epsilon(scaled_tol(1.0e-14)));
        CHECK(convex_distance(box, P(0.0, 0.0, 0.2)) ==
              doctest::Approx(-0.05).epsilon(scaled_tol(1.0e-14)));
        // beside an edge it is the larger face distance, below the Euclidean one
        value_t const edge = convex_distance(box, P(0.1 + 0.03, 0.15 + 0.04, 0.0));
        CHECK(edge == doctest::Approx(0.04).epsilon(scaled_tol(1.0e-13)));
        CHECK(edge < std::hypot(0.03, 0.04));
        // a centre of any weight, and no faces at all
        auto const box2 = box_faces(value_t(0.2), value_t(0.3), value_t(0.5),
                                    vec3dp{2.0, 4.0, 6.0, 2.0});
        for (size_t i = 0; i < 6; ++i)
            CHECK(box2[i] == box[i]);
        CHECK(convex_distance(std::vector<trivec3dp>{}, P(0, 0, 0)) ==
              -std::numeric_limits<value_t>::infinity());

        // THE SEGMENT FORM against the point form at 2001 points of the segment
        unsigned long long state = 0x9E3779B97F4A7C15ULL;
        auto rnd = [&]() {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            return 2.0 * value_t(state % 1000003ULL) / 1000002.0 - 1.0;
        };
        value_t worst_below = 0.0, worst_above = 0.0, worst_t = 0.0;
        int inside = 0, outside = 0;
        for (int k = 0; k < 300; ++k) {
            vec3dp const A = P(0.6 * rnd(), 0.6 * rnd(), 0.6 * rnd());
            vec3dp const B = P(0.6 * rnd(), 0.6 * rnd(), 0.6 * rnd());
            value_t t_min = -1.0;
            size_t f_min = 99;
            value_t const d = convex_distance(box, A, B, &t_min, &f_min);
            value_t sampled = 1.0e30;
            for (int i = 0; i <= 2000; ++i) {
                value_t const t = i / 2000.0;
                vec3dp const X{A.x + t * (B.x - A.x), A.y + t * (B.y - A.y),
                               A.z + t * (B.z - A.z), 1.0};
                sampled = std::min(sampled, convex_distance(box, X));
            }
            // the value is attained at the reported place, on the reported face
            vec3dp const X{A.x + t_min * (B.x - A.x), A.y + t_min * (B.y - A.y),
                           A.z + t_min * (B.z - A.z), 1.0};
            worst_t = std::max(worst_t, std::abs(convex_distance(box, X) - d));
            worst_t = std::max(worst_t, std::abs(value_t(wdg(X, box[f_min])) - d));
            CHECK(t_min >= 0.0);
            CHECK(t_min <= 1.0);
            value_t const len = std::hypot(B.x - A.x, B.y - A.y, B.z - A.z);
            worst_below = std::max(worst_below, d - sampled);
            worst_above = std::max(worst_above, (sampled - d) / (len / value_t(2000.0)));
            (d < 0.0 ? inside : outside)++;
        }
        fmt::println("    300 seeded segments ({} through the box, {} past it): the "
                     "exact least above the sampled one by at most {:.1e}, the sampled "
                     "one above it by at most {:.2f} of a spacing; attained where "
                     "reported to {:.1e}",
                     inside, outside, worst_below, worst_above, worst_t);
        CHECK(worst_below < scaled_tol(1.0e-13));
        CHECK(worst_above <= 1.0);
        CHECK(worst_t < scaled_tol(1.0e-13));
        CHECK(inside > 30);
        CHECK(outside > 30);

        // A FACE IS CARRIED BY A MOTOR: the box moved by M reads a moved point as the
        // box at rest reads the point
        auto const M = get_motor(
            unitize(wdg(vec3dp{0.3, -0.2, 0.1, 1.0}, vec3dp{0.5, 0.4, 1.0, 1.0})),
            value_t(0.7), value_t(0.25));
        std::vector<trivec3dp> moved;
        for (auto const& f : box)
            moved.push_back(move3dp(f, M));
        vec3dp const Q = P(0.4, -0.1, 0.3);
        CHECK(convex_distance(moved, move3dp(Q, M)) ==
              doctest::Approx(convex_distance(box, Q)).epsilon(scaled_tol(1.0e-13)));
        // ...and a face through three points: its normal on the side from which they
        // run counter-clockwise (the right-hand rule), here the box's top
        trivec3dp const top =
            unitize(wdg(wdg(P(0, 0, 0.25), P(1, 0, 0.25)), P(0, 1, 0.25)));
        CHECK(is_close(top, box[4]));
        CHECK(is_close(unitize(wdg(wdg(P(0, 0, 0.25), P(0, 1, 0.25)), P(1, 0, 0.25))),
                       trivec3dp(-box[4])));
        fmt::println("");
    }

    TEST_CASE("PGA3dp: the roles of the basis bivectors")
    {
        fmt::println("PGA3dp: the roles of the basis bivectors");

        // Every statement of ga_docu.pdf, "The roles of a bivector in PGA3DP". A weight
        // element (e41) is an axis through the origin and a bulk element (e23) the line
        // at infinity of the planes perpendicular to it; the same two objects generate a
        // rotation and a translation, are the twists of both, and are a force line and a
        // couple. Checked for the x, y and z pairs alike.

        auto const pt = [](value_t x, value_t y, value_t z) {
            return vec3dp{x, y, z, 1.0};
        };

        struct axis_case {
            bivec3dp line;     // weight element: the axis through the origin
            bivec3dp ideal;    // bulk element: the line at infinity of the planes x_i = c
            bivec3dp join;     // the same ideal line as the join of two ideal points
            vec3dp dir;        // the axis direction, an ideal point
            vec3dp p;          // a point at unit distance from the axis
            vec3dp p_turned;   // p after a right-handed quarter turn about the axis
            bivec3dp torque_p; // the moment of the unit force on the axis about p
            bivec3d mom;       // the torque about the axis as an ega3d bivector
        };
        std::vector<axis_case> const axes{
            {e41_3dp, e23_3dp, wdg(e2_3dp, e3_3dp), e1_3dp, pt(0, 1, 0), pt(0, 0, 1),
             e12_3dp, bivec3d{1.0, 0.0, 0.0}},
            {e42_3dp, e31_3dp, wdg(e3_3dp, e1_3dp), e2_3dp, pt(0, 0, 1), pt(1, 0, 0),
             e23_3dp, bivec3d{0.0, 1.0, 0.0}},
            {e43_3dp, e12_3dp, wdg(e1_3dp, e2_3dp), e3_3dp, pt(1, 0, 0), pt(0, 1, 0),
             e31_3dp, bivec3d{0.0, 0.0, 1.0}}};

        value_t const quarter = pi / 2;
        value_t const t = 2.0;       // a translation distance
        value_t const advance = 3.0; // the advance of a screw

        for (auto const& c : axes) {
            INFO("axis direction ", c.dir);
            // the plane x_i = 5: dot(n, p) + offset == 0 on it
            trivec3dp const plane5{c.dir.x, c.dir.y, c.dir.z, -5.0};

            // algebra: weight against bulk, the squares, the duals
            CHECK(value_t(weight_nrm(c.line)) == 1.0);
            CHECK(value_t(bulk_nrm(c.line)) == 0.0);
            CHECK(value_t(weight_nrm(c.ideal)) == 0.0);
            CHECK(value_t(bulk_nrm(c.ideal)) == 1.0);
            CHECK(c.line * c.line == mvec3dp_e{});
            CHECK(rgpr(c.line, c.line) == mvec3dp_e{pscalar3dp{-1.0}});
            CHECK(c.ideal * c.ideal == mvec3dp_e{scalar3dp{-1.0}});
            CHECK(rgpr(c.ideal, c.ideal) == mvec3dp_e{});
            CHECK(r_weight_dual(c.line) == -c.ideal);
            CHECK(r_bulk_dual(c.ideal) == -c.line);

            // geometry: the axis through the origin, the line at infinity
            CHECK(wdg(O_3dp, O_3dp + c.dir) == c.line);
            CHECK(att(c.line) == c.dir);
            CHECK(is_close(unitize(rwdg(c.line, plane5)), vec3dp(O_3dp + 5.0 * c.dir)));
            CHECK(dist3dp(O_3dp, c.line).c0 == 0.0); // through the origin
            CHECK(c.ideal == c.join);
            CHECK(rwdg(c.ideal, plane5) == vec3dp{}); // lies in every plane x_i = c
            CHECK(att(plane5) == c.ideal);            // and is their attitude
            CHECK(dist3dp(O_3dp, c.ideal).c1 == 0.0); // zero weight: infinitely far

            // motion: a rotation and a translation, and both as twists
            auto const R = rexp(0.5 * quarter * c.line);
            CHECK(is_close(R, mvec3dp_e{std::sin(quarter / 2) * c.line,
                                        pscalar3dp{std::cos(quarter / 2)}}));
            CHECK(is_close(unitize(move3dp(c.p, R)), c.p_turned));
            CHECK(is_close(unitize(move3dp(vec3dp(c.p + 3.0 * c.dir), R)),
                           vec3dp(c.p_turned + 3.0 * c.dir)));
            auto const T = rexp(0.5 * t * c.ideal);
            CHECK(is_close(T, mvec3dp_e{0.5 * t * c.ideal, pscalar3dp{1.0}}));
            CHECK(is_close(T, get_motor(vec3dp(t * c.dir))));
            // ... which carries the plane x_i = 0 into the plane x_i = t
            CHECK(is_close(move3dp(trivec3dp{c.dir.x, c.dir.y, c.dir.z, 0.0}, T),
                           trivec3dp{c.dir.x, c.dir.y, c.dir.z, -t}));
            CHECK(is_close(unitize(move3dp(O_3dp, T)), vec3dp(O_3dp + t * c.dir)));
            CHECK(is_close(unitize(move3dp(pt(0, 1, 1), T)),
                           vec3dp(pt(0, 1, 1) + t * c.dir)));
            // as twists: a unit angular velocity about the axis ...
            CHECK(rcmt(c.line, c.p) == vec3dp(c.p_turned - O_3dp));
            CHECK(rcmt(c.line, vec3dp(c.p + 3.0 * c.dir)) == vec3dp(c.p_turned - O_3dp));
            // ... and the same velocity along it at every point
            for (auto const& X : {O_3dp, pt(0, 3, 4), pt(7, -1, 2)}) {
                CHECK(rcmt(c.ideal, X) == c.dir);
            }
            // the screw: a quarter turn about the axis plus an advance along it, the
            // generator theta/2 l - delta/2 r_weight_dual(l) of the screw motion
            bivec3dp const S =
                0.5 * quarter * c.line - 0.5 * advance * r_weight_dual(c.line);
            CHECK(S == 0.5 * quarter * c.line + 0.5 * advance * c.ideal);
            CHECK(is_close(unitize(move3dp(c.p, rexp(S))),
                           vec3dp(c.p_turned + advance * c.dir)));
            // its path is the helix drawn in the figure: a quarter turn at the rate u,
            // the advance at the rate u
            vec3dp const jdir = c.p - O_3dp, kdir = c.p_turned - O_3dp;
            for (value_t u : {0.25, 0.5, 0.75}) {
                vec3dp const on_helix = O_3dp + advance * u * c.dir +
                                        std::cos(u * quarter) * jdir +
                                        std::sin(u * quarter) * kdir;
                CHECK(is_close(unitize(move3dp(c.p, rexp(u * S))), on_helix));
            }

            // mechanics: the force line of a unit force on the axis, a unit couple
            CHECK(wdg(O_3dp, c.dir) == c.line);
            CHECK(moment_about(c.p, c.line) == c.torque_p);
            // ... and about the point p_turned, the oriented area (Q - R) ^ f with Q = O
            CHECK(moment_about(c.p_turned, c.line) ==
                  bivec3dp(wdg(vec3dp(-kdir), c.dir)));
            CHECK(couple(c.mom) == c.ideal);
            // the couple as two opposite unit forces on parallel lines a unit apart
            CHECK(wdg(vec3dp(O_3dp + 0.5 * jdir), kdir) +
                      wdg(vec3dp(O_3dp - 0.5 * jdir + kdir), vec3dp(-kdir)) ==
                  c.ideal);
            for (auto const& X : {O_3dp, pt(0, 1, 0), pt(9, 9, 9)}) {
                CHECK(moment_about(X, c.ideal) == c.ideal); // the same about every point
            }
        }

        // the figure's moment: the unit force on the x-axis about (0, 0, 1) is -e31
        CHECK(moment_about(pt(0, 0, 1), e41_3dp) == -e31_3dp);
        // a translation leaves the ideal line e23 in place
        CHECK(move3dp(e23_3dp, rexp(0.5 * t * e23_3dp)) == e23_3dp);

        // the ideal line e23 meets the plane y = 0 in the point at infinity in z
        CHECK(rwdg(e23_3dp, trivec3dp{0.0, 1.0, 0.0, 0.0}) == vec3dp{0.0, 0.0, 1.0, 0.0});

        // a general bivector: a line when weight and bulk are perpendicular ...
        bivec3dp const L = e43_3dp + e23_3dp;
        CHECK(is_simple(L));
        CHECK(L == wdg(pt(0, 1, 0), pt(0, 1, 1))); // parallel to z through (0, 1, 0)
        auto const d = dist3dp(O_3dp, L);
        CHECK(d.c0 / d.c1 == doctest::Approx(1.0)); // bulk norm over weight norm
        // ... otherwise no line, but a screw: e41 + e23 has pitch 1 about the x-axis
        bivec3dp const H = e41_3dp + e23_3dp;
        CHECK(!is_simple(H));
        auto const sa = screw_axis(H);
        CHECK(is_congruent(sa.axis, e41_3dp));
        CHECK(sa.pitch() == doctest::Approx(1.0));
        // as a wrench: the force along the x-axis and the couple about it
        CHECK(moment_about(O_3dp, H) == e23_3dp);
        CHECK(moment_about(pt(0, 1, 0), H) == e12_3dp + e23_3dp);

        // joint screws about or along the x-axis, read back as the world screws of their
        // joints (the Jacobian columns at q = 0): revolute e41, prismatic e23, helical
        // of pitch h e41 + h e23, and a cylindrical joint carries both
        auto const body = make_cuboid_body(1.0, 0.2, 0.2, 0.2);
        value_t const h = 0.25;
        dynamic_system3dp sys;
        sys.add_frame(static_frame3dp("W"));
        size_t const w = sys.index_of("W");
        sys.add_revolute_body(static_frame3dp("R"), body, O_3dp, e1_3dp, 0.0, 0.0, w);
        sys.add_prismatic_body(static_frame3dp("P"), body, e1_3dp, 0.0, 0.0, w);
        sys.add_helical_body(static_frame3dp("H"), body, O_3dp, e1_3dp, h, 0.0, 0.0, w);
        sys.add_cylindrical_body(static_frame3dp("C"), body, O_3dp, e1_3dp, w);
        CHECK(sys.dof_coords().size() == 5); // in frame order: R, P, H, C (two screws)
        CHECK(sys.jacobian_columns(sys.index_of("R"))[0] == e41_3dp);
        CHECK(sys.jacobian_columns(sys.index_of("P"))[1] == e23_3dp);
        CHECK(sys.jacobian_columns(sys.index_of("H"))[2] == e41_3dp + h * e23_3dp);
        auto const Jc = sys.jacobian_columns(sys.index_of("C"));
        CHECK(Jc[3] == e41_3dp);
        CHECK(Jc[4] == e23_3dp);
        fmt::println("");
    }

    TEST_CASE("pga3dp: the wedge and the regressive wedge through each other")
    {
        fmt::println("pga3dp: the wedge and the regressive wedge through each other");

        // on every pair of basis blades, with either complement; the equations are in
        // ga_test_de_morgan.hpp
        auto const c = de_morgan::mismatches<mvec3dp, 4>(
            [](mvec3dp const& x) { return l_cmpl(x); },
            [](mvec3dp const& x) { return r_cmpl(x); },
            [](mvec3dp const& x, mvec3dp const& y) { return wdg(x, y); },
            [](mvec3dp const& x, mvec3dp const& y) { return rwdg(x, y); });
        de_morgan::check_identities(c, 81);

        // falsifier: the right complement on both sides has the wrong sign where the
        // result has an odd grade, on 40 of the 256 pairs
        CHECK(c.meet_one_sided == 40);
        CHECK(c.join_one_sided == 40);
    }

    TEST_CASE("pga3dp: the duals as products with the reverse")
    {
        fmt::println("pga3dp: the duals as products with the reverse");

        // on every basis blade; the equations are in ga_test_dual_products.hpp

        // the bulk dual, with the pseudoscalar
        auto const c = dual_products::mismatches<mvec3dp, 4>(
            mvec3dp(I_3dp), [](mvec3dp const& x) { return l_bulk_dual(x); },
            [](mvec3dp const& x) { return r_bulk_dual(x); },
            [](mvec3dp const& x) { return rev(x); },
            [](mvec3dp const& x, mvec3dp const& y) { return x * y; });
        dual_products::check_identities(c, 8);
        CHECK(c.no_reverse == 4);
        CHECK(c.wrong_side == 4);

        // the weight dual, with the scalar 1
        auto const w = dual_products::mismatches<mvec3dp, 4>(
            mvec3dp(one_3dp), [](mvec3dp const& x) { return l_weight_dual(x); },
            [](mvec3dp const& x) { return r_weight_dual(x); },
            [](mvec3dp const& x) { return rrev(x); },
            [](mvec3dp const& x, mvec3dp const& y) { return rgpr(x, y); });
        dual_products::check_identities(w, 8);
        CHECK(w.no_reverse == 4);
        CHECK(w.wrong_side == 4);
    }

    TEST_CASE("pga3dp: the duals link the wedge products and the dot products")
    {
        fmt::println("pga3dp: the duals link the wedge products and the dot products");

        // on every pair of basis blades; the equations are in
        // ga_test_dual_identities.hpp

        // the bulk dual, with the dot product and the pseudoscalar
        auto const c = dual_identities::mismatches<mvec3dp, 4>(
            mvec3dp(I_3dp), [](mvec3dp const& x) { return l_bulk_dual(x); },
            [](mvec3dp const& x) { return r_bulk_dual(x); },
            [](mvec3dp const& x, mvec3dp const& y) { return wdg(x, y); },
            [](mvec3dp const& x, mvec3dp const& y) { return rwdg(x, y); },
            [](mvec3dp const& x, mvec3dp const& y) { return dot(x, y); });
        dual_identities::check_identities(c, 27, 8);
        CHECK(c.left_dual == 14);
        CHECK(c.first_unequal == 19);
        CHECK(c.second_unequal == 46);

        // the weight dual, with the regressive dot product and the scalar 1
        auto const w = dual_identities::mismatches<mvec3dp, 4>(
            mvec3dp(one_3dp), [](mvec3dp const& x) { return l_weight_dual(x); },
            [](mvec3dp const& x) { return r_weight_dual(x); },
            [](mvec3dp const& x, mvec3dp const& y) { return rwdg(x, y); },
            [](mvec3dp const& x, mvec3dp const& y) { return wdg(x, y); },
            [](mvec3dp const& x, mvec3dp const& y) { return rdot(x, y); });
        dual_identities::check_identities(w, 27, 8);
        CHECK(w.left_dual == 14);
        CHECK(w.first_unequal == 19);
        CHECK(w.second_unequal == 46);
    }

    // pga3dp for the checks of ga_test_foundations.hpp: the documented basis and the
    // metric of its vectors, and the operations on the full multivector
    struct pga3dp_algebra {

        using M = mvec3dp;
        static constexpr std::size_t n = 4;
        static constexpr int det = 0;
        static constexpr std::array<std::string_view, 16> names{
            "",   "1",  "2",  "3",   "4",   "41",  "42",  "43",
            "23", "31", "12", "423", "431", "412", "321", "1234"};
        // e4 squares to zero
        static constexpr int g(int i, int j) { return (i == j && i < 3) ? 1 : 0; }

        static std::array<M, 16> constants()
        {
            return {M(one_3dp),  M(e1_3dp),   M(e2_3dp),   M(e3_3dp),
                    M(e4_3dp),   M(e41_3dp),  M(e42_3dp),  M(e43_3dp),
                    M(e23_3dp),  M(e31_3dp),  M(e12_3dp),  M(e423_3dp),
                    M(e431_3dp), M(e412_3dp), M(e321_3dp), M(I_3dp)};
        }
        static M parts()
        {
            return mvec3dp(scalar3dp(1.0), vec3dp(2.0, 3.0, 4.0, 5.0),
                           bivec3dp(6.0, 7.0, 8.0, 9.0, 10.0, 11.0),
                           trivec3dp(12.0, 13.0, 14.0, 15.0), pscalar3dp(16.0));
        }
        static auto graded()
        {
            return std::tuple(scalar3dp(3.0), vec3dp(2.0, -5.0, 7.0, 3.0),
                              bivec3dp(4.0, 3.0, -2.0, 5.0, -1.0, 6.0),
                              trivec3dp(-3.0, 2.0, 5.0, 7.0), pscalar3dp(-4.0));
        }
        static auto G() { return pga3dp_metric_view(); }
        static constexpr auto vec_g() { return pga3dp_vec_metric_view(); }
        static auto rG() { return pga3dp_rmetric_view(); }
        static M one() { return M(one_3dp); }
        static M I() { return M(I_3dp); }

        static M lc(M const& u) { return M(pga::l_cmpl(u)); }
        static M rc(M const& u) { return M(pga::r_cmpl(u)); }
        static M ld(M const& u) { return M(pga::l_bulk_dual(u)); }
        static M rd(M const& u) { return M(pga::r_bulk_dual(u)); }
        static M lwd(M const& u) { return M(pga::l_weight_dual(u)); }
        static M rwd(M const& u) { return M(pga::r_weight_dual(u)); }
        static M gi(M const& u) { return M(pga::gr_inv(u)); }
        static M rev(M const& u) { return M(pga::rev(u)); }
        static M conj(M const& u) { return M(pga::conj(u)); }
        static M rrev(M const& u) { return M(pga::rrev(u)); }
        static M bulk(M const& u) { return M(pga::bulk(u)); }
        static M weight(M const& u) { return M(pga::weight(u)); }

        static M w(M const& a, M const& b) { return M(pga::wdg(a, b)); }
        static M rw(M const& a, M const& b) { return M(pga::rwdg(a, b)); }
        static M dot(M const& a, M const& b) { return M(pga::dot(a, b)); }
        static M rdot(M const& a, M const& b) { return M(pga::rdot(a, b)); }
        static M rgp(M const& a, M const& b) { return M(pga::rgpr(a, b)); }
        static M gp(M const& a, M const& b) { return M(a * b); }
        static M lcon(M const& a, M const& b) { return M(a << b); }
        static M rcon(M const& b, M const& a) { return M(b >> a); }

        // the typed overloads, where a pair of types has one
        static constexpr auto twdg1 = [](auto const& a, auto const& b)
            requires requires { pga::twdg1(a, b); }
        { return M(pga::twdg1(a, b)); };
        static constexpr auto rtwdg1 = [](auto const& a, auto const& b)
            requires requires { pga::rtwdg1(a, b); }
        { return M(pga::rtwdg1(a, b)); };
        static constexpr auto project = [](auto const& a, auto const& b) {
            return pga::project_onto(a, b);
        };
        static constexpr auto reject = [](auto const& a, auto const& b) {
            return pga::reject_from(a, b);
        };
    };

    TEST_CASE("pga3dp: the basis blades, their order and their squares")
    {
        fmt::println("pga3dp: the basis blades, their order and their squares");

        foundations::check_basis<pga3dp_algebra>(0);
    }

    TEST_CASE("pga3dp: the complements on every basis blade")
    {
        fmt::println("pga3dp: the complements on every basis blade");

        foundations::check_complements<pga3dp_algebra>();
    }

    TEST_CASE("pga3dp: the extended metric is built from the vectors' metric")
    {
        fmt::println("pga3dp: the extended metric is built from the vectors' metric");

        foundations::check_metric<pga3dp_algebra>();
    }

    TEST_CASE("pga3dp: a dual is the complement of the metric's image")
    {
        fmt::println("pga3dp: a dual is the complement of the metric's image");

        foundations::check_duals<pga3dp_algebra>();
    }

    TEST_CASE("pga3dp: the reverses on every basis blade")
    {
        fmt::println("pga3dp: the reverses on every basis blade");

        foundations::check_reverses<pga3dp_algebra>();
    }

    TEST_CASE("pga3dp: the products on every pair of basis blades")
    {
        fmt::println("pga3dp: the products on every pair of basis blades");

        foundations::check_products<pga3dp_algebra>();
        foundations::check_contractions<pga3dp_algebra>();
    }

    TEST_CASE("pga3dp: the transwedge products of every order")
    {
        fmt::println("pga3dp: the transwedge products of every order");

        foundations::check_transwedge<pga3dp_algebra>();
    }

    TEST_CASE("pga3dp: points, lines, planes and the horizon")
    {
        fmt::println("pga3dp: points, lines, planes and the horizon");

        // the line through P = (1, 0, 2) and Q = (2, 1, 3): its weight is the direction,
        // its bulk p ^ l_v for every point p of the line
        auto const P = vec3dp(1.0, 0.0, 2.0, 1.0);
        auto const Q = vec3dp(2.0, 1.0, 3.0, 1.0);
        auto const L = join(P, Q);
        CHECK(L == bivec3dp(1.0, 1.0, 1.0, -2.0, 1.0, 1.0));
        CHECK(is_simple(L));
        auto const l_v = to_vec3d(L);
        CHECK(l_v == vec3d(1.0, 1.0, 1.0));
        for (value_t const s : {value_t(0.0), value_t(1.0), value_t(-2.0)}) {
            vec3d const p = vec3d(1.0, 0.0, 2.0) + s * l_v;
            CHECK(hd::ga::ega::wdg(p, l_v) == to_bivec3d(L));
            CHECK(wdg(vec3dp(p, 1.0), L) == trivec3dp{});
        }
        CHECK(line3d(l_v, to_bivec3d(L)) == L);
        CHECK(value_t(bulk_nrm(L)) == doctest::Approx(std::sqrt(6.0)));
        // a direction outside the plane of the moment makes no line
        CHECK(!is_simple(bivec3dp(1.0, 1.0, 1.0, 1.0, 1.0, 1.0)));

        // the plane z = 2: from three points, and from a point and two directions
        auto const T = join(join(vec3dp(0.0, 0.0, 2.0, 1.0), vec3dp(1.0, 0.0, 2.0, 1.0)),
                            vec3dp(0.0, 1.0, 2.0, 1.0));
        auto const P0 = vec3dp(0.0, 0.0, 2.0, 1.0);
        CHECK(T == e412_3dp - 2.0 * e321_3dp);
        CHECK(plane3d(point3d(0.0, 0.0, 2.0), point3d(1.0, 0.0, 2.0),
                      point3d(0.0, 1.0, 2.0)) == T);
        CHECK(wdg(wdg(P0, e1_3dp), e2_3dp) == T);
        // moved by x = e3 it is the plane z = 3
        CHECK(wdg(wdg(P0 + e3_3dp, e1_3dp), e2_3dp) == e412_3dp - 3.0 * e321_3dp);
        CHECK(wdg(wdg(P0, e1_3dp), e2_3dp) + wdg(wdg(e3_3dp, e1_3dp), e2_3dp) ==
              e412_3dp - 3.0 * e321_3dp);
        // the normal and back: the left weight dual, and the right bulk dual for the
        // parallel plane through the origin
        CHECK(l_weight_dual(T) == e3_3dp);
        CHECK(r_bulk_dual(e3_3dp) == e412_3dp);
        CHECK(att(T) == e12_3dp);

        // a plane in general position: n . p + t_w = 0 on it, its attitude and normal
        auto const plane = trivec3dp(2.0, -1.0, 3.0, 5.0);
        CHECK(att(plane) == 2.0 * e23_3dp - e31_3dp + 3.0 * e12_3dp);
        CHECK(l_weight_dual(plane) == vec3dp(2.0, -1.0, 3.0, 0.0));
        CHECK(r_bulk_dual(vec3dp(2.0, -1.0, 3.0, 0.0)) == trivec3dp(2.0, -1.0, 3.0, 0.0));
        auto const X = vec3dp(1.0, 4.0, -2.0, 1.0);
        CHECK(wdg(X, plane) == (2.0 - 4.0 - 6.0 + 5.0) * I_3dp);
        CHECK(wdg(vec3dp(1.0, 4.0, -1.0, 1.0), plane) == pscalar3dp(0.0));

        // the horizon is the complement of the origin, which has no bulk dual
        CHECK(H_3dp == e321_3dp);
        CHECK(H_3dp == r_cmpl(e4_3dp));
        CHECK(wdg(O_3dp, H_3dp) == I_3dp);
        CHECK(r_bulk_dual(e4_3dp) == trivec3dp{});
        CHECK(r_weight_dual(e4_3dp) == e321_3dp);
    }

    TEST_CASE("pga3dp: the geometric norm is the bulk and the weight norm")
    {
        fmt::println("pga3dp: the geometric norm is the bulk and the weight norm");

        // sqrt(u . u) as a scalar and the root of the regressive dot product as a
        // pseudoscalar; their ratio is the distance from the origin
        auto const check = [](auto const& u, value_t distance) {
            value_t const b = std::sqrt(value_t(dot(u, u)));
            value_t const w = std::sqrt(value_t(rdot(u, u)));
            CHECK(geom_nrm(u) == dualnum3dp(b, w));
            CHECK(value_t(bulk_nrm(u)) == doctest::Approx(b));
            CHECK(value_t(weight_nrm(u)) == doctest::Approx(w));
            CHECK(b / w == doctest::Approx(distance));
        };
        check(vec3dp(1.0, 2.0, -2.0, 2.0), value_t(1.5));
        check(bivec3dp(1.0, 1.0, 1.0, -2.0, 1.0, 1.0), std::sqrt(value_t(2.0)));
        check(trivec3dp(0.0, 0.0, 1.0, -2.0), value_t(2.0));
    }

    TEST_CASE("pga3dp: the projections in the forms of the documentation")
    {
        fmt::println("pga3dp: the projections in the forms of the documentation");

        using A = pga3dp_algebra;
        // the point (3, 1, 3) onto the plane x + 2z = 4, step by step
        auto const a = vec3dp(3.0, 1.0, 3.0, 1.0);
        auto const b = trivec3dp(2.0, 0.0, 4.0, -8.0);
        CHECK(r_weight_dual(b) == vec3dp(-2.0, 0.0, -4.0, 0.0));
        CHECK(l_weight_dual(b) == vec3dp(2.0, 0.0, 4.0, 0.0));
        CHECK(rwdg(b, wdg(a, r_weight_dual(b))) == 20.0 * vec3dp(2.0, 1.0, 1.0, 1.0));
        CHECK(weight_nrm_sq(b) == 20.0);
        CHECK(project_onto(a, b) == vec3dp(2.0, 1.0, 1.0, 1.0));
        CHECK(ortho_proj3dp(a, b) == project_onto(a, b));

        auto const L = bivec3dp(1.0, 1.0, 1.0, -2.0, 1.0, 1.0);
        foundations::check_projection<A>(a, vec3dp(2.0, -1.0, 3.0, 1.0));
        foundations::check_projection<A>(a, L);
        foundations::check_projection<A>(a, b);
        foundations::check_projection<A>(L, b);
    }

    TEST_CASE("pga3dp: the constructions with one product expression")
    {
        fmt::println("pga3dp: the constructions with one product expression");

        auto const P = vec3dp(1.0, 0.0, 2.0, 1.0);
        auto const Q = vec3dp(2.0, 1.0, 3.0, 1.0);
        auto const R = vec3dp(0.0, 3.0, 1.0, 1.0);
        auto const l = join(P, Q);
        auto const T = trivec3dp(2.0, 0.0, 4.0, -8.0);  // x + 2z = 4
        auto const T2 = trivec3dp(1.0, 3.0, -1.0, 2.0); // x + 3y - z = -2
        auto const zero_point = vec3dp{};
        auto const zero_line = bivec3dp{};
        auto const zero_plane = trivec3dp{};
        auto const none = pscalar3dp(0.0);

        // the line through two points; zero for one point twice
        CHECK(wdg(P, l) == zero_plane);
        CHECK(wdg(Q, l) == zero_plane);
        CHECK(l != zero_line);
        CHECK(join(P, P) == zero_line);

        // the plane through three points, and through a line and a point; zero for a
        // third point on the line
        auto const PQR = join(join(P, Q), R);
        CHECK(PQR == join(l, R));
        CHECK(PQR != zero_plane);
        CHECK(wdg(P, PQR) == none);
        CHECK(wdg(Q, PQR) == none);
        CHECK(wdg(R, PQR) == none);
        CHECK(join(l, 2.0 * P - Q) == zero_plane);

        // the line where two planes meet; ideal for parallel planes, zero for one plane
        // twice
        auto const m = meet(T, T2);
        CHECK(is_simple(m));
        CHECK(weight_nrm_sq(m) > 1.0);
        CHECK(rwdg(m, T) == zero_point);
        CHECK(rwdg(m, T2) == zero_point);
        auto const parallel = meet(T, trivec3dp(2.0, 0.0, 4.0, 1.0));
        CHECK(weight_nrm_sq(parallel) == 0.0);
        CHECK(parallel != zero_line);
        CHECK(meet(T, T) == zero_line);

        // the point where a plane and a line meet; ideal for a line parallel to the
        // plane, zero for a line in it
        auto const X = meet(T2, l);
        CHECK(X.w != 0.0);
        CHECK(wdg(X, l) == zero_plane);
        CHECK(wdg(X, T2) == none);
        auto const along = vec3dp(0.0, 1.0, 0.0, 0.0); // a direction of T
        auto const beside = meet(T, wdg(P, along));
        CHECK(beside.w == 0.0);
        CHECK(beside != zero_point);
        CHECK(meet(T, wdg(vec3dp(4.0, 0.0, 0.0, 1.0), along)) == zero_point);

        // two lines of one plane meet in a point found with any point off the plane;
        // their meet itself is a scalar, zero exactly for coplanar lines
        auto const l1 = join(P, Q);
        auto const l2 = join(P, vec3dp(1.0, 5.0, 2.0, 1.0));
        auto const crossing = meet(l1, join(l2, R + vec3dp(5.0, 0.0, 0.0, 0.0)));
        CHECK(crossing.w != 0.0);
        CHECK(is_close(unitize(crossing), P));
        CHECK(value_t(rwdg(l1, l2)) == 0.0);
        CHECK(value_t(rwdg(l1, join(R, vec3dp(4.0, 4.0, 1.0, 1.0)))) != 0.0);

        // the line through a point perpendicular to a plane: it contains the point, and
        // its direction is the plane's normal
        auto const across = r_weight_expand3dp(P, T);
        CHECK(across == wdg(P, r_weight_dual(T)));
        CHECK(wdg(P, across) == zero_plane);
        CHECK(hd::ga::ega::is_congruent(to_vec3d(across), to_vec3d(T)));

        // the plane through a point perpendicular to a line
        auto const wall = r_weight_expand3dp(P, m);
        CHECK(wall == wdg(P, r_weight_dual(m)));
        CHECK(wdg(P, wall) == none);
        CHECK(hd::ga::ega::is_congruent(to_vec3d(wall), to_vec3d(m)));

        // the plane containing a line perpendicular to a plane; zero for a line along
        // the normal
        auto const upright = r_weight_expand3dp(l, T);
        CHECK(upright == wdg(l, r_weight_dual(T)));
        CHECK(rwdg(upright, l) == zero_point);
        CHECK(upright != zero_plane);
        CHECK(value_t(hd::ga::ega::dot(to_vec3d(upright), to_vec3d(T))) == 0.0);
        CHECK(r_weight_expand3dp(across, T) == zero_plane);
    }

    TEST_CASE("pga3dp: the common perpendicular of two lines")
    {
        fmt::println("pga3dp: the common perpendicular of two lines");

        // Two half turns about unit lines l1 and l2 compose to a screw about their common
        // perpendicular n, by twice the angle alpha and twice the distance d between
        // them:
        //
        //     rgpr(l2, rrev(l1)) == get_motor(n, 2 * alpha, 2 * d)
        //
        // so rcmt(l1, l2) = sin(alpha) * n - d * cos(alpha) * r_weight_dual(n), a line
        // only for d == 0 or alpha == 90 deg. n, alpha and d come from classical vector
        // algebra here: the normal equations of the closest points, no PGA product in
        // them.

        using hd::ga::ega::dot;
        using hd::ga::ega::normalize;
        value_t const tol = 64.0 * eps_congruent;

        auto const cross = [](vec3d const& a, vec3d const& b) {
            return vec3d{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z,
                         a.x * b.y - a.y * b.x};
        };
        auto const line = [](vec3d const& q, vec3d const& u) {
            return wdg(vec3dp(q, 1.0), vec3dp(u, 0.0));
        };
        // the half turn of a point about the line through q along the unit vector u
        auto const half_turn = [](vec3d const& x, vec3d const& q, vec3d const& u) {
            return vec3d{2.0 * (q + value_t(dot(x - q, u)) * u) - x};
        };

        struct pair_of_lines {
            vec3d q1, u1, q2, u2; // a point on each line and its direction
            bool is_line;         // is rcmt(l1, l2) a line?
        };
        std::array<pair_of_lines, 6> const pairs{{
            // general position: an acute angle, an obtuse one, and l2 below l1 along n
            {{1.0, 0.5, -0.3},
             {1.0, 1.0, 0.7},
             {-1.0, 2.0, 0.7},
             {1.3, -0.4, 1.2},
             false},
            {{1.0, 0.5, -0.3},
             {1.0, 1.0, 0.7},
             {-1.0, 2.0, 0.7},
             {-1.3, 0.4, -1.2},
             false},
            {{0.2, -1.0, 2.0}, {0.3, 1.0, 0.1}, {0.7, 0.4, -1.0}, {1.0, 0.8, 0.2}, false},
            // the lines of the documentation's figure: 45 deg and 0.5 apart
            {{1.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 0.0, 0.5}, {1.0, 1.0, 0.0}, false},
            // perpendicular, and intersecting in q1
            {{1.0, 0.5, -0.3}, {2.0, 1.0, -1.0}, {0.0, 2.0, 1.0}, {1.0, 0.0, 2.0}, true},
            {{1.0, 0.5, -0.3}, {1.0, 1.0, 0.7}, {1.0, 0.5, -0.3}, {1.3, -0.4, 1.2}, true},
        }};

        for (auto const& c : pairs) {
            vec3d const u1 = normalize(c.u1);
            vec3d const u2 = normalize(c.u2);
            vec3d const u1xu2 = cross(u1, u2);
            vec3d const un = normalize(u1xu2);
            value_t const cos_a = value_t(dot(u1, u2));
            value_t const sin_a = value_t(dot(u1xu2, un));
            value_t const alpha = std::atan2(sin_a, cos_a);
            vec3d const q12 = c.q2 - c.q1;
            value_t const d = value_t(dot(q12, un)); // signed, from l1 to l2 along n

            // the closest points of the two lines
            value_t const b1 = value_t(dot(q12, u1)), b2 = value_t(dot(q12, u2));
            vec3d const f1 = c.q1 + ((b1 - cos_a * b2) / (sin_a * sin_a)) * u1;
            vec3d const f2 = c.q2 + ((cos_a * b1 - b2) / (sin_a * sin_a)) * u2;
            REQUIRE(std::abs(value_t(dot(f2 - f1, u1))) < tol);
            REQUIRE(std::abs(value_t(dot(f2 - f1, u2))) < tol);

            auto const l1 = line(c.q1, u1);
            auto const l2 = line(c.q2, u2);
            auto const n = line(f1, un);

            // the product of the two lines, part by part
            auto const B = rcmt(l1, l2);
            CHECK(is_close(B, sin_a * n - d * cos_a * r_weight_dual(n), tol));
            CHECK(is_simple(B) == c.is_line);
            CHECK(is_congruent(B, n, tol) == c.is_line);
            CHECK(std::abs(value_t(rwdg(l1, l2)) - d * sin_a) < tol);
            CHECK(std::abs(value_t(rdot(l1, l2)) - cos_a) < tol);
            CHECK(is_close(screw_axis(B).axis, n, tol));

            // the two half turns are the screw about n, and move a point like them
            auto const M = rgpr(l2, rrev(l1));
            CHECK(is_close(M, get_motor(n, 2.0 * alpha, 2.0 * d), tol));
            auto const x = vec3d{0.4, -1.2, 0.9};
            CHECK(is_close(unitize(move3dp(vec3dp(x, 1.0), M)),
                           vec3dp(half_turn(half_turn(x, c.q1, u1), c.q2, u2), 1.0),
                           tol));

            // each of them reverses n
            CHECK(is_close(move3dp(n, mvec3dp_e(l1)), -n, tol));
            CHECK(is_close(move3dp(n, mvec3dp_e(l2)), -n, tol));

            // the motor by half the angle and half the distance carries l1 onto l2
            auto const M12 = get_motor_from_lines(l1, l2);
            CHECK(is_close(M12, get_motor(n, alpha, d), tol));
            CHECK(is_close(move3dp(l1, M12), l2, tol));
            // without the reverse the product is -M: the same motion, but its root
            // carries l1 onto l2 with the direction reversed
            CHECK(is_close(rgpr(l2, l1), -M, tol));
            CHECK(is_close(move3dp(l1, rsqrt(rgpr(l2, l1))), -l2, tol));

            // n as the meet of two planes, directed along the attitude of rcmt(l1, l2),
            // and the points in which it meets the two lines
            auto const dir = att(B);
            CHECK(is_close(unitize(meet(join(l2, dir), join(l1, dir))), n, tol));
            CHECK(is_close(unitize(meet(l1, join(l2, dir))), vec3dp(f1, 1.0), tol));
            CHECK(is_close(unitize(meet(l2, join(l1, dir))), vec3dp(f2, 1.0), tol));
        }

        // parallel lines, l2 = l1 moved by 3 along e2: rcmt(l1, l2) is a line at
        // infinity, the construction is zero, and the two half turns are a translation by
        // twice the distance
        auto const l1 = x_axis_3dp;
        auto const l2 = line({0.0, 3.0, 0.0}, {1.0, 0.0, 0.0});
        auto const B = rcmt(l1, l2);
        CHECK(B == bivec3dp(0.0, 0.0, 0.0, 0.0, 3.0, 0.0));
        CHECK(att(B) == vec3dp{});
        CHECK(meet(join(l2, att(B)), join(l1, att(B))) == bivec3dp{});
        CHECK(rgpr(l2, rrev(l1)) == get_motor(vec3dp(0.0, 6.0, 0.0, 0.0)));
    }

} // PGA 3DP Tests

// | ⟑ | U+27D1 | (direct Unicode) | Geometric product |
// | ⟇ | U+27C7 | (direct Unicode) | Regressive geometric product |
