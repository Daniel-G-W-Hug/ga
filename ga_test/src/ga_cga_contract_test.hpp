// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <vector>

#include "doctest/doctest.h"

#include "ga/ga_cga.hpp"

#include "ga_test_arith_check.hpp"
#include "ga_test_op_count.hpp"
#include "ga_test_sandwich_forms.hpp"
#include "ga_test_tolerance.hpp" // scaled_tol, per_precision, value_t_is_double
#include "ga_test_transwedge.hpp"

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::cga; // use specific operations of CGA (Conformal Algebra)

/////////////////////////////////////////////////////////////////////////////////////////
// CGA contracts: the arithmetic of every value type, the multivector constructors from
// parts, the four-part round/flat split, and the operations of ga_cga{2,3}dc_ops*.hpp
// that the topical tests did not reach -- each pinned against a documented identity or
// an independently known answer
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("CGA contracts")
{
    // the four parts of a CGA object partition its coefficients: they sum to the object,
    // their norms are the plain norms of the parts, and the conformal conjugate is the
    // documented signed sum  cconj(u) = rb + rw - fb - fw
    auto const check_split = [](auto const& u) {
        auto const rb = round_bulk(u);
        auto const rw = round_weight(u);
        auto const fb = flat_bulk(u);
        auto const fw = flat_weight(u);
        CHECK(rb + rw + fb + fw == u);
        CHECK(cconj(u) == rb + rw - fb - fw);
        CHECK(cconj(cconj(u)) == u);
        using hd::ga::detail::coeff_sq;
        CHECK(round_bulk_nrm_sq(u) == doctest::Approx(coeff_sq(rb)));
        CHECK(round_weight_nrm_sq(u) == doctest::Approx(coeff_sq(rw)));
        CHECK(flat_bulk_nrm_sq(u) == doctest::Approx(coeff_sq(fb)));
        CHECK(flat_weight_nrm_sq(u) == doctest::Approx(coeff_sq(fw)));
        CHECK(coeff_sq(u) ==
              doctest::Approx(coeff_sq(rb) + coeff_sq(rw) + coeff_sq(fb) + coeff_sq(fw)));
        CHECK(round_bulk_nrm(u) == doctest::Approx(std::sqrt(round_bulk_nrm_sq(u))));
        CHECK(round_weight_nrm(u) == doctest::Approx(std::sqrt(round_weight_nrm_sq(u))));
        CHECK(flat_bulk_nrm(u) == doctest::Approx(std::sqrt(flat_bulk_nrm_sq(u))));
        CHECK(flat_weight_nrm(u) == doctest::Approx(std::sqrt(flat_weight_nrm_sq(u))));
        CHECK(center_nrm(u) == doctest::Approx(std::sqrt(center_nrm_sq(u))));
    };

    TEST_CASE("cga2dc / cga3dc: arithmetic contract of every value type")
    {
        arith_check::check<scalar2dc>("scalar2dc");
        arith_check::check<vec2dc>("vec2dc");
        arith_check::check<bivec2dc>("bivec2dc");
        arith_check::check<trivec2dc>("trivec2dc");
        arith_check::check<pscalar2dc>("pscalar2dc");
        arith_check::check<mvec2dc_e>("mvec2dc_e");
        arith_check::check<mvec2dc_u>("mvec2dc_u");
        arith_check::check<mvec2dc>("mvec2dc");

        arith_check::check<scalar3dc>("scalar3dc");
        arith_check::check<vec3dc>("vec3dc");
        arith_check::check<bivec3dc>("bivec3dc");
        arith_check::check<trivec3dc>("trivec3dc");
        arith_check::check<quadvec3dc>("quadvec3dc");
        arith_check::check<pscalar3dc>("pscalar3dc");
        arith_check::check<mvec3dc_e>("mvec3dc_e");
        arith_check::check<mvec3dc_u>("mvec3dc_u");
        arith_check::check<mvec3dc>("mvec3dc");
    }

    TEST_CASE("cga2dc / cga3dc: a multivector built from parts is the sum of the parts")
    {
        vec2dc const v2(1.0, -2.0, 0.5, 3.0);
        bivec2dc const b2(1.0, 2.0, 3.0, 4.0, 5.0, 6.0);
        trivec2dc const t2(2.0, -1.0, 0.5, 4.0);
        CHECK(mvec2dc_u(v2) + mvec2dc_u(t2) == mvec2dc_u(v2, t2));
        CHECK(mvec2dc(scalar2dc(2.0), b2, pscalar2dc(-1.0)) ==
              mvec2dc(scalar2dc(2.0)) + mvec2dc(b2) + mvec2dc(pscalar2dc(-1.0)));

        vec3dc const v(1.0, -2.0, 0.5, 3.0, -1.5);
        bivec3dc const b(1, 2, 3, 4, 5, 6, 7, 8, 9, 10);
        trivec3dc const t(-1, 2, -3, 4, -5, 6, -7, 8, -9, 10);
        quadvec3dc const q(0.5, 1.5, -2.5, 3.5, 4.5);
        scalar3dc const s(2.0);
        pscalar3dc const ps(-0.75);

        CHECK(mvec3dc_u(v) + mvec3dc_u(t) == mvec3dc_u(v, t));
        CHECK(mvec3dc_u(t) + mvec3dc_u(ps) == mvec3dc_u(t, ps));
        CHECK(mvec3dc_u(v) + mvec3dc_u(ps) == mvec3dc_u(v, ps));
        CHECK(mvec3dc_u(v, t) + mvec3dc_u(ps) == mvec3dc_u(v, ps) + mvec3dc_u(t));
        CHECK(mvec3dc_e(b) + mvec3dc_e(q) == mvec3dc_e(b, q));
        CHECK(mvec3dc_e(s) + mvec3dc_e(q) == mvec3dc_e(s, q));
        CHECK(mvec3dc(s, b, q) == mvec3dc(s) + mvec3dc(b) + mvec3dc(q));
        CHECK(mvec3dc(v, t, ps) == mvec3dc(v) + mvec3dc(t) + mvec3dc(ps));
    }

    TEST_CASE("cga2dc / cga3dc: the round/flat split of every graded type")
    {
        check_split(vec2dc(1.0, -2.0, 0.5, 3.0));
        check_split(bivec2dc(1.0, 2.0, 3.0, 4.0, 5.0, 6.0));
        check_split(trivec2dc(2.0, -1.0, 0.5, 4.0));

        check_split(vec3dc(1.0, -2.0, 0.5, 3.0, -1.5));
        check_split(bivec3dc(1, 2, 3, 4, 5, 6, 7, 8, 9, 10));
        check_split(trivec3dc(-1, 2, -3, 4, -5, 6, -7, 8, -9, 10));
        check_split(quadvec3dc(0.5, 1.5, -2.5, 3.5, 4.5));
    }

    TEST_CASE("cga2dc / cga3dc: the center norm is the distance of the centre")
    {
        // documented for a unitized round object u: dot(u, cconj(u)) and center_nrm_sq(u)
        // are the squared distance origin <-> centre
        auto const p3 = unitize(round_point3dc(1.0, 2.0, 2.0, 0.5)); // |c| = 3
        CHECK(center_nrm_sq(p3) == doctest::Approx(9.0));
        CHECK(center_nrm(p3) == doctest::Approx(3.0));
        CHECK(value_t(dot(p3, cconj(p3))) == doctest::Approx(9.0));

        auto const p2 = unitize(round_point2dc(3.0, 4.0, 0.25)); // |c| = 5
        CHECK(center_nrm_sq(p2) == doctest::Approx(25.0));
        CHECK(center_nrm(p2) == doctest::Approx(5.0));
        CHECK(value_t(dot(p2, cconj(p2))) == doctest::Approx(25.0));
    }

    TEST_CASE("cga2dc / cga3dc: is_degenerate compares the round weight, scale-free")
    {
        // a round point has a centre; the same coefficients without the round weight do
        // not -- whatever the object's scale
        auto const p3 = round_point3dc(1.0, 2.0, 2.0, 0.5);
        CHECK_FALSE(is_degenerate(p3));
        vec3dc const no_centre(p3.x, p3.y, p3.z, 0.0, p3.u);
        CHECK(is_degenerate(no_centre));
        CHECK(is_degenerate(1.0e6 * no_centre));
        CHECK_FALSE(is_degenerate(1.0e-6 * p3));

        auto const d = dipole3dc(1.0, 0.0, 0.0, 0.5, 0.0, 0.0, 1.0);
        CHECK_FALSE(is_degenerate(d));
        CHECK(is_degenerate(d - round_weight(d)));

        auto const p2 = round_point2dc(3.0, 4.0, 0.25);
        CHECK_FALSE(is_degenerate(p2));
        CHECK(is_degenerate(vec2dc(p2.x, p2.y, 0.0, p2.w)));
    }

    TEST_CASE("cga2dc / cga3dc: inversion is an outermorphism")
    {
        // inverting a point pair, a circle or a sphere through given points gives the one
        // through the inverted points
        auto const S = sphere3dc(0.0, 0.0, 0.0, 1.0);
        auto const p1 = round_point3dc(2.0, 0.0, 0.0, 0.0);
        auto const p2 = round_point3dc(0.0, 3.0, 0.0, 0.0);
        auto const p3 = round_point3dc(0.0, 0.0, -1.5, 0.0);
        auto const p4 = round_point3dc(1.0, 1.0, 1.0, 0.0);
        auto const i1 = invert_on(p1, S);
        auto const i2 = invert_on(p2, S);
        auto const i3 = invert_on(p3, S);
        auto const i4 = invert_on(p4, S);
        CHECK(is_congruent(invert_on(wdg(p1, p2), S), wdg(i1, i2)));
        CHECK(is_congruent(invert_on(wdg(wdg(p1, p2), p3), S), wdg(wdg(i1, i2), i3)));
        CHECK(is_congruent(invert_on(wdg(wdg(wdg(p1, p2), p3), p4), S),
                           wdg(wdg(wdg(i1, i2), i3), i4)));
        // and it is an involution
        auto const B = wdg(p1, p2);
        CHECK(is_congruent(invert_on(invert_on(B, S), S), B));

        auto const uc = circle2dc(0.0, 0.0, 1.0);
        auto const q1 = round_point2dc(2.0, 0.0, 0.0);
        auto const q2 = round_point2dc(0.0, -3.0, 0.0);
        CHECK(is_congruent(invert_on(wdg(q1, q2), uc),
                           wdg(invert_on(q1, uc), invert_on(q2, uc))));
    }

    TEST_CASE("cga2dc / cga3dc: unitize divides a single-coefficient round weight out "
              "signed")
    {
        // a round point, a sphere and a 2dc circle carry their round weight in ONE
        // coefficient: whatever its sign, the unitized object has round weight +1
        auto const rw = [](auto const& u) { return value_t(round_weight_nrm_sq(u)); };
        auto const p2 = -2.0 * round_point2dc(1.0, 2.0, 0.5);
        CHECK(unitize(p2) == unitize(round_point2dc(1.0, 2.0, 0.5)));
        CHECK(round_weight(unitize(p2)) == vec2dc(0.0, 0.0, 1.0, 0.0));
        auto const c2 = -3.0 * circle2dc(1.0, 2.0, 0.5);
        CHECK(unitize(c2) == unitize(circle2dc(1.0, 2.0, 0.5)));
        CHECK(round_weight(unitize(c2)) == trivec2dc(0.0, 0.0, 0.0, 1.0));
        auto const p3 = -2.0 * round_point3dc(1.0, 2.0, 3.0, 0.5);
        CHECK(unitize(p3) == unitize(round_point3dc(1.0, 2.0, 3.0, 0.5)));
        CHECK(round_weight(unitize(p3)) == vec3dc(0.0, 0.0, 0.0, 1.0, 0.0));
        auto const s3 = -4.0 * sphere3dc(1.0, 2.0, 3.0, 0.5);
        CHECK(unitize(s3) == unitize(sphere3dc(1.0, 2.0, 3.0, 0.5)));
        CHECK(round_weight(unitize(s3)) == quadvec3dc(0.0, 0.0, 0.0, 0.0, 1.0));

        // a dipole's round weight has several coefficients: its norm becomes one and
        // the orientation is kept
        auto const d = dipole3dc(1.0, 0.0, 0.0, 0.5, 0.0, 0.6, 0.8);
        CHECK(rw(unitize(-d)) == doctest::Approx(1.0));
        CHECK(unitize(-d) == -unitize(d));
    }

    TEST_CASE("cga3dc: par of a dipole is its imaginary partner")
    {
        // same centre and attitude, radius squared negated; applied twice, the identity.
        // The round trip is two chains of products, which accumulate a few ulps more
        // than operator=='s window (measured ~7 ulps on MSVC), so compare by is_close.
        auto const d = dipole3dc(1.0, 2.0, 3.0, 0.5, 0.0, 0.6, 0.8);
        CHECK(is_close(par(par(d)), d));
        CHECK(radius_sq(par(d)) == doctest::Approx(-radius_sq(d)));
        CHECK(radius_sq(d) == doctest::Approx(0.25));
    }

    TEST_CASE("cga2dc / cga3dc: is_close on the remaining graded types")
    {
        CHECK(is_close(scalar3dc(3.0), scalar3dc(3.0 + 3.0e-14)));
        CHECK_FALSE(is_close(scalar3dc(3.0), scalar3dc(3.1)));
        bivec3dc const b(1, 2, 3, 4, 5, 6, 7, 8, 9, 10);
        CHECK(is_close(b, b * (1.0 + 1.0e-14)));
        CHECK_FALSE(is_close(b, -b));
        trivec3dc const t(-1, 2, -3, 4, -5, 6, -7, 8, -9, 10);
        CHECK(is_close(t, t * (1.0 + 1.0e-14)));
        CHECK_FALSE(is_close(t, 2.0 * t));
        quadvec3dc const q(0.5, 1.5, -2.5, 3.5, 4.5);
        CHECK(is_close(q, q * (1.0 + 1.0e-14)));
        CHECK_FALSE(is_close(q, quadvec3dc(0.5, 1.5, -2.5, 3.5, 4.6)));

        mvec2dc_u const u(vec2dc(1.0, -2.0, 0.5, 3.0), trivec2dc(2.0, -1.0, 0.5, 4.0));
        CHECK(is_close(u, u * (1.0 + 1.0e-14)));
        CHECK_FALSE(is_close(u, -u));
    }

    TEST_CASE(
        "cga2dc / cga3dc: the zero translation, an imaginary radius, zero congruence")
    {
        // a translation by nothing leaves a point where it is
        auto const T0 = get_translation(0.0, 0.0, 0.0);
        auto const p = round_point3dc(1.0, 2.0, 3.0, 0.0);
        CHECK(is_congruent(transform(p, T0), p));

        // a round point's partner has the negated radius squared: no real radius
        auto const r3 = par(round_point3dc(1.0, 2.0, 3.0, 0.5));
        CHECK(radius_sq(r3) == doctest::Approx(-0.25));
        CHECK_THROWS_WITH_AS((void)radius(r3), doctest::Contains("imaginary radius"),
                             std::runtime_error);
        auto const r2 = par(round_point2dc(1.0, 2.0, 0.5));
        CHECK_THROWS_WITH_AS((void)radius(r2), doctest::Contains("imaginary radius"),
                             std::runtime_error);

        // two zeros span the same (empty) subspace; a zero and a non-zero do not
        CHECK(is_congruent(scalar2dc(0.0), scalar2dc(0.0)));
        CHECK_FALSE(is_congruent(scalar2dc(0.0), scalar2dc(2.0)));
        CHECK(is_congruent(pscalar2dc(0.0), pscalar2dc(0.0)));
        CHECK_FALSE(is_congruent(pscalar2dc(3.0), pscalar2dc(0.0)));
        CHECK(is_congruent(scalar3dc(0.0), scalar3dc(0.0)));
        CHECK_FALSE(is_congruent(scalar3dc(0.0), scalar3dc(2.0)));
        CHECK(is_congruent(pscalar3dc(0.0), pscalar3dc(0.0)));
        CHECK_FALSE(is_congruent(pscalar3dc(3.0), pscalar3dc(0.0)));
    }

    TEST_CASE("cga2dc / cga3dc: rlog round-trips on both sheets, through both roots")
    {
        // A versor M and -M are ONE transformation (the double cover). exp(log(M)) must
        // perform M's transformation at every angle -- across pi and 2 pi, where the
        // sine of the half angle passes 0 -- and on BOTH sheets; it is checked by the
        // transformation, not the representation. A systematic check of every
        // algebra's logarithm, made 2026-10-27 after a far-sheet defect in one of them:
        // it found the far sheet wrong in the pga2dp rlog, in sta4ds for boosts and null
        // rotors, and in both cga rlogs, and a screw near a full turn 1e-7 off in pga3dp.
        for (double const s : {1.0, -1.0}) {
            CAPTURE(s);
            for (double const a :
                 {0.3, pi - 1.0e-9, pi, pi + 1.0e-9, 2.0 * pi - 1.0e-9, 2.0 * pi,
                  2.0 * pi + 1.0e-9, 2.0 * pi + 0.3, 3.0 * pi, 4.0 * pi - 1.0e-9}) {
                CAPTURE(a);
                auto const R2 = s * get_rotation(1.0, 2.0, a);
                CHECK(is_same_transform(rexp(rlog(R2)), R2));
                auto const R3 = s * get_rotation(1.0, 2.0, 0.5, 0.3, -0.4, 0.866, a);
                CHECK(is_same_transform(rexp(rlog(R3)), R3));
            }
            auto const T2 = s * get_translation(0.4, -1.1);
            CHECK(is_same_transform(rexp(rlog(T2)), T2));
            auto const T3 = s * get_translation(0.4, -1.1, 0.3);
            CHECK(is_same_transform(rexp(rlog(T3)), T3));
            auto const D2 = s * get_dilation(1.0, 2.0, 1.7);
            CHECK(is_same_transform(rexp(rlog(D2)), D2));
            auto const D3 = s * get_dilation(1.0, 2.0, 0.5, 1.7);
            CHECK(is_same_transform(rexp(rlog(D3)), D3));
            auto const H2 =
                s * rgpr(get_rotation(1.0, 0.0, pi), get_rotation(0.0, 0.0, pi));
            CHECK(is_same_transform(rexp(rlog(H2)), H2));
            auto const H3 = s * rgpr(get_rotation(1.0, 0.0, 0.0, 0.0, 0.0, 1.0, pi),
                                     get_rotation(0.0, 0.0, 0.0, 0.0, 0.0, 1.0, pi));
            CHECK(is_same_transform(rexp(rlog(H3)), H3));
        }
    }

    TEST_CASE("cga3dc: a motor at another scale - read as it stands, a translation turns")
    {
        fmt::println("cga3dc: a translation built from two planes, and its scale");

        // A translation is the product of the reflections in two parallel planes at half
        // its distance. That product carries the planes' weights as a scale s = w1 w2, M
        // rrev(M) = s^2 I, so its central part is s cosh(w) = s instead of 1 (w = 0 for a
        // translation). Read as its inverse hyperbolic cosine, the scaled translation
        // is a rotation by 2 acos(s); rlog, which takes w = log(cosh w + sinh w) from
        // both parts, would read w + log(s) -- unlike PGA's atan2, a ratio of two
        // components, the logarithm does not divide the scale out (ga_docu.pdf,
        // "Conditioning near a full turn"). rlog divides s out first, and get_translation
        // returns the unit motor.
        double const dx = 0.4, dy = -1.1, dz = 0.3;
        double const d = std::sqrt(dx * dx + dy * dy + dz * dz);
        double const nx = dx / d, ny = dy / d, nz = dz / d;
        double const w1 = 0.5, w2 = 1.5; // plane3dc() returns weight one
        auto const P =
            rgpr(w1 * plane3dc(nx, ny, nz, 0.5 * d), w2 * plane3dc(nx, ny, nz, 0.0));
        mvec3dc_u const M = gr1(P) + gr3(P) + gr5(P);
        double const s = double(gr5(M));                    // the central part
        double const sig = double(gr5(rgpr(M, rrev(M))));   // M rrev(M) = sig I
        CHECK(std::abs(sig - s * s) < scaled_tol(1.0e-12)); // sig = s^2
        CHECK(std::abs(s - w1 * w2) < scaled_tol(1.0e-12));
        // FAILING: read as it stands, the central part s is cosh(w) with w imaginary --
        // a rotation by 2 acos(s)
        double const as_rotation = 2.0 * std::acos(s);
        CHECK(as_rotation > 1.3);
        // WORKING: rlog divides s out; the generator is the unit translation's, and it
        // generates the same transformation
        auto const T = get_translation(dx, dy, dz);
        CHECK(std::abs(double(gr5(rgpr(T, rrev(T)))) - 1.0) <
              scaled_tol(1.0e-12)); // a unit motor
        CHECK(is_same_transform(M, T));
        auto const diff = rlog(M) - rlog(T);
        CHECK(std::sqrt(detail::coeff_sq(diff)) < scaled_tol(1.0e-12));
        CHECK(is_same_transform(rexp(rlog(M)), M));
        fmt::println(
            "    |d| = {:.4f}: central part s = {:.4f}, M rrev(M) = {:.4f} I = s^2 I", d,
            s, sig);
        fmt::println("    failing (read as it stands): a rotation by {:.4f} rad",
                     as_rotation);
        fmt::println(
            "    working (rlog divides by s): the unit translation's generator, to "
            "{:.1e}",
            std::sqrt(detail::coeff_sq(diff)));
        fmt::println("");
    }

    TEST_CASE("cga2dc / cga3dc: rsqrt at and near the far root")
    {
        // rsqrt(M) == rexp(rlog(M) / 2), the library's contract in every algebra (since
        // 2026-12-22; the cga roots were built that way first): the far root, a full
        // turn, is rooted on the near sheet, and every root squares to its motor's
        // transform.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        for (auto const& [d, tol] :
             {std::pair{1.0e-5, 1.0e-9}, std::pair{1.0e-9, 1.0e-12},
              std::pair{0.0, 1.0e-12}}) {
            CAPTURE(d);
            auto const R2 = get_rotation(1.0, 2.0, 2.0 * pi - d);
            auto const S2 = rsqrt(R2);
            CHECK(is_same_transform(rgpr(S2, S2), R2, tol));
            auto const R3 = get_rotation(1.0, 2.0, 0.5, 0.3, -0.4, 0.866, 2.0 * pi - d);
            auto const S3 = rsqrt(R3);
            CHECK(is_same_transform(rgpr(S3, S3), R3, tol));
        }
    }

    TEST_CASE("cga2dc / cga3dc: a motor's geometric versor is its antidual -- Doran & "
              "Lasenby 10.3")
    {
        // The library's motors act by the regressive sandwich M (v) X (v) rrev(M). The
        // literature (Doran & Lasenby, Geometric Algebra for Physicists, 10.3; Hestenes)
        // writes the same transformations as GEOMETRIC versors acting by V X rev(V). The
        // map between the two is the antidual: antidual(M) is D&L's versor exactly, at
        // unit scale, for translations (10.57), rotations about any point (10.65),
        // dilations (10.78), (10.81) and, in cga3dc, transversions (10.85). The dual
        // (cga2dc: l_dual and r_dual) gives the negated versor, the same transformation;
        // the complement gives none (the falsification below). D&L's null basis: n = e5,
        // nbar = -2 e4 (cga3dc), n = e4, nbar = -2 e3 (cga2dc). Measured: every versor
        // to 2.1e-16, every action to 1.7e-16 (relative), with and without fused
        // multiply-add.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        auto rel = [](auto const& a, auto const& b) {
            using M = std::decay_t<decltype(b)>;
            return std::sqrt(value_t(hd::ga::detail::coeff_sq(M(a - b))) /
                             value_t(hd::ga::detail::coeff_sq(b)));
        };
        // a ~ k b: the relative residual after the best scale k (the action of a versor
        // on a point is fixed up to the point's scale)
        auto cong = [](auto const& a, auto const& b) {
            using M = std::decay_t<decltype(b)>;
            value_t const ab = value_t(hd::ga::detail::coeff_sq(M(a + b)) -
                                       hd::ga::detail::coeff_sq(M(a - b))) /
                               4.0;
            value_t const k = ab / value_t(hd::ga::detail::coeff_sq(b));
            return std::sqrt(value_t(hd::ga::detail::coeff_sq(M(a - k * b))) /
                             value_t(hd::ga::detail::coeff_sq(a)));
        };
        double const th = 0.9, al = 0.35;

        // cga3dc
        {
            using MV = mvec3dc;
            vec3dc const n = e5_3dc;
            vec3dc const e = 0.5 * e5_3dc - e4_3dc, eb = 0.5 * e5_3dc + e4_3dc;
            vec3dc const av(0.8, 0.3, -0.6, 0.0, 0.0);
            MV const one(one_3dc);
            MV const T = one + 0.5 * (MV(n) * MV(av));
            MV const R = std::cos(th / 2) * one - std::sin(th / 2) * MV(e12_3dc);
            MV const D = std::cosh(al / 2) * one + std::sinh(al / 2) * MV(wdg(e, eb));
            MV const K = one + MV(e4_3dc) * MV(av);
            std::vector<std::pair<mvec3dc_u, MV>> const cases{
                {get_translation(0.8, 0.3, -0.6), T},
                {get_rotation(0.8, 0.3, -0.6, 0.0, 0.0, 1.0, th), T * R * rev(T)},
                {get_dilation(0.0, 0.0, 0.0, std::exp(-al)), D},
                {get_dilation(0.8, 0.3, -0.6, std::exp(-al)), T * D * rev(T)},
                {get_transversion(0.8, 0.3, -0.6), K}};
            std::vector<vec3dc> const points{round_point3dc(0.4, -1.1, 0.7, 0.0),
                                             round_point3dc(-0.3, 0.5, 1.2, 0.0)};
            for (auto const& [M, V_dl] : cases) {
                CAPTURE(M);
                MV const V(antidual(M));
                CHECK(rel(V, V_dl) < 1.0e-14);
                CHECK(rel(MV(dual(M)), -V_dl) < 1.0e-14);
                for (vec3dc const& X : points)
                    CHECK(cong(gr1(V * MV(X) * rev(V)), transform(X, M)) < 1.0e-14);
                // FALSIFICATION: the complement is not the versor
                CHECK(rel(MV(cmpl(M)), V_dl) > 0.1);
            }
        }

        // cga2dc
        {
            using MV = mvec2dc;
            vec2dc const n = e4_2dc;
            vec2dc const e = 0.5 * e4_2dc - e3_2dc, eb = 0.5 * e4_2dc + e3_2dc;
            MV const one(one_2dc);
            MV const T = one + 0.5 * (MV(n) * MV(vec2dc(0.8, -0.6, 0.0, 0.0)));
            MV const R = std::cos(th / 2) * one - std::sin(th / 2) * MV(e12_2dc);
            MV const D = std::cosh(al / 2) * one + std::sinh(al / 2) * MV(wdg(e, eb));
            std::vector<std::pair<mvec2dc_e, MV>> const cases{
                {get_translation(0.8, -0.6), T},
                {get_rotation(0.8, -0.6, th), T * R * rev(T)},
                {get_dilation(0.8, -0.6, std::exp(-al)), T * D * rev(T)}};
            std::vector<vec2dc> const points{round_point2dc(0.4, -1.1, 0.0),
                                             round_point2dc(-0.3, 0.5, 0.0)};
            for (auto const& [M, V_dl] : cases) {
                CAPTURE(M);
                MV const V(l_antidual(M));
                CHECK(rel(V, V_dl) < 1.0e-14);
                CHECK(rel(MV(r_antidual(M)), V_dl) < 1.0e-14);
                CHECK(rel(MV(l_dual(M)), -V_dl) < 1.0e-14);
                CHECK(rel(MV(r_dual(M)), -V_dl) < 1.0e-14);
                for (vec2dc const& X : points)
                    CHECK(cong(gr1(V * MV(X) * rev(V)), transform(X, M)) < 1.0e-14);
                // FALSIFICATION: the complement is not the versor
                CHECK(rel(MV(l_cmpl(M)), V_dl) > 0.1);
            }
        }
    }

    TEST_CASE("cga2dc / cga3dc: the antidual turns the regressive product into the "
              "geometric one")
    {
        // antidual(A (v) B) = antidual(A) antidual(B) for operands of any grade, and the
        // same with the complement. The antidual is a product with the pseudoscalar,
        // which commutes with an even versor, so antidual(M) moves X itself; the
        // complement is not, and cmpl(M) moves the complement of X. Measured: 3.1e-16
        // at most, relative.
        value_t const tol = 100.0 * std::numeric_limits<value_t>::epsilon();
        auto rel = [](auto const& a, auto const& b) {
            return std::sqrt(value_t(hd::ga::detail::coeff_sq(a - b)) /
                             value_t(hd::ga::detail::coeff_sq(b)));
        };
        {
            using MV = mvec3dc;
            MV const A(scalar3dc(0.3), vec3dc(-0.7, 0.2, 0.9, -0.4, 0.6),
                       bivec3dc(0.1, -0.8, 0.5, 0.7, -0.2, 0.4, -0.6, 0.9, 0.3, -0.5),
                       trivec3dc(-0.3, 0.6, 0.8, -0.1, 0.4, -0.9, 0.2, 0.5, -0.7, 0.1),
                       quadvec3dc(0.8, -0.5, 0.1, 0.6, -0.3), pscalar3dc(-0.4));
            MV const X(scalar3dc(-0.6), vec3dc(0.4, 0.9, -0.1, 0.5, -0.8),
                       bivec3dc(-0.9, 0.3, 0.2, -0.4, 0.6, -0.7, 0.1, 0.8, -0.5, 0.4),
                       trivec3dc(0.7, -0.2, 0.3, 0.9, -0.6, 0.1, -0.8, 0.4, 0.5, -0.3),
                       quadvec3dc(-0.1, 0.7, -0.9, 0.2, 0.4), pscalar3dc(0.5));
            CHECK(rel(antidual(MV(rgpr(A, X))), MV(antidual(A) * antidual(X))) < tol);
            CHECK(rel(cmpl(MV(rgpr(A, X))), MV(cmpl(A) * cmpl(X))) < tol);
            CHECK(rel(antidual(X), MV(-(rev(X) * MV(I_3dc)))) < tol);

            MV const M(
                mvec3dc_u(rgpr(get_translation(0.8, 0.3, -0.6),
                               rgpr(get_rotation(0.2, -0.4, 0.5, 0.6, 0.0, 0.8, 0.9),
                                    get_dilation(0.1, 0.7, -0.3, 1.4)))));
            MV const moved = rgpr(rgpr(M, X), rrev(M));
            MV const V = antidual(M), C = cmpl(M);
            CHECK(rel(MV(V * X * rev(V)), moved) < tol);
            CHECK(rel(MV(C * cmpl(X) * rev(C)), cmpl(moved)) < tol);
            // FALSIFICATION: V with the regressive product, and cmpl(M) on X itself
            CHECK(rel(MV(rgpr(rgpr(V, X), rrev(V))), moved) > 0.1);
            CHECK(rel(MV(C * X * rev(C)), moved) > 0.1);
        }
        {
            using MV = mvec2dc;
            MV const A(scalar2dc(0.3), vec2dc(-0.7, 0.2, 0.9, -0.4),
                       bivec2dc(0.1, -0.8, 0.5, 0.7, -0.2, 0.4),
                       trivec2dc(-0.3, 0.6, 0.8, -0.1), pscalar2dc(-0.4));
            MV const X(scalar2dc(-0.6), vec2dc(0.4, 0.9, -0.1, 0.5),
                       bivec2dc(-0.9, 0.3, 0.2, -0.4, 0.6, -0.7),
                       trivec2dc(0.7, -0.2, 0.3, 0.9), pscalar2dc(0.5));
            CHECK(rel(r_antidual(MV(rgpr(A, X))), MV(r_antidual(A) * r_antidual(X))) <
                  tol);
            CHECK(rel(l_antidual(MV(rgpr(A, X))), MV(l_antidual(A) * l_antidual(X))) <
                  tol);
            CHECK(rel(r_cmpl(MV(rgpr(A, X))), MV(r_cmpl(A) * r_cmpl(X))) < tol);
            CHECK(rel(r_antidual(X), MV(-(rev(X) * MV(I_2dc)))) < tol);

            MV const M(mvec2dc_e(
                rgpr(get_translation(0.8, -0.6),
                     rgpr(get_rotation(0.2, -0.4, 0.9), get_dilation(0.1, 0.7, 1.4)))));
            MV const moved = rgpr(rgpr(M, X), rrev(M));
            MV const V = r_antidual(M), C = r_cmpl(M);
            CHECK(rel(MV(V * X * rev(V)), moved) < tol);
            CHECK(rel(MV(C * r_cmpl(X) * rev(C)), r_cmpl(moved)) < tol);
            CHECK(rel(MV(rgpr(rgpr(V, X), rrev(V))), moved) > 0.1);
            CHECK(rel(MV(C * X * rev(C)), moved) > 0.1);
        }
    }

    TEST_CASE("cga2dc / cga3dc: rlog and rsqrt over rotations, translations, dilations")
    {
        // rexp(rlog(M)) and rsqrt(M)^2 against M (or -M, the same transformation),
        // relative to M's size: rotations about a centre or a line up to 1e3 from the
        // origin, with angles from 0 to a full turn, translations 1e-3 .. 1e3, dilations
        // near 1 and far from it, transversions (cga3dc); each built exactly and as a
        // product of seven pieces of the same constructor (angle / 7, translation / 7,
        // scale^(1/7)), which carries rounding, on both sheets. The round trips hold to
        // rounding, which grows with the versor's squared coefficient size n2: measured
        // at most 3.4e-13 (1 + n2) away from the far root and in its band, with and
        // without fused multiply-add. Near the far root (1 + c < 1e-5, c the unit
        // versor's central part) the logarithm on the far sheet amplifies the rounding
        // (see the cga3dc rlog()): measured 1.2e-9 (1 + n2) in cga3dc. One class is
        // refused instead of read, and counted: cga3dc rotations within 9e-3 rad of a
        // full turn built as a product. Their logarithm's generator looks non-simple to
        // rexp(), so rsqrt() refuses; and without fused multiply-add the product's vector
        // part -- rounding of factors whose coefficients are far larger than the result's
        // -- exceeds rlog()'s own gauge for a line 1e3 from the origin, on both sheets.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        auto rel = [](auto const& a, auto const& b) {
            using M = std::decay_t<decltype(b)>;
            return std::sqrt(value_t(hd::ga::detail::coeff_sq(M(a - b))) /
                             value_t(hd::ga::detail::coeff_sq(b)));
        };
        auto pm = [&rel](auto const& a, auto const& b) {
            using M = std::decay_t<decltype(b)>;
            return std::min(rel(a, b), rel(a, M(-b)));
        };
        // the tolerance: base * (1 + n2), with base 1e-12 away from the far root and in
        // its band, near_base near it (1 + c < 1e-5 outside the band)
        auto tol_of = [](value_t c, value_t n2, value_t near_base) {
            bool const is_near = (1.0 + c > 64.0 * eps) && (1.0 + c < 1.0e-5);
            return (is_near ? near_base : 1.0e-12) * (1.0 + n2);
        };
        std::vector<double> const angles{1.0e-12,     1.0e-8,      1.0e-4,
                                         0.3,         1.5,         3.0,
                                         pi - 1.0e-4, pi - 1.0e-8, pi - 1.0e-12};
        std::vector<double> const sizes{1.0e-3, 1.0, 1.0e3};
        std::vector<double> const sigmas{1.0 + 1.0e-12, 1.0 + 1.0e-8, 1.0001, 2.0, 1.0e3};

        // cga2dc: no class is refused
        using M2 = mvec2dc_e;
        auto mul2 = [](M2 const& a, M2 const& b) {
            auto const p = rgpr(a, b);
            return M2(gr0(p), gr2(p), gr4(p));
        };
        std::vector<std::pair<M2, M2>> motors2; // the versor, one seventh of it
        for (double const D : {0.0, 1.0, 1.0e3})
            for (double const th : angles)
                motors2.push_back({get_rotation(0.6 * D, 0.8 * D, 2.0 * th),
                                   get_rotation(0.6 * D, 0.8 * D, 2.0 * th / 7.0)});
        for (double const T : sizes)
            motors2.push_back({get_translation(0.6 * T, -0.8 * T),
                               get_translation(0.6 * T / 7.0, -0.8 * T / 7.0)});
        for (double const D : {0.0, 1.0e3})
            for (double const sg : sigmas)
                motors2.push_back(
                    {get_dilation(0.6 * D, 0.8 * D, sg),
                     get_dilation(0.6 * D, 0.8 * D, std::pow(sg, 1.0 / 7.0))});
        for (auto const& [Me, Mp] : motors2) {
            M2 Q = Mp;
            for (int k = 1; k < 7; ++k)
                Q = mul2(Q, Mp);
            for (double const s : {1.0, -1.0})
                for (M2 const R : {M2(s * Me), M2(s * Q)}) {
                    CAPTURE(R);
                    value_t const n2 = value_t(hd::ga::detail::coeff_sq(R));
                    value_t const c =
                        value_t(gr4(R)) / std::sqrt(value_t(gr4(rgpr(R, rrev(R)))));
                    value_t const tol = tol_of(c, n2, 1.0e-11);
                    auto const S = rsqrt(R);
                    CHECK(pm(rexp(rlog(R)), R) < tol);
                    CHECK(pm(mul2(S, S), R) < tol);
                }
        }

        // cga3dc
        using M3 = mvec3dc_u;
        auto mul3 = [](M3 const& a, M3 const& b) {
            auto const p = rgpr(a, b);
            return M3(gr1(p), gr3(p), gr5(p));
        };
        struct case3 {
            M3 Me, Mp;           // the versor, one seventh of it
            bool near_full_turn; // a rotation within 9e-3 rad of a full turn
        };
        std::vector<case3> motors3;
        for (double const D : {0.0, 1.0, 1.0e3})
            for (double const th : angles)
                motors3.push_back(
                    {get_rotation(0.6 * D, 0.8 * D, 0.0, 0.0, 0.6, 0.8, 2.0 * th),
                     get_rotation(0.6 * D, 0.8 * D, 0.0, 0.0, 0.6, 0.8, 2.0 * th / 7.0),
                     2.0 * pi - 2.0 * th < 9.0e-3});
        for (double const T : sizes) {
            motors3.push_back(
                {get_translation(0.6 * T, -0.8 * T, 0.3 * T),
                 get_translation(0.6 * T / 7.0, -0.8 * T / 7.0, 0.3 * T / 7.0), false});
            motors3.push_back(
                {get_transversion(0.6 * T, -0.8 * T, 0.3 * T),
                 get_transversion(0.6 * T / 7.0, -0.8 * T / 7.0, 0.3 * T / 7.0), false});
        }
        for (double const D : {0.0, 1.0e3})
            for (double const sg : sigmas)
                motors3.push_back(
                    {get_dilation(0.6 * D, 0.8 * D, 0.0, sg),
                     get_dilation(0.6 * D, 0.8 * D, 0.0, std::pow(sg, 1.0 / 7.0)),
                     false});
        int refused = 0;
        for (auto const& [Me, Mp, near_full_turn] : motors3) {
            M3 Q = Mp;
            for (int k = 1; k < 7; ++k)
                Q = mul3(Q, Mp);
            for (double const s : {1.0, -1.0})
                for (int noisy = 0; noisy < 2; ++noisy) {
                    M3 const R = s * (noisy ? Q : Me);
                    CAPTURE(R);
                    value_t const n2 = value_t(hd::ga::detail::coeff_sq(R));
                    value_t const c =
                        value_t(gr5(R)) / std::sqrt(value_t(gr5(rgpr(R, rrev(R)))));
                    value_t const tol = tol_of(c, n2, 1.0e-8);
                    if (near_full_turn && noisy == 1) {
                        // the class that may be refused: read to the tolerance, or
                        // refused
                        // -- two checks either way, so the count is the same everywhere
                        bool read = true;
                        value_t e_log = 0.0, e_sqrt = 0.0;
                        try {
                            auto const S = rsqrt(R);
                            e_log = pm(rexp(rlog(R)), R);
                            e_sqrt = pm(mul3(S, S), R);
                        }
                        catch (std::invalid_argument const&) {
                            read = false;
                            ++refused;
                        }
                        CHECK((!read || e_log < tol));
                        CHECK((!read || e_sqrt < tol));
                        continue;
                    }
                    auto const S = rsqrt(R);
                    CHECK(pm(rexp(rlog(R)), R) < tol);
                    CHECK(pm(mul3(S, S), R) < tol);
                }
        }
        MESSAGE("cga3dc: product-built rotations near a full turn refused: "
                << refused << " of 18 (M5: 1; without fused multiply-add: 7)");
        // FALSIFICATION: the reference moved by 1e-9 of its size -- the round trip of the
        // versor itself then misses it by more than the tolerance
        {
            M3 const Me = get_rotation(0.6, 0.8, 0.0, 0.0, 0.6, 0.8, 1.0);
            M3 const Mo = (1.0 + 1.0e-9) * Me;
            CHECK(pm(rexp(rlog(Me)), Mo) >
                  1.0e-12 * (1.0 + value_t(hd::ga::detail::coeff_sq(Me))));
        }
    }

    TEST_CASE("cga2dc / cga3dc: rlog keeps a small motion in float and double")
    {
        // A small rotation or translation is a small number, not no motion: rlog() of a
        // versor near the identity returns its generator to a few units of the last
        // place, down to 1e-20, in the build's own value_t, and rexp() of it gives the
        // versor back -- for versors built by get_rotation() / get_translation() and for
        // generators through rexp(). Until 2026-12-23 cga3dc's get_translation() returned
        // the identity for a displacement below machine epsilon (1.2e-7 in float). Runs
        // in the float build, which it is about.
        double const ulp = std::numeric_limits<value_t>::epsilon();
        // got within n units of the last place of ref; a component that is zero in ref
        // is held to n units of the last place of the object's largest component, scale.
        // An exact 0 there depends on the standard library: cga2dc rlog takes the
        // generator's size from std::log(c + s), and for a rotation, where c + s has
        // modulus 1 up to rounding, MSVC's library and libstdc++ return a real part from
        // the true modulus (5.0e-19 at x = 1e-9) where libc++ returns 0. That part
        // reaches a component that is zero in the generator: 1e-18 of the object in
        // double, 4e-12 in float, measured with g++ 16 (2026-12-23).
        auto within_ulps = [ulp](double got, double ref, double n, double scale) {
            return std::abs(got - ref) <= n * ulp * (ref != 0.0 ? std::abs(ref) : scale);
        };
        auto largest = [](auto const&... c) {
            double m = 0.0;
            ((m = std::abs(double(c)) > m ? std::abs(double(c)) : m), ...);
            return m;
        };
        auto same6 = [&](bivec2dc const& a, bivec2dc const& b) {
            double const s = largest(b.vx, b.vy, b.vz, b.mx, b.my, b.mz);
            return within_ulps(a.vx, b.vx, 4.0, s) && within_ulps(a.vy, b.vy, 4.0, s) &&
                   within_ulps(a.vz, b.vz, 4.0, s) && within_ulps(a.mx, b.mx, 4.0, s) &&
                   within_ulps(a.my, b.my, 4.0, s) && within_ulps(a.mz, b.mz, 4.0, s);
        };
        auto same10 = [&](trivec3dc const& a, trivec3dc const& b) {
            double const s =
                largest(b.vx, b.vy, b.vz, b.mx, b.my, b.mz, b.px, b.py, b.pz, b.pw);
            return within_ulps(a.vx, b.vx, 4.0, s) && within_ulps(a.vy, b.vy, 4.0, s) &&
                   within_ulps(a.vz, b.vz, 4.0, s) && within_ulps(a.mx, b.mx, 4.0, s) &&
                   within_ulps(a.my, b.my, 4.0, s) && within_ulps(a.mz, b.mz, 4.0, s) &&
                   within_ulps(a.px, b.px, 4.0, s) && within_ulps(a.py, b.py, 4.0, s) &&
                   within_ulps(a.pz, b.pz, 4.0, s) && within_ulps(a.pw, b.pw, 4.0, s);
        };
        // FALSIFICATION of the comparison itself, on a generator with a small nonzero
        // component (mx = 1e-6 of the largest): a zero component off by 1e-3 of its
        // floor passes, as the libraries' part does; off by 100 of its floor it fails;
        // and the small nonzero component off by 16 of ITS OWN units of the last place
        // fails although that is far below the floor, so the floor reaches only the
        // components that are zero
        {
            value_t const u(ulp);
            bivec2dc const g{0.0, 0.0, 0.0, 1.0e-6, -2.0, -1.0};
            bivec2dc const tiny{0.0,    0.0,  value_t(1.0e-3) * u * value_t(2.0),
                                1.0e-6, -2.0, -1.0};
            bivec2dc const big{0.0,    0.0,  value_t(100.0) * u * value_t(2.0),
                               1.0e-6, -2.0, -1.0};
            bivec2dc const off{0.0,  0.0,
                               0.0,  value_t(1.0e-6) * (value_t(1.0) + value_t(16.0) * u),
                               -2.0, -1.0};
            CHECK(same6(tiny, g));
            CHECK(!same6(big, g));
            CHECK(!same6(off, g));
        }
        value_t const one(1.0), two(2.0), three(3.0), zero(0.0);
        // the generators of a half turn about (1, 2) and about the line through (1, 2, 3)
        // along e3 (unit), and of a translation by (2, 0, 0)
        bivec2dc const fp{0.0, 0.0, 0.0, -1.0, -2.0, -1.0};
        trivec3dc const l3 = line3dc(one, two, three, zero, zero, one);
        trivec3dc const t3 = rlog(get_translation(two, zero, zero));
        for (double const xd : {1e-3, 1e-5, 6e-7, 1e-7, 1e-9, 1e-12, 1e-20}) {
            CAPTURE(xd);
            value_t const x = value_t(xd);

            // cga2dc: a rotation by 2x about (1, 2), a translation by (2x, 0)
            auto const R2 = get_rotation(one, two, two * x);
            CHECK(same6(rlog(R2), x * fp));
            CHECK(same6(gr2(rexp(rlog(R2))), gr2(R2)));
            CHECK(same6(rlog(rexp(x * fp)), x * fp));
            CHECK(
                same6(rlog(get_translation(two * x, zero)), bivec2dc{0, 0, 0, 0, -x, 0}));

            // cga3dc: a rotation by 2x about l3, a translation by (2x, 0, 0)
            auto const R3 = get_rotation(one, two, three, zero, zero, one, two * x);
            CHECK(same10(rlog(R3), x * l3));
            CHECK(same10(gr3(rexp(rlog(R3))), gr3(R3)));
            auto const T3 = get_translation(two * x, zero, zero);
            CHECK(same10(rlog(T3), x * t3));
            CHECK(same10(gr3(rexp(rlog(T3))), gr3(T3)));
            CHECK(same10(gr3(T3), x * t3));
        }
        // a zero displacement is exactly the identity
        CHECK(get_translation(zero, zero, zero) ==
              mvec3dc_u(vec3dc{}, trivec3dc{}, pscalar3dc(1.0)));
    }

    TEST_CASE("cga2dc / cga3dc: reading a motor near a full turn - far sheet, band")
    {
        fmt::println(
            "cga2dc / cga3dc: reading a motor near a full turn - far sheet, band");

        // A rotation by 2 pi - d. Its generator's square is rgpr(t, t) = alpha I with
        // alpha = -(angle / 2)^2, so the angle read back is 2 sqrt(-alpha).
        //
        // failing (the half angle from the central part alone, w = acosh(cosh w), the
        // CGA rlog until 2026-10-28): near a full turn acosh loses digits as
        // 1 / sqrt(1 + cosh w), and sinh(w)/w, which goes to zero there, carries that
        // loss divided by its own size -- 1.8e-3 rad at 8e-7 short of a full turn.
        //
        // working (rlog): w = log(cosh w + sinh w), sinh(w) the root of rgpr(V, V), as
        // the PGA rlog takes its half angle from both parts by atan2. Within 64 eps of -1
        // (a full angle within 7.5e-7 of a full turn, the PGA rlog's band) it reads -M,
        // the remainder d the short way round (ga_docu.pdf, "Conditioning near a full
        // turn").
        fmt::println("    {:>13s} {:>14s} {:>14s} {:>14s}", "short of 2 pi",
                     "acosh (3dc)", "rlog cga2dc", "rlog cga3dc");
        for (double const d : {1.0e-3, 1.0e-6, 8.0e-7, 7.0e-7, 1.0e-9}) {
            CAPTURE(d);
            bool const inside = d < 7.5e-7;
            double const expect = inside ? d : 2.0 * pi - d;
            auto const R2 = get_rotation(1.0, 2.0, 2.0 * pi - d);
            auto const t2 = rlog(R2);
            double const e2 =
                std::abs(2.0 * std::sqrt(-double(gr4(rgpr(t2, t2)))) - expect);
            auto const R3 = get_rotation(1.0, 2.0, 0.5, 0.3, -0.4, 0.866, 2.0 * pi - d);
            auto const t3 = rlog(R3);
            double const e3 =
                std::abs(2.0 * std::sqrt(-double(gr5(rgpr(t3, t3)))) - expect);
            if constexpr (value_t_is_double) { // the band is placed in double's units
                CHECK(e2 < 1.0e-13);
                CHECK(e3 < 1.0e-13);
            }
            CHECK(is_same_transform(rexp(t2), R2));
            CHECK(is_same_transform(rexp(t3), R3));
            if (inside) {
                fmt::println("    {:13.1e} {:>14s} {:14.1e} {:14.1e}  (inside the band: "
                             "the remainder)",
                             d, "-", e2, e3);
                continue;
            }
            // the failing arm, on the far sheet only (inside the band the old rlog read
            // -M as well)
            std::complex<double> const w =
                std::acosh(std::complex<double>(double(gr5(R3)), 0.0));
            auto const t_acosh = (1.0 / (std::sinh(w) / w).real()) * gr3(R3);
            double const e_acosh =
                std::abs(2.0 * std::sqrt(-double(gr5(rgpr(t_acosh, t_acosh)))) - expect);
            if (d <= 1.0e-6) CHECK(e_acosh > 1.0e-6);
            fmt::println("    {:13.1e} {:14.1e} {:14.1e} {:14.1e}  (the far sheet)", d,
                         e_acosh, e2, e3);
        }
        fmt::println("");
    }

    TEST_CASE("cga2dc / cga3dc: the transwedge sums are the geometric products on every "
              "basis pair")
    {
        fmt::println("cga2dc / cga3dc: the transwedge sums are the geometric products on "
                     "every basis pair");

        // eqn. (grp_twdg) of the documentation from the algebra's own wedge, regressive
        // wedge, complements and dual, on every pair of basis blades; the regressive form
        // where the algebra has a regressive geometric product. The falsifiers: the
        // other sign pattern, (-1)^(k(k+1)/2), and the complement in place of the dual,
        // which only an identity metric cannot tell apart
        struct twdg_cga2dc {
            static mvec2dc lc(mvec2dc const& x) { return l_cmpl(x); }
            static mvec2dc rc(mvec2dc const& x) { return r_cmpl(x); }
            static mvec2dc rd(mvec2dc const& x) { return r_dual(x); }
            static mvec2dc w(mvec2dc const& x, mvec2dc const& y)
            {
                return hd::ga::cga::wdg(x, y);
            }
            static mvec2dc rw(mvec2dc const& x, mvec2dc const& y)
            {
                return hd::ga::cga::rwdg(x, y);
            }
            static mvec2dc gp(mvec2dc const& x, mvec2dc const& y) { return x * y; }
            static mvec2dc rgp(mvec2dc const& x, mvec2dc const& y)
            {
                return hd::ga::cga::rgpr(x, y);
            }
        };
        struct twdg_cga3dc {
            static mvec3dc lc(mvec3dc const& x) { return cmpl(x); }
            static mvec3dc rc(mvec3dc const& x) { return cmpl(x); }
            static mvec3dc rd(mvec3dc const& x) { return dual(x); }
            static mvec3dc w(mvec3dc const& x, mvec3dc const& y)
            {
                return hd::ga::cga::wdg(x, y);
            }
            static mvec3dc rw(mvec3dc const& x, mvec3dc const& y)
            {
                return hd::ga::cga::rwdg(x, y);
            }
            static mvec3dc gp(mvec3dc const& x, mvec3dc const& y) { return x * y; }
            static mvec3dc rgp(mvec3dc const& x, mvec3dc const& y)
            {
                return hd::ga::cga::rgpr(x, y);
            }
        };
        CHECK(transwedge::gpr_mismatches<mvec2dc, 4, twdg_cga2dc>() == 0);
        CHECK(transwedge::rgpr_mismatches<mvec2dc, 4, twdg_cga2dc>() == 0);
        CHECK(transwedge::gpr_mismatches<mvec2dc, 4, twdg_cga2dc>(true) > 0);
        CHECK(transwedge::gpr_mismatches<mvec2dc, 4, twdg_cga2dc>(false, true) > 0);
        CHECK(transwedge::gpr_mismatches<mvec3dc, 5, twdg_cga3dc>() == 0);
        CHECK(transwedge::rgpr_mismatches<mvec3dc, 5, twdg_cga3dc>() == 0);
        CHECK(transwedge::gpr_mismatches<mvec3dc, 5, twdg_cga3dc>(true) > 0);
        CHECK(transwedge::gpr_mismatches<mvec3dc, 5, twdg_cga3dc>(false, true) > 0);
    }

    TEST_CASE("cga3dc: the orthogonal projection's form is not the nearest point of a "
              "sphere")
    {
        // s v (a ^ antidual(s)), the form behind project_onto() in the other algebras.
        // For a point at d radii from the center it is a round point at 2 d / (1 + d^2)
        // radii, inside the sphere for every d but 1 and the same for d and 1 / d. The
        // nearest point is one of the two in which the line through the center meets the
        // sphere.
        value_t const tol = scaled_tol(1.0e-13), r = 1.5;
        vec3d const c{0.5, -0.25, 1.0},
            n{value_t(2.0 / 3.0), value_t(-1.0 / 3.0), value_t(2.0 / 3.0)};
        auto const s = sphere3dc(c, r);
        for (double const f : {0.25, 0.5, 1.0, 2.0, 4.0}) {
            CAPTURE(f);
            value_t const d = value_t(f), at = 2 * d / (1 + d * d);
            auto const a = round_point3dc(vec3d(c + d * r * n), value_t(0.0));
            auto const p = rwdg(s, wdg(a, antidual(s)));
            vec3d const off = position(p) - (c + at * r * n);
            CHECK(std::abs(off.x) + std::abs(off.y) + std::abs(off.z) < tol);
            CHECK(std::abs(radius_sq(p) - r * r * (1 - at * at)) < tol);
            auto const [p1, p2] = dipole_points(rwdg(s, line3dc(c, n)));
            auto const dist = [&](vec3dc const& q) {
                vec3d const v = position(q) - position(a);
                return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
            };
            CHECK(std::abs(std::min(dist(p1), dist(p2)) - r * std::abs(d - 1)) < tol);
        }
    }

    TEST_CASE("cga2dc / cga3dc: a product evaluates the terms of its algebra and no more")
    {
        // one multiplication for every pair of basis blades whose product is not zero,
        // one addition less than terms for every coefficient; the smallest number of
        // operand pairs says that the overloads were found (ga_test_op_count.hpp)
        using op_count::check_products;

        op_count::types<scalar2dc, vec2dc, bivec2dc, trivec2dc, pscalar2dc, mvec2dc_e,
                        mvec2dc_u, mvec2dc> const of_cga2dc;
        CHECK(check_products(of_cga2dc, "cga2dc geometric", OP_COUNT_PRODUCT(a * b)) >=
              64);
        CHECK(check_products(of_cga2dc, "cga2dc wdg", OP_COUNT_PRODUCT(wdg(a, b))) >= 64);
        CHECK(check_products(of_cga2dc, "cga2dc rwdg", OP_COUNT_PRODUCT(rwdg(a, b))) >=
              64);
        CHECK(check_products(of_cga2dc, "cga2dc dot", OP_COUNT_PRODUCT(dot(a, b))) >= 8);
        CHECK(check_products(of_cga2dc, "cga2dc rdot", OP_COUNT_PRODUCT(rdot(a, b))) >=
              8);
        CHECK(check_products(of_cga2dc, "cga2dc <<", OP_COUNT_PRODUCT(a << b)) >= 64);
        CHECK(check_products(of_cga2dc, "cga2dc >>", OP_COUNT_PRODUCT(a >> b)) >= 64);
        CHECK(check_products(of_cga2dc, "cga2dc cmt", OP_COUNT_PRODUCT(cmt(a, b))) >= 26);
        CHECK(check_products(of_cga2dc, "cga2dc rgpr", OP_COUNT_PRODUCT(rgpr(a, b))) >=
              64);
        CHECK(check_products(of_cga2dc, "cga2dc rcmt", OP_COUNT_PRODUCT(rcmt(a, b))) >=
              26);
        CHECK(check_products(of_cga2dc, "cga2dc twdg1", OP_COUNT_PRODUCT(twdg1(a, b))) >=
              10);
        CHECK(check_products(of_cga2dc, "cga2dc rtwdg1",
                             OP_COUNT_PRODUCT(rtwdg1(a, b))) >= 10);

        op_count::types<scalar3dc, vec3dc, bivec3dc, trivec3dc, quadvec3dc, pscalar3dc,
                        mvec3dc_e, mvec3dc_u, mvec3dc> const of_cga3dc;
        CHECK(check_products(of_cga3dc, "cga3dc geometric", OP_COUNT_PRODUCT(a * b)) >=
              81);
        CHECK(check_products(of_cga3dc, "cga3dc wdg", OP_COUNT_PRODUCT(wdg(a, b))) >= 81);
        CHECK(check_products(of_cga3dc, "cga3dc rwdg", OP_COUNT_PRODUCT(rwdg(a, b))) >=
              81);
        CHECK(check_products(of_cga3dc, "cga3dc dot", OP_COUNT_PRODUCT(dot(a, b))) >= 9);
        CHECK(check_products(of_cga3dc, "cga3dc rdot", OP_COUNT_PRODUCT(rdot(a, b))) >=
              9);
        CHECK(check_products(of_cga3dc, "cga3dc <<", OP_COUNT_PRODUCT(a << b)) >= 81);
        CHECK(check_products(of_cga3dc, "cga3dc >>", OP_COUNT_PRODUCT(a >> b)) >= 81);
        CHECK(check_products(of_cga3dc, "cga3dc cmt", OP_COUNT_PRODUCT(cmt(a, b))) >= 37);
        CHECK(check_products(of_cga3dc, "cga3dc rgpr", OP_COUNT_PRODUCT(rgpr(a, b))) >=
              81);
        CHECK(check_products(of_cga3dc, "cga3dc rcmt", OP_COUNT_PRODUCT(rcmt(a, b))) >=
              37);
        CHECK(check_products(of_cga3dc, "cga3dc twdg1", OP_COUNT_PRODUCT(twdg1(a, b))) >=
              10);
        CHECK(check_products(of_cga3dc, "cga3dc rtwdg1",
                             OP_COUNT_PRODUCT(rtwdg1(a, b))) >= 6);
    }

    TEST_CASE("cga2dc / cga3dc: a line far from the origin, and the turn about it")
    {
        sandwich_forms::draws d;
        auto const r = [&] { return d.integer(); };
        auto const u = [&] { return value_t(d.real()); };

        // the line is the join of two of its points with the point at infinity: on
        // integers, where nothing is rounded, number by number
        auto const join2 = [](vec2d const& p, vec2d const& v) {
            return trivec2dc(wdg(wdg(round_point2dc(p.x, p.y, value_t(0.0)),
                                     round_point2dc(p.x + v.x, p.y + v.y, value_t(0.0))),
                                 vec2dc(0.0, 0.0, 0.0, 1.0)));
        };
        auto const join3 = [](vec3d const& p, vec3d const& v) {
            return trivec3dc(
                wdg(wdg(round_point3dc(p.x, p.y, p.z, value_t(0.0)),
                        round_point3dc(p.x + v.x, p.y + v.y, p.z + v.z, value_t(0.0))),
                    vec3dc(0.0, 0.0, 0.0, 0.0, 1.0)));
        };
        for (int k = 0; k < 200; ++k) {
            vec2d const p2(r(), r()), v2(r(), r());
            CHECK(sandwich_forms::same_numbers(line2dc(p2, v2), join2(p2, v2)));
            vec3d const p3(r(), r(), r()), v3(r(), r(), r());
            CHECK(sandwich_forms::same_numbers(line3dc(p3, v3), join3(p3, v3)));
        }
        value_t const one(1.0), zero(0.0);
        CHECK(line3dc(one, one, one, zero, zero, zero) == trivec3dc{}); // no direction
        CHECK_THROWS_WITH_AS(get_rotation(one, one, one, zero, zero, zero, one),
                             doctest::Contains("rotation axis direction"),
                             std::runtime_error);
        // a distance is no reason to refuse an axis
        CHECK_NOTHROW(get_rotation(value_t(1.0e12), one, one, zero, zero, one, one));

        // Far away: the direction is the one that was given, and a turn about the line
        // takes a point beside it to its place within a few units of rounding of the
        // distance. Every second line points at the origin, or nearly: its moment is
        // small, and what the join leaves of it is no blade for rexp()
        double const eps_v = double(std::numeric_limits<value_t>::epsilon());
        for (double const dist :
             {1.0e2, 1.0e3, 1.0e4, double(per_precision(1.0e6, 1.0e4))}) {
            CAPTURE(dist);
            double worst = 0.0, worst_join = 0.0;
            int refused_join = 0;
            for (int k = 0; k < 300; ++k) {
                vec3d const v(u(), u(), u());
                double const len = std::sqrt(double(hd::ga::detail::coeff_sq(v)));
                if (len < 0.1) continue;
                bool const aimed = k % 2 == 1;
                auto const at = [&](value_t c) {
                    return value_t(aimed ? dist * double(c) + double(u())
                                         : dist * double(u()));
                };
                vec3d const p(at(v.x), at(v.y), at(v.z));
                vec3d const q(p.x + u(), p.y + u(), p.z + u());
                value_t const theta = value_t(3.0) * u();
                trivec3dc const l = line3dc(p, v);
                CHECK(vec3d(l.vx, l.vy, l.vz) == v);

                // the turned point by the axis and the angle, in double
                double const c = std::cos(double(theta)), s = std::sin(double(theta));
                double const e[3] = {double(v.x) / len, double(v.y) / len,
                                     double(v.z) / len};
                double const w[3] = {double(q.x) - double(p.x), double(q.y) - double(p.y),
                                     double(q.z) - double(p.z)};
                double const ew = e[0] * w[0] + e[1] * w[1] + e[2] * w[2];
                double const want[3] = {
                    double(p.x) + c * w[0] + s * (e[1] * w[2] - e[2] * w[1]) +
                        (1.0 - c) * ew * e[0],
                    double(p.y) + c * w[1] + s * (e[2] * w[0] - e[0] * w[2]) +
                        (1.0 - c) * ew * e[1],
                    double(p.z) + c * w[2] + s * (e[0] * w[1] - e[1] * w[0]) +
                        (1.0 - c) * ew * e[2]};
                auto const off = [&](MVec3dc_U<double> const& M) {
                    double const x = double(q.x), y = double(q.y), z = double(q.z);
                    // not by position(): in float it takes a point beyond 3.7e3 for the
                    // point at infinity
                    auto const o = transform(
                        Vec3dc<double>(x, y, z, 1.0, 0.5 * (x * x + y * y + z * z)), M);
                    double const dx = o.x / o.w - want[0], dy = o.y / o.w - want[1],
                                 dz = o.z / o.w - want[2];
                    return std::sqrt(dx * dx + dy * dy + dz * dz) / (eps_v * dist);
                };
                worst = std::max(worst, off(MVec3dc_U<double>(get_rotation(
                                            p.x, p.y, p.z, v.x, v.y, v.z, theta))));
                // the same turn about the join
                try {
                    mvec3dc_u const M = rexp(
                        trivec3dc(value_t(0.5) * theta / value_t(len) * join3(p, v)));
                    worst_join = std::max(worst_join, off(MVec3dc_U<double>(M)));
                }
                catch (std::invalid_argument const&) {
                    ++refused_join;
                }
            }
            INFO("largest error, in eps times the distance: "
                 << worst << ", of the join " << worst_join << ", refused "
                 << refused_join);
            CHECK(worst < 10.0);
            CHECK(worst_join > 0.1 * dist); // the error the join made grew with dist^2
            if (dist > 5.0e2) CHECK(refused_join > 50);
        }
    }

    TEST_CASE("cga3dc: the join of three points, exactly and far from the origin")
    {
        // on integers it is the wedge product, number by number, for any weights, zero
        // and negative ones included, and for round points of any radius
        sandwich_forms::draws d;
        auto const r = [&] { return d.integer(); };
        auto const w = [&] {
            return value_t(int(double(d.integer()) / 3.0));
        }; // -3 ... 3
        std::size_t off = 0;
        for (int k = 0; k < 3000; ++k) {
            vec3dc const P(r(), r(), r(), w(), r()), Q(r(), r(), r(), w(), r()),
                R(r(), r(), r(), w(), r());
            off += !sandwich_forms::same_numbers(join(P, Q, R), wdg(wdg(P, Q), R));
            // with the point at infinity: the line, by its points or by a direction
            vec3d const p(r(), r(), r()), v(r(), r(), r());
            vec3dc const A = round_point3dc(p, value_t(0.0));
            vec3dc const B =
                round_point3dc(vec3d(p.x + v.x, p.y + v.y, p.z + v.z), value_t(0.0));
            off += !sandwich_forms::same_numbers(
                join(A, B, vec3dc(0.0, 0.0, 0.0, 0.0, 1.0)), line3dc(p, v));
        }
        CHECK(off == 0);

        // Points 1 apart, far away: the circle's distance from its points, in float, read
        // in double, in units of rounding times the square of the distance, which is
        // what the coefficients can hold; the two products one after the other miss them
        // by more, and some give no real circle
        double const eps_f = double(std::numeric_limits<float>::epsilon());
        auto const u = [&] { return d.real(); };
        struct number3 {
            double x, y, z;
        };
        for (double const dist : {1.0e2, 1.0e3}) {
            CAPTURE(dist);
            double worst = 0.0, worst_wdg = 0.0;
            int none = 0, none_wdg = 0;
            for (int k = 0; k < 300; ++k) {
                double const o[3] = {dist * u(), dist * u(), dist * u()};
                auto const point = [&](double x, double y, double z) {
                    return Vec3d<float>(float(o[0] + x + 0.2 * u()),
                                        float(o[1] + y + 0.2 * u()),
                                        float(o[2] + z + 0.2 * u()));
                };
                Vec3d<float> const p[3] = {point(1.0, 0.0, 0.0), point(0.0, 1.0, 0.0),
                                           point(0.0, 0.0, 1.0)};
                auto const A = round_point3dc(p[0], 0.0f), B = round_point3dc(p[1], 0.0f),
                           C = round_point3dc(p[2], 0.0f);
                auto const beside = [&](TriVec3dc<float> const& circle, int& without) {
                    TriVec3dc<double> const c(circle);
                    double const r_sq = radius_sq(c);
                    if (!(r_sq > 0.0)) {
                        ++without;
                        return 0.0;
                    }
                    Vec3dc<double> const m = cen(c);
                    double const n = std::sqrt(c.px * c.px + c.py * c.py + c.pz * c.pz);
                    double most = 0.0;
                    for (Vec3d<float> const& q : p) {
                        number3 const e{double(q.x) - m.x / m.w, double(q.y) - m.y / m.w,
                                        double(q.z) - m.z / m.w};
                        double const up = (c.px * e.x + c.py * e.y + c.pz * e.z) / n;
                        double const out = std::sqrt(
                            std::max(0.0, e.x * e.x + e.y * e.y + e.z * e.z - up * up));
                        most = std::max(most, std::hypot(up, out - std::sqrt(r_sq)));
                    }
                    return most / (eps_f * dist * dist);
                };
                worst = std::max(worst, beside(join(A, B, C), none));
                worst_wdg = std::max(
                    worst_wdg, beside(TriVec3dc<float>(wdg(wdg(A, B), C)), none_wdg));
            }
            INFO("join " << worst << ", without a radius " << none << "; wdg "
                         << worst_wdg << ", without a radius " << none_wdg);
            CHECK(none == 0);
            CHECK(worst < 5.0);
            CHECK(worst_wdg > 0.1 * dist);
            if (dist > 5.0e2) CHECK(none_wdg > 0);
        }
    }

    TEST_CASE("cga2dc / cga3dc: every form of a transformation is the sandwich, exactly")
    {
        // for any numbers in the motor, no versors, and in the object
        sandwich_forms::draws d;
        auto const r = [&] { return d.integer(); };
        auto const one = [](auto const& x, auto const& M) { return transform(x, M); };
        auto const list = one;
        auto const into = [](auto in, auto const& M, auto out) { transform(in, M, out); };
        auto const check = [&](auto motor, auto object, auto grade) {
            auto const two = [&](auto const& x, auto const& M) {
                return grade(rgpr(rgpr(M, x), rrev(M)));
            };
            CHECK(sandwich_forms::exact(motor, object, two, one, list, into).none());
        };
        auto const g1 = [](auto const& X) { return gr1(X); };
        auto const g2 = [](auto const& X) { return gr2(X); };
        auto const g3 = [](auto const& X) { return gr3(X); };
        auto const g4 = [](auto const& X) { return gr4(X); };

        auto const motor2 = [&] {
            return mvec2dc_e(r(), r(), r(), r(), r(), r(), r(), r());
        };
        check(motor2, [&] { return vec2dc(r(), r(), r(), r()); }, g1);
        check(motor2, [&] { return bivec2dc(r(), r(), r(), r(), r(), r()); }, g2);
        check(motor2, [&] { return trivec2dc(r(), r(), r(), r()); }, g3);

        auto const motor3 = [&] {
            return mvec3dc_u(r(), r(), r(), r(), r(), r(), r(), r(), r(), r(), r(), r(),
                             r(), r(), r(), r());
        };
        check(motor3, [&] { return vec3dc(r(), r(), r(), r(), r()); }, g1);
        check(
            motor3,
            [&] { return bivec3dc(r(), r(), r(), r(), r(), r(), r(), r(), r(), r()); },
            g2);
        check(
            motor3,
            [&] { return trivec3dc(r(), r(), r(), r(), r(), r(), r(), r(), r(), r()); },
            g3);
        check(motor3, [&] { return quadvec3dc(r(), r(), r(), r(), r()); }, g4);
    }

    TEST_CASE("cga2dc / cga3dc: a motor is the matrix of a Moebius map")
    {
        // the product of two motors is the product of their matrices, for any numbers,
        // and a point x goes to (a x + b) (c x + d)^-1
        sandwich_forms::draws d;
        auto const r = [&] { return d.integer(); };
        auto const u = [&] { return value_t(d.real()); };

        using complex = std::complex<value_t>;
        struct matrix2 {
            complex a, b, c, d;
            explicit matrix2(mvec2dc_e const& M)
            {
                hd::ga::detail::moebius_map2dc<value_t> const A(M);
                a = {A.ar, A.ai};
                b = {A.br, A.bi};
                c = {A.cr, A.ci};
                d = {A.dr, A.di};
            }
        };
        for (int k = 0; k < 50; ++k) {
            mvec2dc_e const M1(r(), r(), r(), r(), r(), r(), r(), r());
            mvec2dc_e const M2(r(), r(), r(), r(), r(), r(), r(), r());
            matrix2 const A(M1), B(M2), C(rgpr(M1, M2));
            CHECK(C.a == A.a * B.a + A.b * B.c);
            CHECK(C.b == A.a * B.b + A.b * B.d);
            CHECK(C.c == A.c * B.a + A.d * B.c);
            CHECK(C.d == A.c * B.b + A.d * B.d);
        }
        mvec2dc_e const M(rgpr(
            get_translation(value_t(0.7), value_t(-0.4)),
            mvec2dc_e(rgpr(get_rotation(value_t(0.3), value_t(1.1), value_t(0.8)),
                           get_dilation(value_t(-0.5), value_t(0.2), value_t(1.7))))));
        matrix2 const A(M);
        for (int k = 0; k < 20; ++k) {
            complex const z(u(), u());
            vec2d const p =
                position(transform(round_point2dc(z.real(), z.imag(), value_t(0.0)), M));
            complex const w = (A.a * z + A.b) / (A.c * z + A.d);
            CHECK(std::abs(complex(p.x, p.y) - w) < per_precision(1.0e-14, 2.0e-6));
        }

        // in space with quaternions
        using quat = hd::ga::detail::quaternion<value_t>;
        auto const mul = [](quat const& p, quat const& q) {
            return quat{p.w * q.w - p.x * q.x - p.y * q.y - p.z * q.z,
                        p.w * q.x + p.x * q.w + p.y * q.z - p.z * q.y,
                        p.w * q.y - p.x * q.z + p.y * q.w + p.z * q.x,
                        p.w * q.z + p.x * q.y - p.y * q.x + p.z * q.w};
        };
        auto const add = [](quat const& p, quat const& q) {
            return quat{p.w + q.w, p.x + q.x, p.y + q.y, p.z + q.z};
        };
        auto const off = [](quat const& p, quat const& q) {
            return std::max({std::abs(p.w - q.w), std::abs(p.x - q.x),
                             std::abs(p.y - q.y), std::abs(p.z - q.z)});
        };
        using map3 = hd::ga::detail::moebius_map3dc<value_t>;
        auto const draw = [&] {
            return mvec3dc_u(r(), r(), r(), r(), r(), r(), r(), r(), r(), r(), r(), r(),
                             r(), r(), r(), r());
        };
        for (int k = 0; k < 50; ++k) {
            mvec3dc_u const M1 = draw(), M2 = draw();
            map3 const P(M1), Q(M2), R(mvec3dc_u(rgpr(M1, M2)));
            CHECK(off(R.a, add(mul(P.a, Q.a), mul(P.b, Q.c))) == value_t(0.0));
            CHECK(off(R.b, add(mul(P.a, Q.b), mul(P.b, Q.d))) == value_t(0.0));
            CHECK(off(R.c, add(mul(P.c, Q.a), mul(P.d, Q.c))) == value_t(0.0));
            CHECK(off(R.d, add(mul(P.c, Q.b), mul(P.d, Q.d))) == value_t(0.0));
        }
        mvec3dc_u const N(
            rgpr(get_transversion(value_t(0.1), value_t(-0.2), value_t(0.15)),
                 mvec3dc_u(rgpr(
                     get_translation(value_t(0.7), value_t(-0.4), value_t(0.2)),
                     get_rotation(value_t(0.3), value_t(1.1), value_t(0.0), value_t(0.2),
                                  value_t(-1.0), value_t(0.5), value_t(0.8))))));
        map3 const B(N);
        for (int k = 0; k < 20; ++k) {
            quat const x{value_t(0.0), u(), u(), u()};
            vec3d const p =
                position(transform(round_point3dc(x.x, x.y, x.z, value_t(0.0)), N));
            // y (c x + d) = a x + b
            quat const y{value_t(0.0), p.x, p.y, p.z};
            CHECK(off(mul(y, add(mul(B.c, x), B.d)), add(mul(B.a, x), B.b)) <
                  per_precision(1.0e-14, 4.0e-6));
        }
    }

    TEST_CASE("cga2dc / cga3dc: what the forms of a transformation lose to rounding")
    {
        // a rotation, a translation and a dilation one after the other, in units of
        // float's epsilon, root mean square: two products / one object / a list of them
        sandwich_forms::draws d;
        auto const r = [&] { return d.real(); };
        auto const f = [&] { return float(r()); };
        auto const one = [](auto const& x, auto const& M) { return transform(x, M); };
        auto const report = [](char const* object, sandwich_forms::losses const& l) {
            INFO(object << ": rms " << l.two.rms() << " " << l.one.rms() << " "
                        << l.list.rms() << ", largest " << l.two.worst << " "
                        << l.one.worst << " " << l.list.worst);
            CHECK(l.one.rms() < 1.4 * l.two.rms());
            CHECK(l.list.rms() < 2.5 * l.two.rms());
        };
        auto const motor2 = [&] {
            return MVec2dc_E<float>(MVec2dc_E<double>(
                rgpr(MVec2dc_E<double>(rgpr(get_translation(r(), r()),
                                            get_rotation(r(), r(), 3.0 * r()))),
                     get_dilation(r(), r(), std::exp(r())))));
        };
        report("2D round point",
               sandwich_forms::rounding<MVec2dc_E<double>, Vec2dc<double>>(
                   motor2, [&] { return Vec2dc<float>(f(), f(), f(), f()); },
                   [](auto const& x, auto const& M) {
                       return gr1(rgpr(rgpr(M, x), rrev(M)));
                   },
                   one, one));
        report("2D dipole",
               sandwich_forms::rounding<MVec2dc_E<double>, BiVec2dc<double>>(
                   motor2, [&] { return BiVec2dc<float>(f(), f(), f(), f(), f(), f()); },
                   [](auto const& x, auto const& M) {
                       return gr2(rgpr(rgpr(M, x), rrev(M)));
                   },
                   one, one));
        auto const motor3 = [&] {
            return MVec3dc_U<float>(MVec3dc_U<double>(
                rgpr(MVec3dc_U<double>(
                         rgpr(get_translation(r(), r(), r()),
                              get_rotation(r(), r(), r(), 1.0, r(), r(), 3.0 * r()))),
                     get_dilation(r(), r(), r(), std::exp(r())))));
        };
        report("3D round point",
               sandwich_forms::rounding<MVec3dc_U<double>, Vec3dc<double>>(
                   motor3, [&] { return Vec3dc<float>(f(), f(), f(), f(), f()); },
                   [](auto const& x, auto const& M) {
                       return gr1(rgpr(rgpr(M, x), rrev(M)));
                   },
                   one, one));
        report("3D circle",
               sandwich_forms::rounding<MVec3dc_U<double>, TriVec3dc<double>>(
                   motor3,
                   [&] {
                       return TriVec3dc<float>(f(), f(), f(), f(), f(), f(), f(), f(),
                                               f(), f());
                   },
                   [](auto const& x, auto const& M) {
                       return gr3(rgpr(rgpr(M, x), rrev(M)));
                   },
                   one, one));

        // under a large dilation the two products leave the image's weight as a small
        // difference; the motor's matrix has e^(zeta/2) and e^(-zeta/2) in it. The error
        // of a point's position, relative to its distance, in float's epsilon
        double const eps_f = double(std::numeric_limits<float>::epsilon());
        double of_two = 0.0, of_one = 0.0;
        int const n = 400;
        for (int i = 0; i < n; ++i) {
            MVec3dc_U<float> const M(get_dilation(r(), r(), r(), 100.0));
            MVec3dc_U<double> const Md(M);
            double const x = r(), y = r(), z = r();
            Vec3dc<float> const P{float(x), float(y), float(z), 1.0f,
                                  float(0.5 * (x * x + y * y + z * z))};
            Vec3d<double> const want = position(
                Vec3dc<double>(gr1(rgpr(rgpr(Md, Vec3dc<double>(P)), rrev(Md)))));
            auto const error_sq = [&](Vec3dc<float> const& Q) {
                Vec3d<double> const off = position(Vec3dc<double>(Q)) - want;
                using hd::ga::detail::coeff_sq;
                return double(coeff_sq(off)) / double(coeff_sq(want)) / (eps_f * eps_f);
            };
            of_two += error_sq(Vec3dc<float>(gr1(rgpr(rgpr(M, P), rrev(M)))));
            of_one += error_sq(transform(P, M));
        }
        INFO("dilation by 100: rms " << std::sqrt(of_two / n) << " "
                                     << std::sqrt(of_one / n));
        CHECK(std::sqrt(of_one / n) < 2.0);
        CHECK(std::sqrt(of_one / n) < 0.1 * std::sqrt(of_two / n));
    }

    TEST_CASE("cga2dc / cga3dc: many objects transformed into existing memory")
    {
        mvec3dc_u const M =
            get_rotation(value_t(0.5), value_t(0.0), value_t(0.0), value_t(0.0),
                         value_t(0.0), value_t(1.0), value_t(0.6));
        std::vector<vec3dc> const p{
            round_point3dc(value_t(1.0), value_t(2.0), value_t(3.0), value_t(0.0)),
            round_point3dc(value_t(-1.0), value_t(0.5), value_t(0.0), value_t(0.0))};
        std::vector<vec3dc> out(2);
        transform(p, M, out);
        for (size_t k = 0; k < p.size(); ++k)
            CHECK(is_close(out[k], transform(p[k], M)));

        // nothing to transform is no error, memory of another size is
        std::vector<vec3dc> none;
        CHECK_NOTHROW(transform(none, M, none));
        CHECK_THROWS_WITH_AS(transform(p, M, none),
                             doctest::Contains("transform: the memory for the results"),
                             std::invalid_argument);
        mvec2dc_e const M2 = get_translation(value_t(1.0), value_t(2.0));
        std::vector<trivec2dc> const c{
            circle2dc(value_t(0.0), value_t(0.0), value_t(1.0))};
        std::vector<trivec2dc> few;
        CHECK_THROWS_WITH_AS(transform(c, M2, few),
                             doctest::Contains("transform: the memory for the results"),
                             std::invalid_argument);
    }

    TEST_CASE("cga2dc / cga3dc: what a transformation evaluates, for one and for many")
    {
        using op_count::batch_ops, op_count::count, op_count::count_batch;
        using op_count::general, op_count::of, op_count::ops;

        // one object: the motor as a 2 x 2 matrix of complex numbers or quaternions; a
        // list of them: by the motor's matrix for that kind of object, built once
        auto const many = [](auto const& x, auto const& M) {
            return count_batch([&](std::size_t n) {
                return transform(std::vector<std::remove_cvref_t<decltype(x)>>(n, x), M);
            });
        };
        auto const M2 = general<mvec2dc_e>();
        CHECK(count([&] { return transform(general<vec2dc>(), M2); }) == ops{40, 35});
        CHECK(count([&] { return transform(general<bivec2dc>(), M2); }) == ops{56, 50});
        CHECK(count([&] { return transform(general<trivec2dc>(), M2); }) == ops{40, 35});
        CHECK(many(general<vec2dc>(), M2).once == ops{32, 28});
        CHECK(many(general<vec2dc>(), M2).each == ops{16, 12});
        CHECK(many(general<bivec2dc>(), M2).once == ops{36, 28});
        CHECK(many(general<bivec2dc>(), M2).each == ops{36, 30});
        CHECK(many(general<trivec2dc>(), M2).once == ops{32, 28});
        CHECK(many(general<trivec2dc>(), M2).each == ops{16, 12});

        auto const M = general<mvec3dc_u>();
        CHECK(count([&] { return transform(general<vec3dc>(), M); }) == ops{104, 96});
        CHECK(count([&] { return transform(general<bivec3dc>(), M); }) == ops{192, 181});
        CHECK(count([&] { return transform(general<trivec3dc>(), M); }) == ops{192, 181});
        CHECK(count([&] { return transform(general<quadvec3dc>(), M); }) == ops{104, 96});
        CHECK(many(general<vec3dc>(), M).once == ops{96, 169});
        CHECK(many(general<vec3dc>(), M).each == ops{25, 20});
        CHECK(many(general<bivec3dc>(), M).once == ops{160, 512});
        CHECK(many(general<bivec3dc>(), M).each == ops{100, 90});
        CHECK(many(general<trivec3dc>(), M).once == ops{160, 512});
        CHECK(many(general<trivec3dc>(), M).each == ops{100, 90});
        CHECK(many(general<quadvec3dc>(), M).once == ops{96, 169});
        CHECK(many(general<quadvec3dc>(), M).each == ops{25, 20});
    }
}
