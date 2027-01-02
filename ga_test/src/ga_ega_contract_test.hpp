// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <type_traits>
#include <vector>

#include "doctest/doctest.h"

#include "ga/ga_ega.hpp"

#include "ga_test_arith_check.hpp"
#include "ga_test_crosscheck.hpp" // xcheck::rng, rnd
#include "ga_test_matrix_views.hpp"
#include "ga_test_op_count.hpp"
#include "ga_test_sandwich_forms.hpp"
#include "ga_test_tolerance.hpp" // scaled_tol, per_precision, value_t_is_double
#include "ga_test_transwedge.hpp"

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::ega; // use specific operations of EGA (Euclidean GA)

/////////////////////////////////////////////////////////////////////////////////////////
// EGA contracts: the arithmetic of every value type, and the operations of
// ga_ega{2,3}d_ops*.hpp that the topical tests did not reach, each pinned against an
// independently known answer
/////////////////////////////////////////////////////////////////////////////////////////

// what the overloads for a matrix in foreign memory accept, asked of the compiler
template <typename View>
concept rotor_from_view = requires(View const v) { get_rotor_from_matrix(v); };
template <typename View>
concept polar_from_view = requires(View const v) { polar_decomposition(v); };

TEST_SUITE("EGA contracts")
{
    TEST_CASE("ega2d: arithmetic contract of every value type")
    {
        arith_check::check<scalar2d>("scalar2d");
        arith_check::check<vec2d>("vec2d");
        arith_check::check<pscalar2d>("pscalar2d");
        arith_check::check<mvec2d_e>("mvec2d_e");
        arith_check::check<mvec2d>("mvec2d");
    }

    TEST_CASE("ega2d: an even multivector is built from (scalar, pseudoscalar) only")
    {
        static_assert(std::is_constructible_v<mvec2d_e, scalar2d, pscalar2d>);
        CHECK(mvec2d_e(scalar2d(1.0), pscalar2d(2.0)) == mvec2d_e(1.0, 2.0));
        // swapped parts, or parts of another algebra, do not compile
        static_assert(!std::is_constructible_v<mvec2d_e, pscalar2d, scalar2d>);
        static_assert(!std::is_constructible_v<mvec2d_e, scalar3d, pscalar3d>);
    }

    TEST_CASE("ega3d: arithmetic contract of every value type")
    {
        arith_check::check<scalar3d>("scalar3d");
        arith_check::check<vec3d>("vec3d");
        arith_check::check<bivec3d>("bivec3d");
        arith_check::check<pscalar3d>("pscalar3d");
        arith_check::check<mvec3d_e>("mvec3d_e");
        arith_check::check<mvec3d_u>("mvec3d_u");
        arith_check::check<mvec3d>("mvec3d");

        // the even multivector from a scalar and a pseudoscalar alone
        CHECK(mvec3d(scalar3d(2.0), pscalar3d(-3.0)) ==
              mvec3d(scalar3d(2.0)) + mvec3d(pscalar3d(-3.0)));
    }

    TEST_CASE("ega3d: angle between planes, and between a vector and a plane")
    {
        // the e12 plane and the e23 plane meet at a right angle; e12 against a plane
        // tilted by 30 deg about e1 encloses 30 deg
        value_t const a = deg2rad(30.0);
        bivec3d const tilted = wdg(e1_3d, vec3d(0.0, std::cos(a), std::sin(a)));
        CHECK(angle(e12_3d, e23_3d) == doctest::Approx(pi / 2));
        CHECK(angle(e12_3d, tilted) == doctest::Approx(a));
        CHECK(angle(e12_3d, e12_3d) == doctest::Approx(0.0));

        // a vector against a plane: the SIGNED angle between the line and the plane, the
        // same in both argument orders -- 0 in the plane, +pi/2 along its normal
        // cmpl(e12) = e3, -pi/2 against it, so the range is [-pi/2, pi/2]; reversing
        // the vector or the plane flips the sign
        vec3d const v(std::cos(a), 0.0, std::sin(a)); // 30 deg out of the e12 plane
        CHECK(angle(v, e12_3d) == doctest::Approx(a));
        CHECK(angle(e12_3d, v) == doctest::Approx(a));
        CHECK(angle(-v, e12_3d) == doctest::Approx(-a));
        CHECK(angle(e12_3d, -v) == doctest::Approx(-a));
        CHECK(angle(v, -e12_3d) == doctest::Approx(-a));
        CHECK(angle(e3_3d, e12_3d) == doctest::Approx(pi / 2));
        CHECK(angle(-e3_3d, e12_3d) == doctest::Approx(-pi / 2));
        CHECK(angle(e1_3d, e12_3d) == doctest::Approx(0.0));
        // scale-free, and pi/2 minus the angle to the plane's normal for every pair
        CHECK(angle(5.0 * v, 0.25 * e12_3d) == doctest::Approx(a));
        vec3d const w(0.3, -1.7, -0.6);
        bivec3d const B(-0.8, 0.4, 1.1);
        CHECK(angle(w, B) == doctest::Approx(pi / 2 - angle(w, vec3d(cmpl(B)))));
        CHECK(angle(-w, B) == doctest::Approx(pi / 2 - angle(-w, vec3d(cmpl(B)))));
    }

    TEST_CASE("the sign of a scalar type; scalars between float and double")
    {
        // sign() is never zero, for the strong scalar types as for a number
        CHECK(sign(scalar3d(-2.0)) == value_t(-1.0));
        CHECK(sign(scalar3d(0.0)) == value_t(1.0));
        CHECK(sign(pscalar2d(0.5)) == value_t(1.0));
        // a scalar converts to the other precision under the same tag; the conversion to
        // a plain number of another type is explicit
        Scalar3d<float> const f(1.5f);
        Scalar3d<double> const d(f);
        CHECK(double(d) == 1.5);
        CHECK(double(f) == 1.5);
        CHECK(float(Scalar3d<double>(0.1)) == 0.1f);
        CHECK(float(Scalar3d<float>(Scalar3d<double>(0.1))) == 0.1f);
        static_assert(!std::is_convertible_v<Scalar3d<float>, double>);
        static_assert(!std::is_convertible_v<Scalar3d<float>, PScalar3d<double>>);
    }

    TEST_CASE("ega2d / ega3d: every form of a rotation is the sandwich, exactly")
    {
        sandwich_forms::draws d;
        auto const r = [&] { return d.integer(); };
        auto const one = [](auto const& x, auto const& R) { return rotate(x, R); };
        auto const list = one;
        auto const into = [](auto in, auto const& R, auto out) { rotate(in, R, out); };

        auto const rotor2 = [&] { return mvec2d_e(scalar2d(r()), pscalar2d(r())); };
        auto const rotor3 = [&] {
            return mvec3d_e(scalar3d(r()), bivec3d(r(), r(), r()));
        };
        CHECK(sandwich_forms::exact(
                  rotor2, [&] { return vec2d(r(), r()); },
                  [](vec2d const& v, mvec2d_e const& R) { return R * v * rev(R); }, one,
                  list, into)
                  .none());
        CHECK(sandwich_forms::exact(
                  rotor3, [&] { return vec3d(r(), r(), r()); },
                  [](vec3d const& v, mvec3d_e const& R) { return gr1(R * v * rev(R)); },
                  one, list, into)
                  .none());
        CHECK(sandwich_forms::exact(
                  rotor3, [&] { return bivec3d(r(), r(), r()); },
                  [](bivec3d const& B, mvec3d_e const& R) { return gr2(R * B * rev(R)); },
                  one, list, into)
                  .none());

        // a full multivector turns grade by grade
        std::size_t off = 0;
        for (int k = 0; k < 200; ++k) {
            mvec2d_e const R2 = rotor2();
            mvec2d const M2(r(), r(), r(), r());
            off +=
                !sandwich_forms::same_numbers(rotate(M2, R2), mvec2d(R2 * M2 * rev(R2)));
            mvec3d_e const R3 = rotor3();
            mvec3d const M3(r(), r(), r(), r(), r(), r(), r(), r());
            off +=
                !sandwich_forms::same_numbers(rotate(M3, R3), mvec3d(R3 * M3 * rev(R3)));
        }
        CHECK(off == 0);
    }

    TEST_CASE("ega3d: what the forms of a rotation lose to rounding")
    {
        // the two products in float are off by 0.43 of float's epsilon (root mean
        // square), one vector rotated by the same and a list of them by 0.46; without
        // fused multiply-add all three by 0.5
        sandwich_forms::draws d;
        auto const r = [&] { return d.real(); };
        auto const l = sandwich_forms::rounding<MVec3d_E<double>, Vec3d<double>>(
            [&] { return MVec3d_E<float>(exp(BiVec3d<double>(r(), r(), r()))); },
            [&] { return Vec3d<float>(Vec3d<double>(r(), r(), r())); },
            [](auto const& v, auto const& R) { return gr1(R * v * rev(R)); },
            [](auto const& v, auto const& R) { return rotate(v, R); },
            [](auto const& vs, auto const& R) { return rotate(vs, R); });
        INFO("rms " << l.two.rms() << " " << l.one.rms() << " " << l.list.rms()
                    << ", largest " << l.two.worst << " " << l.one.worst << " "
                    << l.list.worst);
        CHECK(l.one.rms() < 1.2 * l.two.rms());
        CHECK(l.list.rms() < 1.2 * l.two.rms());
        CHECK(l.one.worst < 4.0);
        CHECK(l.list.worst < 4.0);
    }

    TEST_CASE("ega2d / ega3d: many vectors rotated into existing memory")
    {
        mvec3d_e const R = get_rotor(e12_3d, deg2rad(40.0));
        std::vector<vec3d> const v{e1_3d, e2_3d, vec3d(1.0, -2.0, 0.5)};

        // from and into a std::vector, an array, a part of one
        std::vector<vec3d> out(3);
        rotate(v, R, out);
        std::array<vec3d, 5> part{};
        rotate(v, R, std::span(part).subspan(1, 3));
        for (size_t k = 0; k < v.size(); ++k) {
            CHECK(out[k] == rotate(v[k], R));
            CHECK(part[k + 1] == out[k]);
        }
        CHECK(part[0] == vec3d{});
        CHECK(part[4] == vec3d{});

        // nothing to rotate is no error, memory of another size is
        std::vector<vec3d> none;
        CHECK_NOTHROW(rotate(none, R, none));
        CHECK_THROWS_WITH_AS(rotate(v, R, none),
                             doctest::Contains("rotate: the memory for the results"),
                             std::invalid_argument);
        mvec2d_e const R2 = get_rotor(I_2d, deg2rad(40.0));
        std::vector<vec2d> two(2);
        CHECK_THROWS_AS(rotate(std::vector<vec2d>(3), R2, two), std::invalid_argument);
    }

    TEST_CASE("ega3d: rotate on a list of bivectors is rotate, element-wise")
    {
        auto const R = get_rotor(e12_3d, deg2rad(40.0));
        std::vector<bivec3d> const B{e23_3d, e31_3d, e12_3d, bivec3d(1.0, -2.0, 0.5)};
        auto const rotated = rotate(B, R);
        REQUIRE(rotated.size() == B.size());
        for (size_t i = 0; i < B.size(); ++i)
            CHECK(rotated[i] == rotate(B[i], R));
    }

    TEST_CASE("ega: is_close on scalars, pseudoscalars and even multivectors")
    {
        // a relative tolerance: a difference of 1e-14 is close at any scale, 1e-6 is not
        CHECK(is_close(scalar2d(3.0), scalar2d(3.0 + scaled_tol(3.0e-14))));
        CHECK_FALSE(is_close(scalar2d(3.0), scalar2d(3.0 + scaled_tol(3.0e-6))));
        CHECK(
            is_close(pscalar2d(-2.0e6), pscalar2d(-2.0e6 * (1.0 + scaled_tol(1.0e-14)))));
        CHECK_FALSE(is_close(pscalar2d(1.0), pscalar2d(-1.0)));
        CHECK(is_close(mvec2d_e(1.0, -2.0), mvec2d_e(1.0, -2.0 + 1.0e-14)));
        CHECK_FALSE(is_close(mvec2d_e(1.0, -2.0), mvec2d_e(1.0, 2.0)));
        // a tolerance can be widened explicitly
        CHECK(is_close(mvec2d_e(1.0, -2.0), mvec2d_e(1.0, -2.001), 1.0e-3));

        CHECK(is_close(scalar3d(3.0), scalar3d(3.0 + 3.0e-14)));
        CHECK_FALSE(is_close(scalar3d(3.0), scalar3d(3.1)));
        CHECK(is_close(pscalar3d(0.5), pscalar3d(0.5 + 1.0e-15)));
        CHECK_FALSE(is_close(pscalar3d(0.5), pscalar3d(0.6)));
        mvec3d_e const R = get_rotor(e12_3d, 0.3);
        CHECK(is_close(R, R * (1.0 + 1.0e-14)));
        CHECK_FALSE(is_close(R, -R)); // the same rotation, but not the same value
    }

    TEST_CASE("ega2d / ega3d: an angle is read to rounding at every size")
    {
        // Two directions in a plane in general position, t apart, of lengths 3 and 0.2.
        // At t = sqrt(eps) / 10 the cosine rounds to 1: read off the cosine alone the
        // angle was 0 or some 1e-8, and lost digits like eps / t above that (the forms
        // before 2026-12-24, kept here as the falsifier). Every error is absolute.
        value_t const eps1 = std::numeric_limits<value_t>::epsilon();
        value_t const tiny = value_t(0.1) * std::sqrt(eps1);
        value_t const tol = value_t(8.0) * eps1;
        auto const acos_form = [](value_t c) {
            return std::acos(std::clamp(c, value_t(-1.0), value_t(1.0)));
        };
        mvec3d_e const R = get_rotor(bivec3d{0.3, -0.5, 0.8}, value_t(1.1));
        vec3d const f1 = rotate(e1_3d, R), f2 = rotate(e2_3d, R);
        for (value_t const t : {tiny, value_t(1.0e-3), value_t(0.7), value_t(pi / 2.0),
                                value_t(2.5), value_t(pi) - tiny}) {
            CAPTURE(t);
            vec3d const u = value_t(3.0) * f1;
            vec3d const v = value_t(0.2) * (std::cos(t) * f1 + std::sin(t) * f2);
            CHECK(std::abs(angle(u, v) - t) < tol);
            CHECK(std::abs(angle(v, u) - t) < tol);
            CHECK(std::abs(angle(dual(u), dual(v)) - t) < tol); // the planes across them
        }
        for (value_t const t : {tiny, value_t(pi) - tiny}) {
            vec3d const v = std::cos(t) * f1 + std::sin(t) * f2;
            CHECK(std::abs(acos_form(value_t(dot(f1, v)) / (nrm(f1) * nrm(v))) - t) >
                  value_t(10.0) * tol);
        }

        // ega2d reads the angle signed, and read it off the sine alone: exact near 0 and
        // pi, digits lost near +-pi/2
        value_t const a0 = 0.3;
        vec2d const a = value_t(3.0) * vec2d{std::cos(a0), std::sin(a0)};
        value_t const h = value_t(pi / 2.0);
        for (value_t const t : {tiny, h - tiny, h + tiny, value_t(2.5)}) {
            CAPTURE(t);
            vec2d const b{std::cos(a0 + t), std::sin(a0 + t)};
            CHECK(std::abs(angle(a, b) - t) < tol);
            CHECK(std::abs(angle(b, a) + t) < tol);
        }
        // opposite vectors: +pi, also where the wedge comes out as -0
        CHECK(std::abs(angle(vec2d{1.0, 0.0}, vec2d{-1.0, 0.0}) - value_t(pi)) < tol);
        CHECK(std::abs(angle(vec2d{-1.0, 0.0}, vec2d{1.0, 0.0}) - value_t(pi)) < tol);
    }

    TEST_CASE("ega2d / ega3d: a reflection has one minus sign per vector in a blade")
    {
        // the sandwich alone keeps the part along n and flips the part in the mirror
        vec2d const n2(-0.6, 0.8);
        vec2d const perp(-0.9, 1.2); // 1.5 n
        vec2d const in_mirror(2.0, 1.5);
        CHECK(is_close(vec2d(n2 * perp * n2), perp));
        CHECK(is_close(vec2d(n2 * in_mirror * n2), -in_mirror));
        CHECK(is_close(vec2d(n2 * vec2d(1.1, 2.7) * n2), vec2d(-2.9, -0.3)));
        CHECK(is_close(reflect_on(vec2d(1.1, 2.7), n2), vec2d(2.9, 0.3)));
        // a bivector takes a plus sign; in the plane its orientation turns around
        pscalar2d const A2 = wdg(vec2d(1.3, 1.6), vec2d(-0.5, 1.5));
        vec2d const a2r = reflect_on(vec2d(1.3, 1.6), n2);
        vec2d const b2r = reflect_on(vec2d(-0.5, 1.5), n2);
        CHECK(is_close(A2, pscalar2d(2.75)));
        CHECK(is_close(a2r, vec2d(1.9, 0.8)));
        CHECK(is_close(b2r, vec2d(1.3, -0.9)));
        CHECK(is_close(wdg(a2r, b2r), pscalar2d(gr2(n2 * A2 * n2))));
        CHECK(is_close(wdg(a2r, b2r), -A2));

        // x' = -n x n for a vector; between reflected factors n n = 1 cancels, so a blade
        // of k vectors is reflected with the sign (-1)^k
        vec3d const n = normalize(vec3d(0.3, -0.7, 0.5));
        vec3d const a(1.0, 2.0, 3.0);
        vec3d const b(-1.0, 0.5, 2.0);
        vec3d const c(0.2, -1.0, 1.3);
        auto const mirrored = [&n](vec3d const& x) { return vec3d(-gr1(n * x * n)); };
        vec3d const ar = mirrored(a);
        vec3d const br = mirrored(b);
        vec3d const cr = mirrored(c);
        CHECK(is_close(ar, a - 2.0 * value_t(dot(a, n)) * n));
        CHECK(is_close(ar, reflect_on(a, n)));
        CHECK(is_close(wdg(ar, br), bivec3d(gr2(n * wdg(a, b) * n))));
        CHECK(is_close(wdg(wdg(ar, br), cr), pscalar3d(-gr3(n * wdg(wdg(a, b), c) * n))));
    }

    TEST_CASE("ega3d: a product of three vectors from inner products")
    {
        // a p a = 2 (a . p) a - p for a unit vector a: half a turn about a. The two full
        // products take 21 multiplications and 13 additions, the right-hand side 7 and 5
        vec3d const a(0.8, 0.6, 0.0);
        vec3d const p(1.0, 2.0, 1.0);
        vec3d const pt(2.2, 0.4, -1.0);
        mvec3d_e const ap = a * p;
        CHECK(is_close(ap, mvec3d_e(scalar3d(2.0), bivec3d(0.6, -0.8, 1.0))));
        CHECK(is_close(vec3d(gr1(ap * a)), pt));
        CHECK(std::abs(value_t(gr3(ap * a))) < 4 * eps);
        CHECK(is_close(vec3d(2.0 * value_t(dot(a, p)) * a - p), pt));
        CHECK(is_close(rotate(p, get_rotor(bivec3d(dual(a)), pi)), pt));
        {
            using op_count::count, op_count::counted, op_count::ops, op_count::of;
            of<vec3d> const ac(0.8, 0.6, 0.0);
            of<vec3d> const pc(1.0, 2.0, 1.0);
            of<mvec3d_e> const apc = ac * pc;
            counted const s(dot(ac, pc));
            CHECK(count([&] { return ac * pc; }) == ops{9, 5});
            CHECK(count([&] { return apc * ac; }) == ops{12, 8});
            CHECK(count([&] { return dot(ac, pc); }) == ops{3, 2});
            CHECK(count([&] { return 2.0 * s * ac - pc; }) == ops{4, 3});
        }
        // a plane goes with its normal
        CHECK(is_close(bivec3d(gr2(a * bivec3d(dual(p)) * a)), bivec3d(dual(pt))));

        // different outer factors v, u: the vector part of v p u, and of the dual
        auto const kept = [](vec3d const& v, vec3d const& q, vec3d const& u) {
            return vec3d(value_t(dot(v, q)) * u + value_t(dot(u, q)) * v -
                         value_t(dot(v, u)) * q);
        };
        // unit v, u in the plane of a and p, a their bisector: the same half turn
        vec3d const w = normalize(vec3d(p - 2.0 * a));
        vec3d const v = 0.96 * a + 0.28 * w;
        vec3d const u = 0.96 * a - 0.28 * w;
        CHECK(is_close(vec3d(gr1(v * p * u)), pt));
        CHECK(is_close(kept(v, p, u), pt));
        CHECK(std::abs(value_t(gr3(v * p * u))) < 4 * eps);
        // p perpendicular to v and u: -(v . u) p, and the trivector v ^ p ^ u remains
        vec3d const q(dual(wdg(a, w)));
        CHECK(is_close(vec3d(gr1(v * q * u)), vec3d(-value_t(dot(v, u)) * q)));
        CHECK(is_close(pscalar3d(gr3(v * q * u)), wdg(wdg(v, q), u)));
        CHECK(std::abs(value_t(wdg(wdg(v, q), u))) > 0.5);
        // in general position, factors of any size
        vec3d const v1(0.3, -1.2, 0.7);
        vec3d const u1(1.1, 0.4, -0.9);
        CHECK(is_close(vec3d(gr1(v1 * p * u1)), kept(v1, p, u1)));
        CHECK(is_close(bivec3d(gr2(v1 * bivec3d(dual(p)) * u1)),
                       bivec3d(dual(kept(v1, p, u1)))));
    }

    TEST_CASE("ega2d: exp of a bivector angle is the unit complex number")
    {
        // exp(I theta) = cos(theta) + I sin(theta); its square is the double angle
        value_t const theta = 0.7;
        auto const z = exp(I_2d, theta);
        CHECK(z == mvec2d_e(std::cos(theta), std::sin(theta)));
        CHECK(z * z == exp(I_2d, 2 * theta));
        CHECK(nrm(z) == doctest::Approx(1.0));
    }

    TEST_CASE("ega2d calculus: time derivative and gradient of a travelling wave")
    {
        // u(q, t) = cos(k.q - w t), |k| = w: du/dt = w sin(ph), grad u = -sin(ph) k,
        // d2u/dt2 = -w^2 cos(ph)
        value_t const w = 1.3;
        vec2d const k(0.6 * w, 0.8 * w);
        auto wave = [&](vec2d const& q, value_t t) {
            return scalar2d(std::cos(value_t(dot(k, q)) - w * t));
        };
        vec2d const r0(0.37, -0.62);
        value_t const t0 = 0.29;
        value_t const ph = value_t(dot(k, r0)) - w * t0;

        // the steps are chosen for double; in float their round-off dominates
        if constexpr (value_t_is_double) {
            CHECK(value_t(gr0(d_dt(wave, r0, t0, 1.0e-5))) ==
                  doctest::Approx(w * std::sin(ph)));
            CHECK(value_t(gr0(d_dt(wave, r0, t0, central_scheme(2, 2), 1.0e-3))) ==
                  doctest::Approx(-w * w * std::cos(ph)).epsilon(1.0e-5));
            auto const g = nabla(wave, r0, t0, 1.0e-5);
            CHECK(nrm(mvec2d(g) - mvec2d(-std::sin(ph) * k)) < 1.0e-8);
        }
    }

    TEST_CASE("ega: exp, log and sqrt at the identity")
    {
        // a zero angle or a zero plane is no rotation; log of no rotation is zero; the
        // square root of the 2 pi rotor (-1, the identity rotation) is the identity in
        // 3d, where -1 determines no plane, and the quarter turn e12 in 2d, where it does
        // (the next test case states the contract; until 2026-12-22 2d gave 1 as well)
        mvec3d_e const id3(scalar3d(1.0), bivec3d{});
        CHECK(exp(e12_3d, 0.0) == id3);
        CHECK(exp(bivec3d{}, 1.2) == id3);
        CHECK(log(id3) == bivec3d{});
        CHECK(sqrt(mvec3d_e(-1.0, 0.0, 0.0, 0.0)) == id3);
        CHECK(sqrt(mvec2d_e(-1.0, 0.0)) == mvec2d_e(0.0, 1.0));
    }

    TEST_CASE("ega2d / ega3d: log round-trips on both sheets, through both roots")
    {
        // A versor M and -M are ONE transformation (the double cover). exp(log(M)) must
        // perform M's transformation at every angle -- across pi and 2 pi, where the
        // sine of the half angle passes 0 -- and on BOTH sheets; it is checked by the
        // transformation, not the representation. A systematic check of every
        // algebra's logarithm, made 2026-10-27 after a far-sheet defect in one of them:
        // it found the far sheet wrong in the pga2dp rlog, in sta4ds for boosts and null
        // rotors, and in both cga rlogs, and a screw near a full turn 1e-7 off in pga3dp.
        bivec3d const B = bivec3d{0.3, -0.4, 0.866} / nrm(bivec3d{0.3, -0.4, 0.866});
        for (double const a :
             {0.3, pi - 1.0e-9, pi, pi + 1.0e-9, 2.0 * pi - 1.0e-9, 2.0 * pi,
              2.0 * pi + 1.0e-9, 2.0 * pi + 0.3, 3.0 * pi, 4.0 * pi - 1.0e-9})
            for (double const s : {1.0, -1.0}) {
                CAPTURE(a);
                CAPTURE(s);
                auto const R2 = s * get_rotor(pscalar2d(1.0), a);
                CHECK(is_same_rotation(exp(log(R2)), R2));
                auto const R3 = s * get_rotor(B, a);
                CHECK(is_same_rotation(exp(log(R3)), R3));
            }
    }

    TEST_CASE("ega2d / ega3d: log inverts exp on the rotor; one band at the far root")
    {
        // The library's logarithm contract (every algebra, since 2026-12-22): log()
        // inverts exp() on the ROTOR, exp(log(R)) == R on both sheets and not only up to
        // the sign, wherever R determines its generator. At the far root R = -1 -- and
        // within 64 eps of it, a full angle within 7.5e-7 rad of a full turn -- every 3d
        // plane gives -1, and the generator of -R is read; sqrt(R) == exp(log(R) / 2);
        // log_shortest() reads the rotation's shorter representative. The 2d plane is
        // unique, so 2d's far root has its generator: log(-1) == pi, sqrt(-1) == e12.
        //
        // The reading's own conditioning is the rounding times phi / sin(phi), phi the
        // half angle: ~6e5 for a turn 1e-5 rad short of a full one, hence two tolerances.
        if constexpr (!value_t_is_double) {
            MESSAGE(
                "skipped with value_t = float: the band and the tolerances are placed "
                "in double's units");
            return;
        }
        bivec3d const B = bivec3d{0.3, -0.4, 0.866} / nrm(bivec3d{0.3, -0.4, 0.866});
        for (double const s : {1.0, -1.0}) {
            CAPTURE(s);
            for (auto const& [a, tol] :
                 {std::pair{0.3, 1.0e-14}, std::pair{pi - 1.0e-9, 1.0e-14},
                  std::pair{pi, 1.0e-14}, std::pair{pi + 1.0e-9, 1.0e-14},
                  std::pair{2.0 * pi + 0.3, 1.0e-14}, std::pair{3.0 * pi, 1.0e-14},
                  std::pair{2.0 * pi - 1.0e-5, 1.0e-9},
                  std::pair{2.0 * pi + 1.0e-5, 1.0e-9}}) {
                CAPTURE(a);
                auto const R3 = s * get_rotor(B, a);
                CHECK(nrm(exp(log(R3)) - R3) < tol);
                CHECK(nrm(sqrt(R3) * sqrt(R3) - R3) < tol);
                auto const R2 = s * get_rotor(pscalar2d(1.0), a);
                CHECK(nrm(exp(log(R2)) - R2) < 1.0e-14);
                CHECK(nrm(sqrt(R2) * sqrt(R2) - R2) < 1.0e-14);
            }
            // the far root's band: exp(log(R)) == -R in 3d, == R in 2d
            for (double const d : {-1.0e-7, 0.0, 1.0e-7}) {
                CAPTURE(d);
                mvec3d_e const R3 = s * get_rotor(B, 2.0 * pi + d);
                auto const R3_read = (s > 0.0) ? mvec3d_e(-R3) : R3; // s = 1: R3 ~ -1
                CHECK(nrm(exp(log(R3)) - R3_read) < 1.0e-14);
                CHECK(nrm(sqrt(R3) * sqrt(R3) - R3_read) < 1.0e-14);
                auto const R2 = s * get_rotor(pscalar2d(1.0), 2.0 * pi + d);
                CHECK(nrm(exp(log(R2)) - R2) < 1.0e-14);
                CHECK(nrm(sqrt(R2) * sqrt(R2) - R2) < 1.0e-14);
            }
        }
        // the far root itself
        mvec3d_e const m1_3(scalar3d(-1.0), bivec3d{});
        mvec2d_e const m1_2(scalar2d(-1.0), pscalar2d(0.0));
        CHECK(log(m1_3) == bivec3d{});
        CHECK(sqrt(m1_3) == mvec3d_e(scalar3d(1.0), bivec3d{}));
        CHECK(value_t(log(m1_2)) == doctest::Approx(pi).epsilon(1.0e-15));
        CHECK(nrm(sqrt(m1_2) * sqrt(m1_2) - m1_2) < 1.0e-15);
        // log_shortest: the rotation's shorter representative, a half angle <= pi / 2
        for (double const a : {0.3, 2.0, pi, 4.0, 2.0 * pi - 0.3, 3.0 * pi + 0.1}) {
            CAPTURE(a);
            for (double const s : {1.0, -1.0}) {
                mvec3d_e const R3 = s * get_rotor(B, a);
                auto const L3 = log_shortest(R3);
                CHECK(L3 == log(R3.c0 >= 0.0 ? R3 : mvec3d_e(-R3)));
                CHECK(nrm(L3) <= 0.5 * pi + 1.0e-12);
                CHECK(is_same_rotation(exp(L3), R3));
                auto const R2 = s * get_rotor(pscalar2d(1.0), a);
                CHECK(std::abs(value_t(log_shortest(R2))) <= 0.5 * pi + 1.0e-12);
                CHECK(is_same_rotation(exp(log_shortest(R2)), R2));
            }
        }
        // FALSIFICATION: the 3d reading before 2026-12-22, whose band was nrm(gr2 R) <= 5
        // eps, read a turn 1e-7 rad short of a full one as the exact spinor -- the
        // band's expectation, exp(log(R)) == -R, fails for it by the whole of |2R|.
        auto old_log = [](mvec3d_e const& R) {
            bivec3d const Bv = gr2(R);
            value_t const sn = nrm(Bv);
            if (sn <= detail::safe_epsilon<value_t>()) return bivec3d{};
            return (std::atan2(sn, R.c0) / sn) * Bv;
        };
        auto const Rb = get_rotor(B, 2.0 * pi - 1.0e-7);
        CHECK(nrm(exp(old_log(Rb)) - mvec3d_e(-Rb)) > 1.0);
        // and 2d's former sqrt(-1) == 1 squares to +1, not to -1
        CHECK(nrm(mvec2d_e(1.0, 0.0) * mvec2d_e(1.0, 0.0) - m1_2) > 1.0);
    }

    TEST_CASE("ega2d / ega3d: exp keeps a small bivector in float and double")
    {
        // A small rotation is a small number, not no rotation: exp(B) for |B| down to
        // 1e-20 keeps B to a few units of the last place, in the build's own value_t, and
        // log() gives it back -- for a rotor from exp() and for one built by get_rotor().
        // The scalar part is the cosine to rounding. Until 2026-12-23 ega3d's exp() and
        // log() returned the identity and the zero generator below 5 machine epsilons (in
        // float 6.0e-7: a gyroscope step of 1e-7 rad was lost), exp(B, theta) did so for
        // a small theta or a small plane, ega2d's exp() lost digits below 1e-19 in float
        // (a square that underflows), and the general exp() of ega2d dropped up to five
        // units of the last place from the scalar part below 3.3e-8 (double) and 7.7e-4
        // (float), magnitudes 2e-8 and 5e-4 below. Runs in the float build, which it is
        // about.
        double const ulp = std::numeric_limits<value_t>::epsilon();
        // got within n units of the last place of ref (a zero ref asks for an exact 0)
        auto within_ulps = [ulp](double got, double ref, double n) {
            return std::abs(got - ref) <= n * ulp * std::abs(ref);
        };
        // sin(t) / t and the cosine in double, accurate far beyond float's last place
        auto sinc_d = [](double t) {
            return (t < 1.0e-4) ? 1.0 - t * t / 6.0 : std::sin(t) / t;
        };
        bivec3d const Bh = normalize(bivec3d{0.3, -0.4, 0.866});
        for (double const xd : {1e-3, 5e-4, 1e-5, 6e-7, 1e-7, 2e-8, 1e-9, 1e-12, 1e-20}) {
            CAPTURE(xd);
            value_t const x = value_t(xd);
            double const xx = x; // the argument as the build represents it

            // ega3d: exp(B), and the round trips through log()
            bivec3d const B = x * Bh;
            double const ph =
                std::sqrt(double(B.x) * B.x + double(B.y) * B.y + double(B.z) * B.z);
            auto const R = exp(B);
            CHECK(within_ulps(R.c1, B.x * sinc_d(ph), 4.0));
            CHECK(within_ulps(R.c2, B.y * sinc_d(ph), 4.0));
            CHECK(within_ulps(R.c3, B.z * sinc_d(ph), 4.0));
            CHECK(std::abs(R.c0 - std::cos(ph)) <= 0.5 * ulp);
            auto const L = log(R);
            CHECK(within_ulps(L.x, B.x, 4.0));
            CHECK(within_ulps(L.y, B.y, 4.0));
            CHECK(within_ulps(L.z, B.z, 4.0));
            // a rotor built independently, cos(x) + sin(x) Bh: exp(log(G)) == G
            auto const G = get_rotor(Bh, value_t(-2.0) * x);
            auto const GG = exp(log(G));
            CHECK(within_ulps(GG.c1, G.c1, 4.0));
            CHECK(within_ulps(GG.c2, G.c2, 4.0));
            CHECK(within_ulps(GG.c3, G.c3, 4.0));
            CHECK(std::abs(GG.c0 - G.c0) <= 0.5 * ulp);
            // sqrt halves the angle: sqrt(G G) == G
            auto const S = sqrt(get_rotor(Bh, value_t(-4.0) * x));
            CHECK(within_ulps(S.c1, G.c1, 4.0));
            CHECK(within_ulps(S.c3, G.c3, 4.0));
            // exp(plane, angle): a small angle, and a small plane naming a plane
            auto const Ra = exp(Bh, x);
            CHECK(within_ulps(Ra.c3, Bh.z * std::sin(xx), 4.0));
            auto const Rp = exp(B, value_t(0.5));
            CHECK(within_ulps(Rp.c3, Bh.z * std::sin(double(value_t(0.5))), 4.0));

            // ega2d: exp of the pseudoscalar and its logarithm, exp of a general
            // multivector (circular and hyperbolic)
            auto const R2 = exp(pscalar2d(x));
            CHECK(within_ulps(R2.c1, std::sin(xx), 4.0));
            CHECK(within_ulps(value_t(log(R2)), xx, 4.0));
            auto const Z1 = exp(mvec2d(scalar2d(0.0), vec2d{}, pscalar2d(x)));
            CHECK(within_ulps(Z1.c3, std::sin(xx), 4.0));
            CHECK(std::abs(Z1.c0 - std::cos(xx)) <= 0.5 * ulp);
            auto const Z2 = exp(mvec2d(scalar2d(0.0), vec2d{x, 0.0}, pscalar2d(0.0)));
            CHECK(within_ulps(Z2.c1, std::sinh(xx), 4.0));
            CHECK(std::abs(Z2.c0 - std::cosh(xx)) <= 0.5 * ulp);
        }
        // exp(0) is exactly the identity, log of the identity exactly zero
        CHECK(exp(bivec3d{}) == mvec3d_e(scalar3d(1.0), bivec3d{}));
        CHECK(exp(bivec3d{}).c3 == 0.0);
        CHECK(log(mvec3d_e(scalar3d(1.0), bivec3d{})).z == 0.0);
    }

    TEST_CASE("ega2d / ega3d: the matrices are contiguous arrays of rows")
    {
        // rotation_matrix returns std::array<std::array<T, N>, N>: N rows of N values,
        // the entry m[i][j] in row i and column j, the rows back to back in memory. That
        // is the layout another library reads without a copy: a row-major view of the
        // block at &m[0][0] (Eigen with its RowMajor flag, whose default is by columns;
        // numpy from the nested lists of the Python binding). Pinned here, per toolchain.
        using m2 = std::array<std::array<value_t, 2>, 2>;
        using m3 = std::array<std::array<value_t, 3>, 3>;
        static_assert(sizeof(m2) == 4 * sizeof(value_t));
        static_assert(sizeof(m3) == 9 * sizeof(value_t));
        static_assert(std::is_trivially_copyable_v<m3>);

        // a quarter turn from e1 toward e2: column 0 (the image of e1) is e2, so the
        // entry in row 1 and column 0 is 1 and the one in row 0 and column 1 is -1
        m3 const m = rotation_matrix(get_rotor(e12_3d, value_t(0.5 * pi)));
        value_t const* flat = &m[0][0];
        for (size_t i = 0; i < 3; ++i) {
            for (size_t j = 0; j < 3; ++j) {
                CHECK(flat[3 * i + j] == m[i][j]); // row by row, contiguous
            }
        }
        CHECK(std::abs(flat[3 * 1 + 0] - value_t(1.0)) < 1.0e-6);
        CHECK(std::abs(flat[3 * 0 + 1] + value_t(1.0)) < 1.0e-6);

        m2 const m_2d = rotation_matrix(get_rotor(I_2d, value_t(0.5 * pi)));
        value_t const* flat_2d = &m_2d[0][0];
        CHECK(std::abs(flat_2d[2 * 1 + 0] - value_t(1.0)) < 1.0e-6);
        CHECK(std::abs(flat_2d[2 * 0 + 1] + value_t(1.0)) < 1.0e-6);
        // FALSIFICATION: read by columns, the block is the transposed matrix -- the
        // opposite turn, its entry at the same flat position -1 where the rows hold +1
        CHECK(std::abs(flat[3 * 1 + 0] - m[0][1]) > 1.0);
    }

    TEST_CASE("ega2d / ega3d: a matrix read where it lies - by rows or by columns")
    {
        // get_rotor_from_matrix() and polar_decomposition() take a std::mdspan as well:
        // whatever the layout of the memory, the result is the one of the array of rows,
        // to the last bit
        using m2 = std::array<std::array<value_t, 2>, 2>;
        using m3 = std::array<std::array<value_t, 3>, 3>;
        auto same2 = [](mvec2d_e const& a, mvec2d_e const& b) {
            return a.c0 == b.c0 && a.c1 == b.c1;
        };
        auto same3 = [](mvec3d_e const& a, mvec3d_e const& b) {
            return a.c0 == b.c0 && a.c1 == b.c1 && a.c2 == b.c2 && a.c3 == b.c3;
        };

        int views = 0;
        for (value_t const angle : {0.0, 0.3, 2.0, 3.0, -1.2}) {
            m2 const m = rotation_matrix(get_rotor(I_2d, angle));
            mvec2d_e const want = get_rotor_from_matrix(m);
            views += matrix_views::for_each(m, [&](auto const& view) {
                static_assert(
                    std::is_same_v<decltype(get_rotor_from_matrix(view)), mvec2d_e>);
                CHECK(same2(get_rotor_from_matrix(view), want));
            });
        }
        for (value_t const angle :
             {value_t(0.0), value_t(0.3), value_t(2.0), value_t(pi), value_t(-1.2)}) {
            m3 const m = rotation_matrix(get_rotor(bivec3d{0.2, 0.5, -0.7}, angle));
            mvec3d_e const want = get_rotor_from_matrix(m);
            views += matrix_views::for_each(m, [&](auto const& view) {
                static_assert(
                    std::is_same_v<decltype(get_rotor_from_matrix(view)), mvec3d_e>);
                CHECK(same3(get_rotor_from_matrix(view), want));
            });
        }
        // a linear map, not symmetric: the turn and the stretch
        m2 const A2{{{2.0, 0.3}, {-0.4, 1.5}}};
        auto const want2 = polar_decomposition(A2);
        views += matrix_views::for_each(A2, [&](auto const& view) {
            auto const [R, S] = polar_decomposition(view);
            CHECK(same2(R, want2.first));
            CHECK(S == want2.second);
        });
        m3 const A3{{{2.0, 0.3, -0.1}, {-0.4, 1.5, 0.6}, {0.2, -0.3, 0.8}}};
        auto const want3 = polar_decomposition(A3);
        views += matrix_views::for_each(A3, [&](auto const& view) {
            auto const [R, S] = polar_decomposition(view);
            CHECK(same3(R, want3.first));
            CHECK(S == want3.second);
        });
        CHECK(views == 12 * 8);

        // the layout decides: a buffer stored by columns and read by rows is the
        // transposed matrix, the opposite turn
        m3 const m = rotation_matrix(get_rotor(e12_3d, value_t(0.5)));
        std::array<value_t, 9> cols{};
        for (size_t i = 0; i < 3; ++i)
            for (size_t j = 0; j < 3; ++j)
                cols[3 * j + i] = m[i][j];
        using ext3 = matrix_views::square<3>;
        mvec3d_e const right = get_rotor_from_matrix(
            std::mdspan<value_t const, ext3, std::layout_left>(cols.data()));
        mvec3d_e const wrong =
            get_rotor_from_matrix(std::mdspan<value_t const, ext3>(cols.data()));
        CHECK(is_close(right, get_rotor(e12_3d, value_t(0.5))));
        CHECK(is_close(wrong, get_rotor(e12_3d, value_t(-0.5))));
        CHECK(!is_close(wrong, right));

        // the tolerance and the refusals come through: a matrix 1 % off is refused by the
        // default tolerance and read with one of 10 %
        m3 off = m;
        off[2][2] = 1.01;
        matrix_views::for_each(off, [&](auto const& view) {
            CHECK_THROWS_WITH_AS(get_rotor_from_matrix(view),
                                 doctest::Contains("not orthonormal"),
                                 std::invalid_argument);
            CHECK(is_close(get_rotor_from_matrix(view, 0.1), right, 0.01));
        });
        m2 off_2d = rotation_matrix(get_rotor(I_2d, value_t(0.5)));
        off_2d[1][1] *= 1.01;
        matrix_views::for_each(off_2d, [&](auto const& view) {
            CHECK_THROWS_WITH_AS(get_rotor_from_matrix(view),
                                 doctest::Contains("not orthonormal"),
                                 std::invalid_argument);
            CHECK(is_close(get_rotor_from_matrix(view, 0.1),
                           get_rotor(I_2d, value_t(0.5)), 0.01));
        });
        // det A = -0.01, half a percent of its bound |a1| |a2|: a flip, or a rounded rank
        // of one, as the tolerance says
        m2 const flat{{{1.0, 1.0}, {1.0, 0.99}}};
        matrix_views::for_each(flat, [&](auto const& view) {
            CHECK_THROWS_WITH_AS(polar_decomposition(view), doctest::Contains("det A"),
                                 std::invalid_argument);
            CHECK(is_close(polar_decomposition(view, 0.1).first, mvec2d_e(1.0, 0.0)));
        });
        m3 const flat3{{{1.0, 1.0, 0.0}, {1.0, 0.99, 0.0}, {0.0, 0.0, 1.0}}};
        matrix_views::for_each(flat3, [&](auto const& view) {
            CHECK_THROWS_WITH_AS(polar_decomposition(view), doctest::Contains("det A"),
                                 std::invalid_argument);
            CHECK_NOTHROW(polar_decomposition(view, 0.01));
        });
    }

    TEST_CASE("ega2d / ega3d: what a view of a matrix must say")
    {
        // the size is part of the view's type, since it decides between the algebras; the
        // entries are floating-point numbers, and their type is the result's
        using namespace matrix_views;
        static_assert(rotor_from_view<std::mdspan<double, square<2>>>);
        static_assert(rotor_from_view<std::mdspan<double const, square<3>>>);
        static_assert(polar_from_view<std::mdspan<double, square<2>>>);
        static_assert(polar_from_view<std::mdspan<double const, square<3>>>);
        static_assert(!rotor_from_view<std::mdspan<double, std::dextents<int, 2>>>);
        static_assert(!polar_from_view<std::mdspan<double, std::dextents<int, 2>>>);
        static_assert(!rotor_from_view<std::mdspan<double, std::extents<int, 3, 2>>>);
        static_assert(!rotor_from_view<std::mdspan<double, square<4>>>);
        static_assert(!rotor_from_view<std::mdspan<double, std::extents<int, 9>>>);
        static_assert(!rotor_from_view<std::mdspan<int, square<3>>>);
        static_assert(!polar_from_view<std::mdspan<int, square<3>>>);

        // float and double side by side, whatever value_t is: a quarter turn, exact in
        // both
        std::array<float, 9> const f{0.0f, -1.0f, 0.0f, 1.0f, 0.0f,
                                     0.0f, 0.0f,  0.0f, 1.0f};
        std::array<double, 9> const d{0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0};
        auto const Rf =
            get_rotor_from_matrix(std::mdspan<float const, square<3>>(f.data()));
        auto const Rd =
            get_rotor_from_matrix(std::mdspan<double const, square<3>>(d.data()));
        static_assert(std::is_same_v<decltype(Rf), MVec3d_E<float> const>);
        static_assert(std::is_same_v<decltype(Rd), MVec3d_E<double> const>);
        CHECK(std::abs(double(Rf.c3) - Rd.c3) < 1.0e-6);
        CHECK(std::abs(Rd.c3 + std::sqrt(0.5)) < 1.0e-6); // cos - sin e12 of half of 90°

        // a float matrix of another turn is orthonormal to float's precision only: with
        // value_t = double the default tolerance refuses it, 1e-6 reads it
        float const c = std::cos(0.3f), s = std::sin(0.3f);
        std::array<float, 9> const g{1.0f, 0.0f, 0.0f, 0.0f, c, -s, 0.0f, s, c};
        std::mdspan<float const, square<3>> const turn(g.data());
        CHECK(std::abs(get_rotor_from_matrix(turn, 1.0e-6).c1 + std::sin(0.15f)) <
              1.0e-6f);
    }

    TEST_CASE("ega2d: the rotor of a rotation matrix, and back")
    {
        // get_rotor_from_matrix / rotation_matrix: the rotor carrying e1, e2 onto the
        // columns of a rotation matrix, exact at every angle, its scalar part not
        // negative. The 2D frame form 2 + f1 e1 + f2 e2 = 4 c0 R vanishes at a half turn,
        // where its companion (2 - f1 e1 - f2 e2) e12 takes over; at m = -1 the rotor is
        // -e12, which get_rotor(e12, pi) rounds to.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using mat2 = std::array<std::array<value_t, 2>, 2>;
        auto mul = [](mat2 const& a, mat2 const& b) {
            mat2 c{};
            for (size_t i = 0; i < 2; ++i)
                for (size_t j = 0; j < 2; ++j)
                    for (size_t k = 0; k < 2; ++k)
                        c[i][j] += a[i][k] * b[k][j];
            return c;
        };
        auto diff = [](mat2 const& a, mat2 const& b) { // the largest entry difference
            value_t d = 0.0;
            for (size_t i = 0; i < 2; ++i)
                for (size_t j = 0; j < 2; ++j)
                    d = std::max(d, std::abs(a[i][j] - b[i][j]));
            return d;
        };
        auto apply = [](mat2 const& m, vec2d const& v) {
            return vec2d{m[0][0] * v.x + m[0][1] * v.y, m[1][0] * v.x + m[1][1] * v.y};
        };
        auto same = [](mvec2d_e const& Q, mvec2d_e const& R) {
            return std::min(nrm(Q - R), nrm(Q + R));
        };
        xcheck::rng rnd(41);
        // every quantity here is of size one, so the errors are absolute
        std::vector<value_t> angles{0.0,
                                    1.0e-9,
                                    value_t(0.5 * pi),
                                    value_t(pi - 1.0e-9),
                                    value_t(pi),
                                    value_t(pi + 1.0e-9),
                                    value_t(-0.5 * pi),
                                    2.5,
                                    -2.5,
                                    value_t(2.0 * pi - 1.0e-9)};
        for (int k = 0; k < 20; ++k)
            angles.push_back(value_t(2.0 * pi) * rnd());
        value_t vecs = 0.0, rotor_trip = 0.0, matrix_trip = 0.0, built_trip = 0.0;
        bool sign = true;
        for (value_t const a : angles) {
            CAPTURE(a);
            mvec2d_e const R = get_rotor(e12_2d, a);
            mat2 const m = rotation_matrix(R);
            // the matrix acts on column vectors as rotate() does
            for (int k = 0; k < 3; ++k) {
                vec2d const v{rnd(), rnd()};
                vecs = std::max(vecs, nrm(apply(m, v) - rotate(v, R)));
            }
            // R -> m -> R and m -> R -> m, on both sheets and for a rotor that is not
            // unit
            for (value_t const sc : {value_t(1.0), value_t(-1.0), value_t(3.0)}) {
                mvec2d_e const Q =
                    get_rotor_from_matrix(rotation_matrix(mvec2d_e(sc * R)));
                rotor_trip = std::max(rotor_trip, same(Q, R));
                matrix_trip = std::max(matrix_trip, diff(rotation_matrix(Q), m));
                sign = sign && Q.c0 >= 0.0;
            }
            // m -> R -> m for a matrix built from the cosine and the sine
            mat2 const t{{{std::cos(a), -std::sin(a)}, {std::sin(a), std::cos(a)}}};
            built_trip =
                std::max(built_trip, diff(rotation_matrix(get_rotor_from_matrix(t)), t));
        }
        // measured, with and without fused multiply-add: the vectors 4.3e-16 / 5.0e-16,
        // R -> m -> R 2.5e-16 / 2.5e-16, m -> R -> m 5.0e-16 / 4.4e-16, from the cosine
        // and the sine 3.3e-16 / 3.3e-16
        CHECK(vecs < 1.0e-14);
        CHECK(rotor_trip < 1.0e-14);
        CHECK(matrix_trip < 1.0e-14);
        CHECK(built_trip < 1.0e-14);
        CHECK(sign);
        // the column convention: a quarter turn carries e1 to e2
        mat2 const m90 = rotation_matrix(get_rotor(e12_2d, value_t(0.5 * pi)));
        CHECK(std::abs(m90[1][0] - 1.0) < 1.0e-15);
        CHECK(std::abs(m90[0][1] + 1.0) < 1.0e-15);
        // rotors compose as their matrices do; in the plane the two orders agree, so the
        // composition order is not visible here
        mvec2d_e const R1 = get_rotor(e12_2d, value_t(0.7));
        mvec2d_e const R2 = get_rotor(e12_2d, value_t(-2.9));
        mat2 const m21 = mul(rotation_matrix(R2), rotation_matrix(R1));
        // measured, with and without fused multiply-add: R2 R1 4.4e-16 / 4.4e-16, R1 R2
        // 1.1e-16 / 4.4e-16
        CHECK(diff(rotation_matrix(R2 * R1), m21) < 1.0e-15);
        CHECK(diff(rotation_matrix(R1 * R2), m21) < 1.0e-15);
        // the half turn: at m = -1 both of +-e12 have the scalar part 0; the rotor is
        // -e12, exactly
        mvec2d_e const Qh = get_rotor_from_matrix(mat2{{{-1.0, 0.0}, {0.0, -1.0}}});
        CHECK(Qh.c0 == 0.0);
        CHECK(Qh.c1 == -1.0);
        CHECK(nrm(Qh - get_rotor(e12_2d, value_t(pi))) < 1.0e-15);
        // FALSIFICATION: the frame form alone vanishes there
        mvec2d_e const F = mvec2d_e(scalar2d(2.0), pscalar2d(0.0)) +
                           rotate(e1_2d, Qh) * e1_2d + rotate(e2_2d, Qh) * e2_2d;
        CHECK(nrm(F) < 1.0e-15);
        // a matrix off orthonormal by 1e-6 is refused at the default tolerance and read
        // within a wider one
        mvec2d_e const R11 = get_rotor(e12_2d, value_t(1.1));
        mat2 const m11 = rotation_matrix(R11);
        mat2 mo = m11;
        mo[0][0] += 1.0e-6;
        CHECK_THROWS_WITH_AS(get_rotor_from_matrix(mo),
                             "get_rotor_from_matrix: the matrix is not orthonormal",
                             std::invalid_argument);
        CHECK(same(get_rotor_from_matrix(mo, 1.0e-5), R11) < 1.0e-6);
        // the refusals: a scaled matrix, a shear, a reflection
        mat2 m2x = m11;
        for (auto& row : m2x)
            for (auto& x : row)
                x *= 2.0;
        CHECK_THROWS_WITH_AS(get_rotor_from_matrix(m2x),
                             "get_rotor_from_matrix: the matrix is not orthonormal",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(get_rotor_from_matrix(mat2{{{1.0, 0.5}, {0.0, 1.0}}}),
                             "get_rotor_from_matrix: the matrix is not orthonormal",
                             std::invalid_argument);
        mat2 mr = m11; // the second column reversed
        mr[0][1] = -mr[0][1];
        mr[1][1] = -mr[1][1];
        CHECK_THROWS_WITH_AS(get_rotor_from_matrix(mr),
                             "get_rotor_from_matrix: the matrix is not right-handed",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(get_rotor_from_matrix(mat2{{{1.0, 0.0}, {0.0, -1.0}}}),
                             "get_rotor_from_matrix: the matrix is not right-handed",
                             std::invalid_argument);
        // FALSIFICATION: the transposed matrix (row vectors) and rev(R) turn the other
        // way
        vec2d const v{0.3, -0.8};
        mat2 const mt{{{m11[0][0], m11[1][0]}, {m11[0][1], m11[1][1]}}};
        // measured: the transposed matrix 1.52, rev(R) 1.05
        CHECK(nrm(apply(mt, v) - rotate(v, R11)) > 0.1);
        CHECK(same(rev(R11), R11) > 0.1);
    }

    TEST_CASE("ega3d: the rotor of a frame, of a rotation matrix, and fitted to pairs")
    {
        // get_rotor_from_frame / get_rotor_from_matrix / rotation_matrix / fit_rotor: the
        // rotor carrying e1, e2, e3 onto a right-handed orthonormal frame, exact at every
        // angle. The closed form 1 + f1 e1 + f2 e2 + f3 e3 = 4 c0 R (Hestenes, NFCM
        // (5-3.37); Doran & Lasenby (4.116)) vanishes at a half turn; three more forms,
        // one per half turn about e1, e2, e3, cover it (Shepperd's largest diagonal).
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        auto same = [](mvec3d_e const& Q, mvec3d_e const& R) {
            return std::min(nrm(Q - R), nrm(Q + R));
        };
        std::vector<vec3d> const u{{1.0, 0.0, 0.0},
                                   {0.3, 0.8, -0.2},
                                   {-0.5, 0.1, 0.9},
                                   {0.2, -0.7, 0.4},
                                   {0.6, 0.6, 0.6}};
        value_t worst = 0.0;
        for (bivec3d const& Bp : {e23_3d, e31_3d, e12_3d, bivec3d{0.3, -0.4, 0.866},
                                  bivec3d{-0.7, 0.1, 0.2}, bivec3d{1.0, 1.0, -1.0}}) {
            for (double const a : {0.0, 1.0e-9, 0.7, 0.5 * pi, 2.0, pi - 1.0e-9, pi,
                                   pi + 1.0e-9, 5.0, 2.0 * pi - 1.0e-9}) {
                CAPTURE(Bp);
                CAPTURE(a);
                auto const R = get_rotor(Bp, a);
                vec3d const f1 = rotate(e1_3d, R), f2 = rotate(e2_3d, R),
                            f3 = rotate(e3_3d, R);
                auto const Q = get_rotor_from_frame(f1, f2, f3);
                worst = std::max(worst, same(Q, R));
                CHECK(Q.c0 >= 0.0);
                auto const m = rotation_matrix(R);
                worst = std::max(worst, same(get_rotor_from_matrix(m), R));
                auto const mq = rotation_matrix(Q);
                for (size_t i = 0; i < 3; ++i)
                    for (size_t j = 0; j < 3; ++j)
                        CHECK(std::abs(mq[i][j] - m[i][j]) < 1.0e-15);
                std::vector<vec3d> v;
                for (auto const& x : u)
                    v.push_back(rotate(x, R));
                worst = std::max(worst, same(fit_rotor(u, v), R));
            }
        }
        CHECK(worst < 1.0e-14);
        // the matrix acts on column vectors: a quarter turn in e12 carries e1 to e2, so
        // column 0 is (0, 1, 0) and column 1 is (-1, 0, 0)
        auto const m90 = rotation_matrix(get_rotor(e12_3d, 0.5 * pi));
        CHECK(std::abs(m90[1][0] - 1.0) < 1.0e-15);
        CHECK(std::abs(m90[0][1] + 1.0) < 1.0e-15);
        CHECK(std::abs(m90[2][2] - 1.0) < 1.0e-15);
        // the fit: coplanar directions, weights, and a frame off orthonormal by 1e-6,
        // which the frame function refuses and the fit reads as its nearest rotation
        auto const R = get_rotor(bivec3d{0.3, -0.4, 0.866}, 2.5);
        std::vector<vec3d> const uc{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.6, 0.8, 0.0}};
        std::vector<vec3d> vc;
        for (auto const& x : uc)
            vc.push_back(rotate(x, R));
        CHECK(same(fit_rotor(uc, vc), R) < 1.0e-14);
        CHECK(same(fit_rotor(uc, vc, {1.0, 2.0, 0.5}), R) < 1.0e-14);
        vec3d const g1 = rotate(e1_3d, R) + vec3d{1.0e-6, 0.0, 0.0};
        vec3d const g2 = rotate(e2_3d, R), g3 = rotate(e3_3d, R);
        CHECK_THROWS_AS(get_rotor_from_frame(g1, g2, g3), std::invalid_argument);
        CHECK(same(fit_rotor(std::vector<vec3d>{e1_3d, e2_3d, e3_3d}, {g1, g2, g3}), R) <
              1.0e-6);
        // the refusals
        CHECK_THROWS_WITH_AS(get_rotor_from_frame(e1_3d, e2_3d, vec3d(-e3_3d)),
                             "get_rotor_from_frame: the frame is not right-handed",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(get_rotor_from_frame(vec3d(2.0 * e1_3d), e2_3d, e3_3d),
                             "get_rotor_from_frame: the frame is not orthonormal",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            fit_rotor(std::vector<vec3d>{e1_3d, vec3d(2.0 * e1_3d)},
                      {e2_3d, vec3d(2.0 * e2_3d)}),
            "fit_rotor: the directions do not fix a rotation (they are all parallel)",
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(fit_rotor(uc, vc, {1.0, -1.0, 1.0}),
                             "fit_rotor: a weight is negative", std::invalid_argument);
        // FALSIFICATION: the closed form alone vanishes at a half turn
        auto const Rh = get_rotor(bivec3d{0.3, -0.4, 0.866}, pi);
        mvec3d_e const S0 = mvec3d_e(scalar3d(1.0), bivec3d{}) +
                            rotate(e1_3d, Rh) * e1_3d + rotate(e2_3d, Rh) * e2_3d +
                            rotate(e3_3d, Rh) * e3_3d;
        CHECK(nrm(S0) < 1.0e-14);
    }

    TEST_CASE("ega3d: a rotor is a unit quaternion - the update by a body rate")
    {
        // Hamilton's units are planes, i, j, k = -e23, -e31, -e12 (ga_docu.pdf, glossary
        // "Quaternion"), so the rotor s + b1 e23 + b2 e31 + b3 e12 is the quaternion
        // (s, -b1, -b2, -b3). A rate omega in the body frame is the bivector
        // Omega_b = dual(omega), and the step of dR/dt = -1/2 R Omega_b over h,
        //
        //     R <- R exp(-1/2 h dual(omega)),
        //
        // is the classical attitude propagation q <- q (x) qexp(h omega), qexp(phi) the
        // quaternion of a turn by |phi| about phi. Neither is renormalized: over 2000
        // steps at random rates they stay the same numbers.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using quat = std::array<value_t, 4>; // (w, x, y, z)
        auto qmul = [](quat const& a, quat const& b) {
            return quat{a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
                        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
                        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
                        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]};
        };
        auto qexp = [](vec3d const& phi) {
            value_t const a = nrm(phi);
            value_t const s = std::sin(value_t(0.5) * a) / a;
            return quat{std::cos(value_t(0.5) * a), s * phi.x, s * phi.y, s * phi.z};
        };
        auto q_of = [](mvec3d_e const& R) { return quat{R.c0, -R.c1, -R.c2, -R.c3}; };
        // q v q*, with u the vector part: v + 2 w (u x v) + 2 u x (u x v)
        auto qrot = [](quat const& q, vec3d const& v) {
            vec3d const u{q[1], q[2], q[3]};
            vec3d const t = value_t(2.0) * cross(u, v);
            return vec3d(v + q[0] * t + cross(u, t));
        };
        auto qdiff = [](quat const& a, quat const& b) {
            return std::max({std::abs(a[0] - b[0]), std::abs(a[1] - b[1]),
                             std::abs(a[2] - b[2]), std::abs(a[3] - b[3])});
        };
        xcheck::rng rnd(53);
        value_t const h = 0.005; // 200 Hz
        mvec3d_e R = get_rotor(bivec3d{0.3, -0.4, 0.866}, 2.5);
        quat q = q_of(R);
        // FALSIFICATION: the other sign in the exponent, and the step applied on the
        // other side (a rate in the world frame)
        mvec3d_e R_sign = R, R_side = R;
        value_t worst_q = 0.0, worst_v = 0.0;
        for (int k = 0; k < 2000; ++k) {
            vec3d const omega{value_t(3.0) * rnd(), value_t(3.0) * rnd(),
                              value_t(3.0) * rnd()}; // rad/s
            R_sign = R_sign * exp(value_t(0.5) * h * dual(omega));
            R_side = exp(value_t(-0.5) * h * dual(omega)) * R_side;
            R = R * exp(value_t(-0.5) * h * dual(omega));
            q = qmul(q, qexp(h * omega));
            worst_q = std::max(worst_q, qdiff(q_of(R), q));
            vec3d const v{rnd(), rnd(), rnd()};
            worst_v = std::max(worst_v, value_t(nrm(rotate(v, R) - qrot(q, v))));
        }
        // measured, with and without fused multiply-add: the components 1.2e-15 /
        // 6.1e-16, a rotated vector 9.9e-15 / 6.7e-15; the falsifiers 0.33 and 0.39
        CHECK(worst_q < 1.0e-14);
        CHECK(worst_v < 5.0e-14);
        CHECK(qdiff(q_of(R_sign), q) > 0.1);
        CHECK(qdiff(q_of(R_side), q) > 0.1);
    }

    TEST_CASE("ega3d: fit_rotor is Davenport's q-method; QUEST needs its sequential "
              "rotations at a half turn")
    {
        // Wahba's problem: the rotation that maximizes sum_i w_i v_i . rotate(u_i, R).
        // Davenport's q-method writes the gain as q^T K q for a Hamilton quaternion q,
        // with the profile matrix B = sum_i w_i u_i v_i^T,
        //
        //     K = [[s, z^T], [z, S - s Id]],   s = tr B,  S = B + B^T,  z = vee(B - B^T),
        //
        // and takes q as K's top eigenvector. fit_rotor builds the same matrix from
        // geometric products on {1, e23, e31, e12}; through i, j, k = -e23, -e31, -e12 it
        // is D K D, D = diag(1, -1, -1, -1), with the same eigenvalues. QUEST (Shuster)
        // takes the top eigenvalue by Newton's method on K's characteristic polynomial
        // and the eigenvector from the column of adj(K - lambda Id) that belongs to the
        // quaternion's scalar part, which vanishes at a half turn. Its remedy, the
        // sequential rotations (Shuster and Oh), solves again with the u_i turned by a
        // half turn about each coordinate axis, takes the case whose column is largest
        // and turns the quaternion back.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using quat = std::array<value_t, 4>; // (w, x, y, z)
        using mat3 = std::array<std::array<value_t, 3>, 3>;
        struct profile {
            mat3 S{};
            value_t s = 0.0;
            vec3d z{};
        };
        auto profile_of = [](std::vector<vec3d> const& u, std::vector<vec3d> const& v,
                             std::vector<value_t> const& w) {
            mat3 B{};
            for (size_t i = 0; i < u.size(); ++i) {
                value_t const a[3] = {u[i].x, u[i].y, u[i].z};
                value_t const b[3] = {v[i].x, v[i].y, v[i].z};
                for (size_t r = 0; r < 3; ++r)
                    for (size_t c = 0; c < 3; ++c)
                        B[r][c] += w[i] * a[r] * b[c];
            }
            profile p;
            for (size_t r = 0; r < 3; ++r)
                for (size_t c = 0; c < 3; ++c)
                    p.S[r][c] = B[r][c] + B[c][r];
            p.s = B[0][0] + B[1][1] + B[2][2];
            p.z = vec3d{B[1][2] - B[2][1], B[2][0] - B[0][2], B[0][1] - B[1][0]};
            return p;
        };
        // the q-method: K's top eigenvector, and the gap to the second eigenvalue
        struct qfit {
            quat q{};
            value_t gap = 0.0;
        };
        auto qmethod = [](profile const& p) {
            std::vector<value_t> K(16, 0.0);
            value_t const z[3] = {p.z.x, p.z.y, p.z.z};
            K[0] = p.s;
            for (size_t r = 0; r < 3; ++r) {
                K[0 * 4 + r + 1] = z[r];
                K[(r + 1) * 4 + 0] = z[r];
                for (size_t c = 0; c < 3; ++c)
                    K[(r + 1) * 4 + c + 1] = p.S[r][c] - (r == c ? p.s : value_t(0.0));
            }
            auto const e = hd::ga::detail::sym_eigen(K, 4);
            size_t k1 = 0;
            for (size_t k = 1; k < 4; ++k)
                if (e.values[k] > e.values[k1]) k1 = k;
            value_t second = std::numeric_limits<value_t>::lowest();
            for (size_t k = 0; k < 4; ++k)
                if (k != k1) second = std::max(second, e.values[k]);
            qfit f;
            for (size_t r = 0; r < 4; ++r)
                f.q[r] = e.vectors[r * 4 + k1];
            if (f.q[0] < 0.0)
                for (auto& c : f.q)
                    c = -c;
            f.gap = e.values[k1] - second;
            return f;
        };
        // the column of the adjugate that belongs to the scalar part, not normalized
        auto quest_column = [](profile const& p, value_t lambda) {
            mat3 const& S = p.S;
            value_t const s = p.s;
            vec3d const& z = p.z;
            auto mul = [&S](vec3d const& x) {
                return vec3d{S[0][0] * x.x + S[0][1] * x.y + S[0][2] * x.z,
                             S[1][0] * x.x + S[1][1] * x.y + S[1][2] * x.z,
                             S[2][0] * x.x + S[2][1] * x.y + S[2][2] * x.z};
            };
            value_t const kappa = S[1][1] * S[2][2] - S[1][2] * S[2][1] +
                                  S[0][0] * S[2][2] - S[0][2] * S[2][0] +
                                  S[0][0] * S[1][1] - S[0][1] * S[1][0];
            value_t const Delta = S[0][0] * (S[1][1] * S[2][2] - S[1][2] * S[2][1]) -
                                  S[0][1] * (S[1][0] * S[2][2] - S[1][2] * S[2][0]) +
                                  S[0][2] * (S[1][0] * S[2][1] - S[1][1] * S[2][0]);
            vec3d const Sz = mul(z);
            value_t const a = s * s - kappa;
            value_t const b = s * s + value_t(dot(z, z));
            value_t const c = Delta + value_t(dot(z, Sz));
            value_t const d = value_t(dot(Sz, Sz));
            for (int it = 0; it < 30; ++it) {
                value_t const l2 = lambda * lambda;
                value_t const f =
                    l2 * l2 - (a + b) * l2 - c * lambda + (a * b + c * s - d);
                value_t const fp =
                    value_t(4.0) * l2 * lambda - value_t(2.0) * (a + b) * lambda - c;
                value_t const step = f / fp;
                lambda -= step;
                if (std::abs(step) <= value_t(1.0e-15) * lambda) break;
            }
            value_t const alpha = lambda * lambda - s * s + kappa;
            value_t const beta = lambda - s;
            value_t const gamma = (lambda + s) * alpha - Delta;
            vec3d const x = alpha * z + beta * Sz + mul(Sz);
            return quat{gamma, x.x, x.y, x.z};
        };
        auto normalized = [](quat q) {
            value_t const size =
                std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
            value_t const n = (q[0] < 0.0) ? -size : size; // the scalar part >= 0
            for (auto& co : q)
                co /= n;
            return q;
        };
        auto quest = [&](profile const& p, value_t lambda) {
            return normalized(quest_column(p, lambda));
        };
        auto quest_sequential = [&](std::vector<vec3d> const& u,
                                    std::vector<vec3d> const& v,
                                    std::vector<value_t> const& w, value_t lambda) {
            quat best = quest_column(profile_of(u, v, w), lambda);
            size_t axis = 0; // 0: not turned, 1 .. 3: a half turn about x, y, z
            for (size_t k = 1; k < 4; ++k) {
                std::vector<vec3d> t = u;
                for (auto& a : t)
                    a = vec3d{k == 1 ? a.x : -a.x, k == 2 ? a.y : -a.y,
                              k == 3 ? a.z : -a.z};
                quat const q = quest_column(profile_of(t, v, w), lambda);
                if (std::abs(q[0]) > std::abs(best[0])) {
                    best = q;
                    axis = k;
                }
            }
            // turned back: q times the unit quaternion i, j or k of the half turn
            quat const& q = best;
            if (axis == 1) best = quat{-q[1], q[0], q[3], -q[2]};
            else if (axis == 2) best = quat{-q[2], -q[3], q[0], q[1]};
            else if (axis == 3) best = quat{-q[3], q[2], -q[1], q[0]};
            return normalized(best);
        };
        auto rotor_of = [](quat const& q) {
            return mvec3d_e(scalar3d(q[0]), bivec3d{-q[1], -q[2], -q[3]});
        };
        // the angle between the rotations of two rotors, accurate near 0 and near pi
        auto angle_between = [](mvec3d_e const& Q, mvec3d_e const& R) {
            mvec3d_e const E = rev(Q) * R;
            return value_t(2.0) *
                   std::atan2(std::sqrt(E.c1 * E.c1 + E.c2 * E.c2 + E.c3 * E.c3),
                              std::abs(E.c0));
        };
        auto unit = [](vec3d const& x) { return vec3d(x / nrm(x)); };
        xcheck::rng rnd(61);

        // noisy pairs, weighted, N = 2, 3 and 10, at random angles up to a full turn:
        // the two estimators agree, and fit_rotor's gap is the q-method's or a lower
        // bound of it (the dedicated kernel does not compute the second eigenvalue);
        // QUEST agrees away from a half turn (the known cell that shows the
        // implementation right)
        value_t worst_fit = 0.0, worst_gap = 0.0, worst_quest = 0.0, worst_seq = 0.0;
        for (int t = 0; t < 300; ++t) {
            size_t const N = (t % 3 == 0) ? 2 : (t % 3 == 1) ? 3 : 10;
            vec3d const axis = unit(vec3d{rnd(), rnd(), rnd()});
            value_t const angle = value_t(pi) * (value_t(1.0) + rnd());
            mvec3d_e const Rt = get_rotor(dual(axis), angle);
            std::vector<vec3d> u, v;
            std::vector<value_t> w;
            for (size_t i = 0; i < N; ++i) {
                u.push_back(unit(vec3d{rnd(), rnd(), rnd()}));
                v.push_back(unit(rotate(u.back(), Rt) +
                                 value_t(1.0e-3) * vec3d{rnd(), rnd(), rnd()}));
                w.push_back(value_t(1.0) + value_t(0.5) * rnd());
            }
            mvec3d_e const R = fit_rotor(u, v, w);
            auto const p = profile_of(u, v, w);
            qfit const f = qmethod(p);
            worst_fit = std::max(worst_fit, angle_between(R, rotor_of(f.q)));
            value_t const gap = hd::ga::detail::ega3d_fit_rotor(u, v, w).gap;
            worst_gap = std::max(worst_gap, (gap - f.gap) / f.gap);
            CHECK(gap > 0.0);
            value_t lambda0 = 0.0;
            for (value_t const wi : w)
                lambda0 += wi;
            if (std::abs(angle - value_t(pi)) > value_t(0.1))
                worst_quest =
                    std::max(worst_quest, angle_between(R, rotor_of(quest(p, lambda0))));
            worst_seq =
                std::max(worst_seq,
                         angle_between(R, rotor_of(quest_sequential(u, v, w, lambda0))));
        }
        // measured, with and without fused multiply-add: the rotations 2.7e-14 /
        // 1.1e-13 rad apart, the gaps 6.9e-13 / 2.3e-13 relative, QUEST 8.4e-12 /
        // 1.1e-12 rad; with its sequential rotations, at every angle, 8.4e-12 /
        // 1.1e-12 rad
        CHECK(worst_fit < 1.0e-12);
        CHECK(worst_gap < 1.0e-11);
        CHECK(worst_quest < 1.0e-9);
        CHECK(worst_seq < 1.0e-9);

        // exact data at a half turn, about ten axes: fit_rotor exact, QUEST with its
        // sequential rotations too, without them not
        value_t fit_half = 0.0, quest_half = 0.0, seq_half = 0.0;
        for (int t = 0; t < 10; ++t) {
            vec3d const axis = unit(vec3d{rnd(), rnd(), rnd()});
            mvec3d_e const Rt = get_rotor(dual(axis), value_t(pi));
            std::vector<vec3d> u, v;
            std::vector<value_t> const w(3, 1.0);
            for (size_t i = 0; i < 3; ++i) {
                u.push_back(unit(vec3d{rnd(), rnd(), rnd()}));
                v.push_back(rotate(u.back(), Rt));
            }
            fit_half = std::max(fit_half, angle_between(Rt, fit_rotor(u, v)));
            quest_half = std::max(
                quest_half, angle_between(Rt, rotor_of(quest(profile_of(u, v, w), 3.0))));
            seq_half = std::max(
                seq_half, angle_between(Rt, rotor_of(quest_sequential(u, v, w, 3.0))));
        }
        // measured, with and without fused multiply-add: fit_rotor 5.6e-15 / 8.8e-15
        // rad, QUEST 3.08 / 3.14 rad (pi is the largest angle between two rotations),
        // with its sequential rotations 3.7e-15 /
        // 1.4e-15 rad
        CHECK(fit_half < 1.0e-13);
        CHECK(quest_half > 1.0); // FALSIFICATION: without the sequential rotations
        CHECK(seq_half < 1.0e-13);

        // three equal directions fix no turn about them: fit_rotor refuses; the
        // q-method returns, without a signal, one of the rotations that carry a onto its
        // image, while the gap it does not read is zero
        vec3d const a = unit(vec3d{0.3, -0.5, 0.8});
        mvec3d_e const Rt = get_rotor(bivec3d{0.6, 0.0, 0.8}, 1.2);
        std::vector<vec3d> const ua(3, a), va(3, rotate(a, Rt));
        std::vector<value_t> const wa(3, 1.0);
        CHECK_THROWS_WITH_AS(
            fit_rotor(ua, va),
            "fit_rotor: the directions do not fix a rotation (they are all parallel)",
            std::invalid_argument);
        qfit const fa = qmethod(profile_of(ua, va, wa));
        mvec3d_e const Ra = rotor_of(fa.q);
        // measured, with and without fused multiply-add: a carried to 2.1e-16 /
        // 1.2e-16, the rotation 1.04 / 2.10 rad from the true one, the gap 4.4e-16
        CHECK(nrm(rotate(a, Ra) - rotate(a, Rt)) < 1.0e-14);
        CHECK(angle_between(Ra, Rt) > 0.5);
        CHECK(fa.gap < 1.0e-14);

        // ... in every position and for any number of them: near a double eigenvalue the
        // kernel's Newton step is rounding, and it must hand over to the general solver
        // (a version without that check returned a rotor for 1 set in 12)
        xcheck::rng rq(71);
        int accepted = 0;
        for (int t = 0; t < 1000; ++t) {
            vec3d const b = unit(vec3d{rq(), rq(), rq()});
            mvec3d_e const Rq = get_rotor(dual(unit(vec3d{rq(), rq(), rq()})),
                                          value_t(pi) * (value_t(1.0) + rq()));
            size_t const n = 1 + size_t(t % 4);
            try {
                (void)fit_rotor(std::vector<vec3d>(n, b),
                                std::vector<vec3d>(n, rotate(b, Rq)));
                ++accepted;
            }
            catch (std::invalid_argument const&) {
            }
        }
        CHECK(accepted == 0);

        // the size of the vectors does not matter, for a kernel that forms their cubes
        value_t const far_decade = per_precision(60.0, 15.0);
        for (value_t const decade :
             {-far_decade, value_t(-6.0), value_t(6.0), far_decade}) {
            value_t const size = std::pow(value_t(10.0), decade);
            CAPTURE(size);
            std::vector<vec3d> us{unit(vec3d{0.3, -0.5, 0.8}),
                                  unit(vec3d{-0.9, 0.1, 0.2}),
                                  unit(vec3d{0.2, 0.7, 0.4})};
            std::vector<vec3d> vs;
            for (auto& x : us) {
                vs.push_back(size * rotate(x, Rt));
                x = size * x;
            }
            CHECK(angle_between(Rt, fit_rotor(us, vs)) < 1.0e-14);
        }

        // The refusal sees exact degeneracy only: of 200 pairs of directions 1e-6 rad
        // apart, measured with noise of the same size (standard deviation 1e-6), about
        // half are refused, and the others give a rotor about a radian off. Measured,
        // with and without fused multiply-add: 101 refused, the others 1.11 rad off (root
        // mean square).
        xcheck::rng rp(67);
        int refused = 0, fitted = 0;
        value_t sum_sq = 0.0;
        value_t const apart = 1.0e-6, noise = 1.0e-6 * std::sqrt(3.0);
        for (int t = 0; t < 200; ++t) {
            vec3d const a1 = unit(vec3d{rp(), rp(), rp()});
            vec3d const side = unit(cross(a1, vec3d{rp(), rp(), rp()}));
            std::vector<vec3d> const up{a1, unit(a1 + apart * side)};
            mvec3d_e const Rp = get_rotor(dual(unit(vec3d{rp(), rp(), rp()})),
                                          value_t(pi) * (value_t(1.0) + rp()));
            std::vector<vec3d> vp;
            for (auto const& x : up)
                vp.push_back(unit(rotate(x, Rp) + noise * vec3d{rp(), rp(), rp()}));
            try {
                value_t const e = angle_between(Rp, fit_rotor(up, vp));
                sum_sq += e * e;
                ++fitted;
            }
            catch (std::invalid_argument const&) {
                ++refused;
            }
        }
        CHECK(refused > 50);
        CHECK(fitted > 50);
        CHECK(std::sqrt(sum_sq / fitted) > 0.5);
    }

    TEST_CASE("ega2d: the polar decomposition, a stretch then a turn")
    {
        // polar_decomposition(A) = {R, S}: A x = rotate(S x, R), the rotor R with a
        // non-negative scalar part, S symmetric positive semidefinite. R turns by
        // atan2(a10 - a01, a00 + a11), the angle that maximizes tr(R^T A); for det A >= 0
        // it is unique for every A but zero, a rank of one included.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using mat2 = std::array<std::array<value_t, 2>, 2>;
        using mat3 = std::array<std::array<value_t, 3>, 3>;
        auto mul = [](mat2 const& a, mat2 const& b) {
            mat2 c{};
            for (size_t i = 0; i < 2; ++i)
                for (size_t j = 0; j < 2; ++j)
                    for (size_t k = 0; k < 2; ++k)
                        c[i][j] += a[i][k] * b[k][j];
            return c;
        };
        auto transpose = [](mat2 const& a) {
            return mat2{{{a[0][0], a[1][0]}, {a[0][1], a[1][1]}}};
        };
        auto msize = [](mat2 const& a) { // the largest entry's magnitude
            value_t m = 0.0;
            for (auto const& row : a)
                for (value_t const x : row)
                    m = std::max(m, std::abs(x));
            return m;
        };
        auto relm = [&msize](mat2 const& a, mat2 const& b) { // relative to b, floor 1
            value_t d = 0.0;
            for (size_t i = 0; i < 2; ++i)
                for (size_t j = 0; j < 2; ++j)
                    d = std::max(d, std::abs(a[i][j] - b[i][j]));
            return d / std::max(value_t(1.0), msize(b));
        };
        // A == R S as maps: A e_k against rotate(S e_k, R), relative to A
        auto residual = [&msize](mat2 const& A, mvec2d_e const& R, mat2 const& S) {
            value_t d = 0.0;
            for (size_t k = 0; k < 2; ++k) {
                vec2d const x = rotate(vec2d{S[0][k], S[1][k]}, R);
                d = std::max({d, std::abs(x.x - A[0][k]), std::abs(x.y - A[1][k])});
            }
            return d / std::max(value_t(1.0), msize(A));
        };
        auto same = [](mvec2d_e const& Q, mvec2d_e const& R) {
            return std::min(nrm(Q - R), nrm(Q + R));
        };
        auto diag = [](value_t a, value_t b) { return mat2{{{a, 0.0}, {0.0, b}}}; };
        // tr(Q^T A) for the rotation Q by the angle a, the entries written out
        auto objective = [](mat2 const& A, value_t a) {
            return std::cos(a) * A[0][0] - std::sin(a) * A[0][1] + std::sin(a) * A[1][0] +
                   std::cos(a) * A[1][1];
        };
        auto objective_of = [](mat2 const& A, mvec2d_e const& R) {
            auto const q = rotation_matrix(R);
            return q[0][0] * A[0][0] + q[0][1] * A[0][1] + q[1][0] * A[1][0] +
                   q[1][1] * A[1][1];
        };
        xcheck::rng rnd(43);
        auto rotor = [&rnd] { // a full turn either way: both sheets
            return get_rotor(e12_2d, value_t(2.0 * pi) * rnd());
        };
        // S0 = Q diag(l) Q^T, symmetric positive semidefinite with the eigenvalues l
        auto stretch = [&](value_t l1, value_t l2) {
            mat2 const Q = rotation_matrix(rotor());
            return mul(Q, mul(diag(l1, l2), transpose(Q)));
        };
        // the smallest eigenvalue of a symmetric S relative to its largest, closed form
        auto min_eigen = [](mat2 const& S) {
            value_t const mid = 0.5 * (S[0][0] + S[1][1]);
            value_t const h = std::hypot(0.5 * (S[0][0] - S[1][1]), S[0][1]);
            return (mid - h) / (mid + h);
        };

        // random A = R0 S0, the eigenvalues of S0 spread over 1e-3 .. 1e3. In the plane
        // the turn is as well determined as A is (the vector (a00 + a11, a10 - a01) is
        // at least |A| long), so R's error is not divided by a condition number
        value_t r_err = 0.0, s_err = 0.0, res = 0.0, neg = 1.0, brute = -1.0;
        bool symmetric = true, c0_sign = true;
        for (int draw = 0; draw < 100; ++draw) {
            mvec2d_e const R0 = rotor();
            std::array<value_t, 2> l{1.0e-3, 1.0e3};
            if (draw > 0) {
                for (auto& x : l)
                    x = std::pow(value_t(10.0), value_t(3.0) * rnd());
            }
            mat2 const S0 = stretch(l[0], l[1]);
            mat2 const A = mul(rotation_matrix(R0), S0);
            auto const [R, S] = polar_decomposition(A);
            r_err = std::max(r_err, same(R, R0));
            s_err = std::max(s_err, relm(S, S0));
            res = std::max(res, residual(A, R, S));
            neg = std::min(neg, min_eigen(S));
            symmetric = symmetric && S[0][1] == S[1][0];
            c0_sign = c0_sign && R.c0 >= 0.0;
            // no rotation on a grid of 720 angles does better than R
            value_t const fR = objective_of(A, R);
            for (int j = 0; j < 720; ++j) {
                value_t const a = value_t(pi) * (value_t(j) / value_t(360.0) - 1.0);
                brute = std::max(brute, (objective(A, a) - fR) / msize(A));
            }
        }
        // measured, with and without fused multiply-add: R 1.6e-16 / 1.7e-16, S 5.8e-16 /
        // 5.8e-16, A - R S 5.8e-16 / 5.6e-16; the smallest eigenvalue of S over its
        // largest 1e-6 (the spread's own); the best grid angle 7.2e-10 below R's
        CHECK(r_err < 1.0e-14);
        CHECK(s_err < 1.0e-14);
        CHECK(res < 1.0e-14);
        CHECK(neg > 0.0);
        CHECK(brute < 1.0e-14);
        CHECK(symmetric);
        CHECK(c0_sign);

        // a half turn, and the half turn of a diagonal A, whose stretch comes out exact
        {
            mvec2d_e const R0 = get_rotor(e12_2d, value_t(pi));
            mat2 const S0 = stretch(0.5, 2.0);
            mat2 const A = mul(rotation_matrix(R0), S0);
            auto const [R, S] = polar_decomposition(A);
            // measured, with and without fused multiply-add: R 1.7e-17 / 1.7e-17,
            // S 8.6e-17 / 8.6e-17, A - R S 0 / 0
            CHECK(same(R, R0) < 1.0e-14);
            CHECK(relm(S, S0) < 1.0e-14);
            CHECK(residual(A, R, S) < 1.0e-14);
            auto const [Rd, Sd] = polar_decomposition(diag(-0.5, -2.0));
            CHECK(Rd.c0 == 0.0);
            CHECK(Rd.c1 == -1.0);
            CHECK(relm(Sd, diag(0.5, 2.0)) == 0.0);
        }
        // rank one: S0 of eigenvalues (2, 0)
        {
            mvec2d_e const R0 = rotor();
            mat2 const S0 = stretch(2.0, 0.0);
            mat2 const A = mul(rotation_matrix(R0), S0);
            auto const [R, S] = polar_decomposition(A);
            // measured, with and without fused multiply-add: R 0 / 1.6e-16, S 9.2e-17 /
            // 3.7e-16, A - R S 8.2e-17 / 3.3e-16, the smallest eigenvalue of S over its
            // largest 5.6e-17 / 5.6e-17
            CHECK(same(R, R0) < 1.0e-14);
            CHECK(relm(S, S0) < 1.0e-14);
            CHECK(residual(A, R, S) < 1.0e-14);
            CHECK(min_eigen(S) > -1.0e-14);
        }
        // rank one with a zero column: A = [[0, 1], [0, 0]] turns by -pi/2 and leaves
        // S = [[0, 0], [0, 1]]; a symmetric rank one A is its own stretch
        {
            auto const [R, S] = polar_decomposition(mat2{{{0.0, 1.0}, {0.0, 0.0}}});
            // measured, with and without fused multiply-add: R 1.1e-16 / 1.1e-16,
            // S 2.2e-16 / 2.2e-16
            CHECK(nrm(R - get_rotor(e12_2d, value_t(-0.5 * pi))) < 1.0e-15);
            CHECK(relm(S, diag(0.0, 1.0)) < 1.0e-15);
            mat2 const P{{{1.0, 2.0}, {2.0, 4.0}}};
            auto const [Rp, Sp] = polar_decomposition(P);
            CHECK(Rp == mvec2d_e(1.0, 0.0));
            CHECK(relm(Sp, P) == 0.0);
        }
        // a pure rotation: S = 1, R is get_rotor_from_matrix()'s
        {
            mat2 const A = rotation_matrix(rotor());
            auto const [R, S] = polar_decomposition(A);
            // measured, with and without fused multiply-add: S - 1 2.2e-16 / 1.1e-16, R 0
            // / 0
            CHECK(relm(S, diag(1.0, 1.0)) < 1.0e-14);
            CHECK(nrm(R - get_rotor_from_matrix(A)) < 1.0e-14);
        }
        // equivariance: polar(Q A) = (Q R, S), polar(A Q) = (R Q, Q^T S Q)
        {
            mvec2d_e const R0 = rotor(), Qr = rotor();
            mat2 const A = mul(rotation_matrix(R0), stretch(0.2, 4.0));
            mat2 const Qm = rotation_matrix(Qr);
            auto const [R, S] = polar_decomposition(A);
            auto const [Rl, Sl] = polar_decomposition(mul(Qm, A));
            auto const [Rr, Sr] = polar_decomposition(mul(A, Qm));
            // measured, with and without fused multiply-add: Q R 0 / 1.1e-16, S 3.2e-16 /
            // 8.0e-17, R Q 0 / 1.1e-16, Q^T S Q 1.6e-16 / 1.6e-16
            CHECK(same(Rl, Qr * R) < 1.0e-14);
            CHECK(relm(Sl, S) < 1.0e-14);
            CHECK(same(Rr, R * Qr) < 1.0e-14);
            CHECK(relm(Sr, mul(transpose(Qm), mul(S, Qm))) < 1.0e-14);
        }
        // the ega3d split of diag(A, 1) is this one: its rotor lies in the e12 plane, its
        // stretch is diag(S, 1)
        {
            value_t d3r = 0.0, d3s = 0.0;
            for (int k = 0; k < 20; ++k) {
                std::array<value_t, 2> l{2.0, 0.0}; // the first draw has rank one
                if (k > 0) {
                    for (auto& x : l)
                        x = std::pow(value_t(10.0), rnd());
                }
                mat2 const A = mul(rotation_matrix(rotor()), stretch(l[0], l[1]));
                auto const [R, S] = polar_decomposition(A);
                mat3 const A3{
                    {{A[0][0], A[0][1], 0.0}, {A[1][0], A[1][1], 0.0}, {0.0, 0.0, 1.0}}};
                auto const [R3, S3] = polar_decomposition(A3);
                mvec3d_e const Re(scalar3d(R.c0), bivec3d{0.0, 0.0, R.c1});
                d3r = std::max(d3r, std::min(nrm(Re - R3), nrm(Re + R3)));
                mat2 const S3b{{{S3[0][0], S3[0][1]}, {S3[1][0], S3[1][1]}}};
                d3s = std::max({d3s, relm(S, S3b), std::abs(S3[2][2] - value_t(1.0)),
                                std::abs(S3[0][2]), std::abs(S3[1][2])});
            }
            // measured, with and without fused multiply-add: R 2.5e-16 / 2.5e-16,
            // S 5.9e-16 / 7.9e-16
            CHECK(d3r < 1.0e-14);
            CHECK(d3s < 1.0e-14);
        }
        // the refusals: det A < 0, and A = 0; rank one is not refused (above)
        CHECK_THROWS_WITH_AS(polar_decomposition(diag(1.0, -2.0)),
                             "polar_decomposition: det A < 0, no rotation leaves a "
                             "positive semidefinite stretch (the nearest rotation turns "
                             "by atan2(a10 - a01, a00 + a11))",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(polar_decomposition(mat2{{{0.0, 1.0}, {1.0, 0.0}}}),
                             "polar_decomposition: det A < 0, no rotation leaves a "
                             "positive semidefinite stretch (the nearest rotation turns "
                             "by atan2(a10 - a01, a00 + a11))",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(polar_decomposition(mat2{}),
                             "polar_decomposition: A = 0, the turn is not determined",
                             std::invalid_argument);
        // FALSIFICATION: for a non-normal A, the left stretch A R^T in the place of S and
        // rev(R) in the place of R do not reproduce A, and the angle
        // atan2(a10 + a01, a00 + a11) does not maximize tr(R^T A)
        {
            mat2 const A{{{1.0, 2.0}, {0.3, 1.5}}};
            auto const [R, S] = polar_decomposition(A);
            value_t const wrong = std::atan2(A[1][0] + A[0][1], A[0][0] + A[1][1]);
            // measured: A R^T 0.614, rev(R) 1.33, the wrong angle 2.33 below R's
            CHECK(residual(A, R, mul(A, transpose(rotation_matrix(R)))) > 0.1);
            CHECK(residual(A, rev(R), S) > 0.1);
            CHECK(objective_of(A, R) - objective(A, wrong) > 0.1);
        }
    }

    TEST_CASE("ega3d: the polar decomposition, a stretch then a turn")
    {
        // polar_decomposition(A) = {R, S}: A x = rotate(S x, R), the rotor R with a
        // non-negative scalar part, S symmetric positive semidefinite. R is fit_rotor's
        // eigenvector for the pairs (e_k, A e_k), exact at a half turn and at rank two.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using mat3 = std::array<std::array<value_t, 3>, 3>;
        auto mul = [](mat3 const& a, mat3 const& b) {
            mat3 c{};
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    for (size_t k = 0; k < 3; ++k)
                        c[i][j] += a[i][k] * b[k][j];
            return c;
        };
        auto transpose = [](mat3 const& a) {
            mat3 t{};
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    t[i][j] = a[j][i];
            return t;
        };
        auto size = [](mat3 const& a) { // the largest entry's magnitude
            value_t m = 0.0;
            for (auto const& row : a)
                for (value_t const x : row)
                    m = std::max(m, std::abs(x));
            return m;
        };
        auto relm = [&size](mat3 const& a, mat3 const& b) { // relative to b, floor 1
            value_t d = 0.0;
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    d = std::max(d, std::abs(a[i][j] - b[i][j]));
            return d / std::max(value_t(1.0), size(b));
        };
        // A == R S as maps: A e_k against rotate(S e_k, R), relative to A
        auto residual = [&size](mat3 const& A, mvec3d_e const& R, mat3 const& S) {
            value_t d = 0.0;
            for (size_t k = 0; k < 3; ++k) {
                vec3d const x = rotate(vec3d{S[0][k], S[1][k], S[2][k]}, R);
                d = std::max({d, std::abs(x.x - A[0][k]), std::abs(x.y - A[1][k]),
                              std::abs(x.z - A[2][k])});
            }
            return d / std::max(value_t(1.0), size(A));
        };
        auto same = [](mvec3d_e const& Q, mvec3d_e const& R) {
            return std::min(nrm(Q - R), nrm(Q + R));
        };
        auto diag = [](value_t a, value_t b, value_t c) {
            return mat3{{{a, 0.0, 0.0}, {0.0, b, 0.0}, {0.0, 0.0, c}}};
        };
        xcheck::rng rnd(31);
        auto rotor = [&rnd] { // drawn in order: the plane, then the angle
            bivec3d const B{rnd(), rnd(), rnd()};
            value_t const a = value_t(pi) * rnd();
            return get_rotor(B, a);
        };
        // S0 = Q diag(l) Q^T, symmetric positive semidefinite with the eigenvalues l
        auto stretch = [&](value_t l1, value_t l2, value_t l3) {
            mat3 const Q = rotation_matrix(rotor());
            return mul(Q, mul(diag(l1, l2, l3), transpose(Q)));
        };
        // the smallest eigenvalue of S relative to its largest: >= 0 up to rounding
        auto min_eigen = [](mat3 const& S) {
            std::vector<value_t> a(9);
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    a[i * 3 + j] = S[i][j];
            auto const e = hd::ga::detail::sym_eigen(a, 3);
            value_t const lo = std::min({e.values[0], e.values[1], e.values[2]});
            value_t const hi = std::max({e.values[0], e.values[1], e.values[2]});
            return lo / hi;
        };

        // random A = R0 S0, the eigenvalues of S0 spread over 1e-3 .. 1e3. The turn is
        // as well determined as A allows: a perturbation of A moves R by up to its size
        // over the sum of the two smallest stretches, so R's error is compared after
        // dividing by kappa = l_max / (l_mid + l_min)
        value_t r_err = 0.0, s_err = 0.0, res = 0.0, neg = 1.0;
        bool symmetric = true, c0_sign = true;
        for (int draw = 0; draw < 100; ++draw) {
            mvec3d_e const R0 = rotor();
            std::array<value_t, 3> l{1.0e-3, 1.0, 1.0e3};
            if (draw > 0) {
                for (auto& x : l)
                    x = std::pow(value_t(10.0), value_t(3.0) * rnd());
            }
            mat3 const S0 = stretch(l[0], l[1], l[2]);
            std::sort(l.begin(), l.end());
            value_t const kappa = l[2] / (l[0] + l[1]);
            mat3 const A = mul(rotation_matrix(R0), S0);
            auto const [R, S] = polar_decomposition(A);
            r_err = std::max(r_err, same(R, R0) / kappa);
            s_err = std::max(s_err, relm(S, S0));
            res = std::max(res, residual(A, R, S));
            neg = std::min(neg, min_eigen(S));
            symmetric = symmetric && S[0][1] == S[1][0] && S[0][2] == S[2][0] &&
                        S[1][2] == S[2][1];
            c0_sign = c0_sign && R.c0 >= 0.0;
        }
        // measured, with and without fused multiply-add: R's error over kappa 4.5e-16 /
        // 4.3e-16, S 8.0e-16 / 8.3e-16, A - R S 9.3e-16 / 9.9e-16; the smallest
        // eigenvalue of S over its largest 1e-6 (the spread's own)
        CHECK(r_err < 1.0e-14);
        CHECK(s_err < 1.0e-14);
        CHECK(res < 1.0e-14);
        CHECK(neg > 0.0);
        CHECK(symmetric);
        CHECK(c0_sign);

        // a half turn: the frame form 1 + sum_k f_k e_k of R0's frame vanishes there
        {
            mvec3d_e const R0 = get_rotor(bivec3d{0.3, -0.4, 0.866}, pi);
            mat3 const S0 = stretch(0.5, 2.0, 3.0);
            mat3 const A = mul(rotation_matrix(R0), S0);
            auto const [R, S] = polar_decomposition(A);
            // measured, with and without fused multiply-add: R 4.7e-16 / 6.5e-16, S
            // 3.5e-16 / 3.5e-16, A - R S 4.8e-16 / 6.2e-16
            CHECK(same(R, R0) < 1.0e-14);
            CHECK(relm(S, S0) < 1.0e-14);
            CHECK(residual(A, R, S) < 1.0e-14);
            mvec3d_e const F = mvec3d_e(scalar3d(1.0), bivec3d{}) +
                               rotate(e1_3d, R0) * e1_3d + rotate(e2_3d, R0) * e2_3d +
                               rotate(e3_3d, R0) * e3_3d;
            CHECK(nrm(F) < 1.0e-14); // FALSIFICATION: nothing to normalize
        }
        // rank two: S0 of eigenvalues (2, 0.5, 0)
        {
            mvec3d_e const R0 = rotor();
            mat3 const S0 = stretch(2.0, 0.5, 0.0);
            mat3 const A = mul(rotation_matrix(R0), S0);
            auto const [R, S] = polar_decomposition(A);
            // measured, with and without fused multiply-add: R 6.3e-16 / 3.9e-16, S
            // 3.9e-16 / 4.3e-16, A - R S 2.9e-16 / 5.9e-16, the smallest eigenvalue of S
            // over its largest -4.6e-17 / 1.6e-17
            CHECK(same(R, R0) < 1.0e-14);
            CHECK(relm(S, S0) < 1.0e-14);
            CHECK(residual(A, R, S) < 1.0e-14);
            CHECK(min_eigen(S) > -1.0e-14);
        }
        // coplanar directions, the case of fitting a rotor to pairs: A = sum_i v_i u_i^T
        // with every u_i in the e12 plane has a zero third column. The polar factor is
        // the rotor fit_rotor() returns; Doran and Lasenby's A (A^T A)^(-1/2),
        // Geometric Algebra for Physicists, eq. (12.148), divides by the zero
        // eigenvalue of A^T A and returns NaN
        {
            mvec3d_e const R0 = get_rotor(bivec3d{0.3, -0.4, 0.866}, 2.5);
            std::vector<vec3d> const u{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.6, 0.8, 0.0}};
            std::vector<vec3d> v;
            mat3 A{};
            for (auto const& x : u) {
                vec3d const y = rotate(x, R0);
                v.push_back(y);
                std::array<value_t, 3> const xa{x.x, x.y, x.z}, ya{y.x, y.y, y.z};
                for (size_t i = 0; i < 3; ++i)
                    for (size_t j = 0; j < 3; ++j)
                        A[i][j] += ya[i] * xa[j];
            }
            auto const [R, S] = polar_decomposition(A);
            // measured, with and without fused multiply-add: R 1.6e-16 / 1.5e-16, against
            // fit_rotor 2.6e-16 / 1.5e-16, A - R S 4.4e-16 / 1.5e-16
            CHECK(same(R, R0) < 1.0e-14);
            CHECK(nrm(R - fit_rotor(u, v)) < 1.0e-14);
            CHECK(residual(A, R, S) < 1.0e-14);
            // FALSIFICATION: (12.148), (A^T A)^(-1/2) from the eigenvectors of A^T A
            mat3 const AtA = mul(transpose(A), A);
            std::vector<value_t> a(9);
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    a[i * 3 + j] = AtA[i][j];
            auto const e = hd::ga::detail::sym_eigen(a, 3);
            mat3 Wm{};
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    for (size_t k = 0; k < 3; ++k)
                        Wm[i][j] += e.vectors[i * 3 + k] / std::sqrt(e.values[k]) *
                                    e.vectors[j * 3 + k];
            mat3 const Rdl = mul(A, Wm);
            bool any_nan = false;
            for (auto const& row : Rdl)
                for (value_t const x : row)
                    any_nan = any_nan || std::isnan(x);
            CHECK(any_nan);
        }
        // the smallest stretch 1e-12, which is not a rank below two
        {
            mvec3d_e const R0 = rotor();
            mat3 const S0 = stretch(1.0, 0.5, 1.0e-12);
            mat3 const A = mul(rotation_matrix(R0), S0);
            auto const [R, S] = polar_decomposition(A);
            // measured, with and without fused multiply-add: R 1.2e-16 / 1.8e-16, S
            // 3.3e-16 / 2.2e-16, A - R S 1.1e-16 / 1.1e-16
            CHECK(same(R, R0) < 1.0e-14);
            CHECK(relm(S, S0) < 1.0e-14);
            CHECK(residual(A, R, S) < 1.0e-14);
        }
        // a pure rotation: S = 1, R is get_rotor_from_matrix()'s
        {
            mat3 const A = rotation_matrix(rotor());
            auto const [R, S] = polar_decomposition(A);
            // measured, with and without fused multiply-add: S - 1 4.4e-16 / 8.9e-16, R
            // 2.1e-16 / 2.8e-16
            CHECK(relm(S, diag(1.0, 1.0, 1.0)) < 1.0e-14);
            CHECK(nrm(R - get_rotor_from_matrix(A)) < 1.0e-14);
        }
        // equivariance: polar(Q A) = (Q R, S), polar(A Q) = (R Q, Q^T S Q)
        {
            mvec3d_e const R0 = rotor(), Qr = rotor();
            mat3 const A = mul(rotation_matrix(R0), stretch(0.2, 1.5, 4.0));
            mat3 const Qm = rotation_matrix(Qr);
            auto const [R, S] = polar_decomposition(A);
            auto const [Rl, Sl] = polar_decomposition(mul(Qm, A));
            auto const [Rr, Sr] = polar_decomposition(mul(A, Qm));
            // measured, with and without fused multiply-add: Q R 1.3e-16 / 1.9e-16, S
            // 4.7e-16 / 3.6e-16, R Q 3.4e-16 / 1.2e-16, Q^T S Q 2.5e-16 / 1.7e-16
            CHECK(same(Rl, Qr * R) < 1.0e-14);
            CHECK(relm(Sl, S) < 1.0e-14);
            CHECK(same(Rr, R * Qr) < 1.0e-14);
            CHECK(relm(Sr, mul(transpose(Qm), mul(S, Qm))) < 1.0e-14);
            // FALSIFICATION: the left stretch A R^T in the place of S, and rev(R) in the
            // place of R, do not reproduce A for a non-normal A
            // measured: A - V R 0.49, A - rev(R) S 0.29
            CHECK(residual(A, R, mul(A, transpose(rotation_matrix(R)))) > 0.1);
            CHECK(residual(A, rev(R), S) > 0.1);
        }
        // the refusals: det A < 0, and a rank below two
        CHECK_THROWS_WITH_AS(polar_decomposition(diag(-1.0, -1.0, -1.0)),
                             "polar_decomposition: det A < 0, no rotation leaves a "
                             "positive semidefinite stretch (fit_rotor gives the nearest "
                             "rotation)",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(polar_decomposition(diag(1.0, 2.0, -3.0)),
                             "polar_decomposition: det A < 0, no rotation leaves a "
                             "positive semidefinite stretch (fit_rotor gives the nearest "
                             "rotation)",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(polar_decomposition(mat3{
                                 {{1.0, 2.0, 3.0}, {2.0, 4.0, 6.0}, {-1.0, -2.0, -3.0}}}),
                             "polar_decomposition: the rank of A is below two, the turn "
                             "is not determined",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(polar_decomposition(mat3{}),
                             "polar_decomposition: the rank of A is below two, the turn "
                             "is not determined",
                             std::invalid_argument);
    }

    TEST_CASE("ega2d / ega3d: a small target, angle or frame is not a degenerate one")
    {
        // A SMALL object is not a degenerate one (2026-10-27). The storage types'
        // operator/ refused any divisor below 5.5e-16, absolutely, and overruled the
        // relative guards in front of it; the projections, angles and reciprocal frames
        // carried their own absolute floors. Each answer here is the unit-size one,
        // scaled as the contract says, and a ZERO object is still refused.
        double const s = 1.0e-8;
        vec3d const v{0.3, -0.7, 0.5}, w{1.0, 2.0, -0.5};
        bivec3d const B{0.2, -0.4, 0.9};
        CHECK(is_close(project_onto(v, vec3d(s * w)), project_onto(v, w)));
        CHECK(is_close(project_onto(v, bivec3d(s * B)), project_onto(v, B)));
        CHECK(std::abs(angle(vec3d(s * v), vec3d(s * w)) - angle(v, w)) <
              scaled_tol(1.0e-12));
        CHECK(std::abs(angle(vec3d(s * v), bivec3d(s * B)) - angle(v, B)) <
              scaled_tol(1.0e-12));
        vec2d const v2{0.3, -0.7}, w2{1.0, 2.0};
        CHECK(is_close(project_onto(v2, vec2d(s * w2)), project_onto(v2, w2)));
        CHECK(std::abs(angle(vec2d(s * v2), vec2d(s * w2)) - angle(v2, w2)) <
              scaled_tol(1.0e-12));
        // a frame of vectors 1e-6 long: its reciprocal frame is 1e6 times the unit one's
        auto const F = reciprocal_frame(vec3d(1.0e-6 * w), vec3d(1.0e-6 * v),
                                        vec3d{0.0, 0.0, 1.0e-6});
        auto const U = reciprocal_frame(w, v, vec3d{0.0, 0.0, 1.0});
        for (size_t i = 0; i < 3; ++i)
            CHECK(is_close(vec3d(1.0e-6 * F[i]), U[i]));
        CHECK(is_close(reciprocal_frame(vec2d(1.0e-6 * v2), vec2d(1.0e-6 * w2))[0],
                       vec2d(1.0e6 * reciprocal_frame(v2, w2)[0])));
        // ... and zero, or a dependent frame, is refused
        CHECK_THROWS(project_onto(v, vec3d{}));
        CHECK_THROWS(angle(v, vec3d{}));
        CHECK_THROWS(reciprocal_frame(w, vec3d(2.0 * w), v));
    }

    TEST_CASE("ega3d: the rate of a rotor and the rate of its generator")
    {
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the rates are central differences at "
                    "h = 1e-6, below float's resolution");
            return;
        }
        fmt::println("ega3d: the rate of a rotor against the rate of its generator");

        // R(t) = exp(-1/2 B(t)) R_0 in the world frame, R_0 exp(-1/2 B(t)) in the body
        // frame, with B(t) = B_0 + t B_1 (ga_docu.pdf, "Motion in EGA"). The rate of the
        // rotor is DEFINED by Rdot = -1/2 Omega_w R = -1/2 R Omega_b, and it is the rate
        // of the generator, Bdot = B_1, only where B and Bdot commute: a FIXED plane of
        // rotation. When the plane turns, to first order in B,
        //
        //     Omega_w = Bdot - 1/2 cmt(B, Bdot) + ...
        //     Omega_b = Bdot + 1/2 cmt(B, Bdot) + ...
        //
        // -- the signs of PGA's reversed, since the exponent carries -1/2 B. The rates
        // are taken from the rotor by central differences, Omega_w = -2 Rdot rev(R) and
        // Omega_b = -2 rev(R) Rdot; each formula is checked by its ORDER: halving B_0
        // cuts the residual by ~4 when it is right, by ~2 when it is not.
        value_t const h = 1.0e-6;
        mvec3d_e const R0 = exp(-0.5 * bivec3d{0.2, -0.4, 0.3});
        auto n = [](bivec3d const& b) {
            return std::sqrt(b.x * b.x + b.y * b.y + b.z * b.z);
        };
        auto residuals = [&](bivec3d const& B0, bivec3d const& B1) {
            auto Rw = [&](value_t t) { return exp(-0.5 * (B0 + t * B1)) * R0; };
            auto Rb = [&](value_t t) { return R0 * exp(-0.5 * (B0 + t * B1)); };
            mvec3d_e const dRw = (0.5 / h) * (Rw(h) - Rw(-h));
            mvec3d_e const dRb = (0.5 / h) * (Rb(h) - Rb(-h));
            bivec3d const Ow = gr2(-2.0 * (dRw * rev(Rw(0.0))));
            bivec3d const Ob = gr2(-2.0 * (rev(Rb(0.0)) * dRb));
            bivec3d const c = cmt(B0, B1);
            return std::array<value_t, 4>{n(Ow - B1), n(Ow - B1 + 0.5 * c), n(Ob - B1),
                                          n(Ob - B1 - 0.5 * c)};
        };
        struct rate_case {
            char const* name;
            bivec3d B0, B1;
            bool commute;
        };
        std::vector<rate_case> const cases{{"a fixed plane", 0.4 * bivec3d{0.6, 0.0, 0.8},
                                            1.2 * bivec3d{0.6, 0.0, 0.8}, true},
                                           {"a turning plane", bivec3d{0.36, 0.16, -0.12},
                                            bivec3d{0.3, -0.2, 0.5}, false}};
        fmt::println("    {:18s} {:>9s}  {:>17s}  {:>17s}  {:>17s}  {:>17s}", "rotation",
                     "cmt", "Omega_w - Bdot", "... + 1/2 cmt", "Omega_b - Bdot",
                     "... - 1/2 cmt");
        for (auto const& k : cases) {
            CAPTURE(k.name);
            auto const r1 = residuals(k.B0, k.B1);
            auto const r2 = residuals(0.5 * k.B0, k.B1);
            value_t const c = n(cmt(k.B0, k.B1));
            if (k.commute) {
                CHECK(c < 1.0e-15);
                for (value_t const r : r1)
                    CHECK(r < 1.0e-8);
            }
            else {
                CHECK(c > 0.05);
                CHECK(r1[0] / r2[0] < 2.5); // Omega_w = Bdot: first order
                CHECK(r1[1] / r2[1] > 3.5); // Omega_w = Bdot - 1/2 cmt: second order
                CHECK(r1[2] / r2[2] < 2.5); // Omega_b = Bdot: first order
                CHECK(r1[3] / r2[3] > 3.5); // Omega_b = Bdot + 1/2 cmt: second order
            }
            fmt::println(
                "    {:18s} {:9.2e}  {:9.2e} ({:4.1f})  {:9.2e} ({:4.1f})  {:9.2e} "
                "({:4.1f})  {:9.2e} ({:4.1f})",
                k.name, c, r1[0], r1[0] / r2[0], r1[1], r1[1] / r2[1], r1[2],
                r1[2] / r2[2], r1[3], r1[3] / r2[3]);
        }
        fmt::println("");
    }

    TEST_CASE(
        "ega2d / ega3d: the transwedge sum is the geometric product on every basis pair")
    {
        fmt::println("ega2d / ega3d: the transwedge sum is the geometric product on "
                     "every basis pair");

        // eqn. (grp_twdg) of the documentation from the algebra's own wedge, regressive
        // wedge, complements and dual, on every pair of basis blades; the regressive form
        // where the algebra has a regressive geometric product. The falsifiers: the
        // other sign pattern, (-1)^(k(k+1)/2), and the complement in place of the dual,
        // which only an identity metric cannot tell apart
        struct twdg_ega2d {
            static mvec2d lc(mvec2d const& x) { return l_cmpl(x); }
            static mvec2d rc(mvec2d const& x) { return r_cmpl(x); }
            static mvec2d rd(mvec2d const& x) { return r_dual(x); }
            static mvec2d w(mvec2d const& x, mvec2d const& y)
            {
                return hd::ga::ega::wdg(x, y);
            }
            static mvec2d rw(mvec2d const& x, mvec2d const& y)
            {
                return hd::ga::ega::rwdg(x, y);
            }
            static mvec2d gp(mvec2d const& x, mvec2d const& y) { return x * y; }
        };
        struct twdg_ega3d {
            static mvec3d lc(mvec3d const& x) { return cmpl(x); }
            static mvec3d rc(mvec3d const& x) { return cmpl(x); }
            static mvec3d rd(mvec3d const& x) { return dual(x); }
            static mvec3d w(mvec3d const& x, mvec3d const& y)
            {
                return hd::ga::ega::wdg(x, y);
            }
            static mvec3d rw(mvec3d const& x, mvec3d const& y)
            {
                return hd::ga::ega::rwdg(x, y);
            }
            static mvec3d gp(mvec3d const& x, mvec3d const& y) { return x * y; }
        };
        CHECK(transwedge::gpr_mismatches<mvec2d, 2, twdg_ega2d>() == 0);
        CHECK(transwedge::gpr_mismatches<mvec2d, 2, twdg_ega2d>(true) > 0);
        // identity metric: the complement in place of the dual changes nothing
        CHECK(transwedge::gpr_mismatches<mvec2d, 2, twdg_ega2d>(false, true) == 0);
        CHECK(transwedge::gpr_mismatches<mvec3d, 3, twdg_ega3d>() == 0);
        CHECK(transwedge::gpr_mismatches<mvec3d, 3, twdg_ega3d>(true) > 0);
        // identity metric: the complement in place of the dual changes nothing
        CHECK(transwedge::gpr_mismatches<mvec3d, 3, twdg_ega3d>(false, true) == 0);
    }

    TEST_CASE("ega2d / ega3d: a product evaluates the terms of its algebra and no more")
    {
        // one multiplication for every pair of basis blades whose product is not zero,
        // one addition less than terms for every coefficient; the smallest number of
        // operand pairs says that the overloads were found (ga_test_op_count.hpp)
        using op_count::check_products;

        op_count::types<scalar2d, vec2d, pscalar2d, mvec2d_e, mvec2d> const of_ega2d;
        CHECK(check_products(of_ega2d, "ega2d geometric", OP_COUNT_PRODUCT(a * b)) >= 25);
        CHECK(check_products(of_ega2d, "ega2d wdg", OP_COUNT_PRODUCT(wdg(a, b))) >= 25);
        CHECK(check_products(of_ega2d, "ega2d rwdg", OP_COUNT_PRODUCT(rwdg(a, b))) >= 25);
        CHECK(check_products(of_ega2d, "ega2d dot", OP_COUNT_PRODUCT(dot(a, b))) >= 5);
        CHECK(check_products(of_ega2d, "ega2d <<", OP_COUNT_PRODUCT(a << b)) >= 25);
        CHECK(check_products(of_ega2d, "ega2d >>", OP_COUNT_PRODUCT(a >> b)) >= 25);
        CHECK(check_products(of_ega2d, "ega2d cmt", OP_COUNT_PRODUCT(cmt(a, b))) >= 10);
        CHECK(check_products(of_ega2d, "ega2d twdg1", OP_COUNT_PRODUCT(twdg1(a, b))) >=
              3);
        CHECK(check_products(of_ega2d, "ega2d rtwdg1", OP_COUNT_PRODUCT(rtwdg1(a, b))) >=
              3);

        op_count::types<scalar3d, vec3d, bivec3d, pscalar3d, mvec3d_e, mvec3d_u,
                        mvec3d> const of_ega3d;
        CHECK(check_products(of_ega3d, "ega3d geometric", OP_COUNT_PRODUCT(a * b)) >= 49);
        CHECK(check_products(of_ega3d, "ega3d wdg", OP_COUNT_PRODUCT(wdg(a, b))) >= 49);
        CHECK(check_products(of_ega3d, "ega3d rwdg", OP_COUNT_PRODUCT(rwdg(a, b))) >= 49);
        CHECK(check_products(of_ega3d, "ega3d dot", OP_COUNT_PRODUCT(dot(a, b))) >= 7);
        CHECK(check_products(of_ega3d, "ega3d <<", OP_COUNT_PRODUCT(a << b)) >= 49);
        CHECK(check_products(of_ega3d, "ega3d >>", OP_COUNT_PRODUCT(a >> b)) >= 49);
        CHECK(check_products(of_ega3d, "ega3d cmt", OP_COUNT_PRODUCT(cmt(a, b))) >= 17);
        CHECK(check_products(of_ega3d, "ega3d twdg1", OP_COUNT_PRODUCT(twdg1(a, b))) >=
              6);
        CHECK(check_products(of_ega3d, "ega3d rtwdg1", OP_COUNT_PRODUCT(rtwdg1(a, b))) >=
              6);
    }

    TEST_CASE("ega2d / ega3d: what a rotation evaluates, for one object and for many")
    {
        using op_count::batch_ops, op_count::count, op_count::count_batch;
        using op_count::general, op_count::of, op_count::ops;

        // one object: the two products of the sandwich without the part that cancels; a
        // list of them: the rotor's products collected into the rotation matrix, once
        auto const R2 = general<mvec2d_e>();
        auto const v2 = general<vec2d>();
        CHECK(count([&] { return rotate(v2, R2); }) == ops{8, 4});
        batch_ops const vecs2 = count_batch([&](std::size_t n) {
            return rotate(std::vector<of<vec2d>>(n, general<vec2d>()), R2);
        });
        CHECK(vecs2.once == ops{3, 2});
        CHECK(vecs2.each == ops{4, 2});

        auto const R = general<mvec3d_e>();
        auto const v = general<vec3d>();
        auto const B = general<bivec3d>();
        CHECK(count([&] { return R * v; }) == ops{12, 8});
        CHECK(count([&] { return R * v * rev(R); }) == ops{28, 20});
        CHECK(count([&] { return rotate(v, R); }) == ops{24, 17});
        CHECK(count([&] { return rotate(B, R); }) == ops{24, 17});
        batch_ops const vecs = count_batch([&](std::size_t n) {
            return rotate(std::vector<of<vec3d>>(n, general<vec3d>()), R);
        });
        CHECK(vecs.once == ops{10, 17});
        CHECK(vecs.each == ops{9, 6});
        batch_ops const bivecs = count_batch([&](std::size_t n) {
            return rotate(std::vector<of<bivec3d>>(n, general<bivec3d>()), R);
        });
        CHECK(bivecs.once == ops{10, 17});
        CHECK(bivecs.each == ops{9, 6});
    }
}
