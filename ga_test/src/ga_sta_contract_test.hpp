// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include "ga/ga_sta.hpp"

#include "ga_test_arith_check.hpp"
#include "ga_test_op_count.hpp"
#include "ga_test_sandwich_forms.hpp"
#include "ga_test_tolerance.hpp" // scaled_tol, per_precision, value_t_is_double
#include "ga_test_transwedge.hpp"

#include <cstddef>
#include <vector>

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::sta; // use specific operations of STA (Space-Time Algebra)

/////////////////////////////////////////////////////////////////////////////////////////
// STA contracts: the arithmetic of every value type, and the operations of
// ga_sta4ds_ops*.hpp that the topical tests did not reach
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("STA contracts")
{
    TEST_CASE("sta4ds: arithmetic contract of every value type")
    {
        arith_check::check<scalar4ds>("scalar4ds");
        arith_check::check<vec4ds>("vec4ds");
        arith_check::check<bivec4ds>("bivec4ds");
        arith_check::check<trivec4ds>("trivec4ds");
        arith_check::check<pscalar4ds>("pscalar4ds");
        arith_check::check<mvec4ds_e>("mvec4ds_e");
        arith_check::check<mvec4ds_u>("mvec4ds_u");
        arith_check::check<mvec4ds>("mvec4ds");
    }

    TEST_CASE("sta4ds: the grade of every value type")
    {
        CHECK(gr(scalar4ds{}) == 0);
        CHECK(gr(vec4ds{}) == 1);
        CHECK(gr(bivec4ds{}) == 2);
        CHECK(gr(trivec4ds{}) == 3);
        CHECK(gr(pscalar4ds{}) == 4);
    }

    TEST_CASE("sta4ds: normalize scales a blade to nrm_sq = +/-1 by its causal kind")
    {
        // timelike -> +1, spacelike -> -1, lightlike (null) is returned unchanged
        vec4ds const t(0.0, 0.0, 0.0, 2.0);
        vec4ds const s(3.0, 0.0, 0.0, 0.0);
        vec4ds const n(1.0, 0.0, 0.0, 1.0);
        CHECK(normalize(t) == vec4ds(0.0, 0.0, 0.0, 1.0));
        CHECK(value_t(nrm_sq(normalize(t))) == doctest::Approx(1.0));
        CHECK(normalize(s) == vec4ds(1.0, 0.0, 0.0, 0.0));
        CHECK(value_t(nrm_sq(normalize(s))) == doctest::Approx(-1.0));
        CHECK(normalize(n) == n);

        // a bivector and a trivector: unit |nrm_sq|, same direction
        bivec4ds const B(0.0, 0.0, 0.0, 0.0, 0.0, 4.0); // 4 g12
        CHECK(normalize(B) == bivec4ds(0.0, 0.0, 0.0, 0.0, 0.0, 1.0));
        CHECK(std::abs(value_t(nrm_sq(normalize(
                  bivec4ds(1.0, 2.0, 0.5, -1.0, 0.0, 3.0))))) == doctest::Approx(1.0));
        trivec4ds const T(0.0, 0.0, 0.0, 5.0); // 5 g123
        CHECK(normalize(T) == trivec4ds(0.0, 0.0, 0.0, 1.0));

        // a scalar normalizes to its sign
        CHECK(normalize(scalar4ds(-3.0)) == scalar4ds(-1.0));
        CHECK(normalize(scalar4ds(0.25)) == scalar4ds(1.0));
    }

    TEST_CASE("sta4ds: transform of a full multivector transforms each grade")
    {
        auto const R = get_rotor(g12_4ds, deg2rad(30.0)) * get_boost(g14_4ds, 0.4);
        vec4ds const v(1.0, -2.0, 0.5, 3.0);
        bivec4ds const B(1.0, 2.0, 0.5, -1.0, 0.0, 3.0);
        trivec4ds const T(2.0, 0.0, -1.0, 0.5);
        mvec4ds const X = mvec4ds(scalar4ds(2.0)) + mvec4ds(v) + mvec4ds(B) + mvec4ds(T) +
                          mvec4ds(pscalar4ds(-1.5));
        // a unit rotor leaves the scalar and the pseudoscalar alone
        CHECK(transform(X, R) == mvec4ds(scalar4ds(2.0)) + mvec4ds(transform(v, R)) +
                                     mvec4ds(transform(B, R)) + mvec4ds(transform(T, R)) +
                                     mvec4ds(pscalar4ds(-1.5)));
    }

    TEST_CASE("sta4ds: is_congruent asks for the same subspace, is_close for the value")
    {
        // any two non-zero scalars (pseudoscalars) span the same subspace
        CHECK(is_congruent(scalar4ds(2.0), scalar4ds(-7.0)));
        CHECK(is_congruent(pscalar4ds(2.0), pscalar4ds(-7.0)));

        vec4ds const v(1.0, -2.0, 0.5, 3.0);
        CHECK(is_congruent(v, -4.0 * v));
        CHECK_FALSE(is_congruent(v, vec4ds(1.0, -2.0, 0.5, 3.1)));
        bivec4ds const B(1.0, 2.0, 0.5, -1.0, 0.0, 3.0);
        CHECK(is_congruent(B, 0.5 * B));
        CHECK_FALSE(is_congruent(B, bivec4ds(1.0, 2.0, 0.5, -1.0, 0.1, 3.0)));
        trivec4ds const T(2.0, 0.0, -1.0, 0.5);
        CHECK(is_congruent(T, -T));
        CHECK_FALSE(is_congruent(T, trivec4ds(2.0, 0.0, -1.0, 0.6)));

        CHECK(is_close(scalar4ds(3.0), scalar4ds(3.0 + 3.0e-14)));
        CHECK_FALSE(is_close(scalar4ds(3.0), scalar4ds(-3.0)));
        CHECK(is_close(pscalar4ds(0.5), pscalar4ds(0.5 + 1.0e-15)));
        CHECK_FALSE(is_close(pscalar4ds(0.5), pscalar4ds(0.6)));
    }

    TEST_CASE("sta4ds: is_congruent with a zero scalar or pseudoscalar")
    {
        CHECK(is_congruent(scalar4ds(0.0), scalar4ds(0.0)));
        CHECK_FALSE(is_congruent(scalar4ds(0.0), scalar4ds(2.0)));
        CHECK(is_congruent(pscalar4ds(0.0), pscalar4ds(0.0)));
        CHECK_FALSE(is_congruent(pscalar4ds(3.0), pscalar4ds(0.0)));
    }

    TEST_CASE("sta4ds: log round-trips on both sheets -- rotations, boosts, null rotors")
    {
        // A versor M and -M are ONE transformation (the double cover). exp(log(M)) must
        // perform M's transformation at every angle -- across pi and 2 pi, where the
        // sine of the half angle passes 0 -- and on BOTH sheets; it is checked by the
        // transformation, not the representation. A systematic check of every
        // algebra's logarithm, made 2026-10-27 after a far-sheet defect in one of them:
        // it found the far sheet wrong in the pga2dp rlog, in sta4ds for boosts and null
        // rotors, and in both cga rlogs, and a screw near a full turn 1e-7 off in pga3dp.
        bivec4ds const rot{0.0, 0.0, 0.0, 0.6, 0.0, 0.8},
            bst{0.6, 0.0, 0.8, 0.0, 0.0, 0.0};
        for (double const s : {1.0, -1.0}) {
            CAPTURE(s);
            for (double const a :
                 {0.3, pi - 1.0e-9, pi, pi + 1.0e-9, 2.0 * pi - 1.0e-9, 2.0 * pi,
                  2.0 * pi + 1.0e-9, 2.0 * pi + 0.3, 3.0 * pi, 4.0 * pi - 1.0e-9}) {
                CAPTURE(a);
                auto const R = s * get_rotor(rot, a);
                CHECK(is_same_transform(exp(log(R)), R));
            }
            for (double const f : {0.3, 2.0, 7.0}) {
                auto const R = s * get_boost(bst, f);
                CHECK(is_same_transform(exp(log(R)), R));
            }
            // a null rotor 1 + B: until 2026-10-27 -(1 + B) came back as 1 - B
            auto const N =
                s * mvec4ds_e(scalar4ds(1.0), bivec4ds{0.5, 0.0, 0.0, 0.0, 0.0, 0.5},
                              pscalar4ds(0.0));
            CHECK(is_same_transform(exp(log(N)), N));
            // a boost and a rotation in orthogonal planes (non-simple)
            for (double const a : {0.3, 2.0}) {
                auto const R = s * get_boost(bivec4ds{0.0, 0.0, 1.0, 0.0, 0.0, 0.0}, a) *
                               get_rotor(bivec4ds{0.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 2.5 * a);
                CHECK(is_same_transform(exp(log(R)), R));
            }
        }
    }

    TEST_CASE("sta4ds: log inverts exp on the rotor; far-sheet boosts; the far root")
    {
        // The library's logarithm contract (every algebra, since 2026-12-22): log()
        // inverts exp() on the ROTOR, exp(log(R)) == R on both sheets, wherever R
        // determines its generator, and sqrt(R) == exp(log(R) / 2). A far-sheet boost
        // -exp(f B_hat) has the exact, NON-simple logarithm f B_hat + pi J (J the dual
        // rotation plane) and gets it; log_shortest() reads the boost alone. The far root
        // -1 and its band (|R + 1|^2 <= 128 eps, a rotation within 7.5e-7 rad of a full
        // turn) read -R, the same transformation, as in every algebra; a null rotor on
        // the far sheet, -(1 + N), has no logarithm at all and lies in the band.
        if constexpr (!value_t_is_double) {
            MESSAGE(
                "skipped with value_t = float: the band and the tolerances are placed "
                "in double's units");
            return;
        }
        auto dist = [](mvec4ds_e const& A, mvec4ds_e const& Bm) {
            return std::sqrt(value_t(detail::coeff_sq(mvec4ds_e(A - Bm))));
        };
        bivec4ds const rot{0.0, 0.0, 0.0, 0.6, 0.0, 0.8},
            bst{0.6, 0.0, 0.8, 0.0, 0.0, 0.0};
        for (double const s : {1.0, -1.0}) {
            CAPTURE(s);
            for (auto const& [a, tol] :
                 {std::pair{0.3, 1.0e-14}, std::pair{pi, 1.0e-14},
                  std::pair{3.0 * pi, 1.0e-14}, std::pair{2.0 * pi + 0.3, 1.0e-14},
                  std::pair{2.0 * pi - 1.0e-5, 1.0e-9}}) {
                CAPTURE(a);
                auto const R = s * get_rotor(rot, a);
                CHECK(dist(exp(log(R)), R) < tol);
                CHECK(dist(sqrt(R) * sqrt(R), R) < tol);
            }
            for (double const f : {0.3, 2.0, 7.0}) { // boosts, both sheets
                CAPTURE(f);
                mvec4ds_e const R = s * get_boost(bst, f);
                CHECK(dist(exp(log(R)), R) < 1.0e-13 * std::cosh(f));
                CHECK(dist(sqrt(R) * sqrt(R), R) < 1.0e-13 * std::cosh(f));
                auto const L = log_shortest(R);
                CHECK(L == log(value_t(gr0(R)) >= 0.0 ? R : mvec4ds_e(-R)));
                CHECK(is_same_transform(exp(L), R));
            }
            for (double const a : {0.3, 2.0}) { // non-simple, both sheets
                CAPTURE(a);
                auto const R = s * get_boost(bivec4ds{0.0, 0.0, 1.0, 0.0, 0.0, 0.0}, a) *
                               get_rotor(bivec4ds{0.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 2.5 * a);
                CHECK(dist(exp(log(R)), R) < 1.0e-13 * std::cosh(a));
                CHECK(dist(sqrt(R) * sqrt(R), R) < 1.0e-13 * std::cosh(a));
            }
        }
        // a boost combined with a small turn, built exactly and as a product of seven
        // pieces, which carries rounding. Until 2026-12-22 log() threw "division by zero"
        // for a turn of 1e-8 rad or less in a boost of rapidity 2 or more, and for a
        // large boost carrying only rounding, since its simplicity test was absolute
        // while the rounding grows with the coefficients; a turn of 1e-8 rad in a boost
        // of 0.5 came back 5e-3 off. The residuals scale with the squared coefficient
        // size n2 (sqrt renormalises, which costs n2 roundings): measured at most 4e-14
        // (log) and 8e-13 (sqrt) of the rotor's size at rapidity 10, at most 2e-15 up
        // to 2.
        // a boost plane with three components: products of boosts in it carry rounding
        // into the rotation part, and from there into the pseudoscalar part
        bivec4ds const bg = normalize(bivec4ds{0.3, -0.5, 0.81, 0.0, 0.0, 0.0});
        bivec4ds const jh = detail::sta4ds_biv_dual(bg); // the dual rotation plane
        for (double const f : {0.5, 2.0, 5.0, 10.0}) {
            CAPTURE(f);
            for (double const th : {0.0, 1.0e-12, 1.0e-8, 1.0e-4, 0.3, 0.5 * pi, 3.0}) {
                CAPTURE(th);
                bivec4ds const G = (0.5 * f) * bg + (0.5 * th) * jh;
                mvec4ds_e const P = exp(bivec4ds((1.0 / 7.0) * G));
                mvec4ds_e Q = P;
                for (int k = 1; k < 7; ++k)
                    Q = Q * P;
                for (mvec4ds_e const R : {exp(G), detail::sta4ds_nearest_rotor(Q)}) {
                    value_t const n2 = value_t(detail::coeff_sq(R));
                    CHECK(dist(exp(log(R)), R) < 1.0e-14 * n2 * std::sqrt(n2));
                    CHECK(dist(sqrt(R) * sqrt(R), R) < 1.0e-14 * n2 * std::sqrt(n2));
                }
            }
        }
        // a null rotor 1 + N with a generic null bivector N of size ~30, exact and built
        // as a product of seven pieces: both squares of its bivector part are rounding,
        // and so is its pseudoscalar part. The old absolute test sent it to the
        // non-simple branch, and exp(log(R)) came back 180 off; measured now 5.5e-10
        // (4e-12 of the rotor's size)
        {
            auto const Rg0 = exp(bivec4ds{0.4, -0.3, 0.9, 0.2, 0.5, -0.1});
            bivec4ds const Nn =
                30.0 *
                gr2(Rg0 * mvec4ds_e(bivec4ds{1.0, 0.0, 0.0, 0.0, 0.0, 1.0}) * rev(Rg0));
            mvec4ds_e const P = exp(bivec4ds((1.0 / 7.0) * Nn));
            mvec4ds_e Q = P;
            for (int k = 1; k < 7; ++k)
                Q = Q * P;
            for (mvec4ds_e const R : {exp(Nn), detail::sta4ds_nearest_rotor(Q)}) {
                CAPTURE(R);
                value_t const n2 = value_t(detail::coeff_sq(R));
                CHECK(dist(exp(log(R)), R) < 1.0e-14 * n2 * std::sqrt(n2));
                CHECK(dist(sqrt(R) * sqrt(R), R) < 1.0e-14 * n2 * std::sqrt(n2));
            }
        }
        // the pure boost carrying g4 onto v = R g4 rev(R) is sqrt(v g4) (Doran & Lasenby
        // (5.126)); v g4 is a pure boost with rounding in its rotation part
        auto const Rg = exp(bivec4ds{0.4, -0.3, 0.9, 0.2, 0.5, -0.1});
        auto const v = transform(g4_4ds, Rg);
        auto const vg = v * g4_4ds;
        auto const L = sqrt(mvec4ds_e(gr0(vg), gr2(vg), gr4(vg)));
        CHECK(std::sqrt(value_t(detail::coeff_sq(vec4ds(transform(g4_4ds, L) - v)))) <
              1.0e-13);
        CHECK(std::abs(value_t(gr4(L))) < 1.0e-13); // a boost: no pseudoscalar part
        // FALSIFICATION 3: the two defects fixed on 2026-12-22, each on a case above.
        // (a) The product-built boost of rapidity 10 without a turn: its pseudoscalar
        // part is rounding only, which grows with the rotor's squared coefficient size:
        // above the old absolute floor, so the old test sent it to the non-simple branch,
        // and below the relative floor log() applies now (measured 2.4e-12 without fused
        // multiply-add, against a floor of 1.2e-11).
        {
            mvec4ds_e const P = exp(bivec4ds((5.0 / 7.0) * bg));
            mvec4ds_e Q = P;
            for (int k = 1; k < 7; ++k)
                Q = Q * P;
            auto const Rn = detail::sta4ds_nearest_rotor(Q);
            CHECK(std::abs(value_t(gr4(Rn))) > detail::safe_epsilon<value_t>());
            CHECK(std::abs(value_t(gr4(Rn))) <
                  detail::safe_epsilon<value_t>() * value_t(detail::coeff_sq(Rn)));
        }
        // (b) A turn of 1e-8 rad in a boost of rapidity 2: the size of the rotation part
        // as the old code computed it, sqrt((nSv - bv_s) / 2), has lost every digit
        {
            bivec4ds const Bq = gr2(exp(bivec4ds(1.0 * bg + 0.5e-8 * jh)));
            value_t const bv_s = detail::sta4ds_geom_sq(Bq);
            value_t const bv_ps = value_t(gr4(mvec4ds_e(Bq) * mvec4ds_e(Bq)));
            value_t const nsv = std::sqrt(bv_s * bv_s + bv_ps * bv_ps);
            value_t const q_old =
                std::sqrt(std::max(value_t(0.0), value_t(0.5) * (nsv - bv_s)));
            value_t const q_true = std::cosh(1.0) * std::sin(0.5e-8);
            CHECK(std::abs(q_old - q_true) > 0.1 * q_true);
        }
        // the far root and its band read -R: a rotation 1e-7 short of a full turn, a tiny
        // boost on the far sheet, -1 itself, and -(1 + N)
        auto const N = mvec4ds_e(scalar4ds(1.0), bivec4ds{0.5, 0.0, 0.0, 0.0, 0.0, 0.5},
                                 pscalar4ds(0.0));
        mvec4ds_e const one(scalar4ds(1.0), bivec4ds{}, pscalar4ds(0.0));
        for (mvec4ds_e const R :
             {mvec4ds_e(get_rotor(rot, 2.0 * pi - 1.0e-7)),
              mvec4ds_e(-get_boost(bst, 1.0e-8)), mvec4ds_e(-one), mvec4ds_e(-N)}) {
            CAPTURE(R);
            CHECK(dist(exp(log(R)), mvec4ds_e(-R)) < 1.0e-14);
            CHECK(dist(sqrt(R) * sqrt(R), mvec4ds_e(-R)) < 1.0e-14);
        }
        CHECK(log(mvec4ds_e(-one)) == bivec4ds{});
        CHECK(sqrt(mvec4ds_e(-one)) == one);
        // FALSIFICATION 1: a far-sheet boost read as before 2026-12-22 -- the boost
        // alone, now log_shortest() -- reproduces -R, not R.
        auto const Rf = mvec4ds_e(-get_boost(bst, 2.0));
        CHECK(dist(exp(log_shortest(Rf)), Rf) > 1.0);
        // FALSIFICATION 2: the rotation branch before 2026-12-22 (band nrm(gr2 R) <= 5
        // eps) read a turn 1e-7 short of a full one as the exact spinor; the band's
        // expectation exp(log(R)) == -R fails for it by the whole of |2R|.
        auto const Rb = get_rotor(rot, 2.0 * pi - 1.0e-7);
        bivec4ds const Bv = gr2(Rb);
        value_t const bn = nrm(Bv);
        auto const old = (std::atan2(bn, value_t(gr0(Rb))) / bn) * Bv;
        CHECK(dist(exp(old), mvec4ds_e(-Rb)) > 1.0);
    }

    TEST_CASE("sta4ds: exp keeps a small bivector in float and double")
    {
        // A small rotation or boost keeps its generator to a few units of the last place,
        // down to 1e-20, in the build's own value_t, and log() gives it back -- for a
        // rotor from exp() and for one built by get_rotor() / get_boost(). The scalar
        // part is the cosine (hyperbolic cosine) to rounding. Until 2026-12-23 exp()
        // returned 1 + B for a plane whose geometric square was below 5 machine epsilons,
        // which dropped up to five units of the last place from the scalar part (a plane
        // up to 3.3e-8 in double and 7.7e-4 in float, magnitudes 2e-8 and 5e-4 below).
        // Runs in the float build, which it is about.
        double const ulp = std::numeric_limits<value_t>::epsilon();
        // got within n units of the last place of ref (a zero ref asks for an exact 0)
        auto within_ulps = [ulp](double got, double ref, double n) {
            return std::abs(got - ref) <= n * ulp * std::abs(ref);
        };
        for (double const xd : {1e-3, 5e-4, 1e-5, 6e-7, 1e-7, 2e-8, 1e-9, 1e-12, 1e-20}) {
            CAPTURE(xd);
            value_t const x = value_t(xd);
            double const xx = x; // the argument as the build represents it

            auto const Rr = exp(x * g12_4ds); // a rotation
            CHECK(within_ulps(gr2(Rr).mz, std::sin(xx), 4.0));
            CHECK(std::abs(value_t(gr0(Rr)) - std::cos(xx)) <= 0.5 * ulp);
            CHECK(within_ulps(log(Rr).mz, xx, 4.0));
            auto const Rb = exp(x * g14_4ds); // a boost
            CHECK(within_ulps(gr2(Rb).vx, std::sinh(xx), 4.0));
            CHECK(std::abs(value_t(gr0(Rb)) - std::cosh(xx)) <= 0.5 * ulp);
            CHECK(within_ulps(log(Rb).vx, xx, 4.0));

            // rotors built independently: exp(log(G)) == G, and sqrt halves the angle
            auto const Gr = get_rotor(g12_4ds, value_t(2.0) * x);
            auto const GGr = exp(log(Gr));
            CHECK(within_ulps(gr2(GGr).mz, gr2(Gr).mz, 4.0));
            CHECK(std::abs(value_t(gr0(GGr)) - value_t(gr0(Gr))) <= ulp);
            CHECK(within_ulps(gr2(sqrt(get_rotor(g12_4ds, value_t(4.0) * x))).mz,
                              gr2(Gr).mz, 4.0));
            auto const Gb = get_boost(g14_4ds, value_t(2.0) * x);
            auto const GGb = exp(log(Gb));
            CHECK(within_ulps(gr2(GGb).vx, gr2(Gb).vx, 4.0));
            CHECK(std::abs(value_t(gr0(GGb)) - value_t(gr0(Gb))) <= ulp);
        }
        // exp(0) is exactly the identity, log of the identity exactly zero
        CHECK(value_t(gr0(exp(bivec4ds{}))) == 1.0);
        CHECK(gr2(exp(bivec4ds{})).mz == 0.0);
        CHECK(log(exp(bivec4ds{})).mz == 0.0);
    }

    TEST_CASE("sta4ds: an angle and a rapidity are read to rounding at every size")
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
        value_t const c0 = std::cos(value_t(0.3)), s0 = std::sin(value_t(0.3));
        vec4ds const f1{c0, s0, 0.0, 0.0}, f2{-s0, c0, 0.0, 0.0};
        for (value_t const t : {tiny, value_t(1.0e-3), value_t(0.7), value_t(pi / 2.0),
                                value_t(2.5), value_t(pi) - tiny}) {
            CAPTURE(t);
            vec4ds const v = value_t(0.2) * (std::cos(t) * f1 + std::sin(t) * f2);
            CHECK(std::abs(angle(value_t(3.0) * f1, v) - t) < tol);
        }
        for (value_t const t : {tiny, value_t(pi) - tiny}) {
            vec4ds const v = std::cos(t) * f1 + std::sin(t) * f2;
            CHECK(std::abs(acos_form(-value_t(dot(f1, v)) / (nrm(f1) * nrm(v))) - t) >
                  value_t(10.0) * tol);
        }
        // the rapidity from sinh, relative to its size (acosh of the Lorentz factor
        // returned 0 for the smallest); the factor cosh(2 w) is the conditioning of a
        // boosted vector's norm, a difference of two squares
        vec4ds const u{0.0, 0.0, 0.0, 3.0};
        for (value_t const w : {tiny, value_t(1.0e-3), value_t(0.7), value_t(2.0)}) {
            CAPTURE(w);
            vec4ds const v = value_t(0.2) * (std::sinh(w) * f1 +
                                             std::cosh(w) * vec4ds{0.0, 0.0, 0.0, 1.0});
            CHECK(std::abs(rapidity(u, v) - w) < tol * w * std::cosh(value_t(2.0) * w));
            CHECK(std::abs(rapidity(u, -v) - w) < tol * w * std::cosh(value_t(2.0) * w));
        }
        vec4ds const n =
            std::sinh(tiny) * f1 + std::cosh(tiny) * vec4ds{0.0, 0.0, 0.0, 1.0};
        CHECK(std::acosh(std::max(value_t(dot(u, n)) / (nrm(u) * nrm(n)), value_t(1.0))) <
              value_t(0.5) * tiny);
    }

    TEST_CASE("sta4ds: a small object inverts, is projected onto and frames")
    {
        // A SMALL object is not a degenerate one (2026-10-27). The storage types'
        // operator/ refused any divisor below 5.5e-16, absolutely, and overruled the
        // relative guards in front of it; the projections, angles and reciprocal frames
        // carried their own absolute floors. Each answer here is the unit-size one,
        // scaled as the contract says, and a ZERO object is still refused.
        bivec4ds const B{0.3, 0.1, -0.2, 0.5, 0.7, -0.4};
        auto const Bs = bivec4ds(1.0e-4 * B);
        CHECK(is_close(inv(Bs), bivec4ds(1.0e4 * inv(B))));
        vec4ds const v{0.3, -0.7, 0.5, 2.0}, w{1.0, 2.0, -0.5, 0.2};
        CHECK(is_close(project_onto(v, vec4ds(1.0e-8 * w)), project_onto(v, w)));
        vec4ds const a{1.0, 0.0, 0.0, 0.0}, b{0.0, 1.0, 0.0, 0.0};
        CHECK(std::abs(angle(vec4ds(1.0e-8 * a), vec4ds(1.0e-8 * b)) - 0.5 * pi) <
              scaled_tol(1.0e-12));
        // the frame's volume is s^4 and its squared metric s^8: 1e-48 at s = 1e-6, below
        // float's range, so float takes s = 1e-3
        value_t const s = per_precision(1.0e-6, 1.0e-3);
        auto const F =
            reciprocal_frame(vec4ds(s * v), vec4ds(s * w), vec4ds{0.0, 0.0, s, 0.0},
                             vec4ds{0.0, s, 0.0, 0.0});
        auto const U = reciprocal_frame(v, w, vec4ds{0.0, 0.0, 1.0, 0.0},
                                        vec4ds{0.0, 1.0, 0.0, 0.0});
        for (size_t i = 0; i < 4; ++i)
            CHECK(is_close(vec4ds(s * F[i]), U[i]));
        // a NULL target is degenerate at any scale, and stays refused
        CHECK_THROWS(project_onto(v, vec4ds{1.0, 0.0, 0.0, 1.0}));
    }

    TEST_CASE("sta4ds: the transwedge sum is the geometric product on every basis pair")
    {
        fmt::println(
            "sta4ds: the transwedge sum is the geometric product on every basis pair");

        // eqn. (grp_twdg) of the documentation from the algebra's own wedge, regressive
        // wedge, complements and dual, on every pair of basis blades; the regressive form
        // where the algebra has a regressive geometric product. The falsifiers: the
        // other sign pattern, (-1)^(k(k+1)/2), and the complement in place of the dual,
        // which only an identity metric cannot tell apart
        struct twdg_sta4ds {
            static mvec4ds lc(mvec4ds const& x) { return l_cmpl(x); }
            static mvec4ds rc(mvec4ds const& x) { return r_cmpl(x); }
            static mvec4ds rd(mvec4ds const& x) { return r_dual(x); }
            static mvec4ds w(mvec4ds const& x, mvec4ds const& y)
            {
                return hd::ga::sta::wdg(x, y);
            }
            static mvec4ds rw(mvec4ds const& x, mvec4ds const& y)
            {
                return hd::ga::sta::rwdg(x, y);
            }
            static mvec4ds gp(mvec4ds const& x, mvec4ds const& y) { return x * y; }
        };
        CHECK(transwedge::gpr_mismatches<mvec4ds, 4, twdg_sta4ds>() == 0);
        CHECK(transwedge::gpr_mismatches<mvec4ds, 4, twdg_sta4ds>(true) > 0);
        CHECK(transwedge::gpr_mismatches<mvec4ds, 4, twdg_sta4ds>(false, true) > 0);
    }

    TEST_CASE("sta4ds: a product evaluates the terms of its algebra and no more")
    {
        // one multiplication for every pair of basis blades whose product is not zero,
        // one addition less than terms for every coefficient; the smallest number of
        // operand pairs says that the overloads were found (ga_test_op_count.hpp)
        using op_count::check_products;

        op_count::types<scalar4ds, vec4ds, bivec4ds, trivec4ds, pscalar4ds, mvec4ds_e,
                        mvec4ds_u, mvec4ds> const all;
        CHECK(check_products(all, "sta4ds geometric", OP_COUNT_PRODUCT(a * b)) >= 64);
        CHECK(check_products(all, "sta4ds wdg", OP_COUNT_PRODUCT(wdg(a, b))) >= 64);
        CHECK(check_products(all, "sta4ds rwdg", OP_COUNT_PRODUCT(rwdg(a, b))) >= 64);
        CHECK(check_products(all, "sta4ds dot", OP_COUNT_PRODUCT(dot(a, b))) >= 8);
        CHECK(check_products(all, "sta4ds <<", OP_COUNT_PRODUCT(a << b)) >= 64);
        CHECK(check_products(all, "sta4ds >>", OP_COUNT_PRODUCT(a >> b)) >= 64);
        CHECK(check_products(all, "sta4ds cmt", OP_COUNT_PRODUCT(cmt(a, b))) >= 26);
        CHECK(check_products(all, "sta4ds twdg1", OP_COUNT_PRODUCT(twdg1(a, b))) >= 10);
        CHECK(check_products(all, "sta4ds rtwdg1", OP_COUNT_PRODUCT(rtwdg1(a, b))) >= 10);
    }

    TEST_CASE("sta4ds: every form of a transformation is the sandwich, exactly")
    {
        // for any eight numbers in the rotor, no unit rotors: R rev(R) = n + d I then,
        // and what each form makes of it is part of what is compared
        sandwich_forms::draws d;
        auto const r = [&] { return d.integer(); };
        auto const one = [](auto const& x, auto const& R) { return transform(x, R); };
        auto const list = one;
        auto const into = [](auto in, auto const& R, auto out) { transform(in, R, out); };
        auto const rotor = [&] {
            return mvec4ds_e(scalar4ds(r()), bivec4ds(r(), r(), r(), r(), r(), r()),
                             pscalar4ds(r()));
        };
        CHECK(sandwich_forms::exact(
                  rotor, [&] { return vec4ds(r(), r(), r(), r()); },
                  [](auto const& x, auto const& R) { return gr1(R * x * rev(R)); }, one,
                  list, into)
                  .none());
        CHECK(sandwich_forms::exact(
                  rotor, [&] { return bivec4ds(r(), r(), r(), r(), r(), r()); },
                  [](auto const& x, auto const& R) { return gr2(R * x * rev(R)); }, one,
                  list, into)
                  .none());
        CHECK(sandwich_forms::exact(
                  rotor, [&] { return trivec4ds(r(), r(), r(), r()); },
                  [](auto const& x, auto const& R) { return gr3(R * x * rev(R)); }, one,
                  list, into)
                  .none());

        // a full multivector transforms grade by grade
        std::size_t off = 0;
        for (int k = 0; k < 200; ++k) {
            mvec4ds_e const R = rotor();
            mvec4ds const M(scalar4ds(r()), vec4ds(r(), r(), r(), r()),
                            bivec4ds(r(), r(), r(), r(), r(), r()),
                            trivec4ds(r(), r(), r(), r()), pscalar4ds(r()));
            off +=
                !sandwich_forms::same_numbers(transform(M, R), mvec4ds(R * M * rev(R)));
        }
        CHECK(off == 0);
    }

    TEST_CASE("sta4ds: what the forms of a transformation lose to rounding")
    {
        // boosts up to rapidity 2 after a rotation, in units of float's epsilon, root
        // mean square: two products / one object / a list of them
        sandwich_forms::draws d;
        auto const r = [&] { return d.real(); };
        auto const f = [&] { return float(r()); };
        auto const rotor = [&] {
            return MVec4ds_E<float>(exp(BiVec4ds<double>(r(), r(), r(), 0.0, 0.0, 0.0)) *
                                    exp(BiVec4ds<double>(0.0, 0.0, 0.0, r(), r(), r())));
        };
        auto const one = [](auto const& x, auto const& R) { return transform(x, R); };
        auto const report = [](char const* object, sandwich_forms::losses const& l) {
            INFO(object << ": rms " << l.two.rms() << " " << l.one.rms() << " "
                        << l.list.rms() << ", largest " << l.two.worst << " "
                        << l.one.worst << " " << l.list.worst);
            CHECK(l.one.rms() < 1.4 * l.two.rms());
            CHECK(l.list.rms() < 2.0 * l.two.rms());
        };
        report("vector",
               sandwich_forms::rounding<MVec4ds_E<double>, Vec4ds<double>>(
                   rotor, [&] { return Vec4ds<float>(f(), f(), f(), f()); },
                   [](auto const& x, auto const& R) { return gr1(R * x * rev(R)); }, one,
                   one));
        report("bivector",
               sandwich_forms::rounding<MVec4ds_E<double>, BiVec4ds<double>>(
                   rotor, [&] { return BiVec4ds<float>(f(), f(), f(), f(), f(), f()); },
                   [](auto const& x, auto const& R) { return gr2(R * x * rev(R)); }, one,
                   one));
    }

    TEST_CASE("sta4ds: many objects transformed into existing memory")
    {
        mvec4ds_e const R = mvec4ds_e(get_boost(g14_4ds, value_t(0.5)) *
                                      get_rotor(g12_4ds, value_t(0.6)));
        std::vector<vec4ds> const v{g1_4ds, g4_4ds, vec4ds(1.0, -2.0, 0.5, 3.0)};
        std::vector<vec4ds> out(3);
        transform(v, R, out);
        for (size_t k = 0; k < v.size(); ++k)
            CHECK(is_close(out[k], transform(v[k], R)));

        // nothing to transform is no error, memory of another size is
        std::vector<vec4ds> none;
        CHECK_NOTHROW(transform(none, R, none));
        CHECK_THROWS_WITH_AS(transform(v, R, none),
                             doctest::Contains("transform: the memory for the results"),
                             std::invalid_argument);
    }

    TEST_CASE("sta4ds: what a transformation evaluates, for one object and for many")
    {
        using op_count::batch_ops, op_count::count, op_count::count_batch;
        using op_count::general, op_count::of, op_count::ops;

        // one object: in light-cone coordinates, without what the result makes
        // superfluous; a list of them: by the rotor's matrix, whose columns are the
        // transformed basis blades, once
        auto const R = general<mvec4ds_e>();
        auto const v = general<vec4ds>();
        auto const B = general<bivec4ds>();
        auto const t = general<trivec4ds>();
        CHECK(count([&] { return transform(v, R); }) == ops{42, 40});
        CHECK(count([&] { return transform(B, R); }) == ops{60, 58});
        CHECK(count([&] { return transform(t, R); }) == ops{42, 40});
        batch_ops const vecs = count_batch([&](std::size_t n) {
            return transform(std::vector<of<vec4ds>>(n, general<vec4ds>()), R);
        });
        CHECK(vecs.once == ops{36, 48});
        CHECK(vecs.each == ops{16, 12});
        batch_ops const bivecs = count_batch([&](std::size_t n) {
            return transform(std::vector<of<bivec4ds>>(n, general<bivec4ds>()), R);
        });
        CHECK(bivecs.once == ops{44, 62});
        CHECK(bivecs.each == ops{36, 30});
        batch_ops const trivecs = count_batch([&](std::size_t n) {
            return transform(std::vector<of<trivec4ds>>(n, general<trivec4ds>()), R);
        });
        CHECK(trivecs.once == ops{36, 48});
        CHECK(trivecs.each == ops{16, 12});
    }
}
