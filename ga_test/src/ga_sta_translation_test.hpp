// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include "ga/ga_sta.hpp"
#include "ga_test_crosscheck.hpp" // xcheck::rng, rnd
#include "ga_test_tolerance.hpp"  // value_t_is_double

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::sta; // use specific operations of STA (Space-Time Algebra)

/////////////////////////////////////////////////////////////////////////////////////////
// the literature's spacetime notation as library calls: the rows of ga_docu.pdf,
// appendix "Translating the literature", that no other test pins
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("STA translation: the literature's notation")
{
    TEST_CASE("sta4ds: the literature's pseudoscalar i = g0 g1 g2 g3 and its products")
    {
        // Hestenes and Doran & Lasenby write the pseudoscalar i = g0 g1 g2 g3 with g0 the
        // time vector, the library's g4: i = -I_4ds. A product with it translates by side
        // and grade:
        //
        //     i X = -l_dual(rev(X)),      X i = -r_dual(rev(X)),      i sigma_k =
        //     r_dual(g_k4)
        //
        // so for a vector i a = -a i, while i commutes with a bivector. D&L's Hodge star
        // *A = (I^{-1} A)^rev (6.306), their I being i, is r_dual(A).
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        mvec4ds const i_lit =
            mvec4ds(g4_4ds) * mvec4ds(g1_4ds) * mvec4ds(g2_4ds) * mvec4ds(g3_4ds);
        CHECK(i_lit == mvec4ds(-I_4ds));

        vec4ds const a{0.3, -1.2, 0.7, 2.1};
        bivec4ds const B{0.4, -0.9, 1.3, 0.25, -0.6, 0.8};
        trivec4ds const T{-0.5, 1.1, 0.35, -0.75};
        CHECK(gr3(i_lit * mvec4ds(a)) == -l_dual(rev(a)));
        CHECK(gr3(mvec4ds(a) * i_lit) == -r_dual(rev(a)));
        CHECK(gr2(i_lit * mvec4ds(B)) == -l_dual(rev(B)));
        CHECK(gr2(mvec4ds(B) * i_lit) == -r_dual(rev(B)));
        CHECK(gr1(i_lit * mvec4ds(T)) == -l_dual(rev(T)));
        CHECK(gr1(mvec4ds(T) * i_lit) == -r_dual(rev(T)));
        CHECK(gr3(i_lit * mvec4ds(a)) == -gr3(mvec4ds(a) * i_lit)); // i a = -a i
        CHECK(gr2(i_lit * mvec4ds(B)) == gr2(mvec4ds(B) * i_lit));  // i B = B i

        // i sigma_k with the relative vectors sigma_k = g_k g0 = g_k4
        CHECK(gr2(i_lit * mvec4ds(g14_4ds)) == r_dual(g14_4ds));
        CHECK(gr2(i_lit * mvec4ds(g24_4ds)) == r_dual(g24_4ds));
        CHECK(gr2(i_lit * mvec4ds(g34_4ds)) == r_dual(g34_4ds));

        // the Hodge star, grade by grade
        mvec4ds const i_inv = -i_lit; // i^2 = -1
        CHECK(rev(gr3(i_inv * mvec4ds(a))) == r_dual(a));
        CHECK(rev(gr2(i_inv * mvec4ds(B))) == r_dual(B));
        CHECK(rev(gr1(i_inv * mvec4ds(T))) == r_dual(T));

        // FALSIFICATION: the library's I_4ds in place of the literature's i gives the
        // negated duals
        mvec4ds const I_lib(I_4ds);
        CHECK(nrm(vec4ds(gr1(I_lib * mvec4ds(T)) + l_dual(rev(T)))) > 1.0);
    }

    TEST_CASE("sta4ds: the literature's relative vectors, invariants and adjoint")
    {
        // The relative vectors sigma_k = g_k g0 (the library's g_k4) are orthonormal in
        // the literature's dot, sigma_i . sigma_j = delta_ij (Doran & Lasenby (5.38)),
        // the scalar part of their geometric product; the library's dot, which carries
        // the reversion, is its negative. The same holds for the field's invariant F . F
        // = E^2 - b^2 (c = 1), the scalar part of F F. The Hermitian adjoint of the
        // literature, M^dagger = g0 rev(M) g0, keeps the relative vectors and negates the
        // spatial bivectors (the Pauli algebra's i sigma_k).
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        for (bivec4ds const& s : {g14_4ds, g24_4ds, g34_4ds}) {
            CHECK(value_t(gr0(mvec4ds(s) * mvec4ds(s))) == doctest::Approx(1.0));
            CHECK(value_t(dot(s, s)) == doctest::Approx(-1.0));
        }
        CHECK(value_t(gr0(mvec4ds(g14_4ds) * mvec4ds(g24_4ds))) == doctest::Approx(0.0));

        vec3d const E{0.4, -1.3, 0.8};
        vec3d const b{1.1, 0.2, -0.6};
        bivec4ds const F = faraday_bivector(E, b, value_t(1.0));
        value_t const FF = value_t(gr0(mvec4ds(F) * mvec4ds(F)));
        CHECK(FF == doctest::Approx(value_t(ega::dot(E, E) - ega::dot(b, b))));
        CHECK(FF == doctest::Approx(-value_t(dot(F, F))));

        auto adjoint = [](mvec4ds const& M) {
            return mvec4ds(g4_4ds) * rev(M) * mvec4ds(g4_4ds);
        };
        for (bivec4ds const& s : {g14_4ds, g24_4ds, g34_4ds})
            CHECK(gr2(adjoint(mvec4ds(s))) == s);
        for (bivec4ds const& j : {g23_4ds, g31_4ds, g12_4ds})
            CHECK(gr2(adjoint(mvec4ds(j))) == -j);

        // FALSIFICATION: dot read as the literature's dot gets every sign wrong
        CHECK(std::abs(value_t(dot(F, F)) - value_t(ega::dot(E, E) - ega::dot(b, b))) >
              1.0);
    }

    TEST_CASE("sta4ds: the meet as Hestenes & Sobczyk write it is rwdg up to the sign "
              "(-1)^((n-r)(n-s))")
    {
        // Hestenes & Sobczyk's meet A v B = (A~ ^ B~) . I with their dual A~ = A I^dagger
        // ((1-2.28), (1-2.26)), built from the geometric product alone (the outer
        // product of an r- and an s-vector is the grade r + s part of their product,
        // the inner product the grade |r - s| part), is (-1)^((n-r)(n-s)) rwdg(A, B) in
        // the Lorentzian metric too, n = 4, wherever it is defined (r + s >= n, not two
        // pseudoscalars); and, by their (1-2.31), rwdg(B, A). The sign is -1 for
        // (r, s) = (1, 3), (3, 1), (3, 3).
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        size_t const n = 4;
        mvec4ds const I(I_4ds);
        mvec4ds const Id = rev(I);
        auto part = [](mvec4ds const& M, size_t k) {
            switch (k) {
                case 0:
                    return mvec4ds(gr0(M));
                case 1:
                    return mvec4ds(gr1(M));
                case 2:
                    return mvec4ds(gr2(M));
                case 3:
                    return mvec4ds(gr3(M));
                case 4:
                    return mvec4ds(gr4(M));
                default:
                    return mvec4ds{};
            }
        };
        auto hs_meet = [&](mvec4ds const& A, size_t r, mvec4ds const& B, size_t s) {
            mvec4ds const At = part(A * Id, n - r);
            mvec4ds const Bt = part(B * Id, n - s);
            return part(part(At * Bt, 2 * n - r - s) * I, r + s - n);
        };
        vec4ds const a1{0.3, -1.2, 0.7, 2.1}, a2{-0.8, 0.4, 1.1, 0.5},
            a3{0.5, 0.9, -0.3, -1.4};
        vec4ds const b1{0.9, 0.2, -0.6, 1.3}, b2{0.1, -0.7, 0.4, -0.2},
            b3{1.2, 0.3, 0.5, 0.8};
        std::array<mvec4ds, 5> const A{mvec4ds{}, mvec4ds(a1), mvec4ds(wdg(a1, a2)),
                                       mvec4ds(wdg(wdg(a1, a2), a3)),
                                       mvec4ds(pscalar4ds(1.7))};
        std::array<mvec4ds, 5> const B{mvec4ds{}, mvec4ds(b1), mvec4ds(wdg(b1, b2)),
                                       mvec4ds(wdg(wdg(b1, b2), b3)),
                                       mvec4ds(pscalar4ds(-0.9))};
        value_t worst = 0.0, worst_swap = 0.0;
        size_t flips = 0;
        for (size_t r = 1; r <= n; ++r) {
            for (size_t s = 1; s <= n; ++s) {
                if (r + s < n || (r == n && s == n)) continue;
                CAPTURE(r);
                CAPTURE(s);
                mvec4ds const hs = hs_meet(A[r], r, B[s], s);
                mvec4ds const lib = rwdg(A[r], B[s]);
                value_t const sgn = ((n - r) * (n - s)) % 2 == 0 ? 1.0 : -1.0;
                value_t const scale = std::sqrt(value_t(hd::ga::detail::coeff_sq(lib)));
                REQUIRE(scale > 0.1);
                worst = std::max(
                    worst,
                    std::sqrt(value_t(hd::ga::detail::coeff_sq(hs - sgn * lib))) / scale);
                worst_swap = std::max(
                    worst_swap,
                    std::sqrt(value_t(hd::ga::detail::coeff_sq(hs - rwdg(B[s], A[r])))) /
                        scale);
                if (std::sqrt(value_t(hd::ga::detail::coeff_sq(hs - lib))) > 0.5 * scale)
                    ++flips;
            }
        }
        // measured, relative to |rwdg(A, B)|, with and without fused multiply-add:
        // 1.7e-16 / 1.7e-16; rwdg(B, A) 7.6e-17 / 1.2e-17
        CHECK(worst < 1.0e-15);
        CHECK(worst_swap < 1.0e-15);
        // FALSIFICATION: without the sign, the pairs (1, 3), (3, 1), (3, 3) fail
        CHECK(flips == 3);
    }

    TEST_CASE("sta4ds: Hestenes & Sobczyk's identities (1-1.20)-(1-1.69) hold in the "
              "library's translation")
    {
        // Hestenes & Sobczyk's section 1-1 ties their inner product, the outer product,
        // the commutator product A x B = (AB - BA)/2 and the geometric product together
        // by the identities (1-1.20)-(1-1.69), and their section 1-5 states that these
        // need only that a vector's square is a scalar, not its sign. Translated, each
        // holds in the Lorentzian metric on random vectors, bivectors, trivectors and
        // pseudoscalars: their inner product A_r . B_s = <A_r B_s>_{|r-s|} is
        // (B >> rev(A)) for r <= s and (rev(B) << A) for r >= s, so a vector into a
        // blade, a . A, is (A >> a); A x B is cmt. These identities relate the products
        // to EACH OTHER, which the generated cross-checks do not. Two of them change
        // with the dimension: the pseudoscalar is even here and not central, so
        // a x I = a . I (1-1.58), not 0; and the inverse of a blade is A / A^2 (1-5.3),
        // not the Euclidean A^dagger / |A|^2 (1-1.54), which gets g14's sign wrong. A
        // null vector has no inverse. A row's error is the coefficient norm of the
        // difference of its two sides, relative to the product of its operands' sizes,
        // every identity being multilinear in them. Measured over 200 draws, the
        // largest of all rows: 4.1e-16, without fused multiply-add 3.5e-16.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        xcheck::rng rnd(11);
        auto vec = [&rnd] { return vec4ds{rnd(), rnd(), rnd(), rnd()}; };
        auto bivec = [&rnd] {
            return bivec4ds{rnd(), rnd(), rnd(), rnd(), rnd(), rnd()};
        };
        auto trivec = [&rnd] { return trivec4ds{rnd(), rnd(), rnd(), rnd()}; };
        auto size = [](auto const& X) {
            return std::sqrt(value_t(hd::ga::detail::coeff_sq(mvec4ds(X))));
        };
        std::vector<std::pair<std::string, value_t>> rows; // a row, its largest error
        auto note = [&rows, &size](std::string const& id, auto const& lhs,
                                   auto const& rhs, value_t scale) {
            value_t const err = size(mvec4ds(lhs) - mvec4ds(rhs)) / scale;
            for (auto& [name, worst] : rows) {
                if (name == id) {
                    worst = std::max(worst, err);
                    return;
                }
            }
            rows.emplace_back(id, err);
        };
        value_t flipped = 0.0, not_central = 0.0, blade_inv = 0.0;
        for (int draw = 0; draw < 200; ++draw) {
            vec4ds const a = vec(), b = vec(), c = vec(), d = vec();
            bivec4ds const B = bivec(), C = bivec();
            trivec4ds const T = trivec();
            pscalar4ds const I(rnd());
            value_t const sa = size(a), sb = size(b), sc = size(c), sd = size(d);
            value_t const sB = size(B), sC = size(C), sT = size(T), sI = size(I);

            // (1-1.20d) <A_r B_s C_t>_q = (-1)^eps <C_t B_s A_r>_q; r, s, t = 1, 2, 3:
            // plus at q = 0, minus at q = 2, plus at q = 4
            note("(1-1.20d) q = 0", gr0(a * B * T), gr0(T * B * a), sa * sB * sT);
            note("(1-1.20d) q = 2", gr2(a * B * T), -gr2(T * B * a), sa * sB * sT);
            note("(1-1.20d) q = 4", gr4(a * B * T), gr4(T * B * a), sa * sB * sT);
            // (1-1.23a) A_r . B_s = (-1)^(r(s-1)) B_s . A_r for r <= s
            note("(1-1.23a) r, s = 1, 2", (B >> a), -(a << B), sa * sB);
            note("(1-1.23a) r, s = 1, 3", (T >> a), (a << T), sa * sT);
            note("(1-1.23a) r, s = 2, 3", (T >> rev(B)), (rev(B) << T), sB * sT);
            // (1-1.25b) A_r . (B_s . C_t) = (A_r ^ B_s) . C_t for r + s <= t
            note("(1-1.25b) r, s, t = 1, 2, 3", ((T >> rev(B)) >> a),
                 (T >> rev(wdg(a, B))), sa * sB * sT);
            note("(1-1.25b) r, s, t = 1, 1, 4", ((I >> b) >> a), (I >> rev(wdg(a, b))),
                 sa * sb * sI);
            // (1-1.25c) A_r . (B_s . C_t) = (A_r . B_s) . C_t for r + t <= s
            note("(1-1.25c) r, s, t = 1, 3, 1", ((b << T) >> a), (b << (T >> a)),
                 sa * sb * sT);
            // (1-1.27a) a . A_r = (a A_r - (-1)^r A_r a) / 2
            note("(1-1.27a) r = 2", (B >> a), gr1(value_t(0.5) * (a * B - B * a)),
                 sa * sB);
            note("(1-1.27a) r = 3", (T >> a), gr2(value_t(0.5) * (a * T + T * a)),
                 sa * sT);
            note("(1-1.27a) r = 4", (I >> a), value_t(0.5) * (a * I - I * a), sa * sI);
            // (1-1.39) a . (b ^ c) = a . b c - a . c b
            note("(1-1.39)", (wdg(b, c) >> a),
                 value_t(dot(a, b)) * c - value_t(dot(a, c)) * b, sa * sb * sc);
            // (1-1.42) a . (A_r ^ B_s) = (a . A_r) ^ B_s + (-1)^r A_r ^ (a . B_s)
            note("(1-1.42) r, s = 1, 2", (wdg(b, B) >> a),
                 value_t(dot(a, b)) * B - wdg(b, (B >> a)), sa * sb * sB);
            note("(1-1.42) r, s = 2, 1", (wdg(B, b) >> a),
                 wdg((B >> a), b) + value_t(dot(a, b)) * B, sa * sb * sB);
            // (1-1.43) a ^ (A_r . B_s) = (a . A_r) . B_s + (-1)^r A_r . (a ^ B_s),
            // s >= r > 1
            note("(1-1.43) r, s = 2, 3", wdg(a, (T >> rev(B))),
                 (T >> (B >> a)) + (wdg(a, T) >> rev(B)), sa * sB * sT);
            // (1-1.45b), (1-1.48): the scalar product B * C = <B C> = B . C for equal
            // grades, and A * B = A^dagger * B^dagger
            note("(1-1.45b)", gr0(B * C), (C >> rev(B)), sB * sC);
            note("(1-1.48)", gr0(B * C), gr0(rev(B) * rev(C)), sB * sC);
            // (1-1.58) a x A = a . A_+ + a ^ A_-: a x T = a ^ T, a x B = a . B, and the
            // pseudoscalar, even in four dimensions, a x I = a . I
            note("(1-1.58) a x T", cmt(a, T), wdg(a, T), sa * sT);
            note("(1-1.58) a x B", cmt(a, B), (B >> a), sa * sB);
            note("(1-1.58) a x I", cmt(a, I), (I >> a), sa * sI);
            // (1-1.60a) (b ^ a) x A = b . (a ^ A) - a . (b ^ A), A = C
            note("(1-1.60a)", cmt(wdg(b, a), C), (wdg(a, C) >> b) - (wdg(b, C) >> a),
                 sa * sb * sC);
            // (1-1.62b) B x A_r = <B A_r>_r, A_r = C
            note("(1-1.62b)", cmt(B, C), gr2(B * C), sB * sC);
            // (1-1.68) (a ^ b) x (c ^ d) = b . c a ^ d - b . d a ^ c + a . d b ^ c
            //                              - a . c b ^ d
            note("(1-1.68)", cmt(wdg(a, b), wdg(c, d)),
                 value_t(dot(b, c)) * wdg(a, d) - value_t(dot(b, d)) * wdg(a, c) +
                     value_t(dot(a, d)) * wdg(b, c) - value_t(dot(a, c)) * wdg(b, d),
                 sa * sb * sc * sd);
            // (1-1.69) (a ^ b) x (c ^ b) = (a ^ b ^ c) . b, the trivector's grade 3 >= 1
            note("(1-1.69)", cmt(wdg(a, b), wdg(c, b)), (b << wdg(wdg(a, b), c)),
                 sa * sb * sb * sc);

            // (1-5.3) the inverse of a blade, A^-1 = A / A^2. Near the null cone A^2
            // cancels, so the error is relative to the size of A / A^2 times the
            // condition |A|^2 / |A^2| of that square: plainly relative it reaches
            // 1.4e-14 (1.9e-14 without fused multiply-add) at a condition of 408
            bivec4ds const Ab = wdg(c, d);
            value_t const A2 = value_t(gr0(Ab * Ab));
            bivec4ds const Ab_inv = Ab / A2;
            value_t const sA = size(Ab);
            value_t const cond = sA * sA / std::abs(A2);
            blade_inv = std::max(blade_inv, size(mvec4ds(inv(Ab)) - mvec4ds(Ab_inv)) /
                                                (size(Ab_inv) * cond));

            // the falsifiers' largest differences: (1-1.42) with the sign flipped, and
            // a x I read as a ^ I = 0
            flipped = std::max(flipped,
                               size(mvec4ds(wdg(b, B) >> a) -
                                    mvec4ds(value_t(dot(a, b)) * B + wdg(b, (B >> a)))) /
                                   (sa * sb * sB));
            not_central = std::max(not_central, size(cmt(a, I)) / (sa * sI));
        }
        CHECK(rows.size() == 25);
        for (auto const& [id, worst] : rows) {
            INFO(id);
            CHECK(worst < 4.0e-15);
        }
        // measured 3.2e-16, without fused multiply-add 2.5e-16
        CHECK(blade_inv < 4.0e-15);
        // (1-5.3) on g14, whose square is +1, exactly; a null vector has no inverse
        mvec4ds const g14(g14_4ds);
        CHECK(inv(g14_4ds) == g14_4ds / value_t(gr0(g14 * g14)));
        CHECK_THROWS_AS(inv(vec4ds{1.0, 0.0, 0.0, 1.0}), std::runtime_error);

        // FALSIFICATION: (1-1.42) with the sign of its second term flipped (measured
        // 1.9); a x I = 0, the odd dimension's rule (1-1.58), where a x I is a . I of
        // the full size (1.0); the Euclidean (1-1.54) on g14, whose reverse norm
        // A^dagger * A is -1, gives -g14 (2.0)
        CHECK(flipped > 0.5);
        CHECK(not_central > 0.5);
        bivec4ds const literal = rev(g14_4ds) / std::abs(value_t(gr0(rev(g14) * g14)));
        CHECK(size(mvec4ds(inv(g14_4ds)) - mvec4ds(literal)) > 1.0);
    }

    TEST_CASE("sta4ds: the Baker-Campbell-Hausdorff series to third order ties exp, log "
              "and cmt -- Doran & Lasenby (11.75)")
    {
        // Doran & Lasenby's (11.75), for bivectors A and B,
        //
        //     log(exp(A) exp(B)) = A + B + A x B + 1/3 (A x (A x B) + B x (B x A))
        //                          + O(s^4)
        //
        // with their commutator product A x B = (AB - BA)/2, the library's cmt, holds in
        // spacetime too: A0 and B0 below each have time-space parts (boosts) and
        // space-space parts (rotations), and at s <= 0.1 the logarithm reads the near
        // sheet. With A = s A0 and B = s B0 the remainder falls 16x per halving of s,
        // a gate on the ORDER; the series with 1/2 cmt in its second-order term falls
        // only 4x, without its third-order term 8x. The size is the coefficient norm:
        // nrm is no norm in the Lorentzian metric. Measured over s = 0.1, 0.05, 0.025,
        // with and without fused multiply-add: the series 15.99 and 16.00 (its
        // remainder 1.3e-7 at s = 0.025), with 1/2 cmt 3.99 and 4.00, without the third
        // order 8.00 and 8.00.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        bivec4ds const A0{0.3, -0.7, 0.5, 0.6, -0.2, 0.4};
        bivec4ds const B0{-0.4, 0.2, 0.9, -0.3, 0.8, 0.1};
        auto remainder = [&](value_t s, value_t k2, value_t k3) {
            bivec4ds const A = s * A0, B = s * B0;
            bivec4ds const series =
                A + B + k2 * cmt(A, B) + k3 * (cmt(A, cmt(A, B)) + cmt(B, cmt(B, A)));
            return std::sqrt(
                value_t(hd::ga::detail::coeff_sq(log(exp(A) * exp(B)) - series)));
        };
        auto falls = [&](value_t k2, value_t k3) {
            value_t const e0 = remainder(value_t(0.1), k2, k3);
            value_t const e1 = remainder(value_t(0.05), k2, k3);
            value_t const e2 = remainder(value_t(0.025), k2, k3);
            return std::array<value_t, 2>{e0 / e1, e1 / e2};
        };
        auto const dl = falls(value_t(1.0), value_t(1.0 / 3.0));
        auto const half = falls(value_t(0.5), value_t(1.0 / 3.0));
        auto const second = falls(value_t(1.0), value_t(0.0));
        for (value_t const r : dl) {
            CHECK(r > 14.0);
            CHECK(r < 18.0);
        }
        // FALSIFICATION: 1/2 cmt in the second-order term leaves an O(s^2) remainder,
        // falling 4x; the series cut after its second order an O(s^3) one, 8x
        for (value_t const r : half)
            CHECK(std::abs(r - 4.0) < 0.5);
        for (value_t const r : second)
            CHECK(std::abs(r - 8.0) < 0.5);
    }
}
