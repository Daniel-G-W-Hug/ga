// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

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
        // *A = (I^{-1} A)^rev (6.5.7, their I being i) is r_dual(A).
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
}
