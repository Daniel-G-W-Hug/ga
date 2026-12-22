// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// the literature's Euclidean notation as library calls: the rows of ga_docu.pdf,
// appendix "Translating the literature", that no other test pins
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("EGA translation: the literature's notation")
{
    TEST_CASE("ega3d: the literature's inner products and contractions as library calls")
    {
        // Hestenes' inner product A_r . B_s = <A_r B_s>_{|r-s|} is (B >> rev(A)) for
        // r <= s and (rev(B) << A) for r >= s; a vector into a blade, a . A, is (A >> a),
        // and (a << A) is (-1)^(r-1) times it. A bivector times a vector in its plane,
        // L v, is (v << L). Equal grades: <A_r B_r>_0 = (-1)^(r(r-1)/2) dot(A, B). The
        // scalar product <A B>_0 is dot(A, rev(B)); the inner product with a scalar is
        // the scaled element (so NFCM and Doran & Lasenby; Hestenes & Sobczyk set it to
        // 0). The commutator product is cmt, the inverse of a blade A / A^2, and NFCM's
        // tilde is the Clifford conjugate.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        vec3d const a{0.3, -1.2, 0.7};
        vec3d const b{-0.8, 0.4, 1.1};
        bivec3d const A{0.4, -0.9, 1.3};
        bivec3d const B{-0.6, 0.25, 0.8};
        pscalar3d const T(1.7);

        // the inner product, every grade pair (r <= s left, r >= s right)
        CHECK((A >> rev(a)) == gr1(mvec3d(a) * mvec3d(A)));
        CHECK((T >> rev(a)) == gr2(mvec3d(a) * mvec3d(T)));
        CHECK((T >> rev(A)) == gr1(mvec3d(A) * mvec3d(T)));
        CHECK((rev(a) << A) == gr1(mvec3d(A) * mvec3d(a)));
        CHECK((rev(a) << T) == gr2(mvec3d(T) * mvec3d(a)));
        CHECK((rev(A) << T) == gr1(mvec3d(T) * mvec3d(A)));
        CHECK(value_t((b >> rev(a))) ==
              doctest::Approx(value_t(gr0(mvec3d(a) * mvec3d(b)))));
        // a vector into a blade, and the other contraction's sign
        CHECK((a << A) == -(A >> a));
        // L v with v in L's plane
        bivec3d const L = wdg(a, b);
        CHECK((b << L) == gr1(mvec3d(L) * mvec3d(b)));
        CHECK((L >> b) == -gr1(mvec3d(L) * mvec3d(b)));
        // equal grades
        CHECK(value_t(gr0(mvec3d(a) * mvec3d(b))) == doctest::Approx(value_t(dot(a, b))));
        CHECK(value_t(gr0(mvec3d(A) * mvec3d(B))) ==
              doctest::Approx(-value_t(dot(A, B))));
        CHECK(value_t(gr0(mvec3d(T) * mvec3d(T))) ==
              doctest::Approx(-value_t(dot(T, T))));
        // the scalar product of two multivectors
        mvec3d const M(scalar3d(0.5), a, A, T);
        mvec3d const N(scalar3d(-1.1), b, B, pscalar3d(0.3));
        CHECK(value_t(gr0(M * N)) == doctest::Approx(value_t(dot(M, rev(N)))));
        // the inner product with a scalar
        CHECK((B >> scalar3d(2.5)) == 2.5 * B);
        // the commutator product, the inverse of a blade
        CHECK(cmt(A, B) == gr2(0.5 * (mvec3d(A) * mvec3d(B) - mvec3d(B) * mvec3d(A))));
        CHECK(inv(B) == B / value_t(gr0(mvec3d(B) * mvec3d(B))));
        CHECK(inv(B) == rev(B) / value_t(nrm_sq(B)));
        // NFCM's tilde: the Clifford conjugate, signs - - + on grades 1, 2, 3
        CHECK(conj(a) == -a);
        CHECK(conj(A) == -A);
        CHECK(conj(T) == T);

        // FALSIFICATION: the contraction without the reverse gives the opposite sign at
        // grade 2
        CHECK(value_t(nrm((A >> B) - scalar3d(gr0(mvec3d(A) * mvec3d(B))))) > 0.1);
    }

    TEST_CASE(
        "ega2d / ega3d: the literature's duality by the pseudoscalar as library calls")
    {
        // A product with the pseudoscalar i = e123 (NFCM) translates by grade: i b =
        // dual(b), i B = -dual(B); a x b = -i (a ^ b) = cross(a, b), a ^ b =
        // dual(cross(a, b)); Omega = i omega is dual(omega), and the way back is
        // dual(Omega) with a plus. Hamilton's i, j, k are -e23, -e31, -e12; Doran &
        // Lasenby's map (2.69), i, j, k = e23, -e31, e12, is an algebra isomorphism too
        // but inverts the rotations about x and z. In ega2d (NFCM) x i, a quarter turn
        // counterclockwise, is r_dual(x), and i x is l_dual(x). Hestenes & Sobczyk's dual
        // A I^dagger (2.26) is (-1)^(n(n-1)/2) r_dual(rev(A)); Hestenes & Ziegler's
        // A I^-1 (2.19) is -dual(a) on a vector and dual(B) on a bivector. Their polar
        // triangle (b ^ c) / (a ^ b ^ c) is reciprocal_frame.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        mvec3d const I(I_3d);
        vec3d const a{0.3, -1.2, 0.7};
        vec3d const b{-0.8, 0.4, 1.1};
        vec3d const c{0.5, 0.9, -0.3};
        bivec3d const B{-0.6, 0.25, 0.8};

        CHECK(gr2(I * mvec3d(b)) == dual(b));
        CHECK(gr1(I * mvec3d(B)) == -dual(B));
        CHECK(-gr1(I * mvec3d(wdg(a, b))) == cross(a, b));
        CHECK(wdg(a, b) == dual(cross(a, b)));
        CHECK(dual(dual(a)) == a);
        CHECK(cmt(dual(a), dual(b)) == -dual(cross(a, b)));

        // Hamilton's relations with i, j, k = -e23, -e31, -e12
        mvec3d const qi(-e23_3d), qj(-e31_3d), qk(-e12_3d);
        mvec3d const minus_one(scalar3d(-1.0));
        CHECK(qi * qi == minus_one);
        CHECK(qi * qj == qk);
        CHECK(qi * qj * qk == minus_one);
        // the rotation a unit quaternion cos(t/2) + sin(t/2) u performs: +t about u with
        // the library's map, -t about x and z with D&L's
        value_t const t = 0.9;
        auto rodrigues = [](vec3d const& v, vec3d const& u, value_t ang) {
            return std::cos(ang) * v + std::sin(ang) * cross(u, v) +
                   (1.0 - std::cos(ang)) * value_t(dot(u, v)) * u;
        };
        auto rotor_of = [t](bivec3d const& unit_q) {
            return mvec3d_e(scalar3d(std::cos(t / 2)), std::sin(t / 2) * unit_q);
        };
        vec3d const v{0.2, 0.7, -0.4};
        std::array<vec3d, 3> const axes{e1_3d, e2_3d, e3_3d};
        std::array<bivec3d, 3> const lib{-e23_3d, -e31_3d, -e12_3d};
        std::array<bivec3d, 3> const dl{e23_3d, -e31_3d, e12_3d};
        std::array<value_t, 3> const dl_sense{-1.0, 1.0, -1.0};
        for (size_t k = 0; k < 3; ++k) {
            CAPTURE(k);
            CHECK(rotate(v, rotor_of(lib[k])) == rodrigues(v, axes[k], t));
            CHECK(rotate(v, rotor_of(dl[k])) == rodrigues(v, axes[k], dl_sense[k] * t));
        }

        // ega2d: the quarter turn
        vec2d const x{0.6, -1.3};
        CHECK(gr1(mvec2d(x) * mvec2d(I_2d)) == r_dual(x));
        CHECK(gr1(mvec2d(I_2d) * mvec2d(x)) == l_dual(x));
        CHECK(r_dual(e1_2d) == e2_2d); // counterclockwise

        // Hestenes & Sobczyk's and Hestenes & Ziegler's duals (n = 3; in odd dimension
        // r_dual is dual)
        CHECK(gr2(mvec3d(a) * rev(I)) == -dual(rev(a)));
        CHECK(gr1(mvec3d(B) * rev(I)) == -dual(rev(B)));
        CHECK(gr2(mvec3d(a) * mvec3d(inv(I_3d))) == -dual(a));
        CHECK(gr1(mvec3d(B) * mvec3d(inv(I_3d))) == dual(B));
        // the polar triangle
        CHECK(reciprocal_frame(a, b, c)[0] ==
              gr1(mvec3d(wdg(b, c)) * mvec3d(inv(wdg(wdg(a, b), c)))));

        // FALSIFICATION: i B read as dual(B) misses by twice its size
        CHECK(value_t(nrm(gr1(I * mvec3d(B)) - dual(B))) > 1.0);
    }

    TEST_CASE(
        "ega3d: the literature's Euler angles and vector derivative as library calls")
    {
        // Doran & Lasenby's Euler rotor (2.151)-(2.157), e^{-e12 phi/2} e^{-e23 theta/2}
        // e^{-e12 psi/2} about fixed axes, is rotor_from_euler_zyz(phi - pi/2, theta,
        // psi + pi/2): the library's middle turn is about y, theirs about x. Hestenes &
        // Sobczyk's derivative identity (1.38), d(x . A) = r A, holds with their x . A
        // read as (A >> x): for a bivector the vector derivative of (A >> x) is 2 A, of
        // (x << A) it is -2 A.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        value_t const ph = 0.6, th = 1.1, ps = -0.4;
        mvec3d_e const R_dl =
            get_rotor(e12_3d, ph) * get_rotor(e23_3d, th) * get_rotor(e12_3d, ps);
        mvec3d_e const R_lib =
            rotor_from_euler_zyz(value_t(ph - pi / 2), th, value_t(ps + pi / 2));
        CHECK(is_same_rotation(R_dl, R_lib));
        vec3d const v{0.2, 0.7, -0.4};
        CHECK(rotate(v, R_dl) == rotate(v, R_lib));

        bivec3d const A{0.4, -0.9, 1.3};
        vec3d const x0{0.3, -0.5, 0.8};
        auto const dA = nabla([&A](vec3d const& x) { return vec3d(A >> x); }, x0);
        auto const dAm = nabla([&A](vec3d const& x) { return vec3d(x << A); }, x0);
        CHECK(value_t(nrm(gr2(dA) - 2.0 * A)) < 1.0e-8);
        CHECK(value_t(nrm(gr2(dAm) + 2.0 * A)) < 1.0e-8);
        CHECK(std::abs(value_t(gr0(dA))) < 1.0e-8);

        // FALSIFICATION: the Euler angles passed unshifted
        CHECK(value_t(nrm(rotate(v, R_dl) -
                          rotate(v, rotor_from_euler_zyz(ph, th, ps)))) > 0.5);
    }
}
