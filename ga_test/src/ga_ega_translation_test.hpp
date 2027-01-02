// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include "ga/ga_ega.hpp"
#include "ga_test_crosscheck.hpp" // xcheck::rng, rnd
#include "ga_test_tolerance.hpp"  // value_t_is_double

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::ega; // use specific operations of EGA (Euclidean GA)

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
        // A I^dagger (1-2.26) is (-1)^(n(n-1)/2) r_dual(rev(A)); Hestenes & Ziegler's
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
        // Sobczyk's derivative identity (2-1.38), d(x . A) = r A, holds with their x . A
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

    TEST_CASE("ega2d / ega3d: the vector derivative's tables of Hestenes & Sobczyk and "
              "NFCM")
    {
        // Hestenes & Sobczyk's table of vector derivatives d in n dimensions, x != 0
        // and A a constant r-vector, x . A their inner product, the library's (A >> x):
        //
        //     d |x|^2 = 2x                                    (2-1.32)
        //     d ^ x = 0                                       (2-1.33)
        //     d x = d . x = n                                 (2-1.34)
        //     d |x|^k = k |x|^(k-2) x                         (2-1.35)
        //     d (x / |x|^k) = (n - k) / |x|^k                 (2-1.36)
        //         (k = 1: the direction, d (x / |x|) = (n - 1) / |x|)
        //     d log|x| = x^-1                                 (2-1.37)
        //     d (x . A) = r A                                 (2-1.38)
        //     d (x ^ A) = (n - r) A                           (2-1.39)
        //     d A x = sum_k e_k A e_k = (-1)^r (n - 2r) A     (2-1.40)
        //
        // with d^2 = d . d a scalar operator (2-1.31). NFCM's chapter 2-8 adds the
        // directional derivatives (2-8.5)-(2-8.9), the gradients (2-8.37)-(2-8.40) and
        // exercise (2-8.2), there r = x - x' for a fixed x'. A directional derivative
        // a . d F is a . (d F) on a scalar field (2-8.35), and sum_k e_k (a . d(F . e_k))
        // on a vector field. The Tutorial on Geometric Calculus (Fig. 6) prints three of
        // these wrongly: (n - k - 1) / |x|^k for (2-1.36), d . (a ^ x) = (n - 1) a where
        // the inner product gives -(n - 1) a, and d (x / |x|) = 2/|x| = d |x|^2 where
        // d^2 |x| is meant.
        //
        // nabla, nabla_contract, nabla_wdg and laplacian difference a callable with the
        // 2nd-order central scheme, which is EXACT on a field of degree 2 (the laplacian
        // on degree 3): those rows hold to rounding at the coarse step h = 0.25,
        // measured at most 4.4e-16, without fused multiply-add 1.3e-15. Every other row
        // has an O(h^2) error and is gated by its ORDER, the error falling 4x per
        // halving of h = 0.04, 0.02, 0.01: measured 3.993 to 4.004 with and without
        // fused multiply-add, the error at h = 0.01 between 1.5e-5 and 5.7e-4, far
        // above rounding.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        // an error: the coefficient norm of the difference, relative to the size of the
        // exact derivative (to 1 where it vanishes; every field is of unit scale here)
        auto off2 = [](auto const& got, auto const& want) {
            value_t const w = std::sqrt(value_t(hd::ga::detail::coeff_sq(mvec2d(want))));
            return std::sqrt(
                       value_t(hd::ga::detail::coeff_sq(mvec2d(got) - mvec2d(want)))) /
                   std::max(w, value_t(1.0));
        };
        auto off3 = [](auto const& got, auto const& want) {
            value_t const w = std::sqrt(value_t(hd::ga::detail::coeff_sq(mvec3d(want))));
            return std::sqrt(
                       value_t(hd::ga::detail::coeff_sq(mvec3d(got) - mvec3d(want)))) /
                   std::max(w, value_t(1.0));
        };
        value_t const coarse = 0.25;
        auto exact = [](std::string const& id, value_t err) {
            INFO(id);
            CHECK(err < 1.0e-14);
        };
        // the order: err(h) / err(h/2) over two halvings, 4 for the 2nd-order scheme
        auto order2 = [](std::string const& id, auto const& err) {
            value_t const e0 = err(value_t(0.04)), e1 = err(value_t(0.02)),
                          e2 = err(value_t(0.01));
            INFO(id);
            CHECK(std::abs(e0 / e1 - 4.0) < 0.4);
            CHECK(std::abs(e1 / e2 - 4.0) < 0.4);
        };

        // ega3d, n = 3
        {
            value_t const n = 3.0;
            vec3d const x0{0.7, -0.4, 0.5};
            value_t const r0 = value_t(nrm(x0));
            vec3d const a{0.2, 0.9, -0.5};
            bivec3d const A{0.3, -1.1, 0.6};
            pscalar3d const I(0.8);
            auto const id = [](vec3d const& x) { return x; };
            auto const mag = [](vec3d const& x) { return value_t(nrm(x)); };

            // exact: fields of degree <= 2
            exact("3d (2-1.32), NFCM (2-8.38)",
                  off3(nabla([](vec3d const& x) { return scalar3d(nrm_sq(x)); }, x0,
                             coarse),
                       value_t(2.0) * x0));
            exact("3d (2-1.33)", off3(nabla_wdg(id, x0, coarse), bivec3d{}));
            exact("3d (2-1.34) d x", off3(nabla(id, x0, coarse), scalar3d(n)));
            exact("3d (2-1.34) d . x", off3(nabla_contract(id, x0, coarse), scalar3d(n)));
            exact("3d (2-1.38) r = 1, NFCM (2-8.37)",
                  off3(nabla([&a](vec3d const& x) { return dot(x, a); }, x0, coarse), a));
            exact("3d (2-1.38) r = 2",
                  off3(nabla([&A](vec3d const& x) { return (A >> x); }, x0, coarse),
                       value_t(2.0) * A));
            exact("3d (2-1.38) r = 3",
                  off3(nabla([&I](vec3d const& x) { return (I >> x); }, x0, coarse),
                       value_t(3.0) * I));
            exact("3d (2-1.39) r = 1",
                  off3(nabla([&a](vec3d const& x) { return wdg(x, a); }, x0, coarse),
                       (n - 1.0) * a));
            exact("3d (2-1.39) r = 2",
                  off3(nabla([&A](vec3d const& x) { return wdg(x, A); }, x0, coarse),
                       (n - 2.0) * A));
            exact("3d (2-1.40) r = 1",
                  off3(nabla([&a](vec3d const& x) { return a * x; }, x0, coarse),
                       -(n - 2.0) * a));
            exact("3d (2-1.40) r = 2",
                  off3(nabla([&A](vec3d const& x) { return A * x; }, x0, coarse),
                       (n - 4.0) * A));
            exact("3d (2-1.40) r = 3",
                  off3(nabla([&I](vec3d const& x) { return I * x; }, x0, coarse),
                       -(n - 6.0) * I));
            exact("3d (2-1.31) d^2 |x|^2 = 2n",
                  off3(laplacian([](vec3d const& x) { return scalar3d(nrm_sq(x)); }, x0,
                                 coarse),
                       scalar3d(2.0 * n)));
            // d . (a ^ x) = -(n - 1) a: the Tutorial's Fig. 6 prints +(n - 1) a
            exact("3d d . (a ^ x)",
                  off3(nabla_contract([&a](vec3d const& x) { return wdg(a, x); }, x0,
                                      coarse),
                       -(n - 1.0) * a));
            // NFCM (2-8.5): a . d x = a, a vector field's directional derivative
            auto along = [](auto const& F, vec3d const& x, vec3d const& dir, value_t h) {
                vec3d out{};
                for (vec3d const& e : {e1_3d, e2_3d, e3_3d}) {
                    auto const comp = [&F, &e](vec3d const& q) {
                        return scalar3d(value_t(dot(F(q), e)));
                    };
                    out = out + value_t(dot(dir, gr1(nabla(comp, x, h)))) * e;
                }
                return out;
            };
            exact("3d NFCM (2-8.5)", off3(along(id, x0, a, coarse), a));

            // of order 2
            order2("3d (2-1.35) k = 3", [&](value_t h) {
                return off3(
                    nabla([&](vec3d const& x) { return scalar3d(std::pow(mag(x), 3)); },
                          x0, h),
                    value_t(3.0) * r0 * x0);
            });
            order2("3d (2-1.35) k = 1, NFCM (2-8.39)", [&](value_t h) {
                return off3(
                    nabla([&](vec3d const& x) { return scalar3d(mag(x)); }, x0, h),
                    x0 / r0);
            });
            for (int k = 1; k <= 3; ++k) {
                order2("3d (2-1.36) k = " + std::to_string(k), [&](value_t h) {
                    return off3(nabla(
                                    [&](vec3d const& x) {
                                        return x / value_t(std::pow(mag(x), k));
                                    },
                                    x0, h),
                                scalar3d((n - k) / std::pow(r0, k)));
                });
            }
            order2("3d (2-1.37)", [&](value_t h) {
                return off3(
                    nabla([&](vec3d const& x) { return scalar3d(std::log(mag(x))); }, x0,
                          h),
                    inv(x0));
            });
            // (2-1.31) with (2-1.37) and (2-1.36), k = 2: d^2 log|x| = (n - 2) / |x|^2
            order2("3d (2-1.31) d^2 log|x|", [&](value_t h) {
                return off3(
                    laplacian([&](vec3d const& x) { return scalar3d(std::log(mag(x))); },
                              x0, h),
                    scalar3d((n - 2.0) / (r0 * r0)));
            });
            vec3d const xh = x0 / r0;
            order2("3d NFCM (2-8.9)", [&](value_t h) {
                return off3(along([&](vec3d const& x) { return x / mag(x); }, x0, a, h),
                            gr1(xh * wdg(xh, a)) / r0);
            });
            order2("3d NFCM (2-8.40)", [&](value_t h) {
                return off3(
                    nabla([&](vec3d const& x) { return scalar3d(std::sin(mag(x))); }, x0,
                          h),
                    std::cos(r0) * xh);
            });
            // exercise (2-8.2), r = x - x'
            vec3d const xp{0.2, 0.1, -0.3};
            vec3d const rv = x0 - xp;
            value_t const rr = value_t(nrm(rv));
            vec3d const rh = rv / rr;
            order2("3d NFCM (2-8.2c)", [&](value_t h) {
                auto const f = [&](vec3d const& x) {
                    return scalar3d(value_t(dot((x - xp) / mag(x - xp), a)));
                };
                return off3(dot(a, gr1(nabla(f, x0, h))),
                            scalar3d(value_t(nrm_sq(wdg(rh, a))) / rr));
            });
            order2("3d NFCM (2-8.2f)", [&](value_t h) {
                return off3(along([&](vec3d const& x) { return inv(x - xp); }, x0, a, h),
                            -gr1(inv(rv) * a * inv(rv)));
            });
            order2("3d NFCM (2-8.2g)", [&](value_t h) {
                auto const f = [&](vec3d const& x) {
                    return scalar3d(value_t(1.0) / value_t(nrm_sq(x - xp)));
                };
                return off3(dot(a, gr1(nabla(f, x0, h))),
                            scalar3d(-2.0 * value_t(dot(a, rh)) / (rr * rr * rr)));
            });
            order2("3d NFCM (2-8.2j)", [&](value_t h) {
                auto const f = [&](vec3d const& x) {
                    return scalar3d(std::log(mag(x - xp)));
                };
                return off3(dot(a, gr1(nabla(f, x0, h))),
                            scalar3d(value_t(dot(a, rv)) / (rr * rr)));
            });
            order2("3d NFCM (2-8.2l) k = 1", [&](value_t h) {
                auto const f = [&](vec3d const& x) {
                    return value_t(nrm_sq(x - xp)) * (x - xp);
                };
                return off3(along(f, x0, a, h),
                            rr * rr * (a + value_t(2.0) * value_t(dot(a, rh)) * rh));
            });

            // FALSIFICATION: the Tutorial's Fig. 6 versions, d (x / |x|^k) =
            // (n - k - 1) / |x|^k (k = 2) and d . (a ^ x) = (n - 1) a, miss by the whole
            // value (measured 1.11 and 2.0); and a field of degree 3 is not differenced
            // exactly at the coarse step (3.0e-2)
            value_t const fig6_k2 = off3(
                nabla([&](vec3d const& x) { return x / value_t(std::pow(mag(x), 2)); },
                      x0, value_t(0.01)),
                scalar3d((n - 2.0 - 1.0) / (r0 * r0)));
            value_t const fig6_wdg = off3(
                nabla_contract([&a](vec3d const& x) { return wdg(a, x); }, x0, coarse),
                (n - 1.0) * a);
            value_t const cubic =
                off3(nabla([&](vec3d const& x) { return scalar3d(std::pow(mag(x), 3)); },
                           x0, coarse),
                     value_t(3.0) * r0 * x0);
            CHECK(fig6_k2 > 0.5);
            CHECK(fig6_wdg > 1.0);
            CHECK(cubic > 1.0e-3);
        }

        // ega2d, n = 2
        {
            value_t const n = 2.0;
            vec2d const x0{0.7, -0.4};
            value_t const r0 = value_t(nrm(x0));
            vec2d const a{0.2, 0.9};
            pscalar2d const I(0.8);
            auto const id = [](vec2d const& x) { return x; };
            auto const mag = [](vec2d const& x) { return value_t(nrm(x)); };

            exact("2d (2-1.32)",
                  off2(nabla([](vec2d const& x) { return scalar2d(nrm_sq(x)); }, x0,
                             coarse),
                       value_t(2.0) * x0));
            exact("2d (2-1.33)", off2(nabla_wdg(id, x0, coarse), pscalar2d(0.0)));
            exact("2d (2-1.34) d x", off2(nabla(id, x0, coarse), scalar2d(n)));
            exact("2d (2-1.34) d . x", off2(nabla_contract(id, x0, coarse), scalar2d(n)));
            exact("2d (2-1.38) r = 1",
                  off2(nabla([&a](vec2d const& x) { return dot(x, a); }, x0, coarse), a));
            exact("2d (2-1.38) r = 2",
                  off2(nabla([&I](vec2d const& x) { return (I >> x); }, x0, coarse),
                       value_t(2.0) * I));
            exact("2d (2-1.39) r = 1",
                  off2(nabla([&a](vec2d const& x) { return wdg(x, a); }, x0, coarse),
                       (n - 1.0) * a));
            exact("2d (2-1.40) r = 1",
                  off2(nabla([&a](vec2d const& x) { return a * x; }, x0, coarse),
                       -(n - 2.0) * a));
            exact("2d (2-1.40) r = 2",
                  off2(nabla([&I](vec2d const& x) { return I * x; }, x0, coarse),
                       (n - 4.0) * I));
            exact("2d (2-1.31) d^2 |x|^2 = 2n",
                  off2(laplacian([](vec2d const& x) { return scalar2d(nrm_sq(x)); }, x0,
                                 coarse),
                       scalar2d(2.0 * n)));

            order2("2d (2-1.35) k = 3", [&](value_t h) {
                return off2(
                    nabla([&](vec2d const& x) { return scalar2d(std::pow(mag(x), 3)); },
                          x0, h),
                    value_t(3.0) * r0 * x0);
            });
            order2("2d (2-1.35) k = 1", [&](value_t h) {
                return off2(
                    nabla([&](vec2d const& x) { return scalar2d(mag(x)); }, x0, h),
                    x0 / r0);
            });
            for (int k = 1; k <= 2; ++k) {
                order2("2d (2-1.36) k = " + std::to_string(k), [&](value_t h) {
                    return off2(nabla(
                                    [&](vec2d const& x) {
                                        return x / value_t(std::pow(mag(x), k));
                                    },
                                    x0, h),
                                scalar2d((n - k) / std::pow(r0, k)));
                });
            }
            order2("2d (2-1.37)", [&](value_t h) {
                return off2(
                    nabla([&](vec2d const& x) { return scalar2d(std::log(mag(x))); }, x0,
                          h),
                    inv(x0));
            });
            order2("2d (2-1.31) d^2 log|x| = 0", [&](value_t h) {
                return off2(
                    laplacian([&](vec2d const& x) { return scalar2d(std::log(mag(x))); },
                              x0, h),
                    scalar2d(0.0));
            });
        }
    }

    TEST_CASE("ega3d: NFCM's rotors are the reverses of the library's -- composition, "
              "rate, Euler angles, frame")
    {
        // Hestenes' New Foundations for Classical Mechanics (NFCM), chapters 2-8, turns
        // a vector by x -> N^dagger x N, the reverse on the left; the library's
        // rotate(x, R) is R x rev(R). So NFCM's rotor N is the library's rev(N), and its
        // four rotor formulas translate as
        //
        //     composition: N1 first, then N2, is (N1 N2)^dagger x (N1 N2) (5-3.25), the
        //     library's rotor rev(N1 N2) = rev(N2) * rev(N1)
        //
        //     rate: dN/dt = 1/2 N Omega (5-5.5), Omega = i omega = dual(omega), for
        //     N = rev(R), where the library's R obeys dR/dt = -1/2 Omega R
        //
        //     Euler angles: N = e^(i s3 psi/2) e^(i s1 theta/2) e^(i s3 phi/2) (5-3.42),
        //     z-x-z about the fixed axes s_k, is the reverse of
        //     rotor_from_euler_zyz(phi - pi/2, theta, psi + pi/2)
        //
        //     frame: 4 alpha N = 1 + sum_k s_k e_k (5-3.37), s_k the fixed frame, e_k
        //     the turned one, is the reverse of get_rotor_from_frame(e1, e2, e3)
        //
        // NFCM's chapter 9 writes R x R^dagger, as the library does. Measured, with and
        // without fused multiply-add: the composition 1.7e-16 / 2.5e-16, the Euler rotor
        // 6.2e-17 / 1.1e-16 and its action 2.5e-16 / 4.6e-16, the frame rotor 1.7e-16;
        // the rates 3.2e-10, the h^2 truncation of the central difference at h = 1e-4.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        // NFCM's action of a rotor, x -> N^dagger x N
        auto nfcm = [](vec3d const& x, mvec3d_e const& N) {
            return gr1(mvec3d(rev(N)) * mvec3d(x) * mvec3d(N));
        };
        vec3d const x{0.3, -0.7, 0.5};

        // composition, N1 applied first
        mvec3d_e const N1 = get_rotor(bivec3d{0.3, -0.5, 0.8}, value_t(1.1));
        mvec3d_e const N2 = get_rotor(bivec3d{-0.6, 0.2, 0.4}, value_t(2.3));
        vec3d const x12 = nfcm(nfcm(x, N1), N2);
        value_t const err_comp_nfcm = value_t(nrm(nfcm(x, N1 * N2) - x12));
        value_t const err_comp = value_t(nrm(rotate(x, rev(N2) * rev(N1)) - x12));
        CHECK(err_comp_nfcm < 2.0e-15);
        CHECK(err_comp < 2.0e-15);

        // the rate: R(t) = exp(-1/2 Omega t) R0 turns at the constant world rate
        // Omega = dual(omega), R0 off its plane so that left and right products differ
        vec3d const omega{0.4, -0.9, 0.6};
        bivec3d const Om = dual(omega);
        mvec3d_e const R0 = get_rotor(bivec3d{0.9, 0.3, -0.5}, value_t(1.3));
        auto R = [&](value_t t) { return mvec3d_e(exp(value_t(-0.5) * t * Om) * R0); };
        auto N = [&](value_t t) { return rev(R(t)); };
        value_t const t0 = 0.7, h = 1.0e-4;
        mvec3d_e const dR = (value_t(0.5) / h) * (R(t0 + h) - R(t0 - h));
        mvec3d_e const dN = (value_t(0.5) / h) * (N(t0 + h) - N(t0 - h));
        value_t const err_rate_lib = value_t(nrm(dR + value_t(0.5) * (Om * R(t0))));
        value_t const err_rate = value_t(nrm(dN - value_t(0.5) * (N(t0) * Om)));
        CHECK(err_rate_lib < 3.0e-9);
        CHECK(err_rate < 3.0e-9);

        // Euler angles, NFCM's rotor built from its exponentials, i = e123
        value_t const ph = 0.6, th = 1.1, ps = -0.4;
        mvec3d const I(I_3d);
        bivec3d const is1 = gr2(I * mvec3d(e1_3d)); // i s1 = e23
        bivec3d const is3 = gr2(I * mvec3d(e3_3d)); // i s3 = e12
        mvec3d_e const N_euler = exp(value_t(0.5) * ps * is3) *
                                 exp(value_t(0.5) * th * is1) *
                                 exp(value_t(0.5) * ph * is3);
        mvec3d_e const R_euler =
            rotor_from_euler_zyz(value_t(ph - pi / 2), th, value_t(ps + pi / 2));
        value_t const err_euler = value_t(nrm(R_euler - rev(N_euler)));
        CHECK(err_euler < 1.0e-15);
        CHECK(value_t(nrm(rotate(x, R_euler) - nfcm(x, N_euler))) < 2.0e-15);

        // the rotor of a frame: s_k = e1, e2, e3 fixed, f_k = rotate(e_k, Rf) turned
        mvec3d_e const Rf = get_rotor(bivec3d{0.3, -0.4, 0.866}, value_t(2.0));
        vec3d const f1 = rotate(e1_3d, Rf), f2 = rotate(e2_3d, Rf),
                    f3 = rotate(e3_3d, Rf);
        auto unit_even = [](mvec3d const& M) {
            mvec3d_e const E(gr0(M), gr2(M));
            return mvec3d_e((value_t(1.0) / value_t(nrm(E))) * E);
        };
        mvec3d const one(scalar3d(1.0));
        mvec3d_e const N_frame =
            unit_even(one + mvec3d(e1_3d) * mvec3d(f1) + mvec3d(e2_3d) * mvec3d(f2) +
                      mvec3d(e3_3d) * mvec3d(f3));
        mvec3d_e const Q = get_rotor_from_frame(f1, f2, f3);
        value_t const err_frame = value_t(nrm(N_frame - rev(Q)));
        CHECK(err_frame < 1.0e-15);
        CHECK(value_t(nrm(nfcm(e1_3d, N_frame) - f1)) < 2.0e-15);

        // FALSIFICATION: NFCM's rotors read as the library's -- the composition
        // written R2 * R1 with NFCM's rotors, the rate as a left product, the Euler
        // rotor unreversed, the frame with the turned vector first
        CHECK(value_t(nrm(rotate(x, N2 * N1) - x12)) > 0.5);
        CHECK(value_t(nrm(dN - value_t(0.5) * (Om * N(t0)))) > 0.1);
        CHECK(value_t(nrm(rotate(x, N_euler) - nfcm(x, N_euler))) > 0.5);
        mvec3d_e const N_swapped =
            unit_even(one + mvec3d(f1) * mvec3d(e1_3d) + mvec3d(f2) * mvec3d(e2_3d) +
                      mvec3d(f3) * mvec3d(e3_3d));
        CHECK(value_t(nrm(N_swapped - rev(Q))) > 0.5);
    }

    TEST_CASE("ega2d / ega3d: the meet as Hestenes & Sobczyk write it is rwdg up to the "
              "sign (-1)^((n-r)(n-s))")
    {
        // Hestenes & Sobczyk's meet of an r-blade A and an s-blade B in n dimensions,
        //
        //     A v B = (A~ ^ B~) . I,    A~ = A I^dagger                (1-2.28), (1-2.26)
        //
        // built here from the geometric product alone: the outer product of an r- and
        // an s-vector is the grade r + s part of their product, H&S's inner product the
        // grade |r - s| part. It is (-1)^((n-r)(n-s)) rwdg(A, B) wherever it is defined
        // (r + s >= n, the inner product with a scalar being 0 by their (1-1.21b), so
        // not for two pseudoscalars). By their (1-2.31) it anticommutes with that very
        // sign, as rwdg does, so A v B is rwdg(B, A). With I^-1 in the place of
        // I^dagger the meet is the same: the two differ by the sign of I I^dagger, which
        // enters twice. Measured, relative to |rwdg(A, B)|, with and without fused
        // multiply-add: ega2d 1.4e-16 / 0, ega3d 0 / 0; rwdg(B, A) at most 3.5e-17.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        // ega2d, n = 2
        {
            size_t const n = 2;
            mvec2d const I(I_2d);
            mvec2d const Id = rev(I);
            auto part = [](mvec2d const& M, size_t k) {
                switch (k) {
                    case 0:
                        return mvec2d(gr0(M));
                    case 1:
                        return mvec2d(gr1(M));
                    case 2:
                        return mvec2d(gr2(M));
                    default:
                        return mvec2d{};
                }
            };
            auto hs_meet = [&](mvec2d const& A, size_t r, mvec2d const& B, size_t s) {
                mvec2d const At = part(A * Id, n - r);
                mvec2d const Bt = part(B * Id, n - s);
                return part(part(At * Bt, 2 * n - r - s) * I, r + s - n);
            };
            std::array<mvec2d, 3> const A{mvec2d{}, mvec2d(vec2d{0.6, -1.3}),
                                          mvec2d(pscalar2d(1.7))};
            std::array<mvec2d, 3> const B{mvec2d{}, mvec2d(vec2d{-0.8, 0.45}),
                                          mvec2d(pscalar2d(-0.9))};
            value_t worst = 0.0, worst_swap = 0.0;
            size_t flips = 0;
            for (size_t r = 1; r <= n; ++r) {
                for (size_t s = 1; s <= n; ++s) {
                    if (r + s < n || (r == n && s == n)) continue;
                    CAPTURE(r);
                    CAPTURE(s);
                    mvec2d const hs = hs_meet(A[r], r, B[s], s);
                    mvec2d const lib = rwdg(A[r], B[s]);
                    value_t const sgn = ((n - r) * (n - s)) % 2 == 0 ? 1.0 : -1.0;
                    value_t const scale = value_t(nrm(lib));
                    REQUIRE(scale > 0.1);
                    worst = std::max(worst, value_t(nrm(hs - sgn * lib)) / scale);
                    worst_swap =
                        std::max(worst_swap, value_t(nrm(hs - rwdg(B[s], A[r]))) / scale);
                    if (value_t(nrm(hs - lib)) > 0.5 * scale) ++flips;
                }
            }
            CHECK(worst < 1.0e-15);
            CHECK(worst_swap < 1.0e-15);
            // FALSIFICATION: without the sign, (r, s) = (1, 1) fails
            CHECK(flips == 1);
        }
        // ega3d, n = 3
        {
            size_t const n = 3;
            mvec3d const I(I_3d);
            mvec3d const Id = rev(I);
            auto part = [](mvec3d const& M, size_t k) {
                switch (k) {
                    case 0:
                        return mvec3d(gr0(M));
                    case 1:
                        return mvec3d(gr1(M));
                    case 2:
                        return mvec3d(gr2(M));
                    case 3:
                        return mvec3d(gr3(M));
                    default:
                        return mvec3d{};
                }
            };
            auto hs_meet = [&](mvec3d const& A, size_t r, mvec3d const& B, size_t s) {
                mvec3d const At = part(A * Id, n - r);
                mvec3d const Bt = part(B * Id, n - s);
                return part(part(At * Bt, 2 * n - r - s) * I, r + s - n);
            };
            std::array<mvec3d, 4> const A{
                mvec3d{}, mvec3d(vec3d{0.3, -1.2, -0.7}),
                mvec3d(wdg(vec3d{-0.8, 0.4, 1.1}, vec3d{0.5, 0.9, -0.3})),
                mvec3d(pscalar3d(1.7))};
            std::array<mvec3d, 4> const B{
                mvec3d{}, mvec3d(vec3d{0.9, 0.2, -0.6}),
                mvec3d(wdg(vec3d{0.1, -0.7, 0.4}, vec3d{1.2, 0.3, 0.5})),
                mvec3d(pscalar3d(-0.9))};
            value_t worst = 0.0, worst_swap = 0.0;
            size_t flips = 0;
            for (size_t r = 1; r <= n; ++r) {
                for (size_t s = 1; s <= n; ++s) {
                    if (r + s < n || (r == n && s == n)) continue;
                    CAPTURE(r);
                    CAPTURE(s);
                    mvec3d const hs = hs_meet(A[r], r, B[s], s);
                    mvec3d const lib = rwdg(A[r], B[s]);
                    value_t const sgn = ((n - r) * (n - s)) % 2 == 0 ? 1.0 : -1.0;
                    value_t const scale = value_t(nrm(lib));
                    REQUIRE(scale > 0.1);
                    worst = std::max(worst, value_t(nrm(hs - sgn * lib)) / scale);
                    worst_swap =
                        std::max(worst_swap, value_t(nrm(hs - rwdg(B[s], A[r]))) / scale);
                    if (value_t(nrm(hs - lib)) > 0.5 * scale) ++flips;
                }
            }
            CHECK(worst < 1.0e-15);
            CHECK(worst_swap < 1.0e-15);
            // FALSIFICATION: without the sign, (r, s) = (2, 2) fails
            CHECK(flips == 1);
        }
    }

    TEST_CASE("ega3d: the left contraction of Dorst-Fontijne-Mann is (B >> rev(A))")
    {
        // Dorst, Fontijne and Mann's left contraction A _| B of an r-blade A onto an
        // s-blade B is the grade s - r part of the geometric product A B for r <= s, a
        // scalar A scaling B, and 0 for r > s. It is the library's (B >> rev(A)), not
        // its (A << B): e1 _| e12 = e2 is (e12 >> e1), while (e1 << e12) = -e2, and
        // e12 _| e123 = -e3 is (e123 >> rev(e12)), while (e12 << e123) = +e3. For
        // 1 <= r <= s it is Hestenes' inner product (the first case of this suite);
        // they differ for a scalar A and for r > s.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        CHECK((e12_3d >> rev(e1_3d)) == e2_3d);
        CHECK((e1_3d << e12_3d) == -e2_3d);
        CHECK((I_3d >> rev(e12_3d)) == -e3_3d);
        CHECK((e12_3d << I_3d) == e3_3d);

        auto part = [](mvec3d const& M, size_t k) {
            switch (k) {
                case 0:
                    return mvec3d(gr0(M));
                case 1:
                    return mvec3d(gr1(M));
                case 2:
                    return mvec3d(gr2(M));
                case 3:
                    return mvec3d(gr3(M));
                default:
                    return mvec3d{};
            }
        };
        // DFM's left contraction from the geometric product
        auto dfm = [&part](mvec3d const& A, size_t r, mvec3d const& B, size_t s) {
            return (r <= s) ? part(A * B, s - r) : mvec3d{};
        };
        std::array<mvec3d, 4> const A{
            mvec3d(scalar3d(0.8)), mvec3d(vec3d{0.3, -1.2, 0.7}),
            mvec3d(wdg(vec3d{-0.8, 0.4, 1.1}, vec3d{0.5, 0.9, -0.3})),
            mvec3d(pscalar3d(1.7))};
        std::array<mvec3d, 4> const B{
            mvec3d(scalar3d(-1.3)), mvec3d(vec3d{0.9, 0.2, -0.6}),
            mvec3d(wdg(vec3d{0.1, -0.7, 0.4}, vec3d{1.2, 0.3, 0.5})),
            mvec3d(pscalar3d(-0.9))};
        value_t worst = 0.0;
        size_t differ = 0;
        for (size_t r = 0; r <= 3; ++r) {
            for (size_t s = 0; s <= 3; ++s) {
                CAPTURE(r);
                CAPTURE(s);
                mvec3d const ref = dfm(A[r], r, B[s], s);
                value_t const scale = value_t(nrm(A[r])) * value_t(nrm(B[s]));
                worst = std::max(worst, value_t(nrm((B[s] >> rev(A[r])) - ref)) / scale);
                if (value_t(nrm((A[r] << B[s]) - ref)) > 0.1 * scale) ++differ;
            }
        }
        CHECK(worst < 1.0e-15); // measured 0, with and without fused multiply-add

        // FALSIFICATION: the library's own left contraction (A << B) is not DFM's: it
        // comes out negated for (r, s) = (1, 2), (2, 2), (2, 3), (3, 3)
        CHECK(differ == 4);
        CHECK(value_t(nrm((A[1] << B[2]) + dfm(A[1], 1, B[2], 2))) < 1.0e-15);
        CHECK(value_t(nrm((A[1] << B[2]) - dfm(A[1], 1, B[2], 2))) > 0.5);
    }

    TEST_CASE("ega3d: projection, rejection and reflection as NFCM and H&S write them")
    {
        // NFCM projects a vector a onto a blade B and rejects it from B by
        //
        //     P_B(a) = (a . B) B^-1,    P_B^perp(a) = (a ^ B) B^-1    (2-4.5b), (2-4.5c)
        //
        // ((2-4.2b), (2-4.2c) for a vector B); Hestenes & Sobczyk write the same for a
        // vector (1-2.8b), (1-2.8c), and P_A(B) = B . A A^-1 for a blade B of a grade
        // not above A's (1-2.10b). With . Hestenes' inner product, the grade |r - s|
        // part of the geometric product, and A^-1 = A / A^2, these are the library's
        // project_onto and reject_from, the bivector onto a bivector included: A^-1
        // divides the target's scale out, as the library does. The reflection along a
        // vector u, in the plane orthogonal to it, is -u x u^-1 (NFCM (5-3.6); H&S's
        // simple reflection (3-8.2)): reflect_on(x, u) with the vector u, and
        // reflect_on(x, U) with the mirror plane U = dual(u) itself. A bivector A
        // reflects as u A u^-1 (H&S (3-5.37a), whose sign (-1)^(rp) is +1 for r = 2,
        // p = 1): reflect_on(A, U).
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        auto part = [](mvec3d const& M, size_t k) {
            switch (k) {
                case 0:
                    return mvec3d(gr0(M));
                case 1:
                    return mvec3d(gr1(M));
                case 2:
                    return mvec3d(gr2(M));
                case 3:
                    return mvec3d(gr3(M));
                default:
                    return mvec3d{};
            }
        };
        // Hestenes' inner and outer products of an r- and an s-blade, and a blade's
        // inverse, all from the geometric product
        auto inner = [&part](mvec3d const& X, size_t r, mvec3d const& Y, size_t s) {
            return part(X * Y, r > s ? r - s : s - r);
        };
        auto outer = [&part](mvec3d const& X, size_t r, mvec3d const& Y, size_t s) {
            return part(X * Y, r + s);
        };
        auto inverse = [](mvec3d const& X) {
            return mvec3d((value_t(1.0) / value_t(gr0(X * X))) * X);
        };
        vec3d const a{0.3, -1.2, 0.7};
        vec3d const b{-0.8, 0.4, 1.1}; // a direction
        bivec3d const B =
            2.5 * wdg(vec3d{0.5, 0.9, -0.3}, vec3d{-0.2, 0.6, 0.8}); // a plane
        bivec3d const C{-0.6, 0.25, 0.8}; // a bivector projected
        mvec3d const ma(a), mb(b), mB(B), mC(C);

        // measured: every row at most 3.2e-16, without fused multiply-add 4.4e-16
        auto off = [](auto const& lib, auto const& book) {
            return value_t(nrm(lib - book)) / value_t(nrm(book));
        };
        // a vector onto a vector, NFCM (2-4.2b), (2-4.2c)
        CHECK(off(project_onto(a, b), gr1(inner(ma, 1, mb, 1) * inverse(mb))) < 2.0e-15);
        CHECK(off(reject_from(a, b), gr1(outer(ma, 1, mb, 1) * inverse(mb))) < 2.0e-15);
        // a vector onto a plane, NFCM (2-4.5b), (2-4.5c); H&S (1-2.8b), (1-2.8c)
        CHECK(off(project_onto(a, B), gr1(inner(ma, 1, mB, 2) * inverse(mB))) < 2.0e-15);
        CHECK(off(reject_from(a, B), gr1(outer(ma, 1, mB, 2) * inverse(mB))) < 2.0e-15);
        // a plane onto a plane, H&S (1-2.10b)
        CHECK(off(project_onto(C, B), gr2(inner(mC, 2, mB, 2) * inverse(mB))) < 2.0e-15);

        // the reflection along u, and of a bivector, against x - 2 (x . u) u / u^2
        vec3d const u{0.4, -0.3, 1.2}; // the mirror's normal, not of unit length
        bivec3d const U = dual(u);     // the mirror plane
        mvec3d const mu(u);
        value_t const uu = value_t(dot(u, u));
        vec3d const x_mirror = a - (value_t(2.0) * value_t(dot(a, u)) / uu) * u;
        vec3d const b_mirror = b - (value_t(2.0) * value_t(dot(b, u)) / uu) * u;
        vec3d const book_x = gr1(-(mu * ma * inverse(mu)));
        CHECK(off(book_x, x_mirror) < 2.0e-15);
        CHECK(off(reflect_on(a, u), book_x) < 2.0e-15);
        CHECK(off(reflect_on(a, U), book_x) < 2.0e-15);
        bivec3d const book_A = gr2(mu * mvec3d(wdg(a, b)) * inverse(mu));
        CHECK(off(book_A, wdg(x_mirror, b_mirror)) < 2.0e-15); // the outermorphism
        CHECK(off(reflect_on(wdg(a, b), U), book_A) < 2.0e-15);

        // FALSIFICATION: reflect_on_vec(x, u) = u x u^-1 is the reflection in the line
        // u, the negative; and the plane's projection written with the library's dot,
        // which carries the reverse, dot(C, B) inv(B), comes out negated
        CHECK(value_t(nrm(reflect_on_vec(a, u) + book_x)) < 1.0e-14);
        CHECK(value_t(nrm(reflect_on_vec(a, u) - book_x)) > 0.5);
        CHECK(value_t(nrm(value_t(dot(C, B)) * inv(B) - project_onto(C, B))) > 0.1);
    }

    TEST_CASE("ega3d: Hestenes & Sobczyk's identities (1-1.20)-(1-1.69) hold in the "
              "library's translation")
    {
        // Hestenes & Sobczyk's section 1-1 ties their inner product, the outer product,
        // the commutator product A x B = (AB - BA)/2 and the geometric product together
        // by the identities (1-1.20)-(1-1.69). Translated, each holds on random vectors,
        // bivectors and trivectors: their inner product A_r . B_s = <A_r B_s>_{|r-s|} is
        // (B >> rev(A)) for r <= s and (rev(B) << A) for r >= s, so a vector into a
        // blade, a . A, is (A >> a) (the reverse of a vector is itself), the reverse
        // bringing the sign (-1)^(r(r-1)/2), -1 at grades 2 and 3; A x B is cmt. The
        // generated cross-checks compare each typed product with the full multivector's;
        // these identities relate the products to EACH OTHER, so a sign error made
        // consistently in a contraction table, which the cross-checks cannot see, fails
        // here. A row's error is the coefficient norm of the difference of its two
        // sides, relative to the product of its operands' sizes, every identity being
        // multilinear in them (the inverse relative to its own size). Measured over 200
        // draws, the largest of all rows: 3.1e-16, without fused multiply-add 3.5e-16.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        xcheck::rng rnd(11);
        auto vec = [&rnd] { return vec3d{rnd(), rnd(), rnd()}; };
        auto bivec = [&rnd] { return bivec3d{rnd(), rnd(), rnd()}; };
        auto size = [](auto const& X) {
            return std::sqrt(value_t(hd::ga::detail::coeff_sq(mvec3d(X))));
        };
        std::vector<std::pair<std::string, value_t>> rows; // a row, its largest error
        auto note = [&rows, &size](std::string const& id, auto const& lhs,
                                   auto const& rhs, value_t scale) {
            value_t const err = size(mvec3d(lhs) - mvec3d(rhs)) / scale;
            for (auto& [name, worst] : rows) {
                if (name == id) {
                    worst = std::max(worst, err);
                    return;
                }
            }
            rows.emplace_back(id, err);
        };
        value_t falsified = 0.0;
        for (int draw = 0; draw < 200; ++draw) {
            vec3d const a = vec(), b = vec(), c = vec(), d = vec();
            bivec3d const B = bivec(), C = bivec();
            pscalar3d const T = wdg(wdg(b, c), d);
            value_t const sa = size(a), sb = size(b), sc = size(c), sd = size(d);
            value_t const sB = size(B), sC = size(C), sT = sb * sc * sd;

            // (1-1.20d) <A_r B_s C_t>_q = (-1)^eps <C_t B_s A_r>_q; r, s, t = 1, 2, 1:
            // minus at q = 0, plus at q = 2
            note("(1-1.20d) q = 0", gr0(a * B * c), -gr0(c * B * a), sa * sB * sc);
            note("(1-1.20d) q = 2", gr2(a * B * c), gr2(c * B * a), sa * sB * sc);
            // (1-1.23a) A_r . B_s = (-1)^(r(s-1)) B_s . A_r for r <= s
            note("(1-1.23a) r, s = 1, 2", (B >> a), -(a << B), sa * sB);
            note("(1-1.23a) r, s = 1, 3", (T >> a), (a << T), sa * sT);
            note("(1-1.23a) r, s = 2, 3", (T >> rev(B)), (rev(B) << T), sB * sT);
            // (1-1.25b) A_r . (B_s . C_t) = (A_r ^ B_s) . C_t for r + s <= t
            note("(1-1.25b)", ((T >> b) >> a), (T >> rev(wdg(a, b))), sa * sb * sT);
            // (1-1.25c) A_r . (B_s . C_t) = (A_r . B_s) . C_t for r + t <= s
            note("(1-1.25c)", dot(a, (c << B)), dot((B >> a), c), sa * sB * sc);
            // (1-1.27a) a . A_r = (a A_r - (-1)^r A_r a) / 2
            note("(1-1.27a) r = 2", (B >> a), gr1(value_t(0.5) * (a * B - B * a)),
                 sa * sB);
            note("(1-1.27a) r = 3", (T >> a), value_t(0.5) * (a * T + T * a), sa * sT);
            // (1-1.38) a . (b ^ c ^ d) = a . b c ^ d - a . c b ^ d + a . d b ^ c
            note("(1-1.38) r = 3", (T >> a),
                 value_t(dot(a, b)) * wdg(c, d) - value_t(dot(a, c)) * wdg(b, d) +
                     value_t(dot(a, d)) * wdg(b, c),
                 sa * sT);
            // (1-1.39) a . (b ^ c) = a . b c - a . c b
            note("(1-1.39)", (wdg(b, c) >> a),
                 value_t(dot(a, b)) * c - value_t(dot(a, c)) * b, sa * sb * sc);
            // (1-1.41a) a . (A_r B) = (a . A_r) B + (-1)^r A_r (a . B), for r = 2 and B
            // = c a vector: A_r c has grades 1 and 3, compared grade by grade
            note("(1-1.41a) grade 0", dot(a, gr1(B * c)), gr0((B >> a) * c),
                 sa * sB * sc);
            note("(1-1.41a) grade 2", (gr3(B * c) >> a),
                 gr2((B >> a) * c) + value_t(dot(a, c)) * B, sa * sB * sc);
            // (1-1.42) a . (A_r ^ B_s) = (a . A_r) ^ B_s + (-1)^r A_r ^ (a . B_s)
            note("(1-1.42) r, s = 1, 2", (wdg(b, B) >> a),
                 value_t(dot(a, b)) * B - wdg(b, (B >> a)), sa * sb * sB);
            // (1-1.45b), (1-1.48): the scalar product B * C = <B C> = B . C for equal
            // grades, and A * B = A^dagger * B^dagger
            note("(1-1.45b)", gr0(B * C), (C >> rev(B)), sB * sC);
            note("(1-1.48)", gr0(B * C), gr0(rev(B) * rev(C)), sB * sC);
            // (1-1.54) A_r^-1 = A_r^dagger / |A_r|^2 (Euclidean: |A|^2 is nrm_sq)
            note("(1-1.54)", inv(B), rev(B) / value_t(nrm_sq(B)), value_t(1.0) / sB);
            // (1-1.58) a x A = a . A_+ + a ^ A_-: a x b = a ^ b, a x B = a . B, and
            // a x T = a ^ T = 0 (the pseudoscalar is central in odd dimension)
            note("(1-1.58) a x b", cmt(a, b), wdg(a, b), sa * sb);
            note("(1-1.58) a x B", cmt(a, B), (B >> a), sa * sB);
            note("(1-1.58) a x T", cmt(a, T), mvec3d{}, sa * sT);
            // (1-1.60a) (b ^ a) x A = b . (a ^ A) - a . (b ^ A), A = c
            note("(1-1.60a)", cmt(wdg(b, a), c), (wdg(a, c) >> b) - (wdg(b, c) >> a),
                 sa * sb * sc);
            // (1-1.61) the Jacobi identity a . (b ^ c) + b . (c ^ a) + c . (a ^ b) = 0
            note("(1-1.61)", (wdg(b, c) >> a) + (wdg(c, a) >> b) + (wdg(a, b) >> c),
                 mvec3d{}, sa * sb * sc);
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

            // the library's own left contraction (a << A) for a . A in (1-1.39)
            falsified = std::max(
                falsified, size(mvec3d(a << wdg(b, c)) -
                                mvec3d(value_t(dot(a, b)) * c - value_t(dot(a, c)) * b)) /
                               (sa * sb * sc));
        }
        CHECK(rows.size() == 25);
        for (auto const& [id, worst] : rows) {
            INFO(id);
            CHECK(worst < 4.0e-15);
        }

        // FALSIFICATION: a . A read as the library's (a << A), the most common sign
        // slip, fails (1-1.39) by up to twice its size (measured 2.0)
        CHECK(falsified > 0.5);
    }

    TEST_CASE("ega3d: the Baker-Campbell-Hausdorff series to third order ties exp, log "
              "and cmt -- Doran & Lasenby (11.75)")
    {
        // Doran & Lasenby's (11.75), for bivectors A and B,
        //
        //     log(exp(A) exp(B)) = A + B + A x B + 1/3 (A x (A x B) + B x (B x A))
        //                          + O(s^4)
        //
        // with their commutator product A x B = (AB - BA)/2, the library's cmt; written
        // with the full commutator [A, B] = AB - BA the coefficients are 1/2 and 1/12,
        // the form of the Lie-group texts. With A = s A0 and B = s B0 the remainder is
        // of fourth order, so it falls 16x per halving of s: a gate on the ORDER, which
        // ties exp, log and cmt together without a tolerance. The series with 1/2 cmt
        // in its second-order term falls only 4x, without its third-order term 8x.
        // Measured over s = 0.1, 0.05, 0.025, with and without fused multiply-add: the
        // series 16.12 and 16.03 (its remainder 2.2e-8 at s = 0.025, far above
        // rounding), with 1/2 cmt 4.00 and 4.00, without the third order 8.02 and 8.00.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        bivec3d const A0{0.3, -0.7, 0.5};
        bivec3d const B0{-0.4, 0.2, 0.9};
        // the remainder of the series with the coefficients k2 and k3 at the scale s
        auto remainder = [&](value_t s, value_t k2, value_t k3) {
            bivec3d const A = s * A0, B = s * B0;
            bivec3d const series =
                A + B + k2 * cmt(A, B) + k3 * (cmt(A, cmt(A, B)) + cmt(B, cmt(B, A)));
            return value_t(nrm(log(exp(A) * exp(B)) - series));
        };
        // the factors by which it falls over the two halvings 0.1 -> 0.05 -> 0.025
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
