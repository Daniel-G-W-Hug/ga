// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// projective incidence theorems in the plane model G(3,0,0) from the literature
// (Doran & Lasenby; Hestenes & Ziegler), pinned on the library
//
// Residuals are relative to the product of the operands' sizes; "measured" gives the
// largest over the configurations, with / without fused multiply-add contraction.
/////////////////////////////////////////////////////////////////////////////////////////

#include <array>
#include <cmath>
#include <cstdint>

namespace ega_literature {

// generic points: a portable generator of coordinates in [-1, 1) (the std distributions
// differ between standard libraries, and with them the points)
struct coordinates {
    std::uint64_t state;
    value_t next()
    {
        state = state * 6364136223846793005u + 1442695040888963407u;
        return value_t(double(state >> 11) * 0x1.0p-52 - 1.0);
    }
    vec3d point() { return vec3d{next(), next(), next()}; }
};

// the bracket [a b c] = (a ^ b ^ c) I^-1, the coefficient of the trivector
inline value_t bracket(vec3d const& a, vec3d const& b, vec3d const& c)
{
    return value_t(wdg(wdg(a, b), c));
}

// <X Y Z> of three bivectors, the scalar part of their geometric product
inline value_t scalar_part(bivec3d const& X, bivec3d const& Y, bivec3d const& Z)
{
    return value_t(gr0(mvec3d(X) * mvec3d(Y) * mvec3d(Z)));
}

// the size of an element: the root of its squared coefficients
template <typename T> value_t size_of(T const& x)
{
    return std::sqrt(value_t(hd::ga::detail::coeff_sq(x)));
}

template <typename T> value_t dist(T const& x, T const& y) { return size_of(T(x - y)); }

inline value_t dist(value_t x, value_t y) { return std::abs(x - y); }

// a 3x3 matrix with generic entries and its action on a vector
using matrix3 = std::array<std::array<value_t, 3>, 3>;

inline matrix3 generic_matrix(coordinates& g)
{
    matrix3 f{};
    for (auto& row : f)
        for (auto& x : row)
            x = g.next();
    return f;
}

inline vec3d lin_map(matrix3 const& f, vec3d const& v)
{
    return vec3d{f[0][0] * v.x + f[0][1] * v.y + f[0][2] * v.z,
                 f[1][0] * v.x + f[1][1] * v.y + f[1][2] * v.z,
                 f[2][0] * v.x + f[2][1] * v.y + f[2][2] * v.z};
}

} // namespace ega_literature

TEST_SUITE("EGA literature: projective incidence")
{

    TEST_CASE("ega3d: the meet of two lines and the concurrence of three -- Doran & "
              "Lasenby (10.15), (10.20)")
    {
        // Doran & Lasenby, Geometric Algebra for Physicists, section 10.1, model the
        // projective plane in G(3,0,0): a point is a vector, a line the bivector of two
        // points, and the meet of two lines is
        //
        //     A v B = I (A x B) = A . (I B) = (I A) . B = -I ((I A) ^ (I B))      (10.15)
        //
        // with x the commutator product and . Hestenes' inner product. All four forms
        // are the library's rwdg(A, B), factor +1; Hestenes & Ziegler, "Projective
        // Geometry with Clifford Algebra" (3.6), dualise with I^-1 = -I and get
        // -rwdg(A, B). The metric-free bracket expansion is
        //
        //     rwdg(a ^ a', b ^ b') = [a a' b'] b - [a a' b] b'
        //
        // Three lines concur iff <A B C> = 0 (10.20), and <A B C> = rwdg(rwdg(A, B), C)
        // exactly. Six configurations; measured: the four forms 4.8e-17 / 0, the
        // expansion 2.0e-16 / 2.0e-16, the meet on both lines 4.9e-17 / 6.4e-17,
        // (10.20) 7.9e-17 / 0, three concurrent lines 3.3e-17 / 1.1e-16.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ega_literature;
        coordinates g{2026122201u};
        mvec3d const I = I_3d_mv;
        for (int k = 0; k < 6; ++k) {
            CAPTURE(k);
            vec3d const a = g.point(), a2 = g.point(), b = g.point(), b2 = g.point();
            bivec3d const A = wdg(a, a2), B = wdg(b, b2);
            value_t const sc = size_of(A) * size_of(B);
            vec3d const m = rwdg(A, B);
            mvec3d const IA = I * mvec3d(A), IB = I * mvec3d(B);
            vec3d const f1 = gr1(I * mvec3d(cmt(A, B)));
            vec3d const f2 = gr1(mvec3d(A) * IB); // A . (I B), grade |2 - 1|
            vec3d const f3 = gr1(IA * mvec3d(B)); // (I A) . B
            vec3d const f4 = -gr1(I * mvec3d(wdg(gr1(IA), gr1(IB))));
            for (vec3d const& f : {f1, f2, f3, f4}) {
                CHECK(dist(f, m) / sc < 1.0e-15);
            }
            vec3d const ex = bracket(a, a2, b2) * b - bracket(a, a2, b) * b2;
            CHECK(dist(ex, m) / sc < 5.0e-15);
            // the meet lies on both lines
            CHECK(std::abs(bracket(a, a2, m)) / (size_of(A) * nrm(m)) < 1.0e-15);
            CHECK(std::abs(bracket(b, b2, m)) / (size_of(B) * nrm(m)) < 1.0e-15);
            // (10.20): <A B C> for a generic third line, and for one through the meet
            vec3d const c = g.point(), c2 = g.point();
            bivec3d const C = wdg(c, c2);
            CHECK(dist(scalar_part(A, B, C), value_t(rwdg(rwdg(A, B), C))) /
                      (sc * size_of(C)) <
                  1.0e-15);
            bivec3d const Cm = wdg(m, g.point());
            CHECK(std::abs(scalar_part(A, B, Cm)) / (sc * size_of(Cm)) < 2.0e-15);
            // FALSIFICATION: Hestenes & Ziegler's dualisation, I^-1 in the place of I,
            // gives the opposite point; it misses by twice the meet (measured at least
            // 1.36)
            vec3d const hz = gr1(mvec3d(cmt(A, B)) * inv(I));
            CHECK(dist(hz, m) / sc > 1.0e-2);
        }
    }

    TEST_CASE("ega3d: Desargues' identity as printed -- Doran & Lasenby (10.25), (10.26)")
    {
        // Two triangles a b c and a' b' c' with sides A = b ^ c, B = c ^ a, C = a ^ b
        // (and A', B', C'), joins P = a ^ a', Q = b ^ b', R = c ^ c' and points
        // p = (A x A') I, q = (B x B') I, r = (C x C') I. Doran & Lasenby prove
        // Desargues' theorem by the identity
        //
        //     <(a^b^c)(a'^b'^c')> <P Q R> = <(A x A')(B x B')(C x C')>       (10.26)
        //
        // with p ^ q ^ r = -I <(A x A')(B x B')(C x C')> (10.25); the left side vanishes
        // iff P, Q, R concur, the right side iff p, q, r are collinear. It holds as
        // printed. In the library's terms p = rwdg(A, A') and
        //
        //     [p q r] = [a b c] [a' b' c'] rwdg(rwdg(P, Q), R)
        //
        // Hestenes & Ziegler print the identity with the wrong power of JJ':
        // [p q r] = (JJ')^2 <P Q R> ((4.14); also Hestenes, "Universal Geometric
        // Algebra" (23)); with their meet p = -rwdg(A, A') the correct statement is
        // [p q r] = JJ' <P Q R>, JJ' = <(a^b^c)(a'^b'^c')>. Four generic pairs of
        // triangles and four in perspective from a point; measured: (10.26) 5.8e-16 /
        // 8.4e-16, (10.25) 3.7e-17 / 0, the library form 1.5e-16 / 1.6e-16, both sides
        // for triangles in perspective 2.0e-16 / 7.1e-16.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ega_literature;
        coordinates g{2026122202u};
        mvec3d const I = I_3d_mv;
        for (int k = 0; k < 8; ++k) {
            CAPTURE(k);
            bool const perspective = (k % 2 == 1);
            vec3d const a = g.point(), b = g.point(), c = g.point();
            vec3d a2 = g.point(), b2 = g.point(), c2 = g.point();
            if (perspective) { // a', b', c' on the joins of a, b, c with one point o
                vec3d const o = g.point();
                a2 = 0.7 * a + 1.3 * o;
                b2 = -0.4 * b + 0.9 * o;
                c2 = 2.1 * c - 0.5 * o;
            }
            bivec3d const A = wdg(b, c), B = wdg(c, a), C = wdg(a, b);
            bivec3d const A2 = wdg(b2, c2), B2 = wdg(c2, a2), C2 = wdg(a2, b2);
            bivec3d const P = wdg(a, a2), Q = wdg(b, b2), R = wdg(c, c2);
            value_t const JJ2 =
                value_t(gr0(mvec3d(wdg(wdg(a, b), c)) * mvec3d(wdg(wdg(a2, b2), c2))));
            value_t const sc_PQR = size_of(P) * size_of(Q) * size_of(R);
            value_t const lhs = JJ2 * scalar_part(P, Q, R);
            value_t const rhs = scalar_part(cmt(A, A2), cmt(B, B2), cmt(C, C2));
            vec3d const p = rwdg(A, A2), q = rwdg(B, B2), r = rwdg(C, C2);
            value_t const sc_pqr = nrm(p) * nrm(q) * nrm(r);
            value_t const pqr = bracket(p, q, r);
            if (!perspective) {
                CHECK(dist(lhs, rhs) / (std::abs(JJ2) * sc_PQR) < 1.0e-14);
                // (10.25), with p = (A x A') I
                value_t const pqr_dl =
                    bracket(gr1(mvec3d(cmt(A, A2)) * I), gr1(mvec3d(cmt(B, B2)) * I),
                            gr1(mvec3d(cmt(C, C2)) * I));
                CHECK(dist(pqr_dl, -rhs) / sc_pqr < 1.0e-15);
                value_t const lib =
                    bracket(a, b, c) * bracket(a2, b2, c2) * value_t(rwdg(rwdg(P, Q), R));
                CHECK(dist(pqr, lib) / sc_pqr < 4.0e-15);
                // FALSIFICATION 1: Hestenes & Ziegler (4.14) as printed, with their
                // meet -rwdg: it misses by the factor JJ' (measured at least 5.0e-2)
                value_t const pqr_hz = bracket(-p, -q, -r);
                CHECK(dist(JJ2 * JJ2 * scalar_part(P, Q, R), pqr_hz) / sc_pqr > 1.0e-3);
                // FALSIFICATION 2: B' x B in the place of B x B' flips the right side
                // (measured at least 0.16)
                value_t const swapped = scalar_part(cmt(A, A2), cmt(B2, B), cmt(C, C2));
                CHECK(dist(lhs, swapped) / (std::abs(JJ2) * sc_PQR) > 1.0e-3);
            }
            else { // Desargues' theorem: both sides vanish
                CHECK(std::abs(scalar_part(P, Q, R)) / sc_PQR < 1.0e-14);
                CHECK(std::abs(pqr) / sc_pqr < 1.0e-14);
            }
        }
    }

    TEST_CASE("ega3d: Pappus' identity holds for any six points -- Hestenes & Ziegler "
              "(4.15)")
    {
        // Hestenes & Ziegler (4.15): for ANY six points
        //
        //     <(a^a')(b^b')(c^c')> + <(a^b')(b^c')(c^a')> + <(a^c')(b^a')(c^b')> = 0
        //
        // and each term vanishes iff its three lines concur (Doran & Lasenby (10.20)),
        // so if two of the three sets of lines concur, the third does: Pappus' theorem
        // in the form they state it. The terms are not individually small. Six generic
        // configurations, the sum relative to the sum of the terms' sizes; measured
        // 8.5e-17 / 2.9e-16. Four constructed configurations, the third set's product
        // relative to its lines' sizes; measured 7.2e-17 / 2.4e-16.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ega_literature;
        coordinates g{2026122203u};
        for (int k = 0; k < 6; ++k) {
            CAPTURE(k);
            vec3d const a = g.point(), b = g.point(), c = g.point(), a2 = g.point(),
                        b2 = g.point(), c2 = g.point();
            value_t const w1 = scalar_part(wdg(a, a2), wdg(b, b2), wdg(c, c2));
            value_t const w2 = scalar_part(wdg(a, b2), wdg(b, c2), wdg(c, a2));
            value_t const w3 = scalar_part(wdg(a, c2), wdg(b, a2), wdg(c, b2));
            value_t const sc = std::abs(w1) + std::abs(w2) + std::abs(w3);
            CHECK(std::abs(w1 + w2 + w3) / sc < 5.0e-15);
            // FALSIFICATION 1: one term's sign flipped (measured at least 3.3e-2)
            CHECK(std::abs(w1 + w2 - w3) / sc > 1.0e-3);
        }
        // the theorem: the lines a^a', b^b', c^c' concur in o1 and a^b', b^c', c^a' in
        // o2 by construction; then a^c', b^a', c^b' concur
        for (int k = 0; k < 4; ++k) {
            CAPTURE(k);
            vec3d const a = g.point(), b = g.point(), c = g.point(), o1 = g.point();
            vec3d const a2 = a + 0.8 * o1;                 // on a ^ o1
            vec3d const o2 = c - 1.3 * a2;                 // on c ^ a'
            vec3d const b2 = rwdg(wdg(b, o1), wdg(a, o2)); // on b ^ o1 and a ^ o2
            vec3d const c2 = rwdg(wdg(c, o1), wdg(b, o2)); // on c ^ o1 and b ^ o2
            bivec3d const X = wdg(a, c2), Y = wdg(b, a2), Z = wdg(c, b2);
            CHECK(std::abs(scalar_part(X, Y, Z)) /
                      (size_of(X) * size_of(Y) * size_of(Z)) <
                  5.0e-15);
            // FALSIFICATION 2: c' moved along c ^ o1, off the line b ^ o2: the first set
            // still concurs, the second does not, and neither does the third (measured
            // at least 1.5e-3)
            bivec3d const Xf = wdg(a, c2 + 0.3 * o1);
            CHECK(std::abs(scalar_part(Xf, Y, Z)) /
                      (size_of(Xf) * size_of(Y) * size_of(Z)) >
                  1.0e-4);
        }
    }

    TEST_CASE("ega3d: Pascal's line and the conic through five points -- Hestenes & "
              "Ziegler (4.20), (4.21)")
    {
        // A point c lies on the conic through a, b, a', b', c' iff
        //
        //     [abc][ab'c'][a'bc'][a'b'c] - [a'b'c'][ab'c][a'bc][abc'] = 0       (4.20)
        //
        // and Pascal's theorem (4.21) says the meets of opposite sides of the hexagon,
        //
        //     x = (b'^c) v (a'^a),  y = (a^c') v (b'^b),  z = (a'^b) v (c'^c),
        //
        // are collinear. Hestenes & Ziegler call the two "equivalent"; with the
        // library's meet rwdg, [x y z] EQUALS the polynomial (4.20) for any six points.
        // The conic is the unit circle x^2 + y^2 = z^2 carried by a generic linear map,
        // each point with its own weight. Measured: the identity relative to |x| |y| |z|
        // 4.6e-16 / 3.7e-16 (six configurations); on the conic (four hexagons), (4.20)
        // relative to its terms' sizes 2.3e-16 / 4.5e-16, [x y z] 9.5e-17 / 1.5e-16.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ega_literature;
        coordinates g{2026122204u};
        auto const conic = [](vec3d const& a, vec3d const& b, vec3d const& c,
                              vec3d const& a2, vec3d const& b2, vec3d const& c2) {
            return std::array<value_t, 2>{bracket(a, b, c) * bracket(a, b2, c2) *
                                              bracket(a2, b, c2) * bracket(a2, b2, c),
                                          bracket(a2, b2, c2) * bracket(a, b2, c) *
                                              bracket(a2, b, c) * bracket(a, b, c2)};
        };
        auto const pascal_line = [](vec3d const& a, vec3d const& b, vec3d const& c,
                                    vec3d const& a2, vec3d const& b2, vec3d const& c2) {
            vec3d const x = rwdg(wdg(b2, c), wdg(a2, a));
            vec3d const y = rwdg(wdg(a, c2), wdg(b2, b));
            vec3d const z = rwdg(wdg(a2, b), wdg(c2, c));
            return std::array<value_t, 2>{bracket(x, y, z), nrm(x) * nrm(y) * nrm(z)};
        };
        for (int k = 0; k < 6; ++k) { // the identity, for six generic points
            CAPTURE(k);
            vec3d const a = g.point(), b = g.point(), c = g.point(), a2 = g.point(),
                        b2 = g.point(), c2 = g.point();
            auto const [u1, u2] = conic(a, b, c, a2, b2, c2);
            auto const [xyz, sc] = pascal_line(a, b, c, a2, b2, c2);
            CHECK(dist(xyz, u1 - u2) / sc < 1.0e-14);
        }
        matrix3 const f = generic_matrix(g);
        auto const on = [&f](value_t t, value_t w) {
            return w * lin_map(f, vec3d{std::cos(t), std::sin(t), 1.0});
        };
        for (int k = 0; k < 4; ++k) {
            CAPTURE(k);
            value_t const t0 = 0.4 * value_t(k);
            vec3d const a = on(t0 + 0.1, 1.3), b = on(t0 + 1.0, -0.7),
                        c = on(t0 + 5.2, 1.7), a2 = on(t0 + 2.2, 0.9),
                        b2 = on(t0 + 3.0, -1.2), c2 = on(t0 + 4.1, 0.6);
            auto const [u1, u2] = conic(a, b, c, a2, b2, c2);
            CHECK(dist(u1, u2) / (std::abs(u1) + std::abs(u2)) < 1.0e-14);
            auto const [xyz, sc] = pascal_line(a, b, c, a2, b2, c2);
            CHECK(std::abs(xyz) / sc < 5.0e-15);
            // FALSIFICATION: c moved off the conic; Pascal's points are not collinear
            // (measured at least 4.3e-3)
            auto const [xyz_off, sc_off] = pascal_line(a, b, c + 0.2 * a, a2, b2, c2);
            CHECK(std::abs(xyz_off) / sc_off > 1.0e-4);
        }
    }

    TEST_CASE("ega3d: the meet under a linear map scales with det f -- Hestenes, "
              "Universal Geometric Algebra (33a); Doran & Lasenby (10.18)")
    {
        // A linear map f of the vectors extends to every grade by its outermorphism,
        // f(a ^ b) = f(a) ^ f(b), and f(I) = det(f) I (UGA (28)). The meet obeys
        //
        //     f(A) v f(B) = det(f) f(A v B)                                     (33a)
        //
        // (Doran & Lasenby (10.18)), with the determinant to the FIRST power. It holds
        // for the library's rwdg, which knows nothing of f. det(f) is read off the
        // library as f(e1) ^ f(e2) ^ f(e3) and checked against the cofactor expansion.
        // Four generic maps; measured: det(f) 1.5e-15 / 2.4e-15 relative to itself,
        // [f(a) f(a') f(b)] = det(f) [a a' b] 1.7e-16 / 1.1e-16, (33a) 8.9e-16 / 6.5e-16.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ega_literature;
        coordinates g{2026122205u};
        for (int k = 0; k < 4; ++k) {
            CAPTURE(k);
            matrix3 const f = generic_matrix(g);
            value_t const det =
                bracket(lin_map(f, e1_3d), lin_map(f, e2_3d), lin_map(f, e3_3d));
            value_t const cof = f[0][0] * (f[1][1] * f[2][2] - f[1][2] * f[2][1]) -
                                f[0][1] * (f[1][0] * f[2][2] - f[1][2] * f[2][0]) +
                                f[0][2] * (f[1][0] * f[2][1] - f[1][1] * f[2][0]);
            CHECK(dist(det, cof) / std::abs(cof) < 5.0e-14);
            vec3d const a = g.point(), a2 = g.point(), b = g.point(), b2 = g.point();
            vec3d const ma = lin_map(f, a), ma2 = lin_map(f, a2), mb = lin_map(f, b),
                        mb2 = lin_map(f, b2);
            CHECK(dist(bracket(ma, ma2, mb), det * bracket(a, a2, b)) /
                      (nrm(ma) * nrm(ma2) * nrm(mb)) <
                  5.0e-15);
            bivec3d const mA = wdg(ma, ma2), mB = wdg(mb, mb2);
            vec3d const lhs = rwdg(mA, mB);
            vec3d const rhs = det * lin_map(f, rwdg(wdg(a, a2), wdg(b, b2)));
            value_t const sc = size_of(mA) * size_of(mB);
            CHECK(dist(lhs, rhs) / sc < 2.0e-14);
            // FALSIFICATION: the determinant squared misses by |det - 1| |lhs|
            // (measured at least 0.11)
            CHECK(dist(lhs, vec3d(det * rhs)) / sc > 1.0e-3);
        }
    }

} // TEST_SUITE("EGA literature: projective incidence")
