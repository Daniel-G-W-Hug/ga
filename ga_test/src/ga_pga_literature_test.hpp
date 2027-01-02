// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// projective incidence theorems from the literature (Doran & Lasenby; Hestenes &
// Ziegler), pinned on the library's regressive products; and the unit motor of pga3dp in
// classical notation, the unit dual quaternion
//
// Residuals are relative to the product of the operands' sizes; "measured" gives the
// largest over the configurations, with / without fused multiply-add contraction.
/////////////////////////////////////////////////////////////////////////////////////////

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

#include "doctest/doctest.h"

#include "ga/ga_pga.hpp"
#include "ga_test_tolerance.hpp" // value_t_is_double

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::pga; // use specific operations of PGA (Projective GA)

namespace pga_literature {

// generic points: a portable generator of coordinates in [-1, 1) (the std distributions
// differ between standard libraries, and with them the points); the weights lie in
// [0.5, 1.5)
struct coordinates {
    std::uint64_t state;
    value_t next()
    {
        state = state * 6364136223846793005u + 1442695040888963407u;
        return value_t(double(state >> 11) * 0x1.0p-52 - 1.0);
    }
    vec2dp point2dp() { return vec2dp{next(), next(), value_t(1.0 + 0.5 * next())}; }
    vec3dp point3dp()
    {
        return vec3dp{next(), next(), next(), value_t(1.0 + 0.5 * next())};
    }
};

// the brackets: the coefficient of the pseudoscalar of a ^ b ^ c (pga2dp) and of
// a ^ b ^ c ^ d (pga3dp)
inline value_t bracket(vec2dp const& a, vec2dp const& b, vec2dp const& c)
{
    return value_t(wdg(wdg(a, b), c));
}

inline value_t bracket(vec3dp const& a, vec3dp const& b, vec3dp const& c, vec3dp const& d)
{
    return value_t(wdg(wdg(wdg(a, b), c), d));
}

// the size of an element: the root of its squared coefficients
template <typename T> value_t size_of(T const& x)
{
    return std::sqrt(value_t(hd::ga::detail::coeff_sq(x)));
}

template <typename T> value_t dist(T const& x, T const& y) { return size_of(T(x - y)); }

inline value_t dist(value_t x, value_t y) { return std::abs(x - y); }

// N x N matrices with generic entries and their action on a homogeneous vector
template <size_t N> using matrix = std::array<std::array<value_t, N>, N>;

template <size_t N> matrix<N> generic_matrix(coordinates& g)
{
    matrix<N> f{};
    for (auto& row : f)
        for (auto& x : row)
            x = g.next();
    return f;
}

inline vec2dp lin_map(matrix<3> const& f, vec2dp const& v)
{
    return vec2dp{f[0][0] * v.x + f[0][1] * v.y + f[0][2] * v.z,
                  f[1][0] * v.x + f[1][1] * v.y + f[1][2] * v.z,
                  f[2][0] * v.x + f[2][1] * v.y + f[2][2] * v.z};
}

inline vec3dp lin_map(matrix<4> const& f, vec3dp const& v)
{
    return vec3dp{f[0][0] * v.x + f[0][1] * v.y + f[0][2] * v.z + f[0][3] * v.w,
                  f[1][0] * v.x + f[1][1] * v.y + f[1][2] * v.z + f[1][3] * v.w,
                  f[2][0] * v.x + f[2][1] * v.y + f[2][2] * v.z + f[2][3] * v.w,
                  f[3][0] * v.x + f[3][1] * v.y + f[3][2] * v.z + f[3][3] * v.w};
}

// determinants by cofactor expansion along the first row, independent of the algebra
inline value_t cofactor_det(matrix<3> const& f)
{
    return f[0][0] * (f[1][1] * f[2][2] - f[1][2] * f[2][1]) -
           f[0][1] * (f[1][0] * f[2][2] - f[1][2] * f[2][0]) +
           f[0][2] * (f[1][0] * f[2][1] - f[1][1] * f[2][0]);
}

inline value_t cofactor_det(matrix<4> const& f)
{
    value_t det = 0.0;
    for (size_t j = 0; j < 4; ++j) {
        matrix<3> sub{};
        for (size_t r = 1; r < 4; ++r)
            for (size_t c = 0, cc = 0; c < 4; ++c)
                if (c != j) sub[r - 1][cc++] = f[r][c];
        det += (j % 2 == 0 ? 1.0 : -1.0) * f[0][j] * cofactor_det(sub);
    }
    return det;
}

} // namespace pga_literature

TEST_SUITE("PGA literature: projective incidence")
{

    TEST_CASE("pga2dp: the meet of two lines and Desargues' identity -- Doran & Lasenby "
              "(10.20), (10.26)")
    {
        // The incidence algebra of the projective plane is metric-free, so Doran &
        // Lasenby's results of section 10.1 (Geometric Algebra for Physicists), stated
        // in G(3,0,0), carry over to pga2dp with the join wdg and the meet rwdg. The
        // meet of two lines has the bracket expansion
        //
        //     rwdg(a ^ a', b ^ b') = [a a' b'] b - [a a' b] b'
        //
        // the same as in ega3d. Three lines concur iff rwdg(rwdg(A, B), C) = 0 (the
        // library form of (10.20)), and Desargues' identity (10.26) reads, with
        // A = b ^ c, ..., P = a ^ a', ... and p = rwdg(A, A'), ...,
        //
        //     [p q r] = [a b c] [a' b' c'] rwdg(rwdg(P, Q), R)
        //
        // Hestenes & Ziegler's (4.14), [p q r] = (JJ')^2 <P Q R> with their meet -rwdg
        // and JJ' = -[a b c][a' b' c'], has the wrong power of JJ'. Eight pairs of
        // triangles, every other one in perspective from a point; measured: the
        // expansion 2.5e-16 / 2.0e-16, the meet on both lines 5.4e-17 / 1.2e-16, three
        // concurrent lines 2.3e-16 / 9.9e-17, Desargues' identity 1.0e-16 / 2.0e-16,
        // both sides for triangles in perspective 8.1e-17 / 6.0e-17.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace pga_literature;
        coordinates g{2026122211u};
        for (int k = 0; k < 8; ++k) {
            CAPTURE(k);
            bool const perspective = (k % 2 == 1);
            vec2dp const a = g.point2dp(), b = g.point2dp(), c = g.point2dp();
            vec2dp a2 = g.point2dp(), b2 = g.point2dp(), c2 = g.point2dp();
            // the meet of a ^ a' and b ^ b', on both lines
            {
                bivec2dp const L1 = wdg(a, a2), L2 = wdg(b, b2);
                vec2dp const m = rwdg(L1, L2);
                value_t const sc = size_of(L1) * size_of(L2);
                vec2dp const ex = bracket(a, a2, b2) * b - bracket(a, a2, b) * b2;
                CHECK(dist(ex, m) / sc < 5.0e-15);
                CHECK(std::abs(bracket(a, a2, m)) / (size_of(L1) * size_of(m)) < 2.0e-15);
                CHECK(std::abs(bracket(b, b2, m)) / (size_of(L2) * size_of(m)) < 2.0e-15);
                bivec2dp const L3 = wdg(m, c);
                CHECK(std::abs(value_t(rwdg(rwdg(L1, L2), L3))) / (sc * size_of(L3)) <
                      5.0e-15);
            }
            if (perspective) { // a', b', c' on the joins of a, b, c with one point o
                vec2dp const o = g.point2dp();
                a2 = 0.7 * a + 1.3 * o;
                b2 = -0.4 * b + 0.9 * o;
                c2 = 2.1 * c - 0.5 * o;
            }
            bivec2dp const A = wdg(b, c), B = wdg(c, a), C = wdg(a, b);
            bivec2dp const A2 = wdg(b2, c2), B2 = wdg(c2, a2), C2 = wdg(a2, b2);
            bivec2dp const P = wdg(a, a2), Q = wdg(b, b2), R = wdg(c, c2);
            vec2dp const p = rwdg(A, A2), q = rwdg(B, B2), r = rwdg(C, C2);
            value_t const pqr = bracket(p, q, r);
            value_t const PQR = value_t(rwdg(rwdg(P, Q), R));
            value_t const sc_pqr = size_of(p) * size_of(q) * size_of(r);
            value_t const sc_PQR = size_of(P) * size_of(Q) * size_of(R);
            value_t const J = bracket(a, b, c), J2 = bracket(a2, b2, c2);
            if (!perspective) {
                CHECK(dist(pqr, J * J2 * PQR) / sc_pqr < 4.0e-15);
                // FALSIFICATION: Hestenes & Ziegler (4.14) as printed, with their meet
                // -rwdg (measured miss at least 9.5e-4)
                value_t const JJ2 = -J * J2;
                CHECK(dist(bracket(-p, -q, -r), JJ2 * JJ2 * PQR) / sc_pqr > 1.0e-4);
            }
            else { // Desargues' theorem: both sides vanish
                CHECK(std::abs(pqr) / sc_pqr < 2.0e-15);
                CHECK(std::abs(PQR) / sc_PQR < 2.0e-15);
            }
        }
    }

    TEST_CASE("pga2dp: Pappus' identity for any six points -- Hestenes & Ziegler (4.15)")
    {
        // Hestenes & Ziegler (4.15) in the library's terms: the product <X Y Z> of three
        // lines is rwdg(rwdg(X, Y), Z) (Doran & Lasenby (10.20)), and for ANY six points
        //
        //     <(a^a')(b^b')(c^c')> + <(a^b')(b^c')(c^a')> + <(a^c')(b^a')(c^b')> = 0
        //
        // so if two of the three sets of lines concur, so does the third (Pappus' theorem
        // as they state it). Six generic configurations, the sum relative to the terms'
        // sizes: measured 2.0e-16 / 7.9e-16; four constructed configurations, the third
        // set relative to its lines' sizes: 6.7e-17 / 1.3e-16.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace pga_literature;
        coordinates g{2026122212u};
        auto const term = [](bivec2dp const& X, bivec2dp const& Y, bivec2dp const& Z) {
            return value_t(rwdg(rwdg(X, Y), Z));
        };
        for (int k = 0; k < 6; ++k) {
            CAPTURE(k);
            vec2dp const a = g.point2dp(), b = g.point2dp(), c = g.point2dp(),
                         a2 = g.point2dp(), b2 = g.point2dp(), c2 = g.point2dp();
            value_t const w1 = term(wdg(a, a2), wdg(b, b2), wdg(c, c2));
            value_t const w2 = term(wdg(a, b2), wdg(b, c2), wdg(c, a2));
            value_t const w3 = term(wdg(a, c2), wdg(b, a2), wdg(c, b2));
            value_t const sc = std::abs(w1) + std::abs(w2) + std::abs(w3);
            CHECK(std::abs(w1 + w2 + w3) / sc < 1.0e-14);
            // FALSIFICATION 1: one term's sign flipped (measured miss at least 0.21)
            CHECK(std::abs(w1 + w2 - w3) / sc > 1.0e-3);
        }
        // the theorem: the lines a^a', b^b', c^c' concur in o1 and a^b', b^c', c^a' in
        // o2 by construction; then a^c', b^a', c^b' concur
        for (int k = 0; k < 4; ++k) {
            CAPTURE(k);
            vec2dp const a = g.point2dp(), b = g.point2dp(), c = g.point2dp(),
                         o1 = g.point2dp();
            vec2dp const a2 = a + 0.8 * o1;                 // on a ^ o1
            vec2dp const o2 = c - 1.3 * a2;                 // on c ^ a'
            vec2dp const b2 = rwdg(wdg(b, o1), wdg(a, o2)); // on b ^ o1 and a ^ o2
            vec2dp const c2 = rwdg(wdg(c, o1), wdg(b, o2)); // on c ^ o1 and b ^ o2
            bivec2dp const X = wdg(a, c2), Y = wdg(b, a2), Z = wdg(c, b2);
            CHECK(std::abs(term(X, Y, Z)) / (size_of(X) * size_of(Y) * size_of(Z)) <
                  2.0e-15);
            // FALSIFICATION 2: c' moved along c ^ o1, off the line b ^ o2: the second
            // set no longer concurs, and neither does the third (measured at least
            // 2.8e-3)
            bivec2dp const Xf = wdg(a, c2 + 0.3 * o1);
            CHECK(std::abs(term(Xf, Y, Z)) / (size_of(Xf) * size_of(Y) * size_of(Z)) >
                  1.0e-4);
        }
    }

    TEST_CASE("pga2dp: Pascal's line and the conic through five points -- Hestenes & "
              "Ziegler (4.20), (4.21)")
    {
        // c lies on the conic through a, b, a', b', c' iff
        //
        //     [abc][ab'c'][a'bc'][a'b'c] - [a'b'c'][ab'c][a'bc][abc'] = 0       (4.20)
        //
        // and Pascal's points x = (b'^c) v (a'^a), y = (a^c') v (b'^b),
        // z = (a'^b) v (c'^c) are collinear (4.21). With wdg and rwdg, [x y z] EQUALS the
        // polynomial (4.20) for any six points. The conic is a generic projective image
        // of the unit circle. Measured: the identity relative to |x| |y| |z| 2.1e-16 /
        // 1.2e-16 (six configurations); on the conic (four hexagons), (4.20) relative to
        // its terms' sizes 6.1e-16 / 7.8e-16, [x y z] 9.1e-17 / 1.0e-16.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace pga_literature;
        coordinates g{2026122213u};
        auto const conic = [](vec2dp const& a, vec2dp const& b, vec2dp const& c,
                              vec2dp const& a2, vec2dp const& b2, vec2dp const& c2) {
            return std::array<value_t, 2>{bracket(a, b, c) * bracket(a, b2, c2) *
                                              bracket(a2, b, c2) * bracket(a2, b2, c),
                                          bracket(a2, b2, c2) * bracket(a, b2, c) *
                                              bracket(a2, b, c) * bracket(a, b, c2)};
        };
        auto const pascal_line = [](vec2dp const& a, vec2dp const& b, vec2dp const& c,
                                    vec2dp const& a2, vec2dp const& b2,
                                    vec2dp const& c2) {
            vec2dp const x = rwdg(wdg(b2, c), wdg(a2, a));
            vec2dp const y = rwdg(wdg(a, c2), wdg(b2, b));
            vec2dp const z = rwdg(wdg(a2, b), wdg(c2, c));
            return std::array<value_t, 2>{bracket(x, y, z),
                                          size_of(x) * size_of(y) * size_of(z)};
        };
        for (int k = 0; k < 6; ++k) { // the identity, for six generic points
            CAPTURE(k);
            vec2dp const a = g.point2dp(), b = g.point2dp(), c = g.point2dp(),
                         a2 = g.point2dp(), b2 = g.point2dp(), c2 = g.point2dp();
            auto const [u1, u2] = conic(a, b, c, a2, b2, c2);
            auto const [xyz, sc] = pascal_line(a, b, c, a2, b2, c2);
            CHECK(dist(xyz, u1 - u2) / sc < 5.0e-15);
        }
        matrix<3> const f = generic_matrix<3>(g);
        auto const on = [&f](value_t t, value_t w) {
            return w * lin_map(f, vec2dp{std::cos(t), std::sin(t), 1.0});
        };
        for (int k = 0; k < 4; ++k) {
            CAPTURE(k);
            value_t const t0 = 0.4 * value_t(k);
            vec2dp const a = on(t0 + 0.1, 1.3), b = on(t0 + 1.0, -0.7),
                         c = on(t0 + 5.2, 1.7), a2 = on(t0 + 2.2, 0.9),
                         b2 = on(t0 + 3.0, -1.2), c2 = on(t0 + 4.1, 0.6);
            auto const [u1, u2] = conic(a, b, c, a2, b2, c2);
            CHECK(dist(u1, u2) / (std::abs(u1) + std::abs(u2)) < 1.0e-14);
            auto const [xyz, sc] = pascal_line(a, b, c, a2, b2, c2);
            CHECK(std::abs(xyz) / sc < 2.0e-15);
            // FALSIFICATION: c moved off the conic; Pascal's points are not collinear
            // (measured at least 2.2e-3)
            auto const [xyz_off, sc_off] = pascal_line(a, b, c + 0.2 * a, a2, b2, c2);
            CHECK(std::abs(xyz_off) / sc_off > 1.0e-4);
        }
    }

    TEST_CASE("pga2dp: the meet under a collineation scales with det f -- Hestenes, "
              "Universal Geometric Algebra (33a)")
    {
        // A collineation of the projective plane is a 3x3 matrix f acting on the
        // homogeneous coordinates (x, y, z); by its outermorphism
        // f(e1) ^ f(e2) ^ f(e3) = det(f) e1 ^ e2 ^ e3, and the meet obeys
        //
        //     f(A) v f(B) = det(f) f(A v B)                                     (33a)
        //
        // with the determinant to the first power, for rwdg, which knows nothing of f.
        // Four generic maps; measured: det(f) against the cofactor expansion 1.2e-16 /
        // 6.1e-16 relative to itself, [f(a) f(a') f(b)] = det(f) [a a' b] 8.3e-17 /
        // 1.7e-16, (33a) 5.7e-16 / 8.2e-16.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace pga_literature;
        coordinates g{2026122214u};
        for (int k = 0; k < 4; ++k) {
            CAPTURE(k);
            matrix<3> const f = generic_matrix<3>(g);
            value_t const det =
                bracket(lin_map(f, e1_2dp), lin_map(f, e2_2dp), lin_map(f, e3_2dp)) /
                bracket(e1_2dp, e2_2dp, e3_2dp);
            value_t const cof = cofactor_det(f);
            CHECK(dist(det, cof) / std::abs(cof) < 1.0e-14);
            vec2dp const a = g.point2dp(), a2 = g.point2dp(), b = g.point2dp(),
                         b2 = g.point2dp();
            vec2dp const ma = lin_map(f, a), ma2 = lin_map(f, a2), mb = lin_map(f, b),
                         mb2 = lin_map(f, b2);
            CHECK(dist(bracket(ma, ma2, mb), det * bracket(a, a2, b)) /
                      (size_of(ma) * size_of(ma2) * size_of(mb)) <
                  4.0e-15);
            bivec2dp const mA = wdg(ma, ma2), mB = wdg(mb, mb2);
            vec2dp const lhs = rwdg(mA, mB);
            vec2dp const rhs = det * lin_map(f, rwdg(wdg(a, a2), wdg(b, b2)));
            value_t const sc = size_of(mA) * size_of(mB);
            CHECK(dist(lhs, rhs) / sc < 1.0e-14);
            // FALSIFICATION: the determinant squared (measured miss at least 0.19)
            CHECK(dist(lhs, vec2dp(det * rhs)) / sc > 1.0e-3);
        }
    }

    TEST_CASE("pga3dp: the meets of planes and lines as bracket expansions -- Hestenes "
              "& Ziegler (5.1), (5.3), (5.4)")
    {
        // Hestenes & Ziegler model projective 3-space in G(4,0,0); its exterior algebra
        // is pga3dp's, so the bracket expansions of their section 5.1 hold with wdg and
        // rwdg. With planes Phi = a ^ b ^ c, Phi' = a' ^ b' ^ c', a line L = p ^ q and
        // the bracket [x y z w] = (x ^ y ^ z ^ w) I^-1:
        //
        //     Phi v Phi' = [Phi a'] b' ^ c' + [Phi b'] c' ^ a' + [Phi c'] a' ^ b'  (5.1)
        //     Phi v L    = [L a b] c + [L c a] b + [L b c] a (5.3)
        //
        // are rwdg(Phi, Phi') and rwdg(Phi, L) = rwdg(L, Phi), and (x^y^z) v w = [xyzw]
        // is rwdg(x ^ y ^ z, w). Their (5.2), Phi v L = [Phi p] q - [Phi q] p, has the
        // wrong sign, and the identity (5.4) they derive from it is printed with
        // lhs = -rhs; corrected it reads
        //
        //     [abcp] q - [abcq] p + [pqab] c + [pqca] b + [pqbc] a = 0
        //
        // Six configurations; measured: (5.1) 3.9e-16 / 4.5e-16, (5.3) 3.5e-16 /
        // 3.2e-16, rwdg(L, Phi) = rwdg(Phi, L) 7.4e-17 / 6.0e-17, the scalar meet 0 / 0,
        // (5.4) relative to the sizes of its two sides 2.7e-16 / 3.6e-16.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace pga_literature;
        coordinates g{2026122215u};
        for (int k = 0; k < 6; ++k) {
            CAPTURE(k);
            vec3dp const a = g.point3dp(), b = g.point3dp(), c = g.point3dp(),
                         a2 = g.point3dp(), b2 = g.point3dp(), c2 = g.point3dp(),
                         p = g.point3dp(), q = g.point3dp();
            trivec3dp const Phi = wdg(wdg(a, b), c), Phi2 = wdg(wdg(a2, b2), c2);
            bivec3dp const L = wdg(p, q);
            // (5.1)
            bivec3dp const e51 = bracket(a, b, c, a2) * wdg(b2, c2) +
                                 bracket(a, b, c, b2) * wdg(c2, a2) +
                                 bracket(a, b, c, c2) * wdg(a2, b2);
            CHECK(dist(e51, rwdg(Phi, Phi2)) / (size_of(Phi) * size_of(Phi2)) < 1.0e-14);
            // (5.3)
            vec3dp const pl = rwdg(Phi, L);
            vec3dp const e53 = bracket(p, q, a, b) * c + bracket(p, q, c, a) * b +
                               bracket(p, q, b, c) * a;
            value_t const sc53 = size_of(Phi) * size_of(L);
            CHECK(dist(e53, pl) / sc53 < 5.0e-15);
            CHECK(dist(rwdg(L, Phi), pl) / sc53 < 1.0e-15);
            // (x ^ y ^ z) v w = [x y z w]
            CHECK(dist(value_t(rwdg(Phi, p)), bracket(a, b, c, p)) /
                      (size_of(Phi) * size_of(p)) <
                  1.0e-15);
            // (5.4), corrected: the five terms sum to zero
            vec3dp const lhs = bracket(a, b, c, p) * q - bracket(a, b, c, q) * p;
            value_t const sc54 = size_of(lhs) + size_of(e53);
            CHECK(size_of(vec3dp(lhs + e53)) / sc54 < 5.0e-15);
            // FALSIFICATION 1: (5.4) as printed, lhs = rhs; it misses by the whole of
            // the two sides (measured 1.0)
            CHECK(dist(lhs, e53) / sc54 > 0.5);
            // FALSIFICATION 2: (5.2) as printed gives the opposite point (measured miss
            // at least 0.75)
            CHECK(dist(lhs, pl) / sc53 > 1.0e-3);
        }
    }

    TEST_CASE("pga3dp: Moebius' identity of eight planes and Moebius tetrahedra -- "
              "Hestenes & Ziegler (5.5)")
    {
        // Forder's Moebius identity, Hestenes & Ziegler (5.5), for ANY six points:
        //
        //     (b^c^a') v (c^a^b') v (a^b^c') v (a'^b'^c')
        //   + (b'^c'^a) v (c'^a'^b) v (a'^b'^c) v (a^b^c) = 0
        //
        // the meets taken left to right (rwdg is associative). Their bracket expansion
        // of the first term, -[abc'a'][cab'c'][bca'b'] + [a'b'ca][c'a'bc][b'c'ab],
        // inherits the sign error of their (5.2): the first term is its negative. The
        // theorem: if the planes b^c^a', c^a^b', a^b^c' meet in a point d on the plane
        // a'^b'^c', then the planes b'^c'^a, c'^a'^b, a'^b'^c meet in a point on the
        // plane a^b^c (Moebius tetrahedra). Measured, relative to the product of the
        // four planes' sizes: the identity 1.8e-16 / 1.8e-16 and the expansion 5.8e-16 /
        // 3.3e-16 (six configurations), the theorem 1.5e-16 / 8.0e-17 (four).
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace pga_literature;
        coordinates g{2026122216u};
        auto const plane = [](vec3dp const& x, vec3dp const& y, vec3dp const& z) {
            return wdg(wdg(x, y), z);
        };
        // the four-fold meet and the product of the four planes' sizes
        auto const meet4 = [](trivec3dp const& P1, trivec3dp const& P2,
                              trivec3dp const& P3, trivec3dp const& P4) {
            return std::array<value_t, 2>{value_t(rwdg(rwdg(rwdg(P1, P2), P3), P4)),
                                          size_of(P1) * size_of(P2) * size_of(P3) *
                                              size_of(P4)};
        };
        for (int k = 0; k < 6; ++k) {
            CAPTURE(k);
            vec3dp const a = g.point3dp(), b = g.point3dp(), c = g.point3dp(),
                         a2 = g.point3dp(), b2 = g.point3dp(), c2 = g.point3dp();
            auto const [m1, s1] = meet4(plane(b, c, a2), plane(c, a, b2), plane(a, b, c2),
                                        plane(a2, b2, c2));
            auto const [m2, s2] = meet4(plane(b2, c2, a), plane(c2, a2, b),
                                        plane(a2, b2, c), plane(a, b, c));
            CHECK(dist(m1, -m2) / (s1 + s2) < 4.0e-15);
            value_t const printed =
                -bracket(a, b, c2, a2) * bracket(c, a, b2, c2) * bracket(b, c, a2, b2) +
                bracket(a2, b2, c, a) * bracket(c2, a2, b, c) * bracket(b2, c2, a, b);
            CHECK(dist(m1, -printed) / s1 < 1.0e-14);
            // FALSIFICATION 1: the expansion as printed (measured miss at least 7.2e-2)
            CHECK(dist(m1, printed) / s1 > 1.0e-3);
            // FALSIFICATION 2: the second term with the opposite sign (measured miss at
            // least 6.5e-3)
            CHECK(dist(m1, m2) / (s1 + s2) > 1.0e-4);
        }
        for (int k = 0; k < 4; ++k) {
            CAPTURE(k);
            vec3dp const a = g.point3dp(), b = g.point3dp(), c = g.point3dp(),
                         d = g.point3dp();
            // a' on the plane b^c^d, b' on c^a^d; c' on a^b^d and on a'^b'^d
            vec3dp const a2 = 0.6 * b - 0.9 * c + 1.4 * d;
            vec3dp const b2 = -0.8 * c + 0.5 * a + 1.1 * d;
            bivec3dp const ld = rwdg(plane(a, b, d), plane(a2, b2, d));
            vec3dp const u = g.point3dp(), v = g.point3dp(), w = g.point3dp();
            vec3dp const x = rwdg(ld, plane(u, v, w)); // a point of ld
            vec3dp const c2 = d + (0.7 * size_of(d) / size_of(x)) * x;
            auto const [m1, s1] = meet4(plane(b, c, a2), plane(c, a, b2), plane(a, b, c2),
                                        plane(a2, b2, c2));
            auto const [m2, s2] = meet4(plane(b2, c2, a), plane(c2, a2, b),
                                        plane(a2, b2, c), plane(a, b, c));
            CHECK(std::abs(m1) / s1 < 4.0e-15);
            CHECK(std::abs(m2) / s2 < 4.0e-15);
            // FALSIFICATION 3: c' moved off both planes a^b^d and a'^b'^d; the second
            // four planes no longer concur (measured at least 1.3e-2)
            vec3dp const off = g.point3dp();
            vec3dp const c3 = c2 + 0.3 * off;
            auto const [m3, s3] = meet4(plane(b2, c3, a), plane(c3, a2, b),
                                        plane(a2, b2, c), plane(a, b, c));
            CHECK(std::abs(m3) / s3 > 1.0e-4);
        }
    }

    TEST_CASE("pga3dp: the meet under a collineation scales with det f -- Hestenes, "
              "Universal Geometric Algebra (33a)")
    {
        // A collineation of projective 3-space is a 4x4 matrix f on the homogeneous
        // coordinates (x, y, z, w); by its outermorphism f(e1)^f(e2)^f(e3)^f(e4) =
        // det(f) e1^e2^e3^e4, and every meet obeys (33a), f(A) v f(B) = det(f) f(A v B),
        // with the determinant to the first power: here a plane with a line (a point)
        // and two lines (a scalar, on which f acts as the identity). Four generic maps;
        // measured: det(f) against the cofactor expansion 1.2e-15 / 1.9e-15 relative to
        // itself, [f(a) f(b) f(c) f(p)] = det(f) [a b c p] 6.5e-17 / 8.5e-17, the point
        // 1.0e-15 / 1.7e-15, the scalar 2.5e-16 / 1.8e-16.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace pga_literature;
        coordinates g{2026122217u};
        for (int k = 0; k < 4; ++k) {
            CAPTURE(k);
            matrix<4> const f = generic_matrix<4>(g);
            auto const m = [&f](vec3dp const& v) { return lin_map(f, v); };
            value_t const det = bracket(m(e1_3dp), m(e2_3dp), m(e3_3dp), m(e4_3dp)) /
                                bracket(e1_3dp, e2_3dp, e3_3dp, e4_3dp);
            value_t const cof = cofactor_det(f);
            CHECK(dist(det, cof) / std::abs(cof) < 5.0e-14);
            vec3dp const a = g.point3dp(), b = g.point3dp(), c = g.point3dp(),
                         p = g.point3dp(), q = g.point3dp(), s = g.point3dp();
            CHECK(dist(bracket(m(a), m(b), m(c), m(p)), det * bracket(a, b, c, p)) /
                      (size_of(m(a)) * size_of(m(b)) * size_of(m(c)) * size_of(m(p))) <
                  1.0e-15);
            trivec3dp const mPhi = wdg(wdg(m(a), m(b)), m(c));
            bivec3dp const mL = wdg(m(p), m(q));
            vec3dp const lhs = rwdg(mPhi, mL);
            vec3dp const rhs = det * m(rwdg(wdg(wdg(a, b), c), wdg(p, q)));
            value_t const sc = size_of(mPhi) * size_of(mL);
            CHECK(dist(lhs, rhs) / sc < 5.0e-14);
            bivec3dp const mL2 = wdg(m(c), m(s));
            CHECK(
                dist(value_t(rwdg(mL, mL2)), det * value_t(rwdg(wdg(p, q), wdg(c, s)))) /
                    (size_of(mL) * size_of(mL2)) <
                5.0e-15);
            // FALSIFICATION: the determinant squared (measured miss at least 2.3e-2)
            CHECK(dist(lhs, vec3dp(det * rhs)) / sc > 1.0e-3);
        }
    }

} // TEST_SUITE("PGA literature: projective incidence")

namespace pga_dual_quaternion {

// quaternions and dual quaternions by their component formulas, without the library
struct quat {
    value_t w, x, y, z;
};

inline quat operator*(quat const& a, quat const& b)
{
    return {a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
            a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
            a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
            a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w};
}

inline quat operator+(quat const& a, quat const& b)
{
    return {a.w + b.w, a.x + b.x, a.y + b.y, a.z + b.z};
}

inline quat operator*(value_t s, quat const& a)
{
    return {s * a.w, s * a.x, s * a.y, s * a.z};
}

inline quat conjugate(quat const& a) { return {a.w, -a.x, -a.y, -a.z}; }

// q + eps d, eps^2 = 0
struct dual_quat {
    quat q, d;
};

inline dual_quat operator*(dual_quat const& a, dual_quat const& b)
{
    return {a.q * b.q, a.q * b.d + a.d * b.q};
}

// the conjugate a line takes, and the one a point takes: the sign of eps reversed as well
inline dual_quat conjugate(dual_quat const& a)
{
    return {conjugate(a.q), conjugate(a.d)};
}

inline dual_quat conjugate_with_eps(dual_quat const& a)
{
    return {conjugate(a.q), value_t(-1.0) * conjugate(a.d)};
}

inline value_t dist(dual_quat const& a, dual_quat const& b)
{
    quat const q = a.q + value_t(-1.0) * b.q, d = a.d + value_t(-1.0) * b.d;
    return std::max({std::abs(q.w), std::abs(q.x), std::abs(q.y), std::abs(q.z),
                     std::abs(d.w), std::abs(d.x), std::abs(d.y), std::abs(d.z)});
}

// the mapping of ga_docu.pdf, glossary entry "Dual quaternion"
inline dual_quat from_motor(mvec3dp_e const& M)
{
    return {{M.c7, M.c1, M.c2, M.c3}, {M.c0, M.c4, M.c5, M.c6}};
}

// a point as 1 + eps p, a line as direction + eps moment
inline dual_quat from_point(vec3dp const& p)
{
    return {{1.0, 0.0, 0.0, 0.0}, {0.0, p.x / p.w, p.y / p.w, p.z / p.w}};
}

inline dual_quat from_line(bivec3dp const& l)
{
    return {{0.0, l.vx, l.vy, l.vz}, {0.0, l.mx, l.my, l.mz}};
}

} // namespace pga_dual_quaternion

TEST_SUITE("PGA literature: the motor in classical notation")
{
    TEST_CASE("pga3dp: the unit motor is the unit dual quaternion")
    {
        // Over 50 configurations of coordinates in [-1, 1), measured: every identity to
        // 1.8e-15; the falsifications miss by at least 0.21 (the factors exchanged) and
        // 1.0 (the wrong conjugate) in every configuration.
        using namespace pga_dual_quaternion;
        value_t const tol = value_t(20.0) * eps;

        // the units: 1 is the pseudoscalar, eps the scalar, i = e41, j = e42, k = e43
        mvec3dp_e const one(I_3dp), eps_unit(scalar3dp(1.0));
        mvec3dp_e const i(e41_3dp), j(e42_3dp), k(e43_3dp);
        CHECK(rgpr(i, i) == -one);
        CHECK(rgpr(j, j) == -one);
        CHECK(rgpr(k, k) == -one);
        CHECK(rgpr(rgpr(i, j), k) == -one);
        CHECK(rgpr(eps_unit, eps_unit) == mvec3dp_e{});
        CHECK(rgpr(eps_unit, i) == mvec3dp_e(e23_3dp));
        CHECK(rgpr(eps_unit, j) == mvec3dp_e(e31_3dp));
        CHECK(rgpr(eps_unit, k) == mvec3dp_e(e12_3dp));
        CHECK(rgpr(i, eps_unit) == mvec3dp_e(e23_3dp)); // eps commutes

        pga_literature::coordinates g{20261231u};
        value_t built = 0.0, product = 0.0, reverse = 0.0, point = 0.0, line = 0.0;
        value_t swapped = 100.0, wrong_point = 100.0, wrong_line = 100.0;
        for (int n = 0; n < 50; ++n) {
            // built classically: the turn q about the unit axis a, then the translation t
            vec3dp const axis = unitize(g.point3dp());
            value_t const len = std::hypot(axis.x, axis.y, axis.z);
            vec3dp const a(axis.x / len, axis.y / len, axis.z / len, 0.0);
            value_t const phi = value_t(2.0) + g.next();
            value_t const s = std::sin(value_t(0.5) * phi);
            value_t const c = std::cos(value_t(0.5) * phi);
            vec3dp const t(value_t(2.0) + g.next(), g.next(), g.next(), 0.0);
            quat const q{c, s * a.x, s * a.y, s * a.z};
            dual_quat const classical{q, value_t(0.5) * (quat{0.0, t.x, t.y, t.z} * q)};
            mvec3dp_e const M = rgpr(get_motor(t), get_motor(wdg(O_3dp, a), phi));
            dual_quat const m = from_motor(M);
            built = std::max(built, dist(m, classical));

            // the product in the same order, the conjugate is the regressive reverse
            mvec3dp_e const N = get_motor(join(g.point3dp(), g.point3dp()),
                                          value_t(1.5) + g.next(), g.next());
            dual_quat const m2 = from_motor(N);
            product = std::max(product, dist(from_motor(rgpr(N, M)), m2 * m));
            swapped = std::min(swapped, dist(from_motor(rgpr(N, M)), m * m2));
            reverse = std::max(reverse, dist(from_motor(rrev(M)), conjugate(m)));

            // a point and a line take different conjugates, the motor one sandwich
            vec3dp const X = g.point3dp();
            dual_quat const P = from_point(X), P_moved = from_point(move3dp(X, M));
            point = std::max(point, dist(m * P * conjugate_with_eps(m), P_moved));
            wrong_point = std::min(wrong_point, dist(m * P * conjugate(m), P_moved));
            bivec3dp const l = join(g.point3dp(), g.point3dp());
            dual_quat const L = from_line(l), L_moved = from_line(move3dp(l, M));
            line = std::max(line, dist(m * L * conjugate(m), L_moved));
            wrong_line =
                std::min(wrong_line, dist(m * L * conjugate_with_eps(m), L_moved));
        }
        CAPTURE(built);
        CAPTURE(product);
        CAPTURE(point);
        CAPTURE(line);
        CAPTURE(swapped);
        CAPTURE(wrong_point);
        CAPTURE(wrong_line);
        CHECK(built < tol);
        CHECK(product < tol);
        CHECK(reverse < tol);
        CHECK(point < tol);
        CHECK(line < tol);
        // FALSIFICATION: the factors exchanged, the line's conjugate on a point and the
        // point's on a line
        CHECK(swapped > 0.1);
        CHECK(wrong_point > 0.5);
        CHECK(wrong_line > 0.5);
    }

} // TEST_SUITE("PGA literature: the motor in classical notation")
