// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// two topics from the literature, pinned on the library:
//
// - projective incidence theorems in the plane model G(3,0,0) (Doran & Lasenby;
//   Hestenes & Ziegler); residuals relative to the product of the operands' sizes
//
// - spherical trigonometry by bivectors and rotors (Hestenes, New Foundations for
//   Classical Mechanics (NFCM), 2nd ed., appendix A); residuals of angles and cosines,
//   absolute
//
// "measured" gives the largest over the configurations, with / without fused
// multiply-add contraction.
/////////////////////////////////////////////////////////////////////////////////////////

#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

#include "doctest/doctest.h"

#include "ga/ga_ega.hpp"
#include "ga_test_tolerance.hpp" // value_t_is_double

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::ega; // use specific operations of EGA (Euclidean GA)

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

// A spherical triangle as NFCM appendix A names it: the vertices are unit vectors a, b,
// c; the sides A, B, C are the angles between them, A opposite a; the unit bivectors
// Ah, Bh, Ch of the side planes are oriented cyclically (A.6), Ah from b to c, Bh from c
// to a, Ch from a to b; the angles at_a, at_b, at_c at the vertices are the angles
// between the two side planes through a vertex, both written FROM the vertex.
struct spherical_triangle {
    vec3d a, b, c;
    value_t A, B, C;
    bivec3d Ah, Bh, Ch;
    value_t at_a, at_b, at_c;
};

inline spherical_triangle spherical(vec3d const& a, vec3d const& b, vec3d const& c)
{
    return {a,
            b,
            c,
            angle(b, c),
            angle(c, a),
            angle(a, b),
            normalize(wdg(b, c)),
            normalize(wdg(c, a)),
            normalize(wdg(a, b)),
            angle(wdg(a, b), wdg(a, c)),
            angle(wdg(b, c), wdg(b, a)),
            angle(wdg(c, a), wdg(c, b))};
}

// eight random triangles, each ordered right-handed, [a b c] > 0, as NFCM's figure A.3
inline std::vector<spherical_triangle> random_triangles(coordinates& g)
{
    std::vector<spherical_triangle> t;
    for (int k = 0; k < 8; ++k) {
        vec3d const a = normalize(g.point()), b = normalize(g.point()),
                    c = normalize(g.point());
        t.push_back(bracket(a, b, c) > 0.0 ? spherical(a, b, c) : spherical(a, c, b));
    }
    return t;
}

// the classic cases: the octant, three right angles; a sliver, two vertices a radian
// apart on the equator and the third 1e-3 above the middle of their arc (angles 2.1e-3,
// 2.1e-3 and pi - 3.7e-3); three points 120 degrees apart and 1e-3 above the equator,
// enclosing nearly the northern hemisphere (angles pi - 3.5e-3)
inline std::vector<spherical_triangle> classic_triangles()
{
    value_t const d = 1.0e-3;
    value_t const third = value_t(2.0 * pi / 3.0);
    auto const above = [d](value_t lon) {
        return vec3d{std::cos(d) * std::cos(lon), std::cos(d) * std::sin(lon),
                     std::sin(d)};
    };
    return {spherical(e1_3d, e2_3d, e3_3d),
            spherical(e1_3d, vec3d{std::cos(value_t(1.0)), std::sin(value_t(1.0)), 0.0},
                      above(0.5)),
            spherical(above(0.0), above(third), above(2.0 * third))};
}

// the classical reference for the angle at v between the great circles toward p and q:
// the angle between their tangent vectors at v, in coordinates
inline value_t tangent_angle(vec3d const& v, vec3d const& p, vec3d const& q)
{
    vec3d const s = p - value_t(dot(p, v)) * v;
    vec3d const t = q - value_t(dot(q, v)) * v;
    value_t const cx = s.y * t.z - s.z * t.y;
    value_t const cy = s.z * t.x - s.x * t.z;
    value_t const cz = s.x * t.y - s.y * t.x;
    return std::atan2(std::sqrt(cx * cx + cy * cy + cz * cz), value_t(dot(s, t)));
}

// the area of the triangle as the solid angle its vertices subtend, Van Oosterom &
// Strackee: tan(E / 2) = |a . (b x c)| / (1 + a . b + b . c + c . a), in coordinates
inline value_t solid_angle(vec3d const& a, vec3d const& b, vec3d const& c)
{
    value_t const abc = a.x * (b.y * c.z - b.z * c.y) + a.y * (b.z * c.x - b.x * c.z) +
                        a.z * (b.x * c.y - b.y * c.x);
    return value_t(2.0) *
           std::atan2(std::abs(abc), value_t(1.0) + value_t(dot(a, b)) +
                                         value_t(dot(b, c)) + value_t(dot(c, a)));
}

// (A.10), the cosine law for the sides: cos Z = cos X cos Y + sin X sin Y cos z, with z
// the angle opposite the side Z; returns the residual
inline value_t cosine_law_sides(value_t X, value_t Y, value_t Z, value_t z)
{
    return std::cos(Z) -
           (std::cos(X) * std::cos(Y) + std::sin(X) * std::sin(Y) * std::cos(z));
}

// (A.14), the cosine law for the angles: cos z = -cos x cos y + sin x sin y cos Z
inline value_t cosine_law_angles(value_t x, value_t y, value_t z, value_t Z)
{
    return std::cos(z) -
           (-std::cos(x) * std::cos(y) + std::sin(x) * std::sin(y) * std::cos(Z));
}

// a side read off the scalar part of its rotor alone, as angle() did until 2026-12-24
inline value_t cosine_angle(vec3d const& u, vec3d const& v)
{
    return std::acos(
        std::clamp(value_t(dot(u, v)) / (nrm(u) * nrm(v)), value_t(-1.0), value_t(1.0)));
}

// a side read off BOTH parts of its rotor, u v = cos C + Ch sin C (A.5), as angle() does
inline value_t two_part_angle(vec3d const& u, vec3d const& v)
{
    return std::atan2(nrm(wdg(u, v)), value_t(dot(u, v)));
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


TEST_SUITE("EGA literature: spherical trigonometry")
{

    TEST_CASE("ega3d: spherical trigonometry by rotors -- Hestenes NFCM appendix A")
    {
        // NFCM appendix A: three unit vectors a, b, c are the vertices of a triangle on
        // the unit sphere; the side A opposite a is the angle between b and c, and the
        // angle at_a at a is the angle between the two side planes through a. The
        // product of two vertices is the rotor of their side,
        //
        //     a b = exp(C Ch) = cos C + Ch sin C,   Ch = (a ^ b) / |a ^ b|       (A.5)
        //
        // cyclically, so the product of the three side rotors is (a b)(b c)(c a) = 1
        // (A.8). The product of two side planes is the rotor of the angle between them,
        //
        //     Bh Ah = exp(at_c dual(c)) = cos at_c + dual(c) sin at_c           (A.7)
        //
        // (NFCM's i c is dual(c): odd dimension, a vector, no reversion sign), and the
        // product of the three is Bh^2 = -1 (A.12). (A.7) holds for a right-handed
        // triangle, [a b c] > 0, as NFCM's figure A.3 draws it; in the mirrored order its
        // bivector parts change sign. The scalar parts of these products give the cosine
        // laws (A.10), (A.14), the trivector a ^ b ^ c the sine law (A.15)-(A.17).
        //
        // In the library the side A is angle(b, c) and the angle at a is
        // angle(wdg(a, b), wdg(a, c)), both planes written from the vertex (or both
        // toward it). In NFCM's cyclic orientation (A.6) one plane leaves the vertex and
        // the other enters it, and angle(Bh, Ah) is the SUPPLEMENT pi - at_c; the
        // library's dot is positive definite on bivectors, dot(Bh, Ah) = -cos at_c, while
        // NFCM's Bh . Ah = <Bh Ah>_0 = cos at_c (A.4a) is gr0(Bh * Ah).
        //
        // (A.12) is NFCM's composition of rotations, 5-(3.26): with the library's rotors
        // the right-handed turn by 2 at_b about b followed by 2 at_a about a is the turn
        // by -2 at_c about c. The polar triangle (exercise A.2) has the poles of the
        // sides as its vertices, dual(b ^ c) normalized on the side of a; its sides are
        // pi minus the angles and its angles pi minus the sides.
        //
        // Eight random triangles and three classic ones (the octant, a sliver, one
        // enclosing nearly a hemisphere: angles near 0 and pi), tolerance 1e-14 for all.
        // Measured, the largest over both builds (with and without fused multiply-add):
        // the polar triangle 2.4e-15, everything else below 9e-16. Until 2026-12-24
        // angle() took the arc cosine of the scalar part and the classic ones needed
        // 2e-13: 3.0e-14 for an angle, 6.4e-14 for its supplement.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ega_literature;
        coordinates g{2026122206u};
        std::vector<spherical_triangle> triangles = random_triangles(g);
        for (auto const& t : classic_triangles()) {
            triangles.push_back(t);
        }
        mvec3d_e const one{scalar3d(1.0), bivec3d{}};
        mvec3d_e const minus_one{scalar3d(-1.0), bivec3d{}};
        for (size_t k = 0; k < triangles.size(); ++k) {
            CAPTURE(k);
            bool const random = k < 8;
            value_t const tol = 1.0e-14;
            auto const& [a, b, c, A, B, C, Ah, Bh, Ch, at_a, at_b, at_c] = triangles[k];
            REQUIRE(bracket(a, b, c) > 0.0);
            // (A.5) and (A.8): the side rotors and their product; a side is the angle of
            // its rotor
            CHECK(dist(a * b, exp(Ch, C)) < tol);
            CHECK(dist(b * c, exp(Ah, A)) < tol);
            CHECK(dist(c * a, exp(Bh, B)) < tol);
            CHECK(dist(nrm(log(a * b)), C) < tol);
            CHECK(dist(nrm(log(b * c)), A) < tol);
            CHECK(dist(nrm(log(c * a)), B) < tol);
            CHECK(dist(exp(Ch, C) * exp(Ah, A) * exp(Bh, B), one) < tol);
            // (A.7) and (A.12): the products of the side planes and their product
            CHECK(dist(Bh * Ah, exp(dual(c), at_c)) < tol);
            CHECK(dist(Ch * Bh, exp(dual(a), at_a)) < tol);
            CHECK(dist(Ah * Ch, exp(dual(b), at_b)) < tol);
            CHECK(dist(exp(dual(c), at_c) * exp(dual(b), at_b) * exp(dual(a), at_a),
                       minus_one) < tol);
            // 5-(3.26): two turns compose to a third, about the third vertex
            mvec3d_e const turns = get_rotor(dual(a), value_t(2.0) * at_a) *
                                   get_rotor(dual(b), value_t(2.0) * at_b);
            CHECK(is_same_rotation(turns, get_rotor(dual(c), value_t(-2.0) * at_c)));
            // the angle at a vertex against the classical reference; angle(bivec, bivec)
            // for planes written from, toward, and from and toward the vertex
            CHECK(dist(at_a, tangent_angle(a, b, c)) < tol);
            CHECK(dist(at_b, tangent_angle(b, c, a)) < tol);
            CHECK(dist(at_c, tangent_angle(c, a, b)) < tol);
            CHECK(dist(angle(wdg(a, c), wdg(b, c)), at_c) < tol);
            CHECK(dist(angle(Bh, Ah), value_t(pi) - at_c) < tol);
            CHECK(dist(angle(Ch, Bh), value_t(pi) - at_a) < tol);
            CHECK(dist(angle(Ah, Ch), value_t(pi) - at_b) < tol);
            CHECK(dist(value_t(dot(Bh, Ah)), -std::cos(at_c)) < tol);
            CHECK(dist(value_t(gr0(Bh * Ah)), std::cos(at_c)) < tol);
            // (A.10) and (A.14), the cosine laws, each in its three cyclic forms
            CHECK(std::abs(cosine_law_sides(A, B, C, at_c)) < tol);
            CHECK(std::abs(cosine_law_sides(B, C, A, at_a)) < tol);
            CHECK(std::abs(cosine_law_sides(C, A, B, at_b)) < tol);
            CHECK(std::abs(cosine_law_angles(at_a, at_b, at_c, C)) < tol);
            CHECK(std::abs(cosine_law_angles(at_b, at_c, at_a, A)) < tol);
            CHECK(std::abs(cosine_law_angles(at_c, at_a, at_b, B)) < tol);
            // (A.15)-(A.17): a ^ b ^ c = (a ^ Ah) sin A, and its three forms in the sides
            // and angles, the sine law without a division
            value_t const abc = bracket(a, b, c);
            CHECK(dist(abc, value_t(wdg(a, Ah)) * std::sin(A)) < tol);
            CHECK(dist(abc, std::sin(B) * std::sin(C) * std::sin(at_a)) < tol);
            CHECK(dist(abc, std::sin(C) * std::sin(A) * std::sin(at_b)) < tol);
            CHECK(dist(abc, std::sin(A) * std::sin(B) * std::sin(at_c)) < tol);
            // exercise A.2: the polar triangle
            spherical_triangle const p =
                spherical(normalize(dual(wdg(b, c))), normalize(dual(wdg(c, a))),
                          normalize(dual(wdg(a, b))));
            CHECK(bracket(p.a, p.b, p.c) > 0.0);
            CHECK(value_t(dot(a, p.a)) > 0.0);
            CHECK(dist(p.A, value_t(pi) - at_a) < tol);
            CHECK(dist(p.B, value_t(pi) - at_b) < tol);
            CHECK(dist(p.C, value_t(pi) - at_c) < tol);
            CHECK(dist(p.at_a, value_t(pi) - A) < tol);
            CHECK(dist(p.at_b, value_t(pi) - B) < tol);
            CHECK(dist(p.at_c, value_t(pi) - C) < tol);
            // the mirrored order a, c, b: (A.7) with the angle's sign changed
            spherical_triangle const m = spherical(a, c, b);
            CHECK(dist(m.Bh * m.Ah, exp(dual(m.c), -m.at_c)) < tol);
            if (random) {
                // FALSIFICATION 1: the supplement angle(Bh, Ah) taken for the angle c
                // flips the sign of the last term of (A.10) (measured at least 4.9e-2)
                CHECK(std::abs(cosine_law_sides(A, B, C, angle(Bh, Ah))) > 1.0e-3);
                // FALSIFICATION 2: the third turn in the other sense (measured: the
                // rotors differ by at least 0.20)
                CHECK_FALSE(
                    is_same_rotation(turns, get_rotor(dual(c), value_t(2.0) * at_c)));
                // FALSIFICATION 3: (A.7) in the mirrored order with the angle's sign kept
                // (measured at least 0.10)
                CHECK(dist(m.Bh * m.Ah, exp(dual(m.c), m.at_c)) > 1.0e-3);
            }
        }
    }

    TEST_CASE("ega3d: the area of a spherical triangle and the azimuth on a sphere -- "
              "NFCM exercise A.9")
    {
        // NFCM exercise A.9: the area of a triangle on the unit sphere is its spherical
        // excess, E = at_a + at_b + at_c - pi (Girard). Two readings that use no angle at
        // a vertex: the solid angle of the vertices (Van Oosterom & Strackee, in
        // coordinates), and the rotors that carry one vertex onto the next along the
        // sides, get_rotor(wdg(a, b), C) taking a to b. Carried round the triangle, a
        // comes back turned about itself by the area,
        //
        //     R_ca R_bc R_ab = get_rotor(dual(a), E)       ([a b c] > 0)
        //
        // the holonomy of the sphere (Gauss-Bonnet). The octant has the area pi/2, the
        // triangle near a hemisphere nearly 2 pi. Measured: Girard against the solid
        // angle, relative, random 1.8e-15, the octant 0, near the hemisphere 9.2e-15,
        // the sliver 9.3e-14 (its area is a small part of the pi it is subtracted from);
        // the carried vertex 3.0e-15, the composed turn 3.6e-15, its angle against the
        // solid angle 1.5e-15 relative.
        //
        // A small triangle, legs 1e-3 and 5e-4 about a right angle, turned into a general
        // position: the arc cosine of a . b divides its rounding by the sine of the side
        // and misses the leg 5e-4 by 6.2e-10 relative; both parts of the rotor,
        // atan2(|a ^ b|, a . b), which angle() reads, give it to 2.6e-14. The area 2.5e-7
        // against the exact tan(E / 2) = tan(1e-3 / 2) tan(5e-4 / 2): Girard's sum, which
        // cancels against pi, misses by 1.1e-7 relative, the solid angle by 4.6e-11, the
        // rotors by 1.5e-10. Measured with multiply-add fused, arm64's default; without
        // it (-ffp-contract=off, x86-64's default) 1.7e-10, 1.2e-13, Girard 1.1e-10,
        // 5.6e-11 and 2.1e-10 -- the bounds below hold both. One position is one sample;
        // the largest errors over 1000 stand at the loop below. The digits are lost in
        // the form, not in the vertices' coordinates: a ^ b ^ c cancels products of size
        // 1, while a ^ (b - a) ^ (c - a), the same trivector, multiplies the short edges
        // and returns the area to the rounding of the coordinates. A side 1e-6
        // short of a half turn: the arc cosine misses by 6.7e-11 to 1.8e-10, both parts
        // by 0. 1e-8 short, both parts still read it, while nrm(log(a * b)), which reads
        // a side outside that band to the rounding, returns the remainder 1e-8: the rotor
        // lies within 64 eps of -1.
        //
        // On a sphere the triangle of the north pole n and two places p1, p2 has the
        // great-circle distance as the side between the places, the difference of
        // longitude as the angle at n, and the azimuth at p1 as the angle at p1, from the
        // plane toward n to the plane toward p2, signed by [n p1 p2] (east positive).
        // Against the haversine formula and the classical azimuth
        // atan2(sin dl cos f2, cos f1 sin f2 - sin f1 cos f2 cos dl) for Berlin to
        // Madrid (52 31'12"N 13 24'36"E, 40 25'N 3 43'W) and six random pairs, measured:
        // the distance 8.9e-16, the angle at n 8.9e-16, the azimuth 2.2e-15. Berlin to
        // Madrid: 0.29353225 rad (1870.09 km on a sphere of radius 6371 km), azimuth
        // -2.2550339 (WGS84: -2.2535).
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ega_literature;
        coordinates g{2026122206u};
        std::vector<spherical_triangle> triangles = random_triangles(g);
        for (auto const& t : classic_triangles()) {
            triangles.push_back(t);
        }
        for (size_t k = 0; k < triangles.size(); ++k) {
            CAPTURE(k);
            auto const& [a, b, c, A, B, C, Ah, Bh, Ch, at_a, at_b, at_c] = triangles[k];
            value_t const area = solid_angle(a, b, c);
            value_t const excess = at_a + at_b + at_c - value_t(pi);
            value_t const tol = (k == 9) ? 5.0e-13 : 5.0e-14; // 9: the sliver
            CHECK(dist(excess, area) / area < tol);
            // the rotors along the sides, and the turn they compose to
            mvec3d_e const R_ab = get_rotor(wdg(a, b), C);
            mvec3d_e const R_bc = get_rotor(wdg(b, c), A);
            mvec3d_e const R_ca = get_rotor(wdg(c, a), B);
            CHECK(dist(rotate(a, R_ab), b) < 1.0e-14);
            CHECK(dist(rotate(b, R_bc), c) < 1.0e-14);
            CHECK(dist(rotate(c, R_ca), a) < 1.0e-14);
            mvec3d_e const carried = R_ca * R_bc * R_ab;
            CHECK(dist(carried, get_rotor(dual(a), area)) < 1.0e-14);
            CHECK(dist(value_t(2.0) * nrm(log(carried)), area) / area < 1.0e-14);
            // FALSIFICATION: the excess without the -pi (misses by pi)
            CHECK(dist(excess + value_t(pi), area) > 1.0);
        }
        // the octant: a right angle at each vertex and an eighth of the sphere
        spherical_triangle const& oct = triangles[8];
        CHECK(dist(oct.at_a, value_t(pi / 2.0)) < 1.0e-15);
        CHECK(dist(solid_angle(oct.a, oct.b, oct.c), value_t(pi / 2.0)) < 1.0e-15);
        CHECK(dist(oct.at_a + oct.at_b + oct.at_c - value_t(pi), value_t(pi / 2.0)) <
              1.0e-15);
        // the small triangle, turned by a rotor in general position
        {
            value_t const d = 1.0e-3;
            mvec3d_e const R = get_rotor(bivec3d{0.3, -0.5, 0.8}, value_t(1.1));
            vec3d const a = rotate(vec3d{1.0, 0.0, 0.0}, R);
            vec3d const b = rotate(vec3d{std::cos(d), std::sin(d), 0.0}, R);
            vec3d const c = rotate(vec3d{std::cos(d / 2), 0.0, std::sin(d / 2)}, R);
            CHECK(dist(two_part_angle(a, b), d) / d < 1.0e-12);
            CHECK(dist(two_part_angle(c, a), d / 2) / (d / 2) < 1.0e-12);
            CHECK(dist(angle(a, b), d) / d < 1.0e-12);
            CHECK(dist(angle(c, a), d / 2) / (d / 2) < 1.0e-12);
            // FALSIFICATION: the arc cosine (measured at least 1.7e-10 for the leg 5e-4)
            CHECK(std::max(dist(cosine_angle(a, b), d) / d,
                           dist(cosine_angle(c, a), d / 2) / (d / 2)) > 1.0e-12);
            // the area of a right triangle with legs p and q: tan(E / 2) = tan(p / 2)
            // tan(q / 2)
            value_t const area =
                value_t(2.0) * std::atan(std::tan(d / 2) * std::tan(d / 4));
            spherical_triangle const t = spherical(a, b, c);
            CHECK(dist(t.at_a + t.at_b + t.at_c - value_t(pi), area) / area < 1.0e-6);
            CHECK(dist(solid_angle(a, b, c), area) / area < 1.0e-9);
            mvec3d_e const carried = get_rotor(wdg(c, a), two_part_angle(c, a)) *
                                     get_rotor(wdg(b, c), two_part_angle(b, c)) *
                                     get_rotor(wdg(a, b), two_part_angle(a, b));
            CHECK(dist(value_t(2.0) * nrm(log(carried)), area) / area < 1.0e-9);

            // The same triangle in 1000 positions, the largest relative errors measured
            // with and without fused multiply-add, and over 100 000 positions:
            //
            //     the leg 5e-4 by angle()                4.3e-13 / 6.1e-13    7.3e-13
            //     the leg by the arc cosine              1.5e-9  / 1.5e-9     1.9e-9
            //     the area by a ^ (b - a) ^ (c - a)      4.5e-13 / 5.5e-13    7.3e-13
            //     by a ^ b ^ c                           7.6e-11 / 8.2e-11    1.4e-10
            //     by the rotors along the sides          2.8e-10 / 3.6e-10    5.3e-10
            //     Girard, one bivector per side          1.7e-9  / 3.4e-9     3.4e-9
            //     Girard, wdg(a, b) and wdg(b, a)        5.8e-7  / 3.4e-9     7.5e-7
            //
            // With a fused multiply-add wdg(a, b) and -wdg(b, a) round differently. One
            // bivector per side enters the angles at the side's two ends with opposite
            // signs, and its rounding drops out of the sum.
            auto area_of = [](vec3d const& a0, vec3d const& b0, vec3d const& c0,
                              pscalar3d t0) {
                return value_t(2.0) *
                       std::atan2(std::abs(value_t(t0)),
                                  value_t(1.0) + value_t(dot(a0, b0)) +
                                      value_t(dot(b0, c0)) + value_t(dot(c0, a0)));
            };
            coordinates gp{2026122508u};
            value_t leg = 0.0, leg_acos = 0.0, edges = 0.0, vertices = 0.0, turned = 0.0,
                    girard_one = 0.0, girard_two = 0.0;
            for (int k = 0; k < 1000; ++k) {
                mvec3d_e const Q = get_rotor(dual(normalize(gp.point())),
                                             value_t(pi) * (value_t(1.0) + gp.next()));
                vec3d const pa = rotate(vec3d{1.0, 0.0, 0.0}, Q);
                vec3d const pb = rotate(vec3d{std::cos(d), std::sin(d), 0.0}, Q);
                vec3d const pc = rotate(vec3d{std::cos(d / 2), 0.0, std::sin(d / 2)}, Q);
                auto rel = [](value_t x, value_t y) { return dist(x, y) / y; };
                leg = std::max(leg, rel(value_t(angle(pc, pa)), d / 2));
                leg_acos = std::max(leg_acos, rel(cosine_angle(pc, pa), d / 2));
                edges = std::max(
                    edges,
                    rel(area_of(pa, pb, pc, wdg(wdg(pa, pb - pa), pc - pa)), area));
                vertices = std::max(vertices,
                                    rel(area_of(pa, pb, pc, wdg(wdg(pa, pb), pc)), area));
                mvec3d_e const round = get_rotor(wdg(pc, pa), angle(pc, pa)) *
                                       get_rotor(wdg(pb, pc), angle(pb, pc)) *
                                       get_rotor(wdg(pa, pb), angle(pa, pb));
                turned = std::max(turned, rel(value_t(2.0) * nrm(log(round)), area));
                bivec3d const ab = wdg(pa, pb), bc = wdg(pb, pc), ca = wdg(pc, pa);
                girard_one = std::max(
                    girard_one, rel(value_t(angle(ab, -ca)) + value_t(angle(bc, -ab)) +
                                        value_t(angle(ca, -bc)) - value_t(pi),
                                    area));
                girard_two = std::max(girard_two,
                                      rel(value_t(angle(wdg(pa, pb), wdg(pa, pc))) +
                                              value_t(angle(wdg(pb, pc), wdg(pb, pa))) +
                                              value_t(angle(wdg(pc, pa), wdg(pc, pb))) -
                                              value_t(pi),
                                          area));
            }
            CHECK(leg < 2.0e-12);
            CHECK(edges < 2.0e-12);
            CHECK(vertices < 1.0e-9);
            CHECK(turned < 5.0e-9);
            CHECK(girard_one < 2.0e-8);
            CHECK(girard_two < 5.0e-6);
            CHECK(leg_acos > 1.0e-10); // FALSIFICATION: the arc cosine
            CHECK(vertices > 1.0e-11); // FALSIFICATION: the trivector of the vertices
            // legs 2 s and s from 0.1 down to 1e-6: the edges' form errs by the rounding
            // of the coordinates, some 1e-16 against the shorter leg
            for (value_t const s : {5.0e-2, 5.0e-3, 5.0e-4, 5.0e-5, 5.0e-6, 5.0e-7}) {
                CAPTURE(s);
                vec3d const sa = rotate(vec3d{1.0, 0.0, 0.0}, R);
                vec3d const sb = rotate(vec3d{std::cos(2 * s), std::sin(2 * s), 0.0}, R);
                vec3d const sc = rotate(vec3d{std::cos(s), 0.0, std::sin(s)}, R);
                value_t const exact =
                    value_t(2.0) * std::atan(std::tan(s) * std::tan(s / 2));
                CHECK(dist(area_of(sa, sb, sc, wdg(wdg(sa, sb - sa), sc - sa)), exact) /
                          exact <
                      1.0e-15 / s);
            }

            // a side 1e-6 short of a half turn
            value_t const e = 1.0e-6;
            vec3d const q = rotate(
                vec3d{std::cos(value_t(pi) - e), std::sin(value_t(pi) - e), 0.0}, R);
            CHECK(dist(two_part_angle(a, q), value_t(pi) - e) < 1.0e-14);
            CHECK(dist(angle(a, q), value_t(pi) - e) < 1.0e-14);
            // FALSIFICATION: the arc cosine (measured at least 6.7e-11)
            CHECK(dist(cosine_angle(a, q), value_t(pi) - e) > 1.0e-13);
            // 1e-8 short: the rotor a q lies within 64 eps of -1, where log() reads the
            // generator of -(a q), the remainder to a half turn (measured 4.1e-17
            // / 3.1e-17)
            value_t const e8 = 1.0e-8;
            vec3d const q8 = rotate(
                vec3d{std::cos(value_t(pi) - e8), std::sin(value_t(pi) - e8), 0.0}, R);
            CHECK(dist(two_part_angle(a, q8), value_t(pi) - e8) < 1.0e-14);
            CHECK(dist(nrm(log(a * q8)), e8) < 1.0e-15);
        }
        // distance and azimuth on a sphere
        auto const place = [](value_t lat, value_t lon) {
            return vec3d{std::cos(lat) * std::cos(lon), std::cos(lat) * std::sin(lon),
                         std::sin(lat)};
        };
        coordinates h{2026122207u};
        std::vector<std::array<value_t, 4>> pairs{
            {deg2rad(52.0 + 31.0 / 60.0 + 12.0 / 3600.0),
             deg2rad(13.0 + 24.0 / 60.0 + 36.0 / 3600.0), deg2rad(40.0 + 25.0 / 60.0),
             deg2rad(-(3.0 + 43.0 / 60.0))}};
        for (int k = 0; k < 6; ++k) {
            pairs.push_back({value_t(pi / 2.0) * h.next(), value_t(pi) * h.next(),
                             value_t(pi / 2.0) * h.next(), value_t(pi) * h.next()});
        }
        vec3d const n = e3_3d;
        for (size_t k = 0; k < pairs.size(); ++k) {
            CAPTURE(k);
            auto const [f1, l1, f2, l2] = pairs[k];
            vec3d const p1 = place(f1, l1), p2 = place(f2, l2);
            value_t const dl = l2 - l1;
            value_t const sf = std::sin((f2 - f1) / 2), sl = std::sin(dl / 2);
            value_t const haversine =
                value_t(2.0) *
                std::asin(std::sqrt(sf * sf + std::cos(f1) * std::cos(f2) * sl * sl));
            value_t const azimuth_ref = std::atan2(
                std::sin(dl) * std::cos(f2),
                std::cos(f1) * std::sin(f2) - std::sin(f1) * std::cos(f2) * std::cos(dl));
            CHECK(dist(angle(p1, p2), haversine) < 1.0e-14);
            CHECK(dist(angle(wdg(n, p1), wdg(n, p2)),
                       std::abs(std::remainder(dl, value_t(2.0 * pi)))) < 1.0e-14);
            value_t const side = bracket(n, p1, p2) >= 0.0 ? 1.0 : -1.0;
            value_t const azimuth = side * angle(wdg(p1, n), wdg(p1, p2));
            CHECK(dist(azimuth, azimuth_ref) < 1.0e-14);
            if (k == 0) {
                // Berlin to Madrid departs west of south
                CHECK(dist(azimuth, value_t(-2.2550339)) < 1.0e-7);
                CHECK(dist(angle(p1, p2), value_t(0.29353225)) < 1.0e-8);
                // FALSIFICATION: the azimuth unsigned (misses by 4.5)
                CHECK(dist(angle(wdg(p1, n), wdg(p1, p2)), azimuth_ref) > 1.0);
            }
        }
    }

} // TEST_SUITE("EGA literature: spherical trigonometry")
