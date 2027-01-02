#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// Linear maps carried to every grade (ga_usr_linear_maps.hpp): the exomorphism law, the
// determinant, composition, the transpose between complements, the adjugate and the
// inverse, and a motor's map against move3dp / move2dp (H&S (3-1.7b), (3-1.17a),
// (3-1.21a), with complements in the place of products with I^-1)
/////////////////////////////////////////////////////////////////////////////////////////

#include <algorithm> // std::max
#include <array>
#include <cmath>
#include <cstdint>

#include "doctest/doctest.h"

#include "ga/ga_pga.hpp"
#include "ga_test_tolerance.hpp" // scaled_tol

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::pga; // use specific operations of PGA (Projective GA)

namespace linear_maps {

// a portable generator of numbers in [-1, 1) (the std distributions differ between
// standard libraries)
struct draws {
    std::uint64_t state;
    value_t next()
    {
        state = state * 6364136223846793005u + 1442695040888963407u;
        return value_t(double(state >> 11) * 0x1.0p-52 - 1.0);
    }
    template <size_t N> std::array<std::array<value_t, N>, N> matrix()
    {
        std::array<std::array<value_t, N>, N> m{};
        for (auto& r : m)
            for (auto& x : r)
                x = next();
        return m;
    }
    // a well-conditioned map: 2 Id plus half a random matrix
    template <size_t N> std::array<std::array<value_t, N>, N> regular()
    {
        auto m = matrix<N>();
        for (size_t i = 0; i < N; ++i)
            for (size_t j = 0; j < N; ++j)
                m[i][j] = value_t(0.5) * m[i][j] + (i == j ? value_t(2.0) : value_t(0.0));
        return m;
    }
    vec3dp v3dp() { return vec3dp{next(), next(), next(), next()}; }
    vec2dp v2dp() { return vec2dp{next(), next(), next()}; }
    vec3d v3d() { return vec3d{next(), next(), next()}; }
};

// the size of an object: the square root of its coefficients' squares
inline value_t cn(vec3dp const& v)
{
    return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z + v.w * v.w);
}
inline value_t cn(bivec3dp const& B)
{
    return std::sqrt(B.vx * B.vx + B.vy * B.vy + B.vz * B.vz + B.mx * B.mx + B.my * B.my +
                     B.mz * B.mz);
}
inline value_t cn(trivec3dp const& t)
{
    return std::sqrt(t.x * t.x + t.y * t.y + t.z * t.z + t.w * t.w);
}
inline value_t cn(vec2dp const& v)
{
    return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}
inline value_t cn(bivec2dp const& B)
{
    return std::sqrt(B.x * B.x + B.y * B.y + B.z * B.z);
}
inline value_t cn(vec3d const& v) { return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z); }
inline value_t cn(bivec3d const& B)
{
    return std::sqrt(B.x * B.x + B.y * B.y + B.z * B.z);
}

// the difference of two objects relative to the larger of their sizes (at least 1)
template <typename A> value_t rel(A const& a, A const& b)
{
    return cn(a - b) / std::max({cn(a), cn(b), value_t(1.0)});
}
inline value_t rel(value_t a, value_t b)
{
    return std::abs(a - b) / std::max({std::abs(a), std::abs(b), value_t(1.0)});
}

// a determinant by elimination with partial pivoting, independent of the wedge
template <size_t N> value_t det_by_elimination(std::array<std::array<value_t, N>, N> a)
{
    value_t d(1.0);
    for (size_t c = 0; c < N; ++c) {
        size_t p = c;
        for (size_t r = c + 1; r < N; ++r)
            if (std::abs(a[r][c]) > std::abs(a[p][c])) p = r;
        if (a[p][c] == value_t(0.0)) return value_t(0.0);
        if (p != c) {
            std::swap(a[p], a[c]);
            d = -d;
        }
        d *= a[c][c];
        for (size_t r = c + 1; r < N; ++r) {
            value_t const q = a[r][c] / a[c][c];
            for (size_t k = c; k < N; ++k)
                a[r][k] -= q * a[c][k];
        }
    }
    return d;
}

// the largest deviation of a square matrix from s times the identity
template <size_t N>
value_t off_identity(std::array<std::array<value_t, N>, N> const& m, value_t s)
{
    value_t w(0.0);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            w = std::max(w, std::abs(m[i][j] - (i == j ? s : value_t(0.0))));
    return w;
}

// a pinhole camera with its pose and intrinsics, drawn
struct pinhole {
    mvec3dp_e M;
    value_t fx, fy, cx, cy, sk;
    camera3dp cam() const { return camera3dp(M, fx, fy, cx, cy, sk); }
};
inline pinhole draw_pinhole(draws& d)
{
    mvec3dp_e const M =
        rexp(bivec3dp{value_t(0.5) * d.next(), value_t(0.5) * d.next(),
                      value_t(0.5) * d.next(), d.next(), d.next(), d.next()});
    return pinhole{M,
                   value_t(800.0) + value_t(50.0) * d.next(),
                   value_t(790.0) + value_t(50.0) * d.next(),
                   value_t(320.0) + value_t(5.0) * d.next(),
                   value_t(240.0) + value_t(5.0) * d.next(),
                   value_t(0.2) * d.next()};
}
// a point in the camera frame in front of the camera (depth 1 .. 3)
inline vec3dp front_point(draws& d)
{
    return vec3dp{value_t(0.3) * d.next(), value_t(0.3) * d.next(),
                  value_t(2.0) + d.next(), value_t(1.0)};
}
// a camera matrix, 3 x 4, drawn
inline std::array<std::array<value_t, 4>, 3> camera_matrix(draws& d)
{
    std::array<std::array<value_t, 4>, 3> P{};
    for (auto& r : P)
        for (auto& x : r)
            x = d.next();
    return P;
}

// how far a is from a POSITIVE multiple of b, relative; 2 when the multiple is negative.
// Both are scaled to size 1 first: their sizes may differ by 1e6 (a camera's ray against
// a join of unit points), and the dot product from the sizes of a + b and a - b would
// cancel catastrophically.
template <typename A> value_t positive_multiple(A const& a, A const& b)
{
    if (!(cn(a) > value_t(0.0)) || !(cn(b) > value_t(0.0))) return value_t(2.0);
    A const an = a / cn(a), bn = b / cn(b);
    value_t const cosine =
        (cn(an + bn) * cn(an + bn) - cn(an - bn) * cn(an - bn)) / value_t(4.0);
    if (!(cosine > value_t(0.0))) return value_t(2.0);
    return cn(an - cosine * bn);
}

} // namespace linear_maps

TEST_SUITE("linear maps")
{
    TEST_CASE("pga3dp / pga2dp / ega3d: a linear map's exomorphism keeps the wedge")
    {
        // f(a ^ b) == f(a) ^ f(b) for random maps and operands at every grade pair:
        // vector ^ vector, bivector ^ vector, bivector ^ bivector and vector ^ trivector
        // (non-simple bivectors included), and f(I) == det(f) I. FALSIFICATION: the image
        // of one basis bivector taken in the reversed order breaks the law.
        using namespace linear_maps;
        draws d{0x11e4a7};
        value_t w3(0.0), w2(0.0), w1(0.0);
        for (int n = 0; n < 50; ++n) {
            linear_map3dp const f(d.matrix<4>());
            vec3dp const a = d.v3dp(), b = d.v3dp(), c = d.v3dp(), e = d.v3dp();
            bivec3dp const B = wdg(a, b) + wdg(c, e), C = wdg(b, c) + wdg(e, a);
            w3 = std::max(w3, rel(apply(f, wdg(a, b)), wdg(apply(f, a), apply(f, b))));
            w3 = std::max(w3, rel(apply(f, wdg(B, c)), wdg(apply(f, B), apply(f, c))));
            w3 = std::max(w3, rel(value_t(apply(f, wdg(B, C))),
                                  value_t(wdg(apply(f, B), apply(f, C)))));
            trivec3dp const t = wdg(B, e);
            w3 = std::max(w3, rel(value_t(apply(f, wdg(a, t))),
                                  value_t(wdg(apply(f, a), apply(f, t)))));
            w3 = std::max(w3, rel(value_t(apply(f, pscalar3dp(1.0))), f.det()));

            linear_map2dp const g(d.matrix<3>());
            vec2dp const p = d.v2dp(), q = d.v2dp(), r = d.v2dp();
            w2 = std::max(w2, rel(apply(g, wdg(p, q)), wdg(apply(g, p), apply(g, q))));
            w2 = std::max(w2,
                          rel(value_t(apply(g, wdg(wdg(p, q), r))),
                              value_t(wdg(wdg(apply(g, p), apply(g, q)), apply(g, r)))));

            linear_map3d const h(d.matrix<3>());
            vec3d const u = d.v3d(), v = d.v3d(), x = d.v3d();
            w1 = std::max(
                w1, rel(apply(h, ega::wdg(u, v)), ega::wdg(apply(h, u), apply(h, v))));
            w1 = std::max(w1, rel(value_t(apply(h, ega::wdg(ega::wdg(u, v), x))),
                                  value_t(ega::wdg(ega::wdg(apply(h, u), apply(h, v)),
                                                   apply(h, x)))));
        }
        CHECK(w3 < scaled_tol(1.0e-14));
        CHECK(w2 < scaled_tol(1.0e-14));
        CHECK(w1 < scaled_tol(1.0e-14));

        // FALSIFICATION: the image of e41 as f(e1) ^ f(e4) in the place of f(e4) ^ f(e1)
        linear_map3dp const f(d.matrix<4>());
        vec3dp const a = d.v3dp(), b = d.v3dp();
        bivec3dp const L = wdg(a, b);
        bivec3dp const wrong = apply(f, L) - value_t(2.0) * L.vx * f.bivec_image(0);
        CHECK(rel(wrong, wdg(apply(f, a), apply(f, b))) > 0.01);
    }

    TEST_CASE(
        "pga3dp / pga2dp / ega3d: the determinant and the composition of linear maps")
    {
        // det(f) against elimination with pivoting, det(f g) == det(f) det(g), and the
        // composition applied at every grade equals the two maps applied in turn
        using namespace linear_maps;
        draws d{0xde7e};
        value_t wd(0.0), wc(0.0);
        for (int n = 0; n < 50; ++n) {
            auto const m = d.matrix<4>(), k = d.matrix<4>();
            linear_map3dp const f(m), g(k);
            wd = std::max(wd, rel(f.det(), det_by_elimination(m)));
            linear_map3dp const fg = compose(f, g);
            wd = std::max(wd, rel(fg.det(), f.det() * g.det()));
            vec3dp const a = d.v3dp(), b = d.v3dp(), c = d.v3dp();
            wc = std::max(wc, rel(apply(fg, a), apply(f, apply(g, a))));
            wc = std::max(wc, rel(apply(fg, wdg(a, b)), apply(f, apply(g, wdg(a, b)))));
            wc = std::max(wc, rel(apply(fg, wdg(wdg(a, b), c)),
                                  apply(f, apply(g, wdg(wdg(a, b), c)))));

            auto const m2 = d.matrix<3>(), k2 = d.matrix<3>();
            linear_map2dp const f2(m2), g2(k2);
            wd = std::max(wd, rel(f2.det(), det_by_elimination(m2)));
            wd = std::max(wd, rel(compose(f2, g2).det(), f2.det() * g2.det()));
            vec2dp const p = d.v2dp(), q = d.v2dp();
            wc = std::max(wc, rel(apply(compose(f2, g2), wdg(p, q)),
                                  apply(f2, apply(g2, wdg(p, q)))));

            auto const m3 = d.matrix<3>();
            linear_map3d const f3(m3);
            wd = std::max(wd, rel(f3.det(), det_by_elimination(m3)));
        }
        CHECK(wd < scaled_tol(1.0e-14));
        CHECK(wc < scaled_tol(1.0e-14));

        // the identity, and the matrix a map is built from comes back unchanged
        auto const m = d.matrix<4>();
        CHECK(off_identity(grade_matrix<1>(linear_map3dp{}), value_t(1.0)) == 0.0);
        CHECK(grade_matrix<1>(linear_map3dp(m)) == m);
    }

    TEST_CASE(
        "pga3dp / pga2dp / ega3d: adjugate and inverse through the transpose and the "
        "complements")
    {
        // adjugate(f)(x) = l_cmpl(transpose(f)(r_cmpl(x))) in pga3dp, cmpl on both sides
        // in pga2dp and ega3d: f(adjugate(f)(x)) == det(f) x, and the inverse undoes the
        // map at every grade. A singular map (rank 3) has an adjugate, onto its null
        // space. FALSIFICATION: the map itself in the place of its transpose.
        using namespace linear_maps;
        draws d{0xad7};
        value_t wa(0.0), wi(0.0);
        for (int n = 0; n < 50; ++n) {
            linear_map3dp const f(d.matrix<4>());
            wa = std::max(
                wa, off_identity(grade_matrix<1>(compose(f, adjugate(f))), f.det()) /
                        std::max(std::abs(f.det()), value_t(1.0)));
            linear_map3dp const fr(d.regular<4>());
            linear_map3dp const fi = inverse(fr);
            vec3dp const a = d.v3dp(), b = d.v3dp(), c = d.v3dp();
            wi = std::max(wi, rel(apply(fi, apply(fr, a)), a));
            wi = std::max(wi, rel(apply(fi, apply(fr, wdg(a, b))), wdg(a, b)));
            wi = std::max(
                wi, rel(apply(fi, apply(fr, wdg(wdg(a, b), c))), wdg(wdg(a, b), c)));

            linear_map2dp const g(d.matrix<3>());
            wa = std::max(
                wa, off_identity(grade_matrix<1>(compose(g, adjugate(g))), g.det()) /
                        std::max(std::abs(g.det()), value_t(1.0)));
            vec2dp const p = d.v2dp(), q = d.v2dp();
            linear_map2dp const gr(d.regular<3>());
            wi = std::max(wi, rel(apply(inverse(gr), apply(gr, wdg(p, q))), wdg(p, q)));

            linear_map3d const h(d.matrix<3>());
            wa = std::max(
                wa, off_identity(grade_matrix<1>(compose(h, adjugate(h))), h.det()) /
                        std::max(std::abs(h.det()), value_t(1.0)));
            vec3d const u = d.v3d(), v = d.v3d();
            linear_map3d const hr(d.regular<3>());
            wi = std::max(
                wi, rel(apply(inverse(hr), apply(hr, ega::wdg(u, v))), ega::wdg(u, v)));
        }
        CHECK(wa < scaled_tol(1.0e-14));
        // The round trip is drawn on regular maps, 2 Id plus half a random matrix: on
        // grade k it loses about the k-th power of the map's condition number, and a
        // random 4 x 4 matrix is ill-conditioned often enough -- in 50 random maps one
        // had det(f) = -3.0e-4, and the round trip of a plane through it came back to
        // 1.1e-7 (a point to 4.3e-13, a line to 1.6e-10).
        CHECK(wi < scaled_tol(1.0e-14));

        // a singular map: f(e4) == f(e1) + f(e2), so e1 + e2 - e4 spans its null space,
        // and the adjugate maps every vector onto it
        auto m = d.matrix<4>();
        for (size_t i = 0; i < 4; ++i)
            m[i][3] = m[i][0] + m[i][1];
        linear_map3dp const s(m);
        vec3dp const nul{1.0, 1.0, 0.0, -1.0};
        CHECK(cn(apply(s, nul)) < scaled_tol(1.0e-15));
        vec3dp const x = d.v3dp();
        vec3dp const ax = apply(adjugate(s), x);
        CHECK(cn(ax) > 1.0e-3); // the rank is 3, so the adjugate does not vanish
        CHECK(cn(wdg(ax, nul)) / (cn(ax) * cn(nul)) < scaled_tol(1.0e-14));
        CHECK(cn(apply(s, ax)) / cn(ax) < scaled_tol(1.0e-14));

        // An ill-conditioned map (column 4 within 1e-3 of the sum of columns 1 and 2):
        // the inverse, built by the formula at every grade, brings a plane back as well
        // as a point. FALSIFICATION: the exomorphism of the same inverse's columns --
        // long along the direction the map shortens most, their long parts cancel in the
        // wedges -- loses about one factor of the condition number per grade.
        {
            auto mb = d.regular<4>();
            for (size_t i = 0; i < 4; ++i)
                mb[i][3] = mb[i][0] + mb[i][1] + value_t(1.0e-3) * d.next();
            linear_map3dp const fb(mb);
            linear_map3dp const fbi = inverse(fb);
            linear_map3dp const wedged(fbi.vec_images());
            vec3dp const p = d.v3dp(), q = d.v3dp(), r = d.v3dp();
            trivec3dp const P = wdg(wdg(p, q), r);
            value_t const e_point = rel(apply(fbi, apply(fb, p)), p);
            value_t const e_plane = rel(apply(fbi, apply(fb, P)), P);
            value_t const e_wedged = rel(apply(wedged, apply(fb, P)), P);
            MESSAGE("det ", fb.det(), ": a point's round trip ", e_point, ", a plane's ",
                    e_plane, ", through the wedged columns ", e_wedged);
            CHECK(e_plane < 10.0 * std::max(e_point, scaled_tol(1.0e-15)));
            CHECK(e_wedged > 100.0 * e_plane);
        }

        // FALSIFICATION: the map in the place of its transpose
        linear_map3dp const f(d.matrix<4>());
        std::array<vec3dp, 4> img{};
        for (size_t j = 0; j < 4; ++j) {
            vec3dp e{};
            if (j == 0) e.x = 1.0;
            else if (j == 1) e.y = 1.0;
            else if (j == 2) e.z = 1.0;
            else e.w = 1.0;
            img[j] = l_cmpl(apply(f, r_cmpl(e)));
        }
        CHECK(off_identity(grade_matrix<1>(compose(f, linear_map3dp(img))), f.det()) >
              0.01);
    }

    TEST_CASE(
        "pga3dp / pga2dp / ega3d: a motor's or rotor's linear map moves every grade "
        "as the sandwich does")
    {
        // linear_map3dp(M) is motion_matrix(M) carried to every grade: it moves points,
        // lines and planes as move3dp does; line_matrix(M) and plane_matrix(M) are its
        // matrices on lines and planes, the plane matrix the inverse transpose of the
        // point matrix [R t; 0 1], i.e. [R 0; -(R^T t)^T 1]. pga2dp alike with move2dp,
        // ega3d with rotate.
        using namespace linear_maps;
        draws d{0x3070};
        value_t wm(0.0), wl(0.0), wp(0.0), w2(0.0), w1(0.0), wdet(0.0);
        for (int n = 0; n < 50; ++n) {
            mvec3dp_e const M = rexp(bivec3dp{d.next(), d.next(), d.next(), 2 * d.next(),
                                              2 * d.next(), 2 * d.next()});
            linear_map3dp const f(M);
            wdet = std::max(wdet, std::abs(f.det() - value_t(1.0)));
            vec3dp const a = d.v3dp(), b = d.v3dp(), c = d.v3dp();
            bivec3dp const L = wdg(a, b);
            trivec3dp const P = wdg(L, c);
            wm = std::max(wm, rel(apply(f, a), move3dp(a, M)));
            wm = std::max(wm, rel(apply(f, L), move3dp(L, M)));
            wm = std::max(wm, rel(apply(f, P), move3dp(P, M)));

            auto const lm = line_matrix(M);
            std::array<value_t, 6> const lc{L.vx, L.vy, L.vz, L.mx, L.my, L.mz};
            std::array<value_t, 6> ml{};
            for (size_t i = 0; i < 6; ++i)
                for (size_t k = 0; k < 6; ++k)
                    ml[i] += lm[i][k] * lc[k];
            bivec3dp const ML = move3dp(L, M);
            wl =
                std::max(wl, rel(bivec3dp{ml[0], ml[1], ml[2], ml[3], ml[4], ml[5]}, ML));

            auto const T = motion_matrix(M);
            auto const pm = plane_matrix(M);
            for (size_t i = 0; i < 3; ++i) {
                value_t rtt(0.0); // (R^T t)_i
                for (size_t k = 0; k < 3; ++k) {
                    wp = std::max(wp, std::abs(pm[i][k] - T[i][k]));
                    rtt += T[k][i] * T[k][3];
                }
                wp = std::max(wp, std::abs(pm[i][3]));
                wp = std::max(wp, std::abs(pm[3][i] + rtt));
            }
            wp = std::max(wp, std::abs(pm[3][3] - value_t(1.0)));

            mvec2dp_u const M2 = rexp(vec2dp{2 * d.next(), 2 * d.next(), d.next()});
            linear_map2dp const g(M2);
            vec2dp const p = d.v2dp(), q = d.v2dp();
            w2 = std::max(w2, rel(apply(g, p), move2dp(p, M2)));
            w2 = std::max(w2, rel(apply(g, wdg(p, q)), move2dp(wdg(p, q), M2)));
            auto const lm2 = line_matrix(M2);
            bivec2dp const l = wdg(p, q);
            bivec2dp const ml2{lm2[0][0] * l.x + lm2[0][1] * l.y + lm2[0][2] * l.z,
                               lm2[1][0] * l.x + lm2[1][1] * l.y + lm2[1][2] * l.z,
                               lm2[2][0] * l.x + lm2[2][1] * l.y + lm2[2][2] * l.z};
            w2 = std::max(w2, rel(ml2, move2dp(l, M2)));

            mvec3d_e const R = ega::exp(bivec3d{d.next(), d.next(), d.next()});
            linear_map3d const h(R);
            vec3d const u = d.v3d(), v = d.v3d();
            w1 = std::max(w1, rel(apply(h, u), ega::rotate(u, R)));
            w1 = std::max(w1,
                          rel(apply(h, ega::wdg(u, v)), ega::rotate(ega::wdg(u, v), R)));
        }
        CHECK(wdet < scaled_tol(1.0e-14));
        CHECK(wm < scaled_tol(1.0e-14));
        CHECK(wl < scaled_tol(1.0e-14));
        CHECK(wp < scaled_tol(1.0e-14));
        CHECK(w2 < scaled_tol(1.0e-14));
        CHECK(w1 < scaled_tol(1.0e-14));
    }

    TEST_CASE("pga3dp / pga2dp / ega3d: scalars, full multivectors and the transpose")
    {
        // a map leaves scalars alone and takes a multivector grade by grade; the
        // transpose is its adjoint in the plain sum over the components, at every grade,
        // although a projective algebra's own dot product leaves out the components with
        // e4 (e3)
        using namespace linear_maps;
        draws d{20261224u};
        value_t const tol = scaled_tol(1.0e-13);
        // the plain sum over the components, by polarization of the sum of the squares
        auto const sum = [](auto const& a, auto const& b) {
            return value_t(0.5) *
                   (hd::ga::detail::coeff_sq(a + b) - hd::ga::detail::coeff_sq(a) -
                    hd::ga::detail::coeff_sq(b));
        };
        for (int n = 0; n < 50; ++n) {
            CAPTURE(n);
            {
                LinearMap3dp<value_t> const f(d.regular<4>()), t = transpose(f);
                scalar3dp const s(d.next());
                pscalar3dp const p(d.next());
                vec3dp const v = d.v3dp(), w = d.v3dp();
                bivec3dp const B = wdg(v, d.v3dp()) + wdg(w, d.v3dp());
                bivec3dp const C = wdg(w, d.v3dp());
                trivec3dp const T = wdg(B, w), U = wdg(C, v);
                CHECK(apply(f, s) == s);
                CHECK(apply(f, mvec3dp(s, v, B, T, p)) ==
                      mvec3dp(s, apply(f, v), apply(f, B), apply(f, T), apply(f, p)));
                CHECK(rel(sum(w, apply(f, v)), sum(apply(t, w), v)) < tol);
                CHECK(rel(sum(C, apply(f, B)), sum(apply(t, C), B)) < tol);
                CHECK(rel(sum(U, apply(f, T)), sum(apply(t, U), T)) < tol);
                CHECK(rel(t.det(), f.det()) < tol);
                // FALSIFICATION: the map itself is not its own transpose
                CHECK(rel(sum(w, apply(f, v)), sum(apply(f, w), v)) > value_t(1.0e-6));
            }
            {
                LinearMap2dp<value_t> const f(d.regular<3>()), t = transpose(f);
                scalar2dp const s(d.next());
                pscalar2dp const p(d.next());
                vec2dp const v = d.v2dp(), w = d.v2dp();
                bivec2dp const B = wdg(v, w), C = wdg(w, d.v2dp());
                CHECK(apply(f, s) == s);
                CHECK(apply(f, mvec2dp(s, v, B, p)) ==
                      mvec2dp(s, apply(f, v), apply(f, B), apply(f, p)));
                CHECK(rel(sum(w, apply(f, v)), sum(apply(t, w), v)) < tol);
                CHECK(rel(sum(C, apply(f, B)), sum(apply(t, C), B)) < tol);
                CHECK(rel(t.det(), f.det()) < tol);
                CHECK(f.bivec_image(0) == apply(f, bivec2dp{1.0, 0.0, 0.0}));
                CHECK(f.bivec_image(1) == apply(f, bivec2dp{0.0, 1.0, 0.0}));
                CHECK(f.bivec_image(2) == apply(f, bivec2dp{0.0, 0.0, 1.0}));
            }
            {
                ega::LinearMap3d<value_t> const f(d.regular<3>()), t = transpose(f);
                scalar3d const s(d.next());
                pscalar3d const p(d.next());
                vec3d const v = d.v3d(), w = d.v3d();
                bivec3d const B = ega::wdg(v, w), C = ega::wdg(w, d.v3d());
                CHECK(apply(f, s) == s);
                CHECK(apply(f, mvec3d(s, v, B, p)) ==
                      mvec3d(s, apply(f, v), apply(f, B), apply(f, p)));
                CHECK(rel(sum(w, apply(f, v)), sum(apply(t, w), v)) < tol);
                CHECK(rel(sum(C, apply(f, B)), sum(apply(t, C), B)) < tol);
                CHECK(rel(t.det(), f.det()) < tol);
                CHECK(f.bivec_image(0) == apply(f, ega::e23_3d));
                CHECK(f.bivec_image(1) == apply(f, ega::e31_3d));
                CHECK(f.bivec_image(2) == apply(f, ega::e12_3d));
            }
        }
    }

    TEST_CASE("pga3dp: a pinhole camera projects points, lines and planes")
    {
        // P = K [I | 0] motion_matrix(rrev(M)): pixels against the classical projection
        // of the camera-frame point, x = fx X/Z + s Y/Z + cx, y = fy Y/Z + cy; the image
        // of a 3D line is the join of its points' images; a plane maps to the area of its
        // points' images, zero for a plane through the center. A general 3 x 4 camera
        // keeps the wedge as a linear map does.
        using namespace linear_maps;
        draws d{0xca3e7a};
        value_t w_pix(0.0), w_line(0.0), w_area(0.0), w_zero(0.0);
        for (int n = 0; n < 50; ++n) {
            pinhole const ph = draw_pinhole(d);
            camera3dp const cam = ph.cam();
            vec3dp const Xc = front_point(d);
            vec2dp const x = project(cam, move3dp(Xc, ph.M));
            value_t const u = ph.fx * Xc.x / Xc.z + ph.sk * Xc.y / Xc.z + ph.cx;
            value_t const v = ph.fy * Xc.y / Xc.z + ph.cy;
            w_pix = std::max({w_pix, std::abs(x.x / x.z - u), std::abs(x.y / x.z - v)});

            camera3dp const gen(camera_matrix(d));
            vec3dp const a = d.v3dp(), b = d.v3dp(), c = d.v3dp();
            vec2dp const pa = project(gen, a), pb = project(gen, b), pc = project(gen, c);
            w_line = std::max(w_line, rel(project(gen, wdg(a, b)), wdg(pa, pb)));
            w_area = std::max(w_area, rel(value_t(project(gen, wdg(wdg(a, b), c))),
                                          value_t(wdg(wdg(pa, pb), pc))));
            vec3dp const C = center(gen);
            trivec3dp const through = wdg(wdg(C, a), b);
            w_zero = std::max(w_zero, std::abs(value_t(project(gen, through))) /
                                          (cn(through) * cn(pa) * cn(pb) * cn(pc)));
        }
        CHECK(w_pix < scaled_tol(1.0e-11)); // pixels, the focal length ~800
        CHECK(w_line < scaled_tol(1.0e-14));
        CHECK(w_area < scaled_tol(1.0e-14));
        CHECK(w_zero < scaled_tol(1.0e-14));
    }

    TEST_CASE("pga3dp: a camera's center, a pixel's ray and an image line's plane by one "
              "formula")
    {
        // back(Y) = l_cmpl(transpose(P)(cmpl(Y))): the center (Y = 1) is P's null vector
        // by cofactors and the camera's position; the ray of an image point contains the
        // center and every point imaged there; the plane of an image line contains the
        // center and the 3D line imaged onto it. FALSIFICATION: the back-projections of a
        // camera with two matrix entries swapped miss the original center.
        using namespace linear_maps;
        draws d{0xbac4};
        value_t w_null(0.0), w_pos(0.0), w_ray(0.0), w_plane(0.0);
        auto incidence_line = [](vec3dp const& Q, bivec3dp const& L) {
            return cn(wdg(Q, L)) / (cn(Q) * cn(L));
        };
        auto incidence_plane = [](vec3dp const& Q, trivec3dp const& T) {
            return std::abs(value_t(wdg(Q, T))) / (cn(Q) * cn(T));
        };
        for (int n = 0; n < 50; ++n) {
            auto const P = camera_matrix(d);
            camera3dp const cam(P);
            vec3dp const C = center(cam);
            // the null vector by cofactors: C_j = (-1)^j det(P without column j)
            std::array<value_t, 4> cof{};
            for (size_t j = 0; j < 4; ++j) {
                std::array<std::array<value_t, 3>, 3> m{};
                for (size_t i = 0; i < 3; ++i)
                    for (size_t k = 0, col = 0; k < 4; ++k)
                        if (k != j) m[i][col++] = P[i][k];
                cof[j] =
                    (j % 2 == 0 ? value_t(1.0) : value_t(-1.0)) * det_by_elimination(m);
            }
            vec3dp const nul{cof[0], cof[1], cof[2], cof[3]};
            w_null = std::max(w_null, cn(wdg(C, nul)) / (cn(C) * cn(nul)));
            w_null = std::max(w_null, cn(project(cam, C)) / cn(C));

            vec3dp const X = d.v3dp(), X1 = d.v3dp(), X2 = d.v3dp();
            bivec3dp const ray = back_project(cam, project(cam, X));
            w_ray = std::max({w_ray, incidence_line(C, ray), incidence_line(X, ray)});
            trivec3dp const pl = back_project(cam, project(cam, wdg(X1, X2)));
            w_plane = std::max({w_plane, incidence_plane(C, pl), incidence_plane(X1, pl),
                                incidence_plane(X2, pl)});

            pinhole const ph = draw_pinhole(d);
            vec3dp const pos = unitize(move3dp(O_3dp, ph.M));
            w_pos = std::max(w_pos, cn(unitize(center(ph.cam())) - pos));
        }
        CHECK(w_null < scaled_tol(1.0e-14));
        CHECK(w_pos < scaled_tol(1.0e-14)); // m, positions within 2 m of the origin
        CHECK(w_ray < scaled_tol(1.0e-14));
        CHECK(w_plane < scaled_tol(1.0e-14));

        // FALSIFICATION: two entries of the matrix swapped
        auto P = camera_matrix(d);
        camera3dp const cam(P);
        std::swap(P[0][0], P[0][1]);
        camera3dp const wrong(P);
        vec3dp const X = d.v3dp();
        CHECK(incidence_line(center(cam), back_project(wrong, project(cam, X))) > 0.01);
    }

    TEST_CASE(
        "pga3dp: a camera's orientation -- in front, the center, a ray into the scene")
    {
        // With the matrix's sign chosen so that its left 3 x 3 block has a positive
        // determinant (a pinhole camera has fx fy), a point in front of the camera has a
        // positive image weight and one behind a negative one; the center has a positive
        // weight; the ray of an image point of positive weight is a positive multiple of
        // wdg(center, X) for a point X in front, and the plane of wdg(x1, x2) of
        // wdg(wdg(center, X1), X2). A negated matrix is the same camera. FALSIFICATION:
        // r_cmpl in the place of l_cmpl gives the center a negative weight.
        using namespace linear_maps;
        draws d{0x0e1e};
        int front = 0, behind = 0, center_pos = 0, n_cams = 0;
        value_t w_ray(0.0), w_plane(0.0), w_neg(0.0);
        for (int n = 0; n < 50; ++n, ++n_cams) {
            pinhole const ph = draw_pinhole(d);
            camera3dp const cam = ph.cam();
            vec3dp const Xc = front_point(d), Xc2 = front_point(d);
            vec3dp const X = move3dp(Xc, ph.M), X2 = move3dp(Xc2, ph.M);
            vec3dp const Xb = move3dp(vec3dp{Xc.x, Xc.y, -Xc.z, value_t(1.0)}, ph.M);
            if (project(cam, X).z > value_t(0.0)) ++front;
            if (project(cam, Xb).z < value_t(0.0)) ++behind;
            vec3dp const C = center(cam);
            if (C.w > value_t(0.0)) ++center_pos;
            vec3dp const Cu = unitize(C);
            w_ray = std::max(
                w_ray, positive_multiple(back_project(cam, project(cam, X)), wdg(Cu, X)));
            bivec2dp const l = wdg(project(cam, X), project(cam, X2));
            w_plane = std::max(
                w_plane, positive_multiple(back_project(cam, l), wdg(wdg(Cu, X), X2)));
            // the negated matrix: the same pixels, the same center
            auto P = cam.matrix();
            for (auto& r : P)
                for (auto& e : r)
                    e = -e;
            camera3dp const neg(P);
            w_neg = std::max(w_neg, rel(project(neg, X), project(cam, X)));
            w_neg = std::max(w_neg, rel(center(neg), C));
        }
        CHECK(front == n_cams);
        CHECK(behind == n_cams);
        CHECK(center_pos == n_cams);
        CHECK(w_ray < scaled_tol(1.0e-13));
        CHECK(w_plane < scaled_tol(1.0e-13));
        CHECK(w_neg == 0.0);

        // FALSIFICATION: r_cmpl in the place of l_cmpl
        camera3dp const cam = draw_pinhole(d).cam();
        auto const P = cam.matrix();
        std::array<vec3dp, 3> row{};
        for (size_t i = 0; i < 3; ++i)
            row[i] = vec3dp{P[i][0], P[i][1], P[i][2], P[i][3]};
        CHECK(r_cmpl(wdg(wdg(row[2], row[1]), row[0])).w < 0.0);
        CHECK(l_cmpl(wdg(wdg(row[2], row[1]), row[0])).w > 0.0);
    }
}
