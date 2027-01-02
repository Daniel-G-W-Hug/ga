#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// How transform (CGA) moves one object, and many objects by one motor.
//
// A conformal motion of the plane or of space is a Moebius map of the points x,
//
//     x -> (a x + b) (c x + d)^-1,
//
// in the plane with complex numbers, x = x1 + i x2, and in space with quaternions,
// x = x1 i + x2 j + x3 k. So a motor is a 2 x 2 matrix A = (a b; c d) of them: b is the
// translation, a and d hold the turn and the dilation, c the transversion. The motors'
// product ⟇ is the product of their matrices, and M ⟇ X ⟇ rrev(M) is, for ANY numbers in
// M and X,
//
//     S -> A S A*     (A* the transposed conjugate),
//
// where the object X is a matrix S too. A round point (x, 1), its center x and its
// radius r, is the Hermitian S = (x x* + r^2  x; x*  1), which is where the null basis
// comes from: the diagonal of S holds twice the coefficient of the last basis vector and
// the coefficient of the one before it. Of S only what fixes it is computed, and the
// factors 2 are kept out of the result: 40 multiplications for a round point or a circle
// of the plane where the two products take 96, 104 for a round point or a sphere in space
// where they take 336.
//
// The structs *_map* move one object, conformal_matrix* the objects of a list: there the
// motor's matrix for that kind of object is built once (see ga_versor_matrices.hpp).
//
// Everything here is in hd::ga::detail, out of the binding generator's scan.
/////////////////////////////////////////////////////////////////////////////////////////

#include <array>       // std::array
#include <cstddef>     // std::size_t
#include <type_traits> // std::is_same_v

#include "ga_versor_matrices.hpp" // HD_GA_FORCE_INLINE, apply_to_all

#include "type_t/ga_mvec2dc_e.hpp" // MVec2dc_E
#include "type_t/ga_mvec3dc_u.hpp" // MVec3dc_U
#include "type_t/ga_type2dc.hpp"   // Vec2dc, BiVec2dc, TriVec2dc
#include "type_t/ga_type3dc.hpp"   // Vec3dc, BiVec3dc, TriVec3dc, QuadVec3dc

namespace hd::ga::detail {

// A matrix for the coefficients of the objects X of a list, k[column][row]. Over an array
// and with the sum of a row as one expression: written out row by row, GCC 16 makes no
// vector instructions of a 10 x 10 matrix (7.7 ns for 3.9)
template <typename T, typename X, std::size_t n> struct coefficient_matrix {
    std::array<std::array<T, n>, n> k;

    template <typename Y> HD_GA_FORCE_INLINE constexpr X operator()(Y const& v) const
    {
        static_assert(n == 4 || n == 5 || n == 6 || n == 10);
        T r[n];
        for (std::size_t i = 0; i < n; ++i) {
            if constexpr (n == 4)
                r[i] = k[0][i] * v.x + k[1][i] * v.y + k[2][i] * v.z + k[3][i] * v.w;
            else if constexpr (n == 5)
                r[i] = k[0][i] * v.x + k[1][i] * v.y + k[2][i] * v.z + k[3][i] * v.w +
                       k[4][i] * v.u;
            else if constexpr (n == 6)
                r[i] = k[0][i] * v.vx + k[1][i] * v.vy + k[2][i] * v.vz + k[3][i] * v.mx +
                       k[4][i] * v.my + k[5][i] * v.mz;
            else
                r[i] = k[0][i] * v.vx + k[1][i] * v.vy + k[2][i] * v.vz + k[3][i] * v.mx +
                       k[4][i] * v.my + k[5][i] * v.mz + k[6][i] * v.px + k[7][i] * v.py +
                       k[8][i] * v.pz + k[9][i] * v.pw;
        }
        if constexpr (n == 4) return X(r[0], r[1], r[2], r[3]);
        else if constexpr (n == 5) return X(r[0], r[1], r[2], r[3], r[4]);
        else if constexpr (n == 6) return X(r[0], r[1], r[2], r[3], r[4], r[5]);
        else return X(r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8], r[9]);
    }
};

/////////////////////////////////////////////////////////////////////////////////////////
// CGA2DC: a motor M = c0 + (c1, c2, c3) (e31, e32, e12) + (c4, c5, c6) (e14, e24, e34)
//                     + c7 e1234
/////////////////////////////////////////////////////////////////////////////////////////

// X -> M ⟇ X ⟇ rrev(M) for a round point, a circle or a dipole X
template <typename T> struct moebius_map2dc {
    // the matrix A, complex; (hr, hi) is half of b
    T ar, ai, hr, hi, br, bi, cr, ci, dr, di;

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit moebius_map2dc(MVec2dc_E<U> const& M) :
        ar(M.c7 - M.c3), ai(M.c0 - M.c6), hr(-M.c5), hi(M.c4), br(hr + hr), bi(hi + hi),
        cr(-M.c2), ci(-M.c1), dr(M.c7 + M.c3), di(M.c0 + M.c6)
    {
    }

    // a round point: S = (2w  x + i y; x - i y  z)
    template <typename U>
    HD_GA_FORCE_INLINE constexpr Vec2dc<T> operator()(Vec2dc<U> const& v) const
    {
        hermitian const s = moved({T(v.w), T(v.x), T(v.y), T(v.z)});
        return Vec2dc<T>(s.pr, s.pi, s.q, s.h);
    }

    // a circle or a line: S = (2z  y - i x; y + i x  w)
    template <typename U>
    HD_GA_FORCE_INLINE constexpr TriVec2dc<T> operator()(TriVec2dc<U> const& t) const
    {
        hermitian const s = moved({T(t.z), T(t.y), T(-t.x), T(t.w)});
        return TriVec2dc<T>(-s.pi, s.pr, s.h, s.q);
    }

    // a dipole: the traceless F = (f 2g; h -f) -> A F adj(A), with f = vz + i mz,
    // g = my - i mx, h = vy + i vx
    template <typename U>
    HD_GA_FORCE_INLINE constexpr BiVec2dc<T> operator()(BiVec2dc<U> const& B) const
    {
        T const fr = B.vz, fi = B.mz, gr = B.my, gi = -B.mx, kr = B.vy, ki = B.vx;
        T const er = gr + gr, ei = gi + gi;
        // A F = (q1  2 q2; q3  q4)
        T const q1r = ar * fr - ai * fi + br * kr - bi * ki;
        T const q1i = ar * fi + ai * fr + br * ki + bi * kr;
        T const q2r = ar * gr - ai * gi - hr * fr + hi * fi;
        T const q2i = ar * gi + ai * gr - hr * fi - hi * fr;
        T const q3r = cr * fr - ci * fi + dr * kr - di * ki;
        T const q3i = cr * fi + ci * fr + dr * ki + di * kr;
        T const q4r = cr * er - ci * ei - dr * fr + di * fi;
        T const q4i = cr * ei + ci * er - dr * fi - di * fr;
        // A F adj(A)
        return BiVec2dc<T>(q3r * di + q3i * dr - q4r * ci - q4i * cr,
                           q3r * dr - q3i * di - q4r * cr + q4i * ci,
                           q3r * br - q3i * bi - q4r * ar + q4i * ai,
                           q1r * hi + q1i * hr - q2r * ai - q2i * ar,
                           q2r * ar - q2i * ai - q1r * hr + q1i * hi,
                           q3r * bi + q3i * br - q4r * ai - q4i * ar);
    }

  private:

    struct hermitian { // S = (2h  p; p*  q), h and q real
        T h, pr, pi, q;
    };

    // A S A*
    HD_GA_FORCE_INLINE constexpr hermitian moved(hermitian const& s) const
    {
        T const g = s.h + s.h;
        // A S = (2 u1  u2; u3  u4)
        T const u1r = ar * s.h + hr * s.pr + hi * s.pi;
        T const u1i = ai * s.h + hi * s.pr - hr * s.pi;
        T const u2r = ar * s.pr - ai * s.pi + br * s.q;
        T const u2i = ai * s.pr + ar * s.pi + bi * s.q;
        T const u3r = cr * g + dr * s.pr + di * s.pi;
        T const u3i = ci * g + di * s.pr - dr * s.pi;
        T const u4r = cr * s.pr - ci * s.pi + dr * s.q;
        T const u4i = ci * s.pr + cr * s.pi + di * s.q;
        return {u1r * ar + u1i * ai + u2r * hr + u2i * hi,
                u3r * ar + u3i * ai + u4r * br + u4i * bi,
                u3r * ai - u3i * ar + u4r * bi - u4i * br,
                u3r * cr + u3i * ci + u4r * dr + u4i * di};
    }
};

// The same as a matrix, for many objects: 4 x 4 for round points, and for circles and
// lines
template <typename T, typename X>
struct conformal_matrix2dc : coefficient_matrix<T, X, 4> {

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit conformal_matrix2dc(MVec2dc_E<U> const& M) :
        conformal_matrix2dc(moebius_map2dc<T>(M))
    {
    }

  private:

    HD_GA_FORCE_INLINE constexpr explicit conformal_matrix2dc(moebius_map2dc<T> const& A)
    {
        T const cr2 = A.cr + A.cr, ci2 = A.ci + A.ci;
        T const aa = A.ar * A.ar + A.ai * A.ai, bb = A.br * A.hr + A.bi * A.hi;
        T const cc = cr2 * A.cr + ci2 * A.ci, dd = A.dr * A.dr + A.di * A.di;
        // a b*, 2 c d*, 2 a c*, b d*, a d*, b c*
        T const abr = A.ar * A.br + A.ai * A.bi, abi = A.ai * A.br - A.ar * A.bi;
        T const cdr = cr2 * A.dr + ci2 * A.di, cdi = ci2 * A.dr - cr2 * A.di;
        T const acr = A.ar * cr2 + A.ai * ci2, aci = A.ai * cr2 - A.ar * ci2;
        T const bdr = A.br * A.dr + A.bi * A.di, bdi = A.bi * A.dr - A.br * A.di;
        T const adr = A.ar * A.dr + A.ai * A.di, adi = A.ai * A.dr - A.ar * A.di;
        T const bcr = A.br * A.cr + A.bi * A.ci, bci = A.bi * A.cr - A.br * A.ci;
        auto& k = this->k;
        if constexpr (std::is_same_v<X, Vec2dc<T>>) {
            k[0] = {adr + bcr, adi + bci, cdr, abr};
            k[1] = {bci - adi, adr - bcr, -cdi, -abi};
            k[2] = {bdr, bdi, dd, bb};
            k[3] = {acr, aci, cc, aa};
        }
        else {
            k[0] = {adr - bcr, adi - bci, abi, cdi};
            k[1] = {-adi - bci, adr + bcr, abr, cdr};
            k[2] = {-aci, acr, aa, cc};
            k[3] = {-bdi, bdr, bb, dd};
        }
    }
};

// 6 x 6 for dipoles, from the complex 3 x 3 matrix that acts on f, g and h of
// moebius_map2dc
template <typename T>
struct conformal_matrix_bivec2dc : coefficient_matrix<T, BiVec2dc<T>, 6> {

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit conformal_matrix_bivec2dc(
        MVec2dc_E<U> const& M) : conformal_matrix_bivec2dc(moebius_map2dc<T>(M))
    {
    }

  private:

    HD_GA_FORCE_INLINE constexpr explicit conformal_matrix_bivec2dc(
        moebius_map2dc<T> const& A)
    {
        T const cr2 = A.cr + A.cr, ci2 = A.ci + A.ci;
        // f -> (a d + b c) f - 2 a c g + b d h
        T const ffr = A.ar * A.dr - A.ai * A.di + A.br * A.cr - A.bi * A.ci;
        T const ffi = A.ar * A.di + A.ai * A.dr + A.br * A.ci + A.bi * A.cr;
        T const fgr = A.ai * ci2 - A.ar * cr2, fgi = -A.ar * ci2 - A.ai * cr2;
        T const fhr = A.br * A.dr - A.bi * A.di, fhi = A.br * A.di + A.bi * A.dr;
        // g -> -a b f + a^2 g - b^2/2 h
        T const gfr = A.ai * A.bi - A.ar * A.br, gfi = -A.ar * A.bi - A.ai * A.br;
        T const ggr = A.ar * A.ar - A.ai * A.ai, ggi = (A.ar + A.ar) * A.ai;
        T const ghr = A.bi * A.hi - A.br * A.hr, ghi = -A.br * A.bi;
        // h -> 2 c d f - 2 c^2 g + d^2 h
        T const hfr = cr2 * A.dr - ci2 * A.di, hfi = cr2 * A.di + ci2 * A.dr;
        T const hgr = ci2 * A.ci - cr2 * A.cr, hgi = -cr2 * ci2;
        T const hhr = A.dr * A.dr - A.di * A.di, hhi = (A.dr + A.dr) * A.di;
        // f = vz + i mz, g = my - i mx, h = vy + i vx
        auto& k = this->k;
        k[0] = {hhr, -hhi, -fhi, -ghr, -ghi, fhr};
        k[1] = {hhi, hhr, fhr, -ghi, ghr, fhi};
        k[2] = {hfi, hfr, ffr, -gfi, gfr, ffi};
        k[3] = {-hgr, hgi, fgi, ggr, ggi, -fgr};
        k[4] = {hgi, hgr, fgr, -ggi, ggr, fgi};
        k[5] = {hfr, -hfi, -ffi, -gfr, -gfi, ffr};
    }
};

/////////////////////////////////////////////////////////////////////////////////////////
// CGA3DC: a motor M = (c0, ..., c4) (e1, e2, e3, e4, e5)
//                     + (c5, c6, c7) (e415, e425, e435)
//                     + (c8, c9, c10) (e235, e315, e125)
//                     + (c11, c12, c13) (e423, e431, e412) + c14 e321 + c15 e12345
//
// The units i, j, k are the lines through the origin along the axes, e415, e425, e435.
/////////////////////////////////////////////////////////////////////////////////////////

// a quaternion w + x i + y j + z k, and the sums of two products that the maps below are
// made of, each written as one expression
template <typename T> struct quaternion {
    T w, x, y, z;
};

template <typename T> struct imaginary {
    T x, y, z;
};

// a s + b v for a real s and an imaginary v
template <typename T>
HD_GA_FORCE_INLINE constexpr quaternion<T>
sum_rv(quaternion<T> const& a, T s, quaternion<T> const& b, imaginary<T> const& v)
{
    return {a.w * s - b.x * v.x - b.y * v.y - b.z * v.z,
            a.x * s + b.w * v.x + b.y * v.z - b.z * v.y,
            a.y * s + b.w * v.y + b.z * v.x - b.x * v.z,
            a.z * s + b.w * v.z + b.x * v.y - b.y * v.x};
}

// a v + b q for an imaginary v
template <typename T>
HD_GA_FORCE_INLINE constexpr quaternion<T>
sum_vq(quaternion<T> const& a, imaginary<T> const& v, quaternion<T> const& b,
       quaternion<T> const& q)
{
    return {
        b.w * q.w - b.x * q.x - b.y * q.y - b.z * q.z - a.x * v.x - a.y * v.y - a.z * v.z,
        b.w * q.x + b.x * q.w + b.y * q.z - b.z * q.y + a.w * v.x + a.y * v.z - a.z * v.y,
        b.w * q.y - b.x * q.z + b.y * q.w + b.z * q.x + a.w * v.y + a.z * v.x - a.x * v.z,
        b.w * q.z + b.x * q.y - b.y * q.x + b.z * q.w + a.w * v.z + a.x * v.y -
            a.y * v.x};
}

// the real part of a b* + c d*
template <typename T>
HD_GA_FORCE_INLINE constexpr T real_sum(quaternion<T> const& a, quaternion<T> const& b,
                                        quaternion<T> const& c, quaternion<T> const& d)
{
    return a.w * b.w + a.x * b.x + a.y * b.y + a.z * b.z + c.w * d.w + c.x * d.x +
           c.y * d.y + c.z * d.z;
}

// the imaginary part of a b* + c d*
template <typename T>
HD_GA_FORCE_INLINE constexpr imaginary<T>
imag_sum(quaternion<T> const& a, quaternion<T> const& b, quaternion<T> const& c,
         quaternion<T> const& d)
{
    return {a.x * b.w - a.w * b.x + a.z * b.y - a.y * b.z + c.x * d.w - c.w * d.x +
                c.z * d.y - c.y * d.z,
            a.y * b.w - a.w * b.y + a.x * b.z - a.z * b.x + c.y * d.w - c.w * d.y +
                c.x * d.z - c.z * d.x,
            a.z * b.w - a.w * b.z + a.y * b.x - a.x * b.y + c.z * d.w - c.w * d.z +
                c.y * d.x - c.x * d.y};
}

// X -> M ⟇ X ⟇ rrev(M) for a round point, a sphere, a circle or a dipole X
template <typename T> struct moebius_map3dc {
    // the matrix A, of quaternions; h is half of b
    quaternion<T> a, h, b, c, d;

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit moebius_map3dc(MVec3dc_U<U> const& M) :
        a{T(M.c15 + M.c14), T(M.c5 + M.c0), T(M.c6 + M.c1), T(M.c7 + M.c2)},
        h{T(M.c4), T(M.c8), T(M.c9), T(M.c10)},
        b{h.w + h.w, h.x + h.x, h.y + h.y, h.z + h.z},
        c{T(M.c3), T(M.c11), T(M.c12), T(M.c13)},
        d{T(M.c15 - M.c14), T(M.c5 - M.c0), T(M.c6 - M.c1), T(M.c7 - M.c2)}
    {
    }

    // a round point: S = (2u  p; -p  w), p = x i + y j + z k
    template <typename U>
    HD_GA_FORCE_INLINE constexpr Vec3dc<T> operator()(Vec3dc<U> const& v) const
    {
        hermitian const s = moved({T(v.u), {T(v.x), T(v.y), T(v.z)}, T(v.w)});
        return Vec3dc<T>(s.p.x, s.p.y, s.p.z, s.q, s.h);
    }

    // a sphere or a plane: S = (2w  -p; p  u)
    template <typename U>
    HD_GA_FORCE_INLINE constexpr QuadVec3dc<T> operator()(QuadVec3dc<U> const& Q) const
    {
        hermitian const s = moved({T(Q.w), {T(-Q.x), T(-Q.y), T(-Q.z)}, T(Q.u)});
        return QuadVec3dc<T>(-s.p.x, -s.p.y, -s.p.z, s.h, s.q);
    }

    // a circle or a line: S = (2m  q; -q*  p), q = pw + vx i + vy j + vz k
    template <typename U>
    HD_GA_FORCE_INLINE constexpr TriVec3dc<T> operator()(TriVec3dc<U> const& t) const
    {
        skew const s = moved({{T(t.mx), T(t.my), T(t.mz)},
                              {T(t.pw), T(t.vx), T(t.vy), T(t.vz)},
                              {T(t.px), T(t.py), T(t.pz)}});
        return TriVec3dc<T>(s.q.x, s.q.y, s.q.z, s.h.x, s.h.y, s.h.z, s.p.x, s.p.y, s.p.z,
                            s.q.w);
    }

    // a dipole or a flat point: S = (2p  q; -q*  v), q = -pw + mx i + my j + mz k
    template <typename U>
    HD_GA_FORCE_INLINE constexpr BiVec3dc<T> operator()(BiVec3dc<U> const& B) const
    {
        skew const s = moved({{T(B.px), T(B.py), T(B.pz)},
                              {T(-B.pw), T(B.mx), T(B.my), T(B.mz)},
                              {T(B.vx), T(B.vy), T(B.vz)}});
        return BiVec3dc<T>(s.p.x, s.p.y, s.p.z, s.q.x, s.q.y, s.q.z, s.h.x, s.h.y, s.h.z,
                           -s.q.w);
    }

  private:

    struct hermitian { // S = (2h  p; p*  q), h and q real, p imaginary
        T h;
        imaginary<T> p;
        T q;
    };

    struct skew { // S = (2h  q; -q*  p), h and p imaginary
        imaginary<T> h;
        quaternion<T> q;
        imaginary<T> p;
    };

    // A S A*
    HD_GA_FORCE_INLINE constexpr hermitian moved(hermitian const& s) const
    {
        imaginary<T> const n{-s.p.x, -s.p.y, -s.p.z};
        // A S = (2 u1  u2; u3  u4)
        quaternion<T> const u1 = sum_rv(a, s.h, h, n), u2 = sum_rv(b, s.q, a, s.p);
        quaternion<T> const u3 = sum_rv(c, T(s.h + s.h), d, n),
                            u4 = sum_rv(d, s.q, c, s.p);
        imaginary<T> const m = imag_sum(a, u3, b, u4);
        return {real_sum(u1, a, u2, h), m, real_sum(u3, c, u4, d)};
    }

    HD_GA_FORCE_INLINE constexpr skew moved(skew const& s) const
    {
        quaternion<T> const n{-s.q.w, s.q.x, s.q.y, s.q.z}; // -q*
        imaginary<T> const g{s.h.x + s.h.x, s.h.y + s.h.y, s.h.z + s.h.z};
        // A S = (2 u1  u2; u3  u4)
        quaternion<T> const u1 = sum_vq(a, s.h, h, n), u2 = sum_vq(b, s.p, a, s.q);
        quaternion<T> const u3 = sum_vq(c, g, d, n), u4 = sum_vq(d, s.p, c, s.q);
        imaginary<T> const m = imag_sum(u3, a, u4, b);
        return {imag_sum(u1, a, u2, h),
                {-real_sum(u3, a, u4, b), m.x, m.y, m.z},
                imag_sum(u3, c, u4, d)};
    }
};

// For many objects. x q y* is linear in the quaternion q: a 4 x 4 matrix m[row][column]
// of the 16 products of a number of x with one of y
template <typename T> struct quaternion_sandwich {
    T m[4][4];

    HD_GA_FORCE_INLINE constexpr quaternion_sandwich(quaternion<T> const& x,
                                                     quaternion<T> const& y)
    {
        T const ww = x.w * y.w, wx = x.w * y.x, wy = x.w * y.y, wz = x.w * y.z;
        T const xw = x.x * y.w, xx = x.x * y.x, xy = x.x * y.y, xz = x.x * y.z;
        T const yw = x.y * y.w, yx = x.y * y.x, yy = x.y * y.y, yz = x.y * y.z;
        T const zw = x.z * y.w, zx = x.z * y.x, zy = x.z * y.y, zz = x.z * y.z;
        m[0][0] = ww + xx + yy + zz;
        m[1][0] = xw - wx + zy - yz;
        m[2][0] = yw - wy + xz - zx;
        m[3][0] = zw - wz + yx - xy;
        m[0][1] = wx - xw + zy - yz;
        m[1][1] = ww + xx - yy - zz;
        m[2][1] = zw + wz + yx + xy;
        m[3][1] = zx + xz - yw - wy;
        m[0][2] = wy - yw + xz - zx;
        m[1][2] = yx + xy - zw - wz;
        m[2][2] = ww - xx + yy - zz;
        m[3][2] = xw + wx + zy + yz;
        m[0][3] = wz - zw + yx - xy;
        m[1][3] = yw + wy + zx + xz;
        m[2][3] = zy + yz - xw - wx;
        m[3][3] = ww - xx - yy + zz;
    }
};

// the real part of x y*
template <typename T>
HD_GA_FORCE_INLINE constexpr T real_part(quaternion<T> const& x, quaternion<T> const& y)
{
    return x.w * y.w + x.x * y.x + x.y * y.y + x.z * y.z;
}

// the imaginary part of x y*
template <typename T>
HD_GA_FORCE_INLINE constexpr imaginary<T> imag_part(quaternion<T> const& x,
                                                    quaternion<T> const& y)
{
    return {x.x * y.w - x.w * y.x + x.z * y.y - x.y * y.z,
            x.y * y.w - x.w * y.y + x.x * y.z - x.z * y.x,
            x.z * y.w - x.w * y.z + x.y * y.x - x.x * y.y};
}

// the real parts of x i y*, x j y* and x k y*
template <typename T>
HD_GA_FORCE_INLINE constexpr imaginary<T> real_parts(quaternion<T> const& x,
                                                     quaternion<T> const& y)
{
    return {x.w * y.x - x.x * y.w + x.z * y.y - x.y * y.z,
            x.w * y.y - x.y * y.w + x.x * y.z - x.z * y.x,
            x.w * y.z - x.z * y.w + x.y * y.x - x.x * y.y};
}

// 5 x 5 for round points, and for spheres and planes
template <typename T, typename X>
struct conformal_matrix3dc : coefficient_matrix<T, X, 5> {

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit conformal_matrix3dc(MVec3dc_U<U> const& M) :
        conformal_matrix3dc(moebius_map3dc<T>(M))
    {
    }

  private:

    HD_GA_FORCE_INLINE constexpr explicit conformal_matrix3dc(moebius_map3dc<T> const& A)
    {
        quaternion<T> const c2{A.c.w + A.c.w, A.c.x + A.c.x, A.c.y + A.c.y,
                               A.c.z + A.c.z};
        quaternion_sandwich<T> const ad(A.a, A.d), bc(A.b, A.c);
        T const aa = real_part(A.a, A.a), bb = real_part(A.b, A.h);
        T const cc = real_part(c2, A.c), dd = real_part(A.d, A.d);
        imaginary<T> const ab = real_parts(A.a, A.b), cd = real_parts(c2, A.d);
        imaginary<T> const ac = imag_part(A.a, c2), bd = imag_part(A.b, A.d);
        auto& k = this->k;
        if constexpr (std::is_same_v<X, Vec3dc<T>>) {
            k[0] = {ad.m[1][1] - bc.m[1][1], ad.m[2][1] - bc.m[2][1],
                    ad.m[3][1] - bc.m[3][1], cd.x, ab.x};
            k[1] = {ad.m[1][2] - bc.m[1][2], ad.m[2][2] - bc.m[2][2],
                    ad.m[3][2] - bc.m[3][2], cd.y, ab.y};
            k[2] = {ad.m[1][3] - bc.m[1][3], ad.m[2][3] - bc.m[2][3],
                    ad.m[3][3] - bc.m[3][3], cd.z, ab.z};
            k[3] = {bd.x, bd.y, bd.z, dd, bb};
            k[4] = {ac.x, ac.y, ac.z, cc, aa};
        }
        else {
            k[0] = {ad.m[1][1] - bc.m[1][1], ad.m[2][1] - bc.m[2][1],
                    ad.m[3][1] - bc.m[3][1], -ab.x, -cd.x};
            k[1] = {ad.m[1][2] - bc.m[1][2], ad.m[2][2] - bc.m[2][2],
                    ad.m[3][2] - bc.m[3][2], -ab.y, -cd.y};
            k[2] = {ad.m[1][3] - bc.m[1][3], ad.m[2][3] - bc.m[2][3],
                    ad.m[3][3] - bc.m[3][3], -ab.z, -cd.z};
            k[3] = {-ac.x, -ac.y, -ac.z, aa, cc};
            k[4] = {-bd.x, -bd.y, -bd.z, bb, dd};
        }
    }
};

// 10 x 10 for dipoles and flat points, and for circles and lines. The fields of both are
// vx, vy, vz, mx, my, mz, px, py, pz, pw; moebius_map3dc says which of them are h, q and
// p
template <typename T, typename X>
struct conformal_matrix_lines3dc : coefficient_matrix<T, X, 10> {

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit conformal_matrix_lines3dc(
        MVec3dc_U<U> const& M) : conformal_matrix_lines3dc(moebius_map3dc<T>(M))
    {
    }

  private:

    static constexpr bool circle = std::is_same_v<X, TriVec3dc<T>>;

    // where the imaginary parts of h, q and p begin; the real part of q is pw, or -pw
    static constexpr std::size_t ih = circle ? 3 : 6, iq = circle ? 0 : 3,
                                 ip = circle ? 6 : 0;

    HD_GA_FORCE_INLINE static constexpr T with_sign(T x)
    {
        if constexpr (circle) return x;
        else return -x;
    }

    HD_GA_FORCE_INLINE constexpr explicit conformal_matrix_lines3dc(
        moebius_map3dc<T> const& A)
    {
        // h -> a h a* + Im(a q b*) + 1/2 b p b*
        // q -> 2 a h c* + a q d* - b q* c* + b p d*
        // p -> 2 c h c* + 2 Im(c q d*) + d p d*
        quaternion<T> const c2{A.c.w + A.c.w, A.c.x + A.c.x, A.c.y + A.c.y,
                               A.c.z + A.c.z};
        quaternion_sandwich<T> const aa(A.a, A.a), ab(A.a, A.b), bb(A.h, A.b),
            ac(A.a, c2), ad(A.a, A.d), bc(A.b, A.c), bd(A.b, A.d), cc(c2, A.c),
            cd(c2, A.d), dd(A.d, A.d);
        auto& k = this->k;
        for (std::size_t c = 1; c < 4; ++c) {
            for (std::size_t r = 1; r < 4; ++r) {
                k[ih + c - 1][ih + r - 1] = aa.m[r][c];
                k[ih + c - 1][iq + r - 1] = ac.m[r][c];
                k[ih + c - 1][ip + r - 1] = cc.m[r][c];
                k[iq + c - 1][ih + r - 1] = ab.m[r][c];
                k[iq + c - 1][iq + r - 1] = ad.m[r][c] + bc.m[r][c];
                k[iq + c - 1][ip + r - 1] = cd.m[r][c];
                k[ip + c - 1][ih + r - 1] = bb.m[r][c];
                k[ip + c - 1][iq + r - 1] = bd.m[r][c];
                k[ip + c - 1][ip + r - 1] = dd.m[r][c];
            }
            k[ih + c - 1][9] = with_sign(ac.m[0][c]);
            k[iq + c - 1][9] = with_sign(ad.m[0][c] + bc.m[0][c]);
            k[ip + c - 1][9] = with_sign(bd.m[0][c]);
            k[9][ih + c - 1] = with_sign(ab.m[c][0]);
            k[9][iq + c - 1] = with_sign(ad.m[c][0] - bc.m[c][0]);
            k[9][ip + c - 1] = with_sign(cd.m[c][0]);
        }
        k[9][9] = ad.m[0][0] - bc.m[0][0];
    }
};

} // namespace hd::ga::detail
