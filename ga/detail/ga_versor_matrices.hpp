#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// How rotate (EGA), move2dp / move3dp (PGA) and transform (STA) move many objects by one
// versor: the matrix of the versor for each kind of object, and the two ways to apply it
// to all. In STA one object too is moved by what stands here, light_cone_rotor.
//
// A sandwich is quadratic in its versor and linear in its object, so it is a matrix that
// depends on the versor alone. Every struct below builds that matrix once, in its
// constructor, and applies it in operator(). For one object it costs more than the
// sandwich written out, so a call for one object does not use it; and it is no function
// for one object of its own (until 2027-01: rotate_opt, move*_opt, transform_opt), since
// in a loop it pays only where the compiler can prove that writing the results leaves the
// versor unchanged, and is the slowest form where it cannot.
//
// The entries are polynomials in the versor's numbers, so they hold for a versor of any
// weight: the result is scaled by its square, as the sandwich's two products scale it.
//
// Everything here is in hd::ga::detail, out of the binding generator's scan.
/////////////////////////////////////////////////////////////////////////////////////////

#include <cstddef>     // std::size_t
#include <span>        // std::span
#include <stdexcept>   // std::invalid_argument
#include <string>      // std::string
#include <type_traits> // std::is_same_v
#include <vector>      // std::vector
#include <version>     // __cpp_lib_containers_ranges

#if defined(__cpp_lib_containers_ranges) && __cpp_lib_containers_ranges >= 202202L
#include <ranges> // std::from_range, std::views::transform
#endif

#include "type_t/ga_type2d.hpp"  // Vec2d
#include "type_t/ga_type2dp.hpp" // Vec2dp, BiVec2dp
#include "type_t/ga_type3d.hpp"  // Vec3d, BiVec3d
#include "type_t/ga_type3dp.hpp" // Vec3dp, BiVec3dp, TriVec3dp
#include "type_t/ga_type4ds.hpp" // Vec4ds, BiVec4ds, TriVec4ds

// Called out of line, a sandwich passes its object and its result through memory, and
// what depends on the versor alone is computed anew for every object of a loop. MSVC
// spells the attribute __forceinline; an unknown one would be fatal under /WX.
#if defined(_MSC_VER) && !defined(__clang__)
#define HD_GA_FORCE_INLINE __forceinline
#else
#define HD_GA_FORCE_INLINE [[gnu::always_inline]] inline
#endif

namespace hd::ga::detail {

/////////////////////////////////////////////////////////////////////////////////////////
// EGA
/////////////////////////////////////////////////////////////////////////////////////////

// v -> R ⟑ v ⟑ rev(R), the rotation by a rotor R = c0 + c1 e12
template <typename T> struct turn_matrix2d {
    T k, h; // (k h; -h k)

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit turn_matrix2d(MVec2d_E<U> const& R) :
        k(R.c0 * R.c0 - R.c1 * R.c1), h((R.c0 + R.c0) * R.c1)
    {
    }

    template <typename U>
    HD_GA_FORCE_INLINE constexpr Vec2d<T> operator()(Vec2d<U> const& v) const
    {
        return Vec2d<T>(k * v.x + h * v.y, k * v.y - h * v.x);
    }
};

// v -> R ⟑ v ⟑ rev(R) for a vector and B -> R ⟑ B ⟑ rev(R) for a bivector of EGA3D, whose
// components turn alike. It is the rotation of a quaternion q = c + (x, y, z), q v q^-1
// |q|^2, of an EGA3D rotor with (c, x, y, z) = (c0, -c1, -c2, -c3) and of a PGA3DP motor
// with (c7, c1, c2, c3)
template <typename T> struct turn_matrix3d {
    T k11, k12, k13, k21, k22, k23, k31, k32, k33;
    T w; // |q|^2

    HD_GA_FORCE_INLINE constexpr turn_matrix3d(T c, T x, T y, T z)
    {
        T const x2 = x + x, y2 = y + y, z2 = z + z;
        T const cx = c * x2, cy = c * y2, cz = c * z2;
        T const xy = x * y2, xz = x * z2, yz = y * z2;
        T const cc = c * c, xx = x * x, yy = y * y, zz = z * z;
        T const p = cc - zz, q = xx - yy, s = cc + zz, t = xx + yy;
        k11 = p + q;
        k12 = xy - cz;
        k13 = xz + cy;
        k21 = xy + cz;
        k22 = p - q;
        k23 = yz - cx;
        k31 = xz - cy;
        k32 = yz + cx;
        k33 = s - t;
        w = s + t;
    }

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit turn_matrix3d(MVec3d_E<U> const& R) :
        turn_matrix3d(T(R.c0), T(-R.c1), T(-R.c2), T(-R.c3))
    {
    }

    template <typename U>
    HD_GA_FORCE_INLINE constexpr Vec3d<T> operator()(Vec3d<U> const& v) const
    {
        return Vec3d<T>(k11 * v.x + k12 * v.y + k13 * v.z,
                        k21 * v.x + k22 * v.y + k23 * v.z,
                        k31 * v.x + k32 * v.y + k33 * v.z);
    }
    template <typename U>
    HD_GA_FORCE_INLINE constexpr BiVec3d<T> operator()(BiVec3d<U> const& B) const
    {
        return BiVec3d<T>(k11 * B.x + k12 * B.y + k13 * B.z,
                          k21 * B.x + k22 * B.y + k23 * B.z,
                          k31 * B.x + k32 * B.y + k33 * B.z);
    }
};

/////////////////////////////////////////////////////////////////////////////////////////
// PGA2DP: a motor M = c0 e1 + c1 e2 + c2 e3 + c3 e321
/////////////////////////////////////////////////////////////////////////////////////////

// p -> M ⟇ p ⟇ rrev(M) for a point (a vector) p
template <typename T> struct point_matrix2dp {
    T k, h, g, tx, ty, w; // (k g tx; h k ty; 0 0 w), g = -h

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit point_matrix2dp(MVec2dp_U<U> const& M)
    {
        T const u = M.c2 + M.c2, v = M.c3 + M.c3;
        T const aa = M.c2 * M.c2, cc = M.c3 * M.c3;
        k = cc - aa;
        h = M.c2 * v;
        g = -h;
        tx = M.c0 * u + M.c1 * v;
        ty = M.c1 * u - M.c0 * v;
        w = cc + aa;
    }

    template <typename U>
    HD_GA_FORCE_INLINE constexpr Vec2dp<T> operator()(Vec2dp<U> const& p) const
    {
        return Vec2dp<T>(k * p.x + g * p.y + tx * p.z, h * p.x + k * p.y + ty * p.z,
                         w * p.z);
    }
};

// l -> M ⟇ l ⟇ rrev(M) for a line (a bivector) l
template <typename T> struct line_matrix2dp {
    T k, h, g, mx, my, w; // (k g 0; h k 0; mx my w), g = -h

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit line_matrix2dp(MVec2dp_U<U> const& M)
    {
        T const u = M.c2 + M.c2, v = M.c3 + M.c3;
        T const aa = M.c2 * M.c2, cc = M.c3 * M.c3;
        k = cc - aa;
        h = M.c2 * v;
        g = -h;
        mx = M.c0 * v + M.c1 * u;
        my = M.c1 * v - M.c0 * u;
        w = cc + aa;
    }

    template <typename U>
    HD_GA_FORCE_INLINE constexpr BiVec2dp<T> operator()(BiVec2dp<U> const& l) const
    {
        return BiVec2dp<T>(k * l.x + g * l.y, h * l.x + k * l.y,
                           mx * l.x + my * l.y + w * l.z);
    }
};

/////////////////////////////////////////////////////////////////////////////////////////
// PGA3DP: a motor M = c0 + (c1, c2, c3) weight + (c4, c5, c6) bulk + c7 e1234. Its
// rotation R is turn_matrix3d, and every object adds what the translation does to it
/////////////////////////////////////////////////////////////////////////////////////////

// p -> M ⟇ p ⟇ rrev(M) for a point (a vector) p: (R t; 0 w)
template <typename T> struct point_matrix3dp {
    turn_matrix3d<T> r;
    T tx, ty, tz;

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit point_matrix3dp(MVec3dp_E<U> const& M) :
        r(T(M.c7), T(M.c1), T(M.c2), T(M.c3))
    {
        T const x2 = M.c1 + M.c1, y2 = M.c2 + M.c2, z2 = M.c3 + M.c3, c2 = M.c7 + M.c7;
        tx = c2 * M.c4 + y2 * M.c6 - z2 * M.c5 - x2 * M.c0;
        ty = c2 * M.c5 + z2 * M.c4 - x2 * M.c6 - y2 * M.c0;
        tz = c2 * M.c6 + x2 * M.c5 - y2 * M.c4 - z2 * M.c0;
    }

    template <typename U>
    HD_GA_FORCE_INLINE constexpr Vec3dp<T> operator()(Vec3dp<U> const& p) const
    {
        return Vec3dp<T>(r.k11 * p.x + r.k12 * p.y + r.k13 * p.z + tx * p.w,
                         r.k21 * p.x + r.k22 * p.y + r.k23 * p.z + ty * p.w,
                         r.k31 * p.x + r.k32 * p.y + r.k33 * p.z + tz * p.w, r.w * p.w);
    }
};

// l -> M ⟇ l ⟇ rrev(M) for a line (a bivector) l: (R 0; S R), its direction turned by R,
// its moment by R plus S times the direction
template <typename T> struct line_matrix3dp {
    turn_matrix3d<T> r;
    T s11, s12, s13, s21, s22, s23, s31, s32, s33;

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit line_matrix3dp(MVec3dp_E<U> const& M) :
        r(T(M.c7), T(M.c1), T(M.c2), T(M.c3))
    {
        T const x2 = M.c1 + M.c1, y2 = M.c2 + M.c2, z2 = M.c3 + M.c3;
        T const c2 = M.c7 + M.c7, s2 = M.c0 + M.c0;
        T const sc = M.c0 * c2, xx = M.c4 * x2, yy = M.c5 * y2, zz = M.c6 * z2;
        T const sx = s2 * M.c1 + c2 * M.c4;
        T const sy = s2 * M.c2 + c2 * M.c5;
        T const sz = s2 * M.c3 + c2 * M.c6;
        T const xy = x2 * M.c5 + y2 * M.c4;
        T const xz = x2 * M.c6 + z2 * M.c4;
        T const yz = y2 * M.c6 + z2 * M.c5;
        s11 = (sc - zz) + (xx - yy);
        s12 = xy - sz;
        s13 = xz + sy;
        s21 = xy + sz;
        s22 = (sc - zz) - (xx - yy);
        s23 = yz - sx;
        s31 = xz - sy;
        s32 = yz + sx;
        s33 = (sc + zz) - (xx + yy);
    }

    template <typename U>
    HD_GA_FORCE_INLINE constexpr BiVec3dp<T> operator()(BiVec3dp<U> const& l) const
    {
        return BiVec3dp<T>(r.k11 * l.vx + r.k12 * l.vy + r.k13 * l.vz,
                           r.k21 * l.vx + r.k22 * l.vy + r.k23 * l.vz,
                           r.k31 * l.vx + r.k32 * l.vy + r.k33 * l.vz,
                           s11 * l.vx + s12 * l.vy + s13 * l.vz + r.k11 * l.mx +
                               r.k12 * l.my + r.k13 * l.mz,
                           s21 * l.vx + s22 * l.vy + s23 * l.vz + r.k21 * l.mx +
                               r.k22 * l.my + r.k23 * l.mz,
                           s31 * l.vx + s32 * l.vy + s33 * l.vz + r.k31 * l.mx +
                               r.k32 * l.my + r.k33 * l.mz);
    }
};

// t -> M ⟇ t ⟇ rrev(M) for a plane (a trivector) t: (R 0; m w)
template <typename T> struct plane_matrix3dp {
    turn_matrix3d<T> r;
    T mx, my, mz;

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit plane_matrix3dp(MVec3dp_E<U> const& M) :
        r(T(M.c7), T(M.c1), T(M.c2), T(M.c3))
    {
        T const x2 = M.c1 + M.c1, y2 = M.c2 + M.c2, z2 = M.c3 + M.c3, c2 = M.c7 + M.c7;
        mx = x2 * M.c0 + y2 * M.c6 - z2 * M.c5 - c2 * M.c4;
        my = y2 * M.c0 + z2 * M.c4 - x2 * M.c6 - c2 * M.c5;
        mz = z2 * M.c0 + x2 * M.c5 - y2 * M.c4 - c2 * M.c6;
    }

    template <typename U>
    HD_GA_FORCE_INLINE constexpr TriVec3dp<T> operator()(TriVec3dp<U> const& t) const
    {
        return TriVec3dp<T>(r.k11 * t.x + r.k12 * t.y + r.k13 * t.z,
                            r.k21 * t.x + r.k22 * t.y + r.k23 * t.z,
                            r.k31 * t.x + r.k32 * t.y + r.k33 * t.z,
                            mx * t.x + my * t.y + mz * t.z + r.w * t.w);
    }
};

/////////////////////////////////////////////////////////////////////////////////////////
// STA4DS: a rotor R = c0 + (c1, c2, c3) (g14, g24, g34) + (c4, c5, c6) (g23, g31, g12)
//                    + c7 g1234
/////////////////////////////////////////////////////////////////////////////////////////

// half of x, for an integer T too: the sums halved below are even then
template <typename T> HD_GA_FORCE_INLINE constexpr T half(T x)
{
    if constexpr (std::is_integral_v<T>) return x / T(2);
    else return T(0.5) * x;
}

// X -> R ⟑ X ⟑ rev(R) for a vector, a trivector or a bivector X, in light-cone
// coordinates.
//
// The pseudoscalar g1234 commutes with the even elements and squares to -1, so for them
// it is an imaginary unit i, and a rotor is a complex 2 x 2 matrix of its eight numbers
// (physics' SL(2, C)),
//
//     A = (a b; c d),   a = (c0 + c3) + i (c7 + c6),   b = (c1 - c5) + i (c4 + c2),
//                       c = (c1 + c5) + i (c4 - c2),   d = (c0 - c3) + i (c7 - c6).
//
// A vector v, times g4 from the right, is even too: the Hermitian matrix V below, with
// the light-cone coordinates w + z and w - z on its diagonal. A trivector's components
// transform like a vector's. A bivector is a complex vector f_k = v_k + i m_k, the
// traceless matrix F. The reverse of R is the adjugate of A, and g4 ⟑ rev(R) ⟑ g4 its
// Hermitian conjugate A*, so the sandwich is, for any eight numbers,
//
//     V = (w + z  x + i y; x - i y  w - z) -> A V A*,
//     F = (f3  f1 + i f2; f1 - i f2  -f3)  -> A F adj(A).
//
// Half of A V A* follows from the other half, and so does one entry of A F adj(A): 42
// multiplications for a vector where the two geometric products take 64, 60 for a
// bivector where they take 96.
template <typename T> struct light_cone_rotor {
    T ar, ai, br, bi, cr, ci, dr, di;

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit light_cone_rotor(MVec4ds_E<U> const& R) :
        ar(R.c0 + R.c3), ai(R.c7 + R.c6), br(R.c1 - R.c5), bi(R.c4 + R.c2),
        cr(R.c1 + R.c5), ci(R.c4 - R.c2), dr(R.c0 - R.c3), di(R.c7 - R.c6)
    {
    }

    template <typename U>
    HD_GA_FORCE_INLINE constexpr Vec4ds<T> operator()(Vec4ds<U> const& v) const
    {
        return four<Vec4ds<T>>(T(v.x), T(v.y), T(v.z), T(v.w));
    }
    template <typename U>
    HD_GA_FORCE_INLINE constexpr TriVec4ds<T> operator()(TriVec4ds<U> const& t) const
    {
        return four<TriVec4ds<T>>(T(t.x), T(t.y), T(t.z), T(t.w));
    }
    template <typename U>
    HD_GA_FORCE_INLINE constexpr BiVec4ds<T> operator()(BiVec4ds<U> const& F) const
    {
        // h = f3, e = f1 + i f2, m = f1 - i f2
        T const hr = F.vz, hi = F.mz;
        T const er = F.vx - F.my, ei = F.mx + F.vy, mr = F.vx + F.my, mi = F.mx - F.vy;
        // A F = (q1 q2; q3 q4)
        T const q1r = ar * hr - ai * hi + br * mr - bi * mi;
        T const q3r = cr * hr - ci * hi + dr * mr - di * mi;
        T const q1i = ar * hi + ai * hr + br * mi + bi * mr;
        T const q3i = cr * hi + ci * hr + dr * mi + di * mr;
        T const q2r = ar * er - ai * ei - br * hr + bi * hi;
        T const q4r = cr * er - ci * ei - dr * hr + di * hi;
        T const q2i = ar * ei + ai * er - br * hi - bi * hr;
        T const q4i = cr * ei + ci * er - dr * hi - di * hr;
        // A F adj(A)
        T const Hr = q1r * dr - q1i * di - q2r * cr + q2i * ci;
        T const Mr = q3r * dr - q3i * di - q4r * cr + q4i * ci;
        T const Hi = q1r * di + q1i * dr - q2r * ci - q2i * cr;
        T const Mi = q3r * di + q3i * dr - q4r * ci - q4i * cr;
        T const Er = q2r * ar - q2i * ai - q1r * br + q1i * bi;
        T const Ei = q2r * ai + q2i * ar - q1r * bi - q1i * br;
        return BiVec4ds<T>(half(Er + Mr), half(Ei - Mi), Hr, half(Ei + Mi), half(Mr - Er),
                           Hi);
    }

  private:

    template <typename X> HD_GA_FORCE_INLINE constexpr X four(T x, T y, T z, T w) const
    {
        T const s = w + z, t = w - z;
        // A V = (q1 q2; q3 q4)
        T const q1r = ar * s + br * x + bi * y, q1i = ai * s + bi * x - br * y;
        T const q2r = ar * x - ai * y + br * t, q2i = ai * x + ar * y + bi * t;
        T const q3r = cr * s + dr * x + di * y, q3i = ci * s + di * x - dr * y;
        T const q4r = cr * x - ci * y + dr * t, q4i = ci * x + cr * y + di * t;
        // A V A*: its diagonal p, q is real
        T const p = q1r * ar + q1i * ai + q2r * br + q2i * bi;
        T const q = q3r * cr + q3i * ci + q4r * dr + q4i * di;
        return X(q1r * cr + q1i * ci + q2r * dr + q2i * di,
                 q1i * cr - q1r * ci + q2i * dr - q2r * di, half(p - q), half(p + q));
    }
};

// The same as a matrix, for many objects; its columns are the transformed basis blades.
// For vectors and trivectors a 4 x 4 matrix, from the products of an entry of A with the
// conjugate of another
template <typename T> struct lorentz_matrix4ds {
    Vec4ds<T> k1, k2, k3, k4;

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit lorentz_matrix4ds(MVec4ds_E<U> const& R) :
        lorentz_matrix4ds(light_cone_rotor<T>(R))
    {
    }

    template <typename U>
    HD_GA_FORCE_INLINE constexpr Vec4ds<T> operator()(Vec4ds<U> const& v) const
    {
        return four<Vec4ds<T>>(v);
    }
    template <typename U>
    HD_GA_FORCE_INLINE constexpr TriVec4ds<T> operator()(TriVec4ds<U> const& t) const
    {
        return four<TriVec4ds<T>>(t);
    }

  private:

    HD_GA_FORCE_INLINE constexpr explicit lorentz_matrix4ds(light_cone_rotor<T> const& A)
    {
        T const aa = A.ar * A.ar + A.ai * A.ai, bb = A.br * A.br + A.bi * A.bi;
        T const cc = A.cr * A.cr + A.ci * A.ci, dd = A.dr * A.dr + A.di * A.di;
        // a c*, b d*, a b*, c d*, a d*, b c*
        T const acr = A.ar * A.cr + A.ai * A.ci, aci = A.ai * A.cr - A.ar * A.ci;
        T const bdr = A.br * A.dr + A.bi * A.di, bdi = A.bi * A.dr - A.br * A.di;
        T const abr = A.ar * A.br + A.ai * A.bi, abi = A.ai * A.br - A.ar * A.bi;
        T const cdr = A.cr * A.dr + A.ci * A.di, cdi = A.ci * A.dr - A.cr * A.di;
        T const adr = A.ar * A.dr + A.ai * A.di, adi = A.ai * A.dr - A.ar * A.di;
        T const bcr = A.br * A.cr + A.bi * A.ci, bci = A.bi * A.cr - A.br * A.ci;
        k1 = Vec4ds<T>(adr + bcr, adi + bci, abr - cdr, abr + cdr);
        k2 = Vec4ds<T>(bci - adi, adr - bcr, cdi - abi, -abi - cdi);
        k3 = Vec4ds<T>(acr - bdr, aci - bdi, half(aa - bb - cc + dd),
                       half(aa - bb + cc - dd));
        k4 = Vec4ds<T>(acr + bdr, aci + bdi, half(aa + bb - cc - dd),
                       half(aa + bb + cc + dd));
    }

    template <typename X, typename V>
    HD_GA_FORCE_INLINE constexpr X four(V const& v) const
    {
        return X(k1.x * v.x + k2.x * v.y + k3.x * v.z + k4.x * v.w,
                 k1.y * v.x + k2.y * v.y + k3.y * v.z + k4.y * v.w,
                 k1.z * v.x + k2.z * v.y + k3.z * v.z + k4.z * v.w,
                 k1.w * v.x + k2.w * v.y + k3.w * v.z + k4.w * v.w);
    }
};

// For bivectors a complex 3 x 3 matrix P + i Q: the transformed I ⟑ B is I times the
// transformed B, so g23, g31, g12 need no columns of their own
template <typename T> struct lorentz_matrix_bivec4ds {
    BiVec4ds<T> k1, k2, k3; // the images of g14, g24, g34: P in (vx, vy, vz), Q in (m..)

    template <typename U>
    HD_GA_FORCE_INLINE constexpr explicit lorentz_matrix_bivec4ds(MVec4ds_E<U> const& R) :
        lorentz_matrix_bivec4ds(light_cone_rotor<T>(R))
    {
    }

    template <typename U>
    HD_GA_FORCE_INLINE constexpr BiVec4ds<T> operator()(BiVec4ds<U> const& F) const
    {
        return BiVec4ds<T>(k1.vx * F.vx + k2.vx * F.vy + k3.vx * F.vz - k1.mx * F.mx -
                               k2.mx * F.my - k3.mx * F.mz,
                           k1.vy * F.vx + k2.vy * F.vy + k3.vy * F.vz - k1.my * F.mx -
                               k2.my * F.my - k3.my * F.mz,
                           k1.vz * F.vx + k2.vz * F.vy + k3.vz * F.vz - k1.mz * F.mx -
                               k2.mz * F.my - k3.mz * F.mz,
                           k1.mx * F.vx + k2.mx * F.vy + k3.mx * F.vz + k1.vx * F.mx +
                               k2.vx * F.my + k3.vx * F.mz,
                           k1.my * F.vx + k2.my * F.vy + k3.my * F.vz + k1.vy * F.mx +
                               k2.vy * F.my + k3.vy * F.mz,
                           k1.mz * F.vx + k2.mz * F.vy + k3.mz * F.vz + k1.vz * F.mx +
                               k2.vz * F.my + k3.vz * F.mz);
    }

  private:

    HD_GA_FORCE_INLINE constexpr explicit lorentz_matrix_bivec4ds(
        light_cone_rotor<T> const& A)
    {
        // a a, b b, c c, d d, a c, b d, a b, c d and a d + b c, complex
        T const aar = A.ar * A.ar - A.ai * A.ai, aai = (A.ar + A.ar) * A.ai;
        T const bbr = A.br * A.br - A.bi * A.bi, bbi = (A.br + A.br) * A.bi;
        T const ccr = A.cr * A.cr - A.ci * A.ci, cci = (A.cr + A.cr) * A.ci;
        T const ddr = A.dr * A.dr - A.di * A.di, ddi = (A.dr + A.dr) * A.di;
        T const acr = A.ar * A.cr - A.ai * A.ci, aci = A.ar * A.ci + A.ai * A.cr;
        T const bdr = A.br * A.dr - A.bi * A.di, bdi = A.br * A.di + A.bi * A.dr;
        T const abr = A.ar * A.br - A.ai * A.bi, abi = A.ar * A.bi + A.ai * A.br;
        T const cdr = A.cr * A.dr - A.ci * A.di, cdi = A.cr * A.di + A.ci * A.dr;
        T const hr = A.ar * A.dr - A.ai * A.di + A.br * A.cr - A.bi * A.ci;
        T const hi = A.ar * A.di + A.ai * A.dr + A.br * A.ci + A.bi * A.cr;
        k1 = BiVec4ds<T>(half(aar - bbr - ccr + ddr), half(aai - bbi + cci - ddi),
                         bdr - acr, half(aai - bbi - cci + ddi),
                         half(bbr - aar - ccr + ddr), bdi - aci);
        k2 = BiVec4ds<T>(half(cci + ddi - aai - bbi), half(aar + bbr + ccr + ddr),
                         aci + bdi, half(aar + bbr - ccr - ddr),
                         half(aai + bbi + cci + ddi), -acr - bdr);
        k3 = BiVec4ds<T>(cdr - abr, -abi - cdi, hr, cdi - abi, abr + cdr, hi);
    }
};

/////////////////////////////////////////////////////////////////////////////////////////
// one matrix f for many objects
/////////////////////////////////////////////////////////////////////////////////////////

// f of every object, in a new vector. The vector is constructed from the results: made
// first and written afterwards, its memory is filled twice, which took a fifth to twice
// the time again. Objects of ten numbers (CGA3DC) are the exception: clang computes two
// of them at a time where the memory exists, which saves more than the filling costs (3.5
// ns for 5.2), and with GCC the two ways differ by less than a tenth.
template <typename R, typename X, typename F>
constexpr std::vector<R> apply_to_all(std::vector<X> const& in, F const& g)
{
#if defined(__cpp_lib_containers_ranges) && __cpp_lib_containers_ranges >= 202202L
    if constexpr (!requires(R const& x) { x.pw; }) { // pw: the last of ten fields
        return std::vector<R>(std::from_range, std::views::transform(in, g));
    }
    else
#endif
    {
        F const f = g;
        std::vector<R> out(in.size());
        for (std::size_t i = 0; i < in.size(); ++i)
            out[i] = f(in[i]);
        return out;
    }
}

// g of every object, written into existing memory, which may be the objects' own. f is a
// copy of the function's own, so that no store into out can change it: a parameter does
// not do, since a matrix is handed over by its address (a CGA3DC dipole: 3.2 ns for 4.4
// with clang, 3.5 for 7.5 with GCC).
template <typename X, typename R, typename F>
constexpr void apply_to_all(std::span<X const> in, F const& g, std::span<R> out,
                            char const* name)
{
    F const f = g;
    if (out.size() != in.size()) {
        throw std::invalid_argument(std::string(name) +
                                    ": the memory for the results must hold as many "
                                    "objects as there are to be moved");
    }
    // in place in a loop of its own: one that reads and writes through two pointers is
    // vectorized for memory that does not overlap, and runs slower where it does
    if (static_cast<void const*>(in.data()) == static_cast<void const*>(out.data())) {
        if constexpr (std::is_same_v<X, R>) {
            for (R& x : out)
                x = f(x);
            return;
        }
    }
    for (std::size_t i = 0; i < in.size(); ++i)
        out[i] = f(in[i]);
}

} // namespace hd::ga::detail
