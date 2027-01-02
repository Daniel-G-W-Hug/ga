#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// How rotate (EGA) and move2dp / move3dp (PGA) move many objects by one versor: the
// matrix of the versor for each kind of object, and the two ways to apply it to all.
//
// A sandwich is quadratic in its versor and linear in its object, so it is a matrix that
// depends on the versor alone. Every struct below builds that matrix once, in its
// constructor, and applies it in operator(). For one object it costs more than the
// sandwich written out, so rotate and move* of one object do not use it; and it is no
// function for one object of its own (until 2027-01: rotate_opt, move*_opt), since in a
// loop it pays only where the compiler can prove that writing the results leaves the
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
// one matrix f for many objects
/////////////////////////////////////////////////////////////////////////////////////////

// f of every object, in a new vector. The vector is constructed from the results: made
// first and written afterwards, its memory is filled twice, which took a fifth to twice
// the time again.
template <typename R, typename X, typename F>
constexpr std::vector<R> apply_to_all(std::vector<X> const& in, F const& f)
{
#if defined(__cpp_lib_containers_ranges) && __cpp_lib_containers_ranges >= 202202L
    return std::vector<R>(std::from_range, std::views::transform(in, f));
#else
    std::vector<R> out(in.size());
    for (std::size_t i = 0; i < in.size(); ++i)
        out[i] = f(in[i]);
    return out;
#endif
}

// f of every object, written into existing memory, which may be the objects' own. f is a
// copy, so that no store into out can change it.
template <typename X, typename R, typename F>
constexpr void apply_to_all(std::span<X const> in, F const f, std::span<R> out,
                            char const* name)
{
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
