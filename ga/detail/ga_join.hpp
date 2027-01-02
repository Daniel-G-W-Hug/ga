#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// The arithmetic of join(): in PGA the line through two points, the plane through a line
// and a point and through three points, in CGA3DC the circle through three points. All
// are the wedge product, up to rounding; what differs is where the rounding goes.
//
// The moment of the line through the points P = (p, a) and Q = (q, b), a and b their
// weights, is p x q. Where the points lie close together far from the origin, that is a
// small difference of products of the size of |p|^2: at the distance D the line runs
// beside its points by a unit of rounding times D^2 / |PQ|, 1e-4 for two points 1 apart
// at D = 1e6. But P ^ Q = P ^ (Q - P) for equal weights, and for any
//
//     p x q = (p x v) / a = (q x v) / b,     v = a q - b p,
//
// with the line's direction v, whose products have the size |p| |v|. The smallest of
// |p| |v| / |a|, |q| |v| / |b| and |p| |q| bounds the error, and its form is taken; the
// last is the wedge product as it stands, for points far apart and for a direction, whose
// weight is zero. The line then passes its points within rounding of their distance.
//
// The plane through the line (v, m) and the point (p, a) has the normal n = a m + v x p
// and the offset -m . p = -(n . p) / a, whose second form is the one with the small
// products where |n| < |a| |m|: the plane then passes the point by rounding of its
// distance, whatever rounding has left in n.
//
// Of three points, P = (p, a) the one nearest to the origin, P ^ Q ^ R is P ^ D1 ^ D2 /
// a^2 with the differences D1 = a Q - b P and D2 = a R - c P of weight zero. The plane's
// normal is then (d1 x d2) / a, exact to rounding of ITSELF, where a line joined first
// has lost the digits of the points' distance; its offset is -(n . p) / a as above. In
// CGA3DC the differences have a component h along the point at infinity too, and the
// circle is, with n = (d1 x d2) / a and g = (h2 d1 - h1 d2) / a,
//
//     g (e415, e425, e435) + (p x g + u n) / a (e235, e315, e125)
//                          + n (e423, e431, e412) - (p . n) / a e321,
//
// u the last component of P. It passes the points by rounding times the square of their
// distance from the origin, which is what its coefficients can hold, where the products
// one after the other miss them with the cube.
//
// The divisions are exact where the products are, so on integers every form gives the
// wedge product's numbers.
//
// Everything here is in hd::ga::detail, out of the binding generator's scan.
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::detail {

// the line through (px, py) with weight a and (qx, qy) with weight b: direction, moment
template <typename T> struct joined_points2dp {
    T x, y, z;

    constexpr joined_points2dp(T px, T py, T a, T qx, T qy, T b) :
        x(a * qx - b * px), y(a * qy - b * py), z(px * qy - py * qx)
    {
        T const v_sq = x * x + y * y;
        T const p_sq = (px * px + py * py) * (b * b);
        T const q_sq = (qx * qx + qy * qy) * (a * a);
        if (p_sq <= q_sq) {
            if (v_sq < q_sq) z = (px * y - py * x) / a;
        }
        else if (v_sq < p_sq) z = (qx * y - qy * x) / b;
    }
};

// the line through (px, py, pz) with weight a and (qx, qy, qz) with weight b
template <typename T> struct joined_points3dp {
    T vx, vy, vz, mx, my, mz;

    constexpr joined_points3dp(T px, T py, T pz, T a, T qx, T qy, T qz, T b) :
        vx(a * qx - b * px), vy(a * qy - b * py), vz(a * qz - b * pz),
        mx(py * qz - pz * qy), my(pz * qx - px * qz), mz(px * qy - py * qx)
    {
        T const v_sq = vx * vx + vy * vy + vz * vz;
        T const p_sq = (px * px + py * py + pz * pz) * (b * b);
        T const q_sq = (qx * qx + qy * qy + qz * qz) * (a * a);
        if (p_sq <= q_sq) {
            if (v_sq < q_sq) moment_about(px, py, pz, a);
        }
        else if (v_sq < p_sq) moment_about(qx, qy, qz, b);
    }

  private:

    constexpr void moment_about(T x, T y, T z, T w)
    {
        mx = (y * vz - z * vy) / w;
        my = (z * vx - x * vz) / w;
        mz = (x * vy - y * vx) / w;
    }
};

// the plane through the line (vx, vy, vz, mx, my, mz) and (px, py, pz) with weight a
template <typename T> struct joined_line_and_point3dp {
    T x, y, z, w;

    constexpr joined_line_and_point3dp(T vx, T vy, T vz, T mx, T my, T mz, T px, T py,
                                       T pz, T a) :
        x(vy * pz - vz * py + mx * a), y(vz * px - vx * pz + my * a),
        z(vx * py - vy * px + mz * a), w(-mx * px - my * py - mz * pz)
    {
        if (x * x + y * y + z * z < (mx * mx + my * my + mz * mz) * (a * a))
            w = -(x * px + y * py + z * pz) / a;
    }
};

// the squared distance of a point from the origin, for choosing the nearest; negative for
// a direction, which is none
template <typename T> constexpr T distance_sq(T x, T y, T z, T w)
{
    return (w == T(0)) ? T(-1) : (x * x + y * y + z * z) / (w * w);
}

// which of three points is nearest to the origin: 0, 1 or 2; 3 where all are directions
template <typename T> constexpr int nearest_of(T d0, T d1, T d2)
{
    int k = (d0 < T(0)) ? 3 : 0;
    if (!(d1 < T(0)) && (k == 3 || d1 < d0)) k = 1;
    if (!(d2 < T(0)) && (k == 3 || d2 < (k == 0 ? d0 : d1))) k = 2;
    return k;
}

// the plane through the points P, Q and R of pga3dp, P of weight a != 0
template <typename T> struct joined_three_points3dp {
    T x, y, z, w;

    template <typename P>
    constexpr joined_three_points3dp(P const& p, P const& q, P const& r)
    {
        T const a = p.w;
        T const d1x = a * q.x - q.w * p.x, d1y = a * q.y - q.w * p.y,
                d1z = a * q.z - q.w * p.z;
        T const d2x = a * r.x - r.w * p.x, d2y = a * r.y - r.w * p.y,
                d2z = a * r.z - r.w * p.z;
        x = (d1y * d2z - d1z * d2y) / a;
        y = (d1z * d2x - d1x * d2z) / a;
        z = (d1x * d2y - d1y * d2x) / a;
        w = -(x * p.x + y * p.y + z * p.z) / a;
    }
};

// the circle through the points P, Q and R of cga3dc, P of weight a != 0
template <typename T> struct joined_three_points3dc {
    T vx, vy, vz, mx, my, mz, px, py, pz, pw;

    template <typename P>
    constexpr joined_three_points3dc(P const& p, P const& q, P const& r)
    {
        T const a = p.w;
        T const d1x = a * q.x - q.w * p.x, d1y = a * q.y - q.w * p.y,
                d1z = a * q.z - q.w * p.z, h1 = a * q.u - q.w * p.u;
        T const d2x = a * r.x - r.w * p.x, d2y = a * r.y - r.w * p.y,
                d2z = a * r.z - r.w * p.z, h2 = a * r.u - r.w * p.u;
        px = (d1y * d2z - d1z * d2y) / a;
        py = (d1z * d2x - d1x * d2z) / a;
        pz = (d1x * d2y - d1y * d2x) / a;
        vx = (h2 * d1x - h1 * d2x) / a;
        vy = (h2 * d1y - h1 * d2y) / a;
        vz = (h2 * d1z - h1 * d2z) / a;
        mx = (p.y * vz - p.z * vy + p.u * px) / a;
        my = (p.z * vx - p.x * vz + p.u * py) / a;
        mz = (p.x * vy - p.y * vx + p.u * pz) / a;
        pw = -(p.x * px + p.y * py + p.z * pz) / a;
    }
};

} // namespace hd::ga::detail
