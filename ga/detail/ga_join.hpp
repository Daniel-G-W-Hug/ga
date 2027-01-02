#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// The arithmetic of join() in PGA: the line through two points, and the plane through a
// line and a point. Both are the wedge product, up to rounding; what differs is where the
// rounding goes.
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

} // namespace hd::ga::detail
