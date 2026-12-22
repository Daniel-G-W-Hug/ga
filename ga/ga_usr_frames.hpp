#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <cmath>     // std::abs
#include <stdexcept> // std::invalid_argument
#include <vector>    // std::vector

#include "ega/ga_ega3d_ops.hpp"  // get_rotor_from_frame, fit_rotor
#include "ga_usr_types.hpp"      // vec3d, vec3dp, mvec3dp_e
#include "ga_value_t.hpp"        // value_t, eps_congruent
#include "pga/ga_pga3dp_ops.hpp" // get_motor, rgpr, to_vec3d, unitize

// provides pga3dp operations that take a frame or point pairs, built on the ega3d rotor
// of the directions (the header joins both families, like ga_usr_geodesics.hpp):
//
// - get_motor_from_frame() -> the motor of a frame: a point and three directions
// - fit_motor()            -> the motor that best maps points onto other points

namespace hd::ga::detail {

// The pga3dp motor of the rotation about the origin that the ega3d rotor R performs:
// R = c0 + c1 e23 + c2 e31 + c3 e12 is cos(theta/2) - sin(theta/2) dual(n) for a turn by
// theta about the unit direction n, and the motor of that turn is sin(theta/2) l +
// cos(theta/2) e1234 with l the line through the origin along n (get_motor(l, theta)),
// so its weight is -(c1, c2, c3) and its pseudoscalar c0.
template <typename T>
    requires(numeric_type<T>)
constexpr MVec3dp_E<T> motor_of_rotor(MVec3d_E<T> const& R)
{
    return MVec3dp_E<T>(BiVec3dp<T>(-R.c1, -R.c2, -R.c3, T(0.0), T(0.0), T(0.0)),
                        PScalar3dp<T>(R.c0));
}

} // namespace hd::ga::detail

namespace hd::ga::pga {

////////////////////////////////////////////////////////////////////////////////
// get_motor_from_frame(P, f1, f2, f3): the motor that carries the origin to the point P
// and the directions e1, e2, e3 to f1, f2, f3 -- move3dp(O_3dp, M) is P (unitized),
// move3dp(vec3dp(e_k, 0), M) is vec3dp(f_k, 0). The turn is ega3d's
// get_rotor_from_frame(), exact at every angle, half turns included, and its frame
// conditions apply (orthonormal and right-handed to `tol`, else std::invalid_argument);
// P must be a point, not a direction. The translation follows the turn:
// M = rgpr(get_motor(P - O), M_turn).
//
// fit_motor(p, q, w): the motor M that best maps the points p_i onto the q_i, minimising
// sum_i w_i |q_i - move3dp(p_i, M)|^2. The weighted centroids are matched, and the turn
// is ega3d's fit_rotor() of the points about them (the classical reduction: the best
// translation carries one centroid onto the other). It needs three points that are not on
// one line; fewer fix no turn and are refused, as are negative weights and directions
// among the points (std::invalid_argument).
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
inline MVec3dp_E<T> get_motor_from_frame(Vec3dp<T> const& P, Vec3d<T> const& f1,
                                         Vec3d<T> const& f2, Vec3d<T> const& f3,
                                         value_t tol = eps_congruent)
{
    if (!hd::ga::detail::has_weight(P.w * P.w)) {
        throw std::invalid_argument(
            "get_motor_from_frame: P must be a point, not a direction");
    }
    MVec3dp_E<T> const M_turn =
        hd::ga::detail::motor_of_rotor(ega::get_rotor_from_frame(f1, f2, f3, tol));
    Vec3d<T> const p = to_vec3d(P);
    return rgpr(get_motor(Vec3dp<T>(p.x, p.y, p.z, T(0.0))), M_turn);
}

template <typename T>
    requires(numeric_type<T>)
inline MVec3dp_E<T> fit_motor(std::vector<Vec3dp<T>> const& p,
                              std::vector<Vec3dp<T>> const& q,
                              std::vector<T> const& w = {})
{
    if (p.size() != q.size() || (!w.empty() && w.size() != p.size())) {
        throw std::invalid_argument("fit_motor: p, q and w must have the same length");
    }
    std::vector<Vec3d<T>> pe, qe;
    pe.reserve(p.size());
    qe.reserve(q.size());
    for (size_t i = 0; i < p.size(); ++i) {
        if (!hd::ga::detail::has_weight(p[i].w * p[i].w) ||
            !hd::ga::detail::has_weight(q[i].w * q[i].w)) {
            throw std::invalid_argument(
                "fit_motor: p and q must be points, not directions");
        }
        pe.push_back(to_vec3d(p[i]));
        qe.push_back(to_vec3d(q[i]));
    }
    // the weighted centroids
    T wsum = T(0.0);
    Vec3d<T> cp{}, cq{};
    for (size_t i = 0; i < pe.size(); ++i) {
        T const wi = w.empty() ? T(1.0) : w[i];
        if (!(wi >= T(0.0))) {
            throw std::invalid_argument("fit_motor: a weight is negative");
        }
        wsum += wi;
        cp = cp + wi * pe[i];
        cq = cq + wi * qe[i];
    }
    if (!(wsum > T(0.0))) {
        throw std::invalid_argument("fit_motor: no point with a weight");
    }
    cp = cp / wsum;
    cq = cq / wsum;
    for (size_t i = 0; i < pe.size(); ++i) {
        pe[i] = pe[i] - cp;
        qe[i] = qe[i] - cq;
    }
    MVec3dp_E<T> const M_turn = hd::ga::detail::motor_of_rotor(ega::fit_rotor(pe, qe, w));
    // move cp to the origin, turn, move the origin to cq
    return rgpr(get_motor(Vec3dp<T>(cq.x, cq.y, cq.z, T(0.0))),
                rgpr(M_turn, get_motor(Vec3dp<T>(-cp.x, -cp.y, -cp.z, T(0.0)))));
}

} // namespace hd::ga::pga
