#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <array>       // std::array (the homogeneous matrices)
#include <cmath>       // std::abs
#include <mdspan>      // std::mdspan (matrices as views)
#include <stdexcept>   // std::invalid_argument
#include <type_traits> // std::remove_cv_t
#include <vector>      // std::vector

#include "detail/ga_matrix_view.hpp" // detail::matrix_rows (matrices as views)
#include "ega/ga_ega2d_ops.hpp"      // dot, wdg of the 2D columns, the turn's rotor
#include "ega/ga_ega3d_ops.hpp"      // get_rotor_from_frame, fit_rotor
#include "ga_usr_types.hpp"          // vec3d, vec3dp, mvec3dp_e
#include "ga_value_t.hpp"            // value_t, eps_congruent
#include "pga/ga_pga2dp_ops.hpp"     // get_motor, move2dp, rgpr, unitize
#include "pga/ga_pga3dp_ops.hpp"     // get_motor, move3dp, rgpr, to_vec3d, unitize

// provides pga operations that take a frame, point pairs or a homogeneous matrix, built
// on the ega rotor of the directions (the header joins both families, like
// ga_usr_geodesics.hpp):
//
// - get_motor_from_frame()  -> the pga3dp motor of a frame: a point and three directions
// - fit_motor()             -> the pga3dp motor that best maps points onto other points
// - motion_matrix()         -> the homogeneous matrix of a motor: 4 x 4 (pga3dp),
//                              3 x 3 (pga2dp), acting on points
// - get_motor_from_matrix() -> the motor of a homogeneous matrix, pga3dp and pga2dp (an
//                              array of rows or a std::mdspan, detail/ga_matrix_view.hpp)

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
    T scale = T(0.0); // the eigenvalues' scale, as in fit_rotor()
    for (size_t i = 0; i < pe.size(); ++i) {
        pe[i] = pe[i] - cp;
        qe[i] = qe[i] - cq;
        scale += (w.empty() ? T(1.0) : w[i]) * T(ega::nrm(pe[i])) * T(ega::nrm(qe[i]));
    }
    // fit_rotor()'s kernel and its test, refused in terms of the points
    auto const fit = hd::ga::detail::ega3d_fit_rotor(pe, qe, w);
    if (!(scale > T(0.0)) || !(fit.gap > T(eps_congruent) * scale)) {
        throw std::invalid_argument("fit_motor: the points do not fix a turn (those of p "
                                    "or of q coincide or lie on one line)");
    }
    MVec3dp_E<T> const M_turn = hd::ga::detail::motor_of_rotor(fit.R);
    // move cp to the origin, turn, move the origin to cq
    return rgpr(get_motor(Vec3dp<T>(cq.x, cq.y, cq.z, T(0.0))),
                rgpr(M_turn, get_motor(Vec3dp<T>(-cp.x, -cp.y, -cp.z, T(0.0)))));
}

////////////////////////////////////////////////////////////////////////////////
// motion_matrix(M) / get_motor_from_matrix(m): a motor as a homogeneous matrix, and back
//
// motion_matrix(M) is the matrix of move3dp(X, M) on the column vector (x, y, z, w) of a
// point X, an array of rows like rotation_matrix()'s:
//
//     T = [ R  t ]      column k < 3: the image of the direction e_k (w = 0),
//         [ 0  1 ]      column 3:     the image of the origin,
//
// with the entries of the sandwich written out (as in move3dp_opt) for M unitized, so T X
// is move3dp(X, M) for a point of any weight and for a direction; the bottom row is
// (0, 0, 0, 1) exactly. Moving the four by sandwiches took 2.8 times as long. M and any
// non-zero multiple of it, -M included, give the same matrix (motors double-cover the
// motions), and motors compose as their matrices do:
//
//     motion_matrix(rgpr(M2, M1)) == motion_matrix(M2) * motion_matrix(M1).
//
// The matrix moves POINTS. A plane's components (x, y, z, w) are the coefficients of its
// equation, x X + y Y + z Z + w W = 0, and move with the inverse transpose T^-T, which is
// plane_matrix(M); a line's six components move with the 6 x 6 line_matrix(M) (both in
// ga_usr_linear_maps.hpp, the point matrix carried to every grade).
//
// get_motor_from_matrix(m) is the inverse: the motor M with motion_matrix(M) == m, its
// weight scalar (the e1234 component) not negative, as get_motor_from_frame() returns
// it. A homogeneous matrix is fixed only up to a scale, so the bottom row may be
// (0, 0, 0, s) with any s != 0, which is divided out; its first three entries must be
// zero to `tol` |s|, else std::invalid_argument. The upper-left block divided by s must
// be a rotation: get_rotor_from_frame()'s conditions and messages apply.
//
// pga2dp alike: 3 x 3 matrices on (x, y, w) and the motor MVec2dp_U, its e321 component
// not negative; a line's equation coefficients (a, b, c), a x + b y + c w = 0, move with
// T^-T, and its bivector components (e31, e32, e12) with line_matrix(M).
//
// The half angle of the turn, (cos(theta/2), sin(theta/2)), is the direction of
// (2 + m00 + m11, m10 - m01), or, where m00 + m11 < 0, of (m10 - m01, 2 - m00 - m11):
// the 2D frame form 2 + f1 e1 + f2 e2 = 4 c0 R and its companion for the half turn,
// which never vanish together (detail::ega2d_turn_rotor, which ega2d's
// get_rotor_from_matrix() uses too). The rotation block must be orthonormal and
// right-handed to `tol`, else std::invalid_argument.
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
inline std::array<std::array<T, 4>, 4> motion_matrix(MVec3dp_E<T> const& M)
{
    MVec3dp_E<T> const U = unitize(M);
    T const h0 = U.c1 * U.c1, h1 = U.c2 * U.c2, h2 = U.c3 * U.c3, h3 = U.c7 * U.c7;
    T const h4 = U.c1 * U.c2, h5 = U.c3 * U.c7, h6 = U.c1 * U.c3, h7 = U.c2 * U.c7;
    T const h8 = U.c1 * U.c7, h9 = U.c2 * U.c3, two = T(2.0), z = T(0.0);
    using row = std::array<T, 4>;
    return {row{h0 - h1 - h2 + h3, two * (h4 - h5), two * (h6 + h7),
                two * (-U.c0 * U.c1 + U.c2 * U.c6 - U.c3 * U.c5 + U.c4 * U.c7)},
            row{two * (h4 + h5), -h0 + h1 - h2 + h3, two * (-h8 + h9),
                two * (-U.c0 * U.c2 - U.c1 * U.c6 + U.c3 * U.c4 + U.c5 * U.c7)},
            row{two * (h6 - h7), two * (h8 + h9), -h0 - h1 + h2 + h3,
                two * (-U.c0 * U.c3 + U.c1 * U.c5 - U.c2 * U.c4 + U.c6 * U.c7)},
            row{z, z, z, T(1.0)}};
}

template <typename T>
    requires(numeric_type<T>)
inline MVec3dp_E<T> get_motor_from_matrix(std::array<std::array<T, 4>, 4> const& m,
                                          value_t tol = eps_congruent)
{
    T const s = m[3][3];
    T const zero_tol = T(tol) * std::abs(s);
    if (!(std::abs(s) > T(0.0) && std::abs(m[3][0]) <= zero_tol &&
          std::abs(m[3][1]) <= zero_tol && std::abs(m[3][2]) <= zero_tol)) {
        throw std::invalid_argument(
            "get_motor_from_matrix: the bottom row is not (0, 0, 0, s) with s != 0");
    }
    return get_motor_from_frame(Vec3dp<T>(m[0][3] / s, m[1][3] / s, m[2][3] / s, 1.0),
                                Vec3d<T>{m[0][0] / s, m[1][0] / s, m[2][0] / s},
                                Vec3d<T>{m[0][1] / s, m[1][1] / s, m[2][1] / s},
                                Vec3d<T>{m[0][2] / s, m[1][2] / s, m[2][2] / s}, tol);
}

// the same for a matrix in foreign memory, by rows, by columns or with a stride
// (detail/ga_matrix_view.hpp)
template <typename E, typename Extents, typename Layout, typename Accessor>
    requires(hd::ga::detail::matrix_view<E, Extents, 4, 4>)
inline MVec3dp_E<std::remove_cv_t<E>>
get_motor_from_matrix(std::mdspan<E, Extents, Layout, Accessor> const& m,
                      value_t tol = eps_congruent)
{
    return get_motor_from_matrix(hd::ga::detail::matrix_rows(m), tol);
}

template <typename T>
    requires(numeric_type<T>)
inline std::array<std::array<T, 3>, 3> motion_matrix(MVec2dp_U<T> const& M)
{
    MVec2dp_U<T> const U = unitize(M);
    T const c = U.c3 * U.c3 - U.c2 * U.c2, d = T(2.0) * U.c2 * U.c3, z = T(0.0);
    using row = std::array<T, 3>;
    return {row{c, -d, T(2.0) * (U.c0 * U.c2 + U.c1 * U.c3)},
            row{d, c, T(2.0) * (-U.c0 * U.c3 + U.c1 * U.c2)}, row{z, z, T(1.0)}};
}

template <typename T>
    requires(numeric_type<T>)
inline MVec2dp_U<T> get_motor_from_matrix(std::array<std::array<T, 3>, 3> const& m,
                                          value_t tol = eps_congruent)
{
    T const s = m[2][2];
    T const zero_tol = T(tol) * std::abs(s);
    if (!(std::abs(s) > T(0.0) && std::abs(m[2][0]) <= zero_tol &&
          std::abs(m[2][1]) <= zero_tol)) {
        throw std::invalid_argument(
            "get_motor_from_matrix: the bottom row is not (0, 0, s) with s != 0");
    }
    Vec2d<T> const f1{m[0][0] / s, m[1][0] / s}, f2{m[0][1] / s, m[1][1] / s};
    if (!(std::abs(T(ega::dot(f1, f1)) - T(1.0)) <= T(tol) &&
          std::abs(T(ega::dot(f2, f2)) - T(1.0)) <= T(tol) &&
          std::abs(T(ega::dot(f1, f2))) <= T(tol))) {
        throw std::invalid_argument(
            "get_motor_from_matrix: the rotation block is not orthonormal");
    }
    if (!(std::abs(T(ega::wdg(f1, f2)) - T(1.0)) <= T(tol))) {
        throw std::invalid_argument(
            "get_motor_from_matrix: the rotation block is not right-handed");
    }
    // the ega2d rotor of the turn, cos(theta/2) - sin(theta/2) e12, from
    // (2 cos(theta), 2 sin(theta))
    MVec2d_E<T> const R =
        hd::ga::detail::ega2d_turn_rotor(T(f1.x + f2.y), T(f1.y - f2.x), T(2.0));
    // the turn about the origin, then the translation (get_motor(P, theta)'s form)
    MVec2dp_U<T> const M_turn(Vec2dp<T>(0.0, 0.0, -R.c1), PScalar2dp<T>(R.c0));
    return rgpr(get_motor(Vec2dp<T>(m[0][2] / s, m[1][2] / s, 0.0)), M_turn);
}

// the same for a matrix in foreign memory, by rows, by columns or with a stride
// (detail/ga_matrix_view.hpp)
template <typename E, typename Extents, typename Layout, typename Accessor>
    requires(hd::ga::detail::matrix_view<E, Extents, 3, 3>)
inline MVec2dp_U<std::remove_cv_t<E>>
get_motor_from_matrix(std::mdspan<E, Extents, Layout, Accessor> const& m,
                      value_t tol = eps_congruent)
{
    return get_motor_from_matrix(hd::ga::detail::matrix_rows(m), tol);
}

} // namespace hd::ga::pga
