#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "../detail/ga_segment_distance.hpp"
#include "../ga_usr_consts.hpp"
#include "ga_pga2dp_ops_basics.hpp"
#include "ga_pga2dp_ops_products.hpp"

#include <array>       // std::array
#include <numbers>     // std::numbers::pi_v
#include <span>        // std::span
#include <stdexcept>   // std::invalid_argument
#include <type_traits> // std::type_identity_t
#include <utility>     // std::forward
#include <vector>      // std::vector

/////////////////////////////////////////////////////////////////////////////////////////
// provides functionality that is based on pga2dp ops basics and products:
//
// - angle()                             -> angle operations
// - rexp()                              -> exponential (w.r.t. rgpr)
// - rlog()                              -> logarithm (w.r.t. rgpr, inverse of rexp)
// - rlog_shortest()                     -> the shortest motion's generator (|angle| <=
// pi)
// - motion_error_body(),                -> the twist from M_ref to M (relative log)
//   motion_error_world()
// - rlog_continued()                    -> the generator nearest a previous one (turns)
// - rsqrt(M)                            -> sqrt of a motor (w.r.t. rgpr)
//
// - get_motor()                         -> provide a motor from (point, phi), or (delta),
// - get_motor_from_lines()              -> provide a motor (from two line reflections)
// - move2dp(), move2dp_opt()            -> move object with motor
//
// - project_onto(), reject_from()       -> simple projection and rejection
// - expand()                            -> expansion: new line through point
//                                                     perpendicular to line
// - ortho_proj2dp()                     -> orthogonal projection onto object
// - central_proj2dp()                   -> central projection towards origin onto object
// - ortho_antiproj2dp()                 -> orthogonal antiprojection onto object
// - central_antiproj2dp()               -> central antiprojection onto object
// - reflect_on()                        -> reflections
// - invert_on()                         -> inversions
// - sup()                               -> point on line that is nearest to origin
// - att()                               -> object attitude
// - normal_from_line()                  -> the unit normal of a line
// - line_from_normal()                  -> the line with a normal, through a point
//
// - to_vec2d(), to_pscalar2d()          -> the Euclidean (ega) part of an object
// - couple()                             -> a torque lifted to a bivector of zero weight
// - dist2dp()                           -> Euclidean distance and homogeneous magnitude
// - segment_distance()                  -> distance of two segments (bounded lines)
// - convex_distance(), box_faces()      -> how far a point, or a segment, is outside a
//                                          convex region given by its face lines
//
// - is_congruent()                      -> Same up to a scalar factor (is same subspace)
// - is_close()                          -> Same value within a RELATIVE tolerance
// - is_same_motion()                    -> Do two motors describe the same rigid
//                                          motion? (motors double-cover them)
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::pga {

////////////////////////////////////////////////////////////////////////////////
// angle operations 2dp
////////////////////////////////////////////////////////////////////////////////

// return the angle between of two vectors, i.e. directions to points at infinity
// range of angle: 0 <= angle <= pi
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
inline std::common_type_t<T, U> angle(Vec2dp<T> const& v1, Vec2dp<U> const& v2)
{
    using ctype = std::common_type_t<T, U>;

    // angle is defined only between directions towards infinity
    // thus only the bulk part is considered
    // (allows angle measurement between points and directions)

    ctype nrm_prod = ctype(bulk_nrm(v1)) * ctype(bulk_nrm(v2));
    hd::ga::detail::check_nonzero(nrm_prod, "angle: operand");
    // the sine and the cosine, both times nrm_prod: atan2 is accurate at every angle,
    // where acos() of the cosine alone loses digits near 0 and pi (0 for every angle
    // below 1e-8).
    //
    // The wedge's bulk is the wedge of the directions, whatever the weights are.
    return std::atan2(ctype(bulk_nrm(wdg(v1, v2))), ctype(dot(v1, v2)));
}

// return the angle between two bivectors, i.e. between two lines
// range of angle: 0 <= angle <= pi
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::common_type_t<T, U> angle(BiVec2dp<T> const& B1, BiVec2dp<U> const& B2)
{

    using ctype = std::common_type_t<T, U>;
    ctype contr = ctype(r_weight_contract2dp(B1, B2));
    // hint: weight_nrm returns a pscalar2dp! ctype() required around each single result,
    // otherwise geometric product between pseudoscalars evaluated, which evaluates to
    // zero
    // an ideal (zero-weight) line has no angle: refused, not pi/2
    ctype const w1 = ctype(weight_nrm(B1));
    ctype const w2 = ctype(weight_nrm(B2));
    hd::ga::detail::check_unitization(w1, "angle: line");
    hd::ga::detail::check_unitization(w2, "angle: line");
    // the weight of the lines' meet is the sine, times w1 w2 like the contraction; atan2
    // is accurate at every angle (see angle(Vec2dp, Vec2dp))
    return std::atan2(ctype(weight_nrm(rwdg(B1, B2))), contr);
}


////////////////////////////////////////////////////////////////////////////////
// rexp(motor) and rsqrt(motor) with respect to the regressive geometric product rgpr()
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dp_U<T> rexp(Vec2dp<T> const& arg)
{
    auto w_sq = weight_nrm_sq(arg); // rotation angle^2
    if (w_sq == T(0.0)) {
        // pure translation

        // arg = att(bulk_dual(delta)) to move in direction of vector delta
        return MVec2dp_U<T>(arg, PScalar2dp<T>(1.0));
    }

    // rotation with angle != 0
    T phi = arg.z;                   // arg.z == rotation angle
    T scale = std::sin(phi) / arg.z; // unitize arg and multiply by sin(phi)
    return unitize(MVec2dp_U<T>(arg * scale, PScalar2dp<T>(std::cos(phi))));
}

// declared ahead: rsqrt() roots the far sheet through it
template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dp<T> rlog(MVec2dp_U<T> const& M_in);

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dp_U<T> rsqrt(MVec2dp_U<T> const& M_in)
{
    // rsqrt(M) == rexp(0.5 * rlog(M)), so the far root's rule is rlog()'s: within 64 eps
    // of -I (a full turn, whose centre M does not determine) the motor -M, the same
    // motion, is rooted, and rsqrt(-I) == I. Like rlog() it reads the motion, not the
    // scale: a multiple of a motor has the same root, a unit motor (until 2026-12-24 the
    // closed form took M as it came, and the root of 2 M was wrong).
    //
    // On the far sheet (pseudoscalar part below 0) it is computed as rexp(0.5 * rlog(M)).
    // The closed form unitize(M + I) loses digits as M nears -I, where M + I is a small
    // difference: 2e-4 rad short of a full turn with a translation of 1e3, built as a
    // product, the square of the root was 3.9e-8 off M, now at most 1.7e-13. Until
    // 2026-12-22 the far root itself threw (M + I has no weight to unitize there). The
    // near sheet keeps the closed form.
    MVec2dp_U<T> const M = unitize(M_in);
    if (M.c3 < T(0.0)) return rexp(T(0.5) * rlog(M));
    return unitize(M + PScalar2dp<T>(1.0));
}

////////////////////////////////////////////////////////////////////////////////
// rlog() with respect to rgpr() -- the inverse of rexp(): for a (unit) motor M it returns
// the vector generator arg with rexp(arg) == M.
//
// A 2dp motor is M = p*sin(phi) + e321*cos(phi) (rotation by phi about the point p), so
// for a unit motor the e3 (weight) component is sin(phi) and the pseudoscalar is
// cos(phi). rexp() builds the rotation branch as arg * sin(phi)/arg.z with arg.z = phi,
// so the inverse is arg = M_vec * (phi / sin(phi)) with arg.z = phi. A pure translation
// (phi ~ 0) has arg.z = 0 and M = (arg, 1), so arg is just the vector part.
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dp<T> rlog(MVec2dp_U<T> const& M_in)
{
    auto M = unitize(M_in);
    // THE FAR ROOT, and near it: -M -- the same motion on the near sheet -- is read
    // instead. AT the root (a full turn of the motor, cos phi = -1) the vector part of
    // M is the translation NEGATED, which this returned until 2026-10-27; NEAR it the
    // centre is read through phi / sin(phi), which grows without bound (see the pga3dp
    // rlog). On the near sheet the quotient is ~1.
    if (M.c3 <= T(-1.0) + T(64.0) * eps) M = -M;
    T const vz = M.c2;                // e3 (weight) component = sin(phi)
    T const ps = M.c3;                // pseudoscalar          = cos(phi)
    T const phi = std::atan2(vz, ps); // rotation angle
    T const s = std::sin(phi);
    if (std::abs(s) < eps) {
        // phi ~ 0: a pure translation, the identity or a small rotation. (The other
        // root, phi ~ pi, was taken to the near sheet above.)
        //
        // Below detail::rotation_floor (1.1e-15 rad in every precision) a rotation is
        // none: rexp(arg) with arg.z = 0 gives (arg, 1), so the vector part is arg.
        if (std::abs(s) < T(hd::ga::detail::rotation_floor)) {
            return Vec2dp<T>(M.c0, M.c1, T(0.0));
        }
        // Above it -- only in float, where eps is 6.0e-7; in double the two coincide --
        // a small rotation: phi / sin(phi) = 1 + phi^2/6 + ..., and the first omitted
        // term of the series cut after its constant, phi^2/6 < eps^2 / 6, is far below a
        // unit of the last place, so the vector part is the generator's as it stands;
        // phi itself is kept. Until 2026-12-23 phi was set to 0 for every |s| < eps,
        // which lost a rotation below 6.0e-7 rad in float: rexp() kept it, its logarithm
        // did not.
        return Vec2dp<T>(M.c0, M.c1, phi);
    }
    T const scale = phi / s; // inverse of rexp()'s sin(phi)/phi
    return Vec2dp<T>(M.c0 * scale, M.c1 * scale, phi);
}


////////////////////////////////////////////////////////////////////////////////
// READING A MOTION OFF A MOTOR -- the 2D twins of the pga3dp functions, see there and
// ga_docu.pdf, "Reading an angle off a motor". rlog() inverts rexp() on the motors
// themselves, both sheets: the full angle (twice arg.z) lies in (-2 pi, 2 pi], and M and
// -M read a full turn apart.
//
//   - rlog_shortest(M): the generator of the representative of +-M whose pseudoscalar
//     component is not negative -- a full angle in [-pi, pi].
//
//   - motion_error_body(M_ref, M) / motion_error_world(M_ref, M): the twist carrying
//     M_ref to M, in M_ref's body axes or in world axes, 2 rlog_shortest of
//     rrev(M_ref) (x) M or M (x) rrev(M_ref).
//
//   - rlog_continued(M, L_prev): rlog(M) over whole turns about its own pivot, the one
//     nearest the previous generator L_prev; a read-out fed its own previous value
//     follows any number of turns while the motion changes by less than half a turn
//     between reads. At a whole number of turns the turns continue about L_prev's pivot
//     (see the pga3dp twin for when that generates M).
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dp<T> rlog_shortest(MVec2dp_U<T> const& M)
{
    return rlog(M.c3 >= T(0.0) ? M : MVec2dp_U<T>(-M));
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dp<T> motion_error_body(MVec2dp_U<T> const& M_ref, MVec2dp_U<T> const& M)
{
    return T(2.0) * rlog_shortest(rgpr(rrev(M_ref), M));
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dp<T> motion_error_world(MVec2dp_U<T> const& M_ref, MVec2dp_U<T> const& M)
{
    return T(2.0) * rlog_shortest(rgpr(M, rrev(M_ref)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dp<T> rlog_continued(MVec2dp_U<T> const& M, Vec2dp<T> const& L_prev)
{
    Vec2dp<T> const L0 = rlog(M);
    T const phi = L0.z; // the half angle about the pivot L0 / L0.z
    if (phi == T(0.0)) {
        // no rotation of its own: a translation, or a whole number of turns -- the turns
        // L_prev carries continue about L_prev's pivot (exact for a rotation; a
        // translation cannot share one generator with whole turns: see the pga3dp twin).
        // A rotation below detail::rotation_floor has no pivot: rlog() reads it as none,
        // an exact 0, so it lands here; one above it has a pivot, L0 / phi.
        if (L_prev.z == T(0.0)) return L0;
        return L0 + (std::round(L_prev.z / std::numbers::pi_v<T>) *
                     std::numbers::pi_v<T> / L_prev.z) *
                        L_prev;
    }
    // whole turns (k pi in this half-angle convention) about the same pivot: the
    // generator scales, and rexp of it is +-M
    T const k = std::round((L_prev.z - phi) / std::numbers::pi_v<T>);
    return L0 * ((phi + k * std::numbers::pi_v<T>) / phi);
}

////////////////////////////////////////////////////////////////////////////////
// 2dp motor operations (translation and rotation)
//
// Every motor in pga2dp is an odd-grade multivector MVec2dp_U.
//
// A proper isometry in 2dp has a fixed point p = p.x e1 + p.y e2 + p.z e3
// around which a rotation occurs with an angle phi.
//
// Every rotating motor has the form: M = p sin(phi) + e321 cos(phi).
//
// Translations can be covered by a rotation around a point at infinity.
//
// Combined rotations and translations must be created by concatenating the motion
// operations in the sequence rgpr(motor_applied_last, motor_applied_first)
////////////////////////////////////////////////////////////////////////////////

// create a (unitized) motor from a fixed point and a turning angle
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec2dp_U<std::common_type_t<T, U>> get_motor(Vec2dp<T> const& P, U theta)
{
    // point p must be unitized to avoid suprises. "Carries weight" is detail::has_weight,
    // the predicate unitize() and try_unitize() share: until 2026-10-27 the unitization
    // below tested the squared weight against eps, so a point of weight 1e-9 was used as
    // it stood and the motor turned about the wrong point
    auto P_weight_nrm_sq = weight_nrm_sq(P);
    if (!detail::has_weight(P_weight_nrm_sq)) {
        throw std::invalid_argument(
            "get_motor: Cannot use ideal points P with P.z == 0.0");
    }
    auto Pn{P};
    if (detail::has_weight(P_weight_nrm_sq) && (P_weight_nrm_sq != 1.0)) {
        Pn = unitize(P);
    }

    using ctype = std::common_type_t<T, U>;
    ctype half_angle = 0.5 * theta;
    return unitize(MVec2dp_U<ctype>(Vec2dp<ctype>(Pn * std::sin(half_angle)),
                                    PScalar2dp<ctype>(std::cos(half_angle))));
}

// Create a translation motor from a translation delta = vec2dp(delta_x, delta_y, 0)
// Move in direction and by length of translation vector (length = bulk_nrm(delta))
// ATTENTION: The translation is assumed to be a direction, i.e. with z-component == 0.
//            The z-component is ignored and only the x- and y-components are used.
//            Due to the application via the regressive sandwich product the vector in
//            the motor needs to be multiplied by 0.5
//
// The function implements a motor calculated from exp_{\veedot}(P)
// with the vector P = 0.5 * bulk_dual(delta) \vee H_{2dp} = 0.5 * att(bulk_dual(delta))
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dp_U<T> get_motor(Vec2dp<T> const& delta)
{
    return MVec2dp_U<T>(0.5 * Vec2dp<T>(-delta.y, delta.x, T(0.0)), PScalar2dp<T>(1.0));
}

// overload of translation motor for a Vector2d:
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dp_U<T> get_motor(Vector2d<T> const& delta)
{
    return MVec2dp_U<T>(0.5 * Vec2dp<T>(-delta.y, delta.x, T(0.0)), PScalar2dp<T>(1.0));
}

// create a (unitized) motor directly from two consequtive reflections across two
// (potentially intersecting) lines
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec2dp_U<std::common_type_t<T, U>> get_motor_from_lines(BiVec2dp<T> const& B1,
                                                                   BiVec2dp<U> const& B2)
{
    // take lines (=bivectors) as input and return a motor M
    // 1st apply reflection across line B1, then across B2 to get a motor that rotates
    // around the intersection point of lines B1 and B2
    // or translates if the lines are parallel
    //
    // for use of motor M either directly on object u:
    //
    //     auto v_moved = gr1( rgpr(rgpr(M, v), rrev(M)) );
    // or
    //     auto B_moved = gr2( rgpr(rgpr(M, B), rrev(M)) );
    // or
    //     auto v_moved = move2dp(v,M);  // moves v according to the motor M
    //     auto B_moved = move2dp(B,M);  // moves B according to the motor M

    // lines B1 and B2 need to be unitized to avoid surprises -- and must be lines: the
    // horizon is no mirror (refused since 2026-12-31, as get_motor(P, theta) does)
    auto w_nrm_sq = weight_nrm_sq(B1);
    if (!detail::has_weight(w_nrm_sq) || !detail::has_weight(weight_nrm_sq(B2))) {
        throw std::invalid_argument(
            "get_motor_from_lines: Cannot use ideal lines with weight_nrm_sq == 0.0");
    }
    auto Bu1{B1};
    if (w_nrm_sq != 1.0) {
        Bu1 = unitize(Bu1);
    }
    w_nrm_sq = weight_nrm_sq(B2);
    auto Bu2{B2};
    if (w_nrm_sq != 1.0) {
        Bu2 = unitize(Bu2);
    }

    auto M = rgpr(Bu2, Bu1);
    w_nrm_sq = weight_nrm_sq(M);
    if (detail::has_weight(w_nrm_sq) && (w_nrm_sq != 1.0)) {
        M = unitize(M);
    }
    return M; // based on the regressive geometric product
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec2dp<std::common_type_t<T, U>> move2dp(Vec2dp<T> const& v,
                                                   MVec2dp_U<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // moves v (a vector representing a projective point) according to the motor M
    using ctype = std::common_type_t<T, U>;
    return Vec2dp<ctype>(gr1(rgpr(rgpr(M, v), rrev(M))));
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec2dp<std::common_type_t<T, U>> move2dp(BiVec2dp<T> const& B,
                                                     MVec2dp_U<U> const& M)
{
    // motor M must be unitized to avoid surprises

    // moves B (a bivector representing a line) according to the motor M
    using ctype = std::common_type_t<T, U>;
    return BiVec2dp<ctype>(gr2(rgpr(rgpr(M, B), rrev(M))));
}

// rotate a motor (required for robotics applications using kinematic chains)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec2dp_U<std::common_type_t<T, U>> move2dp(MVec2dp_U<T> const& M_orig,
                                                      MVec2dp_U<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // moves M_orig (a motor) according to the motor M
    // e.g. kinematic chains in robotics application with coupled joints
    // effectively "rotating the rotation direction"
    using ctype = std::common_type_t<T, U>;
    return MVec2dp_U<ctype>(rgpr(rgpr(M, M_orig), rrev(M)));
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec2dp<std::common_type_t<T, U>> move2dp(MVec2dp<T> const& MV,
                                                    MVec2dp_U<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // rotate one multivector MV with motor M
    // (only rotates the vector and bivector components of the 2dp multivector)
    using ctype = std::common_type_t<T, U>;
    return MVec2dp<ctype>(rgpr(rgpr(M, MV), rrev(M)));
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec2dp<std::common_type_t<T, U>> move2dp_opt(Vec2dp<T> const& v,
                                                       MVec2dp_U<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // move one vector v with motor M (optimized)
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (pga2dp regressive sandwich product)
    ctype const h0 = M.c2 * M.c2;
    ctype const h1 = M.c3 * M.c3;
    ctype const h2 = 2.0 * M.c2 * M.c3;

    ctype const k11 = -h0 + h1;
    ctype const k12 = -h2;
    ctype const k13 = 2.0 * (M.c0 * M.c2 + M.c1 * M.c3);

    ctype const k21 = h2;
    ctype const k22 = k11;
    ctype const k23 = 2.0 * (-M.c0 * M.c3 + M.c1 * M.c2);

    ctype const k33 = h0 + h1;

    return Vec2dp<ctype>(k11 * v.x + k12 * v.y + k13 * v.z,
                         k21 * v.x + k22 * v.y + k23 * v.z, k33 * v.z);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<Vec2dp<std::common_type_t<T, U>>>
move2dp(std::vector<Vec2dp<T>> const& vec, MVec2dp_U<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // move many vectors vec(v) with motor M (optimized)
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (pga2dp regressive sandwich product)
    ctype const h0 = M.c2 * M.c2;
    ctype const h1 = M.c3 * M.c3;
    ctype const h2 = 2.0 * M.c2 * M.c3;

    ctype const k11 = -h0 + h1;
    ctype const k12 = -h2;
    ctype const k13 = 2.0 * (M.c0 * M.c2 + M.c1 * M.c3);

    ctype const k21 = h2;
    ctype const k22 = k11;
    ctype const k23 = 2.0 * (-M.c0 * M.c3 + M.c1 * M.c2);

    ctype const k33 = h0 + h1;

    std::vector<Vec2dp<ctype>> result(vec.size());

    for (size_t i = 0; i < vec.size(); ++i) {
        auto const& v = vec[i];
        result[i] = Vec2dp<ctype>(k11 * v.x + k12 * v.y + k13 * v.z,
                                  k21 * v.x + k22 * v.y + k23 * v.z, k33 * v.z);
    }
    return result;
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec2dp<std::common_type_t<T, U>> move2dp_opt(BiVec2dp<T> const& B,
                                                         MVec2dp_U<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // move one bivector B with motor M (optimized)
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (pga2dp regressive sandwich product)
    ctype const h0 = M.c2 * M.c2;
    ctype const h1 = M.c3 * M.c3;
    ctype const h2 = 2.0 * M.c2 * M.c3;

    ctype const k11 = -h0 + h1;
    ctype const k12 = -h2;
    ctype const k21 = h2;
    ctype const k22 = k11;

    ctype const k31 = 2.0 * (M.c0 * M.c3 + M.c1 * M.c2);
    ctype const k32 = 2.0 * (-M.c0 * M.c2 + M.c1 * M.c3);
    ctype const k33 = h0 + h1;

    return BiVec2dp<ctype>(k11 * B.x + k12 * B.y, k21 * B.x + k22 * B.y,
                           k31 * B.x + k32 * B.y + k33 * B.z);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<BiVec2dp<std::common_type_t<T, U>>>
move2dp(std::vector<BiVec2dp<T>> const& bvec, MVec2dp_U<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // move many bivectors bvec(B) with motor M (optimized)
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (pga2dp regressive sandwich product)
    ctype const h0 = M.c2 * M.c2;
    ctype const h1 = M.c3 * M.c3;
    ctype const h2 = 2.0 * M.c2 * M.c3;

    ctype const k11 = -h0 + h1;
    ctype const k12 = -h2;
    ctype const k21 = h2;
    ctype const k22 = k11;

    ctype const k31 = 2.0 * (M.c0 * M.c3 + M.c1 * M.c2);
    ctype const k32 = 2.0 * (-M.c0 * M.c2 + M.c1 * M.c3);
    ctype const k33 = h0 + h1;

    std::vector<BiVec2dp<ctype>> result(bvec.size());

    for (size_t i = 0; i < bvec.size(); ++i) {
        auto const& B = bvec[i];
        result[i] = BiVec2dp<ctype>(k11 * B.x + k12 * B.y, k21 * B.x + k22 * B.y,
                                    k31 * B.x + k32 * B.y + k33 * B.z);
    }
    return result;
}


////////////////////////////////////////////////////////////////////////////////
// Projections for 2dp: the target's scale is divided out, the source's is kept, and
// the result is left as it is. For a canonical representative call try_unitize()
// on it: that unitizes where there is weight and returns an ideal result
// unchanged, which is what a projection may legitimately produce.
//
// ortho_proj2dp(a, b)     = rwdg(b, r_weight_expand2dp(a, b) )
// (a projected orthogonally onto b, effectively creating a new a' contained in b)
// REQUIRES: gr(a) < gr(b)
//
// central_proj2dp(a, b)   = rwdg(b, r_bulk_expand2dp(a, b) )
// (a projected centrally towards origin onto b, effectively creating a new a'
// contained in b)
// REQUIRES: gr(a) < gr(b)
//
// ortho_antiproj2dp(a, b) = wdg(b, r_weight_contract2dp(a, b) )
// (a projected orthogonally onto b, effectively creating a new a' containing b)
// REQUIRES: gr(a) > gr(b)
//
// central_antiproj2dp(a, b) = wdg(b, r_bulk_contract2dp(a, b) )
// (a antiprojected centrally towards the origin onto b, effectively creating a new a'
// containing b -- the antiprojection counterpart of central_proj2dp, completing the
// four-way family: orthogonal / central x projection / antiprojection)
// REQUIRES: gr(a) > gr(b)
//
////////////////////////////////////////////////////////////////////////////////

template <typename arg1, typename arg2> decltype(auto) ortho_proj2dp(arg1&& a, arg2&& b)
{
    // REQUIRES: gr(a) < gr(b), or does not compile!

    // project the smaller grade object onto to larger grade object
    auto p = rwdg(std::forward<arg2>(b),
                  r_weight_expand2dp(std::forward<arg1>(a), std::forward<arg2>(b)));

    // the expression is quadratic in b: remove b's scale, keep a's (a projection is
    // linear in what is projected). Call try_unitize() on the result if a canonical
    // representative is wanted.
    return detail::by_weight_sq(p, weight_nrm_sq(b));
}

template <typename arg1, typename arg2> decltype(auto) central_proj2dp(arg1&& a, arg2&& b)
{
    // REQUIRES: gr(a) < gr(b), or does not compile!

    // project the smaller grade object onto to larger grade object
    auto p = rwdg(std::forward<arg2>(b),
                  r_bulk_expand2dp(std::forward<arg1>(a), std::forward<arg2>(b)));

    // the expression is quadratic in b: remove b's scale, keep a's (a projection is
    // linear in what is projected). Call try_unitize() on the result if a canonical
    // representative is wanted.
    return detail::by_weight_sq(p, weight_nrm_sq(b));
}

template <typename arg1, typename arg2>
decltype(auto) ortho_antiproj2dp(arg1&& a, arg2&& b)
{
    return detail::by_weight_sq(
        wdg(std::forward<arg2>(b),
            r_weight_contract2dp(std::forward<arg1>(a), std::forward<arg2>(b))),
        weight_nrm_sq(b));
}

template <typename arg1, typename arg2>
decltype(auto) central_antiproj2dp(arg1&& a, arg2&& b)
{
    // REQUIRES: gr(a) > gr(b), or does not compile!

    return detail::by_weight_sq(
        wdg(std::forward<arg2>(b),
            r_bulk_contract2dp(std::forward<arg1>(a), std::forward<arg2>(b))),
        weight_nrm_sq(b));
}


////////////////////////////////////////////////////////////////////////////////
// projections, rejections
////////////////////////////////////////////////////////////////////////////////

// projection of a vector v1 onto vector v2
// returns component of v1 parallel to v2
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec2dp<std::common_type_t<T, U>> project_onto(Vec2dp<T> const& v1,
                                                        Vec2dp<U> const& v2)
{
    using ctype = std::common_type_t<T, U>;
    // equal grades: the projection can only be a multiple of the target. The bulk norm
    // is what inv() divides by in a degenerate metric -- written out, so that this
    // expression reads the same in every algebra
    ctype const nsq = ctype(bulk_nrm_sq(v2));
    detail::check_invertible<ctype>(
        nsq, ctype(bulk_nrm_sq(v2)) + ctype(weight_nrm_sq(v2)), "vector");
    return Vec2dp<ctype>(ctype(dot(v1, v2)) / nsq * v2);
}

// rejection of vector v1 from a vector v2
// returns component of v1 perpendicular to v2
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec2dp<std::common_type_t<T, U>> reject_from(Vec2dp<T> const& v1,
                                                       Vec2dp<U> const& v2)
{
    using ctype = std::common_type_t<T, U>;
    return Vec2dp<ctype>(v1 - project_onto(v1, v2));

    // works, but is more effort compared to solution via projection and vector difference
    // return Vec2dp<ctype>(gr1(wdg(v1, v2) * inv(v2)));
}


// projection of a vector v onto a bivector B (a line)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec2dp<std::common_type_t<T, U>> project_onto(Vec2dp<T> const& v,
                                                        BiVec2dp<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    return Vec2dp<ctype>(ortho_proj2dp(v, B));
}

// rejection of vector v from a bivector B (a line)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec2dp<std::common_type_t<T, U>> reject_from(Vec2dp<T> const& v,
                                                       BiVec2dp<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    return Vec2dp<ctype>(v - project_onto(v, B));
}

// expand to a new line with goes through point p and is perpendicular to line l
// => returns a line (aka a bivector)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Line2d<std::common_type_t<T, U>> expand(Point2d<T> const& p, Line2d<U> const& l)
{
    return r_weight_expand2dp(Point2dp<std::common_type_t<T, U>>(p), l);
}


////////////////////////////////////////////////////////////////////////////////
// reflections
//
// see MacDonald, "Linear and geometric algebra", p. 129, theorem 7.10:
// The j-blade U reflected in the k-dimensional subspace B is
// M_B(U) = (-1)^[j*(k+1)] B ⟇ U ⟇ B^(-1) = (-1)^[j*(k+1)] B ⟇ U ⟇ rrev(B)
////////////////////////////////////////////////////////////////////////////////

// reflect a vector u in an arbitrary bivector, i.e. a line
// the target's scale is divided out, so B need not be unitized
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec2dp<std::common_type_t<T, U>> reflect_on(Vec2dp<T> const& v,
                                                      BiVec2dp<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    return detail::by_weight_sq(Vec2dp<ctype>(-gr1(rgpr(rgpr(B, v), rrev(B)))),
                                weight_nrm_sq(B));
}

// reflect a bivector UB in an arbitrary bivector B (both modelling lines)
// the target's scale is divided out, so B need not be unitized
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec2dp<std::common_type_t<T, U>> reflect_on(BiVec2dp<T> const& UB,
                                                        BiVec2dp<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    return detail::by_weight_sq(BiVec2dp<ctype>(gr2(rgpr(rgpr(B, UB), rrev(B)))),
                                weight_nrm_sq(B));
}


////////////////////////////////////////////////////////////////////////////////
// inversion
// (=point reflection resuling from reflecting across two perpendicular lines)
// the resulting positive sign comes from the two consecutive reflections
////////////////////////////////////////////////////////////////////////////////

// (point-)reflect a point q in an arbitrary point p
// the target's scale is divided out, so p need not be unitized
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec2dp<std::common_type_t<T, U>> invert_on(Vec2dp<T> const& q,
                                                     Vec2dp<U> const& p)
{
    using ctype = std::common_type_t<T, U>;
    return detail::by_weight_sq(Vec2dp<ctype>(gr1(rgpr(rgpr(p, q), rrev(p)))),
                                weight_nrm_sq(p));
}

// (point-)reflect a line l in an arbitrary point p
// the target's scale is divided out, so p need not be unitized
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec2dp<std::common_type_t<T, U>> invert_on(BiVec2dp<T> const& l,
                                                       Vec2dp<U> const& p)
{
    using ctype = std::common_type_t<T, U>;
    return detail::by_weight_sq(BiVec2dp<ctype>(gr2(rgpr(rgpr(p, l), rrev(p)))),
                                weight_nrm_sq(p));
}


////////////////////////////////////////////////////////////////////////////////
// support: nearest point to the origin (by projecting origin onto line)
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
Vec2dp<T> sup(BiVec2dp<T> const& B)
{
    // REQUIRES: a line (BiVec2dp) as argument

    // NOTE: sup() is ortho_proj*(origin, target), so it INHERITS that function's
    // contract -- including the one the opt-out changes: under
    // _HD_GA_FAST_PROJECTION_ON_UNITIZED the target's weight is not divided out, so the
    // argument must be unitized by the caller or the result comes back scaled by its
    // weight squared. In the default build any scale works.

    // project origin onto line
    return ortho_proj2dp(O_2dp, B);
}


////////////////////////////////////////////////////////////////////////////////
// attitude operations: att = rwdg( u, cmpl(e3_2dp) ) = rwdg(u, H_2dp)
//
// (the attitude is the intersection of the object with the horizon)
// the result of att(object_with_grade_k) is an object with grade k-1
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dp<T> att(Vec2dp<T> const& v)
{
    return Scalar2dp<T>(v.z);
}

template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dp<T> att(Point2dp<T> const& p)
{
    return Scalar2dp<T>(p.z);
}

// return the attitude (i.e. the direction vector) of the line
template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dp<T> att(BiVec2dp<T> const& B)
{
    return Vec2dp<T>(B.x, B.y, T(0.0));
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dp<T> att(Line2d<T> const& l)
{
    return Vec2dp<T>(l.x, l.y, T(0.0));
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dp<T> att(PScalar2dp<T> ps)
{
    // rwdg(ps, H_2dp) = ps * H_2dp, and H_2dp = -e12_2dp
    return BiVec2dp<T>(T(0.0), T(0.0), -T(ps));
}


////////////////////////////////////////////////////////////////////////////////
// a line and its normal: normal_from_line(), line_from_normal()
//
// The normal n is a direction, a vector of zero weight. It points to the side on which
// wdg(P, line) is positive, to the RIGHT of the line's direction, and the two functions
// undo each other: for a line l of weight one
//
//     line_from_normal(normal_from_line(l), sup(l)) == l
//
// with sup(l) the point of l nearest to the origin.
////////////////////////////////////////////////////////////////////////////////

// the unit normal of a line of any weight, its weight dual. The line at infinity has no
// normal and is refused. The Euclidean normal is to_vec2d(normal_from_line(l)).
template <typename T>
    requires(numeric_type<T>)
inline Vec2dp<T> normal_from_line(BiVec2dp<T> const& l)
{
    return weight_dual(unitize(l));
}

// the line of weight one with the normal n through the point P (default: the origin):
// the attitude of the line bulk_dual(n) through the origin, joined with P. In
// components, for a unit normal and a unitized point,
//
//     BiVec2dp(-n.y, n.x, n.x * P.x + n.y * P.y)
//
// Neither the length of n nor the weight of P moves the line. A normal that carries
// weight is a point and is refused, which also catches the two arguments exchanged; so
// are a zero normal and a point at infinity.
template <typename T>
    requires(numeric_type<T>)
inline BiVec2dp<T> line_from_normal(Vec2dp<T> const& n, Vec2dp<T> const& P = O_2dp)
{
    if (detail::has_weight(n.z * n.z)) {
        throw std::invalid_argument(
            "line_from_normal: the normal carries weight, so it is a point");
    }
    T const n_len = std::sqrt(n.x * n.x + n.y * n.y);
    detail::check_nonzero<T>(n_len, "normal (line_from_normal)");
    return wdg(unitize(P), att(bulk_dual(T(1.0) / n_len * n)));
}

// the same from Euclidean arguments. Vec2d, and Vector2d and Point2d derived from it,
// hold coordinates only, so the position of an argument decides what it is: the first one
// is the normal, a direction, the second one a point. Exchanged arguments are therefore
// not noticed here.
template <typename T>
    requires(numeric_type<T>)
inline BiVec2dp<T> line_from_normal(Vec2d<T> const& n, Vec2d<T> const& P = ega::O_2d)
{
    return line_from_normal(Vec2dp<T>(n, T(0.0)), Vec2dp<T>(P, T(1.0)));
}

template <typename T>
    requires(numeric_type<T>)
inline BiVec2dp<T> line_from_normal(Vec2dp<T> const& n, Vec2d<T> const& P)
{
    return line_from_normal(n, Vec2dp<T>(P, T(1.0)));
}

template <typename T>
    requires(numeric_type<T>)
inline BiVec2dp<T> line_from_normal(Vec2d<T> const& n, Vec2dp<T> const& P)
{
    return line_from_normal(Vec2dp<T>(n, T(0.0)), P);
}


////////////////////////////////////////////////////////////////////////////////
// to_vec2d / to_pscalar2d: the Euclidean content of a pga object
//
// The 2dp counterpart of the 3dp family; the reasoning is stated there. WHICH part comes
// back is decided by the RETURN TYPE, since every grade has at most one part of each
// Euclidean type:
//
//     to_vec2d(Vec2dp)        position of a point, or direction of an ideal vector
//     to_vec2d(BiVec2dp)      direction of a line      (its weight part)
//     to_pscalar2d(BiVec2dp)  moment of a line         (its bulk part)
//
// In 2d the bivector IS the pseudoscalar, so a line's moment about the origin is a
// PScalar2d rather than a bivector: for the line through p with direction d it is the
// area p ^ d, which is why the line through (2, 0) along (0, 1) is BiVec2dp(0, 1, 2).
// Neither part is normalized here.
//
// to_vec2d(Vec2dp) asks about the weight the way try_unitize() does -- see the 3dp block.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
inline Vec2d<T> to_vec2d(Vec2dp<T> const& v)
{
    if (detail::has_weight(v.z * v.z)) {
        T const inv = T(1.0) / v.z; // a point: its Euclidean position
        return Vec2d<T>(v.x * inv, v.y * inv);
    }
    return Vec2d<T>(v.x, v.y); // an ideal vector: its direction
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec2d<T> to_vec2d(BiVec2dp<T> const& l)
{
    return Vec2d<T>(l.x, l.y);
}

template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2d<T> to_pscalar2d(BiVec2dp<T> const& l)
{
    return PScalar2d<T>(l.z);
}

////////////////////////////////////////////////////////////////////////////////
// couple: a torque lifted into pga, the wrench of a torque with no force
//
// A torque M (an ega2d pseudoscalar, positive counter-clockwise) acts on a body as the
// bivector of zero weight whose bulk, the e12 component, is M (ga_docu, "Modeling force
// and torque"): the ideal line scaled by M, and the lift for which to_pscalar2d() is the
// return trip. It has the same moment about every point,
//
//     moment_about(R, couple(M)) == couple(M)        for every point R
//
// with the sign moment_about() reports, so wdg(P, f) + couple(M) is the force line moved
// sideways by the couple. Same construction as the 3D case.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dp<T> couple(PScalar2d<T> M)
{
    return BiVec2dp<T>(T(0.0), T(0.0), T(M));
}

////////////////////////////////////////////////////////////////////////////////
// 2dp euclidean distance
////////////////////////////////////////////////////////////////////////////////

// returns the euclidean distance between objects as homogeneous magnitude
template <typename arg1, typename arg2> DualNum2dp<value_t> dist2dp(arg1&& a, arg2&& b)
{
    if constexpr (gr(std::decay_t<arg1>{}) + gr(std::decay_t<arg2>{}) == 3) {
        return DualNum2dp<value_t>(rwdg(a, b), weight_nrm(wdg(a, att(b))));
    }
    else {
        return DualNum2dp<value_t>(bulk_nrm(att(wdg(a, b))), weight_nrm(wdg(a, att(b))));
    }
}

////////////////////////////////////////////////////////////////////////////////
// 2dp distances of bounded objects: two segments; a point or a segment from a convex
// region
////////////////////////////////////////////////////////////////////////////////

// THE DISTANCE OF TWO SEGMENTS, A1 B1 and A2 B2, each given by its two end points: the
// closest points of the two lines, clamped to the segments; zero where they cross.
// Plain arithmetic on the points' positions (detail::segment_distance), exact including
// parallel, coincident and zero-length segments. The points may carry any weight; an
// ideal point is no end point.
template <typename T>
    requires(numeric_type<T>)
T segment_distance(Vec2dp<T> const& A1, Vec2dp<T> const& B1, Vec2dp<T> const& A2,
                   Vec2dp<T> const& B2)
{
    auto position = [](Vec2dp<T> const& P) {
        Vec2d<T> const p = to_vec2d(P);
        return std::array<T, 2>{p.x, p.y};
    };
    return detail::segment_distance(position(A1), position(B1), position(A2),
                                    position(B2));
}

// A CONVEX REGION AS ITS FACES: a set of lines, each with its normal pointing OUT of
// the region. For a unitized point P and a unitized line F
//
//     wdg(P, F) = (the signed distance of P from F) e321 ,
//
// positive on the side the normal points to, and convex_distance() is the LARGEST of
// these over the faces: how far outside the region the point is, <= 0 inside. Every
// face's half-plane contains the region, so the value never exceeds the Euclidean
// distance: it equals it where the nearest feature is a face and is smaller beside a
// corner. `face_out`: the face that decided. Without faces the value is -infinity.
//
// The line with unit normal n at the distance d from the origin is BiVec2dp(-n.y, n.x,
// d); the line joining two points, wdg(A, B), has its normal to the RIGHT of the
// direction from A to B, so a region's outline taken counter-clockwise gives outward
// normals. Point and lines are taken as they are: the wedge is linear in both, so a
// weight on either scales the value.
template <typename T>
    requires(numeric_type<T>)
T convex_distance(std::span<BiVec2dp<std::type_identity_t<T>> const> faces,
                  Vec2dp<T> const& P, size_t* face_out = nullptr)
{
    T d = -std::numeric_limits<T>::infinity();
    for (size_t i = 0; i < faces.size(); ++i) {
        T const di = T(wdg(P, faces[i]));
        if (di > d) {
            d = di;
            if (face_out) *face_out = i;
        }
    }
    return d;
}

// ...and along the SEGMENT from A to B: the least of convex_distance() over its points,
// by walking the upper envelope of the faces' straight lines (detail::envelope_min) --
// exact, nothing is sampled. `t_out`: where along the segment that is (0 at A, 1 at B);
// `face_out`: the face on top there.
template <typename T>
    requires(numeric_type<T>)
T convex_distance(std::span<BiVec2dp<std::type_identity_t<T>> const> faces,
                  Vec2dp<T> const& A, Vec2dp<T> const& B, T* t_out = nullptr,
                  size_t* face_out = nullptr)
{
    // one straight line per face: its value at A and its slope towards B -- on the
    // stack for up to 16 faces (a box has six), on the heap beyond
    size_t const n = faces.size();
    constexpr size_t on_stack = 16;
    // value-initialized: GCC 16 cannot see that the loop below fills [0, n) and
    // reports -Wmaybe-uninitialized at -O3
    T a_few[on_stack]{}, s_few[on_stack]{};
    std::vector<T> many;
    T* a = a_few;
    T* s = s_few;
    if (n > on_stack) {
        many.resize(2 * n);
        a = many.data();
        s = a + n;
    }
    for (size_t i = 0; i < n; ++i) {
        a[i] = T(wdg(A, faces[i]));
        s[i] = T(wdg(B, faces[i])) - a[i];
    }
    return detail::envelope_min(a, s, n, t_out, face_out);
}

// The four faces of the rectangle of extents dx, dy along the axes, centred at `centre`
// (a point of any weight): unitized lines, normals outward, in the order +x, -x, +y, -y.
template <typename T>
    requires(numeric_type<T>)
std::array<BiVec2dp<T>, 4> box_faces(T dx, T dy, Vec2dp<T> const& centre = O_2dp)
{
    Vec2d<T> const c = to_vec2d(centre);
    T const hx = T(0.5) * dx, hy = T(0.5) * dy;
    return {BiVec2dp<T>(T(0.0), T(1.0), c.x + hx), BiVec2dp<T>(T(0.0), T(-1.0), hx - c.x),
            BiVec2dp<T>(T(-1.0), T(0.0), c.y + hy),
            BiVec2dp<T>(T(1.0), T(0.0), hy - c.y)};
}

////////////////////////////////////////////////////////////////////////////////
// test congruence (same up to a scalar factor, i.e. representing same subspace)
////////////////////////////////////////////////////////////////////////////////

// For scalars: all non-zero scalars represent the same 0-dimensional subspace
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(Scalar2dp<T> a, Scalar2dp<U> b, value_t tolerance = eps)
{
    // Handle zero cases
    if (std::abs(T(a)) < tolerance && std::abs(U(b)) < tolerance) {
        return true; // Both are effectively zero
    }
    if (std::abs(T(a)) < tolerance || std::abs(U(b)) < tolerance) {
        return false; // Only one is zero
    }

    // All non-zero scalars are congruent (represent the same 0-dimensional subspace)
    return true;
}

// For vectors: use unified A = k*B component-wise approach
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(Vec2dp<T> const& a, Vec2dp<U> const& b,
                  value_t tolerance = eps_congruent)
{
    return detail::coeffs_congruent<3>({value_t(a.x), value_t(a.y), value_t(a.z)},
                                       {value_t(b.x), value_t(b.y), value_t(b.z)},
                                       tolerance);
}

// For bivectors: use unified A = k*B component-wise approach
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(BiVec2dp<T> const& a, BiVec2dp<U> const& b,
                  value_t tolerance = eps_congruent)
{
    return detail::coeffs_congruent<3>({value_t(a.x), value_t(a.y), value_t(a.z)},
                                       {value_t(b.x), value_t(b.y), value_t(b.z)},
                                       tolerance);
}

// For pseudoscalars: all non-zero pseudoscalars in 2DP represent the same subspace
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(PScalar2dp<T> a, PScalar2dp<U> b, value_t tolerance = eps)
{
    // Handle zero cases
    if (std::abs(T(a)) < tolerance && std::abs(U(b)) < tolerance) {
        return true; // Both are effectively zero
    }
    if (std::abs(T(a)) < tolerance || std::abs(U(b)) < tolerance) {
        return false; // Only one is zero
    }

    // All non-zero pseudoscalars in 2DP are congruent (represent the full 3D space)
    return true;
}

////////////////////////////////////////////////////////////////////////////////
// is_close(): equality within a RELATIVE tolerance
////////////////////////////////////////////////////////////////////////////////
//
// Same question as operator==, with a caller's relative tolerance (see
// detail::coeffs_close): operator== allows a few ulps -- equal to rounding -- while
// two independently computed values differ by far more; is_close takes
// eps_congruent by default.
//
// Distinct from is_congruent(), which allows an arbitrary scale factor between the
// operands and so answers "same subspace", not "same value".

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(Scalar2dp<T> a, Scalar2dp<U> b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<1>({value_t(a)}, {value_t(b)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(Vec2dp<T> const& a, Vec2dp<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<3>({value_t(a.x), value_t(a.y), value_t(a.z)},
                                   {value_t(b.x), value_t(b.y), value_t(b.z)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(BiVec2dp<T> const& a, BiVec2dp<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<3>({value_t(a.x), value_t(a.y), value_t(a.z)},
                                   {value_t(b.x), value_t(b.y), value_t(b.z)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(PScalar2dp<T> a, PScalar2dp<U> b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<1>({value_t(a)}, {value_t(b)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(MVec2dp_U<T> const& a, MVec2dp_U<U> const& b,
              value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<4>(
        {value_t(a.c0), value_t(a.c1), value_t(a.c2), value_t(a.c3)},
        {value_t(b.c0), value_t(b.c1), value_t(b.c2), value_t(b.c3)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(MVec2dp_E<T> const& a, MVec2dp_E<U> const& b,
              value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<4>(
        {value_t(a.c0), value_t(a.c1), value_t(a.c2), value_t(a.c3)},
        {value_t(b.c0), value_t(b.c1), value_t(b.c2), value_t(b.c3)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(MVec2dp<T> const& a, MVec2dp<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<8>(
        {value_t(a.c0), value_t(a.c1), value_t(a.c2), value_t(a.c3), value_t(a.c4),
         value_t(a.c5), value_t(a.c6), value_t(a.c7)},
        {value_t(b.c0), value_t(b.c1), value_t(b.c2), value_t(b.c3), value_t(b.c4),
         value_t(b.c5), value_t(b.c6), value_t(b.c7)},
        rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(DualNum2dp<T> const& a, DualNum2dp<U> const& b,
              value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<2>({value_t(a.c0), value_t(a.c1)},
                                   {value_t(b.c0), value_t(b.c1)}, rel_tol);
}


////////////////////////////////////////////////////////////////////////////////
// is_same_motion(): do two motors describe the same rigid motion?
////////////////////////////////////////////////////////////////////////////////
//
// NOT the same question as M1 == M2. Motors DOUBLE-COVER the rigid motions: the sandwich
//
//     X -> M (x) X (x) rrev(M)
//
// is quadratic in M, so M and -M move every object identically while comparing unequal
// component by component. A rotation by 2*pi returns -1 rather than 1 for exactly this
// reason, and a motor obtained by a different route (a log/exp round trip, a chain of
// compositions, a frame tree walk) routinely comes back negated. Testing motors with
// operator== therefore asks about the REPRESENTATION; this asks about the MOTION.
//
// It is decided by what the motors DO -- where they send the origin and the two axis
// directions, which together pin a planar rigid motion uniquely -- rather than by
// comparing coefficients up to a sign. That keeps the answer right for motors that are
// not unit: a scaled motor leaves points where they were (the sandwich scales by |M|^2,
// which unitize divides out again) but stretches directions, so it is NOT the same
// motion, and the direction comparisons below say so.
//
// Tolerances are relative (is_close), since the origin's image carries whatever physical
// scale the translation has while the axis images are of order one.
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_same_motion(MVec2dp_U<T> const& M1, MVec2dp_U<U> const& M2,
                    value_t rel_tol = eps_congruent)
{
    if (!is_close(unitize(move2dp(O_2dp, M1)), unitize(move2dp(O_2dp, M2)), rel_tol)) {
        return false;
    }
    return is_close(move2dp(x_dir_2dp, M1), move2dp(x_dir_2dp, M2), rel_tol) &&
           is_close(move2dp(y_dir_2dp, M1), move2dp(y_dir_2dp, M2), rel_tol);
}

} // namespace hd::ga::pga
