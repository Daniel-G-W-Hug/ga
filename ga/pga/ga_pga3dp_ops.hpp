#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "../detail/ga_segment_distance.hpp"
#include "../ga_usr_consts.hpp"
#include "ga_pga3dp_ops_basics.hpp"
#include "ga_pga3dp_ops_products.hpp"

#include <array>       // std::array
#include <numbers>     // std::numbers::pi_v
#include <span>        // std::span
#include <stdexcept>   // std::invalid_argument
#include <type_traits> // std::type_identity_t
#include <utility>     // std::forward
#include <vector>      // std::vector

/////////////////////////////////////////////////////////////////////////////////////////
// provides functionality that is based on pga3dp ops basics and products:
//
// - angle()                              -> angle operations
// - rexp()                               -> exponential (w.r.t. rgpr)
// - rlog()                               -> logarithm (w.r.t. rgpr, inverse of rexp)
// - rlog_shortest()                      -> the shortest motion's generator (|angle| <=
// pi)
// - motion_error_body(), motion_error_world() -> the twist from M_ref to M (relative log)
// - rlog_continued()                     -> the generator nearest a previous one (turns)
// - rsqrt(M)                             -> sqrt of a motor (w.r.t. rgpr)
//
// - get_motor()                          -> provide a motor from (line, phi), or (delta),
//                                           or (line, phi, dist along line)
// - get_motor_from_planes()              -> provide a motor (from two plane reflections)
// - get_motor_from_lines()               -> provide a motor (from two lines moved
//                                                            into each other)
// - move3dp(), move3dp_opt()             -> move object with motor
//
// - project_onto(), reject_from()        -> simple projection and rejection
// - expand()                             -> expansion: new line/plane through point/line
//                                                      perpendicular to line/plane
// - ortho_proj3dp()                      -> orthogonal projection onto object
// - central_proj3dp()                    -> central projection towards origin onto object
// - ortho_antiproj3dp()                  -> orthogonal antiprojection onto object
// - central_antiproj3dp()                -> central antiprojection onto object
// - reflect_on()                         -> reflections
// - invert_on()                          -> inversions
// - sup()                                -> point on line/plane that is nearest to origin
// - att()                                -> object attitude
// - normal_from_plane()                  -> the unit normal of a plane
// - plane_from_normal()                  -> the plane with a normal, through a point
//
// - to_vec3d(), to_bivec3d()             -> the Euclidean (ega) part of an object
//   to_scalar3d()
// - couple()                             -> a torque lifted to a bivector of zero weight
// - dist3dp()                            -> Euclidean distance and homogeneous magnitude
// - segment_distance()                   -> distance of two segments (bounded lines)
// - convex_distance(), box_faces()       -> how far a point, or a segment, is outside a
//                                           convex region given by its face planes
// - turn_about()                         -> a motor's turn about a direction (the twist
//                                           of swing and twist)
//
// - is_simple()                          -> is a bivector a line? (Pluecker condition)
// - is_congruent()                       -> Same up to a scalar factor (is same subspace)
// - is_close()                           -> Same value within a RELATIVE tolerance
// - is_same_motion()                     -> Do two motors describe the same rigid
//                                           motion? (motors double-cover them)
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::pga {

////////////////////////////////////////////////////////////////////////////////
// angle operations 3dp
////////////////////////////////////////////////////////////////////////////////

// return the angle between of two vectors, i.e. directions to points at infinity
// range of angle: 0 <= angle <= pi
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
inline std::common_type_t<T, U> angle(Vec3dp<T> const& v1, Vec3dp<U> const& v2)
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

// return the angle between two bivectors, i.e. lines
// range of angle: 0 <= angle <= pi
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::common_type_t<T, U> angle(BiVec3dp<T> const& B1, BiVec3dp<U> const& B2)
{
    using ctype = std::common_type_t<T, U>;
    ctype contr = ctype(r_weight_contract3dp(B1, B2));
    // hint: weight_nrm returns pscalar! ctype() required around each single result,
    // otherwise geometric product which evaluates to zero
    // an ideal (zero-weight) line has no angle: refused, not pi/2
    ctype const w1 = ctype(weight_nrm(B1));
    ctype const w2 = ctype(weight_nrm(B2));
    hd::ga::detail::check_unitization(w1, "angle: line");
    hd::ga::detail::check_unitization(w2, "angle: line");
    // the regressive commutator's weight is the wedge of the two directions, the sine
    // times w1 w2 like the contraction; atan2 is accurate at every angle
    return std::atan2(ctype(weight_nrm(rcmt(B1, B2))), contr);
}

// return the signed angle between a trivector and a bivector, i.e. a plane and a line
// range of angle: -pi/2 <= angle <= pi/2
//
//     angle = pi/2 - angle(to_vec3d(B), to_vec3d(t))     [line direction, plane normal]
//
// 0 means the line lies in (or parallel to) the plane; positive means the line points
// into the half-space the normal points into (+pi/2 along it), negative into the other
// one (-pi/2 against it). Only directions enter, not positions: which side of the plane
// the line lies on does not matter. Reversing the line or the plane flips the sign;
// the magnitude is the unsigned line-plane angle. Same value in both argument orders.
//
// cosine: the magnitude of the weight contraction (a magnitude only -- the plane holds
// no preferred direction to compare against); sine: the weight of the meet rwdg(B, t),
// whose sign is the side -- negated, because the meet's weight is -dot(direction,
// normal). atan2 needs no normalization and stays accurate near 0 and +-pi/2.
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::common_type_t<T, U> angle(TriVec3dp<T> const& t, BiVec3dp<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    // an ideal (zero-weight) plane or line has no angle: refused, not pi/2
    hd::ga::detail::check_unitization(ctype(weight_nrm(t)), "angle: plane");
    hd::ga::detail::check_unitization(ctype(weight_nrm(B)), "angle: line");
    ctype const cos_part = ctype(bulk_nrm(r_weight_contract3dp(t, B)));
    ctype const sin_part = -ctype(rwdg(B, t).w);
    return std::atan2(sin_part, cos_part);
}

// return the signed angle between a bivector and a trivector, i.e. a line and a plane
// range of angle: -pi/2 <= angle <= pi/2 (see angle(TriVec3dp, BiVec3dp): same value)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::common_type_t<T, U> angle(BiVec3dp<T> const& B, TriVec3dp<U> const& t)
{
    using ctype = std::common_type_t<T, U>;
    // an ideal (zero-weight) line or plane has no angle: refused, not pi/2
    hd::ga::detail::check_unitization(ctype(weight_nrm(B)), "angle: line");
    hd::ga::detail::check_unitization(ctype(weight_nrm(t)), "angle: plane");
    ctype const cos_part = ctype(bulk_nrm(r_weight_contract3dp(t, B)));
    ctype const sin_part = -ctype(rwdg(B, t).w);
    return std::atan2(sin_part, cos_part);
}

// return the angle between two trivectors, i.e. two planes
// range of angle: 0 <= angle <= pi
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::common_type_t<T, U> angle(TriVec3dp<T> const& t1, TriVec3dp<U> const& t2)
{
    using ctype = std::common_type_t<T, U>;
    ctype contr = ctype(r_weight_contract3dp(t1, t2));
    // hint: weight_nrm returns pscalar! ctype() required around each single result,
    // otherwise geometric product which evaluates to zero
    // an ideal (zero-weight) plane has no angle: refused, not pi/2
    ctype const w1 = ctype(weight_nrm(t1));
    ctype const w2 = ctype(weight_nrm(t2));
    hd::ga::detail::check_unitization(w1, "angle: plane");
    hd::ga::detail::check_unitization(w2, "angle: plane");
    // the weight of the planes' meet is the sine, times w1 w2 like the contraction; atan2
    // is accurate at every angle
    return std::atan2(ctype(weight_nrm(rwdg(t1, t2))), contr);
}


////////////////////////////////////////////////////////////////////////////////
// rexp() with respect to the regressive geometric product rgpr()
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
constexpr MVec3dp_E<T> rexp(BiVec3dp<T> const& B)
{
    T phi_sq = weight_nrm_sq(B); // rotation angle^2
    if (phi_sq == 0.0) {
        // pure translation

        // B = att(r_bulk_dual(delta)) to move in direction of vector delta
        // B does only contain a bulk part which encodes the translation
        return MVec3dp_E<T>(Scalar3dp<T>(0.0), B, PScalar3dp<T>(1.0));
    }

    // rotation with phi != 0
    T phi = std::sqrt(phi_sq); // rotation angle phi around unitized l
    T phi_inv = 1.0 / phi;
    T dot_lvlm = B.vx * B.mx + B.vy * B.my + B.vz * B.mz; // are Bv and Bm orthogonal?

    // retrieve line l (as in case of pure rotation)
    auto l = phi_inv * B;
    double dist{0.0}; // default: no translation, i.e. dist = 0

    // The scalar part of a screw is -dist * sin(phi), here as small as dot_lvlm. Left out
    // it is a rounding error of one call, but with the same sign in every step of a
    // motion: until 2026-12-24 the switch lay at 5 machine epsilons of T, and a screw
    // built in 1000 steps in float moved a line 4.6e-4 off (points unaffected; unitize()
    // does not restore it), now 8e-7. The logarithm's floor, the same in every precision,
    // is the old switch in double.
    if (std::abs(dot_lvlm) > T(hd::ga::detail::rotation_floor)) {
        // case where B contains a screw motion with dist * Bv encoded in Bm.
        // Thus we need to extract the unitized line l and the translation distance.

        // We get the unitized line by projecting the momentum vector lm onto
        // the direction vector lv and by removing the non-orthogonal part
        dist = dot_lvlm * phi_inv; // length of projection of lm in direction of lv
        l = l - dist * phi_inv * phi_inv * BiVec3dp<T>{0.0, 0.0, 0.0, B.vx, B.vy, B.vz};
    }

    return MVec3dp_E<T>(
        Scalar3dp<T>(-dist * std::sin(phi)),
        BiVec3dp<T>(l * std::sin(phi) - r_weight_dual(l) * dist * std::cos(phi)),
        PScalar3dp<T>(std::cos(phi)));
}

// declared ahead: rsqrt() roots the far sheet through it
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dp<T> rlog(MVec3dp_E<T> const& M_in);

template <typename T>
    requires(numeric_type<T>)
constexpr MVec3dp_E<T> rsqrt(MVec3dp_E<T> const& M_in)
{
    // rsqrt(M) == rexp(0.5 * rlog(M)), so the far root's rule is rlog()'s: within 64 eps
    // of -I (a full turn, whose axis M does not determine) the motor -M, the same motion,
    // is rooted, and rsqrt(-I) == I. Like rlog() it reads the motion, not the scale: a
    // multiple of a motor has the same root, a unit motor. Until 2026-12-24 the closed
    // form took M as it came, and the root of 1.001 M was 9e-5 off, of 2 M 6e-2.
    //
    // On the far sheet (pseudoscalar part below 0) it is computed as rexp(0.5 * rlog(M)).
    // The closed form below divides by sqrt(2 + 2 c7), which loses digits as M nears -I:
    // for a screw 2e-4 rad short of a full turn, built as a product, the square of the
    // root was up to 1.9e-3 off M (a generator with a bulk of 1e3), now at most 3.7e-8 --
    // the logarithm's own round trip there (rlog() says why it grows near the far root).
    // Until 2026-12-22 the far root itself threw (M + I has no weight to unitize there).
    // The near sheet keeps the closed form, where 2 + 2 c7 >= 2.
    MVec3dp_E<T> const M = unitize(M_in);
    if (M.c7 < T(0.0)) return rexp(T(0.5) * rlog(M));

    if (std::abs(M.c0) < eps) {
        // simple motor, if M.c0 == 0.0 (i.e. no scalar part)
        return unitize(M + PScalar3dp<T>(1.0));
    }

    // non-simple motor for other cases (s. Lengyel, "PGA illuminated", p. 151)
    return (M + PScalar3dp<T>(1.0)) / std::sqrt(2.0 + 2.0 * M.c7) -
           rgpr((M + PScalar3dp<T>(1.0)) / std::sqrt(2.0 + 2.0 * M.c7),
                Scalar3dp<T>(M.c0 / (2.0 + 2.0 * M.c7)));
}

////////////////////////////////////////////////////////////////////////////////
// rlog() with respect to rgpr() -- the inverse of rexp(): for a (unit) motor M it returns
// the bivector generator B with rexp(B) == M.
//
// B is the full Chasles/Mozzi SCREW generator B = phi * l + dist * (axis direction in the
// bulk slots), where l is the unitized screw axis line, phi the rotation angle about l,
// and dist the translation distance ALONG l (the pitch). This inverts rexp()'s screw
// branch:
//   gr2(M) = l*sin(phi) - r_weight_dual(l)*dist*cos(phi),  gr0(M) = -dist*sin(phi),
//   gr4(M) = cos(phi).
// Since r_weight_dual(l) has zero weight, |weight(gr2 M)| = sin(phi); from there phi =
// atan2(sin(phi), cos(phi)), the axis direction = weight(gr2 M)/sin(phi), the pitch
// dist = -gr0(M)/sin(phi), and the axis moment follows from the bulk of gr2(M).
//
// Degenerate inputs: a rotation below detail::rotation_floor (1.1e-15 rad in every
// precision) is none, a pure translation (zero weight) -- return the bulk of gr2(M)
// directly; a small one above it is read by its series (see the branch). (phi ~ pi shares
// the usual axis-angle ill-conditioning of any rotation logarithm; the screw axis
// direction is then ambiguous.)
//
// CONDITIONING NEAR THE FAR ROOT. Between the far root's band (below) and about 1e-2 rad
// from a full turn, the logarithm on the far sheet reads the pitch through 1 / sin(phi)
// and the axis moment through 1 / sin(phi)^2, so rounding the motor carries comes back
// amplified: a screw whose generator has a bulk of 1, built as a product of seven pieces,
// 2e-4 rad short of a full turn, returns rexp(rlog(M)) 3.7e-8 off M (built exactly,
// 1e-12). That is the
// logarithm of THIS motor, which the contract asks for; for reading a motion as a number
// rlog_shortest() reads the near sheet, where the quotient is ~1.
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dp<T> rlog(MVec3dp_E<T> const& M_in)
{
    auto M = unitize(M_in);
    // THE FAR ROOT, and near it (cos of the half angle within 64 eps of -1, a turn
    // within ~1e-6 rad of a full one): -M -- the same motion on the near sheet -- is
    // read instead. AT the root the rotation is the identity and the bulk of gr2(M) is
    // the translation NEGATED (a branch of its own handled that until 2026-10-27); NEAR
    // it the axis and the pitch are read through phi / sin(phi), which grows without
    // bound (a screw 1e-9 off a full turn came back 1e-7 off until 2026-10-27). On the
    // near sheet the quotient is ~1. The cga logarithms share the rule.
    if (M.c7 <= T(-1.0) + T(64.0) * eps) M = -M;
    auto const Bm = gr2(M); // bivector part
    T const c0 = M.c0;      // scalar       = -dist*sin(phi)
    T const c7 = M.c7;      // pseudoscalar =  cos(phi)

    T const sin_phi = std::sqrt(Bm.vx * Bm.vx + Bm.vy * Bm.vy + Bm.vz * Bm.vz);
    if (sin_phi < eps) {
        // phi ~ 0 (c7 ~ +1): the identity, a pure translation or a small rotation. (The
        // other root, phi ~ pi -- a full turn on the far sheet -- was taken to the near
        // sheet above.)
        //
        // Below detail::rotation_floor (1.1e-15 rad in every precision) a rotation is
        // none: the bulk of gr2(M) IS the translation generator.
        if (sin_phi < T(hd::ga::detail::rotation_floor)) {
            return BiVec3dp<T>(T(0.0), T(0.0), T(0.0), Bm.mx, Bm.my, Bm.mz);
        }
        // Above it -- only in float, where eps is 6.0e-7; in double the two coincide --
        // a small rotation, and gr2(M) IS the generator. The weight is (phi / sin(phi))
        // gr2(M)'s weight, and phi / sin(phi) = 1 + phi^2/6 + ...: its first omitted term
        // beyond the constant, below eps^2 / 6, is far below a unit of the last place.
        // The bulk differs from gr2(M)'s by the pitch's share, a term phi^2 / 3 of the
        // pitch, as far below it. Until 2026-12-23 the weight was set to 0 for every
        // sin_phi < eps, which lost a rotation below 6.0e-7 rad in float: rexp() kept
        // it, its logarithm did not.
        return Bm;
    }

    T const phi = std::atan2(sin_phi, c7); // rotation angle in [0, pi]
    T const inv = T(1.0) / sin_phi;
    T const lx = Bm.vx * inv, ly = Bm.vy * inv, lz = Bm.vz * inv; // unit axis direction
    T const dist = -c0 * inv; // pitch (along the axis)
    // axis moment: bulk(gr2 M) = l.bulk*sin(phi) + l.weight*dist*cos(phi)
    T const mlx = (Bm.mx - lx * dist * c7) * inv;
    T const mly = (Bm.my - ly * dist * c7) * inv;
    T const mlz = (Bm.mz - lz * dist * c7) * inv;
    // B = phi*l + dist*att(weight(l))  (axis direction copied into the bulk slots)
    return BiVec3dp<T>(phi * lx, phi * ly, phi * lz, phi * mlx + dist * lx,
                       phi * mly + dist * ly, phi * mlz + dist * lz);
}

////////////////////////////////////////////////////////////////////////////////
// READING A MOTION OFF A MOTOR. rlog() inverts rexp() on the motors themselves, both
// sheets: the full angle (twice the weight of the generator) lies in (-2 pi, 2 pi], and
// M and -M -- the same motion -- read a full turn apart. Three functions read a motion
// for use as a number (ga_docu.pdf, "Reading an angle off a motor"):
//
//   - rlog_shortest(M): the generator of the motion's SHORTEST representative, the one
//     of +-M whose pseudoscalar component (the identity's) is not negative -- a full
//     angle in [-pi, pi]. Same convention as rlog(): rexp(rlog_shortest(M)) == +-M.
//
//   - motion_error_body(M_ref, M) / motion_error_world(M_ref, M): the TWIST that carries
//     M_ref to M, in M_ref's body axes or in world axes,
//
//         M == M_ref (x) rexp(1/2 e_b),       M == rexp(1/2 e_w) (x) M_ref    (as
//         motions)
//
//     the logarithm of a RELATIVE motor, near the identity where the chart is good, and
//     read as its shortest motion. The absolute logarithms' difference is NOT this: the
//     logarithm of a product is not the sum of the logarithms (a 0.01 roll under a 359
//     deg heading reads 311 times too large from an absolute logarithm).
//
//   - rlog_continued(M, L_prev): the generator of M (rlog() convention) nearest a
//     previous one, over whole turns about M's own screw axis: rlog(M) + k pi l, with l
//     the unit axis line and k the integer that brings the rotation closest to L_prev's.
//     A read-out fed its own previous value follows any number of turns, provided the
//     motion changes by less than half a turn between reads. At a whole number of turns
//     the motion has no axis of its own; the turns continue along L_prev's axis, which
//     generates M when its translation runs along that axis (a turntable, a screw) --
//     a translation across it cannot share one generator with whole turns, and then the
//     turn count is kept and M is generated only up to that translation.
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dp<T> rlog_shortest(MVec3dp_E<T> const& M)
{
    return rlog(M.c7 >= T(0.0) ? M : MVec3dp_E<T>(-M));
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dp<T> motion_error_body(MVec3dp_E<T> const& M_ref, MVec3dp_E<T> const& M)
{
    return T(2.0) * rlog_shortest(rgpr(rrev(M_ref), M));
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dp<T> motion_error_world(MVec3dp_E<T> const& M_ref, MVec3dp_E<T> const& M)
{
    return T(2.0) * rlog_shortest(rgpr(M, rrev(M_ref)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dp<T> rlog_continued(MVec3dp_E<T> const& M, BiVec3dp<T> const& L_prev)
{
    BiVec3dp<T> const L0 = rlog(M);
    // L0 = phi l + dist att(l): the rotation phi >= 0 about the unit axis line l (weight
    // u, moment m) and the pitch dist along it
    T const phi = std::sqrt(L0.vx * L0.vx + L0.vy * L0.vy + L0.vz * L0.vz);
    if (phi == T(0.0)) {
        // no rotation of its own: a translation, or a WHOLE NUMBER OF TURNS (the
        // identity's rotation, whose axis is undefined). The turns L_prev carries
        // continue along L_prev's axis -- rexp of the result is +-M when M's translation
        // runs along that axis or vanishes (a turntable, a screw); a translation ACROSS
        // the axis cannot share one generator with whole turns, and then the turns are
        // kept and the result generates M only up to that translation. A rotation below
        // detail::rotation_floor has no axis: rlog() reads it as none, an exact 0, so it
        // lands here; one above it has an axis, read through 1 / phi.
        T const pp = std::sqrt(L_prev.vx * L_prev.vx + L_prev.vy * L_prev.vy +
                               L_prev.vz * L_prev.vz);
        if (pp == T(0.0)) return L0;
        T const px = L_prev.vx / pp, py = L_prev.vy / pp, pz = L_prev.vz / pp;
        T const dp = L_prev.mx * px + L_prev.my * py + L_prev.mz * pz;
        BiVec3dp<T> const lp{px,
                             py,
                             pz,
                             (L_prev.mx - dp * px) / pp,
                             (L_prev.my - dp * py) / pp,
                             (L_prev.mz - dp * pz) / pp};
        return L0 + (std::round(pp / std::numbers::pi_v<T>) * std::numbers::pi_v<T>)*lp;
    }
    T const ux = L0.vx / phi, uy = L0.vy / phi, uz = L0.vz / phi;
    T const dist = L0.mx * ux + L0.my * uy + L0.mz * uz;
    BiVec3dp<T> const l{ux,
                        uy,
                        uz,
                        (L0.mx - dist * ux) / phi,
                        (L0.my - dist * uy) / phi,
                        (L0.mz - dist * uz) / phi};
    // whole turns (k pi in this half-angle convention) bring the rotation along u
    // closest to L_prev's; L0 + k pi l is +-M (the shift commutes with L0)
    T const phi_prev = L_prev.vx * ux + L_prev.vy * uy + L_prev.vz * uz;
    T const k = std::round((phi_prev - phi) / std::numbers::pi_v<T>);
    return L0 + (k * std::numbers::pi_v<T>)*l;
}

////////////////////////////////////////////////////////////////////////////////
// 3dp motor operations (translation and rotation)
//
// Every motor in pga3dp is an even-grade multivector MVec3dp_E.
//
// A proper isometry in 3dp has a fixed line l around which a rotation occurs
// with an angle phi. The line is represented by a bivector.
//
// The rotation so modelled by two consecutive reflections across two planes which
// intersect in the line l around which the rotation occurs.
//
// In this case the motor has the form: M = l sin(phi) + e1234 cos(phi).
//
// Translations can be covered by a rotation around a line at infinity.
//
// Combined rotations and translations must be created by concatenating the motion
// operations in the sequence rgpr(motor_applied_last, motor_applied_first)
////////////////////////////////////////////////////////////////////////////////

// create a motor from a fixed line of rotation and a turning angle
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec3dp_E<std::common_type_t<T, U>> get_motor(BiVec3dp<T> const& L, U theta)
{
    // line L must be unitized to avoid surprises
    // (detail::has_weight, unitize()'s own predicate: until 2026-10-27 this refused
    // below a squared weight of eps -- a line of weight 3e-8, which unitize() accepts)
    auto L_weight_nrm_sq = weight_nrm_sq(L);
    if (!detail::has_weight(L_weight_nrm_sq)) {
        throw std::invalid_argument(
            "get_motor: Cannot use ideal lines L with weight_nrm_sq(L) == 0.0");
    }
    auto l{L};
    if (detail::has_weight(L_weight_nrm_sq) && (L_weight_nrm_sq != 1.0)) {
        l = unitize(L);
    }

    using ctype = std::common_type_t<T, U>;
    ctype half_angle = 0.5 * theta;
    return MVec3dp_E<ctype>(BiVec3dp<ctype>(l * std::sin(half_angle)),
                            PScalar3dp<ctype>(std::cos(half_angle)));
}

// Create a translation motor from a translation
// delta = vec3dp(delta_x, delta_y, delta_z, 0)
// Move in direction and by length of translation vector (length = bulk_nrm(delta))
// ATTENTION: The translation is assumed to be a direction, i.e. with w-component == 0.
//            The w-component is ignored and only the x-, y- and z-components are used.
//            Due to the application via the regressive sandwich product the vector needs
//            to be multiplied by 0.5
//
// The function implements a motor calculated from exp_{\veedot}(B_{tra})
// with the bivector B_{tra} = 0.5 * bulk_dual(delta) \vee H_{3dp}
//                           = 0.5 * att(bulk_dual(delta))
template <typename T>
    requires(numeric_type<T>)
constexpr MVec3dp_E<T> get_motor(Vec3dp<T> const& delta)
{
    return MVec3dp_E<T>(
        0.5 * BiVec3dp<T>(T(0.0), T(0.0), T(0.0), delta.x, delta.y, delta.z),
        PScalar3dp<T>(1.0));
}

// overload of translation motor for a Vector3d:
template <typename T>
    requires(numeric_type<T>)
constexpr MVec3dp_E<T> get_motor(Vector3d<T> const& delta)
{
    return MVec3dp_E<T>(
        0.5 * BiVec3dp<T>(T(0.0), T(0.0), T(0.0), delta.x, delta.y, delta.z),
        PScalar3dp<T>(1.0));
}

// create a motor from a fixed line of rotation l, a turning angle theta, and a
// distance dist to move along the line
// => screw motion with axis l, turnging angle theta and movement along l by dist
// see e.g. E. Lengyel, "PGA Illuminated", p. 143 (equation 3.93)
template <typename T, typename U, typename V>
    requires(numeric_type<T> && numeric_type<U> && numeric_type<V>)
constexpr MVec3dp_E<std::common_type_t<T, U, V>> get_motor(BiVec3dp<T> const& L, U theta,
                                                           V dist)
{
    // line L must be unitized to avoid surprises -- and must be a line: an ideal one
    // has no axis to screw about (refused since 2026-10-27, as get_motor(L, theta) does)
    auto L_weight_nrm_sq = weight_nrm_sq(L);
    if (!detail::has_weight(L_weight_nrm_sq)) {
        throw std::invalid_argument(
            "get_motor: Cannot use ideal lines L with weight_nrm_sq(L) == 0.0");
    }
    auto l{L};
    if (detail::has_weight(L_weight_nrm_sq) && (L_weight_nrm_sq != 1.0)) {
        l = unitize(L);
    }

    using ctype = std::common_type_t<T, U, V>;
    ctype half_angle = 0.5 * theta;
    ctype half_dist = 0.5 * dist;
    return MVec3dp_E<ctype>(
        Scalar3dp<ctype>(-half_dist * std::sin(half_angle)),
        BiVec3dp<ctype>(l * std::sin(half_angle) -
                        r_weight_dual(l) * half_dist * std::cos(half_angle)),
        PScalar3dp<ctype>(std::cos(half_angle)));
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec3dp_E<std::common_type_t<T, U>>
get_motor_from_planes(TriVec3dp<T> const& t1, TriVec3dp<U> const& t2)
{
    // take planes (=trivectors) as input and return a motor M
    // 1st apply reflection across plane t1, then across t2 to get a motor that rotates
    // around the intersection line of planes t1 and t2
    // or translates when t1 and t2 are parallel
    //
    // for use of motor M either directly on object u:
    //
    //     auto v_moved = gr1( rgpr(rgpr(M, v), rrev(M)) );
    // or
    //     auto B_moved = gr2( rgpr(rgpr(M, B), rrev(M)) );
    // or
    //     auto t_moved = gr3( rgpr(rgpr(M, t), rrev(M)) );
    // or
    //     auto v_moved = move3dp(v,M);  // moves v according to the motor M
    //     auto B_moved = move3dp(B,M);  // moves B according to the motor M
    //     auto t_moved = move3dp(t,M);  // moves t according to the motor M

    // planes t1 and t2 need to be unitized to avoid surprises -- and must be planes: the
    // horizon is no mirror (refused since 2026-12-31, as get_motor(L, theta) does)
    auto w_nrm_sq = weight_nrm_sq(t1);
    if (!detail::has_weight(w_nrm_sq) || !detail::has_weight(weight_nrm_sq(t2))) {
        throw std::invalid_argument(
            "get_motor_from_planes: Cannot use ideal planes with weight_nrm_sq == 0.0");
    }
    auto tu1{t1};
    if (w_nrm_sq != 1.0) {
        tu1 = unitize(tu1);
    }
    w_nrm_sq = weight_nrm_sq(t2);
    auto tu2{t2};
    if (w_nrm_sq != 1.0) {
        tu2 = unitize(tu2);
    }

    // the resulting motor must be unitized to avoid surprises
    auto M{rgpr(tu2, tu1)};
    w_nrm_sq = weight_nrm_sq(M);
    if (detail::has_weight(w_nrm_sq) && (w_nrm_sq != 1.0)) {
        M = unitize(M);
    }
    return M; // based on the regressive geometric product
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec3dp_E<std::common_type_t<T, U>> get_motor_from_lines(BiVec3dp<T> const& l1,
                                                                   BiVec3dp<U> const& l2)
{
    // Return a motor that moves line l1 to line l2.
    //
    // It turns about the common perpendicular n of the two lines by the angle phi between
    // them and moves along n by their distance dist. rgpr(l2, rrev(l1)), two half turns
    // about the lines, is the motor about n by 2*phi and 2*dist, thus
    // rsqrt(rgpr(l2, rrev(l1))) is the motor we look for.
    // (see Lengyel, "PGA Illuminated", p. 152)
    //
    // The bivector part of rgpr(l2, rrev(l1)) is
    //
    //     rcmt(l1, l2) = sin(phi) * n - dist * cos(phi) * r_weight_dual(n)
    //
    // a screw about n, and n itself, up to its magnitude, only for lines that intersect
    // or are perpendicular to each other. For lines that are not parallel n is
    // screw_axis(rcmt(l1, l2)).axis (ga_docu.pdf, "Rotors and motors from reflections and
    // the exponential").

    // l1 and l2 need to be unitized to avoid surprises -- and must be lines: an
    // ideal one has no place to be carried from or to (refused since 2026-12-31)
    auto w_nrm_sq = weight_nrm_sq(l1);
    if (!detail::has_weight(w_nrm_sq) || !detail::has_weight(weight_nrm_sq(l2))) {
        throw std::invalid_argument(
            "get_motor_from_lines: Cannot use ideal lines with weight_nrm_sq == 0.0");
    }
    auto lu1{l1};
    if (w_nrm_sq != 1.0) {
        lu1 = unitize(lu1);
    }
    w_nrm_sq = weight_nrm_sq(l2);
    auto lu2{l2};
    if (w_nrm_sq != 1.0) {
        lu2 = unitize(lu2);
    }

    // ANTI-PARALLEL lines (the same line reversed, or reversed and displaced): the motor
    // of the two half turns is a full turn, -I up to a translation, and carrying l1 onto
    // l2 with its orientation takes a half turn about an axis the lines do not
    // determine. rsqrt() would root the same motion's other sheet and keep the
    // orientation, so the case is refused. (Until 2026-12-22 it threw from inside
    // rsqrt(), by accident, and near it returned a root that missed by the remaining
    // angle.)
    auto const L2L1 = rgpr(lu2, rrev(lu1));
    if (unitize(L2L1).c7 <= T(-1.0) + T(64.0) * eps) {
        throw std::invalid_argument(
            "get_motor_from_lines: the lines are anti-parallel; the motion carrying one "
            "onto the other is a half turn about an undetermined axis");
    }

    // the resulting motor must be unitized to avoid surprises
    auto M{rsqrt(L2L1)}; // the UNITIZED lines (see above)
    w_nrm_sq = weight_nrm_sq(M);
    if (detail::has_weight(w_nrm_sq) && (w_nrm_sq != 1.0)) {
        M = unitize(M);
    }
    return M; // based on the regressive geometric product
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3dp<std::common_type_t<T, U>> move3dp(Vec3dp<T> const& v,
                                                   MVec3dp_E<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // moves v (a vector representing a projective point) according to the motor M
    using ctype = std::common_type_t<T, U>;
    return Vec3dp<ctype>(gr1(rgpr(rgpr(M, v), rrev(M))));
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec3dp<std::common_type_t<T, U>> move3dp(BiVec3dp<T> const& B,
                                                     MVec3dp_E<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // moves B (a bivector representing a line) according to the motor R
    using ctype = std::common_type_t<T, U>;
    return BiVec3dp<ctype>(gr2(rgpr(rgpr(M, B), rrev(M))));
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr TriVec3dp<std::common_type_t<T, U>> move3dp(TriVec3dp<T> const& t,
                                                      MVec3dp_E<U> const& M)
{
    // motor M must be unitized to avoid surprises

    // moves t (a trivector representing a plane) according to the motor R
    using ctype = std::common_type_t<T, U>;
    return TriVec3dp<ctype>(gr3(rgpr(rgpr(M, t), rrev(M))));
}

// rotate a motor (required for robotics applications using kinematic chains)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec3dp_E<std::common_type_t<T, U>> move3dp(MVec3dp_E<T> const& M_orig,
                                                      MVec3dp_E<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // moves M_orig (a motor) according to the motor M
    // e.g. kinematic chains in robotics application with coupled joints
    // effectively "rotating the rotation direction"
    using ctype = std::common_type_t<T, U>;
    return MVec3dp_E<ctype>(rgpr(rgpr(M, M_orig), rrev(M)));
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec3dp<std::common_type_t<T, U>> move3dp(MVec3dp<T> const& MV,
                                                    MVec3dp_E<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // rotate one multivector M with motor M
    using ctype = std::common_type_t<T, U>;
    return MVec3dp<ctype>(rgpr(rgpr(M, MV), rrev(M)));
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3dp<std::common_type_t<T, U>> move3dp_opt(Vec3dp<T> const& v,
                                                       MVec3dp_E<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // moves v (a vector representing a projective point) according to the motor R
    // optimized by avoiding non-required calculations vs. original version
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (pga3dp regressive sandwich product)
    ctype const h0 = M.c1 * M.c1;
    ctype const h1 = M.c2 * M.c2;
    ctype const h2 = M.c3 * M.c3;
    ctype const h3 = M.c7 * M.c7;
    ctype const h4 = M.c1 * M.c2;
    ctype const h5 = M.c3 * M.c7;
    ctype const h6 = M.c1 * M.c3;
    ctype const h7 = M.c2 * M.c7;
    ctype const h8 = M.c1 * M.c7;
    ctype const h9 = M.c2 * M.c3;

    ctype const k11 = h0 - h1 - h2 + h3;
    ctype const k12 = 2.0 * (h4 - h5);
    ctype const k13 = 2.0 * (h6 + h7);
    ctype const k14 = 2.0 * (-M.c0 * M.c1 + M.c2 * M.c6 - M.c3 * M.c5 + M.c4 * M.c7);
    ctype const k21 = 2.0 * (h4 + h5);
    ctype const k22 = -h0 + h1 - h2 + h3;
    ctype const k23 = 2.0 * (-h8 + h9);
    ctype const k24 = 2.0 * (-M.c0 * M.c2 - M.c1 * M.c6 + M.c3 * M.c4 + M.c5 * M.c7);
    ctype const k31 = 2.0 * (h6 - h7);
    ctype const k32 = 2.0 * (h8 + h9);
    ctype const k33 = -h0 - h1 + h2 + h3;
    ctype const k34 = 2.0 * (-M.c0 * M.c3 + M.c1 * M.c5 - M.c2 * M.c4 + M.c6 * M.c7);
    ctype const k44 = h0 + h1 + h2 + h3;

    return Vec3dp<ctype>(k11 * v.x + k12 * v.y + k13 * v.z + k14 * v.w,
                         k21 * v.x + k22 * v.y + k23 * v.z + k24 * v.w,
                         k31 * v.x + k32 * v.y + k33 * v.z + k34 * v.w, k44 * v.w);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<Vec3dp<std::common_type_t<T, U>>>
move3dp(std::vector<Vec3dp<T>> const& vec, MVec3dp_E<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // moves v (a vector representing a projective point) according to the motor R
    // optimized by avoiding non-required calculations vs. original version
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (pga3dp regressive sandwich product)
    ctype const h0 = M.c1 * M.c1;
    ctype const h1 = M.c2 * M.c2;
    ctype const h2 = M.c3 * M.c3;
    ctype const h3 = M.c7 * M.c7;
    ctype const h4 = M.c1 * M.c2;
    ctype const h5 = M.c3 * M.c7;
    ctype const h6 = M.c1 * M.c3;
    ctype const h7 = M.c2 * M.c7;
    ctype const h8 = M.c1 * M.c7;
    ctype const h9 = M.c2 * M.c3;

    ctype const k11 = h0 - h1 - h2 + h3;
    ctype const k12 = 2.0 * (h4 - h5);
    ctype const k13 = 2.0 * (h6 + h7);
    ctype const k14 = 2.0 * (-M.c0 * M.c1 + M.c2 * M.c6 - M.c3 * M.c5 + M.c4 * M.c7);
    ctype const k21 = 2.0 * (h4 + h5);
    ctype const k22 = -h0 + h1 - h2 + h3;
    ctype const k23 = 2.0 * (-h8 + h9);
    ctype const k24 = 2.0 * (-M.c0 * M.c2 - M.c1 * M.c6 + M.c3 * M.c4 + M.c5 * M.c7);
    ctype const k31 = 2.0 * (h6 - h7);
    ctype const k32 = 2.0 * (h8 + h9);
    ctype const k33 = -h0 - h1 + h2 + h3;
    ctype const k34 = 2.0 * (-M.c0 * M.c3 + M.c1 * M.c5 - M.c2 * M.c4 + M.c6 * M.c7);
    ctype const k44 = h0 + h1 + h2 + h3;

    std::vector<Vec3dp<ctype>> result(vec.size());

    for (size_t i = 0; i < vec.size(); ++i) {
        auto const& v = vec[i];
        result[i] =
            Vec3dp<ctype>(k11 * v.x + k12 * v.y + k13 * v.z + k14 * v.w,
                          k21 * v.x + k22 * v.y + k23 * v.z + k24 * v.w,
                          k31 * v.x + k32 * v.y + k33 * v.z + k34 * v.w, k44 * v.w);
    }
    return result;
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec3dp<std::common_type_t<T, U>> move3dp_opt(BiVec3dp<T> const& B,
                                                         MVec3dp_E<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // moves B a bivector representing a line according to the motor R
    // optimized by avoiding non-required calculations vs. original version
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (pga3dp regressive sandwich product)
    ctype const h0 = M.c1 * M.c1;
    ctype const h1 = M.c2 * M.c2;
    ctype const h2 = M.c3 * M.c3;
    ctype const h3 = M.c7 * M.c7;
    ctype const h4 = M.c1 * M.c2;
    ctype const h5 = M.c3 * M.c7;
    ctype const h6 = M.c1 * M.c3;
    ctype const h7 = M.c2 * M.c7;
    ctype const h8 = M.c1 * M.c7;
    ctype const h9 = M.c2 * M.c3;
    ctype const h10 = M.c0 * M.c7;
    ctype const h11 = M.c1 * M.c4;
    ctype const h12 = M.c2 * M.c5;
    ctype const h13 = M.c3 * M.c6;
    ctype const h14 = M.c0 * M.c3;
    ctype const h15 = M.c1 * M.c5;
    ctype const h16 = M.c2 * M.c4;
    ctype const h17 = M.c6 * M.c7;
    ctype const h18 = M.c0 * M.c2;
    ctype const h19 = M.c1 * M.c6;
    ctype const h20 = M.c3 * M.c4;
    ctype const h21 = M.c5 * M.c7;
    ctype const h22 = M.c0 * M.c1;
    ctype const h23 = M.c2 * M.c6;
    ctype const h24 = M.c3 * M.c5;
    ctype const h25 = M.c4 * M.c7;

    ctype const k11 = h0 - h1 - h2 + h3;
    ctype const k12 = 2.0 * (h4 - h5);
    ctype const k13 = 2.0 * (h6 + h7);
    ctype const k21 = 2.0 * (h4 + h5);
    ctype const k22 = -h0 + h1 - h2 + h3;
    ctype const k23 = 2.0 * (-h8 + h9);
    ctype const k31 = 2.0 * (h6 - h7);
    ctype const k32 = 2.0 * (h8 + h9);
    ctype const k33 = -h0 - h1 + h2 + h3;

    ctype const k41 = 2.0 * (h10 + h11 - h12 - h13);
    ctype const k42 = 2.0 * (-h14 + h15 + h16 - h17);
    ctype const k43 = 2.0 * (h18 + h19 + h20 + h21);
    ctype const k51 = 2.0 * (h14 + h15 + h16 + h17);
    ctype const k52 = 2.0 * (h10 - h11 + h12 - h13);
    ctype const k53 = 2.0 * (-h22 + h23 + h24 - h25);
    ctype const k61 = 2.0 * (-h18 + h19 + h20 - h21);
    ctype const k62 = 2.0 * (h22 + h23 + h24 + h25);
    ctype const k63 = 2.0 * (h10 - h11 - h12 + h13);

    return BiVec3dp<ctype>(
        k11 * B.vx + k12 * B.vy + k13 * B.vz, k21 * B.vx + k22 * B.vy + k23 * B.vz,
        k31 * B.vx + k32 * B.vy + k33 * B.vz,
        k41 * B.vx + k42 * B.vy + k43 * B.vz + k11 * B.mx + k12 * B.my + k13 * B.mz,
        k51 * B.vx + k52 * B.vy + k53 * B.vz + k21 * B.mx + k22 * B.my + k23 * B.mz,
        k61 * B.vx + k62 * B.vy + k63 * B.vz + k31 * B.mx + k32 * B.my + k33 * B.mz);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<BiVec3dp<std::common_type_t<T, U>>>
move3dp(std::vector<BiVec3dp<T>> const& bvec, MVec3dp_E<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // moves B a bivector representing a line according to the motor R
    // optimized by avoiding non-required calculations vs. original version
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (pga3dp regressive sandwich product)
    ctype const h0 = M.c1 * M.c1;
    ctype const h1 = M.c2 * M.c2;
    ctype const h2 = M.c3 * M.c3;
    ctype const h3 = M.c7 * M.c7;
    ctype const h4 = M.c1 * M.c2;
    ctype const h5 = M.c3 * M.c7;
    ctype const h6 = M.c1 * M.c3;
    ctype const h7 = M.c2 * M.c7;
    ctype const h8 = M.c1 * M.c7;
    ctype const h9 = M.c2 * M.c3;
    ctype const h10 = M.c0 * M.c7;
    ctype const h11 = M.c1 * M.c4;
    ctype const h12 = M.c2 * M.c5;
    ctype const h13 = M.c3 * M.c6;
    ctype const h14 = M.c0 * M.c3;
    ctype const h15 = M.c1 * M.c5;
    ctype const h16 = M.c2 * M.c4;
    ctype const h17 = M.c6 * M.c7;
    ctype const h18 = M.c0 * M.c2;
    ctype const h19 = M.c1 * M.c6;
    ctype const h20 = M.c3 * M.c4;
    ctype const h21 = M.c5 * M.c7;
    ctype const h22 = M.c0 * M.c1;
    ctype const h23 = M.c2 * M.c6;
    ctype const h24 = M.c3 * M.c5;
    ctype const h25 = M.c4 * M.c7;

    ctype const k11 = h0 - h1 - h2 + h3;
    ctype const k12 = 2.0 * (h4 - h5);
    ctype const k13 = 2.0 * (h6 + h7);
    ctype const k21 = 2.0 * (h4 + h5);
    ctype const k22 = -h0 + h1 - h2 + h3;
    ctype const k23 = 2.0 * (-h8 + h9);
    ctype const k31 = 2.0 * (h6 - h7);
    ctype const k32 = 2.0 * (h8 + h9);
    ctype const k33 = -h0 - h1 + h2 + h3;

    ctype const k41 = 2.0 * (h10 + h11 - h12 - h13);
    ctype const k42 = 2.0 * (-h14 + h15 + h16 - h17);
    ctype const k43 = 2.0 * (h18 + h19 + h20 + h21);
    ctype const k51 = 2.0 * (h14 + h15 + h16 + h17);
    ctype const k52 = 2.0 * (h10 - h11 + h12 - h13);
    ctype const k53 = 2.0 * (-h22 + h23 + h24 - h25);
    ctype const k61 = 2.0 * (-h18 + h19 + h20 - h21);
    ctype const k62 = 2.0 * (h22 + h23 + h24 + h25);
    ctype const k63 = 2.0 * (h10 - h11 - h12 + h13);

    std::vector<BiVec3dp<ctype>> result(bvec.size());

    for (size_t i = 0; i < bvec.size(); ++i) {
        auto const& B = bvec[i];
        result[i] = BiVec3dp<ctype>(
            k11 * B.vx + k12 * B.vy + k13 * B.vz, k21 * B.vx + k22 * B.vy + k23 * B.vz,
            k31 * B.vx + k32 * B.vy + k33 * B.vz,
            k41 * B.vx + k42 * B.vy + k43 * B.vz + k11 * B.mx + k12 * B.my + k13 * B.mz,
            k51 * B.vx + k52 * B.vy + k53 * B.vz + k21 * B.mx + k22 * B.my + k23 * B.mz,
            k61 * B.vx + k62 * B.vy + k63 * B.vz + k31 * B.mx + k32 * B.my + k33 * B.mz);
    }
    return result;
}


template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr TriVec3dp<std::common_type_t<T, U>> move3dp_opt(TriVec3dp<T> const& t,
                                                          MVec3dp_E<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // moves t (a trivector representing a plane) according to the motor R
    // optimized by avoiding non-required calculations vs. original version
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (pga3dp regressive sandwich product)
    ctype const h0 = M.c1 * M.c1;
    ctype const h1 = M.c2 * M.c2;
    ctype const h2 = M.c3 * M.c3;
    ctype const h3 = M.c7 * M.c7;
    ctype const h4 = M.c1 * M.c2;
    ctype const h5 = M.c3 * M.c7;
    ctype const h6 = M.c1 * M.c3;
    ctype const h7 = M.c2 * M.c7;
    ctype const h8 = M.c1 * M.c7;
    ctype const h9 = M.c2 * M.c3;

    ctype const k11 = h0 - h1 - h2 + h3;
    ctype const k12 = 2.0 * (h4 - h5);
    ctype const k13 = 2.0 * (h6 + h7);
    ctype const k21 = 2.0 * (h4 + h5);
    ctype const k22 = -h0 + h1 - h2 + h3;
    ctype const k23 = 2.0 * (-h8 + h9);
    ctype const k31 = 2.0 * (h6 - h7);
    ctype const k32 = 2.0 * (h8 + h9);
    ctype const k33 = -h0 - h1 + h2 + h3;
    ctype const k41 = 2.0 * (M.c0 * M.c1 + M.c2 * M.c6 - M.c3 * M.c5 - M.c4 * M.c7);
    ctype const k42 = 2.0 * (M.c0 * M.c2 - M.c1 * M.c6 + M.c3 * M.c4 - M.c5 * M.c7);
    ctype const k43 = 2.0 * (M.c0 * M.c3 + M.c1 * M.c5 - M.c2 * M.c4 - M.c6 * M.c7);
    ctype const k44 = h0 + h1 + h2 + h3;

    return TriVec3dp<ctype>(
        k11 * t.x + k12 * t.y + k13 * t.z, k21 * t.x + k22 * t.y + k23 * t.z,
        k31 * t.x + k32 * t.y + k33 * t.z, k41 * t.x + k42 * t.y + k43 * t.z + k44 * t.w);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<TriVec3dp<std::common_type_t<T, U>>>
move3dp(std::vector<TriVec3dp<T>> const& tvec, MVec3dp_E<U> const& M)
{
    // pre: motor M must be unitized to avoid surprises

    // moves v (a vector representing a projective point) according to the motor R
    // optimized by avoiding non-required calculations vs. original version
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (pga3dp regressive sandwich product)
    ctype const h0 = M.c1 * M.c1;
    ctype const h1 = M.c2 * M.c2;
    ctype const h2 = M.c3 * M.c3;
    ctype const h3 = M.c7 * M.c7;
    ctype const h4 = M.c1 * M.c2;
    ctype const h5 = M.c3 * M.c7;
    ctype const h6 = M.c1 * M.c3;
    ctype const h7 = M.c2 * M.c7;
    ctype const h8 = M.c1 * M.c7;
    ctype const h9 = M.c2 * M.c3;

    ctype const k11 = h0 - h1 - h2 + h3;
    ctype const k12 = 2.0 * (h4 - h5);
    ctype const k13 = 2.0 * (h6 + h7);
    ctype const k21 = 2.0 * (h4 + h5);
    ctype const k22 = -h0 + h1 - h2 + h3;
    ctype const k23 = 2.0 * (-h8 + h9);
    ctype const k31 = 2.0 * (h6 - h7);
    ctype const k32 = 2.0 * (h8 + h9);
    ctype const k33 = -h0 - h1 + h2 + h3;
    ctype const k41 = 2.0 * (M.c0 * M.c1 + M.c2 * M.c6 - M.c3 * M.c5 - M.c4 * M.c7);
    ctype const k42 = 2.0 * (M.c0 * M.c2 - M.c1 * M.c6 + M.c3 * M.c4 - M.c5 * M.c7);
    ctype const k43 = 2.0 * (M.c0 * M.c3 + M.c1 * M.c5 - M.c2 * M.c4 - M.c6 * M.c7);
    ctype const k44 = h0 + h1 + h2 + h3;

    std::vector<TriVec3dp<ctype>> result(tvec.size());

    for (size_t i = 0; i < tvec.size(); ++i) {
        auto const& t = tvec[i];
        result[i] = TriVec3dp<ctype>(k11 * t.x + k12 * t.y + k13 * t.z,
                                     k21 * t.x + k22 * t.y + k23 * t.z,
                                     k31 * t.x + k32 * t.y + k33 * t.z,
                                     k41 * t.x + k42 * t.y + k43 * t.z + k44 * t.w);
    }
    return result;
}


////////////////////////////////////////////////////////////////////////////////
// is a bivector a LINE?
////////////////////////////////////////////////////////////////////////////////

// A bivector represents a line only if it is simple, i.e. B ^ B == 0 -- the Plücker
// condition. In 3d every bivector is simple and the question does not arise, but pga3dp
// is 4d: a general bivector there is a sum of two blades and represents no line at all.
// One out of a wedge of two points always passes; one that was integrated, interpolated
// or read from data need not.
//
// The test is RELATIVE, and has to be: B ^ B grows with the components SQUARED, so an
// absolute bound answers false for a genuine line as soon as the coordinates carry a
// scale. Dividing by the sum of the squared components makes it exactly scale-invariant
// -- both are quadratic in B -- and keeps it defined in this degenerate metric, where
// weight_nrm_sq vanishes for an ideal line and bulk_nrm_sq for a line through the origin.
template <typename T>
    requires(numeric_type<T>)
inline bool is_simple(BiVec3dp<T> const& B, T rel_tol = T(eps_congruent))
{
    T const scale =
        B.vx * B.vx + B.vy * B.vy + B.vz * B.vz + B.mx * B.mx + B.my * B.my + B.mz * B.mz;
    return std::abs(T(wdg(B, B))) <= rel_tol * scale;
}


////////////////////////////////////////////////////////////////////////////////
// Projections for 3dp: the target's scale is divided out, the source's is kept, and
// the result is left as it is. For a canonical representative call try_unitize()
// on it: that unitizes where there is weight and returns an ideal result
// unchanged, which is what a projection may legitimately produce.
//
// ortho_proj3dp(a, b)     = rwdg(b, r_weight_expand3dp(a, b) )
// (a projected orthogonally onto b, effectively creating a new a' contained in b)
// REQUIRES: gr(a) < gr(b)
//
//
// central_proj3dp(a, b)   = rwdg(b, r_bulk_expand3dp(a, b) )
// (a projected centrally towards origin onto b, effectively creating a new a'
// contained in b)
// REQUIRES: gr(a) < gr(b)
//
// ortho_antiproj3dp(a, b) = wdg(b, r_weight_contract3dp(a, b) )
// (a projected orthogonally onto b, effectively creating a new a' containing b)
// REQUIRES: gr(a) > gr(b)
//
// central_antiproj3dp(a, b) = wdg(b, r_bulk_contract3dp(a, b) )
// (a antiprojected centrally towards the origin onto b, effectively creating a new a'
// containing b -- the antiprojection counterpart of central_proj3dp, completing the
// four-way family: orthogonal / central x projection / antiprojection)
// REQUIRES: gr(a) > gr(b)
//
////////////////////////////////////////////////////////////////////////////////

template <typename arg1, typename arg2> decltype(auto) ortho_proj3dp(arg1&& a, arg2&& b)
{
    // the target must be a BLADE: only a bivector in a 4d algebra can fail that, and
    // is_simple() exists for exactly those types, so the requires-test selects them
    if constexpr (requires { is_simple(b); }) {
        detail::check_simple_target(is_simple(b), "ortho_proj3dp");
    }
    // REQUIRES: gr(a) < gr(b), or does not compile!

    // project the smaller grade object onto to larger grade object
    auto p = rwdg(std::forward<arg2>(b),
                  r_weight_expand3dp(std::forward<arg1>(a), std::forward<arg2>(b)));

    // the expression is quadratic in b: remove b's scale, keep a's (a projection is
    // linear in what is projected). Call try_unitize() on the result if a canonical
    // representative is wanted.
    return detail::by_weight_sq(p, weight_nrm_sq(b));
}

template <typename arg1, typename arg2> decltype(auto) central_proj3dp(arg1&& a, arg2&& b)
{
    // the target must be a BLADE: only a bivector in a 4d algebra can fail that, and
    // is_simple() exists for exactly those types, so the requires-test selects them
    if constexpr (requires { is_simple(b); }) {
        detail::check_simple_target(is_simple(b), "central_proj3dp");
    }
    // REQUIRES: gr(a) < gr(b), or does not compile!

    // project the smaller grade object onto to larger grade object
    auto p = rwdg(std::forward<arg2>(b),
                  r_bulk_expand3dp(std::forward<arg1>(a), std::forward<arg2>(b)));

    // the expression is quadratic in b: remove b's scale, keep a's (a projection is
    // linear in what is projected). Call try_unitize() on the result if a canonical
    // representative is wanted.
    return detail::by_weight_sq(p, weight_nrm_sq(b));
}

template <typename arg1, typename arg2>
decltype(auto) ortho_antiproj3dp(arg1&& a, arg2&& b)
{
    return detail::by_weight_sq(
        wdg(std::forward<arg2>(b),
            r_weight_contract3dp(std::forward<arg1>(a), std::forward<arg2>(b))),
        weight_nrm_sq(b));
}

template <typename arg1, typename arg2>
decltype(auto) central_antiproj3dp(arg1&& a, arg2&& b)
{
    // REQUIRES: gr(a) > gr(b), or does not compile!

    return detail::by_weight_sq(
        wdg(std::forward<arg2>(b),
            r_bulk_contract3dp(std::forward<arg1>(a), std::forward<arg2>(b))),
        weight_nrm_sq(b));
}


////////////////////////////////////////////////////////////////////////////////
// projections, rejections
////////////////////////////////////////////////////////////////////////////////

// projection of a vector v1 onto vector v2
// returns component of v1 parallel to v2
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3dp<std::common_type_t<T, U>> project_onto(Vec3dp<T> const& v1,
                                                        Vec3dp<U> const& v2)
{
    using ctype = std::common_type_t<T, U>;
    // equal grades: the projection can only be a multiple of the target, and works
    // directly in representational space. The bulk norm is what inv() divides by in a
    // degenerate metric -- written out, so that this expression reads the same in every
    // algebra
    ctype const nsq = ctype(bulk_nrm_sq(v2));
    detail::check_invertible<ctype>(
        nsq, ctype(bulk_nrm_sq(v2)) + ctype(weight_nrm_sq(v2)), "vector");
    return Vec3dp<ctype>(ctype(dot(v1, v2)) / nsq * v2);
}

// rejection of vector v1 from a vector v2
// returns component of v1 perpendicular to v2
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3dp<std::common_type_t<T, U>> reject_from(Vec3dp<T> const& v1,
                                                       Vec3dp<U> const& v2)
{
    using ctype = std::common_type_t<T, U>;
    return Vec3dp<ctype>(v1 - project_onto(v1, v2));

    // works, but is more effort compared to solution via projection and vector difference
    // return Vec3dp<ctype>(gr1(wdg(v1, v2) * inv(v2)));
}


// orthogonal projection of a vector v onto a bivector B (a line)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3dp<std::common_type_t<T, U>> project_onto(Vec3dp<T> const& v,
                                                        BiVec3dp<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    return Vec3dp<ctype>(ortho_proj3dp(v, B));
}

// rejection of vector v from a bivector B (a line)
// rejection = v - project_onto(v, B)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3dp<std::common_type_t<T, U>> reject_from(Vec3dp<T> const& v,
                                                       BiVec3dp<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    return Vec3dp<ctype>(v - project_onto(v, B));
}


// orthogonal projection of a vector v onto a trivector t (a plane)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3dp<std::common_type_t<T, U>> project_onto(Vec3dp<T> const& v,
                                                        TriVec3dp<U> const& t)
{
    using ctype = std::common_type_t<T, U>;
    return Vec3dp<ctype>(ortho_proj3dp(v, t));
}

// rejection of vector v from a trivector t (a plane)
// rejection = v - project_onto(v, t)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3dp<std::common_type_t<T, U>> reject_from(Vec3dp<T> const& v,
                                                       TriVec3dp<U> const& t)
{
    using ctype = std::common_type_t<T, U>;
    return Vec3dp<ctype>(v - project_onto(v, t));
}

// orthogonal projection of a line l (a bivector) onto a plane t (a trivector)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec3dp<std::common_type_t<T, U>> project_onto(BiVec3dp<T> const& B,
                                                          TriVec3dp<U> const& t)
{
    using ctype = std::common_type_t<T, U>;
    return BiVec3dp<ctype>(ortho_proj3dp(B, t));
}

// rejection of a line B (a bivector) from a plane t (a trivector)
// rejection = B - project_onto(B, t)
//
// Where the line pierces the plane, the rejection IS a line, and it is the line through
// that piercing point perpendicular to the plane: its attitude is the plane's normal,
// and it meets the plane where B does,
//
//     rwdg(reject_from(B, t), t) == rwdg(B, t)
//
// because the projection lies in the plane, so rwdg(project_onto(B, t), t) == 0 and the
// whole meet is carried by the rejection. Equivalently, it is congruent to the line the
// expansion builds through that point: r_weight_expand3dp(unitize(rwdg(B, t)), t).
//
// The degenerate cases follow from the same expression: a line lying IN the plane
// rejects to zero, a line already perpendicular to it rejects to itself, and a line
// PARALLEL to the plane has no piercing point -- there the rejection loses its
// attitude (att == 0) and what is left is an ideal bivector carrying the offset.
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec3dp<std::common_type_t<T, U>> reject_from(BiVec3dp<T> const& B,
                                                         TriVec3dp<U> const& t)
{
    using ctype = std::common_type_t<T, U>;
    return BiVec3dp<ctype>(B - project_onto(B, t));
}

// expand to a new line which goes through point p and is perpendicular to the plane
// => returns a line (aka a bivector)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Line3d<std::common_type_t<T, U>> expand(Point3d<T> const& point,
                                                  Plane3d<U> const& plane)
{
    using ctype = std::common_type_t<T, U>;
    return r_weight_expand3dp(Point3dp<ctype>{point}, plane);
}

// expand to a new plane with contains the point p and is orthogonal to the line
// => returns a plane (aka a trivector)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Plane3d<std::common_type_t<T, U>> expand(Point3d<T> const& point,
                                                   Line3d<U> const& line)
{
    using ctype = std::common_type_t<T, U>;
    return r_weight_expand3dp(Point3dp<ctype>{point}, line);
}

// expand to a new plane which contains the line and is perpendicular to the plane
// => returns a plane (aka a bivector)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Plane3d<std::common_type_t<T, U>> expand(Line3d<T> const& line,
                                                   Plane3d<U> const& plane)
{
    return r_weight_expand3dp(line, plane);
}


////////////////////////////////////////////////////////////////////////////////
// reflections of points, lines, and planes on planes
////////////////////////////////////////////////////////////////////////////////

// reflect a vector u in an arbitrary trivector, i.e. a plane t
// the target's scale is divided out, so t need not be unitized
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3dp<std::common_type_t<T, U>> reflect_on(Vec3dp<T> const& v,
                                                      TriVec3dp<U> const& t)
{
    using ctype = std::common_type_t<T, U>;
    return detail::by_weight_sq(Vec3dp<ctype>(gr1(rgpr(rgpr(t, v), rrev(t)))),
                                weight_nrm_sq(t));
}

// reflect a bivector B (a line) in an arbitrary trivector t
// the target's scale is divided out, so t need not be unitized
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec3dp<std::common_type_t<T, U>> reflect_on(BiVec3dp<T> const& B,
                                                        TriVec3dp<U> const& t)
{
    using ctype = std::common_type_t<T, U>;
    return detail::by_weight_sq(BiVec3dp<ctype>(-gr2(rgpr(rgpr(t, B), rrev(t)))),
                                weight_nrm_sq(t));
}

// reflect a trivector t1 (a plane) in an arbitrary trivector t2 (a unitized plane)
// the target's scale is divided out, so t2 need not be unitized
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr TriVec3dp<std::common_type_t<T, U>> reflect_on(TriVec3dp<T> const& t1,
                                                         TriVec3dp<U> const& t2)
{
    using ctype = std::common_type_t<T, U>;
    return detail::by_weight_sq(TriVec3dp<ctype>(-gr3(rgpr(rgpr(t2, t1), rrev(t2)))),
                                weight_nrm_sq(t2));
}

////////////////////////////////////////////////////////////////////////////////
// inversion
// (=point reflection resuling from reflecting across three perpendicular planes)
// the resulting minus comes for the 3 consecutive reflections
////////////////////////////////////////////////////////////////////////////////

// (point-)reflect a point q in an arbitrary point p
// the target's scale is divided out, so p need not be unitized
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3dp<std::common_type_t<T, U>> invert_on(Vec3dp<T> const& q,
                                                     Vec3dp<U> const& p)
{
    using ctype = std::common_type_t<T, U>;
    return detail::by_weight_sq(Vec3dp<ctype>(-gr1(rgpr(rgpr(p, q), rrev(p)))),
                                weight_nrm_sq(p));
}

// (point-)reflect a line l in an arbitrary point p
// the target's scale is divided out, so p need not be unitized
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec3dp<std::common_type_t<T, U>> invert_on(BiVec3dp<T> const& l,
                                                       Vec3dp<U> const& p)
{
    using ctype = std::common_type_t<T, U>;
    return detail::by_weight_sq(BiVec3dp<ctype>(-gr2(rgpr(rgpr(p, l), rrev(p)))),
                                weight_nrm_sq(p));
}

// (point-)reflect a plane t in an arbitrary point p
// the target's scale is divided out, so p need not be unitized
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr TriVec3dp<std::common_type_t<T, U>> invert_on(TriVec3dp<T> const& t,
                                                        Vec3dp<U> const& p)
{
    using ctype = std::common_type_t<T, U>;
    return detail::by_weight_sq(TriVec3dp<ctype>(-gr3(rgpr(rgpr(p, t), rrev(p)))),
                                weight_nrm_sq(p));
}


////////////////////////////////////////////////////////////////////////////////
// support: nearest point to the origin (by projecting origin onto line/plane)
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
Vec3dp<T> sup(BiVec3dp<T> const& B)
{
    // REQUIRES: a line (BiVec3dp) as argument

    // NOTE: sup() is ortho_proj*(origin, target), so it INHERITS that function's
    // contract -- including the one the opt-out changes: under
    // _HD_GA_FAST_PROJECTION_ON_UNITIZED the target's weight is not divided out, so the
    // argument must be unitized by the caller or the result comes back scaled by its
    // weight squared. In the default build any scale works.

    // project origin onto line
    return ortho_proj3dp(O_3dp, B);
}

template <typename T>
    requires(numeric_type<T>)
Vec3dp<T> sup(TriVec3dp<T> const& t)
{
    // REQUIRES: a plane (TriVec3dp) as argument

    // NOTE: sup() is ortho_proj*(origin, target), so it INHERITS that function's
    // contract -- including the one the opt-out changes: under
    // _HD_GA_FAST_PROJECTION_ON_UNITIZED the target's weight is not divided out, so the
    // argument must be unitized by the caller or the result comes back scaled by its
    // weight squared. In the default build any scale works.

    // project origin onto plane
    return ortho_proj3dp(O_3dp, t);
}


////////////////////////////////////////////////////////////////////////////////
// attitude operations: att = rwdg( u, r_cmpl(e4_3dp) ) = rwdg(u, H_3dp)
//
// (the attitude is the intersection of the object with the horizon)
// the result of att(object_with_grade_k) is an object with grade k-1
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr Scalar3dp<T> att(Vec3dp<T> const& v)
{
    return Scalar3dp<T>(v.w);
}

template <typename T>
    requires(numeric_type<T>)
constexpr Scalar3dp<T> att(Point3dp<T> const& p)
{
    return Scalar3dp<T>(p.w);
}

// return the attitude (i.e. the direction vector) of the line
template <typename T>
    requires(numeric_type<T>)
constexpr Vec3dp<T> att(BiVec3dp<T> const& B)
{
    return Vec3dp<T>(B.vx, B.vy, B.vz, T(0.0));
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec3dp<T> att(Line3d<T> const& l)
{
    return Vec3dp<T>(l.vx, l.vy, l.vz, T(0.0));
}

// return the attitude (i.e. the normal vector) of the plane
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dp<T> att(TriVec3dp<T> const& t)
{
    return BiVec3dp<T>(T(0.0), T(0.0), T(0.0), t.x, t.y, t.z);
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dp<T> att(Plane3d<T> const& l)
{
    return BiVec3dp<T>(T(0.0), T(0.0), T(0.0), l.x, l.y, l.z);
}


template <typename T>
    requires(numeric_type<T>)
constexpr TriVec3dp<T> att(PScalar3dp<T> ps)
{
    return TriVec3dp<T>(T(0.0), T(0.0), T(0.0), T(ps));
}


////////////////////////////////////////////////////////////////////////////////
// a plane and its normal: normal_from_plane(), plane_from_normal()
//
// The normal n is a direction, a vector of zero weight. It points to the side on which
// wdg(P, plane) is positive, and the two functions undo each other: for a plane t of
// weight one
//
//     plane_from_normal(normal_from_plane(t), sup(t)) == t
//
// with sup(t) the point of t nearest to the origin. A line has no such pair in 3d: its
// normal is not unique (expand() gives the plane through a point perpendicular to it).
////////////////////////////////////////////////////////////////////////////////

// the unit normal of a plane of any weight, its left weight dual (the right one is the
// negated normal). A plane at infinity has no normal and is refused. The Euclidean normal
// is to_vec3d(normal_from_plane(t)).
template <typename T>
    requires(numeric_type<T>)
inline Vec3dp<T> normal_from_plane(TriVec3dp<T> const& t)
{
    return l_weight_dual(unitize(t));
}

// the plane of weight one with the normal n through the point P (default: the origin):
// the attitude of the plane r_bulk_dual(n) through the origin, joined with P. In
// components, for a unit normal and a unitized point,
//
//     TriVec3dp(n.x, n.y, n.z, -(n.x * P.x + n.y * P.y + n.z * P.z))
//
// Neither the length of n nor the weight of P moves the plane. A normal that carries
// weight is a point and is refused, which also catches the two arguments exchanged; so
// are a zero normal and a point at infinity.
template <typename T>
    requires(numeric_type<T>)
inline TriVec3dp<T> plane_from_normal(Vec3dp<T> const& n, Vec3dp<T> const& P = O_3dp)
{
    if (detail::has_weight(n.w * n.w)) {
        throw std::invalid_argument(
            "plane_from_normal: the normal carries weight, so it is a point");
    }
    T const n_len = std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z);
    detail::check_nonzero<T>(n_len, "normal (plane_from_normal)");
    return wdg(unitize(P), att(r_bulk_dual(T(1.0) / n_len * n)));
}

// the same from Euclidean arguments. Vec3d, and Vector3d and Point3d derived from it,
// hold coordinates only, so the position of an argument decides what it is: the first one
// is the normal, a direction, the second one a point. Exchanged arguments are therefore
// not noticed here.
template <typename T>
    requires(numeric_type<T>)
inline TriVec3dp<T> plane_from_normal(Vec3d<T> const& n, Vec3d<T> const& P = ega::O_3d)
{
    return plane_from_normal(Vec3dp<T>(n, T(0.0)), Vec3dp<T>(P, T(1.0)));
}

template <typename T>
    requires(numeric_type<T>)
inline TriVec3dp<T> plane_from_normal(Vec3dp<T> const& n, Vec3d<T> const& P)
{
    return plane_from_normal(n, Vec3dp<T>(P, T(1.0)));
}

template <typename T>
    requires(numeric_type<T>)
inline TriVec3dp<T> plane_from_normal(Vec3d<T> const& n, Vec3dp<T> const& P)
{
    return plane_from_normal(Vec3dp<T>(n, T(0.0)), P);
}


////////////////////////////////////////////////////////////////////////////////
// to_vec3d / to_bivec3d / to_scalar3d: the Euclidean content of a pga object
//
// A pga object is a Euclidean object plus the information of WHERE it is. These hand the
// Euclidean part back, so a quantity can be computed in ega -- where position is merely
// the evaluation point -- and bound to its location in pga only where that is what is
// wanted. The lift in the other direction is a constructor: Vec3dp(v, 1.0) for a point,
// Vec3dp(v, 0.0) for a direction, BiVec3dp(dir, mom) for a line.
//
// WHICH PART comes back is decided by the RETURN TYPE, because every grade has at most
// one part of each Euclidean type:
//
//     to_vec3d(Vec3dp)        position of a point, or direction of an ideal vector
//     to_vec3d(BiVec3dp)      direction of a line          (its weight part)
//     to_bivec3d(BiVec3dp)    moment of a line             (its bulk part)
//     to_vec3d(TriVec3dp)     normal of a plane            (its weight part)
//     to_scalar3d(TriVec3dp)  offset of a plane            (its bulk part)
//
// The plane's two parts satisfy dot(normal, p) + offset == 0 for every point p on it, so
// the offset is the negated signed distance times the normal's length: the plane z == 3
// is TriVec3dp(0, 0, 1, -3). Neither part is normalized here -- unitize() the plane
// first, or take normal_from_plane(), if a unit normal is wanted.
//
// to_vec3d(Vec3dp) is the only one that has to ask about the weight, and it does so the
// way try_unitize() does: an object that carries weight is a POINT, so its position is
// the bulk divided by the weight; an ideal one is a DIRECTION, which is the bulk itself.
// The test is detail::has_weight on the squared weight, shared with try_unitize() and
// detail::by_weight_sq, so the three never disagree about which objects carry weight.
// A caller who already knows which kind it holds loses nothing: the branch is one
// comparison, and for an ideal object there is no division to skip.
//
// For the vector between two points subtract their positions, to_vec3d(Q) - to_vec3d(P).
// to_vec3d(Q - P) is the same only while both weights agree: the weight of Q - P is their
// rounding otherwise, and above the floor it reads as a point's.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
inline Vec3d<T> to_vec3d(Vec3dp<T> const& v)
{
    if (detail::has_weight(v.w * v.w)) {
        T const inv = T(1.0) / v.w; // a point: its Euclidean position
        return Vec3d<T>(v.x * inv, v.y * inv, v.z * inv);
    }
    return Vec3d<T>(v.x, v.y, v.z); // an ideal vector: its direction
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec3d<T> to_vec3d(BiVec3dp<T> const& l)
{
    return Vec3d<T>(l.vx, l.vy, l.vz);
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3d<T> to_bivec3d(BiVec3dp<T> const& l)
{
    return BiVec3d<T>(l.mx, l.my, l.mz);
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec3d<T> to_vec3d(TriVec3dp<T> const& p)
{
    return Vec3d<T>(p.x, p.y, p.z);
}

template <typename T>
    requires(numeric_type<T>)
constexpr Scalar3d<T> to_scalar3d(TriVec3dp<T> const& p)
{
    return Scalar3d<T>(p.w);
}

////////////////////////////////////////////////////////////////////////////////
// couple: a torque lifted into pga, the wrench of a torque with no force
//
// A torque M (an ega3d bivector, e.g. a magnetic dipole's cmt(B, m)) acts on a body as
// the bivector of zero weight whose bulk is M (ga_docu, "Modeling force and torque"),
// a line at infinity: the lift for which to_bivec3d() is the return trip,
// to_bivec3d(couple(M)) == M. Added to a force line, wdg(P, f) + couple(M) is the
// general wrench, a screw. A couple has the same moment about every point,
//
//     moment_about(R, couple(M)) == couple(M)        for every point R
//
// The ega3d bivector basis e23, e31, e12 fills the bulk slots mx, my, mz.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dp<T> couple(BiVec3d<T> const& M)
{
    return BiVec3dp<T>(T(0.0), T(0.0), T(0.0), M.x, M.y, M.z);
}

////////////////////////////////////////////////////////////////////////////////
// 3dp euclidean distance
////////////////////////////////////////////////////////////////////////////////

// returns the euclidean distance between objects as homogeneous magnitude
template <typename arg1, typename arg2>
constexpr DualNum3dp<value_t> dist3dp(arg1&& a, arg2&& b)
{
    if constexpr (gr(std::decay_t<arg1>{}) + gr(std::decay_t<arg2>{}) == 4) {
        return DualNum3dp<value_t>(rwdg(a, b), weight_nrm(wdg(a, att(b))));
    }
    else {
        return DualNum3dp<value_t>(bulk_nrm(att(wdg(a, b))), weight_nrm(wdg(a, att(b))));
    }
}

////////////////////////////////////////////////////////////////////////////////
// 3dp distances of bounded objects: two segments; a point or a segment from a convex
// region
////////////////////////////////////////////////////////////////////////////////

// THE DISTANCE OF TWO SEGMENTS, A1 B1 and A2 B2, each given by its two end points: the
// closest points of the two lines, clamped to the segments. dist3dp() of two LINES is
// the distance of the unbounded lines -- never more than the segments' own, and
// undetermined for parallel ones -- so this works on the points' positions, in plain
// arithmetic (detail::segment_distance). Exact, including parallel, coincident and
// zero-length segments. The points may carry any weight; an ideal point is no end
// point.
template <typename T>
    requires(numeric_type<T>)
T segment_distance(Vec3dp<T> const& A1, Vec3dp<T> const& B1, Vec3dp<T> const& A2,
                   Vec3dp<T> const& B2)
{
    auto position = [](Vec3dp<T> const& P) {
        Vec3d<T> const p = to_vec3d(P);
        return std::array<T, 3>{p.x, p.y, p.z};
    };
    return detail::segment_distance(position(A1), position(B1), position(A2),
                                    position(B2));
}

// A CONVEX REGION AS ITS FACES: a set of planes, each with its normal pointing OUT of
// the region. For a unitized point P and a unitized plane F
//
//     wdg(P, F) = (the signed distance of P from F) e1234 ,
//
// positive on the side the normal points to, and convex_distance() is the LARGEST of
// these over the faces: how far outside the region the point is, <= 0 inside. Every
// face's half-space contains the region, so the value never exceeds the Euclidean
// distance: it equals it where the nearest feature is a face and is smaller beside an
// edge or a corner -- a clearance read from it is on the safe side. `face_out`: the
// face that decided. Without faces the value is -infinity.
//
// The plane with unit normal n at the distance d from the origin is TriVec3dp(n.x, n.y,
// n.z, -d); a plane through three points is wdg(wdg(A, B), C), its normal on the side
// from which A, B, C run counter-clockwise; a face fixed in a moving
// body is carried by that body's motor (move3dp). Point and planes are taken as they
// are: the wedge is linear in both, so a weight on either scales the value.
template <typename T>
    requires(numeric_type<T>)
T convex_distance(std::span<TriVec3dp<std::type_identity_t<T>> const> faces,
                  Vec3dp<T> const& P, size_t* face_out = nullptr)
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

// ...and along the SEGMENT from A to B: the least of convex_distance() over its points.
// The side test is linear in the point, so along the segment every face reads a
// straight line, and the least value of their upper envelope is found by walking it
// (detail::envelope_min) -- exact, nothing is sampled. `t_out`: where along the segment
// that is (0 at A, 1 at B); `face_out`: the face on top there. A capsule of radius r
// about the segment is clear of the region by convex_distance(faces, A, B) - r.
template <typename T>
    requires(numeric_type<T>)
T convex_distance(std::span<TriVec3dp<std::type_identity_t<T>> const> faces,
                  Vec3dp<T> const& A, Vec3dp<T> const& B, T* t_out = nullptr,
                  size_t* face_out = nullptr)
{
    // one straight line per face: its value at A and its slope towards B
    size_t const n = faces.size();
    // a box: with the count known the loops are unrolled, a quarter of the time less
    auto const with_count = [&]<size_t N>(std::integral_constant<size_t, N>) {
        std::array<T, N> a{}, s{};
        for (size_t i = 0; i < N; ++i) {
            a[i] = T(wdg(A, faces[i]));
            s[i] = T(wdg(B, faces[i])) - a[i];
        }
        return detail::envelope_min<T>(a.data(), s.data(), N, t_out, face_out);
    };
    if (n == 6) return with_count(std::integral_constant<size_t, 6>{});
    // any other count: on the stack for up to 16 faces, on the heap beyond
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

// The six faces of the box of extents dx, dy, dz along the axes, centred at `centre`
// (a point of any weight): unitized planes, normals outward, in the order +x, -x, +y,
// -y, +z, -z.
template <typename T>
    requires(numeric_type<T>)
std::array<TriVec3dp<T>, 6> box_faces(T dx, T dy, T dz, Vec3dp<T> const& centre = O_3dp)
{
    Vec3d<T> const c = to_vec3d(centre);
    T const hx = T(0.5) * dx, hy = T(0.5) * dy, hz = T(0.5) * dz;
    return {TriVec3dp<T>(T(1.0), T(0.0), T(0.0), -(c.x + hx)),
            TriVec3dp<T>(T(-1.0), T(0.0), T(0.0), c.x - hx),
            TriVec3dp<T>(T(0.0), T(1.0), T(0.0), -(c.y + hy)),
            TriVec3dp<T>(T(0.0), T(-1.0), T(0.0), c.y - hy),
            TriVec3dp<T>(T(0.0), T(0.0), T(1.0), -(c.z + hz)),
            TriVec3dp<T>(T(0.0), T(0.0), T(-1.0), c.z - hz)};
}

////////////////////////////////////////////////////////////////////////////////
// SWING AND TWIST: a motor's rotation read against one direction. Any rotation is a
// turn about a chosen direction a (the twist) followed by the shortest rotation that
// takes a to where the motor carries it (the swing), whose axis is perpendicular to
// a. The swing is read off the carried direction, move3dp(a, M). turn_about(M, a) is
// the twist's angle, counted right-handed about a and taken from the motion's shortest
// representative, so it lies in [-pi, pi] and M and -M read alike. The motor's
// translation does not enter.
//
// What it is for: a range of a ball joint is no interval of one coordinate; it is
// stated as where the moved body's own axis may point and how far the body may turn
// about that axis, and both are read off the joint's motor this way. Where the swing
// is a half turn the split is not unique and the angle jumps.
//
// (The name is not twist_angle: in this library a twist is a velocity.)
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
T turn_about(MVec3dp_E<T> const& M, Vec3dp<T> const& axis)
{
    BiVec3dp<T> const B = gr2(M);
    T const len = std::sqrt(axis.x * axis.x + axis.y * axis.y + axis.z * axis.z);
    detail::check_nonzero<T>(len, "direction (turn_about)");
    // the rotation's part along the axis and its pseudoscalar part: the twist is the
    // motor with only these two, normalized -- an angle of 2 atan2(along, c7)
    T const along = (B.vx * axis.x + B.vy * axis.y + B.vz * axis.z) / len;
    T const sheet = M.c7 >= T(0.0) ? T(1.0) : T(-1.0);
    return T(2.0) * std::atan2(sheet * along, sheet * M.c7);
}


////////////////////////////////////////////////////////////////////////////////
// test congruence (same up to a scalar factor, i.e. representing same subspace)
////////////////////////////////////////////////////////////////////////////////

// For scalars: all non-zero scalars represent the same 0-dimensional subspace
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(Scalar3dp<T> a, Scalar3dp<U> b, value_t tolerance = eps)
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
bool is_congruent(Vec3dp<T> const& a, Vec3dp<U> const& b,
                  value_t tolerance = eps_congruent)
{
    return detail::coeffs_congruent<4>(
        {value_t(a.x), value_t(a.y), value_t(a.z), value_t(a.w)},
        {value_t(b.x), value_t(b.y), value_t(b.z), value_t(b.w)}, tolerance);
}

// For bivectors: use unified A = k*B component-wise approach
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(BiVec3dp<T> const& a, BiVec3dp<U> const& b,
                  value_t tolerance = eps_congruent)
{
    return detail::coeffs_congruent<6>({value_t(a.vx), value_t(a.vy), value_t(a.vz),
                                        value_t(a.mx), value_t(a.my), value_t(a.mz)},
                                       {value_t(b.vx), value_t(b.vy), value_t(b.vz),
                                        value_t(b.mx), value_t(b.my), value_t(b.mz)},
                                       tolerance);
}

// For trivectors: use unified A = k*B component-wise approach
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(TriVec3dp<T> const& a, TriVec3dp<U> const& b,
                  value_t tolerance = eps_congruent)
{
    return detail::coeffs_congruent<4>(
        {value_t(a.x), value_t(a.y), value_t(a.z), value_t(a.w)},
        {value_t(b.x), value_t(b.y), value_t(b.z), value_t(b.w)}, tolerance);
}

// For pseudoscalars: all non-zero pseudoscalars in 3DP represent the same subspace
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(PScalar3dp<T> a, PScalar3dp<U> b, value_t tolerance = eps)
{
    // Handle zero cases
    if (std::abs(T(a)) < tolerance && std::abs(U(b)) < tolerance) {
        return true; // Both are effectively zero
    }
    if (std::abs(T(a)) < tolerance || std::abs(U(b)) < tolerance) {
        return false; // Only one is zero
    }

    // All non-zero pseudoscalars in 3DP are congruent (represent the full 4D space)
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
bool is_close(Scalar3dp<T> a, Scalar3dp<U> b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<1>({value_t(a)}, {value_t(b)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(Vec3dp<T> const& a, Vec3dp<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<4>(
        {value_t(a.x), value_t(a.y), value_t(a.z), value_t(a.w)},
        {value_t(b.x), value_t(b.y), value_t(b.z), value_t(b.w)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(BiVec3dp<T> const& a, BiVec3dp<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<6>({value_t(a.vx), value_t(a.vy), value_t(a.vz),
                                    value_t(a.mx), value_t(a.my), value_t(a.mz)},
                                   {value_t(b.vx), value_t(b.vy), value_t(b.vz),
                                    value_t(b.mx), value_t(b.my), value_t(b.mz)},
                                   rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(TriVec3dp<T> const& a, TriVec3dp<U> const& b,
              value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<4>(
        {value_t(a.x), value_t(a.y), value_t(a.z), value_t(a.w)},
        {value_t(b.x), value_t(b.y), value_t(b.z), value_t(b.w)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(PScalar3dp<T> a, PScalar3dp<U> b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<1>({value_t(a)}, {value_t(b)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(MVec3dp_E<T> const& a, MVec3dp_E<U> const& b,
              value_t rel_tol = eps_congruent)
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
bool is_close(MVec3dp_U<T> const& a, MVec3dp_U<U> const& b,
              value_t rel_tol = eps_congruent)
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
bool is_close(MVec3dp<T> const& a, MVec3dp<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<16>(
        {value_t(a.c0), value_t(a.c1), value_t(a.c2), value_t(a.c3), value_t(a.c4),
         value_t(a.c5), value_t(a.c6), value_t(a.c7), value_t(a.c8), value_t(a.c9),
         value_t(a.c10), value_t(a.c11), value_t(a.c12), value_t(a.c13), value_t(a.c14),
         value_t(a.c15)},
        {value_t(b.c0), value_t(b.c1), value_t(b.c2), value_t(b.c3), value_t(b.c4),
         value_t(b.c5), value_t(b.c6), value_t(b.c7), value_t(b.c8), value_t(b.c9),
         value_t(b.c10), value_t(b.c11), value_t(b.c12), value_t(b.c13), value_t(b.c14),
         value_t(b.c15)},
        rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(DualNum3dp<T> const& a, DualNum3dp<U> const& b,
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
// It is decided by what the motors DO -- where they send the origin and the three axis
// directions, which together pin a rigid motion uniquely -- rather than by comparing
// coefficients up to a sign. That keeps the answer right for motors that are not unit:
// a scaled motor leaves points where they were (the sandwich scales by |M|^2, which
// unitize divides out again) but stretches directions, so it is NOT the same motion, and
// the direction comparisons below say so.
//
// Tolerances are relative (is_close), since the origin's image carries whatever physical
// scale the translation has while the axis images are of order one.
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_same_motion(MVec3dp_E<T> const& M1, MVec3dp_E<U> const& M2,
                    value_t rel_tol = eps_congruent)
{
    if (!is_close(unitize(move3dp(O_3dp, M1)), unitize(move3dp(O_3dp, M2)), rel_tol)) {
        return false;
    }
    return is_close(move3dp(x_dir_3dp, M1), move3dp(x_dir_3dp, M2), rel_tol) &&
           is_close(move3dp(y_dir_3dp, M1), move3dp(y_dir_3dp, M2), rel_tol) &&
           is_close(move3dp(z_dir_3dp, M1), move3dp(z_dir_3dp, M2), rel_tol);
}

} // namespace hd::ga::pga
