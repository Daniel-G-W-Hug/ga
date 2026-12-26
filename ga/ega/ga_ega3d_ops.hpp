#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "../detail/ga_matrix_view.hpp" // detail::matrix_rows (matrices as views)
#include "../detail/ga_solver.hpp"      // detail::sym_eigen (fit_rotor)
#include "../ga_usr_consts.hpp"         // named basis-blade constants
#include "ga_ega3d_ops_basics.hpp"      // ega3d ops basics
#include "ga_ega3d_ops_products.hpp"    // ega3d ops products

#include <array>       // std::array (reciprocal_frame, the Euler angles)
#include <complex>     // std::complex (the centre span{1, I_3d} of ega3d)
#include <limits>      // std::numeric_limits (the Euler angles' gimbal lock)
#include <mdspan>      // std::mdspan (matrices as views)
#include <type_traits> // std::remove_cv_t
#include <utility>     // std::forward, std::pair (polar_decomposition)
#include <vector>

/////////////////////////////////////////////////////////////////////////////////////////
// provides ega3d functionality that is based on ega3d ops basics and products:
//
// - angle()                         -> angle operations
// - exp(bivec) -> rotor             -> exponential function (w.r.t. gpr)
// - exp(pscalar)                    -> exponential of a pseudoscalar: cos + I sin,
//                                      a duality-rotation factor, NOT a rotor
// - exp(mvec), cos(mvec), sin(mvec) -> closed-form functions of a GENERAL multivector
//                                      (the centre span{1, I_3d} acts as the complex
//                                      numbers, so the series close)
// - log(rotor) -> bivec             -> logarithm function (w.r.t. gpr, inverse of exp)
// - log_shortest(rotor) -> bivec    -> generator of the shorter representative
// - sqrt(rotor) -> rotor            -> sqrt function (w.r.t. gpr) halves the rot. angle
// - get_rotor()                     -> provide a rotor
// - euler_zyz(), rotor_from_euler_zyz()
//                                   -> proper Euler angles of a rotor, and back
// - euler_zyx(), rotor_from_euler_zyx()
//                                   -> yaw, pitch, roll of a rotor, and back
// - get_rotor_from_frame(), get_rotor_from_matrix()
//                                   -> the rotor of a frame / of a rotation matrix (an
//                                      array of rows or a std::mdspan,
//                                      detail/ga_matrix_view.hpp)
// - rotation_matrix()               -> the rotation matrix of a rotor
// - fit_rotor()                     -> the rotor best mapping directions onto others
// - polar_decomposition()           -> a linear map as a stretch, then a turn: A = R S
// - rotate(), rotate_opt()          -> rotate object with rotor (sandwich + optimized)
// - ortho_proj3d()                  -> orthogonal projection onto a blade of higher grade
// - project_onto(), reject_from()   -> projection and rejection
// - reflect_on(), reflect_on_vec()  -> reflections
// - gs_orthogonal()                 -> Gram-Schmidt-orthogonalization
// - reciprocal_frame()              -> the frame {a^i} with a^i . a_j = delta
//
// - is_congruent()                  -> Same up to a scalar factor (is same subspace)
// - is_close()                      -> Same value within a RELATIVE tolerance
// - is_same_rotation()              -> Do two rotors describe the same rotation?
//                                      (rotors double-cover the rotations)
//
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::detail {

// Helpers for the closed-form ega3d exp/cos/sin of a general multivector. Kept in
// hd::ga::detail (not hd::ga::ega::detail) so they stay out of the binding generator's
// scan AND do not shadow the hd::ga::detail names used unqualified inside hd::ga::ega.

// (z, W, r, sinh(r)/r) of the central/non-central split used by exp, cos and sin
template <typename T> struct ega3d_mv_split {
    std::complex<T> z; // gr0 + gr3, the central part
    MVec3d<T> W;       // gr1 + gr2, the rest
    std::complex<T> r; // sqrt(W^2), taken in the centre
};

template <typename T>
    requires(numeric_type<T>)
inline ega3d_mv_split<T> ega3d_split(MVec3d<T> const& Z)
{
    Vec3d<T> const v = gr1(Z);
    BiVec3d<T> const B = gr2(Z);
    std::complex<T> const w2(ega::nrm_sq(v) - ega::nrm_sq(B), T(2.0) * T(ega::wdg(v, B)));
    return {std::complex<T>(T(gr0(Z)), T(gr3(Z))),
            MVec3d<T>(Scalar3d<T>(0.0), v, B, PScalar3d<T>(0.0)), std::sqrt(w2)};
}

// a complex number of span{1, I_3d} as a multivector
template <typename T>
    requires(numeric_type<T>)
inline MVec3d<T> ega3d_central(std::complex<T> const& c)
{
    return MVec3d<T>(Scalar3d<T>(c.real()), Vec3d<T>{}, BiVec3d<T>{},
                     PScalar3d<T>(c.imag()));
}

// f(r)/r continued by its limit 1 at r = 0 (exact for a null W)
template <typename T>
inline std::complex<T> ega3d_sinc(std::complex<T> const& f, std::complex<T> const& r)
{
    return (std::abs(r) <= safe_epsilon<T>()) ? std::complex<T>(T(1.0), T(0.0)) : f / r;
}


} // namespace hd::ga::detail


namespace hd::ga::ega {

////////////////////////////////////////////////////////////////////////////////
// angle operations
////////////////////////////////////////////////////////////////////////////////

// return the angle between of two vectors
// range of angle: 0 <= angle <= pi
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
inline std::common_type_t<T, U> angle(Vec3d<T> const& v1, Vec3d<U> const& v2)
{
    using ctype = std::common_type_t<T, U>;

    ctype nrm_prod = nrm(v1) * nrm(v2);
    hd::ga::detail::check_nonzero(nrm_prod, "angle: operand");

    // the sine and the cosine, both times nrm_prod: atan2 is accurate at every angle,
    // where acos() of the cosine alone loses digits near 0 and pi (0 for every angle
    // below 1e-8)
    return std::atan2(ctype(nrm(wdg(v1, v2))), ctype(dot(v1, v2)));
}


// unsuccessful try to extend angle range to -pi ... pi,
// because orientation is not defined uniquely:
//
// // return the angle between of two vectors
// // range of angle: -pi <= angle <= pi
// template <typename T, typename U>
//     requires(numeric_type<T> && numeric_type<U>)
// inline constexpr std::common_type_t<T, U> angle(Vec3d<T> const& v1, Vec3d<U>
// const& v2)
// {
//     using ctype = std::common_type_t<T, U>;
//     using std::numbers::pi;

// ctype nrm_prod = nrm(v1) * nrm(v2);
// hd::ga::detail::check_nonzero(nrm_prod, "angle: operand");
// #endif

// auto cos_angle = std::clamp(ctype(dot(v1, v2)) / nrm_prod, ctype(-1.0), ctype(1.0));
// auto sin_angle = std::clamp(ctype(nrm(wdg(v1, v2))) / nrm_prod, ctype(-1.0),
// ctype(1.0));
//     // wdg() does contain magnitude, but no unique value of orientation
//     // so we chose one arbitrarily => but would deliver only pos. angles!

//     fmt::println("   c = {: .4f}, s = {: .4f}, wdg = {: .4f}, nrm_wdg = {: .4f}",
//                  cos_angle, sin_angle, wdg(v1, v2), nrm(wdg(v1, v2)));

//     if (cos_angle >= 0.0) {
//         // quadrant I or IV
//         return std::asin(sin_angle);
//     }
//     else if (cos_angle < 0.0 && sin_angle >= 0.0) {
//         // quadrant II
//         return pi - std::asin(sin_angle);
//     }
//     else {
//         // cos_angle < 0.0 && sin_angle < 0.0)
//         // quadrant III
//         return -pi - std::asin(sin_angle);
//     }
// }

// return the angle between two bivectors
// range of angle: 0 <= angle <= pi
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
inline std::common_type_t<T, U> angle(BiVec3d<T> const& v1, BiVec3d<U> const& v2)
{
    using ctype = std::common_type_t<T, U>;
    ctype nrm_prod = nrm(v1) * nrm(v2);
    hd::ga::detail::check_nonzero(nrm_prod, "angle: operand");
    // the commutator's magnitude is the sine, dot() the cosine, both times nrm_prod:
    // atan2 is accurate at every angle (see angle(Vec3d, Vec3d))
    return std::atan2(ctype(nrm(cmt(v1, v2))), ctype(dot(v1, v2)));
}


// return the signed angle between a vector and a bivector, i.e. a line and a plane
// range of angle: -pi/2 <= angle <= pi/2
//
//     angle = pi/2 - angle(v, n),    n = cmpl(B) the plane's normal (e12 -> e3)
//
// 0 means v lies in (or parallel to) the plane; positive means v points into the
// half-space n points into (+pi/2 along n), negative into the other one (-pi/2
// against n). Reversing v or B flips the sign; the magnitude is the unsigned
// line-plane angle. Same value in both argument orders.
//
// cosine: the projection's magnitude |v << B| (a magnitude only -- the plane holds no
// preferred direction to compare the projection against); sine: wdg(v, B), whose sign
// is the side. atan2 needs no normalization and stays accurate near 0 and +-pi/2.
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
inline std::common_type_t<T, U> angle(Vec3d<T> const& v, BiVec3d<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    ctype nrm_prod = nrm(v) * nrm(B);
    hd::ga::detail::check_nonzero(nrm_prod, "angle: operand");
    return std::atan2(ctype(wdg(v, B)), ctype(nrm((v << B))));
}

// return the signed angle between a bivector and a vector, i.e. a plane and a line
// range of angle: -pi/2 <= angle <= pi/2 (see angle(Vec3d, BiVec3d): same value)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
inline std::common_type_t<T, U> angle(BiVec3d<T> const& B, Vec3d<U> const& v)
{
    using ctype = std::common_type_t<T, U>;
    ctype nrm_prod = nrm(B) * nrm(v);
    hd::ga::detail::check_nonzero(nrm_prod, "angle: operand");
    return std::atan2(ctype(wdg(B, v)), ctype(nrm((B >> v))));
}


////////////////////////////////////////////////////////////////////////////////
// 3d exponential function w.r.t. the geometric product
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
constexpr MVec3d_E<T> exp(BiVec3d<T> const& B)
{
    // exp(B) = cos(phi) + sin(phi) B/nrm(B) = cos(phi) + sin(phi) B_hat
    // with
    // B = phi * B_hat, where B_hat = B/B_nrm and B_hat^2 = -1
    // (B_hat is the bivector representing a plane, a 2D subspace of 3D space)
    //
    // ATTENTION: B = -phi * B_hat = phi * (-B_hat) are equivalent and indistinguishable
    //
    // SMALL ANGLES: exp(B) = cos(phi) + sinc(phi) B, sinc(phi) = sin(phi) / phi. Below
    // phi = 5 eps (eps the machine epsilon) B_hat = B / phi would divide by a vanishing
    // norm (whose square underflows in float below about 1e-19), so the Taylor series
    // take over there, cut after their constant terms:
    //
    //     cos(phi) = 1 - phi^2/2 + ...,     sinc(phi) = 1 - phi^2/6 + ...
    //
    // The first omitted term, phi^2/2, stays below eps/4 -- half the spacing of the
    // numbers just below 1 -- while phi < sqrt(eps/2): 1.1e-8 in double, 2.4e-4 in
    // float. 5 eps (1.1e-15 and 6.0e-7) lies far inside, so there exp(B) == 1 + B to
    // rounding; the switch stays where the closed form always stopped, and no result
    // above it changes. exp(0) is exactly the identity. Until 2026-12-23 this branch
    // returned the identity and dropped B: in a float build a rotation below 6e-7 rad,
    // a gyroscope step, was lost entirely.

    T const B_nrm = nrm(B);
    if (B_nrm <= detail::safe_epsilon<T>()) {
        if (B.x == T(0.0) && B.y == T(0.0) && B.z == T(0.0)) {
            return MVec3d_E<T>(Scalar3d<T>(1.0), BiVec3d<T>{}); // the identity
        }
        return MVec3d_E<T>(Scalar3d<T>(1.0), B); // the series: 1 + B
    }
    auto B_hat{B / B_nrm};

    auto phi = B_nrm;
    return MVec3d_E<T>(Scalar3d<T>(std::cos(phi)), B_hat * std::sin(phi));
}


////////////////////////////////////////////////////////////////////////////////
// 3d exponential function of a PSEUDOSCALAR argument
////////////////////////////////////////////////////////////////////////////////
//
// In 3d the pseudoscalar is CENTRAL -- it commutes with every multivector -- and
// squares to -1, so scalars and pseudoscalars together span a subalgebra
// isomorphic to the complex numbers. Hence
//
//     exp(alpha*I_3d) = cos(alpha) + I_3d sin(alpha)
//
// behaves exactly like a complex phase factor.
//
// This is NOT a rotor. Because I_3d commutes, the sandwich R X rev(R) leaves
// every object unchanged; what the factor does is act by LEFT multiplication,
// mixing grades in dual pairs (vector <-> bivector, scalar <-> pseudoscalar).
// That is why it shows up as a symmetry of field equations rather than as a
// motion. Use rotate() for motions and plain multiplication for this.
//
// The result spans grades 0 and 3, for which 3d has no dedicated composite type
// (MVec3d_E is scalar + bivector, MVec3d_U is vector + pseudoscalar), so the
// return type is the full MVec3d.
//
// 2d has the analogous exp(PScalar2d) -- there the pseudoscalar IS the bivector,
// so the result is a rotor and lands in MVec2d_E. The other algebras have no
// counterpart: sta4ds' pseudoscalar anticommutes with odd grades (so it is not
// central), and the pga pseudoscalars are degenerate.
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
constexpr MVec3d<T> exp(PScalar3d<T> ps)
{
    // I_3d is a UNIT pseudoscalar, so the coefficient is the angle itself
    T const alpha = T(ps);
    return MVec3d<T>(Scalar3d<T>(std::cos(alpha)), Vec3d<T>{}, BiVec3d<T>{},
                     PScalar3d<T>(std::sin(alpha)));
}


////////////////////////////////////////////////////////////////////////////////
// 3d exp / cos / sin of a GENERAL multivector (closed form, no series)
////////////////////////////////////////////////////////////////////////////////
//
// In 3d the scalar and the pseudoscalar span the CENTRE of the algebra (I_3d
// commutes with everything and squares to -1), so span{1, I_3d} behaves exactly
// as the complex numbers. That lets a general multivector split as
//
//     Z = z + W ,   z = gr0(Z) + gr3(Z)  (central, "complex"),  W = gr1(Z) + gr2(Z)
//
// with z commuting with W. The remaining part squares back INTO the centre,
//
//     W^2 = (|v|^2 - |B|^2) + 2 (v ^ B)          [v = gr1(Z), B = gr2(Z)]
//
// -- the two invariants of the vector/bivector pair -- so with r = sqrt(W^2)
// taken in the centre the series close into the generalised Euler formulas
//
//     exp(W) = cosh(r) + W sinh(r)/r ,   cos(W) = cos(r) ,   sin(W) = W sin(r)/r
//
// and the addition theorems apply because z and W commute:
//
//     exp(Z) = exp(z) exp(W)
//     cos(Z) = cos(z) cos(W) - sin(z) sin(W)
//     sin(Z) = sin(z) cos(W) + cos(z) sin(W)
//
// with cos(W) = cos(r), sin(W) = W sin(r)/r. All of z, r and the scalar factors
// are complex numbers in span{1, I_3d}; sinh(r)/r and sin(r)/r are continued to
// r = 0 by their limit 1, which is also the exact answer for a null W (W^2 = 0),
// where the series terminate after the linear term.
//
// The whole construction rests on the pseudoscalar being CENTRAL, which holds
// only in odd dimensions -- see the "Central element" entry in the glossary. It
// therefore has a counterpart in ega2d (centre = the scalars, so r is real and
// the branch is chosen by the sign of W^2) but none in sta4ds, where W^2 is not
// central and the series do not close.
////////////////////////////////////////////////////////////////////////////////


template <typename T>
    requires(numeric_type<T>)
inline MVec3d<T> exp(MVec3d<T> const& Z)
{
    auto const p = detail::ega3d_split(Z);
    auto const cw = detail::ega3d_central(std::cosh(p.r));
    auto const sw = detail::ega3d_central(detail::ega3d_sinc(std::sinh(p.r), p.r));
    return detail::ega3d_central(std::exp(p.z)) * (cw + p.W * sw);
}

template <typename T>
    requires(numeric_type<T>)
inline MVec3d<T> cos(MVec3d<T> const& Z)
{
    auto const p = detail::ega3d_split(Z);
    auto const cw = detail::ega3d_central(std::cos(p.r));
    auto const sw = detail::ega3d_central(detail::ega3d_sinc(std::sin(p.r), p.r));
    return detail::ega3d_central(std::cos(p.z)) * cw -
           detail::ega3d_central(std::sin(p.z)) * (p.W * sw);
}

template <typename T>
    requires(numeric_type<T>)
inline MVec3d<T> sin(MVec3d<T> const& Z)
{
    auto const p = detail::ega3d_split(Z);
    auto const cw = detail::ega3d_central(std::cos(p.r));
    auto const sw = detail::ega3d_central(detail::ega3d_sinc(std::sin(p.r), p.r));
    return detail::ega3d_central(std::sin(p.z)) * cw +
           detail::ega3d_central(std::cos(p.z)) * (p.W * sw);
}


////////////////////////////////////////////////////////////////////////////////
// 3d logarithm w.r.t. the geometric product -- the inverse of exp()
//
// The contract is the library's (stated at ega2d's log): log() is the exact inverse of
// exp() on BOTH sheets, exp(log(R)) == R, wherever R determines its generator; R and -R
// read a full turn apart.
//
// R = cos(phi) + sin(phi) B_hat (the quaternion form), with B = phi * B_hat. Recover
// phi = atan2(nrm(gr2 R), gr0 R) in [0, pi] and B = (phi / sin(phi)) gr2(R), since
// nrm(gr2 R) = |sin(phi)|.
//
// NEAR THE IDENTITY phi / s = atan(x) / (x c), with s = nrm(gr2 R), c = gr0(R) and
// x = s / c (scale-invariant, as atan2 is), and the Taylor series atan(x) / x =
// 1 - x^2/3 + ... cut after its constant term gives B = gr2(R) / c. The first omitted
// term, x^2/3, stays below eps/4 (eps the machine epsilon) while x^2 < 3 eps / 4, i.e.
// x < 1.3e-8 in double and 3.0e-4 in float. The series is used where s <= 5 eps, where
// the closed form always stopped (so no result above it changes), and only where x is
// that small: a rotor of tiny norm with a large angle still reads through atan2. A zero
// bivector part reads as the zero generator. Until 2026-12-23 every s <= 5 eps read as
// the zero generator, which lost a rotation below 6.0e-7 rad in float (1.1e-15 in
// double) on the way back, as exp() lost it on the way out.
//
// THE FAR ROOT, R = -1, a full turn: every plane gives exp(pi B_hat) = -1, so R does not
// determine B_hat. There, and within 64 eps of it (R's scalar part <= -1 + 64 eps of its
// norm, a full angle within ~7.5e-7 rad of a full turn), -R -- the same rotation -- is
// read instead: log(-1) == 0. The band is the pga and cga logarithms' (since 2026-10-28):
// near the root the plane comes from a bivector part of the order of its own rounding.
// Until 2026-12-22 the band here was nrm(gr2 R) <= 5 eps, a different width from every
// other algebra.
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3d<T> log(MVec3d_E<T> const& R)
{
    // the far root band; c0 < 0 keeps the zero rotor out of it (it has no rotation)
    bool const far_root = R.c0 < T(0.0) && R.c0 <= (T(-1.0) + T(64.0) * eps) * nrm(R);
    MVec3d_E<T> const Rn = far_root ? MVec3d_E<T>(-R) : R;
    BiVec3d<T> const Bv = gr2(Rn);
    T const s = nrm(Bv); // = |sin(phi)|
    if (Bv.x == T(0.0) && Bv.y == T(0.0) && Bv.z == T(0.0)) {
        return BiVec3d<T>{}; // no rotation (the far root was read as -R above)
    }
    T const c = Rn.c0; // = cos(phi)
    if (s <= detail::safe_epsilon<T>() && c > T(0.0) &&
        s * s <= T(0.75) * std::numeric_limits<T>::epsilon() * c * c) {
        return (T(1.0) / c) * Bv; // near the identity: the series (see above)
    }
    T const phi = std::atan2(s, c);
    return (phi / s) * Bv;
}

// The generator of the ROTATION's shortest representative: log() of the one of +-R whose
// scalar part is not negative, a rotation by at most a half turn (pga3dp's
// rlog_shortest() for rotors).
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3d<T> log_shortest(MVec3d_E<T> const& R)
{
    return log(R.c0 >= T(0.0) ? R : MVec3d_E<T>(-R));
}


////////////////////////////////////////////////////////////////////////////////
// sqrt(rotor) w.r.t. the geometric product: sqrt(R) = exp(0.5 * log(R)), the rotor with
// half of R's angle, so sqrt(R) * sqrt(R) == R on both sheets -- except at the far root,
// where log() reads -R and sqrt(-1) == 1 (the square root of the same rotation).
//
// It is the square root of the ROTOR: a non-unit R is read as the rotation it describes
// (log() is scale-invariant) and the result is a unit rotor. Until 2026-12-22 it was
// normalize(1 + R), the same root away from -1, with the far root detected by an exact
// float compare: a rotor -1 up to rounding went through the normalization of a vanishing
// argument and returned a rotation that is not a square root.
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
constexpr MVec3d_E<T> sqrt(MVec3d_E<T> const& R)
{
    return exp(T(0.5) * log(R));
}


////////////////////////////////////////////////////////////////////////////////
// 3d rotation operations
////////////////////////////////////////////////////////////////////////////////

//////////////////////////////////////////////////////////////////////////////////////////
// exponential function with bivector as argument for setup of quaternions
// as geometric multivector with a scalar and a bivector part
// MVec3d_E<T> M = c0 + (c1 e2^e3 + c2 e3^e1 + c3 e1^e2)
//
// quaternion: q = a + b I with I being the bivector in brackets above
//             representing a plane in the algebra G^3
//
//             a rotation in 3D is represented by the plane and the
//             size of the rotation, the later is given by the angle
//             theta, which is the magnitude of the bivector
//
// Inputs:
//         - an arbitray bivector representing the oriented plane of rotation
//           (does not need to be normalized)
//         - a rotation angle
// Output:
//         - a rotor representing the rotation
//
// HINT:     For a rotation around an axis n (n = normalize(Vec3d<T>)) use the plane
//           perpendicular to it, its dual: B = dual(n)
//////////////////////////////////////////////////////////////////////////////////////////
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec3d_E<std::common_type_t<T, U>> exp(BiVec3d<T> const& B, U theta)
{
    using ctype = std::common_type_t<T, U>;
    // A ZERO angle, and a zero bivector, which names no plane, give the identity. cos and
    // sin need no branch for a small angle (sin(theta) is theta to rounding), and a small
    // B names a plane as well as a large one: below 5 eps it is scaled to a largest
    // component of 1 before it is normalized, since the square in its norm underflows
    // (in float below about 1e-19). Until 2026-12-23 both a |theta| and a |B| up to 5 eps
    // (6.0e-7 in float) returned the identity: a small step was lost, and so was any
    // rotation in a plane given by a small bivector.
    if (theta == U(0.0) || (B.x == T(0.0) && B.y == T(0.0) && B.z == T(0.0))) {
        return MVec3d_E<ctype>(Scalar3d<ctype>(1.0), BiVec3d<ctype>{}); // the identity
    }
    BiVec3d<T> const B_hat =
        (nrm(B) > detail::safe_epsilon<T>())
            ? normalize(B)
            : normalize(
                  (T(1.0) / std::max({std::abs(B.x), std::abs(B.y), std::abs(B.z)})) * B);

    // B must be normalized or otherwise it will not only be scaled with angle theta
    return MVec3d_E<ctype>(Scalar3d<ctype>(std::cos(theta)), B_hat * std::sin(theta));
}

//////////////////////////////////////////////////////////////////////////////////////////
// Inputs:
//       1.) an arbitray bivector representing the oriented plane of rotation
//           (does not need to be normalized, defines what is a posive rotation angle)
//       2.) a rotation angle in that plane
// Output:
//           a rotor representing the requested rotation,
//           for applying the sandwich product as in rotate(v,rotor)
//
//////////////////////////////////////////////////////////////////////////////////////////
//
// for a rotation about an axis n (n = normalized vector) choose the plane
// perpendicular to it, its dual (the metric identification of a direction with the
// plane it is normal to, written with dual(), not as a product with I_3d):
//
// => choose: B = dual(n)
//
//////////////////////////////////////////////////////////////////////////////////////////
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec3d_E<std::common_type_t<T, U>> get_rotor(BiVec3d<T> const& B, U theta)
{
    // attention: Bivector B which describes the plane of rotation is normalized
    //            to avoid unexpected surprises
    using ctype = std::common_type_t<T, U>;
    ctype half_angle = -0.5 * theta;
    return MVec3d_E<ctype>(Scalar3d<ctype>(std::cos(half_angle)),
                           normalize(B) * std::sin(half_angle));
}

//////////////////////////////////////////////////////////////////////////////////////////
// Euler angles of a rotor
//////////////////////////////////////////////////////////////////////////////////////////
//
// Three angles about fixed axes, read off the rotor's four components, in two orders:
//
//     ZYZ, proper Euler angles:     R = R_z(alpha) R_y(beta) R_z(gamma)
//     ZYX, yaw, pitch and roll:     R = R_z(yaw) R_y(pitch) R_x(roll)
//
// with R_x(t) = get_rotor(e23_3d, t), R_y(t) = get_rotor(e31_3d, t) and
// R_z(t) = get_rotor(e12_3d, t), the right-handed rotations by t about e1, e2, e3; the
// rightmost factor acts first.
//
// The angles rebuild the ROTOR, not merely its rotation. R and -R turn every vector
// alike but are different rotors, and rotor_from_euler_*() returns the one it was
// given, sign included. Hence the outer angles lie in (-2 pi, 2 pi]; for the rotation
// alone, reduce them modulo 2 pi. The middle angle lies in [0, pi] (beta) or
// [-pi/2, pi/2] (pitch). At a gimbal lock -- beta = 0 or pi, pitch = +-pi/2 -- only a
// combination of the outer angles is defined: ZYZ then returns alpha = gamma (beta = 0)
// or alpha = -gamma (beta = pi), ZYX a roll of 0.
//
// The rotor is normalized first; the zero rotor is refused (the division guard).
//
// ZYZ: multiplied out, R_z(alpha) R_y(beta) R_z(gamma) has the components
//
//     scalar = cos(beta/2) cos(s)        e12 = -cos(beta/2) sin(s)
//     e23    = sin(beta/2) sin(d)        e31 = -sin(beta/2) cos(d)
//
// with s = (alpha + gamma)/2 and d = (alpha - gamma)/2, so the angles are three atan2 of
// the components. With beta in [0, pi] both half-angle factors are non-negative, and the
// atan2 return s and d themselves, not s + pi. At beta = 0 the factor sin(beta/2)
// vanishes and d is set to 0; at beta = pi the factor cos(beta/2) vanishes and s is.
//
// ZYX: the classical read-off of the components, with the pitch from atan2 against the
// cosine assembled from two components (accurate up to the lock, where asin is not);
// within sqrt(eps) of the lock the roll is set to 0 and the yaw read from the scalar
// and e12 parts. The sign of the rebuilt rotor is then checked and, where it differs,
// the yaw moved by 2 pi.
//////////////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
inline std::array<T, 3> euler_zyz(MVec3d_E<T> const& R)
{
    T const n2 = R.c0 * R.c0 + R.c1 * R.c1 + R.c2 * R.c2 + R.c3 * R.c3;
    detail::check_nonzero(n2, "the rotor (euler_zyz)");
    T const f = T(1.0) / std::sqrt(n2);
    T const c0 = R.c0 * f, c1 = R.c1 * f, c2 = R.c2 * f, c3 = R.c3 * f;
    T const cb = std::hypot(c0, c3); // cos(beta/2)
    T const sb = std::hypot(c1, c2); // sin(beta/2)
    T const s = (cb > T(0.0)) ? std::atan2(-c3, c0) : T(0.0);
    T const d = (sb > T(0.0)) ? std::atan2(c1, -c2) : T(0.0);
    return {s + d, T(2.0) * std::atan2(sb, cb), s - d};
}

template <typename T>
    requires(numeric_type<T>)
inline MVec3d_E<T> rotor_from_euler_zyz(T alpha, T beta, T gamma)
{
    return get_rotor(BiVec3d<T>{0.0, 0.0, 1.0}, alpha) *
           get_rotor(BiVec3d<T>{0.0, 1.0, 0.0}, beta) *
           get_rotor(BiVec3d<T>{0.0, 0.0, 1.0}, gamma);
}

template <typename T>
    requires(numeric_type<T>)
inline MVec3d_E<T> rotor_from_euler_zyx(T yaw, T pitch, T roll)
{
    return get_rotor(BiVec3d<T>{0.0, 0.0, 1.0}, yaw) *
           get_rotor(BiVec3d<T>{0.0, 1.0, 0.0}, pitch) *
           get_rotor(BiVec3d<T>{1.0, 0.0, 0.0}, roll);
}

template <typename T>
    requires(numeric_type<T>)
inline std::array<T, 3> euler_zyx(MVec3d_E<T> const& R)
{
    T const n2 = R.c0 * R.c0 + R.c1 * R.c1 + R.c2 * R.c2 + R.c3 * R.c3;
    detail::check_nonzero(n2, "the rotor (euler_zyx)");
    T const f = T(1.0) / std::sqrt(n2);
    // the quaternion components (w, x, y, z) of the unit rotor w - (x e23 + y e31 + z
    // e12)
    T const w = R.c0 * f, x = -R.c1 * f, y = -R.c2 * f, z = -R.c3 * f;
    T const sp = T(2.0) * (w * y - z * x);          // sin(pitch)
    T const cy = T(1.0) - T(2.0) * (y * y + z * z); // cos(pitch) cos(yaw)
    T const sy = T(2.0) * (w * z + x * y);          // cos(pitch) sin(yaw)
    T const cp = std::hypot(cy, sy);                // cos(pitch) >= 0
    T yaw{}, roll{};
    T const pitch = std::atan2(sp, cp);
    if (cp > std::sqrt(std::numeric_limits<T>::epsilon())) {
        yaw = std::atan2(sy, cy);
        roll = std::atan2(T(2.0) * (w * x + y * z), T(1.0) - T(2.0) * (x * x + y * y));
    }
    else {
        // at the lock R = R_z(yaw) R_y(+-pi/2): scalar = cos(yaw/2)/√2, e12 =
        // -sin(yaw/2)/√2
        yaw = T(2.0) * std::atan2(z, w);
    }
    // the rebuilt rotor is R or -R; R_z(yaw + 2 pi) = -R_z(yaw) restores the sign
    MVec3d_E<T> const back = rotor_from_euler_zyx(yaw, pitch, roll);
    T const same = back.c0 * w - back.c1 * x - back.c2 * y - back.c3 * z;
    using std::numbers::pi;
    if (same < T(0.0)) yaw += (yaw > T(0.0)) ? T(-2.0) * pi : T(2.0) * pi;
    return {yaw, pitch, roll};
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3d<std::common_type_t<T, U>> rotate(Vec3d<T> const& v,
                                                 MVec3d_E<U> const& rotor)
{
    // rotate one vector
    using ctype = std::common_type_t<T, U>;

    // MVec3d_E<ctype> rr = rev(rotor);
    // MVec3d_U<ctype> tmp = rotor * v;
    // MVec3d_U<ctype> res = tmp * rr;

    // trivector part of res is 0 due to symmetric product  rotor * v * rev(rotor)
    //
    // optimization potential for sandwich product by replacing the second product
    // with a specific operation that skips the calculation of the pseudoscalar part
    // which will be zero anyway
    // (typically done automatically with a good optimizer in -O3)
    return Vec3d<ctype>(gr1(rotor * v * rev(rotor)));
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3d<std::common_type_t<T, U>> rotate_opt(Vec3d<T> const& v,
                                                     MVec3d_E<U> const& R)
{
    // rotate one vector with rotor R (optimized)
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (ega3d sandwich product)
    ctype const h0 = R.c0 * R.c0;
    ctype const h1 = R.c1 * R.c1;
    ctype const h2 = R.c2 * R.c2;
    ctype const h3 = R.c3 * R.c3;
    ctype const h4 = R.c0 * R.c3;
    ctype const h5 = R.c1 * R.c2;
    ctype const h6 = R.c0 * R.c2;
    ctype const h7 = R.c1 * R.c3;
    ctype const h8 = R.c0 * R.c1;
    ctype const h9 = R.c2 * R.c3;

    ctype const k11 = h0 + h1 - h2 - h3;
    ctype const k12 = 2.0 * (h4 + h5);
    ctype const k13 = 2.0 * (-h6 + h7);
    ctype const k21 = 2.0 * (-h4 + h5);
    ctype const k22 = h0 - h1 + h2 - h3;
    ctype const k23 = 2.0 * (h8 + h9);
    ctype const k31 = 2.0 * (h6 + h7);
    ctype const k32 = 2.0 * (-h8 + h9);
    ctype const k33 = h0 - h1 - h2 + h3;

    return Vec3d<ctype>(k11 * v.x + k12 * v.y + k13 * v.z,
                        k21 * v.x + k22 * v.y + k23 * v.z,
                        k31 * v.x + k32 * v.y + k33 * v.z);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<Vec3d<std::common_type_t<T, U>>>
rotate_opt(std::vector<Vec3d<T>> const& vec, MVec3d_E<U> const& R)
{
    // rotate one vector with rotor R (optimized)
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (ega3d sandwich product)
    ctype const h0 = R.c0 * R.c0;
    ctype const h1 = R.c1 * R.c1;
    ctype const h2 = R.c2 * R.c2;
    ctype const h3 = R.c3 * R.c3;
    ctype const h4 = R.c0 * R.c3;
    ctype const h5 = R.c1 * R.c2;
    ctype const h6 = R.c0 * R.c2;
    ctype const h7 = R.c1 * R.c3;
    ctype const h8 = R.c0 * R.c1;
    ctype const h9 = R.c2 * R.c3;

    ctype const k11 = h0 + h1 - h2 - h3;
    ctype const k12 = 2.0 * (h4 + h5);
    ctype const k13 = 2.0 * (-h6 + h7);
    ctype const k21 = 2.0 * (-h4 + h5);
    ctype const k22 = h0 - h1 + h2 - h3;
    ctype const k23 = 2.0 * (h8 + h9);
    ctype const k31 = 2.0 * (h6 + h7);
    ctype const k32 = 2.0 * (-h8 + h9);
    ctype const k33 = h0 - h1 - h2 + h3;

    std::vector<Vec3d<ctype>> result(vec.size());

    for (size_t i = 0; i < vec.size(); ++i) {
        auto const& v = vec[i];
        result[i] = Vec3d<ctype>(k11 * v.x + k12 * v.y + k13 * v.z,
                                 k21 * v.x + k22 * v.y + k23 * v.z,
                                 k31 * v.x + k32 * v.y + k33 * v.z);
    }
    return result;
}


template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec3d<std::common_type_t<T, U>> rotate(BiVec3d<T> const& B,
                                                   MVec3d_E<U> const& rotor)
{
    using ctype = std::common_type_t<T, U>;

    // scalar part of res is 0 due to symmetric product  rotor * v * rev(rotor)
    //
    // optimization potential for sandwich product by replacing the second product
    // with a specific operation that skips the calculation of the scalar part
    // which will be zero anyway

    return BiVec3d<ctype>(gr2(rotor * B * rev(rotor)));
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec3d<std::common_type_t<T, U>> rotate_opt(BiVec3d<T> const& B,
                                                       MVec3d_E<U> const& R)
{
    // rotate one bivector B with rotor R (optimized)
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (ega3d sandwich product)
    // coefficients kij are identical to coefficients used for vector transformation
    ctype const h0 = R.c0 * R.c0;
    ctype const h1 = R.c1 * R.c1;
    ctype const h2 = R.c2 * R.c2;
    ctype const h3 = R.c3 * R.c3;
    ctype const h4 = R.c0 * R.c3;
    ctype const h5 = R.c1 * R.c2;
    ctype const h6 = R.c0 * R.c2;
    ctype const h7 = R.c1 * R.c3;
    ctype const h8 = R.c0 * R.c1;
    ctype const h9 = R.c2 * R.c3;

    ctype const k11 = h0 + h1 - h2 - h3;
    ctype const k12 = 2.0 * (h4 + h5);
    ctype const k13 = 2.0 * (-h6 + h7);
    ctype const k21 = 2.0 * (-h4 + h5);
    ctype const k22 = h0 - h1 + h2 - h3;
    ctype const k23 = 2.0 * (h8 + h9);
    ctype const k31 = 2.0 * (h6 + h7);
    ctype const k32 = 2.0 * (-h8 + h9);
    ctype const k33 = h0 - h1 - h2 + h3;

    return BiVec3d<ctype>(k11 * B.x + k12 * B.y + k13 * B.z,
                          k21 * B.x + k22 * B.y + k23 * B.z,
                          k31 * B.x + k32 * B.y + k33 * B.z);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<BiVec3d<std::common_type_t<T, U>>>
rotate_opt(std::vector<BiVec3d<T>> const& bvec, MVec3d_E<U> const& R)
{
    // rotate many bivectors bivec(B) with rotor R (optimized)
    using ctype = std::common_type_t<T, U>;

    // coefficients calculated with ga_prdxpr (ega3d sandwich product)
    // coefficients kij are identical to coefficients used for vector transformation
    ctype const h0 = R.c0 * R.c0;
    ctype const h1 = R.c1 * R.c1;
    ctype const h2 = R.c2 * R.c2;
    ctype const h3 = R.c3 * R.c3;
    ctype const h4 = R.c0 * R.c3;
    ctype const h5 = R.c1 * R.c2;
    ctype const h6 = R.c0 * R.c2;
    ctype const h7 = R.c1 * R.c3;
    ctype const h8 = R.c0 * R.c1;
    ctype const h9 = R.c2 * R.c3;

    ctype const k11 = h0 + h1 - h2 - h3;
    ctype const k12 = 2.0 * (h4 + h5);
    ctype const k13 = 2.0 * (-h6 + h7);
    ctype const k21 = 2.0 * (-h4 + h5);
    ctype const k22 = h0 - h1 + h2 - h3;
    ctype const k23 = 2.0 * (h8 + h9);
    ctype const k31 = 2.0 * (h6 + h7);
    ctype const k32 = 2.0 * (-h8 + h9);
    ctype const k33 = h0 - h1 - h2 + h3;

    std::vector<BiVec3d<ctype>> result(bvec.size());

    for (size_t i = 0; i < bvec.size(); ++i) {
        auto const& B = bvec[i];
        result[i] = BiVec3d<ctype>(k11 * B.x + k12 * B.y + k13 * B.z,
                                   k21 * B.x + k22 * B.y + k23 * B.z,
                                   k31 * B.x + k32 * B.y + k33 * B.z);
    }
    return result;
}


template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec3d<std::common_type_t<T, U>> rotate(MVec3d<T> const& M,
                                                  MVec3d_E<U> const& rotor)
{
    // rotate one multivector M with rotor R
    // (only rotates the vector and bivector components of the 3d multivector)
    using ctype = std::common_type_t<T, U>;
    return MVec3d<ctype>(rotor * M * rev(rotor));
}


////////////////////////////////////////////////////////////////////////////////
// orthogonal projection
//
//     ortho_proj3d(a, b) = rwdg(b, r_expand(a, b)) / nrm_sq(b)
//
// (a projected orthogonally onto b: the part of a that lies in b)
// REQUIRES: gr(a) < gr(b), or it does not compile
//
// The same construction as ortho_proj2dp / ortho_proj3dp in PGA, with the metric dual in
// place of the weight dual and nrm_sq in place of weight_nrm_sq -- a non-degenerate
// metric needs no split into bulk and weight. It carries no grade-dependent sign,
// because none of wedge, antiwedge and dual carries a reversion; the note at the
// projections in ga_sta4ds_ops.hpp spells that out against the classical alternative.
////////////////////////////////////////////////////////////////////////////////

template <typename arg1, typename arg2> decltype(auto) ortho_proj3d(arg1&& a, arg2&& b)
{
    // the expression is quadratic in b: remove b's scale, keep a's (a projection is
    // linear in what is projected)
    auto const nsq = nrm_sq(b);
    detail::check_nonzero(nsq, "ortho_proj3d target");
    return rwdg(b, r_expand(std::forward<arg1>(a), b)) / nsq;
}


////////////////////////////////////////////////////////////////////////////////
// Vec3d<T> and BiVec3d<T> projections, rejections and reflections
////////////////////////////////////////////////////////////////////////////////

// projection of a vector v1 onto vector v2 (equal grades: a multiple of the target)
// v_parallel = dot(v1, v2) / nrm_sq(v2) * v2
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3d<std::common_type_t<T, U>> project_onto(Vec3d<T> const& v1,
                                                       Vec3d<U> const& v2)
{
    using ctype = std::common_type_t<T, U>;
    ctype const nsq = ctype(nrm_sq(v2));
    detail::check_nonzero(nsq, "project_onto(Vec3d, Vec3d) target");
    return Vec3d<ctype>(ctype(dot(v1, v2)) / nsq * v2);
}

// rejection of vector v1 from a vector v2
// v_perp = gr1(wdg(v1,v2) * inv(v2))
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3d<std::common_type_t<T, U>> reject_from(Vec3d<T> const& v1,
                                                      Vec3d<U> const& v2)
{
    using ctype = std::common_type_t<T, U>;
    return Vec3d<ctype>(v1 - project_onto(v1, v2));

    // works, but is more effort compared to solution via projection and vector difference
    // return Vec3d<ctype>(gr1(wdg(v1, v2) * inv(v2)));
}

// projection of a vector v onto a bivector B
// v_parallel = rwdg(B, wdg(v, dual(B))) / nrm_sq(B)
//
// The projective form: no reversion in wedge, antiwedge or dual, hence no grade-dependent
// sign, and it computes only the grade it returns. See the note at the projections in
// ga_sta4ds_ops.hpp for the classical alternative and the sign it carries.
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3d<std::common_type_t<T, U>> project_onto(Vec3d<T> const& v,
                                                       BiVec3d<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    return Vec3d<ctype>(ortho_proj3d(v, B));
}

// rejection of vector v1 from a bivector v2
// u_perp = gr1(wdg(v1,v2) * inv(v2))
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3d<std::common_type_t<T, U>> reject_from(Vec3d<T> const& v,
                                                      BiVec3d<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    return Vec3d<ctype>(v - project_onto(v, B));

    // works, but is more effort compared to solution via projection and vector difference
    // return gr1(wdg(v, B) * inv(B));
}

// projection of a bivector A onto a bivector B (both modelling planes)
// A_parallel = dot(A, B) / nrm_sq(B) * B
//
// Equal grades, so the general blade formula collapses onto the same shape as the
// vector-onto-vector case: the part of A lying in B can only be a multiple of B. In 3d
// it is the projection of A's normal onto B's normal.
//
// The target enters as B / nrm_sq(B) and NOT as inv(B) = rev(B) / nrm_sq(B). Written
// with inv(B) the projection of B onto itself comes back as -B, because this library's
// dot folds in the source's reversion, dot(A, B) = <rev(A) B>, and at grade 2 that is a
// sign; the negated result still satisfies containment and both scaling contracts, so
// only idempotence catches it. The same spelling serves in a degenerate metric, where
// inv() of a plane does not exist at all.
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec3d<std::common_type_t<T, U>> project_onto(BiVec3d<T> const& A,
                                                         BiVec3d<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    ctype const nsq = ctype(nrm_sq(B));
    detail::check_nonzero(nsq, "project_onto(BiVec3d, BiVec3d) target");
    return BiVec3d<ctype>(ctype(dot(A, B)) / nsq * B);
}

// rejection of a bivector A from a bivector B (both modelling planes)
// A_perp = A - project_onto(A, B)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec3d<std::common_type_t<T, U>> reject_from(BiVec3d<T> const& A,
                                                        BiVec3d<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    return BiVec3d<ctype>(A - project_onto(A, B));
}

////////////////////////////////////////////////////////////////////////////////
// reflections
////////////////////////////////////////////////////////////////////////////////
// Macdonald p. 129:
//
// Reflect a j-blade u in the k-dimensional subspace B is the blade
//
//   u_reflected = (-1)^[j*(k+1)]*B*u*inv(B)
//
////////////////////////////////////////////////////////////////////////////////

// reflect a vector v on a hyperplane B orthogonal to vector nB
//
// hyperplane: a n-1 dimensional subspace in a space of dimension n (a plane in 3d space)
// orthogonal to vector nB: the hyperplane B is dual to nB (i.e. a two dimensional
// subspace)
//
// HINT: choose nB = dual(B) (for normalized nB)
//
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3d<std::common_type_t<T, U>> reflect_on(Vec3d<T> const& v,
                                                     Vec3d<U> const& nB)
{
    using ctype = std::common_type_t<T, U>;
    return Vec3d<ctype>(gr1(-nB * v * inv(nB)));
}

// reflect a vector v in an arbitrary bivector B, i.e. a plane
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3d<std::common_type_t<T, U>> reflect_on(Vec3d<T> const& v,
                                                     BiVec3d<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    return Vec3d<ctype>(gr1(-B * v * inv(B)));
}

// reflect a bivector UB in an arbitrary bivector B (both modelling planes)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec3d<std::common_type_t<T, U>> reflect_on(BiVec3d<T> const& UB,
                                                       BiVec3d<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    return BiVec3d<ctype>(gr2(B * UB * inv(B)));
}

// reflect a vector v on another vector b
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3d<std::common_type_t<T, U>> reflect_on_vec(Vec3d<T> const& v,
                                                         Vec3d<U> const& b)
{
    using ctype = std::common_type_t<T, U>;
    return Vec3d<ctype>(gr1(b * v * inv(b)));
}

////////////////////////////////////////////////////////////////////////////////
// Gram-Schmidt-Orthogonalization part 1: 2d plane embedded in 3d space
////////////////////////////////////////////////////////////////////////////////
//
// input:  two linear independent vectors u and v in 3d defining a plane
// output: two orthogonal vectors with the first one being u and the second one a vector
// perpendicular to u in the orientation of v, both forming an orthogonal system
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
std::vector<Vec3d<std::common_type_t<T, U>>> gs_orthogonal(Vec3d<T> const& u,
                                                           Vec3d<U> const& v)
{
    using ctype = std::common_type_t<T, U>;
    std::vector<Vec3d<ctype>> basis;
    basis.push_back(u);
    basis.emplace_back(reject_from(v, u));
    return basis;
}

// input:  two linear independent vectors u and v in 3d defining a plane
// output: two orthonormal vectors with the first one being normalize(u) and
// the second one a normalized vector perpendicular to u in the orientation of v,
// both forming an orthogonal system
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
std::vector<Vec3d<std::common_type_t<T, U>>> gs_orthonormal(Vec3d<T> const& u,
                                                            Vec3d<U> const& v)
{
    using ctype = std::common_type_t<T, U>;
    std::vector<Vec3d<ctype>> basis;
    Vec3d<ctype> u_unitized{normalize(u)};
    basis.push_back(u_unitized);
    basis.emplace_back(normalize(reject_from(v, u_unitized)));
    return basis;
}

////////////////////////////////////////////////////////////////////////////////
// Gram-Schmidt-Orthogonalization part 2: 3d space
////////////////////////////////////////////////////////////////////////////////
//
// input:  three linear independent vectors u, v and w in 3d
// output: three orthogonal vectors with the first one being u and the second and third
// being  perpendicular to u and the plane spanned by u and v respectively.
// All three from an orthogonal system
template <typename U, typename V, typename W>
    requires(numeric_type<U> && numeric_type<V> && numeric_type<W>)
constexpr std::vector<Vec3d<std::common_type_t<U, V, W>>>
gs_orthogonal(Vec3d<U> const& u, Vec3d<V> const& v, Vec3d<W> const& w)
{
    using ctype = std::common_type_t<U, V, W>;
    std::vector<Vec3d<ctype>> basis;
    basis.reserve(3);
    basis.push_back(u);
    basis.emplace_back(reject_from(v, u));
    basis.emplace_back(reject_from(w, wdg(u, v)));
    return basis;
}

// input:  three linear independent vectors u, v and w in 3d
// output: three orthonormal vectors with the first one being normalized u and the second
// and third being normalized and perpendicular to u and the plane spanned by u and v
// respectively. All three from an orthogonal system
template <typename U, typename V, typename W>
    requires(numeric_type<U> && numeric_type<V> && numeric_type<W>)
constexpr std::vector<Vec3d<std::common_type_t<U, V, W>>>
gs_orthonormal(Vec3d<U> const& u, Vec3d<V> const& v, Vec3d<W> const& w)
{
    using ctype = std::common_type_t<U, V, W>;
    std::vector<Vec3d<ctype>> basis;
    basis.reserve(3);
    Vec3d<ctype> u_unitized{normalize(u)};
    basis.push_back(u_unitized);
    basis.emplace_back(normalize(reject_from(v, u_unitized)));
    basis.emplace_back(normalize(reject_from(w, wdg(u, v))));
    return basis;
}

////////////////////////////////////////////////////////////////////////////////
// test congruence (same up to a scalar factor, i.e. representing same subspace)
////////////////////////////////////////////////////////////////////////////////

// For scalars: all non-zero scalars represent the same 0-dimensional subspace
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(Scalar3d<T> a, Scalar3d<U> b, value_t tolerance = eps)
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
bool is_congruent(Vec3d<T> const& a, Vec3d<U> const& b, value_t tolerance = eps_congruent)
{
    return detail::coeffs_congruent<3>({value_t(a.x), value_t(a.y), value_t(a.z)},
                                       {value_t(b.x), value_t(b.y), value_t(b.z)},
                                       tolerance);
}

// For bivectors: use unified A = k*B component-wise approach
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(BiVec3d<T> const& a, BiVec3d<U> const& b,
                  value_t tolerance = eps_congruent)
{
    return detail::coeffs_congruent<3>({value_t(a.x), value_t(a.y), value_t(a.z)},
                                       {value_t(b.x), value_t(b.y), value_t(b.z)},
                                       tolerance);
}

// For pseudoscalars: all non-zero pseudoscalars in 3D represent the same subspace
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(PScalar3d<T> a, PScalar3d<U> b, value_t tolerance = eps)
{
    // Handle zero cases
    if (std::abs(T(a)) < tolerance && std::abs(U(b)) < tolerance) {
        return true; // Both are effectively zero
    }
    if (std::abs(T(a)) < tolerance || std::abs(U(b)) < tolerance) {
        return false; // Only one is zero
    }

    // All non-zero pseudoscalars in 3D are congruent (represent the full 3D space)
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
bool is_close(Scalar3d<T> a, Scalar3d<U> b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<1>({value_t(a)}, {value_t(b)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(Vec3d<T> const& a, Vec3d<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<3>({value_t(a.x), value_t(a.y), value_t(a.z)},
                                   {value_t(b.x), value_t(b.y), value_t(b.z)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(BiVec3d<T> const& a, BiVec3d<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<3>({value_t(a.x), value_t(a.y), value_t(a.z)},
                                   {value_t(b.x), value_t(b.y), value_t(b.z)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(PScalar3d<T> a, PScalar3d<U> b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<1>({value_t(a)}, {value_t(b)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(MVec3d_E<T> const& a, MVec3d_E<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<4>(
        {value_t(a.c0), value_t(a.c1), value_t(a.c2), value_t(a.c3)},
        {value_t(b.c0), value_t(b.c1), value_t(b.c2), value_t(b.c3)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(MVec3d_U<T> const& a, MVec3d_U<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<4>(
        {value_t(a.c0), value_t(a.c1), value_t(a.c2), value_t(a.c3)},
        {value_t(b.c0), value_t(b.c1), value_t(b.c2), value_t(b.c3)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(MVec3d<T> const& a, MVec3d<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<8>(
        {value_t(a.c0), value_t(a.c1), value_t(a.c2), value_t(a.c3), value_t(a.c4),
         value_t(a.c5), value_t(a.c6), value_t(a.c7)},
        {value_t(b.c0), value_t(b.c1), value_t(b.c2), value_t(b.c3), value_t(b.c4),
         value_t(b.c5), value_t(b.c6), value_t(b.c7)},
        rel_tol);
}


////////////////////////////////////////////////////////////////////////////////
// is_same_rotation(): do two rotors describe the same rotation?
////////////////////////////////////////////////////////////////////////////////
//
// NOT the same question as R1 == R2. Rotors DOUBLE-COVER the rotations: the sandwich
//
//     X -> R (x) X (x) rev(R)
//
// is quadratic in R, so R and -R act identically on every object while comparing unequal
// component by component. A rotation by 2*pi returns -1 rather than 1 for exactly this
// reason, and a rotor obtained by a different route (an exp/log round trip, a chain of
// compositions, a sqrt) routinely comes back negated. Testing rotors with operator==
// therefore asks about the REPRESENTATION; this asks about the transformation itself.
//
// It is decided by what the rotors DO -- where they send the basis directions, which
// together pin the transformation uniquely -- rather than by comparing coefficients up
// to a sign. That also keeps the answer right for rotors that are not unit: the sandwich
// scales by |R|^2, so a scaled rotor stretches what it acts on and is NOT the same
// rotation; the comparisons below say so.
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_same_rotation(MVec3d_E<T> const& R1, MVec3d_E<U> const& R2,
                      value_t rel_tol = eps_congruent)
{
    return is_close(rotate(e1_3d, R1), rotate(e1_3d, R2), rel_tol) &&
           is_close(rotate(e2_3d, R1), rotate(e2_3d, R2), rel_tol) &&
           is_close(rotate(e3_3d, R1), rotate(e3_3d, R2), rel_tol);
}


////////////////////////////////////////////////////////////////////////////////
// reciprocal frame
////////////////////////////////////////////////////////////////////////////////
//
// For a frame {a_1, ..., a_n} of linearly independent vectors the RECIPROCAL frame
// {a^1, ..., a^n} is defined by
//
//     a^i . a_j = delta^i_j
//
// and is what the vector derivative is properly written over: nabla = a^i d_i. The
// distinction is invisible for an ORTHONORMAL frame in a Euclidean metric, where
// a^i = a_i, and that is the only reason the ega field operators can use the basis
// vectors directly. It is visible as soon as either assumption drops:
//
//   - non-Euclidean metric: in sta4ds {-1,-1,-1,+1} the reciprocals of the basis
//     are -g1, -g2, -g3, +g4, so a derivative written over the basis instead of the
//     reciprocal basis flips the sign of every spacelike term;
//   - non-orthogonal frame: curvilinear coordinates, a crystal lattice or an
//     element basis, where a^i is not parallel to a_i at all.
//
// Computed by the standard construction (Hestenes), with A = a_1 ^ ... ^ a_n the
// frame pseudoscalar:
//
//     a^i = (-1)^{i-1} (a_1 ^ ... ^ a^_i ^ ... ^ a_n) A^{-1}
//
// SHORTCUT: for an ORTHOGONAL frame this reduces to a^i = a_i / (a_i . a_i), which
// is exactly inv(a_i) -- no need to call this function.
//
// Throws if the frame is degenerate (linearly dependent), since A is then not
// invertible. The check is explicit rather than left to inv(): the library's
// division-by-zero guard is compiled out unless _HD_GA_EXTENDED_TEST_DIV_BY_ZERO is
// defined, so a degenerate frame would otherwise return infinities silently in a
// default build. PGA has no reciprocal frame at all: its pseudoscalar is degenerate
// by construction.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
inline std::array<Vec3d<T>, 3> reciprocal_frame(Vec3d<T> const& a1, Vec3d<T> const& a2,
                                                Vec3d<T> const& a3)
{
    PScalar3d<T> const A = wdg(wdg(a1, a2), a3);
    // degenerate is judged against the frame's own scale -- Hadamard: |A| <= prod |a_i|
    // -- so a frame of vectors 1e-6 long is not a degenerate one (until 2026-10-27 the
    // floor was absolute, and it threw)
    T const scale = std::sqrt(T(detail::coeff_sq(a1)) * T(detail::coeff_sq(a2)) *
                              T(detail::coeff_sq(a3)));
    if (!(std::abs(T(A)) > detail::safe_epsilon<T>() * scale)) {
        throw std::invalid_argument("reciprocal_frame: degenerate frame");
    }
    PScalar3d<T> const Ai = inv(A);
    return {wdg(a2, a3) * Ai, -(wdg(a1, a3) * Ai), wdg(a1, a2) * Ai};
}


////////////////////////////////////////////////////////////////////////////////
// a rotor from a frame or from a rotation matrix, the rotation matrix of a rotor, and the
// rotor that best maps pairs of directions onto each other
//
// get_rotor_from_frame(f1, f2, f3): the rotor R with rotate(e_k, R) == f_k, for a
// right-handed orthonormal frame. With c0 the scalar part of R (a unit rotor),
//
//     1 + f1 e1 + f2 e2 + f3 e3 = 4 c0 R,
//
// because sum_k R e_k rev(R) e_k = 4 c0 R - 1 -- the frame form of Doran & Lasenby,
// Geometric Algebra for Physicists, eq. (4.116), and of Hestenes, New Foundations for
// Classical Mechanics, eq. 5-(3.37), whose rotor is this one reversed. It vanishes at a
// half turn, c0 = 0. R composed with a half turn about e1, e2 or e3 reverses two of the
// f_k, which gives three more forms,
//
//     S_j b_j = 4 c_j R,    S_j = 1 + sum_k s_jk f_k e_k,
//     s_j = (+,+,+), (+,-,-), (-,+,-), (-,-,+),    b_j = 1, e23, e31, e12,
//
// c_j R's scalar part and its three bivector coefficients, up to sign. The form with the
// largest scalar part, 4 c_j^2 >= 1, is used, so |S_j| >= 2 and none is singular at any
// angle (Shepperd's choice of the largest diagonal; NFCM's (3.38)-(3.41) is the e3 form,
// with the sign of (3.41) printed reversed). The result's scalar part is made
// non-negative.
//
// The frame must be orthonormal and right-handed to `tol` (|f_i . f_j - delta_ij| and the
// triple product's distance from 1). Any other frame has no rotor -- and a scaled one
// would give a wrong rotor silently -- so it is refused (std::invalid_argument). For a
// measured, slightly non-orthonormal frame use fit_rotor({e1, e2, e3}, {f1, f2, f3}),
// which returns the nearest rotation.
//
// get_rotor_from_matrix(m): the same for the matrix acting on column vectors, v' = m v,
// so m[i][j] = e_i . f_j: column j is the image of e_j. rotation_matrix(R) is its
// inverse, m[i][j] = e_i . rotate(e_j, R), for the rotation R describes (R is
// normalized).
//
// fit_rotor(u, v, w): the rotor that best maps the directions u_i onto the v_i: it
// maximises sum_i w_i v_i . rotate(u_i, R) (Wahba's problem; Davenport's q-method). With
// a Lagrange multiplier for R rev(R) = 1, the multivector derivative of the objective
// (Doran & Lasenby, sec. 11.1) vanishes where
//
//     sum_i w_i v_i R u_i = lambda R,
//
// so R is the eigenvector of the largest eigenvalue of that linear map on the even
// subalgebra: a symmetric 4 x 4 problem (detail::sym_eigen). It is exact on exact data at
// every angle, coplanar directions included, and never returns a reflection. The weights
// are optional (empty: all 1) and must not be negative. Pairs that do not fix a rotation
// -- all directions parallel, where the two largest eigenvalues coincide -- are refused
// (std::invalid_argument).
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
inline MVec3d_E<T> get_rotor_from_frame(Vec3d<T> const& f1, Vec3d<T> const& f2,
                                        Vec3d<T> const& f3, value_t tol = eps_congruent)
{
    std::array<Vec3d<T>, 3> const f{f1, f2, f3};
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
            T const target = (i == j) ? T(1.0) : T(0.0);
            if (!(std::abs(T(dot(f[i], f[j])) - target) <= T(tol))) {
                throw std::invalid_argument(
                    "get_rotor_from_frame: the frame is not orthonormal");
            }
        }
    }
    if (!(std::abs(T(wdg(wdg(f1, f2), f3)) - T(1.0)) <= T(tol))) {
        throw std::invalid_argument(
            "get_rotor_from_frame: the frame is not right-handed");
    }
    std::array<Vec3d<T>, 3> const e{Vec3d<T>{1.0, 0.0, 0.0}, Vec3d<T>{0.0, 1.0, 0.0},
                                    Vec3d<T>{0.0, 0.0, 1.0}};
    std::array<std::array<T, 3>, 4> const s{
        {{1.0, 1.0, 1.0}, {1.0, -1.0, -1.0}, {-1.0, 1.0, -1.0}, {-1.0, -1.0, 1.0}}};
    // the scalar parts 4 c_j^2 of the four forms: f_k . e_k is the k-th diagonal entry
    size_t best = 0;
    T best_scalar = T(0.0);
    for (size_t j = 0; j < 4; ++j) {
        T const scalar = T(1.0) + s[j][0] * f1.x + s[j][1] * f2.y + s[j][2] * f3.z;
        if (scalar > best_scalar) {
            best_scalar = scalar;
            best = j;
        }
    }
    MVec3d_E<T> S(Scalar3d<T>(1.0), BiVec3d<T>{});
    for (size_t k = 0; k < 3; ++k) {
        S = S + s[best][k] * (f[k] * e[k]);
    }
    std::array<BiVec3d<T>, 4> const b{BiVec3d<T>{}, BiVec3d<T>{1.0, 0.0, 0.0},
                                      BiVec3d<T>{0.0, 1.0, 0.0},
                                      BiVec3d<T>{0.0, 0.0, 1.0}};
    MVec3d_E<T> R = normalize(
        (best == 0) ? S : MVec3d_E<T>(S * MVec3d_E<T>(Scalar3d<T>(0.0), b[best])));
    if (R.c0 < T(0.0)) R = -R;
    return R;
}

template <typename T>
    requires(numeric_type<T>)
inline MVec3d_E<T> get_rotor_from_matrix(std::array<std::array<T, 3>, 3> const& m,
                                         value_t tol = eps_congruent)
{
    return get_rotor_from_frame(Vec3d<T>{m[0][0], m[1][0], m[2][0]},
                                Vec3d<T>{m[0][1], m[1][1], m[2][1]},
                                Vec3d<T>{m[0][2], m[1][2], m[2][2]}, tol);
}

// the same for a matrix in foreign memory, by rows, by columns or with a stride
// (detail/ga_matrix_view.hpp)
template <typename E, typename Extents, typename Layout, typename Accessor>
    requires(hd::ga::detail::matrix_view<E, Extents, 3, 3>)
inline MVec3d_E<std::remove_cv_t<E>>
get_rotor_from_matrix(std::mdspan<E, Extents, Layout, Accessor> const& m,
                      value_t tol = eps_congruent)
{
    return get_rotor_from_matrix(hd::ga::detail::matrix_rows(m), tol);
}

template <typename T>
    requires(numeric_type<T>)
inline std::array<std::array<T, 3>, 3> rotation_matrix(MVec3d_E<T> const& R)
{
    MVec3d_E<T> const Rn = normalize(R);
    std::array<Vec3d<T>, 3> const col{rotate(Vec3d<T>{1.0, 0.0, 0.0}, Rn),
                                      rotate(Vec3d<T>{0.0, 1.0, 0.0}, Rn),
                                      rotate(Vec3d<T>{0.0, 0.0, 1.0}, Rn)};
    std::array<std::array<T, 3>, 3> m{};
    for (size_t j = 0; j < 3; ++j) {
        m[0][j] = col[j].x;
        m[1][j] = col[j].y;
        m[2][j] = col[j].z;
    }
    return m;
}

} // namespace hd::ga::ega


namespace hd::ga::detail {

// The eigenproblem of fit_rotor(), shared with polar_decomposition(): R is the top
// eigenvector of L(psi) = sum_i w_i v_i psi u_i on the even subalgebra (normalized, its
// scalar part made non-negative). `gap` measures how far the largest eigenvalue l1 stands
// from the second, l2; it is zero where the pairs fix no rotation, and what the callers'
// refusals read. The inputs are not checked here: each caller validates them and words
// its own refusal. Kept in hd::ga::detail, out of the binding generator's scan.
//
// The matrix K of L on the basis {1, e23, e31, e12} takes one geometric product and one
// symmetric outer product per pair. With G = sum_i w_i v_i u_i = s + Z, a scalar and a
// bivector, and M = sum_i w_i v_i u_i^T,
//
//     K = [ s    Z^T             ]
//         [ Z    M + M^T - s Id  ],      s = tr M,  tr K = 0.
//
// K is divided by the bound sum_i w_i |u_i| |v_i| >= l1 first, so that nothing below
// depends on the size of the data. The largest eigenvalue is the root of the
// characteristic polynomial that Newton's method reaches from above, starting at 1 (all
// roots are real, so the iteration falls monotonically, and never below K's largest
// diagonal entry; a step that does is the rounding of a double root, and sym_eigen()
// takes over). The eigenvector is a column of the adjugate of
// l1 Id - K, a multiple of R times one component of R: the column with the largest
// diagonal entry is taken, so no rotation is a special case, a half turn included (QUEST
// takes the scalar part's column, which vanishes there). The adjugate is formed once more
// at the vector's Rayleigh quotient, whose error is the square of the vector's.
//
// The adjugate's trace is (l1 - l2)(l1 - l3)(l1 - l4). Where it is small the two largest
// eigenvalues lie close together (nearly parallel directions) and the polynomial loses
// digits: there the Jacobi solver sym_eigen() takes over on the same K, with its accuracy
// and its gap, so that the callers' refusals are read from it. `gap` is l1 - l2 from
// sym_eigen() and a lower bound of it otherwise, a quarter of the trace.
template <typename T> struct ega3d_rotor_fit {
    MVec3d_E<T> R; // the top eigenvector: the rotor
    T gap;         // the largest eigenvalue minus the second largest, or a lower bound
};

// the cofactor (r, c) of a symmetric 4 x 4 matrix
template <typename T>
inline T ega3d_fit_cofactor(std::array<std::array<T, 4>, 4> const& A, size_t r, size_t c)
{
    constexpr size_t rest[4][3] = {{1, 2, 3}, {0, 2, 3}, {0, 1, 3}, {0, 1, 2}};
    auto const& i = rest[r];
    auto const& j = rest[c];
    T const m =
        A[i[0]][j[0]] * (A[i[1]][j[1]] * A[i[2]][j[2]] - A[i[1]][j[2]] * A[i[2]][j[1]]) -
        A[i[0]][j[1]] * (A[i[1]][j[0]] * A[i[2]][j[2]] - A[i[1]][j[2]] * A[i[2]][j[0]]) +
        A[i[0]][j[2]] * (A[i[1]][j[0]] * A[i[2]][j[1]] - A[i[1]][j[1]] * A[i[2]][j[0]]);
    return ((r + c) % 2 == 1) ? -m : m;
}

template <typename T>
    requires(numeric_type<T>)
inline ega3d_rotor_fit<T> ega3d_fit_rotor(std::vector<Vec3d<T>> const& u,
                                          std::vector<Vec3d<T>> const& v,
                                          std::vector<T> const& w)
{
    using namespace hd::ga::ega; // the products: the types live in hd::ga
    using mat4 = std::array<std::array<T, 4>, 4>;
    MVec3d_E<T> G{};
    T xx = T(0.0), yy = T(0.0), zz = T(0.0), xy = T(0.0), xz = T(0.0), yz = T(0.0);
    T bound = T(0.0);
    for (size_t i = 0; i < u.size(); ++i) {
        T const wi = w.empty() ? T(1.0) : w[i];
        auto const& p = v[i];
        auto const& q = u[i];
        G = G + wi * (p * q);
        xx += wi * p.x * q.x;
        yy += wi * p.y * q.y;
        zz += wi * p.z * q.z;
        xy += wi * (p.x * q.y + p.y * q.x);
        xz += wi * (p.x * q.z + p.z * q.x);
        yz += wi * (p.y * q.z + p.z * q.y);
        bound += wi * std::sqrt(T(nrm_sq(p)) * T(nrm_sq(q)));
    }
    if (!(bound > T(0.0))) return {MVec3d_E<T>(Scalar3d<T>(1.0), BiVec3d<T>{}), T(0.0)};
    T const sc = T(1.0) / bound, s = sc * G.c0, d2 = T(2.0) * sc;
    mat4 const K{{{s, sc * G.c1, sc * G.c2, sc * G.c3},
                  {sc * G.c1, d2 * xx - s, sc * xy, sc * xz},
                  {sc * G.c2, sc * xy, d2 * yy - s, sc * yz},
                  {sc * G.c3, sc * xz, sc * yz, d2 * zz - s}}};

    auto rotor_of = [](std::array<T, 4> const& q) {
        MVec3d_E<T> const R =
            normalize(MVec3d_E<T>(Scalar3d<T>(q[0]), BiVec3d<T>{q[1], q[2], q[3]}));
        return (R.c0 < T(0.0)) ? MVec3d_E<T>(-R) : R;
    };
    auto by_sym_eigen = [&]() -> ega3d_rotor_fit<T> {
        std::vector<T> flat(16, T(0.0));
        for (size_t i = 0; i < 4; ++i)
            for (size_t j = 0; j < 4; ++j)
                flat[i * 4 + j] = K[i][j];
        auto const eig = sym_eigen(flat, 4);
        size_t k1 = 0;
        for (size_t i = 1; i < 4; ++i)
            if (eig.values[i] > eig.values[k1]) k1 = i;
        T second = std::numeric_limits<T>::lowest();
        for (size_t i = 0; i < 4; ++i)
            if (i != k1) second = std::max(second, eig.values[i]);
        return {rotor_of({eig.vectors[k1], eig.vectors[4 + k1], eig.vectors[8 + k1],
                          eig.vectors[12 + k1]}),
                bound * (eig.values[k1] - second)};
    };

    // the characteristic polynomial x^4 + c2 x^2 + c1 x + c0 (tr K = 0): the sums of the
    // principal minors of order two and, negated, three, and the determinant
    T c2 = T(0.0), c1 = T(0.0), c0 = T(0.0), lowest = K[0][0];
    for (size_t i = 0; i < 4; ++i) {
        for (size_t j = i + 1; j < 4; ++j)
            c2 += K[i][i] * K[j][j] - K[i][j] * K[i][j];
        c1 -= ega3d_fit_cofactor(K, i, i);
        c0 += K[0][i] * ega3d_fit_cofactor(K, size_t(0), i);
        lowest = std::max(lowest, K[i][i]);
    }
    T const eps_t = std::numeric_limits<T>::epsilon();
    T x = T(1.0);
    for (int it = 0; it < 60; ++it) {
        T const f = ((x * x + c2) * x + c1) * x + c0;
        T const df = (T(4.0) * x * x + T(2.0) * c2) * x + c1;
        T const step = f / df;
        if (!(step > T(0.0))) break; // at the root, to rounding (or 0/0: the trace tells)
        if (x - step < lowest - T(8.0) * eps_t) return by_sym_eigen();
        x -= step;
        if (step <= T(4.0) * eps_t) break;
    }

    std::array<T, 4> q{};
    T trace = T(0.0);
    for (int pass = 0; pass < 2; ++pass) {
        mat4 A{}; // x Id - K
        for (size_t i = 0; i < 4; ++i)
            for (size_t j = 0; j < 4; ++j)
                A[i][j] = (i == j ? x : T(0.0)) - K[i][j];
        std::array<T, 4> d{};
        size_t k = 0;
        for (size_t i = 0; i < 4; ++i) {
            d[i] = ega3d_fit_cofactor(A, i, i);
            if (d[i] > d[k]) k = i;
        }
        if (pass == 0) {
            trace = d[0] + d[1] + d[2] + d[3];
            if (!(trace > T(1.0e-2))) return by_sym_eigen();
        }
        for (size_t i = 0; i < 4; ++i)
            q[i] = (i == k) ? d[k] : ega3d_fit_cofactor(A, i, k);
        if (pass == 0) { // the vector's Rayleigh quotient
            T num = T(0.0), den = T(0.0);
            for (size_t i = 0; i < 4; ++i) {
                num += q[i] * (K[i][0] * q[0] + K[i][1] * q[1] + K[i][2] * q[2] +
                               K[i][3] * q[3]);
                den += q[i] * q[i];
            }
            x = num / den;
        }
    }
    return {rotor_of(q), T(0.25) * bound * trace};
}

} // namespace hd::ga::detail


namespace hd::ga::ega {

template <typename T>
    requires(numeric_type<T>)
inline MVec3d_E<T> fit_rotor(std::vector<Vec3d<T>> const& u,
                             std::vector<Vec3d<T>> const& v, std::vector<T> const& w = {})
{
    if (u.size() != v.size() || (!w.empty() && w.size() != u.size())) {
        throw std::invalid_argument("fit_rotor: u, v and w must have the same length");
    }
    // the size of the objective, sum_i w_i |u_i| |v_i|, the eigenvalues' scale
    T scale = T(0.0);
    for (size_t i = 0; i < u.size(); ++i) {
        T const wi = w.empty() ? T(1.0) : w[i];
        if (!(wi >= T(0.0))) {
            throw std::invalid_argument("fit_rotor: a weight is negative");
        }
        scale += wi * T(nrm(u[i])) * T(nrm(v[i]));
    }
    if (!(scale > T(0.0))) {
        throw std::invalid_argument("fit_rotor: no pair with a weight and a length");
    }
    auto const fit = detail::ega3d_fit_rotor(u, v, w);
    if (!(fit.gap > T(eps_congruent) * scale)) {
        throw std::invalid_argument(
            "fit_rotor: the directions do not fix a rotation (they are all parallel)");
    }
    return fit.R;
}

////////////////////////////////////////////////////////////////////////////////
// polar_decomposition(A): a linear map split into a stretch and a turn, A = R S --
// the right polar decomposition, stretch first,
//
//     A x = rotate(S x, R)        for every x,
//
// with R a rotor (scalar part >= 0) and S symmetric and positive semidefinite. The
// matrix acts on column vectors, as rotation_matrix() does: column k is A e_k. R is the
// rotation that maximizes tr(R^T A) = sum_k a_k . rotate(e_k, R), i.e. fit_rotor's
// eigenproblem for the pairs (e_k, a_k), so it is exact at every angle, a half turn
// included, where the frame form 1 + sum_k f_k e_k vanishes, and for a matrix of rank
// two, where the classical A (A^T A)^(-1/2) divides by zero. S = R^T A, symmetrized
// (it is symmetric in exact arithmetic).
//
// Refused (std::invalid_argument): det A < 0 beyond `tol` times |a1| |a2| |a3|, where
// no rotation leaves a positive semidefinite S -- fit_rotor({e1, e2, e3}, {a1, a2, a3})
// gives the nearest rotation there -- and a rank below two (the two largest
// eigenvalues of the eigenproblem closer than `tol` times sum_k |a_k|), where R is not
// determined.
//
// A pga3dp affine map [A t; 0 1] is the two calls: {R, S} = polar_decomposition(A),
// then get_motor_from_matrix() of [rotation_matrix(R) t; 0 1] (ga_usr_frames.hpp) is
// the motion that follows the stretch S about the origin.
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
inline std::pair<MVec3d_E<T>, std::array<std::array<T, 3>, 3>>
polar_decomposition(std::array<std::array<T, 3>, 3> const& A, value_t tol = eps_congruent)
{
    std::vector<Vec3d<T>> const e{Vec3d<T>{1.0, 0.0, 0.0}, Vec3d<T>{0.0, 1.0, 0.0},
                                  Vec3d<T>{0.0, 0.0, 1.0}};
    std::vector<Vec3d<T>> const a{Vec3d<T>{A[0][0], A[1][0], A[2][0]},
                                  Vec3d<T>{A[0][1], A[1][1], A[2][1]},
                                  Vec3d<T>{A[0][2], A[1][2], A[2][2]}};
    T const n0 = T(nrm(a[0])), n1 = T(nrm(a[1])), n2 = T(nrm(a[2]));
    // det A = a1 ^ a2 ^ a3, judged against Hadamard's bound |det A| <= |a1| |a2| |a3|
    if (!(T(wdg(wdg(a[0], a[1]), a[2])) >= -T(tol) * n0 * n1 * n2)) {
        throw std::invalid_argument(
            "polar_decomposition: det A < 0, no rotation leaves a positive semidefinite "
            "stretch (fit_rotor gives the nearest rotation)");
    }
    auto const fit = detail::ega3d_fit_rotor(e, a, std::vector<T>{});
    if (!(fit.gap > T(tol) * (n0 + n1 + n2))) {
        throw std::invalid_argument("polar_decomposition: the rank of A is below two, "
                                    "the turn is not determined");
    }
    // S = R^T A: column k is a_k turned back, rotate(a_k, rev(R))
    std::array<std::array<T, 3>, 3> S{};
    MVec3d_E<T> const Ri = rev(fit.R);
    for (size_t k = 0; k < 3; ++k) {
        Vec3d<T> const s = rotate(a[k], Ri);
        S[0][k] = s.x;
        S[1][k] = s.y;
        S[2][k] = s.z;
    }
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = i + 1; j < 3; ++j) {
            T const m = T(0.5) * (S[i][j] + S[j][i]);
            S[i][j] = m;
            S[j][i] = m;
        }
    }
    return {fit.R, S};
}

// the same for a matrix in foreign memory, by rows, by columns or with a stride
// (detail/ga_matrix_view.hpp)
template <typename E, typename Extents, typename Layout, typename Accessor>
    requires(hd::ga::detail::matrix_view<E, Extents, 3, 3>)
inline std::pair<MVec3d_E<std::remove_cv_t<E>>,
                 std::array<std::array<std::remove_cv_t<E>, 3>, 3>>
polar_decomposition(std::mdspan<E, Extents, Layout, Accessor> const& A,
                    value_t tol = eps_congruent)
{
    return polar_decomposition(hd::ga::detail::matrix_rows(A), tol);
}

} // namespace hd::ga::ega
