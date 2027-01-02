#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "../detail/ga_matrix_view.hpp"     // detail::matrix_rows (matrices as views)
#include "../detail/ga_versor_matrices.hpp" // the versors' matrices, HD_GA_FORCE_INLINE
#include "../ga_usr_consts.hpp"             // named basis-blade constants
#include "ga_ega2d_ops_basics.hpp"          // ega2d ops basics
#include "ga_ega2d_ops_products.hpp"        // ega2d ops products

#include <array>       // std::array (reciprocal_frame, the rotation matrices)
#include <mdspan>      // std::mdspan (matrices as views)
#include <type_traits> // std::remove_cv_t
#include <utility>     // std::pair (polar_decomposition)
#include <vector>

/////////////////////////////////////////////////////////////////////////////////////////
// provides ega2d functionality that is based on ega2d ops basics and products:
//
// - angle(), angle_to_re()          -> angle operations
// - exp(bivec) -> rotor             -> exponential function (w.r.t. gpr)
// - exp(mvec), cos(mvec), sin(mvec) -> closed-form functions of a GENERAL multivector
// - log(rotor) -> bivec             -> logarithm function (w.r.t. gpr, inverse of exp)
// - log_shortest(rotor) -> bivec    -> generator of the shorter representative
// - sqrt(rotor) -> rotor            -> sqrt function (w.r.t. gpr) halves the rot. angle
// - get_rotor()                     -> provide a rotor
// - get_rotor_from_matrix()         -> the rotor of a rotation matrix (an array of rows
//                                      or a std::mdspan, detail/ga_matrix_view.hpp)
// - rotation_matrix()               -> the rotation matrix of a rotor
// - polar_decomposition()           -> a linear map as a stretch, then a turn: A = R S
// - rotate()                        -> rotate one vector with a rotor, or many at once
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

// (cosh(r), sinh(r)/r) for r^2 = w2, with the branch chosen by the sign of w2 and both
// values continued to their limits (1, 1) at w2 = 0 -- which is also the exact answer
// for a null argument, where the series terminate after the linear term.
// Passing -w2 instead yields (cos(r), sin(r)/r), so one helper serves exp and cos/sin.
//
// For |w2| <= 5 eps (eps the machine epsilon) the Taylor series in w2, which are the
// same for both branches, are cut after their linear terms:
//
//     cosh(r) = 1 + w2/2 + w2^2/24 + ...,     sinh(r)/r = 1 + w2/6 + w2^2/120 + ...
//
// The first omitted term, w2^2/24 <= (5 eps)^2 / 24, is far below eps/4, half the
// spacing of the numbers just below 1. Until 2026-12-23 both values were 1 there, which
// dropped w2/2 from the scalar part: up to 2.5 eps, five units of the last place below
// 1, for an argument up to 3.3e-8 in double and 7.7e-4 in float.
template <typename T>
    requires(numeric_type<T>)
inline std::pair<T, T> ega2d_euler_pair(T w2)
{
    if (w2 > safe_epsilon<T>()) {
        T const r = std::sqrt(w2);
        return {std::cosh(r), std::sinh(r) / r};
    }
    if (w2 < -safe_epsilon<T>()) {
        T const r = std::sqrt(-w2);
        return {std::cos(r), std::sin(r) / r};
    }
    return {T(1.0) + T(0.5) * w2, T(1.0) + w2 / T(6.0)};
}

} // namespace hd::ga::detail


namespace hd::ga::ega {

////////////////////////////////////////////////////////////////////////////////
// angle operations
////////////////////////////////////////////////////////////////////////////////

// return the angle between two vectors
// range of angle: -pi <= angle <= pi
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
inline std::common_type_t<T, U> angle(Vec2d<T> const& v1, Vec2d<U> const& v2)
{
    using ctype = std::common_type_t<T, U>;

    ctype nrm_prod = nrm(v1) * nrm(v2);
    hd::ga::detail::check_nonzero(nrm_prod, "angle: operand");

    // wdg() is the signed sine and dot() the cosine, both times nrm_prod: atan2 needs no
    // normalization and is accurate at every angle, where asin() of the sine alone loses
    // digits near +-pi/2. Adding 0 turns a wdg() of -0 into +0, so opposite vectors give
    // +pi and not -pi.
    return std::atan2(ctype(wdg(v1, v2)) + ctype(0.0), ctype(dot(v1, v2)));
}

// MVec2d_E<T> is used to model complex numbers using multivectors from the
//             even subalgebra
// returns the angle of the complex number w.r.t. the real axis
// range of angle: -pi <= angle <= pi
template <typename T>
    requires(numeric_type<T>)
constexpr T angle_to_re(MVec2d_E<T> const& v)
{
    // atan2 handles all quadrants, axes, and zero input correctly
    // range: -pi <= angle <= pi
    return std::atan2(v.c1, v.c0);
}


////////////////////////////////////////////////////////////////////////////////
// 2d exponential function w.r.t. the geometric product
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2d_E<T> exp(PScalar2d<T> B)
{
    // exp(B) = cos(phi) + sin(phi) B/nrm(B) = cos(phi) + sin(phi) e12
    // with
    // B = phi * e12 and e12^2 = -1
    // (e12 is the basis bivector representing the 2D plane)
    //
    // In 2d the pseudoscalar IS the bivector, so this is the ROTOR: it is a unit
    // versor (R rev(R) = 1) and the sandwich rotate(v, R) turns v by 2*phi, while
    // left multiplication R*v turns it by phi.
    //
    // The same closed form exists for the higher-dimensional pseudoscalars, but the
    // object it produces is no longer a motion:
    //   - ega3d exp(PScalar3d): I is CENTRAL, so the sandwich returns its argument
    //     unchanged. It acts by left multiplication as a duality rotation instead.
    //   - sta4ds exp(PScalar4ds): I commutes with bivectors only, and the result is
    //     not even a unit versor.
    // See those two blocks for the details.
    //
    // The angle is the coefficient itself. Until 2026-12-23 it was sign(B) * nrm(B),
    // the same number, but through a square that underflows: in float a B below 1.1e-19
    // came back with digits lost, and below 3.7e-23 as the identity.

    T const phi = T(B) + T(0.0); // + 0: a -0 reads as +0, as sign(B) * nrm(B) gave
    return MVec2d_E<T>(Scalar2d<T>(std::cos(phi)), PScalar2d<T>(std::sin(phi)));
}


////////////////////////////////////////////////////////////////////////////////
// 2d exp / cos / sin of a GENERAL multivector (closed form, no series)
////////////////////////////////////////////////////////////////////////////////
//
// The 2d counterpart of the ega3d construction. Here the centre of the algebra is
// just the scalars (the pseudoscalar anticommutes with vectors, so it is NOT
// central), which splits a general multivector as
//
//     Z = a + W ,    a = gr0(Z)  (central),   W = gr1(Z) + gr2(Z)
//
// The remaining part again squares back into the centre, now to a REAL scalar,
//
//     W^2 = |v|^2 - p^2          [v = gr1(Z), p = gr2(Z)]
//
// because the pseudoscalar anticommutes with the vector and the cross terms drop
// out. So with r = sqrt(W^2) the series close as
//
//     exp(W) = cosh(r) + W sinh(r)/r ,  cos(W) = cos(r) ,  sin(W) = W sin(r)/r
//
// and, since a commutes with W, the addition theorems finish the job. Unlike the
// 3d case the branch is chosen by the SIGN of W^2 (the centre is R, not C): a
// vector-dominated W gives hyperbolic behaviour, a pseudoscalar-dominated one
// gives circular, and the null case W^2 = 0 terminates the series exactly.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
inline MVec2d<T> exp(MVec2d<T> const& Z)
{
    T const a = T(gr0(Z));
    Vec2d<T> const v = gr1(Z);
    T const p = T(gr2(Z));
    MVec2d<T> const W(Scalar2d<T>(0.0), v, PScalar2d<T>(p));
    MVec2d<T> const one(Scalar2d<T>(1.0), Vec2d<T>{}, PScalar2d<T>(0.0));

    auto const [c, s] = detail::ega2d_euler_pair<T>(nrm_sq(v) - p * p);
    return std::exp(a) * (c * one + s * W);
}

template <typename T>
    requires(numeric_type<T>)
inline MVec2d<T> cos(MVec2d<T> const& Z)
{
    T const a = T(gr0(Z));
    Vec2d<T> const v = gr1(Z);
    T const p = T(gr2(Z));
    MVec2d<T> const W(Scalar2d<T>(0.0), v, PScalar2d<T>(p));
    MVec2d<T> const one(Scalar2d<T>(1.0), Vec2d<T>{}, PScalar2d<T>(0.0));

    auto const [c, s] = detail::ega2d_euler_pair<T>(-(nrm_sq(v) - p * p));
    return std::cos(a) * (c * one) - std::sin(a) * (s * W);
}

template <typename T>
    requires(numeric_type<T>)
inline MVec2d<T> sin(MVec2d<T> const& Z)
{
    T const a = T(gr0(Z));
    Vec2d<T> const v = gr1(Z);
    T const p = T(gr2(Z));
    MVec2d<T> const W(Scalar2d<T>(0.0), v, PScalar2d<T>(p));
    MVec2d<T> const one(Scalar2d<T>(1.0), Vec2d<T>{}, PScalar2d<T>(0.0));

    auto const [c, s] = detail::ega2d_euler_pair<T>(-(nrm_sq(v) - p * p));
    return std::sin(a) * (c * one) + std::cos(a) * (s * W);
}

////////////////////////////////////////////////////////////////////////////////
// 2d logarithm w.r.t. the geometric product -- the inverse of exp()
//
// THE CONTRACT, the same in every algebra of the library (ega2d, ega3d, sta4ds and, as
// rlog / rsqrt, pga2dp, pga3dp, cga2dc, cga3dc):
//
//   - log() is the exact inverse of exp() on BOTH sheets of the double cover,
//     exp(log(R)) == R, wherever R determines its generator. R and -R are the same
//     rotation, and log() keeps them apart: they read a full turn apart.
//   - At the far root, R = -1, a rotation by a full turn, the generator is determined in
//     the plane only: R = -1 = exp(pi e12), and log(-1) = pi. In three dimensions and up
//     every plane gives the same -1; there (within 64 eps of -1) log() returns the
//     generator of -R, the same rotation -- see ega3d's log().
//   - log_shortest() reads the ROTATION: the generator of the one of +-R whose scalar
//     part is not negative, an angle |phi| <= pi/2 (a rotation by at most a half turn).
//   - sqrt(R) == exp(0.5 * log(R)), so the rules above hold for sqrt() too.
//
// R = cos(phi) + sin(phi) e12  =>  phi = atan2(sin(phi), cos(phi)), in (-pi, pi]
// (atan2 is scale-invariant, so a non-unit rotor needs no normalization)
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2d<T> log(MVec2d_E<T> const& R)
{
    return PScalar2d<T>(std::atan2(R.c1, R.c0));
}

template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2d<T> log_shortest(MVec2d_E<T> const& R)
{
    return log(R.c0 >= T(0.0) ? R : MVec2d_E<T>(-R));
}


////////////////////////////////////////////////////////////////////////////////
// sqrt(rotor) w.r.t. the geometric product: sqrt(R) = exp(0.5 * log(R)), the rotor with
// half of R's angle, so sqrt(R) * sqrt(R) == R on both sheets.
//
// It is the square root of the ROTOR: a non-unit R is read as the rotation it describes
// (log() is scale-invariant) and the result is a unit rotor. sqrt(-1) is e12, the quarter
// turn: e12 * e12 == -1. (Until 2026-12-22 it was 1, which is the square root of the
// same ROTATION but not of the rotor, and disagreed with log(-1) = pi.)
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2d_E<T> sqrt(MVec2d_E<T> const& R)
{
    return exp(PScalar2d<T>(T(0.5) * T(log(R))));
}


////////////////////////////////////////////////////////////////////////////////
// 2d rotation operations
////////////////////////////////////////////////////////////////////////////////

// exponential function for setup of complex numbers and rotations
// as geometric multivectors with a scalar and a bivector part
//
// r = 1 is the vector length of the complex number in polar form
// theta is the bivector angle (i.e. a multiple of the bivector I_2d)
// such that uv = r exp(I_2d, theta) = a + I_2d b
// with r = |u| |v| = sqrt(a^2 + b^2) = 1
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec2d_E<std::common_type_t<T, U>> exp([[maybe_unused]] PScalar2d<T> I, U theta)
{
    // PScalar2d<T> is just used here for a unique overload of exp()
    // and to make the function signature similar to the 3d case
    using ctype = std::common_type_t<T, U>;
    return MVec2d_E<ctype>(Scalar2d<ctype>(std::cos(theta)),
                           PScalar2d<ctype>(std::sin(theta)));
}

//////////////////////////////////////////////////////////////////////////////////////////
// Inputs:
//         - a 2d pseudoscalar representing the plane of 2d space
//         - a rotation angle in the plane of 2d space
// Output:
//         - a rotor representing the requested rotation,
//           when applying the sandwich product with the rotor as in rotate(v,rotor)
//
//////////////////////////////////////////////////////////////////////////////////////////
//
// implemented here to make it formally the same with the 3d case (and potentially higher
// dimensional applications). In 2d the rotation can be directly expressed with less
// effort as
//
// exp(I_2d, -theta) * v = v * exp(I_2d, theta)  to express a 2d rotation of vector v by
//                                               the angle theta
//
//////////////////////////////////////////////////////////////////////////////////////////
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec2d_E<std::common_type_t<T, U>> get_rotor([[maybe_unused]] PScalar2d<T> I,
                                                       U theta)
{
    // PScalar2d<T> is just used here to be able to overload exp
    // and to make the function similar to the 3d case
    using ctype = std::common_type_t<T, U>;
    ctype half_angle = -0.5 * theta;
    return MVec2d_E<ctype>(Scalar2d<ctype>(std::cos(half_angle)),
                           PScalar2d<ctype>(std::sin(half_angle)));
}

/////////////////////////////////////////////////////////////////////////////////////////
// rotate a vector v by a rotor R: R ⟑ v ⟑ rev(R), up to rounding in every form. The rotor
// may have any weight; the result is scaled by its square.
//
//     rotate(v, R)                       one vector
//     rotate(vectors, R)                 a std::vector of them, in a new std::vector
//     rotate(vectors, R, out)            written into existing memory; out may be vectors
//
// One rotor for many vectors: hand over all of them at once. The rotation matrix (k h; -h
// k), k = c0^2 - c1^2 and h = 2 c0 c1, is then built once, and 4 multiplications per
// vector are left of the 8 for one.
/////////////////////////////////////////////////////////////////////////////////////////

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
HD_GA_FORCE_INLINE constexpr Vec2d<std::common_type_t<T, U>> rotate(Vec2d<T> const& v,
                                                                    MVec2d_E<U> const& R)
{
    // computes R ⟑ v ⟑ rev(R), i.e. R * v * rev(R):
    // u = R ⟑ v, then u ⟑ rev(R), in the order of the library's products
    using ctype = std::common_type_t<T, U>;
    ctype const ux = R.c0 * v.x + R.c1 * v.y;
    ctype const uy = R.c0 * v.y - R.c1 * v.x;
    return Vec2d<ctype>(ux * R.c0 + uy * R.c1, -ux * R.c1 + uy * R.c0);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<Vec2d<std::common_type_t<T, U>>>
rotate(std::vector<Vec2d<T>> const& vs, MVec2d_E<U> const& R)
{
    // computes R ⟑ v ⟑ rev(R) for every v: it is linear in v, so one matrix, R's, serves
    // all
    using ctype = std::common_type_t<T, U>;
    return detail::apply_to_all<Vec2d<ctype>>(vs, detail::turn_matrix2d<ctype>(R));
}

template <typename T>
    requires(numeric_type<T>)
constexpr void rotate(std::span<Vec2d<std::type_identity_t<T>> const> vs,
                      MVec2d_E<T> const& R, std::span<Vec2d<std::type_identity_t<T>>> out)
{
    // computes R ⟑ v ⟑ rev(R) for every v: it is linear in v, so one matrix, R's, serves
    // all
    detail::apply_to_all(vs, detail::turn_matrix2d<T>(R), out, "rotate");
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr MVec2d<std::common_type_t<T, U>> rotate(MVec2d<T> const& M,
                                                  MVec2d_E<U> const& R)
{
    // computes R ⟑ M ⟑ rev(R), i.e. R * M * rev(R), grade by grade: the scalar and the
    // pseudoscalar part are scaled by |R|^2 only
    using ctype = std::common_type_t<T, U>;
    ctype const n = R.c0 * R.c0 + R.c1 * R.c1;
    return MVec2d<ctype>(Scalar2d<ctype>(n * M.c0), rotate(gr1(M), R),
                         PScalar2d<ctype>(n * M.c3));
}


////////////////////////////////////////////////////////////////////////////////
// Vec2d<T> projections, rejections and reflections
////////////////////////////////////////////////////////////////////////////////

// projection of v1 onto v2 (equal grades: a multiple of the target)
// v_parallel = dot(v1, v2) / nrm_sq(v2) * v2
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec2d<std::common_type_t<T, U>> project_onto(Vec2d<T> const& v1,
                                                       Vec2d<U> const& v2)
{
    using ctype = std::common_type_t<T, U>;
    ctype const nsq = ctype(nrm_sq(v2));
    detail::check_nonzero(nsq, "project_onto(Vec2d, Vec2d) target");
    return Vec2d<ctype>(ctype(dot(v1, v2)) / nsq * v2);
}

// rejection of v1 from v2
// v_perp = gr1(wdg(v1,v2) * inv(v2))
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec2d<std::common_type_t<T, U>> reject_from(Vec2d<T> const& v1,
                                                      Vec2d<U> const& v2)
{
    using ctype = std::common_type_t<T, U>;
    return Vec2d<ctype>(v1 - project_onto(v1, v2));

    // works, but is more effort compared to solution via projection and vector difference
    // return Vec2d<ctype>(gr1(wdg(v1, v2) * inv(v2)));
}

////////////////////////////////////////////////////////////////////////////////
// reflections
////////////////////////////////////////////////////////////////////////////////
// reflect a vector u on a hyperplane B which is orthogonal (or dual) to vector nB
// choose: B = dual(nB) with nB as a normal to hyperplane B
//
// hyperplane: a n-1 dimensional subspace in a space of dimension n (e.g. a line through
// the origin in 2d space)
// orthogonal to vector b means the hyperplane is dual to b
// (call dual(nb) to create b from the normal vector nb)
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec2d<std::common_type_t<T, U>> reflect_on(Vec2d<T> const& u, Vec2d<U> const& B)
{
    using ctype = std::common_type_t<T, U>;
    return Vec2d<ctype>(-B * u * inv(B));
}

// reflect a vector u another vector
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec2d<std::common_type_t<T, U>> reflect_on_vec(Vec2d<T> const& u,
                                                         Vec2d<U> const& b)
{
    using ctype = std::common_type_t<T, U>;
    return Vec2d<ctype>(b * u * inv(b));
}

////////////////////////////////////////////////////////////////////////////////
// Gram-Schmidt-Orthogonalization:
////////////////////////////////////////////////////////////////////////////////
// input:  two linear independent vectors u and v in 2d
// output: two orthogonal vectors with the first one being u and the second one a vector
// perpendicular to u in the orientation of v, both forming an orthogonal system
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<Vec2d<std::common_type_t<T, U>>> gs_orthogonal(Vec2d<T> const& u,
                                                                     Vec2d<U> const& v)
{
    using ctype = std::common_type_t<T, U>;
    std::vector<Vec2d<ctype>> basis;
    basis.push_back(u);
    basis.emplace_back(reject_from(v, u));
    return basis;
}

// input:  two linear independent vectors u and v in 2d
// output: two orthonormal vectors with the first one being normalize(u) and
// the second one a normalized vector perpendicular to u in the orientation of v,
// both forming an orthogonal system
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<Vec2d<std::common_type_t<T, U>>> gs_orthonormal(Vec2d<T> const& u,
                                                                      Vec2d<U> const& v)
{
    using ctype = std::common_type_t<T, U>;
    std::vector<Vec2d<ctype>> basis;
    Vec2d<ctype> u_unitized{normalize(u)};
    basis.push_back(u_unitized);
    basis.emplace_back(normalize(reject_from(v, u_unitized)));
    return basis;
}

////////////////////////////////////////////////////////////////////////////////
// test congruence (same up to a scalar factor, i.e. representing same subspace)
////////////////////////////////////////////////////////////////////////////////

// For scalars: all non-zero scalars represent the same 0-dimensional subspace
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(Scalar2d<T> a, Scalar2d<U> b, value_t tolerance = eps)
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
bool is_congruent(Vec2d<T> const& a, Vec2d<U> const& b, value_t tolerance = eps_congruent)
{
    return detail::coeffs_congruent<2>({value_t(a.x), value_t(a.y)},
                                       {value_t(b.x), value_t(b.y)}, tolerance);
}

// For pseudoscalars: all non-zero pseudoscalars in 2D represent the same subspace
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(PScalar2d<T> a, PScalar2d<U> b, value_t tolerance = eps)
{
    // Handle zero cases
    if (std::abs(T(a)) < tolerance && std::abs(U(b)) < tolerance) {
        return true; // Both are effectively zero
    }
    if (std::abs(T(a)) < tolerance || std::abs(U(b)) < tolerance) {
        return false; // Only one is zero
    }

    // All non-zero pseudoscalars in 2D are congruent (represent the full 2D space)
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
bool is_close(Scalar2d<T> a, Scalar2d<U> b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<1>({value_t(a)}, {value_t(b)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(Vec2d<T> const& a, Vec2d<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<2>({value_t(a.x), value_t(a.y)},
                                   {value_t(b.x), value_t(b.y)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(PScalar2d<T> a, PScalar2d<U> b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<1>({value_t(a)}, {value_t(b)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(MVec2d_E<T> const& a, MVec2d_E<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<2>({value_t(a.c0), value_t(a.c1)},
                                   {value_t(b.c0), value_t(b.c1)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(MVec2d<T> const& a, MVec2d<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<4>(
        {value_t(a.c0), value_t(a.c1), value_t(a.c2), value_t(a.c3)},
        {value_t(b.c0), value_t(b.c1), value_t(b.c2), value_t(b.c3)}, rel_tol);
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
bool is_same_rotation(MVec2d_E<T> const& R1, MVec2d_E<U> const& R2,
                      value_t rel_tol = eps_congruent)
{
    return is_close(rotate(e1_2d, R1), rotate(e1_2d, R2), rel_tol) &&
           is_close(rotate(e2_2d, R1), rotate(e2_2d, R2), rel_tol);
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
inline std::array<Vec2d<T>, 2> reciprocal_frame(Vec2d<T> const& a1, Vec2d<T> const& a2)
{
    PScalar2d<T> const A = wdg(a1, a2);
    // degenerate is judged against the frame's own scale -- Hadamard: |A| <= prod |a_i|
    // -- so a frame of vectors 1e-6 long is not a degenerate one (until 2026-10-27 the
    // floor was absolute, and it threw)
    T const scale = std::sqrt(T(detail::coeff_sq(a1)) * T(detail::coeff_sq(a2)));
    if (!(std::abs(T(A)) > detail::safe_epsilon<T>() * scale)) {
        throw std::invalid_argument("reciprocal_frame: degenerate frame");
    }
    PScalar2d<T> const Ai = inv(A);
    return {a2 * Ai, -(a1 * Ai)};
}

} // namespace hd::ga::ega


namespace hd::ga::detail {

// The rotor of a turn by theta, from (c, s) = r (cos(theta), sin(theta)) and r = |(c, s)|
// > 0, without trigonometry: R = cos(theta/2) - sin(theta/2) e12, the rotor
// get_rotor(e12, theta), which turns e1 towards e2 for theta > 0, its scalar part made
// non-negative. With Z = c - s e12 = r R^2,
//
//     r + Z = 2 r cos(theta/2) R,        (r - Z) e12 = -2 r sin(theta/2) R,
//
// so R is either one normalized, up to its sign. The first vanishes at a half turn, the
// second at no turn; the first is taken where c >= 0, the second where c < 0, and the one
// taken is never shorter than sqrt(2) r. The inputs are not checked here. Shared by
// get_rotor_from_matrix(), polar_decomposition() and the pga2dp get_motor_from_matrix()
// (ga_usr_frames.hpp); kept in hd::ga::detail, out of the binding generator's scan.
template <typename T>
    requires(numeric_type<T>)
inline MVec2d_E<T> ega2d_turn_rotor(T c, T s, T r)
{
    // (cos(theta/2), sin(theta/2)), up to a common factor of either sign
    T ch = (c >= T(0.0)) ? r + c : s;
    T sh = (c >= T(0.0)) ? s : r - c;
    T const len = std::sqrt(ch * ch + sh * sh);
    ch /= len;
    sh /= len;
    if (ch < T(0.0)) {
        ch = -ch;
        sh = -sh;
    }
    return MVec2d_E<T>(Scalar2d<T>(ch), PScalar2d<T>(-sh));
}

} // namespace hd::ga::detail


namespace hd::ga::ega {

////////////////////////////////////////////////////////////////////////////////
// the rotor of a rotation matrix, the rotation matrix of a rotor, and a linear map as a
// stretch followed by a turn
//
// get_rotor_from_matrix(m): the rotor R with rotate(e_k, R) == f_k for the matrix acting
// on column vectors, v' = m v, so m[i][j] = e_i . f_j: column j is the image of e_j. With
// c0 the scalar part of R (a unit rotor), the 2D frame form is
//
//     2 + f1 e1 + f2 e2 = 2 (1 + R^2) = 4 c0 R,
//
// because e1 X e1 + e2 X e2 = 2 rev(X) for an even X. It vanishes at a half turn, where
// its companion (2 - f1 e1 - f2 e2) e12 does not (detail::ega2d_turn_rotor). R comes back
// with its scalar part non-negative; at the half turn itself, m = -1, where both of
// +-e12 have the scalar part 0, it is -e12, which get_rotor(e12, pi) =
// cos(-pi/2) + sin(-pi/2) e12 rounds to. The matrix must be orthonormal and
// right-handed to `tol` (|f_i . f_j - delta_ij| and the distance of f1 ^ f2 from 1). Any
// other matrix has no rotor -- and a scaled one would give a wrong rotor silently -- so
// it is refused (std::invalid_argument).
//
// rotation_matrix(R) is its inverse, m[i][j] = e_i . rotate(e_j, R), for the rotation R
// describes (R is normalized). Rotors compose as their matrices do,
// rotation_matrix(R2 * R1) == rotation_matrix(R2) * rotation_matrix(R1); in the plane
// both products commute.
//
// polar_decomposition(A): a linear map split into a stretch and a turn, A = R S -- the
// right polar decomposition, stretch first,
//
//     A x = rotate(S x, R)        for every x,
//
// with R a rotor (scalar part >= 0) and S symmetric and positive semidefinite; the
// matrix acts on column vectors, as above. R is the rotation that maximizes
// tr(R^T A) = sum_k a_k . rotate(e_k, R), a_k = A e_k, which is c cos(theta) +
// s sin(theta) with (c, s) = (a00 + a11, a10 - a01): theta = atan2(s, c), the rotor of
// Z = a1 e1 + a2 e2 = c - s e12. S = R^T A, symmetrized (it is symmetric in exact
// arithmetic).
//
// A is the sum of a conformal part rho R and a symmetric traceless part N of eigenvalues
// +-sigma, so S = rho 1 + R^T N has the eigenvalues rho +- sigma and det A = rho^2 -
// sigma^2: for det A >= 0, S is positive semidefinite and (c, s) = 2 rho (cos(theta),
// sin(theta)) is at least |A| long (Frobenius norms). R is therefore unique for every A
// but zero, a rank of one included -- in 3D a rank below two leaves the turn open -- and
// a perturbation dA moves its angle by at most sqrt(2) |dA| / |A|.
//
// Refused (std::invalid_argument): det A < 0 beyond `tol` times |a1| |a2|, where no
// rotation leaves a positive semidefinite S -- the nearest rotation then still turns by
// atan2(a10 - a01, a00 + a11) -- and A = 0, where every rotation is as near
// (|(c, s)| not above `tol` times |a1| + |a2|).
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
inline MVec2d_E<T> get_rotor_from_matrix(std::array<std::array<T, 2>, 2> const& m,
                                         value_t tol = eps_congruent)
{
    Vec2d<T> const f1{m[0][0], m[1][0]}, f2{m[0][1], m[1][1]};
    if (!(std::abs(T(dot(f1, f1)) - T(1.0)) <= T(tol) &&
          std::abs(T(dot(f2, f2)) - T(1.0)) <= T(tol) &&
          std::abs(T(dot(f1, f2))) <= T(tol))) {
        throw std::invalid_argument(
            "get_rotor_from_matrix: the matrix is not orthonormal");
    }
    if (!(std::abs(T(wdg(f1, f2)) - T(1.0)) <= T(tol))) {
        throw std::invalid_argument(
            "get_rotor_from_matrix: the matrix is not right-handed");
    }
    // 2 + Z with Z = f1 e1 + f2 e2 = (m00 + m11) + (m01 - m10) e12, |Z| = 2
    return detail::ega2d_turn_rotor(T(f1.x + f2.y), T(f1.y - f2.x), T(2.0));
}

// the same for a matrix in foreign memory, by rows, by columns or with a stride
// (detail/ga_matrix_view.hpp)
template <typename E, typename Extents, typename Layout, typename Accessor>
    requires(hd::ga::detail::matrix_view<E, Extents, 2, 2>)
inline MVec2d_E<std::remove_cv_t<E>>
get_rotor_from_matrix(std::mdspan<E, Extents, Layout, Accessor> const& m,
                      value_t tol = eps_congruent)
{
    return get_rotor_from_matrix(hd::ga::detail::matrix_rows(m), tol);
}

template <typename T>
    requires(numeric_type<T>)
inline std::array<std::array<T, 2>, 2> rotation_matrix(MVec2d_E<T> const& R)
{
    MVec2d_E<T> const Rn = normalize(R);
    Vec2d<T> const f1 = rotate(Vec2d<T>{1.0, 0.0}, Rn);
    Vec2d<T> const f2 = rotate(Vec2d<T>{0.0, 1.0}, Rn);
    return {{{f1.x, f2.x}, {f1.y, f2.y}}};
}

template <typename T>
    requires(numeric_type<T>)
inline std::pair<MVec2d_E<T>, std::array<std::array<T, 2>, 2>>
polar_decomposition(std::array<std::array<T, 2>, 2> const& A, value_t tol = eps_congruent)
{
    std::array<Vec2d<T>, 2> const a{Vec2d<T>{A[0][0], A[1][0]},
                                    Vec2d<T>{A[0][1], A[1][1]}};
    T const n0 = T(nrm(a[0])), n1 = T(nrm(a[1]));
    // det A = a1 ^ a2, judged against Hadamard's bound |det A| <= |a1| |a2|
    if (!(T(wdg(a[0], a[1])) >= -T(tol) * n0 * n1)) {
        throw std::invalid_argument(
            "polar_decomposition: det A < 0, no rotation leaves a positive semidefinite "
            "stretch (the nearest rotation turns by atan2(a10 - a01, a00 + a11))");
    }
    T const c = A[0][0] + A[1][1];
    T const s = A[1][0] - A[0][1];
    T const r = std::sqrt(c * c + s * s);
    if (!(r > T(tol) * (n0 + n1))) {
        throw std::invalid_argument(
            "polar_decomposition: A = 0, the turn is not determined");
    }
    MVec2d_E<T> const R = detail::ega2d_turn_rotor(c, s, r);
    // S = R^T A: column k is a_k turned back, rotate(a_k, rev(R))
    std::array<std::array<T, 2>, 2> S{};
    MVec2d_E<T> const Ri = rev(R);
    for (size_t k = 0; k < 2; ++k) {
        Vec2d<T> const sk = rotate(a[k], Ri);
        S[0][k] = sk.x;
        S[1][k] = sk.y;
    }
    T const m = T(0.5) * (S[0][1] + S[1][0]);
    S[0][1] = m;
    S[1][0] = m;
    return {R, S};
}

// the same for a matrix in foreign memory, by rows, by columns or with a stride
// (detail/ga_matrix_view.hpp)
template <typename E, typename Extents, typename Layout, typename Accessor>
    requires(hd::ga::detail::matrix_view<E, Extents, 2, 2>)
inline std::pair<MVec2d_E<std::remove_cv_t<E>>,
                 std::array<std::array<std::remove_cv_t<E>, 2>, 2>>
polar_decomposition(std::mdspan<E, Extents, Layout, Accessor> const& A,
                    value_t tol = eps_congruent)
{
    return polar_decomposition(hd::ga::detail::matrix_rows(A), tol);
}

} // namespace hd::ga::ega
