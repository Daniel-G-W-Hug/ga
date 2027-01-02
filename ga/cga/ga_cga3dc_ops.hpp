#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "ga_cga3dc_ops_basics.hpp"
#include "ga_cga3dc_ops_products.hpp"

#include "../detail/ga_moebius_matrices.hpp" // how transform moves one object, and many

#include "../detail/type_t/ga_type3d.hpp" // Vec3d<T>: the Euclidean position and
                                          // direction arguments, and what the
                                          // position / direction accessors return

#include <cmath>       // dipole_points
#include <complex>     // exp/log/sqrt of regressive versors (central subalgebra = C)
#include <limits>      // get_translation zero-direction guard
#include <span>        // std::span (transform of many objects)
#include <stdexcept>   // dipole_points: the imaginary dipole
#include <type_traits> // std::type_identity_t
#include <utility>     // std::pair
#include <vector>      // std::vector (transform of many objects)

////////////////////////////////////////////////////////////////////////////////
// provides cga3dc geometric operations (layer under construction):
//
// - rexp()                  -> versor from a simple trivector generator
//                              (w.r.t. rgpr, closed form; throws non-simple)
// - rlog()                  -> principal generator of a simple-image motor
// - rsqrt()                 -> square root of such a motor
// - get_translation()       -> motor translating by (dx, dy, dz)
// - get_rotation()          -> motor rotating about a line by theta
// - get_dilation()          -> motor scaling by sigma about a point
// - get_transversion()      -> special conformal transformation motor
// - get_loxodromic()        -> two-fixed-point motor from a dipole
// - transform()             -> apply motor: sandwich M (v) u (v) rrev(M), to one
//                              object or to many at once
// - invert_on()             -> inversion in a sphere or plane (flector
//                              sandwich)
//
// Object construction (grade encodes the object kind: round point = vector,
// dipole / flat point = bivector, circle / line = trivector, sphere / plane =
// quadvector):
//
// - round_point3dc()        -> round point from center and radius (r = 0: the
//                              null-point embedding of a Euclidean point)
// - flat_point3dc()         -> flat point from a Euclidean position
// - sphere3dc()             -> sphere from center and radius
// - circle3dc()             -> circle from center, radius and normal (normalized)
// - dipole3dc()             -> dipole from center, radius and DIRECTION
// - line3dc()               -> line through a point with a direction
// - plane3dc()              -> plane from a normal (normalized) and origin distance
//   (each also as an overload taking EGA vec3d position/direction/normal)
//
// (the bulk/weight split, the part/center norms, unitize and cconj live in
// ga_cga3dc_ops_basics.hpp with the other algebras' norm layer; the radius
// norms are HERE because they need the product-layer rdot)
//
// - radius_nrm_sq()         -> the antidot square u (o) u = r^2 (signed:
//                              negative for imaginary radii)
// - radius_sq()             -> squared radius (radius_nrm_sq / round_weight^2)
// - radius()                -> the radius itself (throws: flat, or imaginary)
// - position()              -> the centre as a Euclidean vec3d (throws for a
//                              line or plane, which have no centre)
// - direction()             -> the object's characteristic direction as a
//                              Euclidean unit vector: the axis of a dipole,
//                              the direction of a line, the normal of a
//                              circle's plane or of a plane (ONE accessor,
//                              so mixed objects need no branch); throws for
//                              the kinds that have none
//
// Geometric properties of the round objects:
//
// - car()                   -> carrier: the lowest-dimensional flat containing u
// - ccr()                   -> cocarrier: the carrier of the antidual
// - cen()                   -> center as a round point (same position + radius)
// - con()                   -> container: the smallest sphere containing u
// - par()                   -> partner: same center/carrier, r^2 negated
// - att()                   -> attitude (direction content; removes the origin)
//
// Worked constructions:
//
// - dipole_points()         -> the two points of a dipole (the end of a meet chain)
// - two_link_ik3dc()        -> two-link inverse kinematics in a plane as a sphere meet
//
// - is_congruent()          -> same subspace up to a non-zero scalar factor
// - is_close()              -> same value within a RELATIVE tolerance
// - is_same_transform()     -> do two motors act as the same conformal map?
////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::cga {

// forward declarations of the object constructors used by the transformation
// builders (defined in the object-construction section below, which follows
// the canonical per-algebra ordering: transformations first, objects after)
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dc<T> flat_point3dc(T px, T py, T pz);
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec3dc<T> line3dc(T px, T py, T pz, T vx, T vy, T vz);
template <typename T>
    requires(numeric_type<T>)
inline QuadVec3dc<T> plane3dc(T nx, T ny, T nz, T d);
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec3dc<T> car(BiVec3dc<T> const& B);


////////////////////////////////////////////////////////////////////////////////
// exponential, logarithm and square root w.r.t. the regressive geometric
// product -- the versor side of the algebra: conformal transformations are
// applied as rgpr sandwiches, so their generators and roots live here.
//
// In the odd-dimensional cga3dc the regressive versors (motors) are ODD
// multivectors (the rgpr identity is the odd pseudoscalar I), and the
// exponential generators are TRIVECTORS (antigrade 2). The regressive square
// of a generator t is
//
//     rgpr(t, t) = alpha * I + rwdg(t, t)
//
// where the grade-1 part rwdg(t, t) measures NON-SIMPLICITY. For a SIMPLE
// generator (a blade: every line, circle and dual flat point is one) the
// square is purely central and the series sums in closed form,
//
//     rexp(t) = cosh(w) * I + (sinh(w)/w) * t,   w = sqrt(alpha)
//
// evaluated with complex arithmetic so the elliptic (alpha < 0), hyperbolic
// (alpha > 0) and parabolic (alpha = 0, translations: rexp(t) = I + t)
// branches come out of ONE formula (cosh(w) and sinh(w)/w are even in w, so
// the square-root branch is irrelevant). Non-simple generators (screws,
// loxodromics) are NOT covered yet -- exp throws for them; compose their
// motors as rgpr products of simple ones instead.
//
// rlog() returns the principal generator: w = log(cosh(w) + sinh(w)) from the
// pseudoscalar part and the root of rgpr(V, V) = sinh(w)^2 I, then
// t = V / (sinh(w)/w) with V the trivector part. It normalizes its
// input to a unit versor first and is restricted to motors in the image of the
// simple exp (vanishing vector part), throwing otherwise. At and beyond the far
// root (central part -I or below) it returns the generator of -M, the same
// transformation -- a full turn, or the far sheet of a translation or dilation.
// rsqrt(M) = rexp(rlog(M)/2).
// Near the far root, between its band and about 1e-2 rad from a full turn, the
// logarithm on the far sheet divides V by sinh(w)/w, which is small there, and so
// amplifies the rounding a versor carries: a rotation 2e-4 rad short of a full turn
// about a line 1 from the origin, built as a product of seven pieces, gets a generator
// whose non-simple part is that rounding, and rexp(rlog(M)) and rsqrt(M) refuse it.
// And a product of factors whose coefficients are far larger than its own -- such a
// rotation about a line 1e3 from the origin -- can carry a vector part above rlog's
// gauge, which is measured on the result; seen without fused multiply-add, on both
// sheets. Built exactly it is fine, and so is the near sheet of the first case: read
// such a motion through rlog(-M), the same transformation.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
inline MVec3dc_U<T> rexp(TriVec3dc<T> const& t)
{
    auto const sq = rgpr(t, t); // alpha * I + rwdg(t,t), central iff simple
    auto const nsp = gr1(sq);   // non-simplicity (vector) part
    T const alpha = T(gr5(sq));
    // component norm (the metric dot is not definite on the null directions)
    T const nsp_nrm = std::sqrt(nsp.x * nsp.x + nsp.y * nsp.y + nsp.z * nsp.z +
                                nsp.w * nsp.w + nsp.u * nsp.u);
    // judged against the rounding of the product's own terms, which is QUADRATIC in the
    // coefficients: until 2026-10-27 the gauge was |alpha| + 1, and a rotation about a
    // line 1e3 from the origin -- coefficients ~1e3, rounding ~1e-10 -- was refused as
    // non-simple
    if (nsp_nrm >
        T(1e3) * std::numeric_limits<T>::epsilon() * (detail::coeff_sq(t) + T(1.0))) {
        throw std::invalid_argument(
            "cga3dc exp: non-simple generator (rwdg(t,t) != 0) not supported -- "
            "compose motors of simple generators via rgpr instead");
    }
    std::complex<T> const z(alpha, T(0.0));
    std::complex<T> const w = std::sqrt(z);
    T const ch = std::cosh(w).real();
    T const sh_ow = (std::abs(alpha) > T(1e-4))
                        ? (std::sinh(w) / w).real()
                        : T(1.0) + alpha / T(6.0) + alpha * alpha / T(120.0);
    return MVec3dc_U<T>(Vec3dc<T>(T(0.0), T(0.0), T(0.0), T(0.0), T(0.0)), sh_ow * t,
                        PScalar3dc<T>(ch));
}

template <typename T>
    requires(numeric_type<T>)
inline TriVec3dc<T> rlog(MVec3dc_U<T> const& M_in)
{
    // the input as a UNIT versor, M rrev(M) = I -- as the PGA rlog unitizes. A versor at
    // another scale is the same transformation, but read as it stands its central part
    // is not cosh(w) (until 2026-10-27 such a translation was read as a rotation)
    T const sig = T(gr5(rgpr(M_in, rrev(M_in))));
    if (!(sig > T(0.0)))
        throw std::invalid_argument("cga3dc log: not a versor (M rrev(M) is not a "
                                    "positive multiple of I)");
    MVec3dc_U<T> M =
        (std::abs(sig - T(1.0)) <= T(4.0) * std::numeric_limits<T>::epsilon())
            ? M_in
            : MVec3dc_U<T>((T(1.0) / std::sqrt(sig)) * M_in);
    // THE FAR SHEET: M and -M are the same transformation. Where the central part
    // reaches -1 the principal logarithm is singular (a full turn, or the far sheet of
    // a translation: sinh(w)/w = 0), and below -1 it is complex (the far sheet of a
    // dilation); there the generator of -M is returned, as the PGA rlog does at its
    // far root. Until 2026-10-27 the first threw and the second returned a wrong
    // generator. The margin, the PGA rlog's 64 eps (the library's equality tolerance),
    // also takes a rotation within 7.5e-7 rad of a full turn to the near sheet, where its
    // logarithm is well conditioned (until 2026-10-28 it was 64 machine epsilons, a band
    // of 3.4e-7).
    if (T(gr5(M)) <= T(-1.0) + T(64.0) * eps) M = -M;
    // restricted to the image of the simple exp: vector part must vanish
    auto const v = gr1(M);
    T const v_nrm = std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z + v.w * v.w + v.u * v.u);
    // the same gauge as rexp's, for the same reason (the motor's coefficients grow with
    // the distance of its axis from the origin)
    if (v_nrm >
        T(1e3) * std::numeric_limits<T>::epsilon() * (detail::coeff_sq(M) + T(1.0))) {
        throw std::invalid_argument(
            "cga3dc log: motor outside the simple-generator image (non-zero "
            "vector part)");
    }
    std::complex<T> const c(T(gr5(M)), T(0.0)); // central part, cosh(w)
    TriVec3dc<T> const V = gr3(M);              // V = (sinh(w)/w) * t
    // w from BOTH parts (see the cga2dc rlog): sinh(w) is a square root of
    // rgpr(V, V) = sinh(w)^2 I, and w = log(cosh(w) + sinh(w)). Until 2026-10-28 w was
    // acosh(c), and a rotation 8e-7 short of a full turn was read 1.8e-3 rad off.
    std::complex<T> s = std::sqrt(std::complex<T>(T(gr5(rgpr(V, V))), T(0.0)));
    if (std::abs(c + s) < std::abs(c - s)) s = -s;
    std::complex<T> const w = std::log(c + s);
    std::complex<T> const w2 = w * w;
    std::complex<T> const sh_ow =
        (std::abs(w) > T(1e-2)) ? s / w : T(1.0) + w2 / T(6.0) + w2 * w2 / T(120.0);
    // singular exactly at the full-turn versors (central part -I); sh_ow is a
    // dimensionless series value of natural scale one, so the floor is absolute
    hd::ga::detail::check_normalization<T>(std::abs(sh_ow),
                                           "regressive logarithm (full-turn versor)");
    return T(1.0) / sh_ow.real() * V;
}

template <typename T>
    requires(numeric_type<T>)
inline MVec3dc_U<T> rsqrt(MVec3dc_U<T> const& M)
{
    return rexp(T(0.5) * rlog(M));
}


////////////////////////////////////////////////////////////////////////////////
// conformal transformations
//
// An odd unit versor (motor) M transforms any object with the regressive
// sandwich
//
//     u' = transform(u, M) = M (v) u (v) rrev(M)
//
// Reflections generalize to INVERSIONS in spheres (and planes, which are
// spheres through infinity): an anti-odd sandwich with the quadvector s,
//
//     u' = invert_on(u, s) = -( s (v) u (v) rrev(s) )
//
// (the leading minus is the flector-sandwich convention of the reference).
// Composing two inversions gives a motor: parallel planes -> translation,
// intersecting planes -> rotation about their meet line, concentric spheres
// -> dilation about their center.
//
// The named builders produce unit motors from the exponential (translation
// directly in the terminated parabolic form):
//
//     translation by d:            M = I + B,  B from the parabolic generator
//     rotation about a line by theta:  M = rexp( (theta/2) * unit line )
//     dilation about m by sigma:   M = rexp( delta * dual flat point at m ),
//                                  delta = -1/2 ln(sigma)
//
// Weights under sandwiches are homogeneous: a non-unit versor scales all
// image weights uniformly; normalize results with unitize() where a
// weight-one representative is needed.
////////////////////////////////////////////////////////////////////////////////

/////////////////////////////////////////////////////////////////////////////////////////
// apply a conformal motion, a translation, rotation, dilation or transversion or several
// of them, to an object X by a motor M: M ⟇ X ⟇ rrev(M), up to rounding in every form.
//
//     transform(X, M)                    one object
//     transform(objects, M)              a std::vector of them, in a new std::vector
//     transform(objects, M, out)         written into existing memory; out may be objects
//
// M is a unit motor (from get_translation, get_rotation, get_dilation, get_transversion
// or rexp); by another one the result is scaled by M ⟇ rrev(M), which an object's
// position does not feel.
//
// One object is moved by the motor as a 2 x 2 matrix of quaternions, the Moebius map
// x -> (a x + b) (c x + d)^-1 (detail::moebius_map3dc in ga_moebius_matrices.hpp): 104
// multiplications for a round point, a sphere or a plane where the two products take 336,
// 192 for a dipole, a circle or a line where they take 416.
// One motor for many objects: hand over all of them at once. The motor's matrix for that
// kind of object is then built once, and 25 multiplications per round point, sphere or
// plane, 100 per dipole, circle or line, are left. Measured by
// ga_test/utilities/bench_transformations.cpp.
/////////////////////////////////////////////////////////////////////////////////////////

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
HD_GA_FORCE_INLINE constexpr Vec3dc<std::common_type_t<T, U>>
transform(Vec3dc<T> const& v, MVec3dc_U<U> const& M)
{
    // computes M ⟇ v ⟇ rrev(M), i.e. gr1(rgpr(rgpr(M, v), rrev(M)))
    return detail::moebius_map3dc<std::common_type_t<T, U>>(M)(v);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
HD_GA_FORCE_INLINE constexpr BiVec3dc<std::common_type_t<T, U>>
transform(BiVec3dc<T> const& B, MVec3dc_U<U> const& M)
{
    // computes M ⟇ B ⟇ rrev(M), i.e. gr2(rgpr(rgpr(M, B), rrev(M)))
    return detail::moebius_map3dc<std::common_type_t<T, U>>(M)(B);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
HD_GA_FORCE_INLINE constexpr TriVec3dc<std::common_type_t<T, U>>
transform(TriVec3dc<T> const& t, MVec3dc_U<U> const& M)
{
    // computes M ⟇ t ⟇ rrev(M), i.e. gr3(rgpr(rgpr(M, t), rrev(M)))
    return detail::moebius_map3dc<std::common_type_t<T, U>>(M)(t);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
HD_GA_FORCE_INLINE constexpr QuadVec3dc<std::common_type_t<T, U>>
transform(QuadVec3dc<T> const& Q, MVec3dc_U<U> const& M)
{
    // computes M ⟇ Q ⟇ rrev(M), i.e. gr4(rgpr(rgpr(M, Q), rrev(M)))
    return detail::moebius_map3dc<std::common_type_t<T, U>>(M)(Q);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<Vec3dc<std::common_type_t<T, U>>>
transform(std::vector<Vec3dc<T>> const& vs, MVec3dc_U<U> const& M)
{
    // computes M ⟇ v ⟇ rrev(M) for every v: it is linear in v, so one matrix, M's, serves
    // all
    using ctype = std::common_type_t<T, U>;
    return detail::apply_to_all<Vec3dc<ctype>>(
        vs, detail::conformal_matrix3dc<ctype, Vec3dc<ctype>>(M));
}

template <typename T>
    requires(numeric_type<T>)
constexpr void transform(std::span<Vec3dc<std::type_identity_t<T>> const> vs,
                         MVec3dc_U<T> const& M,
                         std::span<Vec3dc<std::type_identity_t<T>>> out)
{
    // computes M ⟇ v ⟇ rrev(M) for every v: it is linear in v, so one matrix, M's, serves
    // all
    detail::apply_to_all(vs, detail::conformal_matrix3dc<T, Vec3dc<T>>(M), out,
                         "transform");
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<BiVec3dc<std::common_type_t<T, U>>>
transform(std::vector<BiVec3dc<T>> const& Bs, MVec3dc_U<U> const& M)
{
    // computes M ⟇ B ⟇ rrev(M) for every B: it is linear in B, so one matrix, M's, serves
    // all
    using ctype = std::common_type_t<T, U>;
    return detail::apply_to_all<BiVec3dc<ctype>>(
        Bs, detail::conformal_matrix_lines3dc<ctype, BiVec3dc<ctype>>(M));
}

template <typename T>
    requires(numeric_type<T>)
constexpr void transform(std::span<BiVec3dc<std::type_identity_t<T>> const> Bs,
                         MVec3dc_U<T> const& M,
                         std::span<BiVec3dc<std::type_identity_t<T>>> out)
{
    // computes M ⟇ B ⟇ rrev(M) for every B: it is linear in B, so one matrix, M's, serves
    // all
    detail::apply_to_all(Bs, detail::conformal_matrix_lines3dc<T, BiVec3dc<T>>(M), out,
                         "transform");
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<TriVec3dc<std::common_type_t<T, U>>>
transform(std::vector<TriVec3dc<T>> const& ts, MVec3dc_U<U> const& M)
{
    // computes M ⟇ t ⟇ rrev(M) for every t: it is linear in t, so one matrix, M's, serves
    // all
    using ctype = std::common_type_t<T, U>;
    return detail::apply_to_all<TriVec3dc<ctype>>(
        ts, detail::conformal_matrix_lines3dc<ctype, TriVec3dc<ctype>>(M));
}

template <typename T>
    requires(numeric_type<T>)
constexpr void transform(std::span<TriVec3dc<std::type_identity_t<T>> const> ts,
                         MVec3dc_U<T> const& M,
                         std::span<TriVec3dc<std::type_identity_t<T>>> out)
{
    // computes M ⟇ t ⟇ rrev(M) for every t: it is linear in t, so one matrix, M's, serves
    // all
    detail::apply_to_all(ts, detail::conformal_matrix_lines3dc<T, TriVec3dc<T>>(M), out,
                         "transform");
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr std::vector<QuadVec3dc<std::common_type_t<T, U>>>
transform(std::vector<QuadVec3dc<T>> const& Qs, MVec3dc_U<U> const& M)
{
    // computes M ⟇ Q ⟇ rrev(M) for every Q: it is linear in Q, so one matrix, M's, serves
    // all
    using ctype = std::common_type_t<T, U>;
    return detail::apply_to_all<QuadVec3dc<ctype>>(
        Qs, detail::conformal_matrix3dc<ctype, QuadVec3dc<ctype>>(M));
}

template <typename T>
    requires(numeric_type<T>)
constexpr void transform(std::span<QuadVec3dc<std::type_identity_t<T>> const> Qs,
                         MVec3dc_U<T> const& M,
                         std::span<QuadVec3dc<std::type_identity_t<T>>> out)
{
    // computes M ⟇ Q ⟇ rrev(M) for every Q: it is linear in Q, so one matrix, M's, serves
    // all
    detail::apply_to_all(Qs, detail::conformal_matrix3dc<T, QuadVec3dc<T>>(M), out,
                         "transform");
}

/////////////////////////////////////////////////////////////////////////////////////////
// invert an object in a sphere or a plane
/////////////////////////////////////////////////////////////////////////////////////////

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr Vec3dc<std::common_type_t<T, U>> invert_on(Vec3dc<T> const& v,
                                                     QuadVec3dc<U> const& s)
{
    return -gr1(rgpr(rgpr(s, v), rrev(s)));
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr BiVec3dc<std::common_type_t<T, U>> invert_on(BiVec3dc<T> const& B,
                                                       QuadVec3dc<U> const& s)
{
    return -gr2(rgpr(rgpr(s, B), rrev(s)));
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr TriVec3dc<std::common_type_t<T, U>> invert_on(TriVec3dc<T> const& t,
                                                        QuadVec3dc<U> const& s)
{
    return -gr3(rgpr(rgpr(s, t), rrev(s)));
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
constexpr QuadVec3dc<std::common_type_t<T, U>> invert_on(QuadVec3dc<T> const& Q,
                                                         QuadVec3dc<U> const& s)
{
    return -gr4(rgpr(rgpr(s, Q), rrev(s)));
}

// translation by (dx, dy, dz): parabolic, the exponential series terminates
// (generator = half the line at infinity dual to the direction; SIGN pinned
// by the tests)
template <typename T>
    requires(numeric_type<T>)
inline MVec3dc_U<T> get_translation(T dx, T dy, T dz)
{
    // exact two-plane form: reflection on the plane through the origin
    // followed by reflection on the parallel plane at half the distance
    T const n2 = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (n2 < std::numeric_limits<T>::epsilon()) {
        // a SMALL translation: the exponential series terminates, M = I + t with the
        // generator t linear in the displacement, so t is read off the translation by
        // the displacement scaled to a largest component of 1 and scaled back -- exact
        // to rounding, and clear of the square in n2, which underflows in float below
        // about 1e-19. A zero displacement is the identity. Until 2026-12-23 every
        // translation below machine epsilon (1.2e-7 in float) returned the identity.
        T const m = std::max({std::abs(dx), std::abs(dy), std::abs(dz)});
        if (m == T(0.0)) {
            return MVec3dc_U<T>(Vec3dc<T>{}, TriVec3dc<T>{}, PScalar3dc<T>(T(1.0)));
        }
        MVec3dc_U<T> const M1 = get_translation(dx / m, dy / m, dz / m);
        return MVec3dc_U<T>(Vec3dc<T>{}, m * gr3(M1), PScalar3dc<T>(T(1.0)));
    }
    T const nx = dx / n2, ny = dy / n2, nz = dz / n2;
    auto const M = rgpr(plane3dc(nx, ny, nz, T(0.5) * n2), plane3dc(nx, ny, nz, T(0.0)));
    MVec3dc_U<T> const R = gr1(M) + gr3(M) + gr5(M); // grades {3, 5}; assembled as mv_u
    // two planes of weight one make a UNIT versor, R rrev(R) = I: the form rexp produces
    // and rlog reads
    return R;
}

// rotation about the line through (px, py, pz) with direction (vx, vy, vz)
// by theta (right-handed about the direction for theta > 0); the generator is
// the unit line
template <typename T>
    requires(numeric_type<T>)
inline MVec3dc_U<T> get_rotation(T px, T py, T pz, T vx, T vy, T vz, T theta)
{
    // rgpr(l, l) = -|v|^2 I, so the line is unit with a unit direction. Only the zero
    // direction gives none: judged against the line's moment (until 2027-01-02), every
    // axis farther than about 3e7 |v| from the origin was refused, in float 1e3
    T const len = std::sqrt(vx * vx + vy * vy + vz * vz);
    hd::ga::detail::check_nonzero<T>(len, "rotation axis direction");
    auto const lu = line3dc(px, py, pz, vx / len, vy / len, vz / len);
    return rexp(TriVec3dc<T>(T(0.5) * theta * lu));
}

// dilation about (mx, my, mz) by the scale factor sigma > 0; the generator is
// the ANTIDUAL of the flat point at m (hyperbolic, regressive square +I; the
// antidual carries the star role in this library, as for the properties)
template <typename T>
    requires(numeric_type<T>)
inline MVec3dc_U<T> get_dilation(T mx, T my, T mz, T sigma)
{
    // sigma is a dimensionless ratio and must be POSITIVE (log(sigma) below), which
    // the unsigned comparison in check_normalization covers as well
    hd::ga::detail::check_normalization<T>(sigma, "dilation scale factor");
    T const delta = -T(0.5) * std::log(sigma);
    auto const g = antidual(flat_point3dc(mx, my, mz));
    return rexp(TriVec3dc<T>(delta * g));
}


// transversion (special conformal transformation) by (tx, ty, tz): the
// conjugate of a translation by the unit-sphere inversion,
//
//     x' = (x + x^2 t) / (1 + 2 t.x + t^2 x^2)
//
// built directly as the versor product s (v) T (v) s with the unit sphere s
// at the origin (an even flector conjugating the odd translation motor back
// to a motor)
template <typename T>
    requires(numeric_type<T>)
inline MVec3dc_U<T> get_transversion(T tx, T ty, T tz)
{
    auto const s = QuadVec3dc<T>(T(0.0), T(0.0), T(0.0), T(0.5), T(-1.0)); // unit sphere
    auto const Tm = get_translation(tx, ty, tz);
    auto const M = rgpr(rgpr(s, Tm), s);
    return gr1(M) + gr3(M) + gr5(M);
}

// loxodromic motor about the two surface points of the (unitized) dipole d:
// rotation by phi about the carrier line combined with the hyperbolic motion
// of rapidity delta that flows from one dipole point to the other (both fix
// the two points). The generator phi/2 * l - delta * h is NON-simple, but its
// two parts commute, so the motor is the product of the two SIMPLE
// exponentials:
//
//     M = rexp( (phi/2) * l ) (v) rexp( -delta * h )
//
// with l the unit carrier line and h = antidual(d) normalized to rgpr(h,h) = +I.
// The minus sign makes a POSITIVE delta flow towards the dipole point
// center + r * direction (the names of dipole3dc): for the dipole with the
// points (0, 0, +-1) the equator point (1, 0, 0) moves to
// (sech(2 delta), 0, tanh(2 delta)). Equivalently, the hyperbolic factor is
// rexp(+delta * h') with h' = dual(d) normalized the same way, since
// antidual = -dual in cga3dc.
template <typename T>
    requires(numeric_type<T>)
inline MVec3dc_U<T> get_loxodromic(BiVec3dc<T> const& d, T phi, T delta)
{
    auto const du = unitize(d);
    // elliptic part: the unit carrier line of the dipole
    auto const l = car(du);
    auto const sql = rgpr(l, l);
    T const al = T(gr5(sql));
    hd::ga::detail::check_invertible<T>(al, hd::ga::detail::coeff_sq(l),
                                        "dipole carrier line");
    auto const lu = T(1.0) / std::sqrt(-al) * l;
    // hyperbolic part: the antidual of the dipole (fixes the same two points)
    auto const h = antidual(du);
    auto const sqh = rgpr(h, h);
    T const ah = T(gr5(sqh));
    hd::ga::detail::check_invertible<T>(ah, hd::ga::detail::coeff_sq(h),
                                        "dipole antidual");
    auto const hu = T(1.0) / std::sqrt(ah) * h;
    return rgpr(rexp(TriVec3dc<T>(T(0.5) * phi * lu)), rexp(TriVec3dc<T>(-delta * hu)));
}


////////////////////////////////////////////////////////////////////////////////
// geometric object construction
//
// The round objects and their component semantics (the object kind is
// encoded in the grade): round point (vector), dipole (bivector), circle
// (trivector), sphere (quadvector); the flats are the rounds through the
// point at infinity: flat point (bivector), line (trivector), plane
// (quadvector).
//
// The circle and the dipole are meets (rwdg) of a sphere with a plane and a line, so
// their component forms follow from the generated products; the line and the plane are
// written by their coefficients. The orientation conventions are pinned in the tests.
//
// DIRECTIONAL ARGUMENTS (one rule, both algebras). Every constructor that
// takes a direction is given the object's OWN direction -- its attitude --
// and never a normal, except where the object IS a hyperplane, whose defining
// datum is a normal and nothing else:
//
//     direction:  dipole2dc, line2dc, dipole3dc, line3dc   (1-dimensional)
//     normal:     plane3dc, and circle3dc for its plane    (hyperplane datum)
//
// In the plane a line is both 1-dimensional and of codimension one, and the
// direction wins -- matching the pga2dp bivector basis, which was chosen so a
// line's components run ALONG the line (the force convention) rather than
// normal to it. The rule is stated as one checkable invariant:
//
//     direction(u) returns the constructor's directional argument, normalized
//
// with a positive sign, for every object above (plane3dc and circle3dc: the
// normal). direction() reads the Euclidean part of att(u) without unitize(),
// which refuses the flats; att(unitize(u)) itself also carries a position-
// dependent e_inf component for a dipole or a circle. Each constructor's
// orientation is fixed to satisfy it, and the test suite pins it per object.
////////////////////////////////////////////////////////////////////////////////

// round point with center (px, py, pz) and radius r (unitized: origin weight
// 1); r = 0 gives the null-point embedding q with q * q = 0
template <typename T>
    requires(numeric_type<T>)
constexpr Vec3dc<T> round_point3dc(T px, T py, T pz, T r)
{
    return Vec3dc<T>(px, py, pz, T(1.0), T(0.5) * (px * px + py * py + pz * pz + r * r));
}

// flat point at Euclidean position (px, py, pz) (unitized), reference (4.25):
// p = px e15 + py e25 + pz e35 + e45 -- POSITIVE components, the pga3dp point lifted
// by the point at infinity, P ^ e5, as flat_point2dc is P ^ e4 (the 3d reference
// blade order matches this library directly; the 2d reference writes its blades with
// the point at infinity first and so differs by a sign); equals the carrier of the
// round point at the same position, car(round_point3dc(p, r)) == flat_point3dc(p)
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dc<T> flat_point3dc(T px, T py, T pz)
{
    return BiVec3dc<T>(T(0.0), T(0.0), T(0.0), T(0.0), T(0.0), T(0.0), px, py, pz,
                       T(1.0));
}

// sphere with center (px, py, pz) and radius r, round weight -1 as for circle2dc: the
// codim-1 round object is the dual of sigma = p + e4 + (p^2 - r^2)/2 e5, so r^2 enters
// with the OPPOSITE sign vs. the round point, and the metric's e4 . e5 = -1 makes the
// dual of the e4 part negative (dual(e4) == -e1234). It equals the container,
// sphere3dc(p, r) == con(round point); unitize() returns its negative (round weight +1),
// with cen(), position() and radius_sq() unchanged
template <typename T>
    requires(numeric_type<T>)
constexpr QuadVec3dc<T> sphere3dc(T px, T py, T pz, T r)
{
    return -antidual(
        Vec3dc<T>(px, py, pz, T(1.0), T(0.5) * (px * px + py * py + pz * pz - r * r)));
}

// line through p = (px, py, pz) with direction v = (vx, vy, vz): the join of two round
// points on it, at p and at p + v, with the point at infinity,
//
//     v.x e415 + v.y e425 + v.z e435 + m.x e235 + m.y e315 + m.z e125,   m = p x v
//
// written by its coefficients, since computed as the join it loses digits with the square
// of the distance: v is then the difference of the two points, and the small moment of a
// line that passes near the origin is left of products of the size of p^2. What is left
// of m along v by rounding is taken out, which makes the line a blade to rounding of its
// OWN coefficients: rexp() refuses a generator that is none. Until 2027-01-02 the line
// was the join: a point near an axis 1e6 from the origin came out of get_rotation() 4e-5
// beside its place, and axes that point at the origin from 1e3 away were mostly refused.
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec3dc<T> line3dc(T px, T py, T pz, T vx, T vy, T vz)
{
    T mx = py * vz - pz * vy, my = pz * vx - px * vz, mz = px * vy - py * vx;
    T const v_sq = vx * vx + vy * vy + vz * vz;
    if (v_sq > T(0.0)) { // no direction, no line: all coefficients are zero then
        T const along = (mx * vx + my * vy + mz * vz) / v_sq;
        mx -= along * vx;
        my -= along * vy;
        mz -= along * vz;
    }
    return TriVec3dc<T>(vx, vy, vz, mx, my, mz, T(0.0), T(0.0), T(0.0), T(0.0));
}

// plane with normal (nx, ny, nz) and signed origin distance d, the points n . x = d for
// a unit normal, at flat weight one:
//
//     n.x e4235 + n.y e4315 + n.z e4125 - d e3215
//
// A normal of any other length is normalized first, and d stays the distance: (0, 0, 2)
// with d = 1 is the plane z = 1 (until 2026-12-03 the normal was taken as given, and it
// was z = 2), and the plane a . x = c is plane3dc(a, c / |a|). A zero normal is refused.
// Until 2026-12-28 the plane was joined from three of its points and kept the weight of
// that join, 0.19 to 1 depending on the normal.
template <typename T>
    requires(numeric_type<T>)
inline QuadVec3dc<T> plane3dc(T nx, T ny, T nz, T d)
{
    T const n_len = std::sqrt(nx * nx + ny * ny + nz * nz);
    hd::ga::detail::check_nonzero<T>(n_len, "plane3dc normal");
    return QuadVec3dc<T>(nx / n_len, ny / n_len, nz / n_len, -d, T(0.0));
}

// circle with center (px, py, pz), radius r and normal (nx, ny, nz) of its plane, of any
// non-zero length (normalized, as in plane3dc): the meet of the sphere with the plane
// through the center, at round weight one; negated so that att() recovers the requested
// normal with POSITIVE sign
template <typename T>
    requires(numeric_type<T>)
inline TriVec3dc<T> circle3dc(T px, T py, T pz, T r, T nx_in, T ny_in, T nz_in)
{
    T const n_len = std::sqrt(nx_in * nx_in + ny_in * ny_in + nz_in * nz_in);
    hd::ga::detail::check_nonzero<T>(n_len, "circle3dc normal");
    T const nx = nx_in / n_len, ny = ny_in / n_len, nz = nz_in / n_len;
    T const d = px * nx + py * ny + pz * nz;
    return -rwdg(sphere3dc(px, py, pz, r), plane3dc(nx, ny, nz, d));
}

// dipole with center (px, py, pz), radius r and unit DIRECTION (nx, ny, nz)
// (the two points lie at center +/- r * direction): the meet of the sphere
// with the line through the center ALONG that direction; negated so that att()
// recovers the requested direction with POSITIVE sign, as dipole2dc does
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dc<T> dipole3dc(T px, T py, T pz, T r, T nx, T ny, T nz)
{
    return -rwdg(sphere3dc(px, py, pz, r), line3dc(px, py, pz, nx, ny, nz));
}

// vector-taking overloads: the same constructors with the Euclidean position,
// direction and normal given as EGA vectors instead of loose components --
// position() and the direction accessors return those, so a construction chain
// can be written without unpacking coordinates in between
template <typename T>
    requires(numeric_type<T>)
constexpr Vec3dc<T> round_point3dc(Vec3d<T> const& p, T r)
{
    return round_point3dc(p.x, p.y, p.z, r);
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dc<T> flat_point3dc(Vec3d<T> const& p)
{
    return flat_point3dc(p.x, p.y, p.z);
}

template <typename T>
    requires(numeric_type<T>)
constexpr QuadVec3dc<T> sphere3dc(Vec3d<T> const& p, T r)
{
    return sphere3dc(p.x, p.y, p.z, r);
}

template <typename T>
    requires(numeric_type<T>)
constexpr TriVec3dc<T> line3dc(Vec3d<T> const& p, Vec3d<T> const& dir)
{
    return line3dc(p.x, p.y, p.z, dir.x, dir.y, dir.z);
}

// the normal is the plane's defining datum -- see the directional-argument
// rule at the head of this section
template <typename T>
    requires(numeric_type<T>)
inline QuadVec3dc<T> plane3dc(Vec3d<T> const& n, T d)
{
    return plane3dc(n.x, n.y, n.z, d);
}

template <typename T>
    requires(numeric_type<T>)
inline TriVec3dc<T> circle3dc(Vec3d<T> const& p, T r, Vec3d<T> const& n)
{
    return circle3dc(p.x, p.y, p.z, r, n.x, n.y, n.z);
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dc<T> dipole3dc(Vec3d<T> const& p, T r, Vec3d<T> const& dir)
{
    return dipole3dc(p.x, p.y, p.z, r, dir.x, dir.y, dir.z);
}


////////////////////////////////////////////////////////////////////////////////
// radius norm and squared radius
//
// The radius norm square is the ANTIDOT square u (o) u = rdot(u, u) = r^2 (for
// a unitized object; the dot square gives dot(u, u) = -r^2). It is SIGNED:
// negative values mean an imaginary radius (e.g. the meet of two
// non-intersecting spheres), so no square root is taken here. A vanishing
// ROUND WEIGHT is different from a negative radius and throws instead: it
// means the object has no radius at all -- every flat has none, and so does
// a degenerate meet that is NOT flat (two CONCENTRIC spheres, whose meet
// keeps a round bulk). That guard is unconditional; leaving it to the
// _HD_GA_EXTENDED_TEST_DIV_BY_ZERO check would return +/-inf in an ordinary
// build, which a caller's `radius_sq(m) < 0` sign test reads as a clean
// miss. These live in
// the geometric layer (not in ops_basics with the other norms) because rdot is
// a product-layer operation.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr T radius_nrm_sq(Vec3dc<T> const& v)
{
    return T(rdot(v, v));
}

template <typename T>
    requires(numeric_type<T>)
constexpr T radius_nrm_sq(BiVec3dc<T> const& B)
{
    return T(rdot(B, B));
}

template <typename T>
    requires(numeric_type<T>)
constexpr T radius_nrm_sq(TriVec3dc<T> const& t)
{
    return T(rdot(t, t));
}

template <typename T>
    requires(numeric_type<T>)
constexpr T radius_nrm_sq(QuadVec3dc<T> const& Q)
{
    return T(rdot(Q, Q));
}

// squared radius of a round object of any weight (throws for flat objects,
// whose round weight is zero)
// HINT: radius_sq()/unitize() cannot be constexpr due to the checks for
//       division by zero which might throw

template <typename T>
    requires(numeric_type<T>)
inline T radius_sq(Vec3dc<T> const& v)
{
    T const wn_sq = round_weight_nrm_sq(v);
    if (wn_sq == T(0.0))
        throw std::runtime_error(
            "radius_sq: no round weight (flat, or a degenerate meet) -- no radius");
    hd::ga::detail::check_invertible<T>(wn_sq, hd::ga::detail::coeff_sq(v),
                                        "round point (round weight)");
    return radius_nrm_sq(v) / wn_sq;
}

template <typename T>
    requires(numeric_type<T>)
inline T radius_sq(BiVec3dc<T> const& B)
{
    T const wn_sq = round_weight_nrm_sq(B);
    if (wn_sq == T(0.0))
        throw std::runtime_error(
            "radius_sq: no round weight (flat, or a degenerate meet) -- no radius");
    hd::ga::detail::check_invertible<T>(wn_sq, hd::ga::detail::coeff_sq(B),
                                        "dipole (round weight)");
    return radius_nrm_sq(B) / wn_sq;
}

template <typename T>
    requires(numeric_type<T>)
inline T radius_sq(TriVec3dc<T> const& t)
{
    T const wn_sq = round_weight_nrm_sq(t);
    if (wn_sq == T(0.0))
        throw std::runtime_error(
            "radius_sq: no round weight (flat, or a degenerate meet) -- no radius");
    hd::ga::detail::check_invertible<T>(wn_sq, hd::ga::detail::coeff_sq(t),
                                        "circle (round weight)");
    return radius_nrm_sq(t) / wn_sq;
}

template <typename T>
    requires(numeric_type<T>)
inline T radius_sq(QuadVec3dc<T> const& Q)
{
    T const wn_sq = round_weight_nrm_sq(Q);
    if (wn_sq == T(0.0))
        throw std::runtime_error(
            "radius_sq: no round weight (flat, or a degenerate meet) -- no radius");
    hd::ga::detail::check_invertible<T>(wn_sq, hd::ga::detail::coeff_sq(Q),
                                        "sphere (round weight)");
    return radius_nrm_sq(Q) / wn_sq;
}

// scale a round object so its round weight norm becomes one (sign preserved;
// throws for flat objects)


////////////////////////////////////////////////////////////////////////////////
// geometric properties of the round objects
//
// All are defined coordinate-free over the products already in place (the
// dimension-free defining equations of the reference; the odd-dimensional
// cga3dc has the singular antidual in the star role):
//
//     car(u) = u ^ e5                    (grade k -> k+1; annihilates the flat
//                                         part, lifts the round part)
//     ccr(u) = antidual(u) ^ e5          (= car of the antidual)
//     cen(u) = rwdg( ccr(u), u )         (center as a ROUND POINT: position
//                                         AND radius of u)
//     con(u) = u ^ antidual( car(u) )    (smallest sphere containing u)
//     par(u) = (-1)^(gr(u)+1) rwdg( con(antidual(u)), car(u) )
//                                        (same center + carrier, r^2 negated;
//                                         u . par(u) = 0 always)
//     att(u) = rwdg( u, cmpl(e4) )       (removes the origin content; for a
//                                         dipole: carrier direction + weight)
//
// The wedge with e5 is taken on the RIGHT, matching this library's trailing
// infinity-blade ordering (the same convention the reference uses for its
// own trailing ordering).
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dc<T> car(Vec3dc<T> const& v)
{
    return wdg(v, Vec3dc<T>(T(0.0), T(0.0), T(0.0), T(0.0), T(1.0)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr TriVec3dc<T> car(BiVec3dc<T> const& B)
{
    return wdg(B, Vec3dc<T>(T(0.0), T(0.0), T(0.0), T(0.0), T(1.0)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr QuadVec3dc<T> car(TriVec3dc<T> const& t)
{
    return wdg(t, Vec3dc<T>(T(0.0), T(0.0), T(0.0), T(0.0), T(1.0)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr PScalar3dc<T> car(QuadVec3dc<T> const& Q)
{
    return wdg(Q, Vec3dc<T>(T(0.0), T(0.0), T(0.0), T(0.0), T(1.0)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr PScalar3dc<T> ccr(Vec3dc<T> const& v)
{
    return car(antidual(v));
}

template <typename T>
    requires(numeric_type<T>)
constexpr QuadVec3dc<T> ccr(BiVec3dc<T> const& B)
{
    return car(antidual(B));
}

template <typename T>
    requires(numeric_type<T>)
constexpr TriVec3dc<T> ccr(TriVec3dc<T> const& t)
{
    return car(antidual(t));
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dc<T> ccr(QuadVec3dc<T> const& Q)
{
    return car(antidual(Q));
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec3dc<T> cen(Vec3dc<T> const& v)
{
    return rwdg(ccr(v), v);
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec3dc<T> cen(BiVec3dc<T> const& B)
{
    return rwdg(ccr(B), B);
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec3dc<T> cen(TriVec3dc<T> const& t)
{
    return rwdg(ccr(t), t);
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec3dc<T> cen(QuadVec3dc<T> const& Q)
{
    return rwdg(ccr(Q), Q);
}

template <typename T>
    requires(numeric_type<T>)
constexpr QuadVec3dc<T> con(Vec3dc<T> const& v)
{
    return wdg(v, antidual(car(v)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr QuadVec3dc<T> con(BiVec3dc<T> const& B)
{
    return wdg(B, antidual(car(B)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr QuadVec3dc<T> con(TriVec3dc<T> const& t)
{
    return wdg(t, antidual(car(t)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr QuadVec3dc<T> con(QuadVec3dc<T> const& Q)
{
    return wdg(Q, antidual(car(Q)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec3dc<T> par(Vec3dc<T> const& v)
{
    // gr = 1: sign +1
    return rwdg(con(antidual(v)), car(v));
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dc<T> par(BiVec3dc<T> const& B)
{
    // gr = 2: sign -1
    return T(-1.0) * rwdg(con(antidual(B)), car(B));
}

template <typename T>
    requires(numeric_type<T>)
constexpr TriVec3dc<T> par(TriVec3dc<T> const& t)
{
    // gr = 3: sign +1
    return rwdg(con(antidual(t)), car(t));
}

template <typename T>
    requires(numeric_type<T>)
constexpr QuadVec3dc<T> par(QuadVec3dc<T> const& Q)
{
    // gr = 4: sign -1
    return T(-1.0) * rwdg(con(antidual(Q)), car(Q));
}

template <typename T>
    requires(numeric_type<T>)
constexpr Scalar3dc<T> att(Vec3dc<T> const& v)
{
    return rwdg(v, cmpl(Vec3dc<T>(T(0.0), T(0.0), T(0.0), T(1.0), T(0.0))));
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec3dc<T> att(BiVec3dc<T> const& B)
{
    return rwdg(B, cmpl(Vec3dc<T>(T(0.0), T(0.0), T(0.0), T(1.0), T(0.0))));
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dc<T> att(TriVec3dc<T> const& t)
{
    return rwdg(t, cmpl(Vec3dc<T>(T(0.0), T(0.0), T(0.0), T(1.0), T(0.0))));
}

template <typename T>
    requires(numeric_type<T>)
constexpr TriVec3dc<T> att(QuadVec3dc<T> const& Q)
{
    return rwdg(Q, cmpl(Vec3dc<T>(T(0.0), T(0.0), T(0.0), T(1.0), T(0.0))));
}


////////////////////////////////////////////////////////////////////////////////
// Euclidean accessors: radius and position
//
// The layers above return conformal elements -- cen(u) is a round point, not a
// position, and radius_sq(u) is the signed square. These two read the plain
// Euclidean quantity out, which is what application code wants at the end of a
// construction chain.
//
// radius(u) is sqrt(radius_sq(u)) and rejects the two cases where a radius
// does not exist, both geometry rather than defects: a FLAT object has none
// (its round weight vanishes), and an IMAGINARY round has radius_sq < 0 --
// the meet of two spheres that do not reach each other. Both throw, and the
// flat case is tested with is_flat() rather than left to radius_sq's own
// division guard, which is compiled out unless _HD_GA_EXTENDED_TEST_DIV_BY_ZERO
// is defined -- there radius_sq(flat) is inf, so the throw must not depend on
// it. Where a meet may miss, test the SIGN of radius_sq first, as
// dipole_points does; radius_sq is the application-level quantity throughout
// (weight-independent and signed), radius_nrm_sq only the primitive under it.
//
// position(u) is the centre as a Euclidean vector. For a round object it is
// cen(u) with the round weight divided out. A FLAT POINT also has a position,
// but carries it in the flat part instead, so the two are selected by
// is_flat(); a line and a plane have no centre at all and throw.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
inline T radius(Vec3dc<T> const& v)
{
    // the precondition of radius_sq is a non-zero round weight. Every flat
    // object has none, and so does a degenerate meet that is NOT flat (two
    // concentric spheres), so guard the divisor itself rather than is_flat.
    if (round_weight_nrm_sq(v) == T(0.0))
        throw std::runtime_error(
            "radius: no round weight (flat, or a degenerate meet) -- no radius");
    T const r_sq = radius_sq(v);
    if (r_sq < T(0.0))
        throw std::runtime_error("radius: imaginary radius, test radius_sq first");
    return std::sqrt(r_sq);
}

template <typename T>
    requires(numeric_type<T>)
inline T radius(BiVec3dc<T> const& B)
{
    // the precondition of radius_sq is a non-zero round weight. Every flat
    // object has none, and so does a degenerate meet that is NOT flat (two
    // concentric spheres), so guard the divisor itself rather than is_flat.
    if (round_weight_nrm_sq(B) == T(0.0))
        throw std::runtime_error(
            "radius: no round weight (flat, or a degenerate meet) -- no radius");
    T const r_sq = radius_sq(B);
    if (r_sq < T(0.0))
        throw std::runtime_error("radius: imaginary radius, test radius_sq first");
    return std::sqrt(r_sq);
}

template <typename T>
    requires(numeric_type<T>)
inline T radius(TriVec3dc<T> const& t)
{
    // the precondition of radius_sq is a non-zero round weight. Every flat
    // object has none, and so does a degenerate meet that is NOT flat (two
    // concentric spheres), so guard the divisor itself rather than is_flat.
    if (round_weight_nrm_sq(t) == T(0.0))
        throw std::runtime_error(
            "radius: no round weight (flat, or a degenerate meet) -- no radius");
    T const r_sq = radius_sq(t);
    if (r_sq < T(0.0))
        throw std::runtime_error("radius: imaginary radius, test radius_sq first");
    return std::sqrt(r_sq);
}

template <typename T>
    requires(numeric_type<T>)
inline T radius(QuadVec3dc<T> const& Q)
{
    // the precondition of radius_sq is a non-zero round weight. Every flat
    // object has none, and so does a degenerate meet that is NOT flat (two
    // concentric spheres), so guard the divisor itself rather than is_flat.
    if (round_weight_nrm_sq(Q) == T(0.0))
        throw std::runtime_error(
            "radius: no round weight (flat, or a degenerate meet) -- no radius");
    T const r_sq = radius_sq(Q);
    if (r_sq < T(0.0))
        throw std::runtime_error("radius: imaginary radius, test radius_sq first");
    return std::sqrt(r_sq);
}

// the centre of a round object as a Euclidean position

template <typename T>
    requires(numeric_type<T>)
inline Vec3d<T> position(Vec3dc<T> const& v)
{
    if (is_flat(v)) throw std::runtime_error("position: the point at infinity has none");
    auto const c = cen(v);
    if (c.w == T(0.0)) throw std::runtime_error("position: no round weight -- no centre");
    hd::ga::detail::check_unitization<T>(std::abs(c.w), "round object (round weight)");
    return Vec3d<T>(c.x / c.w, c.y / c.w, c.z / c.w);
}

// grade 2 carries both kinds and BOTH have a position: the dipole its centre,
// the flat point itself -- the latter held in the flat bulk over the flat weight
template <typename T>
    requires(numeric_type<T>)
inline Vec3d<T> position(BiVec3dc<T> const& B)
{
    if (is_flat(B)) {
        hd::ga::detail::check_unitization<T>(std::abs(B.pw), "flat point (flat weight)");
        return Vec3d<T>(B.px / B.pw, B.py / B.pw, B.pz / B.pw);
    }
    auto const c = cen(B);
    if (c.w == T(0.0)) throw std::runtime_error("position: no round weight -- no centre");
    hd::ga::detail::check_unitization<T>(std::abs(c.w), "round object (round weight)");
    return Vec3d<T>(c.x / c.w, c.y / c.w, c.z / c.w);
}

template <typename T>
    requires(numeric_type<T>)
inline Vec3d<T> position(TriVec3dc<T> const& t)
{
    if (is_flat(t)) throw std::runtime_error("position: a line has no centre");
    auto const c = cen(t);
    if (c.w == T(0.0)) throw std::runtime_error("position: no round weight -- no centre");
    hd::ga::detail::check_unitization<T>(std::abs(c.w), "round object (round weight)");
    return Vec3d<T>(c.x / c.w, c.y / c.w, c.z / c.w);
}

template <typename T>
    requires(numeric_type<T>)
inline Vec3d<T> position(QuadVec3dc<T> const& Q)
{
    if (is_flat(Q)) throw std::runtime_error("position: a plane has no centre");
    auto const c = cen(Q);
    if (c.w == T(0.0)) throw std::runtime_error("position: no round weight -- no centre");
    hd::ga::detail::check_unitization<T>(std::abs(c.w), "round object (round weight)");
    return Vec3d<T>(c.x / c.w, c.y / c.w, c.z / c.w);
}


////////////////////////////////////////////////////////////////////////////////
// direction: the object's characteristic direction as a Euclidean unit vector
//
// ONE accessor for what is a direction on the 1-dimensional objects and a
// normal on the hyperplanes, so a loop over mixed objects needs no branch on
// the kind. It is the inverse of the constructors' directional argument
// (equation: att carries it, see the directional-argument rule above):
//
//     dipole   -> its axis          circle  -> its plane's normal
//     line     -> its direction     plane   -> its normal
//
// and it throws for the objects that have none: a round point, a flat point
// and a sphere. Both branches of a shared grade are served -- at grade 3 a
// line gives a direction and a circle a normal -- which is what is_flat() is
// consulted for.
//
// The attitude is read WITHOUT unitize(): unitize divides by the round weight,
// which vanishes on every flat, so it returns NaN for exactly the line and
// plane cases this must serve. Normalising the extracted vector removes the
// object's weight instead, and works for both kinds.
////////////////////////////////////////////////////////////////////////////////

// The normalisation is written out in each overload rather than factored into
// a helper: a free helper here would be scanned into the language bindings as
// public API, and a nested cga::detail to hide it would SHADOW hd::ga::detail,
// whose check_normalization etc. are used unqualified throughout this file.

// grade 2: a dipole has an axis; a flat point has no direction
template <typename T>
    requires(numeric_type<T>)
inline Vec3d<T> direction(BiVec3dc<T> const& B)
{
    if (is_flat(B)) throw std::runtime_error("direction: a flat point has none");
    auto const a = att(B);
    T const n = std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z);
    if (n == T(0.0)) throw std::runtime_error("direction: the object has none");
    return Vec3d<T>(a.x / n, a.y / n, a.z / n);
}

// grade 3: a line gives its direction, a circle the normal of its plane
template <typename T>
    requires(numeric_type<T>)
inline Vec3d<T> direction(TriVec3dc<T> const& t)
{
    auto const a = att(t);
    T const x = is_flat(t) ? a.px : a.mx; // line: direction / circle: normal
    T const y = is_flat(t) ? a.py : a.my;
    T const z = is_flat(t) ? a.pz : a.mz;
    T const n = std::sqrt(x * x + y * y + z * z);
    if (n == T(0.0)) throw std::runtime_error("direction: the object has none");
    return Vec3d<T>(x / n, y / n, z / n);
}

// grade 4: a plane gives its normal; a sphere has no direction
template <typename T>
    requires(numeric_type<T>)
inline Vec3d<T> direction(QuadVec3dc<T> const& Q)
{
    if (!is_flat(Q)) throw std::runtime_error("direction: a sphere has none");
    auto const a = att(Q);
    T const n = std::sqrt(a.mx * a.mx + a.my * a.my + a.mz * a.mz);
    if (n == T(0.0)) throw std::runtime_error("direction: the object has none");
    return Vec3d<T>(a.mx / n, a.my / n, a.mz / n);
}


////////////////////////////////////////////////////////////////////////////////
// worked constructions: the points of a dipole, two-link inverse kinematics
////////////////////////////////////////////////////////////////////////////////

// the two points of a dipole d, with d unitized:
//
//     p_pm = cen(d) +/- sqrt(radius_sq(d)) * att(d)
//
// returned as null points of unit weight (round_point3dc(x, y, z, 0)). The end of
// a meet chain (sphere v sphere v plane, sphere v line): the sign of radius_sq(d)
// decides beforehand whether real points exist, so an imaginary dipole (radius_sq
// < 0) throws -- test the sign first where the meet may miss. A flat object has no
// round weight and throws in radius_sq.
template <typename T>
    requires(numeric_type<T>)
inline std::pair<Vec3dc<T>, Vec3dc<T>> dipole_points(BiVec3dc<T> const& d)
{
    T const r_sq = radius_sq(d);
    if (r_sq < T(0.0))
        throw std::runtime_error("dipole_points: imaginary dipole, no real points");
    auto const du = unitize(d);
    auto const c = cen(du);
    auto const a = att(du);
    T const r = std::sqrt(r_sq);
    T const cx = c.x / c.w, cy = c.y / c.w, cz = c.z / c.w; // center at weight one
    return {round_point3dc(cx + r * a.x, cy + r * a.y, cz + r * a.z, T(0.0)),
            round_point3dc(cx - r * a.x, cy - r * a.y, cz - r * a.z, T(0.0))};
}

// two-link inverse kinematics in a given plane as a sphere meet (the elbow of an
// RRR arm whose links lie in a plane through the shoulder, Lynch & Park 6.1.1): the
// joint between a link of length L1 from the base point b and a link of length L2
// to the tip point t lies on both spheres and in the arm plane, so
//
//     j_pm = dipole_points( sphere3dc(b, L1) v sphere3dc(t, L2) v plane )
//
// are the two configurations (elbow up / elbow down). The sphere meet is the circle
// of all joint positions; the plane picks the two of that circle. No discriminant is
// formed and no branch is taken; an unreachable tip makes the dipole imaginary,
// which throws -- test radius_sq of the meet first where reach is in question.
template <typename T>
    requires(numeric_type<T>)
inline std::pair<Vec3dc<T>, Vec3dc<T>>
two_link_ik3dc(T bx, T by, T bz, T tx, T ty, T tz, T L1, T L2, QuadVec3dc<T> const& plane)
{
    return dipole_points(
        rwdg(rwdg(sphere3dc(bx, by, bz, L1), sphere3dc(tx, ty, tz, L2)), plane));
}


////////////////////////////////////////////////////////////////////////////////
// test congruence (same up to a scalar factor, i.e. representing same subspace)
////////////////////////////////////////////////////////////////////////////////

// For scalars: all non-zero scalars represent the same 0-dimensional subspace
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(Scalar3dc<T> a, Scalar3dc<U> b, value_t tolerance = eps)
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
bool is_congruent(Vec3dc<T> const& a, Vec3dc<U> const& b,
                  value_t tolerance = eps_congruent)
{
    return detail::coeffs_congruent<5>(
        {value_t(a.x), value_t(a.y), value_t(a.z), value_t(a.w), value_t(a.u)},
        {value_t(b.x), value_t(b.y), value_t(b.z), value_t(b.w), value_t(b.u)},
        tolerance);
}

// For bivectors: use unified A = k*B component-wise approach
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(BiVec3dc<T> const& a, BiVec3dc<U> const& b,
                  value_t tolerance = eps_congruent)
{
    return detail::coeffs_congruent<10>(
        {value_t(a.vx), value_t(a.vy), value_t(a.vz), value_t(a.mx), value_t(a.my),
         value_t(a.mz), value_t(a.px), value_t(a.py), value_t(a.pz), value_t(a.pw)},
        {value_t(b.vx), value_t(b.vy), value_t(b.vz), value_t(b.mx), value_t(b.my),
         value_t(b.mz), value_t(b.px), value_t(b.py), value_t(b.pz), value_t(b.pw)},
        tolerance);
}

// For trivectors: use unified A = k*B component-wise approach
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(TriVec3dc<T> const& a, TriVec3dc<U> const& b,
                  value_t tolerance = eps_congruent)
{
    return detail::coeffs_congruent<10>(
        {value_t(a.vx), value_t(a.vy), value_t(a.vz), value_t(a.mx), value_t(a.my),
         value_t(a.mz), value_t(a.px), value_t(a.py), value_t(a.pz), value_t(a.pw)},
        {value_t(b.vx), value_t(b.vy), value_t(b.vz), value_t(b.mx), value_t(b.my),
         value_t(b.mz), value_t(b.px), value_t(b.py), value_t(b.pz), value_t(b.pw)},
        tolerance);
}

// For quadvectors: use unified A = k*B component-wise approach
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(QuadVec3dc<T> const& a, QuadVec3dc<U> const& b,
                  value_t tolerance = eps_congruent)
{
    return detail::coeffs_congruent<5>(
        {value_t(a.x), value_t(a.y), value_t(a.z), value_t(a.w), value_t(a.u)},
        {value_t(b.x), value_t(b.y), value_t(b.z), value_t(b.w), value_t(b.u)},
        tolerance);
}

// For pseudoscalars: all non-zero pseudoscalars represent the same subspace
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_congruent(PScalar3dc<T> a, PScalar3dc<U> b, value_t tolerance = eps)
{
    // Handle zero cases
    if (std::abs(T(a)) < tolerance && std::abs(U(b)) < tolerance) {
        return true; // Both are effectively zero
    }
    if (std::abs(T(a)) < tolerance || std::abs(U(b)) < tolerance) {
        return false; // Only one is zero
    }

    // All non-zero pseudoscalars are congruent
    return true;
}


////////////////////////////////////////////////////////////////////////////////
// is_close(): equality within a RELATIVE tolerance
//
// Same question as operator==, with a caller's relative tolerance (see
// detail::coeffs_close): operator== allows a few ulps -- equal to rounding -- while
// two independently computed values differ by far more; is_close takes
// eps_congruent by default. Distinct from is_congruent(), which allows an arbitrary
// scale factor between the operands.
////////////////////////////////////////////////////////////////////////////////

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(Scalar3dc<T> a, Scalar3dc<U> b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<1>({value_t(a)}, {value_t(b)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(Vec3dc<T> const& a, Vec3dc<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<5>(
        {value_t(a.x), value_t(a.y), value_t(a.z), value_t(a.w), value_t(a.u)},
        {value_t(b.x), value_t(b.y), value_t(b.z), value_t(b.w), value_t(b.u)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(BiVec3dc<T> const& a, BiVec3dc<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<10>(
        {value_t(a.vx), value_t(a.vy), value_t(a.vz), value_t(a.mx), value_t(a.my),
         value_t(a.mz), value_t(a.px), value_t(a.py), value_t(a.pz), value_t(a.pw)},
        {value_t(b.vx), value_t(b.vy), value_t(b.vz), value_t(b.mx), value_t(b.my),
         value_t(b.mz), value_t(b.px), value_t(b.py), value_t(b.pz), value_t(b.pw)},
        rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(TriVec3dc<T> const& a, TriVec3dc<U> const& b,
              value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<10>(
        {value_t(a.vx), value_t(a.vy), value_t(a.vz), value_t(a.mx), value_t(a.my),
         value_t(a.mz), value_t(a.px), value_t(a.py), value_t(a.pz), value_t(a.pw)},
        {value_t(b.vx), value_t(b.vy), value_t(b.vz), value_t(b.mx), value_t(b.my),
         value_t(b.mz), value_t(b.px), value_t(b.py), value_t(b.pz), value_t(b.pw)},
        rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(QuadVec3dc<T> const& a, QuadVec3dc<U> const& b,
              value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<5>(
        {value_t(a.x), value_t(a.y), value_t(a.z), value_t(a.w), value_t(a.u)},
        {value_t(b.x), value_t(b.y), value_t(b.z), value_t(b.w), value_t(b.u)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(PScalar3dc<T> a, PScalar3dc<U> b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<1>({value_t(a)}, {value_t(b)}, rel_tol);
}

template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_close(MVec3dc_E<T> const& a, MVec3dc_E<U> const& b,
              value_t rel_tol = eps_congruent)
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
bool is_close(MVec3dc_U<T> const& a, MVec3dc_U<U> const& b,
              value_t rel_tol = eps_congruent)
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
bool is_close(MVec3dc<T> const& a, MVec3dc<U> const& b, value_t rel_tol = eps_congruent)
{
    return detail::coeffs_close<32>(
        {value_t(a.c0),  value_t(a.c1),  value_t(a.c2),  value_t(a.c3),  value_t(a.c4),
         value_t(a.c5),  value_t(a.c6),  value_t(a.c7),  value_t(a.c8),  value_t(a.c9),
         value_t(a.c10), value_t(a.c11), value_t(a.c12), value_t(a.c13), value_t(a.c14),
         value_t(a.c15), value_t(a.c16), value_t(a.c17), value_t(a.c18), value_t(a.c19),
         value_t(a.c20), value_t(a.c21), value_t(a.c22), value_t(a.c23), value_t(a.c24),
         value_t(a.c25), value_t(a.c26), value_t(a.c27), value_t(a.c28), value_t(a.c29),
         value_t(a.c30), value_t(a.c31)},
        {value_t(b.c0),  value_t(b.c1),  value_t(b.c2),  value_t(b.c3),  value_t(b.c4),
         value_t(b.c5),  value_t(b.c6),  value_t(b.c7),  value_t(b.c8),  value_t(b.c9),
         value_t(b.c10), value_t(b.c11), value_t(b.c12), value_t(b.c13), value_t(b.c14),
         value_t(b.c15), value_t(b.c16), value_t(b.c17), value_t(b.c18), value_t(b.c19),
         value_t(b.c20), value_t(b.c21), value_t(b.c22), value_t(b.c23), value_t(b.c24),
         value_t(b.c25), value_t(b.c26), value_t(b.c27), value_t(b.c28), value_t(b.c29),
         value_t(b.c30), value_t(b.c31)},
        rel_tol);
}

// Do two motors describe the same conformal transformation? NOT the same
// question as M1 == M2: versors double-cover the transformations (M and -M
// act identically), and any uniform rescaling of a versor changes only the
// homogeneous weights of the images, not the geometry. Decided by ACTION: a
// 3d Moebius transformation is pinned by the images of a spread point set,
// so the images of five embedded points in general position are compared up
// to weight.
template <typename T, typename U>
    requires(numeric_type<T> && numeric_type<U>)
bool is_same_transform(MVec3dc_U<T> const& M1, MVec3dc_U<U> const& M2,
                       value_t rel_tol = eps_congruent)
{
    auto const p0 = Vec3dc<value_t>(0.0, 0.0, 0.0, 1.0, 0.0); // embedded origin
    auto const p1 = Vec3dc<value_t>(1.0, 0.0, 0.0, 1.0, 0.5); // embedded (1,0,0)
    auto const p2 = Vec3dc<value_t>(0.0, 1.0, 0.0, 1.0, 0.5); // embedded (0,1,0)
    auto const p3 = Vec3dc<value_t>(0.0, 0.0, 1.0, 1.0, 0.5); // embedded (0,0,1)
    auto const p4 = Vec3dc<value_t>(1.0, 1.0, 1.0, 1.0, 1.5); // embedded (1,1,1)
    return is_congruent(transform(p0, M1), transform(p0, M2), rel_tol) &&
           is_congruent(transform(p1, M1), transform(p1, M2), rel_tol) &&
           is_congruent(transform(p2, M1), transform(p2, M2), rel_tol) &&
           is_congruent(transform(p3, M1), transform(p3, M2), rel_tol) &&
           is_congruent(transform(p4, M1), transform(p4, M2), rel_tol);
}

} // namespace hd::ga::cga
