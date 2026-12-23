#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <array>     // std::array (the images, the matrices)
#include <cmath>     // std::sqrt
#include <cstddef>   // size_t
#include <stdexcept> // std::invalid_argument

#include "ega/ga_ega3d_ops.hpp"  // rotation_matrix, cmpl, wdg
#include "ga_usr_frames.hpp"     // motion_matrix
#include "ga_usr_types.hpp"      // vec3dp, vec2dp, vec3d
#include "ga_value_t.hpp"        // value_t
#include "pga/ga_pga2dp_ops.hpp" // cmpl, wdg
#include "pga/ga_pga3dp_ops.hpp" // l_cmpl, r_cmpl, wdg

// provides linear maps of an algebra's vector space, carried to every grade:
//
// - LinearMap3dp<T>  -> a linear (affine, projective) map of pga3dp, 4 x 4
// - LinearMap2dp<T>  -> a linear map of pga2dp, 3 x 3: the plane's homographies
// - LinearMap3d<T>   -> a linear map of ega3d, 3 x 3
// - apply(f, X)      -> f applied to X of any grade: its exomorphism
// - compose(f, g)    -> f after g
// - transpose(f)     -> the map of the transposed matrix (the dual space's map)
// - adjugate(f)      -> the map of the adjugate matrix, det(f) f^-1; a singular map has
// one
// - inverse(f)       -> the inverse, refused for a singular map
// - grade_matrix<k>(f) -> the matrix of f on grade k: the line matrix (k = 2), the
//                         plane matrix (k = 3)
// - line_matrix(M), plane_matrix(M) -> a motor's matrices on lines and planes
// - Camera3dp<T>     -> a pinhole camera, a 3 x 4 map from pga3dp to the image's pga2dp
// - project(cam, X)  -> a point's image point, a line's image line, a plane's image area
// - center(cam)      -> the camera's center
// - back_project(cam, Y) -> the ray of an image point, the plane of an image line
//
// A linear map f is given by the images of the basis vectors, f(e_j): the columns of its
// matrix, as for motion_matrix() (an array of rows acting on column vectors). Its
// EXOMORPHISM carries it to every grade by
//
//     f(a ^ b) = f(a) ^ f(b),
//
// so the image of a basis bivector e_ab is the wedge f(e_a) ^ f(e_b), of a basis
// trivector the wedge of three images, and the pseudoscalar maps to det(f) times itself:
//
//     f(I) = det(f) I.
//
// Other authors call the exomorphism the outermorphism. The library's own exomorphisms so
// far were its sandwiches (move3dp moves a plane as the exomorphism of the motor's point
// map moves it) and the extended metric.
//
// A map is prepared once: the constructor computes the images of all basis blades, and
// applying it is a sum over the object's components -- the compound matrix product, each
// of whose 2 x 2 minors is a component of one wedge. A point costs the matrix-vector
// product, a pga3dp line 36 multiply-adds, as its 6 x 6 matrix does.
//
// THE TRANSPOSE AND THE INVERSE. H&S's adjoint is the metric one, dot(f(a), b) ==
// dot(a, fbar(b)); it needs an invertible metric and has no meaning in PGA. transpose(f)
// is the map of the transposed matrix, which acts on the DUAL space; the complement
// identifies that space's grade k with this one's grade n - k without a metric. So the
// inverse is the transpose's exomorphism between complements, at every grade (H&S
// (3-1.21a), with complements in the place of products with I^-1, which PGA does not
// have):
//
//     f^-1(X) = l_cmpl( transpose(f)( r_cmpl(X) ) ) / det(f)     pga3dp (n = 4)
//     f^-1(X) =   cmpl( transpose(f)(   cmpl(X) ) ) / det(f)     pga2dp, ega3d (n = 3)
//
// The numerator, det(f) f^-1(X), exists for a singular map too. adjugate(f) is the map of
// the adjugate matrix, det(f) f^-1: on grade k its images are det(f)^(k-1) times the
// numerator, so they vanish above grade 1 for a singular map, whose adjugate maps onto
// the null space when the rank is n - 1. inverse(f) is refused when |det(f)| <= 5 eps
// times the product of the columns' sizes (Hadamard's bound on |det|, reached by an
// orthogonal map), so that a small regular map is not refused.
//
// Both build EVERY grade's images by the formula above, not as wedges of the inverse's
// columns: those columns are long along the direction f shortens most, and their long
// parts cancel in a wedge, which then loses about one factor of f's condition number per
// grade. Measured over 2000 random 4 x 4 maps, a plane's round trip through the inverse:
// 5.0e-10 by wedges of the columns, 1.7e-13 by the formula -- as good as a point's.
//
// THE CAMERA. A pinhole camera is a 3 x 4 map P from pga3dp onto pga2dp, the projective
// plane of the image: an image point (x, y, w) is the pixel (x / w, y / w), w the depth
// along the optical axis, and its weight's sign tells a point in front of the camera
// (w > 0) from one behind it. Image lines are pga2dp bivectors. project() is the map's
// exomorphism: a 3D line goes to the join of its points' images, and a plane to a
// multiple of the image's pseudoscalar, zero iff the plane contains the center. The
// back-projections are the transpose's exomorphism between complements, ONE formula,
//
//     back(Y) = l_cmpl( transpose(P)( cmpl(Y) ) ),
//
// for the image's scalar 1 (the center, a point), an image point (its ray, a line) and an
// image line (its plane), with no pseudo-inverse and no null-space solve. The camera
// matrix is fixed up to a scale; its sign is chosen so that its left 3 x 3 block has a
// positive determinant. Then a point in front has a positive image weight, the center a
// positive weight, a ray of an image point of positive weight points from the center
// into the scene (it is a positive multiple of wdg(center, X) for a point X in front),
// and the plane of wdg(x1, x2) is a positive multiple of wdg(wdg(center, X1), X2).
// Measured over 500 cameras with l_cmpl; r_cmpl reverses the center and the planes. An
// affine camera, whose left block is singular, has an ideal center.
//
// line_matrix(M) and plane_matrix(M) are the matrices of a motor's map on lines (6 x 6,
// components vx, vy, vz, mx, my, mz) and planes (4 x 4, components x, y, z, w);
// pga2dp's line_matrix(M) acts on lines (x, y, z). A plane's matrix is the inverse
// transpose of the point matrix times its determinant, which is 1 for a motion.

namespace hd::ga::detail {

// the basis blades as wedges of basis vectors (0-based), in the types' component order
inline constexpr size_t lm_bi3dp[6][2] = {{3, 0}, {3, 1}, {3, 2},
                                          {1, 2}, {2, 0}, {0, 1}}; // e41 .. e12
inline constexpr size_t lm_tri3dp[4][3] = {
    {3, 1, 2}, {3, 2, 0}, {3, 0, 1}, {2, 1, 0}}; // e423, e431, e412, e321
inline constexpr size_t lm_bi2dp[3][2] = {{2, 0}, {2, 1}, {0, 1}}; // e31, e32, e12
inline constexpr size_t lm_bi3d[3][2] = {{1, 2}, {2, 0}, {0, 1}};  // e23, e31, e12

template <typename T> constexpr std::array<T, 4> lm_comps(Vec3dp<T> const& v)
{
    return {v.x, v.y, v.z, v.w};
}
template <typename T> constexpr std::array<T, 6> lm_comps(BiVec3dp<T> const& B)
{
    return {B.vx, B.vy, B.vz, B.mx, B.my, B.mz};
}
template <typename T> constexpr std::array<T, 4> lm_comps(TriVec3dp<T> const& t)
{
    return {t.x, t.y, t.z, t.w};
}
template <typename T> constexpr std::array<T, 3> lm_comps(Vec2dp<T> const& v)
{
    return {v.x, v.y, v.z};
}
template <typename T> constexpr std::array<T, 3> lm_comps(BiVec2dp<T> const& B)
{
    return {B.x, B.y, B.z};
}
template <typename T> constexpr std::array<T, 3> lm_comps(Vec3d<T> const& v)
{
    return {v.x, v.y, v.z};
}
template <typename T> constexpr std::array<T, 3> lm_comps(BiVec3d<T> const& B)
{
    return {B.x, B.y, B.z};
}

// the basis blade k of a type with N components
template <typename Img, size_t N, typename T> constexpr Img lm_unit(size_t k)
{
    std::array<T, N> c{};
    c[k] = T(1.0);
    if constexpr (N == 3) return Img{c[0], c[1], c[2]};
    else if constexpr (N == 4) return Img{c[0], c[1], c[2], c[3]};
    else return Img{c[0], c[1], c[2], c[3], c[4], c[5]};
}

// the matrix whose column k holds the components of image k
template <typename T, size_t N, typename Img>
constexpr std::array<std::array<T, N>, N> lm_matrix(std::array<Img, N> const& img)
{
    std::array<std::array<T, N>, N> m{};
    for (size_t k = 0; k < N; ++k) {
        auto const c = lm_comps(img[k]);
        for (size_t i = 0; i < N; ++i)
            m[i][k] = c[i];
    }
    return m;
}

// the images of the transposed matrix: image i holds component i of every image
template <typename Img, size_t N>
constexpr std::array<Img, N> lm_transposed(std::array<Img, N> const& img)
{
    std::array<Img, N> r{};
    for (size_t i = 0; i < N; ++i) {
        std::array<decltype(img[0].x), N> c{};
        for (size_t j = 0; j < N; ++j)
            c[j] = lm_comps(img[j])[i];
        if constexpr (N == 4) r[i] = Img{c[0], c[1], c[2], c[3]};
        else r[i] = Img{c[0], c[1], c[2]};
    }
    return r;
}

// Hadamard's bound on |det|: the product of the columns' sizes (coefficient norms)
template <typename T, typename Img, size_t N>
inline T lm_hadamard(std::array<Img, N> const& img)
{
    T p(1.0);
    for (auto const& v : img)
        p *= std::sqrt(coeff_sq(v));
    return p;
}

// builds a map from the images of every grade (adjugate, inverse), through the maps'
// private constructor
struct lm_access {
    template <typename Map, typename... A> static Map make(A const&... a)
    {
        return Map(a...);
    }
};

} // namespace hd::ga::detail


namespace hd::ga::pga {

////////////////////////////////////////////////////////////////////////////////
// LinearMap3dp: a linear map of pga3dp's vector space, carried to every grade
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
class LinearMap3dp {

  public:

    // the identity
    LinearMap3dp() :
        LinearMap3dp(std::array<Vec3dp<T>, 4>{
            Vec3dp<T>{1.0, 0.0, 0.0, 0.0}, Vec3dp<T>{0.0, 1.0, 0.0, 0.0},
            Vec3dp<T>{0.0, 0.0, 1.0, 0.0}, Vec3dp<T>{0.0, 0.0, 0.0, 1.0}})
    {
    }

    // from the images of e1 .. e4
    explicit LinearMap3dp(std::array<Vec3dp<T>, 4> const& images) : v_(images)
    {
        using hd::ga::detail::lm_bi3dp, hd::ga::detail::lm_tri3dp;
        for (size_t k = 0; k < 6; ++k)
            b_[k] = wdg(v_[lm_bi3dp[k][0]], v_[lm_bi3dp[k][1]]);
        for (size_t k = 0; k < 4; ++k)
            t_[k] =
                wdg(wdg(v_[lm_tri3dp[k][0]], v_[lm_tri3dp[k][1]]), v_[lm_tri3dp[k][2]]);
        det_ = T(wdg(wdg(wdg(v_[0], v_[1]), v_[2]), v_[3])); // f(e1234) = det e1234
    }

    // from a 4 x 4 matrix, an array of rows: column j is the image of e_j
    explicit LinearMap3dp(std::array<std::array<T, 4>, 4> const& m) :
        LinearMap3dp(
            std::array<Vec3dp<T>, 4>{Vec3dp<T>{m[0][0], m[1][0], m[2][0], m[3][0]},
                                     Vec3dp<T>{m[0][1], m[1][1], m[2][1], m[3][1]},
                                     Vec3dp<T>{m[0][2], m[1][2], m[2][2], m[3][2]},
                                     Vec3dp<T>{m[0][3], m[1][3], m[2][3], m[3][3]}})
    {
    }

    // a motor's point map, motion_matrix(M): it moves every grade as move3dp does
    explicit LinearMap3dp(MVec3dp_E<T> const& M) : LinearMap3dp(motion_matrix(M)) {}

    // f(e_j), f(e41 .. e12), f(e423 .. e321), det(f)
    Vec3dp<T> const& vec_image(size_t j) const { return v_[j]; }
    BiVec3dp<T> const& bivec_image(size_t k) const { return b_[k]; }
    TriVec3dp<T> const& trivec_image(size_t k) const { return t_[k]; }
    std::array<Vec3dp<T>, 4> const& vec_images() const { return v_; }
    std::array<BiVec3dp<T>, 6> const& bivec_images() const { return b_; }
    std::array<TriVec3dp<T>, 4> const& trivec_images() const { return t_; }
    T det() const { return det_; }

  private:

    friend struct hd::ga::detail::lm_access;

    // the images of every grade, given (adjugate, inverse)
    LinearMap3dp(std::array<Vec3dp<T>, 4> const& vi, std::array<BiVec3dp<T>, 6> const& bi,
                 std::array<TriVec3dp<T>, 4> const& ti, T d) :
        v_(vi), b_(bi), t_(ti), det_(d)
    {
    }

    std::array<Vec3dp<T>, 4> v_{};
    std::array<BiVec3dp<T>, 6> b_{};
    std::array<TriVec3dp<T>, 4> t_{};
    T det_{};
};

template <typename T>
    requires(numeric_type<T>)
inline Scalar3dp<T> apply([[maybe_unused]] LinearMap3dp<T> const& f, Scalar3dp<T> s)
{
    return s;
}

template <typename T>
    requires(numeric_type<T>)
inline Vec3dp<T> apply(LinearMap3dp<T> const& f, Vec3dp<T> const& X)
{
    return X.x * f.vec_image(0) + X.y * f.vec_image(1) + X.z * f.vec_image(2) +
           X.w * f.vec_image(3);
}

template <typename T>
    requires(numeric_type<T>)
inline BiVec3dp<T> apply(LinearMap3dp<T> const& f, BiVec3dp<T> const& B)
{
    return B.vx * f.bivec_image(0) + B.vy * f.bivec_image(1) + B.vz * f.bivec_image(2) +
           B.mx * f.bivec_image(3) + B.my * f.bivec_image(4) + B.mz * f.bivec_image(5);
}

template <typename T>
    requires(numeric_type<T>)
inline TriVec3dp<T> apply(LinearMap3dp<T> const& f, TriVec3dp<T> const& t)
{
    return t.x * f.trivec_image(0) + t.y * f.trivec_image(1) + t.z * f.trivec_image(2) +
           t.w * f.trivec_image(3);
}

template <typename T>
    requires(numeric_type<T>)
inline PScalar3dp<T> apply(LinearMap3dp<T> const& f, PScalar3dp<T> ps)
{
    return PScalar3dp<T>(f.det() * T(ps));
}

template <typename T>
    requires(numeric_type<T>)
inline MVec3dp<T> apply(LinearMap3dp<T> const& f, MVec3dp<T> const& M)
{
    return MVec3dp<T>(gr0(M), apply(f, gr1(M)), apply(f, gr2(M)), apply(f, gr3(M)),
                      apply(f, gr4(M)));
}

// f after g
template <typename T>
    requires(numeric_type<T>)
inline LinearMap3dp<T> compose(LinearMap3dp<T> const& f, LinearMap3dp<T> const& g)
{
    return LinearMap3dp<T>(
        std::array<Vec3dp<T>, 4>{apply(f, g.vec_image(0)), apply(f, g.vec_image(1)),
                                 apply(f, g.vec_image(2)), apply(f, g.vec_image(3))});
}

template <typename T>
    requires(numeric_type<T>)
inline LinearMap3dp<T> transpose(LinearMap3dp<T> const& f)
{
    return LinearMap3dp<T>(hd::ga::detail::lm_transposed(f.vec_images()));
}

////////////////////////////////////////////////////////////////////////////////
// LinearMap2dp: a linear map of pga2dp's vector space (a homography of the plane)
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
class LinearMap2dp {

  public:

    // the identity
    LinearMap2dp() :
        LinearMap2dp(std::array<Vec2dp<T>, 3>{
            Vec2dp<T>{1.0, 0.0, 0.0}, Vec2dp<T>{0.0, 1.0, 0.0}, Vec2dp<T>{0.0, 0.0, 1.0}})
    {
    }

    // from the images of e1 .. e3
    explicit LinearMap2dp(std::array<Vec2dp<T>, 3> const& images) : v_(images)
    {
        using hd::ga::detail::lm_bi2dp;
        for (size_t k = 0; k < 3; ++k)
            b_[k] = wdg(v_[lm_bi2dp[k][0]], v_[lm_bi2dp[k][1]]);
        det_ = T(wdg(wdg(v_[2], v_[1]), v_[0])); // f(e321) = det e321
    }

    // from a 3 x 3 matrix, an array of rows: column j is the image of e_j
    explicit LinearMap2dp(std::array<std::array<T, 3>, 3> const& m) :
        LinearMap2dp(std::array<Vec2dp<T>, 3>{Vec2dp<T>{m[0][0], m[1][0], m[2][0]},
                                              Vec2dp<T>{m[0][1], m[1][1], m[2][1]},
                                              Vec2dp<T>{m[0][2], m[1][2], m[2][2]}})
    {
    }

    // a motor's point map, motion_matrix(M): it moves lines as move2dp does
    explicit LinearMap2dp(MVec2dp_U<T> const& M) : LinearMap2dp(motion_matrix(M)) {}

    // f(e_j), f(e31, e32, e12), det(f)
    Vec2dp<T> const& vec_image(size_t j) const { return v_[j]; }
    BiVec2dp<T> const& bivec_image(size_t k) const { return b_[k]; }
    std::array<Vec2dp<T>, 3> const& vec_images() const { return v_; }
    std::array<BiVec2dp<T>, 3> const& bivec_images() const { return b_; }
    T det() const { return det_; }

  private:

    friend struct hd::ga::detail::lm_access;

    // the images of every grade, given (adjugate, inverse)
    LinearMap2dp(std::array<Vec2dp<T>, 3> const& vi, std::array<BiVec2dp<T>, 3> const& bi,
                 T d) : v_(vi), b_(bi), det_(d)
    {
    }

    std::array<Vec2dp<T>, 3> v_{};
    std::array<BiVec2dp<T>, 3> b_{};
    T det_{};
};

template <typename T>
    requires(numeric_type<T>)
inline Scalar2dp<T> apply([[maybe_unused]] LinearMap2dp<T> const& f, Scalar2dp<T> s)
{
    return s;
}

template <typename T>
    requires(numeric_type<T>)
inline Vec2dp<T> apply(LinearMap2dp<T> const& f, Vec2dp<T> const& X)
{
    return X.x * f.vec_image(0) + X.y * f.vec_image(1) + X.z * f.vec_image(2);
}

template <typename T>
    requires(numeric_type<T>)
inline BiVec2dp<T> apply(LinearMap2dp<T> const& f, BiVec2dp<T> const& B)
{
    return B.x * f.bivec_image(0) + B.y * f.bivec_image(1) + B.z * f.bivec_image(2);
}

template <typename T>
    requires(numeric_type<T>)
inline PScalar2dp<T> apply(LinearMap2dp<T> const& f, PScalar2dp<T> ps)
{
    return PScalar2dp<T>(f.det() * T(ps));
}

template <typename T>
    requires(numeric_type<T>)
inline MVec2dp<T> apply(LinearMap2dp<T> const& f, MVec2dp<T> const& M)
{
    return MVec2dp<T>(gr0(M), apply(f, gr1(M)), apply(f, gr2(M)), apply(f, gr3(M)));
}

// f after g
template <typename T>
    requires(numeric_type<T>)
inline LinearMap2dp<T> compose(LinearMap2dp<T> const& f, LinearMap2dp<T> const& g)
{
    return LinearMap2dp<T>(std::array<Vec2dp<T>, 3>{
        apply(f, g.vec_image(0)), apply(f, g.vec_image(1)), apply(f, g.vec_image(2))});
}

template <typename T>
    requires(numeric_type<T>)
inline LinearMap2dp<T> transpose(LinearMap2dp<T> const& f)
{
    return LinearMap2dp<T>(hd::ga::detail::lm_transposed(f.vec_images()));
}

} // namespace hd::ga::pga


namespace hd::ga::ega {

////////////////////////////////////////////////////////////////////////////////
// LinearMap3d: a linear map of ega3d's vector space, carried to every grade
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
class LinearMap3d {

  public:

    // the identity
    LinearMap3d() :
        LinearMap3d(std::array<Vec3d<T>, 3>{
            Vec3d<T>{1.0, 0.0, 0.0}, Vec3d<T>{0.0, 1.0, 0.0}, Vec3d<T>{0.0, 0.0, 1.0}})
    {
    }

    // from the images of e1 .. e3
    explicit LinearMap3d(std::array<Vec3d<T>, 3> const& images) : v_(images)
    {
        using hd::ga::detail::lm_bi3d;
        for (size_t k = 0; k < 3; ++k)
            b_[k] = wdg(v_[lm_bi3d[k][0]], v_[lm_bi3d[k][1]]);
        det_ = T(wdg(wdg(v_[0], v_[1]), v_[2])); // f(e123) = det e123
    }

    // from a 3 x 3 matrix, an array of rows: column j is the image of e_j
    explicit LinearMap3d(std::array<std::array<T, 3>, 3> const& m) :
        LinearMap3d(std::array<Vec3d<T>, 3>{Vec3d<T>{m[0][0], m[1][0], m[2][0]},
                                            Vec3d<T>{m[0][1], m[1][1], m[2][1]},
                                            Vec3d<T>{m[0][2], m[1][2], m[2][2]}})
    {
    }

    // a rotor's map, rotation_matrix(R): it moves every grade as rotate does
    explicit LinearMap3d(MVec3d_E<T> const& R) : LinearMap3d(rotation_matrix(R)) {}

    // f(e_j), f(e23, e31, e12), det(f)
    Vec3d<T> const& vec_image(size_t j) const { return v_[j]; }
    BiVec3d<T> const& bivec_image(size_t k) const { return b_[k]; }
    std::array<Vec3d<T>, 3> const& vec_images() const { return v_; }
    std::array<BiVec3d<T>, 3> const& bivec_images() const { return b_; }
    T det() const { return det_; }

  private:

    friend struct hd::ga::detail::lm_access;

    // the images of every grade, given (adjugate, inverse)
    LinearMap3d(std::array<Vec3d<T>, 3> const& vi, std::array<BiVec3d<T>, 3> const& bi,
                T d) : v_(vi), b_(bi), det_(d)
    {
    }

    std::array<Vec3d<T>, 3> v_{};
    std::array<BiVec3d<T>, 3> b_{};
    T det_{};
};

template <typename T>
    requires(numeric_type<T>)
inline Scalar3d<T> apply([[maybe_unused]] LinearMap3d<T> const& f, Scalar3d<T> s)
{
    return s;
}

template <typename T>
    requires(numeric_type<T>)
inline Vec3d<T> apply(LinearMap3d<T> const& f, Vec3d<T> const& X)
{
    return X.x * f.vec_image(0) + X.y * f.vec_image(1) + X.z * f.vec_image(2);
}

template <typename T>
    requires(numeric_type<T>)
inline BiVec3d<T> apply(LinearMap3d<T> const& f, BiVec3d<T> const& B)
{
    return B.x * f.bivec_image(0) + B.y * f.bivec_image(1) + B.z * f.bivec_image(2);
}

template <typename T>
    requires(numeric_type<T>)
inline PScalar3d<T> apply(LinearMap3d<T> const& f, PScalar3d<T> ps)
{
    return PScalar3d<T>(f.det() * T(ps));
}

template <typename T>
    requires(numeric_type<T>)
inline MVec3d<T> apply(LinearMap3d<T> const& f, MVec3d<T> const& M)
{
    return MVec3d<T>(gr0(M), apply(f, gr1(M)), apply(f, gr2(M)), apply(f, gr3(M)));
}

// f after g
template <typename T>
    requires(numeric_type<T>)
inline LinearMap3d<T> compose(LinearMap3d<T> const& f, LinearMap3d<T> const& g)
{
    return LinearMap3d<T>(std::array<Vec3d<T>, 3>{
        apply(f, g.vec_image(0)), apply(f, g.vec_image(1)), apply(f, g.vec_image(2))});
}

template <typename T>
    requires(numeric_type<T>)
inline LinearMap3d<T> transpose(LinearMap3d<T> const& f)
{
    return LinearMap3d<T>(hd::ga::detail::lm_transposed(f.vec_images()));
}

} // namespace hd::ga::ega


namespace hd::ga::detail {

// det(f) f^-1 at every grade, through the transpose between complements; the images of
// grade k are scaled by s_k, the pseudoscalar's image is sdet (adjugate: s_k =
// det^(k-1); inverse: s_k = 1 / det)
template <typename T>
inline pga::LinearMap3dp<T> lm_by_complements(pga::LinearMap3dp<T> const& f, T s1, T s2,
                                              T s3, T sdet)
{
    using namespace hd::ga::pga;
    LinearMap3dp<T> const ft = transpose(f);
    std::array<Vec3dp<T>, 4> vi{};
    std::array<BiVec3dp<T>, 6> bi{};
    std::array<TriVec3dp<T>, 4> ti{};
    for (size_t j = 0; j < 4; ++j)
        vi[j] = s1 * l_cmpl(apply(ft, r_cmpl(lm_unit<Vec3dp<T>, 4, T>(j))));
    for (size_t k = 0; k < 6; ++k)
        bi[k] = s2 * l_cmpl(apply(ft, r_cmpl(lm_unit<BiVec3dp<T>, 6, T>(k))));
    for (size_t k = 0; k < 4; ++k)
        ti[k] = s3 * l_cmpl(apply(ft, r_cmpl(lm_unit<TriVec3dp<T>, 4, T>(k))));
    return lm_access::make<LinearMap3dp<T>>(vi, bi, ti, sdet);
}

template <typename T>
inline pga::LinearMap2dp<T> lm_by_complements(pga::LinearMap2dp<T> const& f, T s1, T s2,
                                              T sdet)
{
    using namespace hd::ga::pga;
    LinearMap2dp<T> const ft = transpose(f);
    std::array<Vec2dp<T>, 3> vi{};
    std::array<BiVec2dp<T>, 3> bi{};
    for (size_t j = 0; j < 3; ++j)
        vi[j] = s1 * cmpl(apply(ft, cmpl(lm_unit<Vec2dp<T>, 3, T>(j))));
    for (size_t k = 0; k < 3; ++k)
        bi[k] = s2 * cmpl(apply(ft, cmpl(lm_unit<BiVec2dp<T>, 3, T>(k))));
    return lm_access::make<LinearMap2dp<T>>(vi, bi, sdet);
}

template <typename T>
inline ega::LinearMap3d<T> lm_by_complements(ega::LinearMap3d<T> const& f, T s1, T s2,
                                             T sdet)
{
    using namespace hd::ga::ega;
    LinearMap3d<T> const ft = transpose(f);
    std::array<Vec3d<T>, 3> vi{};
    std::array<BiVec3d<T>, 3> bi{};
    for (size_t j = 0; j < 3; ++j)
        vi[j] = s1 * cmpl(apply(ft, cmpl(lm_unit<Vec3d<T>, 3, T>(j))));
    for (size_t k = 0; k < 3; ++k)
        bi[k] = s2 * cmpl(apply(ft, cmpl(lm_unit<BiVec3d<T>, 3, T>(k))));
    return lm_access::make<LinearMap3d<T>>(vi, bi, sdet);
}

} // namespace hd::ga::detail


namespace hd::ga::pga {

template <typename T>
    requires(numeric_type<T>)
inline LinearMap3dp<T> adjugate(LinearMap3dp<T> const& f)
{
    T const d = f.det();
    return hd::ga::detail::lm_by_complements(f, T(1.0), d, d * d, d * d * d);
}

template <typename T>
    requires(numeric_type<T>)
inline LinearMap3dp<T> inverse(LinearMap3dp<T> const& f)
{
    T const d = f.det();
    hd::ga::detail::check_invertible(d, hd::ga::detail::lm_hadamard<T>(f.vec_images()),
                                     "linear map");
    T const s = T(1.0) / d;
    return hd::ga::detail::lm_by_complements(f, s, s, s, s);
}

// the matrix of f on grade K: 4 x 4 (points), 6 x 6 (lines), 4 x 4 (planes)
template <size_t K, typename T>
    requires(numeric_type<T> && K >= 1 && K <= 3)
inline auto grade_matrix(LinearMap3dp<T> const& f)
{
    if constexpr (K == 1) return hd::ga::detail::lm_matrix<T>(f.vec_images());
    else if constexpr (K == 2) return hd::ga::detail::lm_matrix<T>(f.bivec_images());
    else return hd::ga::detail::lm_matrix<T>(f.trivec_images());
}

// a motor's matrices on lines (6 x 6) and planes (4 x 4)
template <typename T>
    requires(numeric_type<T>)
inline std::array<std::array<T, 6>, 6> line_matrix(MVec3dp_E<T> const& M)
{
    return grade_matrix<2>(LinearMap3dp<T>(M));
}

template <typename T>
    requires(numeric_type<T>)
inline std::array<std::array<T, 4>, 4> plane_matrix(MVec3dp_E<T> const& M)
{
    return grade_matrix<3>(LinearMap3dp<T>(M));
}

template <typename T>
    requires(numeric_type<T>)
inline LinearMap2dp<T> adjugate(LinearMap2dp<T> const& f)
{
    T const d = f.det();
    return hd::ga::detail::lm_by_complements(f, T(1.0), d, d * d);
}

template <typename T>
    requires(numeric_type<T>)
inline LinearMap2dp<T> inverse(LinearMap2dp<T> const& f)
{
    T const d = f.det();
    hd::ga::detail::check_invertible(d, hd::ga::detail::lm_hadamard<T>(f.vec_images()),
                                     "linear map");
    T const s = T(1.0) / d;
    return hd::ga::detail::lm_by_complements(f, s, s, s);
}

// the matrix of f on grade K: 3 x 3 (points), 3 x 3 (lines)
template <size_t K, typename T>
    requires(numeric_type<T> && K >= 1 && K <= 2)
inline auto grade_matrix(LinearMap2dp<T> const& f)
{
    if constexpr (K == 1) return hd::ga::detail::lm_matrix<T>(f.vec_images());
    else return hd::ga::detail::lm_matrix<T>(f.bivec_images());
}

// a motor's matrix on lines (3 x 3)
template <typename T>
    requires(numeric_type<T>)
inline std::array<std::array<T, 3>, 3> line_matrix(MVec2dp_U<T> const& M)
{
    return grade_matrix<2>(LinearMap2dp<T>(M));
}

////////////////////////////////////////////////////////////////////////////////
// Camera3dp: a pinhole camera, the 3 x 4 map from pga3dp onto the image's pga2dp
////////////////////////////////////////////////////////////////////////////////
template <typename T>
    requires(numeric_type<T>)
class Camera3dp {

  public:

    // From a 3 x 4 camera matrix, an array of rows: column j is the image of e_j. Its
    // sign is chosen so that the left 3 x 3 block has a positive determinant.
    explicit Camera3dp(std::array<std::array<T, 4>, 3> const& P)
    {
        // the left block's determinant, as the volume of its columns
        T const dm = T(ega::wdg(ega::wdg(Vec3d<T>{P[0][0], P[1][0], P[2][0]},
                                         Vec3d<T>{P[0][1], P[1][1], P[2][1]}),
                                Vec3d<T>{P[0][2], P[1][2], P[2][2]}));
        T const sg = dm < T(0.0) ? T(-1.0) : T(1.0);
        std::array<Vec3dp<T>, 3> row{};
        for (size_t i = 0; i < 3; ++i)
            row[i] = sg * Vec3dp<T>{P[i][0], P[i][1], P[i][2], P[i][3]};
        for (size_t j = 0; j < 4; ++j)
            v_[j] = sg * Vec2dp<T>{P[0][j], P[1][j], P[2][j]};

        // forward: the images of the basis lines and planes
        using hd::ga::detail::lm_bi2dp, hd::ga::detail::lm_bi3dp,
            hd::ga::detail::lm_tri3dp;
        for (size_t k = 0; k < 6; ++k)
            b_[k] = wdg(v_[lm_bi3dp[k][0]], v_[lm_bi3dp[k][1]]);
        for (size_t k = 0; k < 4; ++k)
            t_[k] = T(
                wdg(wdg(v_[lm_tri3dp[k][0]], v_[lm_tri3dp[k][1]]), v_[lm_tri3dp[k][2]]));

        // back: back(Y) = l_cmpl(transpose(P)(cmpl(Y))), transpose(P)(e_i) = row i
        std::array<BiVec3dp<T>, 3> rr{}; // transpose(P) of the image's basis lines
        for (size_t k = 0; k < 3; ++k)
            rr[k] = wdg(row[lm_bi2dp[k][0]], row[lm_bi2dp[k][1]]);
        for (size_t i = 0; i < 3; ++i) {
            auto const c = hd::ga::detail::lm_comps(
                cmpl(hd::ga::detail::lm_unit<Vec2dp<T>, 3, T>(i)));
            rays_[i] = l_cmpl(c[0] * rr[0] + c[1] * rr[1] + c[2] * rr[2]);
        }
        for (size_t k = 0; k < 3; ++k) {
            auto const c = hd::ga::detail::lm_comps(
                cmpl(hd::ga::detail::lm_unit<BiVec2dp<T>, 3, T>(k)));
            planes_[k] = l_cmpl(c[0] * row[0] + c[1] * row[1] + c[2] * row[2]);
        }
        T const ps = T(cmpl(Scalar2dp<T>(1.0))); // cmpl(1), an e321 multiple
        center_ = l_cmpl(ps * wdg(wdg(row[2], row[1]), row[0]));
    }

    // A pinhole camera at the pose M (camera frame -> world): it looks along its frame's
    // +z axis, the image's x and y along the frame's x and y; focal lengths fx, fy > 0
    // and the principal point (cx, cy) in pixels, skew s. P = K [I | 0]
    // motion_matrix(rrev(M)), K = [fx s cx; 0 fy cy; 0 0 1].
    Camera3dp(MVec3dp_E<T> const& M, T fx, T fy, T cx, T cy, T skew = T(0.0)) :
        Camera3dp(pinhole_matrix(M, fx, fy, cx, cy, skew))
    {
    }

    // the images of e_j, of the basis lines (e41 .. e12), of the basis planes (e423 ..
    // e321, as e321 coefficients); the back-projections of the image's basis vectors
    // (rays) and lines (planes); the center
    Vec2dp<T> const& vec_image(size_t j) const { return v_[j]; }
    BiVec2dp<T> const& bivec_image(size_t k) const { return b_[k]; }
    T trivec_image(size_t k) const { return t_[k]; }
    BiVec3dp<T> const& ray_image(size_t i) const { return rays_[i]; }
    TriVec3dp<T> const& plane_image(size_t k) const { return planes_[k]; }
    Vec3dp<T> const& center() const { return center_; }

    // the camera matrix, its sign as chosen
    std::array<std::array<T, 4>, 3> matrix() const
    {
        std::array<std::array<T, 4>, 3> m{};
        for (size_t j = 0; j < 4; ++j) {
            m[0][j] = v_[j].x;
            m[1][j] = v_[j].y;
            m[2][j] = v_[j].z;
        }
        return m;
    }

  private:

    static std::array<std::array<T, 4>, 3> pinhole_matrix(MVec3dp_E<T> const& M, T fx,
                                                          T fy, T cx, T cy, T skew)
    {
        if (!(fx > T(0.0)) || !(fy > T(0.0))) {
            throw std::invalid_argument(
                "Camera3dp: the focal lengths fx and fy must be positive");
        }
        std::array<std::array<T, 4>, 4> const W =
            motion_matrix(rrev(M)); // world -> camera
        T const K[3][3] = {{fx, skew, cx}, {T(0.0), fy, cy}, {T(0.0), T(0.0), T(1.0)}};
        std::array<std::array<T, 4>, 3> P{};
        for (size_t i = 0; i < 3; ++i)
            for (size_t j = 0; j < 4; ++j)
                for (size_t m = 0; m < 3; ++m)
                    P[i][j] += K[i][m] * W[m][j];
        return P;
    }

    std::array<Vec2dp<T>, 4> v_{};
    std::array<BiVec2dp<T>, 6> b_{};
    std::array<T, 4> t_{};
    std::array<BiVec3dp<T>, 3> rays_{};
    std::array<TriVec3dp<T>, 3> planes_{};
    Vec3dp<T> center_{};
};

// a point's image point (x, y, w): the pixel (x / w, y / w), w the depth
template <typename T>
    requires(numeric_type<T>)
inline Vec2dp<T> project(Camera3dp<T> const& cam, Vec3dp<T> const& X)
{
    return X.x * cam.vec_image(0) + X.y * cam.vec_image(1) + X.z * cam.vec_image(2) +
           X.w * cam.vec_image(3);
}

// a line's image line
template <typename T>
    requires(numeric_type<T>)
inline BiVec2dp<T> project(Camera3dp<T> const& cam, BiVec3dp<T> const& B)
{
    return B.vx * cam.bivec_image(0) + B.vy * cam.bivec_image(1) +
           B.vz * cam.bivec_image(2) + B.mx * cam.bivec_image(3) +
           B.my * cam.bivec_image(4) + B.mz * cam.bivec_image(5);
}

// a plane's image: a multiple of the image's pseudoscalar, zero iff it contains the
// center
template <typename T>
    requires(numeric_type<T>)
inline PScalar2dp<T> project(Camera3dp<T> const& cam, TriVec3dp<T> const& t)
{
    return PScalar2dp<T>(t.x * cam.trivec_image(0) + t.y * cam.trivec_image(1) +
                         t.z * cam.trivec_image(2) + t.w * cam.trivec_image(3));
}

// the camera's center: the back-projection of the image's scalar 1
template <typename T>
    requires(numeric_type<T>)
inline Vec3dp<T> center(Camera3dp<T> const& cam)
{
    return cam.center();
}

// the ray of an image point: the line through the center and every point imaged there
template <typename T>
    requires(numeric_type<T>)
inline BiVec3dp<T> back_project(Camera3dp<T> const& cam, Vec2dp<T> const& x)
{
    return x.x * cam.ray_image(0) + x.y * cam.ray_image(1) + x.z * cam.ray_image(2);
}

// the plane of an image line: through the center and every line imaged onto it
template <typename T>
    requires(numeric_type<T>)
inline TriVec3dp<T> back_project(Camera3dp<T> const& cam, BiVec2dp<T> const& l)
{
    return l.x * cam.plane_image(0) + l.y * cam.plane_image(1) + l.z * cam.plane_image(2);
}

} // namespace hd::ga::pga


namespace hd::ga::ega {

template <typename T>
    requires(numeric_type<T>)
inline LinearMap3d<T> adjugate(LinearMap3d<T> const& f)
{
    T const d = f.det();
    return hd::ga::detail::lm_by_complements(f, T(1.0), d, d * d);
}

template <typename T>
    requires(numeric_type<T>)
inline LinearMap3d<T> inverse(LinearMap3d<T> const& f)
{
    T const d = f.det();
    hd::ga::detail::check_invertible(d, hd::ga::detail::lm_hadamard<T>(f.vec_images()),
                                     "linear map");
    T const s = T(1.0) / d;
    return hd::ga::detail::lm_by_complements(f, s, s, s);
}

// the matrix of f on grade K: 3 x 3 (vectors), 3 x 3 (bivectors)
template <size_t K, typename T>
    requires(numeric_type<T> && K >= 1 && K <= 2)
inline auto grade_matrix(LinearMap3d<T> const& f)
{
    if constexpr (K == 1) return hd::ga::detail::lm_matrix<T>(f.vec_images());
    else return hd::ga::detail::lm_matrix<T>(f.bivec_images());
}

} // namespace hd::ga::ega


namespace hd::ga {

using linear_map3dp = pga::LinearMap3dp<value_t>;
using linear_map2dp = pga::LinearMap2dp<value_t>;
using linear_map3d = ega::LinearMap3d<value_t>;
using camera3dp = pga::Camera3dp<value_t>;

} // namespace hd::ga

// Printing support for the types above -- at the very end, as in ga_usr_orbits.hpp:
// ga_fmt_linear_maps.hpp includes this header back, and its specializations need the
// types.
#include "detail/fmt/ga_fmt_linear_maps.hpp"
