#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <array>     // std::array (the images, the matrices)
#include <cmath>     // std::sqrt
#include <cstddef>   // size_t
#include <stdexcept> // std::invalid_argument
#include <tuple>     // std::tuple_size_v

#include "ega/ga_ega3d_ops.hpp"  // rotation_matrix, cmpl, wdg
#include "ga_usr_frames.hpp"     // motion_matrix
#include "ga_usr_types.hpp"      // vec3dp, vec2dp, vec3d
#include "ga_value_t.hpp"        // value_t
#include "pga/ga_pga2dp_ops.hpp" // cmpl, wdg
#include "pga/ga_pga3dp_ops.hpp" // l_cmpl, r_cmpl, wdg

// inverse() returns a whole map, 57 numbers in pga3dp, and a motor's map is one: called
// out of line they pass through memory twice, which doubled the inverse's time. MSVC
// spells the attribute __forceinline; an unknown one would be fatal under /WX.
#if defined(_MSC_VER) && !defined(__clang__)
#define HD_GA_LM_FORCE_INLINE __forceinline
#else
#define HD_GA_LM_FORCE_INLINE [[gnu::always_inline]] inline
#endif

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
// product, a pga3dp line 36 multiply-adds, as its 6 x 6 matrix does: measured level with
// hand-written matrix code given the same matrices (ga_bench_linear_maps). The transpose
// is the images transposed, since the compound matrices of A^T are those of A
// transposed, so the adjugate and the inverse form no new product.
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
// 1.0e-9 by wedges of the columns, 1.4e-13 by the formula -- as good as a point's.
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
// positive determinant. Then, for positive focal lengths (a map whose image has one axis
// reversed gives the depths the other sign), a point in front has a positive image
// weight, the center a positive weight, a ray of an image point of positive weight points
// from the center into the scene (it is a positive multiple of wdg(center, X) for a point
// X in front), and the plane of wdg(x1, x2) is a positive multiple of wdg(wdg(center,
// X1), X2). Measured over 500 cameras with l_cmpl; r_cmpl reverses the center and the
// planes. An affine camera, whose left block is singular, has an ideal center.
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

// a type with N components from its components
template <typename Img, typename T, size_t N>
constexpr Img lm_from(std::array<T, N> const& c)
{
    if constexpr (N == 3) return Img{c[0], c[1], c[2]};
    else if constexpr (N == 4) return Img{c[0], c[1], c[2], c[3]};
    else return Img{c[0], c[1], c[2], c[3], c[4], c[5]};
}

// the basis blade k of a type with N components
template <typename Img, size_t N, typename T> constexpr Img lm_unit(size_t k)
{
    std::array<T, N> c{};
    c[k] = T(1.0);
    return lm_from<Img>(c);
}

// sum_k x_k img_k, each component ONE chain of multiply-adds, so that a compiler fusing
// a * b + c within an expression fuses here: written with the types' operators, the
// sum goes through inlined calls, which clang's default does not fuse across -- a
// prepared map then cost 1.55 times the matrix product it is
template <typename Img, typename T, size_t N>
constexpr Img lm_combine(std::array<T, N> const& x, std::array<Img, N> const& img)
{
    using C = decltype(lm_comps(img[0]));
    constexpr size_t M = std::tuple_size_v<C>;
    std::array<C, N> c{};
    for (size_t k = 0; k < N; ++k)
        c[k] = lm_comps(img[k]);
    std::array<T, M> r{};
    for (size_t i = 0; i < M; ++i) {
        T s = x[0] * c[0][i];
        for (size_t k = 1; k < N; ++k)
            s += x[k] * c[k][i];
        r[i] = s;
    }
    return lm_from<Img>(r);
}

// s times the image of a basis blade given up to its sign, as a complement of a unit
// blade is: its one non-zero component picks the image, nothing is multiplied by zero
template <typename Img, size_t N, typename X, typename T>
constexpr Img lm_pick(std::array<Img, N> const& img, X const& x, T s)
{
    auto const c = lm_comps(x);
    for (size_t k = 0; k < N; ++k)
        if (c[k] != T(0.0)) return (s * c[k]) * img[k];
    return Img{};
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

// the images of the transposed matrix: image i holds component i of every image. On the
// images of grade k it gives the transpose's images of grade k, since the compound
// matrices of A^T are those of A transposed (every entry a minor, read the other way)
template <typename Img, size_t N>
constexpr std::array<Img, N> lm_transposed(std::array<Img, N> const& img)
{
    using C = decltype(lm_comps(img[0]));
    std::array<C, N> m{};
    for (size_t j = 0; j < N; ++j)
        m[j] = lm_comps(img[j]);
    std::array<Img, N> r{};
    for (size_t i = 0; i < N; ++i) {
        C c{};
        for (size_t j = 0; j < N; ++j)
            c[j] = m[j][i];
        r[i] = lm_from<Img>(c);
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

// builds a map from the images of every grade: from finished images, through the maps'
// private constructor (transpose), or from an unfilled map whose images are then written
// where they are kept (adjugate, inverse)
struct lm_access {
    struct unfilled {};
    template <typename Map, typename... A> static Map make(A const&... a)
    {
        return Map(a...);
    }
    template <typename Map> static Map to_fill() { return Map(unfilled{}); }
    template <typename Map> static auto& v(Map& f) { return f.v_; }
    template <typename Map> static auto& b(Map& f) { return f.b_; }
    template <typename Map> static auto& t(Map& f) { return f.t_; }
    template <typename Map> static auto& det(Map& f) { return f.det_; }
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
        using hd::ga::detail::lm_bi3dp;
        for (size_t k = 0; k < 6; ++k)
            b_[k] = wdg(v_[lm_bi3dp[k][0]], v_[lm_bi3dp[k][1]]);
        // the planes' images (lm_tri3dp) from the lines' (lm_bi3dp): e4 ^ e2 ^ e3 is
        // e42 ^ e3, e4 ^ e3 ^ e1 is e43 ^ e1, e4 ^ e1 ^ e2 is e41 ^ e2, and e3 ^ e2 ^ e1
        // is -e23 ^ e1
        t_[0] = wdg(b_[1], v_[2]);
        t_[1] = wdg(b_[2], v_[0]);
        t_[2] = wdg(b_[0], v_[1]);
        t_[3] = -wdg(b_[3], v_[0]);
        // f(e1234) = det e1234, with e1 ^ e2 ^ e3 = -e321
        det_ = -T(wdg(t_[3], v_[3]));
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
    // -- a motion's images need no wedges of its columns: with its turn R and translation
    // t a line of direction d and moment m goes to (R d, R m + t ^ R d), a plane of
    // normal n and offset w to (R n, w - R n . t)
    HD_GA_LM_FORCE_INLINE explicit LinearMap3dp(MVec3dp_E<T> const& M)
    {
        auto const p = motion_matrix(M);
        Vec3d<T> const o{}, t{p[0][3], p[1][3], p[2][3]};
        for (size_t k = 0; k < 3; ++k) {
            Vec3d<T> const r{p[0][k], p[1][k], p[2][k]}; // R e_k
            v_[k] = Vec3dp<T>(r, T(0.0));
            b_[k] = BiVec3dp<T>(r, ega::wdg(t, r));               // of e41, e42, e43
            b_[k + 3] = BiVec3dp<T>(o, BiVec3d<T>(ega::dual(r))); // of e23, e31, e12
            t_[k] = TriVec3dp<T>(r.x, r.y, r.z, -T(ega::dot(r, t)));
        }
        v_[3] = Vec3dp<T>(t, T(1.0));
        t_[3] = TriVec3dp<T>(T(0.0), T(0.0), T(0.0), T(1.0));
        det_ = T(1.0);
    }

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

    // the images of every grade, given (transpose)
    LinearMap3dp(std::array<Vec3dp<T>, 4> const& vi, std::array<BiVec3dp<T>, 6> const& bi,
                 std::array<TriVec3dp<T>, 4> const& ti, T d) :
        v_(vi), b_(bi), t_(ti), det_(d)
    {
    }

    // the images still to be written (adjugate, inverse)
    explicit LinearMap3dp(hd::ga::detail::lm_access::unfilled) {}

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
    return hd::ga::detail::lm_combine(hd::ga::detail::lm_comps(X), f.vec_images());
}

template <typename T>
    requires(numeric_type<T>)
inline BiVec3dp<T> apply(LinearMap3dp<T> const& f, BiVec3dp<T> const& B)
{
    return hd::ga::detail::lm_combine(hd::ga::detail::lm_comps(B), f.bivec_images());
}

template <typename T>
    requires(numeric_type<T>)
inline TriVec3dp<T> apply(LinearMap3dp<T> const& f, TriVec3dp<T> const& t)
{
    return hd::ga::detail::lm_combine(hd::ga::detail::lm_comps(t), f.trivec_images());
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
    using hd::ga::detail::lm_transposed;
    return hd::ga::detail::lm_access::make<LinearMap3dp<T>>(
        lm_transposed(f.vec_images()), lm_transposed(f.bivec_images()),
        lm_transposed(f.trivec_images()), f.det());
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
        det_ = T(wdg(b_[1], v_[0])); // f(e321) = det e321, e321 = e32 ^ e1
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

    // the images of every grade, given (transpose)
    LinearMap2dp(std::array<Vec2dp<T>, 3> const& vi, std::array<BiVec2dp<T>, 3> const& bi,
                 T d) : v_(vi), b_(bi), det_(d)
    {
    }

    // the images still to be written (adjugate, inverse)
    explicit LinearMap2dp(hd::ga::detail::lm_access::unfilled) {}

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
    return hd::ga::detail::lm_combine(hd::ga::detail::lm_comps(X), f.vec_images());
}

template <typename T>
    requires(numeric_type<T>)
inline BiVec2dp<T> apply(LinearMap2dp<T> const& f, BiVec2dp<T> const& B)
{
    return hd::ga::detail::lm_combine(hd::ga::detail::lm_comps(B), f.bivec_images());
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
    using hd::ga::detail::lm_transposed;
    return hd::ga::detail::lm_access::make<LinearMap2dp<T>>(
        lm_transposed(f.vec_images()), lm_transposed(f.bivec_images()), f.det());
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
        det_ = T(wdg(b_[2], v_[2])); // f(e123) = det e123, e123 = e12 ^ e3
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

    // the images of every grade, given (transpose)
    LinearMap3d(std::array<Vec3d<T>, 3> const& vi, std::array<BiVec3d<T>, 3> const& bi,
                T d) : v_(vi), b_(bi), det_(d)
    {
    }

    // the images still to be written (adjugate, inverse)
    explicit LinearMap3d(hd::ga::detail::lm_access::unfilled) {}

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
    return hd::ga::detail::lm_combine(hd::ga::detail::lm_comps(X), f.vec_images());
}

template <typename T>
    requires(numeric_type<T>)
inline BiVec3d<T> apply(LinearMap3d<T> const& f, BiVec3d<T> const& B)
{
    return hd::ga::detail::lm_combine(hd::ga::detail::lm_comps(B), f.bivec_images());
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
    using hd::ga::detail::lm_transposed;
    return hd::ga::detail::lm_access::make<LinearMap3d<T>>(
        lm_transposed(f.vec_images()), lm_transposed(f.bivec_images()), f.det());
}

} // namespace hd::ga::ega


namespace hd::ga::detail {

// The complement of a basis blade is a basis blade up to its sign: blade k of a grade has
// the complement sign[k] times blade index[k] of the other grade. Read off the library's
// complement at compile time, so the table cannot disagree with it.
template <size_t N> struct lm_blade_map {
    std::array<size_t, N> index{};
    std::array<bool, N> negative{};
};

template <typename Img, size_t N, typename T, typename Cmpl>
consteval lm_blade_map<N> lm_complements(Cmpl cmpl_of)
{
    lm_blade_map<N> r{};
    for (size_t k = 0; k < N; ++k) {
        auto const c = lm_comps(cmpl_of(lm_unit<Img, N, T>(k)));
        for (size_t i = 0; i < N; ++i)
            if (c[i] != T(0.0)) {
                r.index[k] = i;
                r.negative[k] = c[i] < T(0.0);
            }
    }
    return r;
}

// l_cmpl( transpose(f)( r_cmpl(e_k) ) ) * s for every blade e_k of one grade, from f's
// images of the complementary grade: r_cmpl(e_k) is one blade there, the transpose's
// image of it is one row of f's matrix, and l_cmpl undoes r_cmpl blade by blade. So
// component i of image k is one entry of f's matrix, signed and scaled: no product is
// formed. Written as loops into the new map's own images: level with the same block of
// plain arrays, where a copy of finished images costs a third more, and every entry
// written out by itself, which the compiler does not vectorize, twice the time.
template <auto C, typename Out, typename Img, size_t N, typename T>
constexpr void lm_between_complements(std::array<Out, N>& out,
                                      std::array<Img, N> const& img, T s)
{
    std::array<std::array<T, N>, N> m{};
    for (size_t j = 0; j < N; ++j)
        m[j] = lm_comps(img[j]);
    for (size_t k = 0; k < N; ++k) {
        std::array<T, N> c{};
        for (size_t i = 0; i < N; ++i) {
            T const x = s * m[C.index[i]][C.index[k]];
            c[i] = C.negative[i] != C.negative[k] ? -x : x;
        }
        out[k] = lm_from<Out>(c);
    }
}

// det(f) f^-1 at every grade, through the transpose between complements; the images of
// grade k are scaled by s_k, the pseudoscalar's image is sdet (adjugate: s_k =
// det^(k-1); inverse: s_k = 1 / det)
template <typename T>
inline pga::LinearMap3dp<T> lm_by_complements(pga::LinearMap3dp<T> const& f, T s1, T s2,
                                              T s3, T sdet)
{
    using namespace hd::ga::pga;
    constexpr auto rc = [](auto const& X) { return r_cmpl(X); };
    constexpr auto c1 = lm_complements<Vec3dp<T>, 4, T>(rc);
    constexpr auto c2 = lm_complements<BiVec3dp<T>, 6, T>(rc);
    constexpr auto c3 = lm_complements<TriVec3dp<T>, 4, T>(rc);
    auto r = lm_access::to_fill<LinearMap3dp<T>>();
    lm_between_complements<c1>(lm_access::v(r), f.trivec_images(), s1);
    lm_between_complements<c2>(lm_access::b(r), f.bivec_images(), s2);
    lm_between_complements<c3>(lm_access::t(r), f.vec_images(), s3);
    lm_access::det(r) = sdet;
    return r;
}

template <typename T>
inline pga::LinearMap2dp<T> lm_by_complements(pga::LinearMap2dp<T> const& f, T s1, T s2,
                                              T sdet)
{
    using namespace hd::ga::pga;
    constexpr auto rc = [](auto const& X) { return cmpl(X); };
    constexpr auto c1 = lm_complements<Vec2dp<T>, 3, T>(rc);
    constexpr auto c2 = lm_complements<BiVec2dp<T>, 3, T>(rc);
    auto r = lm_access::to_fill<LinearMap2dp<T>>();
    lm_between_complements<c1>(lm_access::v(r), f.bivec_images(), s1);
    lm_between_complements<c2>(lm_access::b(r), f.vec_images(), s2);
    lm_access::det(r) = sdet;
    return r;
}

template <typename T>
inline ega::LinearMap3d<T> lm_by_complements(ega::LinearMap3d<T> const& f, T s1, T s2,
                                             T sdet)
{
    using namespace hd::ga::ega;
    constexpr auto rc = [](auto const& X) { return cmpl(X); };
    constexpr auto c1 = lm_complements<Vec3d<T>, 3, T>(rc);
    constexpr auto c2 = lm_complements<BiVec3d<T>, 3, T>(rc);
    auto r = lm_access::to_fill<LinearMap3d<T>>();
    lm_between_complements<c1>(lm_access::v(r), f.bivec_images(), s1);
    lm_between_complements<c2>(lm_access::b(r), f.vec_images(), s2);
    lm_access::det(r) = sdet;
    return r;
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
HD_GA_LM_FORCE_INLINE LinearMap3dp<T> inverse(LinearMap3dp<T> const& f)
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
HD_GA_LM_FORCE_INLINE LinearMap2dp<T> inverse(LinearMap2dp<T> const& f)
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
        using hd::ga::detail::lm_bi2dp, hd::ga::detail::lm_bi3dp;
        for (size_t k = 0; k < 6; ++k)
            b_[k] = wdg(v_[lm_bi3dp[k][0]], v_[lm_bi3dp[k][1]]);
        // the planes' images from the lines', as in LinearMap3dp
        t_[0] = T(wdg(b_[1], v_[2]));
        t_[1] = T(wdg(b_[2], v_[0]));
        t_[2] = T(wdg(b_[0], v_[1]));
        t_[3] = -T(wdg(b_[3], v_[0]));

        // back: back(Y) = l_cmpl(transpose(P)(cmpl(Y))), transpose(P)(e_i) = row i
        std::array<BiVec3dp<T>, 3> rr{}; // transpose(P) of the image's basis lines
        for (size_t k = 0; k < 3; ++k)
            rr[k] = wdg(row[lm_bi2dp[k][0]], row[lm_bi2dp[k][1]]);
        using hd::ga::detail::lm_pick, hd::ga::detail::lm_unit;
        for (size_t i = 0; i < 3; ++i)
            rays_[i] = l_cmpl(lm_pick(rr, cmpl(lm_unit<Vec2dp<T>, 3, T>(i)), T(1.0)));
        for (size_t k = 0; k < 3; ++k)
            planes_[k] =
                l_cmpl(lm_pick(row, cmpl(lm_unit<BiVec2dp<T>, 3, T>(k)), T(1.0)));
        T const ps = T(cmpl(Scalar2dp<T>(1.0)));   // cmpl(1), an e321 multiple
        center_ = l_cmpl(ps * wdg(rr[1], row[0])); // rr[1] = row[2] ^ row[1]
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
    return hd::ga::detail::lm_combine(
        hd::ga::detail::lm_comps(X),
        std::array<Vec2dp<T>, 4>{cam.vec_image(0), cam.vec_image(1), cam.vec_image(2),
                                 cam.vec_image(3)});
}

// a line's image line
template <typename T>
    requires(numeric_type<T>)
inline BiVec2dp<T> project(Camera3dp<T> const& cam, BiVec3dp<T> const& B)
{
    return hd::ga::detail::lm_combine(
        hd::ga::detail::lm_comps(B),
        std::array<BiVec2dp<T>, 6>{cam.bivec_image(0), cam.bivec_image(1),
                                   cam.bivec_image(2), cam.bivec_image(3),
                                   cam.bivec_image(4), cam.bivec_image(5)});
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
    return hd::ga::detail::lm_combine(
        hd::ga::detail::lm_comps(x),
        std::array<BiVec3dp<T>, 3>{cam.ray_image(0), cam.ray_image(1), cam.ray_image(2)});
}

// the plane of an image line: through the center and every line imaged onto it
template <typename T>
    requires(numeric_type<T>)
inline TriVec3dp<T> back_project(Camera3dp<T> const& cam, BiVec2dp<T> const& l)
{
    return hd::ga::detail::lm_combine(hd::ga::detail::lm_comps(l),
                                      std::array<TriVec3dp<T>, 3>{cam.plane_image(0),
                                                                  cam.plane_image(1),
                                                                  cam.plane_image(2)});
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
HD_GA_LM_FORCE_INLINE LinearMap3d<T> inverse(LinearMap3d<T> const& f)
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
