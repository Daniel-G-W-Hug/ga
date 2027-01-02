#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <array>       // std::array (the partial derivatives)
#include <cmath>       // std::sqrt
#include <type_traits> // std::invoke_result_t, std::is_same_v, std::remove_cvref_t
#include <utility>     // std::forward

#include "../ga_usr_consts.hpp" // named basis-blade constants
#include "../ga_usr_fd.hpp"     // fd_scheme, central/compact schemes, fd_derivative
#include "ga_sta4ds_ops.hpp"    // sta4ds ops (products, basics, exp/log, transform)

/////////////////////////////////////////////////////////////////////////////////////////
// provides sta4ds differential operations on multivector FIELDS:
//
// - nabla()                        -> the vector derivative, sum_mu e^mu * d_mu f
// - nabla_contract()               -> inner derivative  (grade-lowering part of nabla)
// - nabla_wdg()                    -> outer derivative  (grade-raising part of nabla)
// - dalembertian()                 -> the wave operator, nabla . nabla
//
// A FIELD is any callable f(x) of a spacetime position, returning a multivector type.
// Nothing is stored: the operators sample the callable, so analytic and tabulated
// fields are treated alike. Each takes the step h as its last argument, or the
// length over which the field changes, nabla(f, x, field_length(0.5)), or neither, when
// the step follows the size of x alone (see field_length in ga_usr_fd.hpp). An even order
// is a template argument: nabla<4>(f, x). The default is order 2.
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::detail {

// Helpers for the sta4ds field operators. Kept in hd::ga::detail (NOT
// hd::ga::sta::detail): opening a detail namespace inside hd::ga::sta shadows the
// hd::ga::detail names that the algebra headers use unqualified, and whether that
// breaks the build then depends on include order.

// mu-th coordinate direction of sta4ds, in the library's order (g1, g2, g3 space,
// g4 time)
template <typename T> inline Vec4ds<T> sta4ds_basis(int mu)
{
    switch (mu) {
        case 0:
            return Vec4ds<T>(T(1.0), T(0.0), T(0.0), T(0.0));
        case 1:
            return Vec4ds<T>(T(0.0), T(1.0), T(0.0), T(0.0));
        case 2:
            return Vec4ds<T>(T(0.0), T(0.0), T(1.0), T(0.0));
        default:
            return Vec4ds<T>(T(0.0), T(0.0), T(0.0), T(1.0));
    }
}

// mu-th RECIPROCAL direction: e^mu . e_nu = delta. For the orthogonal standard basis
// this is inv(e_mu) = e_mu / (e_mu . e_mu), i.e. -g1, -g2, -g3, +g4. Using e_mu here
// instead would silently flip every spacelike term -- see the block in the ops header.
template <typename T> inline Vec4ds<T> sta4ds_rec_basis(int mu)
{
    return (mu == 3) ? sta4ds_basis<T>(mu) : Vec4ds<T>(-sta4ds_basis<T>(mu));
}

// directional derivative of a field along coordinate mu -- apply_scheme() owns the
// weight loop and rejects a scheme that cannot be evaluated at a single point
template <typename F>
inline MVec4ds<value_t> sta4ds_axis_deriv(F&& f, Vec4ds<value_t> const& x, int mu,
                                          fd_scheme const& sc, value_t h)
{
    Vec4ds<value_t> const e = sta4ds_basis<value_t>(mu);
    return apply_scheme<MVec4ds<value_t>>(
        sc, [&](value_t off) { return f(x + off * e); }, h);
}

// A FIELD OF ONE GRADE. Its partial derivatives are kept in its own type, and the two
// parts of nabla are written out in their components (below) -- a scalar, a vector (a
// potential) or a bivector (the Faraday bivector); the reason is in
// ga_ega3d_ops_calculus.hpp. Here the full products are of 16 components with 16, and the
// general form cost some 20 times the 24 partial derivatives of a bivector field. Fields
// of the other grades and of mixed ones take the general form, the tests' reference.
template <typename F>
using sta4ds_field_t =
    std::remove_cvref_t<std::invoke_result_t<F, Vec4ds<value_t> const&>>;

template <typename T>
concept sta4ds_one_grade =
    std::is_same_v<T, Scalar4ds<value_t>> || std::is_same_v<T, Vec4ds<value_t>> ||
    std::is_same_v<T, BiVec4ds<value_t>> || std::is_same_v<T, TriVec4ds<value_t>> ||
    std::is_same_v<T, PScalar4ds<value_t>>;

// x moved by `off` along axis i: that component alone changes
inline Vec4ds<value_t> sta4ds_moved(Vec4ds<value_t> x, int i, value_t off)
{
    if (i == 0) x.x += off;
    else if (i == 1) x.y += off;
    else if (i == 2) x.z += off;
    else x.w += off;
    return x;
}

// f at the point x moved by off along axis i, the sampler of detail::central_diff
template <typename T, typename F> inline auto sta4ds_at(F& f, Vec4ds<value_t> const& x)
{
    return [&f, &x](int i, value_t off) -> T { return f(sta4ds_moved(x, i, off)); };
}

// The parts are sums over the RECIPROCAL basis, -g1, -g2, -g3, +g4: d[mu] is the partial
// derivative along coordinate mu, the metric's signs are in the components below.

// the grade-lowering part of nabla f
inline Scalar4ds<value_t> sta4ds_lower(std::array<Vec4ds<value_t>, 4> const& d)
{
    return Scalar4ds<value_t>(d[0].x + d[1].y + d[2].z + d[3].w);
}
inline Vec4ds<value_t> sta4ds_lower(std::array<BiVec4ds<value_t>, 4> const& d)
{
    // for the Faraday bivector the source term J of nabla F = J
    return Vec4ds<value_t>(d[2].my - d[1].mz - d[3].vx, d[0].mz - d[2].mx - d[3].vy,
                           d[1].mx - d[0].my - d[3].vz, d[0].vx + d[1].vy + d[2].vz);
}
inline BiVec4ds<value_t> sta4ds_lower(std::array<TriVec4ds<value_t>, 4> const& d)
{
    return BiVec4ds<value_t>(d[2].y - d[1].z, d[0].z - d[2].x, d[1].x - d[0].y,
                             d[0].w + d[3].x, d[1].w + d[3].y, d[2].w + d[3].z);
}
inline TriVec4ds<value_t> sta4ds_lower(std::array<PScalar4ds<value_t>, 4> const& d)
{
    return TriVec4ds<value_t>(value_t(d[0]), value_t(d[1]), value_t(d[2]),
                              -value_t(d[3]));
}

// ... and the grade-raising part
inline Vec4ds<value_t> sta4ds_raise(std::array<Scalar4ds<value_t>, 4> const& d)
{
    return Vec4ds<value_t>(-value_t(d[0]), -value_t(d[1]), -value_t(d[2]), value_t(d[3]));
}
inline BiVec4ds<value_t> sta4ds_raise(std::array<Vec4ds<value_t>, 4> const& d)
{
    // for a potential A the field bivector F = nabla_^ A
    return BiVec4ds<value_t>(-d[0].w - d[3].x, -d[1].w - d[3].y, -d[2].w - d[3].z,
                             d[2].y - d[1].z, d[0].z - d[2].x, d[1].x - d[0].y);
}
inline TriVec4ds<value_t> sta4ds_raise(std::array<BiVec4ds<value_t>, 4> const& d)
{
    // for the Faraday bivector zero: no magnetic monopoles, and Faraday's law
    return TriVec4ds<value_t>(d[2].vy - d[1].vz + d[3].mx, d[0].vz - d[2].vx + d[3].my,
                              d[1].vx - d[0].vy + d[3].mz, -d[0].mx - d[1].my - d[2].mz);
}

inline PScalar4ds<value_t> sta4ds_raise(std::array<TriVec4ds<value_t>, 4> const& d)
{
    return PScalar4ds<value_t>(-d[0].x - d[1].y - d[2].z - d[3].w);
}

// nabla f = its lowering part + its raising part, each times the factor k: the full
// multivector is put together from the finished grades, last
template <typename T>
inline MVec4ds<value_t> sta4ds_nabla(std::array<T, 4> const& d, double k)
{
    if constexpr (std::is_same_v<T, Scalar4ds<value_t>>) {
        return MVec4ds<value_t>(sta4ds_raise(d) * k);
    }
    else if constexpr (std::is_same_v<T, PScalar4ds<value_t>>) {
        return MVec4ds<value_t>(sta4ds_lower(d) * k);
    }
    else if constexpr (std::is_same_v<T, Vec4ds<value_t>>) {
        return MVec4ds<value_t>(sta4ds_lower(d) * k, sta4ds_raise(d) * k,
                                PScalar4ds<value_t>{});
    }
    else if constexpr (std::is_same_v<T, TriVec4ds<value_t>>) {
        return MVec4ds<value_t>(Scalar4ds<value_t>{}, sta4ds_lower(d) * k,
                                sta4ds_raise(d) * k);
    }
    else {
        return MVec4ds<value_t>(sta4ds_lower(d) * k, sta4ds_raise(d) * k);
    }
}

} // namespace hd::ga::detail


namespace hd::ga::sta {

////////////////////////////////////////////////////////////////////////////////
// the spacetime vector derivative
////////////////////////////////////////////////////////////////////////////////
//
// Unlike its ega counterparts this operator is written over the RECIPROCAL basis,
//
//     nabla = e^mu d_mu ,      e^mu . e_nu = delta^mu_nu
//
// which in the metric {-1,-1,-1,+1} means e^1 = -g1, e^2 = -g2, e^3 = -g3 and
// e^4 = +g4. Writing the sum over the basis instead -- as the ega layers legitimately
// do, since there e^i = e_i -- would flip the sign of every spacelike term, and would
// do so SILENTLY, because the result is still a well-formed multivector. The general
// frame is available as reciprocal_frame(); for this orthogonal basis it reduces to
// inv(e_mu), which is what sta4ds_rec_basis() uses.
//
// TIME IS A COORDINATE HERE. Unlike ega, where time had to be carried as a separate
// argument, x is a spacetime position and d/dt is just d_4. So there is no d_dt():
// the fourth term of the sum is the time derivative.
//
// The grade split is the same as everywhere: for a grade-k field the inner derivative
// is gr_{k-1}(nabla f) and the outer one gr_{k+1}(nabla f). For the Faraday bivector
// F those two parts are the two halves of Maxwell's equation, nabla F = J, with
// nabla_contract(F) = J (sources) and nabla_^ F = 0 (no magnetic monopoles).
//
// NAMING -- why these are not called div and curl
//
// The classical trio are single GRADES of the pair above, not operators in their own
// right, so naming the operators after them would be wrong almost everywhere:
//
//     grad = the OUTER derivative of a SCALAR field
//     div  = the INNER derivative of a VECTOR field
//     curl = the DUAL of the outer derivative of a vector field, in 3d only
//
// Three consequences:
//
//   - nabla_contract is a divergence at exactly one grade. On a bivector field it returns
//   a
//     vector, on a trivector field a bivector; neither is a divergence in any classical
//     sense. Likewise nabla_wdg is a gradient only on a scalar field.
//   - nabla_wdg(A) is not curl A but its DUAL: the two carry the same components and
//     different meaning, a bivector (the plane) versus a vector (the axis). The
//     classical vector is dual(nabla_wdg(A)) -- the DUAL, which carries the metric,
//     not the complement (ega cannot distinguish them, sta4ds can) and not I * (...),
//     which is a different map again away from grades 0, 1 and 4.
//   - curl is 3d-only. The outer derivative of a vector field is a pseudoscalar in 2d
//     and, as in 3d, a bivector in sta4ds -- but there its dual is a bivector again,
//     with no axis vector to call the curl. So the name would mean something different,
//     or nothing, per algebra; nabla_contract / nabla_wdg mean the same in all of them.
//
// nabla_contract carries the name of its product, the right contraction (d_mu f) >> e^mu,
// as nabla_wdg carries the name of the outer one. The literature on geometric calculus
// writes nabla . f for it, with a dot that lowers the grade (nabla . F = J); dot() is
// zero between different grades, and the two agree for a vector field alone.
//
// A COMMON MISREADING: "gradient = divergence + curl". The identity is
//
//     nabla A = nabla . A + nabla_^ A          for a VECTOR field A
//
// whose left side is the vector derivative, not the gradient, and whose second term is
// the dual of the curl. For a SCALAR field the inner part vanishes identically, so
// there nabla phi IS the gradient and nothing is added to it.
//
// TESTING A RESULT FOR ZERO: nrm() CANNOT DO IT HERE. In a Minkowski metric the
// norm is null-capable -- nrm(X) == 0 holds for a whole cone of non-zero X -- so
// "nrm(nabla f) < tol" is NOT a check that the field solves its equation. It will
// report success for a field that does not. Compare componentwise instead. This is
// not hypothetical: while writing the tests for this header a plane wave with the
// wrong magnetic pairing gave nabla F with components of order 0.1 and nrm exactly
// 0, and the nrm-based check passed.
//
// The d'Alembertian is nabla . nabla = d_4^2 - d_1^2 - d_2^2 - d_3^2, a scalar
// operator, so it preserves the grade of the field. Note the sign convention: it
// follows the metric, so a wave equation reads box f = 0 with no extra minus.
////////////////////////////////////////////////////////////////////////////////

// nabla f at the spacetime point x -- the full vector derivative
template <typename F>
inline auto nabla(F&& f, Vec4ds<value_t> const& x, fd_scheme const& sc,
                  detail::op_step step = {})
{
    // the step follows the size of the event's COORDINATES, which is what round-off
    // sees: not nrm(x), which in this metric vanishes on the whole light cone -- until
    // 2026-10-27 an event at (1e8, 0, 0, 1e8) got the step of the origin, a few hundred
    // ulps of its coordinates, and its gradient came out 1e-3 off
    detail::require_deriv(sc, 1, "nabla");
    value_t const h = step.at(sc, std::sqrt(detail::coeff_sq(x)));

    MVec4ds<value_t> acc{};
    for (int mu = 0; mu < 4; ++mu) {
        acc = acc + MVec4ds<value_t>(detail::sta4ds_rec_basis<value_t>(mu)) *
                        detail::sta4ds_axis_deriv(f, x, mu, sc, h);
    }
    return acc;
}

// ... of a scalar, vector or bivector field, by its components (the same result, see
// detail::sta4ds_nabla)
template <typename F>
    requires detail::sta4ds_one_grade<detail::sta4ds_field_t<F>>
inline auto nabla(F&& f, Vec4ds<value_t> const& x, fd_scheme const& sc,
                  detail::op_step step = {})
{
    detail::require_deriv(sc, 1, "nabla");
    value_t const h = step.at(sc, std::sqrt(detail::coeff_sq(x)));
    using ret_t = detail::sta4ds_field_t<F>;
    return detail::scheme_sums<1, ret_t, 4>(
        sc, detail::sta4ds_at<ret_t>(f, x), h,
        [](auto const& d, double k) { return detail::sta4ds_nabla(d, k); });
}

template <int Order = 2, typename F>
inline auto nabla(F&& f, Vec4ds<value_t> const& x, detail::op_step step = {})
{
    return nabla(std::forward<F>(f), x, detail::cached_central_scheme<1, Order>(), step);
}

template <int Order = 2, typename F>
    requires detail::sta4ds_one_grade<detail::sta4ds_field_t<F>>
inline auto nabla(F&& f, Vec4ds<value_t> const& x, detail::op_step step = {})
{
    using ret_t = detail::sta4ds_field_t<F>;
    using diff = detail::central_diff<1, Order>;
    value_t const h = step.template at<diff>(std::sqrt(detail::coeff_sq(x)));
    return detail::sta4ds_nabla(
        diff::template sums<ret_t, 4>(detail::sta4ds_at<ret_t>(f, x), h),
        diff::factor(h));
}

// The inner and outer derivatives are the two grade projections of nabla f, deduced
// from the callable's return type. The extreme cases are identically zero: a scalar
// field has no inner derivative, a pseudoscalar field no outer one.

// inner derivative: sum_mu (d_mu f) >> e^mu  (grade lowering)
template <int Order = 2, typename F>
inline auto nabla_contract(F&& f, Vec4ds<value_t> const& x, detail::op_step step = {})
{
    using ret_t = detail::sta4ds_field_t<F>;

    if constexpr (std::is_same_v<ret_t, Scalar4ds<value_t>>) {
        return Scalar4ds<value_t>(0.0); // a scalar field has no inner derivative
    }
    else if constexpr (detail::sta4ds_one_grade<ret_t>) {
        // that grade alone is computed
        using diff = detail::central_diff<1, Order>;
        value_t const h = step.template at<diff>(std::sqrt(detail::coeff_sq(x)));
        return detail::sta4ds_lower(
                   diff::template sums<ret_t, 4>(detail::sta4ds_at<ret_t>(f, x), h)) *
               diff::factor(h);
    }
    else {
        return nabla<Order>(std::forward<F>(f), x, step); // the caller projects
    }
}

// outer derivative: nabla_^ f  (grade raising)
template <int Order = 2, typename F>
inline auto nabla_wdg(F&& f, Vec4ds<value_t> const& x, detail::op_step step = {})
{
    using ret_t = detail::sta4ds_field_t<F>;

    if constexpr (std::is_same_v<ret_t, PScalar4ds<value_t>>) {
        return PScalar4ds<value_t>(0.0); // no grade above the pseudoscalar
    }
    else if constexpr (detail::sta4ds_one_grade<ret_t>) {
        // that grade alone is computed
        using diff = detail::central_diff<1, Order>;
        value_t const h = step.template at<diff>(std::sqrt(detail::coeff_sq(x)));
        return detail::sta4ds_raise(
                   diff::template sums<ret_t, 4>(detail::sta4ds_at<ret_t>(f, x), h)) *
               diff::factor(h);
    }
    else {
        return nabla<Order>(std::forward<F>(f), x, step); // the caller projects
    }
}

// the d'Alembertian, nabla . nabla = d_4^2 - d_1^2 - d_2^2 - d_3^2. A scalar
// operator, so it preserves the grade of the field. Where the field's nabla f is known as
// a function G, nabla(G, x) is the better d'Alembertian, by first differences in the
// place of second ones (measured: some 660 times more accurate at order 2 and the default
// steps, 220 times at order 4).
template <typename F>
inline auto dalembertian(F&& f, Vec4ds<value_t> const& x, fd_scheme const& sc,
                         detail::op_step step = {})
{
    // the coordinates' size, not nrm(x), as in nabla
    detail::require_deriv(sc, 2, "dalembertian");
    value_t const h = step.at(sc, std::sqrt(detail::coeff_sq(x)));

    MVec4ds<value_t> acc{};
    for (int mu = 0; mu < 4; ++mu) {
        // the metric sign of the coordinate: +1 for time, -1 for the space directions
        value_t const g = (mu == 3) ? value_t(1.0) : value_t(-1.0);
        acc = acc + g * detail::sta4ds_axis_deriv(f, x, mu, sc, h);
    }
    return acc;
}

// ... of a field of one grade: summed in the field's own type, the field at x itself
// sampled once by the default scheme
template <typename F>
    requires detail::sta4ds_one_grade<detail::sta4ds_field_t<F>>
inline auto dalembertian(F&& f, Vec4ds<value_t> const& x, fd_scheme const& sc,
                         detail::op_step step = {})
{
    using ret_t = detail::sta4ds_field_t<F>;
    detail::require_deriv(sc, 2, "dalembertian");
    value_t const h = step.at(sc, std::sqrt(detail::coeff_sq(x)));
    return detail::scheme_sums<2, ret_t, 4>(
        sc, detail::sta4ds_at<ret_t>(f, x), h, [](auto const& d, double k) {
            return MVec4ds<value_t>((d[3] - d[0] - d[1] - d[2]) * k);
        });
}

template <int Order = 2, typename F>
inline auto dalembertian(F&& f, Vec4ds<value_t> const& x, detail::op_step step = {})
{
    return dalembertian(std::forward<F>(f), x, detail::cached_central_scheme<2, Order>(),
                        step);
}

template <int Order = 2, typename F>
    requires detail::sta4ds_one_grade<detail::sta4ds_field_t<F>>
inline auto dalembertian(F&& f, Vec4ds<value_t> const& x, detail::op_step step = {})
{
    using ret_t = detail::sta4ds_field_t<F>;
    using diff = detail::central_diff<2, Order>;
    value_t const h = step.template at<diff>(std::sqrt(detail::coeff_sq(x)));
    // the middle value counts in every axis's sum, with the metric's signs
    ret_t const middle = ((1.0 - 3.0) * diff::center) * ret_t(f(x));
    auto const d = diff::template sums<ret_t, 4>(detail::sta4ds_at<ret_t>(f, x), h);
    return MVec4ds<value_t>((middle + d[3] - d[0] - d[1] - d[2]) * diff::factor(h));
}

} // namespace hd::ga::sta
