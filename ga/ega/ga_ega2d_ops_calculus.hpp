#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "../ga_usr_consts.hpp" // named basis-blade constants
#include "../ga_usr_fd.hpp"     // fd_scheme, central/compact schemes, fd_derivative
#include "../ga_usr_grid.hpp"   // grid_field, grid_derivative (the grid operators)
#include "ga_ega2d_ops.hpp"     // ega2d ops (products, basics, exp/log, rotations)

#include <array>       // std::array (a grid field's two partials)
#include <cmath>       // std::sqrt
#include <stdexcept>   // std::invalid_argument (grid_flux)
#include <string>      // std::to_string
#include <type_traits> // std::invoke_result_t, std::is_same_v, std::remove_cvref_t
#include <utility>     // std::forward

/////////////////////////////////////////////////////////////////////////////////////////
// provides ega2d differential operations on multivector FIELDS:
//
// - nabla()                        -> the vector derivative, sum_i e_i * d_i f
// - nabla_contract()               -> inner derivative  (grade-lowering part of nabla)
// - nabla_wdg()                    -> outer derivative  (grade-raising part of nabla)
// - laplacian()                    -> the scalar (grade-preserving) operator sum_i d_i^2
// - d_dt()                         -> the time derivative of a time-dependent field
//
// A FIELD is any callable, f(r) or f(r, t), returning a multivector type. Nothing is
// stored: the operators sample the callable, so analytic and tabulated fields are
// treated alike and no grid, no ownership and no allocation are involved.
//
// The 2d counterpart of ga_ega3d_ops_calculus.hpp; see that header for the reasoning.
// In 2d the grade ladder is shorter, so:
//
//     scalar field  phi : nabla_^ phi = grad phi              (a vector)
//     vector field  A   : nabla . A   = div A                 (a scalar)
//                         nabla_^ A   = the scalar curl       (a pseudoscalar)
//     pseudoscalar  p   : nabla_contract(p)                   (a vector)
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
//     which is a different map again away from grades 0 and 1.
//   - curl is 3d-only. The outer derivative of a vector field is a pseudoscalar in 2d
//     and, as in 3d, a bivector in sta4ds -- but there its dual is a bivector again,
//     with no axis vector to call the curl. So the name would mean something different,
//     or nothing, per algebra; nabla_contract / nabla_wdg mean the same in all of them.
//
// nabla_contract carries the name of its product, the right contraction (d_i f) >> e_i,
// as nabla_wdg carries the name of the outer one. The literature on geometric calculus
// writes nabla . f for it, with a dot that lowers the grade; dot() is zero between
// different grades, and the two agree for a vector field alone: nabla . A = div A.
//
// A COMMON MISREADING: "gradient = divergence + curl". The identity is
//
//     nabla A = nabla . A + nabla_^ A          for a VECTOR field A
//
// whose left side is the vector derivative, not the gradient, and whose second term is
// the dual of the curl. For a SCALAR field the inner part vanishes identically, so
// there nabla phi IS the gradient and nothing is added to it.
//
// The 2d curl is a pseudoscalar rather than a bivector-valued object, which is the
// usual "curl is a scalar in the plane" statement read off the grade structure.
//
// Each takes the step h as its last argument, or the length over which the field changes,
// nabla(f, r, field_length(0.5)), or neither, when the step follows |r| alone (see
// field_length in ga_usr_fd.hpp: far from the origin that is too large). An even order is
// a template argument: nabla<4>(f, r). The default is order 2. A field of one grade costs
// what the classical expressions written out by hand cost.
//
// nabla, nabla_contract, nabla_wdg and laplacian also take a GRID field, grid_field<T, 2>
// of ga_usr_grid.hpp, and an even scheme order, and return a grid of the same
// geometry: the same sums at every node, the differences grid_derivative()'s.
//
// nabla_wdg and nabla_contract also take a STAGGERED field, staggered_field<T, 2>, each
// component at the center of its blade's cell -- Yee's lattice, E on the edges, B = B_z
// e12 on the faces -- and return a staggered field again, without interpolation (see the
// section at the end).
//
// grid_flux(E, lo, hi[, order]) is the outward flux of a vector field through the surface
// of a box of nodes, the integral of E ^ dA (a pseudoscalar) -- with grid_integral of
// nabla_contract(E) the discrete Gauss law, exact on a staggered field at order 2.
//
// grid_surface_integral(f, lo, hi[, order]) is the integral of n f |dl| over the box's
// boundary, n the outward normal, for a field of any grade -- with grid_integral of
// nabla(f) the fundamental theorem of calculus on a box. For a vector field E its scalar
// part is grid_flux's outflow, its pseudoscalar part the circulation, the integral of
// n ^ E.
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::detail {

// Helpers for the ega2d field operators. Kept in hd::ga::detail (NOT
// hd::ga::ega::detail): opening a detail namespace inside hd::ga::ega shadows
// the hd::ga::detail names that the algebra headers use unqualified, and whether
// that breaks the build then depends on include order.

// i-th cartesian basis vector of ega2d
template <typename T> constexpr Vec2d<T> ega2d_basis(int i)
{
    return (i == 0) ? Vec2d<T>(T(1.0), T(0.0)) : Vec2d<T>(T(0.0), T(1.0));
}

// The products of the basis vector of axis A with a staggered field's component that
// its nabla_wdg and nabla_contract sum over the axes, for detail::axis_sweep, which
// evaluates them on the basis blades at compile time and applies them as the signed
// permutations they are: the outer product, and the grade-lowering part of the geometric
// product -- the right contraction d >> e_i. The left one, e_i << d, differs from it by a
// sign on the pseudoscalar (e1 << e12 = -e2, while e12 >> e1 = e1 * e12 = e2).
struct ega2d_basis_wdg {
    template <std::size_t A, typename T>
    constexpr auto operator()(std::integral_constant<std::size_t, A>, T const& d) const
    {
        using namespace hd::ga::ega; // the products: the types live in hd::ga
        return wdg(ega2d_basis<value_t>(int(A)), d);
    }
};

struct ega2d_basis_lower {
    template <std::size_t A, typename T>
    constexpr auto operator()(std::integral_constant<std::size_t, A>, T const& d) const
    {
        using namespace hd::ga::ega;
        Vec2d<value_t> const e = ega2d_basis<value_t>(int(A));
        if constexpr (std::is_same_v<T, Vec2d<value_t>>) {
            return gr0(e * d);
        }
        else {
            return e * d; // a vector times the pseudoscalar is a vector
        }
    }
};

// directional derivative of a field along axis i -- apply_scheme() owns the weight
// loop and rejects a scheme that cannot be evaluated at a single point
template <typename F>
inline MVec2d<value_t> ega2d_axis_deriv(F&& f, Vec2d<value_t> const& r, int i,
                                        fd_scheme const& sc, value_t h)
{
    Vec2d<value_t> const e = ega2d_basis<value_t>(i);
    return apply_scheme<MVec2d<value_t>>(
        sc, [&](value_t off) { return f(r + off * e); }, h);
}

// A FIELD OF ONE GRADE. Its partial derivatives are kept in its own type, and the two
// parts of nabla are written out in their components (below), as in ega3d, whose header
// says why: up to 17 times less work there for the same numbers.
template <typename F>
using ega2d_field_t = std::remove_cvref_t<std::invoke_result_t<F, Vec2d<value_t> const&>>;

template <typename T>
concept ega2d_one_grade =
    std::is_same_v<T, Scalar2d<value_t>> || std::is_same_v<T, Vec2d<value_t>> ||
    std::is_same_v<T, PScalar2d<value_t>>;

// r moved by `off` along axis i: that component alone changes
inline Vec2d<value_t> ega2d_moved(Vec2d<value_t> r, int i, value_t off)
{
    (i == 0 ? r.x : r.y) += off;
    return r;
}

// f at the point r moved by off along axis i, the sampler of detail::central_diff
template <typename T, typename F> inline auto ega2d_at(F& f, Vec2d<value_t> const& r)
{
    return [&f, &r](int i, value_t off) -> T { return f(ega2d_moved(r, i, off)); };
}

// the grade-lowering part of nabla f, d[i] the partial derivative along e_i
inline Scalar2d<value_t> ega2d_lower(std::array<Vec2d<value_t>, 2> const& d)
{
    return Scalar2d<value_t>(d[0].x + d[1].y); // div
}
inline Vec2d<value_t> ega2d_lower(std::array<PScalar2d<value_t>, 2> const& d)
{
    return Vec2d<value_t>(-value_t(d[1]), value_t(d[0])); // e1 e12 = e2, e2 e12 = -e1
}

// ... and the grade-raising part
inline Vec2d<value_t> ega2d_raise(std::array<Scalar2d<value_t>, 2> const& d)
{
    return Vec2d<value_t>(value_t(d[0]), value_t(d[1])); // grad
}
inline PScalar2d<value_t> ega2d_raise(std::array<Vec2d<value_t>, 2> const& d)
{
    return PScalar2d<value_t>(d[0].y - d[1].x); // the scalar curl
}

// nabla f = its lowering part + its raising part, each times the factor k: the full
// multivector is put together from the finished grades, last
template <typename T>
inline MVec2d<value_t> ega2d_nabla(std::array<T, 2> const& d, double k)
{
    if constexpr (std::is_same_v<T, Scalar2d<value_t>>) {
        return MVec2d<value_t>(ega2d_raise(d) * k);
    }
    else if constexpr (std::is_same_v<T, PScalar2d<value_t>>) {
        return MVec2d<value_t>(ega2d_lower(d) * k);
    }
    else {
        return MVec2d<value_t>(ega2d_lower(d) * k, Vec2d<value_t>{}, ega2d_raise(d) * k);
    }
}

// nabla's two parts on a grid field of the type T (detail::node_part, node_nabla)
template <typename T>
using ega2d_low_t = std::remove_cvref_t<decltype(ega2d_lower(std::array<T, 2>{}))>;
template <typename T>
using ega2d_high_t = std::remove_cvref_t<decltype(ega2d_raise(std::array<T, 2>{}))>;

struct ega2d_join {
    MVec2d<value_t> operator()(Scalar2d<value_t> const& low,
                               PScalar2d<value_t> const& high) const
    {
        return MVec2d<value_t>(low, Vec2d<value_t>{}, high);
    }
};

} // namespace hd::ga::detail


namespace hd::ga::ega {

////////////////////////////////////////////////////////////////////////////////
// METRIC ASSUMPTION -- read before porting this to another algebra
////////////////////////////////////////////////////////////////////////////////
//
// The vector derivative is properly written with the RECIPROCAL basis,
//
//     nabla = e^mu d_mu ,      e^mu . e_nu = delta^mu_nu
//
// and the implementation below uses the basis vectors e_i directly. That is
// correct here only because the ega metric is the identity, where e^i = e_i.
//
// It does NOT carry over. In sta4ds the metric is {-1,-1,-1,+1}, so
// e^1 = -g1, e^2 = -g2, e^3 = -g3 and e^4 = +g4: writing the sum with the basis
// instead of the reciprocal basis flips the sign of every spacelike term, and
// does so SILENTLY, because the result is still a well-formed multivector. A
// port to STA needs the reciprocal basis first. In PGA it cannot be ported at
// all -- a degenerate direction has no reciprocal vector.
////////////////////////////////////////////////////////////////////////////////


// nabla f at r -- the full vector derivative, as a multivector
template <typename F>
inline auto nabla(F&& f, Vec2d<value_t> const& r, fd_scheme const& sc,
                  detail::op_step step = {})
{
    detail::require_deriv(sc, 1, "nabla");
    value_t const h = step.at(sc, nrm(r));

    MVec2d<value_t> acc{};
    for (int i = 0; i < 2; ++i) {
        acc = acc + MVec2d<value_t>(detail::ega2d_basis<value_t>(i)) *
                        detail::ega2d_axis_deriv(f, r, i, sc, h);
    }
    return acc;
}

// ... of a field of one grade, by its components (the same result, see
// detail::ega2d_nabla)
template <typename F>
    requires detail::ega2d_one_grade<detail::ega2d_field_t<F>>
inline auto nabla(F&& f, Vec2d<value_t> const& r, fd_scheme const& sc,
                  detail::op_step step = {})
{
    detail::require_deriv(sc, 1, "nabla");
    value_t const h = step.at(sc, nrm(r));
    using ret_t = detail::ega2d_field_t<F>;
    return detail::scheme_sums<1, ret_t, 2>(
        sc, detail::ega2d_at<ret_t>(f, r), h,
        [](auto const& d, double k) { return detail::ega2d_nabla(d, k); });
}

template <int Order = 2, typename F>
inline auto nabla(F&& f, Vec2d<value_t> const& r, detail::op_step step = {})
{
    return nabla(std::forward<F>(f), r, detail::cached_central_scheme<1, Order>(), step);
}

template <int Order = 2, typename F>
    requires detail::ega2d_one_grade<detail::ega2d_field_t<F>>
inline auto nabla(F&& f, Vec2d<value_t> const& r, detail::op_step step = {})
{
    using ret_t = detail::ega2d_field_t<F>;
    using diff = detail::central_diff<1, Order>;
    value_t const h = step.template at<diff>(nrm(r));
    return detail::ega2d_nabla(
        diff::template sums<ret_t, 2>(detail::ega2d_at<ret_t>(f, r), h), diff::factor(h));
}

template <int Order = 2, typename F>
inline auto nabla(F&& f, Vec2d<value_t> const& r, value_t t, detail::op_step step)
{
    return nabla<Order>([&](Vec2d<value_t> const& q) { return f(q, t); }, r, step);
}

// The inner and outer derivatives are the two grade projections of nabla f, deduced
// from the callable's return type. The extreme cases are identically zero (a scalar
// field has no inner derivative, a pseudoscalar field no outer one in 2d).

// inner derivative: sum_i (d_i f) >> e_i  (grade lowering)
template <int Order = 2, typename F>
inline auto nabla_contract(F&& f, Vec2d<value_t> const& r, detail::op_step step = {})
{
    using ret_t = detail::ega2d_field_t<F>;

    if constexpr (std::is_same_v<ret_t, Scalar2d<value_t>>) {
        return Scalar2d<value_t>(0.0); // a scalar field has no inner derivative
    }
    else if constexpr (detail::ega2d_one_grade<ret_t>) {
        // that grade alone is computed
        using diff = detail::central_diff<1, Order>;
        value_t const h = step.template at<diff>(nrm(r));
        return detail::ega2d_lower(
                   diff::template sums<ret_t, 2>(detail::ega2d_at<ret_t>(f, r), h)) *
               diff::factor(h);
    }
    else {
        return nabla<Order>(std::forward<F>(f), r, step); // the caller projects
    }
}

// outer derivative: nabla_^ f  (grade raising)
template <int Order = 2, typename F>
inline auto nabla_wdg(F&& f, Vec2d<value_t> const& r, detail::op_step step = {})
{
    using ret_t = detail::ega2d_field_t<F>;

    if constexpr (std::is_same_v<ret_t, PScalar2d<value_t>>) {
        return PScalar2d<value_t>(0.0); // no grade above the pseudoscalar
    }
    else if constexpr (detail::ega2d_one_grade<ret_t>) {
        // that grade alone is computed
        using diff = detail::central_diff<1, Order>;
        value_t const h = step.template at<diff>(nrm(r));
        return detail::ega2d_raise(
                   diff::template sums<ret_t, 2>(detail::ega2d_at<ret_t>(f, r), h)) *
               diff::factor(h);
    }
    else {
        return nabla<Order>(std::forward<F>(f), r, step); // the caller projects
    }
}

// the Laplacian -- a SCALAR operator, so it preserves the grade of the field
//
// WHERE THE FIELD'S GRADIENT IS KNOWN as a function G = nabla f, nabla(G, r) is the
// better Laplacian: nabla (nabla f) = laplacian f for a field of any grade, by the
// associativity of the geometric product. It takes first differences, whose rounding
// grows as 1/h, in the place of second ones, 1/h^2 (measured: some 680 times more
// accurate at order 2 and the default steps, 230 times at order 4).
template <typename F>
inline auto laplacian(F&& f, Vec2d<value_t> const& r, fd_scheme const& sc,
                      detail::op_step step = {})
{
    detail::require_deriv(sc, 2, "laplacian");
    value_t const h = step.at(sc, nrm(r));

    MVec2d<value_t> acc{};
    for (int i = 0; i < 2; ++i) {
        acc = acc + detail::ega2d_axis_deriv(f, r, i, sc, h);
    }
    return acc;
}

// ... of a field of one grade: summed in the field's own type, the field at r itself
// sampled once by the default scheme
template <typename F>
    requires detail::ega2d_one_grade<detail::ega2d_field_t<F>>
inline auto laplacian(F&& f, Vec2d<value_t> const& r, fd_scheme const& sc,
                      detail::op_step step = {})
{
    using ret_t = detail::ega2d_field_t<F>;
    detail::require_deriv(sc, 2, "laplacian");
    value_t const h = step.at(sc, nrm(r));
    return detail::scheme_sums<2, ret_t, 2>(
        sc, detail::ega2d_at<ret_t>(f, r), h,
        [](auto const& d, double k) { return MVec2d<value_t>((d[0] + d[1]) * k); });
}

template <int Order = 2, typename F>
inline auto laplacian(F&& f, Vec2d<value_t> const& r, detail::op_step step = {})
{
    return laplacian(std::forward<F>(f), r, detail::cached_central_scheme<2, Order>(),
                     step);
}

template <int Order = 2, typename F>
    requires detail::ega2d_one_grade<detail::ega2d_field_t<F>>
inline auto laplacian(F&& f, Vec2d<value_t> const& r, detail::op_step step = {})
{
    using ret_t = detail::ega2d_field_t<F>;
    using diff = detail::central_diff<2, Order>;
    value_t const h = step.template at<diff>(nrm(r));
    // the middle value counts in every axis's sum
    ret_t const middle = (2.0 * diff::center) * ret_t(f(r));
    auto const d = diff::template sums<ret_t, 2>(detail::ega2d_at<ret_t>(f, r), h);
    return MVec2d<value_t>((middle + d[0] + d[1]) * diff::factor(h));
}

// d f / dt of a time-dependent field; the scheme chooses the derivative, so a scheme
// for the second derivative gives d^2 f / dt^2 (the wave equation's time term)
template <typename F>
inline auto d_dt(F&& f, Vec2d<value_t> const& r, value_t t, fd_scheme const& sc,
                 detail::op_step step = {})
{
    value_t const h = step.at(sc, t);

    using ret_t = std::remove_cvref_t<decltype(f(r, t))>;
    if constexpr (detail::ega2d_one_grade<ret_t>) { // summed in the field's own type
        return MVec2d<value_t>(
            apply_scheme<ret_t>(sc, [&](value_t off) { return f(r, t + off); }, h));
    }
    else {
        return apply_scheme<MVec2d<value_t>>(
            sc, [&](value_t off) { return f(r, t + off); }, h);
    }
}

template <int Order = 2, typename F>
inline auto d_dt(F&& f, Vec2d<value_t> const& r, value_t t, detail::op_step step = {})
{
    using ret_t = std::remove_cvref_t<decltype(f(r, t))>;
    if constexpr (detail::ega2d_one_grade<ret_t>) {
        using diff = detail::central_diff<1, Order>;
        value_t const h = step.template at<diff>(t);
        return MVec2d<value_t>(
            diff::template sum<ret_t>([&](value_t off) { return f(r, t + off); }, h) *
            diff::factor(h));
    }
    else {
        return d_dt(std::forward<F>(f), r, t, detail::cached_central_scheme<1, Order>(),
                    step);
    }
}

////////////////////////////////////////////////////////////////////////////////
// the operators on a GRID field (ga_usr_grid.hpp)
////////////////////////////////////////////////////////////////////////////////
//
// The same sums as above at every node of a grid, each partial derivative from
// grid_derivative() along its axis by explicit schemes of the given even order:
// centered across a periodic axis, with one-sided closures of the same order at the
// ends of a bounded one. The grades are projected as for a callable field. Each takes
// the data of the grid's neumann ends (grid_boundary_data) as an optional second
// argument; without them a neumann end is homogeneous.
//
// A field of one grade is differentiated in one pass over the nodes, in its own
// components (detail::node_part and its neighbours). nabla returns a full multivector per
// node; where one part is wanted, nabla_contract and nabla_wdg return it in its own type,
// and compute and store nothing else. laplacian keeps the field's grade and its type, so
// its result can be a solve's right-hand side (grid_poisson_solve).

template <typename T>
inline grid_field<MVec2d<value_t>, 2>
nabla(grid_field<T, 2> const& f, grid_boundary_data<T, 2> const& data, int order = 2)
{
    using M = MVec2d<value_t>;
    if constexpr (std::is_same_v<T, Scalar2d<value_t>>) {
        return detail::node_part<M, Vec2d<value_t>, false, detail::ega2d_basis_wdg>(
            f, data, order);
    }
    else if constexpr (std::is_same_v<T, PScalar2d<value_t>>) {
        return detail::node_part<M, detail::ega2d_low_t<T>, true,
                                 detail::ega2d_basis_lower>(f, data, order);
    }
    else if constexpr (std::is_same_v<T, Vec2d<value_t>>) {
        return detail::node_nabla<M, detail::ega2d_join, detail::ega2d_low_t<T>,
                                  detail::ega2d_basis_lower, detail::ega2d_high_t<T>,
                                  detail::ega2d_basis_wdg>(f, data, order);
    }
    else { // mixed grades: full multivectors
        std::array<grid_field<T, 2>, 2> const d{grid_derivative(f, 0, 1, order, data),
                                                grid_derivative(f, 1, 1, order, data)};
        // a neumann end of f is a bounded one of its derivative (ga_usr_grid.hpp)
        grid_field<MVec2d<value_t>, 2> out =
            detail::grid_like_derivative<MVec2d<value_t>>(f);
        for (std::size_t lin = 0; lin < f.size(); ++lin) {
            MVec2d<value_t> acc{};
            for (std::size_t i = 0; i < 2; ++i) {
                acc = acc + MVec2d<value_t>(detail::ega2d_basis<value_t>(int(i))) *
                                MVec2d<value_t>(d[i].values()[lin]);
            }
            out.values()[lin] = acc;
        }
        return out;
    }
}

template <typename T>
inline grid_field<MVec2d<value_t>, 2> nabla(grid_field<T, 2> const& f, int order = 2)
{
    return nabla(f, grid_boundary_data<T, 2>{}, order);
}

template <typename T>
inline auto nabla_contract(grid_field<T, 2> const& f,
                           grid_boundary_data<T, 2> const& data, int order = 2)
{
    if constexpr (std::is_same_v<T, Scalar2d<value_t>>) {
        // nothing below the scalar; the refusals are the derivative's
        for (std::size_t a = 0; a < 2; ++a)
            detail::require_derivative_axis(f.extent(a), f.boundary(a), a, 1, order);
        return detail::grid_like_derivative<Scalar2d<value_t>>(f);
    }
    else if constexpr (detail::ega2d_one_grade<T>) {
        using R = detail::ega2d_low_t<T>;
        return detail::node_part<R, R, true, detail::ega2d_basis_lower>(f, data, order);
    }
    else {
        return nabla(f, data, order); // mixed-grade field: the caller projects
    }
}

template <typename T> inline auto nabla_contract(grid_field<T, 2> const& f, int order = 2)
{
    return nabla_contract(f, grid_boundary_data<T, 2>{}, order);
}

template <typename T>
inline auto nabla_wdg(grid_field<T, 2> const& f, grid_boundary_data<T, 2> const& data,
                      int order = 2)
{
    if constexpr (std::is_same_v<T, PScalar2d<value_t>>) {
        // nothing above the pseudoscalar; the refusals are the derivative's
        for (std::size_t a = 0; a < 2; ++a)
            detail::require_derivative_axis(f.extent(a), f.boundary(a), a, 1, order);
        return detail::grid_like_derivative<PScalar2d<value_t>>(f);
    }
    else if constexpr (detail::ega2d_one_grade<T>) {
        using R = detail::ega2d_high_t<T>;
        return detail::node_part<R, R, false, detail::ega2d_basis_wdg>(f, data, order);
    }
    else {
        return nabla(f, data, order); // mixed-grade field: the caller projects
    }
}

template <typename T> inline auto nabla_wdg(grid_field<T, 2> const& f, int order = 2)
{
    return nabla_wdg(f, grid_boundary_data<T, 2>{}, order);
}

template <typename T>
inline auto laplacian(grid_field<T, 2> const& f, grid_boundary_data<T, 2> const& data,
                      int order = 2)
{
    if constexpr (detail::ega2d_one_grade<T>) {
        return detail::node_laplacian(f, data, order);
    }
    else { // mixed grades: full multivectors
        std::array<grid_field<T, 2>, 2> const d{grid_derivative(f, 0, 2, order, data),
                                                grid_derivative(f, 1, 2, order, data)};
        grid_field<MVec2d<value_t>, 2> out = grid_like<MVec2d<value_t>>(f);
        for (std::size_t lin = 0; lin < f.size(); ++lin)
            out.values()[lin] =
                MVec2d<value_t>(d[0].values()[lin]) + MVec2d<value_t>(d[1].values()[lin]);
        return out;
    }
}

template <typename T> inline auto laplacian(grid_field<T, 2> const& f, int order = 2)
{
    return laplacian(f, grid_boundary_data<T, 2>{}, order);
}

////////////////////////////////////////////////////////////////////////////////
// the operators on a STAGGERED grid field (Yee's placement, ga_usr_grid.hpp)
////////////////////////////////////////////////////////////////////////////////
//
// nabla_wdg and nabla_contract of a field whose components sit at the centers of their
// blades' cells. Each partial derivative is taken where its component sits and lands
// half a spacing along its axis -- where e_i ^ (the component's blade), resp. the
// lower grade of e_i * (the blade), sits -- so the result is again a staggered field,
// computed without interpolation and without a dual: an edge field E gives its curl on
// the faces, a face field B its contraction on the edges, the divergences at the nodes.
// Staggered schemes of any even order inside, one-sided off-node closures of the same
// order at the ends of a bounded axis.
//
// The divergence of a curl vanishes identically -- nabla_wdg(nabla_wdg(f)) and
// nabla_contract(nabla_contract(f)) are zero at every order, on either boundary kind --
// because the derivatives along different axes commute.

template <typename T> inline auto nabla_wdg(staggered_field<T, 2> const& f, int order = 2)
{
    if constexpr (std::is_same_v<T, PScalar2d<value_t>>) {
        (void)order;
        return grid_like<PScalar2d<value_t>>(f); // nothing above the pseudoscalar
    }
    else {
        using R = decltype(wdg(Vec2d<value_t>{}, T{}));
        return detail::stagger_sum<R, false, detail::ega2d_basis_wdg>(f, order);
    }
}

template <typename T>
inline auto nabla_contract(staggered_field<T, 2> const& f, int order = 2)
{
    if constexpr (std::is_same_v<T, Scalar2d<value_t>>) {
        (void)order;
        return grid_like<Scalar2d<value_t>>(f); // nothing below the scalar
    }
    else {
        // d >> e_i, as the collocated nabla_contract takes it
        using R = decltype(detail::ega2d_basis_lower{}(
            std::integral_constant<std::size_t, 0>{}, T{}));
        return detail::stagger_sum<R, true, detail::ega2d_basis_lower>(f, order);
    }
}

////////////////////////////////////////////////////////////////////////////////
// the flux of a grid field through the boundary of a box of nodes
////////////////////////////////////////////////////////////////////////////////
//
// The outward flux of a vector field E through a closed curve is the integral of
// E ^ dl, dl the curve's element run counterclockwise: E ^ dl = (E . n) dl e12, a
// pseudoscalar. On a box aligned with the grid the elements are e2 dy on the side at the
// upper x, -e2 dy on the lower one, -e1 dx on the side at the upper y, e1 dx on the lower
// one. With grid_integral of the divergence this is the discrete Gauss law.

// the sides through the nodes lo and hi of each axis, each by grid_integral's rule of the
// given order at the side's own nodes
inline PScalar2d<value_t> grid_flux(grid_field<Vec2d<value_t>, 2> const& E,
                                    grid_field<Vec2d<value_t>, 2>::index const& lo,
                                    grid_field<Vec2d<value_t>, 2>::index const& hi,
                                    int order = 2)
{
    using index = grid_field<Vec2d<value_t>, 2>::index;
    // the counterclockwise element on the upper side of axis a
    std::array<Vec2d<value_t>, 2> const dl{e2_2d, -e1_2d};
    PScalar2d<value_t> acc{};
    detail::grid_box_faces(
        E, lo, hi, order, "grid_flux",
        [&](std::size_t a, value_t wt, index const& up, index const& down) {
            acc = acc + wt * (wdg(E(up), dl[a]) - wdg(E(down), dl[a]));
        });
    return acc;
}

// A staggered (edge) field: the sides of the DUAL box around the nodes lo .. hi, half a
// spacing outside the outer nodes, where E's normal components sit at every side's
// midpoint -- the midpoint rule; with nabla_contract of order 2 the discrete Gauss law
// holds exactly (see the 3D form). On a bounded axis the nodes must lie in 1 .. n - 2.
inline PScalar2d<value_t> grid_flux(staggered_field<Vec2d<value_t>, 2> const& E,
                                    staggered_field<Vec2d<value_t>, 2>::index const& lo,
                                    staggered_field<Vec2d<value_t>, 2>::index const& hi)
{
    for (std::size_t a = 0; a < 2; ++a) {
        if (hi[a] < lo[a]) {
            throw std::invalid_argument("grid_flux: the box is empty along axis " +
                                        std::to_string(a));
        }
        if (E.boundary(a) != grid_boundary::periodic &&
            (lo[a] < 1 || hi[a] + 2 > std::ptrdiff_t(E.extent(a)))) {
            throw std::invalid_argument(
                "grid_flux: the dual box leaves the axis " + std::to_string(a) +
                " (its nodes must lie in 1 .. " + std::to_string(E.extent(a) - 2) + ")");
        }
    }
    std::array<Vec2d<value_t>, 2> const dl{e2_2d, -e1_2d};
    PScalar2d<value_t> acc{};
    for (std::size_t a = 0; a < 2; ++a) {
        std::size_t const b = 1 - a;
        value_t const len = E.spacing(b);
        for (std::ptrdiff_t j = lo[b]; j <= hi[b]; ++j) {
            staggered_field<Vec2d<value_t>, 2>::index up{}, down{};
            up[a] = hi[a];
            down[a] = lo[a] - 1;
            up[b] = down[b] = j;
            acc = acc + len * (wdg(E(up), dl[a]) - wdg(E(down), dl[a]));
        }
    }
    return acc;
}

////////////////////////////////////////////////////////////////////////////////
// the integral of n f over the boundary of a box of grid nodes
////////////////////////////////////////////////////////////////////////////////
//
// grid_surface_integral(f, lo, hi[, order]) is the right side of the fundamental theorem
// of calculus on the box D of the nodes lo .. hi, a rectangle,
//
//     int_D nabla f dA = oint_dD n f |dl|
//
// with n the outward unit normal of its four sides, standing on the LEFT of f (the 2d
// counterpart of the 3d form in ga_ega3d_ops_calculus.hpp, which gives the reasons;
// ga_docu.pdf, "The integral theorem and the Green's function"). With
// grid_integral(nabla(f, order), lo, hi, order) on the same box this is the theorem's
// discrete statement: the two agree at the order.
//
// f is a field of any type grid nabla takes, the result the full multivector. As in 3d,
// for a vector field E the scalar part is the outflow oint n . E |dl| (Gauss), so that
//
//     grid_flux(E, lo, hi, p) == I gr0(grid_surface_integral(E, lo, hi, p))
//
// and the pseudoscalar part is oint n ^ E |dl| = int_D nabla_^ E dA, the circulation
// (n ^ E = (E . t) I, t the counterclockwise tangent; Stokes's theorem in the plane).
//
// Each side is integrated by grid_integral's rule of the given even order at its own
// nodes, the side through hi[a] with the normal e_a, the one through lo[a] with -e_a.
// Only the values at the nodes are read: the boundary kinds of the grid do not enter, and
// a periodic axis may run across its period. Refused as in 3d; no staggered overload, and
// no Cauchy integral, for the reasons given there.
template <typename T>
inline MVec2d<value_t> grid_surface_integral(grid_field<T, 2> const& f,
                                             typename grid_field<T, 2>::index const& lo,
                                             typename grid_field<T, 2>::index const& hi,
                                             int order = 2)
{
    using index = typename grid_field<T, 2>::index;
    MVec2d<value_t> acc{};
    detail::grid_box_faces(
        f, lo, hi, order, "grid_surface_integral",
        [&](std::size_t a, value_t wt, index const& up, index const& down) {
            // e_a f on the side through hi[a], plus (-e_a) f on the one through lo[a]
            MVec2d<value_t> const n(detail::ega2d_basis<value_t>(int(a)));
            acc = acc + wt * (n * MVec2d<value_t>(f(up) - f(down)));
        });
    return acc;
}

} // namespace hd::ga::ega
