#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm>   // std::max
#include <array>       // std::array
#include <cmath>       // std::isfinite, std::sqrt
#include <cstddef>     // std::size_t, std::ptrdiff_t
#include <cstdio>      // std::snprintf (the numbers in a message)
#include <limits>      // std::numeric_limits
#include <stdexcept>   // std::invalid_argument, std::runtime_error
#include <string>      // std::to_string (the refusal messages)
#include <type_traits> // std::is_arithmetic_v
#include <utility>     // std::pair, std::move
#include <vector>      // std::vector

#include "detail/ga_solver.hpp" // lu_solve (the weights of a one-sided derivative)
#include "ga_usr_fd.hpp"        // central_scheme
#include "ga_usr_grid.hpp"      // grid_field, grid_boundary_data, detail::axis_rows
#include "ga_value_t.hpp"       // value_t

/////////////////////////////////////////////////////////////////////////////////////////
// Poisson's equation on a grid, with its boundary conditions:
//
//     laplacian(u) - kappa u = rho,        kappa >= 0,
//
// on the grid of rho (D = 1, 2, 3, the nodes placement), each end of each axis with its
// condition (ga_usr_grid.hpp): periodic; dirichlet (u prescribed); neumann (the outward
// normal derivative prescribed); conducting (per component of a graded type: the blades
// without e_a a homogeneous dirichlet wall, those with e_a a homogeneous neumann one). A
// bounded end prescribes nothing, which leaves the problem without a unique solution,
// and is refused. kappa > 0 is one implicit step of a diffusion equation, (1 - dt D
// laplacian) u_new = u_old, divided by -dt D; above order 2 take dt D >= h^2 (see THE
// STEP OF A DIFFUSION EQUATION). The value type is a plain number or a graded EGA2D /
// EGA3D type: the Laplacian acts on each component alone.
//
// THE DISCRETIZATION is the centered second derivative along each axis, of order p = 2, 4
// or 6 (grid_solve_options::order), at EVERY unknown: p / 2 samples on either side. The
// samples past an end are taken across a period, or from the field's IMAGE in the wall,
// completed by the derivatives that are known there. At distance x past a wall, along the
// axis, Taylor's series about the wall gives exactly
//
//     dirichlet    u(-x) = -u(x) + 2 [ u + x^2/2! d^2 u + x^4/4! d^4 u + ... ]
//     neumann      u(-x) =  u(x) - 2 [ x d u + x^3/3! d^3 u + x^5/5! d^5 u + ... ]
//
// d the derivative along the axis, the brackets taken on the wall. The datum gives the
// first term of each bracket. THE EQUATION GIVES THE NEXT ONES: solved for the normal
// second derivative it reads d^2 u = rho + kappa u - L u, L the Laplacian along the wall,
// which needs the datum alone; and its own normal derivatives give the rest, two orders
// at a time:
//
//     dirichlet    d^2 u = rho + kappa g - L g,    d^4 u = d^2 rho + (kappa - L) d^2 u
//     neumann      d^3 u = d rho + (kappa - L) d u,  d^5 u = d^3 rho + (kappa - L) d^3 u
//
// with d u = -q at a lower end and +q at an upper one. One known derivative per two
// orders, p / 2 in all, keeps the order p up to the wall, for a solution that is smooth
// up to it (measured: each one left out costs two orders). At p = 2 the datum suffices:
// a neumann wall node gets the ghost-node row 2 (u_1 - u_0) / h^2 + 2 q / h, the row of
// grid_derivative(), and the neighbour of a dirichlet node needs no sample past the wall.
// Above it the source is also read ON the dirichlet walls, where order 2 ignores it; its
// normal derivatives are one-sided differences of rho, L is grid_derivative()'s second
// derivative along the wall.
//
// All of that -- the datum and the known derivatives -- is data: it goes to the
// right-hand side, once per solve. What is left on the unknowns is the plain image, the
// same at every order: -u(x) or u(x). A dirichlet node is not an unknown: its value comes
// from the data, and its term in its neighbours' rows moves to the right-hand side.
//
// THE STEP OF A DIFFUSION EQUATION, kappa = 1 / (D dt) and rho = -kappa u_old, has a
// lower limit above order 2: dt D >= h^2. The known derivatives then come from u_old on
// the grid, by one-sided differences, and each step of the recursion above multiplies by
// kappa once more. At order 6 a neumann wall's d^5 u takes kappa twice, and repeated
// steps grow without bound once kappa h^2 exceeds about 20 (in 1D 20.7, in 3D a little
// less): 3.8 times per step at 100. Between dirichlet walls they grow only past 500, by
// 1 % per step. Order 4 stays bounded, but the step after a wall value has jumped
// undershoots beside the wall, by 7 % of the jump at kappa h^2 = 100: the grid does not
// resolve the layer, of width 1 / sqrt(kappa), that the jump leaves. Order 2 takes any
// step. Nothing is refused, since a single solve with a smooth solution and its own
// source is accurate at any kappa.
//
// THE SOLVE is by conjugate gradients, which needs a symmetric operator. The image makes
// it one: the rows are those of the periodic scheme on the domain continued by its mirror
// images -- twice as long where the two ends of an axis are of one kind, four times with
// a dirichlet and a neumann end -- and they are symmetric once a node on a neumann or a
// conducting wall is weighted by 1/2 (1/4 on two such walls, 1/8 on three). With H the
// diagonal of those weights, H A is symmetric, at every order, so A is self-adjoint in
// the inner product <x, y>_H = sum H x . y, in which the iteration runs. The weights are
// the trapezoid rule's, so for a problem without a dirichlet node and kappa = 0 --
// periodic or neumann on every wall, where u is fixed only up to a constant -- the
// condition for a solution to exist is, at order 2,
//
//     sum_H rho  =  the trapezoid sum of the neumann data over the walls,
//
// the discrete Gauss law (the integral of the source equals the outward flux), and holds
// exactly. Above order 2 the known derivatives add the Euler-Maclaurin end corrections
// of the trapezoid rule to both sides. Data that satisfy the condition in the continuum
// satisfy it on the grid only to the quadrature's error, so the solver removes the
// incompatible part, reports its size (grid_solve_report::incompatibility) and returns
// the solution of zero H-weighted mean. It does the same, without a message, for data
// that contradict the condition: there the report is what tells.
//
// SETUP AND SOLUTION ARE APART. Everything the boundary conditions need is done once, in
// the constructor of grid_poisson_solver: the rows (the centered stencil and, near the
// walls, its image), the weights, the weights of the known derivatives, and the partition
// of the nodes into interior runs -- where no sample of any axis crosses a wall or a
// period -- the dirichlet nodes, and lines of the nodes near the walls, each of one
// stencil. A solve then folds the data into the right-hand side once, and each iteration
// runs the interior as a fixed (p D + 1)-point stencil and the lines near the walls, of
// O(surface) length in all, as a stencil of the same fixed length, the updates of the
// iteration fused into those two passes; a dirichlet node is zero in every iterate, and
// no stencil and no sum takes it. The object is kept for repeated solves on one grid
// (implicit time steps); grid_poisson_solve() is the one-off form. Measured against a
// hand-written classical CG of the same rows (ga_bench_poisson_grid): the same iterations
// and field.
//
// provides:
//
// - grid_solve_options              : order, kappa, tolerance, iteration limit
// - grid_solve_report               : iterations, residual, the removed part
// - grid_poisson_solver<T, D>       : the setup for a grid; solve(rho, data[, report])
// - grid_poisson_solver::apply(x, y): y = the operator the iteration inverts
// - grid_poisson_solver::inner(x, y): the H-weighted inner product it is symmetric in
// - grid_poisson_solve(rho[, data[, options[, report_out]]]) : setup and one solve
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga {

struct grid_solve_options {
    int order{2};                  // the order of the differences: 2, 4 or 6
    value_t kappa{0};              // the equation laplacian(u) - kappa u = rho
    value_t tolerance{0};          // the relative residual to reach (0: 1e3 epsilons)
    std::size_t max_iterations{0}; // the iteration limit (0: 10 x the nodes + 1000)
};

struct grid_solve_report {
    std::size_t iterations{0};
    // |b - A u| / |b| of the solution returned, H-weighted, b the right-hand side with
    // the data folded in. The tolerance is compared with the iteration's own running
    // residual, which goes on falling where rounding holds this one (129^2 nodes at the
    // default tolerance: 2e-13 running, 3e-12 here)
    value_t residual{0};
    // a singular problem (no dirichlet wall, kappa = 0): the source's total minus the
    // flux through the walls, which was removed, relative to the totals of |rho| and |q|.
    // Data that satisfy the condition leave the quadrature's error, falling at the
    // scheme's order; data that contradict it leave a number that does not fall with the
    // spacing
    value_t incompatibility{0};
};

namespace detail {

// the components of a value type the solver takes: a plain number, or a graded EGA2D /
// EGA3D type through its blade table
template <typename T>
constexpr bool poisson_has_blades = requires { grid_blades<T>::axes; };

template <typename T> constexpr std::size_t poisson_components()
{
    if constexpr (std::is_arithmetic_v<T>) {
        return 1;
    }
    else {
        return grid_blades<T>::axes.size();
    }
}

template <typename T>
HD_GA_GRID_FORCE_INLINE double poisson_get(T const& v, std::size_t c)
{
    if constexpr (std::is_arithmetic_v<T>) {
        (void)c;
        return double(v);
    }
    else {
        return double(grid_blades<T>::get(v, c));
    }
}

template <typename T> HD_GA_GRID_FORCE_INLINE double poisson_dot(T const& a, T const& b)
{
    if constexpr (std::is_arithmetic_v<T>) {
        return double(a) * double(b);
    }
    else {
        double s = 0.0;
        for (std::size_t c = 0; c < grid_blades<T>::axes.size(); ++c)
            s += double(grid_blades<T>::get(a, c)) * double(grid_blades<T>::get(b, c));
        return s;
    }
}

// One axis's rows of the centered second derivative of the given order, each end
// continued by the field's image: oddly (sign -1) or evenly (+1) past the lower and the
// upper wall; across the period of a periodic axis. n > order / 2 nodes, or n > order
// across a period, so no sample is reflected twice.
inline axis_rows image_axis_rows(std::size_t n, bool periodic, double sign_lo,
                                 double sign_hi, int order, double h, std::size_t stride)
{
    std::ptrdiff_t const nn = std::ptrdiff_t(n);
    fd_scheme const sc = central_scheme(2, order);
    double const scale = 1.0 / (h * h);
    axis_rows r;
    std::vector<std::pair<std::ptrdiff_t, double>> samples;
    for (std::ptrdiff_t i = 0; i < nn; ++i) {
        samples.clear();
        for (std::size_t k = 0; k < sc.nodes.size(); ++k) {
            std::ptrdiff_t j = i + std::ptrdiff_t(sc.nodes[k]);
            double w = scale * sc.weights[k];
            if (periodic) {
                j = ((j % nn) + nn) % nn;
            }
            else if (j < 0) {
                j = -j;
                w *= sign_lo;
            }
            else if (j >= nn) {
                j = 2 * (nn - 1) - j;
                w *= sign_hi;
            }
            samples.push_back({j, w});
        }
        add_folded(r, samples, i, std::ptrdiff_t(stride));
        r.end_row();
    }
    return r;
}

// the weights of the k-th derivative at node 0 from the nodes 0 .. count - 1, unit
// spacing: exact on polynomials of degree count - 1, so of order count - k
inline std::vector<double> one_sided_weights(std::size_t k, std::size_t count)
{
    std::vector<double> a(count * count), b(count, 0.0);
    double factorial = 1.0;
    for (std::size_t m = 0; m < count; ++m) {
        for (std::size_t j = 0; j < count; ++j)
            a[m * count + j] = (m == 0) ? 1.0 : a[(m - 1) * count + j] * double(j);
        if (m > 0 && m <= k) factorial *= double(m);
    }
    b[k] = factorial;
    return lu_solve(a, b, count);
}

} // namespace detail

template <typename T, std::size_t D> class grid_poisson_solver {

    static_assert(std::is_arithmetic_v<T> || detail::poisson_has_blades<T>,
                  "grid_poisson_solver: the value type is a plain number or a graded "
                  "EGA2D / EGA3D type");

    static constexpr std::size_t NC = detail::poisson_components<T>();

  public:

    using field = grid_field<T, D>;

    // the setup, from the geometry and the boundary kinds of `grid` (its values unused)
    explicit grid_poisson_solver(field const& grid, grid_solve_options const& opt = {}) :
        shape_{grid_like<T>(grid)}, kappa_{opt.kappa}, order_{opt.order}
    {
        if (opt.order != 2 && opt.order != 4 && opt.order != 6) {
            throw std::invalid_argument("grid_poisson_solve: the differences are of "
                                        "order 2, 4 or 6, not " +
                                        std::to_string(opt.order));
        }
        if (!(opt.kappa >= value_t(0.0)) || !std::isfinite(opt.kappa)) {
            throw std::invalid_argument(
                "grid_poisson_solve: kappa must be finite and >= 0");
        }
        value_t const ulp1 = std::numeric_limits<value_t>::epsilon();
        tol_ = (opt.tolerance > value_t(0.0)) ? opt.tolerance : value_t(1.0e3) * ulp1;
        max_it_ = (opt.max_iterations > 0) ? opt.max_iterations : 10 * grid.size() + 1000;
        setup_axes(grid);
        setup_nodes();
    }

    // the solution of laplacian(u) - kappa u = rho with the boundary data; rho on the
    // grid of the setup. The dirichlet nodes hold their data, the rest the solution.
    field solve(field const& rho, grid_boundary_data<T, D> const& data = {},
                grid_solve_report* report_out = nullptr) const
    {
        check_grid(rho);
        check_data(data);
        // the dirichlet values, and the right-hand side with every datum folded in
        field u = shape_;
        set_dirichlet_values(u, data);
        field b = shape_;
        apply(u, b);
        {
            T* bv = b.values().data();
            T const* rv = rho.values().data();
            for (std::size_t lin = 0; lin < b.size(); ++lin)
                bv[lin] = rv[lin] + value_t(-1.0) * bv[lin];
        }
        for (wall const& w : walls_) {
            if (w.odd != 0u) fold_known(w, 0, rho, data, b);
            if (w.even != 0u) fold_known(w, 1, rho, data, b);
        }
        constrain(b);
        // a singular problem: its incompatible part removed and reported
        double removed = 0.0;
        std::array<double, NC> mean = means(b);
        for (std::size_t c = 0; c < NC; ++c) {
            if (!singular_[c]) continue;
            removed += std::abs(mean[c]) * weight_sum_;
            shift(b, c, -mean[c]);
        }
        grid_solve_report rep;
        if (report_out && removed > 0.0)
            rep.incompatibility = value_t(removed / totals(rho, data));

        field x = shape_;
        double const bb = inner(b, b);
        if (!std::isfinite(bb)) {
            throw std::invalid_argument("grid_poisson_solve: the right-hand side is not "
                                        "finite -- rho or the boundary data hold an "
                                        "infinite or an undefined value");
        }
        double const target = double(tol_) * double(tol_) * bb;
        double rr = bb;
        if (rr > 0.0) {
            field r = b;
            field p = b;
            field ap = shape_;
            bool converged = false;
            std::size_t it = 0;
            while (it < max_it_) {
                double const pap = apply_dot(p, ap);
                if (!(pap != 0.0) || !std::isfinite(pap)) break;
                double const alpha = rr / pap;
                double const rr_new = update(alpha, p, ap, x, r);
                ++it;
                if (rr_new <= target) {
                    rr = rr_new;
                    converged = true;
                    break;
                }
                double const beta = rr_new / rr;
                rr = rr_new;
                T* pv = p.values().data();
                T const* rv = r.values().data();
                value_t const be = value_t(beta);
                for (std::size_t lin = 0; lin < p.size(); ++lin)
                    pv[lin] = rv[lin] + be * pv[lin];
            }
            rep.iterations = it;
            if (!converged) {
                throw std::runtime_error("grid_poisson_solve: no convergence in " +
                                         std::to_string(it) +
                                         " iterations, the relative residual " +
                                         scientific(std::sqrt(rr / bb)) + " against " +
                                         scientific(double(tol_)));
            }
            if (report_out) { // the residual of x itself, for one more application
                apply(x, ap);
                for (std::size_t lin = 0; lin < ap.size(); ++lin)
                    ap.values()[lin] = b.values()[lin] + value_t(-1.0) * ap.values()[lin];
                constrain(ap);
                rep.residual = value_t(std::sqrt(inner(ap, ap) / bb));
            }
        }
        // u = the dirichlet values + x. A singular component of x has zero weighted mean
        // without a shift: the iteration starts at zero with a right-hand side of zero
        // mean, and A maps every field to one of zero mean (H A is symmetric and A takes
        // the constants to zero), so every iterate stays there -- measured, the mean
        // drifts by rounding only (4e-17 of max |u| on 129^2 / 65^3, neumann and
        // periodic)
        T* uv = u.values().data();
        T const* xv = x.values().data();
        for (std::size_t lin = 0; lin < u.size(); ++lin)
            uv[lin] = uv[lin] + xv[lin];
        if (report_out) *report_out = rep;
        return u;
    }

    // y = laplacian(x) - kappa x with every condition homogeneous, at every node and
    // component that is an unknown; zero at the others (a dirichlet node, a component
    // across a conducting wall's image of opposite sign)
    void apply(field const& x, field& y) const
    {
        sweep<false>(x, y);
        for (std::size_t const lin : fixed_)
            y.values()[lin] = T{};
    }

    // the inner product the operator is self-adjoint in: sum over the nodes of the
    // weight H (1, halved per neumann or conducting wall the node lies on) times the
    // components' products
    double inner(field const& x, field const& y) const
    {
        T const* xv = x.values().data();
        T const* yv = y.values().data();
        double s = 0.0;
        for (run const& ru : runs_) {
            double t = 0.0;
            for (std::size_t lin = ru.start; lin < ru.start + ru.count; ++lin)
                t += detail::poisson_dot(xv[lin], yv[lin]);
            s += ru.weight * t;
        }
        return s;
    }

  private:

    // a run of nodes contiguous in storage (along axis 0), all in the same position
    // relative to every wall, so of one stencil: its number (none: the interior's), the
    // weight H, and which components are not unknowns (bit c: a conducting wall's; a
    // dirichlet node, where none is, lies in no run but in fixed_)
    struct run {
        std::size_t start;
        std::size_t count;
        std::size_t stencil; // the first of one, or of one per component
        double weight;
        unsigned fixed;
    };
    static constexpr std::size_t none = std::size_t(-1);
    // a wall whose image needs known derivatives: the components continued oddly past it
    // (bit c: prescribed values) and evenly (prescribed normal derivatives) -- one or the
    // other at a dirichlet or a neumann end, both on a conducting wall, homogeneous there
    struct wall {
        std::size_t axis;
        grid_side side;
        unsigned odd;
        unsigned even;
        bool has_data;
        std::vector<std::size_t> nodes; // its nodes, the lowest other axis fastest
        // the second derivative along the wall's own axes, strides within `nodes`
        std::vector<detail::axis_rows> along;
        std::vector<std::size_t> along_n;
    };

    static constexpr unsigned all_fixed = (1u << NC) - 1u;

    void setup_axes(field const& g)
    {
        std::size_t stride = 1;
        for (std::size_t a = 0; a < D; ++a) {
            axis_boundary const k = g.boundary(a);
            std::size_t const n = g.extent(a);
            if (k.has(grid_boundary::bounded)) {
                throw std::invalid_argument(
                    "grid_poisson_solve: axis " + std::to_string(a) +
                    " has a bounded end, which prescribes nothing -- give every end a "
                    "condition (dirichlet, neumann, conducting or periodic)");
            }
            conducting_[a] = (k.lo == grid_boundary::conducting);
            if constexpr (!detail::poisson_has_blades<T>) {
                if (conducting_[a]) {
                    throw std::invalid_argument(
                        "grid_poisson_solve: on a conducting axis a field continues as "
                        "its image, whose sign each component takes from its blade -- a "
                        "plain number has none; a scalar field is a scalar2d or "
                        "scalar3d there, or a dirichlet end");
                }
            }
            std::size_t const p = std::size_t(order_);
            std::size_t const needed = (k.lo == grid_boundary::periodic) ? p + 1
                                       : (conducting_[a] && order_ == 2) ? 3
                                                                         : p + 2;
            if (n < needed) {
                throw std::invalid_argument(
                    "grid_poisson_solve: axis " + std::to_string(a) + " has " +
                    std::to_string(n) + " nodes, it needs " + std::to_string(needed));
            }
            // the second-derivative rows, for the components whose blade spans the axis
            // (continued evenly past a conducting wall) and for the others (oddly); on
            // any other axis the two are the same, each end by its kind
            bool const periodic = (k.lo == grid_boundary::periodic);
            auto sign = [](grid_boundary b) {
                return (b == grid_boundary::dirichlet) ? -1.0 : 1.0;
            };
            rows_[a][1] = detail::image_axis_rows(n, periodic, sign(k.lo), sign(k.hi),
                                                  order_, double(g.spacing(a)), stride);
            rows_[a][0] = conducting_[a]
                              ? detail::image_axis_rows(n, periodic, -1.0, -1.0, order_,
                                                        double(g.spacing(a)), stride)
                              : rows_[a][1];
            // the interior row's weights: the center, and 1 .. p / 2 samples away
            fd_scheme const sc = central_scheme(2, order_);
            double const scale = 1.0 / (double(g.spacing(a)) * double(g.spacing(a)));
            for (std::size_t m = 0; m <= p / 2; ++m)
                w_[a][m] = scale * sc.weights[p / 2 + m];
            stride_[a] = stride;
            stride *= n;
            if (k.has(grid_boundary::dirichlet)) any_dirichlet_ = true;
        }
        for (std::size_t a = 0; a < D; ++a) {
            for (grid_side const side : {grid_side::lo, grid_side::hi})
                setup_wall(a, side);
        }
        for (std::size_t a = 0; a < D; ++a)
            per_component_ = per_component_ || conducting_[a];
        // a component is fixed only up to a constant where no wall fixes it: kappa = 0,
        // no dirichlet end, and along every conducting axis a blade that spans it
        for (std::size_t c = 0; c < NC; ++c) {
            bool fixed = (kappa_ > value_t(0.0)) || any_dirichlet_;
            for (std::size_t a = 0; a < D; ++a) {
                if (conducting_[a] && !(blade_axes(c) & (1u << a))) fixed = true;
            }
            singular_[c] = !fixed;
        }
    }

    // the wall at one end of axis a, if its image needs known derivatives: at order 2
    // the datum of a neumann end only
    void setup_wall(std::size_t a, grid_side side)
    {
        grid_boundary const kind = shape_.boundary(a).at(side);
        wall w{a, side, 0u, 0u, kind != grid_boundary::conducting, {}, {}, {}};
        if (kind == grid_boundary::dirichlet) w.odd = all_fixed;
        if (kind == grid_boundary::neumann) w.even = all_fixed;
        if (kind == grid_boundary::conducting) {
            for (std::size_t c = 0; c < NC; ++c)
                ((blade_axes(c) & (1u << a)) ? w.even : w.odd) |= 1u << c;
        }
        if (order_ == 2) {
            w.odd = 0u;
            if (!w.has_data) w.even = 0u;
        }
        if (w.odd == 0u && w.even == 0u) return;
        detail::for_wall_nodes(shape_, a, side,
                               [&](std::size_t lin) { w.nodes.push_back(lin); });
        if (order_ > 2) {
            std::size_t stride = 1;
            for (std::size_t t = 0; t < D; ++t) {
                if (t == a) continue;
                axis_boundary const open{shape_.boundary(t) == grid_boundary::periodic
                                             ? grid_boundary::periodic
                                             : grid_boundary::bounded};
                w.along.push_back(
                    detail::node_axis_rows(shape_.extent(t), open, 2, order_,
                                           double(shape_.spacing(t)), stride));
                w.along_n.push_back(shape_.extent(t));
                stride *= shape_.extent(t);
            }
        }
        walls_.push_back(std::move(w));
    }

    // The known derivatives d^j u on a wall, j = first, first + 2, ... (first = 0: the
    // values are prescribed, 1: the normal derivatives), p / 2 of them: the datum, and
    // each next one from the equation differentiated along the axis,
    //
    //     d^(j+2) u  =  d^j rho + kappa d^j u - L d^j u,   L the Laplacian on the wall;
    //
    // and their terms 2 x^j / j! in the samples past the wall, moved to the right-hand
    // side of the rows that take such samples.
    void fold_known(wall const& w, int first, field const& rho,
                    grid_boundary_data<T, D> const& data, field& b) const
    {
        std::size_t const m = std::size_t(order_ / 2);
        double const h = double(shape_.spacing(w.axis));
        double const out = (w.side == grid_side::lo) ? -1.0 : 1.0; // outward along axis
        std::ptrdiff_t const inward =
            std::ptrdiff_t(-out) * std::ptrdiff_t(stride_[w.axis]);
        unsigned const mask = (first == 0) ? w.odd : w.even;
        T const* rv = rho.values().data();
        std::vector<T> v(w.nodes.size()); // d^j u on the wall
        if (w.has_data) {
            for (std::size_t s = 0; s < v.size(); ++s) {
                T const q = data(w.axis, w.side, rho.point(rho.index_of(w.nodes[s])));
                v[s] = (first == 0) ? q : value_t(out) * q; // d_a u = out q
            }
        }
        double factorial = 1.0; // of j
        for (std::size_t t = 0; t < m; ++t) {
            std::size_t const j = std::size_t(first) + 2 * t;
            if (j > 1) factorial *= double(j) * double(j - 1);
            for (std::size_t i = (first == 0) ? 1 : 0; i < m; ++i) {
                // the row i nodes inward: its samples k = i + 1 .. m lie past the wall
                double c = 0.0;
                for (std::size_t k = i + 1; k <= m; ++k) {
                    double xj = 1.0;
                    for (std::size_t e = 0; e < j; ++e)
                        xj *= out * double(k - i) * h;
                    c += w_[w.axis][k] * 2.0 * xj / factorial;
                }
                for (std::size_t s = 0; s < v.size(); ++s)
                    add_to(b.values()[std::size_t(std::ptrdiff_t(w.nodes[s]) +
                                                  std::ptrdiff_t(i) * inward)],
                           mask, value_t(-c), v[s]);
            }
            if (t + 1 == m) break;
            // d^j rho at the wall, one-sided on j + p - 2 nodes: of order p - 2
            std::vector<double> dw{1.0};
            if (j > 0) {
                dw = detail::one_sided_weights(j, j + std::size_t(order_) - 2);
                for (double& x : dw) {
                    for (std::size_t e = 0; e < j; ++e)
                        x /= -out * h;
                }
            }
            std::vector<T> next(v.size());
            for (std::size_t s = 0; s < v.size(); ++s) {
                T acc = kappa_ * v[s];
                for (std::size_t k = 0; k < dw.size(); ++k)
                    acc = acc +
                          value_t(dw[k]) *
                              rv[std::ptrdiff_t(w.nodes[s]) + std::ptrdiff_t(k) * inward];
                std::size_t rest = s;
                for (std::size_t q = 0; q < w.along.size(); ++q) {
                    detail::axis_rows const& r = w.along[q];
                    std::size_t const i = rest % w.along_n[q];
                    rest /= w.along_n[q];
                    for (std::size_t e = r.start[i]; e < r.start[i + 1]; ++e)
                        acc = acc + value_t(-r.w[e]) *
                                        v[std::size_t(std::ptrdiff_t(s) + r.off[e])];
                }
                next[s] = acc;
            }
            v = std::move(next);
        }
    }

    // x += a y in the components of the mask
    static void add_to(T& x, unsigned mask, value_t a, T const& y)
    {
        if (mask == all_fixed) {
            x = x + a * y;
            return;
        }
        if constexpr (detail::poisson_has_blades<T>) {
            using B = detail::grid_blades<T>;
            for (std::size_t c = 0; c < NC; ++c) {
                if (mask & (1u << c)) B::set(x, c, B::get(x, c) + a * B::get(y, c));
            }
        }
    }

    static unsigned blade_axes(std::size_t c)
    {
        if constexpr (std::is_arithmetic_v<T>) {
            (void)c;
            return 0u;
        }
        else {
            return detail::grid_blades<T>::axes[c];
        }
    }

    // The partition of the nodes. Along an axis a node's samples cross no end if it lies
    // p / 2 nodes or more inside; the p / 2 positions at either end are each a place of
    // their own, the rest one place, number p / 2. Nodes of one place along every axis
    // share their stencil, weight and constraint, so each combination is set up once. The
    // runs follow the storage, the interior's and the others in one list: a sweep visits
    // the grid once, front to back.
    void setup_nodes()
    {
        std::size_t const m = std::size_t(order_ / 2);
        std::size_t const places = 2 * m + 1;
        auto place = [&](std::size_t a, std::size_t i) {
            std::size_t const n = shape_.extent(a);
            return (i < m) ? i : ((i + m < n) ? m : places - (n - i));
        };
        std::size_t combinations = 1;
        for (std::size_t a = 0; a < D; ++a)
            combinations *= places;
        std::vector<std::size_t> stencil_of(combinations, none);
        weight_sum_ = 0.0;
        // line by line along axis 0: its first p / 2 nodes, the rest as one run, the last
        std::size_t const n0 = shape_.extent(0);
        for (std::size_t line = 0; line < shape_.size(); line += n0) {
            auto idx = shape_.index_of(line);
            std::size_t others = 0, stride = places;
            bool inside = true;
            for (std::size_t a = 1; a < D; ++a) {
                std::size_t const at = place(a, std::size_t(idx[a]));
                inside = inside && at == m;
                others += at * stride;
                stride *= places;
            }
            for (std::size_t i = 0; i < n0;) {
                std::size_t const count = (i == m) ? n0 - 2 * m : 1;
                std::size_t const combination = others + place(0, i);
                idx[0] = std::ptrdiff_t(i);
                auto const [weight, fixed] = wall_weight(idx);
                weight_sum_ += weight * double(count);
                if (fixed == all_fixed) {
                    // dirichlet nodes: zero in every iterate, no stencil and no sum
                    for (std::size_t k = 0; k < count; ++k)
                        fixed_.push_back(line + i + k);
                }
                else {
                    if (!(inside && i == m) && stencil_of[combination] == none)
                        stencil_of[combination] = add_stencil(idx);
                    runs_.push_back(
                        {line + i, count, stencil_of[combination], weight, fixed});
                }
                i += count;
            }
        }
    }

    // the weight H of a node, 1/2 per neumann or conducting wall it lies on, and the
    // components that are not unknowns there
    std::pair<double, unsigned> wall_weight(typename field::index const& idx) const
    {
        double weight = 1.0;
        unsigned fixed = 0u;
        for (std::size_t a = 0; a < D; ++a) {
            axis_boundary const k = shape_.boundary(a);
            bool const lower = (idx[a] == 0);
            if (k.lo == grid_boundary::periodic ||
                (!lower && std::size_t(idx[a]) + 1 != shape_.extent(a)))
                continue;
            grid_boundary const kind = k.at(lower ? grid_side::lo : grid_side::hi);
            if (kind == grid_boundary::dirichlet) fixed = all_fixed;
            if (kind == grid_boundary::neumann) weight *= 0.5;
            if (kind == grid_boundary::conducting) {
                weight *= 0.5;
                for (std::size_t c = 0; c < NC; ++c) {
                    if (!(blade_axes(c) & (1u << a))) fixed |= 1u << c;
                }
            }
        }
        return {weight, fixed};
    }

    // A node's stencil, every axis's row merged into one list of (offset, weight) with
    // -kappa added at the center, which comes first: one for all components, or with a
    // conducting axis one per component (the image's sign differs by blade). A sample
    // past a wall has its image within p / 2 nodes as well, so no stencil is longer than
    // the interior's p D + 1 entries, and a shorter one is filled up with zero weights at
    // the center: one fixed length for all.
    std::size_t add_stencil(typename field::index const& idx)
    {
        std::size_t const length = std::size_t(order_) * D + 1;
        std::size_t const first = stencil_w_.size() / length;
        for (std::size_t c = 0; c < (per_component_ ? NC : 1); ++c) {
            std::vector<std::pair<std::ptrdiff_t, double>> s{{0, -double(kappa_)}};
            for (std::size_t a = 0; a < D; ++a) {
                detail::axis_rows const& r =
                    rows_[a][(per_component_ && !(blade_axes(c) & (1u << a))) ? 0 : 1];
                std::size_t const i = std::size_t(idx[a]);
                for (std::size_t q = r.start[i]; q < r.start[i + 1]; ++q) {
                    bool merged = false;
                    for (auto& [o, w] : s) {
                        if (o == r.off[q]) {
                            w += r.w[q];
                            merged = true;
                            break;
                        }
                    }
                    if (!merged) s.push_back({r.off[q], r.w[q]});
                }
            }
            s.resize(length, {0, 0.0});
            for (auto const& [o, w] : s) {
                stencil_off_.push_back(o);
                stencil_w_.push_back(value_t(w));
            }
        }
        return first;
    }

    void check_grid(field const& g) const
    {
        for (std::size_t a = 0; a < D; ++a) {
            if (g.extent(a) != shape_.extent(a) || g.spacing(a) != shape_.spacing(a) ||
                g.origin(a) != shape_.origin(a) ||
                !(g.boundary(a) == shape_.boundary(a))) {
                throw std::invalid_argument(
                    "grid_poisson_solve: rho is not on the grid of the setup");
            }
        }
    }

    // data on an end that prescribes nothing of its own (a period, a conducting wall,
    // whose conditions are homogeneous) would be ignored: refused
    void check_data(grid_boundary_data<T, D> const& data) const
    {
        for (std::size_t a = 0; a < D; ++a) {
            for (grid_side const side : {grid_side::lo, grid_side::hi}) {
                grid_boundary const kind = shape_.boundary(a).at(side);
                if (!data.has(a, side) || kind == grid_boundary::dirichlet ||
                    kind == grid_boundary::neumann)
                    continue;
                throw std::invalid_argument(
                    std::string("grid_poisson_solve: data at the ") +
                    ((side == grid_side::lo) ? "lower" : "upper") + " end of axis " +
                    std::to_string(a) +
                    ", which is neither a dirichlet nor a neumann one and takes none");
            }
        }
    }

    // what a singular component's compatibility condition compares, in the units of a
    // weighted sum over the nodes: the totals of |rho| and of |q|. A wall node's datum q
    // enters that sum as 2 q / h times its weight, which holds the wall's own 1/2.
    double totals(field const& rho, grid_boundary_data<T, D> const& data) const
    {
        double s = 0.0;
        auto add = [&](T const& v, double w) {
            for (std::size_t c = 0; c < NC; ++c) {
                if (singular_[c]) s += w * std::abs(detail::poisson_get(v, c));
            }
        };
        for (run const& ru : runs_) {
            for (std::size_t lin = ru.start; lin < ru.start + ru.count; ++lin)
                add(rho.values()[lin], ru.weight);
        }
        for (wall const& w : walls_) {
            if (!w.has_data || !data.has(w.axis, w.side)) continue;
            double const per_node = 2.0 / double(shape_.spacing(w.axis));
            for (std::size_t const lin : w.nodes) {
                auto const idx = shape_.index_of(lin);
                add(data(w.axis, w.side, shape_.point(idx)),
                    per_node * wall_weight(idx).first);
            }
        }
        return s;
    }

    static std::string scientific(double v)
    {
        std::array<char, 32> text{};
        std::snprintf(text.data(), text.size(), "%.1e", v);
        return text.data();
    }

    // the interior's fixed stencil at one node, M samples on either side. The samples
    // along axis 0 are k entries away, written as the constant it is (stride_[0] == 1): a
    // compiler that vectorizes the sweep first compares the addresses it reads with those
    // it writes, and GCC gives up beyond 15 comparisons. At order 6 in 3D the 19 samples
    // with every offset known at run time only are too many, and the sweep ran node by
    // node, at 2.0x a hand-written one on 97^3; the neighbours along axis 0 count as one
    template <int M>
    HD_GA_GRID_FORCE_INLINE T interior(T const* xv, std::size_t lin, value_t center) const
    {
        T acc = center * xv[lin];
        for (std::size_t a = 0; a < D; ++a) {
            for (std::size_t k = 1; k <= std::size_t(M); ++k) {
                value_t const w = value_t(w_[a][k]);
                std::size_t const d = (a == 0) ? k : k * stride_[a];
                if constexpr (M == 1) acc = acc + w * xv[lin - d] + w * xv[lin + d];
                else acc = acc + w * (xv[lin - d] + xv[lin + d]);
            }
        }
        return acc;
    }

    // the fixed-length stencil (see add_stencil) of a run near the walls, at one node
    template <int M> HD_GA_GRID_FORCE_INLINE T near_wall(run const& ru, T const* at) const
    {
        constexpr std::size_t length = 2 * std::size_t(M) * D + 1;
        value_t const* w = stencil_w_.data() + ru.stencil * length;
        std::ptrdiff_t const* off = stencil_off_.data() + ru.stencil * length;
        if constexpr (detail::poisson_has_blades<T>) {
            if (per_component_) {
                using B = detail::grid_blades<T>;
                T acc{};
                for (std::size_t c = 0; c < NC; ++c, w += length, off += length) {
                    if (ru.fixed & (1u << c)) continue;
                    double s = 0.0;
                    for (std::size_t q = 0; q < length; ++q)
                        s += double(w[q]) * double(B::get(at[off[q]], c));
                    B::set(acc, c, value_t(s));
                }
                return acc;
            }
        }
        T acc = w[0] * at[0];
        for (std::size_t q = 1; q < length; ++q)
            acc = acc + w[q] * at[off[q]];
        return acc;
    }

    // near_wall() at `block` consecutive nodes of a run, one sample of the stencil after
    // the other, the sums in an array that nothing read can overlap: so the compiler
    // vectorizes it without comparing addresses, of which this stencil has too many (see
    // interior()). Order 6 only, where it takes 18 % off GCC's time on 33^3 and nothing
    // off or onto clang's; the shorter stencils of orders 2 and 4 lose a little by it
    static constexpr std::size_t block = 8;
    template <int M>
    HD_GA_GRID_FORCE_INLINE std::array<T, block> near_wall_block(run const& ru,
                                                                 T const* at) const
    {
        constexpr std::size_t length = 2 * std::size_t(M) * D + 1;
        value_t const* w = stencil_w_.data() + ru.stencil * length;
        std::ptrdiff_t const* off = stencil_off_.data() + ru.stencil * length;
        std::array<T, block> acc;
        for (std::size_t j = 0; j < block; ++j)
            acc[j] = w[0] * at[j];
        for (std::size_t q = 1; q < length; ++q) {
            T const* const sample = at + off[q];
            value_t const wq = w[q];
            for (std::size_t j = 0; j < block; ++j)
                acc[j] = acc[j] + wq * sample[j];
        }
        return acc;
    }

    value_t center() const
    {
        double c = -double(kappa_);
        for (std::size_t a = 0; a < D; ++a)
            c += w_[a][0];
        return value_t(c);
    }

    // y = A x; with Dot, the weighted inner product <x, y>_H as well, in the same pass
    template <bool Dot> double sweep(field const& x, field& y) const
    {
        if (order_ == 2) return sweep_of<1, Dot>(x, y);
        if (order_ == 4) return sweep_of<2, Dot>(x, y);
        return sweep_of<3, Dot>(x, y);
    }

    template <int M, bool Dot> double sweep_of(field const& x, field& y) const
    {
        T const* xv = x.values().data();
        T* yv = y.values().data();
        value_t const c = center();
        double s = 0.0;
        for (run const& ru : runs_) {
            double t = 0.0;
            if (ru.stencil == none) {
                for (std::size_t lin = ru.start; lin < ru.start + ru.count; ++lin) {
                    T const v = interior<M>(xv, lin, c);
                    yv[lin] = v;
                    if constexpr (Dot) t += detail::poisson_dot(xv[lin], v);
                }
            }
            else {
                std::size_t lin = ru.start;
                std::size_t const end = ru.start + ru.count;
                if constexpr (M == 3) {
                    // one stencil for all components only (see near_wall)
                    std::size_t const blocks = per_component_ ? 0 : ru.count / block;
                    for (std::size_t b = 0; b < blocks; ++b, lin += block) {
                        std::array<T, block> const v = near_wall_block<M>(ru, xv + lin);
                        for (std::size_t j = 0; j < block; ++j) {
                            yv[lin + j] = v[j];
                            if constexpr (Dot)
                                t += detail::poisson_dot(xv[lin + j], v[j]);
                        }
                    }
                }
                for (; lin < end; ++lin) {
                    T const v = near_wall<M>(ru, xv + lin);
                    yv[lin] = v;
                    if constexpr (Dot) t += detail::poisson_dot(xv[lin], v);
                }
            }
            s += ru.weight * t;
        }
        return s;
    }

    double apply_dot(field const& p, field& ap) const { return sweep<true>(p, ap); }

    // x += alpha p, r -= alpha ap, and the new <r, r>_H, in one pass
    double update(double alpha, field const& p, field const& ap, field& x, field& r) const
    {
        value_t const al = value_t(alpha);
        value_t const nal = value_t(-alpha);
        T const* pv = p.values().data();
        T const* av = ap.values().data();
        T* xv = x.values().data();
        T* rv = r.values().data();
        double s = 0.0;
        for (run const& ru : runs_) {
            double t = 0.0;
            for (std::size_t lin = ru.start; lin < ru.start + ru.count; ++lin) {
                xv[lin] = xv[lin] + al * pv[lin];
                rv[lin] = rv[lin] + nal * av[lin];
                t += detail::poisson_dot(rv[lin], rv[lin]);
            }
            s += ru.weight * t;
        }
        return s;
    }

    // the components that are not unknowns set to zero
    void constrain(field& f) const
    {
        for (std::size_t const lin : fixed_)
            f.values()[lin] = T{};
        if constexpr (detail::poisson_has_blades<T>) {
            for (run const& l : runs_) {
                if (l.fixed == 0u) continue;
                for (std::size_t lin = l.start; lin < l.start + l.count; ++lin) {
                    for (std::size_t c = 0; c < NC; ++c) {
                        if (l.fixed & (1u << c))
                            detail::grid_blades<T>::set(f.values()[lin], c, value_t(0.0));
                    }
                }
            }
        }
    }

    // the H-weighted mean of each component
    std::array<double, NC> means(field const& f) const
    {
        std::array<double, NC> m{};
        T const* fv = f.values().data();
        auto add = [&](std::size_t lin, double w) {
            for (std::size_t c = 0; c < NC; ++c)
                m[c] += w * detail::poisson_get(fv[lin], c);
        };
        for (run const& ru : runs_) {
            for (std::size_t lin = ru.start; lin < ru.start + ru.count; ++lin)
                add(lin, ru.weight);
        }
        for (double& v : m)
            v /= weight_sum_;
        return m;
    }

    // component c of every node shifted by d
    void shift(field& f, std::size_t c, double d) const
    {
        for (T& v : f.values()) {
            if constexpr (std::is_arithmetic_v<T>) {
                (void)c;
                v = T(double(v) + d);
            }
            else {
                using B = detail::grid_blades<T>;
                B::set(v, c, value_t(double(B::get(v, c)) + d));
            }
        }
    }

    field shape_;
    value_t kappa_;
    int order_;
    value_t tol_{0};
    std::size_t max_it_{0};
    std::array<std::array<detail::axis_rows, 2>, D> rows_;
    std::array<std::array<double, 4>, D> w_{}; // the centered row: 0 .. p / 2 away
    std::array<std::size_t, D> stride_{};
    std::array<bool, D> conducting_{};
    bool any_dirichlet_{false};
    std::array<bool, NC> singular_{};
    double weight_sum_{0.0};
    std::vector<run> runs_;
    std::vector<std::size_t> fixed_; // the dirichlet nodes: zero in every iterate
    bool per_component_{false};      // a conducting axis and a graded type
    std::vector<std::ptrdiff_t> stencil_off_; // the stencils, p D + 1 entries each
    std::vector<value_t> stencil_w_;
    std::vector<wall> walls_; // those whose image needs known derivatives
};

// The one-off form: the setup for rho's grid and one solve.
template <typename T, std::size_t D>
inline grid_field<T, D> grid_poisson_solve(grid_field<T, D> const& rho,
                                           grid_boundary_data<T, D> const& data = {},
                                           grid_solve_options const& opt = {},
                                           grid_solve_report* report_out = nullptr)
{
    return grid_poisson_solver<T, D>(rho, opt).solve(rho, data, report_out);
}

} // namespace hd::ga
