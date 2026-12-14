#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm>   // std::max
#include <array>       // std::array
#include <cmath>       // std::isfinite, std::sqrt
#include <cstddef>     // std::size_t, std::ptrdiff_t
#include <cstdint>     // std::uint32_t
#include <limits>      // std::numeric_limits
#include <stdexcept>   // std::invalid_argument, std::runtime_error
#include <string>      // std::to_string (the refusal messages)
#include <type_traits> // std::is_arithmetic_v
#include <vector>      // std::vector

#include "ga_usr_grid.hpp" // grid_field, grid_boundary_data, detail::node_axis_rows
#include "ga_value_t.hpp"  // value_t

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
// laplacian) u_new = u_old, divided by -dt D. The value type is a plain number or a
// graded EGA2D / EGA3D type: the Laplacian acts on each component alone.
//
// THE DISCRETIZATION is that of grid_derivative() at order 2, which is the order this
// solver takes: the centered three-point second derivative along each axis, the samples
// across a period or from a conducting wall's image; at a neumann wall node the
// ghost-node row 2 (u_1 - u_0) / h^2 + 2 q / h. A dirichlet node is not an unknown: its
// value comes from the data, and its term in its neighbours' rows moves to the
// right-hand side -- the elimination of the 1D recipes at tridiag_solve()
// (detail/ga_solver.hpp), on every axis.
//
// THE SOLVE is by conjugate gradients, which needs a symmetric operator. The rows above
// are symmetric once a node on a neumann or a conducting wall is weighted by 1/2 (1/4 on
// two such walls, 1/8 on three): with H the diagonal of those weights, H A is symmetric,
// so A is self-adjoint in the inner product <x, y>_H = sum H x . y, in which the
// iteration runs. The weights are the trapezoid rule's, so for a problem without a
// dirichlet node and kappa = 0 -- periodic or neumann on every wall, where u is fixed
// only up to a constant -- the condition for a solution to exist,
//
//     sum_H rho  =  the trapezoid sum of the neumann data over the walls,
//
// is the discrete Gauss law (the integral of the source equals the outward flux), and
// holds exactly. Data that satisfy it in the continuum satisfy it on the grid only to
// the quadrature's error, so the solver removes the incompatible part, reports it, and
// returns the solution of zero H-weighted mean.
//
// SETUP AND SOLUTION ARE APART. Everything the boundary conditions need is done once, in
// the constructor of grid_poisson_solver: the rows (the modified stencils at the walls,
// from the stencil generator), the partition of the nodes into interior runs -- where
// every axis has the centered row, no constraint and weight 1 -- the dirichlet nodes,
// and a list of the others, and the weights. A solve then folds the data into the
// right-hand side once, and each iteration runs the interior as a fixed (2 D + 1)-point
// stencil and the boundary list as one pass of O(surface) length, the updates of the
// iteration fused into those two passes; a dirichlet node is zero in every iterate and
// never visited. The object is kept for repeated solves on one grid (implicit time
// steps); grid_poisson_solve() is the one-off form. Measured against a hand-written
// classical CG of the same rows (ga_bench_poisson_grid): the same iterations and field.
//
// provides:
//
// - grid_solve_options              : kappa, order, tolerance, iteration limit
// - grid_solve_report               : iterations, residual, the removed part
// - grid_poisson_solver<T, D>       : the setup for a grid; solve(rho, data[, report])
// - grid_poisson_solver::apply(x, y): y = the operator the iteration inverts
// - grid_poisson_solver::inner(x, y): the H-weighted inner product it is symmetric in
// - grid_poisson_solve(rho[, data[, options[, report_out]]]) : setup and one solve
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga {

struct grid_solve_options {
    value_t kappa{0};              // the equation laplacian(u) - kappa u = rho
    int order{2};                  // the order of the differences (2 only)
    value_t tolerance{0};          // the relative residual to reach (0: 1e3 epsilons)
    std::size_t max_iterations{0}; // the iteration limit (0: 10 x the nodes + 1000)
};

struct grid_solve_report {
    std::size_t iterations{0};
    value_t residual{0};        // the relative residual reached, H-weighted
    value_t incompatibility{0}; // the right-hand side's removed part, relative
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
        shape_{grid_like<T>(grid)}, kappa_{opt.kappa}
    {
        if (opt.order != 2) {
            throw std::invalid_argument("grid_poisson_solve: the differences are of "
                                        "order 2 only, not " +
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
        for (wall const& w : neumann_walls_) {
            for (std::size_t const lin : w.nodes) {
                T const q = data(w.axis, w.side, u.point(u.index_of(lin)));
                b.values()[lin] = b.values()[lin] + value_t(-w.wq) * q;
            }
        }
        constrain(b);
        // a singular problem: its incompatible part removed and reported
        double const bb = inner(b, b);
        double removed = 0.0;
        std::array<double, NC> mean = means(b);
        for (std::size_t c = 0; c < NC; ++c) {
            if (!singular_[c]) continue;
            removed += mean[c] * mean[c] * weight_sum_;
            shift(b, c, -mean[c]);
        }
        grid_solve_report rep;
        rep.incompatibility = (bb > 0.0) ? value_t(std::sqrt(removed / bb)) : value_t(0);

        field x = shape_;
        double const target = double(tol_) * double(tol_) * inner(b, b);
        double rr = inner(b, b);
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
            double const b2 = inner(b, b);
            rep.residual = value_t(std::sqrt(rr / b2));
            if (!converged) {
                throw std::runtime_error(
                    "grid_poisson_solve: no convergence in " + std::to_string(it) +
                    " iterations, the relative residual " + std::to_string(rep.residual) +
                    " against " + std::to_string(tol_));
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
            for (std::size_t lin = ru.start; lin < ru.start + ru.count; ++lin)
                s += detail::poisson_dot(xv[lin], yv[lin]);
        }
        for (bnode const& bn : bnodes_)
            s += bn.weight * detail::poisson_dot(xv[bn.lin], yv[bn.lin]);
        return s;
    }

  private:

    // a run of interior nodes, contiguous in storage
    struct run {
        std::size_t start;
        std::size_t count;
    };
    // a node off the interior: its position along each axis, its weight, and which
    // components are not unknowns (bit c: a conducting wall's; a dirichlet node, where
    // none is, is not in this list but in fixed_)
    struct bnode {
        std::size_t lin;
        std::uint32_t row; // its first row in brow_*: one, or one per component
        double weight;
        unsigned fixed;
    };
    // the nodes of one neumann wall and the weight of its datum in the wall row
    struct wall {
        std::size_t axis;
        grid_side side;
        double wq;
        std::vector<std::size_t> nodes;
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
            std::size_t const needed = (k.lo == grid_boundary::periodic) ? 3
                                       : conducting_[a]                  ? 3
                                                                         : 4;
            if (n < needed) {
                throw std::invalid_argument(
                    "grid_poisson_solve: axis " + std::to_string(a) + " has " +
                    std::to_string(n) + " nodes, it needs " + std::to_string(needed));
            }
            // the second-derivative rows, for the components whose blade spans the axis
            // (parity +1) and for the others (-1); they differ at a conducting wall only
            rows_[a][1] = detail::node_axis_rows(n, k, 2, 2, g.spacing(a), stride, 1);
            rows_[a][0] =
                conducting_[a]
                    ? detail::node_axis_rows(n, k, 2, 2, g.spacing(a), stride, -1)
                    : rows_[a][1];
            // the interior row's weights at the offsets -stride, 0, +stride
            detail::axis_rows const& r = rows_[a][1];
            for (std::size_t q = 0; q < r.um; ++q) {
                if (r.uoff[q] < 0) wm_[a] = r.uw[q];
                if (r.uoff[q] == 0) wc_[a] = r.uw[q];
                if (r.uoff[q] > 0) wp_[a] = r.uw[q];
            }
            stride_[a] = stride;
            stride *= n;
            for (grid_side const side : {grid_side::lo, grid_side::hi}) {
                if (k.at(side) == grid_boundary::neumann) {
                    neumann_walls_.push_back(
                        {a,
                         side,
                         detail::neumann_wall_row(2, 2, g.spacing(a), side).wq,
                         {}});
                }
                if (k.at(side) == grid_boundary::dirichlet) any_dirichlet_ = true;
            }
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

    void setup_nodes()
    {
        std::size_t const total = shape_.size();
        weight_sum_ = 0.0;
        bool in_run = false;
        for (std::size_t lin = 0; lin < total; ++lin) {
            auto const idx = shape_.index_of(lin);
            double weight = 1.0;
            unsigned fixed = 0u;
            bool centered = true;
            for (std::size_t a = 0; a < D; ++a) {
                axis_boundary const k = shape_.boundary(a);
                std::size_t const i = std::size_t(idx[a]);
                std::size_t const last = shape_.extent(a) - 1;
                grid_side side = grid_side::lo;
                bool on_wall = false;
                if (k.lo != grid_boundary::periodic) {
                    if (i == 0) on_wall = true;
                    if (i == last) {
                        on_wall = true;
                        side = grid_side::hi;
                    }
                }
                if (on_wall) {
                    grid_boundary const kind = k.at(side);
                    if (kind == grid_boundary::dirichlet) fixed = all_fixed;
                    if (kind == grid_boundary::neumann) weight *= 0.5;
                    if (kind == grid_boundary::conducting) {
                        weight *= 0.5;
                        for (std::size_t c = 0; c < NC; ++c) {
                            if (!(blade_axes(c) & (1u << a))) fixed |= 1u << c;
                        }
                    }
                }
                centered = centered && rows_[a][1].uniform[i] == 2 &&
                           rows_[a][0].uniform[i] == 2;
            }
            weight_sum_ += weight;
            for (wall& w : neumann_walls_) {
                std::size_t const wi =
                    (w.side == grid_side::lo) ? 0 : shape_.extent(w.axis) - 1;
                if (std::size_t(idx[w.axis]) == wi && fixed != all_fixed)
                    w.nodes.push_back(lin);
            }
            // a node of weight below 1 lies on a neumann or conducting wall, whose row is
            // not the centered one, so `centered` keeps it out of the runs as well
            if (centered && fixed == 0u) {
                if (in_run) {
                    ++runs_.back().count;
                }
                else {
                    runs_.push_back({lin, 1});
                    in_run = true;
                }
                continue;
            }
            in_run = false;
            if (fixed == all_fixed) {  // a dirichlet node: zero in every iterate, so the
                fixed_.push_back(lin); // iteration never visits it
                continue;
            }
            bnodes_.push_back(
                {lin, std::uint32_t(brow_start_.size() - 1), weight, fixed});
            // its stencil, every axis's row merged into one list of (offset, weight) and
            // -kappa added at the center: one for all components, or with a conducting
            // axis one per component (the image's sign differs by blade)
            std::size_t const rows_here = per_component_ ? NC : 1;
            for (std::size_t c = 0; c < rows_here; ++c) {
                std::vector<std::pair<std::ptrdiff_t, double>> m{{0, -double(kappa_)}};
                for (std::size_t a = 0; a < D; ++a) {
                    detail::axis_rows const& r =
                        rows_[a]
                             [(per_component_ && !(blade_axes(c) & (1u << a))) ? 0 : 1];
                    std::size_t const i = std::size_t(idx[a]);
                    for (std::size_t q = r.start[i]; q < r.start[i + 1]; ++q) {
                        bool merged = false;
                        for (auto& [o, w] : m) {
                            if (o == r.off[q]) {
                                w += r.w[q];
                                merged = true;
                                break;
                            }
                        }
                        if (!merged) m.push_back({r.off[q], r.w[q]});
                    }
                }
                for (auto const& [o, w] : m) {
                    brow_off_.push_back(o);
                    brow_w_.push_back(w);
                }
                brow_start_.push_back(std::uint32_t(brow_off_.size()));
            }
        }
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

    // the interior's fixed stencil at one node
    HD_GA_GRID_FORCE_INLINE T interior(T const* xv, std::size_t lin, value_t center) const
    {
        T acc = center * xv[lin];
        for (std::size_t a = 0; a < D; ++a) {
            acc = acc + value_t(wm_[a]) * xv[lin - stride_[a]] +
                  value_t(wp_[a]) * xv[lin + stride_[a]];
        }
        return acc;
    }

    // a boundary node's stencil, set up once: one row for all components, or one per
    // component where an axis is conducting
    HD_GA_GRID_FORCE_INLINE T boundary(T const* xv, bnode const& bn) const
    {
        std::ptrdiff_t const at = std::ptrdiff_t(bn.lin);
        if constexpr (detail::poisson_has_blades<T>) {
            if (per_component_) {
                using B = detail::grid_blades<T>;
                T acc{};
                for (std::size_t c = 0; c < NC; ++c) {
                    if (bn.fixed & (1u << c)) continue;
                    double s = 0.0;
                    for (std::uint32_t q = brow_start_[bn.row + c];
                         q < brow_start_[bn.row + c + 1]; ++q)
                        s += brow_w_[q] * double(B::get(xv[at + brow_off_[q]], c));
                    B::set(acc, c, value_t(s));
                }
                return acc;
            }
        }
        T acc{};
        for (std::uint32_t q = brow_start_[bn.row]; q < brow_start_[bn.row + 1]; ++q)
            acc = acc + value_t(brow_w_[q]) * xv[at + brow_off_[q]];
        return acc;
    }

    value_t center() const
    {
        double c = -double(kappa_);
        for (std::size_t a = 0; a < D; ++a)
            c += wc_[a];
        return value_t(c);
    }

    // y = A x; with Dot, the weighted inner product <x, y>_H as well, in the same pass
    template <bool Dot> double sweep(field const& x, field& y) const
    {
        T const* xv = x.values().data();
        T* yv = y.values().data();
        value_t const c = center();
        double s = 0.0;
        for (run const& ru : runs_) {
            for (std::size_t lin = ru.start; lin < ru.start + ru.count; ++lin) {
                T const v = interior(xv, lin, c);
                yv[lin] = v;
                if constexpr (Dot) s += detail::poisson_dot(xv[lin], v);
            }
        }
        for (bnode const& bn : bnodes_) {
            T const v = boundary(xv, bn);
            yv[bn.lin] = v;
            if constexpr (Dot) s += bn.weight * detail::poisson_dot(xv[bn.lin], v);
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
            for (std::size_t lin = ru.start; lin < ru.start + ru.count; ++lin) {
                xv[lin] = xv[lin] + al * pv[lin];
                rv[lin] = rv[lin] + nal * av[lin];
                s += detail::poisson_dot(rv[lin], rv[lin]);
            }
        }
        for (bnode const& bn : bnodes_) {
            std::size_t const lin = bn.lin;
            xv[lin] = xv[lin] + al * pv[lin];
            rv[lin] = rv[lin] + nal * av[lin];
            s += bn.weight * detail::poisson_dot(rv[lin], rv[lin]);
        }
        return s;
    }

    // the components that are not unknowns set to zero
    void constrain(field& f) const
    {
        for (std::size_t const lin : fixed_)
            f.values()[lin] = T{};
        for (bnode const& bn : bnodes_) {
            if (bn.fixed == 0u) continue;
            if constexpr (detail::poisson_has_blades<T>) {
                for (std::size_t c = 0; c < NC; ++c) {
                    if (bn.fixed & (1u << c))
                        detail::grid_blades<T>::set(f.values()[bn.lin], c, value_t(0.0));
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
                add(lin, 1.0);
        }
        for (bnode const& bn : bnodes_)
            add(bn.lin, bn.weight);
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
    value_t tol_{0};
    std::size_t max_it_{0};
    std::array<std::array<detail::axis_rows, 2>, D> rows_;
    std::array<double, D> wm_{}, wc_{}, wp_{};
    std::array<std::size_t, D> stride_{};
    std::array<bool, D> conducting_{};
    bool any_dirichlet_{false};
    std::array<bool, NC> singular_{};
    double weight_sum_{0.0};
    std::vector<run> runs_;
    std::vector<bnode> bnodes_;
    std::vector<std::size_t> fixed_; // the dirichlet nodes: set up, never iterated
    bool per_component_{false};      // a conducting axis and a graded type
    std::vector<std::uint32_t> brow_start_{0};
    std::vector<std::ptrdiff_t> brow_off_;
    std::vector<double> brow_w_;
    std::vector<wall> neumann_walls_;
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
