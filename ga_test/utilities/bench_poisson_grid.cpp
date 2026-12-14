// Benchmark: Poisson's equation on a 2D and a 3D grid -- the cost of the library's
// solver (grid_poisson_solver, ga_usr_poisson.hpp) against hand-written classical code of
// the same scheme, and what its boundary conditions cost.
//
// Standalone utility (ga + fmt, no doctest), built on demand: the `ga_bench_poisson_grid`
// target, -O3/NDEBUG regardless of CMAKE_BUILD_TYPE.
//
// The problem: laplacian(u) = rho on the unit square / cube, u = 0 on every wall
// (dirichlet), the five- / seven-point Laplacian, conjugate gradients to the relative
// residual 1e3 machine epsilons.
//
//   classical: plain doubles on the whole grid, the walls a frame of zeros, the stencil
//   written out over the interior nodes, each iteration three fused passes -- A p with
//   <p, A p>; x, r and <r, r>; p -- the arrays allocated once. The best classical form of
//   this solver.
//
//   null control: the same code again, in a function of its own -- the noise.
//
//   library: grid_poisson_solver<value_t, D> set up once, then solve(rho). Its iteration
//   is the same three passes, over the interior runs (the stencil with its weights in
//   registers) and the boundary list.
//
//   library, mixed: the same solver with dirichlet and neumann ends mixed (x: dirichlet /
//   neumann, y: neumann / dirichlet, z: dirichlet), so the boundary list holds weighted
//   wall rows -- what the boundary conditions cost per iteration.
//
// The classical and the library solve of the dirichlet problem are the same algorithm on
// the same rows, so they take the same number of iterations and return the same field
// (the bench checks both). Printed: the iterations, the time per iteration and unknown,
// the library's setup time, and the ratios.

#include "ga/ga_ega.hpp"

#include <algorithm> // std::min
#include <chrono>    // std::chrono::steady_clock
#include <cmath>     // std::sin, std::sqrt
#include <cstddef>   // std::size_t
#include <limits>    // std::numeric_limits
#include <vector>    // std::vector

#include <fmt/format.h>

using namespace hd::ga;

namespace {

using clk = std::chrono::steady_clock;

double ms_since(clk::time_point t0)
{
    return std::chrono::duration<double, std::milli>(clk::now() - t0).count();
}

// the classical solver: n^D nodes, the walls zero, the interior unknowns
template <std::size_t D> struct classical {
    std::size_t n;
    double h;
    std::vector<double> x, r, p, ap;
    std::size_t iterations{0};

    classical(std::size_t n_, double h_) :
        n{n_}, h{h_}, x(pow_n()), r(pow_n()), p(pow_n()), ap(pow_n())
    {
    }

    std::size_t pow_n() const
    {
        std::size_t s = 1;
        for (std::size_t a = 0; a < D; ++a)
            s *= n;
        return s;
    }

    // the interior nodes, line by line along axis 0: f(first, last) per line
    template <typename F> void lines(F&& f) const
    {
        if constexpr (D == 2) {
            for (std::size_t j = 1; j + 1 < n; ++j)
                f(j * n + 1, j * n + n - 1);
        }
        else {
            for (std::size_t k = 1; k + 1 < n; ++k)
                for (std::size_t j = 1; j + 1 < n; ++j)
                    f((k * n + j) * n + 1, (k * n + j) * n + n - 1);
        }
    }

    double apply_dot()
    {
        double const w = 1.0 / (h * h);
        double const c = -2.0 * double(D) * w;
        std::size_t const sy = n, sz = n * n;
        double s = 0.0;
        double const* pv = p.data();
        double* av = ap.data();
        lines([&](std::size_t first, std::size_t last) {
            for (std::size_t l = first; l < last; ++l) {
                double v = c * pv[l] + w * (pv[l - 1] + pv[l + 1]) +
                           w * (pv[l - sy] + pv[l + sy]);
                if constexpr (D == 3) v += w * (pv[l - sz] + pv[l + sz]);
                av[l] = v;
                s += pv[l] * v;
            }
        });
        return s;
    }

    void solve(std::vector<double> const& b, double tol)
    {
        std::fill(x.begin(), x.end(), 0.0);
        std::fill(r.begin(), r.end(), 0.0);
        std::fill(p.begin(), p.end(), 0.0);
        std::fill(ap.begin(), ap.end(), 0.0);
        double rr = 0.0;
        lines([&](std::size_t first, std::size_t last) {
            for (std::size_t l = first; l < last; ++l) {
                r[l] = b[l];
                p[l] = b[l];
                rr += b[l] * b[l];
            }
        });
        double const target = tol * tol * rr;
        iterations = 0;
        while (iterations < 100000) {
            double const alpha = rr / apply_dot();
            double rr_new = 0.0;
            lines([&](std::size_t first, std::size_t last) {
                for (std::size_t l = first; l < last; ++l) {
                    x[l] += alpha * p[l];
                    r[l] -= alpha * ap[l];
                    rr_new += r[l] * r[l];
                }
            });
            ++iterations;
            if (rr_new <= target) break;
            double const beta = rr_new / rr;
            rr = rr_new;
            lines([&](std::size_t first, std::size_t last) {
                for (std::size_t l = first; l < last; ++l)
                    p[l] = r[l] + beta * p[l];
            });
        }
    }
};

// the null control: the same solve, a function of its own
template <std::size_t D>
[[gnu::noinline]] void classical_again(classical<D>& c, std::vector<double> const& b,
                                       double tol)
{
    c.solve(b, tol);
}

template <std::size_t D>
[[gnu::noinline]] void classical_once(classical<D>& c, std::vector<double> const& b,
                                      double tol)
{
    c.solve(b, tol);
}

template <std::size_t D> void run(std::size_t n, int reps)
{
    using GB = grid_boundary;
    double const h = 1.0 / double(n - 1);
    double const tol = 1.0e3 * double(std::numeric_limits<value_t>::epsilon());
    std::array<std::size_t, D> ext{};
    std::array<value_t, D> sp{};
    std::array<axis_boundary, D> dir{}, mixed{};
    for (std::size_t a = 0; a < D; ++a) {
        ext[a] = n;
        sp[a] = value_t(h);
        dir[a] = GB::dirichlet;
    }
    mixed[0] = axis_boundary{GB::dirichlet, GB::neumann};
    mixed[1] = axis_boundary{GB::neumann, GB::dirichlet};
    if constexpr (D == 3) mixed[2] = GB::dirichlet;
    auto src = [](auto const& r) {
        if constexpr (D == 2) {
            return value_t(std::sin(3.0 * r.x) * std::cos(2.0 * r.y) + r.x * r.y);
        }
        else {
            return value_t(std::sin(3.0 * r.x) * std::cos(2.0 * r.y) * (1.0 + r.z) +
                           r.x * r.y);
        }
    };
    grid_field<value_t, D> rho(ext, sp, {}, dir);
    rho.sample(src);
    grid_field<value_t, D> rho_m(ext, sp, {}, mixed);
    rho_m.sample(src);
    std::vector<double> b(rho.size());
    for (std::size_t l = 0; l < b.size(); ++l)
        b[l] = double(rho.values()[l]);

    // the library: setup once, timed apart
    auto t0 = clk::now();
    grid_poisson_solver<value_t, D> const lib(rho);
    double const t_setup = ms_since(t0);
    grid_poisson_solver<value_t, D> const lib_m(rho_m);

    classical<D> cl(n, h), cl2(n, h);
    double best_cl = 1e300, best_null = 1e300, best_lib = 1e300, best_mix = 1e300;
    grid_solve_report rep, rep_m;
    grid_field<value_t, D> u = rho;
    for (int k = 0; k < reps; ++k) {
        t0 = clk::now();
        classical_once(cl, b, tol);
        best_cl = std::min(best_cl, ms_since(t0));
        t0 = clk::now();
        u = lib.solve(rho, {}, &rep);
        best_lib = std::min(best_lib, ms_since(t0));
        t0 = clk::now();
        classical_again(cl2, b, tol);
        best_null = std::min(best_null, ms_since(t0));
        t0 = clk::now();
        (void)lib_m.solve(rho_m, {}, &rep_m);
        best_mix = std::min(best_mix, ms_since(t0));
    }
    // the same field
    double diff = 0.0, scale = 0.0;
    for (std::size_t l = 0; l < b.size(); ++l) {
        diff = std::max(diff, std::abs(double(u.values()[l]) - cl.x[l]));
        scale = std::max(scale, std::abs(cl.x[l]));
    }
    // per UNKNOWN and iteration: the dirichlet problem has (n - 2)^D unknowns, the mixed
    // one more (its neumann walls are unknowns): (n - 1)^2 in 2D, (n - 1)^2 (n - 2) in 3D
    double const m2 = double(n - 2), m1 = double(n - 1);
    double const unk = (D == 2) ? m2 * m2 : m2 * m2 * m2;
    double const unk_m = (D == 2) ? m1 * m1 : m1 * m1 * m2;
    auto per = [](double ms, std::size_t it, double u) {
        return 1.0e6 * ms / (double(it) * u);
    };
    double const c_ns = per(best_cl, cl.iterations, unk);
    double const l_ns = per(best_lib, rep.iterations, unk);
    double const m_ns = per(best_mix, rep_m.iterations, unk_m);
    fmt::println(
        "{}D n = {:4}: iterations classical {:4} library {:4} mixed {:4}; |du| {:.1e} "
        "of {:.1e}",
        D, n, cl.iterations, rep.iterations, rep_m.iterations, diff, scale);
    fmt::println(
        "    ns per unknown and iteration: classical {:6.3f}  null {:6.3f}  library "
        "{:6.3f} ({:.2f} x)  mixed {:6.3f} ({:.2f} x); setup {:.2f} ms = {:.1f} "
        "iterations",
        c_ns, per(best_null, cl2.iterations, unk), l_ns, l_ns / c_ns, m_ns, m_ns / c_ns,
        t_setup, t_setup / (best_lib / double(rep.iterations)));
}

} // namespace

int main()
{
    fmt::println(
        "Poisson on a grid: the library's solver against classical CG (value_t = "
        "{})",
        sizeof(value_t) == 8 ? "double" : "float");
    for (std::size_t n : {65u, 129u, 257u, 513u})
        run<2>(n, n <= 129 ? 7 : 3);
    for (std::size_t n : {17u, 33u, 65u, 97u})
        run<3>(n, n <= 33 ? 7 : 3);
}
