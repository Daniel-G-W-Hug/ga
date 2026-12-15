// Benchmark: Poisson's equation on a 2D and a 3D grid -- the cost of the library's
// solver (grid_poisson_solver, ga_usr_poisson.hpp) against hand-written classical code of
// the same scheme, and what its boundary conditions cost.
//
// Standalone utility (ga + fmt, no doctest), built on demand: the `ga_bench_poisson_grid`
// target, -O3/NDEBUG regardless of CMAKE_BUILD_TYPE.
//
// The problem: laplacian(u) = rho on the unit square / cube, u = 0 on every wall
// (dirichlet), the centered Laplacian of order 2, 4 or 6, conjugate gradients to the
// relative residual 1e3 machine epsilons.
//
//   classical: plain doubles on the whole grid, the walls a frame of zeros, the stencil
//   written out over the interior nodes, each iteration three fused passes -- A p with
//   <p, A p>; x, r and <r, r>; p -- the sums taken line by line (a sum over the whole
//   grid waits for its own last addition), the arrays allocated once. At orders 4 and 6
//   the stencil reaches past the walls: one and two ghost layers, filled with the odd
//   image before every product. The best classical form of this solver.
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
// the library's setup time, and the ratios. Last, what the order buys: the error of a
// smooth solution with mixed walls in the cube, against the time of the whole solve.

#include "ga/ga_ega.hpp"

#include <algorithm> // std::min
#include <chrono>    // std::chrono::steady_clock
#include <cmath>     // std::sin, std::sqrt
#include <cstddef>   // std::size_t
#include <limits>    // std::numeric_limits
#include <vector>    // std::vector

#include <fmt/format.h>

// keep a timed solve out of line; an unknown attribute is fatal under /WX
#if defined(_MSC_VER)
#define BENCH_NOINLINE __declspec(noinline)
#else
#define BENCH_NOINLINE [[gnu::noinline]]
#endif

using namespace hd::ga;

namespace {

using clk = std::chrono::steady_clock;

double ms_since(clk::time_point t0)
{
    return std::chrono::duration<double, std::milli>(clk::now() - t0).count();
}

// the classical solver: n^D nodes, the walls zero, the interior unknowns; M samples of
// the stencil on either side, M - 1 ghost layers past every wall
template <std::size_t D, int M> struct classical {
    static constexpr std::size_t G = std::size_t(M - 1);
    std::size_t n;  // nodes per axis
    std::size_t nt; // with the ghost layers
    double h;
    std::vector<double> x, r, p, ap;
    std::size_t iterations{0};

    classical(std::size_t n_, double h_) :
        n{n_}, nt{n_ + 2 * G}, h{h_}, x(total()), r(total()), p(total()), ap(total())
    {
    }

    std::size_t total() const
    {
        std::size_t s = 1;
        for (std::size_t a = 0; a < D; ++a)
            s *= nt;
        return s;
    }

    // the interior nodes, line by line along axis 0: f(first, last) per line
    template <typename F> void lines(F&& f) const
    {
        std::size_t const lo = G + 1, hi = G + n - 1;
        if constexpr (D == 2) {
            for (std::size_t j = lo; j < hi; ++j)
                f(j * nt + lo, j * nt + hi);
        }
        else {
            for (std::size_t k = lo; k < hi; ++k)
                for (std::size_t j = lo; j < hi; ++j)
                    f((k * nt + j) * nt + lo, (k * nt + j) * nt + hi);
        }
    }

    // the odd image of p in the ghost layers of every wall
    void fill_ghosts()
    {
        if constexpr (G > 0) {
            std::size_t const last = G + n - 1;
            std::size_t const k0 = (D == 3) ? G + 1 : 0, k1 = (D == 3) ? last : 1;
            double* pv = p.data();
            std::size_t const s2 = nt * nt;
            for (std::size_t g = 1; g <= G; ++g) {
                for (std::size_t k = k0; k < k1; ++k) {
                    for (std::size_t j = G + 1; j < last; ++j) {
                        std::size_t const row = k * s2 + j * nt;
                        pv[row + G - g] = -pv[row + G + g];
                        pv[row + last + g] = -pv[row + last - g];
                    }
                    for (std::size_t i = G + 1; i < last; ++i) {
                        std::size_t const col = k * s2 + i;
                        pv[col + (G - g) * nt] = -pv[col + (G + g) * nt];
                        pv[col + (last + g) * nt] = -pv[col + (last - g) * nt];
                    }
                }
                if constexpr (D == 3) {
                    for (std::size_t j = G + 1; j < last; ++j) {
                        for (std::size_t i = G + 1; i < last; ++i) {
                            std::size_t const at = j * nt + i;
                            pv[at + (G - g) * s2] = -pv[at + (G + g) * s2];
                            pv[at + (last + g) * s2] = -pv[at + (last - g) * s2];
                        }
                    }
                }
            }
        }
    }

    double apply_dot()
    {
        constexpr double c0[3] = {-2.0, -5.0 / 2.0, -49.0 / 18.0};
        constexpr double c1[3] = {1.0, 4.0 / 3.0, 3.0 / 2.0};
        constexpr double c2[3] = {0.0, -1.0 / 12.0, -3.0 / 20.0};
        constexpr double c3 = 1.0 / 90.0;
        double const w = 1.0 / (h * h);
        double const w1 = w * c1[M - 1], w2 = w * c2[M - 1], w3 = w * c3;
        double const c = c0[M - 1] * double(D) * w;
        std::size_t const sy = nt, sz = nt * nt;
        fill_ghosts();
        double s = 0.0;
        double const* pv = p.data();
        double* av = ap.data();
        auto axis = [&](std::size_t l, std::size_t st) {
            double v = w1 * (pv[l - st] + pv[l + st]);
            if constexpr (M >= 2) v += w2 * (pv[l - 2 * st] + pv[l + 2 * st]);
            if constexpr (M >= 3) v += w3 * (pv[l - 3 * st] + pv[l + 3 * st]);
            return v;
        };
        lines([&](std::size_t first, std::size_t last) {
            double t = 0.0; // a sum per line: the next line need not wait for it
            for (std::size_t l = first; l < last; ++l) {
                double v = c * pv[l] + axis(l, 1) + axis(l, sy);
                if constexpr (D == 3) v += axis(l, sz);
                av[l] = v;
                t += pv[l] * v;
            }
            s += t;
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
                double t = 0.0;
                for (std::size_t l = first; l < last; ++l) {
                    x[l] += alpha * p[l];
                    r[l] -= alpha * ap[l];
                    t += r[l] * r[l];
                }
                rr_new += t;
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
template <std::size_t D, int M>
BENCH_NOINLINE void classical_again(classical<D, M>& c, std::vector<double> const& b,
                                    double tol)
{
    c.solve(b, tol);
}

template <std::size_t D, int M>
BENCH_NOINLINE void classical_once(classical<D, M>& c, std::vector<double> const& b,
                                   double tol)
{
    c.solve(b, tol);
}

template <std::size_t D, int M> void run(std::size_t n, int reps)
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
    // above order 2 the source enters through its values near the walls as well (the
    // known derivatives there), which the classical code leaves out: so there it is zero
    // outside the middle of the box, and the two solve the same system
    auto src = [](auto const& r) {
        if constexpr (M > 1) {
            bool inside = std::abs(r.x - 0.5) < 0.1 && std::abs(r.y - 0.5) < 0.1;
            if constexpr (D == 3) inside = inside && std::abs(r.z - 0.5) < 0.1;
            if (!inside) return value_t(0.0);
        }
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
    classical<D, M> cl(n, h), cl2(n, h);
    // the entry of a grid node in the classical arrays, past the ghost layers
    auto entry = [&](std::size_t l) {
        auto const idx = rho.index_of(l);
        std::size_t at = 0, stride = 1;
        for (std::size_t a = 0; a < D; ++a) {
            at += (std::size_t(idx[a]) + classical<D, M>::G) * stride;
            stride *= cl.nt;
        }
        return at;
    };
    std::vector<double> b(cl.total(), 0.0);
    for (std::size_t l = 0; l < rho.size(); ++l)
        b[entry(l)] = double(rho.values()[l]);
    grid_solve_options opt;
    opt.order = 2 * M;

    // the library: setup once, timed apart
    auto t0 = clk::now();
    grid_poisson_solver<value_t, D> const lib(rho, opt);
    double const t_setup = ms_since(t0);
    grid_poisson_solver<value_t, D> const lib_m(rho_m, opt);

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
    for (std::size_t l = 0; l < rho.size(); ++l) {
        double const c = cl.x[entry(l)];
        diff = std::max(diff, std::abs(double(u.values()[l]) - c));
        scale = std::max(scale, std::abs(c));
    }
    // per UNKNOWN and iteration: the dirichlet problem has (n - 2)^D unknowns, the mixed
    // one more (its neumann walls are unknowns): (n - 1)^2 in 2D, (n - 1)^2 (n - 2) in 3D
    double const m2 = double(n - 2), m1 = double(n - 1);
    double const unk = (D == 2) ? m2 * m2 : m2 * m2 * m2;
    double const unk_m = (D == 2) ? m1 * m1 : m1 * m1 * m2;
    auto per = [](double ms, std::size_t it, double unknowns) {
        return 1.0e6 * ms / (double(it) * unknowns);
    };
    double const c_ns = per(best_cl, cl.iterations, unk);
    double const l_ns = per(best_lib, rep.iterations, unk);
    double const m_ns = per(best_mix, rep_m.iterations, unk_m);
    fmt::println(
        "{}D order {} n = {:4}: iterations classical {:4} library {:4} mixed {:4}; |du| "
        "{:.1e} of {:.1e}",
        D, 2 * M, n, cl.iterations, rep.iterations, rep_m.iterations, diff, scale);
    fmt::println(
        "    ns per unknown and iteration: classical {:6.3f}  null {:6.3f}  library "
        "{:6.3f} ({:.2f} x)  mixed {:6.3f} ({:.2f} x); setup {:.2f} ms = {:.1f} "
        "iterations",
        c_ns, per(best_null, cl2.iterations, unk), l_ns, l_ns / c_ns, m_ns, m_ns / c_ns,
        t_setup, t_setup / (best_lib / double(rep.iterations)));
}

// what the order buys: u = cos(2 x + 0.3) e^y sin(z + 0.4) + x^3 y^2 in the unit cube,
// x dirichlet, y neumann / dirichlet, z dirichlet / neumann
void accuracy(int order, std::size_t n)
{
    using GB = grid_boundary;
    double const h = 1.0 / double(n - 1);
    auto wave = [](vec3d const& r) {
        return std::cos(2.0 * r.x + 0.3) * std::exp(r.y) * std::sin(r.z + 0.4);
    };
    auto u = [=](vec3d const& r) {
        return value_t(wave(r) + r.x * r.x * r.x * r.y * r.y);
    };
    grid_field<value_t, 3> rho({n, n, n}, {value_t(h), value_t(h), value_t(h)}, {},
                               {GB::dirichlet, axis_boundary{GB::neumann, GB::dirichlet},
                                axis_boundary{GB::dirichlet, GB::neumann}});
    rho.sample([=](vec3d const& r) {
        return value_t(-4.0 * wave(r) + 6.0 * r.x * r.y * r.y + 2.0 * r.x * r.x * r.x);
    });
    grid_boundary_data<value_t, 3> bc;
    bc.set(0, grid_side::lo, u).set(0, grid_side::hi, u).set(1, grid_side::hi, u);
    bc.set(2, grid_side::lo, u);
    bc.set(1, grid_side::lo, [=](vec3d const& r) { return value_t(-wave(r)); });
    bc.set(2, grid_side::hi, [](vec3d const& r) {
        return value_t(std::cos(2.0 * r.x + 0.3) * std::exp(r.y) * std::cos(r.z + 0.4));
    });
    grid_solve_options opt;
    opt.order = order;
    grid_solve_report rep;
    double best = 1e300, err = 0.0;
    for (int k = 0; k < 3; ++k) {
        auto const t0 = clk::now();
        auto const s = grid_poisson_solve(rho, bc, opt, &rep); // setup included
        best = std::min(best, ms_since(t0));
        err = 0.0;
        for (std::size_t l = 0; l < s.size(); ++l)
            err = std::max(err,
                           std::abs(double(s.values()[l] - u(s.point(s.index_of(l))))));
    }
    fmt::println("    order {} n = {:3}: error {:.1e}  iterations {:4}  {:8.2f} ms",
                 order, n, err, rep.iterations, best);
}

template <int M> void sizes()
{
    for (std::size_t n : {65u, 129u, 257u, 513u})
        run<2, M>(n, n <= 129 ? 7 : 3);
    for (std::size_t n : {17u, 33u, 65u, 97u})
        run<3, M>(n, n <= 33 ? 7 : 3);
}

} // namespace

int main()
{
    fmt::println(
        "Poisson on a grid: the library's solver against classical CG (value_t = "
        "{})",
        sizeof(value_t) == 8 ? "double" : "float");
    sizes<1>();
    sizes<2>();
    sizes<3>();
    fmt::println("what the order buys (3D, mixed walls, setup included):");
    for (std::size_t n : {17u, 33u, 65u, 129u})
        accuracy(2, n);
    for (std::size_t n : {9u, 17u, 33u, 65u})
        accuracy(4, n);
    for (std::size_t n : {9u, 17u, 33u})
        accuracy(6, n);
}
