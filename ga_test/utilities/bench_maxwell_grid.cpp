// Benchmark: Maxwell's equations on a 3D grid -- the cost of the GA forms against
// hand-written classical code of the same schemes.
//
// Standalone utility (ga + fmt, no doctest), built on demand: the `ga_bench_maxwell_grid`
// target, -O3/NDEBUG regardless of CMAKE_BUILD_TYPE. The kernels advance the same field
// on a periodic N^3 grid.
//
// The staggered scheme (Yee), the symmetric leapfrog (half kick, drift, half kick):
//
//   classical Yee: six arrays of doubles, the derivatives written out per component.
//
//   null control: the same code again, in a function of its own -- the noise.
//
//   GA loop: the same update in the GA types, one vec3d E and one bivec3d B per node,
//   B -= s sum_i wdg(e_i, D+_i E), E -= s' sum_i gr1(e_i D-_i B), the generic products.
//
//   library, Yee: maxwell_step(E, B, dt, c, 2, 2) on staggered_field
//   (ga_usr_maxwell.hpp).
//
// The collocated scheme, central order 4 and RK4 -- more work per step, and more
// accuracy:
//
//   library, collocated: maxwell_step(E, B, dt, c, 4, work), E and B at every node, the
//   workspace kept between steps; and once more without it, allocating per step.
//
//   classical, collocated: the same scheme in its best classical form -- E and B together
//   per node (six doubles), only the 12 derivatives the two curls take, the order-4
//   stencil written out (the library's weights as constants, the neighbours by wrapped
//   indices), each RK4 stage one pass that writes the sum of the rates and the next
//   stage's input, the work arrays allocated once.
//
// The Yee kernels compute the same thing, and so do the collocated ones; the bench
// checks both first. The costs per node and step do not compare schemes of different
// accuracy, so the bench also states the cost at EQUAL accuracy: from each scheme's
// dispersion relation (the closed forms the tests pin), the points per wavelength it
// needs for a phase error of 1e-3 per period, and from them the cost of one cubic
// wavelength over one period.

#include "ga/ga_ega.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#if defined(_MSC_VER)
#define BENCH_NOINLINE __declspec(noinline)
#else
#define BENCH_NOINLINE [[gnu::noinline]]
#endif

using namespace hd::ga;
using namespace hd::ga::ega;

namespace {

// read through a volatile, so no kernel is specialized for its call site's constants
template <typename T> T opaque(T v)
{
    volatile T x = v;
    return x;
}

struct soa {
    std::vector<double> ex, ey, ez, b23, b31, b12;
    explicit soa(std::size_t n) : ex(n), ey(n), ez(n), b23(n), b31(n), b12(n) {}
};

// the classical symmetric leapfrog, periodic, order 2; E_x of entry (i, j, k) sits at
// (i + 1/2, j, k), B_23 at (i, j + 1/2, k + 1/2), and so on (the staggered_field layout)
BENCH_NOINLINE void classical_step(soa& f, std::size_t N, double h, double dt, double c)
{
    auto at = [N](std::size_t i, std::size_t j, std::size_t k) {
        return i + N * (j + N * k);
    };
    auto kick = [&](double s) {
        double const w = s / h;
        for (std::size_t k = 0; k < N; ++k) {
            std::size_t const kp = (k + 1 == N) ? 0 : k + 1;
            for (std::size_t j = 0; j < N; ++j) {
                std::size_t const jp = (j + 1 == N) ? 0 : j + 1;
                for (std::size_t i = 0; i < N; ++i) {
                    std::size_t const ip = (i + 1 == N) ? 0 : i + 1;
                    std::size_t const n = at(i, j, k);
                    f.b23[n] -= w * ((f.ez[at(i, jp, k)] - f.ez[n]) -
                                     (f.ey[at(i, j, kp)] - f.ey[n]));
                    f.b31[n] -= w * ((f.ex[at(i, j, kp)] - f.ex[n]) -
                                     (f.ez[at(ip, j, k)] - f.ez[n]));
                    f.b12[n] -= w * ((f.ey[at(ip, j, k)] - f.ey[n]) -
                                     (f.ex[at(i, jp, k)] - f.ex[n]));
                }
            }
        }
    };
    kick(0.5 * dt);
    double const w = c * c * dt / h;
    for (std::size_t k = 0; k < N; ++k) {
        std::size_t const km = (k == 0) ? N - 1 : k - 1;
        for (std::size_t j = 0; j < N; ++j) {
            std::size_t const jm = (j == 0) ? N - 1 : j - 1;
            for (std::size_t i = 0; i < N; ++i) {
                std::size_t const im = (i == 0) ? N - 1 : i - 1;
                std::size_t const n = at(i, j, k);
                f.ex[n] -= w * ((f.b31[n] - f.b31[at(i, j, km)]) -
                                (f.b12[n] - f.b12[at(i, jm, k)]));
                f.ey[n] -= w * ((f.b12[n] - f.b12[at(im, j, k)]) -
                                (f.b23[n] - f.b23[at(i, j, km)]));
                f.ez[n] -= w * ((f.b23[n] - f.b23[at(i, jm, k)]) -
                                (f.b31[n] - f.b31[at(im, j, k)]));
            }
        }
    }
    kick(0.5 * dt);
}

// the null control: classical_step written again
BENCH_NOINLINE void classical_step_again(soa& f, std::size_t N, double h, double dt,
                                         double c)
{
    auto at = [N](std::size_t i, std::size_t j, std::size_t k) {
        return i + N * (j + N * k);
    };
    auto kick = [&](double s) {
        double const w = s / h;
        for (std::size_t k = 0; k < N; ++k) {
            std::size_t const kp = (k + 1 == N) ? 0 : k + 1;
            for (std::size_t j = 0; j < N; ++j) {
                std::size_t const jp = (j + 1 == N) ? 0 : j + 1;
                for (std::size_t i = 0; i < N; ++i) {
                    std::size_t const ip = (i + 1 == N) ? 0 : i + 1;
                    std::size_t const n = at(i, j, k);
                    f.b23[n] -= w * ((f.ez[at(i, jp, k)] - f.ez[n]) -
                                     (f.ey[at(i, j, kp)] - f.ey[n]));
                    f.b31[n] -= w * ((f.ex[at(i, j, kp)] - f.ex[n]) -
                                     (f.ez[at(ip, j, k)] - f.ez[n]));
                    f.b12[n] -= w * ((f.ey[at(ip, j, k)] - f.ey[n]) -
                                     (f.ex[at(i, jp, k)] - f.ex[n]));
                }
            }
        }
    };
    kick(0.5 * dt);
    double const w = c * c * dt / h;
    for (std::size_t k = 0; k < N; ++k) {
        std::size_t const km = (k == 0) ? N - 1 : k - 1;
        for (std::size_t j = 0; j < N; ++j) {
            std::size_t const jm = (j == 0) ? N - 1 : j - 1;
            for (std::size_t i = 0; i < N; ++i) {
                std::size_t const im = (i == 0) ? N - 1 : i - 1;
                std::size_t const n = at(i, j, k);
                f.ex[n] -= w * ((f.b31[n] - f.b31[at(i, j, km)]) -
                                (f.b12[n] - f.b12[at(i, jm, k)]));
                f.ey[n] -= w * ((f.b12[n] - f.b12[at(im, j, k)]) -
                                (f.b23[n] - f.b23[at(i, j, km)]));
                f.ez[n] -= w * ((f.b23[n] - f.b23[at(i, jm, k)]) -
                                (f.b31[n] - f.b31[at(im, j, k)]));
            }
        }
    }
    kick(0.5 * dt);
}

// the same update in the GA types: the exterior derivative of the edge field E onto the
// faces, the lower grade of e_i * D_i B back onto the edges
BENCH_NOINLINE void ga_loop_step(std::vector<vec3d>& E, std::vector<bivec3d>& B,
                                 std::size_t N, double h, double dt, double c)
{
    auto at = [N](std::size_t i, std::size_t j, std::size_t k) {
        return i + N * (j + N * k);
    };
    value_t const inv_h = value_t(1.0 / h);
    auto kick = [&](value_t s) {
        for (std::size_t k = 0; k < N; ++k) {
            std::size_t const kp = (k + 1 == N) ? 0 : k + 1;
            for (std::size_t j = 0; j < N; ++j) {
                std::size_t const jp = (j + 1 == N) ? 0 : j + 1;
                for (std::size_t i = 0; i < N; ++i) {
                    std::size_t const ip = (i + 1 == N) ? 0 : i + 1;
                    std::size_t const n = at(i, j, k);
                    vec3d const dx = inv_h * (E[at(ip, j, k)] - E[n]);
                    vec3d const dy = inv_h * (E[at(i, jp, k)] - E[n]);
                    vec3d const dz = inv_h * (E[at(i, j, kp)] - E[n]);
                    B[n] = B[n] - s * (wdg(e1_3d, dx) + wdg(e2_3d, dy) + wdg(e3_3d, dz));
                }
            }
        }
    };
    kick(value_t(0.5 * dt));
    value_t const s = value_t(c * c * dt);
    for (std::size_t k = 0; k < N; ++k) {
        std::size_t const km = (k == 0) ? N - 1 : k - 1;
        for (std::size_t j = 0; j < N; ++j) {
            std::size_t const jm = (j == 0) ? N - 1 : j - 1;
            for (std::size_t i = 0; i < N; ++i) {
                std::size_t const im = (i == 0) ? N - 1 : i - 1;
                std::size_t const n = at(i, j, k);
                bivec3d const dx = inv_h * (B[n] - B[at(im, j, k)]);
                bivec3d const dy = inv_h * (B[n] - B[at(i, jm, k)]);
                bivec3d const dz = inv_h * (B[n] - B[at(i, j, km)]);
                E[n] = E[n] - s * (gr1(e1_3d * dx) + gr1(e2_3d * dy) + gr1(e3_3d * dz));
            }
        }
    }
    kick(value_t(0.5 * dt));
}

BENCH_NOINLINE void library_yee_step(staggered_field<vec3d, 3>& E,
                                     staggered_field<bivec3d, 3>& B, double dt, double c)
{
    maxwell_step(E, B, value_t(dt), value_t(c), 2, 2);
}

BENCH_NOINLINE void library_col_step(grid_field<vec3d, 3>& E, grid_field<bivec3d, 3>& B,
                                     maxwell_workspace3d& work, double dt, double c)
{
    maxwell_step(E, B, value_t(dt), value_t(c), 4, work);
}

BENCH_NOINLINE void library_col_step_alloc(grid_field<vec3d, 3>& E,
                                           grid_field<bivec3d, 3>& B, double dt, double c)
{
    maxwell_step(E, B, value_t(dt), value_t(c), 4);
}

// the collocated scheme by hand: E and B together per node
struct six {
    double ex, ey, ez, b23, b31, b12;
};

struct col_work {
    std::size_t N;
    double w[4];                // the order-4 weights at -2, -1, 1, 2, 1/h included
    std::vector<six> k, y1, y2; // the rate sum and the two stage inputs
    col_work(std::size_t n, double h) : N(n), k(n * n * n), y1(n * n * n), y2(n * n * n)
    {
        // the library's weights, the middle one (exactly zero) left out
        fd_scheme const sc = central_scheme(1, 4);
        w[0] = (1.0 / h) * sc.weights[0], w[1] = (1.0 / h) * sc.weights[1];
        w[2] = (1.0 / h) * sc.weights[3], w[3] = (1.0 / h) * sc.weights[4];
    }
};

// one RK4 stage, the order-4 stencil written out: the rates from src (d_t E = -c^2
// (curl b) in components, d_t B = -curl E as the bivector), then by Stage the sum of the
// rates, the next input, or the field; the neighbours by wrapped indices, the weights in
// registers
template <int Stage>
BENCH_NOINLINE void classical_col_stage(std::vector<six> const& src, std::vector<six>& f,
                                        col_work& cw, double dt, double c)
{
    std::size_t const N = cw.N;
    double const w0 = cw.w[0], w1 = cw.w[1], w2 = cw.w[2], w3 = cw.w[3];
    double const se = -c * c, sb = -1.0;
    double const half = 0.5 * dt, sixth = dt / 6.0;
    double const ae = (Stage == 3 ? dt : (Stage == 4 ? sixth : half)) * se;
    double const ab = (Stage == 3 ? dt : (Stage == 4 ? sixth : half)) * sb;
    six* k = cw.k.data();
    six* y = (Stage == 2) ? cw.y2.data() : cw.y1.data();
    six* x = f.data();
    six const* in = src.data();
    auto wrap = [N](std::size_t i, std::ptrdiff_t d) {
        return std::size_t((std::ptrdiff_t(i) + d + std::ptrdiff_t(N)) %
                           std::ptrdiff_t(N));
    };
    std::size_t const NN = N * N;
    for (std::size_t kz = 0; kz < N; ++kz) {
        std::size_t const z0 = wrap(kz, -2) * NN, z1 = wrap(kz, -1) * NN,
                          z2 = wrap(kz, 1) * NN, z3 = wrap(kz, 2) * NN, zc = kz * NN;
        for (std::size_t ky = 0; ky < N; ++ky) {
            std::size_t const y0 = wrap(ky, -2) * N, y1 = wrap(ky, -1) * N,
                              y2 = wrap(ky, 1) * N, y3 = wrap(ky, 2) * N, yc = ky * N;
            for (std::size_t kx = 0; kx < N; ++kx) {
                std::size_t const x0 = (kx >= 2) ? kx - 2 : kx + N - 2;
                std::size_t const x1 = (kx >= 1) ? kx - 1 : N - 1;
                std::size_t const x2 = (kx + 1 < N) ? kx + 1 : kx + 1 - N;
                std::size_t const x3 = (kx + 2 < N) ? kx + 2 : kx + 2 - N;
                std::size_t const nd = kx + yc + zc;
                six const& a0 = in[x0 + yc + zc];
                six const& a1 = in[x1 + yc + zc];
                six const& a2 = in[x2 + yc + zc];
                six const& a3 = in[x3 + yc + zc];
                six const& b0 = in[kx + y0 + zc];
                six const& b1 = in[kx + y1 + zc];
                six const& b2 = in[kx + y2 + zc];
                six const& b3 = in[kx + y3 + zc];
                six const& c0 = in[kx + yc + z0];
                six const& c1 = in[kx + yc + z1];
                six const& c2 = in[kx + yc + z2];
                six const& c3 = in[kx + yc + z3];
                auto d = [&](double v0, double v1, double v2, double v3) {
                    double s = 0.0;
                    s += w0 * v0, s += w1 * v1, s += w2 * v2, s += w3 * v3;
                    return s;
                };
                double const xb12 = d(a0.b12, a1.b12, a2.b12, a3.b12);
                double const xb31 = d(a0.b31, a1.b31, a2.b31, a3.b31);
                double const xez = d(a0.ez, a1.ez, a2.ez, a3.ez);
                double const xey = d(a0.ey, a1.ey, a2.ey, a3.ey);
                double const yb12 = d(b0.b12, b1.b12, b2.b12, b3.b12);
                double const yb23 = d(b0.b23, b1.b23, b2.b23, b3.b23);
                double const yez = d(b0.ez, b1.ez, b2.ez, b3.ez);
                double const yex = d(b0.ex, b1.ex, b2.ex, b3.ex);
                double const zb31 = d(c0.b31, c1.b31, c2.b31, c3.b31);
                double const zb23 = d(c0.b23, c1.b23, c2.b23, c3.b23);
                double const zey = d(c0.ey, c1.ey, c2.ey, c3.ey);
                double const zex = d(c0.ex, c1.ex, c2.ex, c3.ex);
                double const g[6] = {zb31 - yb12, xb12 - zb23, yb23 - xb31,
                                     yez - zey,   zex - xez,   xey - yex};
                double* kk = &k[nd].ex;
                double* xx = &x[nd].ex;
                double* yy = &y[nd].ex;
                for (int i = 0; i < 6; ++i) {
                    double const a = (i < 3) ? ae : ab;
                    if constexpr (Stage == 1) {
                        kk[i] = g[i];
                        yy[i] = xx[i] + a * g[i];
                    }
                    else if constexpr (Stage == 2 || Stage == 3) {
                        kk[i] = kk[i] + 2.0 * g[i];
                        yy[i] = xx[i] + a * g[i];
                    }
                    else {
                        xx[i] = xx[i] + a * (kk[i] + g[i]);
                    }
                }
            }
        }
    }
}

BENCH_NOINLINE void classical_col_step(std::vector<six>& f, col_work& cw, double dt,
                                       double c)
{
    classical_col_stage<1>(f, f, cw, dt, c);
    classical_col_stage<2>(cw.y1, f, cw, dt, c);
    classical_col_stage<3>(cw.y2, f, cw, dt, c);
    classical_col_stage<4>(cw.y1, f, cw, dt, c);
}

// a portable generator for the initial field
struct lcg {
    std::uint64_t s;
    double operator()()
    {
        s = s * 6364136223846793005u + 1442695040888963407u;
        return double(s >> 11) * 0x1.0p-53 * 2.0 - 1.0;
    }
};

template <typename F>
double ns_per_node_step(F&& step, std::size_t nodes, int steps, int reps)
{
    std::vector<double> t;
    for (int r = 0; r < reps; ++r) {
        auto const t0 = std::chrono::steady_clock::now();
        for (int s = 0; s < steps; ++s)
            step();
        auto const t1 = std::chrono::steady_clock::now();
        t.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count() /
                    (double(nodes) * double(steps)));
    }
    std::sort(t.begin(), t.end());
    return t[t.size() / 2]; // the median
}

// ---- the dispersion relations, as the tests pin them (a wave along an axis) -----------

using cplx = std::complex<double>;

// a first-derivative scheme's modified wavenumber, times h
double modified_kh(fd_scheme const& sc, double kh)
{
    double s = 0.0;
    for (std::size_t j = 0; j < sc.nodes.size(); ++j)
        s += sc.weights[j] * std::sin(kh * sc.nodes[j]);
    return s;
}

// the relative frequency error |w_num - w| / w at p points per wavelength, Courant nu
double rk4_frequency_error(double p, double nu)
{
    double const kh = 2.0 * pi / p;
    cplx const z{0.0, -nu * modified_kh(central_scheme(1, 4), kh)};
    cplx const R = 1.0 + z + z * z / 2.0 + z * z * z / 6.0 + z * z * z * z / 24.0;
    return std::abs(-std::arg(R) / nu - kh) / kh; // w dt = nu kh at c dt = nu h
}

double leapfrog_frequency_error(double p, double nu, int order, int time_order)
{
    double const kh = 2.0 * pi / p;
    double const K = modified_kh(staggered_scheme(1, order), kh); // times h
    double const cr = std::cbrt(2.0), w1 = 1.0 / (2.0 - cr), w0 = -cr * w1;
    auto step = [&](cplx& e, cplx& b) {
        auto leap = [&](double tau) { // tau in units of h / c
            cplx const iK{0.0, K};
            b -= 0.5 * tau * iK * e;
            e -= tau * iK * b;
            b -= 0.5 * tau * iK * e;
        };
        if (time_order == 2) {
            leap(nu);
        }
        else {
            leap(w1 * nu);
            leap(w0 * nu);
            leap(w1 * nu);
        }
    };
    cplx a = 1.0, bb = 0.0, cc = 0.0, d = 1.0;
    step(a, cc);
    step(bb, d);
    cplx const tr = a + d, det = a * d - bb * cc;
    cplx const lambda = 0.5 * tr + std::sqrt(0.25 * tr * tr - det);
    return std::abs(std::abs(std::arg(lambda)) / nu - kh) / kh;
}

// the points per wavelength at which a scheme's phase error per period reaches tol
template <typename E> double points_for(E&& rel_error, double tol)
{
    double lo = 2.5, hi = 4096.0; // the phase error per period is 2 pi rel_error
    for (int it = 0; it < 200; ++it) {
        double const mid = std::sqrt(lo * hi);
        if (2.0 * pi * rel_error(mid) > tol) lo = mid;
        else hi = mid;
    }
    return hi;
}

// the whole bench at one grid size: the kernels' agreement after three steps (each one's
// largest difference from its reference), then the cost of each per node and step
struct result {
    double d_again, d_ga, d_lib, d_col, d_alloc;
    double t_cl, t_null, t_ga, t_lib, t_ccl, t_col, t_alloc;
};

result measure(std::size_t N, int steps, int reps)
{
    double const c = opaque(1.0), h = opaque(1.0 / double(N)), dt = opaque(0.5 * h);
    std::size_t const nodes = N * N * N;
    result r{};

    // the initial field: random values at every component's position
    lcg rng{0x5eed2026u};
    soa ref(nodes);
    std::vector<vec3d> Eg(nodes);
    std::vector<bivec3d> Bg(nodes);
    staggered_field<vec3d, 3> El({N, N, N}, {value_t(h), value_t(h), value_t(h)});
    staggered_field<bivec3d, 3> Bl = grid_like<bivec3d>(El);
    grid_field<vec3d, 3> Ec({N, N, N}, {value_t(h), value_t(h), value_t(h)});
    grid_field<bivec3d, 3> Bc = grid_like<bivec3d>(Ec);
    std::vector<six> c6(nodes);
    for (std::size_t n = 0; n < nodes; ++n) {
        double const v[6] = {rng(), rng(), rng(), rng(), rng(), rng()};
        ref.ex[n] = v[0], ref.ey[n] = v[1], ref.ez[n] = v[2];
        ref.b23[n] = v[3], ref.b31[n] = v[4], ref.b12[n] = v[5];
        Eg[n] = vec3d{value_t(v[0]), value_t(v[1]), value_t(v[2])};
        Bg[n] = bivec3d{value_t(v[3]), value_t(v[4]), value_t(v[5])};
        El.values()[n] = Eg[n];
        Bl.values()[n] = Bg[n];
        Ec.values()[n] = Eg[n];
        Bc.values()[n] = Bg[n];
        c6[n] = six{v[0], v[1], v[2], v[3], v[4], v[5]};
    }
    soa again = ref;
    grid_field<vec3d, 3> Ea = Ec;
    grid_field<bivec3d, 3> Ba = Bc;
    maxwell_workspace3d work;
    col_work cw(N, h);

    // ---- 1. the Yee kernels compute the same thing, and so do the collocated ones ----
    for (int s = 0; s < 3; ++s) {
        classical_step(ref, N, h, dt, c);
        classical_step_again(again, N, h, dt, c);
        ga_loop_step(Eg, Bg, N, h, dt, c);
        library_yee_step(El, Bl, dt, c);
        library_col_step(Ec, Bc, work, dt, c);
        library_col_step_alloc(Ea, Ba, dt, c);
        classical_col_step(c6, cw, dt, c);
    }
    for (std::size_t n = 0; n < nodes; ++n) {
        double const y[6] = {ref.ex[n],  ref.ey[n],  ref.ez[n],
                             ref.b23[n], ref.b31[n], ref.b12[n]};
        double const a[6] = {again.ex[n],  again.ey[n],  again.ez[n],
                             again.b23[n], again.b31[n], again.b12[n]};
        double const g[6] = {Eg[n].x, Eg[n].y, Eg[n].z, Bg[n].x, Bg[n].y, Bg[n].z};
        vec3d const le = El.values()[n];
        bivec3d const lb = Bl.values()[n];
        double const l[6] = {le.x, le.y, le.z, lb.x, lb.y, lb.z};
        vec3d const& e = Ec.values()[n];
        bivec3d const& b = Bc.values()[n];
        double const col[6] = {e.x, e.y, e.z, b.x, b.y, b.z};
        double const cl[6] = {c6[n].ex,  c6[n].ey,  c6[n].ez,
                              c6[n].b23, c6[n].b31, c6[n].b12};
        double const al[6] = {Ea.values()[n].x, Ea.values()[n].y, Ea.values()[n].z,
                              Ba.values()[n].x, Ba.values()[n].y, Ba.values()[n].z};
        for (int m = 0; m < 6; ++m) {
            r.d_again = std::max(r.d_again, std::abs(a[m] - y[m]));
            r.d_ga = std::max(r.d_ga, std::abs(g[m] - y[m]));
            r.d_lib = std::max(r.d_lib, std::abs(l[m] - y[m]));
            r.d_col = std::max(r.d_col, std::abs(col[m] - cl[m]));
            r.d_alloc = std::max(r.d_alloc, std::abs(al[m] - col[m]));
        }
    }

    // ---- 2. the cost per node and step -----------------------------------------------
    int const col_steps = std::max(1, steps / 5);
    r.t_cl =
        ns_per_node_step([&] { classical_step(ref, N, h, dt, c); }, nodes, steps, reps);
    r.t_null = ns_per_node_step([&] { classical_step_again(again, N, h, dt, c); }, nodes,
                                steps, reps);
    r.t_ga =
        ns_per_node_step([&] { ga_loop_step(Eg, Bg, N, h, dt, c); }, nodes, steps, reps);
    r.t_lib =
        ns_per_node_step([&] { library_yee_step(El, Bl, dt, c); }, nodes, steps, reps);
    r.t_ccl = ns_per_node_step([&] { classical_col_step(c6, cw, dt, c); }, nodes,
                               col_steps, reps);
    r.t_col = ns_per_node_step([&] { library_col_step(Ec, Bc, work, dt, c); }, nodes,
                               col_steps, reps);
    r.t_alloc = ns_per_node_step([&] { library_col_step_alloc(Ea, Ba, dt, c); }, nodes,
                                 col_steps, reps);
    return r;
}

} // namespace

// ga_bench_maxwell_grid [N [steps]]   one grid size (64 by default), every table
// ga_bench_maxwell_grid --scan [steps] the costs over grid sizes, one line each
int main(int argc, char** argv)
{
    int const reps = 7;
    if (argc > 1 && std::string(argv[1]) == "--scan") {
        int const steps = (argc > 2) ? std::atoi(argv[2]) : 10;
        // sizes with and without a plane stride that is a multiple of 16 KiB (the L1
        // ways): on those, arrays of separate fields fall into the same cache sets
        std::printf("Maxwell on N^3 periodic grids, %d steps x %d repetitions (median), "
                    "ns per node and step\n",
                    steps, reps);
        std::printf("%5s | %9s %9s %9s %6s | %9s %9s %6s | %s\n", "N", "Yee cl.",
                    "GA loop", "library", "x cl.", "coll. cl.", "library", "x cl.",
                    "agree (Yee, coll.)");
        for (std::size_t N : {24, 48, 60, 63, 64, 72, 96, 128}) {
            result const r = measure(N, steps, reps);
            std::printf(
                "%5zu | %9.2f %9.2f %9.2f %6.2f | %9.2f %9.2f %6.2f | %.1e %.1e\n", N,
                r.t_cl, r.t_ga, r.t_lib, r.t_lib / r.t_cl, r.t_ccl, r.t_col,
                r.t_col / r.t_ccl, std::max(r.d_ga, r.d_lib), r.d_col);
        }
        return 0;
    }
    std::size_t const N = (argc > 1) ? std::size_t(std::atoi(argv[1])) : 64;
    int const steps = (argc > 2) ? std::atoi(argv[2]) : 10;
    result const r = measure(N, steps, reps);
    std::printf("Maxwell on a %zu^3 periodic grid, %d steps x %d repetitions (median)\n",
                N, steps, reps);
    std::printf("the Yee kernels agree after 3 steps: null control %.1e, GA loop %.1e, "
                "library %.1e\n",
                r.d_again, r.d_ga, r.d_lib);
    std::printf("the collocated kernels agree after 3 steps: library against classical "
                "%.1e, without the workspace against with it %.1e\n\n",
                r.d_col, r.d_alloc);
    std::printf("  %-50s %10s %9s\n", "kernel", "ns/node", "x classical");
    std::printf("  %-50s %10.2f %9.2f\n", "classical Yee (arrays of doubles)", r.t_cl,
                1.0);
    std::printf("  %-50s %10.2f %9.2f\n", "null control (the same code again)", r.t_null,
                r.t_null / r.t_cl);
    std::printf("  %-50s %10.2f %9.2f\n", "GA loop (vec3d / bivec3d, generic products)",
                r.t_ga, r.t_ga / r.t_cl);
    std::printf("  %-50s %10.2f %9.2f\n", "library maxwell_step, staggered (Yee)",
                r.t_lib, r.t_lib / r.t_cl);
    std::printf("  %-50s %10.2f %9.2f\n", "classical collocated (order 4, RK4)", r.t_ccl,
                r.t_ccl / r.t_cl);
    std::printf("  %-50s %10.2f %9.2f\n", "library maxwell_step, collocated (workspace)",
                r.t_col, r.t_col / r.t_cl);
    std::printf("  %-50s %10.2f %9.2f\n\n",
                "library maxwell_step, collocated (no workspace)", r.t_alloc,
                r.t_alloc / r.t_cl);

    // ---- 3. the cost at equal accuracy: one cubic wavelength over one period -------
    // 0.35: below every scheme's 3D stability limit (staggered order 4 + Yoshida's 0.389
    // the lowest, maxwell_max_dt), so all four could run at it
    double const nu = 0.35;
    double const tol = 1.0e-3;
    double const p_yee =
        points_for([&](double p) { return leapfrog_frequency_error(p, nu, 2, 2); }, tol);
    double const p_col =
        points_for([&](double p) { return rk4_frequency_error(p, nu); }, tol);
    double const p_yos =
        points_for([&](double p) { return leapfrog_frequency_error(p, nu, 4, 4); }, tol);
    auto cell = [nu](double p, double t) { return t * p * p * p * (p / nu); }; // ns
    std::printf(
        "at a phase error of %.0e per period (Courant %.2f): points per wavelength and "
        "the cost of one cubic wavelength over one period\n",
        tol, nu);
    std::printf("  %-44s %8.1f  %12.0f ns\n", "classical Yee", p_yee,
                cell(p_yee, r.t_cl));
    std::printf("  %-44s %8.1f  %12.0f ns\n", "library, Yee", p_yee,
                cell(p_yee, r.t_lib));
    std::printf("  %-44s %8.1f  %12.0f ns\n", "classical, collocated order 4 + RK4",
                p_col, cell(p_col, r.t_ccl));
    std::printf("  %-44s %8.1f  %12.0f ns\n", "library, collocated order 4 + RK4", p_col,
                cell(p_col, r.t_col));
    std::printf("  %-44s %8.1f  %12s\n", "staggered order 4 + Yoshida (points only)",
                p_yos, "-");
    return 0;
}
