// Benchmark: Maxwell's equations on a 3D grid -- the cost of the GA forms against
// hand-written classical code of the same schemes.
//
// Standalone utility (ga + fmt, no doctest), built on demand: the `ga_bench_maxwell_grid`
// target, -O3/NDEBUG regardless of CMAKE_BUILD_TYPE. Six kernels advance the same field
// on a periodic N^3 grid:
//
//   classical Yee: six arrays of doubles, the symmetric leapfrog (half kick, drift, half
//   kick), the derivatives written out per component.
//
//   null control: the same code again, in a function of its own -- the noise.
//
//   GA loop: the same update in the GA types, one vec3d E and one bivec3d B per node,
//   B -= s sum_i wdg(e_i, D+_i E), E -= s' sum_i gr1(e_i D-_i B).
//
//   library, Yee: maxwell_step(E, B, dt, c, 2, 2) on staggered_field
//   (ga_usr_maxwell.hpp).
//
//   library, collocated: maxwell_step(f, dt, c, 4), f = E/c + B at every node, central
//   order 4, RK4 -- a different scheme, more work per step and more accuracy.
//
//   classical, collocated: the same scheme by hand, six arrays of doubles, the library's
//   order-4 weights, RK4 -- the collocated GA form's own reference.
//
// The four Yee kernels compute the same thing, and so do the two collocated ones; the
// bench checks both first. The costs per node and step do not compare schemes of
// different accuracy, so the bench also states the cost at EQUAL accuracy: from each
// scheme's dispersion relation (the closed forms the tests pin), the points per
// wavelength it needs for a phase error of 1e-3 per period, and from them the cost of one
// cubic wavelength over one period.

#include "ga/ga_ega.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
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

BENCH_NOINLINE void library_ga_step(grid_field<mvec3d, 3>& f, double dt, double c)
{
    maxwell_step(f, value_t(dt), value_t(c), 4);
}

// the collocated scheme by hand: E/c and B at every node, d_t f = -c <nabla f>_{1,2} with
// the central order-4 first derivative (the library's weights, in its order) and RK4. The
// work arrays are allocated once, each sample addressed as node + offset.
struct col_state {
    std::vector<double> ex, ey, ez, b23, b31, b12; // ex = E_x / c, and so on
    explicit col_state(std::size_t n) : ex(n), ey(n), ez(n), b23(n), b31(n), b12(n) {}
};

struct col_work {
    std::size_t N, m;
    std::vector<double> w;                  // the weights, 1/h included
    std::vector<std::ptrdiff_t> ox, oy, oz; // per position along an axis: m offsets
    col_state k1, k2, k3, k4, y;
    col_work(std::size_t n, double h) :
        N(n), m(0), k1(n * n * n), k2(n * n * n), k3(n * n * n), k4(n * n * n),
        y(n * n * n)
    {
        // the weights the library takes, in its order: every one not exactly zero (the
        // central weight of the order-4 scheme is -1.2e-16, a rounding residue, and
        // counts)
        fd_scheme const sc = central_scheme(1, 4);
        std::vector<std::ptrdiff_t> o;
        for (std::size_t q = 0; q < sc.nodes.size(); ++q) {
            if (sc.weights[q] == 0.0) continue;
            w.push_back((1.0 / h) * sc.weights[q]);
            o.push_back(std::ptrdiff_t(sc.nodes[q]));
        }
        m = w.size();
        std::ptrdiff_t const nn = std::ptrdiff_t(n);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t q = 0; q < m; ++q) {
                std::ptrdiff_t const j = ((std::ptrdiff_t(i) + o[q]) % nn + nn) % nn;
                std::ptrdiff_t const d = j - std::ptrdiff_t(i);
                ox.push_back(d);
                oy.push_back(d * nn);
                oz.push_back(d * nn * nn);
            }
        }
    }
};

BENCH_NOINLINE void classical_collocated_rhs(col_state const& f, col_state& k,
                                             col_work const& cw, double c)
{
    std::size_t const N = cw.N, m = cw.m;
    double const* w = cw.w.data();
    for (std::size_t kz = 0; kz < N; ++kz) {
        std::ptrdiff_t const* oz = cw.oz.data() + kz * m;
        for (std::size_t ky = 0; ky < N; ++ky) {
            std::ptrdiff_t const* oy = cw.oy.data() + ky * m;
            for (std::size_t kx = 0; kx < N; ++kx) {
                std::ptrdiff_t const* ox = cw.ox.data() + kx * m;
                std::ptrdiff_t const nd = std::ptrdiff_t(kx + N * (ky + N * kz));
                auto d = [&](std::vector<double> const& a, std::ptrdiff_t const* off) {
                    double acc = 0.0;
                    for (std::size_t q = 0; q < m; ++q)
                        acc = acc + w[q] * a[std::size_t(nd + off[q])];
                    return acc;
                };
                // Ampere: the vector part, nabla . B; Faraday: the bivector part, nabla ^
                // E
                std::size_t const n = std::size_t(nd);
                k.ex[n] = -c * (d(f.b31, oz) - d(f.b12, oy));
                k.ey[n] = -c * (d(f.b12, ox) - d(f.b23, oz));
                k.ez[n] = -c * (d(f.b23, oy) - d(f.b31, ox));
                k.b23[n] = -c * (d(f.ez, oy) - d(f.ey, oz));
                k.b31[n] = -c * (d(f.ex, oz) - d(f.ez, ox));
                k.b12[n] = -c * (d(f.ey, ox) - d(f.ex, oy));
            }
        }
    }
}

BENCH_NOINLINE void classical_collocated_step(col_state& f, col_work& cw, double dt,
                                              double c)
{
    std::size_t const nodes = f.ex.size();
    auto stage = [&](col_state const& k, double s) {
        auto one = [&](std::vector<double>& out, std::vector<double> const& a,
                       std::vector<double> const& b) {
            for (std::size_t i = 0; i < nodes; ++i)
                out[i] = a[i] + s * b[i];
        };
        one(cw.y.ex, f.ex, k.ex), one(cw.y.ey, f.ey, k.ey), one(cw.y.ez, f.ez, k.ez);
        one(cw.y.b23, f.b23, k.b23), one(cw.y.b31, f.b31, k.b31),
            one(cw.y.b12, f.b12, k.b12);
    };
    classical_collocated_rhs(f, cw.k1, cw, c);
    stage(cw.k1, 0.5 * dt);
    classical_collocated_rhs(cw.y, cw.k2, cw, c);
    stage(cw.k2, 0.5 * dt);
    classical_collocated_rhs(cw.y, cw.k3, cw, c);
    stage(cw.k3, dt);
    classical_collocated_rhs(cw.y, cw.k4, cw, c);
    double const w = dt / 6.0;
    auto fin = [&](std::vector<double>& a, std::vector<double> const& p1,
                   std::vector<double> const& p2, std::vector<double> const& p3,
                   std::vector<double> const& p4) {
        for (std::size_t i = 0; i < nodes; ++i)
            a[i] = a[i] + w * (p1[i] + 2.0 * p2[i] + 2.0 * p3[i] + p4[i]);
    };
    fin(f.ex, cw.k1.ex, cw.k2.ex, cw.k3.ex, cw.k4.ex);
    fin(f.ey, cw.k1.ey, cw.k2.ey, cw.k3.ey, cw.k4.ey);
    fin(f.ez, cw.k1.ez, cw.k2.ez, cw.k3.ez, cw.k4.ez);
    fin(f.b23, cw.k1.b23, cw.k2.b23, cw.k3.b23, cw.k4.b23);
    fin(f.b31, cw.k1.b31, cw.k2.b31, cw.k3.b31, cw.k4.b31);
    fin(f.b12, cw.k1.b12, cw.k2.b12, cw.k3.b12, cw.k4.b12);
}

// the same scheme with the six components together per node (48 bytes) and only the 12
// derivatives the curl and the divergence take -- the minimal classical form
struct six {
    double ex, ey, ez, b23, b31, b12;
};

BENCH_NOINLINE void classical_collocated6_rhs(std::vector<six> const& f,
                                              std::vector<six>& k, col_work const& cw,
                                              double c)
{
    std::size_t const N = cw.N, m = cw.m;
    double const* w = cw.w.data();
    for (std::size_t kz = 0; kz < N; ++kz) {
        std::ptrdiff_t const* oz = cw.oz.data() + kz * m;
        for (std::size_t ky = 0; ky < N; ++ky) {
            std::ptrdiff_t const* oy = cw.oy.data() + ky * m;
            for (std::size_t kx = 0; kx < N; ++kx) {
                std::ptrdiff_t const* ox = cw.ox.data() + kx * m;
                std::ptrdiff_t const nd = std::ptrdiff_t(kx + N * (ky + N * kz));
                double xb12 = 0.0, xb31 = 0.0, xez = 0.0, xey = 0.0;
                for (std::size_t q = 0; q < m; ++q) {
                    six const& v = f[std::size_t(nd + ox[q])];
                    xb12 = xb12 + w[q] * v.b12, xb31 = xb31 + w[q] * v.b31;
                    xez = xez + w[q] * v.ez, xey = xey + w[q] * v.ey;
                }
                double yb12 = 0.0, yb23 = 0.0, yez = 0.0, yex = 0.0;
                for (std::size_t q = 0; q < m; ++q) {
                    six const& v = f[std::size_t(nd + oy[q])];
                    yb12 = yb12 + w[q] * v.b12, yb23 = yb23 + w[q] * v.b23;
                    yez = yez + w[q] * v.ez, yex = yex + w[q] * v.ex;
                }
                double zb31 = 0.0, zb23 = 0.0, zey = 0.0, zex = 0.0;
                for (std::size_t q = 0; q < m; ++q) {
                    six const& v = f[std::size_t(nd + oz[q])];
                    zb31 = zb31 + w[q] * v.b31, zb23 = zb23 + w[q] * v.b23;
                    zey = zey + w[q] * v.ey, zex = zex + w[q] * v.ex;
                }
                six& o = k[std::size_t(nd)];
                o.ex = -c * (zb31 - yb12);
                o.ey = -c * (xb12 - zb23);
                o.ez = -c * (yb23 - xb31);
                o.b23 = -c * (yez - zey);
                o.b31 = -c * (zex - xez);
                o.b12 = -c * (xey - yex);
            }
        }
    }
}

struct col6_work {
    std::vector<six> k1, k2, k3, k4, y;
    explicit col6_work(std::size_t n) : k1(n), k2(n), k3(n), k4(n), y(n) {}
};

BENCH_NOINLINE void classical_collocated6_step(std::vector<six>& f, col6_work& ws,
                                               col_work const& cw, double dt, double c)
{
    std::size_t const nodes = f.size();
    auto stage = [&](std::vector<six> const& k, double s) {
        for (std::size_t i = 0; i < nodes; ++i) {
            ws.y[i] = six{f[i].ex + s * k[i].ex,   f[i].ey + s * k[i].ey,
                          f[i].ez + s * k[i].ez,   f[i].b23 + s * k[i].b23,
                          f[i].b31 + s * k[i].b31, f[i].b12 + s * k[i].b12};
        }
    };
    classical_collocated6_rhs(f, ws.k1, cw, c);
    stage(ws.k1, 0.5 * dt);
    classical_collocated6_rhs(ws.y, ws.k2, cw, c);
    stage(ws.k2, 0.5 * dt);
    classical_collocated6_rhs(ws.y, ws.k3, cw, c);
    stage(ws.k3, dt);
    classical_collocated6_rhs(ws.y, ws.k4, cw, c);
    double const w = dt / 6.0;
    for (std::size_t i = 0; i < nodes; ++i) {
        auto fin = [&](double a, double p1, double p2, double p3, double p4) {
            return a + w * (p1 + 2.0 * p2 + 2.0 * p3 + p4);
        };
        six const& a = f[i];
        f[i] = six{fin(a.ex, ws.k1[i].ex, ws.k2[i].ex, ws.k3[i].ex, ws.k4[i].ex),
                   fin(a.ey, ws.k1[i].ey, ws.k2[i].ey, ws.k3[i].ey, ws.k4[i].ey),
                   fin(a.ez, ws.k1[i].ez, ws.k2[i].ez, ws.k3[i].ez, ws.k4[i].ez),
                   fin(a.b23, ws.k1[i].b23, ws.k2[i].b23, ws.k3[i].b23, ws.k4[i].b23),
                   fin(a.b31, ws.k1[i].b31, ws.k2[i].b31, ws.k3[i].b31, ws.k4[i].b31),
                   fin(a.b12, ws.k1[i].b12, ws.k2[i].b12, ws.k3[i].b12, ws.k4[i].b12)};
    }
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

} // namespace

int main(int argc, char** argv)
{
    std::size_t const N = (argc > 1) ? std::size_t(std::atoi(argv[1])) : 64;
    int const steps = (argc > 2) ? std::atoi(argv[2]) : 10;
    int const reps = 7;
    double const c = opaque(1.0), h = opaque(1.0 / double(N)), dt = opaque(0.5 * h);
    std::size_t const nodes = N * N * N;

    // the initial field: random values at every component's position
    lcg rng{0x5eed2026u};
    soa ref(nodes);
    std::vector<vec3d> Eg(nodes);
    std::vector<bivec3d> Bg(nodes);
    staggered_field<vec3d, 3> El({N, N, N}, {value_t(h), value_t(h), value_t(h)});
    staggered_field<bivec3d, 3> Bl = grid_like<bivec3d>(El);
    grid_field<mvec3d, 3> fl({N, N, N}, {value_t(h), value_t(h), value_t(h)});
    for (std::size_t n = 0; n < nodes; ++n) {
        double const v[6] = {rng(), rng(), rng(), rng(), rng(), rng()};
        ref.ex[n] = v[0], ref.ey[n] = v[1], ref.ez[n] = v[2];
        ref.b23[n] = v[3], ref.b31[n] = v[4], ref.b12[n] = v[5];
        Eg[n] = vec3d{value_t(v[0]), value_t(v[1]), value_t(v[2])};
        Bg[n] = bivec3d{value_t(v[3]), value_t(v[4]), value_t(v[5])};
        El.values()[n] = Eg[n];
        Bl.values()[n] = Bg[n];
        fl.values()[n] = mvec3d{Eg[n] * value_t(1.0 / c)} + mvec3d{Bg[n]};
    }
    soa again = ref;
    col_state cc(nodes);
    col_work cw(N, h);
    std::vector<six> c6(nodes);
    col6_work w6(nodes);
    for (std::size_t n = 0; n < nodes; ++n) {
        mvec3d const& m = fl.values()[n];
        cc.ex[n] = m.c1, cc.ey[n] = m.c2, cc.ez[n] = m.c3;
        cc.b23[n] = m.c4, cc.b31[n] = m.c5, cc.b12[n] = m.c6;
        c6[n] = six{m.c1, m.c2, m.c3, m.c4, m.c5, m.c6};
    }

    // ---- 1. the four Yee kernels compute the same thing
    // --------------------------------
    for (int s = 0; s < 3; ++s) {
        classical_step(ref, N, h, dt, c);
        classical_step_again(again, N, h, dt, c);
        ga_loop_step(Eg, Bg, N, h, dt, c);
        library_yee_step(El, Bl, dt, c);
    }
    double d_again = 0.0, d_ga = 0.0, d_lib = 0.0;
    for (std::size_t n = 0; n < nodes; ++n) {
        double const r[6] = {ref.ex[n],  ref.ey[n],  ref.ez[n],
                             ref.b23[n], ref.b31[n], ref.b12[n]};
        double const a[6] = {again.ex[n],  again.ey[n],  again.ez[n],
                             again.b23[n], again.b31[n], again.b12[n]};
        double const g[6] = {Eg[n].x, Eg[n].y, Eg[n].z, Bg[n].x, Bg[n].y, Bg[n].z};
        vec3d const le = El.values()[n];
        bivec3d const lb = Bl.values()[n];
        double const l[6] = {le.x, le.y, le.z, lb.x, lb.y, lb.z};
        for (int m = 0; m < 6; ++m) {
            d_again = std::max(d_again, std::abs(a[m] - r[m]));
            d_ga = std::max(d_ga, std::abs(g[m] - r[m]));
            d_lib = std::max(d_lib, std::abs(l[m] - r[m]));
        }
    }
    std::printf("Maxwell on a %zu^3 periodic grid, %d steps x %d repetitions (median)\n",
                N, steps, reps);
    std::printf("the Yee kernels agree after 3 steps: null control %.1e, GA loop %.1e, "
                "library %.1e\n",
                d_again, d_ga, d_lib);
    for (int s = 0; s < 3; ++s) {
        library_ga_step(fl, dt, c);
        classical_collocated_step(cc, cw, dt, c);
        classical_collocated6_step(c6, w6, cw, dt, c);
    }
    double d_col = 0.0, d_col6 = 0.0;
    for (std::size_t n = 0; n < nodes; ++n) {
        mvec3d const& m = fl.values()[n];
        double const a[6] = {m.c1, m.c2, m.c3, m.c4, m.c5, m.c6};
        double const b[6] = {cc.ex[n],  cc.ey[n],  cc.ez[n],
                             cc.b23[n], cc.b31[n], cc.b12[n]};
        double const e6[6] = {c6[n].ex,  c6[n].ey,  c6[n].ez,
                              c6[n].b23, c6[n].b31, c6[n].b12};
        for (int q = 0; q < 6; ++q) {
            d_col = std::max(d_col, std::abs(a[q] - b[q]));
            d_col6 = std::max(d_col6, std::abs(e6[q] - b[q]));
        }
    }
    std::printf(
        "the collocated kernels agree after 3 steps: library against classical %.1e, the "
        "minimal classical against it %.1e\n\n",
        d_col, d_col6);

    // ---- 2. the cost per node and step
    // -------------------------------------------------
    double const t_cl =
        ns_per_node_step([&] { classical_step(ref, N, h, dt, c); }, nodes, steps, reps);
    double const t_null = ns_per_node_step(
        [&] { classical_step_again(again, N, h, dt, c); }, nodes, steps, reps);
    double const t_ga =
        ns_per_node_step([&] { ga_loop_step(Eg, Bg, N, h, dt, c); }, nodes, steps, reps);
    double const t_lib =
        ns_per_node_step([&] { library_yee_step(El, Bl, dt, c); }, nodes, steps, reps);
    double const t_col = ns_per_node_step([&] { library_ga_step(fl, dt, c); }, nodes,
                                          std::max(1, steps / 5), reps);
    double const t_ccl =
        ns_per_node_step([&] { classical_collocated_step(cc, cw, dt, c); }, nodes,
                         std::max(1, steps / 5), reps);
    double const t_c6 =
        ns_per_node_step([&] { classical_collocated6_step(c6, w6, cw, dt, c); }, nodes,
                         std::max(1, steps / 5), reps);
    std::printf("  %-44s %10s %9s\n", "kernel", "ns/node", "x classical");
    std::printf("  %-44s %10.2f %9.2f\n", "classical Yee (arrays of doubles)", t_cl, 1.0);
    std::printf("  %-44s %10.2f %9.2f\n", "null control (the same code again)", t_null,
                t_null / t_cl);
    std::printf("  %-44s %10.2f %9.2f\n", "GA loop (vec3d / bivec3d per node)", t_ga,
                t_ga / t_cl);
    std::printf("  %-44s %10.2f %9.2f\n", "library maxwell_step, staggered (Yee)", t_lib,
                t_lib / t_cl);
    std::printf("  %-44s %10.2f %9.2f\n",
                "library maxwell_step, collocated (order 4, RK4)", t_col, t_col / t_cl);
    std::printf("  %-44s %10.2f %9.2f\n", "classical collocated, six arrays", t_ccl,
                t_ccl / t_cl);
    std::printf("  %-44s %10.2f %9.2f\n\n", "classical collocated, minimal (6 per node)",
                t_c6, t_c6 / t_cl);

    // ---- 3. the cost at equal accuracy: one cubic wavelength over one period
    // -----------
    double const nu = 0.5;
    double const tol = 1.0e-3;
    double const p_yee =
        points_for([&](double p) { return leapfrog_frequency_error(p, nu, 2, 2); }, tol);
    double const p_col =
        points_for([&](double p) { return rk4_frequency_error(p, nu); }, tol);
    double const p_yos =
        points_for([&](double p) { return leapfrog_frequency_error(p, nu, 4, 4); }, tol);
    auto cell = [nu](double p, double t) { return t * p * p * p * (p / nu); }; // ns
    std::printf(
        "at a phase error of %.0e per period (Courant %.1f): points per wavelength and "
        "the cost of one cubic wavelength over one period\n",
        tol, nu);
    std::printf("  %-44s %8.1f  %12.0f ns\n", "classical Yee", p_yee, cell(p_yee, t_cl));
    std::printf("  %-44s %8.1f  %12.0f ns\n", "library, collocated order 4 + RK4", p_col,
                cell(p_col, t_col));
    std::printf("  %-44s %8.1f  %12.0f ns\n", "classical, collocated, minimal", p_col,
                cell(p_col, t_c6));
    std::printf("  %-44s %8.1f  %12s\n", "staggered order 4 + Yoshida (points only)",
                p_yos, "-");
    return 0;
}
