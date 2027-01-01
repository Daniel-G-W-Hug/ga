// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// What the differential operators cost against classical code written out by hand, on a
// field given as a FUNCTION, at one point, from the same samples:
//
//   nabla of a vector field in 3D        against divergence and curl: with a given step,
//                                        with the step chosen by fd_step()'s rule in
//                                        both, of order 4, and by a scheme passed at run
//                                        time
//   nabla_contract of it                 against the divergence alone
//   nabla of a bivector field in 3D      against divergence and curl of its dual
//   laplacian of a scalar field in 3D    against the seven-point sum
//   nabla of a bivector field in STA     against Maxwell's two pairs of equations
//
// and on a periodic GRID, per node, against loops over lines with the neighbours'
// offsets fixed per line, one weight per axis, the result in a new array on both sides.
//
// The operators keep a field of one grade in its own type and write nabla out in its
// components. The arm "as a multivector" hands them the same field as a full multivector,
// which takes the general form: products of full multivectors with e_i, almost all by
// zeros -- what every field cost until 2026-12-24.
//
// Two fields per case, one of a few multiplications, where the operator is all there is
// to time, and one with exp, sin and cos, where the samples dominate. Every arm agrees
// before anything is timed. Each row: the median over the trials of the time per point,
// the fastest trial, and the ratio to the classical arm. Run it on a quiet machine. On
// demand only (EXCLUDE_FROM_ALL):
//
//     cmake --build build --target ga_bench_field_operators
//     ./build/ga_test/ga_bench_field_operators
/////////////////////////////////////////////////////////////////////////////////////////

#include "ga/ga_ega.hpp"
#include "ga/ga_sta.hpp"

#include <algorithm>  // std::sort, std::max
#include <array>      // std::array
#include <chrono>     // std::chrono::steady_clock
#include <cmath>      // std::abs, std::exp, std::sin, std::cos
#include <cstddef>    // std::size_t
#include <cstdint>    // std::uint64_t
#include <cstdlib>    // EXIT_FAILURE, EXIT_SUCCESS
#include <functional> // std::function
#include <string>     // std::string
#include <vector>     // std::vector

#include <fmt/format.h>

// keep a timed kernel out of line; an unknown attribute is fatal under /WX
#if defined(_MSC_VER)
#define BENCH_NOINLINE __declspec(noinline)
#else
#define BENCH_NOINLINE [[gnu::noinline]]
#endif

using namespace hd::ga;
using namespace hd::ga::ega;
using namespace hd::ga::sta;

namespace {

using std::size_t;

constexpr size_t n_points = 4096;
constexpr int n_trials = 31;
constexpr double h = 1.0e-3;
constexpr double c = 0.5 / h; // of the central first difference

// the fields: `Costly` adds the transcendental functions
template <bool Costly> double factor(double a, double b)
{
    if constexpr (Costly) return std::exp(-a * a) * std::sin(a + 2.0 * b);
    else return a * b;
}
template <bool Costly> vec3d A(vec3d const& r)
{
    double const g = factor<Costly>(r.x, r.y);
    return vec3d(g, r.y * r.z - r.x, r.z * g + 0.5 * r.y);
}
template <bool Costly> bivec3d B(vec3d const& r)
{
    double const g = factor<Costly>(r.y, r.z);
    return bivec3d(r.x * g, g - r.z * r.x, r.y * r.y);
}
template <bool Costly> scalar3d phi(vec3d const& r)
{
    return scalar3d(factor<Costly>(r.x, r.z) * r.y + r.x * r.x);
}
template <bool Costly> bivec4ds F(vec4ds const& x)
{
    double const g = factor<Costly>(x.x, x.w);
    return bivec4ds(g, x.y * x.z, x.z - x.w * x.x, x.y * x.w, x.x * g, x.z * x.w);
}

// the classical expressions, every sample taken once
struct four {
    double s, a, b, c;
    double sum() const { return s + a + b + c; }
};
template <typename G>
four div_curl(G const& f, vec3d const& r, double st = h, double sc = c)
{
    auto const xp = f(vec3d(r.x + st, r.y, r.z)), xm = f(vec3d(r.x - st, r.y, r.z)),
               yp = f(vec3d(r.x, r.y + st, r.z)), ym = f(vec3d(r.x, r.y - st, r.z)),
               zp = f(vec3d(r.x, r.y, r.z + st)), zm = f(vec3d(r.x, r.y, r.z - st));
    return {sc * ((xp.x - xm.x) + (yp.y - ym.y) + (zp.z - zm.z)),
            sc * ((yp.z - ym.z) - (zp.y - zm.y)), sc * ((zp.x - zm.x) - (xp.z - xm.z)),
            sc * ((xp.y - xm.y) - (yp.x - ym.x))};
}
template <typename G> four div_curl_4(G const& f, vec3d const& r)
{
    double const u = 8.0 / (12.0 * h), v = 1.0 / (12.0 * h);
    auto along = [&](double x, double y, double z) {
        return u * (f(vec3d(r.x + x, r.y + y, r.z + z)) -
                    f(vec3d(r.x - x, r.y - y, r.z - z))) -
               v * (f(vec3d(r.x + 2 * x, r.y + 2 * y, r.z + 2 * z)) -
                    f(vec3d(r.x - 2 * x, r.y - 2 * y, r.z - 2 * z)));
    };
    vec3d const dx = along(h, 0, 0), dy = along(0, h, 0), dz = along(0, 0, h);
    return {dx.x + dy.y + dz.z, dy.z - dz.y, dz.x - dx.z, dx.y - dy.x};
}
template <typename G> double divergence(G const& f, vec3d const& r)
{
    return c * ((f(vec3d(r.x + h, r.y, r.z)).x - f(vec3d(r.x - h, r.y, r.z)).x) +
                (f(vec3d(r.x, r.y + h, r.z)).y - f(vec3d(r.x, r.y - h, r.z)).y) +
                (f(vec3d(r.x, r.y, r.z + h)).z - f(vec3d(r.x, r.y, r.z - h)).z));
}
template <typename G> double seven_points(G const& f, vec3d const& r)
{
    double const m = -6.0 * double(f(r));
    return (1.0 / (h * h)) *
           (m + double(f(vec3d(r.x + h, r.y, r.z))) +
            double(f(vec3d(r.x - h, r.y, r.z))) + double(f(vec3d(r.x, r.y + h, r.z))) +
            double(f(vec3d(r.x, r.y - h, r.z))) + double(f(vec3d(r.x, r.y, r.z + h))) +
            double(f(vec3d(r.x, r.y, r.z - h))));
}
struct eight { // Maxwell: the sources (a vector) and the monopole part (a trivector)
    double j1, j2, j3, j4, m1, m2, m3, m4;
    double sum() const { return j1 + j2 + j3 + j4 + m1 + m2 + m3 + m4; }
};
template <typename G> eight maxwell(G const& f, vec4ds const& x)
{
    auto const xp = f(vec4ds(x.x + h, x.y, x.z, x.w)),
               xm = f(vec4ds(x.x - h, x.y, x.z, x.w)),
               yp = f(vec4ds(x.x, x.y + h, x.z, x.w)),
               ym = f(vec4ds(x.x, x.y - h, x.z, x.w)),
               zp = f(vec4ds(x.x, x.y, x.z + h, x.w)),
               zm = f(vec4ds(x.x, x.y, x.z - h, x.w)),
               tp = f(vec4ds(x.x, x.y, x.z, x.w + h)),
               tm = f(vec4ds(x.x, x.y, x.z, x.w - h));
    return {c * ((zp.my - zm.my) - (yp.mz - ym.mz) - (tp.vx - tm.vx)),
            c * ((xp.mz - xm.mz) - (zp.mx - zm.mx) - (tp.vy - tm.vy)),
            c * ((yp.mx - ym.mx) - (xp.my - xm.my) - (tp.vz - tm.vz)),
            c * ((xp.vx - xm.vx) + (yp.vy - ym.vy) + (zp.vz - zm.vz)),
            c * ((zp.vy - zm.vy) - (yp.vz - ym.vz) + (tp.mx - tm.mx)),
            c * ((xp.vz - xm.vz) - (zp.vx - zm.vx) + (tp.my - tm.my)),
            c * ((yp.vx - ym.vx) - (xp.vy - xm.vy) + (tp.mz - tm.mz)),
            -c * ((xp.mx - xm.mx) + (yp.my - ym.my) + (zp.mz - zm.mz))};
}

double sum(mvec3d const& M)
{
    return M.c0 + M.c1 + M.c2 + M.c3 + M.c4 + M.c5 + M.c6 + M.c7;
}
double sum(mvec4ds const& M)
{
    return M.c0 + M.c1 + M.c2 + M.c3 + M.c4 + M.c5 + M.c6 + M.c7 + M.c8 + M.c9 + M.c10 +
           M.c11 + M.c12 + M.c13 + M.c14 + M.c15;
}

// one arm: the sum of its result over the points, a function of its own
template <typename P, typename K>
BENCH_NOINLINE double pass(std::vector<P> const& points, K const& kernel)
{
    double s = 0.0;
    for (auto const& p : points)
        s += kernel(p);
    return s;
}

struct arm {
    std::string name;
    std::function<double()> run;
};
bool all_agree = true;
double checksum = 0.0;

void report(std::string const& title, std::vector<arm> const& arms)
{
    fmt::println("\n{}", title);
    double const ref = arms[0].run();
    std::vector<std::vector<double>> t(arms.size());
    for (size_t a = 1; a < arms.size(); ++a) {
        double const d = std::abs(arms[a].run() - ref) / std::max(1.0, std::abs(ref));
        bool const ok = d < 1.0e-6;
        all_agree = all_agree && ok;
        fmt::println("  agree {:<32} {:.1e} {}", arms[a].name, d, ok ? "ok" : "DISAGREE");
    }
    for (int k = 0; k < n_trials; ++k)
        for (size_t a = 0; a < arms.size(); ++a) {
            auto const t0 = std::chrono::steady_clock::now();
            for (int q = 0; q < 8; ++q)
                checksum += arms[a].run();
            std::chrono::duration<double, std::nano> const dt =
                std::chrono::steady_clock::now() - t0;
            t[a].push_back(dt.count() / (8.0 * double(n_points)));
        }
    for (auto& v : t)
        std::sort(v.begin(), v.end());
    for (size_t a = 0; a < arms.size(); ++a)
        fmt::println("  {:<38} {:8.2f} ns  (fastest {:.2f})  {:6.2f}", arms[a].name,
                     t[a][n_trials / 2], t[a][0],
                     t[a][n_trials / 2] / t[0][n_trials / 2]);
}

// a portable generator: draws in [-1, 1)
double draw()
{
    static std::uint64_t state = 20261224u;
    state = state * 6364136223846793005ull + 1442695040888963407ull;
    return double(state >> 11) * (2.0 / 9007199254740992.0) - 1.0;
}

template <bool Costly>
void cases(std::vector<vec3d> const& R, std::vector<vec4ds> const& X)
{
    std::string const kind = Costly ? ", costly field" : ", cheap field";
    auto const a = [](vec3d const& r) { return A<Costly>(r); };
    auto const b = [](vec3d const& r) { return B<Costly>(r); };
    auto const p = [](vec3d const& r) { return phi<Costly>(r); };
    auto const f = [](vec4ds const& x) { return F<Costly>(x); };
    auto over = [](auto const& pts, auto k) {
        return [&pts, k] { return pass(pts, k); };
    };

    report(
        "nabla A, a vector field in 3D" + kind,
        {{"divergence and curl", over(R, [=](auto& r) { return div_curl(a, r).sum(); })},
         {"nabla(A, r, h)", over(R, [=](auto& r) { return sum(nabla(a, r, h)); })},
         {"as a multivector",
          over(R,
               [=](auto& r) {
                   return sum(nabla([=](vec3d const& q) { return mvec3d(a(q)); }, r, h));
               })},
         {"nabla_contract and nabla_wdg", over(R, [=](auto& r) {
              bivec3d const w = nabla_wdg(a, r, h);
              return double(nabla_contract(a, r, h)) + w.x + w.y + w.z;
          })}});
    static fd_scheme const s2 = central_scheme(1, 2), s4 = central_scheme(1, 4);
    static double const h0 = fd_step(s2, 0.0);
    report("nabla A, the step chosen by the operator" + kind,
           {{"divergence and curl, the same rule",
             over(R,
                  [=, h0 = h0](auto& r) {
                      double const q = std::sqrt(r.x * r.x + r.y * r.y + r.z * r.z);
                      double const hr = h0 * std::max(1.0, q);
                      return div_curl(a, r, hr, 0.5 / hr).sum();
                  })},
            {"nabla(A, r)", over(R, [=](auto& r) { return sum(nabla(a, r)); })}});
    report(
        "nabla A, order 4" + kind,
        {{"divergence and curl",
          over(R, [=](auto& r) { return div_curl_4(a, r).sum(); })},
         {"nabla<4>(A, r, h)", over(R, [=](auto& r) { return sum(nabla<4>(a, r, h)); })},
         {"by a scheme at run time",
          over(R, [=](auto& r) { return sum(nabla(a, r, s4, h)); })}});
    report(
        "nabla A, order 2 by a scheme passed at run time" + kind,
        {{"divergence and curl", over(R, [=](auto& r) { return div_curl(a, r).sum(); })},
         {"nabla(A, r, scheme, h)",
          over(R, [=](auto& r) { return sum(nabla(a, r, s2, h)); })}});
    report("nabla . A" + kind,
           {{"divergence", over(R, [=](auto& r) { return divergence(a, r); })},
            {"nabla_contract(A, r, h)",
             over(R, [=](auto& r) { return double(nabla_contract(a, r, h)); })}});
    report("nabla B, a bivector field in 3D" + kind,
           {{"divergence and curl of its dual", over(R,
                                                     [=](auto& r) {
                                                         four const q = div_curl(b, r);
                                                         return q.s - q.a - q.b - q.c;
                                                     })},
            {"nabla(B, r, h)", over(R, [=](auto& r) { return sum(nabla(b, r, h)); })},
            {"as a multivector", over(R, [=](auto& r) {
                 return sum(nabla([=](vec3d const& q) { return mvec3d(b(q)); }, r, h));
             })}});
    report("laplacian of a scalar field in 3D" + kind,
           {{"seven points", over(R, [=](auto& r) { return seven_points(p, r); })},
            {"laplacian(phi, r, h)",
             over(R, [=](auto& r) { return sum(laplacian(p, r, h)); })},
            {"as a multivector", over(R, [=](auto& r) {
                 return sum(
                     laplacian([=](vec3d const& q) { return mvec3d(p(q)); }, r, h));
             })}});
    report(
        "nabla F, a bivector field in STA" + kind,
        {{"Maxwell's equations", over(X, [=](auto& x) { return maxwell(f, x).sum(); })},
         {"nabla(F, x, h)", over(X, [=](auto& x) { return sum(nabla(f, x, h)); })},
         {"as a multivector", over(X, [=](auto& x) {
              return sum(nabla([=](vec4ds const& q) { return mvec4ds(f(q)); }, x, h));
          })}});
}

// THE GRID, periodic, n nodes along each axis. By hand: P neighbours up and down along
// each axis, their offsets fixed per line, wrapped at the ends of the line alone
struct wrap {
    std::ptrdiff_t n;
    std::ptrdiff_t operator()(std::ptrdiff_t i, std::ptrdiff_t k) const
    {
        return (i + k + n) % n - i; // the offset of i + k
    }
};
template <int P> using offsets = std::array<std::ptrdiff_t, size_t(2 * P)>;

// node(entry, x, y, z) for every node, the offsets along the three axes: up 1, down 1, ..
template <int P, typename Node> void for_nodes(std::ptrdiff_t const n, Node const& node)
{
    wrap const w{n};
    auto along = [&](std::ptrdiff_t i, std::ptrdiff_t stride) {
        offsets<P> o{};
        for (int k = 0; k < P; ++k) {
            o[size_t(2 * k)] = w(i, k + 1) * stride;
            o[size_t(2 * k + 1)] = w(i, -k - 1) * stride;
        }
        return o;
    };
    offsets<P> const inside = along(P, 1);
    for (std::ptrdiff_t iz = 0; iz < n; ++iz) {
        for (std::ptrdiff_t iy = 0; iy < n; ++iy) {
            offsets<P> const y = along(iy, n), z = along(iz, n * n);
            std::ptrdiff_t const line = n * (iy + n * iz);
            for (std::ptrdiff_t ix = 0; ix < P; ++ix)
                node(line + ix, along(ix, 1), y, z);
            for (std::ptrdiff_t ix = P; ix < n - P; ++ix)
                node(line + ix, inside, y, z);
            for (std::ptrdiff_t ix = n - P; ix < n; ++ix)
                node(line + ix, along(ix, 1), y, z);
        }
    }
}
template <int P> struct weights { // of the pairs along each axis
    std::array<double, size_t(P)> x{}, y{}, z{};
};
template <int P>
BENCH_NOINLINE std::vector<double> grid_div(grid_field<vec3d, 3> const& g, weights<P> w)
{
    std::vector<double> out(g.size());
    vec3d const* const A = g.values().data();
    double* const res = out.data();
    for_nodes<P>(std::ptrdiff_t(g.extent(0)),
                 [=](std::ptrdiff_t i, offsets<P> const& x, offsets<P> const& y,
                     offsets<P> const& z) {
                     vec3d const* const q = A + i;
                     double d = 0.0;
                     for (size_t k = 0; k < size_t(P); ++k) {
                         d += w.x[k] * (q[x[2 * k]].x - q[x[2 * k + 1]].x) +
                              w.y[k] * (q[y[2 * k]].y - q[y[2 * k + 1]].y) +
                              w.z[k] * (q[z[2 * k]].z - q[z[2 * k + 1]].z);
                     }
                     res[i] = d;
                 });
    return out;
}
template <int P>
BENCH_NOINLINE std::vector<vec3d> grid_curl(grid_field<vec3d, 3> const& g, weights<P> w)
{
    std::vector<vec3d> out(g.size());
    vec3d const* const A = g.values().data();
    vec3d* const res = out.data();
    for_nodes<P>(std::ptrdiff_t(g.extent(0)), [=](std::ptrdiff_t i, offsets<P> const& x,
                                                  offsets<P> const& y,
                                                  offsets<P> const& z) {
        vec3d const* const q = A + i;
        double a = 0.0, b = 0.0, d = 0.0;
        for (size_t k = 0; k < size_t(P); ++k) {
            vec3d const &xp = q[x[2 * k]], &xm = q[x[2 * k + 1]], &yp = q[y[2 * k]],
                        &ym = q[y[2 * k + 1]], &zp = q[z[2 * k]], &zm = q[z[2 * k + 1]];
            a += w.y[k] * (yp.z - ym.z) - w.z[k] * (zp.y - zm.y);
            b += w.z[k] * (zp.x - zm.x) - w.x[k] * (xp.z - xm.z);
            d += w.x[k] * (xp.y - xm.y) - w.y[k] * (yp.x - ym.x);
        }
        res[i] = vec3d(a, b, d);
    });
    return out;
}
template <int P>
BENCH_NOINLINE std::vector<double> grid_lap(grid_field<scalar3d, 3> const& g,
                                            weights<P> w, double middle)
{
    std::vector<double> out(g.size());
    scalar3d const* const u = g.values().data();
    double* const res = out.data();
    for_nodes<P>(std::ptrdiff_t(g.extent(0)),
                 [=](std::ptrdiff_t i, offsets<P> const& x, offsets<P> const& y,
                     offsets<P> const& z) {
                     scalar3d const* const q = u + i;
                     double d = middle * double(q[0]);
                     for (size_t k = 0; k < size_t(P); ++k) {
                         d += w.x[k] * (double(q[x[2 * k]]) + double(q[x[2 * k + 1]])) +
                              w.y[k] * (double(q[y[2 * k]]) + double(q[y[2 * k + 1]])) +
                              w.z[k] * (double(q[z[2 * k]]) + double(q[z[2 * k + 1]]));
                     }
                     res[i] = d;
                 });
    return out;
}

struct grid_arm {
    std::string name;
    std::function<double()> run; // the result's sum of squares over a few nodes
    size_t ref;
};
double some(std::vector<double> const& v)
{
    double s = 0.0;
    for (size_t i = 0; i < v.size(); i += 997)
        s += v[i] * v[i];
    return s;
}
template <typename T, typename Get> double some_of(std::vector<T> const& v, Get get)
{
    double s = 0.0;
    for (size_t i = 0; i < v.size(); i += 997)
        s += get(v[i]);
    return s;
}

template <int P> void grid_cases(size_t n)
{
    int const order = 2 * P;
    std::array<double, 3> const d{1.0 / double(n), 1.1 / double(n), 0.9 / double(n)};
    grid_field<vec3d, 3> A({n, n, n}, d);
    grid_field<scalar3d, 3> u({n, n, n}, d);
    for (auto& v : A.values())
        v = vec3d(draw(), draw(), draw());
    for (auto& v : u.values())
        v = scalar3d(draw());
    weights<P> w1, w2;
    double middle = 0.0;
    std::array<double, 2> const first{(P == 1) ? 0.5 : 2.0 / 3.0, -1.0 / 12.0},
        second{(P == 1) ? 1.0 : 4.0 / 3.0, -1.0 / 12.0};
    for (size_t k = 0; k < size_t(P); ++k) {
        w1.x[k] = first[k] / d[0], w1.y[k] = first[k] / d[1], w1.z[k] = first[k] / d[2];
        w2.x[k] = second[k] / (d[0] * d[0]), w2.y[k] = second[k] / (d[1] * d[1]);
        w2.z[k] = second[k] / (d[2] * d[2]);
        middle -= 2.0 * (w2.x[k] + w2.y[k] + w2.z[k]);
    }
    auto length_sq = [](auto const& v) { return v.x * v.x + v.y * v.y + v.z * v.z; };
    auto sq = [](auto const& v) { return double(v) * double(v); };
    std::vector<grid_arm> const arms{
        {"divergence", [&] { return some(grid_div<P>(A, w1)); }, 0},
        {"nabla_contract(A)",
         [&, sq] { return some_of(nabla_contract(A, order).values(), sq); }, 0},
        {"curl", [&, length_sq] { return some_of(grid_curl<P>(A, w1), length_sq); }, 2},
        {"nabla_wdg(A)",
         [&, length_sq] { return some_of(nabla_wdg(A, order).values(), length_sq); }, 2},
        {"divergence and curl, two arrays",
         [&, length_sq] {
             return some(grid_div<P>(A, w1)) + some_of(grid_curl<P>(A, w1), length_sq);
         },
         4},
        {"nabla(A)",
         [&] {
             return some_of(nabla(A, order).values(), [](mvec3d const& M) {
                 return M.c0 * M.c0 + M.c4 * M.c4 + M.c5 * M.c5 + M.c6 * M.c6;
             });
         },
         4},
        {"seven points or thirteen", [&] { return some(grid_lap<P>(u, w2, middle)); }, 6},
        {"laplacian(u)", [&, sq] { return some_of(laplacian(u, order).values(), sq); },
         6}};
    fmt::println("\nA grid of {}^3 nodes, order {}, per node", n, order);
    int const trials = (n > 64) ? 9 : 31;
    std::vector<std::vector<double>> t(arms.size());
    for (size_t a = 0; a < arms.size(); ++a) {
        if (arms[a].ref == a) continue;
        double const ref = arms[arms[a].ref].run();
        double const off = std::abs(arms[a].run() - ref) / std::max(1.0, std::abs(ref));
        all_agree = all_agree && off < 1.0e-10;
        fmt::println("  agree {:<32} {:.1e} {}", arms[a].name, off,
                     off < 1.0e-10 ? "ok" : "DISAGREE");
    }
    for (int k = 0; k < trials; ++k)
        for (size_t a = 0; a < arms.size(); ++a) {
            auto const t0 = std::chrono::steady_clock::now();
            checksum += arms[a].run();
            std::chrono::duration<double, std::nano> const dt =
                std::chrono::steady_clock::now() - t0;
            t[a].push_back(dt.count() / double(n * n * n));
        }
    for (auto& v : t)
        std::sort(v.begin(), v.end());
    for (size_t a = 0; a < arms.size(); ++a)
        fmt::println("  {:<38} {:8.2f} ns  (fastest {:.2f})  {:6.2f}", arms[a].name,
                     t[a][size_t(trials / 2)], t[a][0],
                     t[a][size_t(trials / 2)] / t[arms[a].ref][size_t(trials / 2)]);
}

} // namespace

int main()
{
    std::vector<vec3d> R(n_points);
    std::vector<vec4ds> X(n_points);
    for (auto& r : R)
        r = vec3d(draw(), draw(), draw());
    for (auto& x : X)
        x = vec4ds(draw(), draw(), draw(), draw());
    cases<false>(R, X);
    cases<true>(R, X);
    for (size_t const n : {size_t(32), size_t(96)}) {
        grid_cases<1>(n);
        grid_cases<2>(n);
    }
    fmt::println("\nchecksum {:.6e}", checksum);
    if (!all_agree) {
        fmt::println("FAILED: an arm disagrees");
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
