// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// What the mass properties of a closed triangle mesh cost (get_mesh_inertia), against
// the classical baseline, Eberly's divergence-theorem formula ("Polyhedral Mass
// Properties (Revisited)", 2002), on the same vertex and index arrays. Every arm's result
// agrees before anything is timed.
//
//   eberly, centroid  -- the baseline: Eberly's per-triangle subexpressions with the mesh
//                        moved to its vertex centroid first, the improvement the library
//                        has, so that both are accurate far from the origin
//   eberly, origin    -- the formula as published, about the origin
//   tetrahedra        -- the library's sum written again here, without the mesh check:
//                        the null control of the library's arithmetic
//   get_mesh_inertia  -- the library: the closedness check, the centroid pass, the sum
//   the check alone   -- hd::ga::detail::check_closed_mesh, the sorted directed edges
//   Routh's masses    -- every tetrahedron as five point inertia maps, the route the
//                        design ruled out
//
// Meshes: icospheres of 320, 5120 and 81920 triangles. Each row: the median over 21
// trials of the time per triangle, the fastest trial, and the ratio of the medians to the
// baseline. Run it on a quiet machine. On demand only (EXCLUDE_FROM_ALL):
//
//     cmake --build build --target ga_bench_mesh_mass_properties
//     ./build/ga_test/ga_bench_mesh_mass_properties
/////////////////////////////////////////////////////////////////////////////////////////

#include "ga/ga_pga.hpp"

#include <algorithm>  // std::sort, std::max, std::min_element
#include <array>      // std::array
#include <chrono>     // std::chrono::steady_clock
#include <cmath>      // std::abs, std::sqrt
#include <cstddef>    // std::size_t
#include <cstdint>    // uint32_t
#include <cstdlib>    // EXIT_FAILURE
#include <functional> // std::function
#include <map>        // std::map (the icosphere's edge midpoints)
#include <span>       // std::span
#include <string>     // std::string
#include <utility>    // std::pair, std::minmax
#include <vector>     // std::vector

#include <fmt/format.h>

// keep a timed kernel out of line; an unknown attribute is fatal under /WX
#if defined(_MSC_VER)
#define BENCH_NOINLINE __declspec(noinline)
#else
#define BENCH_NOINLINE [[gnu::noinline]]
#endif

using namespace hd::ga;
using namespace hd::ga::pga;

using std::size_t;
using tri = std::array<uint32_t, 3>;

// the result every arm returns: mass, centre, tensor about the centre (xx yy zz xy xz yz,
// J = tr(S) Id - S, the products as the tensor's entries)
struct result {
    double m{};
    std::array<double, 3> c{};
    std::array<double, 6> J{};
};

////////////////////////////////////////////////////////////////////////////////
// the classical baseline: Eberly's subexpressions per triangle, about the origin
////////////////////////////////////////////////////////////////////////////////
inline void subexpr(double w0, double w1, double w2, double& f1, double& f2, double& f3,
                    double& g0, double& g1, double& g2)
{
    double const t0 = w0 + w1;
    f1 = t0 + w2;
    double const t1 = w0 * w0;
    double const t2 = t1 + w1 * t0;
    f2 = t2 + w2 * f1;
    f3 = w0 * t1 + w1 * t2 + w2 * f2;
    g0 = f2 + w0 * (f1 + w0);
    g1 = f2 + w1 * (f1 + w1);
    g2 = f2 + w2 * (f1 + w2);
}

// o: the point the vertices are taken relative to (the origin, or their centroid)
inline result eberly_about(std::span<vec3d const> v, std::span<tri const> f, vec3d o)
{
    double in[10] = {};
    for (auto const& t : f) {
        vec3d const p0 = v[t[0]] - o, p1 = v[t[1]] - o, p2 = v[t[2]] - o;
        double const a1 = p1.x - p0.x, b1 = p1.y - p0.y, c1 = p1.z - p0.z;
        double const a2 = p2.x - p0.x, b2 = p2.y - p0.y, c2 = p2.z - p0.z;
        double const d0 = b1 * c2 - b2 * c1, d1 = a2 * c1 - a1 * c2,
                     d2 = a1 * b2 - a2 * b1;
        double f1x, f2x, f3x, g0x, g1x, g2x, f1y, f2y, f3y, g0y, g1y, g2y, f1z, f2z, f3z,
            g0z, g1z, g2z;
        subexpr(p0.x, p1.x, p2.x, f1x, f2x, f3x, g0x, g1x, g2x);
        subexpr(p0.y, p1.y, p2.y, f1y, f2y, f3y, g0y, g1y, g2y);
        subexpr(p0.z, p1.z, p2.z, f1z, f2z, f3z, g0z, g1z, g2z);
        in[0] += d0 * f1x;
        in[1] += d0 * f2x;
        in[2] += d1 * f2y;
        in[3] += d2 * f2z;
        in[4] += d0 * f3x;
        in[5] += d1 * f3y;
        in[6] += d2 * f3z;
        in[7] += d0 * (p0.y * g0x + p1.y * g1x + p2.y * g2x);
        in[8] += d1 * (p0.z * g0y + p1.z * g1y + p2.z * g2y);
        in[9] += d2 * (p0.x * g0z + p1.x * g1z + p2.x * g2z);
    }
    double const mult[10] = {1.0 / 6,  1.0 / 24, 1.0 / 24,  1.0 / 24,  1.0 / 60,
                             1.0 / 60, 1.0 / 60, 1.0 / 120, 1.0 / 120, 1.0 / 120};
    for (int i = 0; i < 10; ++i)
        in[i] *= mult[i];
    result r;
    r.m = in[0];
    double const cx = in[1] / r.m, cy = in[2] / r.m, cz = in[3] / r.m;
    r.c = {o.x + cx, o.y + cy, o.z + cz};
    r.J[0] = in[5] + in[6] - r.m * (cy * cy + cz * cz);
    r.J[1] = in[4] + in[6] - r.m * (cz * cz + cx * cx);
    r.J[2] = in[4] + in[5] - r.m * (cx * cx + cy * cy);
    r.J[3] = -(in[7] - r.m * cx * cy);
    r.J[4] = -(in[9] - r.m * cz * cx);
    r.J[5] = -(in[8] - r.m * cy * cz);
    return r;
}

inline vec3d vertex_centroid(std::span<vec3d const> v)
{
    vec3d s{};
    for (auto const& x : v)
        s += x;
    return (1.0 / double(v.size())) * s;
}

BENCH_NOINLINE result eberly_centroid(std::span<vec3d const> v, std::span<tri const> f)
{
    return eberly_about(v, f, vertex_centroid(v));
}

BENCH_NOINLINE result eberly_origin(std::span<vec3d const> v, std::span<tri const> f)
{
    return eberly_about(v, f, vec3d{});
}

////////////////////////////////////////////////////////////////////////////////
// the library's sum written again: signed tetrahedra from the vertex centroid
////////////////////////////////////////////////////////////////////////////////
BENCH_NOINLINE result tetrahedra(std::span<vec3d const> v, std::span<tri const> f)
{
    vec3d const O = vertex_centroid(v);
    double V = 0;
    vec3d F{};
    std::array<double, 6> S{};
    for (auto const& t : f) {
        vec3d const a = v[t[0]] - O, b = v[t[1]] - O, c = v[t[2]] - O;
        double const vt = double(ega::wdg(ega::wdg(a, b), c)) / 6.0;
        vec3d const s = a + b + c;
        V += vt;
        F += (0.25 * vt) * s;
        double const k = vt / 20.0;
        S[0] += k * (a.x * a.x + b.x * b.x + c.x * c.x + s.x * s.x);
        S[1] += k * (a.y * a.y + b.y * b.y + c.y * c.y + s.y * s.y);
        S[2] += k * (a.z * a.z + b.z * b.z + c.z * c.z + s.z * s.z);
        S[3] += k * (a.x * a.y + b.x * b.y + c.x * c.y + s.x * s.y);
        S[4] += k * (a.x * a.z + b.x * b.z + c.x * c.z + s.x * s.z);
        S[5] += k * (a.y * a.z + b.y * b.z + c.y * c.z + s.y * s.z);
    }
    vec3d const d = (1.0 / V) * F;
    double const sxx = S[0] - V * d.x * d.x, syy = S[1] - V * d.y * d.y,
                 szz = S[2] - V * d.z * d.z, sxy = S[3] - V * d.x * d.y,
                 sxz = S[4] - V * d.x * d.z, syz = S[5] - V * d.y * d.z;
    result r;
    r.m = V;
    r.c = {O.x + d.x, O.y + d.y, O.z + d.z};
    r.J = {syy + szz, sxx + szz, sxx + syy, -sxy, -sxz, -syz};
    return r;
}

inline result from_library(mesh_mass_properties3dp const& p)
{
    auto const w = p.inertia.view();
    result r;
    r.m = p.mass;
    r.c = {p.center.x, p.center.y, p.center.z};
    r.J = {w[3, 0], w[4, 1], w[5, 2], w[3, 1], w[3, 2], w[4, 2]};
    return r;
}

BENCH_NOINLINE result library(std::span<vec3d const> v, std::span<tri const> f)
{
    return from_library(get_mesh_inertia(v, f));
}

BENCH_NOINLINE result check_alone(std::span<vec3d const> v, std::span<tri const> f)
{
    hd::ga::detail::check_closed_mesh(f, v.size());
    result r;
    r.m = double(f.size()); // something the optimizer must keep
    return r;
}

// Routh's equimomental point masses: V/20 at each corner of the tetrahedron, 4V/5 at its
// centroid, summed as point inertia maps about the vertex centroid
BENCH_NOINLINE result routh(std::span<vec3d const> v, std::span<tri const> f)
{
    vec3d const O = vertex_centroid(v);
    Inertia3dp<double> I;
    double V = 0;
    vec3d F{};
    for (auto const& t : f) {
        vec3d const a = v[t[0]] - O, b = v[t[1]] - O, c = v[t[2]] - O;
        double const vt = double(ega::wdg(ega::wdg(a, b), c)) / 6.0;
        vec3d const s = a + b + c;
        V += vt;
        F += (0.25 * vt) * s;
        I += get_point_inertia(vt / 20.0, vec3dp(a, 1.0));
        I += get_point_inertia(vt / 20.0, vec3dp(b, 1.0));
        I += get_point_inertia(vt / 20.0, vec3dp(c, 1.0));
        I += get_point_inertia(vt / 20.0, O_3dp);
        I += get_point_inertia(0.8 * vt, vec3dp(0.25 * s, 1.0));
    }
    vec3d const d = (1.0 / V) * F;
    I -= get_point_inertia(V, vec3dp(d, 1.0));
    auto const w = I.view();
    result r;
    r.m = V;
    r.c = {O.x + d.x, O.y + d.y, O.z + d.z};
    r.J = {w[3, 0], w[4, 1], w[5, 2], w[3, 1], w[3, 2], w[4, 2]};
    return r;
}

////////////////////////////////////////////////////////////////////////////////
// the meshes
////////////////////////////////////////////////////////////////////////////////
struct mesh {
    std::vector<vec3d> v;
    std::vector<tri> f;
};

mesh icosphere(int level)
{
    double const t = (1.0 + std::sqrt(5.0)) / 2.0;
    mesh M;
    M.v = {vec3d{-1, t, 0}, vec3d{1, t, 0}, vec3d{-1, -t, 0}, vec3d{1, -t, 0},
           vec3d{0, -1, t}, vec3d{0, 1, t}, vec3d{0, -1, -t}, vec3d{0, 1, -t},
           vec3d{t, 0, -1}, vec3d{t, 0, 1}, vec3d{-t, 0, -1}, vec3d{-t, 0, 1}};
    for (auto& x : M.v)
        x = (1.0 / std::sqrt(double(ega::dot(x, x)))) * x;
    M.f = {{0, 11, 5}, {0, 5, 1},  {0, 1, 7},   {0, 7, 10}, {0, 10, 11},
           {1, 5, 9},  {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8},
           {3, 9, 4},  {3, 4, 2},  {3, 2, 6},   {3, 6, 8},  {3, 8, 9},
           {4, 9, 5},  {2, 4, 11}, {6, 2, 10},  {8, 6, 7},  {9, 8, 1}};
    for (int l = 0; l < level; ++l) {
        std::map<std::pair<uint32_t, uint32_t>, uint32_t> mid;
        auto midpoint = [&](uint32_t a, uint32_t b) {
            auto const k = std::minmax(a, b);
            auto const it = mid.find(k);
            if (it != mid.end()) return it->second;
            vec3d m = 0.5 * (M.v[a] + M.v[b]);
            m = (1.0 / std::sqrt(double(ega::dot(m, m)))) * m;
            M.v.push_back(m);
            return mid[k] = uint32_t(M.v.size() - 1);
        };
        std::vector<tri> nf;
        for (auto const& q : M.f) {
            uint32_t const a = midpoint(q[0], q[1]), b = midpoint(q[1], q[2]),
                           c = midpoint(q[2], q[0]);
            nf.push_back({q[0], a, c});
            nf.push_back({q[1], b, a});
            nf.push_back({q[2], c, b});
            nf.push_back({a, b, c});
        }
        M.f = nf;
    }
    for (auto& q : M.f) // outward: the sphere's centre is the origin
        if (double(ega::wdg(ega::wdg(M.v[q[0]], M.v[q[1]]), M.v[q[2]])) < 0)
            std::swap(q[1], q[2]);
    return M;
}

////////////////////////////////////////////////////////////////////////////////
// agreement and timing
////////////////////////////////////////////////////////////////////////////////
double disagreement(result const& a, result const& b)
{
    double d = std::abs(a.m - b.m) / std::abs(b.m);
    for (int i = 0; i < 3; ++i)
        d = std::max(d, std::abs(a.c[i] - b.c[i]));
    double jm = 0;
    for (double x : b.J)
        jm = std::max(jm, std::abs(x));
    for (int i = 0; i < 6; ++i)
        d = std::max(d, std::abs(a.J[i] - b.J[i]) / jm);
    return d;
}

int failures = 0;
void agree(std::string const& what, double d, double tol)
{
    bool const ok = d < tol;
    if (!ok) ++failures;
    fmt::println("  agree  {:<52} {:9.2e}  {}", what, d, ok ? "ok" : "DISAGREE");
}

struct arm {
    std::string name;
    std::function<void()> run;
    std::vector<double> ns{};
};

double median(std::vector<double> v)
{
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

int main()
{
    constexpr int n_trials = 21;
    fmt::println("ga_bench_mesh_mass_properties: icospheres, {} trials, the median",
                 n_trials);
    fmt::println(
        "\nagreement before timing (mass and tensor relative, centre absolute):");
    std::vector<mesh> meshes;
    for (int level : {2, 4, 6})
        meshes.push_back(icosphere(level));
    for (auto const& M : meshes) {
        std::string const n = fmt::format("{} triangles", M.f.size());
        result const base = eberly_centroid(M.v, M.f);
        agree(n + ": eberly, origin", disagreement(eberly_origin(M.v, M.f), base), 1e-12);
        agree(n + ": tetrahedra", disagreement(tetrahedra(M.v, M.f), base), 1e-12);
        agree(n + ": get_mesh_inertia", disagreement(library(M.v, M.f), base), 1e-12);
        agree(n + ": Routh's masses", disagreement(routh(M.v, M.f), base), 1e-12);
    }
    if (failures > 0) {
        fmt::println("\n{} disagreement(s): nothing timed", failures);
        return EXIT_FAILURE;
    }

    double sink = 0;
    for (auto const& M : meshes) {
        size_t const nt = M.f.size();
        // about 3e6 triangles per timed measurement
        int const passes = int(std::max<size_t>(1, 3000000 / nt));
        std::span<vec3d const> const v = M.v;
        std::span<tri const> const f = M.f;
        std::vector<arm> arms{
            {"eberly, centroid (baseline)", [&] { sink += eberly_centroid(v, f).m; }},
            {"eberly, origin (as published)", [&] { sink += eberly_origin(v, f).m; }},
            {"tetrahedra (null control)", [&] { sink += tetrahedra(v, f).m; }},
            {"get_mesh_inertia", [&] { sink += library(v, f).m; }},
            {"the check alone", [&] { sink += check_alone(v, f).m; }},
            {"Routh's masses", [&] { sink += routh(v, f).m; }}};
        for (int t = 0; t < n_trials; ++t)
            for (auto& a : arms) {
                auto const t0 = std::chrono::steady_clock::now();
                for (int p = 0; p < passes; ++p)
                    a.run();
                double const ns = std::chrono::duration<double, std::nano>(
                                      std::chrono::steady_clock::now() - t0)
                                      .count();
                a.ns.push_back(ns / (double(passes) * double(nt)));
            }
        double const ref = median(arms[0].ns);
        fmt::println("\n{} triangles, {} vertices: ns per triangle", nt, M.v.size());
        fmt::println("  {:<36} {:>9} {:>9} {:>8}", "arm", "median", "fastest", "ratio");
        for (auto const& a : arms)
            fmt::println("  {:<36} {:9.2f} {:9.2f} {:8.2f}", a.name, median(a.ns),
                         *std::min_element(a.ns.begin(), a.ns.end()), median(a.ns) / ref);
    }
    fmt::println("\nchecksum {:.6e}", sink);
    return 0;
}
