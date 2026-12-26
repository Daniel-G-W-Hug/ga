// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// What a linear map carried to every grade costs (ga_usr_linear_maps.hpp), against
// hand-written matrix code given every improvement the library gets: the same
// precomputed matrices, the map copied into the kernel so that no store can alias it.
// Every pair's results agree before anything is timed.
//
//   A  a general 4 x 4 map, per object: apply(f, X) for a point, a line and a plane,
//      against the 4 x 4 matrix, the 6 x 6 line matrix (the compound, every entry a
//      2 x 2 minor) and the 4 x 4 plane matrix (the cofactor matrix, det(f) f^-T)
//
//   B  a rigid motion, per object: move3dp(X, M), the sandwich; apply(linear_map3dp(M),
//      X), the map prepared; and the classical form that knows it is a motion -- a point
//      R p + t w, a line (R d, R m + t x R d), a plane (R n, w - (R n) . t); move3dp of
//      all the objects at once, a std::vector, against that classical form writing its
//      result into a new vector as well
//
//   C  a pinhole camera, per object: project a point (the 3 x 4 matrix) and a line (the
//      3 x 6 line projection), back-project a pixel (its ray: direction M^-1 x, moment
//      C x M^-1 x, M the left 3 x 3 block, C the center) and an image line (its plane,
//      P^T l); the back-projections agree up to one common factor
//
//   D  the setup, per map: linear_map3dp(A) against the line and plane matrices by
//      minors; inverse(f) against the inverse with its line and plane matrices -- once
//      written plainly (invert, then the minors again), once by the identities that
//      reuse f's minors (adj = cofactor^T, the inverse's line matrix Omega C2^T Omega /
//      det, its plane matrix A^T / det); a camera from P; a motor's map against
//      motion_matrix(M) alone
//
//   E  two maps of geodesy, per point: the Helmert transformation, helmert_apply() and
//      its linear map (to_linear_map), against R p + t with the scale in R; the
//      projection onto the plane touching at a station, from ECEF: to_local() and
//      project(), and the map as a camera (to_camera), against R p + t followed by the
//      central projection p_u C - c_u P, and against the 3 x 4 matrix of both
//
// Each row: the median over 21 trials of the time per object (per map in D), the
// fastest trial, and the ratio of the medians to the classical arm. The null control is
// the classical kernel again, compiled as a function of its own: the noise. Run it on a
// quiet machine. On demand only (EXCLUDE_FROM_ALL):
//
//     cmake --build build --target ga_bench_linear_maps
//     ./build/ga_test/ga_bench_linear_maps
/////////////////////////////////////////////////////////////////////////////////////////

#include "ga/ga_pga.hpp"
#include "ga/ga_usr_geodesics.hpp"

#include <algorithm>  // std::sort, std::max
#include <array>      // std::array
#include <chrono>     // std::chrono::steady_clock
#include <cmath>      // std::abs
#include <cstddef>    // std::size_t
#include <cstdint>    // std::uint64_t
#include <cstdlib>    // EXIT_FAILURE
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
using namespace hd::ga::pga;

namespace {

using clk = std::chrono::steady_clock;
using std::size_t;

template <size_t R, size_t C> using mat = std::array<std::array<double, C>, R>;

constexpr size_t n_obj = 1024; // objects per pass (in and out stay in L1)
constexpr size_t n_maps = 256; // maps per setup pass
constexpr int n_trials = 21;

// a portable generator: draws in [-1, 1)
struct lcg {
    std::uint64_t s;
    double next()
    {
        s = s * 6364136223846793005ULL + 1442695040888963407ULL;
        return double(s >> 11) * (2.0 / 9007199254740992.0) - 1.0;
    }
};

////////////////////////////////////////////////////////////////////////////////
// the classical kernels: a fixed-size matrix times every object
////////////////////////////////////////////////////////////////////////////////
template <size_t R, size_t C>
BENCH_NOINLINE void cl_apply(mat<R, C> const& m_in, double const* in, double* out,
                             size_t n)
{
    mat<R, C> const m = m_in;
    for (size_t o = 0; o < n; ++o) {
        double const* x = in + o * C;
        double* y = out + o * R;
        for (size_t i = 0; i < R; ++i) {
            double s = 0.0;
            for (size_t j = 0; j < C; ++j)
                s += m[i][j] * x[j];
            y[i] = s;
        }
    }
}

// the null control: the same kernel, a function of its own
template <size_t R, size_t C>
BENCH_NOINLINE void cl_apply_null(mat<R, C> const& m_in, double const* in, double* out,
                                  size_t n)
{
    mat<R, C> const m = m_in;
    for (size_t o = 0; o < n; ++o) {
        double const* x = in + o * C;
        double* y = out + o * R;
        for (size_t i = 0; i < R; ++i) {
            double s = 0.0;
            for (size_t j = 0; j < C; ++j)
                s += m[i][j] * x[j];
            y[i] = s;
        }
    }
}

////////////////////////////////////////////////////////////////////////////////
// the library kernels
////////////////////////////////////////////////////////////////////////////////
template <typename X>
BENCH_NOINLINE void lib_apply(linear_map3dp const& f_in, X const* in, X* out, size_t n)
{
    linear_map3dp const f = f_in;
    for (size_t o = 0; o < n; ++o)
        out[o] = apply(f, in[o]);
}

template <typename X>
BENCH_NOINLINE void lib_move(mvec3dp_e const& M_in, X const* in, X* out, size_t n)
{
    mvec3dp_e const M = M_in;
    for (size_t o = 0; o < n; ++o)
        out[o] = move3dp(in[o], M);
}

template <typename X, typename Y>
BENCH_NOINLINE void lib_project(camera3dp const& cam_in, X const* in, Y* out, size_t n)
{
    camera3dp const cam = cam_in;
    for (size_t o = 0; o < n; ++o)
        out[o] = project(cam, in[o]);
}

template <typename X, typename Y>
BENCH_NOINLINE void lib_back(camera3dp const& cam_in, X const* in, Y* out, size_t n)
{
    camera3dp const cam = cam_in;
    for (size_t o = 0; o < n; ++o)
        out[o] = back_project(cam, in[o]);
}

////////////////////////////////////////////////////////////////////////////////
// the classical forms of a rigid motion: R and t, the point map's blocks
////////////////////////////////////////////////////////////////////////////////
struct rigid {
    mat<3, 3> R;
    std::array<double, 3> t;
};

rigid rigid_of(mat<4, 4> const& A)
{
    rigid m{};
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j)
            m.R[i][j] = A[i][j];
        m.t[i] = A[i][3];
    }
    return m;
}

BENCH_NOINLINE void cl_rigid_points(rigid const& m_in, double const* in, double* out,
                                    size_t n)
{
    rigid const m = m_in;
    for (size_t o = 0; o < n; ++o) {
        double const* x = in + 4 * o;
        double* y = out + 4 * o;
        for (size_t i = 0; i < 3; ++i)
            y[i] = m.R[i][0] * x[0] + m.R[i][1] * x[1] + m.R[i][2] * x[2] + m.t[i] * x[3];
        y[3] = x[3];
    }
}

// a line (d, m) with m = p x d: (R d, R m + t x R d)
BENCH_NOINLINE void cl_rigid_lines(rigid const& m_in, double const* in, double* out,
                                   size_t n)
{
    rigid const m = m_in;
    for (size_t o = 0; o < n; ++o) {
        double const* x = in + 6 * o;
        double* y = out + 6 * o;
        double d[3], mm[3];
        for (size_t i = 0; i < 3; ++i) {
            d[i] = m.R[i][0] * x[0] + m.R[i][1] * x[1] + m.R[i][2] * x[2];
            mm[i] = m.R[i][0] * x[3] + m.R[i][1] * x[4] + m.R[i][2] * x[5];
        }
        y[0] = d[0];
        y[1] = d[1];
        y[2] = d[2];
        y[3] = mm[0] + m.t[1] * d[2] - m.t[2] * d[1];
        y[4] = mm[1] + m.t[2] * d[0] - m.t[0] * d[2];
        y[5] = mm[2] + m.t[0] * d[1] - m.t[1] * d[0];
    }
}

// a plane n . p + w = 0: (R n, w - (R n) . t)
BENCH_NOINLINE void cl_rigid_planes(rigid const& m_in, double const* in, double* out,
                                    size_t n)
{
    rigid const m = m_in;
    for (size_t o = 0; o < n; ++o) {
        double const* x = in + 4 * o;
        double* y = out + 4 * o;
        for (size_t i = 0; i < 3; ++i)
            y[i] = m.R[i][0] * x[0] + m.R[i][1] * x[1] + m.R[i][2] * x[2];
        y[3] = x[3] - (y[0] * m.t[0] + y[1] * m.t[1] + y[2] * m.t[2]);
    }
}

////////////////////////////////////////////////////////////////////////////////
// the classical setup of a 4 x 4 map: its line matrix (compound) and its plane matrix
// (cofactors), by minors
////////////////////////////////////////////////////////////////////////////////

// the sorted index pairs of 0..3; the library's line components e41, e42, e43, e23,
// e31, e12 as (sorted pair, sign): e41 = -e14 and so on
constexpr size_t pr[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
constexpr size_t lp_idx[6] = {2, 4, 5, 3, 1, 0};
constexpr double lp_sgn[6] = {-1.0, -1.0, -1.0, 1.0, -1.0, 1.0};

// the 3 x 3 minors by Laplace along the first row of the sorted triple rows {r0, r1,
// r2}, from the 2 x 2 minors of rows {r1, r2}; triple k of the plane components e423,
// e431, e412, e321 is the sorted triple 3 - k, with the sign (-1)^k
constexpr size_t tri[4][3] = {{0, 1, 2}, {0, 1, 3}, {0, 2, 3}, {1, 2, 3}};

constexpr size_t pair_index(size_t a, size_t b) // a < b
{
    return a == 0 ? b - 1 : (a == 1 ? b + 1 : 5);
}

struct cl_map {
    mat<4, 4> A;
    mat<6, 6> C2;
    mat<4, 4> C3;
    double det;
};

inline cl_map cl_setup(mat<4, 4> const& A)
{
    cl_map r{};
    r.A = A;
    double M2[6][6];
    for (size_t rp = 0; rp < 6; ++rp)
        for (size_t cp = 0; cp < 6; ++cp) {
            size_t const r0 = pr[rp][0], r1 = pr[rp][1];
            size_t const c0 = pr[cp][0], c1 = pr[cp][1];
            M2[rp][cp] = A[r0][c0] * A[r1][c1] - A[r0][c1] * A[r1][c0];
        }
    for (size_t i = 0; i < 6; ++i)
        for (size_t k = 0; k < 6; ++k)
            r.C2[i][k] = lp_sgn[i] * lp_sgn[k] * M2[lp_idx[i]][lp_idx[k]];
    double M3[4][4];
    for (size_t rt = 0; rt < 4; ++rt)
        for (size_t ct = 0; ct < 4; ++ct) {
            size_t const r0 = tri[rt][0];
            size_t const rr = pair_index(tri[rt][1], tri[rt][2]);
            size_t const c0 = tri[ct][0], c1 = tri[ct][1], c2 = tri[ct][2];
            M3[rt][ct] = A[r0][c0] * M2[rr][pair_index(c1, c2)] -
                         A[r0][c1] * M2[rr][pair_index(c0, c2)] +
                         A[r0][c2] * M2[rr][pair_index(c0, c1)];
        }
    for (size_t i = 0; i < 4; ++i)
        for (size_t k = 0; k < 4; ++k) {
            double const s = ((i + k) % 2 == 0) ? 1.0 : -1.0;
            r.C3[i][k] = s * M3[3 - i][3 - k];
        }
    r.det = A[0][0] * r.C3[0][0] + A[0][1] * r.C3[0][1] + A[0][2] * r.C3[0][2] +
            A[0][3] * r.C3[0][3];
    return r;
}

// the inverse written plainly: A^-1 = adj(A) / det from the cofactors, then its own
// line and plane matrices by minors again
inline cl_map cl_inverse_plain(mat<4, 4> const& A)
{
    cl_map const f = cl_setup(A);
    double const s = 1.0 / f.det;
    mat<4, 4> inv{};
    for (size_t i = 0; i < 4; ++i)
        for (size_t j = 0; j < 4; ++j)
            inv[i][j] = f.C3[j][i] * s;
    return cl_setup(inv);
}

// the inverse by the identities, reusing the prepared map's minors: the cofactor matrix
// C3 is det A^-T, so A^-1 = C3^T / det; the inverse's plane matrix is A^T / det; the
// compound preserves the Plucker form Omega up to det, so its inverse is
// Omega C2^T Omega / det
inline cl_map cl_inverse_identities(cl_map const& f)
{
    cl_map r{};
    double const s = 1.0 / f.det;
    for (size_t i = 0; i < 4; ++i)
        for (size_t j = 0; j < 4; ++j) {
            r.A[i][j] = f.C3[j][i] * s;
            r.C3[i][j] = f.A[j][i] * s;
        }
    for (size_t i = 0; i < 6; ++i)
        for (size_t k = 0; k < 6; ++k)
            r.C2[i][k] = f.C2[(k + 3) % 6][(i + 3) % 6] * s;
    r.det = s;
    return r;
}

////////////////////////////////////////////////////////////////////////////////
// the classical camera: P, its line projection by minors, the ray of a pixel from the
// left block's inverse and the center, the plane of an image line P^T l
////////////////////////////////////////////////////////////////////////////////
struct cl_cam {
    mat<3, 4> P;
    mat<3, 6> PL;
    mat<6, 3> ray;
    mat<4, 3> Pt;
    std::array<double, 4> C;
};

// the image line components e31, e32, e12 as ordered pairs
constexpr size_t ip[3][2] = {{2, 0}, {2, 1}, {0, 1}};
// the library's line components as ordered pairs of 0..3
constexpr size_t lb[6][2] = {{3, 0}, {3, 1}, {3, 2}, {1, 2}, {2, 0}, {0, 1}};

inline cl_cam cl_camera(mat<3, 4> const& P_in)
{
    cl_cam c{};
    // the sign: the left block's determinant positive
    double const d0 = P_in[0][0] * (P_in[1][1] * P_in[2][2] - P_in[1][2] * P_in[2][1]) -
                      P_in[0][1] * (P_in[1][0] * P_in[2][2] - P_in[1][2] * P_in[2][0]) +
                      P_in[0][2] * (P_in[1][0] * P_in[2][1] - P_in[1][1] * P_in[2][0]);
    double const sg = d0 < 0.0 ? -1.0 : 1.0;
    for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 4; ++j)
            c.P[i][j] = sg * P_in[i][j];
    mat<3, 4> const& P = c.P;
    for (size_t i = 0; i < 3; ++i)
        for (size_t k = 0; k < 6; ++k) {
            size_t const p = ip[i][0], q = ip[i][1];
            size_t const a = lb[k][0], b = lb[k][1];
            c.PL[i][k] = P[p][a] * P[q][b] - P[q][a] * P[p][b];
        }
    // M^-1 = adj(M) / det(M)
    double const dm = sg * d0;
    double const s = 1.0 / dm;
    mat<3, 3> Mi{};
    for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 3; ++j) {
            size_t const r0 = (j + 1) % 3, r1 = (j + 2) % 3;
            size_t const k0 = (i + 1) % 3, k1 = (i + 2) % 3;
            Mi[i][j] = (P[r0][k0] * P[r1][k1] - P[r0][k1] * P[r1][k0]) * s;
        }
    // the center C = -M^-1 p4
    double C[3];
    for (size_t i = 0; i < 3; ++i)
        C[i] = -(Mi[i][0] * P[0][3] + Mi[i][1] * P[1][3] + Mi[i][2] * P[2][3]);
    c.C = {C[0], C[1], C[2], 1.0};
    for (size_t j = 0; j < 3; ++j) {
        c.ray[0][j] = Mi[0][j];
        c.ray[1][j] = Mi[1][j];
        c.ray[2][j] = Mi[2][j];
        c.ray[3][j] = C[1] * Mi[2][j] - C[2] * Mi[1][j];
        c.ray[4][j] = C[2] * Mi[0][j] - C[0] * Mi[2][j];
        c.ray[5][j] = C[0] * Mi[1][j] - C[1] * Mi[0][j];
    }
    for (size_t i = 0; i < 4; ++i)
        for (size_t j = 0; j < 3; ++j)
            c.Pt[i][j] = P[j][i];
    return c;
}

////////////////////////////////////////////////////////////////////////////////
// the setup kernels: one map per entry
////////////////////////////////////////////////////////////////////////////////
BENCH_NOINLINE void lib_setup_map(mat<4, 4> const* A, linear_map3dp* out, size_t n)
{
    for (size_t o = 0; o < n; ++o)
        out[o] = linear_map3dp(A[o]);
}
BENCH_NOINLINE void cl_setup_map(mat<4, 4> const* A, cl_map* out, size_t n)
{
    for (size_t o = 0; o < n; ++o)
        out[o] = cl_setup(A[o]);
}
BENCH_NOINLINE void cl_setup_map_null(mat<4, 4> const* A, cl_map* out, size_t n)
{
    for (size_t o = 0; o < n; ++o)
        out[o] = cl_setup(A[o]);
}
BENCH_NOINLINE void lib_setup_inverse(linear_map3dp const* f, linear_map3dp* out,
                                      size_t n)
{
    for (size_t o = 0; o < n; ++o)
        out[o] = inverse(f[o]);
}
BENCH_NOINLINE void cl_setup_inverse_plain(mat<4, 4> const* A, cl_map* out, size_t n)
{
    for (size_t o = 0; o < n; ++o)
        out[o] = cl_inverse_plain(A[o]);
}
BENCH_NOINLINE void cl_setup_inverse_id(cl_map const* f, cl_map* out, size_t n)
{
    for (size_t o = 0; o < n; ++o)
        out[o] = cl_inverse_identities(f[o]);
}
BENCH_NOINLINE void lib_setup_camera(mat<3, 4> const* P, camera3dp* out, size_t n)
{
    for (size_t o = 0; o < n; ++o)
        out[o] = camera3dp(P[o]);
}
BENCH_NOINLINE void cl_setup_camera(mat<3, 4> const* P, cl_cam* out, size_t n)
{
    for (size_t o = 0; o < n; ++o)
        out[o] = cl_camera(P[o]);
}
BENCH_NOINLINE void lib_setup_motor(mvec3dp_e const* M, linear_map3dp* out, size_t n)
{
    for (size_t o = 0; o < n; ++o)
        out[o] = linear_map3dp(M[o]);
}
BENCH_NOINLINE void cl_setup_motor(mvec3dp_e const* M, rigid* out, size_t n)
{
    for (size_t o = 0; o < n; ++o)
        out[o] = rigid_of(motion_matrix(M[o]));
}

////////////////////////////////////////////////////////////////////////////////
// E: the Helmert transformation, the projection onto a tangent plane
////////////////////////////////////////////////////////////////////////////////
BENCH_NOINLINE void lib_helmert(helmert_transform const& t_in, vec3dp const* X,
                                vec3dp* out, size_t n)
{
    helmert_transform const t = t_in;
    for (size_t o = 0; o < n; ++o)
        out[o] = helmert_apply(X[o], t);
}
BENCH_NOINLINE void lib_project_local(azimuthal_map const& m_in, vec3dp const* X,
                                      vec2d* out, size_t n)
{
    azimuthal_map const m = m_in;
    for (size_t o = 0; o < n; ++o)
        out[o] = project(m, to_local(m, X[o]));
}
BENCH_NOINLINE void lib_project_camera(camera3dp const& c_in, vec3dp const* X, vec2d* out,
                                       size_t n)
{
    camera3dp const c = c_in;
    for (size_t o = 0; o < n; ++o)
        out[o] = to_vec2d(project(c, X[o]));
}
// into the local frame, then (p_u C - c_u P) dehomogenized
BENCH_NOINLINE void cl_project_local(rigid const& r_in, std::array<double, 4> const& C_in,
                                     double const* x, vec2d* out, size_t n)
{
    rigid const r = r_in;
    std::array<double, 4> const C = C_in;
    for (size_t o = 0; o < n; ++o, x += 4) {
        double p[3];
        for (size_t i = 0; i < 3; ++i)
            p[i] = r.R[i][0] * x[0] + r.R[i][1] * x[1] + r.R[i][2] * x[2] + r.t[i] * x[3];
        double const k = 1.0 / (p[2] * C[3] - C[2] * x[3]);
        out[o] = vec2d{k * (p[2] * C[0] - C[2] * p[0]), k * (p[2] * C[1] - C[2] * p[1])};
    }
}
BENCH_NOINLINE void cl_project_matrix(mat<3, 4> const& P_in, double const* x, vec2d* out,
                                      size_t n)
{
    mat<3, 4> const P = P_in;
    for (size_t o = 0; o < n; ++o, x += 4) {
        double y[3];
        for (size_t i = 0; i < 3; ++i)
            y[i] = P[i][0] * x[0] + P[i][1] * x[1] + P[i][2] * x[2] + P[i][3] * x[3];
        double const k = 1.0 / y[2];
        out[o] = vec2d{k * y[0], k * y[1]};
    }
}

////////////////////////////////////////////////////////////////////////////////
// components, agreement, timing
////////////////////////////////////////////////////////////////////////////////
std::vector<double> comps(std::vector<vec2d> const& v)
{
    std::vector<double> r;
    for (auto const& x : v)
        r.insert(r.end(), {x.x, x.y});
    return r;
}
std::vector<double> comps(std::vector<vec3dp> const& v)
{
    std::vector<double> r;
    for (auto const& x : v)
        r.insert(r.end(), {x.x, x.y, x.z, x.w});
    return r;
}
std::vector<double> comps(std::vector<bivec3dp> const& v)
{
    std::vector<double> r;
    for (auto const& x : v)
        r.insert(r.end(), {x.vx, x.vy, x.vz, x.mx, x.my, x.mz});
    return r;
}
std::vector<double> comps(std::vector<trivec3dp> const& v)
{
    std::vector<double> r;
    for (auto const& x : v)
        r.insert(r.end(), {x.x, x.y, x.z, x.w});
    return r;
}
std::vector<double> comps(std::vector<vec2dp> const& v)
{
    std::vector<double> r;
    for (auto const& x : v)
        r.insert(r.end(), {x.x, x.y, x.z});
    return r;
}
std::vector<double> comps(std::vector<bivec2dp> const& v)
{
    std::vector<double> r;
    for (auto const& x : v)
        r.insert(r.end(), {x.x, x.y, x.z});
    return r;
}

// the largest difference relative to the largest entry of b, after scaling b by the
// common factor read off its largest entry (proportional = true)
double disagreement(std::vector<double> const& a, std::vector<double> const& b,
                    bool proportional = false)
{
    size_t km = 0;
    double bmax = 0.0;
    for (size_t k = 0; k < b.size(); ++k)
        if (std::abs(b[k]) > bmax) {
            bmax = std::abs(b[k]);
            km = k;
        }
    double const s = proportional ? a[km] / b[km] : 1.0;
    double d = 0.0;
    for (size_t k = 0; k < b.size(); ++k)
        d = std::max(d, std::abs(a[k] - s * b[k]));
    return d / (std::abs(s) * bmax);
}

int failures = 0;
void agree(std::string const& what, double d, double tol = 1e-12)
{
    bool const ok = d < tol;
    if (!ok) ++failures;
    fmt::println("  agree  {:<44} {:9.2e}  {}", what, d, ok ? "ok" : "DISAGREE");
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
double fastest(std::vector<double> const& v)
{
    return *std::min_element(v.begin(), v.end());
}

// time the arms interleaved, trial by trial; the first arm is the reference
void time_group(std::string const& title, std::vector<arm>& arms, size_t per_pass,
                int passes)
{
    for (int t = 0; t < n_trials; ++t)
        for (auto& a : arms) {
            auto const t0 = clk::now();
            for (int p = 0; p < passes; ++p)
                a.run();
            double const ns =
                std::chrono::duration<double, std::nano>(clk::now() - t0).count();
            a.ns.push_back(ns / (double(passes) * double(per_pass)));
        }
    double const ref = median(arms[0].ns);
    fmt::println("\n{}", title);
    fmt::println("  {:<44} {:>9} {:>9} {:>8}", "arm", "median ns", "fastest", "ratio");
    for (auto const& a : arms)
        fmt::println("  {:<44} {:9.2f} {:9.2f} {:8.2f}", a.name, median(a.ns),
                     fastest(a.ns), median(a.ns) / ref);
}

} // namespace

int main()
{
    lcg g{20261223};

    // ---- data ---------------------------------------------------------------------
    // a regular general map: 2 Id + 0.5 random
    auto draw_map = [&] {
        mat<4, 4> A{};
        for (size_t i = 0; i < 4; ++i)
            for (size_t j = 0; j < 4; ++j)
                A[i][j] = (i == j ? 2.0 : 0.0) + 0.5 * g.next();
        return A;
    };
    auto draw_motor = [&] {
        return rexp(bivec3dp{g.next(), g.next(), g.next(), g.next(), g.next(), g.next()});
    };

    mat<4, 4> const A = draw_map();
    linear_map3dp const f(A);
    cl_map const cf = cl_setup(A);

    std::vector<vec3dp> pts(n_obj), pts_out(n_obj);
    std::vector<bivec3dp> lns(n_obj), lns_out(n_obj);
    std::vector<trivec3dp> pls(n_obj), pls_out(n_obj);
    for (size_t o = 0; o < n_obj; ++o) {
        pts[o] = vec3dp{g.next(), g.next(), g.next(), 1.0};
        lns[o] = bivec3dp{g.next(), g.next(), g.next(), g.next(), g.next(), g.next()};
        pls[o] = trivec3dp{g.next(), g.next(), g.next(), g.next()};
    }
    std::vector<double> const pts_c = comps(pts), lns_c = comps(lns), pls_c = comps(pls);
    std::vector<double> o4(4 * n_obj), o6(6 * n_obj), o3(3 * n_obj);

    fmt::println("ga_bench_linear_maps: {} objects per pass, {} maps per setup pass, {} "
                 "trials, the median",
                 n_obj, n_maps, n_trials);
    fmt::println("\nagreement before timing (relative to the largest entry):");

    // ---- A: a general map ------------------------------------------------------
    lib_apply(f, pts.data(), pts_out.data(), n_obj);
    cl_apply(cf.A, pts_c.data(), o4.data(), n_obj);
    agree("A point: apply against the 4 x 4 matrix", disagreement(comps(pts_out), o4));
    lib_apply(f, lns.data(), lns_out.data(), n_obj);
    cl_apply(cf.C2, lns_c.data(), o6.data(), n_obj);
    agree("A line: apply against the compound", disagreement(comps(lns_out), o6));
    lib_apply(f, pls.data(), pls_out.data(), n_obj);
    cl_apply(cf.C3, pls_c.data(), o4.data(), n_obj);
    agree("A plane: apply against the cofactors", disagreement(comps(pls_out), o4));
    agree("A det", std::abs(f.det() - cf.det) / std::abs(cf.det));

    // ---- B: a rigid motion -----------------------------------------------------
    mvec3dp_e const M = draw_motor();
    linear_map3dp const fM(M);
    rigid const rm = rigid_of(motion_matrix(M));
    std::vector<vec3dp> pts_mv(n_obj);
    std::vector<bivec3dp> lns_mv(n_obj);
    std::vector<trivec3dp> pls_mv(n_obj);
    lib_move(M, pts.data(), pts_mv.data(), n_obj);
    lib_apply(fM, pts.data(), pts_out.data(), n_obj);
    cl_rigid_points(rm, pts_c.data(), o4.data(), n_obj);
    agree("B point: the map against move3dp",
          disagreement(comps(pts_out), comps(pts_mv)));
    agree("B point: R p + t w against move3dp", disagreement(o4, comps(pts_mv)));
    lib_move(M, lns.data(), lns_mv.data(), n_obj);
    lib_apply(fM, lns.data(), lns_out.data(), n_obj);
    cl_rigid_lines(rm, lns_c.data(), o6.data(), n_obj);
    agree("B line: the map against move3dp", disagreement(comps(lns_out), comps(lns_mv)));
    agree("B line: (R d, R m + t x R d) against move3dp",
          disagreement(o6, comps(lns_mv)));
    lib_move(M, pls.data(), pls_mv.data(), n_obj);
    lib_apply(fM, pls.data(), pls_out.data(), n_obj);
    cl_rigid_planes(rm, pls_c.data(), o4.data(), n_obj);
    agree("B plane: the map against move3dp",
          disagreement(comps(pls_out), comps(pls_mv)));
    agree("B plane: (R n, w - R n . t) against move3dp", disagreement(o4, comps(pls_mv)));

    // ---- C: a camera -----------------------------------------------------------
    camera3dp const cam(draw_motor(), 800.0, 780.0, 320.0, 240.0, 0.5);
    cl_cam const cc = cl_camera(cam.matrix());
    std::vector<vec2dp> pix(n_obj), pix_out(n_obj);
    std::vector<bivec2dp> ils(n_obj), ils_out(n_obj);
    for (size_t o = 0; o < n_obj; ++o) {
        pix[o] = vec2dp{320.0 + 300.0 * g.next(), 240.0 + 220.0 * g.next(), 1.0};
        ils[o] = bivec2dp{g.next(), g.next(), 400.0 * g.next()};
    }
    std::vector<double> const pix_c = comps(pix);
    // the classical arm takes an image line as its coefficients (a, b, c), a x + b y +
    // c w = 0: wdg(x, l) = (x l.y - y l.x - w l.z) e321, so (a, b, c) = (l.y, -l.x,
    // -l.z)
    std::vector<double> ils_c;
    for (auto const& l : ils)
        ils_c.insert(ils_c.end(), {l.y, -l.x, -l.z});
    lib_project(cam, pts.data(), pix_out.data(), n_obj);
    cl_apply(cc.P, pts_c.data(), o3.data(), n_obj);
    agree("C project a point: against P", disagreement(comps(pix_out), o3));
    lib_project(cam, lns.data(), ils_out.data(), n_obj);
    cl_apply(cc.PL, lns_c.data(), o3.data(), n_obj);
    agree("C project a line: against the 3 x 6 minors", disagreement(comps(ils_out), o3));
    lib_back(cam, pix.data(), lns_out.data(), n_obj);
    cl_apply(cc.ray, pix_c.data(), o6.data(), n_obj);
    agree("C a pixel's ray: against (M^-1 x, C x M^-1 x)",
          disagreement(comps(lns_out), o6, true));
    lib_back(cam, ils.data(), pls_out.data(), n_obj);
    cl_apply(cc.Pt, ils_c.data(), o4.data(), n_obj);
    agree("C an image line's plane: against P^T l",
          disagreement(comps(pls_out), o4, true));
    {
        auto const C = center(cam);
        std::vector<double> const a{C.x, C.y, C.z, C.w};
        std::vector<double> const b(cc.C.begin(), cc.C.end());
        agree("C the center: against -M^-1 p4", disagreement(a, b, true));
    }

    // ---- D: the setup ----------------------------------------------------------
    std::vector<mat<4, 4>> As(n_maps);
    std::vector<mat<3, 4>> Ps(n_maps);
    std::vector<mvec3dp_e> Ms(n_maps);
    for (size_t o = 0; o < n_maps; ++o) {
        As[o] = draw_map();
        Ms[o] = draw_motor();
        Ps[o] = camera3dp(draw_motor(), 800.0, 780.0, 320.0, 240.0, 0.5).matrix();
    }
    std::vector<linear_map3dp> fs(n_maps), fs_out(n_maps);
    std::vector<cl_map> cfs(n_maps), cfs_out(n_maps);
    std::vector<camera3dp> cams(n_maps, cam);
    std::vector<cl_cam> ccs(n_maps);
    std::vector<rigid> rms(n_maps);
    lib_setup_map(As.data(), fs.data(), n_maps);
    cl_setup_map(As.data(), cfs.data(), n_maps);
    {
        double d = 0.0;
        for (size_t o = 0; o < n_maps; ++o) {
            auto const g2 = grade_matrix<2>(fs[o]);
            auto const g3 = grade_matrix<3>(fs[o]);
            for (size_t i = 0; i < 6; ++i)
                for (size_t k = 0; k < 6; ++k)
                    d = std::max(d, std::abs(g2[i][k] - cfs[o].C2[i][k]));
            for (size_t i = 0; i < 4; ++i)
                for (size_t k = 0; k < 4; ++k)
                    d = std::max(d, std::abs(g3[i][k] - cfs[o].C3[i][k]));
        }
        agree("D the line and plane matrices, 256 maps", d);
    }
    {
        lib_setup_inverse(fs.data(), fs_out.data(), n_maps);
        std::vector<cl_map> plain(n_maps);
        cl_setup_inverse_plain(As.data(), plain.data(), n_maps);
        cl_setup_inverse_id(cfs.data(), cfs_out.data(), n_maps);
        double dp = 0.0, di = 0.0;
        for (size_t o = 0; o < n_maps; ++o) {
            auto const g1 = grade_matrix<1>(fs_out[o]);
            auto const g2 = grade_matrix<2>(fs_out[o]);
            auto const g3 = grade_matrix<3>(fs_out[o]);
            for (cl_map const* c : {&plain[o], &cfs_out[o]}) {
                double& d = (c == &plain[o]) ? dp : di;
                for (size_t i = 0; i < 4; ++i)
                    for (size_t k = 0; k < 4; ++k) {
                        d = std::max(d, std::abs(g1[i][k] - c->A[i][k]));
                        d = std::max(d, std::abs(g3[i][k] - c->C3[i][k]));
                    }
                for (size_t i = 0; i < 6; ++i)
                    for (size_t k = 0; k < 6; ++k)
                        d = std::max(d, std::abs(g2[i][k] - c->C2[i][k]));
            }
        }
        agree("D the inverse, written plainly", dp);
        agree("D the inverse, by the identities", di);
    }
    {
        lib_setup_camera(Ps.data(), cams.data(), n_maps);
        cl_setup_camera(Ps.data(), ccs.data(), n_maps);
        double d = 0.0;
        for (size_t o = 0; o < n_maps; ++o) {
            auto const P = cams[o].matrix();
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 4; ++j)
                    d = std::max(d, std::abs(P[i][j] - ccs[o].P[i][j]) / 800.0);
        }
        agree("D the camera's signed P", d);
    }
    {
        lib_setup_motor(Ms.data(), fs_out.data(), n_maps);
        cl_setup_motor(Ms.data(), rms.data(), n_maps);
        double d = 0.0;
        for (size_t o = 0; o < n_maps; ++o)
            for (size_t i = 0; i < 3; ++i) {
                auto const xyz = [&](size_t j) {
                    vec3dp const& v = fs_out[o].vec_image(j);
                    return i == 0 ? v.x : (i == 1 ? v.y : v.z);
                };
                d = std::max(d, std::abs(xyz(3) - rms[o].t[i]));
                for (size_t j = 0; j < 3; ++j)
                    d = std::max(d, std::abs(xyz(j) - rms[o].R[i][j]));
            }
        agree("D a motor's map against motion_matrix", d);
    }

    // ---- E: two maps of geodesy --------------------------------------------------
    helmert7 h{};
    h.tx = 598.1, h.ty = 73.7, h.tz = 418.2;
    h.rx = 9.8e-7, h.ry = 2.2e-7, h.rz = -1.19e-5, h.ds = 6.7e-6;
    helmert_transform const ht = helmert_transform_position_vector(h);
    linear_map3dp const hf = to_linear_map(ht);
    rigid hr = rigid_of(motion_matrix(ht.M));
    for (auto& row : hr.R)
        for (double& x : row)
            x *= ht.scale;
    azimuthal_map const am = make_azimuthal_map(geo_pos{deg2rad(50.0), deg2rad(8.5), 0.0},
                                                azimuthal::gnomonic);
    camera3dp const ac = to_camera(am);
    rigid const to_station = rigid_of(motion_matrix(rrev(am.M)));
    std::array<double, 4> const aC{am.C.x, am.C.y, am.C.z, am.C.w};
    mat<3, 4> const aP = ac.matrix();
    std::vector<vec3dp> ecef(n_obj), ecef_out(n_obj), ecef_ref(n_obj);
    std::vector<vec2d> map_out(n_obj), map_ref(n_obj);
    for (auto& X : ecef)
        X = geo_to_ecef(geo_pos{deg2rad(50.0 + 3.0 * g.next()),
                                deg2rad(8.5 + 4.0 * g.next()), 500.0 * g.next()});
    std::vector<double> const ecef_c = comps(ecef);
    lib_helmert(ht, ecef.data(), ecef_ref.data(), n_obj);
    lib_apply(hf, ecef.data(), ecef_out.data(), n_obj);
    cl_rigid_points(hr, ecef_c.data(), o4.data(), n_obj);
    agree("E Helmert: the map against helmert_apply",
          disagreement(comps(ecef_out), comps(ecef_ref)));
    agree("E Helmert: R p + t against helmert_apply", disagreement(o4, comps(ecef_ref)));
    lib_project_local(am, ecef.data(), map_ref.data(), n_obj);
    lib_project_camera(ac, ecef.data(), map_out.data(), n_obj);
    agree("E projection: the camera against to_local, project",
          disagreement(comps(map_out), comps(map_ref)));
    cl_project_local(to_station, aC, ecef_c.data(), map_out.data(), n_obj);
    agree("E projection: R p + t, p_u C - c_u P",
          disagreement(comps(map_out), comps(map_ref)));
    cl_project_matrix(aP, ecef_c.data(), map_out.data(), n_obj);
    agree("E projection: the 3 x 4 matrix", disagreement(comps(map_out), comps(map_ref)));

    if (failures > 0) {
        fmt::println("\n{} disagreement(s): nothing timed", failures);
        return EXIT_FAILURE;
    }

    // ---- timing ----------------------------------------------------------------
    int const passes = 400;
    {
        std::vector<arm> arms{
            {"classical 4 x 4", [&] { cl_apply(cf.A, pts_c.data(), o4.data(), n_obj); }},
            {"null control",
             [&] { cl_apply_null(cf.A, pts_c.data(), o4.data(), n_obj); }},
            {"apply(f, point)",
             [&] { lib_apply(f, pts.data(), pts_out.data(), n_obj); }}};
        time_group("A  a general map: a point", arms, n_obj, passes);
    }
    {
        std::vector<arm> arms{
            {"classical 6 x 6 compound",
             [&] { cl_apply(cf.C2, lns_c.data(), o6.data(), n_obj); }},
            {"null control",
             [&] { cl_apply_null(cf.C2, lns_c.data(), o6.data(), n_obj); }},
            {"apply(f, line)", [&] { lib_apply(f, lns.data(), lns_out.data(), n_obj); }}};
        time_group("A  a general map: a line", arms, n_obj, passes);
    }
    {
        std::vector<arm> arms{
            {"classical 4 x 4 cofactors",
             [&] { cl_apply(cf.C3, pls_c.data(), o4.data(), n_obj); }},
            {"null control",
             [&] { cl_apply_null(cf.C3, pls_c.data(), o4.data(), n_obj); }},
            {"apply(f, plane)",
             [&] { lib_apply(f, pls.data(), pls_out.data(), n_obj); }}};
        time_group("A  a general map: a plane", arms, n_obj, passes);
    }
    {
        std::vector<arm> arms{
            {"classical R p + t w",
             [&] { cl_rigid_points(rm, pts_c.data(), o4.data(), n_obj); }},
            {"classical 4 x 4", [&] { cl_apply(cf.A, pts_c.data(), o4.data(), n_obj); }},
            {"apply(linear_map3dp(M), point)",
             [&] { lib_apply(fM, pts.data(), pts_out.data(), n_obj); }},
            {"move3dp(point, M)", [&] { lib_move(M, pts.data(), pts_mv.data(), n_obj); }},
            {"move3dp(all the points, M)",
             [&] {
                 auto const v = move3dp(pts, M);
                 pts_mv.back() = v.back();
             }},
            {"classical, into a new vector", [&] {
                 std::vector<double> v(4 * n_obj);
                 cl_rigid_points(rm, pts_c.data(), v.data(), n_obj);
                 o4.back() = v.back();
             }}};
        time_group("B  a motion: a point", arms, n_obj, passes);
    }
    {
        std::vector<arm> arms{
            {"classical (R d, R m + t x R d)",
             [&] { cl_rigid_lines(rm, lns_c.data(), o6.data(), n_obj); }},
            {"classical 6 x 6", [&] { cl_apply(cf.C2, lns_c.data(), o6.data(), n_obj); }},
            {"apply(linear_map3dp(M), line)",
             [&] { lib_apply(fM, lns.data(), lns_out.data(), n_obj); }},
            {"move3dp(line, M)", [&] { lib_move(M, lns.data(), lns_mv.data(), n_obj); }},
            {"move3dp(all the lines, M)",
             [&] {
                 auto const v = move3dp(lns, M);
                 lns_mv.back() = v.back();
             }},
            {"classical, into a new vector", [&] {
                 std::vector<double> v(6 * n_obj);
                 cl_rigid_lines(rm, lns_c.data(), v.data(), n_obj);
                 o6.back() = v.back();
             }}};
        time_group("B  a motion: a line", arms, n_obj, passes);
    }
    {
        std::vector<arm> arms{
            {"classical (R n, w - R n . t)",
             [&] { cl_rigid_planes(rm, pls_c.data(), o4.data(), n_obj); }},
            {"classical 4 x 4", [&] { cl_apply(cf.C3, pls_c.data(), o4.data(), n_obj); }},
            {"apply(linear_map3dp(M), plane)",
             [&] { lib_apply(fM, pls.data(), pls_out.data(), n_obj); }},
            {"move3dp(plane, M)", [&] { lib_move(M, pls.data(), pls_mv.data(), n_obj); }},
            {"move3dp(all the planes, M)",
             [&] {
                 auto const v = move3dp(pls, M);
                 pls_mv.back() = v.back();
             }},
            {"classical, into a new vector", [&] {
                 std::vector<double> v(4 * n_obj);
                 cl_rigid_planes(rm, pls_c.data(), v.data(), n_obj);
                 o4.back() = v.back();
             }}};
        time_group("B  a motion: a plane", arms, n_obj, passes);
    }
    {
        std::vector<arm> arms{
            {"classical 3 x 4", [&] { cl_apply(cc.P, pts_c.data(), o3.data(), n_obj); }},
            {"null control",
             [&] { cl_apply_null(cc.P, pts_c.data(), o3.data(), n_obj); }},
            {"project(cam, point)",
             [&] { lib_project(cam, pts.data(), pix_out.data(), n_obj); }}};
        time_group("C  a camera: project a point", arms, n_obj, passes);
    }
    {
        std::vector<arm> arms{
            {"classical 3 x 6", [&] { cl_apply(cc.PL, lns_c.data(), o3.data(), n_obj); }},
            {"null control",
             [&] { cl_apply_null(cc.PL, lns_c.data(), o3.data(), n_obj); }},
            {"project(cam, line)",
             [&] { lib_project(cam, lns.data(), ils_out.data(), n_obj); }}};
        time_group("C  a camera: project a line", arms, n_obj, passes);
    }
    {
        std::vector<arm> arms{
            {"classical 6 x 3",
             [&] { cl_apply(cc.ray, pix_c.data(), o6.data(), n_obj); }},
            {"null control",
             [&] { cl_apply_null(cc.ray, pix_c.data(), o6.data(), n_obj); }},
            {"back_project(cam, pixel)",
             [&] { lib_back(cam, pix.data(), lns_out.data(), n_obj); }}};
        time_group("C  a camera: a pixel's ray", arms, n_obj, passes);
    }
    {
        std::vector<arm> arms{
            {"classical P^T l", [&] { cl_apply(cc.Pt, ils_c.data(), o4.data(), n_obj); }},
            {"null control",
             [&] { cl_apply_null(cc.Pt, ils_c.data(), o4.data(), n_obj); }},
            {"back_project(cam, image line)",
             [&] { lib_back(cam, ils.data(), pls_out.data(), n_obj); }}};
        time_group("C  a camera: an image line's plane", arms, n_obj, passes);
    }

    int const setup_passes = 200;
    {
        std::vector<arm> arms{
            {"classical line and plane matrices by minors",
             [&] { cl_setup_map(As.data(), cfs.data(), n_maps); }},
            {"null control", [&] { cl_setup_map_null(As.data(), cfs.data(), n_maps); }},
            {"linear_map3dp(A)", [&] { lib_setup_map(As.data(), fs.data(), n_maps); }}};
        time_group("D  setup: a general map", arms, n_maps, setup_passes);
    }
    {
        std::vector<arm> arms{
            {"classical by the identities",
             [&] { cl_setup_inverse_id(cfs.data(), cfs_out.data(), n_maps); }},
            {"classical plainly",
             [&] { cl_setup_inverse_plain(As.data(), cfs_out.data(), n_maps); }},
            {"inverse(f)", [&] { lib_setup_inverse(fs.data(), fs_out.data(), n_maps); }}};
        time_group("D  setup: the inverse with its line and plane matrices", arms, n_maps,
                   setup_passes);
    }
    {
        std::vector<arm> arms{
            {"classical P, 3 x 6, ray, P^T, center",
             [&] { cl_setup_camera(Ps.data(), ccs.data(), n_maps); }},
            {"camera3dp(P)", [&] { lib_setup_camera(Ps.data(), cams.data(), n_maps); }}};
        time_group("D  setup: a camera", arms, n_maps, setup_passes);
    }
    {
        std::vector<arm> arms{{"motion_matrix(M): R and t",
                               [&] { cl_setup_motor(Ms.data(), rms.data(), n_maps); }},
                              {"linear_map3dp(M)", [&] {
                                   lib_setup_motor(Ms.data(), fs_out.data(), n_maps);
                               }}};
        time_group("D  setup: a motor's map", arms, n_maps, setup_passes);
    }

    {
        std::vector<arm> arms{
            {"classical R p + t, the scale in R",
             [&] { cl_rigid_points(hr, ecef_c.data(), o4.data(), n_obj); }},
            {"helmert_apply(X, t)",
             [&] { lib_helmert(ht, ecef.data(), ecef_out.data(), n_obj); }},
            {"apply(to_linear_map(t), X)",
             [&] { lib_apply(hf, ecef.data(), ecef_out.data(), n_obj); }}};
        time_group("E  a Helmert transformation", arms, n_obj, passes);
    }
    {
        std::vector<arm> arms{
            {"classical R p + t, p_u C - c_u P",
             [&] {
                 cl_project_local(to_station, aC, ecef_c.data(), map_out.data(), n_obj);
             }},
            {"classical 3 x 4 matrix",
             [&] { cl_project_matrix(aP, ecef_c.data(), map_out.data(), n_obj); }},
            {"project(m, to_local(m, X))",
             [&] { lib_project_local(am, ecef.data(), map_ref.data(), n_obj); }},
            {"project(to_camera(m), X)",
             [&] { lib_project_camera(ac, ecef.data(), map_ref.data(), n_obj); }}};
        time_group("E  the projection onto a tangent plane, from ECEF", arms, n_obj,
                   passes);
    }

    // a checksum the optimizer must keep
    double sum = 0.0;
    for (double x : o4)
        sum += x;
    for (auto const& x : fs_out)
        sum += x.det();
    fmt::println("\nchecksum {:.6e}", sum);
    return 0;
}
