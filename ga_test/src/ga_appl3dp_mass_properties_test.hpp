// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <algorithm> // std::max, std::minmax, std::swap
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numbers>
#include <utility>
#include <vector>

#include "ga/ga_ega.hpp"
#include "ga/ga_pga.hpp"

/////////////////////////////////////////////////////////////////////////////////////////
// The mass properties of a closed triangle mesh (get_mesh_inertia, make_body_from_mesh):
// polyhedra against their closed forms, the signed tetrahedra against Routh's
// equimomental point masses, the convergence to the sphere and the cylinder, a mesh far
// from the origin, a cavity. The refusals are in ga_appl3dp_preconditions_test.hpp.
/////////////////////////////////////////////////////////////////////////////////////////

namespace mass_props {

using hd::ga::value_t;
using hd::ga::vec3d;
using hd::ga::vec3dp;
using hd::ga::pga::Inertia3dp;

struct mesh {
    std::vector<vec3d> v;
    std::vector<std::array<uint32_t, 3>> f;
};

// the box [o, o + (a, b, c)], its faces counter-clockwise seen from outside
inline mesh box(vec3d o, value_t a, value_t b, value_t c)
{
    mesh M;
    for (uint32_t i = 0; i < 8; ++i)
        M.v.push_back(o + vec3d{(i & 1) ? a : value_t(0), ((i >> 1) & 1) ? b : value_t(0),
                                ((i >> 2) & 1) ? c : value_t(0)});
    uint32_t const q[6][4] = {{0, 2, 3, 1}, {4, 5, 7, 6}, {0, 1, 5, 4},
                              {2, 6, 7, 3}, {0, 4, 6, 2}, {1, 3, 7, 5}};
    for (auto const& r : q) {
        M.f.push_back({r[0], r[1], r[2]});
        M.f.push_back({r[0], r[2], r[3]});
    }
    return M;
}

// every triangle the other way round: a closed mesh turned inside out
inline mesh reversed(mesh M)
{
    for (auto& t : M.f)
        std::swap(t[1], t[2]);
    return M;
}

// two meshes as one: the second's indices moved past the first's vertices
inline mesh joined(mesh A, mesh const& B)
{
    uint32_t const n = uint32_t(A.v.size());
    A.v.insert(A.v.end(), B.v.begin(), B.v.end());
    for (auto const& t : B.f)
        A.f.push_back({t[0] + n, t[1] + n, t[2] + n});
    return A;
}

inline mesh moved(mesh M, vec3d off)
{
    for (auto& x : M.v)
        x = x + off;
    return M;
}

// a tetrahedron in general position, its faces oriented outward
inline mesh tetrahedron()
{
    mesh M;
    M.v = {vec3d{0.3, -0.2, 0.1}, vec3d{1.4, 0.3, -0.2}, vec3d{0.2, 1.1, 0.4},
           vec3d{0.5, 0.4, 1.6}};
    M.f = {{0, 2, 1}, {0, 1, 3}, {0, 3, 2}, {1, 2, 3}};
    vec3d const g = value_t(0.25) * (M.v[0] + M.v[1] + M.v[2] + M.v[3]);
    for (auto& t : M.f) {
        value_t const s = value_t(hd::ga::ega::wdg(
            hd::ga::ega::wdg(M.v[t[0]] - g, M.v[t[1]] - g), M.v[t[2]] - g));
        if (s < 0) std::swap(t[1], t[2]);
    }
    return M;
}

// the documentation's example: the L in the x-y plane with the corners (0,0), (3,0),
// (3,1), (1,1), (1,3), (0,3), extruded over 0 <= z <= 1 -- the boxes 3 x 1 x 1 and
// 1 x 2 x 1 joined, 20 triangles
inline mesh l_bracket()
{
    mesh M;
    value_t const L[6][2] = {{0, 0}, {3, 0}, {3, 1}, {1, 1}, {1, 3}, {0, 3}};
    for (int z = 0; z < 2; ++z)
        for (auto const& q : L)
            M.v.push_back(vec3d{q[0], q[1], value_t(z)});
    uint32_t const fan[4][3] = {{0, 1, 2}, {0, 2, 3}, {0, 3, 4}, {0, 4, 5}};
    for (auto const& t : fan) {
        M.f.push_back({t[0], t[2], t[1]});             // bottom, facing -z
        M.f.push_back({6 + t[0], 6 + t[1], 6 + t[2]}); // top, facing +z
    }
    for (uint32_t i = 0; i < 6; ++i) {
        uint32_t const j = (i + 1) % 6;
        M.f.push_back({i, j, 6 + j});
        M.f.push_back({i, 6 + j, 6 + i});
    }
    return M;
}

// the unit sphere approximated: an icosahedron, each triangle split into four `level`
// times, the new vertices pushed onto the sphere
inline mesh icosphere(int level)
{
    value_t const t = (value_t(1) + std::sqrt(value_t(5))) / value_t(2);
    mesh M;
    M.v = {vec3d{-1, t, 0}, vec3d{1, t, 0}, vec3d{-1, -t, 0}, vec3d{1, -t, 0},
           vec3d{0, -1, t}, vec3d{0, 1, t}, vec3d{0, -1, -t}, vec3d{0, 1, -t},
           vec3d{t, 0, -1}, vec3d{t, 0, 1}, vec3d{-t, 0, -1}, vec3d{-t, 0, 1}};
    for (auto& x : M.v)
        x = (value_t(1) / std::sqrt(value_t(hd::ga::ega::dot(x, x)))) * x;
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
            vec3d m = value_t(0.5) * (M.v[a] + M.v[b]);
            m = (value_t(1) / std::sqrt(value_t(hd::ga::ega::dot(m, m)))) * m;
            M.v.push_back(m);
            return mid[k] = uint32_t(M.v.size() - 1);
        };
        std::vector<std::array<uint32_t, 3>> nf;
        for (auto const& f : M.f) {
            uint32_t const a = midpoint(f[0], f[1]), b = midpoint(f[1], f[2]),
                           c = midpoint(f[2], f[0]);
            nf.push_back({f[0], a, c});
            nf.push_back({f[1], b, a});
            nf.push_back({f[2], c, b});
            nf.push_back({a, b, c});
        }
        M.f = nf;
    }
    for (auto& f : M.f) // outward: the sphere's centre is the origin
        if (value_t(hd::ga::ega::wdg(hd::ga::ega::wdg(M.v[f[0]], M.v[f[1]]), M.v[f[2]])) <
            0)
            std::swap(f[1], f[2]);
    return M;
}

// a regular N-sided prism inscribed in the cylinder of radius r over 0 <= z <= h
inline mesh prism(uint32_t N, value_t r, value_t h)
{
    mesh M;
    for (int z = 0; z < 2; ++z)
        for (uint32_t k = 0; k < N; ++k) {
            value_t const phi =
                value_t(2) * std::numbers::pi_v<value_t> * value_t(k) / value_t(N);
            M.v.push_back(vec3d{r * std::cos(phi), r * std::sin(phi), value_t(z) * h});
        }
    for (uint32_t k = 1; k + 1 < N; ++k) {
        M.f.push_back({0, k + 1, k});         // bottom, facing -z
        M.f.push_back({N, N + k, N + k + 1}); // top, facing +z
    }
    for (uint32_t k = 0; k < N; ++k) {
        uint32_t const j = (k + 1) % N;
        M.f.push_back({k, j, N + j});
        M.f.push_back({k, N + j, N + k});
    }
    return M;
}

inline hd::ga::pga::mesh_mass_properties3dp props(mesh const& M, value_t density = 1)
{
    return hd::ga::pga::get_mesh_inertia(M.v, M.f, density);
}

// the largest difference of two inertia maps relative to the larger's largest entry
inline value_t map_diff(Inertia3dp<value_t> const& a, Inertia3dp<value_t> const& b)
{
    value_t d = 0, s = 0;
    for (size_t i = 0; i < 36; ++i) {
        d = std::max(d, std::abs(a.data[i] - b.data[i]));
        s = std::max({s, std::abs(a.data[i]), std::abs(b.data[i])});
    }
    return d / s;
}

// an inertia map about its centre from the mass and the tensor J (L = J omega)
inline Inertia3dp<value_t> map_of(value_t m, std::array<std::array<value_t, 3>, 3> J)
{
    Inertia3dp<value_t> I;
    auto v = I.view();
    for (size_t i = 0; i < 3; ++i) {
        v[i, 3 + i] = m;
        for (size_t j = 0; j < 3; ++j)
            v[3 + i, j] = J[i][j];
    }
    return I;
}

// the reference: every signed tetrahedron from the mesh's FIRST vertex replaced by
// Routh's equimomental point masses (V/20 at its four corners, 4V/5 at its centroid;
// NFCM Ex. 7-2.20), summed as the library's point inertia maps about their centre
struct routh_result {
    value_t mass{};
    vec3d center{};
    Inertia3dp<value_t> inertia{};
};

inline routh_result routh(mesh const& M, value_t density = 1)
{
    using hd::ga::ega::wdg;
    vec3d const O = M.v[0];
    std::vector<std::pair<value_t, vec3d>> pts;
    for (auto const& t : M.f) {
        vec3d const a = M.v[t[0]], b = M.v[t[1]], c = M.v[t[2]];
        value_t const m = density * value_t(wdg(wdg(a - O, b - O), c - O)) / value_t(6);
        for (vec3d const& x : {O, a, b, c})
            pts.push_back({m / value_t(20), x});
        pts.push_back({value_t(0.8) * m, value_t(0.25) * (O + a + b + c)});
    }
    routh_result r;
    vec3d first{};
    for (auto const& [m, x] : pts) {
        r.mass += m;
        first = first + m * x;
    }
    r.center = (value_t(1) / r.mass) * first;
    for (auto const& [m, x] : pts)
        r.inertia += hd::ga::pga::get_point_inertia(m, vec3dp(x - r.center, value_t(1)));
    return r;
}

// the inertia tensor about the centre summed the same way as the library, but about the
// ORIGIN: the reference point the library avoids (the falsifier of the far-mesh test)
inline std::array<value_t, 3> diagonal_about_origin(mesh const& M)
{
    using hd::ga::ega::wdg;
    value_t V = 0;
    vec3d F{};
    std::array<value_t, 3> S{};
    for (auto const& t : M.f) {
        vec3d const a = M.v[t[0]], b = M.v[t[1]], c = M.v[t[2]];
        value_t const vt = value_t(wdg(wdg(a, b), c)) / value_t(6);
        vec3d const s = a + b + c;
        V += vt;
        F = F + (value_t(0.25) * vt) * s;
        value_t const k = vt / value_t(20);
        S[0] += k * (a.x * a.x + b.x * b.x + c.x * c.x + s.x * s.x);
        S[1] += k * (a.y * a.y + b.y * b.y + c.y * c.y + s.y * s.y);
        S[2] += k * (a.z * a.z + b.z * b.z + c.z * c.z + s.z * s.z);
    }
    vec3d const d = (value_t(1) / V) * F;
    value_t const sx = S[0] - V * d.x * d.x, sy = S[1] - V * d.y * d.y,
                  sz = S[2] - V * d.z * d.z;
    return {sy + sz, sx + sz, sx + sy};
}

} // namespace mass_props


TEST_SUITE("PGA3DP: mass properties of a closed mesh")
{
    using namespace mass_props;

    TEST_CASE("mass properties: polyhedra against their closed forms")
    {
        value_t const tol = 1.0e-14;
        // a box 2 x 2 x 2 at (1, 2, 3), density 2.5: m = 20, J = m a^2 / 6 Id
        {
            auto const p = props(box(vec3d{1, 2, 3}, 2, 2, 2), 2.5);
            CHECK(std::abs(p.volume - 8) < tol * 8);
            CHECK(std::abs(p.mass - 20) < tol * 20);
            CHECK(is_close(p.center, vec3dp{2, 3, 4, 1}, tol));
            value_t const j = 20.0 * 4.0 / 6.0;
            CHECK(map_diff(p.inertia, map_of(20, {{{j, 0, 0}, {0, j, 0}, {0, 0, j}}})) <
                  tol);
        }
        // a tetrahedron: about its centroid g, C = V/20 sum (x_i - g)(x_i - g)^T
        // (NFCM Ex. 7-2.18), J = tr(C) Id - C
        {
            mesh const T = tetrahedron();
            vec3d const g = value_t(0.25) * (T.v[0] + T.v[1] + T.v[2] + T.v[3]);
            value_t const V = std::abs(value_t(hd::ga::ega::wdg(
                                  hd::ga::ega::wdg(T.v[1] - T.v[0], T.v[2] - T.v[0]),
                                  T.v[3] - T.v[0]))) /
                              6;
            std::array<std::array<value_t, 3>, 3> C{};
            for (auto const& x : T.v) {
                vec3d const r = x - g;
                value_t const rc[3] = {r.x, r.y, r.z};
                for (size_t i = 0; i < 3; ++i)
                    for (size_t j = 0; j < 3; ++j)
                        C[i][j] += V / 20 * rc[i] * rc[j];
            }
            value_t const tr = C[0][0] + C[1][1] + C[2][2];
            std::array<std::array<value_t, 3>, 3> J{};
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    J[i][j] = (i == j ? tr : value_t(0)) - C[i][j];
            auto const p = props(T);
            CHECK(std::abs(p.volume - V) < tol * V);
            CHECK(is_close(p.center, vec3dp(g, 1), tol));
            CHECK(map_diff(p.inertia, map_of(V, J)) < tol);
        }
        // the L-bracket, exact by its two boxes: m = 5, centre (1.1, 1.1, 0.5),
        // J = [[121/30, 9/5, 0], [9/5, 121/30, 0], [0, 0, 217/30]]
        {
            auto const p = props(l_bracket());
            CHECK(std::abs(p.volume - 5) < tol * 5);
            CHECK(is_close(p.center, vec3dp{1.1, 1.1, 0.5, 1}, tol));
            CHECK(map_diff(p.inertia, map_of(5, {{{121.0 / 30, 9.0 / 5, 0},
                                                  {9.0 / 5, 121.0 / 30, 0},
                                                  {0, 0, 217.0 / 30}}})) < tol);
        }
        // a cavity: the box [0,3]^3 around the box [1,2]^3 turned inside out, which is
        // subtracted: V = 27 - 1, J = (27 * 9 - 1 * 1) / 6 Id about the common centre
        {
            mesh const M = joined(box(vec3d{0, 0, 0}, 3, 3, 3),
                                  reversed(box(vec3d{1, 1, 1}, 1, 1, 1)));
            auto const p = props(M);
            CHECK(std::abs(p.volume - 26) < tol * 26);
            CHECK(is_close(p.center, vec3dp{1.5, 1.5, 1.5, 1}, tol));
            value_t const j = (27.0 * 9.0 - 1.0) / 6.0;
            CHECK(map_diff(p.inertia, map_of(26, {{{j, 0, 0}, {0, j, 0}, {0, 0, j}}})) <
                  tol);
        }
    }

    TEST_CASE("mass properties: the signed tetrahedra against Routh's point masses")
    {
        // the reference sums the library's point inertia maps over Routh's equimomental
        // masses, from another reference point (the first vertex); measured 2026-12-23:
        // at most a few 1e-16, the icosphere 1e-15
        std::vector<std::pair<char const*, mesh>> const meshes = {
            {"box", box(vec3d{1, 2, 3}, 2, 1, 0.5)},
            {"tetrahedron", tetrahedron()},
            {"L-bracket", l_bracket()},
            {"cavity", joined(box(vec3d{0, 0, 0}, 3, 3, 3),
                              reversed(box(vec3d{1, 1, 1}, 1, 1, 1)))},
            {"icosphere", moved(icosphere(2), vec3d{0.3, -0.7, 1.1})},
            {"prism", prism(16, 0.8, 0.4)}};
        for (auto const& [name, M] : meshes) {
            CAPTURE(name);
            auto const p = props(M, 1.7);
            routh_result const r = routh(M, 1.7);
            CHECK(std::abs(p.mass - r.mass) < 1.0e-13 * r.mass);
            CHECK(is_close(p.center, vec3dp(r.center, 1), 1.0e-13));
            CHECK(map_diff(p.inertia, r.inertia) < 1.0e-13);
        }
    }

    TEST_CASE("mass properties: convergence to the sphere and the cylinder")
    {
        // the error falls by a factor four per halving of the edge length (order two);
        // measured 2026-12-23: icosphere levels 3 -> 4 -> 5, the mass 3.98 and 4.00
        value_t const m_sphere = 4.0 / 3.0 * std::numbers::pi;
        value_t const j_sphere = 0.4 * m_sphere; // 2/5 m r^2
        std::array<value_t, 3> em{}, ej{};
        for (int l = 3; l <= 5; ++l) {
            auto const p = props(icosphere(l));
            em[size_t(l - 3)] = std::abs(p.mass - m_sphere);
            ej[size_t(l - 3)] = std::abs(p.inertia.view()[3, 0] - j_sphere);
        }
        for (size_t k = 0; k < 2; ++k) {
            CAPTURE(k);
            CHECK(em[k] / em[k + 1] > 3.8);
            CHECK(em[k] / em[k + 1] < 4.2);
            CHECK(ej[k] / ej[k + 1] > 3.8);
            CHECK(ej[k] / ej[k + 1] < 4.2);
        }
        // a regular prism to the cylinder of radius 1 and height 0.5, against
        // get_disc_inertia of the cylinder's mass: N = 32 -> 64 -> 128
        value_t const r = 1.0, h = 0.5;
        value_t const m_cyl = std::numbers::pi * r * r * h;
        auto const Ic = hd::ga::pga::get_disc_inertia(m_cyl, r, h);
        std::array<value_t, 3> ecm{}, ecx{}, ecz{};
        for (size_t k = 0; k < 3; ++k) {
            auto const p = props(prism(uint32_t(32) << k, r, h));
            ecm[k] = std::abs(p.mass - m_cyl);
            ecx[k] = std::abs(p.inertia.view()[3, 0] - Ic.view()[3, 0]);
            ecz[k] = std::abs(p.inertia.view()[5, 2] - Ic.view()[5, 2]);
            CHECK(is_close(p.center, vec3dp{0, 0, 0.25, 1}, 1.0e-12));
        }
        for (size_t k = 0; k < 2; ++k) {
            CAPTURE(k);
            for (auto const& e : {ecm, ecx, ecz}) {
                CHECK(e[k] / e[k + 1] > 3.8);
                CHECK(e[k] / e[k + 1] < 4.2);
            }
        }
    }

    TEST_CASE("mass properties: a mesh far from the origin")
    {
        // the reference point is the vertex centroid, so a mesh moved far away keeps its
        // properties relative to its centre up to the rounding of the vertices' own
        // coordinates: measured 2026-12-23 (icosphere level 4) 2.3e-14 at 1e3 and
        // 9.9e-12 at 1e6, against eps * offset = 2.2e-13 and 2.2e-10
        mesh const S = icosphere(3);
        auto const p0 = props(S);
        auto const d0 = diagonal_about_origin(S);
        value_t const ulp1 = std::numeric_limits<value_t>::epsilon();
        for (value_t const o : {1.0e3, 1.0e6}) {
            CAPTURE(o);
            vec3d const off{o, o / 2, -o / 3};
            mesh const Sm = moved(S, off);
            auto const p = props(Sm);
            value_t const tol = ulp1 * o;
            CHECK(std::abs(p.mass - p0.mass) < tol * p0.mass);
            CHECK(hd::ga::ega::nrm(hd::ga::pga::to_vec3d(p.center) - off -
                                   hd::ga::pga::to_vec3d(p0.center)) < tol);
            CHECK(map_diff(p.inertia, p0.inertia) < tol);
            // falsifier: the same sum about the origin
            auto const d = diagonal_about_origin(Sm);
            CHECK(std::abs(d[0] - d0[0]) / d0[0] > 100 * tol);
        }
    }

    TEST_CASE("mass properties: a body from a mesh")
    {
        mesh const L = l_bracket();
        hd::ga::pga::mesh_mass_properties3dp p;
        auto const b = hd::ga::pga::make_body_from_mesh(L.v, L.f, 2.0, &p);
        CHECK(b.mass == p.mass);
        CHECK(b.I == p.inertia);
        CHECK(std::abs(p.mass - 10) < 1.0e-13);
        CHECK(is_close(p.center, vec3dp{1.1, 1.1, 0.5, 1}, 1.0e-14));
        // the cached inverse is the map's inverse
        auto const ws = hd::ga::pga::get_inertia_inverse(b.I);
        CHECK(map_diff(b.I_inv, ws) < 1.0e-15);
        // without the out-parameter
        auto const b2 = hd::ga::pga::make_body_from_mesh(L.v, L.f, 2.0);
        CHECK(b2.I == b.I);
    }
}
