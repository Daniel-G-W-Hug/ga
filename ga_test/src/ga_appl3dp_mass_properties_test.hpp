#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm> // std::max, std::minmax, std::swap
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numbers>
#include <utility>
#include <vector>

#include "doctest/doctest.h"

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
using hd::ga::pga::is_close;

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

    TEST_CASE("mass properties: an inertia map moved by a motor")
    {
        using hd::ga::pga::get_point_inertia;
        using hd::ga::pga::move3dp;
        using hd::ga::pga::move_inertia;
        // general motors and a half turn about a line off the origin
        std::vector<hd::ga::mvec3dp_e> const motors = {
            hd::ga::pga::rexp(hd::ga::bivec3dp{0.3, -0.5, 0.2, 0.7, -0.1, 0.4}),
            hd::ga::pga::rexp(hd::ga::bivec3dp{-0.9, 0.1, 0.6, -0.2, 0.8, 0.3}),
            hd::ga::pga::get_motor(
                hd::ga::pga::join(vec3dp{1, 2, 0, 1}, vec3dp{1, 2, 3, 1}),
                std::numbers::pi_v<value_t>)};
        vec3dp const X{0.4, -1.2, 0.7, 1};
        value_t const m = 2.3;
        for (size_t k = 0; k < motors.size(); ++k) {
            CAPTURE(k);
            auto const& M = motors[k];
            // a point mass moved is the moved point mass
            CHECK(map_diff(move_inertia(get_point_inertia(m, X), M),
                           get_point_inertia(m, move3dp(X, M))) < 1.0e-14);
            // two motions compose as the motor product, move3dp's order
            auto const& N = motors[(k + 1) % motors.size()];
            auto const I = props(l_bracket()).inertia;
            CHECK(map_diff(move_inertia(move_inertia(I, M), N),
                           move_inertia(I, hd::ga::pga::rgpr(N, M))) < 1.0e-14);
        }
        // a translation by d of a map about its centre is the parallel-axis shift done by
        // hand: the point mass at d added, the same at the origin taken away
        auto const p = props(box(vec3d{-1, -0.5, -0.25}, 2, 1, 0.5), 3.0);
        vec3dp const d{0.6, -1.4, 2.2, 0};
        auto by_hand = p.inertia;
        by_hand += get_point_inertia(p.mass, vec3dp{d.x, d.y, d.z, 1});
        by_hand -= get_point_inertia(p.mass, hd::ga::pga::O_3dp);
        CHECK(map_diff(move_inertia(p.inertia, hd::ga::pga::get_motor(d)), by_hand) <
              1.0e-14);
        // the identity motor leaves a map as it is
        hd::ga::mvec3dp_e const one{hd::ga::bivec3dp{}, hd::ga::pscalar3dp(1.0)};
        CHECK(map_diff(move_inertia(p.inertia, one), p.inertia) < 1.0e-15);
    }

    TEST_CASE("mass properties: a mesh moved by a motor")
    {
        // the centre moves with the mesh, and the map about the world origin moves as
        // move_inertia says (the map about the centre, carried to the origin by the
        // translation from the centre)
        using hd::ga::pga::get_motor;
        using hd::ga::pga::move3dp;
        using hd::ga::pga::move_inertia;
        mesh const L = l_bracket();
        auto const p = props(L);
        auto about_origin = [](hd::ga::pga::mesh_mass_properties3dp const& q) {
            return move_inertia(q.inertia,
                                get_motor(vec3dp{q.center.x, q.center.y, q.center.z, 0}));
        };
        std::vector<hd::ga::mvec3dp_e> const motors = {
            hd::ga::pga::rexp(hd::ga::bivec3dp{0.3, -0.5, 0.2, 0.7, -0.1, 0.4}),
            hd::ga::pga::rexp(hd::ga::bivec3dp{-0.9, 0.1, 0.6, -0.2, 0.8, 0.3}),
            get_motor(hd::ga::pga::join(vec3dp{1, 2, 0, 1}, vec3dp{1, 2, 3, 1}),
                      std::numbers::pi_v<value_t>),
            get_motor(hd::ga::pga::join(vec3dp{0, 0, 0, 1}, vec3dp{0, 0, 1, 1}),
                      value_t(0.5) * std::numbers::pi_v<value_t>)};
        for (size_t k = 0; k < motors.size(); ++k) {
            CAPTURE(k);
            auto const& G = motors[k];
            mesh Lm = L;
            for (auto& x : Lm.v)
                x = hd::ga::pga::to_vec3d(move3dp(vec3dp{x.x, x.y, x.z, 1}, G));
            auto const pm = props(Lm);
            CHECK(std::abs(pm.mass - p.mass) < 1.0e-14 * p.mass);
            CHECK(
                is_close(pm.center, hd::ga::pga::unitize(move3dp(p.center, G)), 1.0e-14));
            CHECK(map_diff(about_origin(pm), move_inertia(about_origin(p), G)) < 1.0e-13);
        }
        // falsifier: the map about the centre is not the map about the origin
        CHECK(map_diff(about_origin(p), p.inertia) > 0.1);
    }

    TEST_CASE("mass properties: principal axes")
    {
        using hd::ga::pga::move3dp;
        using hd::ga::pga::move_inertia;
        using hd::ga::pga::principal_axes;
        auto off_diagonal = [](Inertia3dp<value_t> const& I) {
            auto const v = I.view();
            value_t o = 0, s = 0;
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j) {
                    s = std::max(s, std::abs(v[3 + i, j]));
                    if (i != j) o = std::max(o, std::abs(v[3 + i, j]));
                }
            return o / s;
        };
        // the L-bracket: the moments 67/30, 35/6 and 217/30, the first two axes at 45
        // degrees in the x-y plane, the third along z
        {
            auto const p = props(l_bracket());
            auto const a = principal_axes(p.inertia);
            auto const Ip = move_inertia(p.inertia, hd::ga::pga::rrev(a.motor));
            CHECK(off_diagonal(Ip) < 1.0e-14);
            for (size_t k = 0; k < 3; ++k) {
                CAPTURE(k);
                CHECK(std::abs(Ip.view()[3 + k, k] - a.moments[k]) < 1.0e-14 * 8);
            }
            auto m = a.moments;
            std::sort(m.begin(), m.end());
            CHECK(std::abs(m[0] - 67.0 / 30) < 1.0e-14 * 8);
            CHECK(std::abs(m[1] - 35.0 / 6) < 1.0e-14 * 8);
            CHECK(std::abs(m[2] - 217.0 / 30) < 1.0e-14 * 8);
            vec3dp const a1 = move3dp(vec3dp{1, 0, 0, 0}, a.motor);
            vec3dp const a3 = move3dp(vec3dp{0, 0, 1, 0}, a.motor);
            value_t const h = 1.0 / std::sqrt(value_t(2));
            CHECK(std::abs(std::abs(a1.x) - h) < 1.0e-14);
            CHECK(std::abs(std::abs(a1.y) - h) < 1.0e-14);
            CHECK(std::abs(a1.z) < 1.0e-14);
            CHECK(std::abs(a3.z - 1) < 1.0e-14);
            // falsifier: in the mesh's axes the tensor has the product 9/5, against its
            // largest entry 217/30
            CHECK(std::abs(off_diagonal(p.inertia) - (9.0 / 5) / (217.0 / 30)) < 1.0e-14);
        }
        // a body already principal: the identity, the moments in its axes' order
        {
            auto const p = props(box(vec3d{2, -1, 0.5}, 3, 2, 1), 1.5);
            auto const a = principal_axes(p.inertia);
            hd::ga::mvec3dp_e const one{hd::ga::bivec3dp{}, hd::ga::pscalar3dp(1.0)};
            CHECK(hd::ga::pga::is_same_motion(a.motor, one));
            value_t const m = 9.0;
            CHECK(std::abs(a.moments[0] - m * (4 + 1) / 12) < 1.0e-13);
            CHECK(std::abs(a.moments[1] - m * (9 + 1) / 12) < 1.0e-13);
            CHECK(std::abs(a.moments[2] - m * (9 + 4) / 12) < 1.0e-13);
        }
        // the same box turned through 24 angles up to a full turn about its centre: the
        // frame diagonalizes the map axis by axis, and it turns the map's axes the least
        // of the box's 24 principal frames G S_j (S_j the signed axis permutations, j
        // = 1..24): the largest |pseudoscalar part|, cos of half the angle
        std::vector<hd::ga::mvec3dp_e> symmetries;
        for (size_t i = 0; i < 3; ++i)
            for (size_t j = 0; j < 3; ++j) {
                if (j == i) continue;
                for (int si : {1, -1})
                    for (int sj : {1, -1}) {
                        vec3d u{}, w{};
                        (i == 0 ? u.x : i == 1 ? u.y : u.z) = value_t(si);
                        (j == 0 ? w.x : j == 1 ? w.y : w.z) = value_t(sj);
                        vec3d const n =
                            hd::ga::ega::cmpl(hd::ga::ega::wdg(u, w)); // u x w
                        symmetries.push_back(hd::ga::pga::get_motor_from_frame(
                            hd::ga::pga::O_3dp, u, w, n));
                    }
            }
        CHECK(symmetries.size() == 24);
        uint64_t seed = 20261223;
        auto next = [&seed] {
            seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
            return value_t(seed >> 11) * value_t(2.0 / 9007199254740992.0) - value_t(1);
        };
        value_t const m = 9.0;
        std::array<value_t, 3> const expected{m * (4 + 1) / 12, m * (9 + 1) / 12,
                                              m * (9 + 4) / 12};
        for (int n = 0; n < 24; ++n) {
            CAPTURE(n);
            // a rotation about the origin through up to a full turn
            value_t const half = value_t(0.5) * std::numbers::pi_v<value_t> *
                                 (value_t(n) + value_t(0.5)) / value_t(12);
            vec3d axis{next(), next(), next()};
            axis = (value_t(1) / hd::ga::ega::nrm(axis)) * axis;
            hd::ga::mvec3dp_e const G{hd::ga::bivec3dp{-std::sin(half) * axis.x,
                                                       -std::sin(half) * axis.y,
                                                       -std::sin(half) * axis.z, 0, 0, 0},
                                      hd::ga::pscalar3dp(std::cos(half))};
            mesh B = box(vec3d{-1.5, -1, -0.5}, 3, 2, 1);
            for (auto& x : B.v)
                x = hd::ga::pga::to_vec3d(move3dp(vec3dp{x.x, x.y, x.z, 1}, G));
            auto const p = props(B, 1.5);
            auto const a = principal_axes(p.inertia);
            auto const Ip = move_inertia(p.inertia, hd::ga::pga::rrev(a.motor));
            CHECK(off_diagonal(Ip) < 1.0e-13);
            for (size_t k = 0; k < 3; ++k)
                CHECK(std::abs(Ip.view()[3 + k, k] - a.moments[k]) < 1.0e-13);
            auto mm = a.moments;
            std::sort(mm.begin(), mm.end());
            for (size_t k = 0; k < 3; ++k)
                CHECK(std::abs(mm[k] - expected[k]) < 1.0e-13);
            value_t least = 0;
            for (auto const& S : symmetries)
                least = std::max(least, std::abs(value_t(gr4(hd::ga::pga::rgpr(G, S)))));
            CHECK(std::abs(value_t(gr4(a.motor))) > least - 1.0e-12);
            // never more than 62.8 degrees (cubic symmetry's largest misorientation), the
            // bound that keeps the chosen frame right-handed
            CHECK(std::abs(value_t(gr4(a.motor))) >
                  std::cos(value_t(31.4) * std::numbers::pi_v<value_t> / value_t(180)));
        }
    }

    TEST_CASE("mass properties: a mesh is closed when every edge has its one partner")
    {
        // detail::is_closed_mesh, which decides, against the definition written out:
        // count every directed edge (i, j) in a map, and require each once together with
        // (j, i) once. On an icosphere, on a double fan whose two apexes meet 24
        // triangles each (longer lists, sorted instead of compared), and on both damaged
        // in every way a file is: a triangle flipped, missing, twice, with a wrong vertex
        // or index, the whole mesh twice, two triangles back to back added (two pairs at
        // one edge), the order shuffled. What it refuses, check_closed_mesh explains,
        // never the contrary.
        using hd::ga::detail::check_closed_mesh, hd::ga::detail::is_closed_mesh;
        auto counted = [](mesh const& M) {
            std::map<std::pair<uint32_t, uint32_t>, int> n;
            for (auto const& t : M.f) {
                if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) return false;
                for (size_t k = 0; k < 3; ++k) {
                    if (t[k] >= M.v.size()) return false;
                    ++n[{t[k], t[(k + 1) % 3]}];
                }
            }
            return std::all_of(n.begin(), n.end(), [&](auto const& e) {
                auto const p = n.find({e.first.second, e.first.first});
                return e.second == 1 && p != n.end() && p->second == 1;
            });
        };
        mesh fans;
        uint32_t const rim = 24;
        fans.v.assign(rim + 2, vec3d{});
        for (uint32_t k = 0; k < rim; ++k) {
            uint32_t const a = 2 + k, b = 2 + (k + 1) % rim;
            fans.f.push_back({0, a, b});
            fans.f.push_back({1, b, a});
        }
        uint32_t seed = 0x51ed;
        auto below = [&](size_t n) { // a small generator, the same on every platform
            seed = seed * 1664525u + 1013904223u;
            return size_t(seed >> 8) % n;
        };
        int wrong = 0, unexplained = 0, closed = 0, refused = 0, one_sided = 0;
        for (mesh const& whole : {icosphere(1), fans}) {
            CHECK(is_closed_mesh(whole.f, whole.v.size()));
            for (int n = 0; n < 600; ++n) {
                mesh M = whole;
                size_t const i = below(M.f.size()), j = below(M.f.size());
                switch (n % 9) {
                    case 0:
                        std::swap(M.f[i][0], M.f[i][1]);
                        break;
                    case 1:
                        M.f.erase(M.f.begin() + std::ptrdiff_t(i));
                        break;
                    case 2:
                        M.f.push_back(M.f[i]);
                        break;
                    case 3:
                        M.f[i][1] = M.f[j][1];
                        break;
                    case 4:
                        M.f[i][2] = uint32_t(M.v.size() + below(2));
                        break;
                    case 5:
                        M.f.insert(M.f.end(), whole.f.begin(), whole.f.end());
                        break;
                    case 6:
                        M.f.push_back(M.f[i]);
                        M.f.push_back({M.f[i][1], M.f[i][0], M.f[i][2]});
                        break;
                    case 7:
                        std::swap(M.f[i], M.f[j]);
                        break;
                    default:
                        std::rotate(M.f[i].begin(), M.f[i].begin() + 1, M.f[i].end());
                }
                bool const expected = counted(M);
                (expected ? closed : refused) += 1;
                wrong += is_closed_mesh(M.f, M.v.size()) != expected;
                bool explained = false;
                try {
                    check_closed_mesh(M.f, M.v.size());
                }
                catch (std::invalid_argument const&) {
                    explained = true;
                }
                unexplained += explained == expected;
                // FALSIFICATION: as many edges each way at every vertex, unmatched
                std::vector<int> balance(M.v.size() + 2, 0);
                for (auto const& t : M.f)
                    for (size_t k = 0; k < 3; ++k) {
                        uint32_t const a = t[k], b = t[(k + 1) % 3];
                        balance[std::min(a, b)] += a < b ? 1 : -1;
                    }
                one_sided += (std::count(balance.begin(), balance.end(), 0) ==
                              std::ptrdiff_t(balance.size())) != expected;
            }
        }
        CHECK(wrong == 0);
        CHECK(unexplained == 0);
        CHECK(closed > 200);
        CHECK(refused > 800);
        CHECK(one_sided > 100);
    }

    TEST_CASE("inertia: the complement of the momentum is the classical symmetric matrix")
    {
        // The inertia map returns the momentum, whose weight is the linear and whose bulk
        // the angular part, so its matrix has the block rows of the classical spatial
        // inertia exchanged. -r_cmpl(I[Omega]) (2D: -cmpl) exchanges them back, without a
        // metric: entry by entry the classical matrix [J, m [c x]; m [c x]^T, m Id] on
        // (omega, v), symmetric, and 2 T = Omega^T (that matrix) Omega. 2D alike, on
        // (-v_y, v_x, omega). Bodies summed from point masses. FALSIFICATION: the map's
        // own matrix is not symmetric.
        using namespace hd::ga;
        using namespace hd::ga::pga;
        uint32_t seed = 0x1e47;
        auto next = [&] { // in [-1, 1)
            seed = seed * 1664525u + 1013904223u;
            return value_t(seed >> 8) / value_t(1u << 23) - value_t(1.0);
        };
        value_t w3(0.0), sym3(0.0), energy(0.0), w2(0.0), sym2(0.0), own(0.0);
        for (int n = 0; n < 50; ++n) {
            std::array<std::array<value_t, 6>, 6> S{}, P{}; // -r_cmpl(I), I
            std::array<std::array<value_t, 6>, 6> C{};      // the classical matrix
            std::array<std::array<value_t, 3>, 3> S2{}, C2{};
            bivec3dp const O{next(), next(), next(), next(), next(), next()};
            std::array<value_t, 6> const o{O.vx, O.vy, O.vz, O.mx, O.my, O.mz};
            value_t two_t(0.0);
            for (int k = 0; k < 6; ++k) {
                value_t const m = value_t(1.5) + next();
                vec3d const c{next(), next(), next()};
                auto const I3 = get_point_inertia(m, vec3dp{c.x, c.y, c.z, 1.0});
                for (size_t j = 0; j < 6; ++j) {
                    std::array<value_t, 6> e{};
                    e[j] = value_t(1.0);
                    bivec3dp const p = I3(bivec3dp{e[0], e[1], e[2], e[3], e[4], e[5]});
                    bivec3dp const q = -r_cmpl(p);
                    std::array<value_t, 6> const pc{p.vx, p.vy, p.vz, p.mx, p.my, p.mz};
                    std::array<value_t, 6> const qc{q.vx, q.vy, q.vz, q.mx, q.my, q.mz};
                    for (size_t i = 0; i < 6; ++i) {
                        P[i][j] += pc[i];
                        S[i][j] += qc[i];
                    }
                }
                std::array<std::array<value_t, 3>, 3> const cx{
                    {{0.0, -c.z, c.y}, {c.z, 0.0, -c.x}, {-c.y, c.x, 0.0}}};
                value_t const cc = value_t(ega::dot(c, c));
                std::array<value_t, 3> const ca{c.x, c.y, c.z};
                for (size_t i = 0; i < 3; ++i)
                    for (size_t j = 0; j < 3; ++j) {
                        value_t const id = (i == j) ? value_t(1.0) : value_t(0.0);
                        C[i][j] += m * (cc * id - ca[i] * ca[j]);
                        C[i][j + 3] += m * cx[i][j];
                        C[i + 3][j] += m * cx[j][i];
                        C[i + 3][j + 3] += m * id;
                    }
                // the point's velocity v_O + omega x c, and its energy
                vec3dp const v = rcmt(O, vec3dp{c.x, c.y, c.z, 1.0});
                two_t += m * (v.x * v.x + v.y * v.y + v.z * v.z);

                auto const I2 = get_point_inertia(m, vec2dp{c.x, c.y, 1.0});
                for (size_t j = 0; j < 3; ++j) {
                    vec2dp const q = -cmpl(I2(vec2dp{
                        j == 0 ? 1.0 : 0.0, j == 1 ? 1.0 : 0.0, j == 2 ? 1.0 : 0.0}));
                    S2[0][j] += q.x;
                    S2[1][j] += q.y;
                    S2[2][j] += q.z;
                }
                C2[0][0] += m;
                C2[1][1] += m;
                C2[0][2] -= m * c.x;
                C2[2][0] -= m * c.x;
                C2[1][2] -= m * c.y;
                C2[2][1] -= m * c.y;
                C2[2][2] += m * (c.x * c.x + c.y * c.y);
            }
            value_t form(0.0);
            for (size_t i = 0; i < 6; ++i)
                for (size_t j = 0; j < 6; ++j) {
                    w3 = std::max(w3, std::abs(S[i][j] - C[i][j]));
                    sym3 = std::max(sym3, std::abs(S[i][j] - S[j][i]));
                    own = std::max(own, std::abs(P[i][j] - P[j][i]));
                    form += o[i] * S[i][j] * o[j];
                }
            energy = std::max(energy, std::abs(form - two_t) / two_t);
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j) {
                    w2 = std::max(w2, std::abs(S2[i][j] - C2[i][j]));
                    sym2 = std::max(sym2, std::abs(S2[i][j] - S2[j][i]));
                }
        }
        CHECK(w3 < 1.0e-14);
        CHECK(sym3 < 1.0e-14);
        CHECK(energy < 1.0e-14);
        CHECK(w2 < 1.0e-14);
        CHECK(sym2 < 1.0e-14);
        CHECK(own > 1.0); // FALSIFICATION
    }
}
