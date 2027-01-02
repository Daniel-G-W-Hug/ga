// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <algorithm> // std::max
#include <array>     // std::array
#include <cmath>
#include <cstring> // std::memcpy, std::memcmp (the state compared byte for byte)
#include <iostream>
#include <limits> // std::numeric_limits
#include <memory>
#include <utility> // std::pair

#include "fmt/format.h"  // formatting
#include "fmt/ostream.h" // ostream support
#include "fmt/ranges.h"  // support printing of (nested) containers & tuples

// include functions to be tested
#include "ga/ga_cga.hpp" // the stereographic projection as an inversion (cross-check)
#include "ga/ga_ega.hpp"
#include "ga/ga_pga.hpp"

#include "ga_test_tolerance.hpp" // value_t_is_double

// hd::ga::det / lu_decomp / lu_backsubs come transitively via ga_pga.hpp.


using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::ega; // use specific operations of EGA (Euclidean GA)
using namespace hd::ga::pga; // use specific operations of PGA (Projective GA)


/////////////////////////////////////////////////////////////////////////////////////////
// PGA3DP physics tests preparation - Inertia matrix for rigid body dynamics
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("PGA3DP: physics tests prep")
{

    TEST_CASE("pga3dp: get_point_inertia - single point mass")
    {
        fmt::println("pga3dp: get_point_inertia - single point mass");

        // Point mass at (1, 0, 0) with mass 2.0
        double m = 2.0;
        Vec3dp<double> X{1.0, 0.0, 0.0, 1.0}; // unitized point at (1,0,0)

        auto I = get_point_inertia(m, X);
        auto v = I.view();

        // For X = (1, 0, 0, 1), the matrix simplifies significantly
        // Many terms become zero

        // Row 0: [0, 0, 0, 1, 0, 0] * m = [0, 0, 0, 2, 0, 0]
        CHECK(v[0, 0] == doctest::Approx(0.0));
        CHECK(v[0, 1] == doctest::Approx(0.0));
        CHECK(v[0, 2] == doctest::Approx(0.0));
        CHECK(v[0, 3] == doctest::Approx(2.0)); // Xw^2 * m
        CHECK(v[0, 4] == doctest::Approx(0.0));
        CHECK(v[0, 5] == doctest::Approx(0.0));

        // Row 1: [0, 0, 1, 0, 1, 0] * m = [0, 0, 2, 0, 2, 0]
        CHECK(v[1, 0] == doctest::Approx(0.0));
        CHECK(v[1, 1] == doctest::Approx(0.0));
        CHECK(v[1, 2] == doctest::Approx(2.0)); // Xx*Xw * m
        CHECK(v[1, 3] == doctest::Approx(0.0));
        CHECK(v[1, 4] == doctest::Approx(2.0)); // Xw^2 * m
        CHECK(v[1, 5] == doctest::Approx(0.0));

        // Row 2: [0, -1, 0, 0, 0, 1] * m = [0, -2, 0, 0, 0, 2]
        CHECK(v[2, 0] == doctest::Approx(0.0));
        CHECK(v[2, 1] == doctest::Approx(-2.0)); // -Xx*Xw * m
        CHECK(v[2, 2] == doctest::Approx(0.0));
        CHECK(v[2, 3] == doctest::Approx(0.0));
        CHECK(v[2, 4] == doctest::Approx(0.0));
        CHECK(v[2, 5] == doctest::Approx(2.0)); // Xw^2 * m
    }

    TEST_CASE("pga3dp: Inertia3dp operator+= - accumulate multiple point masses")
    {
        fmt::println("pga3dp: Inertia3dp operator+= - accumulate multiple point masses");

        // Three point masses
        double m1 = 1.0;
        Vec3dp<double> X1{1.0, 0.0, 0.0, 1.0};

        double m2 = 2.0;
        Vec3dp<double> X2{0.0, 1.0, 0.0, 1.0};

        double m3 = 1.5;
        Vec3dp<double> X3{0.0, 0.0, 1.0, 1.0};

        auto I1 = get_point_inertia(m1, X1);
        auto I2 = get_point_inertia(m2, X2);
        auto I3 = get_point_inertia(m3, X3);

        // Accumulate
        Inertia3dp<double> I_total{};
        I_total += I1;
        I_total += I2;
        I_total += I3;

        // Verify it equals sum of individual matrices
        for (size_t i = 0; i < 36; ++i) {
            CHECK(I_total.data[i] ==
                  doctest::Approx(I1.data[i] + I2.data[i] + I3.data[i]));
        }
    }

    TEST_CASE("pga3dp: Inertia3dp operator() - matrix-vector multiplication")
    {
        fmt::println("pga3dp: Inertia3dp operator() - matrix-vector multiplication");

        // Point at (1, 0, 0)
        double m = 1.0;
        Vec3dp<double> X{1.0, 0.0, 0.0, 1.0};

        auto I = get_point_inertia(m, X);

        // Apply to a simple rate of change
        // BiVec3dp: (vx=e41, vy=e42, vz=e43, mx=e23, my=e31, mz=e12); the bulk slot mx
        // (zero weight) is a LINEAR velocity along e23 (a translation generator)
        BiVec3dp<double> Omega{0.0, 0.0, 0.0,
                               1.0, 0.0, 0.0}; // unit linear velocity (e23)

        BiVec3dp<double> result = I(Omega);

        // Manual verification based on matrix structure
        // The result should be non-trivial
        // For X=(1,0,0,1), row 3 is [0, 0, 0, 0, 0, 0] (Xy^2+Xz^2=0)
        // So result.mx should be 0
        CHECK(result.mx == doctest::Approx(0.0));
    }

    TEST_CASE("pga3dp: get_inertia_inverse - verify I * I_inv = Identity")
    {
        fmt::println("pga3dp: get_inertia_inverse - verify I * I_inv = Identity");

        // Create a non-trivial inertia matrix from multiple points
        // Need at least 3 non-collinear points for full rank
        Inertia3dp<double> I{};
        I += get_point_inertia(1.0, Vec3dp<double>{1.0, 0.0, 0.0, 1.0});
        I += get_point_inertia(2.0, Vec3dp<double>{0.0, 1.0, 0.0, 1.0});
        I += get_point_inertia(1.5, Vec3dp<double>{0.0, 0.0, 1.0, 1.0});
        I += get_point_inertia(0.5, Vec3dp<double>{1.0, 1.0, 1.0, 1.0});

        auto I_inv = get_inertia_inverse(I);

        // Verify I * I_inv ≈ Identity by checking I(I_inv(e_i)) ≈ e_i
        BiVec3dp<double> e1{1.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        BiVec3dp<double> e2{0.0, 1.0, 0.0, 0.0, 0.0, 0.0};
        BiVec3dp<double> e3{0.0, 0.0, 1.0, 0.0, 0.0, 0.0};
        BiVec3dp<double> e4{0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
        BiVec3dp<double> e5{0.0, 0.0, 0.0, 0.0, 1.0, 0.0};
        BiVec3dp<double> e6{0.0, 0.0, 0.0, 0.0, 0.0, 1.0};

        auto r1 = I(I_inv(e1));
        auto r2 = I(I_inv(e2));
        auto r3 = I(I_inv(e3));
        auto r4 = I(I_inv(e4));
        auto r5 = I(I_inv(e5));
        auto r6 = I(I_inv(e6));

        double tol = 1e-10;

        CHECK(r1.vx == doctest::Approx(1.0).epsilon(tol));
        CHECK(r1.vy == doctest::Approx(0.0).epsilon(tol));
        CHECK(r1.vz == doctest::Approx(0.0).epsilon(tol));
        CHECK(r1.mx == doctest::Approx(0.0).epsilon(tol));
        CHECK(r1.my == doctest::Approx(0.0).epsilon(tol));
        CHECK(r1.mz == doctest::Approx(0.0).epsilon(tol));

        CHECK(r2.vx == doctest::Approx(0.0).epsilon(tol));
        CHECK(r2.vy == doctest::Approx(1.0).epsilon(tol));
        CHECK(r2.vz == doctest::Approx(0.0).epsilon(tol));
        CHECK(r2.mx == doctest::Approx(0.0).epsilon(tol));
        CHECK(r2.my == doctest::Approx(0.0).epsilon(tol));
        CHECK(r2.mz == doctest::Approx(0.0).epsilon(tol));

        CHECK(r3.vx == doctest::Approx(0.0).epsilon(tol));
        CHECK(r3.vy == doctest::Approx(0.0).epsilon(tol));
        CHECK(r3.vz == doctest::Approx(1.0).epsilon(tol));
        CHECK(r3.mx == doctest::Approx(0.0).epsilon(tol));
        CHECK(r3.my == doctest::Approx(0.0).epsilon(tol));
        CHECK(r3.mz == doctest::Approx(0.0).epsilon(tol));

        CHECK(r4.vx == doctest::Approx(0.0).epsilon(tol));
        CHECK(r4.vy == doctest::Approx(0.0).epsilon(tol));
        CHECK(r4.vz == doctest::Approx(0.0).epsilon(tol));
        CHECK(r4.mx == doctest::Approx(1.0).epsilon(tol));
        CHECK(r4.my == doctest::Approx(0.0).epsilon(tol));
        CHECK(r4.mz == doctest::Approx(0.0).epsilon(tol));

        CHECK(r5.vx == doctest::Approx(0.0).epsilon(tol));
        CHECK(r5.vy == doctest::Approx(0.0).epsilon(tol));
        CHECK(r5.vz == doctest::Approx(0.0).epsilon(tol));
        CHECK(r5.mx == doctest::Approx(0.0).epsilon(tol));
        CHECK(r5.my == doctest::Approx(1.0).epsilon(tol));
        CHECK(r5.mz == doctest::Approx(0.0).epsilon(tol));

        CHECK(r6.vx == doctest::Approx(0.0).epsilon(tol));
        CHECK(r6.vy == doctest::Approx(0.0).epsilon(tol));
        CHECK(r6.vz == doctest::Approx(0.0).epsilon(tol));
        CHECK(r6.mx == doctest::Approx(0.0).epsilon(tol));
        CHECK(r6.my == doctest::Approx(0.0).epsilon(tol));
        CHECK(r6.mz == doctest::Approx(1.0).epsilon(tol));
    }

    TEST_CASE("pga3dp: compute_omega_dot - ODE right-hand side")
    {
        fmt::println("pga3dp: compute_omega_dot - ODE right-hand side");

        // Create inertia from multiple point masses
        Inertia3dp<double> I{};
        I += get_point_inertia(1.0, Vec3dp<double>{1.0, 0.0, 0.0, 1.0});
        I += get_point_inertia(1.0, Vec3dp<double>{-1.0, 0.0, 0.0, 1.0});
        I += get_point_inertia(1.0, Vec3dp<double>{0.0, 1.0, 0.0, 1.0});
        I += get_point_inertia(1.0, Vec3dp<double>{0.0, -1.0, 0.0, 1.0});

        auto I_inv = get_inertia_inverse(I);

        // Zero force, zero omega -> zero omega_dot
        BiVec3dp<double> F_zero{};
        BiVec3dp<double> Omega_zero{};

        auto Omega_dot = compute_omega_dot(I_inv, F_zero, Omega_zero, I);

        double tol = 1e-10;
        CHECK(Omega_dot.vx == doctest::Approx(0.0).epsilon(tol));
        CHECK(Omega_dot.vy == doctest::Approx(0.0).epsilon(tol));
        CHECK(Omega_dot.vz == doctest::Approx(0.0).epsilon(tol));
        CHECK(Omega_dot.mx == doctest::Approx(0.0).epsilon(tol));
        CHECK(Omega_dot.my == doctest::Approx(0.0).epsilon(tol));
        CHECK(Omega_dot.mz == doctest::Approx(0.0).epsilon(tol));

        // Non-zero force, zero omega -> non-zero omega_dot (linear response)
        BiVec3dp<double> F{0.0, 0.0, 0.0, 0.0, 0.0, 1.0}; // torque about e12
        Omega_dot = compute_omega_dot(I_inv, F, Omega_zero, I);

        // Result should be I_inv(F) since rcmt(0, ...) = 0
        auto expected = I_inv(F);
        CHECK(Omega_dot.vx == doctest::Approx(expected.vx).epsilon(tol));
        CHECK(Omega_dot.vy == doctest::Approx(expected.vy).epsilon(tol));
        CHECK(Omega_dot.vz == doctest::Approx(expected.vz).epsilon(tol));
        CHECK(Omega_dot.mx == doctest::Approx(expected.mx).epsilon(tol));
        CHECK(Omega_dot.my == doctest::Approx(expected.my).epsilon(tol));
        CHECK(Omega_dot.mz == doctest::Approx(expected.mz).epsilon(tol));
    }

    //////////////////////////////////////////////////////////////////////////////////////
    // PGA3DP: discrete vs. continuous inertia
    //////////////////////////////////////////////////////////////////////////////////////

    TEST_CASE("pga3dp: discrete inertia of rectangular cuboid (25x25x25 grid)")
    {
        fmt::println("pga3dp: discrete inertia of rectangular cuboid (25x25x25 grid)");
        fmt::println("");
        fmt::println("Cuboid: e1 in [-2, 2], e2 in [-1, 1], e3 in [-0.5, 0.5]");
        fmt::println("Total mass M = 1.0, uniform distribution");
        fmt::println("");

        // Grid parameters
        int const nx = 25;
        int const ny = 25;
        int const nz = 25;
        double const x_min = -2.0, x_max = 2.0; // w = 4
        double const y_min = -1.0, y_max = 1.0; // h = 2
        double const z_min = -0.5, z_max = 0.5; // d = 1
        double const dx = (x_max - x_min) / (nx - 1);
        double const dy = (y_max - y_min) / (ny - 1);
        double const dz = (z_max - z_min) / (nz - 1);

        // Total mass = 1.0 distributed uniformly over all grid points
        double const M_total = 1.0;
        double const m_pt = M_total / (nx * ny * nz); // mass per point

        // Accumulate inertia over all grid points
        Inertia3dp<double> I_grid{};
        for (int ix = 0; ix < nx; ++ix) {
            double const x = x_min + ix * dx;
            for (int iy = 0; iy < ny; ++iy) {
                double const y = y_min + iy * dy;
                for (int iz = 0; iz < nz; ++iz) {
                    double const z = z_min + iz * dz;
                    Vec3dp<double> const X{x, y, z, 1.0}; // unitized point (Xw = 1)
                    I_grid += get_point_inertia(m_pt, X);
                }
            }
        }

        auto const det_I_grid = hd::ga::det(I_grid.view());
        auto const I_grid_inv = get_inertia_inverse(I_grid);

        fmt::println("I_grid     = {:>-10.6f}", I_grid);
        fmt::println("");
        fmt::println("det(I_grid)= {:>-10.6f}", det_I_grid);
        fmt::println("");
        fmt::println("I_grid_inv = {:>-10.6f}", I_grid_inv);
        fmt::println("");

        // Analytical continuous limit for get_cuboid_inertia(M, w, h, d):
        //   w = 4 (e1), h = 2 (e2), d = 1 (e3)
        //   Upper-right block: I[0,3]=I[1,4]=I[2,5] = M  (mass, Newton p=mv)
        //   Lower-left diagonal (classical rectangle moments):
        //     I[3,0] = M*(h^2+d^2)/12 = (4+1)/12 = 5/12  ~ 0.41667
        //     I[4,1] = M*(w^2+d^2)/12 = (16+1)/12 = 17/12 ~ 1.41667
        //     I[5,2] = M*(w^2+h^2)/12 = (16+4)/12 = 5/3  ~ 1.66667
        double const W = x_max - x_min;                           // 4.0
        double const H = y_max - y_min;                           // 2.0
        double const D = z_max - z_min;                           // 1.0
        double const Ixx_cont = M_total * (H * H + D * D) / 12.0; // 5/12
        double const Iyy_cont = M_total * (W * W + D * D) / 12.0; // 17/12
        double const Izz_cont = M_total * (W * W + H * H) / 12.0; // 5/3

        // Exact continuous result from get_cuboid_inertia() - no discretization error
        auto const I_cuboid = get_cuboid_inertia(M_total, W, H, D);
        auto const I_cuboid_inv = get_inertia_inverse(I_cuboid);

        fmt::println("Continuous limit (uniform rectangular cuboid):");
        fmt::println("  I[0,3]=I[1,4]=I[2,5] = M      = {:.6f}  (discrete: {:.6f})",
                     M_total, I_grid.view()[0, 3]);
        fmt::println("  I[3,0] = M*(h^2+d^2)/12 = {:.6f}  (discrete: {:.6f})", Ixx_cont,
                     I_grid.view()[3, 0]);
        fmt::println("  I[4,1] = M*(w^2+d^2)/12 = {:.6f}  (discrete: {:.6f})", Iyy_cont,
                     I_grid.view()[4, 1]);
        fmt::println("  I[5,2] = M*(w^2+h^2)/12 = {:.6f}  (discrete: {:.6f})", Izz_cont,
                     I_grid.view()[5, 2]);
        fmt::println(
            "  (discrete overestimates moments by ~{:.1f}% due to endpoint sampling)",
            100.0 * (I_grid.view()[5, 2] - Izz_cont) / Izz_cont);
        fmt::println("");
        fmt::println("get_cuboid_inertia() (exact continuous limit):");
        fmt::println("I_cuboid     = {:>-10.6f}", I_cuboid);
        fmt::println("");
        fmt::println("I_cuboid_inv = {:>-10.6f}", I_cuboid_inv);
        fmt::println("");

        // get_cuboid_inertia() matches the continuous limit exactly
        // Upper-right block: mass terms
        CHECK(I_cuboid.view()[0, 3] == doctest::Approx(M_total).epsilon(1e-15));
        CHECK(I_cuboid.view()[1, 4] == doctest::Approx(M_total).epsilon(1e-15));
        CHECK(I_cuboid.view()[2, 5] == doctest::Approx(M_total).epsilon(1e-15));
        // Lower-left block: moments of inertia
        CHECK(I_cuboid.view()[3, 0] == doctest::Approx(Ixx_cont).epsilon(1e-15));
        CHECK(I_cuboid.view()[4, 1] == doctest::Approx(Iyy_cont).epsilon(1e-15));
        CHECK(I_cuboid.view()[5, 2] == doctest::Approx(Izz_cont).epsilon(1e-15));
        // All other entries must be zero
        for (size_t r = 0; r < 6; ++r) {
            for (size_t c = 0; c < 6; ++c) {
                bool const is_mass_entry = (r < 3 && c == r + 3);
                bool const is_moment_entry = (r >= 3 && c == r - 3);
                if (!is_mass_entry && !is_moment_entry) {
                    CHECK(I_cuboid.view()[r, c] == doctest::Approx(0.0).epsilon(1e-15));
                }
            }
        }

        // Discrete grid overestimates all moments vs. the exact continuous cuboid
        CHECK(I_grid.view()[3, 0] > I_cuboid.view()[3, 0]);
        CHECK(I_grid.view()[4, 1] > I_cuboid.view()[4, 1]);
        CHECK(I_grid.view()[5, 2] > I_cuboid.view()[5, 2]);

        // Exact properties of the discrete grid: mass terms and symmetry
        CHECK(I_grid.view()[0, 3] == doctest::Approx(M_total).epsilon(1e-10));
        CHECK(I_grid.view()[1, 4] == doctest::Approx(M_total).epsilon(1e-10));
        CHECK(I_grid.view()[2, 5] == doctest::Approx(M_total).epsilon(1e-10));

        // Exact discrete moments for 25-pt endpoint-inclusive grid:
        //   mean(x^2) for [-2,2]:   13/9
        //   mean(y^2) for [-1,1]:   13/36
        //   mean(z^2) for [-0.5,0.5]: 13/144
        //   I[3,0] = M*(mean(y^2)+mean(z^2)) = 13/36 + 13/144 = 65/144
        //   I[4,1] = M*(mean(x^2)+mean(z^2)) = 13/9  + 13/144 = 221/144
        //   I[5,2] = M*(mean(x^2)+mean(y^2)) = 13/9  + 13/36  = 65/36
        CHECK(I_grid.view()[3, 0] == doctest::Approx(65.0 / 144.0).epsilon(1e-6));
        CHECK(I_grid.view()[4, 1] == doctest::Approx(221.0 / 144.0).epsilon(1e-6));
        CHECK(I_grid.view()[5, 2] == doctest::Approx(65.0 / 36.0).epsilon(1e-6));
    }

    TEST_CASE("rk4_step: mdspan and std::vector overloads produce identical trajectories")
    {
        // Cross-check the two rk4_step overloads by integrating the same
        // problem with both and asserting bit-identical results at every
        // sub-step. Problem: 1-D harmonic oscillator du/dt = -u (closed
        // form: u(t) = u0 * rexp(-t)), state encoded in a single vec3d.

        constexpr size_t n = 1;
        constexpr value_t dt = 0.01;
        constexpr size_t n_steps = 100;

        // mdspan side: backing storage + spans.
        std::vector<vec3d> u_md_mem{vec3d{1.0, 2.0, 3.0}};
        std::vector<vec3d> uh_md_mem(2 * n);
        std::vector<vec3d> rhs_md_mem(n);
        auto u_md = mdspan<vec3d, dextents<size_t, 1>>(u_md_mem.data(), n);
        auto uh_md = mdspan<vec3d, dextents<size_t, 2>>(uh_md_mem.data(), 2, n);
        auto rhs_md_mut = mdspan<vec3d, dextents<size_t, 1>>(rhs_md_mem.data(), n);
        auto rhs_md = mdspan<vec3d const, dextents<size_t, 1>>(rhs_md_mem.data(), n);

        // vector side: same initial state as the mdspan side.
        std::vector<vec3d> u_vec{vec3d{1.0, 2.0, 3.0}};
        std::array<std::vector<vec3d>, 2> uh_vec{std::vector<vec3d>(n),
                                                 std::vector<vec3d>(n)};
        std::vector<vec3d> rhs_vec(n);

        for (size_t step = 0; step < n_steps; ++step) {
            for (size_t rk = 1; rk <= 4; ++rk) {
                // rhs(u) = -u for both sides.
                rhs_md_mut[0] = vec3d{-u_md[0].x, -u_md[0].y, -u_md[0].z};
                rhs_vec[0] = vec3d{-u_vec[0].x, -u_vec[0].y, -u_vec[0].z};

                // Sanity: rhs values match before the rk4_step call.
                CHECK(rhs_md[0].x == doctest::Approx(rhs_vec[0].x));
                CHECK(rhs_md[0].y == doctest::Approx(rhs_vec[0].y));
                CHECK(rhs_md[0].z == doctest::Approx(rhs_vec[0].z));

                rk4_step(u_md, uh_md, rhs_md, dt, rk);
                std::tie(u_vec, uh_vec) =
                    rk4_step(std::move(u_vec), std::move(uh_vec), rhs_vec, dt, rk);

                // Both overloads must agree to the bit on every sub-step.
                CHECK(u_md[0].x == u_vec[0].x);
                CHECK(u_md[0].y == u_vec[0].y);
                CHECK(u_md[0].z == u_vec[0].z);
                CHECK(uh_md[0, 0].x == uh_vec[0][0].x);
                CHECK(uh_md[1, 0].x == uh_vec[1][0].x);
            }
        }

        // Sanity: the trajectory is approximately u0 * rexp(-T) at the end.
        value_t const T = n_steps * dt;
        value_t const decay = std::exp(-T);
        CHECK(u_vec[0].x == doctest::Approx(1.0 * decay).epsilon(1e-6));
        CHECK(u_vec[0].y == doctest::Approx(2.0 * decay).epsilon(1e-6));
        CHECK(u_vec[0].z == doctest::Approx(3.0 * decay).epsilon(1e-6));
    }

    TEST_CASE("rk4_step (vector overload): input-validation errors")
    {
        std::vector<vec3d> u{vec3d{1, 2, 3}};
        std::array<std::vector<vec3d>, 2> uh{std::vector<vec3d>(1),
                                             std::vector<vec3d>(1)};
        std::vector<vec3d> const rhs{vec3d{}};

        // rk_step out of [1,4] must throw.
        CHECK_THROWS_AS(rk4_step(u, uh, rhs, 0.01, 0), std::invalid_argument);
        CHECK_THROWS_AS(rk4_step(u, uh, rhs, 0.01, 5), std::invalid_argument);

        // Length mismatch must throw.
        std::vector<vec3d> const rhs_bad{vec3d{}, vec3d{}};
        CHECK_THROWS_AS(rk4_step(u, uh, rhs_bad, 0.01, 1), std::invalid_argument);
    }

    TEST_CASE("pga3dp: get_disc_inertia / make_disc_body")
    {
        fmt::println("pga3dp: get_disc_inertia (cylinder, symmetry axis e3)");

        value_t const m = 3.0, r = 2.0, t = 0.5;
        auto const I = get_disc_inertia(m, r, t);
        value_t const I_axial = 0.5 * m * r * r;                  // I_zz = 6.0
        value_t const I_trans = m * (r * r / 4.0 + t * t / 12.0); // I_xx = I_yy = 3.0625

        // linear mass block (upper-right)
        CHECK(I.view()[0, 3] == doctest::Approx(m));
        CHECK(I.view()[1, 4] == doctest::Approx(m));
        CHECK(I.view()[2, 5] == doctest::Approx(m));
        // moments (lower-left): transverse about e1,e2; axial about e3
        CHECK(I.view()[3, 0] == doctest::Approx(I_trans));
        CHECK(I.view()[4, 1] == doctest::Approx(I_trans));
        CHECK(I.view()[5, 2] == doctest::Approx(I_axial));

        // I * I_inv == identity
        auto const I_inv = get_inertia_inverse(I);
        auto const P = I.view(), Q = I_inv.view();
        for (size_t i = 0; i < 6; ++i)
            for (size_t j = 0; j < 6; ++j) {
                value_t s = 0.0;
                for (size_t k = 0; k < 6; ++k)
                    s += P[i, k] * Q[k, j];
                CHECK(s == doctest::Approx(i == j ? 1.0 : 0.0).epsilon(1e-12));
            }

        // thin-disc limit (t -> 0): the perpendicular-axis theorem I_zz = I_xx + I_yy
        // holds
        auto const I_thin = get_disc_inertia(m, r, 0.0);
        CHECK(I_thin.view()[5, 2] ==
              doctest::Approx(I_thin.view()[3, 0] + I_thin.view()[4, 1]));

        // make_disc_body wires the inertia + its inverse + mass
        auto const body = make_disc_body(m, r, t);
        CHECK(body.mass == doctest::Approx(m));
        CHECK(body.I.view()[5, 2] == doctest::Approx(I_axial));
        fmt::println("");
    }

    TEST_CASE("pga3dp: moment_about - torque of a force line about a point")
    {
        fmt::println("pga3dp: moment_about - torque of a force line about a point");

        // a force f applied at P is the line F = wdg(P, f); its torque about R is the
        // documented bulk[(Q - R) ^ f] with Q any point on the line. moment_about uses
        // bulk(F) - r ^ att(F) instead, which needs no point on the line -- pin the two
        // against each other, and against the classical r x f.
        vec3dp const P{1.5, -0.7, 2.2, 1.0};
        vec3dp const f{0.3, 1.1, -0.4, 0.0};
        vec3dp const R{-2.0, 0.8, 0.5, 1.0};
        bivec3dp const F = wdg(P, f);

        bivec3dp const M = moment_about(R, F);
        bivec3dp const M_doc = bulk(wdg(vec3dp{P.x - R.x, P.y - R.y, P.z - R.z, 0.0}, f));
        CHECK(is_close(M, M_doc));

        // classical: (P - R) x f, read from the bulk slots (mx, my, mz)
        vec3dp const d{P.x - R.x, P.y - R.y, P.z - R.z, 0.0};
        CHECK(M.mx == doctest::Approx(d.y * f.z - d.z * f.y));
        CHECK(M.my == doctest::Approx(d.z * f.x - d.x * f.z));
        CHECK(M.mz == doctest::Approx(d.x * f.y - d.y * f.x));
        // a free bivector: no weight (force) part
        CHECK(std::abs(M.vx) + std::abs(M.vy) + std::abs(M.vz) < 1e-14);

        // independent of which point on the line built F, and of R's scale
        bivec3dp const F2 =
            wdg(vec3dp{P.x + 3.0 * f.x, P.y + 3.0 * f.y, P.z + 3.0 * f.z, 1.0}, f);
        CHECK(is_close(moment_about(R, F2), M));
        CHECK(is_close(moment_about(vec3dp{-4.0, 1.6, 1.0, 2.0}, F), M));

        // zero on the line of action itself
        bivec3dp const M0 = moment_about(
            vec3dp{P.x + 0.5 * f.x, P.y + 0.5 * f.y, P.z + 0.5 * f.z, 1.0}, F);
        CHECK(std::abs(M0.mx) + std::abs(M0.my) + std::abs(M0.mz) < 1e-14);

        // force lines add: the torque of a sum is the sum of the torques
        vec3dp const P2{0.2, 0.4, -1.0, 1.0};
        vec3dp const f2{-0.9, 0.2, 0.7, 0.0};
        CHECK(is_close(moment_about(R, F + wdg(P2, f2)),
                       moment_about(R, F) + moment_about(R, wdg(P2, f2))));
        fmt::println("");
    }

    TEST_CASE("pga3dp: couple - a torque as a wrench of zero weight")
    {
        fmt::println("pga3dp: couple - a torque as a wrench of zero weight");

        // a couple is the bivector of zero weight whose bulk is the torque: to_bivec3d()
        // is its return trip, and its moment is the same about every point
        bivec3d const T{0.4, -1.3, 0.25};
        bivec3dp const C = couple(T);
        CHECK(C == bivec3dp{0.0, 0.0, 0.0, 0.4, -1.3, 0.25});
        CHECK(to_bivec3d(C) == T);
        CHECK(to_vec3d(C) == vec3d{}); // no force
        for (vec3dp const R : {vec3dp{0.0, 0.0, 0.0, 1.0}, vec3dp{-2.0, 0.8, 0.5, 1.0},
                               vec3dp{3.0, -1.0, 4.0, 2.0}})
            CHECK(is_close(moment_about(R, C), C));

        // a force line plus a couple: about a point P on the line the torque is the
        // couple's alone, about any other point the line's own moment is added
        vec3dp const P{1.5, -0.7, 2.2, 1.0};
        vec3dp const f{0.3, 1.1, -0.4, 0.0};
        vec3dp const R{-2.0, 0.8, 0.5, 1.0};
        bivec3dp const W = wdg(P, f) + C;
        CHECK(is_close(moment_about(P, W), C));
        CHECK(is_close(moment_about(R, W), moment_about(R, wdg(P, f)) + C));
        // the falsifier: a force line's moment does depend on the point
        CHECK(!is_close(moment_about(R, wdg(P, f)), moment_about(P, wdg(P, f))));
        fmt::println("");
    }

} // TEST_SUITE("PGA3DP: physics tests prep")


/////////////////////////////////////////////////////////////////////////////////////////
// PGA3DP physics tests application - 3D cuboid pendulum
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("PGA3DP: physics tests application")
{

    TEST_CASE("pga3dp: ODE cuboid pendulum (pivot edge at TR corner)")
    {
        fmt::println("pga3dp: ODE cuboid pendulum (pivot edge at TR corner)");

        class sim_ode_cuboid_pga3dp { // model 2nd order ode by a 1st order system

            // Models a rigid cuboid acting as a 3D pendulum fixed at its
            // top-right z-edge (the pivot line L_b).
            //
            // PGA3DP body-frame formulation: M(t) = M0 ⟇ rexp(½ B_b(t))
            // - M0: pure translation motor placing body origin (= cm) at initial world
            // pos
            //       M0 = rexp(0.5 * bivec3dp{0,0,0,cx,cy,cz})
            //       (translation uses the bulk/e23,e31,e12 components, not e41,e42,e43)
            // - B_b = phi * L_b: rotation bivector, phi = rotation angle about L_b
            // - Pivot line L_b = wdg(P_z0, P_z1) = bivec3dp{0, 0, 1, hh, -hw, 0}
            //   where P_z0 = (hw,hh,0,1), P_z1 = (hw,hh,1,1) in body frame
            //   => direction vz = +1 (along e3/z axis), moment = (hh, -hw, 0)
            // - Constraint projection: alpha = dOmega.vz  (since L_b.vz = 1)
            // - Pivot invariance: move3dp(L_b, rexp(½ phi * L_b)) = L_b for all phi
            //
            // get_cuboid_inertia(m,w,h,d,L_pivot) applies the scalar parallel-axis
            // (Steiner) correction: only I[3,0], I[4,1], I[5,2] are updated by
            // m*(Py²+Pz²), m*(Px²+Pz²), m*(Px²+Py²) respectively, where P_foot is
            // the foot of perpendicular from the body origin to L_pivot.

          public:

            sim_ode_cuboid_pga3dp(value_t m_in, value_t w_in, value_t h_in, value_t d_in,
                                  vec3dp const& cm_pos_in, value_t cm_phi_in,
                                  value_t cm_omega_in) :
                m(m_in), width(w_in), height(h_in), depth(d_in), cm_w_pos0(cm_pos_in),
                cm_w_phi0(cm_phi_in), cm_w_omega0(cm_omega_in), u_mem(2), uh_mem(2 * 2),
                rhs_mem(2)
            {
                fmt::println(
                    "sim_ode_cuboid_pga3dp: 3D pendulum (pivot = z-edge at TR).");

                // Body frame origin = CENTER OF MASS (cuboid symmetric about cm).
                // Pivot = z-edge through TR corner at (hw, hh, *) in body frame.
                // L_b = wdg(P_z0, P_z1) with P_z0=(hw,hh,0,1) and P_z1=(hw,hh,1,1)
                //      = bivec3dp{0, 0, 1, hh, -hw, 0}  (L_b.vz = 1, unit direction)
                value_t const hw = width / 2.0;
                value_t const hh = height / 2.0;
                bivec3dp const L_b{0.0, 0.0, 1.0, hh, -hw, 0.0};
                fmt::println("pivot line L_b (body frame, z-edge at TR corner):");
                fmt::println("  L_b = {:>-7.3f}", L_b);

                // get_cuboid_inertia with parallel-axis correction about L_b.
                fmt::println("inertia of cuboid in body frame (about pivot L_b):");
                I = get_cuboid_inertia(m, width, height, depth, L_b);
                I_inv = get_inertia_inverse(I);
                fmt::println("I     = {:>-7.3f}", I);
                fmt::println("I_inv = {:>-7.3f}", I_inv);
            }

            void set_initial_values()
            {
                auto u = mdspan<bivec3dp, dextents<size_t, 1>>(u_mem.data(), 2);

                value_t const hw = width / 2.0;
                value_t const hh = height / 2.0;

                // Body origin = CM. Pivot = z-edge at (hw, hh, *) in body frame.
                // M0: pure translation placing cm at cm_w_pos0.
                // In PGA3DP, translate by (cx,cy,cz): motor = rexp(0.5 *
                // bivec3dp{0,0,0,cx,cy,cz}) Translation is encoded in the bulk
                // (e23,e31,e12) components, not the weight (e41,e42,e43) components.
                M0 = rexp(0.5 *
                          bivec3dp{0.0, 0.0, 0.0, cm_w_pos0.x, cm_w_pos0.y, cm_w_pos0.z});

                // pivot_pt_w: world position of representative pivot point (hw,hh,0,1)
                // in body frame, mapped via M0.  Stays fixed during rotation since
                // move3dp(P_on_L_b, M0 ⟇ rexp(½ phi * L_b)) = M0-image of P_on_L_b.
                pivot_pt_w = move3dp(vec3dp{hw, hh, 0.0, 1.0}, M0);
                fmt::println(
                    "pivot_pt_w = {:>-7.3f}  (world position of (hw,hh,0) via M0)",
                    pivot_pt_w);

                // B_b(0): initial rotation by phi0 about body-frame pivot line L_b.
                bivec3dp const L_b{0.0, 0.0, 1.0, hh, -hw, 0.0};
                u[0] = cm_w_phi0 * L_b;

                // Omega_b(0): initial angular velocity about pivot line L_b.
                u[1] = cm_w_omega0 * L_b;
            }

            void calc_rhs()
            {
                auto u = mdspan<bivec3dp, dextents<size_t, 1>>(u_mem.data(), 2);
                auto rhs = mdspan<bivec3dp, dextents<size_t, 1>>(rhs_mem.data(), 2);

                bivec3dp const B = u[0];     // position bivector B_b = phi * L_b
                bivec3dp const Omega = u[1]; // velocity bivector Omega_b = omega * L_b

                // Current motor: M(t) = M0 ⟇ rexp(½ B_b(t))  [body-frame formulation]
                auto const M = rgpr(M0, rexp(0.5 * B));

                // CM world position: body origin = (0,0,0,1) in body frame
                vec3dp const O_b{0.0, 0.0, 0.0, 1.0};
                auto const cm_w = move3dp(O_b, M);

                // Force couple in world frame (net force = 0, only torque):
                // - Gravity at cm (downward -y):       F_dn = wdg(cm_w, (0,-mg,0,0))
                // - Reaction at pivot (upward +y):     F_up = wdg(pivot_pt_w,
                // (0,+mg,0,0)) Using a single representative pivot POINT (z=0 on pivot
                // edge) here. The torque from the reaction force about L_b vanishes by
                // definition.
                auto const F_dn_w = wdg(cm_w, vec3dp{0.0, -m * 9.81, 0.0, 0.0});
                auto const F_up_w = wdg(pivot_pt_w, vec3dp{0.0, m * 9.81, 0.0, 0.0});
                auto const F_b = move3dp(F_dn_w + F_up_w, rrev(M)); // to body frame

                // Constrained rotation about pivot line L_b = {0,0,1, hh,-hw,0}.
                // I is about pivot L_b (parallel-axis corrected in ctor).
                // compute_omega_dot gives the unconstrained angular acceleration dOmega.
                // Maintain constraint B_b ∝ L_b: project dOmega onto L_b direction.
                // Since L_b.vz = 1, the scalar rotation rate is alpha = dOmega.vz.
                value_t const hw = width / 2.0;
                value_t const hh = height / 2.0;
                bivec3dp const L_b{0.0, 0.0, 1.0, hh, -hw, 0.0};
                auto const dOmega = compute_omega_dot(I_inv, F_b, Omega, I);
                value_t const alpha = dOmega.vz; // L_b.vz = 1

                rhs[0] = Omega;       // dB_b/dt = Omega_b  (= omega * L_b)
                rhs[1] = alpha * L_b; // dOmega_b/dt = alpha * L_b (pivot constraint)
            }

            void calc_rkstep(double dt)
            {
                auto u = mdspan<bivec3dp, dextents<size_t, 1>>(u_mem.data(), 2);
                auto uh = mdspan<bivec3dp, dextents<size_t, 2>>(uh_mem.data(), 2, 2);
                auto rhs = mdspan<bivec3dp const, dextents<size_t, 1>>(rhs_mem.data(), 2);

                for (size_t rk_step = 1; rk_step <= 4; ++rk_step) {
                    calc_rhs();
                    rk4_step(u, uh, rhs, dt, rk_step);
                }
            }

            void print_sim(double t)
            {
                auto u = mdspan<bivec3dp, dextents<size_t, 1>>(u_mem.data(), 2);

                fmt::println("t = {:>-7.3f}:", t);

                bivec3dp const B = u[0]; // B_b = phi * L_b

                // Current motor: M(t) = M0 ⟇ rexp(½ B_b(t))
                auto const M = rgpr(M0, rexp(0.5 * B));

                // phi = B.vz  (since B_b = phi * L_b and L_b.vz = 1)
                value_t const phi_b = B.vz;

                // CM world position
                vec3dp const O_b{0.0, 0.0, 0.0, 1.0};
                auto const cm_w = move3dp(O_b, M);

                fmt::println("    cm_w = {:>-6.3f}, phi_b = {:>-6.3f}, B = {:>-6.3f}",
                             cm_w, phi_b, B);
            }

            // Accessors for validation checks
            vec3dp get_cm_world() const
            {
                auto u = mdspan<bivec3dp const, dextents<size_t, 1>>(u_mem.data(), 2);
                auto const M = rgpr(M0, rexp(0.5 * u[0]));
                return move3dp(vec3dp{0.0, 0.0, 0.0, 1.0}, M);
            }

            value_t get_omega() const
            {
                // Omega_b = omega * L_b, L_b.vz = 1  =>  omega = Omega_b.vz
                auto u = mdspan<bivec3dp const, dextents<size_t, 1>>(u_mem.data(), 2);
                return u[1].vz;
            }

            value_t get_I_zz_pivot() const { return I.view()[5, 2]; }

          private:

            value_t m;      // mass of cuboid [kg]
            value_t width;  // extent in e1/x direction in body frame [m]
            value_t height; // extent in e2/y direction in body frame [m]
            value_t depth;  // extent in e3/z direction in body frame [m]

            vec3dp cm_w_pos0;    // initial world position of cm
            value_t cm_w_phi0;   // initial rotation angle about pivot line
            value_t cm_w_omega0; // initial angular velocity about pivot line

            mvec3dp_e M0;      // translation motor: cm to initial world position
            vec3dp pivot_pt_w; // world pos of body-frame pivot representative point

            // RK4 state: u[0] = B_b (position bivector), u[1] = Omega_b (velocity)
            std::vector<bivec3dp> u_mem;   // [B, Omega]
            std::vector<bivec3dp> uh_mem;  // RK4 helper (2 * SYS_SIZE entries)
            std::vector<bivec3dp> rhs_mem; // right-hand side [dB/dt, dOmega/dt]

            // Inertia map about pivot L_b (parallel-axis corrected via
            // get_cuboid_inertia)
            inertia3dp I;
            inertia3dp I_inv;
        };

        value_t m = 1.0; // mass [kg]
        value_t w = 2.0; // width  [m] (e1/x in body frame)
        value_t h = 2.0; // height [m] (e2/y in body frame)
        value_t d = 1.0; // depth  [m] (e3/z in body frame)

        // Initial position: cm at (-1,-1,0) so pivot edge (at body (1,1,*)) is at
        // world origin (0,0,*). No initial rotation or angular velocity.
        auto cm_pos = vec3dp{-1.0, -1.0, 0.0, 1.0};
        auto cm_phi = 0.0;   // no initial rotation
        auto cm_omega = 0.0; // no initial angular velocity

        sim_ode_cuboid_pga3dp sim(m, w, h, d, cm_pos, cm_phi, cm_omega);

        // time range: 0..2 s, 60 steps (analogous to 2D plate pendulum test)
        auto t_rng = discrete_range(0.0, 2.0, 60);

        sim.set_initial_values();
        sim.print_sim(t_rng.min());

        // --- Static validation: inertia analytical check -----------------------
        // I[5,2] = moment of inertia about z-axis (pivot line direction) at pivot.
        // Analytically (Steiner): I_cm_zz + m*(hw^2+hh^2)
        //   = m*(w^2+h^2)/12 + m*(hw^2+hh^2)
        //   = 1*(4+4)/12 + 1*(1+1) = 2/3 + 2 = 8/3
        value_t const hw = w / 2.0;
        value_t const hh = h / 2.0;
        CHECK(sim.get_I_zz_pivot() == doctest::Approx(8.0 / 3.0));

        // Cross-check: 3D cuboid I[5,2] matches 2D plate I[2,2] with same w,h,pivot.
        // (The z-extent d=1 does not enter the in-plane moment of inertia.)
        auto const I_plate = get_plate_inertia(m, w, h, vec2dp{hw, hh, 1.0});
        CHECK(I_plate.view()[2, 2] == doctest::Approx(sim.get_I_zz_pivot()));

        // --- Dynamic validation setup ------------------------------------------
        // Initial mechanical energy (t=0): kinetic=0, potential = m*g*cm_w.y
        value_t const g = 9.81;
        value_t const E_0 = m * g * cm_pos.y; // = -9.81 J (cm starts at y=-1)

        // Pivot is at world origin (0,0,0) => pivot distance squared = hw^2+hh^2 = 2.0
        value_t const pivot_dist_sq = hw * hw + hh * hh; // = 2.0

        for (size_t n = 1; n <= t_rng.steps(); n++) {
            double t = t_rng.min() + n * t_rng.delta();
            sim.calc_rkstep(t_rng.delta());
            sim.print_sim(t);

            vec3dp const cm_w = sim.get_cm_world();
            value_t const omega = sim.get_omega();

            // Energy conservation: T + V = E_0  (RK4 drift tolerance)
            value_t const T_kin = 0.5 * sim.get_I_zz_pivot() * omega * omega;
            value_t const V_pot = m * g * cm_w.y;
            CHECK((T_kin + V_pot) == doctest::Approx(E_0).epsilon(1e-3));

            // Pivot constraint: |cm_w|_xy^2 = hw^2 + hh^2 = 2.0
            value_t const r_sq = cm_w.x * cm_w.x + cm_w.y * cm_w.y;
            CHECK(r_sq == doctest::Approx(pivot_dist_sq).epsilon(1e-3));

            // Planar motion: z-component of cm stays zero
            CHECK(cm_w.z == doctest::Approx(0.0).epsilon(1e-10));
        }

        fmt::println("");
    }

} // TEST_SUITE("PGA3DP: physics tests application")


/////////////////////////////////////////////////////////////////////////////////////////
// PGA3DP dynamic_system3dp - Milestone 1: free rigid bodies
//   (the first 3D deliverable of the 2D->3D lift; validates the ported system classes,
//    the pose3dp constrained motor log, and the se(3) Euler equation against energy +
//    angular-momentum conservation and the classic intermediate-axis instability)
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("PGA3DP: dynamic_system3dp (M1)")
{

    TEST_CASE("pga3dp: free rigid body energy + cm parabola (M1)")
    {
        fmt::println(
            "pga3dp: dynamic_system3dp - free rigid body energy + parabola (M1)");

        // a uniform cube (symmetric inertia) launched under gravity with an initial
        // linear velocity and a spin about e3. Symmetric => omega is constant; gravity
        // exerts no torque about the cm => the cm follows an exact parabola and energy is
        // conserved.
        value_t const m = 2.0;
        auto const cube =
            make_cuboid_body(m, 1.0, 1.0, 1.0); // I_cm = m/6 on the diagonal

        dynamic_system3dp sys;
        sys.add_frame(static_frame3dp("W")); // inertial root at the world origin

        vec3dp const v0{1.0, 2.0, 0.0, 0.0}; // initial cm velocity
        vec3dp const w0{0.0, 0.0, 3.0, 0.0}; // initial spin about e3
        sys.add_body(static_frame3dp("B", vec3dp{0.0, 0.0, 0.0, 1.0}), cube,
                     kin_state3dp{.vel = v0, .omega = w0});

        value_t const g = 9.81; // default gravity is (0,-g,0)
        value_t const E0 = sys.total_energy();
        // analytic: KE = 1/2 m|v|^2 + 1/2 I_zz w^2; PE = 0 (cm at y = 0)
        value_t const Izz = m / 6.0; // cube: m*(1+1)/12
        value_t const KE_analytic = 0.5 * m * (1.0 + 4.0) + 0.5 * Izz * 9.0;
        CHECK(E0 == doctest::Approx(KE_analytic));

        value_t const dt = 1.0e-3;
        size_t const N = 1500; // 1.5 s
        value_t max_dE = 0.0, max_cm_err = 0.0, max_w_err = 0.0;
        for (size_t n = 1; n <= N; ++n) {
            sys.step(dt);
            value_t const t = n * dt;

            // energy conservation (RK4 drift)
            max_dE = std::max(max_dE, std::abs(sys.total_energy() - E0));

            // cm follows the exact parabola  cm(t) = v0*t + 1/2 g t^2. The body-frame
            // twist couples the spin into the generator rate; with the dexp^-1 brackets
            // in step_free_body that coupling is integrated at fourth order (the
            // tolerances below were 1e-4 / 1e-3 while the scheme was second order)
            vec3dp const cm = move3dp(O_3dp, sys.get_pos_trafo("B", "W"));
            max_cm_err =
                std::max({max_cm_err, std::abs(cm.x - 1.0 * t),
                          std::abs(cm.y - (2.0 * t - 0.5 * g * t * t)), std::abs(cm.z)});

            // symmetric body, gravity has no torque about the cm => the body spin is
            // EXACTLY constant (omega_dot = 0, so RK4 leaves it untouched)
            twist3dp const Om = sys.relative_twist("B"); // omega = (vx,vy,vz)
            max_w_err = std::max(
                {max_w_err, std::abs(Om.vx), std::abs(Om.vy), std::abs(Om.vz - 3.0)});
        }
        fmt::println("  E0 = {:.6f}, dE/E = {:.2e}, max cm err = {:.2e}, max omega err = "
                     "{:.2e}",
                     E0, max_dE / std::abs(E0), max_cm_err, max_w_err);
        CHECK(max_dE / std::abs(E0) < 1e-9); // RK4 drift (measured 8.6e-12)
        CHECK(max_cm_err < 1e-8);            // measured 2.9e-11
        CHECK(max_w_err < 1e-12);            // exact: omega_dot == 0 for this case
        fmt::println("");
    }

    TEST_CASE("pga3dp: torque-free intermediate-axis instability (Dzhanibekov, M1)")
    {
        fmt::println("pga3dp: dynamic_system3dp - torque-free Dzhanibekov flip (M1)");

        // an asymmetric cuboid (w<h<d) spun about its INTERMEDIATE principal axis (e2):
        //   I_xx = m(h^2+d^2)/12 = 13/12,  I_yy = m(w^2+d^2)/12 = 10/12 (intermediate),
        //   I_zz = m(w^2+h^2)/12 =  5/12.
        // The tennis-racket / Dzhanibekov theorem: spin about the intermediate axis is
        // unstable, so a small perturbation makes the spin axis periodically FLIP. With
        // no gravity, energy AND the world angular-momentum vector are exactly conserved
        // -- the unambiguous correctness test of the se(3) Euler equation.
        value_t const m = 1.0;
        auto const body = make_cuboid_body(m, 1.0, 2.0, 3.0);

        dynamic_system3dp sys;
        sys.set_gravity(vec3dp{}); // torque-free
        sys.add_frame(static_frame3dp("W"));

        // spin mostly about e2 (intermediate) with a small e1 perturbation; no
        // translation
        vec3dp const w0{0.3, 5.0, 0.0, 0.0};
        sys.add_body(static_frame3dp("B"), body, kin_state3dp{.omega = w0});

        value_t const E0 = sys.total_energy(); // kinetic only
        bivec3dp const L0 = sys.momentum_world(1);
        value_t const L0n = std::sqrt(L0.mx * L0.mx + L0.my * L0.my +
                                      L0.mz * L0.mz); // |angular momentum|

        value_t const dt = 1.0e-3;
        size_t const N = 12000; // 12 s -- long enough for at least one flip
        value_t max_dE = 0.0, max_dL = 0.0, min_wy = w0.y, max_abs_wx = 0.0, max_cm = 0.0;
        for (size_t n = 1; n <= N; ++n) {
            sys.step(dt);
            max_dE = std::max(max_dE, std::abs(sys.total_energy() - E0));

            bivec3dp const L = sys.momentum_world(1);
            max_dL = std::max({max_dL, std::abs(L.mx - L0.mx), std::abs(L.my - L0.my),
                               std::abs(L.mz - L0.mz)});

            twist3dp const Om = sys.relative_twist("B"); // body-frame omega = (vx,vy,vz)
            min_wy = std::min(min_wy, Om.vy);
            max_abs_wx = std::max(max_abs_wx, std::abs(Om.vx));

            // cm stays put (no linear momentum)
            vec3dp const cm = move3dp(O_3dp, sys.get_pos_trafo(1, 0));
            max_cm = std::max({max_cm, std::abs(cm.x), std::abs(cm.y), std::abs(cm.z)});
        }
        fmt::println("  E0 = {:.6f}, dE/E = {:.2e}, |L|0 = {:.4f}, max|dL|/|L| = {:.2e}",
                     E0, max_dE / std::abs(E0), L0n, max_dL / L0n);
        fmt::println(
            "  spin about e2: w_y in [{:.3f}, {:.3f}], max|w_x| = {:.3f}, max cm = "
            "{:.2e}",
            min_wy, w0.y, max_abs_wx, max_cm);

        // conservation: energy and the world angular-momentum vector
        CHECK(max_dE / std::abs(E0) < 1e-9); // measured 1.9e-13
        CHECK(max_dL / L0n < 1e-9);          // measured 8.8e-12 (was 1e-5 at 2nd order)
        CHECK(max_cm < 1e-8); // cm fixed (pure rotation, no linear momentum)
        // the flip: w_y reverses sign (drops from +5 to clearly negative), and the
        // perturbation about e1 grows large during the flip
        CHECK(min_wy < -3.0);
        CHECK(max_abs_wx > 2.0);
        fmt::println("");
    }

    TEST_CASE("pga3dp: free body integration converges at FOURTH order on the group")
    {
        fmt::println("pga3dp: dynamic_system3dp - free body convergence order (dexp^-1)");

        // The order gate that the conservation tolerances above cannot provide: a
        // tolerance passes a second-order scheme at a small enough dt, a convergence
        // ratio does not. The tumbling body has B and Omega non-commuting throughout, so
        // the dexp^-1 bracket terms in step_free_body are exercised. Reference: the
        // same scheme at 32x the finest resolution, so its own error is ~1e-6 of the
        // coarsest cell's. Falsified: dropping the 1/12 double bracket makes the ratio
        // 8, dropping both brackets makes it 4 (measured).
        auto const body = make_cuboid_body(2.0, 0.1, 0.3, 0.6); // three distinct moments
        auto make = [&] {
            dynamic_system3dp sys;
            sys.set_gravity(vec3dp{});
            sys.add_frame(static_frame3dp("W"));
            sys.add_body(static_frame3dp("B"), body,
                         kin_state3dp{.omega = vec3dp{0.05, 3.0, 0.02, 0.0}});
            return sys;
        };
        value_t const T = 3.0;
        auto const nrm6 = [](bivec3dp const& D) {
            return std::sqrt(D.vx * D.vx + D.vy * D.vy + D.vz * D.vz + D.mx * D.mx +
                             D.my * D.my + D.mz * D.mz);
        };

        auto ref = make();
        for (size_t i = 0; i < 19200; ++i)
            ref.step(T / 19200.0);
        auto const Mref = ref.get_pos_trafo(1, 0);

        value_t err_prev = 0.0, drift_prev = 0.0;
        for (size_t N : {150, 300, 600}) {
            auto sys = make();
            bivec3dp const L0 = sys.momentum_world(1);
            value_t drift = 0.0;
            for (size_t i = 0; i < N; ++i) {
                sys.step(T / value_t(N));
                drift = std::max(drift, nrm6(sys.momentum_world(1) - L0));
            }
            // pose error as the generator between the two motors
            value_t const err = nrm6(rlog(rgpr(rrev(Mref), sys.get_pos_trafo(1, 0))));
            fmt::println("  N = {:4}: pose err = {:.3e} (ratio {:5.2f}), max |dL| = "
                         "{:.3e} (ratio {:5.2f})",
                         N, err, err_prev / err, drift, drift_prev / drift);
            if (err_prev > 0.0) {
                CHECK(err_prev / err > 14.0);     // fourth order: 16 per halving
                CHECK(drift_prev / drift > 14.0); // the momentum drift shrinks alike
            }
            err_prev = err;
            drift_prev = drift;
        }
        fmt::println("");
    }

} // TEST_SUITE("PGA3DP: dynamic_system3dp (M1)")


/////////////////////////////////////////////////////////////////////////////////////////
// PGA3DP dynamic_system3dp - Milestone 2: single revolute joint (spatial pendulum)
//   validates the ported joint tier + inertia-map forward_dynamics against the analytic
//   compound-pendulum reduced inertia, restoring law, small-oscillation frequency, and
//   energy conservation.
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("PGA3DP: dynamic_system3dp (M2)")
{

    TEST_CASE("pga3dp: revolute joint - compound spatial pendulum (M2)")
    {
        fmt::println("pga3dp: dynamic_system3dp - spatial pendulum (revolute joint, M2)");

        // A cube hinged at a fixed horizontal axis (e3), its cm a distance L below the
        // axis, swinging under gravity -> a compound pendulum. The hinge moment of
        // inertia emerges (Steiner) from the spatial Jacobian: I_hinge = I_cm_zz + m L^2
        // = m s^2/6 + m L^2. Small-oscillation frequency w0 = sqrt(m g L / I_hinge).
        value_t const m = 1.0, s = 1.0, L = 1.0, g = 9.81;
        auto const cube = make_cuboid_body(m, s, s, s);

        value_t const I_hinge = m * s * s / 6.0 + m * L * L;         // = 7/6
        value_t const w0 = std::sqrt(g * L / (s * s / 6.0 + L * L)); // rad/s
        value_t const T0 = 2.0 * std::acos(-1.0) / w0;               // period

        // build a pendulum at initial angle phi0: rest cm at (0,-L,0), hinge line through
        // the body point (0,L,0) along e3 (so the world hinge sits at the origin)
        auto build = [&](value_t phi0) {
            auto sys = std::make_unique<dynamic_system3dp>();
            sys->add_frame(static_frame3dp("W"));
            sys->add_revolute_body(static_frame3dp("B", vec3dp{0.0, -L, 0.0, 1.0}), cube,
                                   vec3dp{0.0, L, 0.0, 1.0}, vec3dp{0.0, 0.0, 1.0, 0.0},
                                   phi0);
            return sys;
        };

        // --- a) reduced inertia + the pendulum restoring law at a small angle ----------
        {
            value_t const phi0 = 0.05;
            auto sys = build(phi0);
            value_t const alpha0 = -(g * L / (s * s / 6.0 + L * L)) * std::sin(phi0);
            fmt::println(
                "  I_hinge = {:.5f} (analytic {:.5f}); alpha0 = {:.5f} (analytic "
                "{:.5f})",
                sys->mass_matrix()[0], I_hinge, sys->joint_accel(1), alpha0);
            CHECK(sys->mass_matrix()[0] == doctest::Approx(I_hinge)); // reduced inertia
            CHECK(sys->joint_accel(1) == doctest::Approx(alpha0));    // restoring law
        }

        // --- b) small-oscillation period via the first phi zero-crossing (T0/4) --------
        {
            auto sys = build(0.05);
            value_t const dt = 1.0e-4;
            value_t t_cross = 0.0, phi_prev = sys->joint_phi(1);
            for (size_t n = 1; n <= 20000; ++n) {
                sys->step(dt);
                value_t const phi = sys->joint_phi(1);
                if (phi_prev > 0.0 && phi <= 0.0) { // first downward zero crossing
                    t_cross = ((n - 1) + phi_prev / (phi_prev - phi)) * dt; // interp
                    break;
                }
                phi_prev = phi;
            }
            value_t const T_meas = 4.0 * t_cross;
            fmt::println("  T0 = {:.5f} s (w0 = {:.5f}); T_measured = {:.5f} s", T0, w0,
                         T_meas);
            CHECK(T_meas == doctest::Approx(T0).epsilon(2e-3)); // anharmonic + RK4
        }

        // --- c) energy conservation + M-vs-KE consistency over a moderate swing --------
        {
            auto sys = build(0.6); // moderate amplitude (non-chaotic single pendulum)
            value_t const E0 = sys->total_energy();
            value_t const dt = 5.0e-4;
            value_t max_dE = 0.0, kemax = 0.0, max_mke = 0.0;
            for (size_t n = 1; n <= 6000; ++n) { // 3 s
                sys->step(dt);
                max_dE = std::max(max_dE, std::abs(sys->total_energy() - E0));
                value_t const ke = sys->kinetic_energy();
                kemax = std::max(kemax, ke);
                // 1/2 qdot^T M(q) qdot == kinetic_energy()
                value_t const w = sys->joint_omega(1);
                max_mke =
                    std::max(max_mke, std::abs(0.5 * sys->mass_matrix()[0] * w * w - ke));
            }
            fmt::println("  E0 = {:.5f}, KEmax = {:.5f}, dE/KEmax = {:.2e}, M-vs-KE = "
                         "{:.2e}",
                         E0, kemax, max_dE / kemax, max_mke);
            CHECK(max_dE / kemax < 1e-6); // RK4 energy drift
            CHECK(max_mke < 1e-9);        // mass-matrix / kinetic-energy identity
        }

        fmt::println("");
    }

    TEST_CASE("pga3dp: prismatic joint - slider on an incline (M2)")
    {
        fmt::println("pga3dp: dynamic_system3dp - prismatic slider (M2)");

        // A cube on a prismatic joint sliding along a fixed 45-deg direction in the x-y
        // plane under gravity. A slider has NO angular DOF, so the reduced inertia is
        // just the mass (M[0] = m) and the acceleration is the gravity component along
        // the slide direction: q-ddot = dir . g. This exercises the rotation/translation
        // unification: the SAME inertia-map forward_dynamics handles it with no angular
        // term -- the 3D analogue of the 2D prismatic check that caught the dropped
        // S.z*S.z term (a trap that no longer exists in the inertia-map form).
        value_t const m = 2.0, g = 9.81;
        auto const cube = make_cuboid_body(m, 1.0, 1.0, 1.0);
        value_t const c = 1.0 / std::sqrt(2.0);
        vec3dp const dir{c, -c, 0.0, 0.0}; // unit 45-deg direction (down-right)

        dynamic_system3dp sys;
        sys.add_frame(static_frame3dp("W"));
        sys.add_prismatic_body(static_frame3dp("B"), cube, dir);

        value_t const a_analytic = dir.y * (-g); // dir . g  (g = (0,-g,0)) = c*g
        fmt::println("  M[0] = {:.5f} (analytic {:.5f}); a_slide = {:.5f} (analytic "
                     "{:.5f})",
                     sys.mass_matrix()[0], m, sys.joint_accel(1), a_analytic);
        CHECK(sys.mass_matrix()[0] == doctest::Approx(m)); // pure mass, NO angular term
        CHECK(sys.joint_accel(1) == doctest::Approx(a_analytic)); // q-ddot = dir . g

        // energy conservation over the slide (constant accel => RK4 near-exact)
        value_t const E0 = sys.total_energy();
        value_t const dt = 5.0e-4;
        value_t max_dE = 0.0, kemax = 0.0;
        for (size_t n = 1; n <= 4000; ++n) { // 2 s
            sys.step(dt);
            max_dE = std::max(max_dE, std::abs(sys.total_energy() - E0));
            kemax = std::max(kemax, sys.kinetic_energy());
            // the slide stays straight: the cm only translates along dir (no rotation)
            CHECK(sys.joint_accel(1) == doctest::Approx(a_analytic)); // a stays constant
        }
        fmt::println("  E0 = {:.5f}, KEmax = {:.5f}, dE/KEmax = {:.2e}", E0, kemax,
                     max_dE / kemax);
        CHECK(max_dE / kemax < 1e-10);

        fmt::println("");
    }

    TEST_CASE("pga3dp: prismatic joint - spring/damper damped oscillator (Phase A)")
    {
        fmt::println("pga3dp: dynamic_system3dp - joint spring/damper (Phase A)");

        // A cube on a horizontal prismatic joint carrying a linear spring (k) + damper
        // (c) on its coordinate, no gravity: the reduced inertia is the pure mass (M[0] =
        // m), so the joint obeys  m q'' + c q' + k q = 0  -- a damped harmonic oscillator
        // with a closed-form solution. Validates the additive spring/damper force
        // elements (set_joint_spring_damper) folded into tau.
        value_t const m = 2.0, k = 8.0, c = 0.8;
        value_t const wn = std::sqrt(k / m);                  // natural frequency 2 rad/s
        value_t const zeta = c / (2.0 * std::sqrt(k * m));    // damping ratio 0.1
        value_t const wd = wn * std::sqrt(1.0 - zeta * zeta); // damped frequency
        value_t const A0 = 0.5;                               // initial q, zero velocity

        auto const cube = make_cuboid_body(m, 1.0, 1.0, 1.0);

        dynamic_system3dp sys;
        sys.set_gravity(vec3dp{}); // isolate the spring oscillator
        sys.add_frame(static_frame3dp("W"));
        sys.add_prismatic_body(static_frame3dp("B"), cube, vec3dp{1.0, 0.0, 0.0, 0.0}, A0,
                               0.0);          // slide along e1; q0 = A0, v0 = 0
        sys.set_joint_spring_damper(1, k, c); // q_rest = 0

        // reduced inertia is the pure mass; initial accel = -k*A0/m (spring only, v = 0)
        CHECK(sys.mass_matrix()[0] == doctest::Approx(m));
        CHECK(sys.joint_accel(1) == doctest::Approx(-k * A0 / m));

        // closed-form underdamped free response (q(0) = A0, q'(0) = 0):
        //   q(t) = e^{-zeta wn t} [ A0 cos(wd t) + (zeta wn A0 / wd) sin(wd t) ]
        auto q_exact = [&](value_t t) {
            return std::exp(-zeta * wn * t) *
                   (A0 * std::cos(wd * t) + (zeta * wn * A0 / wd) * std::sin(wd * t));
        };

        value_t const dt = 1.0e-4;
        value_t t = 0.0, max_err = 0.0;
        for (size_t nstep = 1; nstep <= 50000; ++nstep) { // 5 s, ~1.6 damped periods
            sys.step(dt);
            t += dt;
            max_err = std::max(max_err, std::abs(sys.joint_phi(1) - q_exact(t)));
        }
        fmt::println(
            "  wn = {:.4f}, zeta = {:.3f}, wd = {:.4f}; max|q - q_exact| = {:.2e}", wn,
            zeta, wd, max_err);
        CHECK(max_err < 1e-9); // RK4 matches the closed form to roundoff (~1e-12)

        fmt::println("");
    }

    TEST_CASE("pga3dp: prismatic joint - undamped spring energy conservation (Phase A)")
    {
        fmt::println("pga3dp: dynamic_system3dp - undamped spring energy (Phase A)");

        // Same rig with c = 0: KE + spring potential 1/2 k q^2 must be conserved, which
        // exercises the spring term added to potential_energy().
        value_t const m = 2.0, k = 8.0, A0 = 0.5;
        auto const cube = make_cuboid_body(m, 1.0, 1.0, 1.0);

        dynamic_system3dp sys;
        sys.set_gravity(vec3dp{});
        sys.add_frame(static_frame3dp("W"));
        sys.add_prismatic_body(static_frame3dp("B"), cube, vec3dp{1.0, 0.0, 0.0, 0.0}, A0,
                               0.0);
        sys.set_joint_spring_damper(1, k, 0.0); // spring only, no damping

        value_t const E0 = sys.total_energy(); // = 1/2 k A0^2
        CHECK(E0 == doctest::Approx(0.5 * k * A0 * A0));

        value_t const dt = 1.0e-4;
        value_t max_dE = 0.0, kemax = 0.0;
        for (size_t nstep = 1; nstep <= 40000; ++nstep) { // 4 s
            sys.step(dt);
            max_dE = std::max(max_dE, std::abs(sys.total_energy() - E0));
            kemax = std::max(kemax, sys.kinetic_energy());
        }
        fmt::println("  E0 = {:.5f}, KEmax = {:.5f}, dE/KEmax = {:.2e}", E0, kemax,
                     max_dE / kemax);
        CHECK(max_dE / kemax < 1e-11); // KE + spring PE conserved to roundoff

        fmt::println("");
    }

    TEST_CASE("pga3dp: applied wrench + time threading - forced response in-library "
              "(Phase A.2)")
    {
        fmt::println(
            "pga3dp: dynamic_system3dp - applied wrench / forced response (Phase A.2)");

        // Phase A.2: validate the time-varying applied-wrench force element folded into
        // tau (set_applied_wrench) + the RK4 sub-step time threading, by reproducing
        // the standalone rotating-unbalance forced response INSIDE the library. Its two
        // radial axes are independent 1-DOF damped oscillators (closed-form reference),
        // so each is a single prismatic joint (mass m+M) with a spring/damper (Phase A.1)
        // and a rotating unbalance force m*e*Omega^2 applied as a world-frame wrench
        // wdg(O, F(t)). The steady-state amplitude must match the closed-form reference
        // -- the same gate as the standalone reference case.
        value_t const mt = 4.9 + 2.45;     // m + M [kg]
        value_t const me = 4.9 * 0.008336; // unbalance m*e [kg m] (reference parameters)
        value_t const Kx = 2000.0, Rx = 5.0;  // e2 (x) foundation
        value_t const Ky = 6000.0, Ry = 10.0; // e3 (y) foundation

        // sign/magnitude check: a CONSTANT force F0 along e2 gives joint accel F0/mt
        {
            dynamic_system3dp s;
            s.set_gravity(vec3dp{});
            s.add_frame(static_frame3dp("W"));
            s.add_prismatic_body(static_frame3dp("B"),
                                 make_cuboid_body(mt, 1.0, 1.0, 1.0),
                                 vec3dp{0.0, 1.0, 0.0, 0.0}); // slide along e2
            value_t const F0 = 3.0;
            s.set_applied_wrench(
                1, [F0](value_t) { return wdg(O_3dp, vec3dp{0.0, F0, 0.0, 0.0}); });
            // at q = 0, v = 0 the only generalised force is the applied F0 along e2
            CHECK(s.joint_accel(1) == doctest::Approx(F0 / mt));
        }

        auto amp_cf = [&](value_t Om, value_t K, value_t R) {
            value_t const d = K - mt * Om * Om;
            return me * Om * Om / std::sqrt((Om * R) * (Om * R) + d * d);
        };

        // run a single forced axis to steady state and return its vibration amplitude
        auto run_axis = [&](value_t Om, vec3dp const& dir, value_t K, value_t R,
                            bool use_sin) {
            dynamic_system3dp s;
            s.set_gravity(vec3dp{});
            s.add_frame(static_frame3dp("W"));
            s.add_prismatic_body(static_frame3dp("B"),
                                 make_cuboid_body(mt, 1.0, 1.0, 1.0), dir);
            s.set_joint_spring_damper(1, K, R);
            s.set_applied_wrench(1, [me, Om, dir, use_sin](value_t t) {
                value_t const ph = use_sin ? std::sin(Om * t) : std::cos(Om * t);
                vec3dp const F = (me * Om * Om * ph) * dir;
                return wdg(O_3dp, F);
            });
            value_t const dt = 1.0e-3, t_end = 28.0, t_meas = 22.0;
            value_t qmin = std::numeric_limits<value_t>::max();
            value_t qmax = std::numeric_limits<value_t>::lowest();
            for (value_t t = 0.0; t < t_end; t += dt) {
                s.step(dt);
                if (s.time() >= t_meas) {
                    qmin = std::min(qmin, s.joint_phi(1));
                    qmax = std::max(qmax, s.joint_phi(1));
                }
            }
            return 0.5 * (qmax - qmin);
        };

        value_t const om1 = std::sqrt(Kx / mt), om2 = std::sqrt(Ky / mt);
        vec3dp const e2{0.0, 1.0, 0.0, 0.0}, e3{0.0, 0.0, 1.0, 0.0};

        // x-axis at its resonance, x off-resonance, y-axis at its resonance
        struct axis_case {
            char const* nm;
            value_t Om, K, R;
            vec3dp dir;
            bool use_sin;
        };
        axis_case const cases[] = {
            {"x@om1", om1, Kx, Rx, e2, false},
            {"x@24.0", 24.0, Kx, Rx, e2, false},
            {"y@om2", om2, Ky, Ry, e3, true},
        };
        for (auto const& c : cases) {
            value_t const a = run_axis(c.Om, c.dir, c.K, c.R, c.use_sin);
            value_t const cf = amp_cf(c.Om, c.K, c.R);
            fmt::println("  {}: A_lib = {:.4e}, A_cf = {:.4e}, err% = {:.3f}", c.nm, a,
                         cf, 100.0 * std::abs(a - cf) / cf);
            CHECK(a ==
                  doctest::Approx(cf).epsilon(0.01).scale(0.0)); // matches B.1's Eq. (4)
        }

        fmt::println("");
    }

    TEST_CASE("pga3dp: driven joint - constant-rate spin kinematics (Phase A.3)")
    {
        fmt::println("pga3dp: dynamic_system3dp - driven joint kinematics (Phase A.3)");

        // A kinematically driven revolute joint spins at constant Omega about e1; after
        // time t its coordinate is exactly Omega*t and a point at radius L on a
        // co-rotating child frame moves at speed Omega*L. Validates set_driven_rate + the
        // prescribed- motion kinematics (the joint is excluded from the dynamic DOFs).
        value_t const Om = 1.7, L = 2.0;
        dynamic_system3dp sys;
        sys.add_frame(static_frame3dp("W"));
        sys.add_revolute_body(static_frame3dp("S"), make_cuboid_body(1.0, 0.1, 0.1, 0.1),
                              O_3dp, vec3dp{1.0, 0.0, 0.0, 0.0}); // hinge about e1
        sys.add_frame(static_frame3dp("P", vec3dp{0.0, L, 0.0, 1.0}),
                      sys.index_of("S")); // co-rotating point at radius L
        size_t const S = sys.index_of("S");
        sys.set_driven_rate(S, Om);

        value_t const dt = 1.0e-3;
        for (int n = 0; n < 500; ++n)
            sys.step(dt); // 0.5 s
        value_t const t = sys.time();
        CHECK(sys.joint_phi(S) == doctest::Approx(Om * t));
        CHECK(sys.joint_omega(S) == doctest::Approx(Om));

        auto const P = unitize(move3dp(O_3dp, sys.get_pos_trafo("P", "W")));
        auto const v = sys.point_velocity(P, "P");
        CHECK(to_val(bulk_nrm(v)) == doctest::Approx(Om * L));
        fmt::println("  phi = {:.5f} (Om*t = {:.5f}); |v_P| = {:.5f} (Om*L = {:.5f})",
                     sys.joint_phi(S), Om * t, to_val(bulk_nrm(v)), Om * L);
        fmt::println("");
    }

    TEST_CASE(
        "pga3dp: driven joint - spinning radial slider (centrifugal eq., Phase A.3)")
    {
        fmt::println(
            "pga3dp: dynamic_system3dp - driven spin + radial slider (Phase A.3)");

        // A driven revolute base spins at constant Omega about e1; a radial prismatic
        // slider (along the rotating e2) carries a mass m on a spring (k) + damper (c)
        // with rest at radius L. The mass settles where the spring balances the
        // centrifugal force m Omega^2 (L+q):  q_eq = m Omega^2 L / (k - m Omega^2). The
        // centrifugal force EMERGES from the driven base's Newton-Euler bias -- nothing
        // adds it by hand.
        value_t const m = 1.0, L = 1.0, Om = 2.0, k = 20.0, c = 2.0;
        auto const cube = make_cuboid_body(m, 0.05, 0.05, 0.05); // near point mass
        dynamic_system3dp sys;
        sys.set_gravity(vec3dp{});
        sys.add_frame(static_frame3dp("W"));
        sys.add_revolute_body(static_frame3dp("S"), make_cuboid_body(1.0, 0.1, 0.1, 0.1),
                              O_3dp, vec3dp{1.0, 0.0, 0.0, 0.0}); // spin hinge about e1
        sys.add_prismatic_body(static_frame3dp("B", vec3dp{0.0, L, 0.0, 1.0}), cube,
                               vec3dp{0.0, 1.0, 0.0, 0.0}); // radial slider along e2
        size_t const B = sys.index_of("B");
        sys.set_joint_spring_damper(B, k, c);
        sys.set_driven_rate(sys.index_of("S"), Om);

        value_t const dt = 5.0e-4;
        for (int n = 0; n < 20000; ++n)
            sys.step(dt); // 10 s -> steady state
        value_t const q_eq = m * Om * Om * L / (k - m * Om * Om);
        fmt::println("  q_settled = {:.5f} (analytic q_eq = {:.5f})", sys.joint_phi(B),
                     q_eq);
        CHECK(sys.joint_phi(B) == doctest::Approx(q_eq).epsilon(0.01).scale(0.0));
        fmt::println("");
    }

    TEST_CASE("pga3dp: grounded spring/damper - stiffness emergence (Phase C.1)")
    {
        fmt::println(
            "pga3dp: dynamic_system3dp - grounded spring stiffness emergence (C.1)");

        // Phase C.1: the grounded spatial spring/damper element (add_grounded_spring).
        // Two analytic gates establish the mechanism the application relies on -- that a
        // single linear spring at a body-fixed point yields BOTH a translational and (via
        // its lever arm) a tilt stiffness, with no separate torsional spring.

        // --- Gate 1: translational stiffness == k, free response == closed form --------
        // A rotor on a prismatic e1-slider; a grounded spring at the body origin (cm)
        // with stiffness k along e1, rest at the origin. Displaced by x0 the spring is
        // the only force, so the reduced system is  m q'' + k q = 0.
        {
            value_t const m = 2.0, k = 800.0, x0 = 0.01;
            value_t const wn = std::sqrt(k / m); // 20 rad/s
            auto const cube = make_cuboid_body(m, 0.1, 0.1, 0.1);

            dynamic_system3dp sys;
            sys.set_gravity(vec3dp{});
            sys.add_frame(static_frame3dp("W"));
            sys.add_prismatic_body(static_frame3dp("B"), cube, vec3dp{1.0, 0.0, 0.0, 0.0},
                                   x0, 0.0); // q0 = x0
            // grounded radial spring at the cm, rest = world origin (k along e1 only)
            sys.add_grounded_spring(1, O_3dp, O_3dp, vec3dp{k, 0.0, 0.0, 0.0}, 0.0);

            // emergent translational stiffness read from the lib's own reduced model:
            //   k_emergent = -M_eff * q'' / q   (M_eff = m here)
            value_t const k_emergent = -sys.mass_matrix()[0] * sys.joint_accel(1) / x0;
            fmt::println("  Gate1 translational: k_emergent = {:.4f} (k = {:.1f})",
                         k_emergent, k);
            CHECK(k_emergent == doctest::Approx(k));
            CHECK(sys.total_energy() == doctest::Approx(0.5 * k * x0 * x0));

            // free undamped response q(t) = x0 cos(wn t) through the full RK4 path
            value_t const dt = 1.0e-4;
            value_t t = 0.0, max_err = 0.0;
            for (size_t nstep = 1; nstep <= 30000; ++nstep) { // 3 s, ~9.5 periods
                sys.step(dt);
                t += dt;
                max_err =
                    std::max(max_err, std::abs(sys.joint_phi(1) - x0 * std::cos(wn * t)));
            }
            fmt::println("  Gate1 free response: max|q - x0 cos(wn t)| = {:.2e}",
                         max_err);
            CHECK(max_err < 1e-9);
        }

        // --- Gate 2: tilt stiffness from the lever arm == k * l^2 (THE headline) -------
        // The SAME kind of grounded radial spring, now placed at an axial offset l on a
        // body that tilts about e1 through the origin: tilting by theta moves the anchor
        // laterally by ~l*theta, and the lateral spring k produces a restoring moment
        // k l^2 theta. So a torsional stiffness k_theta = k l^2 EMERGES geometrically --
        // exactly how the application's tilt stiffness (k_x+k_y)(l1^2+l2^2) arises from
        // the radial springs at the rotor ends.
        {
            value_t const k = 1000.0, l = 0.1, th0 = 1.0e-4;
            auto const cube = make_cuboid_body(1.0, 0.05, 0.05, 0.4);

            dynamic_system3dp sys;
            sys.set_gravity(vec3dp{});
            sys.add_frame(static_frame3dp("W"));
            // revolute hinge about e1 through the origin (the tilt DOF), start tilted th0
            sys.add_revolute_body(static_frame3dp("B"), cube, O_3dp,
                                  vec3dp{1.0, 0.0, 0.0, 0.0}, th0, 0.0);
            // grounded spring at body point (0,0,l), lateral (e2) stiffness k, rest there
            sys.add_grounded_spring(1, vec3dp{0.0, 0.0, l, 1.0}, vec3dp{0.0, 0.0, l, 1.0},
                                    vec3dp{0.0, k, 0.0, 0.0}, 0.0);

            value_t const ktheta_emergent =
                -sys.mass_matrix()[0] * sys.joint_accel(1) / th0;
            fmt::println("  Gate2 tilt: k_theta_emergent = {:.5f} (k l^2 = {:.5f})",
                         ktheta_emergent, k * l * l);
            CHECK(ktheta_emergent == doctest::Approx(k * l * l).epsilon(1e-3));
        }

        fmt::println("");
    }

} // TEST_SUITE("PGA3DP: dynamic_system3dp (M2)")


/////////////////////////////////////////////////////////////////////////////////////////
// PGA3DP dynamic_system3dp - Milestone 3: coupled spatial double pendulum
//   two revolute joints with NON-PARALLEL axes -> genuine 3D coupling. This is where the
//   spatial-form forward_dynamics earns its keep: the angular bias-acceleration AND the
//   se(3) gyroscopic generalised force (both zero for a single joint) are now non-zero
//   and required. Validated by energy conservation over the chaotic swing + the
//   mass-matrix / kinetic-energy identity.
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("PGA3DP: dynamic_system3dp (M3)")
{

    TEST_CASE("pga3dp: a free body and a jointed chain must not share a path")
    {
        fmt::println("pga3dp: a free body carrying a jointed chain is a floating base");

        // History: a free body was integrated by step_free_body() and the 1-dof joints
        // by coupled_step(), and neither saw the other's inertia -- a 100 kg free body
        // carrying one revolute link produced a mass matrix byte-identical to the same
        // chain with the body absent, and fell at exactly -1/2 g t^2 while its child hung
        // off it. A guard then refused the configuration. Phase F: the free body IS a
        // 6-dof joint in the coupled solve (Featherstone 9.3), so the root's mass is
        // counted -- the case the user asked for ("not neglecting the mass of the free
        // floating root body").

        auto const heavy = make_cuboid_body(100.0, 1.0, 1.0, 1.0);
        auto const link = make_cuboid_body(1.0, 0.1, 0.1, 0.4);

        // a) jointed body BELOW a free body: 6 + 1 coordinates, and the mass matrix
        //    carries the base's 100 kg (the base's own diagonal block is its inertia)
        {
            dynamic_system3dp sys;
            sys.add_frame(static_frame3dp("I"));
            sys.add_body(static_frame3dp("base", vec3dp{0, 0, 0, 1}), heavy);
            CHECK_NOTHROW(
                sys.add_revolute_body(static_frame3dp("link", vec3dp{0, 0, 0.5, 1}), link,
                                      O_3dp, vec3dp{0, 1, 0, 0}));
            CHECK(sys.dof_coords().size() == 7);
            auto const M = sys.mass_matrix();
            REQUIRE(M.size() == 49);
            // translational block of the base (coordinates 3..5 = the bulk screws):
            // total mass 101 kg on the diagonal
            CHECK(M[3 * 7 + 3] == doctest::Approx(101.0));
            CHECK(M[4 * 7 + 4] == doctest::Approx(101.0));
            CHECK(M[5 * 7 + 5] == doctest::Approx(101.0));
            // and the whole thing falls at g: with no joint torque the base's vertical
            // acceleration is -g, and the momentum-form cross terms are consistent
            auto const qdd = sys.joint_accelerations();
            REQUIRE(qdd.size() == 7);
            CHECK(qdd[4] == doctest::Approx(-9.81).epsilon(1e-10)); // vertical (e42 slot)
        }

        // b) the same mix built in the other order: also a floating assembly now
        {
            dynamic_system3dp sys;
            sys.add_frame(static_frame3dp("I"));
            CHECK_NOTHROW(
                sys.add_revolute_body(static_frame3dp("link", vec3dp{0, 0, 0.5, 1}), link,
                                      O_3dp, vec3dp{0, 1, 0, 0}));
            CHECK_NOTHROW(sys.add_body(static_frame3dp("base", vec3dp{0, 0, 1.0, 1}),
                                       heavy, kin_state3dp{}, sys.index_of("link")));
            CHECK(sys.dof_coords().size() == 7);
        }

        // c) a MASSLESS free frame on the path is inert (step_free_body skips it), so it
        //    is allowed -- the guard tests mass, not type alone
        {
            dynamic_system3dp sys;
            sys.add_frame(static_frame3dp("I"));
            sys.add_body(static_frame3dp("carrier", vec3dp{0, 0, 0, 1}), body3dp{});
            CHECK_NOTHROW(
                sys.add_revolute_body(static_frame3dp("link", vec3dp{0, 0, 0.5, 1}), link,
                                      O_3dp, vec3dp{0, 1, 0, 0}));
        }

        // d) two INDEPENDENT subsystems hanging off the root are fine -- the check is per
        //    path, not per system. A free body on one branch, a chain on another.
        {
            dynamic_system3dp sys;
            sys.add_frame(static_frame3dp("I"));
            sys.add_body(static_frame3dp("floater", vec3dp{2, 0, 0, 1}), heavy, {}, 0);
            CHECK_NOTHROW(
                sys.add_revolute_body(static_frame3dp("arm", vec3dp{0, 0, 0.5, 1}), link,
                                      O_3dp, vec3dp{0, 1, 0, 0}, 0.0, 0.0, 0));
        }

        // e) the guard does not disturb the ordinary cases: a standalone free body, and
        //    a plain jointed chain, both still build and step
        {
            dynamic_system3dp sys;
            sys.add_frame(static_frame3dp("I"));
            CHECK_NOTHROW(sys.add_body(static_frame3dp("B", vec3dp{0, 0, 0, 1}), heavy));
            CHECK_NOTHROW(sys.step(0.001));
        }
        {
            dynamic_system3dp sys;
            sys.add_frame(static_frame3dp("I"));
            CHECK_NOTHROW(sys.add_revolute_body(static_frame3dp("l1"), link, O_3dp,
                                                vec3dp{0, 1, 0, 0}, 0.3));
            CHECK_NOTHROW(
                sys.add_revolute_body(static_frame3dp("l2", vec3dp{0, 0, 0.4, 1}), link,
                                      O_3dp, vec3dp{1, 0, 0, 0}, 0.2));
            CHECK_NOTHROW(sys.step(0.001));
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: spatial double pendulum - non-parallel axes (M3)")
    {
        fmt::println("pga3dp: dynamic_system3dp - spatial double pendulum (M3)");

        // two cubes, two revolute joints with NON-PARALLEL axes: B1 hinges about e3, B2
        // (child of B1) hinges about e1. The axes are non-parallel and time-varying as B1
        // turns, so B2 swings out of B1's plane -> genuine 3D coupling (the gyroscopic +
        // angular-bias terms are exercised). No analytic trajectory (chaotic); validate
        // by energy conservation and the identity 1/2 qdot^T M(q) qdot ==
        // kinetic_energy().
        value_t const m = 1.0, sgeo = 0.6;
        auto const cube = make_cuboid_body(m, sgeo, sgeo, sgeo);

        dynamic_system3dp sys;
        sys.add_frame(static_frame3dp("W"));
        // B1: hinge about e3 at the world origin, cm 1 below; given a brisk initial spin
        // so it drags B2 around -> the gyroscopic / out-of-plane coupling is strongly
        // excited
        sys.add_revolute_body(static_frame3dp("B1", vec3dp{0.0, -1.0, 0.0, 1.0}), cube,
                              vec3dp{0.0, 1.0, 0.0, 1.0}, vec3dp{0.0, 0.0, 1.0, 0.0}, 1.2,
                              3.0);
        // B2: child of B1, hinge about e1 (NON-parallel to e3), cm 1 below B1's cm
        sys.add_revolute_body(static_frame3dp("B2", vec3dp{0.0, -1.0, 0.0, 1.0}), cube,
                              vec3dp{0.0, 1.0, 0.0, 1.0}, vec3dp{1.0, 0.0, 0.0, 0.0}, 0.6,
                              0.0, 1 /* parent = B1 */);

        value_t const E0 = sys.total_energy();
        value_t const dt = 2.0e-4;
        size_t const N = 25000; // 5 s
        value_t max_dE = 0.0, kemax = 0.0, max_mke = 0.0, min_phi2 = 0.4, max_phi2 = 0.4;
        for (size_t n = 1; n <= N; ++n) {
            sys.step(dt);
            value_t const ke = sys.kinetic_energy();
            max_dE = std::max(max_dE, std::abs(sys.total_energy() - E0));
            kemax = std::max(kemax, ke);
            // 1/2 qdot^T M(q) qdot == kinetic_energy()  (M is symmetric: M[1] == M[2])
            auto const M = sys.mass_matrix();
            value_t const w1 = sys.joint_omega(1), w2 = sys.joint_omega(2);
            value_t const qMq =
                0.5 * (M[0] * w1 * w1 + (M[1] + M[2]) * w1 * w2 + M[3] * w2 * w2);
            max_mke = std::max(max_mke, std::abs(qMq - ke));
            min_phi2 = std::min(min_phi2, sys.joint_phi(2));
            max_phi2 = std::max(max_phi2, sys.joint_phi(2));
        }
        fmt::println("  E0 = {:.5f}, KEmax = {:.5f}, dE/KEmax = {:.2e}, M-vs-KE = {:.2e}",
                     E0, kemax, max_dE / kemax, max_mke);
        fmt::println("  phi2 in [{:.3f}, {:.3f}] (swings out of plane)", min_phi2,
                     max_phi2);

        CHECK(max_dE / kemax < 1e-6); // energy conserved over the chaotic 3D swing
        CHECK(max_mke < 1e-9);        // mass-matrix / kinetic-energy identity
        // genuine 3D motion: the second joint actually swings appreciably
        CHECK(max_phi2 - min_phi2 > 0.3);

        fmt::println("");
    }

    TEST_CASE("pga3dp: dynamic_system3dp - a massless link may carry a joint (D2)")
    {
        fmt::println("pga3dp: dynamic_system3dp - massless carrier link in a chain");

        // massive -> MASSLESS -> massive with non-parallel axes: the carrier holds a
        // joint but no inertia (the composition of a universal joint from two revolutes
        // with a massless link between them). Builds, and integrates with energy
        // conserved; every joint moves some inertia so the mass matrix is regular.
        auto const heavy = make_cuboid_body(2.0, 0.6, 0.06, 0.06);
        auto const carrier = make_cuboid_body(0.0, 0.1, 0.03, 0.03); // massless
        auto const light = make_cuboid_body(1.5, 0.5, 0.05, 0.05);
        CHECK(carrier.mass == 0.0);
        vec3dp const ez{0.0, 0.0, 1.0, 0.0}, ey{0.0, 1.0, 0.0, 0.0};

        dynamic_system3dp sys;
        sys.add_frame(static_frame3dp("W"));
        sys.add_revolute_body(static_frame3dp("A", vec3dp{0.3, 0.0, 0.0, 1.0}), heavy,
                              vec3dp{-0.3, 0.0, 0.0, 1.0}, ez, 0.4, 0.0,
                              sys.index_of("W"));
        sys.add_revolute_body(static_frame3dp("C", vec3dp{0.35, 0.0, 0.0, 1.0}), carrier,
                              vec3dp{-0.05, 0.0, 0.0, 1.0}, ey, -0.7, 0.0,
                              sys.index_of("A"));
        sys.add_revolute_body(static_frame3dp("B", vec3dp{0.3, 0.0, 0.0, 1.0}), light,
                              vec3dp{-0.25, 0.0, 0.0, 1.0}, ez, 0.5, 0.0,
                              sys.index_of("C"));
        auto const M = sys.mass_matrix();
        for (size_t j = 0; j < 3; ++j)
            CHECK(M[j * 3 + j] > 0.0);

        value_t const E0 = sys.total_energy();
        value_t max_dE = 0.0;
        for (int i = 0; i < 1500; ++i) {
            sys.step(1.0e-3);
            max_dE = std::max(max_dE, std::abs(sys.total_energy() - E0));
        }
        fmt::println("  heavy -> massless -> light: dE/E = {:.2e}",
                     max_dE / std::abs(E0));
        CHECK(max_dE / std::abs(E0) < 1e-6);

        // a massless LEAF with a dof joint is refused with the cause; driven it runs
        dynamic_system3dp leaf;
        leaf.add_frame(static_frame3dp("W"));
        leaf.add_revolute_body(static_frame3dp("A", vec3dp{0.3, 0.0, 0.0, 1.0}), heavy,
                               vec3dp{-0.3, 0.0, 0.0, 1.0}, ez, 0.4, 0.0,
                               leaf.index_of("W"));
        leaf.add_revolute_body(static_frame3dp("C", vec3dp{0.35, 0.0, 0.0, 1.0}), carrier,
                               vec3dp{-0.05, 0.0, 0.0, 1.0}, ey, -0.7, 0.0,
                               leaf.index_of("A"));
        CHECK_THROWS_WITH_AS(leaf.step(1.0e-3), doctest::Contains("moves no inertia"),
                             std::runtime_error);
        leaf.set_driven_rate(leaf.index_of("C"), 2.0);
        CHECK_NOTHROW(leaf.step(1.0e-3));

        // ... and so does a mass ON its own hinge axis (refused since 2026-10-27, where
        // its articulated inertia cancelled to +-1e-16 and passed `== 0`); a small mass a
        // small distance off the axis is a real inertia and is not refused
        for (value_t const r : {0.0, 1.0e-3}) {
            dynamic_system3dp onaxis;
            onaxis.set_gravity(vec3dp{}); // the spring alone: qdd in closed form
            onaxis.add_frame(static_frame3dp("W"));
            onaxis.add_frame(static_frame3dp("L1", vec3dp{0.3, 0.7, -0.2, 1.0},
                                             vec3dp{0.1, 0.4, -0.3, 0.0}));
            onaxis.add_revolute_body(static_frame3dp("B", vec3dp{0.11, -0.23, 0.05, 1.0},
                                                     vec3dp{0.2, 0.0, 0.37, 0.0}),
                                     make_point_body3dp(1.0e-3),
                                     vec3dp{-r, 0.0, 0.0, 1.0}, ez, 0.2, 0.5, 1);
            onaxis.set_joint_spring_damper(2, 5.0, 0.0, 0.0);
            if (r == 0.0)
                CHECK_THROWS_WITH_AS(onaxis.joint_accelerations(),
                                     doctest::Contains("moves no inertia"),
                                     std::runtime_error);
            else {
                auto const qdd = onaxis.joint_accelerations();
                CHECK(std::abs(qdd[0] - (-5.0 * 0.2 / (1.0e-3 * r * r))) <
                      1.0e-9 * 5.0 * 0.2 / (1.0e-3 * r * r));
            }
        }

        // a massless FREE body is inert
        dynamic_system3dp free;
        free.add_frame(static_frame3dp("W"));
        free.add_body(static_frame3dp("ghost", vec3dp{1.0, 1.0, 0.0, 1.0}), carrier);
        CHECK_NOTHROW(free.step(1.0e-3));
        fmt::println("  massless leaf joint refused with the cause; driven it runs; a "
                     "massless free body is inert");
        fmt::println("");
    }

    TEST_CASE("pga3dp: make_body_from_inertia and make_point_body3dp")
    {
        fmt::println("pga3dp: body builders from a tensor and for a point mass");

        // the tensor builder reproduces the shape builder from its principal moments,
        // byte for byte
        value_t const m = 2.0, w = 0.6, h = 0.2, d = 0.1;
        auto const cub = make_cuboid_body(m, w, h, d);
        auto const gen = make_body_from_inertia(m, m * (h * h + d * d) / 12.0,
                                                m * (w * w + d * d) / 12.0,
                                                m * (w * w + h * h) / 12.0);
        for (size_t i = 0; i < 36; ++i) {
            CHECK(gen.I.data[i] == cub.I.data[i]);
            CHECK(gen.I_inv.data[i] == cub.I_inv.data[i]);
        }

        // with products of inertia the angular block is the classical L = J omega
        value_t const Ixx = 0.5, Iyy = 0.7, Izz = 0.9, Ixy = 0.1, Ixz = -0.05, Iyz = 0.2;
        auto const b = make_body_from_inertia(3.0, Ixx, Iyy, Izz, Ixy, Ixz, Iyz);
        twist3dp const Om{0.3, -1.1, 0.7, 0.0, 0.0, 0.0}; // pure angular velocity
        bivec3dp const L = b.I(Om);
        CHECK(L.mx == doctest::Approx(Ixx * Om.vx - Ixy * Om.vy - Ixz * Om.vz));
        CHECK(L.my == doctest::Approx(-Ixy * Om.vx + Iyy * Om.vy - Iyz * Om.vz));
        CHECK(L.mz == doctest::Approx(-Ixz * Om.vx - Iyz * Om.vy + Izz * Om.vz));
        CHECK(std::abs(L.vx) + std::abs(L.vy) + std::abs(L.vz) < 1e-15); // no linear part
        // and the cached inverse is the inverse
        twist3dp const back = b.I_inv(L);
        CHECK(back.vx == doctest::Approx(Om.vx));
        CHECK(back.vy == doctest::Approx(Om.vy));
        CHECK(back.vz == doctest::Approx(Om.vz));

        // point mass on a massless rod = the simple pendulum: the initial angular
        // acceleration is exactly -g sin(theta) / L, and the swing conserves energy.
        // The point body carries the mass, the rod (a massless carrier) the hinge.
        value_t const g = 9.81, Lr = 0.8, th0 = 0.6;
        dynamic_system3dp sys;
        sys.add_frame(static_frame3dp("W"));
        // the pendulum is ONE revolute body -- the point mass -- with its hinge L away in
        // body coordinates: the massless rod is the pivot offset, not a body of its own.
        // (A rigidly attached mass is the link's body; adding it as a second, unjointed
        // body on the path would be a FREE body, which the tier refuses until Phase F.)
        sys.add_revolute_body(static_frame3dp("bob", vec3dp{0.0, -Lr, 0.0, 1.0}),
                              make_point_body3dp(1.7), vec3dp{0.0, Lr, 0.0, 1.0},
                              vec3dp{0.0, 0.0, 1.0, 0.0}, th0, 0.0, sys.index_of("W"));
        CHECK(sys.joint_accel(sys.index_of("bob")) ==
              doctest::Approx(-g * std::sin(th0) / Lr).epsilon(1e-12));
        value_t const E0 = sys.total_energy();
        value_t max_dE = 0.0;
        for (int i = 0; i < 2000; ++i) {
            sys.step(1.0e-3);
            max_dE = std::max(max_dE, std::abs(sys.total_energy() - E0));
        }
        fmt::println("  point bob on a massless rod: alpha0 = -g sin(th)/L exact, dE/E = "
                     "{:.2e}",
                     max_dE / std::abs(E0));
        CHECK(max_dE / std::abs(E0) < 1e-8);
        fmt::println("");
    }

    TEST_CASE("pga3dp: screw_axis - the screw of a motor and of a twist (D3)")
    {
        fmt::println("pga3dp: screw_axis - Chasles' axis, angle and distance");

        // round trip through the builder: get_motor(l, theta, dist) -> screw_axis gives
        // (l, theta, dist) back -- the FULL angle and distance (rlog carries the halves)
        bivec3dp const l =
            unitize(wdg(vec3dp{0.3, -0.2, 0.5, 1.0}, vec3dp{0.6, 0.8, 0.0, 0.0}));
        value_t const theta = 0.9, dist = 0.35;
        auto const M = get_motor(l, theta, dist);
        auto const s = screw_axis(M);
        CHECK(s.angle == doctest::Approx(theta).epsilon(1e-12));
        CHECK(s.dist == doctest::Approx(dist).epsilon(1e-12));
        CHECK(is_close(s.axis, l));
        CHECK(s.pitch() == doctest::Approx(dist / theta).epsilon(1e-12));
        // and forward again
        CHECK(is_same_motion(get_motor(s.axis, s.angle, s.dist), M));

        // a joint screw is a twist: a revolute's is its pivot line at unit rate, pitch 0
        dynamic_system3dp sys;
        sys.add_frame(static_frame3dp("W"));
        vec3dp const piv{-0.3, 0.1, 0.0, 1.0}, ax{0.0, 0.6, 0.8, 0.0};
        sys.add_revolute_body(static_frame3dp("L", vec3dp{0.5, 0.2, -0.1, 1.0}),
                              make_cuboid_body(1.0, 0.6, 0.1, 0.1), piv, ax, 0.7, 0.0,
                              sys.index_of("W"));
        auto const js = screw_axis(sys.joint_props(1).screw_b);
        CHECK(js.angle == doctest::Approx(1.0));
        CHECK(std::abs(js.dist) < 1e-14);
        CHECK(is_close(js.axis, unitize(wdg(piv, ax))));

        // a pure translation has no finite axis: angle 0, dist = the length, axis = the
        // direction at infinity
        auto const T = get_motor(vec3dp{0.3, -0.4, 1.2, 0.0});
        auto const st = screw_axis(T);
        CHECK(st.angle == 0.0);
        CHECK(st.dist == doctest::Approx(std::sqrt(0.09 + 0.16 + 1.44)).epsilon(1e-12));
        fmt::println("  motor round trip exact; revolute screw = pivot line, pitch 0; "
                     "translation: angle 0, dist = |delta|");
        fmt::println("");
    }

    TEST_CASE("pga3dp: jacobian - analytic columns vs finite differences of rlog (D3)")
    {
        fmt::println("pga3dp: jacobian - analytic vs finite differences, body and space");

        // the 6R arm of the weld test; the hand's body Jacobian column j must equal the
        // finite difference of the hand motor's log w.r.t. q_j:
        //
        //     J_b[:, j] = d/dq_j [ 2 rlog( rrev(M_f(q)) (x) M_f(q + h e_j) ) ]      (h ->
        //     0)
        //
        // central differences, so the truncation error is O(h^2); and the space form is
        // the body form transported by the hand motor, J_s = Ad(M_f) J_b.
        auto const seg = make_cuboid_body(2.0, 0.6, 0.06, 0.06);
        vec3dp const ez{0.0, 0.0, 1.0, 0.0}, ey{0.0, 1.0, 0.0, 0.0};
        value_t const q0[6] = {0.3, -0.5, 0.7, 0.4, -0.6, 0.2};
        dynamic_system3dp sys;
        sys.add_frame(static_frame3dp("W"));
        size_t parent = sys.index_of("W");
        for (int i = 0; i < 6; ++i) {
            sys.add_revolute_body(
                static_frame3dp("L" + std::to_string(i), vec3dp{0.6, 0.0, 0.0, 1.0}), seg,
                vec3dp{-0.3, 0.0, 0.0, 1.0}, (i % 2 == 0) ? ez : ey, q0[i], 0.0, parent);
            parent = sys.index_of("L" + std::to_string(i));
        }
        size_t const hand = parent;
        auto const rj = sys.dof_joints();
        CHECK(rj.size() == 6);

        auto const Jb = sys.jacobian_columns(hand, true);
        auto const Js = sys.jacobian_columns(hand, false);
        mvec3dp_e const Mf = sys.get_pos_trafo(hand, 0);
        value_t const h = 1.0e-5;
        value_t max_err = 0.0;
        for (size_t j = 0; j < 6; ++j) {
            value_t const q = sys.joint_phi(rj[j]);
            sys.set_joint(rj[j], q + h);
            mvec3dp_e const Mp = sys.get_pos_trafo(hand, 0);
            sys.set_joint(rj[j], q - h);
            mvec3dp_e const Mm = sys.get_pos_trafo(hand, 0);
            sys.set_joint(rj[j], q);
            // body twist over the step: the log of the relative motor, central
            twist3dp const fd = (1.0 / h) * rlog(rgpr(rrev(Mm), Mp)); // 2 rlog / (2 h)
            twist3dp const d = fd - Jb[j];
            max_err =
                std::max(max_err, std::sqrt(d.vx * d.vx + d.vy * d.vy + d.vz * d.vz +
                                            d.mx * d.mx + d.my * d.my + d.mz * d.mz));
            // space column = body column transported by the hand motor
            CHECK(is_close(move3dp(Jb[j], Mf), Js[j]));
        }
        fmt::println("  max |J_b column - FD of rlog| = {:.2e} (h = {:.0e})", max_err, h);
        CHECK(max_err < 1e-8);

        // V = J q-dot: with rates set, the space Jacobian reproduces twist_world
        value_t const qd[6] = {0.5, -0.3, 0.8, 0.1, -0.7, 0.4};
        for (size_t j = 0; j < 6; ++j) {
            sys.set_joint_rate(rj[j], qd[j]);
        }
        auto const J = sys.jacobian(hand);
        twist3dp V{};
        for (size_t j = 0; j < 6; ++j)
            V = V + qd[j] * Js[j];
        CHECK(is_close(V, sys.twist_world(hand)));
        CHECK(J.size() == 36);
        CHECK(J[0 * 6 + 2] == Js[2].vx); // row-major: row = component, column = joint
        // a column subset: joints 1 and 4 only, 6 x 2
        auto const Jsub = sys.jacobian(hand, std::vector<size_t>{rj[1], rj[4]});
        CHECK(Jsub.size() == 12);
        CHECK(Jsub[3 * 2 + 1] == Js[4].mx);
        // a motor joint contributes every screw (until 2026-12-24 its first alone,
        // silently): a free body carrying a hinge, the free joint listed first, last and
        // with a frame that has no dof joint, whose column is zero
        {
            dynamic_system3dp fl;
            fl.add_frame(static_frame3dp("W"));
            fl.add_body(static_frame3dp("base", vec3dp{0.3, -0.2, 0.5, 1.0}), seg);
            size_t const base = fl.index_of("base");
            fl.add_revolute_body(static_frame3dp("arm", vec3dp{0.6, 0.0, 0.0, 1.0}), seg,
                                 vec3dp{-0.3, 0.0, 0.0, 1.0}, ez, 0.4, 0.0, base);
            size_t const arm = fl.index_of("arm");
            auto const all = fl.jacobian(arm);
            REQUIRE(all.size() == 6 * 7);
            CHECK(fl.jacobian(arm, std::vector<size_t>{base, arm}) == all);
            auto const J3 =
                fl.jacobian(arm, std::vector<size_t>{arm, fl.index_of("W"), base});
            REQUIRE(J3.size() == 6 * 8);
            for (size_t r = 0; r < 6; ++r) {
                CHECK(J3[r * 8 + 0] == all[r * 7 + 6]);
                CHECK(J3[r * 8 + 1] == 0.0);
                for (size_t c = 0; c < 6; ++c)
                    CHECK(J3[r * 8 + 2 + c] == all[r * 7 + c]);
            }
        }
        // a joint that is no ancestor of the queried frame has a zero column
        auto const J2 = sys.jacobian_columns(rj[2]);
        CHECK(std::abs(J2[5].vx) + std::abs(J2[5].mx) == 0.0);
        fmt::println("");
    }

    TEST_CASE("pga3dp: screw_system - span and rcmt-closure, mobility (W1)")
    {
        fmt::println("pga3dp: screw_system - span vs. Lie closure of joint screws");

        // Selig ch. 8 / Featherstone 8.10: the closure of a screw system under the
        // bracket (rcmt). A subalgebra is sufficient for one loop's finite mobility, not
        // necessary (the Bennett loop below), and says nothing about a serial chain.
        vec3dp const O{0.0, 0.0, 0.0, 1.0}, P{1.0, 0.0, 0.0, 1.0}, Q{0.0, 1.0, 0.5, 1.0};
        vec3dp const ez{0.0, 0.0, 1.0, 0.0}, ex{1.0, 0.0, 0.0, 0.0};
        bivec3dp const L1 = wdg(O, ez), L2 = wdg(P, ez), L3 = wdg(Q, ez), L4 = wdg(Q, ex);

        auto const one = screw_system({L1});
        CHECK(one.span == 1);
        CHECK(one.closure == 1); // a single screw is its own subalgebra

        // two parallel axes: span 2, bracket = the translation perpendicular to the
        // plane through them -> the planar subalgebra, closure 3, and it stops there
        auto const par = screw_system({L1, L2});
        CHECK(par.span == 2);
        CHECK(par.closure == 3);
        // three parallel axes (a planar linkage) already span the planar subalgebra
        auto const planar = screw_system({L1, L2, L3});
        CHECK(planar.span == 3);
        CHECK(planar.closure == 3);
        // two skew screws generate all of se(3)
        auto const skew = screw_system({L1, L4});
        CHECK(skew.span == 2);
        CHECK(skew.closure == 6);
        // a dependent set: the same axis twice counts once
        auto const dep = screw_system({L1, 2.0 * L1});
        CHECK(dep.span == 1);
        fmt::println("  one: ({},{})  parallel pair: ({},{})  planar triple: ({},{})  "
                     "skew pair: ({},{})",
                     one.span, one.closure, par.span, par.closure, planar.span,
                     planar.closure, skew.span, skew.closure);
        fmt::println("");
    }

    TEST_CASE("pga3dp: screw_system - a Bennett loop moves although its closure is se(3)")
    {
        fmt::println(
            "pga3dp: screw_system - a Bennett loop moves although its closure is "
            "se(3)");

        // A subalgebra is sufficient for one loop's finite mobility, not necessary. A
        // closed loop in space must satisfy six constraint equations, so four revolute
        // joints are rigid by counting (4 - 6 = -2 degrees of freedom); Bennett's loop
        // (G. T. Bennett, Proc. London Math. Soc. (2) 13, 1914; Denavit-Hartenberg links
        // a, alpha / b, beta / a, alpha / b, beta with a / sin(alpha) = b / sin(beta)) is
        // the exception and closes at every crank angle --
        // one degree of freedom through finite motion -- while its four screws span 3
        // and close to all of se(3). The loop is closed numerically at three crank
        // angles (theta_3 = s theta_1, theta_4 = s theta_2, s = +-1), as plain 4 x 4
        // matrices, so the check does not lean on the library it tests.
        using M4 = std::array<std::array<double, 4>, 4>;
        double const a = 1.0, al = deg2rad(60.0), be = deg2rad(40.0);
        double const b = a * std::sin(be) / std::sin(al);
        std::array<double, 4> const A{a, b, a, b}, AL{al, be, al, be};
        auto mul = [](M4 const& X, M4 const& Y) {
            M4 Z{};
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    for (int k = 0; k < 4; ++k)
                        Z[i][j] += X[i][k] * Y[k][j];
            return Z;
        };
        auto dh = [](double t, double aa, double alp) {
            double const ct = std::cos(t), st = std::sin(t), ca = std::cos(alp),
                         sa = std::sin(alp);
            return M4{{{ct, -st * ca, st * sa, aa * ct},
                       {st, ct * ca, -ct * sa, aa * st},
                       {0.0, sa, ca, 0.0},
                       {0.0, 0.0, 0.0, 1.0}}};
        };
        // the chain's end transform, and the joint axes (point, direction) on the way
        auto chain = [&](std::array<double, 4> const& th, std::vector<bivec3dp>* axes) {
            M4 T{{{1.0, 0.0, 0.0, 0.0},
                  {0.0, 1.0, 0.0, 0.0},
                  {0.0, 0.0, 1.0, 0.0},
                  {0.0, 0.0, 0.0, 1.0}}};
            for (int k = 0; k < 4; ++k) {
                if (axes) {
                    axes->push_back(join(vec3dp{T[0][3], T[1][3], T[2][3], 1.0},
                                         vec3dp{T[0][2], T[1][2], T[2][2], 0.0}));
                }
                T = mul(T, dh(th[k], A[k], AL[k]));
            }
            return T;
        };
        auto err = [&](double t1, double t2, double sg) {
            M4 const T = chain({t1, t2, sg * t1, sg * t2}, nullptr);
            double e = 0.0;
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    e = std::max(e, std::abs(T[i][j] - (i == j ? 1.0 : 0.0)));
            return e;
        };

        for (double const t1d : {30.0, 50.0, 80.0}) {
            CAPTURE(t1d);
            double const t1 = deg2rad(t1d);
            // coarse scan over theta_2 and both branches, then a ternary refinement
            double best = 1.0e300, t2 = 0.0, sg = 1.0;
            for (double const sv : {1.0, -1.0}) {
                for (int i = 0; i <= 7200; ++i) {
                    double const t = -pi + 2.0 * pi * i / 7200.0;
                    double const e = err(t1, t, sv);
                    if (e < best) {
                        best = e;
                        t2 = t;
                        sg = sv;
                    }
                }
            }
            double lo = t2 - 2.0e-3, hi = t2 + 2.0e-3;
            for (int it = 0; it < 200; ++it) {
                double const m1 = lo + (hi - lo) / 3.0, m2 = hi - (hi - lo) / 3.0;
                if (err(t1, m1, sg) < err(t1, m2, sg)) hi = m2;
                else lo = m1;
            }
            t2 = 0.5 * (lo + hi);
            std::vector<bivec3dp> axes;
            chain({t1, t2, sg * t1, sg * t2}, &axes);
            auto const sys = screw_system(axes, 1.0e-8);
            CHECK(err(t1, t2, sg) < 1.0e-10); // the loop closes: it moves
            CHECK(sys.span == 3);             // instantaneous mobility 4 - 3 = 1
            CHECK(sys.closure == 6);          // and yet no subalgebra
            fmt::println("  theta_1 = {:4.0f} deg: closure error {:.1e}, span {}, "
                         "closure {}",
                         t1d, err(t1, t2, sg), sys.span, sys.closure);
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: joint torque - an actuator as a generalised force")
    {
        fmt::println("pga3dp: dynamic_system3dp - joint torque (actuator)");

        // a gravity pendulum about the z axis: a bar of mass m, centre l below the pivot
        value_t const m = 2.0, l = 0.5, g = 9.81, w = 0.05;
        value_t const I_piv = m * (w * w + 4.0 * l * l) / 12.0 + m * l * l;
        auto make = [&](value_t gg) {
            dynamic_system3dp s;
            s.set_gravity(vec3dp{0.0, -gg, 0.0, 0.0});
            s.add_frame(static_frame3dp("W"));
            s.add_revolute_body(static_frame3dp("P", vec3dp{0.0, -l, 0.0, 1.0}, vec3dp{}),
                                make_cuboid_body(m, w, 2.0 * l, w),
                                vec3dp{0.0, l, 0.0, 1.0}, vec3dp{0.0, 0.0, 1.0, 0.0});
            return s;
        };

        // a torque of zero changes nothing, bit for bit
        {
            auto a = make(g), b = make(g);
            b.set_joint_torque(1, [](value_t) { return 0.0; });
            a.set_joint(1, 0.3);
            b.set_joint(1, 0.3);
            for (int i = 0; i < 200; ++i) {
                a.step(1e-3);
                b.step(1e-3);
            }
            CHECK(a.joint_phi(1) == b.joint_phi(1));
            CHECK(a.joint_omega(1) == b.joint_omega(1));
        }
        // sign and magnitude: at rest a torque tau gives q-ddot = tau / I_pivot
        {
            auto s = make(0.0);
            s.set_joint_torque(1, [](value_t) { return 0.7; });
            CHECK(s.joint_accel(1) == doctest::Approx(0.7 / I_piv).epsilon(1e-12));
        }
        // a constant torque against gravity settles (damped) at m g l sin(q) = tau
        {
            auto s = make(g);
            value_t const tau = 0.3 * m * g * l;
            s.set_joint_torque(1, [tau](value_t) { return tau; });
            s.set_joint_spring_damper(1, 0.0, 2.0);
            for (int i = 0; i < 20000; ++i)
                s.step(1e-3);
            CHECK(s.joint_phi(1) == doctest::Approx(std::asin(0.3)).epsilon(1e-7));
        }
        // the change of total energy is the actuator's work integral(tau q-dot dt); the
        // trapezoid integral is second order: the mismatch falls 4x per halving of dt
        {
            auto work_err = [&](value_t dt) {
                auto s = make(g);
                s.set_joint_torque(1, [](value_t t) { return 1.5 * std::sin(3.0 * t); });
                value_t const E0 = s.total_energy();
                value_t W = 0.0;
                for (int i = 0; i * dt < 2.0; ++i) {
                    value_t const p = 1.5 * std::sin(3.0 * s.time()) * s.joint_omega(1);
                    s.step(dt);
                    value_t const p_new =
                        1.5 * std::sin(3.0 * s.time()) * s.joint_omega(1);
                    W += 0.5 * (p + p_new) * dt;
                }
                return std::abs(s.total_energy() - E0 - W);
            };
            value_t const e1 = work_err(2e-3), e2 = work_err(1e-3);
            CHECK(e1 > 1e-9);
            CHECK(e1 / e2 == doctest::Approx(4.0).epsilon(0.1));
        }
        // a driven joint ignores a torque: its coordinate is prescribed
        {
            auto s = make(g);
            s.set_driven_rate(1, 0.5);
            s.set_joint_torque(1, [](value_t) { return 100.0; });
            for (int i = 0; i < 1000; ++i)
                s.step(1e-3);
            CHECK(s.joint_phi(1) == doctest::Approx(0.5).epsilon(1e-12));
        }
        // the motor-joint form: a spherical joint (3 screws) with one generalised force
        // per screw; the solve returns M q-ddot = tau (the fold lands on the right index)
        {
            dynamic_system3dp s;
            s.set_gravity(vec3dp{});
            s.add_frame(static_frame3dp("W"));
            s.add_spherical_body(
                static_frame3dp("B", vec3dp{0.0, -0.4, 0.0, 1.0}, vec3dp{}),
                make_cuboid_body(3.0, 0.2, 0.8, 0.1), vec3dp{0.0, 0.4, 0.0, 1.0});
            std::vector<value_t> const tau{0.3, -2.0, 0.5};
            s.set_joint_torque(1, [tau](value_t) { return tau; });
            auto const M = s.mass_matrix();
            auto const qdd = s.joint_accelerations();
            REQUIRE(qdd.size() == 3);
            for (size_t r = 0; r < 3; ++r) {
                value_t acc = 0.0;
                for (size_t c = 0; c < 3; ++c)
                    acc += M[3 * r + c] * qdd[c];
                CHECK(acc == doctest::Approx(tau[r]).epsilon(1e-9).scale(1.0));
            }
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: assemble at a least-squares floor - stall vs failure")
    {
        fmt::println("pga3dp: closed_loop_system3dp::assemble - the stall tolerance");

        // the 3D mirror of the 2D stall-tolerance gate (see there): a closure whose
        // residual floor is the length mismatch returns it; a large mismatch throws
        auto make = [](value_t mismatch) {
            closed_loop_system3dp cl;
            cl.add_frame(static_frame3dp("W"));
            cl.add_revolute_body(
                static_frame3dp("bar", vec3dp{0.3, 0.0, 0.0, 1.0}, vec3dp{}),
                make_cuboid_body(2.0, 0.6, 0.06, 0.06), vec3dp{-0.3, 0.0, 0.0, 1.0},
                vec3dp{0.0, 0.0, 1.0, 0.0}, 0.0, 0.0, 0);
            cl.add_loop_constraint(loop_constraint3dp{
                1, vec3dp{0.3, 0.0, 0.0, 1.0}, 0, vec3dp{0.6 + mismatch, 0.0, 0.0, 1.0},
                constraint3dp::coincidence});
            return cl;
        };
        {
            auto cl = make(3.0e-4);
            value_t g = -1.0;
            CHECK_NOTHROW(g = cl.assemble());
            CHECK(g == doctest::Approx(3.0e-4).epsilon(0.05).scale(0.0));
        }
        {
            auto cl = make(1.0e-2);
            CHECK_THROWS(cl.assemble());
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: mass_bias / constraint_jacobian - the EoM read off (L4)")
    {
        fmt::println("pga3dp: mass_bias() and constraint_jacobian() accessors");

        // the public read-off of  M(q) q-ddot = RHS + tau - G^T lambda  for an external
        // control law (computed torque) -- the 3D mirror of the 2D case. Falsified the
        // same way (forcing with_joint_torques = true; flipping an FD column sign).

        value_t const m = 2.0, l = 0.5, g = 9.81, w = 0.05;

        // -- open chain: a pendulum carrying every PASSIVE force element
        {
            dynamic_system3dp s;
            s.set_gravity(vec3dp{0.0, -g, 0.0, 0.0});
            s.add_frame(static_frame3dp("W"));
            s.add_revolute_body(static_frame3dp("P", vec3dp{0.0, -l, 0.0, 1.0}, vec3dp{}),
                                make_cuboid_body(m, w, 2.0 * l, w),
                                vec3dp{0.0, l, 0.0, 1.0}, vec3dp{0.0, 0.0, 1.0, 0.0}, 0.4,
                                0.7);
            s.set_joint_spring_damper(1, 3.0, 0.2, 0.1);
            s.set_applied_wrench(
                1, [](value_t) { return bivec3dp{0.4, 0.0, -0.6, 0.1, 0.2, 0.0}; });

            auto const [M, RHS] = s.mass_bias();
            REQUIRE(M.size() == 1);
            REQUIRE(RHS.size() == 1);

            auto const Mm = s.mass_matrix();
            CHECK(M[0] == doctest::Approx(Mm[0]).epsilon(1e-13));

            auto const qdd = lu_solve(M, RHS, 1);
            auto const qdd_sys = s.joint_accelerations();
            CHECK(qdd[0] == doctest::Approx(qdd_sys[0]).epsilon(1e-12));

            // the EXCLUSION: an actuator torque leaves RHS bit-identical, the
            // accelerations shift by exactly M^-1 tau
            value_t const tau = 0.8;
            s.set_joint_torque(1, [tau](value_t) { return tau; });
            auto const [M2, RHS2] = s.mass_bias();
            CHECK(M2[0] == M[0]);
            CHECK(RHS2[0] == RHS[0]); // bit-identical: tau is NOT in the bias
            std::vector<value_t> rhs_tau{RHS2[0] + tau};
            auto const qdd_tau = lu_solve(M2, rhs_tau, 1);
            CHECK(qdd_tau[0] ==
                  doctest::Approx(s.joint_accelerations()[0]).epsilon(1e-12));
            fmt::println("  pendulum: qdd = {:.6f}, with tau = {:.6f}", qdd_sys[0],
                         qdd_tau[0]);
        }

        // -- a kinematically DRIVEN child carrying inertia: mass_bias()'s M retains the
        //    moving-base inertia, which mass_matrix() does not include
        {
            dynamic_system3dp s;
            s.set_gravity(vec3dp{0.0, -g, 0.0, 0.0});
            s.add_frame(static_frame3dp("W"));
            s.add_revolute_body(static_frame3dp("P", vec3dp{0.0, -l, 0.0, 1.0}, vec3dp{}),
                                make_cuboid_body(m, w, 2.0 * l, w),
                                vec3dp{0.0, l, 0.0, 1.0}, vec3dp{0.0, 0.0, 1.0, 0.0}, 0.3,
                                0.0);
            s.add_revolute_body(static_frame3dp("D", vec3dp{0.0, -l, 0.0, 1.0}, vec3dp{}),
                                make_cuboid_body(1.5, 0.3, 0.3, 0.05),
                                vec3dp{0.0, 0.0, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 0.0},
                                0.0, 0.0, 1);
            s.set_driven_rate(2, 5.0);
            auto const [M, RHS] = s.mass_bias();
            REQUIRE(M.size() == 1);
            CHECK(M[0] > s.mass_matrix()[0]);
            auto const qdd = lu_solve(M, RHS, 1);
            CHECK(qdd[0] == doctest::Approx(s.joint_accelerations()[0]).epsilon(1e-12));
        }

        // -- closed loop: constraint_jacobian() against central finite differences of
        //    the residual, coordinate by coordinate, with all three constraint kinds
        //    active at once (coincidence 3 rows, distance 1, frame 6) on a spatial
        //    3R chain whose axes do not align
        {
            auto const seg = make_cuboid_body(2.0, 0.6, 0.06, 0.06);
            auto unit = [](vec3dp const& p) {
                return vec3dp{p.x / p.w, p.y / p.w, p.z / p.w, 1.0};
            };
            closed_loop_system3dp cl;
            cl.add_frame(static_frame3dp("W"));
            cl.add_revolute_body(
                static_frame3dp("b1", vec3dp{0.3, 0.0, 0.0, 1.0}, vec3dp{}), seg,
                vec3dp{-0.3, 0.0, 0.0, 1.0}, vec3dp{0.0, 0.0, 1.0, 0.0}, 0.35, 0.0,
                cl.index_of("W"));
            cl.add_revolute_body(
                static_frame3dp("b2", vec3dp{0.6, 0.0, 0.0, 1.0}, vec3dp{}), seg,
                vec3dp{-0.3, 0.0, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 0.0}, -0.55, 0.0,
                cl.index_of("b1"));
            cl.add_revolute_body(
                static_frame3dp("b3", vec3dp{0.6, 0.0, 0.0, 1.0}, vec3dp{}), seg,
                vec3dp{-0.3, 0.0, 0.0, 1.0}, vec3dp{1.0, 0.0, 0.0, 0.0}, 0.25, 0.0,
                cl.index_of("b2"));
            size_t const W = cl.index_of("W");
            size_t const b2 = cl.index_of("b2"), b3 = cl.index_of("b3");
            vec3dp const tip_b{0.3, 0.0, 0.0, 1.0};
            vec3dp const t3 = unit(move3dp(tip_b, cl.system().get_pos_trafo(b3, 0)));
            vec3dp const t2 = unit(move3dp(tip_b, cl.system().get_pos_trafo(b2, 0)));
            vec3dp const a2{t2.x + 0.4, t2.y + 0.5, t2.z - 0.3, 1.0};
            value_t const L2 =
                std::sqrt((t2.x - a2.x) * (t2.x - a2.x) + (t2.y - a2.y) * (t2.y - a2.y) +
                          (t2.z - a2.z) * (t2.z - a2.z));
            cl.add_loop_constraint(
                loop_constraint3dp{b3, tip_b, W, t3, constraint3dp::coincidence});
            cl.add_loop_constraint(
                loop_constraint3dp{b2, tip_b, W, a2, constraint3dp::distance, L2});
            // the weld's ground side is a static frame AT b3's current pose, so the
            // orientation residual (a rotation VECTOR, the log) is zero at the test
            // configuration -- G is the velocity-level Jacobian, and d(log)/dq equals
            // the relative angular rate exactly at closure (dexp^-1(0) = id); away from
            // closure the two differ by the dexp factor, which is G's operating
            // condition (GGL keeps g ~ 0), not a defect
            auto const pw = pose3dp_from_motor(cl.system().get_pos_trafo(b3, 0));
            cl.add_frame(static_frame3dp("Wg", pw.origin, pw.rot), W);
            cl.add_loop_constraint(loop_constraint3dp{b3, tip_b, cl.index_of("Wg"), tip_b,
                                                      constraint3dp::frame});

            size_t const mrows = cl.constraint_rows();
            auto const rj = cl.system().dof_joints();
            size_t const n = rj.size();
            REQUIRE(mrows == 10); // 3 + 1 + 6
            REQUIRE(n == 3);
            auto const G = cl.constraint_jacobian();
            REQUIRE(G.size() == mrows * n);

            value_t const h = 1e-6;
            value_t max_err = 0.0;
            for (size_t c = 0; c < n; ++c) {
                value_t const q0 = cl.system().joint_phi(rj[c]);
                cl.system().set_joint(rj[c], q0 + h);
                auto const gp = cl.residual();
                cl.system().set_joint(rj[c], q0 - h);
                auto const gm = cl.residual();
                cl.system().set_joint(rj[c], q0); // restore
                for (size_t r = 0; r < mrows; ++r) {
                    value_t const fd = (gp[r] - gm[r]) / (2.0 * h);
                    max_err = std::max(max_err, std::abs(G[r * n + c] - fd));
                }
            }
            fmt::println("  constraint_jacobian vs FD of the residual: max err = {:.2e}",
                         max_err);
            CHECK(max_err < 1e-8);
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: dynamic_system3dp - total mass, centre of mass, gravity wrench")
    {
        fmt::println("pga3dp: mass distribution -- total_mass / centre_of_mass / "
                     "gravity_wrench");
        dynamic_system3dp sys;
        sys.add_frame(static_frame3dp("W"));
        sys.add_body(static_frame3dp("hub", vec3dp{1.0, 2.0, 3.0, 1.0}),
                     make_cuboid_body(4.0, 0.2, 0.2, 0.2));
        sys.add_revolute_body(static_frame3dp("link", vec3dp{0.5, 0.0, 0.0, 1.0}),
                              make_cuboid_body(2.0, 0.5, 0.05, 0.05),
                              vec3dp{-0.25, 0.0, 0.0, 1.0}, vec3dp{0.0, 0.0, 1.0, 0.0},
                              0.0, 0.0, sys.index_of("hub"));
        CHECK(sys.total_mass() == doctest::Approx(6.0).epsilon(1e-12));
        vec3dp const c = sys.centre_of_mass();
        CHECK(c.x == doctest::Approx((4.0 * 1.0 + 2.0 * 1.5) / 6.0).epsilon(1e-12));
        CHECK(c.y == doctest::Approx(2.0).epsilon(1e-12));
        CHECK(c.z == doctest::Approx(3.0).epsilon(1e-12));
        bivec3dp const W = sys.gravity_wrench();
        bivec3dp const Mc = moment_about(c, W);
        CHECK(std::abs(Mc.mx) + std::abs(Mc.my) + std::abs(Mc.mz) < 1e-12);
        // the identity behind the centre of mass: the summed force lines have the same
        // moment about ANY point as ONE force line of the total weight through the CoM
        bivec3dp const W1 = wdg(c, 6.0 * sys.gravity());
        for (vec3dp const& R : {O_3dp, vec3dp{-2.0, 0.5, 4.0, 1.0}}) {
            bivec3dp const Mo = moment_about(R, W), M1 = moment_about(R, W1);
            CHECK(Mo.mx == doctest::Approx(M1.mx).epsilon(1e-12));
            CHECK(Mo.my == doctest::Approx(M1.my).epsilon(1e-12));
            CHECK(Mo.mz == doctest::Approx(M1.mz).epsilon(1e-12));
        }
        fmt::println("  m = 6 kg, CoM = ({:.4f}, {:.4f}, {:.4f})", c.x, c.y, c.z);
        fmt::println("");
    }

    TEST_CASE("pga3dp: dynamic_system3dp - total momentum")
    {
        fmt::println("pga3dp: total_momentum -- linear part, angular part, impulse");
        // The 2D case in space: a tumbling hub (free body) carrying a swinging link. The
        // momentum of the whole mechanism is ONE bivector, and each reading is checked
        // against a reference that does not use it:
        //
        //     linear part             = total_mass() * centre_of_mass_velocity()
        //     moment about the CoM    = sum_i I_i w_i + m_i (c_i - C) x v_i
        //     P(T) - P(0)             = integral of gravity_wrench() dt
        //
        // with each w_i read from three point velocities of its body and I_i the
        // cuboid's principal moments (both frames are unrotated at t = 0).
        value_t const m_h = 4.0, m_l = 2.0;
        vec3dp const I_h{m_h * (0.3 * 0.3 + 0.25 * 0.25) / 12.0,
                         m_h * (0.2 * 0.2 + 0.25 * 0.25) / 12.0,
                         m_h * (0.2 * 0.2 + 0.3 * 0.3) / 12.0, 0.0};
        vec3dp const I_l{m_l * (0.05 * 0.05 + 0.05 * 0.05) / 12.0,
                         m_l * (0.5 * 0.5 + 0.05 * 0.05) / 12.0,
                         m_l * (0.5 * 0.5 + 0.05 * 0.05) / 12.0, 0.0};
        auto build = [&] {
            dynamic_system3dp s;
            s.add_frame(static_frame3dp("W"));
            s.add_body(static_frame3dp("hub", vec3dp{1.0, 2.0, 3.0, 1.0}),
                       make_cuboid_body(m_h, 0.2, 0.3, 0.25),
                       kin_state3dp{.vel = vec3dp{0.3, -0.2, 0.1, 0.0},
                                    .omega = vec3dp{0.2, 0.7, -0.4, 0.0}});
            s.add_revolute_body(static_frame3dp("link", vec3dp{0.5, 0.0, 0.0, 1.0}),
                                make_cuboid_body(m_l, 0.5, 0.05, 0.05),
                                vec3dp{-0.25, 0.0, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 0.0},
                                0.0, 1.5, s.index_of("hub"));
            return s;
        };
        auto nrm6 = [](bivec3dp const& b) {
            return std::sqrt(b.vx * b.vx + b.vy * b.vy + b.vz * b.vz + b.mx * b.mx +
                             b.my * b.my + b.mz * b.mz);
        };
        dynamic_system3dp sys = build();
        size_t const hub = sys.index_of("hub"), link = sys.index_of("link");
        bivec3dp const P = sys.total_momentum();
        value_t const M = sys.total_mass();
        vec3dp const vC = sys.centre_of_mass_velocity();
        CHECK(P.vx == doctest::Approx(M * vC.x).epsilon(1e-12));
        CHECK(P.vy == doctest::Approx(M * vC.y).epsilon(1e-12));
        CHECK(P.vz == doctest::Approx(M * vC.z).epsilon(1e-12));

        vec3dp const C = sys.centre_of_mass();
        auto body_L = [&](size_t i, value_t m, vec3dp const& I) {
            vec3dp const c = unitize(move3dp(O_3dp, sys.get_pos_trafo(i, 0)));
            vec3dp const v = sys.point_velocity(c, i);
            // a rigid body: v(c + u) - v(c) = w x u, so e1 gives (0, wz, -wy) and e2
            // gives (-wz, 0, wx)
            vec3dp const d1 = sys.point_velocity(vec3dp{c.x + 1.0, c.y, c.z, 1.0}, i) - v;
            vec3dp const d2 = sys.point_velocity(vec3dp{c.x, c.y + 1.0, c.z, 1.0}, i) - v;
            vec3dp const w{d2.z, -d1.z, d1.y, 0.0};
            vec3dp const r{c.x - C.x, c.y - C.y, c.z - C.z, 0.0};
            return vec3dp{I.x * w.x + m * (r.y * v.z - r.z * v.y),
                          I.y * w.y + m * (r.z * v.x - r.x * v.z),
                          I.z * w.z + m * (r.x * v.y - r.y * v.x), 0.0};
        };
        vec3dp const L_ref = body_L(hub, m_h, I_h) + body_L(link, m_l, I_l);
        bivec3dp const L = moment_about(C, P);
        CHECK(L.mx == doctest::Approx(L_ref.x).epsilon(1e-12));
        CHECK(L.my == doctest::Approx(L_ref.y).epsilon(1e-12));
        CHECK(L.mz == doctest::Approx(L_ref.z).epsilon(1e-12));
        // falsified: a partial sum misses what the joint exchanges -- the hub alone
        bivec3dp const Ph = sys.momentum_world(hub);
        CHECK(std::abs(Ph.vx - M * vC.x) > 0.1);

        { // the impulse of the only external wrench is the change of momentum
            dynamic_system3dp s = build();
            value_t const dt = 1.0e-3;
            int const n = 1000;
            bivec3dp const P0 = s.total_momentum(), Ph0 = s.momentum_world(hub);
            bivec3dp J = (0.5 * dt) * s.gravity_wrench();
            for (int k = 1; k <= n; ++k) {
                s.step(dt);
                J = J + ((k == n) ? 0.5 * dt : dt) * s.gravity_wrench();
            }
            value_t const rel = nrm6(s.total_momentum() - P0 - J) / nrm6(J);
            value_t const rel_h = nrm6(s.momentum_world(hub) - Ph0 - J) / nrm6(J);
            fmt::println("  |dP - impulse| / |impulse| = {:.2e} (the hub alone: {:.2e})",
                         rel, rel_h);
            CHECK(rel < 1e-9);
            CHECK(rel_h > 1e-2);
        }
        fmt::println("  M v_C = ({:.4f}, {:.4f}, {:.4f}), L_C = ({:.6f}, {:.6f}, {:.6f})",
                     M * vC.x, M * vC.y, M * vC.z, L_ref.x, L_ref.y, L_ref.z);
        fmt::println("");
    }

    TEST_CASE("pga3dp: closed_loop_system3dp - the impact map (W2)")
    {
        fmt::println("pga3dp: closed_loop_system3dp - the impact map (W2)");

        // The 2D rod-onto-pin impact in space: a slender cuboid (free body, cm at the
        // origin, length L along x) falls along -y with no rotation and no gravity; its
        // -x end reaches a fixed ball joint (a coincidence constraint: three rows). The
        // plastic impact pins the end and the rod rotates about z through the pin --
        // angular momentum about the pin is conserved through the impact:
        //
        //     m v L/2 = (I_zz + m L^2/4) w,     v_cm+ = w L/2,     T+ = 1/2 I_pin w^2,
        //
        // the impulse is the momentum change m (v_cm+ - v_cm-) = -Λ, and the other two
        // rotations stay zero (no angular momentum about x or y to conserve).
        value_t const m = 2.0, L = 1.0, h = 0.02, v = 1.0;
        auto const rod = make_cuboid_body(m, L, h, h);
        value_t const I_pin = m * (L * L + h * h) / 12.0 + m * L * L / 4.0;
        value_t const w_ref = -m * v * (L / 2.0) / I_pin;
        vec3dp const end_b{-0.5, 0.0, 0.0, 1.0};
        auto build = [&](value_t vy, value_t vx = 0.0) {
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{});
            cl.add_frame(static_frame3dp("W"));
            cl.add_body(static_frame3dp("rod", vec3dp{0.0, 0.0, 0.0, 1.0}), rod,
                        kin_state3dp{.vel = vec3dp{vx, vy, 0.0, 0.0}});
            size_t const c = cl.add_loop_constraint(
                loop_constraint3dp{cl.index_of("rod"), end_b, cl.index_of("W"), end_b,
                                   constraint3dp::coincidence});
            cl.set_loop_active(c, false);
            return std::pair{std::move(cl), c};
        };
        auto vel_at = [](closed_loop_system3dp& cl, vec3dp const& Pb) {
            size_t const r = cl.index_of("rod");
            vec3dp const P = unitize(move3dp(Pb, cl.system().get_pos_trafo(r, 0)));
            return cl.system().point_velocity(P, r);
        };

        { // plastic touchdown: the analytic post-impact state
            auto [cl, c] = build(-v);
            value_t const T0 = cl.system().total_energy();
            std::vector<value_t> const Lam = cl.activate_loop_with_impact(c, 0.0);
            REQUIRE(Lam.size() == 3);
            vec3dp const ve = vel_at(cl, end_b);
            CHECK(std::abs(ve.x) + std::abs(ve.y) + std::abs(ve.z) < 1e-12); // pinned
            vec3dp const vc = vel_at(cl, O_3dp);
            value_t const w = vc.y / (L / 2.0);
            CHECK(w == doctest::Approx(w_ref).epsilon(1e-12));
            CHECK(std::abs(vc.x) + std::abs(vc.z) < 1e-12);
            value_t const T1 = cl.system().total_energy();
            CHECK(T1 == doctest::Approx(0.5 * I_pin * w * w).epsilon(1e-12));
            CHECK(T1 / T0 == doctest::Approx(0.75).epsilon(1e-3));
            // impulse = momentum change = -Λ, componentwise (v_cm- = (0, -v, 0))
            CHECK(-Lam[0] == doctest::Approx(m * vc.x).epsilon(1e-12));
            CHECK(-Lam[1] == doctest::Approx(m * (vc.y + v)).epsilon(1e-12));
            CHECK(-Lam[2] == doctest::Approx(m * vc.z).epsilon(1e-12));
            CHECK(Lam[1] < 0.0); // pressed on the pin, like a loaded foot's λ_y
            for (int i = 0; i < 500; ++i)
                cl.step(1.0e-3);
            CHECK(std::abs(cl.system().total_energy() - T1) / T1 < 1e-9);
            fmt::println("  plastic: w = {:.4f}, T+/T- = {:.4f}, Λ = ({:.3f}, {:.3f}, "
                         "{:.3f})",
                         w, T1 / T0, Lam[0], Lam[1], Lam[2]);
        }
        { // restitution e = 1/2: the end rebounds at half its closing speed
            auto [cl, c] = build(-v);
            cl.activate_loop_with_impact(c, 0.5);
            vec3dp const ve = vel_at(cl, end_b);
            CHECK(ve.y == doctest::Approx(0.5 * v).epsilon(1e-12));
            CHECK(std::abs(ve.x) + std::abs(ve.z) < 1e-12);
            CHECK(cl.system().total_energy() < 0.5 * m * v * v);
        }
        { // e acts on EVERY row: a point contact's rows include the tangential ones, so
          // a sliding end comes back with -e times its sliding velocity too (the
          // impact() doc block; a normal-only restitution is impact_to, below)
            auto [cl, c] = build(-v, 0.3);
            vec3dp const before = vel_at(cl, end_b);
            cl.activate_loop_with_impact(c, 0.5);
            vec3dp const ve = vel_at(cl, end_b);
            CHECK(ve.x == doctest::Approx(-0.5 * before.x).epsilon(1e-12));
            CHECK(ve.y == doctest::Approx(-0.5 * before.y).epsilon(1e-12));
            // FALSIFICATION: a normal-only restitution would keep the sliding velocity
            CHECK(std::abs(ve.x - before.x) > 0.1 * std::abs(before.x));
        }
        { // zero closing velocity: no impulse, the state untouched to the bit
            auto [cl, c] = build(0.0);
            auto const before = cl.system().joint_rates(cl.index_of("rod"));
            std::vector<value_t> const Lam = cl.activate_loop_with_impact(c, 0.0);
            for (value_t const l : Lam)
                CHECK(l == 0.0);
            auto const after = cl.system().joint_rates(cl.index_of("rod"));
            for (size_t k = 0; k < before.size(); ++k)
                CHECK(after[k] == before[k]);
        }
        { // a restitution per row: equal entries are impact(e), to the bit
            auto [cl1, c1] = build(-v, 0.3);
            auto [cl2, c2] = build(-v, 0.3);
            cl1.set_loop_active(c1, true);
            cl2.set_loop_active(c2, true);
            std::vector<value_t> const L1 = cl1.impact(0.5);
            std::vector<value_t> const L2 = cl2.impact(std::vector<value_t>(3, 0.5));
            REQUIRE(L1.size() == L2.size());
            for (size_t i = 0; i < L1.size(); ++i)
                CHECK(L1[i] == L2[i]);
            auto const r1 = cl1.system().joint_rates(cl1.index_of("rod"));
            auto const r2 = cl2.system().joint_rates(cl2.index_of("rod"));
            for (size_t k = 0; k < r1.size(); ++k)
                CHECK(r1[k] == r2[k]);
        }
        { // onto prescribed row velocities: the sliding end rebounds along y at half its
          // closing speed and sticks along x and z -- the contact layer's restitution;
          // the row velocities are the end's velocity
            auto [cl, c] = build(-v, 0.3);
            cl.set_loop_active(c, true);
            vec3dp const before = vel_at(cl, end_b);
            std::vector<value_t> const Gv = cl.constraint_rates();
            REQUIRE(Gv.size() == 3);
            CHECK(Gv[0] == doctest::Approx(before.x).epsilon(1e-12));
            CHECK(Gv[1] == doctest::Approx(before.y).epsilon(1e-12));
            CHECK(std::abs(Gv[2]) < 1e-12);
            value_t const T0 = cl.system().total_energy();
            cl.impact_to({0.0, -0.5 * Gv[1], 0.0});
            vec3dp const ve = vel_at(cl, end_b);
            CHECK(std::abs(ve.x) + std::abs(ve.z) < 1e-12);
            CHECK(ve.y == doctest::Approx(0.5 * v).epsilon(1e-12));
            CHECK(cl.system().total_energy() < T0);
            // FALSIFICATION: impact(0.5) sends the end back along x at -0.5 * 0.3
            CHECK(std::abs(ve.x - (-0.5 * before.x)) > 0.1);
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: ground_contact3dp - touchdown, slope plane, flat foot, guard")
    {
        fmt::println("pga3dp: ground_contact3dp - unilateral contact by events (3D)");

        // The 2D chapter's rod in space: a slender cuboid (free body, cm at height h
        // above the floor z = 0, along x, at rest) falls with its -x end as the contact
        // point. Touchdown at the free-fall time to the bisection tolerance, the impact
        // of W2 pins the end (a ball joint, 3 rows) and the rod rotates about y.
        value_t const m = 2.0, L = 1.0, h_ = 0.02, g = 9.81, h = 0.5;
        auto const rod = make_cuboid_body(m, L, h_, h_);
        value_t const I_pin = m * (L * L + h_ * h_) / 12.0 + m * L * L / 4.0;
        vec3dp const end_b{-0.5, 0.0, 0.0, 1.0};
        auto const floor = ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                           vec3dp{1.0, 0.0, 0.0, 1.0},
                                                           vec3dp{0.0, 1.0, 0.0, 1.0});
        // tilted about y by th0 < 0 so the -x end is the lower one (a rotation about +y
        // by th maps (x, 0, 0) to (x cos th, 0, -x sin th))
        value_t const th0 = -0.1;
        auto build = [&](value_t z0, value_t th = 0.0) {
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            cl.add_frame(static_frame3dp("W"));
            cl.add_body(static_frame3dp("rod", vec3dp{0.0, 0.0, z0, 1.0},
                                        vec3dp{0.0, th, 0.0, 0.0}),
                        rod);
            return cl;
        };
        {
            closed_loop_system3dp cl = build(h, th0);
            ground_contact3dp gc(cl, floor);
            CHECK(gc.height(vec3dp{3.0, -1.0, 0.7, 1.0}) ==
                  doctest::Approx(0.7).epsilon(1e-12));
            CHECK(gc.normal().z == doctest::Approx(1.0).epsilon(1e-12));
            size_t const c = gc.add({cl.index_of("rod"), end_b});
            size_t const c2 = gc.add({cl.index_of("rod"), vec3dp{0.5, 0.0, 0.0, 1.0}});
            value_t const h_end = gc.contact_height(c);
            CHECK(h_end == doctest::Approx(h - 0.5 * std::sin(-th0)).epsilon(1e-12));
            for (int i = 0; i < 400 && gc.events().empty(); ++i)
                gc.step(1.0e-3);
            REQUIRE(gc.events().size() == 1);
            auto const& ev = gc.events()[0];
            value_t const t_star = std::sqrt(2.0 * h_end / g);
            CHECK(ev.touchdown);
            CHECK(ev.t == doctest::Approx(t_star).epsilon(1e-9));
            CHECK(std::abs(ev.point.z) < 1e-12);
            CHECK(gc.active(c));
            CHECK(cl.constraint_rows() == 3);
            CHECK(std::abs(gc.contact_height(c)) < 1e-9);
            // the impact: -Lambda is the momentum change, v- = -g t* along z
            REQUIRE(ev.impulse.size() == 3);
            value_t const v = g * t_star;
            value_t const arm = 0.5 * L * std::cos(th0); // the cm's lever about the pin
            value_t const w_ref = -m * v * arm / I_pin;  // about y, sign by r x v
            value_t const v_plus = -v - ev.impulse[2] / m;
            value_t const w_ev = v_plus / arm;
            CHECK(std::abs(w_ev) == doctest::Approx(std::abs(w_ref)).epsilon(1e-9));
            fmt::println("  touchdown at t = {:.9f} (free fall {:.9f}), |w| from the "
                         "impulse = {:.6f} ({:.6f})",
                         ev.t, t_star, std::abs(w_ev), std::abs(w_ref));
            for (int i = 0; i < 900; ++i)
                gc.step(1.0e-3);
            CHECK(gc.active(c)); // the far end landed too: the rod lies on the floor
            CHECK(gc.active(c2));
            CHECK(std::abs(gc.contact_height(c2)) < 1e-9);
            CHECK(gc.normal_force(c) + gc.normal_force(c2) ==
                  doctest::Approx(m * g).epsilon(1e-6));
        }
        // a slope plane z = -0.2 x (normal up): the rod lands ON it
        {
            closed_loop_system3dp cl = build(h);
            auto const slope = ground_contact3dp::ground_plane(
                vec3dp{0.0, 0.0, 0.0, 1.0}, vec3dp{1.0, 0.0, -0.2, 1.0},
                vec3dp{0.0, 1.0, 0.0, 1.0});
            ground_contact3dp gc(cl, slope);
            CHECK(gc.normal().z > 0.0);
            size_t const c = gc.add({cl.index_of("rod"), end_b});
            for (int i = 0; i < 500 && gc.events().empty(); ++i)
                gc.step(1.0e-3);
            REQUIRE(gc.active(c));
            CHECK(std::abs(gc.contact_height(c)) < 1e-9);
            vec3dp const P = gc.contact_point(c);
            CHECK(P.z == doctest::Approx(-0.2 * P.x).epsilon(1e-9));
            // the accessors behind an external law: pin_loop names the ball-joint
            // loop this contact engaged, constraint_row_offset its lambda block
            {
                size_t const pl = gc.pin_loop(c);
                CHECK(cl.loop(pl).type == constraint3dp::coincidence);
                CHECK(cl.loop(pl).frame_a == cl.index_of("rod"));
                CHECK(cl.loop_active(pl));
                size_t const off = cl.constraint_row_offset(pl);
                std::vector<value_t> lam;
                cl.joint_accelerations(&lam);
                REQUIRE(off + 2 < lam.size());
                CHECK(gc.force(c).z == doctest::Approx(-lam[off + 2]).epsilon(1e-12));
            }
            fmt::println("  slope: landed at ({:.4f}, {:.4f}, {:.4f}), height {:.1e}",
                         P.x, P.y, P.z, gc.contact_height(c));
        }
        // a flat foot: welded on landing (6 rows), a cantilever along x -- the moment
        // has magnitude m g L/2 about y, the centre of pressure sits at x = L/2 in the
        // foot's axes: outside a 0.1 x 0.1 foot, tipping; as a ball joint it swings
        {
            closed_loop_system3dp cl = build(h, th0);
            ground_contact3dp gc(cl, floor);
            size_t const c =
                gc.add({cl.index_of("rod"), end_b, contact_kind3dp::flat, 0.1, 0.1});
            for (int i = 0; i < 500 && gc.events().empty(); ++i)
                gc.step(1.0e-3);
            REQUIRE(gc.active(c));
            CHECK(cl.constraint_rows() == 6);
            for (auto r : cl.system().joint_rates(cl.index_of("rod")))
                CHECK(std::abs(r) < 1e-9);
            CHECK(gc.normal_force(c) == doctest::Approx(m * g).epsilon(1e-9));
            vec3dp const M = gc.moment(c);
            CHECK(std::sqrt(M.x * M.x + M.y * M.y + M.z * M.z) ==
                  doctest::Approx(m * g * 0.5 * std::cos(th0)).epsilon(1e-9));
            // SIGNED: the pressure lies under the rod's mass, which is +x of the welded
            // end in the rod's own axes (end_b is the -x end) -- a mirrored pressure
            // centre passed the magnitude check this used to be
            CHECK(gc.cop(c).x == doctest::Approx(0.5 * std::cos(th0)).epsilon(1e-9));
            CHECK(std::abs(gc.cop(c).y) < 1e-9);
            CHECK(gc.tipping(c));
            // the weld accessor: the flat contact's frame loop and its lambda block
            {
                size_t const wl = gc.weld_loop(c);
                CHECK(cl.loop(wl).type == constraint3dp::frame);
                size_t const off = cl.constraint_row_offset(wl);
                std::vector<value_t> lam;
                cl.joint_accelerations(&lam);
                REQUIRE(off + 5 < lam.size());
                CHECK(gc.moment(c).y == doctest::Approx(-lam[off + 4]).epsilon(1e-12));
            }
            fmt::println("  flat foot: N = {:.3f} N, |M| = {:.3f} N m, cop = ({:.3f}, "
                         "{:.3f}) -> tipping",
                         gc.normal_force(c), std::sqrt(M.x * M.x + M.y * M.y + M.z * M.z),
                         gc.cop(c).x, gc.cop(c).y);
            gc.set_kind(c, contact_kind3dp::point);
            CHECK(cl.constraint_rows() == 3);
            for (int i = 0; i < 100; ++i)
                gc.step(1.0e-3);
            auto const rates = cl.system().joint_rates(cl.index_of("rod"));
            value_t rot = 0.0;
            for (auto r : rates)
                rot = std::max(rot, std::abs(r));
            CHECK(rot > 0.1);
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: ground_contact3dp - a ball bounces with a restitution")
    {
        fmt::println("pga3dp: ground_contact3dp - a ball bounces with a restitution");

        // A ball (mass m, radius a, I = 2/5 m a^2) lands without spin on its lowest
        // point, a point contact of restitution e, at the velocity (v_t, 0, -v_n) in the
        // ground's frame. The impulse acts at the contact point, so the angular momentum
        // about that point is kept, and the contact point sticks along the ground:
        //
        //     m a v_t = I w + m a v_t',     v_t' = a w     =>     v_t' = 5/7 v_t ;
        //
        // the normal velocity comes back as e v_n, and the ball leaves the ground at
        // once, a lift-off at the touchdown's time. On a floor and on a slope of 30
        // degrees (the whole scene turned about y), no gravity.
        value_t const m = 0.17, a = 0.05, e = 0.6, vt = 0.8, vn = 1.2, k = 0.4;
        auto const ball =
            make_body_from_inertia(m, k * m * a * a, k * m * a * a, k * m * a * a);
        // a turn about +y by th maps (x, y, z) to (x cos th + z sin th, y, -x sin th +
        // z cos th)
        auto turn = [](value_t th, vec3d const& v) {
            return vec3d{v.x * std::cos(th) + v.z * std::sin(th), v.y,
                         -v.x * std::sin(th) + v.z * std::cos(th)};
        };
        struct outcome {
            vec3d v_center, v_contact; // after the impact, in the ground's frame
            value_t w;                 // the spin's magnitude
            size_t touchdowns, liftoffs;
            bool active;
        };
        auto land = [&](value_t th, value_t vt_in, value_t vn_in, value_t g = 0.0,
                        value_t height = 0.01, value_t t_end = -1.0) {
            closed_loop_system3dp cl;
            vec3d const gv = turn(th, vec3d{0.0, 0.0, -g});
            cl.system().set_gravity(vec3dp{gv.x, gv.y, gv.z, 0.0});
            cl.add_frame(static_frame3dp("W"));
            vec3d const c0 = turn(th, vec3d{0.0, 0.0, a + height});
            cl.add_body(static_frame3dp("ball", vec3dp{c0.x, c0.y, c0.z, 1.0},
                                        vec3dp{0.0, th, 0.0, 0.0}),
                        ball, kin_state3dp{.vel = vec3dp{vt_in, 0.0, -vn_in, 0.0}});
            vec3d const t1 = turn(th, vec3d{1.0, 0.0, 0.0});
            ground_contact3dp gc(
                cl, ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                    vec3dp{t1.x, t1.y, t1.z, 1.0},
                                                    vec3dp{0.0, 1.0, 0.0, 1.0}));
            size_t const ib = cl.index_of("ball");
            gc.add({.frame = ib, .point_b = vec3dp{0.0, 0.0, -a, 1.0}, .restitution = e});
            if (t_end < 0.0)
                while (gc.events().empty())
                    gc.step(1.0e-3);
            else
                while (cl.system().time() < t_end)
                    gc.step(1.0e-3);
            vec3dp const P = unitize(move3dp(O_3dp, cl.system().get_pos_trafo(ib, 0)));
            vec3d const n = turn(th, vec3d{0.0, 0.0, 1.0});
            vec3dp const C{P.x - a * n.x, P.y - a * n.y, P.z - a * n.z, 1.0};
            vec3dp const vP = cl.system().point_velocity(P, ib);
            vec3dp const vC = cl.system().point_velocity(C, ib);
            twist3dp const T = cl.system().twist_world(ib);
            outcome r{turn(-th, vec3d{vP.x, vP.y, vP.z}),
                      turn(-th, vec3d{vC.x, vC.y, vC.z}),
                      std::sqrt(T.vx * T.vx + T.vy * T.vy + T.vz * T.vz),
                      0,
                      0,
                      gc.active(0)};
            for (auto const& ev : gc.events())
                (ev.touchdown ? r.touchdowns : r.liftoffs) += 1;
            return std::pair{r, gc.events()};
        };
        for (value_t const th : {value_t(0.0), value_t(pi / 6.0)}) {
            CAPTURE(th);
            auto const [r, ev] = land(th, vt, vn);
            CHECK(r.v_center.x == doctest::Approx(5.0 / 7.0 * vt).epsilon(1e-12));
            CHECK(std::abs(r.v_center.y) < 1e-12);
            CHECK(r.v_center.z == doctest::Approx(e * vn).epsilon(1e-12));
            CHECK(std::abs(r.v_contact.x) + std::abs(r.v_contact.y) < 1e-12); // sticks
            CHECK(r.v_contact.z == doctest::Approx(e * vn).epsilon(1e-12));
            CHECK(r.w == doctest::Approx(5.0 / 7.0 * vt / a).epsilon(1e-12));
            // a touchdown and, at its time, a lift-off: the ball has left
            REQUIRE(ev.size() == 2);
            CHECK(ev[0].touchdown);
            CHECK(!ev[1].touchdown);
            CHECK(ev[1].t == ev[0].t);
            CHECK(!r.active);
            // FALSIFICATION: the tangential velocity kept, the spin ignored, is 2/7 v_t
            // off; today's impact(e) on the pin sends the contact point back along the
            // ground at -e v_t
            CHECK(std::abs(r.v_center.x - vt) > 0.2);
            CHECK(std::abs(r.v_contact.x - (-e * vt)) > 0.4);
        }
        { // a rebound below bounce_threshold() (1 cm/s): plastic, the contact stays
            auto const [r, ev] = land(0.0, 0.0, 0.01);
            CHECK(ev.size() == 1);
            CHECK(r.active);
            CHECK(std::abs(r.v_contact.x) + std::abs(r.v_contact.y) +
                      std::abs(r.v_contact.z) <
                  1e-12);
        }
        { // dropped under gravity from 0.2 m: each rebound e times the last, so the
          // touchdown impulses fall by e; the rebounds above 1 cm/s leave (ten of them,
          // 0.6^10 v_0 = 1.2 cm/s), the eleventh landing (0.7 cm/s) stays, at rest
            value_t const g = 9.81;
            auto const [r, ev] = land(0.0, 0.0, 0.0, g, 0.2, 1.5);
            CHECK(r.touchdowns == 11);
            CHECK(r.liftoffs == 10);
            CHECK(r.active);
            std::vector<value_t> Jn;
            for (auto const& x : ev)
                if (x.touchdown) Jn.push_back(x.impulse[2]);
            REQUIRE(Jn.size() == 11);
            for (size_t i = 1; i + 1 < Jn.size(); ++i)
                CHECK(Jn[i] / Jn[i - 1] == doctest::Approx(e).epsilon(1e-6));
            CHECK(
                Jn[0] ==
                doctest::Approx(-m * (1.0 + e) * std::sqrt(2.0 * g * 0.2)).epsilon(1e-6));
            fmt::println("  dropped from 0.2 m, e = {}: {} touchdowns, {} lift-offs, the "
                         "first impulse {:.6f} N s",
                         e, r.touchdowns, r.liftoffs, Jn[0]);
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: closed_loop_system3dp - a point on a plane, with friction")
    {
        fmt::println("pga3dp: closed_loop_system3dp - a point on a plane, with friction");

        // The on_plane constraint keeps a point of frame a on the plane through anchor b
        // perpendicular to frame b's z axis (1 row). Two free bodies, A's point
        // (0, 0, -0.1) on B's plane, B turned and spinning.
        auto build = [](bool active) {
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{});
            cl.add_frame(static_frame3dp("W"));
            cl.add_body(static_frame3dp("B", vec3dp{0.0, 0.0, 0.0, 1.0},
                                        vec3dp{0.2, -0.1, 0.3, 0.0}),
                        make_cuboid_body(3.0, 1.0, 0.8, 0.2),
                        kin_state3dp{.vel = vec3dp{0.1, -0.2, 0.05, 0.0},
                                     .omega = vec3dp{0.3, -0.5, 0.7, 0.0}},
                        0);
            cl.add_body(static_frame3dp("A", vec3dp{0.0, 0.0, 0.1, 1.0}),
                        make_cuboid_body(1.0, 0.2, 0.2, 0.2),
                        kin_state3dp{.vel = vec3dp{0.4, 0.3, -0.2, 0.0},
                                     .omega = vec3dp{-0.4, 0.2, 0.1, 0.0}},
                        0);
            size_t const c = cl.add_loop_constraint(loop_constraint3dp{
                cl.index_of("A"), vec3dp{0.0, 0.0, -0.1, 1.0}, cl.index_of("B"),
                vec3dp{0.0, 0.0, 0.0, 1.0}, constraint3dp::on_plane});
            cl.set_loop_active(c, active);
            return std::pair{std::move(cl), c};
        };
        { // the row's velocity G q-dot against the central difference of the residual
          // along the free motion (the row read, not enforced; small steps, so that the
          // reference's own error stays far below the comparison): 3e-12 measured
            auto g_at = [&](value_t t) {
                auto [cl, c] = build(true);
                for (int i = 0; i < 2000; ++i)
                    cl.system().step(t / 2000.0);
                return cl.residual()[0];
            };
            auto [cl, c] = build(true);
            for (int i = 0; i < 2000; ++i)
                cl.system().step(0.2 / 2000.0);
            value_t const h = 1e-5;
            value_t const fd = (g_at(0.2 + h) - g_at(0.2 - h)) / (2.0 * h);
            CHECK(std::abs(cl.constraint_rates()[0] - fd) < 1e-10);
        }
        { // gliding without friction: momentum kept, the energy to fourth order
            auto run = [&](value_t dt) {
                auto [cl, c] = build(true);
                cl.assemble();
                cl.impact(0.0); // the closing velocity removed: a consistent start
                value_t const E0 = cl.system().total_energy();
                bivec3dp P0{};
                for (size_t i = 1; i < cl.system().size(); ++i)
                    P0 = P0 + cl.system().momentum_world(i);
                int const N = int(std::lround(1.0 / dt));
                for (int i = 0; i < N; ++i)
                    cl.step(dt);
                bivec3dp P1{};
                for (size_t i = 1; i < cl.system().size(); ++i)
                    P1 = P1 + cl.system().momentum_world(i);
                value_t dp = 0.0;
                for (value_t d : {P1.vx - P0.vx, P1.vy - P0.vy, P1.vz - P0.vz,
                                  P1.mx - P0.mx, P1.my - P0.my, P1.mz - P0.mz})
                    dp = std::max(dp, std::abs(d));
                return std::pair{std::abs(cl.system().total_energy() - E0), dp};
            };
            auto const [e4, p4] = run(4e-3);
            auto const [e2, p2] = run(2e-3);
            CHECK(e4 / e2 > 12.0); // measured 18, then 34 at 1e-3
            CHECK(e4 < 1e-11);
            CHECK(p4 < 1e-9);
            CHECK(p2 < 1e-10);
        }
        { // with friction: a point mass slides down a 20 degree slope, mu = 0.2, at the
          // constant g (sin th - mu cos th), which RK4 integrates exactly; the multiplier
          // is the normal force -m g cos th
            value_t const th = 20.0 * pi / 180.0, mu = 0.2, g = 9.81, m = 1.0, v0 = 0.5;
            value_t const acc = g * (std::sin(th) - mu * std::cos(th));
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            cl.add_frame(static_frame3dp("W"));
            cl.add_frame(static_frame3dp("slope", vec3dp{0.0, 0.0, 0.0, 1.0},
                                         vec3dp{0.0, th, 0.0, 0.0}),
                         0);
            cl.add_body(static_frame3dp("P", vec3dp{0.0, 0.0, 0.0, 1.0},
                                        vec3dp{0.0, th, 0.0, 0.0}),
                        make_body_from_inertia(m, 0.01, 0.01, 0.01),
                        kin_state3dp{.vel = vec3dp{v0, 0.0, 0.0, 0.0}}, 0);
            size_t const c = cl.add_loop_constraint(loop_constraint3dp{
                cl.index_of("P"), vec3dp{0.0, 0.0, 0.0, 1.0}, cl.index_of("slope"),
                vec3dp{0.0, 0.0, 0.0, 1.0}, constraint3dp::on_plane});
            cl.set_loop_friction(c, mu);
            CHECK(cl.loop_friction(c) == mu);
            for (int i = 0; i < 1000; ++i)
                cl.step(1e-3);
            vec3dp const P =
                unitize(move3dp(O_3dp, cl.system().get_pos_trafo(cl.index_of("P"), 0)));
            CHECK(std::abs(std::hypot(P.x, P.z) - (v0 + 0.5 * acc)) < 1e-12);
            std::vector<value_t> lam;
            cl.joint_accelerations(&lam);
            CHECK(lam[0] == doctest::Approx(-m * g * std::cos(th)).epsilon(1e-12));
            CHECK_THROWS_AS((void)cl.dynamics_response(), std::runtime_error);
            // FALSIFICATION: without friction it slides at g sin th
            CHECK(std::hypot(P.x, P.z) < v0 + 0.5 * g * std::sin(th) - 0.5);
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: ground_contact3dp - stick and slip with Coulomb friction")
    {
        fmt::println("pga3dp: ground_contact3dp - stick and slip with Coulomb friction");

        // A point mass whose contact point is its centre (no lever arm), gravity -z.
        // Sticking is the pin; sliding the on_plane row with friction; the switch an
        // event located by bisection. Four cases with exact answers:
        //   A  at rest on a 20 degree slope, mu = 0.5 > tan 20 deg: stays, to the bit
        //   B  the same with mu = 0.3 < tan 20 deg: slides at g (sin th - mu cos th)
        //   C  launched at v0 = 2 m/s on a level floor, mu = 0.2: sticks at v0 / (mu g)
        //      after v0^2 / (2 mu g)
        //   D  a horizontal force k t, mu_s = 0.5, mu = 0.4: slips at mu_s m g / k; the
        //      force ended at T = 1 s, it sticks at T + v(T) / (mu g)
        value_t const g = 9.81, m = 1.0;
        // a slope rising toward -x (downhill +x), the scene turned about z by psi
        auto ground = [](value_t th, value_t psi) {
            value_t const c = std::cos(psi), s = std::sin(psi);
            vec3dp const x{std::cos(th) * c, std::cos(th) * s, -std::sin(th), 1.0};
            return ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0}, x,
                                                   vec3dp{-s, c, 0.0, 1.0});
        };
        auto build = [&](vec3d const& v) {
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            cl.add_frame(static_frame3dp("W"));
            cl.add_body(static_frame3dp("P", vec3dp{0.0, 0.0, 0.0, 1.0}),
                        make_body_from_inertia(m, 0.01, 0.01, 0.01),
                        kin_state3dp{.vel = vec3dp{v.x, v.y, v.z, 0.0}}, 0);
            return cl;
        };
        auto pos = [](closed_loop_system3dp& cl) {
            return unitize(move3dp(O_3dp, cl.system().get_pos_trafo(1, 0)));
        };
        auto first = [](ground_contact3dp const& gc, contact_event3dp k) {
            for (auto const& e : gc.events())
                if (e.kind == k) return e.t;
            return value_t(-1.0);
        };
        value_t const th = 20.0 * pi / 180.0;
        { // A
            closed_loop_system3dp cl = build(vec3d{});
            ground_contact3dp gc(cl, ground(th, 0.0));
            gc.add({.frame = 1, .point_b = vec3dp{0.0, 0.0, 0.0, 1.0}, .mu = 0.5});
            gc.engage(0);
            for (int i = 0; i < 1000; ++i)
                gc.step(1e-3);
            vec3dp const P = pos(cl);
            CHECK(P.x == 0.0);
            CHECK(P.y == 0.0);
            CHECK(P.z == 0.0);
            CHECK(!gc.sliding(0));
            CHECK(gc.events().size() == 1); // the engagement only
        }
        // B, at four headings: a sliding direction is read off the motion
        for (value_t const psi : {value_t(0.0), value_t(pi / 2.0), value_t(pi),
                                  value_t(365.0 * pi / 180.0)}) {
            CAPTURE(psi);
            closed_loop_system3dp cl = build(vec3d{});
            ground_contact3dp gc(cl, ground(th, psi));
            gc.add({.frame = 1, .point_b = vec3dp{0.0, 0.0, 0.0, 1.0}, .mu = 0.3});
            gc.engage(0);
            REQUIRE(gc.sliding(0)); // the cone cannot hold it: it slides at once
            CHECK(gc.events().back().kind == contact_event3dp::slip);
            for (int i = 0; i < 1000; ++i)
                gc.step(1e-3);
            vec3dp const P = pos(cl);
            value_t const acc = g * (std::sin(th) - 0.3 * std::cos(th));
            CHECK(std::abs(std::hypot(P.x, P.y, P.z) - 0.5 * acc) < 1e-13);
            // downhill: along the slope's x axis turned by psi
            CHECK(P.x * std::cos(psi) + P.y * std::sin(psi) > 0.0);
        }
        { // C
            value_t const mu = 0.2, v0 = 2.0, ts = v0 / (mu * g),
                          d = v0 * v0 / (2 * mu * g);
            closed_loop_system3dp cl = build(vec3d{v0, 0.0, 0.0});
            ground_contact3dp gc(cl, ground(0.0, 0.0));
            gc.add({.frame = 1, .point_b = vec3dp{0.0, 0.0, 0.0, 1.0}, .mu = mu});
            gc.engage(0);
            CHECK(gc.sliding(0)); // moving along the ground: engaged sliding
            for (int i = 0; i < 2000; ++i)
                gc.step(1e-3);
            CHECK(std::abs(first(gc, contact_event3dp::stick) - ts) < 1e-9);
            CHECK(std::abs(pos(cl).x - d) < 1e-12);
            CHECK(!gc.sliding(0));
            CHECK(std::abs(cl.system().point_velocity(pos(cl), 1).x) < 1e-12);
            fmt::println("  C: stuck at {:.9f} s (v0 / (mu g) = {:.9f}) after {:.9f} m",
                         first(gc, contact_event3dp::stick), ts, pos(cl).x);
        }
        { // D: the force ends between two steps, so that no stage straddles its jump
          // (inside a step it costs RK4 an error of the step's size: 4.2e-4 s on the
          // stopping time at 1e-3)
            value_t const mus = 0.5, mu = 0.4, k = 10.0, T = 1.0;
            value_t const t1 = mus * m * g / k;
            value_t const vT = k / (2 * m) * (T * T - t1 * t1) - mu * g * (T - t1);
            value_t const t2 = T + vT / (mu * g);
            closed_loop_system3dp cl = build(vec3d{});
            cl.system().set_applied_wrench(1, [k](dynamic_system3dp const& q, value_t t) {
                vec3dp const P = unitize(move3dp(O_3dp, q.get_pos_trafo(1, 0)));
                return bivec3dp(wdg(P, vec3dp{k * t, 0.0, 0.0, 0.0}));
            });
            ground_contact3dp gc(cl, ground(0.0, 0.0));
            gc.add({.frame = 1,
                    .point_b = vec3dp{0.0, 0.0, 0.0, 1.0},
                    .mu = mu,
                    .mu_static = mus});
            gc.engage(0);
            for (int i = 0; i < 1000; ++i)
                gc.step(1e-3);
            cl.system().set_applied_wrench(1, dynamic_system3dp::wrench_fn{});
            for (int i = 0; i < 2000; ++i)
                gc.step(1e-3);
            REQUIRE(gc.events().size() == 3);
            CHECK(gc.events()[1].kind == contact_event3dp::slip);
            CHECK(gc.events()[2].kind == contact_event3dp::stick);
            CHECK(std::abs(gc.events()[1].t - t1) < 1e-9);
            CHECK(std::abs(gc.events()[2].t - t2) < 1e-9);
            CHECK(!gc.sliding(0));
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: ground_contact3dp - Painleve's paradox is refused")
    {
        // A uniform rod (mass m, length 2 l) leans at th on a rough floor, its lower end
        // sliding at v along x. No acceleration is consistent with the contact law, or
        // two are, one pressing and one lifting off, once mu > (1 + 3 cos^2 th) / (3 sin
        // th cos th) for the end sliding away (-x, the rod rising toward +x) -- the bound
        // 4/3 at tan th = 2. Measured: mu = 4/3 - 0.01 runs both ways, 4/3 + 0.01 is
        // refused sliding -x only.
        value_t const m = 1.0, l = 0.5, g = 9.81, th = std::atan(2.0);
        auto slide = [&](value_t mu, value_t v) {
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            cl.add_frame(static_frame3dp("W"));
            // a turn about +y by -th takes the rod's x axis to (cos th, 0, sin th); the
            // velocity in its own axes is (v, 0, 0) in the world
            cl.add_body(static_frame3dp(
                            "rod", vec3dp{l * std::cos(th), 0.0, l * std::sin(th), 1.0},
                            vec3dp{0.0, -th, 0.0, 0.0}),
                        make_cuboid_body(m, 2.0 * l, 0.01, 0.01),
                        kin_state3dp{
                            .vel = vec3dp{v * std::cos(th), 0.0, -v * std::sin(th), 0.0}},
                        0);
            ground_contact3dp gc(
                cl, ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                    vec3dp{1.0, 0.0, 0.0, 1.0},
                                                    vec3dp{0.0, 1.0, 0.0, 1.0}));
            gc.add({.frame = 1, .point_b = vec3dp{-l, 0.0, 0.0, 1.0}, .mu = mu});
            gc.engage(0);
            for (int i = 0; i < 10; ++i)
                gc.step(1e-3);
        };
        CHECK_NOTHROW(slide(4.0 / 3.0 - 0.01, 0.5));
        CHECK_NOTHROW(slide(4.0 / 3.0 - 0.01, -0.5));
        CHECK_NOTHROW(slide(4.0 / 3.0 + 0.01, 0.5));
        CHECK_THROWS_WITH_AS(slide(4.0 / 3.0 + 0.01, -0.5),
                             "closed_loop_system3dp: the sliding point of constraint 1 "
                             "has no consistent acceleration: its friction is too large "
                             "for the configuration (Painleve's paradox)",
                             std::runtime_error);
    }

    TEST_CASE("pga3dp: closed_loop_system3dp - a ball and a wheel rolling on a plane")
    {
        fmt::println(
            "pga3dp: closed_loop_system3dp - a ball and a wheel rolling on a plane");

        // A round body touches its plane at its lowest point C: a ball's P - a n, a
        // wheel's P + a d with d the unit rejection of -n from its axis u (frame a's z
        // axis). Rolling holds C's material velocity at zero along t1, t2 and n (3 rows),
        // only the normal row with a position residual (the height of C). Exact answers:
        // a ball (I = 2/5 m a^2) rolls down a slope at 5/7 g sin th, a disc wheel (1/2 m
        // a^2 about its axis) at 2/3 g sin th; a ball rolling and spinning on a level
        // floor keeps its velocity; a leaning wheel rolling and turning keeps its energy.
        value_t const g = 9.81, m = 1.0, a = 0.1, th = 20.0 * pi / 180.0;
        vec3dp const n{std::sin(th), 0.0, std::cos(th), 0.0}; // the slope's normal
        // the plane frame turned about +y by th: its x axis points downhill
        auto ball = [&](value_t tilt, vec3dp const& v, vec3dp const& w) {
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            cl.add_frame(static_frame3dp("W"));
            cl.add_frame(static_frame3dp("plane", vec3dp{0.0, 0.0, 0.0, 1.0},
                                         vec3dp{0.0, tilt, 0.0, 0.0}),
                         0);
            value_t const I = 0.4 * m * a * a;
            vec3dp const nt{std::sin(tilt), 0.0, std::cos(tilt), 0.0};
            cl.add_body(static_frame3dp("ball", vec3dp{a * nt.x, 0.0, a * nt.z, 1.0}),
                        make_body_from_inertia(m, I, I, I),
                        kin_state3dp{.vel = v, .omega = w}, 0);
            (void)cl.add_loop_constraint(
                loop_constraint3dp{cl.index_of("ball"), O_3dp, cl.index_of("plane"),
                                   O_3dp, constraint3dp::rolling_ball, a});
            return cl;
        };
        // a disc wheel turned by rot (axis * angle) at centre c
        // a wheel of axial inertia k m a^2: a disc k = 1/2, a hoop k = 1
        auto wheel = [&](value_t tilt, vec3dp const& rot, vec3dp const& c,
                         vec3dp const& v, vec3dp const& w, bool gravity,
                         value_t k = 0.5) {
            closed_loop_system3dp cl;
            cl.system().set_gravity(gravity ? vec3dp{0.0, 0.0, -g, 0.0} : vec3dp{});
            cl.add_frame(static_frame3dp("W"));
            cl.add_frame(static_frame3dp("plane", vec3dp{0.0, 0.0, 0.0, 1.0},
                                         vec3dp{0.0, tilt, 0.0, 0.0}),
                         0);
            cl.add_body(static_frame3dp("wheel", c, rot),
                        make_body_from_inertia(m, 0.5 * k * m * a * a,
                                               0.5 * k * m * a * a, k * m * a * a),
                        kin_state3dp{.vel = v, .omega = w}, 0);
            (void)cl.add_loop_constraint(
                loop_constraint3dp{cl.index_of("wheel"), O_3dp, cl.index_of("plane"),
                                   O_3dp, constraint3dp::rolling_wheel, a});
            return cl;
        };
        auto centre = [](closed_loop_system3dp& cl) {
            return unitize(move3dp(O_3dp, cl.system().get_pos_trafo(2, 0)));
        };
        auto travel = [&](closed_loop_system3dp& cl, vec3dp const& P0) {
            vec3dp const P = centre(cl);
            return std::hypot(P.x - P0.x, P.y - P0.y, P.z - P0.z);
        };
        { // the ball down the slope, at two steps: the error falls with RK4's order
            value_t err[2];
            for (int k = 0; k < 2; ++k) {
                value_t const dt = (k == 0) ? 1e-3 : 5e-4;
                closed_loop_system3dp cl = ball(th, vec3dp{}, vec3dp{});
                vec3dp const P0 = centre(cl);
                for (int i = 0; i < int(std::lround(1.0 / dt)); ++i)
                    cl.step(dt);
                err[k] = travel(cl, P0) - 0.5 * 5.0 / 7.0 * g * std::sin(th);
                CHECK(cl.residual_norm() < 1e-12);
            }
            CHECK(std::abs(err[0]) < 1e-8);
            CHECK(std::abs(err[0] / err[1]) > 14.0);
            fmt::println("  ball down 20 deg: off 5/7 g sin th by {:.2e} / {:.2e} m",
                         err[0], err[1]);
        }
        // a disc and a hoop down the slope, the axis along y (a turn about x by -90
        // degrees): g sin th / (1 + k), 2/3 and 1/2
        for (value_t const k : {value_t(0.5), value_t(1.0)}) {
            CAPTURE(k);
            closed_loop_system3dp cl =
                wheel(th, vec3dp{-pi / 2.0, 0.0, 0.0, 0.0},
                      vec3dp{a * n.x, 0.0, a * n.z, 1.0}, vec3dp{}, vec3dp{}, true, k);
            vec3dp const P0 = centre(cl);
            for (int i = 0; i < 1000; ++i)
                cl.step(1e-3);
            value_t const err = travel(cl, P0) - 0.5 / (1.0 + k) * g * std::sin(th);
            CHECK(std::abs(err) < 1e-8);
            fmt::println("  {} down 20 deg: off g sin th / {} by {:.2e} m",
                         k == 0.5 ? "disc" : "hoop", 1.0 + k, err);
        }
        { // the ball rolling along x at 1 m/s and spinning about the vertical
            value_t const v = 1.0;
            closed_loop_system3dp cl =
                ball(0.0, vec3dp{v, 0.0, 0.0, 0.0}, vec3dp{0.0, v / a, 3.0, 0.0});
            value_t const E0 = cl.system().total_energy();
            for (int i = 0; i < 2000; ++i)
                cl.step(1e-3);
            vec3dp const vP = cl.system().point_velocity(centre(cl), 2);
            auto const Gv = cl.constraint_rates();
            CHECK(std::abs(vP.x - v) < 1e-10);
            CHECK(std::abs(vP.y) < 1e-10);
            CHECK(std::abs(Gv[0]) + std::abs(Gv[1]) + std::abs(Gv[2]) < 1e-12);
            CHECK(std::abs(cl.system().total_energy() - E0) < 1e-10);
            fmt::println("  level ball, spinning: v off by {:.1e}, energy by {:.1e}",
                         vP.x - v, cl.system().total_energy() - E0);
        }
        // a wheel leaning by 0.3 rad toward -y: its axis turned about x by -(pi/2 -
        // lean), its lowest point a cos(lean) below the centre
        value_t const lean = 0.3;
        vec3dp const rot{-(pi / 2.0 - lean), 0.0, 0.0, 0.0};
        vec3dp const c0{0.0, 0.0, a * std::cos(lean), 1.0};
        { // rolling and turning: the energy error falls with the step (fifth order)
            value_t drift[3];
            int k = 0;
            for (value_t const dt : {4e-3, 2e-3, 1e-3}) {
                closed_loop_system3dp cl =
                    wheel(0.0, rot, c0, vec3dp{}, vec3dp{0.0, 0.0, 12.0, 0.0}, true);
                cl.impact(0.0);
                value_t const E0 = cl.system().total_energy();
                for (int i = 0; i < int(std::lround(1.0 / dt)); ++i)
                    cl.step(dt);
                drift[k++] = cl.system().total_energy() - E0;
                CHECK(cl.residual_norm() < 1e-12);
            }
            CHECK(std::abs(drift[2]) < 1e-8);
            CHECK(std::abs(drift[0] / drift[1]) > 14.0);
            CHECK(std::abs(drift[1] / drift[2]) > 14.0);
            fmt::println("  leaning wheel: energy drift {:.2e} / {:.2e} / {:.2e}",
                         drift[0], drift[1], drift[2]);
        }
        { // the normal row's velocity against the central difference of its residual
          // along the free motion (read, not enforced)
            vec3dp const v{0.2, -0.3, 0.1, 0.0}, w{0.4, 0.7, 5.0, 0.0};
            auto g_at = [&](value_t t) {
                closed_loop_system3dp cl = wheel(0.0, rot, c0, v, w, false);
                for (int i = 0; i < 2000; ++i)
                    cl.system().step(t / 2000.0);
                return cl.residual()[2];
            };
            closed_loop_system3dp cl = wheel(0.0, rot, c0, v, w, false);
            for (int i = 0; i < 2000; ++i)
                cl.system().step(0.3 / 2000.0);
            value_t const h = 1e-5;
            value_t const fd = (g_at(0.3 + h) - g_at(0.3 - h)) / (2.0 * h);
            CHECK(std::abs(cl.constraint_rates()[2] - fd) < 1e-9);
            fmt::println("  leaning wheel: normal row off the central difference by "
                         "{:.1e}",
                         cl.constraint_rates()[2] - fd);
        }
        { // slip_rate against the central difference of slip_velocity along the
          // constrained motion with friction: a ball sliding (its centre at its radius
          // above the plane) and a leaning wheel sliding, both spinning about every axis
          // -- a spin about the normal is what moves the contact point over the body
          // along the plane
            for (bool const is_wheel : {false, true}) {
                CAPTURE(is_wheel);
                value_t const I = 0.4 * m * a * a;
                auto slider = [&]() {
                    closed_loop_system3dp cl;
                    cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
                    cl.add_frame(static_frame3dp("W"));
                    if (is_wheel)
                        cl.add_body(static_frame3dp("body", c0, rot),
                                    make_body_from_inertia(m, 0.25 * m * a * a,
                                                           0.25 * m * a * a,
                                                           0.5 * m * a * a),
                                    kin_state3dp{.vel = vec3dp{0.8, -0.4, 0.0, 0.0},
                                                 .omega = vec3dp{0.5, -0.9, 6.0, 0.0}},
                                    0);
                    else
                        cl.add_body(static_frame3dp("body", vec3dp{0.0, 0.0, a, 1.0}),
                                    make_body_from_inertia(m, I, I, I),
                                    kin_state3dp{.vel = vec3dp{0.8, -0.4, 0.0, 0.0},
                                                 .omega = vec3dp{2.0, -3.0, 7.0, 0.0}},
                                    0);
                    size_t const c = cl.add_loop_constraint(
                        loop_constraint3dp{1, O_3dp, 0, O_3dp,
                                           is_wheel ? constraint3dp::wheel_on_plane
                                                    : constraint3dp::on_plane,
                                           is_wheel ? 0.0 : a});
                    cl.set_loop_friction(c, 0.3);
                    cl.impact(0.0); // the normal velocity at the contact point to zero
                    return std::pair{std::move(cl), c};
                };
                auto slip_at = [&](value_t t) {
                    auto [cl, c] = slider();
                    for (int i = 0; i < 2000; ++i)
                        cl.step(t / 2000.0);
                    return cl.slip_velocity(c);
                };
                auto [cl, c] = slider();
                for (int i = 0; i < 2000; ++i)
                    cl.step(0.05 / 2000.0);
                cl.sync_accelerations();
                vec3dp const r = cl.slip_rate(c);
                value_t const h = 1e-5;
                vec3dp const vp = slip_at(0.05 + h), vm = slip_at(0.05 - h);
                vec3dp const fd{(vp.x - vm.x) / (2.0 * h), (vp.y - vm.y) / (2.0 * h),
                                (vp.z - vm.z) / (2.0 * h), 0.0};
                value_t const d = std::hypot(r.x - fd.x, r.y - fd.y, r.z - fd.z);
                CHECK(d < 1e-8);
                CHECK(std::hypot(r.x, r.y) > 1.0); // a rate well above the comparison
                fmt::println("  sliding {}: slip_rate off the central difference by "
                             "{:.1e} (rate {:.3f} m/s^2)",
                             is_wheel ? "wheel" : "ball", d, std::hypot(r.x, r.y, r.z));
            }
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: ground_contact3dp - a ball and a wheel slide into rolling")
    {
        fmt::println("pga3dp: ground_contact3dp - a ball and a wheel slide into rolling");

        // A ball or a wheel touches the ground at its lowest point. Sticking, it rolls (a
        // rolling loop); sliding, its lowest point stays on the ground with friction
        // against the slip, which turns the body until the slip ends. Exact answers on a
        // level floor, launched at v0 without spin: a ball (I = 2/5 m a^2) rolls from
        // t = 2 v0 / (7 mu g) at 5/7 v0, a disc wheel (1/2 m a^2 about its axis) from
        // t = v0 / (3 mu g) at 2/3 v0. On a 20 degree slope a ball rolls from rest when
        // mu >= 2/7 tan th, its friction 2/7 m g sin th; below, it slides at
        // g (sin th - mu cos th). Dropped onto a rough floor with v0 along it, a ball
        // keeps its angular momentum about the contact point: it rolls on at 5/7 v0.
        value_t const g = 9.81, m = 1.0, a = 0.1;
        auto floor = [](value_t th) {
            vec3dp const x{std::cos(th), 0.0, -std::sin(th), 1.0};
            return ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0}, x,
                                                   vec3dp{0.0, 1.0, 0.0, 1.0});
        };
        // a ball at centre c, or a disc wheel with its axis along y (a turn about x by
        // -90 degrees; its own x axis is the world's, so v along x is the same in both)
        auto build = [&](bool is_wheel, vec3dp const& c, vec3dp const& v,
                         vec3dp const& w = vec3dp{}) {
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            cl.add_frame(static_frame3dp("W"));
            value_t const I = 0.4 * m * a * a;
            if (is_wheel)
                cl.add_body(static_frame3dp("body", c, vec3dp{-pi / 2.0, 0.0, 0.0, 0.0}),
                            make_body_from_inertia(m, 0.25 * m * a * a, 0.25 * m * a * a,
                                                   0.5 * m * a * a),
                            kin_state3dp{.vel = v, .omega = w}, 0);
            else
                cl.add_body(static_frame3dp("body", c),
                            make_body_from_inertia(m, I, I, I),
                            kin_state3dp{.vel = v, .omega = w}, 0);
            return cl;
        };
        auto centre = [](closed_loop_system3dp& cl) {
            return unitize(move3dp(O_3dp, cl.system().get_pos_trafo(1, 0)));
        };
        auto first = [](ground_contact3dp const& gc, contact_event3dp k) {
            for (auto const& e : gc.events())
                if (e.kind == k) return e.t;
            return value_t(-1.0);
        };
        // The rolling speed is exact whenever the stick is found: the friction acts at
        // the contact point and the stick's impulse too, so the angular momentum about
        // it is kept. What remains is RK4's error on a spinning body under a force fixed
        // in the world (3.2e-10 m/s after 0.29 s at 14 rad/s and dt 1e-3 without any
        // contact), gated by its order.
        value_t const mu = 0.2, v0 = 2.0;
        for (bool const is_wheel : {false, true}) {
            CAPTURE(is_wheel);
            value_t const ts = is_wheel ? v0 / (3.0 * mu * g) : 2.0 * v0 / (7.0 * mu * g);
            value_t const vr = is_wheel ? 2.0 / 3.0 * v0 : 5.0 / 7.0 * v0;
            // the distance slid, v0 t_s - mu g t_s^2 / 2 (12 v0^2 / (49 mu g) for the
            // ball), and the share of the kinetic energy kept, 5/7 (the ball) or 2/3 (the
            // wheel)
            value_t const ds = v0 * ts - 0.5 * mu * g * ts * ts;
            value_t const kept = is_wheel ? 2.0 / 3.0 : 5.0 / 7.0;
            value_t err[2], err_x[2], err_e[2], t_stick = 0.0;
            for (int k = 0; k < 2; ++k) {
                value_t const dt = (k == 0) ? 1e-3 : 5e-4;
                int const half = int(std::lround(1.0 / dt));
                closed_loop_system3dp cl =
                    build(is_wheel, vec3dp{0.0, 0.0, a, 1.0}, vec3dp{v0, 0.0, 0.0, 0.0});
                ground_contact3dp gc(cl, floor(0.0));
                gc.add({.frame = 1,
                        .point_b = O_3dp,
                        .kind = is_wheel ? contact_kind3dp::wheel : contact_kind3dp::ball,
                        .mu = mu,
                        .radius = a});
                gc.engage(0);
                CHECK(gc.sliding(0));
                value_t const E0 = cl.system().total_energy();
                for (int i = 0; i < half; ++i)
                    gc.step(dt);
                value_t const E1 = cl.system().total_energy();
                for (int i = 0; i < half; ++i)
                    gc.step(dt);
                vec3dp const P = centre(cl);
                vec3dp const vP = cl.system().point_velocity(P, 1);
                vec3dp const vC = cl.system().point_velocity(gc.contact_point(0), 1);
                t_stick = first(gc, contact_event3dp::stick);
                err[k] = vP.x - vr;
                err_x[k] = P.x - (ds + vr * (cl.system().time() - ts));
                err_e[k] = (E1 - E0) / (0.5 * m * v0 * v0) + (1.0 - kept);
                CHECK(!gc.sliding(0));
                CHECK(std::abs(t_stick - ts) < 1e-9);
                CHECK(std::hypot(vC.x, vC.y, vC.z) < 1e-12);
                CHECK(std::abs(P.z - a) < 1e-12);
                CHECK(std::abs(cl.system().total_energy() - E1) < 1e-10);
                CHECK(std::abs(gc.normal_force(0) - m * g) < 1e-9);
            }
            CHECK(std::abs(err[0]) < 1e-9);
            CHECK(std::abs(err[0] / err[1]) > 14.0);
            CHECK(std::abs(err_x[0]) < 1e-8); // 2.0e-9 (ball), 1.4e-9 (wheel)
            CHECK(std::abs(err_x[0] / err_x[1]) > 14.0);
            CHECK(std::abs(err_e[0]) < 1e-9);  // 6.2e-11, 5.2e-11
            CHECK(std::abs(err_e[1]) < 1e-10); // 6.2e-12, 3.9e-12
            fmt::println(
                "  {}: distance off by {:.2e} / {:.2e} m, energy kept off by {:.2e} "
                "/ {:.2e}",
                is_wheel ? "wheel" : "ball", err_x[0], err_x[1], err_e[0], err_e[1]);
            fmt::println("  {}: rolls from {:.9f} s (exact {:.9f}), its speed off "
                         "{:.0f}/{:.0f} v0 by {:.2e} / {:.2e} m/s",
                         is_wheel ? "wheel" : "ball", t_stick, ts, is_wheel ? 2.0 : 5.0,
                         is_wheel ? 3.0 : 7.0, err[0], err[1]);
        }
        // launched at three more headings: the rolling loop's rows along the plane's
        // axes, the slip in any direction
        for (value_t const psi :
             {value_t(pi / 2.0), value_t(pi), value_t(365.0 * pi / 180.0)}) {
            CAPTURE(psi);
            vec3dp const dir{std::cos(psi), std::sin(psi), 0.0, 0.0};
            closed_loop_system3dp cl = build(false, vec3dp{0.0, 0.0, a, 1.0},
                                             vec3dp{v0 * dir.x, v0 * dir.y, 0.0, 0.0});
            ground_contact3dp gc(cl, floor(0.0));
            gc.add({.frame = 1,
                    .point_b = O_3dp,
                    .kind = contact_kind3dp::ball,
                    .mu = mu,
                    .radius = a});
            gc.engage(0);
            for (int i = 0; i < 1000; ++i)
                gc.step(1e-3);
            vec3dp const vP = cl.system().point_velocity(centre(cl), 1);
            vec3dp const vC = cl.system().point_velocity(gc.contact_point(0), 1);
            CHECK(std::abs(first(gc, contact_event3dp::stick) -
                           2.0 * v0 / (7.0 * mu * g)) < 1e-9);
            CHECK(std::abs(vP.x * dir.x + vP.y * dir.y - 5.0 / 7.0 * v0) < 1e-9);
            CHECK(std::abs(vP.y * dir.x - vP.x * dir.y) < 1e-12);
            CHECK(std::hypot(vC.x, vC.y, vC.z) < 1e-12);
        }
        { // set down spinning in place, w0 a = 2 m/s: the centre at rest, the contact
          // point slipping back; friction drives it forward until it rolls, from
          // t = 2 a w0 / (7 mu g) at 2/7 a w0
            value_t const w0 = 2.0 / a;
            closed_loop_system3dp cl = build(false, vec3dp{0.0, 0.0, a, 1.0}, vec3dp{},
                                             vec3dp{0.0, w0, 0.0, 0.0});
            ground_contact3dp gc(cl, floor(0.0));
            gc.add({.frame = 1,
                    .point_b = O_3dp,
                    .kind = contact_kind3dp::ball,
                    .mu = mu,
                    .radius = a});
            gc.engage(0);
            CHECK(gc.sliding(0));
            for (int i = 0; i < 1000; ++i)
                gc.step(1e-3);
            vec3dp const vP = cl.system().point_velocity(centre(cl), 1);
            CHECK(std::abs(first(gc, contact_event3dp::stick) -
                           2.0 * a * w0 / (7.0 * mu * g)) < 1e-9);
            CHECK(std::abs(vP.x - 2.0 / 7.0 * a * w0) < 1e-9);
            fmt::println("  ball set down spinning: rolls at {:.10f} m/s (2/7 a w0 = "
                         "{:.10f})",
                         vP.x, 2.0 / 7.0 * a * w0);
        }
        { // with backspin w0 = -3 v0 / a the slip is 4 v0 at first; it ends at
          // t = 8 v0 / (7 mu g), and the ball rolls back at -v0 / 7
            closed_loop_system3dp cl =
                build(false, vec3dp{0.0, 0.0, a, 1.0}, vec3dp{v0, 0.0, 0.0, 0.0},
                      vec3dp{0.0, -3.0 * v0 / a, 0.0, 0.0});
            ground_contact3dp gc(cl, floor(0.0));
            gc.add({.frame = 1,
                    .point_b = O_3dp,
                    .kind = contact_kind3dp::ball,
                    .mu = mu,
                    .radius = a});
            gc.engage(0);
            CHECK(gc.sliding(0));
            for (int i = 0; i < 2000; ++i)
                gc.step(1e-3);
            value_t const ts = 8.0 * v0 / (7.0 * mu * g);
            vec3dp const vP = cl.system().point_velocity(centre(cl), 1);
            CHECK(!gc.sliding(0));
            CHECK(std::abs(first(gc, contact_event3dp::stick) - ts) < 1e-9);
            CHECK(std::abs(vP.x + v0 / 7.0) < 1e-8);
            fmt::println("  ball with backspin: rolls from {:.9f} s (exact {:.9f}) at "
                         "{:.10f} m/s (exact -v0/7 = {:.10f})",
                         first(gc, contact_event3dp::stick), ts, vP.x, -v0 / 7.0);
        }
        { // a wheel leaning by 0.3 rad, rolling and turning: its lowest point is off the
          // vertical below its centre; no friction coefficient, so it rolls throughout
            value_t const lean = 0.3;
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            cl.add_frame(static_frame3dp("W"));
            cl.add_body(static_frame3dp("body", vec3dp{0.0, 0.0, a * std::cos(lean), 1.0},
                                        vec3dp{-(pi / 2.0 - lean), 0.0, 0.0, 0.0}),
                        make_body_from_inertia(m, 0.25 * m * a * a, 0.25 * m * a * a,
                                               0.5 * m * a * a),
                        kin_state3dp{.omega = vec3dp{0.0, 0.0, 12.0, 0.0}}, 0);
            ground_contact3dp gc(cl, floor(0.0));
            gc.add({.frame = 1,
                    .point_b = O_3dp,
                    .kind = contact_kind3dp::wheel,
                    .radius = a});
            CHECK(std::abs(gc.contact_height(0)) < 1e-15);
            vec3dp const C0 = gc.contact_point(0);
            CHECK(std::abs(C0.y - a * std::sin(lean)) < 1e-15); // toward the lean
            gc.engage(0);
            cl.impact(
                0.0); // engaging leaves the velocity; spinning, its lowest point slips
            value_t const E0 = cl.system().total_energy();
            for (int i = 0; i < 1000; ++i)
                gc.step(1e-3);
            vec3dp const vC = cl.system().point_velocity(gc.contact_point(0), 1);
            CHECK(gc.active(0));
            CHECK(std::abs(gc.contact_height(0)) < 1e-12);
            CHECK(std::hypot(vC.x, vC.y, vC.z) < 1e-12);
            CHECK(std::abs(cl.system().total_energy() - E0) < 1e-8);
            CHECK(gc.events().size() == 1);
            fmt::println("  leaning wheel: after 1 s its lowest point {:.1e} m off the "
                         "ground, energy off by {:.1e}",
                         gc.contact_height(0), cl.system().total_energy() - E0);
        }
        { // the ball on a 20 degree slope: rolls (mu = 0.5), or slides (mu = 0.05)
            value_t const th = 20.0 * pi / 180.0;
            vec3dp const n{std::sin(th), 0.0, std::cos(th), 0.0};
            for (value_t const mus : {value_t(0.5), value_t(0.05)}) {
                CAPTURE(mus);
                closed_loop_system3dp cl =
                    build(false, vec3dp{a * n.x, 0.0, a * n.z, 1.0}, vec3dp{});
                ground_contact3dp gc(cl, floor(th));
                gc.add({.frame = 1,
                        .point_b = O_3dp,
                        .kind = contact_kind3dp::ball,
                        .mu = mus,
                        .radius = a});
                gc.engage(0);
                bool const rolls = mus >= 2.0 / 7.0 * std::tan(th);
                CHECK(gc.sliding(0) == !rolls);
                vec3dp const ft = gc.force(0);
                value_t const f_along = ft.x * std::cos(th) - ft.z * std::sin(th);
                if (rolls) {
                    CHECK(std::abs(f_along + 2.0 / 7.0 * m * g * std::sin(th)) < 1e-12);
                    CHECK(std::abs(gc.normal_force(0) - m * g * std::cos(th)) < 1e-12);
                }
                vec3dp const P0 = centre(cl);
                for (int i = 0; i < 1000; ++i)
                    gc.step(1e-3);
                vec3dp const P = centre(cl);
                value_t const acc = rolls ? 5.0 / 7.0 * g * std::sin(th)
                                          : g * (std::sin(th) - mus * std::cos(th));
                value_t const err =
                    std::hypot(P.x - P0.x, P.y - P0.y, P.z - P0.z) - 0.5 * acc;
                CHECK(std::abs(err) < 1e-8);
                CHECK(gc.sliding(0) == !rolls);
                CHECK(gc.events().size() == (rolls ? 1u : 2u));
                fmt::println("  ball on 20 deg, mu {}: {}, off by {:.2e} m", mus,
                             rolls ? "rolls" : "slides", err);
            }
        }
        { // dropped from 5 cm at v0 along a rough floor (no friction coefficient: it
          // rolls whatever pulls along the ground), plastic and with restitution 0.5
            for (value_t const e : {value_t(0.0), value_t(0.5)}) {
                CAPTURE(e);
                closed_loop_system3dp cl = build(false, vec3dp{0.0, 0.0, a + 0.05, 1.0},
                                                 vec3dp{v0, 0.0, 0.0, 0.0});
                ground_contact3dp gc(cl, floor(0.0));
                gc.add({.frame = 1,
                        .point_b = O_3dp,
                        .kind = contact_kind3dp::ball,
                        .restitution = e,
                        .radius = a});
                value_t const vn = std::sqrt(2.0 * g * 0.05), t0 = vn / g;
                while (gc.events().empty())
                    gc.step(1e-3);
                // read at the end of the step: a rebound has risen against gravity since
                value_t const t = cl.system().time(), te = gc.events()[0].t;
                vec3dp const vP = cl.system().point_velocity(centre(cl), 1);
                CHECK(std::abs(te - t0) < 1e-9);
                CHECK(std::abs(vP.x - 5.0 / 7.0 * v0) < 1e-12);
                CHECK(std::abs(vP.z - (e > 0.0 ? e * vn - g * (t - te) : 0.0)) < 1e-9);
                CHECK(gc.active(0) == (e == 0.0));
                fmt::println("  dropped, e = {}: leaves at ({:.12f}, {:.9f}) m/s", e,
                             vP.x, vP.z);
            }
        }
        { // dropped from 5 cm (along n) straight down onto the slope: its normal speed
          // returned times e, its speed down the slope kept to 5/7 -- the rolling loop's
          // rows lie along the plane's axes, not the world's
            value_t const th = 20.0 * pi / 180.0, h = 0.05;
            vec3dp const n{std::sin(th), 0.0, std::cos(th), 0.0};
            vec3dp const t1{std::cos(th), 0.0, -std::sin(th), 0.0};
            for (value_t const e : {value_t(0.0), value_t(0.5)}) {
                CAPTURE(e);
                closed_loop_system3dp cl = build(
                    false, vec3dp{(a + h) * n.x, 0.0, (a + h) * n.z, 1.0}, vec3dp{});
                ground_contact3dp gc(cl, floor(th));
                gc.add({.frame = 1,
                        .point_b = O_3dp,
                        .kind = contact_kind3dp::ball,
                        .restitution = e,
                        .radius = a});
                while (gc.events().empty())
                    gc.step(1e-3);
                value_t const t = cl.system().time(), te = gc.events()[0].t;
                value_t const ve = g * te; // straight down at the touchdown
                vec3dp ex{};
                if (e > 0.0) {
                    value_t const un = e * ve * std::cos(th),
                                  ut = 5.0 / 7.0 * ve * std::sin(th);
                    ex = vec3dp{un * n.x + ut * t1.x, 0.0,
                                un * n.z + ut * t1.z - g * (t - te), 0.0};
                }
                else {
                    value_t const ut = 5.0 / 7.0 * g * std::sin(th) * t;
                    ex = vec3dp{ut * t1.x, 0.0, ut * t1.z, 0.0};
                }
                vec3dp const vP = cl.system().point_velocity(centre(cl), 1);
                CHECK(std::abs(te - std::sqrt(2.0 * h / (g * std::cos(th)))) < 1e-9);
                CHECK(std::hypot(vP.x - ex.x, vP.y - ex.y, vP.z - ex.z) < 1e-9);
                CHECK(gc.active(0) == (e == 0.0));
                fmt::println(
                    "  dropped on 20 deg, e = {}: off the closed form by {:.1e} m/s", e,
                    std::hypot(vP.x - ex.x, vP.y - ex.y, vP.z - ex.z));
            }
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: closed_loop_system3dp - a disc rolling in a steady circle")
    {
        fmt::println("pga3dp: closed_loop_system3dp - a disc rolling in a steady circle");

        // A wheel (mass m, radius a, axial inertia k m a^2, transverse k/2 m a^2) leans
        // by b toward the vertical axis its centre circles at the radius r, at the rate
        // W. With e the horizontal direction outward to the contact point Q, t = z x e
        // and the wheel's axis u = cos b e + sin b z, rolling asks for the spin -W (r + a
        // sin b) / a about u on top of W z, and the balance about the centre,
        //
        //     W z x L = (Q - X) x f,     f = m (g z - W^2 r e),
        //
        // has the one component along t
        //
        //     W^2 = g tan b / ((1 + k) r + k/2 a sin b) .
        //
        // At r = 0 a disc (k = 1/2) spins on the spot at W^2 = 4 g / (a cos b), Euler's
        // disc. The friction this takes is W^2 r / g of the weight.
        value_t const g = 9.81, m = 1.3, a = 0.1;
        struct circling {
            closed_loop_system3dp cl;
            value_t W;
        };
        // factor: the rate W times it, for the falsifier
        auto start = [&](value_t k, value_t b, value_t r, value_t psi, value_t factor) {
            value_t const W =
                factor *
                std::sqrt(g * std::tan(b) / ((1.0 + k) * r + 0.5 * k * a * std::sin(b)));
            vec3d const e{std::cos(psi), std::sin(psi), 0.0};
            vec3d const t{-std::sin(psi), std::cos(psi), 0.0};
            value_t const th = pi / 2.0 - b; // the turn about t that takes z to u
            // the frame's axes: a turn by th of the world's about t
            auto turned = [&](vec3d const& x) {
                vec3d const c{t.y * x.z - t.z * x.y, t.z * x.x - t.x * x.z,
                              t.x * x.y - t.y * x.x};
                value_t const d = t.x * x.x + t.y * x.y + t.z * x.z;
                return vec3d{std::cos(th) * x + std::sin(th) * c +
                             ((1.0 - std::cos(th)) * d) * t};
            };
            vec3d const u1 = turned(vec3d{1.0, 0.0, 0.0}),
                        u2 = turned(vec3d{0.0, 1.0, 0.0}),
                        u = turned(vec3d{0.0, 0.0, 1.0});
            vec3d const w = W * vec3d{0.0, 0.0, 1.0} - (W * (r / a + std::sin(b))) * u;
            vec3d const v = (W * r) * t;
            auto own = [&](vec3d const& x) { // a world direction in the frame's axes
                auto d = [&x](vec3d const& q) {
                    return x.x * q.x + x.y * q.y + x.z * q.z;
                };
                return vec3dp{d(u1), d(u2), d(u), 0.0};
            };
            circling s{{}, W};
            s.cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            s.cl.add_frame(static_frame3dp("W"));
            s.cl.add_body(static_frame3dp("wheel",
                                          vec3dp{r * e.x, r * e.y, a * std::cos(b), 1.0},
                                          vec3dp{th * t.x, th * t.y, 0.0, 0.0}),
                          make_body_from_inertia(m, 0.5 * k * m * a * a,
                                                 0.5 * k * m * a * a, k * m * a * a),
                          kin_state3dp{.vel = own(v), .omega = own(w)}, 0);
            return s;
        };
        auto roll = [&](closed_loop_system3dp& cl) {
            (void)cl.add_loop_constraint(
                loop_constraint3dp{1, O_3dp, 0, O_3dp, constraint3dp::rolling_wheel, a});
        };
        struct state {
            vec3dp X, u;
        };
        auto now = [](closed_loop_system3dp& cl) {
            auto const M = cl.system().get_pos_trafo(1, 0);
            return state{unitize(move3dp(O_3dp, M)),
                         move3dp(vec3dp{0.0, 0.0, 1.0, 0.0}, M)};
        };
        // one turn: how far the centre and the axis are off the steady motion, at most
        auto off = [&](value_t k, value_t b, value_t r, value_t psi, int steps,
                       value_t factor = 1.0) {
            auto s = start(k, b, r, psi, factor);
            roll(s.cl);
            value_t worst = 0.0;
            for (value_t const x : s.cl.constraint_rates())
                CHECK(std::abs(x) < 1e-14); // it starts rolling
            for (int i = 1; i <= steps; ++i) {
                s.cl.step(2.0 * pi / s.W / steps);
                value_t const ph = psi + 2.0 * pi * i / steps;
                auto const q = now(s.cl);
                worst = std::max(
                    {worst,
                     std::hypot(q.X.x - r * std::cos(ph), q.X.y - r * std::sin(ph),
                                q.X.z - a * std::cos(b)) /
                         a,
                     std::hypot(q.u.x - std::cos(b) * std::cos(ph),
                                q.u.y - std::cos(b) * std::sin(ph),
                                q.u.z - std::sin(b))});
            }
            return worst;
        };
        struct known {
            char const* what;
            value_t k, b, r;
        };
        for (known const& c :
             {known{"disc", 0.5, 0.3, 0.5}, known{"disc", 0.5, 0.7, 0.2},
              known{"hoop", 1.0, 0.3, 0.5}, known{"disc on the spot", 0.5, 1.2, 0.0}}) {
            CAPTURE(c.what);
            CAPTURE(c.b);
            value_t const e1 = off(c.k, c.b, c.r, 0.0, 1000),
                          e2 = off(c.k, c.b, c.r, 0.0, 2000);
            // FALSIFICATION: 1 % off the rate, it does not stay on the circle
            value_t const f = off(c.k, c.b, c.r, 0.0, 1000, 1.01);
            CHECK(e1 < 2e-6); // of a: 5.6e-7 the largest
            CHECK(e1 / e2 > 14.0);
            CHECK(f > 1e-2);
            fmt::println("  {}, lean {}, radius {} m: off by {:.1e} / {:.1e} of a in one "
                         "turn of 1000 / 2000 steps; at 1.01 W by {:.1e}",
                         c.what, c.b, c.r, e1, e2, f);
        }
        for (value_t const psi :
             {value_t(pi / 2.0), value_t(pi), value_t(365.0 * pi / 180.0)}) {
            CAPTURE(psi);
            CHECK(off(0.5, 0.3, 0.5, psi, 1000) < 2e-6);
        }
        // through the contact layer: the ground's force is m g up and m W^2 r toward the
        // circle's axis, so the disc rolls round with a friction coefficient just above
        // W^2 r / g and slides out of the circle just below
        {
            value_t const b = 0.7, r = 0.2;
            for (value_t const share : {value_t(1.01), value_t(0.99)}) {
                CAPTURE(share);
                auto s = start(0.5, b, r, 0.0, 1.0);
                value_t const need = s.W * s.W * r / g;
                ground_contact3dp gc(s.cl, ground_contact3dp::ground_plane(
                                               O_3dp, vec3dp{1.0, 0.0, 0.0, 1.0},
                                               vec3dp{0.0, 1.0, 0.0, 1.0}));
                gc.add({.frame = 1,
                        .kind = contact_kind3dp::wheel,
                        .mu = share * need,
                        .radius = a});
                gc.engage(0);
                CHECK(gc.sliding(0) == (share < 1.0));
                if (share < 1.0) continue;
                int const steps = 1000;
                value_t worst = 0.0;
                for (int i = 1; i <= steps; ++i) {
                    gc.step(2.0 * pi / s.W / steps);
                    value_t const ph = 2.0 * pi * i / steps;
                    vec3dp const f = gc.force(0);
                    worst = std::max(worst, std::hypot(f.x + m * g * need * std::cos(ph),
                                                       f.y + m * g * need * std::sin(ph),
                                                       f.z - m * g) /
                                                (m * g));
                }
                CHECK(worst < 1e-6);
                CHECK(gc.events().size() == 1); // engaged, and never left
                CHECK(std::abs(now(s.cl).X.x - r) < 1e-6 * a);
                fmt::println("  through the contact layer: needs mu {:.4f}, the ground's "
                             "force off by {:.1e} of the weight",
                             need, worst);
            }
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: ground_contact3dp - a copy attached to a copied system")
    {
        fmt::println("pga3dp: ground_contact3dp - copying the layer with its system");

        // The 2D gate in space: the event chapter's tilted rod is copied before its first
        // touchdown, layer and system together; both pairs run through the touchdown
        // bit for bit, and the copy stepped alone leaves the original where it is.
        value_t const m = 2.0, L = 1.0, h_ = 0.02, g = 9.81, dt = 1.0e-3;
        auto const floor = ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                           vec3dp{1.0, 0.0, 0.0, 1.0},
                                                           vec3dp{0.0, 1.0, 0.0, 1.0});
        closed_loop_system3dp cl;
        cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
        cl.add_frame(static_frame3dp("W"));
        cl.add_body(static_frame3dp("rod", vec3dp{0.0, 0.0, 0.5, 1.0},
                                    vec3dp{0.0, -0.1, 0.0, 0.0}),
                    make_cuboid_body(m, L, h_, h_));
        size_t const rod = cl.index_of("rod");
        ground_contact3dp gc(cl, floor);
        gc.add({rod, vec3dp{-0.5, 0.0, 0.0, 1.0}});
        gc.add({rod, vec3dp{0.5, 0.0, 0.0, 1.0}});
        for (int i = 0; i < 250; ++i) // the lower end lands at t* = 0.303 s
            gc.step(dt);
        REQUIRE(gc.events().empty());

        closed_loop_system3dp cl_copy = cl;
        ground_contact3dp gc_copy(gc, cl_copy);
        for (int i = 0; i < 600; ++i) {
            gc.step(dt);
            gc_copy.step(dt);
        }
        auto end_of = [&](closed_loop_system3dp& s) {
            return unitize(
                move3dp(vec3dp{0.5, 0.0, 0.0, 1.0}, s.system().get_pos_trafo(rod, 0)));
        };
        REQUIRE(!gc.events().empty());
        REQUIRE(gc_copy.events().size() == gc.events().size());
        for (size_t k = 0; k < gc.events().size(); ++k)
            CHECK(gc_copy.events()[k].t == gc.events()[k].t);
        vec3dp const P = end_of(cl), Pc = end_of(cl_copy);
        CHECK(Pc.x == P.x); // identical, not close
        CHECK(Pc.y == P.y);
        CHECK(Pc.z == P.z);

        value_t const t0 = cl.system().time();
        size_t const n0 = gc.events().size();
        for (int i = 0; i < 200; ++i)
            gc_copy.step(dt);
        CHECK(cl.system().time() == t0);
        CHECK(gc.events().size() == n0);
        CHECK(end_of(cl).z == P.z);
        CHECK(cl_copy.system().time() > t0 + 0.19);
        fmt::println("  {} events in both, the far end at ({:+.9f}, {:+.9f}, {:+.9f}) in "
                     "both; the copy ran 200 ms on alone",
                     n0, P.x, P.y, P.z);

        closed_loop_system3dp bare;
        bare.add_frame(static_frame3dp("W"));
        CHECK_THROWS_AS(ground_contact3dp(gc, bare), std::invalid_argument);
        fmt::println("");
    }

    TEST_CASE("pga3dp: closed_loop_system3dp - driven joints advance with the step")
    {
        fmt::println("pga3dp: closed_loop_system3dp - driven joints");

        // the 2D case in space: a driven rotor about z carrying a pendulum about x, the
        // closed-loop layer with no loop against the open tree (until 2026-10-27 the
        // closed-loop step left the rotor where it was)
        auto build = [](auto& s) {
            s.add_frame(static_frame3dp("W"));
            s.add_revolute_body(static_frame3dp("rotor"),
                                make_cuboid_body(1.0, 0.1, 0.1, 0.1), O_3dp,
                                vec3dp{0.0, 0.0, 1.0, 0.0});
            s.add_revolute_body(static_frame3dp("pend", vec3dp{0.0, 0.5, 0.0, 1.0}),
                                make_cuboid_body(1.0, 0.1, 0.1, 0.1), O_3dp,
                                vec3dp{1.0, 0.0, 0.0, 0.0});
        };
        dynamic_system3dp d;
        d.set_gravity(vec3dp{0.0, 0.0, -9.81, 0.0});
        build(d);
        d.set_driven_rate(1, 1.0);
        closed_loop_system3dp c;
        c.system().set_gravity(vec3dp{0.0, 0.0, -9.81, 0.0});
        build(c);
        c.system().set_driven_rate(1, 1.0);
        for (int i = 0; i < 100; ++i) {
            d.step(0.01);
            c.step(0.01);
        }
        CHECK(std::abs(c.system().time() - 1.0) < 1.0e-12);
        CHECK(std::abs(c.system().joint_phi(1) - 1.0) < 1.0e-12);
        CHECK(std::abs(c.system().joint_phi(2) - d.joint_phi(2)) < 1.0e-9);
        fmt::println("    after 1 s: rotor {:.6f} (open tree {:.6f}), pendulum {:.9f} "
                     "({:.9f})",
                     c.system().joint_phi(1), d.joint_phi(1), c.system().joint_phi(2),
                     d.joint_phi(2));
        fmt::println("");
    }

    TEST_CASE("pga3dp: ground_contact3dp - reactions read at each loop's own rows")
    {
        fmt::println(
            "pga3dp: ground_contact3dp - reactions behind a loop of another kind");

        // the 2D case in space: a rod (one row) registered before a ball contact (three)
        // shifted the contact's reading until 2026-10-27
        closed_loop_system3dp cl;
        cl.system().set_gravity(vec3dp{0.0, 0.0, -9.81, 0.0});
        cl.add_frame(static_frame3dp("W"));
        cl.add_body(static_frame3dp("A", vec3dp{0.0, 0.0, 0.0, 1.0}, vec3dp{}),
                    make_cuboid_body(2.0, 0.2, 0.2, 0.2));
        size_t const rod = cl.add_loop_constraint(
            loop_constraint3dp{1, vec3dp{0.1, 0.0, 0.0, 1.0}, 0,
                               vec3dp{0.1, 0.0, 1.0, 1.0}, constraint3dp::distance, 1.0});
        ground_contact3dp gc(cl,
                             ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                             vec3dp{1.0, 0.0, 0.0, 1.0},
                                                             vec3dp{0.0, 1.0, 0.0, 1.0}));
        size_t const c = gc.add({1, vec3dp{0.0, 0.0, 0.0, 1.0}});
        gc.engage(c);
        std::vector<value_t> lam;
        cl.joint_accelerations(&lam);
        REQUIRE(lam.size() == 4);
        REQUIRE(cl.constraint_row_offset(rod) == 0);
        size_t const off = cl.constraint_row_offset(gc.pin_loop(c));
        REQUIRE(off == 1);
        gc.read_reactions(lam);
        CHECK(std::abs(gc.force(c).x + lam[off]) < 1.0e-12);
        CHECK(std::abs(gc.force(c).y + lam[off + 1]) < 1.0e-12);
        CHECK(std::abs(gc.force(c).z + lam[off + 2]) < 1.0e-12);
        CHECK(std::abs(gc.normal_force(c) - 2.0 * 9.81) < 1.0e-9 * 2.0 * 9.81);
        fmt::println("    the ball behind a rod: force ({:.4f}, {:.4f}, {:.4f}), normal "
                     "{:.4f} N",
                     gc.force(c).x, gc.force(c).y, gc.force(c).z, gc.normal_force(c));
        fmt::println("");
    }

    TEST_CASE("pga3dp: ground_contact3dp - the search reads the trial's state")
    {
        fmt::println("pga3dp: ground_contact3dp - a touchdown under a state-reading law");

        // the 2D gate in space: a cube pulled onto z = 0 by a stiff spring law written
        // the OLD way (a function of time reading the system through a captured
        // reference); y(t) = y_e + (h - y_e) cos(w t) along z. The search on copies ran
        // under a law frozen at the end of the interval until 2026-10-27
        value_t const g = 9.81, K = 1.0e4, y_r = -0.5, h = 0.3, dt = 1.0e-3;
        closed_loop_system3dp cl;
        cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
        cl.add_frame(static_frame3dp("W"));
        cl.add_body(static_frame3dp("D", vec3dp{0.0, 0.0, h, 1.0}),
                    make_cuboid_body(1.0, 0.1, 0.1, 0.1), kin_state3dp{}, 0);
        cl.system().set_applied_wrench(1, [&cl, K, y_r](value_t) {
            vec3dp const P = unitize(move3dp(O_3dp, cl.system().get_pos_trafo(1, 0)));
            return bivec3dp(wdg(P, vec3dp{0.0, 0.0, -K * (P.z - y_r), 0.0}));
        });
        ground_contact3dp gc(cl,
                             ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                             vec3dp{1.0, 0.0, 0.0, 1.0},
                                                             vec3dp{0.0, 1.0, 0.0, 1.0}));
        gc.add({1, vec3dp{0.0, 0.0, 0.0, 1.0}});
        for (int i = 0; i < 100 && gc.events().empty(); ++i)
            gc.step(dt);
        REQUIRE(gc.events().size() == 1);
        value_t const y_e = y_r - g / K, w = std::sqrt(K);
        value_t const t_exact = std::acos(-y_e / (h - y_e)) / w;
        value_t const err = gc.events()[0].t - t_exact;
        CHECK(std::abs(err) < 1.0e-7);
        fmt::println("    touchdown at t = {:.12f} s, exact {:.12f} s: error {:.1e} s",
                     gc.events()[0].t, t_exact, err);
        fmt::println("");
    }

    TEST_CASE("pga3dp: a law is handed the system it acts on - a forecast runs true")
    {
        fmt::println("pga3dp: a law, law(s, t), in a forecast copy");

        // the 2D gate in space: a forecast copy with a feedback LAW runs exactly as the
        // original then does; the same feedback through a captured reference reads the
        // original in the copy and the forecast drifts (the falsification)
        value_t const k = 40.0, c = 2.0, dt = 1.0e-3;
        auto make = []() {
            dynamic_system3dp s;
            s.set_gravity(vec3dp{0.0, 0.0, -9.81, 0.0});
            s.add_frame(static_frame3dp("W"));
            s.add_revolute_body(static_frame3dp("b", vec3dp{0.3, 0.0, 0.0, 1.0}),
                                make_cuboid_body(2.0, 0.6, 0.06, 0.06),
                                vec3dp{-0.3, 0.0, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 0.0},
                                0.9, 0.0, s.index_of("W"));
            return s;
        };
        auto forecast_miss = [&](bool as_law) {
            auto s = make();
            size_t const b = s.index_of("b");
            if (as_law)
                s.set_joint_torque(b, [b, k, c](dynamic_system3dp const& q, value_t) {
                    return -k * q.joint_phi(b) - c * q.joint_omega(b);
                });
            else
                s.set_joint_torque(b, [&s, b, k, c](value_t) {
                    return -k * s.joint_phi(b) - c * s.joint_omega(b);
                });
            for (int i = 0; i < 100; ++i)
                s.step(dt);
            auto f = s; // the forecast: a copy, run ahead
            for (int i = 0; i < 300; ++i)
                f.step(dt);
            for (int i = 0; i < 300; ++i) // what then happens
                s.step(dt);
            return std::pair<value_t, value_t>{f.joint_phi(b) - s.joint_phi(b),
                                               f.joint_omega(b) - s.joint_omega(b)};
        };
        auto const [dq_law, dw_law] = forecast_miss(true);
        CHECK(dq_law == 0.0); // identical, not close
        CHECK(dw_law == 0.0);
        auto const [dq_ref, dw_ref] = forecast_miss(false);
        CHECK(std::abs(dq_ref) > 1.0e-2);
        fmt::println("    forecast minus actual after 0.3 s: law {:.1e} rad, captured "
                     "reference {:.3e} rad",
                     dq_law, dq_ref);

        // ... and a WRENCH law in a forecast with a contact layer: a push through the
        // rod's live centre, the copy attached to its copied system
        closed_loop_system3dp cl;
        cl.system().set_gravity(vec3dp{0.0, 0.0, -9.81, 0.0});
        cl.add_frame(static_frame3dp("W"));
        cl.add_body(static_frame3dp("rod", vec3dp{0.0, 0.0, 0.4, 1.0}),
                    make_cuboid_body(2.0, 1.0, 0.02, 0.02), kin_state3dp{}, 0);
        cl.system().set_applied_wrench(1, [](dynamic_system3dp const& q, value_t) {
            vec3dp const P = unitize(move3dp(O_3dp, q.get_pos_trafo(1, 0)));
            return bivec3dp(wdg(P, vec3dp{6.0, 0.0, 0.0, 0.0}));
        });
        ground_contact3dp gc(cl,
                             ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                             vec3dp{1.0, 0.0, 0.0, 1.0},
                                                             vec3dp{0.0, 1.0, 0.0, 1.0}));
        gc.add({1, vec3dp{-0.5, 0.0, 0.0, 1.0}});
        gc.add({1, vec3dp{0.5, 0.0, 0.0, 1.0}});
        for (int i = 0; i < 100; ++i)
            gc.step(dt);
        closed_loop_system3dp cl_f = cl;
        ground_contact3dp gc_f(gc, cl_f);
        for (int i = 0; i < 500; ++i)
            gc_f.step(dt);
        for (int i = 0; i < 500; ++i)
            gc.step(dt);
        REQUIRE(!gc.events().empty());
        REQUIRE(gc_f.events().size() == gc.events().size());
        for (size_t e = 0; e < gc.events().size(); ++e)
            CHECK(gc_f.events()[e].t == gc.events()[e].t);
        vec3dp const P = unitize(move3dp(O_3dp, cl.system().get_pos_trafo(1, 0)));
        vec3dp const Pf = unitize(move3dp(O_3dp, cl_f.system().get_pos_trafo(1, 0)));
        CHECK(Pf.x == P.x);
        CHECK(Pf.z == P.z);
        fmt::println("    the pushed rod: {} events in the forecast and in the run, the "
                     "centre at ({:+.9f}, {:+.9f}, {:+.9f}) in both",
                     gc.events().size(), P.x, P.y, P.z);
        fmt::println("");
    }

    TEST_CASE("pga3dp: ground_contact3dp - a box lands on four corners")
    {
        fmt::println("pga3dp: ground_contact3dp - a box lands flat on its four corners");

        // A box tipped about one edge lands on that edge, rotates about it and lands on
        // the opposite one: four point contacts on one body, 12 rows on 6 freedoms. With
        // the box nearly level some rows are nearly dependent; until 2026-10-27 the KKT
        // solve kept rows greedily in their given order, took a row independent only to
        // ~1e-10, and the accelerations diverged in the step after the landing (the
        // position Newton then failed on a residual of 1e42). Now it lands at any tilt
        // and lies at half its height: level but for 1e-10 rad with one landing per
        // corner, tilted by 1e-3 after rocking from edge to edge (each landing edge lifts
        // the other one while that opens faster than bounce_threshold()).
        value_t const a = 0.4, b = 0.3, c = 0.1;
        for (value_t const tilt : {value_t(1.0e-10), value_t(1.0e-3)}) {
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -9.81, 0.0});
            cl.add_frame(static_frame3dp("W"));
            cl.add_body(static_frame3dp("box", vec3dp{0.0, 0.0, 0.2, 1.0},
                                        vec3dp{tilt, 0.25, 0.0, 0.0}),
                        make_cuboid_body(2.0, a, b, c), kin_state3dp{}, 0);
            ground_contact3dp gc(
                cl, ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                    vec3dp{1.0, 0.0, 0.0, 1.0},
                                                    vec3dp{0.0, 1.0, 0.0, 1.0}));
            for (value_t sx : {-0.5 * a, 0.5 * a})
                for (value_t sy : {-0.5 * b, 0.5 * b})
                    gc.add({1, vec3dp{sx, sy, -0.5 * c, 1.0}});
            CAPTURE(tilt);
            bool threw = false;
            try {
                for (int i = 0; i < 1500; ++i)
                    gc.step(1.0e-3);
            }
            catch (std::exception const&) {
                threw = true;
            }
            CHECK_FALSE(threw);
            vec3dp const O = unitize(move3dp(O_3dp, cl.system().get_pos_trafo(1, 0)));
            int landings = 0, lifts = 0;
            for (auto const& e : gc.events())
                (e.touchdown ? landings : lifts) += 1;
            CHECK(landings - lifts == 4);
            if (tilt < 1.0e-9) CHECK(lifts == 0);
            else CHECK(lifts > 0);
            CHECK(cl.constraint_rows() == 12);
            CHECK(std::abs(O.z - 0.5 * c) < 1.0e-9);
            fmt::println(
                "    tilt {:.0e} rad: {} touchdowns, {} lift-offs, the centre at "
                "z = {:.9f}",
                tilt, landings, lifts, O.z);
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: ground_contact3dp - one step resolves every event in it")
    {
        fmt::println("pga3dp: ground_contact3dp - one step, twenty touchdowns");

        // the 2D gate in space: twenty cubes land at twenty instants inside ONE
        // step(1.0); until 2026-10-27 the loop gave up after 16 events, half-way through
        closed_loop_system3dp cl;
        cl.system().set_gravity(vec3dp{0.0, 0.0, -9.81, 0.0});
        cl.add_frame(static_frame3dp("W"));
        int const n = 20;
        for (int i = 0; i < n; ++i)
            cl.add_body(static_frame3dp("B" + std::to_string(i),
                                        vec3dp{value_t(i), 0.0, 0.5 + 0.05 * i, 1.0}),
                        make_cuboid_body(1.0, 0.1, 0.1, 0.1), kin_state3dp{},
                        0); // each on the ground frame, not chained
        ground_contact3dp gc(cl,
                             ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                             vec3dp{1.0, 0.0, 0.0, 1.0},
                                                             vec3dp{0.0, 1.0, 0.0, 1.0}));
        for (int i = 0; i < n; ++i)
            gc.add({size_t(i + 1), vec3dp{0.0, 0.0, 0.0, 1.0}});
        gc.step(1.0);
        int landed = 0;
        for (int i = 0; i < n; ++i)
            landed += gc.active(size_t(i)) ? 1 : 0;
        CHECK(std::abs(cl.system().time() - 1.0) < 1.0e-12);
        CHECK(landed == n);
        CHECK(gc.events().size() >= size_t(n));
        fmt::println("    after step(1.0): clock {:.12f}, {} of {} landed, {} events",
                     cl.system().time(), landed, n, gc.events().size());
        fmt::println("");
    }

    TEST_CASE("pga3dp: ground_contact3dp - simultaneous touchdowns share one impact")
    {
        fmt::println("pga3dp: ground_contact3dp - simultaneous touchdowns");

        // The 2D gate in space: a level rod along x falls flat onto z = 0, both ends at
        // once. Together, one impact map gives each end half of m v; in sequence (a
        // negative window, the falsification) the first end takes the pinned-end impulse
        // m v I_cm / (I_cm + m (L/2)^2).
        value_t const m = 2.0, L = 1.0, h_ = 0.02, g = 9.81, h = 0.3, dt = 1.0e-3;
        auto const floor = ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                           vec3dp{1.0, 0.0, 0.0, 1.0},
                                                           vec3dp{0.0, 1.0, 0.0, 1.0});
        value_t const I_cm = m * (L * L + h_ * h_) / 12.0;
        auto drop_rod = [&](value_t window) {
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            cl.add_frame(static_frame3dp("W"));
            cl.add_body(static_frame3dp("rod", vec3dp{0.0, 0.0, h, 1.0}),
                        make_cuboid_body(m, L, h_, h_));
            ground_contact3dp gc(cl, floor);
            gc.set_simultaneity(window);
            size_t const rod = cl.index_of("rod");
            gc.add({rod, vec3dp{-0.5, 0.0, 0.0, 1.0}});
            gc.add({rod, vec3dp{0.5, 0.0, 0.0, 1.0}});
            for (int i = 0; i < 400 && gc.events().size() < 2; ++i)
                gc.step(dt);
            return gc.events();
        };

        auto const both = drop_rod(1.0e-6);
        REQUIRE(both.size() == 2);
        CHECK(both[0].t == both[1].t);
        REQUIRE(both[0].impulse.size() == 6); // the two ball pins, resolved together
        value_t const mv = m * g * both[0].t;
        value_t const La = std::abs(both[0].impulse[2]),
                      Lb = std::abs(both[0].impulse[5]);
        CHECK(La == doctest::Approx(Lb).epsilon(1e-9));
        CHECK(La + Lb == doctest::Approx(mv).epsilon(1e-9));

        auto const seq = drop_rod(-1.0);
        REQUIRE(seq.size() == 2);
        REQUIRE(seq[0].impulse.size() == 3); // the first pin alone
        value_t const first = std::abs(seq[0].impulse[2]);
        value_t const mv_s = m * g * seq[0].t;
        value_t const pinned_end = mv_s * I_cm / (I_cm + m * 0.25 * L * L);
        CHECK(first == doctest::Approx(pinned_end).epsilon(1e-9));
        CHECK(first < 0.3 * mv_s);
        fmt::println("  together: {:.6f} + {:.6f} N s of m v = {:.6f}; in sequence the "
                     "first end takes {:.6f} (pinned-end {:.6f})",
                     La, Lb, mv, first, pinned_end);
        fmt::println("");
    }

    TEST_CASE("pga3dp: ground_contact3dp - the reaction wrench and the ZMP as a meet")
    {
        fmt::println("pga3dp: ground_contact3dp - reaction_wrench() and zmp()");

        // A slab (free body) on four point contacts at its bottom corners, loaded by its
        // weight and by a vertical force line off its centre. The ZMP must lie on the
        // floor, carry no moment, and equal the lever-rule point of weight and load.
        // Then the two couples that separate the 3D definition from the planar one. A
        // couple about the ground NORMAL is carried by the contacts' tangential forces:
        // it leaves the ZMP where it was and is the one moment that survives there. A
        // TANGENTIAL couple moves the ZMP, by the couple over the normal load.
        value_t const m = 4.0, g = 9.81, a = 1.0, b = 0.6, h = 0.1, F = 30.0;
        vec3dp const PF{0.45, -0.1, 0.3, 1.0}; // a point on the load's line
        vec3dp const cm0{0.2, 0.1, 0.5 * h, 1.0};
        auto const floor = ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                           vec3dp{1.0, 0.0, 0.0, 1.0},
                                                           vec3dp{0.0, 1.0, 0.0, 1.0});
        value_t const N = m * g + F;
        auto slab = [&](bivec3dp const& couple, bivec3dp& W_out) {
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            cl.add_frame(static_frame3dp("W"));
            cl.add_body(static_frame3dp("slab", cm0), make_cuboid_body(m, a, b, h));
            size_t const s = cl.index_of("slab");
            cl.system().set_applied_wrench(
                s, [=](value_t) { return wdg(PF, vec3dp{0.0, 0.0, -F, 0.0}) + couple; });
            ground_contact3dp gc(cl, floor);
            for (value_t const sx : {-0.5, 0.5})
                for (value_t const sy : {-0.5, 0.5})
                    gc.engage(gc.add({s, vec3dp{sx * a, sy * b, -0.5 * h, 1.0}}));
            gc.read_reactions();
            W_out = gc.reaction_wrench();
            return gc.zmp();
        };
        auto tangential = [](bivec3dp const& M) { return std::hypot(M.mx, M.my); };

        bivec3dp W0{}, Wn{}, Wt{};
        vec3dp const Z0 = slab(bivec3dp{}, W0);
        vec3dp const Zref{(m * g * cm0.x + F * PF.x) / N, (m * g * cm0.y + F * PF.y) / N,
                          0.0, 1.0};
        CHECK(Z0.w == doctest::Approx(1.0).epsilon(1e-12));
        CHECK(std::abs(value_t(wdg(Z0, floor))) < 1e-12); // on the floor
        CHECK(att(W0).z == doctest::Approx(N).epsilon(1e-9));
        bivec3dp const M0 = moment_about(Z0, W0);
        CHECK(std::sqrt(M0.mx * M0.mx + M0.my * M0.my + M0.mz * M0.mz) < 1e-9);
        CHECK(Z0.x == doctest::Approx(Zref.x).epsilon(1e-9)); // the lever rule
        CHECK(Z0.y == doctest::Approx(Zref.y).epsilon(1e-9));

        value_t const Mc = 5.0;
        vec3dp const Zn = slab(bivec3dp{0.0, 0.0, 0.0, 0.0, 0.0, Mc}, Wn); // about n
        bivec3dp const Mn = moment_about(Zn, Wn);
        CHECK(Zn.x == doctest::Approx(Z0.x).epsilon(1e-9)); // the ZMP does not move
        CHECK(Zn.y == doctest::Approx(Z0.y).epsilon(1e-9));
        CHECK(tangential(Mn) < 1e-9);                                // tangential: none
        CHECK(std::abs(Mn.mz) == doctest::Approx(Mc).epsilon(1e-9)); // normal: survives

        vec3dp const Zt = slab(bivec3dp{0.0, 0.0, 0.0, Mc, 0.0, 0.0}, Wt); // tangential
        CHECK(tangential(moment_about(Zt, Wt)) < 1e-9);
        CHECK(std::hypot(Zt.x - Z0.x, Zt.y - Z0.y) ==
              doctest::Approx(Mc / N).epsilon(1e-9));
        fmt::println(
            "  ZMP ({:.6f}, {:.6f}) vs lever rule ({:.6f}, {:.6f}); normal couple: "
            "moved {:.1e}, surviving moment {:.6f} N m; tangential couple: moved "
            "{:.6f} m (couple / load {:.6f})",
            Z0.x, Z0.y, Zref.x, Zref.y, std::hypot(Zn.x - Z0.x, Zn.y - Z0.y),
            std::abs(Mn.mz), std::hypot(Zt.x - Z0.x, Zt.y - Z0.y), Mc / N);
        fmt::println("");
    }

    TEST_CASE("pga3dp: the ZMP meet and the centre-of-pressure formula, with friction")
    {
        fmt::println("pga3dp: the ZMP meet and the centre-of-pressure formula");

        // The textbook ZMP of point contacts, sum(p_i N_i) / sum(N_i) with the normal
        // forces N_i, against the meet rwdg(W, ground). On level ground the two agree
        // WITH friction: a tangential force lies in the ground and passes through a
        // point of it, so it has no tangential moment about any ground point, and a
        // couple about the normal has none either. On a slope the meet needs no change,
        // while the formula written with world positions and VERTICAL force components
        // holds only without friction -- the falsification at the end.
        std::array<vec3dp, 3> const P{vec3dp{0.0, 0.1, 0.0, 1.0},
                                      vec3dp{0.25, -0.1, 0.0, 1.0},
                                      vec3dp{0.1, 0.3, 0.0, 1.0}};
        std::array<vec3dp, 3> const f{vec3dp{12.0, -5.0, 300.0, 0.0},
                                      vec3dp{-8.0, 15.0, 180.0, 0.0},
                                      vec3dp{20.0, 4.0, 90.0, 0.0}};
        auto const floor = ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                           vec3dp{1.0, 0.0, 0.0, 1.0},
                                                           vec3dp{0.0, 1.0, 0.0, 1.0});
        // the contact force, with its friction or with the normal force alone
        auto force = [&](size_t i, bool friction) {
            return friction ? f[i] : vec3dp{0.0, 0.0, f[i].z, 0.0};
        };
        // everything moved by M: the meet of the reaction with the ground
        auto meet = [&](mvec3dp_e const& M, bool friction, bivec3dp const& couple) {
            bivec3dp W = move3dp(couple, M);
            for (size_t i = 0; i < 3; ++i)
                W += wdg(move3dp(P[i], M), move3dp(force(i, friction), M));
            return unitize(rwdg(W, move3dp(floor, M)));
        };
        // ... and the textbook formula in world coordinates, the vertical component
        // taken for the normal force
        auto cop = [&](mvec3dp_e const& M, bool friction) {
            vec3dp sum{};
            value_t load = 0.0;
            for (size_t i = 0; i < 3; ++i) {
                value_t const Nz = move3dp(force(i, friction), M).z;
                sum += Nz * move3dp(P[i], M);
                load += Nz;
            }
            return vec3dp{sum.x / load, sum.y / load, sum.z / load, 1.0};
        };
        auto apart = [](vec3dp const& A, vec3dp const& B) {
            return std::sqrt((A.x - B.x) * (A.x - B.x) + (A.y - B.y) * (A.y - B.y) +
                             (A.z - B.z) * (A.z - B.z));
        };

        mvec3dp_e const level = get_motor(vec3dp{});
        vec3dp const Z = meet(level, true, bivec3dp{});
        CHECK(apart(Z, cop(level, true)) <
              1e-12); // level ground: friction does not matter
        // a couple about the normal (the friction torque of a turning foot) neither
        vec3dp const Zn = meet(level, true, bivec3dp{0.0, 0.0, 0.0, 0.0, 0.0, 3.7});
        CHECK(apart(Zn, Z) < 1e-12);

        // a 15 degree slope: the whole stance turned about the x axis
        bivec3dp const x_axis = unitize(join(vec3dp{0.0, 0.0, 0.0, 1.0}, //
                                             vec3dp{1.0, 0.0, 0.0, 1.0}));
        mvec3dp_e const slope = get_motor(x_axis, 15.0 * pi / 180.0);
        vec3dp const Zs = meet(slope, true, bivec3dp{});
        CHECK(apart(Zs, move3dp(Z, slope)) < 1e-12); // the meet turns with the stance
        value_t const miss = apart(cop(slope, true), Zs);
        CHECK(miss > 1e-3); // with friction the vertical-force formula misses it
        CHECK(apart(cop(slope, false), meet(slope, false, bivec3dp{})) <
              1e-12); // without
        fmt::println(
            "  level: meet ({:.9f}, {:.9f}) = sum(p N)/sum(N); on a 15 deg slope "
            "with friction the vertical-force formula is {:.2e} m off, without "
            "friction exact",
            Z.x, Z.y, miss);
        fmt::println("");
    }

    TEST_CASE("pga3dp: free-floating chain conserves momentum and energy (F)")
    {
        fmt::println("pga3dp: floating base - a space station: momentum and energy");

        // The decisive gate of Phase F. A free-floating assembly -- a heavy hub (the
        // free root joint) carrying two arms of two revolute links each, the arms set
        // swinging with opposite initial rates -- with no gravity and no external wrench
        // must conserve its total linear AND angular momentum, in the world frame, over a
        // long integration. An incorrect floating base leaks momentum through the root;
        // nothing tests it more sharply. Energy is conserved alongside.
        auto const hub = make_cuboid_body(40.0, 1.2, 0.8, 0.6);
        auto const link = make_cuboid_body(3.0, 0.8, 0.08, 0.08);
        vec3dp const ez{0.0, 0.0, 1.0, 0.0}, ey{0.0, 1.0, 0.0, 0.0};

        dynamic_system3dp sys;
        sys.set_gravity(vec3dp{});
        sys.add_frame(static_frame3dp("W"));
        sys.add_body(static_frame3dp("hub", vec3dp{0.0, 0.0, 0.0, 1.0}), hub,
                     kin_state3dp{.vel = vec3dp{0.1, 0.0, -0.05, 0.0},
                                  .omega = vec3dp{0.02, 0.3, -0.1, 0.0}});
        // arm A off +x: two links, hinges about z then y
        sys.add_revolute_body(static_frame3dp("A1", vec3dp{1.0, 0.0, 0.0, 1.0}), link,
                              vec3dp{-0.4, 0.0, 0.0, 1.0}, ez, 0.3, 1.5,
                              sys.index_of("hub"));
        sys.add_revolute_body(static_frame3dp("A2", vec3dp{0.8, 0.0, 0.0, 1.0}), link,
                              vec3dp{-0.4, 0.0, 0.0, 1.0}, ey, -0.5, -2.0,
                              sys.index_of("A1"));
        // arm B off -x
        sys.add_revolute_body(static_frame3dp("B1", vec3dp{-1.0, 0.0, 0.0, 1.0}), link,
                              vec3dp{0.4, 0.0, 0.0, 1.0}, ez, -0.2, -1.0,
                              sys.index_of("hub"));
        sys.add_revolute_body(static_frame3dp("B2", vec3dp{-0.8, 0.0, 0.0, 1.0}), link,
                              vec3dp{0.4, 0.0, 0.0, 1.0}, ey, 0.4, 1.2,
                              sys.index_of("B1"));
        CHECK(sys.dof_coords().size() == 10); // 6 + 4

        auto total_momentum = [&] {
            bivec3dp P{};
            for (size_t i = 1; i < sys.size(); ++i)
                P = P + sys.momentum_world(i);
            return P;
        };
        bivec3dp const P0 = total_momentum();
        value_t const E0 = sys.total_energy();
        value_t const P0n = std::sqrt(P0.vx * P0.vx + P0.vy * P0.vy + P0.vz * P0.vz +
                                      P0.mx * P0.mx + P0.my * P0.my + P0.mz * P0.mz);
        value_t max_dP = 0.0, max_dE = 0.0;
        for (int i = 0; i < 3000; ++i) { // 3 s of tumbling and swinging
            sys.step(1.0e-3);
            bivec3dp const d = total_momentum() - P0;
            max_dP = std::max(max_dP, std::sqrt(d.vx * d.vx + d.vy * d.vy + d.vz * d.vz +
                                                d.mx * d.mx + d.my * d.my + d.mz * d.mz));
            max_dE = std::max(max_dE, std::abs(sys.total_energy() - E0));
        }
        fmt::println("  |P| = {:.4f}: max |dP|/|P| = {:.2e}, dE/E = {:.2e}", P0n,
                     max_dP / P0n, max_dE / std::abs(E0));
        CHECK(max_dP / P0n < 1e-9);
        CHECK(max_dE / std::abs(E0) < 1e-9);

        // the hub actually moved and turned (the arms' motion reacts on it): no leak
        // means the hub's momentum changed while the total did not
        bivec3dp const Ph = sys.momentum_world(sys.index_of("hub"));
        bivec3dp const dh = Ph - P0;
        CHECK(std::sqrt(dh.vx * dh.vx + dh.vy * dh.vy + dh.vz * dh.vz) > 1e-3);
        fmt::println("");
    }

    TEST_CASE("pga3dp: motor joints agree with their composed 1-dof twins (F1)")
    {
        fmt::println(
            "pga3dp: spherical / cylindrical / planar vs. composed 1-dof chains");

        // Each multi-dof joint must move exactly like the composition of 1-dof joints
        // with massless carriers between them (the oracle the compose route provides):
        // same pendulum, same energy, same trajectory of the body's cm. The composed
        // chains carry the same initial rates on the corresponding screws.
        auto const bob = make_cuboid_body(2.0, 0.3, 0.2, 0.5);
        auto const ghost = make_cuboid_body(0.0, 0.05, 0.05, 0.05); // massless carrier
        vec3dp const ex{1.0, 0.0, 0.0, 0.0}, ey{0.0, 1.0, 0.0, 0.0},
            ez{0.0, 0.0, 1.0, 0.0};
        vec3dp const piv{0.0, 0.6, 0.0, 1.0}; // the pivot 0.6 above the body origin

        auto trajectory_error = [&](dynamic_system3dp& a, dynamic_system3dp& b, size_t fa,
                                    size_t fb, value_t dt = 1.0e-3) {
            value_t err = 0.0;
            for (int i = 0; i < int(std::round(0.8 / dt)); ++i) {
                a.step(dt);
                b.step(dt);
                vec3dp const pa = unitize(move3dp(O_3dp, a.get_pos_trafo(fa, 0)));
                vec3dp const pb = unitize(move3dp(O_3dp, b.get_pos_trafo(fb, 0)));
                err = std::max(err, std::abs(pa.x - pb.x) + std::abs(pa.y - pb.y) +
                                        std::abs(pa.z - pb.z));
            }
            return err;
        };

        // -- spherical: a ball-jointed pendulum vs. three revolutes (x, y, z through the
        //    pivot) with massless carriers. Rates: spin about the pivot's y and a swing.
        //    The two do NOT agree to round-off at one dt: the 3R chain integrates three
        //    angle coordinates whose RK4 truncation error is ~1e5 times that of the
        //    motor joint (measured: at dt = 1e-3 the chain moves 3.9e-7 under dt-halving,
        //    the motor joint 2.4e-12). So the gate is convergence: the difference must
        //    fall by 2^4 per halving, which says both approach the same trajectory
        {
            auto build = [&]() {
                dynamic_system3dp sph;
                sph.add_frame(static_frame3dp("W"));
                sph.add_spherical_body(
                    static_frame3dp("bob", vec3dp{0.0, -0.6, 0.0, 1.0}), bob, piv,
                    sph.index_of("W"));
                sph.set_joint_rates(sph.index_of("bob"), {0.7, 2.0, -0.4});

                dynamic_system3dp cmp;
                cmp.add_frame(static_frame3dp("W"));
                cmp.add_revolute_body(static_frame3dp("gx"), ghost, O_3dp, ex, 0.0, 0.7,
                                      cmp.index_of("W"));
                cmp.add_revolute_body(static_frame3dp("gy"), ghost, O_3dp, ey, 0.0, 2.0,
                                      cmp.index_of("gx"));
                cmp.add_revolute_body(static_frame3dp("bob", vec3dp{0.0, -0.6, 0.0, 1.0}),
                                      bob, piv, ez, 0.0, -0.4, cmp.index_of("gy"));
                return std::pair{sph, cmp};
            };
            auto [sph, cmp] = build();
            value_t const E1 = sph.total_energy(), E2 = cmp.total_energy();
            CHECK(E1 == doctest::Approx(E2).epsilon(1e-10));
            value_t const err1 =
                trajectory_error(sph, cmp, sph.index_of("bob"), cmp.index_of("bob"));
            CHECK(std::abs(sph.total_energy() - E1) / std::abs(E1) < 1e-8);
            auto [sph2, cmp2] = build();
            value_t const err2 = trajectory_error(sph2, cmp2, sph2.index_of("bob"),
                                                  cmp2.index_of("bob"), 5.0e-4);
            fmt::println("  spherical vs 3R: cm trajectory error {:.2e} (dt 1e-3) -> "
                         "{:.2e} (dt 5e-4), ratio {:.1f} (4th order: 16)",
                         err1, err2, err1 / err2);
            CHECK(err1 < 1e-6);
            CHECK(err1 / err2 == doctest::Approx(16.0).epsilon(0.1));
        }

        // -- cylindrical: rotation about + translation along y through the pivot, vs. a
        //    revolute (y) carrying a prismatic (y) with a massless carrier
        {
            dynamic_system3dp cyl;
            cyl.add_frame(static_frame3dp("W"));
            cyl.add_cylindrical_body(static_frame3dp("bob", vec3dp{0.0, -0.6, 0.0, 1.0}),
                                     bob, piv, ey, cyl.index_of("W"));
            cyl.set_joint_rates(cyl.index_of("bob"), {1.5, 0.3});

            dynamic_system3dp cmp;
            cmp.add_frame(static_frame3dp("W"));
            cmp.add_revolute_body(static_frame3dp("gy"), ghost, O_3dp, ey, 0.0, 1.5,
                                  cmp.index_of("W"));
            cmp.add_prismatic_body(static_frame3dp("bob", vec3dp{0.0, -0.6, 0.0, 1.0}),
                                   bob, ey, 0.0, 0.3, cmp.index_of("gy"));
            value_t const err =
                trajectory_error(cyl, cmp, cyl.index_of("bob"), cmp.index_of("bob"));
            fmt::println("  cylindrical vs R+P: cm trajectory error {:.2e}", err);
            CHECK(err < 1e-8);
        }

        // -- planar: the x-z plane through the pivot (normal y): vs. prismatic x,
        //    prismatic z and a revolute about y with massless carriers
        {
            dynamic_system3dp pl;
            pl.add_frame(static_frame3dp("W"));
            pl.add_planar_body(static_frame3dp("bob", vec3dp{0.0, -0.6, 0.0, 1.0}), bob,
                               piv, ey, pl.index_of("W"));
            // the planar screws are (t1, t2, rotation) with t1, t2 an orthonormal pair
            // perpendicular to y; read them back to set matching composed rates
            auto const& S = pl.joint_props(pl.index_of("bob")).screws;
            REQUIRE(S.size() == 3);
            pl.set_joint_rates(pl.index_of("bob"), {0.4, -0.2, 1.1});

            dynamic_system3dp cmp;
            cmp.add_frame(static_frame3dp("W"));
            cmp.add_prismatic_body(static_frame3dp("g1"), ghost,
                                   vec3dp{S[0].mx, S[0].my, S[0].mz, 0.0}, 0.0, 0.4,
                                   cmp.index_of("W"));
            cmp.add_prismatic_body(static_frame3dp("g2"), ghost,
                                   vec3dp{S[1].mx, S[1].my, S[1].mz, 0.0}, 0.0, -0.2,
                                   cmp.index_of("g1"));
            cmp.add_revolute_body(static_frame3dp("bob", vec3dp{0.0, -0.6, 0.0, 1.0}),
                                  bob, piv, ey, 0.0, 1.1, cmp.index_of("g2"));
            value_t const err =
                trajectory_error(pl, cmp, pl.index_of("bob"), cmp.index_of("bob"));
            fmt::println("  planar vs P+P+R: cm trajectory error {:.2e}", err);
            CHECK(err < 1e-8);
        }

        // -- helical: one coordinate turns and advances; pitch h means the body climbs
        //    h * q along the axis -- a screw joint driven at constant rate is a helix
        {
            dynamic_system3dp hel;
            hel.set_gravity(vec3dp{});
            hel.add_frame(static_frame3dp("W"));
            value_t const pitch = 0.05;
            // the screw axis is the WORLD z axis, given in the nut's own frame: the nut
            // sits at x = 0.3, so the axis passes through (-0.3, 0, 0) of the nut
            hel.add_helical_body(static_frame3dp("nut", vec3dp{0.3, 0.0, 0.0, 1.0}), bob,
                                 vec3dp{-0.3, 0.0, 0.0, 1.0}, ez, pitch, 0.0, 0.0,
                                 hel.index_of("W"));
            hel.set_driven_rate(hel.index_of("nut"), 2.0);
            for (int i = 0; i < 500; ++i)
                hel.step(1.0e-3); // q = 1.0 rad
            vec3dp const p =
                unitize(move3dp(O_3dp, hel.get_pos_trafo(hel.index_of("nut"), 0)));
            CHECK(p.z == doctest::Approx(pitch * 1.0).epsilon(1e-10)); // advanced h q
            CHECK(p.x == doctest::Approx(0.3 * std::cos(1.0)).epsilon(1e-10)); // turned q
            CHECK(p.y == doctest::Approx(0.3 * std::sin(1.0)).epsilon(1e-10));
            fmt::println("  helical: q = 1 rad -> z = {:.4f} (= pitch), turned by 1 rad",
                         p.z);
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: a joint's restriction and its drive - the neutral value")
    {
        fmt::println("pga3dp: a joint states where it MAY go and what its drive CAN do");

        // Beside its force element a joint carries its own SPECIFICATION:
        // joint_range3dp says where the coordinate may go, joint_drive3dp what the
        // actuator can deliver. What this case gates is the NEUTRAL VALUE -- an
        // unrestricted joint is not one WITHOUT a restriction, it is one holding the
        // restriction's neutral value -- because that is what makes stating a
        // restriction a change of specification and never a change of kind.

        auto const link = make_cuboid_body(2.0, 0.6, 0.06, 0.06);
        vec3dp const piv{-0.3, 0.0, 0.0, 1.0}, ey{0.0, 1.0, 0.0, 0.0};
        auto make = []() {
            dynamic_system3dp s;
            s.set_gravity(vec3dp{0.0, 0.0, -9.81, 0.0});
            s.add_frame(static_frame3dp("W"));
            return s;
        };

        // a joint added the ordinary way starts unrestricted and ideally driven
        {
            auto s = make();
            s.add_revolute_body(static_frame3dp("b", vec3dp{0.3, 0.0, 0.0, 1.0}), link,
                                piv, ey, 0.4, 0.0, s.index_of("W"));
            auto const& js = s.joint_props(s.index_of("b"));
            CHECK(js.range == joint_range3dp{}); // (-inf, +inf): the unrestricted joint
            CHECK(js.drive == joint_drive3dp{}); // an ideal actuator
            CHECK(js.range.lo == -std::numeric_limits<value_t>::infinity());
            CHECK(js.range.hi == std::numeric_limits<value_t>::infinity());
            CHECK(js.drive.tau_max == std::numeric_limits<value_t>::infinity());
            CHECK(js.drive.qd_max == std::numeric_limits<value_t>::infinity());
            CHECK(js.drive.qdd_max == std::numeric_limits<value_t>::infinity());
            CHECK(js.drive.armature == 0.0); // no reflected inertia
            CHECK(js.drive.actuated);        // actuated, not passive
            fmt::println("  fresh joint: {}", js.range);
            fmt::println("               {}", js.drive);
        }

        // the specification travels WITH the joint: written into the record, read back
        {
            auto s = make();
            s.add_revolute_body(static_frame3dp("b", vec3dp{0.3, 0.0, 0.0, 1.0}), link,
                                piv, ey, 0.4, 0.0, s.index_of("W"));
            size_t const b = s.index_of("b");
            s.set_joint_range(b, joint_range3dp{-1.0, 2.0});
            s.set_joint_drive(b, joint_drive3dp{40.0, 6.0, 300.0, 0.02, true});
            CHECK(s.joint_props(b).range.lo == -1.0);
            CHECK(s.joint_props(b).range.hi == 2.0);
            CHECK(s.joint_props(b).drive.tau_max == 40.0);
            CHECK(s.joint_props(b).drive.armature == 0.02);
            CHECK_FALSE(s.joint_props(b).range == joint_range3dp{});
            CHECK_FALSE(s.joint_props(b).drive == joint_drive3dp{});
        }

        // AND THE POINT OF THE NEUTRAL VALUE, in the dynamics rather than in the
        // record: a joint sitting inside a stated restriction, with a drive it never
        // exceeds, integrates BIT-IDENTICALLY to one that states neither.
        auto run = [&](joint_range3dp const& r, joint_drive3dp const& d, value_t len) {
            auto s = make();
            s.add_revolute_body(static_frame3dp("b", vec3dp{0.5 * len, 0.0, 0.0, 1.0}),
                                make_cuboid_body(2.0, len, 0.06, 0.06),
                                vec3dp{-0.5 * len, 0.0, 0.0, 1.0}, ey, 0.4, 0.0,
                                s.index_of("W"));
            size_t const b = s.index_of("b");
            s.set_joint_range(b, r);
            s.set_joint_drive(b, d);
            for (int i = 0; i < 200; ++i)
                s.step(1.0e-3);
            return std::pair<value_t, value_t>{s.joint_phi(b), s.joint_omega(b)};
        };
        joint_drive3dp bounded{};
        bounded.tau_max = 40.0; // bounds it never reaches
        bounded.qd_max = 6.0;
        bounded.qdd_max = 300.0;
        auto const [phi_free, om_free] = run(joint_range3dp{}, joint_drive3dp{}, 0.6);
        auto const [phi_spec, om_spec] = run(joint_range3dp{-2.0, 2.0}, bounded, 0.6);
        CHECK(phi_spec == phi_free); // exact equality, not a tolerance
        CHECK(om_spec == om_free);

        // ... but ARMATURE is NOT a bound, and must not be free. Reflected inertia is a
        // MASS: it enters the mass matrix's diagonal, so a geared joint is harder to
        // accelerate than its link alone suggests and the same swing covers less ground.
        // A field that changes the dynamics is exactly what the rows above are not, and
        // this case would have hidden the difference had it kept them together.
        joint_drive3dp geared{};
        geared.armature = 0.02;
        auto const [phi_gear, om_gear] = run(joint_range3dp{}, geared, 0.6);
        CHECK(phi_gear != phi_free);
        CHECK(std::abs(phi_gear - 0.4) < std::abs(phi_free - 0.4)); // it lags
        CHECK(std::abs(om_gear) < std::abs(om_free));
        fmt::println("  armature 0.02 kg m^2: the swing reaches {:.6f} against {:.6f}",
                     phi_gear, phi_free);

        // ... and the comparison above is not blind: change the physics and it parts
        auto const [phi_other, om_other] = run(joint_range3dp{}, joint_drive3dp{}, 0.7);
        CHECK(phi_other != phi_free);
        CHECK(om_other != om_free);
        fmt::println("  200 ms of swing: q = {:.12f} stated, {:.12f} silent, "
                     "{:.12f} at another length",
                     phi_spec, phi_free, phi_other);
        fmt::println("");
    }

    // READING A MOTION OFF A MOTOR (ga_docu.pdf, "Reading an angle off a motor").
    // Seven cases: why an absolute logarithm misreads a small roll, that roll on a
    // quadcopter, one per read-off function, and the quadcopter flown by a controller;
    // each a PAIR -- the failing way with rlog() and the working way with the function.
    // The failing arm is checked to fail, so the pair stays a demonstration.
    TEST_CASE(
        "pga3dp: reading a motion off a motor - why an absolute log misreads a roll")
    {
        fmt::println("pga3dp: why an absolute log misreads a small roll");

        // A roll eps about the body's x axis under a heading psi about the vertical
        // through the origin, M = Y(psi) (x) R(eps). With the half angles a = psi / 2,
        // b = eps / 2 the product has the pseudoscalar part w = cos a cos b and the line
        // part, as a direction,
        //
        //     v = (cos a sin b, sin a sin b, sin a cos b)
        //
        // So the horizontal part of the absolute logarithm 2 rlog(M) points at psi / 2 in
        // world axes, halfway between the world's x axis and the body's (at psi),
        // whatever eps, and its length is
        //
        //     h = 2 atan2(|v|, w) sin(b) / |v|,     |v|^2 = sin^2 a + cos^2 a sin^2 b
        //
        // For eps -> 0, h / eps -> (psi / 2) / sin(psi / 2), the first order. Near a full
        // turn the first order fails: the motor is -1 times a SMALL rotation, of angle
        // Theta = sqrt(delta^2 + eps^2) with delta = 2 pi - psi, whose axis is tipped by
        // atan(eps / delta) from the vertical; rlog reads it on the far sheet as a turn
        // of 2 pi - Theta about that tipped axis, and h / eps -> (2 pi - Theta) / Theta.
        value_t const deg = pi / 180.0, eps_roll = 0.01;
        auto yaw = [](value_t a) {
            return rexp(0.5 * bivec3dp{0.0, 0.0, a, 0.0, 0.0, 0.0});
        };
        auto const R = rexp(0.5 * bivec3dp{eps_roll, 0.0, 0.0, 0.0, 0.0, 0.0});
        fmt::println("    heading   rlog reads      exact   1st order   near-turn   "
                     "direction   relative motor");
        for (value_t const psi_deg :
             {0.0, 45.0, 90.0, 180.0, 270.0, 350.0, 355.0, 359.0, 360.0}) {
            CAPTURE(psi_deg);
            value_t const psi = psi_deg * deg, a = 0.5 * psi, b = 0.5 * eps_roll;
            auto const Y = yaw(psi);
            auto const M = rgpr(Y, R);
            bivec3dp const r = 2.0 * rlog(M);
            value_t const h = std::hypot(r.vx, r.vy) / eps_roll;
            value_t const v =
                std::sqrt(std::sin(a) * std::sin(a) +
                          std::cos(a) * std::cos(a) * std::sin(b) * std::sin(b));
            value_t const w = std::cos(a) * std::cos(b);
            value_t const exact = 2.0 * std::atan2(v, w) * std::sin(b) / v / eps_roll;
            value_t const first = (psi == 0.0) ? 1.0 : a / std::sin(a);
            value_t const theta = std::hypot(2.0 * pi - psi, eps_roll);
            value_t const near_turn = (2.0 * pi - theta) / theta;
            value_t const dir = std::atan2(r.vy, r.vx);
            // the relative motor reads the roll itself
            bivec3dp const e = motion_error_body(Y, M);
            CHECK(std::abs(e.vx - eps_roll) < 1.0e-15);
            CHECK(std::abs(e.vy) + std::abs(e.vz) < 1.0e-15);
            // the closed form IS what rlog reads, direction included
            CHECK(std::abs(h - exact) < 1.0e-9 * exact);
            CHECK(std::abs(dir - a) < 1.0e-12);
            if (psi_deg <= 270.0) CHECK(std::abs(h - first) < 1.0e-3 * first);
            if (psi_deg >= 359.0) CHECK(std::abs(h - near_turn) < 1.0e-2 * near_turn);
            // each limit printed where it applies
            std::string const first_s = psi_deg < 360.0 ? fmt::format("{:10.3f}", first)
                                                        : fmt::format("{:>10}", "-");
            std::string const near_s = psi_deg >= 350.0
                                           ? fmt::format("{:10.3f}", near_turn)
                                           : fmt::format("{:>10}", "-");
            fmt::println("    {:5.0f} deg  {:8.3f} eps  {:9.3f}  {}  {}  {:6.1f} deg   "
                         "{:.10f}",
                         psi_deg, h, exact, first_s, near_s, dir / deg, e.vx);
        }
        // the first order fails near the full turn, by more than 10 %
        value_t const p359 = 359.0 * deg;
        bivec3dp const r359 = 2.0 * rlog(rgpr(yaw(p359), R));
        CHECK(std::hypot(r359.vx, r359.vy) / eps_roll <
              0.9 * (0.5 * p359) / std::sin(0.5 * p359));
        fmt::println("");
    }

    TEST_CASE(
        "pga3dp: reading a motion off a motor - rlog_shortest: interpolating two poses")
    {
        fmt::println("pga3dp: rlog_shortest -- interpolating between two poses");

        // M(t) = M_0 (x) rexp(t L), L the logarithm of the RELATIVE motor rrev(M_0) M_1:
        // t = 0 is M_0, t = 1 is M_1. The target pose is the start turned by 90 degrees
        // about a vertical axis off the origin -- once as the motor of that quarter turn
        // and once as the motor of a quarter turn plus a full turn, which is its
        // negative: the SAME two poses.
        value_t const deg = pi / 180.0;
        bivec3dp const axis =
            unitize(join(vec3dp{0.3, -0.2, 0.0, 1.0}, vec3dp{0.3, -0.2, 1.0, 1.0}));
        mvec3dp_e const M0 =
            rgpr(get_motor(vec3dp{2.0, 1.0, 0.0, 0.0}), get_motor(axis, 30.0 * deg));
        mvec3dp_e const M1a = rgpr(M0, get_motor(axis, 90.0 * deg));
        mvec3dp_e const M1b = rgpr(M0, get_motor(axis, 450.0 * deg));
        REQUIRE(is_same_motion(M1a, M1b));
        REQUIRE(M1a == mvec3dp_e(-M1b)); // one motion, the two sheets of its motor
        auto turned_halfway = [&](mvec3dp_e const& M1, bool shortest) {
            mvec3dp_e const Mrel = rgpr(rrev(M0), M1);
            bivec3dp const L = shortest ? rlog_shortest(Mrel) : rlog(Mrel);
            CHECK(is_same_motion(rgpr(M0, rexp(L)), M1)); // every variant arrives
            // the turn at t = 1/2, relative to the start
            return motion_error_body(M0, rgpr(M0, rexp(0.5 * L))).vz;
        };

        // FAILING: rlog() reads the target's motor, not the pose -- the quarter turn
        // reads +90 degrees, the same pose through the other sheet -270: two different
        // motions between the same two poses, decided by the history of the motor
        value_t const fa = turned_halfway(M1a, false), fb = turned_halfway(M1b, false);
        CHECK(std::abs(fa - 45.0 * deg) < 1.0e-12);
        CHECK(std::abs(fb + 135.0 * deg) < 1.0e-12);
        fmt::println("    failing (rlog):          halfway turned {:+.1f} / {:+.1f} deg "
                     "for one target pose",
                     fa / deg, fb / deg);

        // WORKING: rlog_shortest() reads the shortest of the two motors -- the one whose
        // pseudoscalar part, the identity's, is not negative: one motion, at most a half
        // turn, whatever the motor's history
        value_t const wa = turned_halfway(M1a, true), wb = turned_halfway(M1b, true);
        CHECK(std::abs(wa - 45.0 * deg) < 1.0e-12);
        CHECK(std::abs(wb - 45.0 * deg) < 1.0e-12);
        fmt::println("    working (rlog_shortest): halfway turned {:+.1f} / {:+.1f} deg",
                     wa / deg, wb / deg);
        fmt::println("");
    }

    // A LEVELLING SERVO: the body's heading is free, its tilt is corrected. The error is
    // the horizontal part of a rotation read off the motor; the correction is a rotation
    // about the horizontal axes of the same frame, at rate k. Started tilted by 0.112 rad
    // (0.10 roll, 0.05 pitch) under a heading psi, run for 2 s at k = 5 (the tilt should
    // fall as exp(-k t), to 4.95e-6).
    struct levelling_run {
        value_t final_tilt;
        value_t peak_tilt;
    };

    // tilt of the body: the angle between its z axis and the vertical (atan2, not acos:
    // acos amplifies the rounding of z.z by 1 / tilt near the vertical)
    inline value_t body_tilt_of(mvec3dp_e const& M)
    {
        vec3dp const z = move3dp(vec3dp{0.0, 0.0, 1.0, 0.0}, M);
        return std::atan2(std::hypot(z.x, z.y), z.z);
    }

    // `error(Y, M)` reads the error, `world` says on which side the correction acts:
    // M <- M (x) rexp(..) in body frame, M <- rexp(..) (x) M in world frame
    template <typename Error>
    levelling_run run_levelling(value_t psi, Error error, bool world)
    {
        value_t const k = 5.0, dt = 1.0e-3;
        mvec3dp_e const Y = rexp(0.5 * bivec3dp{0.0, 0.0, psi, 0.0, 0.0, 0.0});
        mvec3dp_e M = rgpr(Y, rexp(0.5 * bivec3dp{0.10, 0.05, 0.0, 0.0, 0.0, 0.0}));
        value_t peak = body_tilt_of(M);
        for (int i = 0; i < 2000; ++i) {
            bivec3dp const e = error(Y, M);
            mvec3dp_e const D =
                rexp(0.5 * dt * (-k) * bivec3dp{e.vx, e.vy, 0.0, 0.0, 0.0, 0.0});
            M = world ? rgpr(D, M) : rgpr(M, D);
            peak = std::max(peak, body_tilt_of(M));
        }
        return {body_tilt_of(M), peak};
    }

    // THE SAME SERVO ON A QUADCOPTER, the example that opens ga_docu.pdf, "Reading an
    // angle off a motor": rolled by 6 deg about its own x axis, not pitched, under a
    // heading psi and at some position. Its controller needs the roll and the pitch about
    // its OWN axes.
    TEST_CASE("pga3dp: reading a motion off a motor - a quadcopter's roll and pitch")
    {
        fmt::println("pga3dp: a quadcopter's roll and pitch, read at every heading");
        value_t const deg = pi / 180.0, roll = 6.0 * deg, k = 5.0, dt = 1.0e-3;
        bivec3dp const l_x = wdg(O_3dp, e1_3dp), l_z = wdg(O_3dp, e3_3dp);
        vec3dp const position{2.0, 1.0, 3.0, 0.0};

        auto off_pose = [](mvec3dp_e const& M) { return bivec3dp(2.0 * rlog(M)); };
        auto off_pose_shortest = [](mvec3dp_e const& M) {
            return bivec3dp(2.0 * rlog_shortest(M));
        };
        // the heading is read off the tilted pose itself, as its turn about the vertical
        auto off_level = [&](mvec3dp_e const& M) {
            return motion_error_body(get_motor(l_z, turn_about(M, e3_3dp)), M);
        };
        // the same from the vertical alone, as the quadcopter sees it: the turn from u to
        // its own z axis, no heading read
        auto off_vertical = [](mvec3dp_e const& M) {
            vec3dp const u = move3dp(e3_3dp, rrev(M));
            value_t const s = std::hypot(u.x, u.y);
            value_t const f = s > 0.0 ? std::atan2(s, u.z) / s : 1.0;
            return bivec3dp{f * u.y, -f * u.x, 0.0, 0.0, 0.0, 0.0};
        };
        // turned back about its own axes for 2 s at the rate k
        auto fly = [&](mvec3dp_e M, auto read) {
            value_t peak = 0.0;
            for (int i = 0; i < 2000; ++i) {
                bivec3dp const e = read(M);
                bivec3dp const turn_back{e.vx, e.vy, 0.0, 0.0, 0.0, 0.0};
                M = rgpr(M, rexp(-0.5 * dt * k * turn_back));
                peak = std::max(peak, body_tilt_of(M));
            }
            return levelling_run{body_tilt_of(M) / deg, peak / deg};
        };

        // read off the pose at the start: roll and pitch in deg, the tilt left after 2 s
        struct expected_reading {
            value_t psi, roll, pitch, tilt_left;
        };
        fmt::println(
            "    heading    off the pose: roll, pitch, after 2 s     off the level "
            "one: roll, pitch, after 2 s");
        for (auto const& x : {expected_reading{0.0, 6.0, 0.0, 0.00027},
                              expected_reading{90.0, 4.71, 4.71, 0.0023},
                              expected_reading{180.0, 0.0, 9.42, 4.67}}) {
            CAPTURE(x.psi);
            mvec3dp_e const M =
                rgpr(get_motor(position),
                     rgpr(get_motor(l_z, x.psi * deg), get_motor(l_x, roll)));
            CHECK(std::abs(turn_about(M, e3_3dp) - x.psi * deg) < 1.0e-14);

            bivec3dp const a = off_pose(M), b = off_level(M);
            CHECK(std::abs(a.vx / deg - x.roll) < 0.01);
            CHECK(std::abs(a.vy / deg - x.pitch) < 0.01);
            CHECK(std::abs(b.vx - roll) < 1.0e-14);
            CHECK(std::abs(b.vy) < 1.0e-14);
            bivec3dp const c = off_vertical(M);
            CHECK(std::abs(c.vx - roll) < 1.0e-14);
            CHECK(std::abs(c.vy) < 1.0e-14);
            CHECK(std::abs(fly(M, off_vertical).final_tilt / 0.00027 - 1.0) < 0.02);

            levelling_run const fa = fly(M, off_pose), fb = fly(M, off_level);
            CHECK(std::abs(fa.final_tilt / x.tilt_left - 1.0) < 0.02);
            CHECK(std::abs(fb.final_tilt / 0.00027 - 1.0) < 0.02);
            // the shortest representative is the same reading up to a half turn, so it is
            // no remedy at 180 deg
            CHECK(std::abs(fly(M, off_pose_shortest).final_tilt / x.tilt_left - 1.0) <
                  0.02);
            fmt::println("    {:4.0f} deg   {:5.2f} {:5.2f} {:9.5f} deg          {:5.2f} "
                         "{:5.2f} {:9.5f} deg",
                         x.psi, a.vx / deg, a.vy / deg, fa.final_tilt, b.vx / deg,
                         std::abs(b.vy / deg), fb.final_tilt);
        }

        // past 180 deg rlog reads the far sheet and the correction tips the quadcopter
        // over; rlog_shortest reads 270 deg as -90 deg and levels as slowly as at 90
        for (auto const& [psi, peak] :
             {std::pair{270.0, 90.6}, std::pair{350.0, 170.1}}) {
            CAPTURE(psi);
            mvec3dp_e const M = rgpr(get_motor(l_z, psi * deg), get_motor(l_x, roll));
            CHECK(std::abs(fly(M, off_pose).peak_tilt - peak) < 0.5);
            CHECK(std::abs(fly(M, off_level).final_tilt / 0.00027 - 1.0) < 0.02);
            if (psi == 270.0)
                CHECK(std::abs(fly(M, off_pose_shortest).final_tilt / 0.0023 - 1.0) <
                      0.02);
            fmt::println("    {:4.0f} deg   off the pose it tips over, to {:.1f} deg",
                         psi, fly(M, off_pose).peak_tilt);
        }
        fmt::println("");
    }

    TEST_CASE(
        "pga3dp: reading a motion off a motor - motion_error_body: a levelling servo")
    {
        fmt::println("pga3dp: motion_error_body -- a levelling servo in the body frame");
        value_t const deg = pi / 180.0;
        auto absolute = [](mvec3dp_e const&, mvec3dp_e const& M) {
            return bivec3dp(2.0 * rlog(M));
        };
        auto relative = [](mvec3dp_e const& Y, mvec3dp_e const& M) {
            return motion_error_body(Y, M);
        };
        levelling_run const g0 = run_levelling(0.0, relative, false);
        CHECK(g0.final_tilt < 1.0e-5); // exp(-10) of the start
        fmt::println("    heading    failing (absolute rlog)      working "
                     "(motion_error_body)");
        fmt::println("               final tilt   peak tilt       final tilt");
        for (value_t const psi : {0.0, 90.0, 180.0, 270.0, 350.0}) {
            CAPTURE(psi);
            // FAILING: the horizontal part of 2 rlog(M) points at psi / 2 from the body's
            // own axes and is (psi / 2) / sin(psi / 2) too long, so the correction is
            // turned by psi / 2: it still levels at 90 deg (slower), only circles at 180,
            // and past 180 it TIPS the body over before it comes round
            levelling_run const f = run_levelling(psi * deg, absolute, false);
            // WORKING: the error of M from the heading frame Y, in Y's -- the body's --
            // axes, rrev(Y) (x) M; the same exp(-k t) at every heading
            levelling_run const g = run_levelling(psi * deg, relative, false);
            CHECK(std::abs(g.final_tilt - g0.final_tilt) < 1.0e-9 * g0.final_tilt);
            CHECK(g.peak_tilt < 0.1119);
            if (psi == 0.0) CHECK(std::abs(f.final_tilt - g.final_tilt) < 1.0e-15);
            if (psi == 180.0) CHECK(f.final_tilt > 0.05); // no levelling
            if (psi >= 270.0) CHECK(f.peak_tilt > 1.5);   // over 86 deg: tipped over
            fmt::println("    {:5.0f} deg  {:10.3e}  {:10.3f}        {:10.3e}", psi,
                         f.final_tilt, f.peak_tilt, g.final_tilt);
        }

        // and a full POSE servo, translation included: Omega_b = -k B_b, M <- M (x)
        // rexp(1/2 dt Omega_b), the form a body-Jacobian controller takes. Started 150
        // deg and 0.55 m off, at references heading 0 .. 359 deg
        bivec3dp const z_axis = unitize(join(O_3dp, vec3dp{0.0, 0.0, 1.0, 1.0}));
        value_t const k = 5.0, dt = 0.01;
        mvec3dp_e const offset =
            rgpr(get_motor(vec3dp{0.5, -0.2, 0.1, 0.0}),
                 rgpr(get_motor(z_axis, -150.0 * deg),
                      rexp(0.5 * bivec3dp{0.3, 0.0, 0.0, 0.0, 0.0, 0.0})));
        value_t worst = 0.0;
        for (value_t const h : {0.0, 90.0, 270.0, 359.0}) {
            mvec3dp_e const M0 =
                rgpr(get_motor(vec3dp{2.0, 1.0, 0.0, 0.0}), get_motor(z_axis, h * deg));
            mvec3dp_e M = rgpr(M0, offset);
            for (int i = 0; i < 1000; ++i)
                M = rgpr(M, rexp(0.5 * dt * (-k) * motion_error_body(M0, M)));
            bivec3dp const e = motion_error_body(M0, M);
            worst =
                std::max(worst, std::sqrt(value_t(bulk_nrm_sq(e) + weight_nrm_sq(e))));
        }
        CHECK(worst < 1.0e-12);
        fmt::println("    a pose servo from 150 deg and 0.55 m off, 10 s at k = 5, "
                     "M_0 at headings 0 .. 359 deg: error left {:.1e}",
                     worst);
        fmt::println("");
    }

    TEST_CASE(
        "pga3dp: reading a motion off a motor - motion_error_world: the servo in the "
        "world frame")
    {
        fmt::println(
            "pga3dp: motion_error_world -- the levelling servo in the world frame");
        value_t const deg = pi / 180.0;
        auto absolute = [](mvec3dp_e const&, mvec3dp_e const& M) {
            return bivec3dp(2.0 * rlog(M));
        };
        auto body_error = [](mvec3dp_e const& Y, mvec3dp_e const& M) {
            return motion_error_body(Y, M);
        };
        auto world_error = [](mvec3dp_e const& Y, mvec3dp_e const& M) {
            return motion_error_world(Y, M);
        };
        levelling_run const g0 = run_levelling(0.0, world_error, true);
        CHECK(g0.final_tilt < 1.0e-5);
        fmt::println("    heading    failing (absolute rlog)   failing (body error)    "
                     "working (motion_error_world)");
        fmt::println("               peak tilt                 final / peak tilt       "
                     "final tilt");
        for (value_t const psi : {0.0, 90.0, 180.0, 270.0, 350.0}) {
            CAPTURE(psi);
            // FAILING: the absolute logarithm, now applied on the world side. It lies
            // halfway between body and world frame, so it fails here exactly as it does
            // in body frame
            levelling_run const f = run_levelling(psi * deg, absolute, true);
            // FAILING: the right error in the wrong frame. motion_error_body's components
            // are along the BODY's axes; applied on the world side they turn by the whole
            // heading: neutral at 90 and 270 deg, tipping the body over at 180
            levelling_run const m = run_levelling(psi * deg, body_error, true);
            // WORKING: the error in world frame, M (x) rrev(Y), for the world-side update
            levelling_run const g = run_levelling(psi * deg, world_error, true);
            CHECK(std::abs(g.final_tilt - g0.final_tilt) < 1.0e-9 * g0.final_tilt);
            if (psi >= 270.0) CHECK(f.peak_tilt > 1.5);
            if (psi == 90.0 || psi == 270.0) CHECK(m.final_tilt > 0.05);
            if (psi == 180.0) CHECK(m.peak_tilt > 3.0);
            fmt::println("    {:5.0f} deg  {:10.3f}               {:9.3e} / {:6.3f}      "
                         "{:10.3e}",
                         psi, f.peak_tilt, m.final_tilt, m.peak_tilt, g.final_tilt);
        }

        // the two errors are one twist in two frames: B_w = M_0 B_b rrev(M_0)
        bivec3dp const L =
            unitize(join(vec3dp{1.0, 2.0, 0.5, 1.0}, vec3dp{1.3, 1.6, 1.4, 1.0}));
        mvec3dp_e const M0 = get_motor(L, 2.3, 0.4);
        mvec3dp_e const M = rgpr(M0, get_motor(vec3dp{0.2, -0.1, 0.3, 0.0}));
        CHECK(is_close(motion_error_world(M0, M), move3dp(motion_error_body(M0, M), M0)));

        // and the full POSE servo in world frame: Omega_w = -k B_w, M <- rexp(1/2 dt
        // Omega_w) (x) M, the form a space-Jacobian controller takes
        bivec3dp const z_axis = unitize(join(O_3dp, vec3dp{0.0, 0.0, 1.0, 1.0}));
        value_t const k = 5.0, dt = 0.01;
        mvec3dp_e const offset =
            rgpr(get_motor(vec3dp{0.5, -0.2, 0.1, 0.0}),
                 rgpr(get_motor(z_axis, -150.0 * deg),
                      rexp(0.5 * bivec3dp{0.3, 0.0, 0.0, 0.0, 0.0, 0.0})));
        value_t worst = 0.0;
        for (value_t const h : {0.0, 90.0, 270.0, 359.0}) {
            mvec3dp_e const Mr =
                rgpr(get_motor(vec3dp{2.0, 1.0, 0.0, 0.0}), get_motor(z_axis, h * deg));
            mvec3dp_e Mw = rgpr(Mr, offset);
            for (int i = 0; i < 1000; ++i)
                Mw = rgpr(rexp(0.5 * dt * (-k) * motion_error_world(Mr, Mw)), Mw);
            bivec3dp const e = motion_error_world(Mr, Mw);
            worst =
                std::max(worst, std::sqrt(value_t(bulk_nrm_sq(e) + weight_nrm_sq(e))));
        }
        CHECK(worst < 1.0e-12);
        fmt::println("    a pose servo in the world frame, same start: error left {:.1e}",
                     worst);
        fmt::println("");
    }

    // THE LEVELLING SERVO INSIDE A CONTROLLER: a small quadcopter flown by its rotors,
    // with mass, inertia and a limited thrust. Each rotor pushes along the quadcopter's
    // own z axis, so its force is a LINE through the rotor, and the four lines add up to
    // the wrench on the body: thrust, roll and pitch torque in one sum, no lever arm
    // written out. Neighbouring rotors turn opposite ways; their drag is a couple about
    // z.
    struct quadcopter {
        value_t mass = 1.0;  // kg, a flat box of 0.4 x 0.4 x 0.1 m
        value_t arm = 0.15;  // rotors at (+-arm, +-arm), m
        value_t drag = 0.02; // drag torque per thrust of a rotor, m
        value_t max_thrust =
            0.5 * 1.0 * 9.81; // of one rotor, N: twice what hovering takes
        value_t kp = 25.0, kd = 7.0, kd_z = 3.0; // of tilt, its rate and the turning rate

        body3dp body() const { return make_cuboid_body(mass, 0.4, 0.4, 0.1); }
        value_t J_xy() const { return mass * (0.4 * 0.4 + 0.1 * 0.1) / 12.0; }
        value_t J_z() const { return mass * (0.4 * 0.4 + 0.4 * 0.4) / 12.0; }

        // the torques about its own axes, handed out to the rotors: the wrench of the
        // four forces, in the body frame
        bivec3dp rotor_wrench(value_t thrust, vec3d const& torque) const
        {
            bivec3dp F{};
            for (value_t const x : {arm, -arm}) {
                for (value_t const y : {arm, -arm}) {
                    value_t const turns = x * y > 0.0 ? 1.0 : -1.0;
                    value_t const f = thrust / 4.0 +
                                      (torque.x * y - torque.y * x) / (4.0 * arm * arm) +
                                      turns * torque.z / (4.0 * drag);
                    value_t const f_z = std::clamp(f, value_t(0.0), max_thrust);
                    F += wdg(vec3dp{x, y, 0.0, 1.0}, f_z * e3_3dp);
                    F += couple(turns * drag * f_z * e12_3d);
                }
            }
            return F;
        }
    };

    struct flight {
        value_t tilt_2s; // after 2 s, deg
        value_t tilt_4s;
        value_t peak;
        value_t heading; // at the end, deg
    };

    // flown for 4 s from a roll of 6 deg under the heading psi, the pilot asking for the
    // turning rate `turn`. `read_tilt(M)` is the part under test: a bivector whose weight
    // holds the roll and the pitch the controller believes in
    template <typename ReadTilt>
    flight fly_quadcopter(value_t psi, value_t turn, ReadTilt read_tilt)
    {
        quadcopter const q;
        value_t const deg = pi / 180.0, g = 9.81, dt = 1.0e-3;
        bivec3dp const l_x = wdg(O_3dp, e1_3dp), l_z = wdg(O_3dp, e3_3dp);
        bivec3dp const start =
            2.0 * rlog(rgpr(get_motor(l_z, psi * deg), get_motor(l_x, 6.0 * deg)));

        dynamic_system3dp sys;
        sys.set_gravity(-g * e3_3dp);
        sys.add_frame(static_frame3dp("W"));
        sys.add_body(static_frame3dp("Q", vec3dp{0.0, 0.0, 5.0, 1.0},
                                     vec3dp{start.vx, start.vy, start.vz, 0.0}),
                     q.body());
        size_t const Q = 1;

        // THE CONTROL LAW, at every moment from the pose and the turning rates alone
        sys.set_applied_wrench(Q, [=](dynamic_system3dp const& s, value_t) {
            mvec3dp_e const M = s.get_pos_trafo(Q, 0);
            bivec3dp const tilt = read_tilt(M); // roll, pitch
            twist3dp const rate =
                move3dp(s.twist_world(Q), rrev(M)); // about its own axes
            vec3d const torque{q.J_xy() * (-q.kp * tilt.vx - q.kd * rate.vx),
                               q.J_xy() * (-q.kp * tilt.vy - q.kd * rate.vy),
                               q.J_z() * q.kd_z * (turn * deg - rate.vz)};
            return move3dp(q.rotor_wrench(q.mass * g, torque), M);
        });

        flight r{};
        for (int i = 1; i <= 4000; ++i) {
            sys.step(dt);
            value_t const tilt = body_tilt_of(sys.get_pos_trafo(Q, 0)) / deg;
            r.peak = std::max(r.peak, tilt);
            if (i == 2000) r.tilt_2s = tilt;
            r.tilt_4s = tilt;
        }
        r.heading = turn_about(sys.get_pos_trafo(Q, 0), e3_3dp) / deg;
        return r;
    }

    TEST_CASE("pga3dp: reading a motion off a motor - a drone follows a commanded loop")
    {
        // Not a level to return to but a commanded pose that turns over: a full loop in 2
        // s under a heading. The error is read against the pose commanded at the same
        // moment, and the correction is added to the commanded turning rate. It falls as
        // exp(-k t) in every attitude; the difference of the two absolute logarithms does
        // not.
        value_t const deg = pi / 180.0, k = 5.0, dt = 1.0e-3, rate = pi;
        bivec3dp const l_x = wdg(O_3dp, e1_3dp), l_y = wdg(O_3dp, e2_3dp),
                       l_z = wdg(O_3dp, e3_3dp);
        auto relative = [](mvec3dp_e const& M_0, mvec3dp_e const& M) {
            return motion_error_body(M_0, M);
        };
        auto difference = [](mvec3dp_e const& M_0, mvec3dp_e const& M) {
            return bivec3dp(2.0 * rlog(M) - 2.0 * rlog(M_0));
        };
        for (value_t const psi : {0.0, 130.0}) {
            CAPTURE(psi);
            auto commanded = [&](value_t t) {
                return mvec3dp_e(
                    rgpr(get_motor(l_z, psi * deg), get_motor(l_y, rate * t)));
            };
            // the largest ratio of the error to start * exp(-k t) along the loop
            auto fly = [&](auto read) {
                mvec3dp_e M = rgpr(commanded(0.0), get_motor(l_x, 6.0 * deg));
                value_t worst = 0.0;
                for (int i = 0; i < 2000; ++i) {
                    bivec3dp const e = read(commanded(i * dt), M);
                    M = rgpr(M, rexp(0.5 * dt * (rate * l_y - k * e)));
                    value_t const t = (i + 1) * dt;
                    bivec3dp const off = motion_error_body(commanded(t), M);
                    value_t const left = std::hypot(off.vx, off.vy, off.vz);
                    worst = std::max(worst, left / (6.0 * deg * std::exp(-k * t)));
                }
                return worst;
            };
            value_t const good = fly(relative), bad = fly(difference);
            CAPTURE(good);
            CAPTURE(bad);
            CHECK(std::abs(good - 1.0) < 1.0e-3); // measured 1.3e-5, the step size's
            CHECK(bad > 100.0);
        }
    }

    TEST_CASE("pga3dp: the vertical in accelerated flight, from a slow filter")
    {
        // A quadcopter flies back and forth, pitched by up to 30 deg every 4 s, so its
        // accelerometer reads along its own z axis throughout. The gyroscope turns the
        // estimated vertical along, and the filter pulls it toward that reading. Slowly,
        // the quadcopter's own acceleration averages out; quickly, the estimate follows
        // the maneuver; in the reading alone it is off by the whole pitch.
        value_t const deg = pi / 180.0, dt = 2.0e-3;
        bivec3dp const l_y = wdg(O_3dp, e2_3dp);
        auto pose = [&](value_t t) {
            return mvec3dp_e(get_motor(l_y, 30.0 * deg * std::sin(2.0 * pi * t / 4.0)));
        };
        // the largest error over the second minute, in deg
        auto worst_error = [&](value_t time_constant) {
            vec3dp u = e3_3dp;
            value_t worst = 0.0;
            for (int i = 0; i < 60000; ++i) {
                mvec3dp_e const M = pose((i + 1) * dt);
                u = move3dp(u, rrev(rgpr(rrev(pose(i * dt)), M))); // the gyroscope
                u = vec3dp(u + (dt / time_constant) * (e3_3dp - u));
                vec3dp const up = move3dp(e3_3dp, rrev(M));
                value_t const off = std::atan2(std::hypot(u.y * up.z - u.z * up.y,
                                                          u.z * up.x - u.x * up.z,
                                                          u.x * up.y - u.y * up.x),
                                               u.x * up.x + u.y * up.y + u.z * up.z);
                if (i >= 30000) worst = std::max(worst, off / deg);
            }
            return worst;
        };
        value_t const slow = worst_error(10.0), fast = worst_error(2.0);
        CAPTURE(slow);
        CAPTURE(fast);
        CHECK(slow < 2.5);
        CHECK(fast > 8.0);
        CHECK(std::abs(worst_error(dt) - 30.0) < 0.1); // the reading alone
    }

    TEST_CASE(
        "pga3dp: a quadcopter's accelerometer does not show its tilt in free flight")
    {
        // It measures the acceleration without gravity. Under the thrust alone, which
        // acts along the quadcopter's own z axis, that is thrust / mass along this axis
        // at every tilt and heading; held still at the same tilt it reads gravity, and so
        // the tilt.
        quadcopter const q;
        value_t const deg = pi / 180.0, g = 9.81, thrust = 0.8 * q.mass * g;
        bivec3dp const l_x = wdg(O_3dp, e1_3dp), l_z = wdg(O_3dp, e3_3dp);
        for (value_t const tilt : {0.0, 6.0, 40.0}) {
            for (value_t const psi : {0.0, 130.0}) {
                CAPTURE(tilt);
                CAPTURE(psi);
                bivec3dp const start = 2.0 * rlog(rgpr(get_motor(l_z, psi * deg),
                                                       get_motor(l_x, tilt * deg)));
                dynamic_system3dp sys;
                sys.set_gravity(-g * e3_3dp);
                sys.add_frame(static_frame3dp("W"));
                sys.add_body(static_frame3dp("Q", vec3dp{0.0, 0.0, 5.0, 1.0},
                                             vec3dp{start.vx, start.vy, start.vz, 0.0}),
                             q.body());
                size_t const Q = 1;
                sys.set_applied_wrench(Q, [=](dynamic_system3dp const& s, value_t) {
                    return move3dp(q.rotor_wrench(thrust, vec3d{}),
                                   s.get_pos_trafo(Q, 0));
                });
                sys.step(1.0e-3);
                sys.sync_accelerations(); // point_acceleration() reads them
                mvec3dp_e const M = sys.get_pos_trafo(Q, 0);
                vec3dp const a = sys.point_acceleration(move3dp(O_3dp, M), Q);
                auto measured = [&](vec3dp const& acceleration) {
                    return move3dp(vec3dp(acceleration + g * e3_3dp), rrev(M));
                };
                vec3dp const in_flight = measured(a), at_rest = measured(vec3dp{});
                CHECK(std::abs(in_flight.x) < 1.0e-12);
                CHECK(std::abs(in_flight.y) < 1.0e-12);
                CHECK(std::abs(in_flight.z - thrust / q.mass) < 1.0e-12);
                CHECK(std::abs(std::atan2(at_rest.y, at_rest.z) - tilt * deg) < 1.0e-12);
            }
        }
    }

    TEST_CASE("pga3dp: a quadcopter levels itself at every heading, flown by its rotors")
    {
        fmt::println("pga3dp: a quadcopter's controller, rolled by 6 deg at the start");
        bivec3dp const l_z = wdg(O_3dp, e3_3dp);
        auto off_pose = [](mvec3dp_e const& M) { return bivec3dp(2.0 * rlog(M)); };
        auto off_pose_shortest = [](mvec3dp_e const& M) {
            return bivec3dp(2.0 * rlog_shortest(M));
        };
        auto off_level = [l_z](mvec3dp_e const& M) {
            return motion_error_body(get_motor(l_z, turn_about(M, e3_3dp)), M);
        };

        // the four force lines add up to the thrust and the torques that were asked for,
        // as long as no rotor is at its limit
        quadcopter const q;
        bivec3dp const F = q.rotor_wrench(q.mass * 9.81, vec3d{0.2, -0.1, 0.03});
        CHECK(is_close(F, bivec3dp{0.0, 0.0, q.mass * 9.81, 0.2, -0.1, 0.03}));

        fmt::println(
            "    heading   off the level one: 2 s, peak    off the pose: 2 s, peak"
            "   shortest: 2 s, peak");
        flight const at_0 = fly_quadcopter(0.0, 0.0, off_level);
        CHECK(at_0.tilt_2s < 0.01);
        CHECK(at_0.tilt_4s < 1.0e-4);
        for (value_t const psi : {0.0, 90.0, 180.0, 270.0}) {
            CAPTURE(psi);
            flight const good = fly_quadcopter(psi, 0.0, off_level);
            flight const bad = fly_quadcopter(psi, 0.0, off_pose);
            flight const shortest = fly_quadcopter(psi, 0.0, off_pose_shortest);

            // the same flight at every heading, never tilted more than at the start
            CHECK(std::abs(good.tilt_2s - at_0.tilt_2s) < 1.0e-6);
            CHECK(good.peak < 6.0 + 1.0e-6);

            // read off the pose it levels at 0 deg, and later than it should at 90. At
            // 180 the torque acts across the tilt, and a body with inertia then answers
            // by swinging up: the tilt grows from 6 to 50 deg. At 270 rlog tips it over
            if (psi == 0.0) CHECK(std::abs(bad.tilt_2s - good.tilt_2s) < 1.0e-6);
            if (psi == 90.0) CHECK(bad.tilt_2s > 50.0 * good.tilt_2s);
            if (psi == 180.0) {
                CHECK(std::abs(bad.peak - 50.3) < 0.5);
                CHECK(std::abs(shortest.peak - 50.3) < 0.5);
            }
            if (psi == 270.0) {
                CHECK(bad.peak > 90.0);
                CHECK(shortest.peak < 6.0 + 1.0e-6);
            }
            fmt::println("    {:4.0f} deg        {:7.4f} {:6.1f} deg           {:7.4f} "
                         "{:6.1f} deg    {:7.4f} {:6.1f} deg",
                         psi, good.tilt_2s, good.peak, bad.tilt_2s, bad.peak,
                         shortest.tilt_2s, shortest.peak);
        }

        // the pilot turns it by 90 deg/s from the heading 90 on, past 180, while it
        // levels
        flight const turning = fly_quadcopter(90.0, 90.0, off_level);
        flight const turning_bad = fly_quadcopter(90.0, 90.0, off_pose_shortest);
        CHECK(turning.tilt_2s < 0.05);
        CHECK(turning.peak < 6.0 + 1.0e-6);
        CHECK(turning_bad.tilt_2s > 5.0);
        CHECK(turning_bad.peak > 10.0);
        fmt::println(
            "    turned by 90 deg/s:  off the level one {:.4f} deg after 2 s, peak "
            "{:.1f}; off the pose (shortest) {:.4f} deg, peak {:.1f}; heading "
            "{:.1f} / {:.1f}",
            turning.tilt_2s, turning.peak, turning_bad.tilt_2s, turning_bad.peak,
            turning.heading, turning_bad.heading);
        fmt::println("");
    }

    TEST_CASE("pga3dp: reading a motion off a motor - rlog_continued: counting turns")
    {
        fmt::println("pga3dp: rlog_continued -- counting the turns of a turntable");

        // A turntable turning about a vertical axis off the origin, read every 90 deg for
        // 41 reads: 10.25 revolutions. The motor holds the pose, not the turns.
        value_t const deg = pi / 180.0;
        bivec3dp const table =
            unitize(join(vec3dp{0.3, 0.2, 0.0, 1.0}, vec3dp{0.3, 0.2, 1.0, 1.0}));
        bivec3dp L{};
        mvec3dp_e M{};
        value_t worst = 0.0;
        for (int i = 1; i <= 41; ++i) {
            M = get_motor(table, i * 90.0 * deg);
            // WORKING: rlog_continued() fed its own previous value: rlog(M) plus the
            // whole turns about M's own axis that bring it nearest the previous read
            L = rlog_continued(M, L);
            CHECK(is_same_motion(rexp(L), M));
            worst = std::max(worst, std::abs(2.0 * L.vz - i * 90.0 * deg));
        }
        // FAILING: rlog() alone reads the last motor: a quarter turn
        value_t const rev = 2.0 * L.vz / (2.0 * pi),
                      rev_plain = 2.0 * rlog(M).vz / (2.0 * pi);
        CHECK(std::abs(rev_plain - 0.25) < 1.0e-12);
        CHECK(std::abs(rev - 10.25) < 1.0e-12);
        CHECK(worst < 1.0e-12);
        fmt::println("    failing (rlog):           {:.4f} revolutions", rev_plain);
        fmt::println(
            "    working (rlog_continued): {:.4f} revolutions, every read within "
            "{:.1e} rad",
            rev, worst);
        fmt::println("");
    }

    TEST_CASE("pga3dp: a spring on a motor joint - conservative where it is provided")
    {
        fmt::println("pga3dp: a spring on a spherical or cylindrical joint");

        // set_joint_spring_damper on a motor joint: tau_k = -k theta_k - c rate_k with
        // theta the coordinates of 2 rlog(rrev(M_0) M) on the joint's screws, M_0 the
        // motor at registration. Gated by energy: with no gravity and no damping the
        // drift must fall at the integrator's order as the step halves (measured x32).
        auto make = [](int type) {
            dynamic_system3dp s;
            s.set_gravity(vec3dp{});
            s.add_frame(static_frame3dp("W"));
            auto const b = make_cuboid_body(2.0, 0.5, 0.2, 0.1);
            vec3dp const piv{-0.25, 0.0, 0.0, 1.0}, ax{0.0, 0.6, 0.8, 0.0};
            static_frame3dp const f("b", vec3dp{0.3, 0.1, 0.0, 1.0});
            if (type == 0) s.add_spherical_body(f, b, piv, 0);
            if (type == 1) s.add_cylindrical_body(f, b, piv, ax, 0);
            if (type == 2) s.add_planar_body(f, b, piv, ax, 0);
            if (type == 3) s.add_body(f, b, kin_state3dp{}, 0);
            return s;
        };
        // law = true: the spring written as a torque LAW reading s.joint_motor(), the
        // form a user writes -- it sees the stage's configuration only since
        // joint_motor() returns it inside a step (2026-10-27; it was frozen at the step's
        // start)
        auto drift = [&](int type, value_t dt, bool law) {
            auto s = make(type);
            size_t const b = s.index_of("b");
            if (law) {
                mvec3dp_e const M0 = s.joint_motor(b);
                s.set_joint_torque(b, [b, M0](dynamic_system3dp const& q, value_t) {
                    vec3d const th =
                        2.0 * to_vec3d(rlog(rgpr(rrev(M0), q.joint_motor(b))));
                    return std::vector<value_t>{-20.0 * th.x, -20.0 * th.y, -20.0 * th.z};
                });
            }
            else s.set_joint_spring_damper(b, 20.0, 0.0);
            std::vector<value_t> r{1.3, -0.7, 0.9};
            r.resize(s.joint_props(b).screws.size());
            s.set_joint_rates(b, r);
            value_t const E0 = law ? s.kinetic_energy() : s.total_energy();
            value_t worst = 0.0;
            for (int i = 0; i < int(2.0 / dt + 0.5); ++i) {
                s.step(dt);
                value_t const E = law ? s.kinetic_energy() : s.total_energy();
                if (!law) worst = std::max(worst, std::abs(E - E0) / E0);
            }
            if (law) { // the law's potential is not counted: compare with the spring
                auto t = make(type);
                t.set_joint_spring_damper(t.index_of("b"), 20.0, 0.0);
                t.set_joint_rates(t.index_of("b"), r);
                for (int i = 0; i < int(2.0 / dt + 0.5); ++i)
                    t.step(dt);
                worst = std::abs(s.kinetic_energy() - t.kinetic_energy()) / E0;
            }
            return worst;
        };
        for (int type : {0, 1}) {
            value_t const d1 = drift(type, 2.0e-3, false),
                          d2 = drift(type, 1.0e-3, false);
            CAPTURE(type);
            CHECK(d2 < 1.0e-7);
            CHECK(d1 / d2 > 16.0); // the integrator's order, not a structural drift
            fmt::println(
                "    {}: energy drift over 2 s {:.2e} at dt 2 ms, {:.2e} at 1 ms",
                type == 0 ? "spherical  " : "cylindrical", d1, d2);
        }
        // the same spring as a law reading joint_motor(): the same physics, so it follows
        // the stored spring to round-off (both read joint_motor(); the energy check above
        // is the one that sees a motor frozen at the step's start -- 7.4 at dt 2 ms then)
        value_t const l1 = drift(0, 2.0e-3, true), l2 = drift(0, 1.0e-3, true);
        CHECK(l1 < 1.0e-12);
        CHECK(l2 < 1.0e-12);
        fmt::println(
            "    a law reading joint_motor(): {:.1e} / {:.1e} from the stored spring", l1,
            l2);

        // refused where it would not be conservative, and a rest other than the motor
        for (int type : {2, 3}) {
            auto s = make(type);
            size_t const b = s.index_of("b");
            CHECK_THROWS_AS(s.set_joint_spring_damper(b, 20.0, 0.0), std::runtime_error);
            CHECK_NOTHROW(s.set_joint_spring_damper(b, 0.0, 0.0)); // taking it down
        }
        auto s = make(0);
        size_t const b = s.index_of("b");
        CHECK_THROWS_AS(s.set_joint_spring_damper(b, 20.0, 1.0, 0.3), std::runtime_error);
        // ... and a passive ball joint carries one: it is physics, not an actuator
        joint_drive3dp passive{};
        passive.actuated = false;
        s.set_joint_drive(b, passive);
        CHECK_NOTHROW(s.set_joint_spring_damper(b, 20.0, 1.0));
        fmt::println("");
    }

    TEST_CASE("pga3dp: a spring on a motor joint - wound past a full turn")
    {
        fmt::println("pga3dp: a motor-joint spring wound past a full turn");

        // A body on a joint about the vertical through its centre, a spring k on the
        // joint, and a start rate that winds it 1.5 turns before it turns back:
        // 1/2 I w0^2 = 1/2 k (3 pi)^2. The winding is integrated from the joint rate as
        // the reference; run for half a period, when a torsion spring has brought the
        // body back to its rest.
        value_t const k = 0.5, dt = 1.0e-3;
        auto make = [](bool cylindrical) {
            dynamic_system3dp s;
            s.set_gravity(vec3dp{});
            s.add_frame(static_frame3dp("W"));
            static_frame3dp const f("b", O_3dp);
            auto const b = make_cuboid_body(2.0, 0.5, 0.2, 0.1);
            if (cylindrical) s.add_cylindrical_body(f, b, O_3dp, e3_3dp, 0);
            else s.add_spherical_body(f, b, O_3dp, 0);
            return s;
        };
        struct wound {
            value_t peak;  // largest winding reached [turns]
            value_t last;  // winding after half a period [turns]
            value_t drift; // relative energy drift (stored spring only)
        };
        // `old_law`: the spring read off the motor alone, 2 rlog(rrev(M_0) M), as a
        // torque law on a joint without a stored spring -- the cylindrical spring until
        // 2026-10-28
        auto run = [&](bool cylindrical, bool old_law) {
            auto s = make(cylindrical);
            size_t const b = s.index_of("b");
            size_t const r = cylindrical ? 0 : 2; // the screw of the rotation about z
            size_t const nscr = s.joint_props(b).screws.size();
            std::vector<value_t> rates(nscr, 0.0);
            rates[r] = 1.0;
            s.set_joint_rates(b, rates);
            value_t const I = 2.0 * s.kinetic_energy();
            rates[r] = 3.0 * pi * std::sqrt(k / I);
            s.set_joint_rates(b, rates);
            if (old_law) {
                mvec3dp_e const M0 = s.joint_motor(b);
                twist3dp const S = s.joint_props(b).screws[r];
                s.set_joint_torque(b, [=](dynamic_system3dp const& q, value_t) {
                    twist3dp const B = 2.0 * rlog(rgpr(rrev(M0), q.joint_motor(b)));
                    std::vector<value_t> tau(nscr, 0.0);
                    tau[r] = -k * B.vz / S.vz;
                    return tau;
                });
            }
            else s.set_joint_spring_damper(b, k, 0.0);
            value_t const E0 = s.total_energy();
            value_t const half_period = pi * std::sqrt(I / k);
            value_t w = 0.0, peak = 0.0, drift = 0.0;
            value_t rate_prev = s.joint_rates(b)[r];
            for (int i = 0; i < int(half_period / dt + 0.5); ++i) {
                s.step(dt);
                value_t const rate = s.joint_rates(b)[r];
                w += 0.5 * (rate_prev + rate) * dt;
                rate_prev = rate;
                peak = std::max(peak, w);
                if (!old_law)
                    drift = std::max(drift, std::abs(s.total_energy() - E0) / E0);
            }
            return wound{peak / (2.0 * pi), w / (2.0 * pi), drift};
        };

        // FAILING: read off the motor, the spring pulls back until one full turn and
        // pushes on after it -- its rest is at two turns as much as at none, so the body
        // winds through. The energy is conserved all the same: the energy gate cannot
        // see it
        wound const f = run(true, true);
        CHECK(f.peak > 2.0);
        CHECK(f.last > 2.0);
        fmt::println("    failing (rlog, cylindrical):     wound through {:.2f} turns, "
                     "still {:.2f} after half a period",
                     f.peak, f.last);

        // WORKING: the cylindrical spring continues its winding from the committed step:
        // it turns back at 1.5 turns and is home after half a period
        wound const g = run(true, false);
        CHECK(std::abs(g.peak - 1.5) < 1.0e-3);
        // home to the step's resolution: half a period is not a whole number of steps
        // (half a step at 30 rad/s is 0.0024 turns)
        CHECK(std::abs(g.last) < 5.0e-3);
        CHECK(g.drift < 1.0e-6);
        fmt::println("    working (continued, cylindrical): turns back at {:.4f} turns, "
                     "{:+.4f} after half a period, energy drift {:.1e}",
                     g.peak, g.last, g.drift);

        // THE SPHERICAL SPRING, as documented: its potential is a function of the motor,
        // maximal at a full turn about any axis. Wound about a fixed axis past it, the
        // joint unwinds towards two full turns -- conservative, but not a torsion spring
        wound const h = run(false, false);
        CHECK(h.peak > 2.0);
        CHECK(h.drift < 1.0e-2); // one step straddles the kink at the full turn
        fmt::println(
            "    spherical (a potential on the motor): wound through {:.2f} turns, "
            "energy drift {:.1e}",
            h.peak, h.drift);
        fmt::println("");
    }

    TEST_CASE("pga3dp: a passive joint takes no actuator torque")
    {
        fmt::println("pga3dp: a passive joint takes no actuator torque");

        // joint_drive3dp::actuated == false says the joint HAS no actuator. Until
        // 2026-10-27 the flag was carried and printed and nothing read it: a torque
        // registered on a passive joint drove it like any other. It is refused now,
        // whichever of the two is stated first.
        auto make = []() {
            dynamic_system3dp s;
            s.add_frame(static_frame3dp("W"));
            s.add_revolute_body(static_frame3dp("b", vec3dp{0.3, 0.0, 0.0, 1.0}),
                                make_cuboid_body(2.0, 0.6, 0.06, 0.06),
                                vec3dp{-0.3, 0.0, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 0.0},
                                0.4, 0.0, s.index_of("W"));
            s.add_body(static_frame3dp("f", vec3dp{1.0, 0.0, 0.0, 1.0}),
                       make_cuboid_body(1.0, 0.1, 0.1, 0.1), kin_state3dp{},
                       s.index_of("W"));
            return s;
        };
        joint_drive3dp passive{};
        passive.actuated = false;
        auto const torque = [](value_t) { return value_t(1.0); };
        auto const torques = [](value_t) { return std::vector<value_t>(6, 0.0); };

        auto s = make();
        size_t const b = s.index_of("b"), f = s.index_of("f");
        s.set_joint_drive(b, passive);
        s.set_joint_drive(f, passive);
        CHECK_THROWS_AS(s.set_joint_torque(b, torque), std::runtime_error);
        CHECK_THROWS_AS(s.set_joint_torque(f, torques), std::runtime_error);
        // the law forms too
        CHECK_THROWS_AS(s.set_joint_torque(b, [](dynamic_system3dp const&,
                                                 value_t) { return value_t(1.0); }),
                        std::runtime_error);
        CHECK_THROWS_AS(
            s.set_joint_torque(f, [](dynamic_system3dp const&,
                                     value_t) { return std::vector<value_t>(6, 0.0); }),
            std::runtime_error);
        // clearing is always allowed, and a passive joint keeps its passive physics
        CHECK_NOTHROW(s.set_joint_torque(b, std::function<value_t(value_t)>{}));
        CHECK_NOTHROW(s.set_joint_spring_damper(b, 10.0, 1.0, 0.0));

        // the other order: a joint carrying a torque cannot be made passive
        auto t = make();
        t.set_joint_torque(b, torque);
        t.set_joint_torque(f, torques);
        CHECK_THROWS_AS(t.set_joint_drive(b, passive), std::runtime_error);
        CHECK_THROWS_AS(t.set_joint_drive(f, passive), std::runtime_error);
        t.set_joint_torque(b, std::function<value_t(value_t)>{});
        CHECK_NOTHROW(t.set_joint_drive(b, passive));
        fmt::println("");
    }

    TEST_CASE("pga3dp: the restriction enforced - a stop, a clamp, and a refusal")
    {
        fmt::println("pga3dp: a joint held inside its range (RQ-J8)");

        // The restriction stops being a fact about the model and starts acting, in the
        // three places the plan names, cheapest and most exact first: the model refuses
        // to be BUILT outside its own range, set_joint CLAMPS into it, and the dynamics
        // carries a one-sided STOP at each end. Plus the one capability row that is not
        // a bound at all -- reflected inertia, which is a mass and lands on the mass
        // matrix's diagonal.
        //
        // Note what the first two buy together: a joint can leave its range ONLY by
        // being integrated past it, since neither posing it nor stating the range can
        // put it there.

        value_t const q0 = 0.4, half = 0.1; // a window 0.1 rad either side of the start
        value_t const dt = 1.0e-3;
        vec3dp const piv{-0.3, 0.0, 0.0, 1.0}, ey{0.0, 1.0, 0.0, 0.0};
        auto make = [&](value_t phi0) {
            dynamic_system3dp s;
            s.set_gravity(vec3dp{0.0, 0.0, -9.81, 0.0});
            s.add_frame(static_frame3dp("W"));
            s.add_revolute_body(static_frame3dp("b", vec3dp{0.3, 0.0, 0.0, 1.0}),
                                make_cuboid_body(2.0, 0.6, 0.06, 0.06), piv, ey, phi0,
                                0.0, s.index_of("W"));
            return s;
        };

        // -- THE STOP. The joint's own inertia IS the 1x1 mass matrix here, so the
        //    damper is sized on the link it actually stops rather than on a guess.
        auto sys = make(q0);
        size_t const b = sys.index_of("b");
        value_t const I_joint = sys.mass_matrix()[0];
        value_t const k_stop = 2000.0;
        value_t const c_stop = critical_damping(k_stop, I_joint);
        CHECK(I_joint > 0.0);
        CHECK(c_stop * dt / I_joint < 1.0); // explicit RK4 gives up near 2.8
        fmt::println("  joint inertia {:.4f}, k_stop {:.0f}, c_stop {:.2f}, "
                     "c dt / I = {:.3f}",
                     I_joint, k_stop, c_stop, c_stop * dt / I_joint);

        joint_range3dp stopped{q0 - half, q0 + half, k_stop, c_stop};
        sys.set_joint_range(b, stopped);
        value_t worst = 0.0;
        for (int i = 0; i < 2000; ++i) { // 2 s, long past any transient
            sys.step(dt);
            value_t const q = sys.joint_phi(b);
            worst = std::max(worst, std::max(q - stopped.hi, stopped.lo - q));
        }
        value_t const q_end = sys.joint_phi(b);
        // the transient on FIRST impact is the larger number -- the stop has to
        // absorb the arrival speed -- and the SETTLED penetration below is the exact
        // one, so this threshold only has to say "it does not pass its stop", against a
        // free excursion two orders of magnitude bigger
        CHECK(worst < 0.02);
        CHECK(q_end > stopped.lo - 0.02);
        CHECK(q_end < stopped.hi + 0.02);
        CHECK(std::abs(sys.joint_omega(b)) < 1.0e-3); // and it SETTLES against it
        fmt::println("  2 s against the stop: worst penetration {:.2e} rad, settles at "
                     "{:.6f} (range [{:.2f}, {:.2f}])",
                     worst, q_end, stopped.lo, stopped.hi);

        // ... and the case is not vacuous: with the range STATED but no stop to realize
        // it, the same swing leaves the window far behind
        auto loose = make(q0);
        loose.set_joint_range(loose.index_of("b"), joint_range3dp{q0 - half, q0 + half});
        for (int i = 0; i < 2000; ++i)
            loose.step(dt);
        value_t const q_loose = loose.joint_phi(loose.index_of("b"));
        CHECK(std::abs(q_loose - q0) > 3.0 * half);
        fmt::println("  the same swing with no stop: {:.4f}, {:.1f} windows out", q_loose,
                     std::abs(q_loose - q0) / half);

        // -- THE STOP'S STORED WORK IS ENERGY, not a loss. At the settled pose the
        //    penetration d holds the link's weight, and potential_energy() carries
        //    exactly 1/2 k_stop d^2 more than the same pose with no stop to store it.
        {
            value_t const d = std::max(q_end - stopped.hi, stopped.lo - q_end);
            auto bare = make(q_end); // the same configuration, no stop
            value_t const extra = sys.potential_energy() - bare.potential_energy();
            CHECK(d > 0.0); // it really is resting ON the stop
            CHECK(extra == doctest::Approx(0.5 * k_stop * d * d).epsilon(1e-9));

            // and the SETTLED penetration is not a tolerance but a STATICS: at rest the
            // stop carries exactly the gravity torque the same pose produces without
            // one, so k_stop * d equals the |RHS| of the unstopped system there
            auto const [Mb, RHSb] = bare.mass_bias();
            CHECK(k_stop * d == doctest::Approx(std::abs(RHSb[0])).epsilon(1.0e-6));
            fmt::println("  the stop stores {:.6f} J at a penetration of {:.2e} rad; "
                         "k d = {:.4f} carries the weight's {:.4f}",
                         extra, d, k_stop * d, std::abs(RHSb[0]));
        }

        // -- THE CLAMP. Posing a mechanism from outside the integrator lands ON the
        //    bound rather than past it, and is untouched at the neutral value.
        {
            auto s = make(q0);
            size_t const j = s.index_of("b");
            s.set_joint_range(j, joint_range3dp{0.0, 1.0});
            s.set_joint(j, 5.0);
            CHECK(s.joint_phi(j) == 1.0);
            s.set_joint(j, -5.0);
            CHECK(s.joint_phi(j) == 0.0);
            s.set_joint(j, 0.7);
            CHECK(s.joint_phi(j) == 0.7); // inside: untouched
            auto u = make(q0);
            u.set_joint(u.index_of("b"), 5.0);
            CHECK(u.joint_phi(u.index_of("b")) == 5.0); // unrestricted: no clamp at all
        }

        // -- THE REFUSALS, each a modelling error that would otherwise read as a stated
        //    restriction quietly doing nothing.
        {
            auto s = make(q0);
            size_t const j = s.index_of("b");
            CHECK_THROWS_AS(s.set_joint_range(j, joint_range3dp{1.0, -1.0}),
                            std::runtime_error); // lo > hi
            joint_range3dp neg{};
            neg.k_stop = -1.0;
            CHECK_THROWS_AS(s.set_joint_range(j, neg), std::runtime_error);
            // the joint stands at q0 and is handed a range that forbids it
            CHECK_THROWS_AS(s.set_joint_range(j, joint_range3dp{q0 + 0.1, q0 + 0.2}),
                            std::runtime_error);
            CHECK(s.joint_props(j).range == joint_range3dp{}); // nothing was written
            joint_drive3dp bad{};
            bad.tau_max = -1.0;
            CHECK_THROWS_AS(s.set_joint_drive(j, bad), std::runtime_error);
        }

        // a MOTOR joint has no scalar coordinate to bound: the NEUTRAL value is
        // harmless there (it says nothing), an interval is refused rather than skipped
        {
            dynamic_system3dp s;
            s.add_frame(static_frame3dp("W"));
            s.add_spherical_body(static_frame3dp("ball", vec3dp{0.0, 0.0, 0.5, 1.0}),
                                 make_cuboid_body(1.0, 0.2, 0.2, 0.2),
                                 vec3dp{0.0, 0.0, -0.5, 1.0}, s.index_of("W"));
            size_t const ball = s.index_of("ball");
            CHECK_FALSE(s.joint_props(ball).screws.empty()); // it IS a motor joint
            s.set_joint_range(ball, joint_range3dp{});       // says nothing: allowed
            CHECK_THROWS_AS(s.set_joint_range(ball, joint_range3dp{-1.0, 1.0}),
                            std::runtime_error);
            CHECK(is_unrestricted(joint_range3dp{}));
            CHECK_FALSE(is_unrestricted(joint_range3dp{-1.0, 1.0}));
            fmt::println("  a spherical joint refuses a scalar interval, and accepts "
                         "the neutral value");
        }


        // -- WHICH INERTIA the dampers above are sized on, pinned so the answer stays
        //    checkable: NOT a norm of the inertia MAP, but that map's quadratic form on
        //    the joint's own screw -- the joint-space mass matrix's diagonal, which is
        //    twice the kinetic energy at unit rate, and whose UNITS follow the
        //    coordinate rather than the body.
        {
            // a prismatic joint's coordinate is a DISTANCE: plain kg
            dynamic_system3dp p;
            p.add_frame(static_frame3dp("W"));
            p.add_prismatic_body(static_frame3dp("s", vec3dp{0.0, 0.0, 0.0, 1.0}),
                                 make_point_body3dp(7.0), vec3dp{1.0, 0.0, 0.0, 0.0}, 0.0,
                                 0.0, p.index_of("W"));
            CHECK(p.mass_matrix()[0] == doctest::Approx(7.0).epsilon(1e-12));

            // a revolute joint's is an ANGLE: kg m^2, and m d^2 for a point mass
            value_t const m = 3.0, dist = 0.4;
            dynamic_system3dp r;
            r.add_frame(static_frame3dp("W"));
            r.add_revolute_body(static_frame3dp("r", vec3dp{dist, 0.0, 0.0, 1.0}),
                                make_point_body3dp(m), vec3dp{-dist, 0.0, 0.0, 1.0},
                                vec3dp{0.0, 0.0, 1.0, 0.0}, 0.0, 0.0, r.index_of("W"));
            CHECK(r.mass_matrix()[0] == doctest::Approx(m * dist * dist).epsilon(1e-12));

            // and M[j][j] IS twice the kinetic energy at unit joint rate
            auto e = make(q0);
            value_t const Mjj = e.mass_matrix()[0];
            e.set_joint_rate(e.index_of("b"), 1.0);
            CHECK(2.0 * e.kinetic_energy() == doctest::Approx(Mjj).epsilon(1e-12));

            // ... while no norm of the 6x6 inertia MAP is that number. In space the
            // map's blocks are off-diagonal, so its trace is identically zero -- a
            // sharper way of saying what the planar twin says with m d^2: a map belongs
            // to the BODY, M[j][j] to the body seen THROUGH a joint
            auto const& Imap = e.body_props(e.index_of("b")).I;
            auto v = Imap.view();
            value_t tr = 0.0;
            for (size_t i = 0; i < 6; ++i)
                tr += v[i, i];
            CHECK(tr == doctest::Approx(0.0).epsilon(1e-12));
            CHECK(Mjj > 0.0);
            fmt::println("  the joint-space inertia: M[0][0] = {:.6f} = 2 KE at unit "
                         "rate; the inertia map's trace is {:.1f}",
                         Mjj, tr);
        }

        // -- REFLECTED INERTIA is a MASS, so it lands on the mass matrix's DIAGONAL and
        //    nowhere else (the idiom the established libraries share).
        {
            auto s = make(q0);
            s.add_revolute_body(static_frame3dp("c", vec3dp{0.6, 0.0, 0.0, 1.0}),
                                make_cuboid_body(1.0, 0.6, 0.05, 0.05), piv, ey, 0.3, 0.0,
                                s.index_of("b"));
            auto const M0 = s.mass_matrix();
            joint_drive3dp geared{};
            geared.armature = 0.05;
            s.set_joint_drive(s.index_of("b"), geared);
            auto const M1 = s.mass_matrix();
            REQUIRE(M0.size() == 4);
            CHECK(M1[0] - M0[0] == doctest::Approx(0.05).epsilon(1e-12)); // the diagonal
            CHECK(M1[1] == M0[1]);                                        // and nothing
            CHECK(M1[2] == M0[2]);                                        // else moves
            CHECK(M1[3] == M0[3]);
            fmt::println("  armature 0.05 on joint 0: M[0][0] {:.6f} -> {:.6f}, the "
                         "other three unchanged",
                         M0[0], M1[0]);
        }
        fmt::println("");
    }

} // TEST_SUITE("PGA3DP: dynamic_system3dp (M3)")

////////////////////////////////////////////////////////////////////////////////
// L2: the recursive assembly (composite rigid body algorithm for the mass matrix, the
// Newton-Euler backward pass for the bias) against the direct one
////////////////////////////////////////////////////////////////////////////////

// ONE tree carrying every joint family and every force element: a free root, a revolute
// arm with a prismatic slider and a spherical joint carrying a cylindrical one, a helical
// branch carrying a DRIVEN joint (a moving base) with a dof joint below it, a planar
// branch. Every dof rate seeded nonzero, so the velocity-product bias is exercised, not
// only gravity. still = true seeds no rate; scleronomic = true leaves out the driven
// joint (the rotor is then an ordinary dof joint) and the force elements, so nothing
// moves but the coordinates and nothing depends on the velocity but the inertia.
inline void l2_tree3dp(dynamic_system3dp& s, bool scleronomic = false, bool still = false)
{
    s.set_gravity(vec3dp{0.0, 0.0, -9.81, 0.0});
    s.add_frame(static_frame3dp("W"));
    auto bb = [](value_t m) { return make_cuboid_body(m, 0.2, 0.1, 0.3); };
    vec3dp const ex{1.0, 0.0, 0.0, 0.0}, ey{0.0, 1.0, 0.0, 0.0}, ez{0.0, 0.0, 1.0, 0.0};
    s.add_body(
        static_frame3dp("base", vec3dp{0.0, 0.0, 1.0, 1.0}, vec3dp{0.1, -0.2, 0.3, 0.0}),
        bb(5.0), kin_state3dp{}, s.index_of("W"));
    s.add_revolute_body(static_frame3dp("arm", vec3dp{0.3, 0.0, 0.0, 1.0}), bb(2.0),
                        vec3dp{-0.15, 0.0, 0.0, 1.0}, ey, 0.4, 0.0, s.index_of("base"));
    s.add_prismatic_body(static_frame3dp("slide", vec3dp{0.2, 0.0, 0.0, 1.0}), bb(1.0),
                         ex, 0.05, 0.0, s.index_of("arm"));
    s.add_spherical_body(static_frame3dp("ball", vec3dp{0.0, 0.3, 0.0, 1.0}), bb(1.5),
                         vec3dp{0.0, -0.1, 0.0, 1.0}, s.index_of("arm"));
    s.add_cylindrical_body(static_frame3dp("cyl", vec3dp{0.0, 0.0, -0.3, 1.0}), bb(0.8),
                           vec3dp{0.0, 0.0, 0.1, 1.0}, ez, s.index_of("ball"));
    s.add_helical_body(static_frame3dp("screw", vec3dp{-0.3, 0.0, 0.0, 1.0}), bb(1.2),
                       vec3dp{0.1, 0.0, 0.0, 1.0}, ex, 0.02, 0.2, 0.0,
                       s.index_of("base"));
    s.add_revolute_body(static_frame3dp("rotor", vec3dp{-0.2, 0.0, 0.0, 1.0}), bb(0.6),
                        O_3dp, ex, 0.0, 0.0, s.index_of("screw"));
    if (!scleronomic) s.set_driven_rate(s.index_of("rotor"), 7.0); // the moving base
    s.add_revolute_body(static_frame3dp("blade", vec3dp{0.0, 0.2, 0.0, 1.0}), bb(0.3),
                        vec3dp{0.0, -0.1, 0.0, 1.0}, ez, 0.3, 0.0, s.index_of("rotor"));
    s.add_planar_body(static_frame3dp("sled", vec3dp{0.0, -0.3, 0.0, 1.0}), bb(0.9),
                      vec3dp{0.0, 0.1, 0.0, 1.0}, ey, s.index_of("base"));
    // the force elements: a joint spring-damper, an applied wrench, a grounded spring
    if (!scleronomic) {
        s.set_joint_spring_damper(s.index_of("arm"), 30.0, 0.5, 0.1);
        s.set_applied_wrench(s.index_of("cyl"), [](value_t) {
            return wdg(vec3dp{0.1, 0.2, 0.3, 1.0}, vec3dp{1.0, -2.0, 0.5, 0.0});
        });
        s.add_grounded_spring(s.index_of("slide"), vec3dp{0.0, 0.0, 0.0, 1.0},
                              vec3dp{40.0, 20.0, 10.0, 0.0}, 0.3);
    }
    if (still) return;
    // every dof rate nonzero
    value_t r = 0.37;
    for (size_t f : s.dof_joints()) {
        auto const& js = s.joint_props(f);
        if (js.screws.empty()) s.set_joint_rate(f, r);
        else {
            std::vector<value_t> v(js.screws.size());
            for (auto& x : v)
                x = (r = std::fmod(r * 7.3 + 0.61, 3.0) - 1.5);
            s.set_joint_rates(f, v);
        }
        r = std::fmod(r * 5.1 + 0.29, 3.0) - 1.5;
    }
}

TEST_SUITE("PGA3DP: dynamic_system3dp (L2 -- the recursive assembly)")
{
    TEST_CASE("pga3dp: the recursive assembly equals the direct one")
    {
        fmt::println("pga3dp: mass_bias() against the direct mass_bias_direct()");
        dynamic_system3dp s;
        l2_tree3dp(s);
        auto const [M0, R0] = s.mass_bias_direct(); // the reference
        auto const [M1, R1] = s.mass_bias();        // the recursive assembly
        REQUIRE(M0.size() == M1.size());
        REQUIRE(R0.size() == R1.size());
        value_t dm = 0.0, sm = 0.0, dr = 0.0, sr = 0.0;
        for (size_t i = 0; i < M0.size(); ++i) {
            dm = std::max(dm, std::abs(M0[i] - M1[i]));
            sm = std::max(sm, std::abs(M0[i]));
        }
        for (size_t i = 0; i < R0.size(); ++i) {
            dr = std::max(dr, std::abs(R0[i] - R1[i]));
            sr = std::max(sr, std::abs(R0[i]));
        }
        CHECK(dm <= 1.0e-12 * std::max(value_t(1.0), sm));
        CHECK(dr <= 1.0e-12 * std::max(value_t(1.0), sr));
        fmt::println("  {} coordinates, every joint family, a moving base, three force "
                     "elements: |dM| {:.1e} of |M| {:.2f}, |dRHS| {:.1e} of |RHS| {:.2f}",
                     R0.size(), dm, sm, dr, sr);
        fmt::println("");
    }

    TEST_CASE("pga3dp: the articulated-body algorithm and inverse dynamics")
    {
        fmt::println("pga3dp: joint_accelerations() (ABA) and inverse_dynamics()");
        // the same tree, plus what only the joint-space terms carry: armature on a
        // revolute and on the spherical joint, and registered torques on both (the
        // spherical joint's per screw)
        dynamic_system3dp s;
        l2_tree3dp(s);
        joint_drive3dp dr{};
        dr.armature = 0.05;
        s.set_joint_drive(s.index_of("arm"), dr);
        dr.armature = 0.02;
        s.set_joint_drive(s.index_of("ball"), dr);
        s.set_joint_torque(s.index_of("arm"), [](value_t) { return value_t(1.3); });
        s.set_joint_torque(s.index_of("ball"),
                           [](value_t) { return std::vector<value_t>{0.2, -0.4, 0.1}; });
        auto const rc = s.dof_coords();
        size_t const n = rc.size();
        auto rel = [](std::vector<value_t> const& x, std::vector<value_t> const& y) {
            value_t d = 0.0, m = 0.0;
            for (size_t i = 0; i < x.size(); ++i) {
                d = std::max(d, std::abs(x[i] - y[i]));
                m = std::max(m, std::abs(y[i]));
            }
            return d / std::max(value_t(1.0), m);
        };

        // the registered torques per coordinate: 1.3 on the arm, (0.2, -0.4, 0.1) on the
        // ball, 0 elsewhere
        std::vector<value_t> tau_reg(n, 0.0);
        for (size_t c = 0; c < n; ++c) {
            if (rc[c].frame == s.index_of("arm")) tau_reg[c] = 1.3;
            if (rc[c].frame == s.index_of("ball"))
                tau_reg[c] = std::vector<value_t>{0.2, -0.4, 0.1}[rc[c].k];
        }

        // (1) ABA against the LU solve of the assembled M, M^-1 (RHS + tau) -- the solve
        // forward dynamics ran on until the switch, kept here as the reference
        auto const [M0, R0] = s.mass_bias();
        std::vector<value_t> rhs(n);
        for (size_t j = 0; j < n; ++j)
            rhs[j] = R0[j] + tau_reg[j];
        auto const qdd_lu = hd::ga::lu_solve(M0, rhs, n);
        auto const qdd_aba = s.joint_accelerations();
        REQUIRE(qdd_aba.size() == n);
        value_t const e1 = rel(qdd_aba, qdd_lu);
        CHECK(e1 < 1.0e-12);

        // (2) RNEA against M q-ddot - RHS for an arbitrary q-ddot (torques excluded)
        std::vector<value_t> qdd(n);
        value_t r = 0.71;
        for (auto& x : qdd)
            x = (r = std::fmod(r * 6.7 + 0.43, 4.0) - 2.0);
        auto const tau = s.inverse_dynamics(qdd);
        auto const [M, RHS] = s.mass_bias();
        std::vector<value_t> tau_ref(n);
        for (size_t j = 0; j < n; ++j) {
            tau_ref[j] = -RHS[j];
            for (size_t k = 0; k < n; ++k)
                tau_ref[j] += M[j * n + k] * qdd[k];
        }
        value_t const e2 = rel(tau, tau_ref);
        CHECK(e2 < 1.0e-12);

        // (3) the round trip: the forces that produce ABA's accelerations ARE the
        // registered torques -- 1.3 on the arm, (0.2, -0.4, 0.1) on the ball, 0 elsewhere
        auto const tau_rt = s.inverse_dynamics(qdd_aba);
        value_t const e3 = rel(tau_rt, tau_reg);
        CHECK(e3 < 1.0e-12);
        fmt::println("  {} coordinates: ABA vs LU {:.1e}, RNEA vs M qdd - RHS {:.1e}, "
                     "RNEA(ABA(tau)) vs tau {:.1e} (relative)",
                     n, e1, e2, e3);
        fmt::println("");
    }

    TEST_CASE("pga3dp: mass_matrix() -- the dof joints' bodies, by the composite walk")
    {
        fmt::println("pga3dp: mass_matrix() against its definition");
        // the full tree, a DRIVEN rotor included, plus armature on one joint; the
        // reference is the definition read through public API alone: the body Jacobian
        // of every dof joint's body paired through its inertia, sum_b J_b^T I_b J_b, plus
        // the armature on the diagonal -- the driven rotor's body is not in the sum
        dynamic_system3dp s;
        l2_tree3dp(s);
        joint_drive3dp dr{};
        dr.armature = 0.05;
        s.set_joint_drive(s.index_of("arm"), dr);
        auto const rc = s.dof_coords();
        size_t const n = rc.size();
        std::vector<value_t> ref(n * n, 0.0);
        for (size_t const fb : s.dof_joints()) {
            auto const J = s.jacobian_columns(fb, /*body_form=*/true);
            auto const& I = s.body_props(fb).I;
            for (size_t j = 0; j < n; ++j)
                for (size_t k = 0; k < n; ++k)
                    ref[j * n + k] += -value_t(rwdg(J[j], I(J[k])));
        }
        for (size_t j = 0; j < n; ++j)
            ref[j * n + j] += s.joint_props(rc[j].frame).drive.armature;
        auto const M = s.mass_matrix();
        auto const Mb = s.mass_bias().first; // the driven rotor's body included
        value_t d = 0.0, sc = 0.0, db = 0.0;
        for (size_t i = 0; i < n * n; ++i) {
            d = std::max(d, std::abs(M[i] - ref[i]));
            sc = std::max(sc, std::abs(ref[i]));
            db = std::max(db, std::abs(M[i] - Mb[i]));
        }
        CHECK(d <= 1.0e-12 * std::max(value_t(1.0), sc));
        CHECK(db > 1.0e-3); // the rotor's body is the difference to mass_bias()'s M
        fmt::println("  {} coordinates: |M - definition| {:.1e} of {:.2f}; differs "
                     "from mass_bias()'s M by {:.3f} (the driven rotor's body)",
                     n, d, sc, db);
        fmt::println("");
    }

    TEST_CASE("pga3dp: the Coriolis matrix -- C qdot is the bias, Mdot - 2C is skew")
    {
        fmt::println("pga3dp: coriolis_matrix()");
        // the generalised rates in dof_coords() order
        auto rates = [](dynamic_system3dp& s) {
            std::vector<value_t> qd;
            for (auto const& c : s.dof_coords()) {
                auto const& js = s.joint_props(c.frame);
                qd.push_back(js.screws.empty() ? js.omega : js.rate[c.k]);
            }
            return qd;
        };

        // (1) C q-dot is the velocity-product part of the bias: RHS at rest minus RHS in
        // motion (gravity cancels), on the tree with nothing moving but the coordinates
        dynamic_system3dp s, s0;
        l2_tree3dp(s, /*scleronomic=*/true);
        l2_tree3dp(s0, /*scleronomic=*/true, /*still=*/true);
        auto const qd = rates(s);
        size_t const n = qd.size();
        auto const C = s.coriolis_matrix();
        auto const R = s.mass_bias().second, R0 = s0.mass_bias().second;
        value_t e1 = 0.0, b1 = 0.0;
        for (size_t j = 0; j < n; ++j) {
            value_t cq = 0.0;
            for (size_t k = 0; k < n; ++k)
                cq += C[j * n + k] * qd[k];
            e1 = std::max(e1, std::abs(cq - (R0[j] - R[j])));
            b1 = std::max(b1, std::abs(R0[j] - R[j]));
        }
        CHECK(e1 <= 1.0e-12 * std::max(value_t(1.0), b1));

        // (2) Mdot - 2C is skew on the FULL tree (a driven moving base, the force
        // elements): Mdot by central differences of M along the actual motion, a step of
        // +-eps each way, so the skew part must vanish as eps^2
        dynamic_system3dp f;
        l2_tree3dp(f);
        auto const Cf = f.coriolis_matrix();
        size_t const m = rates(f).size();
        auto skew = [&](value_t h) {
            dynamic_system3dp sp = f, sm = f;
            sp.step(h);
            sm.step(-h);
            auto const Mp = sp.mass_bias().first, Mm = sm.mass_bias().first;
            value_t e = 0.0, sc = 0.0;
            for (size_t j = 0; j < m; ++j)
                for (size_t k = 0; k < m; ++k) {
                    value_t const md = (Mp[j * m + k] - Mm[j * m + k]) / (2.0 * h);
                    value_t const mdt = (Mp[k * m + j] - Mm[k * m + j]) / (2.0 * h);
                    // (Mdot - 2C) + (Mdot - 2C)^T
                    e = std::max(
                        e, std::abs(md + mdt - 2.0 * (Cf[j * m + k] + Cf[k * m + j])));
                    sc = std::max(sc, std::abs(md));
                }
            return e / std::max(value_t(1.0), sc);
        };
        value_t const ea = skew(1.0e-3), eb = skew(0.5e-3);
        CHECK(ea < 1.0e-3); // the O(eps^2) truncation; the ratio below is the gate
        CHECK(ea / eb > 3.5);
        CHECK(ea / eb < 4.5);
        fmt::println("  {} coordinates: |C qdot - bias| {:.1e} of {:.2f}; with a moving "
                     "base, |(Mdot - 2C) + (Mdot - 2C)^T| {:.1e} at eps 1e-3, {:.1e} at "
                     "5e-4 (ratio {:.2f}, second order)",
                     n, e1, b1, ea, eb, ea / eb);
        fmt::println("");
    }

} // TEST_SUITE("PGA3DP: dynamic_system3dp (L2 -- the recursive assembly)")


/////////////////////////////////////////////////////////////////////////////////////////
// Small oscillations: linearize() and modal_analysis() -- the linearized equation of
// motion about a state, by central differences of the generalized-force residual, and
// its normal modes by generalized_sym_eigen
/////////////////////////////////////////////////////////////////////////////////////////

// every number the system's state is made of, in one flat list to be compared byte by
// byte: per frame its pose, relative twist and relative acceleration twist, per joint its
// coordinate, rate, motor and rates, and the clock
inline std::vector<value_t> state_bits3dp(dynamic_system3dp const& s)
{
    std::vector<value_t> out;
    auto put = [&out](auto const& x) {
        static_assert(sizeof(x) % sizeof(value_t) == 0);
        std::vector<value_t> buf(sizeof(x) / sizeof(value_t));
        std::memcpy(buf.data(), &x, sizeof(x));
        out.insert(out.end(), buf.begin(), buf.end());
    };
    for (size_t f = 0; f < s.size(); ++f) {
        put(s.frame(f).get_pose());
        put(s.relative_twist(f));
        put(s.relative_accel_twist(f));
        auto const& js = s.joint_props(f);
        put(js.phi);
        put(js.omega);
        put(js.M);
        out.insert(out.end(), js.rate.begin(), js.rate.end());
    }
    put(s.time());
    return out;
}

inline bool same_bits3dp(std::vector<value_t> const& a, std::vector<value_t> const& b)
{
    return a.size() == b.size() &&
           std::memcmp(a.data(), b.data(), a.size() * sizeof(value_t)) == 0;
}

// the largest entry of V^T M V - Id: the mode shapes' M-orthonormality
inline value_t modal_orthonormality3dp(std::vector<value_t> const& V,
                                       std::vector<value_t> const& M, size_t n)
{
    value_t worst = 0.0;
    for (size_t a = 0; a < n; ++a) {
        for (size_t b = 0; b < n; ++b) {
            value_t s = 0.0;
            for (size_t i = 0; i < n; ++i)
                for (size_t j = 0; j < n; ++j)
                    s += V[i * n + a] * M[i * n + j] * V[j * n + b];
            worst = std::max(worst, std::abs(s - value_t(a == b ? 1.0 : 0.0)));
        }
    }
    return worst;
}

// NFCM's double pendulum (exercise 6-4.1) with the bodies' own inertia: cubes of side
// 0.2 and masses m1 = 1, m2 = 0.5 about the e3 hinges, the first hinge at the world
// origin l1 = 1 above the first body's centre, the second at that centre, l2 = 0.7 above
// the second body's; gravity -9.81 e2
inline dynamic_system3dp nfcm_double_pendulum3dp(value_t q1, value_t q2)
{
    dynamic_system3dp s;
    s.add_frame(static_frame3dp("W"));
    vec3dp const ez{0.0, 0.0, 1.0, 0.0};
    s.add_revolute_body(static_frame3dp("b1", vec3dp{0.0, -1.0, 0.0, 1.0}),
                        make_cuboid_body(1.0, 0.2, 0.2, 0.2), vec3dp{0.0, 1.0, 0.0, 1.0},
                        ez, q1, 0.0, s.index_of("W"));
    s.add_revolute_body(static_frame3dp("b2", vec3dp{0.0, -0.7, 0.0, 1.0}),
                        make_cuboid_body(0.5, 0.2, 0.2, 0.2), vec3dp{0.0, 0.7, 0.0, 1.0},
                        ez, q2, 0.0, s.index_of("b1"));
    return s;
}

TEST_SUITE("PGA3DP: small oscillations -- linearize and modal_analysis")
{
    TEST_CASE("pga3dp: a spring-mass chain on prismatic joints -- the fixed-free chain, "
              "and Hestenes NFCM (6-3.17)-(6-3.40)'s lattice with fixed ends")
    {
        fmt::println("pga3dp: modal_analysis of a spring-mass chain");
        // N bodies of mass m in a row along e1, each on a prismatic joint relative to the
        // one before it with a joint spring k: the coordinates are the springs'
        // extensions, so M is full and K = k Id. Fixed at the world, free at the end,
        //
        //     omega_j = 2 sqrt(k / m) sin((2j - 1) pi / (2 (2N + 1))),    j = 1 .. N
        //
        // and with a grounded spring k along e1 on the last body both ends are fixed --
        // NFCM's lattice of N particles, (6-3.17)-(6-3.40),
        //
        //     omega_r = 2 sqrt(k / m) sin(r pi / (2 (N + 1))),            r = 1 .. N
        size_t const N = 5;
        value_t const m = 2.0;
        value_t const k = 50.0;
        dynamic_system3dp s;
        s.add_frame(static_frame3dp("W"));
        for (size_t j = 0; j < N; ++j) {
            s.add_prismatic_body(
                static_frame3dp("m" + std::to_string(j), vec3dp{1.0, 0.0, 0.0, 1.0}),
                make_cuboid_body(m, 0.1, 0.1, 0.1), vec3dp{1.0, 0.0, 0.0, 0.0});
            s.set_joint_spring_damper(s.size() - 1, k, 0.0);
        }
        auto const ff = modal_analysis(s);
        REQUIRE(ff.n == N);
        value_t e_ff = 0.0;
        for (size_t j = 1; j <= N; ++j) {
            value_t const sn =
                std::sin(value_t(2 * j - 1) * pi / value_t(2 * (2 * N + 1)));
            value_t const w2 = 4.0 * k / m * sn * sn;
            e_ff = std::max(e_ff, std::abs(ff.omega_sq[j - 1] - w2) / w2);
        }
        value_t const o_ff = modal_orthonormality3dp(ff.shapes, ff.M, N);
        s.add_grounded_spring(s.size() - 1, O_3dp, vec3dp{k, 0.0, 0.0, 0.0}, 0.0);
        auto const fx = modal_analysis(s);
        REQUIRE(fx.n == N);
        value_t e_fx = 0.0;
        for (size_t r = 1; r <= N; ++r) {
            value_t const sn = std::sin(value_t(r) * pi / value_t(2 * (N + 1)));
            value_t const w2 = 4.0 * k / m * sn * sn;
            e_fx = std::max(e_fx, std::abs(fx.omega_sq[r - 1] - w2) / w2);
        }
        value_t const o_fx = modal_orthonormality3dp(fx.shapes, fx.M, N);
        // measured: 1.6e-15 (2.0e-15 without fused multiply-add; the joint springs
        // difference exactly); 4.3e-11 with the grounded spring, whose force is
        // differenced at an anchor 5 m off the origin (the rounding, eps |f| / h); the
        // shapes M-orthonormal to 1.6e-15 (2.2e-15)
        CHECK(e_ff < 1.0e-13);
        CHECK(e_fx < 1.0e-9);
        CHECK(o_ff < 1.0e-13);
        CHECK(o_fx < 1.0e-13);
        CHECK(ff.asymmetry < 1.0e-12);
        CHECK(fx.asymmetry < 1.0e-9);
        for (size_t c = 0; c < N; ++c) // an equilibrium: nothing accelerates
            CHECK(std::abs(fx.q_dd0[c]) < 1.0e-12);
        fmt::println(
            "  {} masses: omega^2 to {:.1e} (fixed-free) and {:.1e} (fixed-fixed, "
            "NFCM's lattice); shapes M-orthonormal to {:.1e}",
            N, e_ff, e_fx, std::max(o_ff, o_fx));
        fmt::println("");
    }

    TEST_CASE("pga3dp: the double pendulum's normal modes -- Hestenes NFCM "
              "(6-4.29)-(6-4.40) and exercise 6-4.1")
    {
        fmt::println("pga3dp: the normal modes of NFCM's double pendulum");
        // In ABSOLUTE angles the pendulum's matrices are (NFCM (6-4.17), the bodies' own
        // inertia I_i = m_i a^2 / 6 added)
        //
        //     [m] = [ (m1 + m2) l1^2 + I1    m2 l1 l2     ]   [k] = diag((m1 + m2) g l1,
        //           [ m2 l1 l2               m2 l2^2 + I2 ]               m2 g l2)
        //
        // and det([k] - omega^2 [m]) = 0 is a quadratic in omega^2. The library's
        // coordinates are the RELATIVE angles: other matrices, the same eigenvalues.
        value_t const m1 = 1.0, m2 = 0.5, l1 = 1.0, l2 = 0.7, g = 9.81, a = 0.2;
        value_t const I1 = m1 * a * a / 6.0, I2 = m2 * a * a / 6.0;
        value_t const ma = (m1 + m2) * l1 * l1 + I1, mb = m2 * l1 * l2,
                      mc = m2 * l2 * l2 + I2;
        value_t const ka = (m1 + m2) * g * l1, kc = m2 * g * l2;
        value_t const qa = ma * mc - mb * mb, qb = ka * mc + kc * ma, qc = ka * kc;
        value_t const w2_hi = (qb + std::sqrt(qb * qb - 4.0 * qa * qc)) / (2.0 * qa);
        value_t const w2_lo = qc / (qa * w2_hi); // the product of the roots is qc / qa
        auto s = nfcm_double_pendulum3dp(0.0, 0.0);
        auto const md = modal_analysis(s);
        REQUIRE(md.n == 2);
        value_t const e_lo = std::abs(md.omega_sq[0] - w2_lo) / w2_lo;
        value_t const e_hi = std::abs(md.omega_sq[1] - w2_hi) / w2_hi;
        // measured 1.7e-13 for both: the truncation of the central difference, h^2 / 6
        CHECK(e_lo < 1.0e-11);
        CHECK(e_hi < 1.0e-11);
        CHECK(modal_orthonormality3dp(md.shapes, md.M, 2) < 1.0e-14);

        // the stiffness by route B against an independent oracle: the Hessian of
        // potential_energy(), energies rather than forces, step 1e-4 (its floor is the
        // rounding eps V / hs^2); in relative angles both are
        // [[ka + kc, kc], [kc, kc]]
        value_t const hs = 1.0e-4;
        auto V = [](value_t p1, value_t p2) {
            return nfcm_double_pendulum3dp(p1, p2).potential_energy();
        };
        std::vector<value_t> const hess{
            (V(hs, 0.0) - 2.0 * V(0.0, 0.0) + V(-hs, 0.0)) / (hs * hs),
            (V(hs, hs) - V(hs, -hs) - V(-hs, hs) + V(-hs, -hs)) / (4.0 * hs * hs),
            (V(hs, hs) - V(hs, -hs) - V(-hs, hs) + V(-hs, -hs)) / (4.0 * hs * hs),
            (V(0.0, hs) - 2.0 * V(0.0, 0.0) + V(0.0, -hs)) / (hs * hs)};
        std::vector<value_t> const k_rel{ka + kc, kc, kc, kc};
        value_t e_hess = 0.0, e_k = 0.0;
        for (size_t i = 0; i < 4; ++i) {
            e_hess = std::max(e_hess, std::abs(md.K[i] - hess[i]) / (ka + kc));
            e_k = std::max(e_k, std::abs(md.K[i] - k_rel[i]) / (ka + kc));
        }
        CHECK(e_hess < 1.0e-6); // measured 4.2e-8, the Hessian's own floor
        CHECK(e_k < 1.0e-11);   // measured 1.7e-13

        // a normal mode returns after one period: started on the slow mode's shape with
        // amplitude amp, integrated over 2 pi / omega_lo, it is back to O(amp^2) -- the
        // nonlinearity the linearization drops. Off the shape it is not.
        value_t const ph0 = md.shapes[0], ph1 = md.shapes[2]; // column 0
        value_t const nrm = std::max(std::abs(ph0), std::abs(ph1));
        value_t const period = 2.0 * pi / std::sqrt(md.omega_sq[0]);
        auto ret = [&](value_t q1, value_t q2) {
            auto t = nfcm_double_pendulum3dp(q1, q2);
            int const steps = 4000;
            for (int i = 0; i < steps; ++i)
                t.step(period / steps);
            return std::abs(t.joint_phi(1) - q1) + std::abs(t.joint_phi(2) - q2);
        };
        value_t const d2 = ret(1.0e-2 * ph0 / nrm, 1.0e-2 * ph1 / nrm) / 1.0e-2;
        value_t const d3 = ret(1.0e-3 * ph0 / nrm, 1.0e-3 * ph1 / nrm) / 1.0e-3;
        value_t const d_off = ret(1.0e-3, 0.0) / 1.0e-3; // not a mode
        // measured 3.1e-7 and 3.1e-9 (the amplitude squared: ratio 99.8); off the shape
        // the error is of the amplitude's own order, 1.2e-2 of it (small only because the
        // fast mode turns 1.97 times as fast and nearly returns too)
        CHECK(d2 < 1.0e-6);
        CHECK(d2 / d3 > 80.0);
        CHECK(d2 / d3 < 120.0);
        CHECK(d_off > 1.0e-3);

        // falsifier: the eigenvalues of K alone are not the modes (2.67 and 18.9)
        auto const ek = hd::ga::detail::sym_eigen(md.K, 2);
        CHECK(std::abs(std::min(ek.values[0], ek.values[1]) - w2_lo) > 1.0);
        fmt::println("  omega^2 = {:.12f}, {:.12f} against the closed form to {:.1e}; K "
                     "against the Hessian of the potential to {:.1e}; a mode back after "
                     "one period to {:.1e} (amplitude 1e-2) and {:.1e} (1e-3), off the "
                     "shape {:.1e}",
                     md.omega_sq[0], md.omega_sq[1], std::max(e_lo, e_hi), e_hess, d2, d3,
                     d_off);
        fmt::println("");
    }

    TEST_CASE("pga3dp: linearize -- the stiffness converges as h^2, down to rounding")
    {
        fmt::println("pga3dp: linearize's step h");
        // on the double pendulum at rest the gravity torque is m g l sin(q), so the
        // central difference returns K sin(h) / h: an error of h^2 / 6 of K, falling by 4
        // per halving of h until rounding takes over
        auto s = nfcm_double_pendulum3dp(0.0, 0.0);
        value_t const g = 9.81;
        value_t const ka = 1.5 * g, kc = 0.5 * g * 0.7;
        std::vector<value_t> const k_rel{ka + kc, kc, kc, kc};
        auto err = [&](linearize_options3dp const& o) {
            auto const lin = linearize(s, o);
            value_t e = 0.0;
            for (size_t i = 0; i < 4; ++i)
                e = std::max(e, std::abs(lin.K[i] - k_rel[i]) / (ka + kc));
            return e;
        };
        std::vector<value_t> e;
        for (value_t const h : {0.08, 0.04, 0.02, 0.01, 0.005})
            e.push_back(err(linearize_options3dp{h, {}}));
        for (size_t i = 1; i < e.size(); ++i) { // measured 4.00 at every halving
            CHECK(e[i - 1] / e[i] > 3.99);
            CHECK(e[i - 1] / e[i] < 4.01);
        }
        CHECK(std::abs(e[0] - 0.08 * 0.08 / 6.0) < 1.0e-2 * e[0]);
        value_t const e_default = err(linearize_options3dp{});
        CHECK(e_default < 1.0e-12); // measured 1.7e-13 (h = 1e-6)
        // a step per coordinate: h_coord in the place of h
        auto const both = linearize(s, linearize_options3dp{0.08, {}});
        auto const each = linearize(s, linearize_options3dp{1.0, {0.08, 0.08}});
        CHECK(both.K == each.K);
        auto const mixed = linearize(s, linearize_options3dp{1.0, {0.08, 1.0e-6}});
        CHECK(std::abs(mixed.K[3] - kc) < 1.0e-10 * kc); // column 1 at h = 1e-6
        CHECK(std::abs(mixed.K[0] - (ka + kc)) > 1.0e-4 * (ka + kc)); // column 0 at 0.08
        fmt::println(
            "  K's error {:.3e} {:.3e} {:.3e} {:.3e} {:.3e} at h = 0.08 .. 0.005 "
            "(ratio 4 per halving); {:.1e} at the default 1e-6",
            e[0], e[1], e[2], e[3], e[4], e_default);
        fmt::println("");
    }

    TEST_CASE("pga3dp: a spherical pendulum -- a double mode m g l / (m l^2 + I) and a "
              "free one, equal to its three-revolute twin")
    {
        fmt::println("pga3dp: modal_analysis of a spherical pendulum");
        // a cube (mass m, side a, I = m a^2 / 6 about every axis) hung on a ball joint l
        // above its centre: it swings about e1 and e3 with omega^2 = m g l / (m l^2 + I),
        // and turns about the vertical e2 against nothing. Its twin builds the ball from
        // three revolute joints about e1, e2, e3 through the pivot on massless carriers:
        // at the rest pose the same three screws, so the same M and K. The ball joint's
        // coordinates are perturbed in its chart, M0 (x) rexp(1/2 h S_k).
        value_t const m = 1.5, l = 0.8, a = 0.3, g = 9.81;
        auto const cube = make_cuboid_body(m, a, a, a);
        auto const carrier = make_cuboid_body(0.0, a, a, a);
        dynamic_system3dp ball;
        ball.add_frame(static_frame3dp("W"));
        ball.add_spherical_body(static_frame3dp("bob", vec3dp{0.0, -l, 0.0, 1.0}), cube,
                                vec3dp{0.0, l, 0.0, 1.0});
        dynamic_system3dp twin;
        twin.add_frame(static_frame3dp("W"));
        twin.add_revolute_body(static_frame3dp("c1"), carrier, O_3dp,
                               vec3dp{1.0, 0.0, 0.0, 0.0});
        twin.add_revolute_body(static_frame3dp("c2"), carrier, O_3dp,
                               vec3dp{0.0, 1.0, 0.0, 0.0});
        twin.add_revolute_body(static_frame3dp("bob", vec3dp{0.0, -l, 0.0, 1.0}), cube,
                               vec3dp{0.0, l, 0.0, 1.0}, vec3dp{0.0, 0.0, 1.0, 0.0});
        auto const b = modal_analysis(ball);
        auto const t = modal_analysis(twin);
        REQUIRE(b.n == 3);
        REQUIRE(t.n == 3);
        value_t const w2 = m * g * l / (m * l * l + m * a * a / 6.0);
        value_t e_w = 0.0, d_mk = 0.0;
        for (size_t k = 1; k < 3; ++k) {
            e_w = std::max(e_w, std::abs(b.omega_sq[k] - w2) / w2);
            e_w = std::max(e_w, std::abs(t.omega_sq[k] - w2) / w2);
        }
        for (size_t i = 0; i < 9; ++i) {
            d_mk = std::max(d_mk, std::abs(b.K[i] - t.K[i]) / (m * g * l));
            d_mk = std::max(d_mk, std::abs(b.M[i] - t.M[i]) / (m * l * l));
        }
        // measured: omega^2 to 1.7e-13; the free mode 9.5e-15 (ball) and 0 (twin), M
        // equal bit for bit, K to 1.5e-16 -- without fused multiply-add the free mode 0
        // and K bit for bit too
        CHECK(e_w < 1.0e-11);
        CHECK(std::abs(b.omega_sq[0]) < 1.0e-12 * w2);
        CHECK(std::abs(t.omega_sq[0]) < 1.0e-12 * w2);
        CHECK(d_mk < 1.0e-12);
        CHECK(modal_orthonormality3dp(b.shapes, b.M, 3) < 1.0e-14);
        // the free mode is the turn about the vertical: the ball's second screw
        value_t const sh0 = b.shapes[1 * 3 + 0];
        CHECK(std::abs(std::abs(sh0) * std::sqrt(m * a * a / 6.0) - 1.0) < 1.0e-12);

        // a grounded spring at the bob's centre, kx along e1 and kz along e3: a force
        // that depends on WHERE the body is, not only on its orientation as gravity's
        // torque about the pivot does -- so it tells a perturbation about the pivot from
        // one about another point. The swings about e3 and e1 move the centre along e1
        // and e3 by l theta, and stiffen to (m g l + k l^2) / (m l^2 + I) with k = kx, kz
        value_t const kx = 30.0, kz = 60.0;
        ball.add_grounded_spring(ball.index_of("bob"), O_3dp, vec3dp{kx, 0.0, kz, 0.0},
                                 0.0);
        twin.add_grounded_spring(twin.index_of("bob"), O_3dp, vec3dp{kx, 0.0, kz, 0.0},
                                 0.0);
        auto const bs = modal_analysis(ball);
        auto const ts = modal_analysis(twin);
        value_t const ip = m * l * l + m * a * a / 6.0;
        std::array<value_t, 2> const w2s{(m * g * l + kx * l * l) / ip,
                                         (m * g * l + kz * l * l) / ip};
        value_t e_s = 0.0;
        for (size_t k = 1; k < 3; ++k) {
            e_s = std::max(e_s, std::abs(bs.omega_sq[k] - w2s[k - 1]) / w2s[k - 1]);
            e_s = std::max(e_s, std::abs(ts.omega_sq[k] - w2s[k - 1]) / w2s[k - 1]);
        }
        // measured 5.5e-13
        CHECK(e_s < 1.0e-9);
        CHECK(std::abs(bs.omega_sq[0]) < 1.0e-9 * w2s[1]);
        fmt::println("  omega^2 = {:.3e}, {:.12f}, {:.12f} (m g l / (m l^2 + I) = "
                     "{:.12f}); the three-revolute twin's M and K to {:.1e}; with a "
                     "grounded spring {:.10f}, {:.10f} to {:.1e}",
                     b.omega_sq[0], b.omega_sq[1], b.omega_sq[2], w2, d_mk,
                     bs.omega_sq[1], bs.omega_sq[2], e_s);
        fmt::println("");
    }

    TEST_CASE(
        "pga3dp: a gimbal around a driven rotor -- mass_bias() keeps the rotor, and "
        "G = J Omega")
    {
        fmt::println("pga3dp: linearize a gimbal around a driven rotor");
        // two revolute gimbal joints, e1 then e2, on massless carriers with torsion
        // springs k, around a disc spun at Omega about e3 by a DRIVEN joint, its centre
        // at the pivot, no gravity. The rotor is the only mass and it hangs below a
        // driven joint, a moving base: mass_matrix() leaves it out (zero here),
        // mass_bias() keeps it. With I_t, J the disc's transverse and axial inertia,
        //
        //     M = I_t Id,   K = k Id,   D = 0,   G = J Omega [[0, 1], [-1, 0]]
        //
        // K and M alone give k / I_t, twice. The motion has two other frequencies: with z
        // = q_x + i q_y the equation is I_t z_dd - i J Omega z_d + k z = 0, and z = exp(i
        // w t) turns in a circle at w = (J Omega +- sqrt((J Omega)^2 + 4 I_t k)) / (2
        // I_t). So modal_analysis refuses this state.
        value_t const m = 2.0, r = 0.3, th = 0.05, k = 40.0, om = 30.0;
        auto const carrier = make_cuboid_body(0.0, 0.1, 0.1, 0.1);
        dynamic_system3dp s;
        s.set_gravity(vec3dp{0.0, 0.0, 0.0, 0.0});
        s.add_frame(static_frame3dp("W"));
        s.add_revolute_body(static_frame3dp("gx"), carrier, O_3dp,
                            vec3dp{1.0, 0.0, 0.0, 0.0});
        s.add_revolute_body(static_frame3dp("gy"), carrier, O_3dp,
                            vec3dp{0.0, 1.0, 0.0, 0.0});
        s.add_revolute_body(static_frame3dp("rotor"), make_disc_body(m, r, th), O_3dp,
                            vec3dp{0.0, 0.0, 1.0, 0.0});
        s.set_driven_rate(s.index_of("rotor"), om);
        s.set_joint_spring_damper(s.index_of("gx"), k, 0.0);
        s.set_joint_spring_damper(s.index_of("gy"), k, 0.0);
        value_t const it = m * (r * r / 4.0 + th * th / 12.0), jz = m * r * r / 2.0;
        auto const lin = linearize(s, {});
        REQUIRE(lin.n == 2);
        CHECK(std::abs(lin.M[0] - it) < 1.0e-14 * it);
        CHECK(std::abs(lin.M[3] - it) < 1.0e-14 * it);
        CHECK(std::abs(lin.M[1]) < 1.0e-14 * it);
        CHECK(std::abs(lin.K[0] - k) < 1.0e-10 * k);
        CHECK(std::abs(lin.K[3] - k) < 1.0e-10 * k);
        CHECK(std::abs(lin.K[1]) < 1.0e-10 * k);
        CHECK(std::abs(lin.G[1] - jz * om) < 1.0e-12 * jz * om); // measured exact
        CHECK(lin.G[2] == -lin.G[1]);
        value_t d_max = 0.0;
        for (value_t const d : lin.D)
            d_max = std::max(d_max, std::abs(d));
        CHECK(d_max < 1.0e-12 * jz * om); // measured 0
        CHECK_THROWS_WITH_AS(
            (void)modal_analysis(s),
            "modal_analysis: gyroscopic coupling -- G is above 1e-6 of sqrt(|K| |M|), "
            "and "
            "the motion's frequencies are not those of K and M alone (linearize() gives "
            "the matrices)",
            std::invalid_argument);
        auto const [w_sq, w_shapes] = generalized_sym_eigen(lin.K, lin.M, 2);
        CHECK(std::abs(w_sq[0] - k / it) < 1.0e-12 * k / it);
        CHECK(std::abs(w_sq[1] - k / it) < 1.0e-12 * k / it);
        // THE MOTION ITSELF: started on a circle of 1e-5 rad at each of the two rates, it
        // is back where it began after one turn; at sqrt(k / I_t) it is not
        value_t const g = jz * om, root = std::sqrt(g * g + 4.0 * it * k);
        auto after_a_turn = [&](value_t w) {
            dynamic_system3dp q = s;
            value_t const a = 1.0e-5;
            q.set_joint(q.index_of("gx"), a);
            q.set_joint_rate(q.index_of("gx"), 0.0);
            q.set_joint_rate(q.index_of("gy"), a * w);
            int const n = 4000;
            for (int i = 0; i < n; ++i)
                q.step(2.0 * pi / std::abs(w) / n);
            return std::hypot(q.joint_phi(q.index_of("gx")) - a,
                              q.joint_phi(q.index_of("gy"))) /
                   a;
        };
        value_t const w_fast = (g + root) / (2.0 * it), w_slow = (g - root) / (2.0 * it);
        value_t const e_fast = after_a_turn(w_fast), e_slow = after_a_turn(w_slow);
        value_t const e_km = after_a_turn(std::sqrt(k / it));
        CHECK(e_fast < 1.0e-6);
        CHECK(e_slow < 1.0e-6);
        CHECK(e_km > 0.5);
        // the same gimbal with its rotor at rest: no coupling, and K and M give its modes
        dynamic_system3dp rest = s;
        rest.set_driven_rate(rest.index_of("rotor"), 0.0);
        auto const md = modal_analysis(rest);
        CHECK(std::abs(md.omega_sq[0] - k / it) < 1.0e-12 * k / it);
        CHECK(std::abs(md.omega_sq[1] - k / it) < 1.0e-12 * k / it);
        // the matrix that leaves the driven rotor out: zero here, and refused
        auto const mm = s.mass_matrix();
        value_t mm_max = 0.0;
        for (value_t const x : mm)
            mm_max = std::max(mm_max, std::abs(x));
        CHECK(mm_max == 0.0);
        CHECK_THROWS_WITH_AS((void)generalized_sym_eigen(md.K, mm, 2),
                             "hd::ga::generalized_sym_eigen: M is not positive definite",
                             Solver_error);
        fmt::println("  M = {:.6f} Id (I_t {:.6f}), G = {:.6f} (J Omega {:.6f}); "
                     "mass_matrix() is zero here",
                     lin.M[0], it, lin.G[1], jz * om);
        fmt::println(
            "  the motion turns at {:.3f} and {:.3f} rad/s (back after a turn to "
            "{:.1e} and {:.1e}); K and M alone give {:.3f} twice (off by {:.2f}), "
            "right with the rotor at rest",
            w_slow, w_fast, e_slow, e_fast, std::sqrt(k / it), e_km);
        fmt::println("");
    }

    TEST_CASE(
        "pga3dp: linearize returns the system bit for bit -- a step after it equals "
        "a step without it")
    {
        fmt::println("pga3dp: linearize leaves the system as it found it");
        // the tree with every joint family, a driven joint and every force element, every
        // rate nonzero, a PD law on one joint reading the system it acts on; one step
        // taken, and the accelerations written into the acceleration twists, which the
        // assembly zeroes
        dynamic_system3dp s;
        l2_tree3dp(s);
        size_t const bl = s.index_of("blade");
        s.set_joint_torque(
            bl, dynamic_system3dp::torque_law([bl](dynamic_system3dp const& sy, value_t) {
                return -4.0 * sy.joint_phi(bl) - 0.3 * sy.joint_omega(bl);
            }));
        s.step(1.0e-3);
        s.sync_accelerations();
        dynamic_system3dp twin = s;
        auto const before = state_bits3dp(s);
        auto const lin = linearize(s, {});
        CHECK(lin.n == s.dof_coords().size());
        CHECK(same_bits3dp(state_bits3dp(s), before));
        for (int i = 0; i < 20; ++i) {
            s.step(1.0e-3);
            twin.step(1.0e-3);
        }
        CHECK(same_bits3dp(state_bits3dp(s), state_bits3dp(twin)));

        // ... also when the analysis throws half way: a law that refuses the blade
        // moved off where it stands
        s.sync_accelerations();
        value_t const phi0 = s.joint_phi(bl);
        s.set_joint_torque(bl, dynamic_system3dp::torque_law(
                                   [bl, phi0](dynamic_system3dp const& sy, value_t) {
                                       if (sy.joint_phi(bl) != phi0)
                                           throw std::runtime_error("the blade moved");
                                       return 0.0;
                                   }));
        auto const before_throw = state_bits3dp(s);
        CHECK_THROWS_WITH_AS((void)linearize(s, {}), "the blade moved",
                             std::runtime_error);
        CHECK(same_bits3dp(state_bits3dp(s), before_throw));

        // ... and modal_analysis refusing a state off equilibrium (the tree under
        // gravity)
        dynamic_system3dp still;
        l2_tree3dp(still, false, true);
        still.sync_accelerations();
        auto const before_still = state_bits3dp(still);
        CHECK_THROWS_AS((void)modal_analysis(still), std::invalid_argument);
        CHECK(same_bits3dp(state_bits3dp(still), before_still));
        fmt::println(
            "  {} coordinates (free, revolute, prismatic, spherical, cylindrical, "
            "helical, planar; a driven joint): the state byte for byte the same "
            "after linearize, after a throw inside it, and after a refusal",
            lin.n);
        fmt::println("");
    }

    TEST_CASE("pga3dp: modal_analysis -- refusals: a moving state, a state off "
              "equilibrium, a coordinate at its range")
    {
        fmt::println("pga3dp: what linearize and modal_analysis refuse");
        // a coordinate that moves: the modes are those of a state at rest
        auto s = nfcm_double_pendulum3dp(0.0, 0.0);
        s.set_joint_rate(s.index_of("b2"), 0.1);
        CHECK_THROWS_WITH_AS((void)modal_analysis(s),
                             "modal_analysis: joint 'b2' moves; the modes are those of a "
                             "state at rest (linearize() gives the matrices about a "
                             "moving one)",
                             std::invalid_argument);
        CHECK_NOTHROW((void)linearize(s, {}));

        // off equilibrium: the stiffness picks up dM/dq q_dd0, which is not symmetric
        auto off = nfcm_double_pendulum3dp(0.3, -0.2);
        CHECK_THROWS_WITH_AS(
            (void)modal_analysis(off),
            "modal_analysis: not an equilibrium -- the stiffness has a "
            "skew part N above 1e-6 of K (linearize() gives the matrices "
            "and q_dd0 there)",
            std::invalid_argument);
        auto const lin = linearize(off, {});
        value_t nk = 0.0, nn = 0.0;
        for (size_t i = 0; i < 4; ++i) {
            nk += lin.K[i] * lin.K[i];
            nn += lin.N[i] * lin.N[i];
        }
        CHECK(std::sqrt(nn / nk) > 1.0e-5); // measured 1.3e-4; at rest 5e-17
        CHECK(std::abs(lin.q_dd0[0]) > 1.0);

        // ONE degree of freedom has no skew part: off its rest a pendulum is not refused,
        // and the reported q_dd0 is the check
        dynamic_system3dp one;
        one.add_frame(static_frame3dp("W"));
        one.add_revolute_body(static_frame3dp("b", vec3dp{0.0, -1.0, 0.0, 1.0}),
                              make_cuboid_body(1.0, 0.2, 0.2, 0.2),
                              vec3dp{0.0, 1.0, 0.0, 1.0}, vec3dp{0.0, 0.0, 1.0, 0.0},
                              0.3);
        auto const md1 = modal_analysis(one);
        CHECK(md1.asymmetry == 0.0);
        CHECK(std::abs(md1.q_dd0[0]) > 1.0);

        // a coordinate within h of its range: set_joint would clamp the perturbation
        auto at_stop = nfcm_double_pendulum3dp(0.0, 0.0);
        at_stop.set_joint_range(at_stop.index_of("b1"), joint_range3dp{-0.5, 1.0e-7});
        CHECK_THROWS_WITH_AS(
            (void)linearize(at_stop, {}),
            "linearize: joint 'b1' stands within the step h of its range; "
            "set_joint would clamp the perturbation",
            std::invalid_argument);
        CHECK_NOTHROW((void)linearize(at_stop, linearize_options3dp{1.0e-8, {}}));

        // the steps themselves
        CHECK_THROWS_WITH_AS(
            (void)linearize(s, linearize_options3dp{1.0e-6, {1.0e-6}}),
            "linearize: options.h_coord needs one step per dof coordinate (2), got 1",
            std::invalid_argument);
        CHECK_THROWS_WITH_AS((void)linearize(s, linearize_options3dp{0.0, {}}),
                             "linearize: every step must be positive and finite",
                             std::invalid_argument);
        fmt::println(
            "  refused: a moving coordinate, a state off equilibrium (|N| / |K| = "
            "{:.1e}), a coordinate within h of its range, a wrong step; one "
            "degree of freedom off its rest reports q_dd0 = {:.3f}",
            std::sqrt(nn / nk), md1.q_dd0[0]);
        fmt::println("");
    }

} // TEST_SUITE("PGA3DP: small oscillations -- linearize and modal_analysis")


/////////////////////////////////////////////////////////////////////////////////////////
// closed_loop_system3dp -- the 3D lift of the closed-loop layer, exercised on a
// genuinely-spatial closed mechanism: a TWO-ARM REACHER whose two hands are pinned
// together.
//
// Geometry (top view, looking down the vertical e3 axis; gravity acts along -e2):
//
//                              tip (shared hand)
//                                    o                 e2 (up)
//                          forearm  / \  forearm        ^
//                                  /   \                 |
//                          elbow  E1    E2  elbow        +---> e1
//                                /       \          (two links per arm)
//                       upperarm/         \upperarm
//                              /           \        (S1, S2 fixed)
//                        S1  o             o  S2     <- shoulders (fixed to the world)
//                       (-1.2,0,0)      (1.2,0,0)
//
// Two identical 2R arms hang from fixed shoulders on the e1 axis (1.2 to each side of the
// origin). Each arm has two revolute joints and two unit-length links:
//
//   shoulder (S1/S2): YAW   about the vertical e3 axis  -> swings the arm in the e1-e2
//   plane elbow    (E1/E2): PITCH about the e2 axis           -> lifts the forearm OUT of
//   that
//                                                          plane (into +/- e3)
//
// The loop is closed by a single point-coincidence constraint: the two forearm tips (a
// point L along each elbow frame's local e1) must occupy the same world point -- a
// spatial spherical ("ball") joint joining the two hands. That is 3 scalar equations (x,
// y, z).
//
// DOF: 4 revolute joints - 3 coincidence equations = 1 DOF. The redundancy that IS the
// one remaining freedom lives in the two elbows: the two shoulders (yaw) set where the
// shared hand sits in the horizontal e1-e2 plane (2 dof for the 2 in-plane equations),
// and ONE elbow pitch is enough to satisfy the vertical (e3) equation -- so the OTHER
// elbow pitch is free, and folding one elbow forces the other to follow. Driving an elbow
// (E1) and solving {S1, S2, E2} therefore gives a well-posed, full-rank assembly; driving
// a shoulder instead would leave two elbows fighting over the single vertical equation
// while one shoulder alone cannot span the horizontal plane -- a rank-deficient
// (singular) Jacobian.
//
// The out-of-plane elbow pitch is also what keeps the *constraint* full-rank in 3D: a
// flat (planar) linkage would make the vertical equation permanently inactive, leaving
// the KKT saddle-point matrix singular. Here all three coincidence components are live.
//
// Validated across all three tiers on the pga3dp base (sharing the dimension-agnostic
// lstsq_solve / kkt_solve kernels with the 2D layer): Phase 1 assembly (drive g -> 0),
// Phase 2 consistent velocity distribution (the shared hand has one well-defined
// velocity), and Phase 3 energy-conserving constrained dynamics.
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("PGA3DP: closed_loop_system3dp")
{

    TEST_CASE("pga3dp: closed_loop_system3dp - spatial two-arm loop (assembly + energy)")
    {
        fmt::println("pga3dp: closed_loop_system3dp - spatial two-arm loop");

        // one unit-mass cube body reused for every link; L = link length (upper arm =
        // forearm = 1). A frame's rest origin is its centre of mass, so the energy
        // bookkeeping (potential = -m g . cm) reads the frame origins directly.
        value_t const m = 1.0, sgeo = 0.4, L = 1.0;
        auto const link = make_cuboid_body(m, sgeo, sgeo, sgeo);

        closed_loop_system3dp cl;
        cl.add_frame(static_frame3dp("W")); // inertial root (world)

        // --- arm 1 (left), hanging from the fixed shoulder S1 at (-1.2, 0, 0)
        // ----------- shoulder S1: yaw about e3 (pivot = its own origin, axis = e3);
        // start yawed inward (0.8 rad) so the hand reaches toward the centre
        cl.add_revolute_body(static_frame3dp("S1", vec3dp{-1.2, 0.0, 0.0, 1.0}), link,
                             vec3dp{0.0, 0.0, 0.0, 1.0}, vec3dp{0.0, 0.0, 1.0, 0.0},
                             /*yaw0*/ 0.8, /*rate0*/ 0.0, cl.index_of("W"));
        // elbow E1: child of S1, its rest origin one link-length (L) out along S1's e1;
        // pitch about e2 (lifts the forearm out of the horizontal plane)
        cl.add_revolute_body(static_frame3dp("E1", vec3dp{L, 0.0, 0.0, 1.0}), link,
                             vec3dp{0.0, 0.0, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 0.0},
                             /*pitch0*/ 0.0, /*rate0*/ 0.0, cl.index_of("S1"));

        // --- arm 2 (right), mirror image, shoulder S2 at (1.2, 0, 0)
        // --------------------- shoulder S2 yawed inward (2.34 rad ~ pi - 0.8) so its
        // hand also reaches the centre
        cl.add_revolute_body(static_frame3dp("S2", vec3dp{1.2, 0.0, 0.0, 1.0}), link,
                             vec3dp{0.0, 0.0, 0.0, 1.0}, vec3dp{0.0, 0.0, 1.0, 0.0},
                             /*yaw0*/ 2.34, /*rate0*/ 0.0, cl.index_of("W"));
        cl.add_revolute_body(static_frame3dp("E2", vec3dp{L, 0.0, 0.0, 1.0}), link,
                             vec3dp{0.0, 0.0, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 0.0},
                             /*pitch0*/ 0.0, /*rate0*/ 0.0, cl.index_of("S2"));

        size_t const E1 = cl.index_of("E1"), E2 = cl.index_of("E2");

        // close the loop: arm 1's hand (a point L along E1's local e1) must coincide with
        // arm 2's hand (L along E2's local e1) -- a spatial spherical joint joining them
        cl.add_loop_constraint(loop_constraint3dp{E1, vec3dp{L, 0.0, 0.0, 1.0}, E2,
                                                  vec3dp{L, 0.0, 0.0, 1.0},
                                                  constraint3dp::coincidence});

        // 1. (Phase 1) the two hands start apart (loop open); assemble() folds the joints
        //    until they meet. Drive an ELBOW (the 1-DOF freedom) and solve {S1, S2, E2}:
        //    that dependent set spans the 3D hand-gap, so the Newton Jacobian is full
        //    rank.
        value_t const g_open = cl.residual_norm();
        CHECK(g_open > 0.05);
        cl.assemble(/*driven*/ {E1});
        CHECK(cl.residual_norm() < 1e-10);

        // 2. (Phase 2) give the mechanism a consistent initial motion: spin the driver
        //    elbow at 1.5 rad/s and distribute that to the other joints so G q-dot = 0.
        cl.set_joint_rate(E1, 1.5);
        cl.solve_velocities(/*driven*/ {E1});
        // velocity closure: with the loop respected, the single shared hand has ONE
        // velocity -- arm 1 and arm 2 must compute the same value for it.
        auto unit = [](vec3dp const& p) { return unitize(p); };
        auto const PtA =
            unit(move3dp(vec3dp{L, 0.0, 0.0, 1.0}, cl.system().get_pos_trafo(E1, 0)));
        auto const PtB =
            unit(move3dp(vec3dp{L, 0.0, 0.0, 1.0}, cl.system().get_pos_trafo(E2, 0)));
        auto const vA = cl.system().point_velocity(PtA, E1);
        auto const vB = cl.system().point_velocity(PtB, E2);
        CHECK(std::abs(vA.x - vB.x) < 1e-9);
        CHECK(std::abs(vA.y - vB.y) < 1e-9);
        CHECK(std::abs(vA.z - vB.z) < 1e-9);

        // 3. (Phase 3) let it swing: constrained forward dynamics under gravity (the KKT
        //    solve supplies the joint accelerations + constraint/leg forces; RK4
        //    advances; projection removes drift). The initial spin plus gravity exchange
        //    kinetic and potential energy, but the constraint forces do no work, so TOTAL
        //    energy is conserved to integrator tolerance while the loop stays closed.
        value_t const dt = 2.0e-4;
        size_t const N = 10000; // 2 s
        value_t const E0 = cl.system().total_energy();
        value_t Emin = E0, Emax = E0, KEmax = 0.0, gmax = 0.0;
        for (size_t n = 0; n < N; ++n) {
            cl.step(dt);
            value_t const E = cl.system().total_energy();
            Emin = std::min(Emin, E);
            Emax = std::max(Emax, E);
            KEmax = std::max(KEmax, cl.system().kinetic_energy());
            gmax = std::max(gmax, cl.residual_norm());
        }
        value_t scale = KEmax;
        if (std::abs(E0) > scale) scale = std::abs(E0);
        value_t const drift = (Emax - Emin) / scale;

        CHECK(drift < 1e-4); // energy conserved over the spatial swing
        CHECK(gmax < 1e-9);  // loop stays closed (projection controls drift)
        CHECK(KEmax > 0.1);  // genuinely moving (driven by the initial spin + gravity)

        fmt::println(
            "  g_open = {:.3f} -> assembled = {:.2e}; E0 = {:.5f}, KEmax = {:.4f}, "
            "dE/scale = {:.2e}, max||g|| = {:.2e}",
            g_open, cl.residual_norm(), E0, KEmax, drift, gmax);
        fmt::println("");
    }

    TEST_CASE("pga3dp: closed_loop_system3dp - an inactive constraint is absent (D1)")
    {
        fmt::println("pga3dp: closed_loop_system3dp - inactive constraint == absent");

        // a 3R arm whose hand is pinned to the world; system A carries a SECOND pin at
        // the elbow that is switched off, system B never had it. Every solve must agree
        // to the bit -- an inactive constraint contributes nothing -- and switching the
        // extra pin on must change the answer (so the flag is not a no-op).
        auto const seg = make_cuboid_body(1.5, 0.5, 0.05, 0.05);
        auto build = [&](bool extra) {
            closed_loop_system3dp cl;
            cl.add_frame(static_frame3dp("W"));
            vec3dp const ez{0.0, 0.0, 1.0, 0.0}, ey{0.0, 1.0, 0.0, 0.0};
            cl.add_revolute_body(static_frame3dp("L1", vec3dp{0.25, 0.0, 0.0, 1.0}), seg,
                                 vec3dp{-0.25, 0.0, 0.0, 1.0}, ez, 0.30, 0.0,
                                 cl.index_of("W"));
            cl.add_revolute_body(static_frame3dp("L2", vec3dp{0.5, 0.0, 0.0, 1.0}), seg,
                                 vec3dp{-0.25, 0.0, 0.0, 1.0}, ey, -0.40, 0.0,
                                 cl.index_of("L1"));
            cl.add_revolute_body(static_frame3dp("L3", vec3dp{0.5, 0.0, 0.0, 1.0}), seg,
                                 vec3dp{-0.25, 0.0, 0.0, 1.0}, ez, 0.50, 0.0,
                                 cl.index_of("L2"));
            size_t const L2 = cl.index_of("L2"), L3 = cl.index_of("L3"),
                         W = cl.index_of("W");
            vec3dp const hand = unitize(
                move3dp(vec3dp{0.25, 0.0, 0.0, 1.0}, cl.system().get_pos_trafo(L3, 0)));
            cl.add_loop_constraint(loop_constraint3dp{L3, vec3dp{0.25, 0.0, 0.0, 1.0}, W,
                                                      hand, constraint3dp::coincidence});
            if (extra) {
                vec3dp const elbow = unitize(move3dp(vec3dp{0.25, 0.0, 0.0, 1.0},
                                                     cl.system().get_pos_trafo(L2, 0)));
                size_t const c = cl.add_loop_constraint(
                    loop_constraint3dp{L2, vec3dp{0.25, 0.0, 0.0, 1.0}, W, elbow,
                                       constraint3dp::coincidence});
                cl.set_loop_active(c, false);
            }
            return cl;
        };

        auto A = build(true);
        auto B = build(false);
        CHECK(A.loop_count() == 2);
        CHECK(A.active_loop_count() == 1);
        CHECK(A.constraint_rows() == 3);
        CHECK(B.constraint_rows() == 3);

        std::vector<value_t> lA, lB;
        auto const qA = A.joint_accelerations(&lA);
        auto const qB = B.joint_accelerations(&lB);
        CHECK(lA.size() == 3);
        for (size_t k = 0; k < qA.size(); ++k)
            CHECK(qA[k] == qB[k]); // bit-identical, not approximately
        for (size_t k = 0; k < lA.size(); ++k)
            CHECK(lA[k] == lB[k]);

        for (int i = 0; i < 100; ++i) {
            A.step(2.0e-3);
            B.step(2.0e-3);
        }
        for (size_t j = 1; j < 4; ++j) {
            CHECK(A.joint_phi(j) == B.joint_phi(j));
            CHECK(A.joint_rate(j) == B.joint_rate(j));
        }

        // switch the extra pin on: the elbow is now held too. In space the 3R arm with
        // its hand pinned is already immobile (3 rows on 3 joints), so q-ddot stays
        // zero -- what changes is the LOAD PATH: the elbow pin now carries part of it,
        // and the hand's multipliers change (the multipliers of a redundant closure
        // are the minimum-norm split)
        A.set_loop_active(1, true);
        CHECK(A.active_loop_count() == 2);
        CHECK(A.constraint_rows() == 6);
        A.assemble(); // the elbow has moved since t = 0; close the loop where it is now
        std::vector<value_t> lA2;
        auto const qA2 = A.joint_accelerations(&lA2);
        CHECK(lA2.size() == 6);
        for (size_t k = 0; k < qA2.size(); ++k)
            CHECK(std::abs(qA2[k]) < 1e-9); // still immobile
        bool differs = false;
        for (size_t k = 0; k < 3; ++k)
            differs = differs || (std::abs(lA2[k] - lA[k]) > 1e-9);
        CHECK(differs);

        fmt::println("  inactive: q-ddot / lambda / 100 steps bit-identical to the "
                     "system without the pin; active: {} rows, answer changes",
                     A.constraint_rows());
        fmt::println("");
    }

    TEST_CASE("pga3dp: closed_loop_system3dp - distance and frame kinds (D1)")
    {
        fmt::println("pga3dp: closed_loop_system3dp - distance (rod) and frame (weld)");

        value_t const g = 9.81;
        auto const seg = make_cuboid_body(2.0, 0.6, 0.06, 0.06); // 0.6 long along x

        // -- distance: a hinged bar whose tip is tied by a rod to a fixed point. One dof,
        //    one row: static. The multiplier is the rod tension, pinned against the
        //    moment balance about the hinge in GA -- moment_about(hinge, weight line +
        //    rod line) = 0 -- with the sign convention of the KKT layer: the constraint
        //    force on anchor a is -lambda * n, n the unit direction from b to a, so
        //    lambda > 0 is tension.
        {
            closed_loop_system3dp cl;
            cl.add_frame(static_frame3dp("W"));
            vec3dp const ez{0.0, 0.0, 1.0, 0.0};
            cl.add_revolute_body(static_frame3dp("bar", vec3dp{0.3, 0.0, 0.0, 1.0}), seg,
                                 vec3dp{-0.3, 0.0, 0.0, 1.0}, ez, -0.40, 0.0,
                                 cl.index_of("W"));
            size_t const bar = cl.index_of("bar"), W = cl.index_of("W");
            vec3dp const tip_b{0.3, 0.0, 0.0, 1.0};
            vec3dp const tip = unitize(move3dp(tip_b, cl.system().get_pos_trafo(bar, 0)));
            vec3dp const anchor{tip.x + 0.2, tip.y + 0.7, tip.z + 0.1, 1.0}; // rod end
            vec3dp const d{tip.x - anchor.x, tip.y - anchor.y, tip.z - anchor.z, 0.0};
            value_t const L = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
            cl.add_loop_constraint(
                loop_constraint3dp{bar, tip_b, W, anchor, constraint3dp::distance, L});
            CHECK(cl.residual_norm() < 1e-12);
            CHECK(cl.constraint_rows() == 1);

            std::vector<value_t> lambda;
            auto const qdd = cl.joint_accelerations(&lambda);
            CHECK(std::abs(qdd[0]) < 1e-9); // static
            CHECK(lambda.size() == 1);

            // GA statics about the hinge: the weight line at the cm and the rod line at
            // the tip must have zero total moment about the hinge axis (e_z here)
            vec3dp const hinge = unitize(
                move3dp(vec3dp{-0.3, 0.0, 0.0, 1.0}, cl.system().get_pos_trafo(bar, 0)));
            vec3dp const cm = unitize(move3dp(O_3dp, cl.system().get_pos_trafo(bar, 0)));
            vec3dp const n{d.x / L, d.y / L, d.z / L, 0.0};
            bivec3dp const Mw =
                moment_about(hinge, wdg(cm, vec3dp{0.0, -2.0 * g, 0.0, 0.0}));
            bivec3dp const Mr = moment_about(hinge, wdg(tip, n)); // per unit rod force
            // force on the bar's tip = -lambda n:  Mw.mz - lambda * Mr.mz = 0
            value_t const lambda_pred = Mw.mz / Mr.mz;
            fmt::println("  rod: lambda = {: .5f}  statics = {: .5f}", lambda[0],
                         lambda_pred);
            CHECK(lambda[0] == doctest::Approx(lambda_pred).epsilon(1e-9));
        }

        // -- frame: a 6R arm whose hand is WELDED to the world (6 rows, 6 dof: static).
        //    lambda is minus the wrench the wall exerts on the hand; it is pinned by the
        //    moment balance about every joint axis, in GA (moment_about).
        {
            closed_loop_system3dp cl;
            cl.add_frame(static_frame3dp("W"));
            vec3dp const ez{0.0, 0.0, 1.0, 0.0}, ey{0.0, 1.0, 0.0, 0.0};
            value_t const q0[6] = {0.3, -0.5, 0.7, 0.4, -0.6, 0.2};
            size_t parent = cl.index_of("W");
            for (int i = 0; i < 6; ++i) {
                cl.add_revolute_body(
                    static_frame3dp("L" + std::to_string(i), vec3dp{0.6, 0.0, 0.0, 1.0}),
                    seg, vec3dp{-0.3, 0.0, 0.0, 1.0}, (i % 2 == 0) ? ez : ey, q0[i], 0.0,
                    parent);
                parent = cl.index_of("L" + std::to_string(i));
            }
            size_t const hand_f = parent, W = cl.index_of("W");
            vec3dp const hand_b{0.3, 0.0, 0.0, 1.0};
            vec3dp const hand =
                unitize(move3dp(hand_b, cl.system().get_pos_trafo(hand_f, 0)));
            // the world anchor frame must carry the hand's CURRENT orientation for the
            // weld to close exactly: use the hand frame itself against a world-fixed
            // copy -- i.e. constrain the hand frame to a frame added at its pose
            cl.add_frame(static_frame3dp("wall"), W);
            cl.system().set_pose(
                cl.index_of("wall"),
                pose3dp_from_motor(cl.system().get_pos_trafo(hand_f, 0)));
            cl.add_loop_constraint(loop_constraint3dp{hand_f, hand_b, cl.index_of("wall"),
                                                      hand_b, constraint3dp::frame});
            CHECK(cl.residual_norm() < 1e-10);
            CHECK(cl.constraint_rows() == 6);

            std::vector<value_t> lambda;
            auto const qdd = cl.joint_accelerations(&lambda);
            CHECK(lambda.size() == 6);
            for (auto v : qdd)
                CHECK(std::abs(v) < 1e-8); // welded: static

            // Passive joints carry no torque, so about EVERY joint axis the moment of the
            // distal weight lines and of the wall wrench vanishes: axis . [moment about
            // the pivot] = 0. The wall acts on the hand with the force -lambda_F at the
            // hand point and the couple -lambda_M (KKT convention: the constraint force
            // is -G^T lambda). NOT the gravity resultant reduced at the hand -- the base
            // pin carries part of the load, so the weld reaction is fixed by the six
            // axis balances, not by the force sum.
            fmt::println(
                "  weld: lambda = ({: .4f}, {: .4f}, {: .4f} | {: .4f}, {: .4f}, "
                "{: .4f})",
                lambda[0], lambda[1], lambda[2], lambda[3], lambda[4], lambda[5]);
            vec3dp const lam_F{lambda[0], lambda[1], lambda[2], 0.0};
            for (int j = 0; j < 6; ++j) {
                auto const Mj =
                    cl.system().get_pos_trafo(cl.index_of("L" + std::to_string(j)), 0);
                vec3dp const pivot = unitize(move3dp(vec3dp{-0.3, 0.0, 0.0, 1.0}, Mj));
                vec3dp const axis = move3dp((j % 2 == 0) ? ez : ey, Mj); // world axis
                bivec3dp Wg{}; // the weight lines distal of joint j
                for (int i = j; i < 6; ++i) {
                    auto const Mi = cl.system().get_pos_trafo(
                        cl.index_of("L" + std::to_string(i)), 0);
                    Wg = Wg + wdg(unitize(move3dp(O_3dp, Mi)),
                                  vec3dp{0.0, -2.0 * g, 0.0, 0.0});
                }
                bivec3dp const Mtot =
                    moment_about(pivot, Wg) - moment_about(pivot, wdg(hand, lam_F));
                value_t const r = axis.x * (Mtot.mx - lambda[3]) +
                                  axis.y * (Mtot.my - lambda[4]) +
                                  axis.z * (Mtot.mz - lambda[5]);
                fmt::println("    joint {}: axis moment balance residual = {: .2e}", j,
                             r);
                CHECK(std::abs(r) < 1e-7);
            }
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: closed_loop_system3dp - two arms welded hand to hand (D1)")
    {
        fmt::println("pga3dp: closed_loop_system3dp - weld between two MOVING frames");

        // Both sides of the weld move (the wall-weld above has no joints on its b side):
        // arm A (3R) and arm B (3R, then 4R) welded hand to hand. Exact closure by
        // construction: B is built under its own base frame W2, then W2 is placed at
        // M_handA (x) rrev(M_handB_rel) so B's hand lands on A's hand, pose and all.
        value_t const g = 9.81;
        auto const seg = make_cuboid_body(2.0, 0.6, 0.06, 0.06);
        vec3dp const ez{0.0, 0.0, 1.0, 0.0}, ey{0.0, 1.0, 0.0, 0.0};
        vec3dp const hand_b{0.3, 0.0, 0.0, 1.0}, piv_b{-0.3, 0.0, 0.0, 1.0};
        vec3dp const w{0.0, -2.0 * g, 0.0, 0.0};

        auto build = [&](int nA, std::vector<value_t> const& qA, int nB,
                         std::vector<value_t> const& qB, std::vector<size_t>& A,
                         std::vector<size_t>& B) {
            closed_loop_system3dp cl;
            cl.add_frame(static_frame3dp("W"));
            size_t parent = cl.index_of("W");
            for (int i = 0; i < nA; ++i) {
                cl.add_revolute_body(
                    static_frame3dp("A" + std::to_string(i), vec3dp{0.6, 0.0, 0.0, 1.0}),
                    seg, piv_b, (i % 2 == 0) ? ez : ey, qA[i], 0.0, parent);
                parent = cl.index_of("A" + std::to_string(i));
                A.push_back(parent);
            }
            cl.add_frame(static_frame3dp("W2"), cl.index_of("W"));
            parent = cl.index_of("W2");
            for (int i = 0; i < nB; ++i) {
                cl.add_revolute_body(
                    static_frame3dp("B" + std::to_string(i), vec3dp{0.6, 0.0, 0.0, 1.0}),
                    seg, piv_b, (i % 2 == 0) ? ey : ez, qB[i], 0.0, parent);
                parent = cl.index_of("B" + std::to_string(i));
                B.push_back(parent);
            }
            auto const M_hA = cl.system().get_pos_trafo(A.back(), 0);
            auto const M_hB = cl.system().get_pos_trafo(B.back(), cl.index_of("W2"));
            cl.system().set_pose(cl.index_of("W2"),
                                 pose3dp_from_motor(rgpr(M_hA, rrev(M_hB))));
            cl.add_loop_constraint(loop_constraint3dp{A.back(), hand_b, B.back(), hand_b,
                                                      constraint3dp::frame});
            return cl;
        };

        // -- static: 3R + 3R = 6 dof, 6 rows. The interaction wrench is pinned by the
        //    moment balance about every joint axis of BOTH arms: on A's hand the force
        //    is -lambda_F and the couple -lambda_M, on B's hand +lambda_F, +lambda_M.
        {
            std::vector<size_t> A, B;
            auto cl = build(3, {0.4, -0.7, 0.5}, 3, {0.9, -0.3, 0.6}, A, B);
            CHECK(cl.residual_norm() < 1e-12);
            std::vector<value_t> lambda;
            auto const qdd = cl.joint_accelerations(&lambda);
            for (auto v : qdd)
                CHECK(std::abs(v) < 1e-8);
            vec3dp const hand =
                unitize(move3dp(hand_b, cl.system().get_pos_trafo(A.back(), 0)));
            vec3dp const lam_F{lambda[0], lambda[1], lambda[2], 0.0};
            auto balance = [&](std::vector<size_t> const& arm, bool a_side, value_t sgn) {
                for (size_t j = 0; j < arm.size(); ++j) {
                    auto const Mj = cl.system().get_pos_trafo(arm[j], 0);
                    vec3dp const pivot = unitize(move3dp(piv_b, Mj));
                    bool const even = (j % 2 == 0);
                    vec3dp const axis =
                        move3dp(a_side ? (even ? ez : ey) : (even ? ey : ez), Mj);
                    bivec3dp Wg{};
                    for (size_t i = j; i < arm.size(); ++i)
                        Wg = Wg + wdg(unitize(move3dp(
                                          O_3dp, cl.system().get_pos_trafo(arm[i], 0))),
                                      w);
                    bivec3dp const Mt = moment_about(pivot, Wg) +
                                        sgn * moment_about(pivot, wdg(hand, lam_F));
                    value_t const r = axis.x * (Mt.mx + sgn * lambda[3]) +
                                      axis.y * (Mt.my + sgn * lambda[4]) +
                                      axis.z * (Mt.mz + sgn * lambda[5]);
                    CHECK(std::abs(r) < 1e-7);
                }
            };
            balance(A, true, -1.0);
            balance(B, false, +1.0);
            fmt::println("  3R + 3R welded: static, both arms' axis balances hold");
        }

        // -- dynamic: 3R + 4R = 7 dof, 6 rows: one dof. Energy conserved and the weld
        //    holds through a swing.
        {
            std::vector<size_t> A, B;
            auto cl = build(3, {0.4, -0.7, 0.5}, 4, {0.9, -0.3, 0.6, 0.2}, A, B);
            CHECK(cl.residual_norm() < 1e-12);
            value_t const E0 = cl.system().total_energy();
            value_t max_dE = 0.0, max_g = 0.0;
            for (int i = 0; i < 1500; ++i) {
                cl.step(1.0e-3);
                max_dE = std::max(max_dE, std::abs(cl.system().total_energy() - E0));
                max_g = std::max(max_g, cl.residual_norm());
            }
            fmt::println("  3R + 4R welded: dE/E = {:.2e}, max |g| = {:.2e}",
                         max_dE / std::abs(E0), max_g);
            CHECK(max_dE / std::abs(E0) < 1e-6);
            CHECK(max_g < 1e-9);
        }
        fmt::println("");
    }

    TEST_CASE("pga3dp: closed_loop_system3dp - one forward pass (L2b C3)")
    {
        fmt::println("pga3dp: closed_loop_system3dp - quantities on one forward pass");
        // the chain pinned at its tip, every rate nonzero. Each quantity that now reads
        // one forward pass is held against the same quantity through the public per-point
        // queries, which walk each frame to the root on their own
        closed_loop_system3dp cl;
        cl.system().set_gravity(vec3dp{0.0, 0.0, -9.81, 0.0});
        cl.add_frame(static_frame3dp("W"));
        auto const link = make_cuboid_body(1.0, 0.3, 0.05, 0.05);
        vec3dp const ax[3] = {vec3dp{0.0, 0.0, 1.0, 0.0}, vec3dp{0.0, 1.0, 0.0, 0.0},
                              vec3dp{1.0, 0.0, 0.0, 0.0}};
        size_t par = cl.index_of("W");
        for (int i = 0; i < 5; ++i) {
            std::string const nm = "L" + std::to_string(i);
            cl.add_revolute_body(static_frame3dp(nm, vec3dp{0.3, 0.0, 0.0, 1.0}), link,
                                 vec3dp{-0.15, 0.0, 0.0, 1.0}, ax[i % 3], 0.3 + 0.2 * i,
                                 0.4 - 0.3 * i, par);
            par = cl.index_of(nm);
        }
        vec3dp const tip{0.15, 0.0, 0.0, 1.0};
        vec3dp const P = unitize(move3dp(tip, cl.system().get_pos_trafo(par, 0)));
        cl.add_loop_constraint(loop_constraint3dp{par, tip, cl.index_of("W"), P,
                                                  constraint3dp::coincidence});
        auto& sys = cl.system();
        auto const rc = sys.dof_coords();
        size_t const n = rc.size();

        // (1) the centre of mass's acceleration and velocity: sum_i m_i a_i / M
        sys.sync_accelerations(); // a nonzero relative acceleration to read
        vec3dp aref{}, vref{};
        value_t Mt = 0.0;
        for (size_t i = 0; i < sys.size(); ++i) {
            value_t const mi = sys.body_props(i).mass;
            if (mi <= 0.0) continue;
            vec3dp const C = unitize(move3dp(O_3dp, sys.get_pos_trafo(i, 0)));
            aref = aref + mi * sys.point_acceleration(C, i);
            vref = vref + mi * sys.point_velocity(C, i);
            Mt += mi;
        }
        aref = aref / Mt;
        vref = vref / Mt;
        vec3dp const a = sys.centre_of_mass_acceleration(),
                     v = sys.centre_of_mass_velocity();
        value_t const e1 = std::abs(a.x - aref.x) + std::abs(a.y - aref.y) +
                           std::abs(a.z - aref.z) + std::abs(v.x - vref.x) +
                           std::abs(v.y - vref.y) + std::abs(v.z - vref.z);
        CHECK(e1 < 1.0e-12);

        // (2) the pin's rows of G: the tip's world velocity per unit rate of each
        // coordinate (the world screw where the coordinate supports the tip, else 0)
        auto const G = cl.constraint_jacobian();
        auto const cols = sys.jacobian_columns(par, /*body_form=*/false);
        value_t e2 = 0.0;
        for (size_t k = 0; k < n; ++k) {
            vec3dp const u = dynamic_system3dp::velocity_field(cols[k], P);
            e2 = std::max(e2, std::abs(G[0 * n + k] - u.x));
            e2 = std::max(e2, std::abs(G[1 * n + k] - u.y));
            e2 = std::max(e2, std::abs(G[2 * n + k] - u.z));
        }
        CHECK(e2 < 1.0e-12);

        // (3) Gdot qdot through the physics: with the constrained accelerations synced,
        // the pinned tip does not accelerate -- read by the per-point query
        cl.sync_accelerations();
        vec3dp const at = sys.point_acceleration(P, par);
        value_t const e3 = std::abs(at.x) + std::abs(at.y) + std::abs(at.z);
        CHECK(e3 < 1.0e-10);
        fmt::println(
            "  centre of mass |a - ref| + |v - ref| {:.1e}; |G - its definition| "
            "{:.1e}; the pinned tip's acceleration {:.1e}",
            e1, e2, e3);
        fmt::println("");
    }

    TEST_CASE("pga3dp: closed_loop_system3dp - the factored response (L2b C1)")
    {
        fmt::println("pga3dp: closed_loop_system3dp - dynamics_response()");
        // a chain of five revolute links whose tip is pinned to the world where it is
        // (closed by construction), every rate nonzero; `redundant` registers the pin
        // twice -- six rows of rank three, the reduced route of kkt_solve
        auto make = [](bool redundant) {
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -9.81, 0.0});
            cl.add_frame(static_frame3dp("W"));
            auto const link = make_cuboid_body(1.0, 0.3, 0.05, 0.05);
            vec3dp const ax[3] = {vec3dp{0.0, 0.0, 1.0, 0.0}, vec3dp{0.0, 1.0, 0.0, 0.0},
                                  vec3dp{1.0, 0.0, 0.0, 0.0}};
            size_t par = cl.index_of("W");
            for (int i = 0; i < 5; ++i) {
                std::string const nm = "L" + std::to_string(i);
                cl.add_revolute_body(static_frame3dp(nm, vec3dp{0.3, 0.0, 0.0, 1.0}),
                                     link, vec3dp{-0.15, 0.0, 0.0, 1.0}, ax[i % 3],
                                     0.3 + 0.2 * i, 0.4 - 0.3 * i, par);
                par = cl.index_of(nm);
            }
            vec3dp const tip{0.15, 0.0, 0.0, 1.0};
            vec3dp const P = unitize(move3dp(tip, cl.system().get_pos_trafo(par, 0)));
            loop_constraint3dp const pin{par, tip, cl.index_of("W"), P,
                                         constraint3dp::coincidence};
            cl.add_loop_constraint(pin);
            if (redundant) cl.add_loop_constraint(pin);
            return cl;
        };
        for (bool const redundant : {false, true}) {
            auto cl = make(redundant);
            auto const rc = cl.system().dof_coords();
            size_t const n = rc.size();
            std::vector<value_t> lam0;
            auto const q0 = cl.joint_accelerations(&lam0);
            auto const r = cl.dynamics_response();
            // the same system, the same arithmetic: bit for bit
            CHECK(r.qdd == q0);
            CHECK(r.lambda == lam0);
            CHECK(r.kkt.rank == 3);
            CHECK(r.kkt.m == (redundant ? 6u : 3u));
            // a unit torque on each joint in turn: the back-substitution against a full
            // re-solve with the torque registered
            value_t eq = 0.0, el = 0.0, sq = 0.0, sl = 0.0;
            for (size_t c = 0; c < n; ++c) {
                auto c2 = cl;
                c2.system().set_joint_torque(rc[c].frame,
                                             [](value_t) { return value_t(1.0); });
                std::vector<value_t> lam1;
                auto const q1 = c2.joint_accelerations(&lam1);
                std::vector<value_t> dtau(n, 0.0), dl;
                dtau[c] = 1.0;
                auto const dq = r.delta(dtau, &dl);
                for (size_t k = 0; k < n; ++k) {
                    eq = std::max(eq, std::abs(dq[k] - (q1[k] - q0[k])));
                    sq = std::max(sq, std::abs(q1[k]));
                }
                for (size_t k = 0; k < dl.size(); ++k) {
                    el = std::max(el, std::abs(dl[k] - (lam1[k] - lam0[k])));
                    sl = std::max(sl, std::abs(lam1[k]));
                }
            }
            CHECK(eq <= 1.0e-12 * std::max(value_t(1.0), sq));
            CHECK(el <= 1.0e-12 * std::max(value_t(1.0), sl));
            fmt::println(
                "  {}: {} coordinates, {} rows of rank {}; the response to a unit "
                "torque per joint against a re-solve: |dqdd| {:.1e} of {:.1f}, "
                "|dlambda| {:.1e} of {:.1f}",
                redundant ? "the pin twice" : "one pin", n, r.kkt.m, r.kkt.rank, eq, sq,
                el, sl);
        }
        fmt::println("");
    }

} // TEST_SUITE("PGA3DP: closed_loop_system3dp")

TEST_SUITE("PGA3DP: coordinate transformation")
{

    TEST_CASE("pga3dp: the inertia map is self-adjoint in the twist-momentum pairing")
    {
        // <a, I[b]> = <b, I[a]> with <Omega, P> = -rwdg(Omega, P), the pairing of twists
        // and momenta (2 T = <Omega, I[Omega]> > 0): the map is self-adjoint and positive
        // in it, as Hestenes-Sobczyk's symmetric linear function is in its inner product
        // (3-4.2b). The 6x6 storage is not a symmetric matrix -- its off-diagonal
        // blocks are antisymmetric -- and the map is not symmetric under dot either, so
        // neither can be diagonalised as it stands.
        Inertia3dp<value_t> I{};
        I += get_point_inertia(1.0, vec3dp{0.3, -0.2, 0.5, 1.0});
        I += get_point_inertia(2.0, vec3dp{-0.4, 0.6, 0.1, 1.0});
        I += get_point_inertia(0.7, vec3dp{0.2, 0.4, -0.8, 1.0});
        I += get_point_inertia(1.5, vec3dp{-0.5, -0.3, 0.3, 1.0});
        std::vector<bivec3dp> const W{
            {1.0, 0.2, -0.3, 0.4, 0.0, 0.5},   {-0.2, 0.7, 0.1, -0.3, 0.6, 0.2},
            {0.4, -0.5, 0.9, 0.1, -0.2, -0.7}, {0.0, 0.0, 1.0, 0.0, 0.0, 0.0},
            {0.0, 0.0, 0.0, 1.0, 0.0, 0.0},    {0.3, 0.3, 0.3, -0.6, 0.2, 0.1}};
        auto pairing = [](bivec3dp const& a, bivec3dp const& b) {
            return -value_t(rwdg(a, b));
        };
        value_t worst = 0.0, worst_dot = 0.0;
        for (auto const& a : W) {
            CHECK(pairing(a, I(a)) > 0.0);
            for (auto const& b : W) {
                worst = std::max(worst, std::abs(pairing(a, I(b)) - pairing(b, I(a))));
                worst_dot = std::max(
                    worst_dot, std::abs(value_t(dot(a, I(b))) - value_t(dot(b, I(a)))));
            }
        }
        CHECK(worst < 1.0e-12);
        // FALSIFICATION: the stored matrix and the map under dot are not symmetric, and a
        // perturbed entry breaks the self-adjointness
        value_t asym = 0.0;
        auto const v = I.view();
        for (size_t i = 0; i < 6; ++i)
            for (size_t j = 0; j < 6; ++j)
                asym = std::max(asym, value_t(std::abs(v[i, j] - v[j, i])));
        CHECK(asym > 0.1);
        CHECK(worst_dot > 0.1);
        auto J = I;
        J.data[1] += 0.3;
        value_t worst_j = 0.0;
        for (auto const& a : W)
            for (auto const& b : W)
                worst_j =
                    std::max(worst_j, std::abs(pairing(a, J(b)) - pairing(b, J(a))));
        CHECK(worst_j > 1.0e-3);
    }

    TEST_CASE("pga3dp: NFCM's complex momentum and velocity against the momentum and the "
              "twist")
    {
        // Hestenes' New Foundations for Classical Mechanics (NFCM) pairs a complex
        // momentum P = p + i l (7-1.25) with a complex velocity V = Xdot + i omega
        // (7-1.28): p = M Xdot the linear momentum, Xdot the velocity of the centre of
        // mass X, l the angular momentum about X, omega the angular velocity, i = e123.
        // Their scalar product carries the reverse,
        //
        //     P * V = <P^dagger V>_0 = p . Xdot + l . omega = 2 T      (7-1.29), (7-1.30)
        //
        // The library's momentum I[Omega] has p as its weight and the angular momentum
        // about the ORIGIN, l + X x p, as its bulk; the twist Omega has omega as its
        // weight and, as its bulk, the velocity of the body point at the origin,
        // Xdot - omega x X = rcmt(Omega, O_3dp). The pairing -rwdg(Omega, I[Omega]) is
        // the same number. NFCM's wrench W = F + i Gamma (7-1.26), Gamma the torque about
        // X, is wdg(X, F) + couple(dual(Gamma)): the sum of wdg(Q, f) over the forces f
        // at the points Q.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        // four point masses, their centre of mass far from the origin
        std::array<value_t, 4> const m{1.0, 2.0, 0.7, 1.5};
        vec3d const shift{2.0, -1.0, 3.0};
        std::array<vec3d, 4> const x{
            vec3d{0.3, -0.2, 0.5} + shift, vec3d{-0.4, 0.6, 0.1} + shift,
            vec3d{0.2, 0.4, -0.8} + shift, vec3d{-0.5, -0.3, 0.3} + shift};
        vec3d const omega{0.4, -0.9, 0.6};
        vec3d const vO{0.2, 0.5, -0.3}; // the velocity of the body point at the origin
        bivec3dp const Om{omega.x, omega.y, omega.z, vO.x, vO.y, vO.z};
        Inertia3dp<value_t> I{};
        for (size_t k = 0; k < 4; ++k)
            I += get_point_inertia(m[k], vec3dp(x[k], 1.0));
        bivec3dp const P = I(Om);

        // NFCM's quantities, from the masses' velocities v_k = vO + omega x x_k
        auto vel = [&](vec3d const& xk) { return vO + ega::cross(omega, xk); };
        value_t M = 0.0, T = 0.0;
        vec3d X{};
        for (size_t k = 0; k < 4; ++k) {
            M += m[k];
            X += m[k] * x[k];
            T += value_t(0.5) * m[k] * value_t(ega::dot(vel(x[k]), vel(x[k])));
        }
        X = (value_t(1.0) / M) * X;
        vec3d const Xdot = vel(X);
        vec3d const p = M * Xdot;
        vec3d l{};
        for (size_t k = 0; k < 4; ++k)
            l += m[k] * ega::cross(x[k] - X, vel(x[k]) - Xdot);

        auto rel = [](vec3d const& a, vec3d const& b) {
            return value_t(ega::nrm(a - b)) / value_t(ega::nrm(b));
        };
        // the twist's bulk is the velocity of the body point at the origin
        value_t const e_bulk =
            rel(to_vec3d(rcmt(Om, O_3dp)), Xdot - ega::cross(omega, X));
        value_t const e_cm = rel(to_vec3d(rcmt(Om, vec3dp(X, 1.0))), Xdot);
        // the momentum: weight p, bulk the angular momentum about the origin
        value_t const e_weight = rel(to_vec3d(P), p);
        vec3d const L_O = l + ega::cross(X, p);
        value_t const e_bulkP =
            value_t(ega::nrm(to_bivec3d(P) - ega::dual(L_O))) / value_t(ega::nrm(L_O));
        // the pairing, NFCM's literally: P and V as ega3d multivectors, i l = dual(l)
        mvec3d const Pc = mvec3d(p) + mvec3d(ega::dual(l));
        mvec3d const Vc = mvec3d(Xdot) + mvec3d(ega::dual(omega));
        value_t const nfcm = value_t(gr0(ega::rev(Pc) * Vc));
        value_t const lib = -value_t(rwdg(Om, P));
        value_t const e_pair = std::abs(nfcm - 2.0 * T) / (2.0 * T);
        value_t const e_pair_lib = std::abs(lib - 2.0 * T) / (2.0 * T);
        value_t const e_pair_dot =
            std::abs(value_t(ega::dot(p, Xdot) + ega::dot(l, omega)) - 2.0 * T) /
            (2.0 * T);

        // the wrench of forces f_k at the points x_k
        std::array<vec3d, 4> const f{vec3d{0.5, -0.2, 0.9}, vec3d{-1.1, 0.3, 0.2},
                                     vec3d{0.4, 0.8, -0.6}, vec3d{0.1, -0.5, -0.3}};
        bivec3dp W{};
        vec3d F{}, Gamma{};
        for (size_t k = 0; k < 4; ++k) {
            W += wdg(vec3dp(x[k], 1.0), vec3dp(f[k], 0.0));
            F += f[k];
            Gamma += ega::cross(x[k] - X, f[k]);
        }
        bivec3dp const W_nfcm =
            wdg(vec3dp(X, 1.0), vec3dp(F, 0.0)) + couple(ega::dual(Gamma));
        value_t const e_wrench = std::sqrt(value_t(hd::ga::detail::coeff_sq(W - W_nfcm)) /
                                           value_t(hd::ga::detail::coeff_sq(W)));
        // measured, relative: the bulks 2.8e-16 and 8.2e-16, the weight 1.5e-16, the
        // centre's velocity 4.8e-17, the pairings 7.2e-16 (NFCM's) and 2.4e-16
        // (-rwdg) against 2T = 29.78262, the wrench 2.6e-16
        CHECK(e_bulk < 4.0e-15);
        CHECK(e_cm < 4.0e-15);
        CHECK(e_weight < 4.0e-15);
        CHECK(e_bulkP < 4.0e-15);
        CHECK(e_pair < 4.0e-15);
        CHECK(e_pair_lib < 4.0e-15);
        CHECK(e_pair_dot < 4.0e-15);
        CHECK(e_wrench < 4.0e-15);

        // FALSIFICATION: the pairing without the reverse, <P V>_0 = p . Xdot - l . omega,
        // misses 2T (26.92 against 29.78); a twist assembled as NFCM's V, with Xdot as
        // its bulk, moves the centre of mass at the wrong velocity (1.13 of it off)
        value_t const plain = value_t(gr0(Pc * Vc));
        bivec3dp const Om_copied{omega.x, omega.y, omega.z, Xdot.x, Xdot.y, Xdot.z};
        CHECK(std::abs(plain - 2.0 * T) > 1.0);
        CHECK(rel(to_vec3d(rcmt(Om_copied, vec3dp(X, 1.0))), Xdot) > 0.5);
    }

    TEST_CASE("pga3dp: the ENU motor from its frame -- the two routes agree everywhere")
    {
        // enu_to_ecef_motor builds the motor from longitude and co-latitude; the motor of
        // the frame of enu_at, by get_motor_from_frame, must be the same motion at every
        // position -- the meridian lon = 90 deg included, where east is -e1 and the frame
        // needs a half turn (which a closed-form alignment cannot do), and the poles.
        for (double const lat_deg : {-90.0, -60.0, 0.0, 30.0, 52.5, 89.9, 90.0}) {
            for (double const lon_deg : {-180.0, -90.0, 0.0, 13.4, 90.0, 135.0, 180.0}) {
                CAPTURE(lat_deg);
                CAPTURE(lon_deg);
                geo_pos const p{deg2rad(lat_deg), deg2rad(lon_deg), 100.0};
                auto const F = enu_at(p);
                auto const M = get_motor_from_frame(geo_to_ecef(p), to_vec3d(F.east),
                                                    to_vec3d(F.north), to_vec3d(F.up));
                CHECK(is_same_motion(M, enu_to_ecef_motor(p), 1.0e-12));
            }
        }
    }

    TEST_CASE("pga3dp: coordinate transformation ECEF to ENU")
    {
        fmt::println("pga3dp: coordinate transformation ECEF to ENU");

        // ECEF: Earth-Centered, Earth-Fixed
        // -> cs rotates with earth, point fixed on earth surface has fixed coordinates
        // -> origin of cs in center of mass of earth (geocenter) at (0,0,0,1)
        // -> e1 axis (X) in equatorial plane through prime meridian (0° longitude)
        // -> e2 axis (Y) in equatorial plane 90° east of e1 (90° East longitude)
        // -> e3 axis (Z) aligns with the earth's mean rotational axis, pointing north
        //
        //
        // ENU: East-North-Up
        // -> cs local Cartesian system representing a each point on earth
        // -> e1 axis (X) points locally east
        // -> e2 axis (Y) points locally north
        // -> e3 axis (Z) points locally upwards

        // HINT 1: both systems are right handed systems
        // HINT 2: this also works directly in EGA3D if only directions are relevant

        /////////////////////////////////////////////////////////////////////////////////
        // the input form: what a user copies out of an encyclopedia entry
        /////////////////////////////////////////////////////////////////////////////////

        // the spellings a user might realistically paste in; each is only an EXAMPLE of a
        // notation, they are not all meant to name the same spot
        geo_pos_dms Berlin0 = {"52°31'12.0\"N", "13°24'36.0\"E", 35};
        geo_pos_dms Berlin1 = {"52°31'12\"N", "13°24'36\"E", 35};
        geo_pos_dms Berlin3 = {"52°31'N", "13°24'E", 35};
        geo_pos_dms Berlin4 = {"52°31' N", "13°24' E", 35};
        geo_pos_dms Berlin5 = {"52.51667N", "13.4E", 35};
        geo_pos_dms Berlin6 = {"52.15167N", "13.4E", 35};

        // nothing is parsed on construction -- the strings are kept as given, and
        // to_geo_pos() below is the one place the conversion happens
        CHECK(Berlin0.lat == "52°31'12.0\"N");
        CHECK(Berlin0.height == 35.0);

        // what the parser has to reproduce:
        //
        //     Berlin0,1  : 52°31'12" N, 13°24'36" E  (with seconds)  -> 52.52   , 13.41
        //     Berlin3,4,5: 52°31'    N, 13°24'    E  (no seconds)    -> 52.51666, 13.4
        //     Berlin6    : decimal degrees, approximate              -> 52.15167, 13.4
        //
        // dropping the 12" moves the position by ~370 m, so the first two groups differ;
        // Berlin6 is a deliberately approximate value and lands elsewhere again.

        CHECK(dms2deg(Berlin0.lat, geo_angle::latitude) ==
              doctest::Approx(52.52).epsilon(1e-12));
        CHECK(dms2deg(Berlin0.lon, geo_angle::longitude) ==
              doctest::Approx(13.41).epsilon(1e-12));

        CHECK(dms2deg(Berlin1.lat, geo_angle::latitude) == // seconds w/o decimal point
              dms2deg(Berlin0.lat, geo_angle::latitude));
        CHECK(dms2deg(Berlin1.lon, geo_angle::longitude) ==
              dms2deg(Berlin0.lon, geo_angle::longitude));

        CHECK(dms2deg(Berlin3.lat, geo_angle::latitude) ==
              doctest::Approx(52.0 + 31.0 / 60.0).epsilon(1e-12));
        CHECK(dms2deg(Berlin4.lat, geo_angle::latitude) == // blank before the letter
              dms2deg(Berlin3.lat, geo_angle::latitude));
        CHECK(dms2deg(Berlin4.lon, geo_angle::longitude) ==
              dms2deg(Berlin3.lon, geo_angle::longitude));

        // decimal degrees, no delimiter at all -- the same position as Berlin3/4 to the
        // five decimals given (~1 m)
        CHECK(dms2deg(Berlin5.lat, geo_angle::latitude) ==
              doctest::Approx(dms2deg(Berlin3.lat, geo_angle::latitude)).epsilon(1e-7));
        CHECK(dms2deg(Berlin6.lat, geo_angle::latitude) ==
              doctest::Approx(52.15167).epsilon(1e-12));
        CHECK(dms2deg(Berlin6.lon, geo_angle::longitude) ==
              doctest::Approx(13.4).epsilon(1e-12));

        // The German 'O' ("Ost") is deliberately NOT accepted -- only N/S/E/W. 'O' reads
        // as "Ouest" (= West) in French, so accepting it would silently flip the sign for
        // some users; the parser fails loudly instead of guessing.
        CHECK_THROWS_AS(dms2deg("13°24'36\"O", geo_angle::longitude),
                        std::invalid_argument);
        CHECK_THROWS_AS(dms2deg("13°24'O", geo_angle::longitude), std::invalid_argument);
        CHECK_THROWS_AS(dms2deg("13°24' O", geo_angle::longitude), std::invalid_argument);

        // signed decimal degrees are accepted as well, but not together with a
        // hemisphere letter; the hemisphere letter must match the angle asked for
        CHECK(dms2deg("-33°51'54\"", geo_angle::latitude) ==
              doctest::Approx(-(33.0 + 51.0 / 60.0 + 54.0 / 3600.0)).epsilon(1e-12));
        CHECK(dms2deg("151°12'36\"E", geo_angle::longitude) ==
              doctest::Approx(151.0 + 12.0 / 60.0 + 36.0 / 3600.0).epsilon(1e-12));
        CHECK(dms2rad("90°N", geo_angle::latitude) ==
              doctest::Approx(0.5 * pi).epsilon(1e-14));
        CHECK_THROWS_AS(dms2deg("-52°31'N", geo_angle::latitude), std::invalid_argument);
        CHECK_THROWS_AS(dms2deg("52°31'E", geo_angle::latitude), std::invalid_argument);
        CHECK_THROWS_AS(dms2deg("52°31'N", geo_angle::longitude), std::invalid_argument);
        CHECK_THROWS_AS(dms2deg("52°70'N", geo_angle::latitude), std::invalid_argument);
        CHECK_THROWS_AS(dms2deg("95°N", geo_angle::latitude), std::invalid_argument);
        CHECK_THROWS_AS(dms2deg("52'31°N", geo_angle::latitude), std::invalid_argument);
        CHECK_THROWS_AS(dms2deg("north", geo_angle::latitude), std::invalid_argument);

        /////////////////////////////////////////////////////////////////////////////////
        // the reference ellipsoid
        /////////////////////////////////////////////////////////////////////////////////

        // the radius runs from the equatorial to the polar radius, and is monotone in
        // between -- the two radii ARE the bases the shape is built on
        CHECK(wgs84.radius(0.0) == doctest::Approx(wgs84.r_equator).epsilon(1e-15));
        CHECK(wgs84.radius(0.5 * pi) == doctest::Approx(wgs84.r_pole).epsilon(1e-15));
        CHECK(wgs84.radius(deg2rad(45.0)) < wgs84.radius(deg2rad(30.0)));
        CHECK(wgs84.radius(deg2rad(60.0)) < wgs84.radius(deg2rad(45.0)));
        CHECK(wgs84.radius(deg2rad(-52.52)) == // symmetric about the equator
              doctest::Approx(wgs84.radius(deg2rad(52.52))).epsilon(1e-15));

        CHECK(wgs84.flattening() == doctest::Approx(1.0 / 298.257223563).epsilon(1e-12));
        CHECK(wgs84.e_sq() == doctest::Approx(0.00669437999014132).epsilon(1e-12));

        // geodetic vs geocentric latitude: equal at the equator and the pole, and
        // furthest apart in between (~11.5' at 45°)
        CHECK(wgs84.geocentric_lat(0.0) ==
              doctest::Approx(0.0).scale(1.0).epsilon(1e-14));
        CHECK(wgs84.geocentric_lat(0.5 * pi) == doctest::Approx(0.5 * pi).epsilon(1e-14));
        CHECK(rad2deg(deg2rad(45.0) - wgs84.geocentric_lat(deg2rad(45.0))) * 60.0 ==
              doctest::Approx(11.5).epsilon(2e-2)); // in arc minutes

        /////////////////////////////////////////////////////////////////////////////////
        // the calculation form
        /////////////////////////////////////////////////////////////////////////////////

        auto const B0 = to_geo_pos(Berlin0);

        CHECK(B0.lat == doctest::Approx(deg2rad(52.52)).epsilon(1e-14));
        CHECK(B0.lon == doctest::Approx(deg2rad(13.41)).epsilon(1e-14));
        CHECK(B0.height == 35.0); // passed through unchanged, along the normal

        // the "total radius" is derived, not stored: adding the height to the ellipsoid
        // radius is only exact ON the surface, because off it the height runs along the
        // normal rather than along the geocentric ray (0.18 mm apart already at 35 m)
        CHECK(distance_from_geocenter(B0) ==
              doctest::Approx(6364746.977026).epsilon(1e-13));
        CHECK(distance_from_geocenter(geo_pos{B0.lat, B0.lon, 0.0}) ==
              doctest::Approx(wgs84.radius(B0.lat)).epsilon(1e-13));
        CHECK(std::abs(distance_from_geocenter(B0) - (wgs84.radius(B0.lat) + B0.height)) <
              1e-3); // the naive sum, off by well under a millimetre at this height

        /////////////////////////////////////////////////////////////////////////////////
        // geodetic -> ECEF
        /////////////////////////////////////////////////////////////////////////////////

        // component-wise comparison with an EXPLICIT tolerance -- operator== compares
        // against an absolute eps, which is meaningless once coordinates are of the
        // order of the earth's radius (3.8e6 m: one ulp is already ~5e-10 m)
        //
        // NOT named `near`: on MSVC <windows.h> arrives via doctest's implementation
        // section and defines the legacy `near`/`far` memory-model keywords as EMPTY
        // macros, so `auto const near = ...` would expand to `auto const = ...`.
        auto const is_near = [](vec3dp const& a, vec3dp const& b, value_t tol) {
            return std::abs(a.x - b.x) < tol && std::abs(a.y - b.y) < tol &&
                   std::abs(a.z - b.z) < tol && std::abs(a.w - b.w) < tol;
        };

        // two positions where the ellipsoid fixes the answer analytically: on the
        // equator at the prime meridian the point is the equatorial radius, at the north
        // pole it is the polar radius
        auto const P_equ = geo_to_ecef(geo_pos{0.0, 0.0, 0.0});
        CHECK(is_near(P_equ, vec3dp{wgs84.r_equator, 0.0, 0.0, 1.0}, 1e-9));

        auto const P_pole = geo_to_ecef(geo_pos{0.5 * pi, 0.0, 0.0});
        CHECK(is_near(P_pole, vec3dp{0.0, 0.0, wgs84.r_pole, 1.0}, 1e-6));

        // Berlin0 against an independently computed reference [m] (pinned to the tenth
        // of a millimetre, i.e. ~1.5e-11 relative)
        auto const P_B0 = geo_to_ecef(B0);
        CHECK(P_B0.x == doctest::Approx(3783187.073822).epsilon(1e-11));
        CHECK(P_B0.y == doctest::Approx(901980.086455).epsilon(1e-11));
        CHECK(P_B0.z == doctest::Approx(5038246.874625).epsilon(1e-11));
        CHECK(P_B0.w == 1.0); // a point, not a direction

        CHECK(std::sqrt(P_B0.x * P_B0.x + P_B0.y * P_B0.y + P_B0.z * P_B0.z) ==
              doctest::Approx(distance_from_geocenter(B0)).epsilon(1e-13));

        // ecef_to_geo (Bowring) inverts it -- a genuine cross-check, since the two are
        // computed by different closed-form expressions
        for (auto const& p : {B0, to_geo_pos(Berlin6), geo_pos{0.0, 0.0, 0.0},
                              to_geo_pos(geo_pos_dms{"33°51'54\"S", "151°12'36\"E", 58}),
                              to_geo_pos(geo_pos_dms{"45°N", "179°54'W", 4000}),
                              geo_pos{deg2rad(89.999), deg2rad(-120.0), 4000.0}}) {
            auto const q = ecef_to_geo(geo_to_ecef(p));
            CHECK(q.lat == doctest::Approx(p.lat).scale(1.0).epsilon(1e-12));
            CHECK(q.lon == doctest::Approx(p.lon).scale(1.0).epsilon(1e-12));
            CHECK(q.height == doctest::Approx(p.height).scale(1.0).epsilon(1e-8));
        }

        /////////////////////////////////////////////////////////////////////////////////
        // the local ENU frame -- built from the geometry, and cross-checked by trig
        /////////////////////////////////////////////////////////////////////////////////

        // enu_at() derives the frame from the meridian plane N = wdg(e3, g) alone, with
        // g the ellipsoid gradient at the position: up = g, north = (g << N),
        // east = dual(N). Up is the ELLIPSOID NORMAL, i.e. the local vertical.
        auto const F = enu_at(B0);

        // the same frame written out from the angles -- an independent implementation,
        // so agreement between the two is a real cross-check, not a tautology
        auto const G = enu_basis_at(B0);

        CHECK(is_near(F.east, G.east, 1e-14));
        CHECK(is_near(F.north, G.north, 1e-14));
        CHECK(is_near(F.up, G.up, 1e-14));

        // and both against an independently computed reference
        CHECK(is_near(F.east, vec3dp{-0.231917681383160, 0.972735415753872, 0.0, 0.0},
                      1e-14));
        CHECK(is_near(
            F.north,
            vec3dp{-0.771929548448704, -0.184041937990537, 0.608484459368082, 0.0},
            1e-14));
        CHECK(is_near(
            F.up, vec3dp{0.591894383563182, 0.141118304974331, 0.793565789778978, 0.0},
            1e-14));

        // up is the ellipsoid NORMAL, not the ray from the geocenter: it is parallel to
        // the surface gradient 2*(x/a^2, y/a^2, z/b^2) at the foot point ...
        {
            auto const S = geo_to_ecef(geo_pos{B0.lat, B0.lon, 0.0});
            auto const aa = wgs84.r_equator * wgs84.r_equator;
            auto const bb = wgs84.r_pole * wgs84.r_pole;
            CHECK(is_congruent(vec3dp{S.x / aa, S.y / aa, S.z / bb, 0.0}, F.up));
        }

        // ... and it is measurably NOT the station ray -- 11.2' apart at this latitude,
        // which is the whole reason the normal is the one used in practice
        {
            auto const ray = vec3dp{P_B0.x, P_B0.y, P_B0.z, 0.0};
            auto const r = std::sqrt(ray.x * ray.x + ray.y * ray.y + ray.z * ray.z);
            auto const cos_a = (ray.x * F.up.x + ray.y * F.up.y + ray.z * F.up.z) / r;
            auto const arcmin = rad2deg(std::acos(std::min(1.0, cos_a))) * 60.0;
            CHECK(arcmin == doctest::Approx(11.2).epsilon(2e-2));
        }

        // taking the gradient AT the position instead of at its foot point is exact on
        // the surface, and drifts only slowly with height (see enu_at)
        {
            auto const p0 = geo_pos{B0.lat, B0.lon, 0.0};
            CHECK(is_near(enu_at(geo_to_ecef(p0)).up, enu_basis_at(p0).up, 1e-15));

            auto const p1 = geo_pos{B0.lat, B0.lon, 1000.0};
            CHECK(is_near(enu_at(geo_to_ecef(p1)).up, enu_basis_at(p1).up, 1e-6));
            CHECK(!is_near(enu_at(geo_to_ecef(p1)).up, enu_basis_at(p1).up, 1e-9));
        }

        // orthonormal and right-handed: east x north = up (the EGA3D cross product,
        // reachable here because only directions are involved -- HINT 2 above)
        auto const e3d = vec3d{F.east.x, F.east.y, F.east.z};
        auto const n3d = vec3d{F.north.x, F.north.y, F.north.z};
        auto const u3d = vec3d{F.up.x, F.up.y, F.up.z};
        CHECK(nrm(e3d) == doctest::Approx(1.0).epsilon(1e-14));
        CHECK(nrm(n3d) == doctest::Approx(1.0).epsilon(1e-14));
        CHECK(nrm(u3d) == doctest::Approx(1.0).epsilon(1e-14));
        CHECK(value_t(dot(e3d, n3d)) == doctest::Approx(0.0).scale(1.0).epsilon(1e-14));
        CHECK(value_t(dot(n3d, u3d)) == doctest::Approx(0.0).scale(1.0).epsilon(1e-14));
        CHECK(value_t(dot(u3d, e3d)) == doctest::Approx(0.0).scale(1.0).epsilon(1e-14));
        CHECK(cross(e3d, n3d) == u3d);

        // The frame must hold up over the whole latitude range, not just at the one
        // station pinned above. The degeneracy guards are the fragile part: the gradient
        // carries a 1/a^2 factor, so a guard written against an absolute eps starts
        // rejecting perfectly ordinary high-latitude positions long before the pole.
        // Swept on the surface, where the gradient IS the normal, so the two forms may be
        // held to full precision (off the surface they part by the documented drift --
        // checked separately above).
        for (int i = -89; i <= 89; ++i) {
            auto const p = geo_pos{deg2rad(double(i)), deg2rad(0.37 * double(i)), 0.0};
            auto const Fi = enu_at(geo_to_ecef(p));
            auto const Gi = enu_basis_at(p);
            CHECK(is_near(Fi.east, Gi.east, 1e-13));
            CHECK(is_near(Fi.north, Gi.north, 1e-13));
            CHECK(is_near(Fi.up, Gi.up, 1e-13));
        }

        // The MOTOR is what every later transformation runs on, and so far it has only
        // been exercised at one northern station. The frame sweep above cannot cover it:
        // a wrong sign in Rz(lon + 90°) or Rx(90° - lat) lives in enu_to_ecef_motor
        // alone. So sweep the motor against the frame over both hemispheres and all four
        // longitude quadrants -- if the two agree everywhere, no sign is left to guess.
        // the poles are included: the geo_pos overload has no degenerate case, since it
        // builds the meridian plane from the longitude rather than from the position
        for (int ilat = -90; ilat <= 90; ilat += 5) {
            for (int ilon = -180; ilon < 180; ilon += 15) {

                auto const p =
                    geo_pos{deg2rad(double(ilat)), deg2rad(double(ilon)), 250.0};
                auto const Mi = enu_to_ecef_motor(p);
                auto const Fi = enu_basis_at(p);

                CHECK(is_near(move3dp(x_dir_3dp, Mi), Fi.east, 1e-13));
                CHECK(is_near(move3dp(y_dir_3dp, Mi), Fi.north, 1e-13));
                CHECK(is_near(move3dp(z_dir_3dp, Mi), Fi.up, 1e-13));

                // the GA construction agrees with both, poles included
                auto const Gi = enu_at(p);
                CHECK(is_near(Gi.east, Fi.east, 1e-13));
                CHECK(is_near(Gi.north, Fi.north, 1e-13));
                CHECK(is_near(Gi.up, Fi.up, 1e-13));

                // the motor puts the ENU origin on the station ...
                CHECK(is_near(unitize(move3dp(O_3dp, Mi)), geo_to_ecef(p), 1e-6));
                // ... and its inverse brings the station back to the ENU origin
                CHECK(is_near(unitize(move3dp(geo_to_ecef(p), rrev(Mi))), O_3dp, 1e-6));
            }
        }

        // AT THE POLE only one axis is determined. Up is the polar axis, but every
        // horizontal direction is south (north pole), so the frame is free to rotate
        // about up -- and the right-hand rule cannot close that gap, since it fixes the
        // third axis only once a horizontal one is given. Which frame comes out is
        // therefore a matter of WHICH MERIDIAN the pole is approached along, and the two
        // overloads differ in what they can know about it:
        {
            // a geo_pos names a meridian, so the frame follows it continuously ...
            for (auto const lon_deg : {0.0, 45.0, 90.0, -90.0, 180.0}) {
                auto const at_pole = geo_pos{0.5 * pi, deg2rad(lon_deg), 0.0};
                auto const nearly = geo_pos{deg2rad(89.999999), deg2rad(lon_deg), 0.0};

                CHECK(is_near(enu_at(at_pole).east, enu_at(nearly).east, 1e-7));
                CHECK(is_near(enu_at(at_pole).north, enu_at(nearly).north, 1e-7));
                CHECK(is_near(enu_at(at_pole).up, vec3dp{0.0, 0.0, 1.0, 0.0}, 1e-13));

                // still an orthonormal right-handed triad, exactly at the pole
                auto const Fp = enu_at(at_pole);
                CHECK(cross(vec3d{Fp.east.x, Fp.east.y, Fp.east.z},
                            vec3d{Fp.north.x, Fp.north.y, Fp.north.z}) ==
                      vec3d{Fp.up.x, Fp.up.y, Fp.up.z});
            }

            // ... whereas a bare ECEF point on the axis carries no longitude, so the
            // prime meridian is taken by convention -- the same choice ecef_to_geo makes
            // when it reports lon == 0 there
            auto const F_np = enu_at(P_pole);
            CHECK(is_near(F_np.east, vec3dp{0.0, 1.0, 0.0, 0.0}, 1e-13));   // +e2
            CHECK(is_near(F_np.north, vec3dp{-1.0, 0.0, 0.0, 0.0}, 1e-13)); // -e1
            CHECK(is_near(F_np.up, vec3dp{0.0, 0.0, 1.0, 0.0}, 1e-13));     // +e3
            CHECK(is_near(F_np.east, enu_at(geo_pos{0.5 * pi, 0.0, 0.0}).east, 1e-13));

            auto const F_sp = enu_at(geo_to_ecef(geo_pos{-0.5 * pi, 0.0, 0.0}));
            CHECK(is_near(F_sp.east, vec3dp{0.0, 1.0, 0.0, 0.0}, 1e-13));  // +e2
            CHECK(is_near(F_sp.north, vec3dp{1.0, 0.0, 0.0, 0.0}, 1e-13)); // +e1
            CHECK(is_near(F_sp.up, vec3dp{0.0, 0.0, -1.0, 0.0}, 1e-13));   // -e3
        }

        // enu_motor_at(): the motor for a station given as an ECEF point. It must agree
        // with the geo_pos form everywhere -- including lon = 90 deg, where the tempting
        // "build the motor by aligning the reference frame onto the local one"
        // construction collapses (that rotation is by pi there, so its axis is
        // undetermined). See the note at enu_motor_at.
        for (int ilat = -80; ilat <= 80; ilat += 10) {
            for (int ilon = -180; ilon < 180; ilon += 15) {
                auto const p =
                    geo_pos{deg2rad(double(ilat)), deg2rad(double(ilon)), 250.0};
                auto const Mp = enu_motor_at(geo_to_ecef(p));
                CHECK(is_same_motion(Mp, enu_to_ecef_motor(p), 1e-9));
            }
        }

        // The poles are excluded above on purpose, and this is the reason: a point ON
        // the axis carries no longitude, so the point-based form can only produce the
        // prime-meridian frame -- the same convention enu_at(vec3dp) takes, and the same
        // one ecef_to_geo takes when it reports lon == 0 there. It therefore agrees with
        // the geo_pos form only for a station whose longitude IS zero.
        for (auto const lat : {0.5 * pi, -0.5 * pi}) {
            auto const at_zero = geo_pos{lat, 0.0, 250.0};
            CHECK(is_same_motion(enu_motor_at(geo_to_ecef(at_zero)),
                                 enu_to_ecef_motor(at_zero), 1e-9));

            auto const at_90 = geo_pos{lat, 0.5 * pi, 250.0};
            CHECK(!is_same_motion(enu_motor_at(geo_to_ecef(at_90)),
                                  enu_to_ecef_motor(at_90), 1e-9));
            // ... and what it does produce is the lon == 0 motor
            CHECK(is_same_motion(enu_motor_at(geo_to_ecef(at_90)),
                                 enu_to_ecef_motor(at_zero), 1e-9));
        }

        /////////////////////////////////////////////////////////////////////////////////
        // the height datum: a quoted elevation is orthometric, geo_pos is ellipsoidal
        /////////////////////////////////////////////////////////////////////////////////

        {
            geo_pos_dms const town = {"52°31'12\"N", "13°24'36\"E", 35};

            // an illustrative undulation for central Europe [m]; the real field is
            // measured and depends on longitude too, which is why it is supplied
            value_t const N_geoid = 45.0;
            auto const plain = to_geo_pos(town);
            auto const corrected = to_geo_pos(town, N_geoid);

            // h = H + N: only the height moves, the angles are untouched, so the local
            // frame's orientation is unaffected
            CHECK(corrected.height == doctest::Approx(35.0 + N_geoid).epsilon(1e-14));
            CHECK(corrected.lat == plain.lat);
            CHECK(corrected.lon == plain.lon);
            CHECK(is_near(enu_at(corrected).up, enu_at(plain).up, 1e-15));
            CHECK(is_near(enu_at(corrected).east, enu_at(plain).east, 1e-15));

            // and the position moves by exactly N along the local vertical -- which is
            // what "measured along the ellipsoid normal" means
            auto const P0 = geo_to_ecef(plain);
            auto const P1 = geo_to_ecef(corrected);
            auto const up = enu_at(plain).up;
            CHECK(is_near(P1,
                          vec3dp{P0.x + N_geoid * up.x, P0.y + N_geoid * up.y,
                                 P0.z + N_geoid * up.z, 1.0},
                          1e-6));

            // read back in the uncorrected station's own ENU frame it is straight up
            auto const q = unitize(move3dp(P1, rrev(enu_to_ecef_motor(plain))));
            CHECK(is_near(q, vec3dp{0.0, 0.0, N_geoid, 1.0}, 1e-6));

            // the default really is zero, i.e. the quoted number passes through
            CHECK(plain.height == 35.0);
        }

        // The geocenter is the one case that CANNOT be resolved by a convention: there
        // is no local vertical there either, so no axis of the frame is determined -- a
        // different situation from the pole, where one axis survives. It stays a throw.
        CHECK_THROWS_AS(enu_at(vec3dp{0.0, 0.0, 0.0, 1.0}), std::invalid_argument);

        /////////////////////////////////////////////////////////////////////////////////
        // the ECEF <-> ENU motor
        /////////////////////////////////////////////////////////////////////////////////

        // the motor must reproduce that frame: it takes the ENU origin to the station
        // point and the ENU axis directions to east/north/up
        auto const M = enu_to_ecef_motor(B0);

        // 1e-6 m = one micrometre, i.e. ~1.5e-13 relative on the earth's radius and
        // roughly 3 ulp of the coordinates involved
        CHECK(is_near(unitize(move3dp(O_3dp, M)), P_B0, 1e-6));
        CHECK(is_near(move3dp(x_dir_3dp, M), F.east, 1e-14));
        CHECK(is_near(move3dp(y_dir_3dp, M), F.north, 1e-14));
        CHECK(is_near(move3dp(z_dir_3dp, M), F.up, 1e-14));

        // and the inverse direction ECEF -> ENU is rrev(M)
        auto const M_inv = rrev(M);

        // the station is the ENU origin
        CHECK(is_near(unitize(move3dp(P_B0, M_inv)), O_3dp, 1e-6));

        // a point 100 m straight up over the station has ENU coordinates (0, 0, 100)
        auto const P_up = vec3dp{P_B0.x + 100.0 * F.up.x, P_B0.y + 100.0 * F.up.y,
                                 P_B0.z + 100.0 * F.up.z, 1.0};
        CHECK(is_near(unitize(move3dp(P_up, M_inv)), vec3dp{0.0, 0.0, 100.0, 1.0}, 1e-6));

        // the same station quoted 100 m higher sits at the same ENU spot -- this is the
        // height being measured along the ellipsoid normal, i.e. along ENU's up
        CHECK(
            is_near(unitize(move3dp(
                        geo_to_ecef(geo_pos{B0.lat, B0.lon, B0.height + 100.0}), M_inv)),
                    vec3dp{0.0, 0.0, 100.0, 1.0}, 1e-6));

        /////////////////////////////////////////////////////////////////////////////////
        // a second station seen from the first
        /////////////////////////////////////////////////////////////////////////////////

        // a rigid motion preserves distances: the ENU coordinates of a second station
        // must have the same length as the ECEF chord between the two stations
        {
            geo_pos_dms Madrid_dms = {"40°25'N", "3°43'W", 650};
            auto const Madrid = to_geo_pos(Madrid_dms);
            auto const P_M = geo_to_ecef(Madrid);
            auto const Q_M = unitize(move3dp(P_M, M_inv)); // Madrid in Berlin's ENU

            auto const dx = P_M.x - P_B0.x;
            auto const dy = P_M.y - P_B0.y;
            auto const dz = P_M.z - P_B0.z;
            auto const chord = std::sqrt(dx * dx + dy * dy + dz * dz);

            CHECK(std::sqrt(Q_M.x * Q_M.x + Q_M.y * Q_M.y + Q_M.z * Q_M.z) ==
                  doctest::Approx(chord).epsilon(1e-12));

            // Madrid is south-west of Berlin and, being far around the curve, well below
            // the local horizon plane
            CHECK(Q_M.x < 0.0); // west
            CHECK(Q_M.y < 0.0); // south
            CHECK(Q_M.z < 0.0); // below the local horizon plane

            fmt::println("   Madrid seen from Berlin in ENU: ({:.1f}, {:.1f}, {:.1f}) m,"
                         " chord = {:.1f} m",
                         Q_M.x, Q_M.y, Q_M.z, chord);
        }

        /////////////////////////////////////////////////////////////////////////////////
        // the types print
        /////////////////////////////////////////////////////////////////////////////////

        CHECK(fmt::format("{}", Berlin0) ==
              "geo_pos_dms(lat = 52°31'12.0\"N, lon = 13°24'36.0\"E, height = 35 m)");
        CHECK(fmt::format("{:.3f}", wgs84) ==
              "ellipsoid(r_equator = 6378137.000, r_pole = 6356752.314)");
        CHECK(fmt::format("{:.4f}", B0) ==
              "geo_pos(lat = 0.9166 rad, lon = 0.2340 rad, height = 35.0000 m)");
        CHECK(fmt::format("{:.3f}", F).starts_with("enu_frame(east = Vec3dp("));

        fmt::println("   {}", Berlin0);
        fmt::println("   {:.6f}", B0);
        fmt::println("   {:.6f}", F);

        fmt::println("");
    }


    /////////////////////////////////////////////////////////////////////////////////////
    // Satellites seen from the ground: ECEF and the two local ENU frames
    /////////////////////////////////////////////////////////////////////////////////////
    //
    // ORBIT MODEL (stated up front, because it fixes every number below).
    //
    // Each orbit is treated as a CIRCLE FIXED IN ECEF, sampled geometrically at 60 points
    // around it. The earth is not advanced between samples: the sweep walks the orbit's
    // geometry, it is not a time history. That is what makes the sweep useful for
    // catching sign errors -- it visits all 60 orientations of every orbit -- and it is
    // why the polar satellite stays in the lon = 0° plane throughout, as specified.
    //
    // The VELOCITY at each sampled point is nevertheless the physical one. A body on a
    // circular orbit of radius r runs at the mean motion n = sqrt(mu/r^3) in the
    // INERTIAL frame, so its ECEF velocity carries the frame-rotation term:
    //
    //     v_inertial = n * (h x p)                h = orbit normal, p = position
    //     v_ecef     = v_inertial - omega x p     omega = earth rotation rate about e3
    //
    // Equivalently the whole configuration rotates rigidly in ECEF at
    //
    //     Omega_ecef = n * h - omega * e3
    //
    // which is the form the frame-tree block below hands to kinematic_system3dp.
    //
    // Two consequences worth watching, both asserted below:
    //
    // - the geostationary ring has n == omega, so v_ecef vanishes at EVERY sampled point
    // --
    //   the satellite stands still over the ground, which is the definition;
    // - the polar satellite's POSITION stays in the lon = 0° plane while its ECEF
    // VELOCITY
    //   does not: the earth turning underneath adds a westward component. A real polar
    //   orbit would precess out of that plane over time; here the earth is frozen, so the
    //   plane is the orbit's orientation at the sampled instant.
    //
    // The satellite body frame is as specified: x along the flight direction, z towards
    // the geocenter (nadir), y completing a right-handed triad, i.e. y = z x x. "Flight
    // direction" is the INERTIAL velocity -- for the geostationary satellite the ECEF
    // velocity is zero and would not define a direction at all.
    /////////////////////////////////////////////////////////////////////////////////////

    // WGS84 gravitational parameter and earth rotation rate
    inline value_t const mu_earth = 3.986004418e14;  // [m^3/s^2]
    inline value_t const omega_earth = 7.2921150e-5; // [rad/s]

    // a circular orbit as an earth-fixed circle: the plane is spanned by the orthonormal
    // pair (u0, u1) and the body runs from u0 towards u1
    struct circular_orbit {
        value_t r;    // radius from the geocenter [m]
        vec3d u0, u1; // orthonormal spanning pair, motion runs u0 -> u1
        value_t n;    // mean motion [rad/s]
    };

    inline circular_orbit make_orbit(value_t r, vec3d const& u0, vec3d const& u1)
    {
        return circular_orbit{r, u0, u1, std::sqrt(mu_earth / (r * r * r))};
    }

    // full state at orbit angle t, plus the body frame (x = flight, z = nadir, y = z x x)
    struct sat_state {
        vec3dp pos;        // ECEF position (w = 1)
        vec3dp v_ecef;     // ECEF velocity (w = 0)
        vec3dp v_in;       // inertial velocity (w = 0)
        vec3dp bx, by, bz; // body axes in ECEF (w = 0)
        vec3dp Omega;      // ECEF angular velocity of the whole configuration (w = 0)
    };

    inline vec3dp as_dir(vec3d const& d) { return vec3dp{d.x, d.y, d.z, 0.0}; }
    inline vec3d as_vec3d(vec3dp const& d) { return vec3d{d.x, d.y, d.z}; }

    inline sat_state state_at(circular_orbit const& o, value_t t)
    {
        auto const c = std::cos(t);
        auto const s = std::sin(t);

        auto const p = o.r * (c * o.u0 + s * o.u1);
        auto const vi = (o.n * o.r) * (-s * o.u0 + c * o.u1);

        // the frame-rotation term: omega x p with omega = omega_earth * e3
        auto const wxp = cross(omega_earth * e3_3d, p);

        auto const bz = normalize(-p); // nadir
        auto const bx = normalize(vi); // flight direction (inertial)
        auto const by = cross(bz, bx); // right-handed completion

        auto const h = cross(o.u0, o.u1);              // orbit normal
        auto const Om = o.n * h - omega_earth * e3_3d; // ECEF angular velocity

        return sat_state{vec3dp{p.x, p.y, p.z, 1.0},
                         as_dir(vi - wxp),
                         as_dir(vi),
                         as_dir(bx),
                         as_dir(by),
                         as_dir(bz),
                         as_dir(Om)};
    }

    // look angles of a satellite read straight off its ENU coordinates
    inline value_t elevation_deg(vec3dp const& q)
    {
        return rad2deg(std::asin(q.z / std::sqrt(q.x * q.x + q.y * q.y + q.z * q.z)));
    }

    inline value_t azimuth_deg(vec3dp const& q)
    {
        auto const a = rad2deg(std::atan2(q.x, q.y)); // from north, towards east
        return (a < 0.0) ? a + 360.0 : a;
    }

    // The body->parent motor of a frame given by its origin and two of its axes: rotate
    // e1 onto ex, then turn about ex until e2 lands on ey, then translate out to the
    // origin. Both steps are ordinary get_motor() rotations about a line through the
    // origin.
    inline mvec3dp_e motor_from_frame(vec3dp const& origin, vec3d const& ex,
                                      vec3d const& ey)
    {
        auto const line_through_origin = [](vec3d const& d) {
            return wdg(O_3dp, vec3dp{d.x, d.y, d.z, 0.0});
        };

        // step 1: e1 -> ex
        mvec3dp_e R1 = I_3dp_mv_e;
        auto const c1 = cross(e1_3d, ex);
        if (nrm_sq(c1) > eps) {
            R1 = get_motor(line_through_origin(normalize(c1)), angle(e1_3d, ex));
        }
        else if (dot(e1_3d, ex) < 0.0) { // antiparallel: any perpendicular axis will do
            R1 = get_motor(line_through_origin(e3_3d), pi);
        }

        // step 2: turn about ex until the carried e2 lands on ey (signed angle about ex)
        auto const y1 = as_vec3d(move3dp(y_dir_3dp, R1));
        auto const R2 =
            get_motor(line_through_origin(ex),
                      std::atan2(value_t(dot(cross(y1, ey), ex)), value_t(dot(y1, ey))));

        auto const T = get_motor(vec3dp{origin.x, origin.y, origin.z, 0.0});
        return rgpr(T, rgpr(R2, R1)); // rotate first, then translate
    }

    // the three orbits, shared by both blocks below
    inline std::vector<std::pair<char const*, circular_orbit>> the_orbits()
    {
        value_t const r_leo = wgs84.r_equator + 360.0e3;

        // the geostationary radius follows from the definition n == omega_earth, giving a
        // height of ~35786 km ("about 36000 km")
        value_t const r_geo = std::cbrt(mu_earth / (omega_earth * omega_earth));

        return {
            // 1) equatorial, eastward, currently at lon 0: the circle runs e1 -> e2
            {"LEO equatorial 360 km", make_orbit(r_leo, e1_3d, e2_3d)},
            // 2) geostationary, same plane and sense, at the geostationary radius
            {"geostationary 35786 km", make_orbit(r_geo, e1_3d, e2_3d)},
            // 3) polar, in the plane containing lon 0° (the ECEF e1-e3 plane), running
            //    north over lon 0: the circle runs e1 -> e3
            {"LEO polar 360 km", make_orbit(r_leo, e1_3d, e3_3d)}};
    }

    inline size_t const n_samples = 60;


    TEST_CASE("pga3dp: satellites in ECEF and local ENU -- direct transformation")
    {
        fmt::println("pga3dp: satellites in ECEF and local ENU -- direct transformation");

        auto const Berlin = to_geo_pos(geo_pos_dms{"52°31'12\"N", "13°24'36\"E", 35});
        auto const Madrid = to_geo_pos(geo_pos_dms{"40°25'N", "3°43'W", 650});

        auto const M_B = enu_to_ecef_motor(Berlin); // Berlin ENU -> ECEF
        auto const M_M = enu_to_ecef_motor(Madrid); // Madrid ENU -> ECEF
        auto const B_inv = rrev(M_B);               // ECEF -> Berlin ENU
        auto const M_inv = rrev(M_M);               // ECEF -> Madrid ENU

        auto const P_B = geo_to_ecef(Berlin);
        auto const P_M = geo_to_ecef(Madrid);

        auto const orbits = the_orbits();

        value_t const r_leo = orbits[0].second.r;
        value_t const r_geo = orbits[1].second.r;

        CHECK(r_leo == doctest::Approx(6738137.0).epsilon(1e-15));
        CHECK(r_geo == doctest::Approx(42164172.931157).epsilon(1e-12));
        CHECK((r_geo - wgs84.r_equator) / 1000.0 ==
              doctest::Approx(35786.036).epsilon(1e-6)); // ~36000 km, as specified
        CHECK(orbits[1].second.n == doctest::Approx(omega_earth).epsilon(1e-12));
        CHECK(orbits[0].second.n * r_leo == doctest::Approx(7691.286152).epsilon(1e-10));

        // ---- the sweep: 60 points around each orbit -----------------------------------

        for (auto const& [name, orbit] : orbits) {

            for (size_t k = 0; k < n_samples; ++k) {

                value_t const t = 2.0 * pi * double(k) / double(n_samples);
                auto const S = state_at(orbit, t);

                // ---- the body frame is a right-handed orthonormal triad ---------------
                auto const bx = as_vec3d(S.bx), by = as_vec3d(S.by), bz = as_vec3d(S.bz);
                CHECK(nrm(bx) == doctest::Approx(1.0).epsilon(1e-14));
                CHECK(nrm(by) == doctest::Approx(1.0).epsilon(1e-14));
                CHECK(nrm(bz) == doctest::Approx(1.0).epsilon(1e-14));
                CHECK(value_t(dot(bx, by)) ==
                      doctest::Approx(0.0).scale(1.0).epsilon(1e-14));
                CHECK(value_t(dot(by, bz)) ==
                      doctest::Approx(0.0).scale(1.0).epsilon(1e-14));
                CHECK(value_t(dot(bz, bx)) ==
                      doctest::Approx(0.0).scale(1.0).epsilon(1e-14));
                CHECK(cross(bx, by) == bz); // right-handed

                // z points at the geocenter, x is perpendicular to the radius (circular)
                CHECK(is_congruent(S.bz, vec3dp{-S.pos.x, -S.pos.y, -S.pos.z, 0.0}));
                CHECK(value_t(dot(bx, vec3d{S.pos.x, S.pos.y, S.pos.z})) ==
                      doctest::Approx(0.0).scale(orbit.r).epsilon(1e-14));

                // the rigid ECEF rotation reproduces the velocity: v = Omega x p
                CHECK(value_t(bulk_nrm(S.v_ecef - as_dir(cross(as_vec3d(S.Omega),
                                                               vec3d{S.pos.x, S.pos.y,
                                                                     S.pos.z})))) < 1e-8);

                // ---- transformation into the two local frames -------------------------
                auto const qB = unitize(move3dp(S.pos, B_inv)); // position in Berlin ENU
                auto const qM = unitize(move3dp(S.pos, M_inv)); // position in Madrid ENU

                auto const vB = move3dp(S.v_ecef, B_inv); // velocity in Berlin ENU
                auto const vM = move3dp(S.v_ecef, M_inv); // velocity in Madrid ENU

                // ECEF and both ENU frames are earth-fixed and differ by a rigid motion,
                // so the speed is the SAME number in all three systems
                CHECK(value_t(bulk_nrm(vB)) ==
                      doctest::Approx(value_t(bulk_nrm(S.v_ecef)))
                          .scale(1.0)
                          .epsilon(1e-11));
                CHECK(value_t(bulk_nrm(vM)) ==
                      doctest::Approx(value_t(bulk_nrm(S.v_ecef)))
                          .scale(1.0)
                          .epsilon(1e-11));

                // ... and so is the distance from each station to the satellite
                auto const d_ecef = [&](vec3dp const& S0) {
                    return std::sqrt((S.pos.x - S0.x) * (S.pos.x - S0.x) +
                                     (S.pos.y - S0.y) * (S.pos.y - S0.y) +
                                     (S.pos.z - S0.z) * (S.pos.z - S0.z));
                };
                CHECK(value_t(bulk_nrm(qB)) ==
                      doctest::Approx(d_ecef(P_B)).epsilon(1e-11));
                CHECK(value_t(bulk_nrm(qM)) ==
                      doctest::Approx(d_ecef(P_M)).epsilon(1e-11));

                // the body axes carry over as directions (rotation only, length kept)
                CHECK(value_t(bulk_nrm(move3dp(S.bx, B_inv))) ==
                      doctest::Approx(1.0).epsilon(1e-13));
                CHECK(cross(as_vec3d(move3dp(S.bx, B_inv)),
                            as_vec3d(move3dp(S.by, B_inv))) ==
                      as_vec3d(move3dp(S.bz, B_inv))); // still right-handed locally

                // round trip back to ECEF
                CHECK(std::abs(unitize(move3dp(qB, M_B)).x - S.pos.x) < 1e-6);
                CHECK(std::abs(unitize(move3dp(qB, M_B)).z - S.pos.z) < 1e-6);
            }
        }

        // ---- per-orbit invariants that make the sweep worth running
        // --------------------

        for (size_t k = 0; k < n_samples; ++k) {

            value_t const t = 2.0 * pi * double(k) / double(n_samples);

            // 1) equatorial: stays in the equatorial plane, purely eastward ground track
            // at
            //    the ground-relative speed (n - omega) * r
            auto const S1 = state_at(orbits[0].second, t);
            CHECK(std::abs(S1.pos.z) < 1e-6);
            CHECK(std::abs(S1.v_ecef.z) < 1e-9);
            CHECK(value_t(bulk_nrm(S1.v_ecef)) ==
                  doctest::Approx((orbits[0].second.n - omega_earth) * r_leo)
                      .epsilon(1e-11));
            CHECK(value_t(bulk_nrm(S1.v_ecef)) ==
                  doctest::Approx(7199.933453).epsilon(1e-10));

            // 2) geostationary: motionless over the ground at EVERY sampled point -- the
            //    inertial orbital motion is exactly cancelled by the earth's rotation
            auto const S2 = state_at(orbits[1].second, t);
            CHECK(value_t(bulk_nrm(S2.v_ecef)) < 1e-8);
            CHECK(value_t(bulk_nrm(S2.v_in)) ==
                  doctest::Approx(3074.659979).epsilon(1e-10));
            CHECK(std::abs(S2.pos.z) < 1e-6); // equatorial

            // 3) polar: the POSITION stays in the lon 0° plane (y == 0) ...
            auto const S3 = state_at(orbits[2].second, t);
            CHECK(std::abs(S3.pos.y) < 1e-6);

            //    ... while the ECEF VELOCITY leaves it: the earth turning eastward under
            //    the orbit shows up as a westward component -omega * x
            CHECK(S3.v_ecef.y == doctest::Approx(-omega_earth * S3.pos.x).epsilon(1e-10));
            CHECK(value_t(bulk_nrm(S3.v_in)) ==
                  doctest::Approx(7691.286152).epsilon(1e-10));

            // over the poles the radius is parallel to the earth's axis, so the rotation
            // term vanishes and the ECEF speed equals the inertial one
            if (std::abs(S3.pos.x) < 1e-6) {
                CHECK(value_t(bulk_nrm(S3.v_ecef)) ==
                      doctest::Approx(value_t(bulk_nrm(S3.v_in))).epsilon(1e-11));
            }
        }

        // ---- the geostationary look angles, against an independent reference
        // ------------

        {
            auto const S = state_at(orbits[1].second, 0.0); // at lon 0°
            auto const qB = unitize(move3dp(S.pos, B_inv));
            auto const qM = unitize(move3dp(S.pos, M_inv));

            // classic spherical-earth formula for a geostationary look angle:
            //     el = atan((cos(gamma) - Re/r) / sin(gamma)),
            //     cos(gamma) = cos(lat) cos(lon_sat - lon_station)
            // It ignores the flattening, so it agrees only to a few hundredths of a
            // degree
            // -- which is precisely why it is an independent check on the ellipsoidal
            // result.
            auto const el_spherical = [&](geo_pos const& g) {
                auto const cg = std::cos(g.lat) * std::cos(0.0 - g.lon);
                auto const gamma = std::acos(cg);
                return rad2deg(
                    std::atan((cg - wgs84.r_equator / r_geo) / std::sin(gamma)));
            };

            CHECK(elevation_deg(qB) == doctest::Approx(28.6956).epsilon(1e-5));
            CHECK(azimuth_deg(qB) == doctest::Approx(196.7323).epsilon(1e-5));
            CHECK(elevation_deg(qB) ==
                  doctest::Approx(el_spherical(Berlin)).epsilon(2e-3));

            CHECK(elevation_deg(qM) == doctest::Approx(43.1320).epsilon(1e-5));
            CHECK(azimuth_deg(qM) == doctest::Approx(174.2741).epsilon(1e-5));
            CHECK(elevation_deg(qM) ==
                  doctest::Approx(el_spherical(Madrid)).epsilon(2e-3));

            // Both stations so far are NORTHERN, where a geostationary satellite always
            // sits to the south -- so a flipped north axis would show up merely as an
            // azimuth mirrored about due south, and both stations would agree on the lie.
            // Southern and equatorial stations break that symmetry: the same satellite is
            // then to the NORTH, and near the equator the north component is what almost
            // the whole azimuth is made of.
            {
                struct station {
                    char const* name;
                    geo_pos_dms pos;
                    value_t el, az; // independently computed reference [deg]
                    bool visible;   // is it above this station's horizon?
                };

                std::vector<station> const southern{
                    // southern, east of Greenwich: the satellite sits to the north-WEST
                    {"Cape Town",
                     {"33°55'S", "18°25'E", 25},
                     45.920953204,
                     329.150962372,
                     true},
                    // 0.2° south of the equator and 78° west, at 2850 m: almost due EAST
                    // and barely above the horizon
                    {"Quito",
                     {"0°13'S", "78°31'W", 2850},
                     2.789244143,
                     89.956208300,
                     true},
                    // 151° east: the satellite is on the far side of the earth
                    {"Sydney",
                     {"33°52'S", "151°13'E", 58},
                     -52.018583403,
                     224.564204018,
                     false}};

                for (auto const& st : southern) {
                    auto const g = to_geo_pos(st.pos);
                    auto const q = unitize(move3dp(S.pos, rrev(enu_to_ecef_motor(g))));

                    CHECK(elevation_deg(q) == doctest::Approx(st.el).epsilon(1e-8));
                    CHECK(azimuth_deg(q) == doctest::Approx(st.az).epsilon(1e-8));
                    CHECK((q.z > 0.0) == st.visible);

                    // The visibility test IS the scalar product of the local up with the
                    // line of sight -- expressing that line in ENU coordinates makes its
                    // third component exactly dot(up, los), because up IS the third ENU
                    // axis. So q.z already carries the test; computing the scalar
                    // product separately is the same number, as pinned here.
                    auto const P_st = geo_to_ecef(g);
                    auto const los =
                        vec3d{S.pos.x - P_st.x, S.pos.y - P_st.y, S.pos.z - P_st.z};
                    CHECK(value_t(dot(as_vec3d(enu_at(g).up), los)) ==
                          doctest::Approx(q.z).epsilon(1e-12));

                    // (this is the geometric horizon of the local tangent plane; a
                    // station at altitude actually sees slightly further, since its true
                    // horizon dips below horizontal by ~1.7° at Quito's 2850 m)

                    // For a southern station that can SEE it, the satellite lies to the
                    // north -- the sign simply unavailable from a northern station, where
                    // it is always to the south. Sydney is 151° of longitude away and
                    // would be looking through the earth, so its line of sight points
                    // south instead; that asymmetry is worth pinning too.
                    if (st.visible) {
                        CHECK(q.y > 0.0);
                    }
                    else {
                        CHECK(q.y < 0.0);
                    }

                    fmt::println("   {:<10} sees the geostationary satellite at"
                                 " el = {:7.3f}°, az = {:8.3f}°  ({})",
                                 st.name, elevation_deg(q), azimuth_deg(q),
                                 (q.z > 0.0) ? "above the horizon" : "BELOW the horizon");
                }

                // Cape Town looks north-west, Quito almost due east, Sydney cannot see it
                auto const q_cpt = unitize(
                    move3dp(S.pos, rrev(enu_to_ecef_motor(to_geo_pos(southern[0].pos)))));
                auto const q_uio = unitize(
                    move3dp(S.pos, rrev(enu_to_ecef_motor(to_geo_pos(southern[1].pos)))));
                auto const q_syd = unitize(
                    move3dp(S.pos, rrev(enu_to_ecef_motor(to_geo_pos(southern[2].pos)))));

                CHECK(q_cpt.x < 0.0); // west
                CHECK(q_cpt.z > 0.0); // above the horizon
                CHECK(q_uio.x > 0.0); // east
                CHECK(q_uio.z > 0.0);
                CHECK(std::abs(q_uio.y) < 0.01 * q_uio.x); // nearly on the equator
                CHECK(q_syd.z < 0.0); // below the horizon, as it must be
            }

            // Berlin (13.4°E) sees it south-west, Madrid (3.7°W) south-east and higher up
            CHECK(qB.x < 0.0);                            // west
            CHECK(qB.y < 0.0);                            // south
            CHECK(qM.x > 0.0);                            // east
            CHECK(qM.y < 0.0);                            // south
            CHECK(elevation_deg(qM) > elevation_deg(qB)); // Madrid is nearer the equator
        }

        // ---- report
        // --------------------------------------------------------------------

        fmt::println("");
        for (auto const& [name, orbit] : orbits) {
            fmt::println(
                "   {} : r = {:.3f} km, period = {:.1f} min, v_inertial = {:.3f} m/s",
                name, orbit.r / 1000.0, 2.0 * pi / orbit.n / 60.0, orbit.n * orbit.r);

            for (auto const t : {0.0, 0.5 * pi, pi, 1.5 * pi}) {
                auto const S = state_at(orbit, t);
                auto const qB = unitize(move3dp(S.pos, B_inv));
                auto const qM = unitize(move3dp(S.pos, M_inv));
                auto const vB = move3dp(S.v_ecef, B_inv);
                auto const vM = move3dp(S.v_ecef, M_inv);

                fmt::println("     u = {:5.1f}°", rad2deg(t));
                fmt::println("       ECEF   p = ({:11.1f},{:11.1f},{:11.1f}) km"
                             "  v = ({:9.3f},{:9.3f},{:9.3f}) |v| = {:8.3f} m/s",
                             S.pos.x / 1e3, S.pos.y / 1e3, S.pos.z / 1e3, S.v_ecef.x,
                             S.v_ecef.y, S.v_ecef.z, value_t(bulk_nrm(S.v_ecef)));
                fmt::println("       Berlin p = ({:11.1f},{:11.1f},{:11.1f}) km"
                             "  v = ({:9.3f},{:9.3f},{:9.3f}) |v| = {:8.3f} m/s",
                             qB.x / 1e3, qB.y / 1e3, qB.z / 1e3, vB.x, vB.y, vB.z,
                             value_t(bulk_nrm(vB)));
                fmt::println("       Madrid p = ({:11.1f},{:11.1f},{:11.1f}) km"
                             "  v = ({:9.3f},{:9.3f},{:9.3f}) |v| = {:8.3f} m/s",
                             qM.x / 1e3, qM.y / 1e3, qM.z / 1e3, vM.x, vM.y, vM.z,
                             value_t(bulk_nrm(vM)));
                if (qB.z > 0.0 || qM.z > 0.0) {
                    fmt::println(
                        "       above the horizon: Berlin el = {:6.2f}° az = {:6.2f}°"
                        "  |  Madrid el = {:6.2f}° az = {:6.2f}°",
                        elevation_deg(qB), azimuth_deg(qB), elevation_deg(qM),
                        azimuth_deg(qM));
                }
            }
            fmt::println("");
        }
    }


    TEST_CASE("pga3dp: satellites via static_system3dp / kinematic_system3dp")
    {
        fmt::println("pga3dp: satellites via static_system3dp / kinematic_system3dp");

        // The same three orbits, but nothing is transformed by hand. The scene is
        // declared as a frame tree hanging off ECEF,
        //
        //     ECEF (root)
        //      +-- Berlin   pose = the ENU motor of the station
        //      +-- Madrid   pose = the ENU motor of the station
        //      +-- Sat      pose = position + body attitude,  state = its ECEF motion
        //
        // and every quantity the direct block computed is then READ OFF the tree:
        // get_pos_trafo(a, b) is the transformation between any two of the frames, and
        // point_velocity() is the velocity of the satellite as a point of the moving
        // frame. The two blocks must agree to rounding -- that is the point of running
        // both.

        auto const Berlin = to_geo_pos(geo_pos_dms{"52°31'12\"N", "13°24'36\"E", 35});
        auto const Madrid = to_geo_pos(geo_pos_dms{"40°25'N", "3°43'W", 650});

        auto const M_B = enu_to_ecef_motor(Berlin);
        auto const M_M = enu_to_ecef_motor(Madrid);

        // the stations enter the tree as poses -- the ENU motor decoded into origin +
        // axis times angle, which is what a static_frame3dp carries
        auto const pose_B = pose3dp_from_motor(M_B);
        auto const pose_M = pose3dp_from_motor(M_M);

        kinematic_system3dp sys;
        sys.add_frame(static_frame3dp("ECEF")); // root, index 0
        sys.add_frame(static_frame3dp("Berlin", pose_B.origin, pose_B.rot), 0);
        sys.add_frame(static_frame3dp("Madrid", pose_M.origin, pose_M.rot), 0);
        sys.add_frame(static_frame3dp("Sat"), kin_state3dp{}, 0); // re-posed per sample

        size_t const i_sat = sys.index_of("Sat");

        // The tree reproduces the motors the direct block used. Two motors are compared
        // by what they DO, not with operator== : a motor's translation lives in
        // components of order 1e6 here, where an absolute-eps equality cannot resolve
        // anything. A rigid motion is fixed by where it sends the origin and the axes.
        // is_same_motion() now lives in the library (ga_pga3dp_ops.hpp) -- motors
        // double-cover the rigid motions, so operator== compares representations while
        // this compares motions.

        CHECK(is_same_motion(sys.get_pos_trafo("Berlin", "ECEF"), M_B));
        CHECK(is_same_motion(sys.get_pos_trafo("ECEF", "Berlin"), rrev(M_B)));
        CHECK(is_same_motion(sys.get_pos_trafo("Madrid", "ECEF"), M_M));

        // and the comparison is not vacuous -- it separates the two stations
        CHECK(!is_same_motion(sys.get_pos_trafo("Berlin", "ECEF"), M_M));

        // Berlin and Madrid seen from each other -- a frame-to-frame transformation that
        // never mentions ECEF at the call site
        {
            auto const M_BM = sys.get_pos_trafo("Berlin", "Madrid");
            auto const B_in_M =
                unitize(move3dp(O_3dp, M_BM)); // Berlin's origin, in Madrid
            auto const M_in_B =
                unitize(move3dp(O_3dp, sys.get_pos_trafo("Madrid", "Berlin")));

            CHECK(value_t(bulk_nrm(B_in_M)) ==
                  doctest::Approx(value_t(bulk_nrm(M_in_B))).epsilon(1e-12));
            CHECK(B_in_M.y > 0.0); // Berlin is north-east of Madrid
            CHECK(B_in_M.x > 0.0);
            CHECK(M_in_B.y < 0.0); // and Madrid south-west of Berlin
            CHECK(M_in_B.x < 0.0);

            fmt::println("");
            fmt::println("   Berlin seen from Madrid (ENU): ({:.1f}, {:.1f}, {:.1f}) km",
                         B_in_M.x / 1e3, B_in_M.y / 1e3, B_in_M.z / 1e3);
            fmt::println("   Madrid seen from Berlin (ENU): ({:.1f}, {:.1f}, {:.1f}) km",
                         M_in_B.x / 1e3, M_in_B.y / 1e3, M_in_B.z / 1e3);
        }

        auto const orbits = the_orbits();

        for (auto const& [name, orbit] : orbits) {

            for (size_t k = 0; k < n_samples; ++k) {

                value_t const t = 2.0 * pi * double(k) / double(n_samples);
                auto const S = state_at(orbit, t);

                // ---- put the satellite into the tree ----------------------------------
                //
                // pose: its ECEF position with the body axes as orientation
                auto const M_sat =
                    motor_from_frame(S.pos, as_vec3d(S.bx), as_vec3d(S.by));
                sys.set_pose(i_sat, pose3dp_from_motor(M_sat));

                // the motor really does carry the body frame
                CHECK(value_t(bulk_nrm(move3dp(x_dir_3dp, M_sat) - S.bx)) < 1e-12);
                CHECK(value_t(bulk_nrm(move3dp(y_dir_3dp, M_sat) - S.by)) < 1e-12);
                CHECK(value_t(bulk_nrm(move3dp(z_dir_3dp, M_sat) - S.bz)) < 1e-12);
                CHECK(value_t(bulk_nrm(unitize(move3dp(O_3dp, M_sat)) - S.pos)) < 1e-6);

                // state: the configuration rotates rigidly at Omega_ecef about the
                // geocenter, expressed in the satellite's own axes (a relative twist is
                // carried in body coordinates)
                auto const Om = as_vec3d(S.Omega);
                auto const bx = as_vec3d(S.bx), by = as_vec3d(S.by), bz = as_vec3d(S.bz);
                auto const v = as_vec3d(S.v_ecef);

                sys.set_state(
                    i_sat, kin_state3dp{vec3dp{value_t(dot(v, bx)), value_t(dot(v, by)),
                                               value_t(dot(v, bz)), 0.0},
                                        vec3dp{},
                                        vec3dp{value_t(dot(Om, bx)), value_t(dot(Om, by)),
                                               value_t(dot(Om, bz)), 0.0},
                                        vec3dp{}});

                // ---- read everything off the tree -------------------------------------

                auto const M_sat_to_B = sys.get_pos_trafo("Sat", "Berlin");
                auto const M_sat_to_M = sys.get_pos_trafo("Sat", "Madrid");

                // the satellite's position is its own origin, seen in the station's frame
                auto const qB_sys = unitize(move3dp(O_3dp, M_sat_to_B));
                auto const qM_sys = unitize(move3dp(O_3dp, M_sat_to_M));

                // the direct block's answer, for comparison
                auto const qB_dir = unitize(move3dp(S.pos, rrev(M_B)));
                auto const qM_dir = unitize(move3dp(S.pos, rrev(M_M)));

                CHECK(value_t(bulk_nrm(qB_sys - qB_dir)) < 1e-6);
                CHECK(value_t(bulk_nrm(qM_sys - qM_dir)) < 1e-6);

                // the body axes in the station frames agree too
                CHECK(value_t(bulk_nrm(move3dp(x_dir_3dp, M_sat_to_B) -
                                       move3dp(S.bx, rrev(M_B)))) < 1e-12);
                CHECK(value_t(bulk_nrm(move3dp(z_dir_3dp, M_sat_to_B) -
                                       move3dp(S.bz, rrev(M_B)))) < 1e-12);

                // ---- the velocity comes out of the kinematic layer
                // ---------------------
                //
                // point_velocity gives the world velocity of the satellite as a point of
                // the moving frame; it must reproduce v_ecef, earth-rotation term
                // included
                auto const v_sys = sys.point_velocity(S.pos, i_sat);
                CHECK(value_t(bulk_nrm(v_sys - S.v_ecef)) < 1e-8);

                // and in the station frames (a pure rotation, so the magnitude is kept)
                auto const vB_sys = move3dp(v_sys, rrev(M_B));
                auto const vM_sys = move3dp(v_sys, rrev(M_M));
                CHECK(value_t(bulk_nrm(vB_sys)) ==
                      doctest::Approx(value_t(bulk_nrm(S.v_ecef)))
                          .scale(1.0)
                          .epsilon(1e-9));
                CHECK(value_t(bulk_nrm(vM_sys)) ==
                      doctest::Approx(value_t(bulk_nrm(S.v_ecef)))
                          .scale(1.0)
                          .epsilon(1e-9));
                CHECK(value_t(bulk_nrm(vB_sys - move3dp(S.v_ecef, rrev(M_B)))) < 1e-8);

                // the geostationary satellite is at rest in the tree as well
                if (std::abs(orbit.n - omega_earth) < 1e-12) {
                    CHECK(value_t(bulk_nrm(v_sys)) < 1e-7);
                }
            }
        }

        // ---- report: the same table, produced entirely through the frame tree
        // -----------

        fmt::println("");
        for (auto const& [name, orbit] : orbits) {
            fmt::println("   {} (via the frame tree)", name);

            for (auto const t : {0.0, 0.5 * pi}) {
                auto const S = state_at(orbit, t);
                sys.set_pose(i_sat, pose3dp_from_motor(motor_from_frame(
                                        S.pos, as_vec3d(S.bx), as_vec3d(S.by))));

                auto const Om = as_vec3d(S.Omega);
                auto const bx = as_vec3d(S.bx), by = as_vec3d(S.by), bz = as_vec3d(S.bz);
                auto const v = as_vec3d(S.v_ecef);
                sys.set_state(
                    i_sat, kin_state3dp{vec3dp{value_t(dot(v, bx)), value_t(dot(v, by)),
                                               value_t(dot(v, bz)), 0.0},
                                        vec3dp{},
                                        vec3dp{value_t(dot(Om, bx)), value_t(dot(Om, by)),
                                               value_t(dot(Om, bz)), 0.0},
                                        vec3dp{}});

                auto const qB =
                    unitize(move3dp(O_3dp, sys.get_pos_trafo("Sat", "Berlin")));
                auto const qM =
                    unitize(move3dp(O_3dp, sys.get_pos_trafo("Sat", "Madrid")));
                auto const vw = sys.point_velocity(S.pos, i_sat);
                auto const vB = move3dp(vw, rrev(M_B));
                auto const vM = move3dp(vw, rrev(M_M));

                fmt::println("     u = {:5.1f}°", rad2deg(t));
                fmt::println("       Berlin p = ({:11.1f},{:11.1f},{:11.1f}) km"
                             "  v = ({:9.3f},{:9.3f},{:9.3f}) |v| = {:8.3f} m/s",
                             qB.x / 1e3, qB.y / 1e3, qB.z / 1e3, vB.x, vB.y, vB.z,
                             value_t(bulk_nrm(vB)));
                fmt::println("       Madrid p = ({:11.1f},{:11.1f},{:11.1f}) km"
                             "  v = ({:9.3f},{:9.3f},{:9.3f}) |v| = {:8.3f} m/s",
                             qM.x / 1e3, qM.y / 1e3, qM.z / 1e3, vM.x, vM.y, vM.z,
                             value_t(bulk_nrm(vM)));
            }
            fmt::println("");
        }
    }


    TEST_CASE("pga3dp: is_close and is_same_motion")
    {
        fmt::println("pga3dp: is_close and is_same_motion");

        /////////////////////////////////////////////////////////////////////////////////
        // is_close: relative equality, where operator== cannot resolve anything
        /////////////////////////////////////////////////////////////////////////////////

        // At the order of an earth radius one ulp is ~9.3e-10 m. Both comparisons are
        // relative and both accept it -- they differ in budget, 5-10 ulps for operator==
        // against ~4500 for is_close. This used to be the case where an ABSOLUTE
        // operator== rejected values agreeing to every digit a double carries.
        auto const big = vec3dp{3783187.073822, 901980.086455, 5038246.874625, 1.0};
        auto const big_1ulp =
            vec3dp{std::nextafter(big.x, 1e9), std::nextafter(big.y, 1e9),
                   std::nextafter(big.z, 1e9), 1.0};

        CHECK(big == big_1ulp);         // the budget is 5-10 ulps, one ulp is inside
        CHECK(is_close(big, big_1ulp)); // and comfortably inside the larger one

        // and it is not merely permissive: a millimetre apart at that magnitude is a
        // relative 1.6e-10, far above the 1e-12 default, so it is still rejected
        auto const big_mm = vec3dp{big.x + 1.0e-3, big.y, big.z, 1.0};
        CHECK(!is_close(big, big_mm));
        CHECK(is_close(big, big_mm, 1e-9)); // ... unless the tolerance says otherwise

        // near zero the floor of 1 keeps the test absolute, so a component that should
        // vanish is still measured against rel_tol and not against nothing
        CHECK(is_close(vec3dp{}, vec3dp{1e-15, 0.0, 0.0, 0.0}));
        CHECK(!is_close(vec3dp{}, vec3dp{1e-6, 0.0, 0.0, 0.0}));

        // distinct from is_congruent, which allows an arbitrary scale factor
        auto const dir = vec3dp{1.0, 2.0, 3.0, 0.0};
        CHECK(is_congruent(dir, vec3dp{2.0, 4.0, 6.0, 0.0})); // same subspace ...
        CHECK(!is_close(dir, vec3dp{2.0, 4.0, 6.0, 0.0})); // ... but not the same value

        /////////////////////////////////////////////////////////////////////////////////
        // is_same_motion: motors double-cover the rigid motions
        /////////////////////////////////////////////////////////////////////////////////

        auto const M =
            enu_to_ecef_motor(to_geo_pos(geo_pos_dms{"52°31'12\"N", "13°24'36\"E", 35}));
        auto const M_neg = mvec3dp_e{-M};

        // THE point of the function: -M is the very same motion, and operator== does not
        // know it. Every object is moved identically by the two.
        CHECK(M != M_neg);               // representations differ ...
        CHECK(is_same_motion(M, M_neg)); // ... the motion does not
        CHECK(is_close(move3dp(x_dir_3dp, M), move3dp(x_dir_3dp, M_neg)));
        CHECK(is_close(unitize(move3dp(O_3dp, M)), unitize(move3dp(O_3dp, M_neg))));

        // a 2*pi turn is the identity motion but returns the NEGATED motor -- the
        // textbook case where comparing representations gives the wrong answer
        auto const R_2pi = get_motor(z_axis_3dp, 2.0 * pi);
        CHECK(is_same_motion(R_2pi, I_3dp_mv_e));
        CHECK(is_same_motion(get_motor(z_axis_3dp, 4.0 * pi), I_3dp_mv_e));

        // it still separates motions that really differ
        CHECK(!is_same_motion(M, get_motor(z_axis_3dp, deg2rad(1.0))));
        CHECK(!is_same_motion(get_motor(z_axis_3dp, deg2rad(30.0)),
                              get_motor(z_axis_3dp, deg2rad(-30.0))));
        CHECK(!is_same_motion(get_motor(vec3dp{1.0, 0.0, 0.0, 0.0}),
                              get_motor(vec3dp{0.0, 1.0, 0.0, 0.0})));

        // a SCALED motor is not the same motion: points land where they were (the
        // sandwich scales by |M|^2, which unitize divides out) but directions stretch
        auto const M_scaled = mvec3dp_e{2.0 * M};
        CHECK(is_close(unitize(move3dp(O_3dp, M)), unitize(move3dp(O_3dp, M_scaled))));
        CHECK(!is_same_motion(M, M_scaled));

        /////////////////////////////////////////////////////////////////////////////////
        // the same two properties in pga2dp
        /////////////////////////////////////////////////////////////////////////////////

        // translate by (3,4), then turn 35 degrees about the origin
        auto const R2 = get_motor(O_2dp, deg2rad(35.0));
        auto const M2 = rgpr(get_motor(vec2dp{3.0, 4.0, 0.0}), R2);
        auto const M2_neg = mvec2dp_u{-M2};

        CHECK(M2 != M2_neg);
        CHECK(is_same_motion(M2, M2_neg));
        CHECK(!is_same_motion(M2, R2));
        CHECK(is_same_motion(get_motor(O_2dp, 2.0 * pi), I_2dp_mv_u));

        CHECK(
            is_close(vec2dp{1e6, 2e6, 1.0}, vec2dp{std::nextafter(1e6, 1e9), 2e6, 1.0}));

        fmt::println("");
    }


    TEST_CASE("pga3dp: the line of sight, computed locally and compared across frames")
    {
        fmt::println("pga3dp: the line of sight, computed locally and compared "
                     "across frames");

        // The question this answers: "what is the line from my location to the
        // satellite?" -- and, more to the point, whether the line a user computes IN
        // THEIR OWN FRAME (the only thing they can measure directly) is the same object
        // as the line another frame computes. In PGA a line is a first-class element, so
        // the comparison is between two bivectors, not between six numbers that have to
        // be re-derived per frame.

        auto const Berlin = to_geo_pos(geo_pos_dms{"52°31'12\"N", "13°24'36\"E", 35});
        auto const Madrid = to_geo_pos(geo_pos_dms{"40°25'N", "3°43'W", 650});

        auto const M_B = enu_to_ecef_motor(Berlin);
        auto const M_M = enu_to_ecef_motor(Madrid);

        auto const P_B = geo_to_ecef(Berlin);
        auto const P_M = geo_to_ecef(Madrid);

        // the geostationary satellite of the previous case, at longitude 0
        value_t const r_geo = std::cbrt(mu_earth / (omega_earth * omega_earth));
        auto const P_S = vec3dp{r_geo, 0.0, 0.0, 1.0};

        /////////////////////////////////////////////////////////////////////////////////
        // the same line, built in two different frames
        /////////////////////////////////////////////////////////////////////////////////

        // in ECEF: join the two points
        auto const L_ecef = join(P_B, P_S);

        // in Berlin's OWN frame: the satellite as Berlin sees it, joined with Berlin's
        // own origin -- no knowledge of ECEF enters this line at all
        auto const S_in_B = unitize(move3dp(P_S, rrev(M_B)));
        auto const L_local = join(O_3dp, S_in_B);

        // carrying the local line out to ECEF must reproduce the ECEF line. join() does
        // not normalize, so the two agree up to weight -- which is what is_congruent
        // asks, and after unitize() they agree as values.
        CHECK(is_congruent(move3dp(L_local, M_B), L_ecef));
        CHECK(is_close(unitize(move3dp(L_local, M_B)), unitize(L_ecef), 1e-9));

        // both endpoints lie on the line: joining a point already on a line with that
        // line gives no plane. With the line unitized the residual is metres-scale
        // rounding on coordinates of order 4e7.
        // A line is compared to a LINE, not probed with an incidence test: join() was
        // what built L_ecef out of these very points, so join(join(A,B), A) is the
        // repeated-factor identity and vanishes for any A and B. It could only ever have
        // measured cancellation on the coordinate products, never the geometry.

        /////////////////////////////////////////////////////////////////////////////////
        // what the line tells the user, read in the local frame
        /////////////////////////////////////////////////////////////////////////////////

        // the line's ATTITUDE is the direction of sight; from the local origin it is
        // just the direction to the satellite
        auto const d_local = att(L_local);
        auto const F = enu_at(Berlin);

        CHECK(is_congruent(d_local, vec3dp{S_in_B.x, S_in_B.y, S_in_B.z, 0.0}));

        // the elevation is the angle the line makes with the local horizon, i.e. 90 deg
        // minus the angle against the local vertical -- and it must be the same number
        // the previous case pinned from the coordinates
        auto const dir = ega::normalize(vec3d{d_local.x, d_local.y, d_local.z});
        auto const up = vec3d{F.up.x, F.up.y, F.up.z}; // = e3 in Berlin's own frame
        value_t const elev =
            90.0 - rad2deg(std::acos(std::clamp(value_t(dot(dir, vec3d{0.0, 0.0, 1.0})),
                                                value_t(-1.0), value_t(1.0))));
        CHECK(elev == doctest::Approx(28.6956).epsilon(1e-5));
        CHECK(nrm(up) == doctest::Approx(1.0).epsilon(1e-14));

        /////////////////////////////////////////////////////////////////////////////////
        // the same line seen by somebody else
        /////////////////////////////////////////////////////////////////////////////////

        // Madrid can express BERLIN's line of sight in its own frame -- it needs only
        // the motor between the frames, not a re-derivation
        auto const L_in_M = move3dp(L_ecef, rrev(M_M));

        // and Madrid could equally build it from the two endpoints as IT sees them
        auto const B_in_M = unitize(move3dp(P_B, rrev(M_M)));
        auto const S_in_M = unitize(move3dp(P_S, rrev(M_M)));
        CHECK(is_close(unitize(L_in_M), unitize(join(B_in_M, S_in_M)), 1e-9));

        // Berlin's line is NOT Madrid's line of sight -- different lines to the same
        // satellite, meeting only at the satellite itself
        auto const L_M_own = join(P_M, P_S);
        CHECK(!is_congruent(L_ecef, L_M_own));

        // the comparison discriminates: Madrid does not lie on Berlin's line of sight,
        // and neither station's line is the other's
        CHECK(!is_congruent(L_ecef, join(P_M, P_S)));
        CHECK(!is_congruent(unitize(L_ecef), unitize(L_M_own)));

        /////////////////////////////////////////////////////////////////////////////////
        // and the same, obtained through the frame tree instead of by hand
        /////////////////////////////////////////////////////////////////////////////////

        {
            auto const pose_B = pose3dp_from_motor(M_B);
            auto const pose_M = pose3dp_from_motor(M_M);

            static_system3dp sys;
            sys.add_frame(static_frame3dp("ECEF"));
            sys.add_frame(static_frame3dp("Berlin", pose_B.origin, pose_B.rot), 0);
            sys.add_frame(static_frame3dp("Madrid", pose_M.origin, pose_M.rot), 0);

            // a line transforms exactly like a point does -- same motor, same call
            auto const L_tree = move3dp(L_local, sys.get_pos_trafo("Berlin", "ECEF"));
            CHECK(is_close(unitize(L_tree), unitize(L_ecef), 1e-9));

            auto const L_tree_M = move3dp(L_local, sys.get_pos_trafo("Berlin", "Madrid"));
            CHECK(is_close(unitize(L_tree_M), unitize(L_in_M), 1e-9));
        }

        fmt::println("   line of sight Berlin -> geostationary satellite");
        fmt::println("     in Berlin's own frame : att = ({:.6f}, {:.6f}, {:.6f}),"
                     " elevation = {:.3f}°",
                     dir.x, dir.y, dir.z, elev);
        fmt::println("     the same line in ECEF : {:.3e}", unitize(L_ecef));
        fmt::println("");
    }


    /////////////////////////////////////////////////////////////////////////////////////////
    // Paths on the ellipsoid: the planar curve, and the true geodesic
    /////////////////////////////////////////////////////////////////////////////////////////
    //
    // On a SPHERE the shortest path is a plane section -- the plane through the two
    // points and the centre cuts a great circle -- so the whole problem is incidence and
    // GA states it in one join. On an oblate ellipsoid that collapses: geodesics are not
    // plane curves at all. Both are computed here so the difference is visible rather
    // than asserted.
    //
    // THE PLANAR CURVE (great ellipse). Still pure GA: the plane through the geocenter
    // and the two points is join(join(A, B), O), and the curve in it is swept by a ROTOR
    // built from that plane's own bivector -- rexp(-B_hat t/2) carried the start
    // direction round to the end direction. Each swept direction is pushed out to the
    // surface along its ray. It is a genuine curve on the ellipsoid; it is simply not the
    // shortest one.
    //
    // THE GEODESIC. Writing the ellipsoid as the quadratic form G = diag(1/a^2, 1/a^2,
    // 1/b^2)
    // -- the surface is P.(G P) = 1 and its gradient is G P -- the geodesic condition is
    // that the tangent turns ONLY towards the surface normal, never within the surface:
    //
    //     dP/ds = T
    //     dT/ds = kappa * U,     U = normalize(G P),   kappa = -(T.(G T)) / |G P|
    //
    // No auxiliary sphere, no meridian/prime-vertical radii, no series: the ellipsoid
    // enters only through G, and U is the same gradient enu_at() already uses for "up".
    // On a sphere (a == b == R) the expression reduces to kappa = -1/R, the familiar
    // great-circle result. Integrated with the library's own rk4_step; the A -> B
    // boundary value problem is solved by shooting on the initial azimuth.
    //
    // Clairaut's relation r*sin(alpha) = const is the conserved quantity of the
    // ellipsoid's rotational symmetry -- the ONLY thing that survives of "the constant
    // plane" -- and is checked along the integrated path.
    /////////////////////////////////////////////////////////////////////////////////////////

    // the ellipsoid as a quadratic form: G v = (v.x/a^2, v.y/a^2, v.z/b^2)
    inline vec3d ell_G(vec3d const& v, ellipsoid const& el)
    {
        value_t const aa = el.r_equator * el.r_equator;
        value_t const bb = el.r_pole * el.r_pole;
        return vec3d{v.x / aa, v.y / aa, v.z / bb};
    }

    // push a direction from the geocenter out to the surface along its own ray
    inline vec3d ell_project(vec3d const& d, ellipsoid const& el)
    {
        return d * (1.0 / std::sqrt(value_t(dot(d, ell_G(d, el)))));
    }

    inline vec3d ell_normal(vec3d const& P, ellipsoid const& el)
    {
        return normalize(ell_G(P, el));
    }

    inline vec3d ecef3(vec3dp const& P) { return vec3d{P.x, P.y, P.z}; }

    // the azimuth of a surface direction T at surface point P [rad, from north towards
    // east]
    inline value_t azimuth_at(vec3d const& P, vec3d const& T)
    {
        auto const F = enu_at(vec3dp{P.x, P.y, P.z, 1.0});
        auto const e = vec3d{F.east.x, F.east.y, F.east.z};
        auto const n = vec3d{F.north.x, F.north.y, F.north.z};
        return std::atan2(value_t(dot(T, e)), value_t(dot(T, n)));
    }

    // wrap an angle in degrees into [0, 360)
    inline value_t deg_wrap360(value_t deg)
    {
        return std::fmod(std::fmod(deg, 360.0) + 360.0, 360.0);
    }

    // Clairaut's invariant r * sin(alpha) at a point of a surface path
    inline value_t clairaut(vec3d const& P, vec3d const& T)
    {
        return std::sqrt(P.x * P.x + P.y * P.y) * std::sin(azimuth_at(P, T));
    }

    // ---- the planar curve
    // -----------------------------------------------------------------

    // arc length of the great ellipse from A to B, swept by a rotor in the plane's
    // bivector
    inline value_t great_ellipse_length(vec3dp const& A, vec3dp const& B, size_t n_seg,
                                        ellipsoid const& el = wgs84)
    {
        auto const ua = normalize(ecef3(A));
        auto const ub = normalize(ecef3(B));

        auto const Bpl = wdg(ua, ub);             // the plane, as a bivector
        auto const Bhat = Bpl * (1.0 / nrm(Bpl)); // its unit bivector
        value_t const theta = angle(ua, ub);

        auto prev = ell_project(ua, el);
        value_t L = 0.0;
        for (size_t i = 1; i <= n_seg; ++i) {
            value_t const t = theta * value_t(i) / value_t(n_seg);
            auto const d = rotate(ua, exp(-Bhat * (0.5 * t))); // the rotor sweep
            auto const P = ell_project(d, el);
            L += nrm(P - prev);
            prev = P;
        }
        return L;
    }

    // ---- the geodesic
    // ---------------------------------------------------------------------

    // one RK4 step of dP/ds = T, dT/ds = kappa U, followed by a projection back onto the
    // surface (the constraint is not enforced by the ODE, so it is restored each step)
    inline void geodesic_step(vec3d & P, vec3d & T, value_t ds, ellipsoid const& el)
    {
        std::vector<vec3d> u_mem{P, T};
        std::vector<vec3d> uh_mem(4);
        std::vector<vec3d> rhs_mem(2);

        auto u = mdspan<vec3d, dextents<size_t, 1>>(u_mem.data(), 2);
        auto uh = mdspan<vec3d, dextents<size_t, 2>>(uh_mem.data(), 2, 2);
        auto rhs = mdspan<vec3d const, dextents<size_t, 1>>(rhs_mem.data(), 2);

        for (size_t rk = 1; rk <= 4; ++rk) {
            auto const g = ell_G(u_mem[0], el);
            value_t const ng = nrm(g);
            rhs_mem[0] = u_mem[1];
            rhs_mem[1] = g * (-value_t(dot(u_mem[1], ell_G(u_mem[1], el))) / (ng * ng));
            rk4_step(u, uh, rhs, ds, rk);
        }

        P = ell_project(u_mem[0], el); // back onto the surface ...
        auto const U = ell_normal(P, el);
        T = normalize(u_mem[1] -
                      U * value_t(dot(u_mem[1], U))); // ... and tangent into it
    }

    struct geodesic_shot {
        value_t length; // arc length at closest approach, corrected along the tangent [m]
        value_t side;   // signed cross-track miss (left of the path positive) [m]
        value_t miss;   // closest approach distance [m]
        vec3d P_end;    // the point of closest approach
        vec3d T_end;    // the tangent there
        value_t clairaut_spread; // max - min of r*sin(alpha) along the path [m]
    };

    // integrate from A on the given initial azimuth and record the closest approach to B
    inline geodesic_shot geodesic_shoot(vec3d const& A, vec3d const& B, value_t az,
                                        value_t ds, ellipsoid const& el = wgs84)
    {
        auto const F = enu_at(vec3dp{A.x, A.y, A.z, 1.0});
        auto const e = vec3d{F.east.x, F.east.y, F.east.z};
        auto const n = vec3d{F.north.x, F.north.y, F.north.z};

        vec3d P = A;
        vec3d T = normalize(n * std::cos(az) + e * std::sin(az));

        value_t s = 0.0;
        value_t cl_min = clairaut(P, T), cl_max = cl_min;
        geodesic_shot best{0.0, 0.0, 1e30, P, T, 0.0};

        value_t const s_max = 4.0e7;
        while (s < s_max) {
            geodesic_step(P, T, ds, el);
            s += ds;

            value_t const cl = clairaut(P, T);
            cl_min = std::min(cl_min, cl);
            cl_max = std::max(cl_max, cl);

            value_t const d = nrm(P - B);
            if (d < best.miss) {
                best = geodesic_shot{s, 0.0, d, P, T, 0.0};
            }
            else if (d > best.miss + 5.0e3) {
                break; // past the closest approach
            }
        }

        auto const U = ell_normal(best.P_end, el);
        auto const left = cross(U, best.T_end);
        best.side = value_t(dot(B - best.P_end, left));
        // the last fraction of a step, along the tangent
        best.length += value_t(dot(B - best.P_end, best.T_end));
        best.clairaut_spread = cl_max - cl_min;
        return best;
    }

    // solve A -> B by bisecting the initial azimuth on the signed cross-track miss
    inline geodesic_shot geodesic_solve(vec3d const& A, vec3d const& B, value_t az_guess,
                                        value_t ds_final, ellipsoid const& el = wgs84)
    {
        value_t lo = az_guess - deg2rad(5.0);
        value_t hi = az_guess + deg2rad(5.0);
        value_t f_lo = geodesic_shoot(A, B, lo, 1000.0, el).side;

        for (int i = 0; i < 45; ++i) {
            value_t const mid = 0.5 * (lo + hi);
            value_t const f_mid = geodesic_shoot(A, B, mid, 1000.0, el).side;
            if ((f_mid < 0.0) == (f_lo < 0.0)) {
                lo = mid;
                f_lo = f_mid;
            }
            else {
                hi = mid;
            }
        }

        auto out = geodesic_shoot(A, B, 0.5 * (lo + hi), ds_final, el);
        out.side = 0.5 * (lo + hi); // report the converged azimuth here
        return out;
    }


    TEST_CASE("pga3dp: Berlin to Madrid -- the planar curve and the true geodesic")
    {
        fmt::println(
            "pga3dp: Berlin to Madrid -- the planar curve and the true geodesic");

        // both endpoints ON the ellipsoid (height 0): a path along the surface
        auto const A = ecef3(geo_to_ecef(
            geo_pos{to_geo_pos(geo_pos_dms{"52°31'12\"N", "13°24'36\"E", 0}).lat,
                    to_geo_pos(geo_pos_dms{"52°31'12\"N", "13°24'36\"E", 0}).lon, 0.0}));
        auto const Bm = ecef3(geo_to_ecef(
            geo_pos{to_geo_pos(geo_pos_dms{"40°25'N", "3°43'W", 0}).lat,
                    to_geo_pos(geo_pos_dms{"40°25'N", "3°43'W", 0}).lon, 0.0}));

        auto const Ap = vec3dp{A.x, A.y, A.z, 1.0};
        auto const Bp = vec3dp{Bm.x, Bm.y, Bm.z, 1.0};

        /////////////////////////////////////////////////////////////////////////////////
        // the rotor sweep really is a curve from A to B on the surface
        /////////////////////////////////////////////////////////////////////////////////

        {
            auto const ua = normalize(A);
            auto const ub = normalize(Bm);
            auto const Bpl = wdg(ua, ub);
            auto const Bhat = Bpl * (1.0 / nrm(Bpl));
            value_t const theta = angle(ua, ub);

            // at t = theta the rotor has carried the start direction onto the end one
            CHECK(rotate(ua, exp(-Bhat * (0.5 * theta))) == ub);
            CHECK(rotate(ua, exp(-Bhat * 0.0)) == ua);

            // and the plane is the one PGA joins out of the two points and the geocenter
            auto const plane = join(join(Ap, Bp), O_3dp);
            auto const nrm_dir = vec3d{plane.x, plane.y, plane.z};
            CHECK(std::abs(value_t(dot(normalize(nrm_dir), ua))) < 1e-12);
            CHECK(std::abs(value_t(dot(normalize(nrm_dir), ub))) < 1e-12);

            // every swept point lies ON the ellipsoid: P.(G P) == 1
            for (int i = 0; i <= 10; ++i) {
                value_t const t = theta * value_t(i) / 10.0;
                auto const P = ell_project(rotate(ua, exp(-Bhat * (0.5 * t))), wgs84);
                CHECK(value_t(dot(P, ell_G(P, wgs84))) ==
                      doctest::Approx(1.0).epsilon(1e-14));
            }
        }

        // the length converges as the sweep is refined
        value_t const L_planar = great_ellipse_length(Ap, Bp, 200000);
        CHECK(L_planar ==
              doctest::Approx(great_ellipse_length(Ap, Bp, 100000)).epsilon(1e-10));
        CHECK(L_planar == doctest::Approx(1872384.247).epsilon(1e-8));

        /////////////////////////////////////////////////////////////////////////////////
        // the geodesic, integrated
        /////////////////////////////////////////////////////////////////////////////////

        auto const g = geodesic_solve(A, Bm, deg2rad(231.0), 25.0);
        value_t const az_start = deg_wrap360(rad2deg(g.side));

        // against Vincenty's inverse solution for WGS84 (1 872 384.2112 m) and the
        // library's own inverse problem, to the millimetre the documentation prints
        CHECK(std::abs(g.length - 1872384.2112) < 1.0e-3);
        auto const gi_ref =
            geodesic_inverse(to_geo_pos(geo_pos_dms{"52°31'12\"N", "13°24'36\"E", 0}),
                             to_geo_pos(geo_pos_dms{"40°25'N", "3°43'W", 0}));
        CHECK(std::abs(g.length - gi_ref.s12) < 1.0e-3);
        fmt::println(
            "   integrated length - Vincenty {:.2e} m, - geodesic_inverse {:.2e} m",
            g.length - 1872384.2112, g.length - gi_ref.s12);
        CHECK(az_start == doctest::Approx(230.8862).epsilon(1e-5));
        CHECK(g.miss < 30.0); // the sampled closest approach, before the tangent step

        value_t const az_end = deg_wrap360(rad2deg(azimuth_at(g.P_end, g.T_end)));
        CHECK(az_end == doctest::Approx(218.3559).epsilon(1e-5));

        // CLAIRAUT: the conserved quantity of the ellipsoid's rotational symmetry. It is
        // what survives of "the constant plane" once the sphere is left behind, and it
        // holds to a fraction of a micrometre over 1872 km of integration.
        CHECK(g.clairaut_spread < 1.0e-5);

        // the integrated path stays ON the surface (the projection each step is what
        // keeps it there -- the ODE alone does not enforce the constraint)
        CHECK(value_t(dot(g.P_end, ell_G(g.P_end, wgs84))) ==
              doctest::Approx(1.0).epsilon(1e-12));
        CHECK(std::abs(value_t(dot(g.T_end, ell_normal(g.P_end, wgs84)))) < 1e-12);

        /////////////////////////////////////////////////////////////////////////////////
        // the difference, which is the point of computing both
        /////////////////////////////////////////////////////////////////////////////////

        // the geodesic is SHORTER -- it must be, it is the shortest path
        CHECK(g.length < L_planar);
        CHECK(L_planar - g.length == doctest::Approx(0.036).epsilon(0.3).scale(0.0));

        fmt::println("   Berlin -> Madrid");
        fmt::println("     great ellipse (planar, rotor-swept) : {:15.3f} m", L_planar);
        fmt::println("     geodesic      (integrated)          : {:15.3f} m", g.length);
        fmt::println("     planar longer by                    : {:15.3f} m",
                     L_planar - g.length);
        fmt::println("     azimuth {:.4f}° at Berlin, {:.4f}° arriving; Clairaut spread"
                     " {:.2e} m",
                     az_start, az_end, g.clairaut_spread);

        /////////////////////////////////////////////////////////////////////////////////
        // a route where the planar curve is visibly wrong
        /////////////////////////////////////////////////////////////////////////////////

        // Berlin -> Sydney: at 16000 km the two LENGTHS differ by 24 m and the curves lie
        // up to 20 km apart, where at Berlin -> Madrid the lengths agree to a few
        // centimetres (the curves up to 160 m apart). The planar approximation is not
        // "wrong at continental range" -- it is wrong at range.
        {
            auto const S = to_geo_pos(geo_pos_dms{"33°52'S", "151°13'E", 0});
            auto const Sy = ecef3(geo_to_ecef(geo_pos{S.lat, S.lon, 0.0}));
            auto const Sp = vec3dp{Sy.x, Sy.y, Sy.z, 1.0};

            value_t const L2 = great_ellipse_length(Ap, Sp, 200000);
            auto const g2 = geodesic_solve(A, Sy, deg2rad(78.0), 25.0);

            CHECK(std::abs(g2.length - 16088403.7595) < 1.0e-3); // Vincenty
            CHECK(g2.length < L2);
            CHECK(L2 - g2.length == doctest::Approx(24.28).epsilon(0.2));
            CHECK(g2.clairaut_spread < 1.0e-4);

            fmt::println("   Berlin -> Sydney");
            fmt::println("     great ellipse (planar, rotor-swept) : {:15.3f} m", L2);
            fmt::println("     geodesic      (integrated)          : {:15.3f} m",
                         g2.length);
            fmt::println("     planar longer by                    : {:15.3f} m",
                         L2 - g2.length);
        }

        fmt::println("");
    }

} // TEST_SUITE("PGA3DP: coordinate transformation")


/////////////////////////////////////////////////////////////////////////////////////////
// Projections onto the tangent plane (the azimuthal projections of ga_usr_geodesics.hpp)
//
// Every kind is the meet of the line from a projection centre C with the tangent plane,
// so the tests pin what that one construction must deliver for each placement of C:
// the spherical closed forms (Snyder, "Map Projections -- A Working Manual", USGS 1987,
// sections 20-23) when the ellipsoid is a sphere, the drawable region against an
// independent visibility test, the defining property of each kind, and the inverse.
/////////////////////////////////////////////////////////////////////////////////////////

namespace azimuthal_test {

// Snyder's oblique azimuthal forms on a sphere of radius R, centre (lat0, lon0): all four
// are k * (x_o, y_o) with (x_o, y_o) the orthographic coordinates and k the kind's radial
// factor, a function of cos c, c the angular distance from the centre
inline vec2d snyder(azimuthal kind, value_t R, value_t H, geo_pos const& c0,
                    geo_pos const& p)
{
    value_t const dl = p.lon - c0.lon;
    value_t const cos_c = std::sin(c0.lat) * std::sin(p.lat) +
                          std::cos(c0.lat) * std::cos(p.lat) * std::cos(dl);
    value_t const xo = R * std::cos(p.lat) * std::sin(dl);
    value_t const yo = R * (std::cos(c0.lat) * std::sin(p.lat) -
                            std::sin(c0.lat) * std::cos(p.lat) * std::cos(dl));
    value_t k = 1.0;
    switch (kind) {
        case azimuthal::orthographic:
            k = 1.0;
            break;
        case azimuthal::gnomonic:
            k = 1.0 / cos_c;
            break;
        case azimuthal::stereographic:
            k = 2.0 / (1.0 + cos_c);
            break;
        case azimuthal::perspective: {
            value_t const P = (R + H) / R; // viewpoint distance in units of R
            k = (P - 1.0) / (P - cos_c);
            break;
        }
    }
    return vec2d{k * xo, k * yo};
}

inline value_t cos_dist(geo_pos const& a, geo_pos const& b)
{
    return std::sin(a.lat) * std::sin(b.lat) +
           std::cos(a.lat) * std::cos(b.lat) * std::cos(b.lon - a.lon);
}

inline value_t dist2d(vec2d const& a, vec2d const& b)
{
    return std::hypot(a.x - b.x, a.y - b.y);
}

inline std::array<azimuthal, 4> const all_kinds{
    azimuthal::orthographic, azimuthal::gnomonic, azimuthal::stereographic,
    azimuthal::perspective};

} // namespace azimuthal_test

TEST_SUITE("PGA3DP: projections onto the tangent plane")
{

    TEST_CASE("pga3dp: azimuthal projections reduce to the spherical closed forms")
    {
        fmt::println(
            "pga3dp: azimuthal projections reduce to the spherical closed forms");
        using namespace azimuthal_test;

        value_t const R = 6371000.0;
        ellipsoid const sphere{R, R};
        value_t const H = 1000.0e3; // perspective viewpoint height
        geo_pos const st{deg2rad(52.5), deg2rad(13.4), 0.0};

        for (auto const kind : all_kinds) {
            auto const m = make_azimuthal_map(st, kind, sphere, {.height = H});

            // where the region ends on a sphere: cos c above this
            value_t const cos_limit =
                (kind == azimuthal::orthographic) ? 0.0
                : (kind == azimuthal::perspective)
                    ? R / (R + H)
                    : std::cos(deg2rad(kind == azimuthal::gnomonic ? 60.0 : 90.0));

            value_t max_err = 0.0;
            int n_drawn = 0;
            int n_region_mismatch = 0;
            for (int ilat = -80; ilat <= 80; ilat += 5) {
                for (int ilon = -180; ilon < 180; ilon += 5) {
                    geo_pos const p{deg2rad(ilat), deg2rad(ilon), 0.0};
                    auto const P = to_local(m, geo_to_ecef(p, sphere));
                    value_t const cc = cos_dist(st, p);

                    // the drawable region is the sphere's: skip the boundary itself
                    if (std::abs(cc - cos_limit) > 1e-9) {
                        if (is_drawable(m, P) != (cc > cos_limit)) ++n_region_mismatch;
                    }
                    if (!is_drawable(m, P)) continue;

                    ++n_drawn;
                    auto const x = project(m, P);
                    auto const ref = snyder(kind, R, H, st, p);
                    max_err = std::max(max_err, dist2d(x, ref));
                }
            }
            fmt::println("    {:13}: {:4} points drawn, max |x - Snyder| = {:.3e} m",
                         kind, n_drawn, max_err);
            CHECK(n_drawn > 50);
            CHECK(n_region_mismatch == 0);
            CHECK(max_err < 1.0e-6); // 1 um at earth scale

            // falsify the pin: the same comparison against another kind's form fails
            auto const other = (kind == azimuthal::orthographic)
                                   ? azimuthal::stereographic
                                   : azimuthal::orthographic;
            geo_pos const p20{deg2rad(42.5), deg2rad(13.4), 0.0}; // 10 deg south
            CHECK(dist2d(project(m, p20), snyder(other, R, H, st, p20)) > 1.0);
        }
    }

    TEST_CASE("pga3dp: azimuthal projections on WGS84 - orientation and the inverse")
    {
        fmt::println(
            "pga3dp: azimuthal projections on WGS84 - orientation and the inverse");
        using namespace azimuthal_test;

        geo_pos const berlin{deg2rad(52.523765), deg2rad(13.399603), 0.0};

        for (auto const kind : all_kinds) {
            auto const m = make_azimuthal_map(berlin, kind);

            // the station is the origin of the map, north is +y and east is +x
            auto const o = project(m, berlin);
            CHECK(std::hypot(o.x, o.y) < 1.0e-6);

            auto const n =
                project(m, geo_pos{berlin.lat + deg2rad(1.0), berlin.lon, 0.0});
            CHECK(std::abs(n.x) < 1.0e-6);
            CHECK(n.y > 100.0e3);

            auto const e =
                project(m, geo_pos{berlin.lat, berlin.lon + deg2rad(1.0), 0.0});
            CHECK(e.x > 60.0e3);
            CHECK(std::abs(e.y) < 0.02 * e.x); // a parallel curves only slightly

            // the inverse returns the position, over the drawable part of a grid
            value_t max_err = 0.0;
            for (int ilat = 30; ilat <= 70; ilat += 5) {
                for (int ilon = -20; ilon <= 40; ilon += 5) {
                    geo_pos const p{deg2rad(ilat), deg2rad(ilon), 0.0};
                    auto const P = to_local(m, geo_to_ecef(p));
                    if (!is_drawable(m, P)) continue;
                    auto const q = unproject(m, project(m, P));
                    max_err =
                        std::max({max_err, std::abs(q.lat - p.lat),
                                  std::abs(q.lon - p.lon), std::abs(q.height) / 6.4e6});
                }
            }
            fmt::println("    {:13}: max round-trip error = {:.3e} rad", kind, max_err);
            CHECK(max_err < 1.0e-11);

            // falsify the pin: a point 1 m off does not round-trip to the same position
            geo_pos const p{deg2rad(48.0), deg2rad(11.0), 0.0};
            auto const x = project(m, p);
            auto const q = unproject(m, vec2d{x.x + 1.0, x.y});
            CHECK(std::abs(q.lon - p.lon) > 1.0e-8);
        }

        // beyond the limb there is no position: reported, or thrown when not asked for
        auto const ortho = make_azimuthal_map(berlin, azimuthal::orthographic);
        bool hit = true;
        unproject(ortho, vec2d{7.0e6, 0.0}, &hit);
        CHECK_FALSE(hit);
        CHECK_THROWS_AS(unproject(ortho, vec2d{7.0e6, 0.0}), std::domain_error);
        unproject(ortho, vec2d{6.0e6, 0.0}, &hit);
        CHECK(hit);
    }

    TEST_CASE("pga3dp: azimuthal projections - the defining property of each kind")
    {
        fmt::println(
            "pga3dp: azimuthal projections - the defining property of each kind");
        using namespace azimuthal_test;

        value_t const R = 6371000.0;
        ellipsoid const sphere{R, R};
        geo_pos const st{deg2rad(52.5), deg2rad(13.4), 0.0};

        // GNOMONIC: a great circle maps to a straight line. Points on the great circle
        // through A and B by spherical interpolation, the deviation from collinearity as
        // the sine of the angle between the chords from the first image point
        auto great_circle_bend = [&](azimuthal kind) {
            auto const m = make_azimuthal_map(st, kind, sphere);
            auto const A =
                to_vec3d(geo_to_ecef(geo_pos{deg2rad(38.0), deg2rad(-9.1)}, sphere));
            auto const B =
                to_vec3d(geo_to_ecef(geo_pos{deg2rad(60.2), deg2rad(24.9)}, sphere));
            value_t const w = std::acos(value_t(dot(A, B)) / (R * R));
            std::vector<vec2d> x;
            for (int i = 0; i <= 10; ++i) {
                value_t const f = i / 10.0;
                vec3d const P =
                    (std::sin((1.0 - f) * w) * A + std::sin(f * w) * B) / std::sin(w);
                x.push_back(project(m, to_local(m, vec3dp{P, 1.0})));
            }
            value_t bend = 0.0;
            for (size_t i = 1; i + 1 < x.size(); ++i) {
                vec2d const u = x[i] - x[0];
                vec2d const v = x.back() - x[0];
                bend = std::max(bend, std::abs(value_t(wdg(u, v))) / (nrm(u) * nrm(v)));
            }
            return bend;
        };
        value_t const bend_g = great_circle_bend(azimuthal::gnomonic);
        value_t const bend_o = great_circle_bend(azimuthal::orthographic);
        fmt::println("    great circle Lisbon-Helsinki: bend gnomonic = {:.2e}, "
                     "orthographic = {:.2e}",
                     bend_g, bend_o);
        CHECK(bend_g < 1.0e-12);
        CHECK(bend_o > 1.0e-3); // the falsification: only the gnomonic straightens it

        // STEREOGRAPHIC: conformal. The images of a step east and a step north, each in
        // metres on the sphere, are perpendicular and equally long
        auto conformality = [&](azimuthal kind, geo_pos const& p) {
            auto const m = make_azimuthal_map(st, kind, sphere);
            value_t const h = 1.0e-6;
            auto at = [&](value_t dlat, value_t dlon) {
                return project(m, geo_pos{p.lat + dlat, p.lon + dlon, 0.0});
            };
            vec2d const je = (at(0.0, h) - at(0.0, -h)) / (2.0 * h * R * std::cos(p.lat));
            vec2d const jn = (at(h, 0.0) - at(-h, 0.0)) / (2.0 * h * R);
            value_t const ratio = nrm(je) / nrm(jn);
            value_t const skew = value_t(dot(je, jn)) / (nrm(je) * nrm(jn));
            return std::max(std::abs(ratio - 1.0), std::abs(skew));
        };
        value_t worst_s = 0.0;
        for (geo_pos const& p : {geo_pos{deg2rad(38.0), deg2rad(23.7)},
                                 geo_pos{deg2rad(64.0), deg2rad(-20.0)},
                                 geo_pos{deg2rad(28.1), deg2rad(-15.4)}}) {
            worst_s = std::max(worst_s, conformality(azimuthal::stereographic, p));
        }
        value_t const worst_o =
            conformality(azimuthal::orthographic, geo_pos{deg2rad(38.0), deg2rad(23.7)});
        fmt::println(
            "    conformality defect: stereographic = {:.2e}, orthographic = {:.2e}",
            worst_s, worst_o);
        CHECK(worst_s < 1.0e-6);
        CHECK(worst_o >
              1.0e-2); // the falsification: the orthographic map is not conformal
    }

    TEST_CASE("pga3dp: azimuthal projections - the drawable region and clipping")
    {
        fmt::println("pga3dp: azimuthal projections - the drawable region and clipping");

        geo_pos const berlin{deg2rad(52.523765), deg2rad(13.399603), 0.0};
        value_t const aa = wgs84.r_equator * wgs84.r_equator;
        value_t const bb = wgs84.r_pole * wgs84.r_pole;

        // ORTHOGRAPHIC and PERSPECTIVE on WGS84: drawable == visible from C, decided
        // independently by the sign of (C - P) . n(P), n the ellipsoid normal at P
        for (auto const kind : {azimuthal::orthographic, azimuthal::perspective}) {
            auto const m = make_azimuthal_map(berlin, kind, wgs84, {.height = 2000.0e3});
            auto const Ce = move3dp(m.C, m.M); // the centre in ECEF
            int n_vis = 0;
            int n_mismatch = 0;
            for (int ilat = -88; ilat <= 88; ilat += 4) {
                for (int ilon = -180; ilon < 180; ilon += 4) {
                    auto const P =
                        geo_to_ecef(geo_pos{deg2rad(ilat), deg2rad(ilon), 0.0});
                    vec3d const n{P.x / aa, P.y / aa, P.z / bb};
                    // (C - P) as a direction: c - w_C p
                    vec3d const cp{Ce.x - Ce.w * P.x, Ce.y - Ce.w * P.y,
                                   Ce.z - Ce.w * P.z};
                    value_t const s = value_t(dot(cp, n)) / (nrm(cp) * nrm(n));
                    if (std::abs(s) < 1.0e-9) continue; // on the horizon itself
                    bool const visible = s > 0.0;
                    if (visible) ++n_vis;
                    if (is_drawable(m, to_local(m, P)) != visible) ++n_mismatch;
                }
            }
            fmt::println("    {:13}: {} visible grid points, {} mismatches", m.kind,
                         n_vis, n_mismatch);
            CHECK(n_vis > 100);
            CHECK(n_mismatch == 0);
        }

        // clip_at: a segment leaving the region is cut ON the limit, between its ends
        auto const m = make_azimuthal_map(berlin, azimuthal::orthographic);
        auto const A = to_local(m, geo_to_ecef(geo_pos{deg2rad(10.0), deg2rad(60.0)}));
        auto const B = to_local(m, geo_to_ecef(geo_pos{deg2rad(-10.0), deg2rad(120.0)}));
        REQUIRE(is_drawable(m, A));
        REQUIRE_FALSE(is_drawable(m, B));
        auto const Q = clip_at(A, B, m.limit);
        // on the plane, relative to the size of the terms
        value_t const on =
            value_t(wdg(Q, m.limit)) / (nrm(to_vec3d(Q)) * nrm(to_vec3d(m.limit)));
        CHECK(std::abs(on) < 1.0e-12);
        // between A and B
        vec3d const ab = to_vec3d(B) - to_vec3d(A);
        value_t const f =
            value_t(dot(to_vec3d(Q) - to_vec3d(A), ab)) / value_t(dot(ab, ab));
        CHECK(f > 0.0);
        CHECK(f < 1.0);

        // limit_outline: every point is on the ellipsoid AND on the limit plane
        for (auto const kind : azimuthal_test::all_kinds) {
            auto const mk = make_azimuthal_map(berlin, kind, wgs84, {.height = 2000.0e3});
            value_t off_ell = 0.0, off_plane = 0.0;
            for (auto const& X : limit_outline(mk, 72)) {
                off_ell = std::max(off_ell, std::abs(X.x * X.x / aa + X.y * X.y / aa +
                                                     X.z * X.z / bb - 1.0));
                auto const Xl = to_local(mk, X);
                off_plane = std::max(off_plane,
                                     std::abs(value_t(wdg(Xl, mk.limit))) /
                                         (nrm(to_vec3d(Xl)) * nrm(to_vec3d(mk.limit))));
            }
            fmt::println("    {:13}: limit outline off the ellipsoid {:.1e}, off the "
                         "plane {:.1e}",
                         kind, off_ell, off_plane);
            CHECK(off_ell < 1.0e-14);
            CHECK(off_plane < 1.0e-12);
        }
        // and on a sphere the orthographic outline is the circle of radius R
        {
            value_t const R = 6371000.0;
            ellipsoid const sphere{R, R};
            auto const mk = make_azimuthal_map(berlin, azimuthal::orthographic, sphere);
            value_t worst = 0.0;
            for (auto const& X : limit_outline(mk, 72)) {
                worst = std::max(worst, std::abs(nrm(project(mk, to_local(mk, X))) - R));
            }
            CHECK(worst < 1.0e-6);
        }

        // the settings each kind refuses
        CHECK_THROWS_AS(
            make_azimuthal_map(berlin, azimuthal::perspective, wgs84, {.height = 0.0}),
            std::invalid_argument);
        CHECK_THROWS_AS(make_azimuthal_map(berlin, azimuthal::gnomonic, wgs84,
                                           {.max_angle = deg2rad(90.0)}),
                        std::invalid_argument);
        CHECK_THROWS_AS(make_azimuthal_map(berlin, azimuthal::stereographic, wgs84,
                                           {.max_angle = deg2rad(180.0)}),
                        std::invalid_argument);
    }

    TEST_CASE("pga3dp: azimuthal projections against the EPSG ellipsoidal methods")
    {
        fmt::println(
            "pga3dp: azimuthal projections against the EPSG ellipsoidal methods");
        using namespace azimuthal_test;

        // The EPSG formulas (IOGP Guidance Note 7-2), written out independently of the
        // library: the topocentric frame by its rotation matrix (method 9837), and the
        // three ellipsoidal azimuthal methods built on it or beside it.
        geo_pos const st{deg2rad(52.523765), deg2rad(13.399603), 0.0}; // Berlin
        value_t const a = wgs84.r_equator;
        value_t const e2 = wgs84.e_sq();
        value_t const e = std::sqrt(e2);
        value_t const sp0 = std::sin(st.lat), cp0 = std::cos(st.lat);
        value_t const sl0 = std::sin(st.lon), cl0 = std::cos(st.lon);
        value_t const nu0 = a / std::sqrt(1.0 - e2 * sp0 * sp0);
        auto const S = geo_to_ecef(st);

        // topocentric east/north/up of an ECEF point (EPSG 9837)
        auto topo = [&](vec3dp const& P) {
            value_t const dx = P.x - S.x, dy = P.y - S.y, dz = P.z - S.z;
            return vec3d{-dx * sl0 + dy * cl0,
                         -dx * sp0 * cl0 - dy * sp0 * sl0 + dz * cp0,
                         dx * cp0 * cl0 + dy * cp0 * sl0 + dz * sp0};
        };
        // orthographic (EPSG 9840)
        auto epsg_ortho = [&](geo_pos const& p) {
            value_t const sp = std::sin(p.lat), cp = std::cos(p.lat);
            value_t const dl = p.lon - st.lon;
            value_t const nu = a / std::sqrt(1.0 - e2 * sp * sp);
            return vec2d{nu * cp * std::sin(dl),
                         nu * (sp * cp0 - cp * sp0 * std::cos(dl)) +
                             e2 * (nu0 * sp0 - nu * sp) * cp0};
        };
        // vertical perspective (EPSG 9838), viewpoint at height hv above the origin
        value_t const hv = 2000.0e3;
        auto epsg_persp = [&](geo_pos const& p) {
            auto const t = topo(geo_to_ecef(p));
            return vec2d{t.x * hv / (hv - t.z), t.y * hv / (hv - t.z)};
        };
        // oblique stereographic (EPSG 9809), k0 = 1, no false origin: through the
        // conformal sphere of radius sqrt(rho0 nu0)
        value_t const rho0 = a * (1.0 - e2) / std::pow(1.0 - e2 * sp0 * sp0, 1.5);
        value_t const Rc = std::sqrt(rho0 * nu0);
        value_t const n = std::sqrt(1.0 + e2 * cp0 * cp0 * cp0 * cp0 / (1.0 - e2));
        value_t const S1 = (1.0 + sp0) / (1.0 - sp0);
        value_t const S2 = (1.0 - e * sp0) / (1.0 + e * sp0);
        value_t const w1 = std::pow(S1 * std::pow(S2, e), n);
        value_t const sin_chi0_1 = (w1 - 1.0) / (w1 + 1.0);
        value_t const cc =
            (n + sp0) * (1.0 - sin_chi0_1) / ((n - sp0) * (1.0 + sin_chi0_1));
        value_t const w2 = cc * w1;
        value_t const chi0 = std::asin((w2 - 1.0) / (w2 + 1.0));
        auto epsg_stereo = [&](geo_pos const& p) {
            value_t const sp = std::sin(p.lat);
            value_t const dL = n * (p.lon - st.lon);
            value_t const Sa = (1.0 + sp) / (1.0 - sp);
            value_t const Sb = (1.0 - e * sp) / (1.0 + e * sp);
            value_t const w = cc * std::pow(Sa * std::pow(Sb, e), n);
            value_t const chi = std::asin((w - 1.0) / (w + 1.0));
            value_t const B = 1.0 + std::sin(chi) * std::sin(chi0) +
                              std::cos(chi) * std::cos(chi0) * std::cos(dL);
            return vec2d{2.0 * Rc * std::cos(chi) * std::sin(dL) / B,
                         2.0 * Rc *
                             (std::sin(chi) * std::cos(chi0) -
                              std::cos(chi) * std::sin(chi0) * std::cos(dL)) /
                             B};
        };

        auto const mo = make_azimuthal_map(st, azimuthal::orthographic);
        auto const mp =
            make_azimuthal_map(st, azimuthal::perspective, wgs84, {.height = hv});
        auto const ms = make_azimuthal_map(st, azimuthal::stereographic);

        value_t err_o = 0.0, err_p = 0.0, dev_s = 0.0, rel_s = 0.0;
        for (int ilat = 30; ilat <= 72; ilat += 3) {
            for (int ilon = -30; ilon <= 45; ilon += 3) {
                geo_pos const p{deg2rad(ilat), deg2rad(ilon), 0.0};
                auto const P = geo_to_ecef(p);
                if (is_drawable(mo, to_local(mo, P))) {
                    err_o = std::max(err_o, dist2d(project(mo, p), epsg_ortho(p)));
                }
                if (is_drawable(mp, to_local(mp, P))) {
                    err_p = std::max(err_p, dist2d(project(mp, p), epsg_persp(p)));
                }
                auto const xs = project(ms, p);
                value_t const r = nrm(xs);
                value_t const dv = dist2d(xs, epsg_stereo(p));
                dev_s = std::max(dev_s, dv);
                if (r > 100.0e3) rel_s = std::max(rel_s, dv / r);
            }
        }
        fmt::println("    orthographic  vs EPSG 9840: max {:.3e} m", err_o);
        fmt::println("    perspective   vs EPSG 9838: max {:.3e} m", err_p);
        fmt::println("    stereographic vs EPSG 9809: max {:.3e} m, max {:.3e} of the "
                     "distance from the station (lat 30..72, lon -30..45)",
                     dev_s, rel_s);
        // the two EPSG methods that ARE the tangent-plane construction agree with it
        CHECK(err_o < 1.0e-6);
        CHECK(err_p < 1.0e-6);
        // the oblique stereographic routes through a conformal sphere and differs, by
        // about the flattening; the size is measured here and stated in the header
        CHECK(dev_s > 1.0);
        CHECK(rel_s < 1.0e-3); // measured 3.2e-4
    }

    TEST_CASE("pga3dp: the stereographic projection is a CGA inversion (cross-check)")
    {
        // Two independent constructions of one map. On a sphere of radius R the
        // stereographic projection from the antipode C onto the plane tangent at the
        // station S is the INVERSION in the sphere centred at C with radius 2R: an
        // inversion keeps every ray from its centre, and it sends the sphere through C to
        // the plane perpendicular to OC at distance (2R)^2 / (2R) = 2R from C -- the
        // tangent plane at S. The library builds the map as a PGA meet (the line from C
        // through P, met with the plane); CGA does the inversion as one sandwich. The two
        // share no code. The inversion is taken in units of R: a round point carries
        // |p|^2 / 2 in its e_inf part, which at earth scale would cost most of the
        // digits.
        fmt::println(
            "pga3dp: the stereographic projection is a CGA inversion (cross-check)");
        using namespace azimuthal_test;

        value_t const R = 6371000.0;
        ellipsoid const sphere{R, R};
        geo_pos const st{deg2rad(52.5), deg2rad(13.4), 0.0};
        auto const m = make_azimuthal_map(st, azimuthal::stereographic, sphere);

        auto const S = to_vec3d(geo_to_ecef(st, sphere)) * (1.0 / R); // unit sphere
        auto const f = enu_at(st, sphere);
        vec3d const east{f.east.x, f.east.y, f.east.z};
        vec3d const north{f.north.x, f.north.y, f.north.z};
        vec3d const up{f.up.x, f.up.y, f.up.z};

        // the stereographic map as an inversion, for a given inversion radius (in R)
        auto by_inversion = [&](geo_pos const& p, value_t k) {
            auto const inv = hd::ga::cga::sphere3dc(-1.0 * S, k);
            auto const P = to_vec3d(geo_to_ecef(p, sphere)) * (1.0 / R);
            auto const X =
                hd::ga::cga::invert_on(hd::ga::cga::round_point3dc(P, 0.0), inv);
            vec3d const d = hd::ga::cga::position(X) - S; // from the station, units of R
            return std::array<value_t, 3>{R * value_t(dot(d, east)),
                                          R * value_t(dot(d, north)),
                                          R * value_t(dot(d, up))};
        };

        value_t worst = 0.0, off_plane = 0.0, worst_wrong = 1e300;
        int n = 0;
        for (int ilat = -80; ilat <= 80; ilat += 5) {
            for (int ilon = -180; ilon < 180; ilon += 5) {
                geo_pos const p{deg2rad(ilat), deg2rad(ilon), 0.0};
                auto const P = to_local(m, geo_to_ecef(p, sphere));
                if (!is_drawable(m, P)) continue;
                ++n;
                auto const x = project(m, P);
                auto const c = by_inversion(p, 2.0);
                worst = std::max(worst, std::hypot(x.x - c[0], x.y - c[1]));
                off_plane = std::max(off_plane, std::abs(c[2]));
                // falsified: a radius 1 % off is a different map, metres to km away
                if (std::hypot(x.x, x.y) > 1.0e5) {
                    auto const w = by_inversion(p, 2.02);
                    worst_wrong =
                        std::min(worst_wrong, std::hypot(x.x - w[0], x.y - w[1]));
                }
            }
        }
        fmt::println("    {} points: PGA meet vs CGA inversion {:.2e} m, the inversion's "
                     "image off the tangent plane {:.2e} m; with the radius 1 % off at "
                     "least {:.0f} m",
                     n, worst, off_plane, worst_wrong);
        CHECK(n > 1000);
        CHECK(worst < 1.0e-6);
        CHECK(off_plane < 1.0e-6);
        CHECK(worst_wrong > 100.0);
    }

    TEST_CASE("pga3dp: azimuthal projections - the area excess goes with 1 / depth")
    {
        // A centre at depth D below the tangent plane, on the normal, stretches a point
        // at distance s from the station by 1 + s^2 / (2 rho D): against the orthographic
        // map (D infinite) the area grows by 2 s^2 / (rho D). So the excesses of the
        // gnomonic (D ~ rho), stereographic (D ~ 2 rho) and perspective (D = -H) maps
        // stand in the ratios of their 1/D -- for any region. On the ellipsoid the
        // gnomonic centre, the geocentre, is off the normal, which adds a term odd in the
        // position: it cancels over a region centred on the station and shows over one
        // that is not.
        fmt::println(
            "pga3dp: azimuthal projections - the area excess goes with 1 / depth");

        geo_pos const st{deg2rad(49.0), deg2rad(9.0), 0.0};
        // the area enclosed by a lat/lon box, densified, in the plane of map m
        auto box_area = [&](azimuthal_map const& m, value_t la0, value_t la1, value_t lo0,
                            value_t lo1) {
            std::vector<geo_pos> const corners{{deg2rad(la0), deg2rad(lo0), 0.0},
                                               {deg2rad(la0), deg2rad(lo1), 0.0},
                                               {deg2rad(la1), deg2rad(lo1), 0.0},
                                               {deg2rad(la1), deg2rad(lo0), 0.0}};
            std::vector<vec2d> ring;
            for (size_t i = 0; i < 4; ++i) {
                ring.push_back(project(m, corners[i]));
                for (auto const& q :
                     densify(corners[i], corners[(i + 1) % 4], deg2rad(0.01)))
                    ring.push_back(project(m, q));
            }
            value_t a = 0.0;
            for (size_t i = 0; i < ring.size(); ++i)
                a += 0.5 * value_t(wdg(ring[i], ring[(i + 1) % ring.size()]));
            return std::abs(a);
        };
        auto excess = [&](azimuthal_map const& m, std::array<value_t, 4> const& b) {
            auto const mo = make_azimuthal_map(st, azimuthal::orthographic);
            return box_area(m, b[0], b[1], b[2], b[3]) /
                       box_area(mo, b[0], b[1], b[2], b[3]) -
                   1.0;
        };

        auto const ms = make_azimuthal_map(st, azimuthal::stereographic);
        auto const mp = make_azimuthal_map(st, azimuthal::perspective);
        auto const mg = make_azimuthal_map(st, azimuthal::gnomonic);
        auto mg_on = mg; // the gnomonic centre moved onto the normal, same depth
        mg_on.C = vec3dp{0.0, 0.0, mg.C.z, 1.0};
        value_t const Ds = -ms.C.z, Dg = -mg.C.z, H = mp.C.z;

        std::array<value_t, 4> const centred{48.0, 50.0, 7.5, 10.5}; // around the station
        std::array<value_t, 4> const uneven{48.5, 51.0, 8.0, 10.0};  // mostly north of it
        value_t const s_c = excess(ms, centred), s_u = excess(ms, uneven);
        value_t const p_u = excess(mp, uneven);
        value_t const g_c = excess(mg, centred), g_u = excess(mg, uneven);
        value_t const g_on = excess(mg_on, uneven);
        fmt::println("    perspective/stereographic {:.4f} (1/D: {:.4f}); gnomonic/"
                     "stereographic: centred {:.4f}, uneven {:.4f}, uneven on the normal "
                     "{:.4f} (1/D: {:.4f}); geocentre {:.1f} km off the normal",
                     p_u / s_u, -Ds / H, g_c / s_c, g_u / s_u, g_on / s_u, Ds / Dg,
                     std::hypot(mg.C.x, mg.C.y) / 1e3);
        CHECK(std::abs(p_u / s_u + Ds / H) < 2.0e-3);
        CHECK(std::abs(g_on / s_u - Ds / Dg) < 2.0e-3); // on the normal: the 1/D ratio
        CHECK(std::abs(g_c / s_c - Ds / Dg) < 0.01);    // centred: the tilt cancels
        CHECK(std::abs(g_u / s_u - Ds / Dg) > 0.02);    // uneven: it shows
    }

    TEST_CASE("geodesics: transverse Mercator against PROJ, EPSG and its own inverse")
    {
        fmt::println(
            "geodesics: transverse Mercator against PROJ, EPSG and its own inverse");
        using namespace azimuthal_test;

        // UTM zone 32 on GRS80 (ETRS89 / UTM 32N, EPSG:25832). The references are PROJ
        // 9.9.0: `cs2cs -f %.6f +proj=longlat +ellps=GRS80 +to +proj=utm +zone=32
        // +ellps=GRS80`, i.e. its own (Poder/Engsager) series -- an independent
        // implementation of the same map
        struct ref {
            value_t lon, lat, e, n;
        };
        std::array<ref, 8> const proj{
            {{9.177734, 48.775817, 513058.154680, 5402550.141164},
             {9.190393, 48.896233, 513954.727401, 5415938.071340},
             {8.411368, 48.463876, 456485.868948, 5368027.523841},
             {6.0, 48.0, 276224.084601, 5320655.789070},
             {12.0, 60.0, 667294.821127, 6655205.483512},
             {9.0, 0.0, 500000.0, 0.0},
             {3.0, 80.0, 383885.348661, 8887579.007620},
             {13.0, -33.0, 873787.712841, -3658400.226820}}};
        auto const utm32 = utm_zone(32);
        value_t err_proj = 0.0;
        for (auto const& r : proj) {
            auto const x =
                tm_forward(geo_pos{deg2rad(r.lat), deg2rad(r.lon), 0.0}, utm32, grs80);
            err_proj = std::max(err_proj, dist2d(x, vec2d{r.e, r.n}));
        }

        // the EPSG Guidance Note 7-2 example (EPSG method 9807): OSGB 1936 / British
        // National Grid on Airy 1830, 50 deg 30' N, 0 deg 30' E -> E 577274.99, N
        // 69740.50 as published (rounded to cm, by the USGS series); PROJ gives
        // 577274.9838, 69740.4923
        ellipsoid const airy{6377563.396, 6377563.396 * (1.0 - 1.0 / 299.3249646)};
        transverse_mercator const bng{deg2rad(49.0), deg2rad(-2.0), 0.9996012717,
                                      400000.0, -100000.0};
        auto const xb = tm_forward(geo_pos{deg2rad(50.5), deg2rad(0.5), 0.0}, bng, airy);
        value_t const err_epsg = dist2d(xb, vec2d{577274.99, 69740.50});
        value_t const err_bng_proj = dist2d(xb, vec2d{577274.9838, 69740.4923});

        // on a sphere the map has a closed form (Snyder, eq. 8-1/8-3):
        // x = k0 R atanh(sin(dl) cos(lat)), y = k0 R atan2(tan(lat), cos(dl))
        value_t const R = 6371000.0;
        ellipsoid const sphere{R, R};
        transverse_mercator const tms{0.0, deg2rad(9.0), 0.9996, 0.0, 0.0};
        value_t err_sphere = 0.0;
        for (int ilat = -80; ilat <= 80; ilat += 10) {
            for (int dl = -6; dl <= 6; dl += 2) {
                value_t const la = deg2rad(ilat), d = deg2rad(dl);
                auto const x =
                    tm_forward(geo_pos{la, deg2rad(9.0) + d, 0.0}, tms, sphere);
                vec2d const xs{0.9996 * R * std::atanh(std::sin(d) * std::cos(la)),
                               0.9996 * R * std::atan2(std::tan(la), std::cos(d))};
                err_sphere = std::max(err_sphere, dist2d(x, xs));
            }
        }

        // the round trip across a zone and beyond, in metres on the ground
        value_t err_trip = 0.0;
        for (int ilat = -84; ilat <= 84; ilat += 4) {
            for (int dl = -6; dl <= 6; ++dl) {
                geo_pos const p{deg2rad(ilat), deg2rad(9.0 + dl), 0.0};
                auto const q = tm_inverse(tm_forward(p, utm32, grs80), utm32, grs80);
                err_trip = std::max({err_trip, 6.4e6 * std::abs(q.lat - p.lat),
                                     6.4e6 * std::cos(p.lat) * std::abs(q.lon - p.lon)});
            }
        }

        fmt::println("    vs PROJ {:.2e} m; EPSG example {:.2e} m (PROJ there {:.2e} m); "
                     "sphere {:.2e} m; round trip {:.2e} m",
                     err_proj, err_epsg, err_bng_proj, err_sphere, err_trip);
        CHECK(err_proj < 1.0e-5);
        // the published values carry the USGS series' own ~8 mm (PROJ is 8 mm off them
        // too) and a rounding to cm; PROJ's value at the same point is the tight check
        CHECK(err_epsg < 0.02);
        CHECK(err_bng_proj < 1.0e-4);
        CHECK(err_sphere < 1.0e-6);
        CHECK(err_trip < 1.0e-6);

        // falsify the pin: a central meridian one zone off is metres away, not
        // micrometres
        auto const x31 = tm_forward(geo_pos{deg2rad(48.775817), deg2rad(9.177734), 0.0},
                                    utm_zone(31), grs80);
        CHECK(dist2d(x31, vec2d{proj[0].e, proj[0].n}) > 1.0e3);
        CHECK_THROWS_AS(utm_zone(0), std::invalid_argument);
    }

    TEST_CASE("geodesics: a Helmert transformation and a map prepared as linear maps")
    {
        // to_linear_map(t) is helmert_apply as one matrix, to_camera(m) the way from ECEF
        // over the local frame into the map as one 3 x 4 matrix: each against the
        // functions it stands for, for points, and the exomorphism for lines. Measured:
        // the points 2.8e-9 m apart (ECEF coordinates of 6e6 m), there and back 1.9e-9 m,
        // the lines 2.4e-15 relative; the map points 5.7e-16 of their distance from the
        // station, and the limit plane in ECEF decides as is_drawable does.
        std::vector<geo_pos> places;
        for (double const la : {-61.0, -12.5, 0.0, 33.0, 52.5, 78.0})
            for (double const lo : {-170.0, -35.0, 0.0, 13.4, 101.0})
                places.push_back(geo_pos{deg2rad(la), deg2rad(lo), 250.0 * lo});
        helmert7 const h = make_helmert7(598.1, 73.7, 418.2, 0.202, 0.045, -2.455, 6.7);
        auto dist3 = [](vec3dp const& a, vec3dp const& b) {
            return std::sqrt(
                value_t(hd::ga::detail::coeff_sq(vec3dp(unitize(a) - unitize(b)))));
        };
        value_t worst_h = 0.0, worst_back = 0.0, worst_line = 0.0, other = 1.0e9;
        for (auto const& t : {helmert_transform_position_vector(h),
                              helmert_transform_coordinate_frame(h)}) {
            linear_map3dp const f = to_linear_map(t), fi = inverse(f);
            for (size_t i = 0; i < places.size(); ++i) {
                vec3dp const X = geo_to_ecef(places[i], wgs84);
                vec3dp const Y = geo_to_ecef(places[(i + 7) % places.size()], wgs84);
                worst_h = std::max(worst_h, dist3(apply(f, X), helmert_apply(X, t)));
                worst_back = std::max(worst_back, dist3(apply(fi, apply(f, X)), X));
                bivec3dp const L = apply(f, wdg(X, Y));
                bivec3dp const K = wdg(helmert_apply(X, t), helmert_apply(Y, t));
                worst_line = std::max(
                    worst_line,
                    std::sqrt(value_t(hd::ga::detail::coeff_sq(bivec3dp(L - K))) /
                              value_t(hd::ga::detail::coeff_sq(K))));
                // FALSIFICATION: the scale left out
                auto t1 = t;
                t1.scale = 1.0;
                other = std::min(other,
                                 dist3(apply(to_linear_map(t1), X), helmert_apply(X, t)));
            }
        }
        CHECK(worst_h < 1.0e-8);
        CHECK(worst_back < 1.0e-7);
        CHECK(worst_line < 1.0e-14);
        CHECK(other > 1.0);

        geo_pos const station{deg2rad(49.0), deg2rad(8.4), 115.0};
        value_t worst_p = 0.0, wrong_c = 1.0e9;
        size_t drawn = 0, differ = 0;
        for (auto const kind : {azimuthal::orthographic, azimuthal::gnomonic,
                                azimuthal::stereographic, azimuthal::perspective}) {
            auto const m = make_azimuthal_map(station, kind);
            camera3dp const cam = to_camera(m);
            trivec3dp const limit = move3dp(m.limit, m.M); // the limit in ECEF
            auto shifted = m;
            shifted.C.x += (kind == azimuthal::orthographic) ? 0.01 : 1.0e4;
            camera3dp const off = to_camera(shifted);
            for (auto const& g : places) {
                vec3dp const X = geo_to_ecef(g, wgs84), Xl = to_local(m, X);
                if (is_drawable(m, Xl) != (value_t(wdg(X, limit)) > 0.0)) ++differ;
                if (!is_drawable(m, Xl)) continue;
                ++drawn;
                vec2d const a = project(m, Xl), b = to_vec2d(project(cam, X));
                value_t const size = 1.0e6 + ega::nrm(a);
                worst_p = std::max(worst_p, value_t(ega::nrm(a - b) / size));
                // FALSIFICATION: the center moved
                wrong_c = std::min(
                    wrong_c, value_t(ega::nrm(a - to_vec2d(project(off, X))) / size));
            }
        }
        CHECK(drawn > 30);
        CHECK(differ == 0);
        CHECK(worst_p < 1.0e-13);
        CHECK(wrong_c > 1.0e-7);
    }

    TEST_CASE("geodesics: Lambert azimuthal equal-area against PROJ, the sphere and area")
    {
        fmt::println(
            "geodesics: Lambert azimuthal equal-area against PROJ, the sphere and area");
        using namespace azimuthal_test;

        // ETRS89-LAEA (EPSG:3035) on GRS80. The references are PROJ 9.9.0: `cs2cs -f %.6f
        // +proj=longlat +ellps=GRS80 +to +proj=laea +lat_0=52 +lon_0=10 +x_0=4321000
        // +y_0=3210000 +ellps=GRS80` -- written as a proj string, because EPSG:3035
        // itself prints northing before easting
        struct ref {
            value_t lon, lat, e, n;
        };
        std::array<ref, 6> const epsg3035{
            {{10.0, 52.0, 4321000.0, 3210000.0},
             {13.4, 52.52, 4551697.475620, 3273252.407167},     // Berlin
             {-9.14, 38.72, 2665402.840046, 1946531.124408},    // Lisbon
             {24.94, 60.17, 5145382.161704, 4206177.504041},    // Helsinki
             {33.38, 35.17, 6436679.629092, 1670516.596678},    // Nicosia
             {-25.67, 37.74, 1282418.650395, 2359417.526939}}}; // Ponta Delgada
        auto const eu = etrs89_laea();
        value_t err_proj = 0.0;
        for (auto const& r : epsg3035) {
            auto const x =
                laea_forward(geo_pos{deg2rad(r.lat), deg2rad(r.lon), 0.0}, eu, grs80);
            err_proj = std::max(err_proj, dist2d(x, vec2d{r.e, r.n}));
        }
        // the polar aspect (the same formulas, D = 1): PROJ at +lat_0=90 +lon_0=0
        auto const north = laea_at(geo_pos{deg2rad(90.0), 0.0, 0.0});
        value_t const err_polar = std::max(
            dist2d(laea_forward(geo_pos{deg2rad(70.0), deg2rad(30.0), 0.0}, north, grs80),
                   vec2d{1110835.443764, -1924023.427448}),
            dist2d(
                laea_forward(geo_pos{deg2rad(80.0), deg2rad(-150.0), 0.0}, north, grs80),
                vec2d{-557704.525488, 965972.573757}));

        // on a sphere the map has a closed form (Snyder eq. 24-2..24-4): the orthographic
        // coordinates times k = sqrt(2 / (1 + cos c)), c the angle from the centre
        value_t const R = 6371000.0;
        ellipsoid const sphere{R, R};
        geo_pos const c0{deg2rad(40.0), deg2rad(-100.0), 0.0};
        auto const ms = laea_at(c0);
        value_t err_sphere = 0.0;
        for (int ilat = -60; ilat <= 85; ilat += 5) {
            for (int ilon = -180; ilon < 180; ilon += 10) {
                geo_pos const p{deg2rad(ilat), deg2rad(ilon), 0.0};
                value_t const dl = p.lon - c0.lon;
                value_t const cos_c = std::sin(c0.lat) * std::sin(p.lat) +
                                      std::cos(c0.lat) * std::cos(p.lat) * std::cos(dl);
                if (cos_c < -0.9) continue; // near the antipode the rim is ill-posed
                value_t const k = std::sqrt(2.0 / (1.0 + cos_c));
                vec2d const xs{k * R * std::cos(p.lat) * std::sin(dl),
                               k * R *
                                   (std::cos(c0.lat) * std::sin(p.lat) -
                                    std::sin(c0.lat) * std::cos(p.lat) * std::cos(dl))};
                err_sphere =
                    std::max(err_sphere, dist2d(laea_forward(p, ms, sphere), xs));
            }
        }

        // the round trip, in metres on the ground, out to 150 deg from the centre
        value_t err_trip = 0.0;
        for (int ilat = -88; ilat <= 88; ilat += 4) {
            for (int ilon = -170; ilon <= 180; ilon += 10) {
                geo_pos const p{deg2rad(ilat), deg2rad(ilon), 0.0};
                value_t const cos_c =
                    std::sin(eu.lat0) * std::sin(p.lat) +
                    std::cos(eu.lat0) * std::cos(p.lat) * std::cos(p.lon - eu.lon0);
                if (cos_c < std::cos(deg2rad(150.0))) continue;
                auto const q = laea_inverse(laea_forward(p, eu, grs80), eu, grs80);
                err_trip =
                    std::max({err_trip, 6.4e6 * std::abs(q.lat - p.lat),
                              6.4e6 * std::cos(p.lat) *
                                  std::abs(std::remainder(q.lon - p.lon, 2.0 * pi))});
            }
        }

        // AREA, the defining property: the shoelace area of a projected 2 x 2 deg cell
        // against the cell's area on the ellipsoid, integrated directly --
        // dA = M N cos(lat) dlat dlon (Simpson's rule), which uses neither q nor the map.
        // The orthographic map at the same centre is the falsifier: it shrinks a cell by
        // about cos(c), visibly so at the edge of Europe
        auto const cell_area = [](value_t la0, value_t la1, value_t dlon) {
            value_t const a = grs80.r_equator, e2 = grs80.e_sq();
            auto const f = [&](value_t la) {
                value_t const w = 1.0 - e2 * std::sin(la) * std::sin(la);
                return a * a * (1.0 - e2) * std::cos(la) / (w * w);
            };
            int const n = 200;
            value_t const hs = (la1 - la0) / n;
            value_t s = f(la0) + f(la1);
            for (int i = 1; i < n; ++i)
                s += f(la0 + i * hs) * ((i % 2) ? 4.0 : 2.0);
            return s * hs / 3.0 * dlon;
        };
        auto const cell_ring = [](value_t la0, value_t lo0, value_t d) {
            std::vector<geo_pos> ring;
            std::array<geo_pos, 4> const c{
                geo_pos{la0, lo0, 0.0}, geo_pos{la0, lo0 + d, 0.0},
                geo_pos{la0 + d, lo0 + d, 0.0}, geo_pos{la0 + d, lo0, 0.0}};
            for (size_t i = 0; i < 4; ++i) {
                ring.push_back(c[i]);
                for (auto const& q : densify(c[i], c[(i + 1) % 4], deg2rad(0.01)))
                    ring.push_back(q);
            }
            return ring;
        };
        auto const shoelace = [](std::vector<vec2d> const& pts) {
            value_t s = 0.0;
            for (size_t i = 0; i < pts.size(); ++i)
                s += value_t(ega::wdg(pts[i], pts[(i + 1) % pts.size()]));
            return 0.5 * std::abs(s);
        };
        auto const ortho = make_azimuthal_map(geo_pos{eu.lat0, eu.lon0, 0.0},
                                              azimuthal::orthographic, grs80);
        value_t const d2 = deg2rad(2.0);
        value_t err_area = 0.0, ortho_min = 1.0;
        for (int ilat = 34; ilat <= 68; ilat += 6) {
            for (int ilon = -26; ilon <= 34; ilon += 10) {
                auto const ring = cell_ring(deg2rad(ilat), deg2rad(ilon), d2);
                std::vector<vec2d> xl, xo;
                for (auto const& q : ring) {
                    xl.push_back(laea_forward(q, eu, grs80));
                    xo.push_back(project(ortho, q));
                }
                value_t const A = cell_area(deg2rad(ilat), deg2rad(ilat) + d2, d2);
                err_area = std::max(err_area, std::abs(shoelace(xl) / A - 1.0));
                ortho_min = std::min(ortho_min, shoelace(xo) / A);
            }
        }

        fmt::println("    vs PROJ {:.2e} m (polar {:.2e} m); sphere {:.2e} m; round trip "
                     "{:.2e} m; area {:.2e} relative (orthographic down to {:.3f})",
                     err_proj, err_polar, err_sphere, err_trip, err_area, ortho_min);
        CHECK(err_proj < 1.0e-5); // PROJ printed to the micrometre
        CHECK(err_polar < 1.0e-5);
        CHECK(err_sphere < 1.0e-6);
        CHECK(err_trip < 1.0e-6);
        CHECK(err_area < 1.0e-6);
        CHECK(ortho_min < 0.9); // the gate sees an area error where there is one

        // falsify the pin: a centre one degree off is tens of kilometres away
        lambert_azimuthal moved = eu;
        moved.lon0 += deg2rad(1.0);
        CHECK(dist2d(
                  laea_forward(geo_pos{deg2rad(52.52), deg2rad(13.4), 0.0}, moved, grs80),
                  vec2d{epsg3035[1].e, epsg3035[1].n}) > 1.0e4);
        // the centre's antipode has no image, and nothing lies outside the disc
        CHECK_THROWS_AS(laea_forward(geo_pos{-eu.lat0, eu.lon0 - pi, 0.0}, eu, grs80),
                        std::invalid_argument);
        CHECK_THROWS_AS(
            laea_inverse(vec2d{eu.false_easting + 1.3e7, eu.false_northing}, eu, grs80),
            std::invalid_argument);
    }

    TEST_CASE("geodesics: the inverse and direct geodesic problems against GeographicLib")
    {
        fmt::println(
            "geodesics: the inverse and direct geodesic problems against GeographicLib");

        // PROJ 9.9.0 `geod +ellps=WGS84 -I -f %.12f -F %.9f` (GeographicLib inside): lat1
        // lon1 lat2 lon2 [deg] -> azi1, the BACK azimuth at the end (azi2 + 180), s12
        // [m]. Six random pairs, then the hard cases: nearly antipodal, both on the
        // equator near and beyond (1 - f) pi, an end at a pole, a meridian over the pole
        struct ref {
            value_t la1, lo1, la2, lo2, az1, baz2, s12;
            bool azimuths_defined; // not for exactly antipodal pairs
        };
        std::array<ref, 17> const geod{{
            {-20.630168393436, -125.694297387179, 17.569890992855, -153.922936799685,
             -38.113823966920, 142.700696239580, 5230122.177321436, true},
            {4.115312342334, -48.351989911469, -62.128974631194, 2.676863948191,
             157.977361349993, -52.935808777266, 8517282.881914280, true},
            {-67.669664366606, -23.887553881541, -59.349064472009, -147.343315196209,
             -144.074468424510, 154.058853784575, 5184338.911628597, true},
            {38.209390653248, 138.374267148864, 50.289677181392, -167.625484230977,
             54.295203997955, -86.353070603796, 4409982.422893546, true},
            {-76.590171412407, -86.331707870217, 25.570124970071, 176.292926826770,
             -90.891490300096, 165.065101921821, 12939807.767353520, true},
            {49.199101291255, 59.406435896770, -26.544371780074, 151.227155335297,
             106.649416142299, -44.481796541033, 12319874.267119616, true},
            {50.05, 8.57, -50.05, -171.43, 0.0, 0.0, 20003931.458625447, false},
            {50.05, 8.57, -50.049999, -171.429999, -0.000147683655, 0.000147683652,
             20003931.347395327, true},
            {50.05, 8.57, -49.05, -170.43, -28.280567529852, 27.659453754547,
             19874885.317230910, true},
            {20.0, 0.0, -20.0, 179.5, 61.829889784520, -61.829889784520,
             19980861.908890963, true},
            {0.0, 0.0, 0.0, 10.0, 90.0, -90.0, 1113194.907932736, true},
            {0.0, 0.0, 0.0, 179.4, 83.826290472407, -83.826290472407, 19970715.516595997,
             true},
            {0.0, 0.0, 0.0, 179.6, 41.537175375185, -41.537175375185, 19989165.416035745,
             true},
            {0.0, 0.0, 0.5, 179.7, 15.556882793491, -15.557486109145, 19944127.420750458,
             true},
            {-90.0, 0.0, 10.0, 20.0, 20.0, -180.0, 11107820.562547095, true},
            {90.0, 0.0, -10.0, -50.0, -130.0, 0.0, 11107820.562547095, true},
            {40.0, -100.0, 40.0, 80.0, 0.0, 0.0, 11144873.397924416, true},
        }};
        value_t err_s = 0.0, err_az = 0.0, err_trip = 0.0;
        for (auto const& r : geod) {
            geo_pos const a{deg2rad(r.la1), deg2rad(r.lo1), 0.0};
            geo_pos const b{deg2rad(r.la2), deg2rad(r.lo2), 0.0};
            auto const g = geodesic_inverse(a, b, wgs84);
            err_s = std::max(err_s, std::abs(g.s12 - r.s12));
            if (r.azimuths_defined) {
                // as arc length at the far end: an angle error times the distance
                err_az = std::max(
                    {err_az,
                     r.s12 * std::abs(std::remainder(g.azi1 - deg2rad(r.az1), 2.0 * pi)),
                     r.s12 * std::abs(std::remainder(g.azi2 - deg2rad(r.baz2) - pi,
                                                     2.0 * pi))});
            }
            // the direct problem with GeographicLib's azimuth and distance must land on b
            auto const d = geodesic_direct(a, deg2rad(r.az1), r.s12, wgs84);
            err_trip = std::max(
                err_trip, std::hypot(6.4e6 * (d.pos.lat - b.lat),
                                     6.4e6 * std::cos(b.lat) *
                                         std::remainder(d.pos.lon - b.lon, 2.0 * pi)));
        }

        // on a sphere the inverse problem has a closed form: the central angle and the
        // spherical azimuth (Snyder eqs. 5-3a, 5-4b)
        value_t const R = 6371000.0;
        ellipsoid const sphere{R, R};
        value_t err_sphere = 0.0, err_sym = 0.0, err_rt = 0.0;
        for (int ila = -80; ila <= 80; ila += 20) {
            for (int jla = -85; jla <= 85; jla += 17) {
                for (int dl = -175; dl <= 180; dl += 25) {
                    geo_pos const a{deg2rad(ila), deg2rad(5.0), 0.0};
                    geo_pos const b{deg2rad(jla), deg2rad(5.0 + dl), 0.0};
                    value_t const l = b.lon - a.lon;
                    value_t const c = std::acos(
                        std::clamp(std::sin(a.lat) * std::sin(b.lat) +
                                       std::cos(a.lat) * std::cos(b.lat) * std::cos(l),
                                   value_t(-1.0), value_t(1.0)));
                    auto const gs = geodesic_inverse(a, b, sphere);
                    value_t const az =
                        std::atan2(std::cos(b.lat) * std::sin(l),
                                   std::cos(a.lat) * std::sin(b.lat) -
                                       std::sin(a.lat) * std::cos(b.lat) * std::cos(l));
                    err_sphere =
                        std::max({err_sphere, std::abs(gs.s12 - R * c),
                                  R * std::abs(std::remainder(gs.azi1 - az, 2.0 * pi)) *
                                      std::sin(c)});
                    // on WGS84: symmetric, and the direct problem undoes the inverse
                    auto const g = geodesic_inverse(a, b, wgs84);
                    auto const h = geodesic_inverse(b, a, wgs84);
                    err_sym = std::max(err_sym, std::abs(g.s12 - h.s12));
                    auto const d = geodesic_direct(a, g.azi1, g.s12, wgs84);
                    err_rt = std::max(
                        err_rt,
                        std::hypot(6.4e6 * (d.pos.lat - b.lat),
                                   6.4e6 * std::cos(b.lat) *
                                       std::remainder(d.pos.lon - b.lon, 2.0 * pi)));
                }
            }
        }

        // a route: both ends included, no step longer than asked, all on the path
        geo_pos const fra{deg2rad(50.050677), deg2rad(8.571823), 0.0};
        geo_pos const syd{deg2rad(-33.936583), deg2rad(151.166067), 0.0};
        auto const route = geodesic_path(fra, syd, 500.0e3, wgs84);
        value_t longest = 0.0, total = 0.0;
        for (size_t i = 1; i < route.size(); ++i) {
            value_t const step = geodesic_inverse(route[i - 1], route[i], wgs84).s12;
            longest = std::max(longest, step);
            total += step;
        }
        value_t const s_fs = geodesic_inverse(fra, syd, wgs84).s12;

        fmt::println("    vs GeographicLib: s {:.2e} m, azimuths {:.2e} m, direct {:.2e} "
                     "m; sphere {:.2e} m; symmetry {:.2e} m, round trip {:.2e} m; "
                     "FRA-SYD {:.3f} km in {} steps",
                     err_s, err_az, err_trip, err_sphere, err_sym, err_rt, s_fs / 1e3,
                     route.size() - 1);
        CHECK(err_s < 1.0e-5);
        CHECK(err_az < 1.0e-5);
        CHECK(err_trip < 1.0e-5);
        CHECK(err_sphere < 1.0e-6);
        CHECK(err_sym < 1.0e-6);
        CHECK(err_rt < 1.0e-5);
        CHECK(longest <= 500.0e3 + 1.0e-6);
        CHECK(std::abs(total - s_fs) < 1.0e-4); // the points lie on the path
        CHECK(route.size() == 34);              // ceil(16 490.233 km / 500 km) steps

        // falsify the pin: the sphere's answer is kilometres off on the ellipsoid (4.2 km
        // for Frankfurt - Sydney, measured)
        CHECK(std::abs(geodesic_inverse(fra, syd, sphere).s12 - s_fs) > 1.0e3);
    }

    TEST_CASE("geodesics: azimuthal equidistant against PROJ, and straight routes")
    {
        fmt::println(
            "geodesics: azimuthal equidistant against PROJ, and straight routes");
        using namespace azimuthal_test;

        // PROJ 9.9.0: `cs2cs -f %.6f +proj=longlat +ellps=WGS84 +to +proj=aeqd
        // +lat_0=50.050677 +lon_0=8.571823 +ellps=WGS84` -- Frankfurt airport; Sydney,
        // New York JFK, Honolulu, Auckland, a point next to Frankfurt's antipode
        struct ref {
            value_t lon, lat, x, y;
        };
        std::array<ref, 5> const fra_refs{
            {{151.166067, -33.936583, 15807946.680345, 4694317.626501},
             {-73.786327, 40.64596, -5650330.698446, 2565532.550647},
             {-157.919783, 21.332022, -2729671.755875, 11671685.075351},
             {174.791719, -37.006355, 12148559.093350, 13536441.081567},
             {-171.43, -50.05, 93743.816098, 20003636.193528}}};
        geo_pos const fra{deg2rad(50.050677), deg2rad(8.571823), 0.0};
        auto const m = aeqd_at(fra);
        value_t err_proj = 0.0;
        for (auto const& r : fra_refs) {
            auto const x =
                aeqd_forward(geo_pos{deg2rad(r.lat), deg2rad(r.lon), 0.0}, m, wgs84);
            err_proj = std::max(err_proj, dist2d(x, vec2d{r.x, r.y}));
        }
        // the polar aspect: PROJ at +lat_0=90 +lon_0=0
        auto const np = aeqd_at(geo_pos{0.5 * pi, 0.0, 0.0});
        value_t const err_polar = std::max(
            dist2d(aeqd_forward(geo_pos{deg2rad(70.0), deg2rad(30.0), 0.0}, np, wgs84),
                   vec2d{1116492.500771, -1933821.737605}),
            dist2d(aeqd_forward(geo_pos{deg2rad(-60.0), deg2rad(-150.0), 0.0}, np, wgs84),
                   vec2d{-8328019.274402, 14424552.509676}));

        // the defining property: a route FROM the centre is a straight line of its true
        // length. Every point of the Frankfurt - Sydney geodesic must lie on the line
        // from the origin to Sydney's map point, at its distance along the route
        geo_pos const syd{deg2rad(-33.936583), deg2rad(151.166067), 0.0};
        geo_pos const jfk{deg2rad(40.64596), deg2rad(-73.786327), 0.0};
        auto const xs = aeqd_forward(syd, m, wgs84);
        value_t const len_s = std::hypot(xs.x, xs.y);
        value_t off_line = 0.0, off_dist = 0.0, done = 0.0;
        auto const route = geodesic_path(fra, syd, 250.0e3, wgs84);
        for (size_t i = 0; i < route.size(); ++i) {
            if (i > 0) done += geodesic_inverse(route[i - 1], route[i], wgs84).s12;
            auto const x = aeqd_forward(route[i], m, wgs84);
            off_line = std::max(off_line, std::abs(value_t(ega::wdg(x, xs))) / len_s);
            off_dist = std::max(off_dist, std::abs(std::hypot(x.x, x.y) - done));
        }
        // the falsifier: the route between two OTHER airports (New York - Sydney) is not
        // straight on this map -- it bulges by thousands of kilometres
        auto const xj = aeqd_forward(jfk, m, wgs84);
        value_t bulge = 0.0;
        for (auto const& q : geodesic_path(jfk, syd, 250.0e3, wgs84)) {
            auto const x = aeqd_forward(q, m, wgs84);
            bulge = std::max(bulge, std::abs(value_t(ega::wdg(x - xj, xs - xj))) /
                                        dist2d(xs, xj));
        }

        // the round trip, out to 170 deg from the centre
        value_t err_trip = 0.0;
        for (int ila = -85; ila <= 85; ila += 10) {
            for (int ilo = -175; ilo <= 180; ilo += 15) {
                geo_pos const p{deg2rad(ila), deg2rad(ilo), 0.0};
                if (geodesic_inverse(fra, p, wgs84).s12 > 18.9e6) continue;
                auto const q = aeqd_inverse(aeqd_forward(p, m, wgs84), m, wgs84);
                err_trip =
                    std::max({err_trip, 6.4e6 * std::abs(q.lat - p.lat),
                              6.4e6 * std::cos(p.lat) *
                                  std::abs(std::remainder(q.lon - p.lon, 2.0 * pi))});
            }
        }

        fmt::println(
            "    vs PROJ {:.2e} m (polar {:.2e} m); a route from the centre: off "
            "its line {:.2e} m, off its length {:.2e} m; New York - Sydney "
            "bulges {:.0f} km; round trip {:.2e} m",
            err_proj, err_polar, off_line, off_dist, bulge / 1e3, err_trip);
        CHECK(err_proj < 1.0e-5); // PROJ printed to the micrometre
        CHECK(err_polar < 1.0e-5);
        CHECK(off_line < 1.0e-6);
        CHECK(off_dist < 1.0e-4);
        CHECK(bulge > 1.0e6);
        CHECK(err_trip < 1.0e-6);
        CHECK(dist2d(aeqd_forward(fra, m, wgs84), vec2d{}) < 1.0e-9);
    }

    TEST_CASE("geodesics: the Helmert transformation in both conventions against PROJ")
    {
        fmt::println(
            "geodesics: the Helmert transformation in both conventions against PROJ");
        using namespace azimuthal_test;

        // PROJ's towgs84 for the German DHDN (Bessel) datum, in published units
        auto const hp = make_helmert7(598.1, 73.7, 418.2, 0.202, 0.045, -2.455, 6.7);
        vec3dp const X{4157222.543, 664789.307, 4774952.099, 1.0};
        auto const dist3 = [](vec3dp const& a, vec3d const& b) {
            return std::hypot(a.x - b.x, a.y - b.y, a.z - b.z);
        };

        // PROJ 9.9.0: `cct -d 6 +proj=helmert +x=598.1 +y=73.7 +z=418.2 +rx=0.202
        // +ry=0.045 +rz=-2.455 +s=6.7 +convention=<c> [+exact]`; without +exact PROJ uses
        // EPSG's linearized rotation, with it three composed axis rotations
        vec3d const pv_lin{4157857.450623, 664813.304508, 4775402.035256};
        vec3d const pv_exa{4157857.450329, 664813.304462, 4775402.035203};
        vec3d const cf_lin{4157839.542159, 664921.617668, 4775402.547102};
        vec3d const cf_exa{4157839.541809, 664921.617609, 4775402.547100};
        auto const pv = helmert_position_vector(X, hp);
        auto const cf = helmert_coordinate_frame(X, hp);

        // an independent reference for the exact rotation: Rodrigues' formula about the
        // axis k = r / |r|, X' = t + (1 + ds) (X cos + (k x X) sin + k (k . X)(1 - cos))
        auto const rodrigues = [&](value_t sign) {
            vec3d const r{sign * hp.rx, sign * hp.ry, sign * hp.rz};
            value_t const th = std::sqrt(hp.rx * hp.rx + hp.ry * hp.ry + hp.rz * hp.rz);
            vec3d const k{r.x / th, r.y / th, r.z / th};
            vec3d const x{X.x, X.y, X.z};
            vec3d const kx{k.y * x.z - k.z * x.y, k.z * x.x - k.x * x.z,
                           k.x * x.y - k.y * x.x};
            value_t const kd = k.x * x.x + k.y * x.y + k.z * x.z;
            value_t const c = std::cos(th), s = std::sin(th), sc = 1.0 + hp.ds;
            return vec3d{hp.tx + sc * (x.x * c + kx.x * s + k.x * kd * (1.0 - c)),
                         hp.ty + sc * (x.y * c + kx.y * s + k.y * kd * (1.0 - c)),
                         hp.tz + sc * (x.z * c + kx.z * s + k.z * kd * (1.0 - c))};
        };
        value_t const err_rod =
            std::max(dist3(pv, rodrigues(1.0)), dist3(cf, rodrigues(-1.0)));

        // the second-order bound on the linearized form: |r|^2 |X| / 2
        value_t const r2 = hp.rx * hp.rx + hp.ry * hp.ry + hp.rz * hp.rz;
        value_t const bound = 0.5 * r2 * std::hypot(X.x, X.y, X.z);
        value_t const err_lin = std::max(dist3(pv, pv_lin), dist3(cf, cf_lin));
        value_t const err_exa = std::max(dist3(pv, pv_exa), dist3(cf, cf_exa));

        // the two conventions are one map with the rotation's sign flipped ...
        pga::helmert7 flipped = hp;
        flipped.rx = -hp.rx;
        flipped.ry = -hp.ry;
        flipped.rz = -hp.rz;
        value_t const err_flip = dist3(cf, vec3d{helmert_position_vector(X, flipped).x,
                                                 helmert_position_vector(X, flipped).y,
                                                 helmert_position_vector(X, flipped).z});
        // ... and confusing them costs 2 |r x X| (at most 2 |r| |X|)
        value_t const confusion = dist3(pv, vec3d{cf.x, cf.y, cf.z});

        // geodetic DHDN -> ETRS89 at Stuttgart: Bessel, Helmert, GRS80. PROJ: `cct -d 9
        // +proj=pipeline +step +proj=unitconvert +xy_in=deg +xy_out=rad +step +proj=cart
        // +ellps=bessel +step +proj=helmert ... +convention=position_vector +step +inv
        // +proj=cart +ellps=GRS80 +step +proj=unitconvert +xy_in=rad +xy_out=deg`
        ellipsoid const bessel{6377397.155, 6377397.155 * (1.0 - 1.0 / 299.1528128)};
        auto const g = ecef_to_geo(
            helmert_position_vector(
                geo_to_ecef(geo_pos{deg2rad(48.7758), deg2rad(9.1829), 0.0}, bessel), hp),
            grs80);
        value_t const err_geo =
            std::max({6.4e6 * std::abs(g.lat - deg2rad(48.774793672)),
                      6.4e6 * std::cos(g.lat) * std::abs(g.lon - deg2rad(9.181844358)),
                      std::abs(g.height - 51.760504052)});

        // the inverse, to first order: every parameter negated
        pga::helmert7 const neg{-hp.tx, -hp.ty, -hp.tz, -hp.rx, -hp.ry, -hp.rz, -hp.ds};
        value_t const err_back =
            dist3(helmert_position_vector(pv, neg), vec3d{X.x, X.y, X.z});

        fmt::println("    vs Rodrigues {:.2e} m; vs PROJ linearized {:.2e} m (bound "
                     "{:.2e} m), exact {:.2e} m; conventions {:.2e} m apart by sign, "
                     "{:.1f} m if confused; DHDN at Stuttgart {:.2e} m; negated {:.2e} m",
                     err_rod, err_lin, bound, err_exa, err_flip, confusion, err_geo,
                     err_back);
        CHECK(err_rod < 1.0e-7);
        CHECK(err_lin < bound);
        CHECK(err_exa < 1.0e-4);
        CHECK(err_flip < 1.0e-7);
        CHECK(confusion >
              100.0); // the falsifier: the conventions are not interchangeable
        CHECK(err_geo < 1.0e-3);
        CHECK(err_back < 1.0e-2);

        // no parameters, no change
        auto const id = helmert_coordinate_frame(X, pga::helmert7{});
        CHECK(dist3(id, vec3d{X.x, X.y, X.z}) < 1.0e-8);
    }

    TEST_CASE("geodesics: the exact inverse of the Helmert transformation")
    {
        fmt::println("geodesics: the exact inverse of the Helmert transformation");
        using namespace azimuthal_test;

        // the DHDN set of the case above; points on the surface around the globe and one
        // far out, so the rotation acts on every direction and on a long lever
        auto const hp = make_helmert7(598.1, 73.7, 418.2, 0.202, 0.045, -2.455, 6.7);
        auto const dist3 = [](vec3dp const& a, vec3dp const& b) {
            return std::hypot(a.x - b.x, a.y - b.y, a.z - b.z);
        };
        std::vector<vec3dp> pts{vec3dp{4157222.543, 664789.307, 4774952.099, 1.0}};
        for (auto const& [lat, lon] : {std::pair{0.0, 0.0},
                                       {0.0, 90.0},
                                       {-45.0, -120.0},
                                       {89.0, 170.0},
                                       {-89.9, 10.0}}) {
            pts.push_back(geo_to_ecef(geo_pos{deg2rad(lat), deg2rad(lon), 0.0}, grs80));
        }
        pts.push_back(vec3dp{4.2e7, -1.0e6, 3.0e5, 1.0}); // geostationary distance

        // each inverse undoes its namesake, either way round
        value_t err_trip = 0.0, err_trip_far = 0.0;
        for (size_t i = 0; i < pts.size(); ++i) {
            auto const& X = pts[i];
            value_t& err = (i + 1 < pts.size()) ? err_trip : err_trip_far;
            err = std::max(
                {err,
                 dist3(
                     helmert_position_vector_inverse(helmert_position_vector(X, hp), hp),
                     X),
                 dist3(helmert_coordinate_frame_inverse(helmert_coordinate_frame(X, hp),
                                                        hp),
                       X),
                 dist3(
                     helmert_position_vector(helmert_position_vector_inverse(X, hp), hp),
                     X),
                 dist3(helmert_coordinate_frame(helmert_coordinate_frame_inverse(X, hp),
                                                hp),
                       X)});
        }

        // an independent reference: x = R(-r) (x' - t) / (1 + ds), the rotation by
        // Rodrigues' formula about the axis k = r / |r| with the angle negated
        auto const rodrigues_back = [&](vec3dp const& Y, value_t sign) {
            value_t const th = std::sqrt(hp.rx * hp.rx + hp.ry * hp.ry + hp.rz * hp.rz);
            vec3d const k{sign * hp.rx / th, sign * hp.ry / th, sign * hp.rz / th};
            value_t const sc = 1.0 + hp.ds;
            vec3d const x{(Y.x - hp.tx) / sc, (Y.y - hp.ty) / sc, (Y.z - hp.tz) / sc};
            vec3d const kx{k.y * x.z - k.z * x.y, k.z * x.x - k.x * x.z,
                           k.x * x.y - k.y * x.x};
            value_t const kd = k.x * x.x + k.y * x.y + k.z * x.z;
            value_t const c = std::cos(th), s = -std::sin(th);
            return vec3dp{x.x * c + kx.x * s + k.x * kd * (1.0 - c),
                          x.y * c + kx.y * s + k.y * kd * (1.0 - c),
                          x.z * c + kx.z * s + k.z * kd * (1.0 - c), 1.0};
        };
        value_t err_rod = 0.0;
        for (auto const& Y : pts) {
            err_rod = std::max(
                {err_rod,
                 dist3(helmert_position_vector_inverse(Y, hp), rodrigues_back(Y, 1.0)),
                 dist3(helmert_coordinate_frame_inverse(Y, hp),
                       rodrigues_back(Y, -1.0))});
        }

        // the falsifiers: the first-order inverse (every parameter negated) misses by
        // millimetres, the other convention's inverse by the confusion of the two, and
        // an inverse that leaves the scale in by ds |X|
        auto const& X = pts.front();
        auto const pv = helmert_position_vector(X, hp);
        pga::helmert7 const neg{-hp.tx, -hp.ty, -hp.tz, -hp.rx, -hp.ry, -hp.rz, -hp.ds};
        value_t const err_neg = dist3(helmert_position_vector(pv, neg), X);
        value_t const err_conv = dist3(helmert_coordinate_frame_inverse(pv, hp), X);
        pga::helmert7 no_scale = hp;
        no_scale.ds = 0.0;
        value_t const err_scale = dist3(helmert_position_vector_inverse(pv, no_scale), X);

        fmt::println("    round trip {:.2e} m on the surface, {:.2e} m at 4.2e7 m; vs "
                     "Rodrigues {:.2e} m; "
                     "negated parameters {:.2e} m, the other convention {:.1f} m, the "
                     "scale left in {:.1f} m",
                     err_trip, err_trip_far, err_rod, err_neg, err_conv, err_scale);
        CHECK(err_trip < 1.0e-8);
        CHECK(err_trip_far < 1.0e-7);
        CHECK(err_rod < 1.0e-7);
        CHECK(err_neg > 1.0e-3);
        CHECK(err_conv > 100.0);
        CHECK(err_scale > 10.0);

        // no parameters, no change
        CHECK(dist3(helmert_position_vector_inverse(X, pga::helmert7{}), X) < 1.0e-8);
    }

    TEST_CASE("geodesics: a Helmert parameter set prepared once for many points")
    {
        fmt::println("geodesics: a Helmert parameter set prepared once for many points");

        // the prepared form builds the motor once. The per-call functions are this form
        // built and applied in one go, so they agree BIT FOR BIT by construction; the
        // check guards against the two ever diverging, in both conventions and both
        // directions (the per-call results themselves are pinned by the cases above)
        auto const hp = make_helmert7(598.1, 73.7, 418.2, 0.202, 0.045, -2.455, 6.7);
        auto const tpv = helmert_transform_position_vector(hp);
        auto const tcf = helmert_transform_coordinate_frame(hp);
        auto const same = [](vec3dp const& a, vec3dp const& b) {
            return a.x == b.x && a.y == b.y && a.z == b.z && a.w == b.w;
        };
        std::vector<vec3dp> pts{vec3dp{4157222.543, 664789.307, 4774952.099, 1.0},
                                vec3dp{4.2e7, -1.0e6, 3.0e5, 1.0}};
        for (auto const& [lat, lon] :
             {std::pair{0.0, 0.0}, {52.5, 13.4}, {-45.0, -120.0}, {-89.9, 10.0}}) {
            pts.push_back(geo_to_ecef(geo_pos{deg2rad(lat), deg2rad(lon), 0.0}, grs80));
        }
        int identical = 0;
        for (auto const& X : pts) {
            identical += same(helmert_apply(X, tpv), helmert_position_vector(X, hp));
            identical += same(helmert_apply(X, tcf), helmert_coordinate_frame(X, hp));
            identical += same(helmert_apply_inverse(X, tpv),
                              helmert_position_vector_inverse(X, hp));
            identical += same(helmert_apply_inverse(X, tcf),
                              helmert_coordinate_frame_inverse(X, hp));
        }
        fmt::println("   {} of {} results identical to the per-call functions", identical,
                     4 * pts.size());
        CHECK(identical == int(4 * pts.size()));

        // the scale is 1 + ds, and the two conventions are different transformations
        CHECK(tpv.scale == value_t(1.0) + hp.ds);
        auto const X = pts[0];
        auto const d = helmert_apply(X, tpv) - helmert_apply(X, tcf);
        CHECK(std::hypot(d.x, d.y, d.z) > 100.0);
        CHECK(fmt::format("{}", tpv).starts_with("helmert_transform(M = "));
    }

    TEST_CASE("geodesics: densify an edge that is straight in (lat, lon)")
    {
        fmt::println("geodesics: densify an edge that is straight in (lat, lon)");

        // along a parallel: 10 deg in steps of at most 1 deg -> 9 points between
        auto const d =
            densify(geo_pos{deg2rad(50.0), deg2rad(10.0), 0.0},
                    geo_pos{deg2rad(50.0), deg2rad(20.0), 100.0}, deg2rad(1.0));
        REQUIRE(d.size() == 9);
        CHECK(std::abs(d[0].lon - deg2rad(11.0)) < 1.0e-15);
        CHECK(std::abs(d[8].lon - deg2rad(19.0)) < 1.0e-15);
        CHECK(std::abs(d[4].lat - deg2rad(50.0)) < 1.0e-15);
        CHECK(std::abs(d[4].height - 50.0) < 1.0e-12);

        // across the 180-degree meridian the short way round: 2 deg, not 358 deg
        auto const w =
            densify(geo_pos{deg2rad(-16.0), deg2rad(179.0), 0.0},
                    geo_pos{deg2rad(-16.0), deg2rad(-179.0), 0.0}, deg2rad(0.5));
        REQUIRE(w.size() == 3);
        CHECK(std::abs(w[1].lon - deg2rad(180.0)) < 1.0e-14);

        // an edge shorter than the step needs nothing in between
        CHECK(densify(geo_pos{0.0, 0.0, 0.0}, geo_pos{0.001, 0.0, 0.0}, 0.01).empty());
        CHECK_THROWS_AS(densify(geo_pos{}, geo_pos{0.1, 0.0, 0.0}, 0.0),
                        std::invalid_argument);
    }

} // TEST_SUITE("PGA3DP: projections onto the tangent plane")
