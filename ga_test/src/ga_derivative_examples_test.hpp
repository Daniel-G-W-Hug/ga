// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// Examples for ga_docu.pdf, "Evaluating the derivative numerically", "Fields on a grid"
// and "Boundary conditions", in the order of the three sections; in the first two each
// test case carries the title of its paragraph. An example shows the calls the text
// describes and computes the numbers it states. Two more integrate a derivative, along a
// curve and over a box, and compare the result with the values on the boundary ("The
// integral theorem and the Green's function" in the same document). They are written to
// be read; the comment above each case names the test cases that check its subject in
// detail, in this folder:
//
//     ga_stencil_test.cpp    the schemes, the step, the quadrature rules, the grids and
//                            the Poisson solver
//     ga_ega3d_test.hpp      the operators on fields in space; the same cases for the
//                            plane are in ga_ega2d_test.hpp, for spacetime in
//                            ga_sta4ds_test.hpp
//
// The examples alone:  ga_stencil_test -tc='derivative example*'
/////////////////////////////////////////////////////////////////////////////////////////

#include <algorithm>   // std::max
#include <array>       // std::array
#include <cmath>       // std::sin, std::exp, ...
#include <limits>      // std::numeric_limits
#include <random>      // std::mt19937
#include <stdexcept>   // std::invalid_argument
#include <type_traits> // std::integral_constant
#include <vector>      // std::vector

#include "doctest/doctest.h"
#include "fmt/format.h"

#include "ga/ga_ega.hpp"

TEST_SUITE("derivative examples")
{
    using namespace hd::ga;
    using namespace hd::ga::ega;

    // In detail:
    //     "ega3d calculus: the four derivative types of nabla"
    //     "ega3d calculus: stencil schemes deliver their advertised order"
    //     "ega3d calculus: an operator refuses a scheme for another derivative"
    TEST_CASE("derivative example: the calls")
    {
        // a field is a function of the position that returns a multivector type
        auto A = [](vec3d const& r) { return vec3d{r.x, r.x, 0.0}; };
        vec3d const r0{0.37, -0.62, 0.81};

        mvec3d const N = nabla(A, r0);                // both parts: 1 + e12
        scalar3d const div_A = nabla_contract(A, r0); // the divergence
        bivec3d const curl_A = nabla_wdg(A, r0);      // the curl as a bivector
        CHECK(nrm(N - mvec3d(scalar3d(1.0), vec3d{}, e12_3d, pscalar3d(0.0))) < 1.0e-10);
        CHECK(std::abs(double(div_A) - 1.0) < 1.0e-10);
        CHECK(nrm(curl_A - e12_3d) < 1.0e-10);
        CHECK(nrm(dual(curl_A) - e3_3d) < 1.0e-10); // the curl as a vector

        // a field the differences do not reproduce exactly
        auto B = [](vec3d const& r) {
            return vec3d{std::sin(r.x) * r.y, r.x * r.z, std::cos(r.z)};
        };
        double const div_B = std::cos(r0.x) * r0.y - std::sin(r0.z);
        auto error = [&](scalar3d div) { return std::abs(double(div) - div_B); };

        // the order of accuracy: 2 by default, another even one as a template argument
        // or by a scheme, which is data and can be chosen at run time
        CHECK(error(nabla_contract(B, r0)) < 1.0e-10);
        CHECK(error(nabla_contract<4>(B, r0)) < 2.0e-12);
        for (int order : {2, 4, 6}) {
            fd_scheme const sc = central_scheme(1, order); // of the first derivative
            CHECK(sc.order == order);
            CHECK(error(gr0(nabla(B, r0, sc))) < 1.0e-10);
        }

        // the laplacian takes second derivatives and refuses a scheme for the first
        auto phi = [](vec3d const& r) { return scalar3d(std::sin(r.x) * r.y * r.y); };
        double const lap_phi = std::sin(r0.x) * (2.0 - r0.y * r0.y);
        CHECK(std::abs(double(gr0(laplacian<4>(phi, r0))) - lap_phi) < 1.0e-8);
        CHECK_THROWS_AS((void)laplacian(phi, r0, central_scheme(1, 2)),
                        std::invalid_argument);
    }

    // In detail:
    //     "ega3d calculus: a field of one grade, by its components"
    //     "central differences whose order the compiler knows"
    //     the times: ga_test/utilities/bench_field_operators.cpp
    TEST_CASE("derivative example: the cost")
    {
        auto A = [](vec3d const& r) {
            return vec3d{std::sin(r.y), r.x * r.z, std::exp(-r.x) * r.y};
        };
        vec3d const r0{0.3, -0.4, 0.7};
        double const h = 1.0e-5;

        // written out by hand: nine partial derivatives, dA[i] = (A(r + h e_i) - A(r - h
        // e_i)) / (2h), three of them summed to the divergence, six to the curl
        vec3d const e[3] = {e1_3d, e2_3d, e3_3d};
        vec3d dA[3];
        for (int i = 0; i < 3; ++i) {
            dA[i] = (A(r0 + h * e[i]) - A(r0 - h * e[i])) / (2.0 * h);
        }
        double const divergence = dA[0].x + dA[1].y + dA[2].z;
        bivec3d const curl{dA[1].z - dA[2].y, dA[2].x - dA[0].z, dA[0].y - dA[1].x};

        // the operator's two parts are the same sums
        CHECK(std::abs(double(nabla_contract(A, r0, h)) - divergence) < 1.0e-10);
        CHECK(nrm(nabla_wdg(A, r0, h) - curl) < 1.0e-10);

        // a field of mixed grades costs more; where its grades are functions of their
        // own, differentiate them one by one and add: the same multivector
        auto s = [](vec3d const& r) { return scalar3d(r.x * r.y); };
        auto mixed = [&](vec3d const& r) { return mvec3d(s(r)) + mvec3d(A(r)); };
        CHECK(nrm(nabla(mixed, r0, h) - (nabla(s, r0, h) + nabla(A, r0, h))) < 1.0e-10);
    }

    // In detail:
    //     "ega3d calculus: compact (Pade) schemes and grid derivatives"
    //     "fd_scheme: grid derivatives converge at the reported order"
    //     "fd_scheme: apply_scheme rejects what it cannot evaluate"
    TEST_CASE("derivative example: explicit and compact schemes")
    {
        // explicit: a weighted sum of samples, evaluated at one point. The sampler gets
        // the offset from that point.
        fd_scheme const explicit3 = central_scheme(1, 2);
        CHECK(explicit3.weights == std::vector<double>{-0.5, 0.0, 0.5});
        double const x0 = 0.4;
        double const at_x0 = apply_scheme<double>(
            explicit3, [&](double offset) { return std::sin(x0 + offset); }, 1.0e-5);
        CHECK(std::abs(at_x0 - std::cos(x0)) < 1.0e-9);

        // compact: 1/6 f'_-1 + 2/3 f'_0 + 1/6 f'_1 = (f_1 - f_-1) / (2h), of order four
        // from the same three samples
        fd_scheme const compact3 = compact_scheme(1);
        CHECK(compact3.is_compact());
        CHECK(compact3.order == 4);
        CHECK(std::abs(compact3.lhs_weights[0] - 1.0 / 6.0) < 1.0e-14);
        CHECK(std::abs(compact3.lhs_weights[1] - 2.0 / 3.0) < 1.0e-14);

        // it couples the derivatives of neighboring nodes, so it needs a grid:
        // fd_derivative() returns the derivative at every node
        auto max_error = [](int n, fd_kind kind) {
            std::vector<double> x, f;
            for (int i = 0; i <= n; ++i) {
                x.push_back(2.0 * i / n);
                f.push_back(std::sin(x.back()));
            }
            std::vector<double> const df = fd_derivative(x, f, 1, kind);
            double worst = 0.0;
            for (std::size_t i = 0; i < x.size(); ++i) {
                worst = std::max(worst, std::abs(df[i] - std::cos(x[i])));
            }
            return worst;
        };
        // twice the nodes: a quarter of the error at order 2, a sixteenth at order 4
        double const ratio_explicit =
            max_error(40, fd_kind::explicit_fd) / max_error(80, fd_kind::explicit_fd);
        double const ratio_compact =
            max_error(40, fd_kind::compact_fd) / max_error(80, fd_kind::compact_fd);
        fmt::println("    twice the nodes divides the error by {:.1f} (explicit), {:.1f} "
                     "(compact)",
                     ratio_explicit, ratio_compact);
        CHECK(std::abs(std::log2(ratio_explicit) - 2.0) < 0.1);
        CHECK(std::abs(std::log2(ratio_compact) - 4.0) < 0.2);

        // at a single point it is refused
        CHECK_THROWS_AS((void)apply_scheme<double>(
                            compact3, [](double) { return 0.0; }, 1.0e-3),
                        std::invalid_argument);
        CHECK_THROWS_AS((void)nabla([](vec3d const& r) { return r; }, e1_3d, compact3),
                        std::invalid_argument);
    }

    // In detail:
    //     "fd_scheme: the stretched nodes of the stencil figure"
    //     "fd_scheme: scheme_at uses the minimal centred footprint"
    TEST_CASE("derivative example: uniform and non-uniform grids")
    {
        // the weights for any node set: the derivative at 0 from the nodes given, in
        // units of h. order is what the stencil reaches.
        std::vector<double> const uniform{-2.0, -1.0, 0.0, 1.0, 2.0};
        std::vector<double> const stretched{-1.6, -0.7, 0.0, 0.5, 1.3};
        CHECK(make_scheme(0.0, 1, uniform, {0.0}).order == 4);
        CHECK(make_scheme(0.0, 1, stretched, {0.0}).order == 4); // f' keeps its order
        CHECK(make_scheme(0.0, 2, uniform, {0.0}).order == 4);
        CHECK(make_scheme(0.0, 2, stretched, {0.0}).order == 3); // f'' loses one

        // the same at a node of a grid given by its coordinates: ask, do not assume
        std::vector<double> const x{0.0, 0.1, 0.25, 0.45, 0.7, 1.0};
        CHECK(scheme_at(x, 2, 2, fd_kind::explicit_fd, 2).order == 1);
        CHECK(scheme_at(x, 2, 2, fd_kind::compact_fd).order == 3);

        // three nodes at -0.7h, 0, 0.5h: the generated weights are of order 2, the
        // secant (f_1 - f_-1) / (x_1 - x_-1), right on a uniform grid, of order 1
        double const x0 = 0.3;
        fd_scheme const sc = make_scheme(0.0, 1, {-0.7, 0.0, 0.5}, {0.0});
        auto error_generated = [&](double h) {
            double sum = 0.0;
            for (std::size_t k = 0; k < sc.nodes.size(); ++k) {
                sum += sc.weights[k] * std::exp(x0 + sc.nodes[k] * h);
            }
            return std::abs(sum / h - std::exp(x0));
        };
        auto error_secant = [&](double h) {
            double const f1 = std::exp(x0 + 0.5 * h), f_1 = std::exp(x0 - 0.7 * h);
            return std::abs((f1 - f_1) / (1.2 * h) - std::exp(x0));
        };
        double const order_generated =
            std::log2(error_generated(0.02) / error_generated(0.01));
        double const order_secant = std::log2(error_secant(0.02) / error_secant(0.01));
        fmt::println("    measured order on -0.7h, 0, 0.5h: {:.2f} (generated weights), "
                     "{:.2f} (secant)",
                     order_generated, order_secant);
        CHECK(std::abs(order_generated - 2.0) < 0.1);
        CHECK(std::abs(order_secant - 1.0) < 0.1);
    }

    // In detail:
    //     "fd_scheme: fd_step uses the leading truncation coefficient"
    //     "ega3d calculus: the default step and the size of the position, in numbers"
    TEST_CASE("derivative example: the step")
    {
        // h0 max(1, |r|), h0 the balance of truncation and rounding for the scheme
        double const e = std::numeric_limits<double>::epsilon();
        fd_scheme const first = central_scheme(1, 2), second = central_scheme(2, 2);
        CHECK(std::abs(fd_step(first, 0.5) / std::cbrt(3.0 * e) - 1.0) < 1.0e-9);
        CHECK(std::abs(fd_step(second, 0.5) / 3.2e-4 - 1.0) < 0.01);
        CHECK(std::abs(fd_step(first, 1.0e6) / 8.7 - 1.0) < 0.01); // grows with |r|

        // an operator called without a step takes it. sin(x) changes over a length of
        // about 1 wherever it is evaluated, so far from the origin that step is too large
        auto s = [](vec3d const& r) { return scalar3d(std::sin(r.x)); };
        auto error = [&](double x) {
            return std::abs(nabla_wdg(s, vec3d{x, 0.0, 0.0}).x - std::cos(x));
        };
        double const x3 = 1.0e6 + 0.37;
        fmt::println("    default step: error {:.1e} at x = 0.37, {:.1e} at 1000.37, "
                     "{:.2f} at 1e6 + 0.37",
                     error(0.37), error(1000.37), error(x3));
        CHECK(error(0.37) < 5.0e-11);
        CHECK(std::abs(error(1000.37) / 2.9e-6 - 1.0) < 0.02);
        CHECK(std::abs(error(x3) - 0.93) < 0.005);

        // the step can be given instead
        double const given = nabla_wdg(s, vec3d{x3, 0.0, 0.0}, 1.0e-3).x;
        CHECK(std::abs(given - std::cos(x3)) < 1.0e-6);
    }

    // In detail:
    //     "fd_step: a field that changes over a given length"
    //     "ega3d calculus: a field's length in the place of the step"
    TEST_CASE("derivative example: the length of a field")
    {
        // in the place of the step, the length over which the field changes
        auto s = [](vec3d const& r) { return scalar3d(std::sin(r.x)); };
        auto error = [&](double x) {
            vec3d const g = nabla_wdg(s, vec3d{x, 0.0, 0.0}, field_length(1.0));
            return std::abs(g.x - std::cos(x));
        };
        double const x3 = 1.0e6 + 0.37;
        fmt::println("    field_length(1): error {:.1e} at x = 1000.37, {:.1e} at 1e6 + "
                     "0.37",
                     error(1000.37), error(x3));
        CHECK(error(1000.37) < 1.0e-9);
        CHECK(error(x3) < 5.0e-7);

        // the step behind it: h0 L max(1, |r| / L)^(1/(p+d)), here a cube root
        fd_scheme const sc = central_scheme(1, 2);
        double const h0 = fd_step(sc, 0.0);
        CHECK(std::abs(fd_step(sc, x3, field_length(1.0)) / (h0 * std::cbrt(x3)) - 1.0) <
              1.0e-9);

        // a field that changes over a thousandth, near the origin
        auto fine = [](vec3d const& r) { return scalar3d(std::sin(1000.0 * r.x)); };
        vec3d const r0{0.37, 0.0, 0.0};
        double const want = 1000.0 * std::cos(370.0);
        double const plain = std::abs(nabla_wdg(fine, r0).x - want);
        double const with_length =
            std::abs(nabla_wdg(fine, r0, field_length(1.0e-3)).x - want);
        fmt::println("    sin(1000 x) at 0.37: error {:.1e} without, {:.1e} with "
                     "field_length(1e-3)",
                     plain, with_length);
        CHECK(with_length < plain / 100.0);
    }

    // In detail:
    //     "stencil_t: staggered stencil, x0 between the nodes"
    //     "stencil_t: mixed f / f'' data (Hermite) raises the order"
    //     "fd_scheme: staggered and Hermite schemes are reachable"
    //     "boundary conditions, explicit FD: Neumann built into the stencil"
    TEST_CASE("derivative example: where the derivative is taken")
    {
        // midway between the samples: no node at the point of the derivative
        fd_scheme const mid = staggered_scheme(1, 4);
        CHECK(mid.nodes == std::vector<double>{-1.5, -0.5, 0.5, 1.5});
        CHECK(std::abs(24.0 * mid.weights[0] - 1.0) < 1.0e-13); // (1, -27, 27, -1) / 24
        CHECK(std::abs(24.0 * mid.weights[2] - 27.0) < 1.0e-12);
        double const x0 = 0.3;
        double const d1 = apply_scheme<double>(
            mid, [&](double offset) { return std::sin(x0 + offset); }, 1.0e-3);
        CHECK(std::abs(d1 - std::cos(x0)) < 1.0e-11);

        // f'(x0) supplied beside the values at x0 and x0 + h:
        //
        //     f''(x0) = 2 (f_1 - f_0 - h f'_0) / h^2 + O(h)
        //
        // a supplied f' carries one power of 1/h less than the values
        fd_scheme const sided = make_scheme(0.0, 2, {0.0, 1.0}, {0.0}, {0.0});
        CHECK(sided.is_hermite());
        CHECK(sided.order == 1);
        auto error = [&](double h) {
            double const f_0 = std::sin(x0), f_1 = std::sin(x0 + h), df_0 = std::cos(x0);
            double const d2 =
                (sided.weights[0] * f_0 + sided.weights[1] * f_1) / (h * h) +
                sided.aux_weights[0] * df_0 / h;
            CHECK(std::abs(d2 - 2.0 * (f_1 - f_0 - h * df_0) / (h * h)) < 1.0e-9);
            return std::abs(d2 + std::sin(x0));
        };
        CHECK(std::abs(std::log2(error(2.0e-3) / error(1.0e-3)) - 1.0) < 0.01);
    }

    // In detail:
    //     "ega3d calculus: a known gradient gives the better laplacian"
    TEST_CASE("derivative example: a known gradient")
    {
        // a Gaussian and its gradient, both as functions
        auto phi = [](vec3d const& r) { return scalar3d(std::exp(-nrm_sq(r))); };
        auto grad_phi = [](vec3d const& r) {
            return vec3d(-2.0 * std::exp(-nrm_sq(r)) * r);
        };
        // nabla of the gradient is the laplacian, from first differences alone
        auto mean_errors = [&]<int Order>(std::integral_constant<int, Order>) {
            double by_second = 0.0, by_first = 0.0;
            for (int i = 0; i < 1000; ++i) {
                vec3d const r{-1.1 + 0.23 * (i % 10), -1.1 + 0.23 * (i / 10 % 10),
                              -1.1 + 0.23 * (i / 100)};
                double const want = (4.0 * nrm_sq(r) - 6.0) * std::exp(-nrm_sq(r));
                by_second +=
                    std::abs(double(gr0(laplacian<Order>(phi, r))) - want) / 1000.0;
                by_first +=
                    std::abs(double(nabla_contract<Order>(grad_phi, r)) - want) / 1000.0;
            }
            fmt::println(
                "    order {}: laplacian(phi) {:.1e} off, nabla(grad phi) {:.1e}, "
                "{:.0f} times less",
                Order, by_second, by_first, by_second / by_first);
            return by_second / by_first;
        };
        CHECK(mean_errors(std::integral_constant<int, 2>{}) > 200.0);
        CHECK(mean_errors(std::integral_constant<int, 4>{}) > 70.0);

        // the operators refuse a scheme with a supplied derivative and name that way
        fd_scheme hermite = make_scheme(0.0, 2, {-1.0, 0.0, 1.0}, {0.0}, {-1.0, 1.0});
        hermite.offset = true; // its nodes are multiples of the step
        CHECK_THROWS_AS((void)laplacian(phi, e1_3d, hermite), std::invalid_argument);
    }

    // In detail:
    //     "fd_scheme: the order test tells a derivative from a nearly right one"
    TEST_CASE("derivative example: the order test")
    {
        // is the derivative of sin equal to cos? Halve the step: the residual of a right
        // expression falls by 2^p, here 4; that of a nearly right one levels off
        fd_scheme const sc = central_scheme(1, 2);
        auto residual = [&](double h, double claimed) {
            double const got = apply_scheme<double>(
                sc, [](double offset) { return std::sin(1.0 + offset); }, h);
            return std::abs(got - claimed);
        };
        double const right = std::cos(1.0), nearly_right = std::cos(1.0) + 1.0e-7;
        for (double h : {6.25e-3, 1.5625e-3, 3.90625e-4}) {
            double const ratio_right = residual(h, right) / residual(h / 2.0, right);
            double const ratio_nearly =
                residual(h, nearly_right) / residual(h / 2.0, nearly_right);
            fmt::println("    h = {:.2e}: ratio {:.2f} against cos 1, {:.2f} against cos "
                         "1 + 1e-7",
                         h, ratio_right, ratio_nearly);
            CHECK(std::abs(ratio_right - 4.0) < 0.02);
            CHECK(ratio_nearly < 3.7);
        }

        // a fixed tolerance accepts both
        CHECK(residual(1.0e-3, right) < 1.0e-6);
        CHECK(residual(1.0e-3, nearly_right) < 1.0e-6);
    }

    // In detail:
    //     "make_quadrature: the classical rules, their exactness and their orders"
    //     "make_quadrature and stencil_t: points that determine no rule are refused"
    TEST_CASE("derivative example: integrals from the same generator")
    {
        // the rule of one cell from its nodes: the trapezoid rule, Simpson's, and the
        // corrected rule of Euler and Maclaurin, with f' supplied at both ends
        quadrature_rule const simpson = make_quadrature(0.0, 1.0, {0.0, 0.5, 1.0});
        CHECK(std::abs(simpson.weights[1] - 4.0 / 6.0) < 1.0e-14);

        double const h = 0.25; // four cells on [0, 1]
        quadrature_rule const trapezoid = make_quadrature(0.0, h, {0.0, h});
        quadrature_rule const corrected = make_quadrature(0.0, h, {0.0, h}, {0.0, h});
        CHECK(trapezoid.order == 2);
        CHECK(corrected.order == 4);

        // the integral of exp over [0, 1], cell by cell; exp is its own derivative
        double by_trapezoid = 0.0, by_corrected = 0.0;
        for (int cell = 0; cell < 4; ++cell) {
            auto f = [&](double x) { return std::exp(cell * h + x); };
            by_trapezoid += integrate(trapezoid, f);
            by_corrected += integrate(corrected, f, f);
        }
        double const exact = std::exp(1.0) - 1.0;
        fmt::println("    exp over [0, 1] on four cells: {:.1e} (trapezoid), {:.1e} "
                     "(corrected)",
                     by_trapezoid - exact, by_corrected - exact);
        CHECK(std::abs(std::abs(by_trapezoid - exact) / 8.9e-3 - 1.0) < 0.01);
        CHECK(std::abs(std::abs(by_corrected - exact) / 9.3e-6 - 1.0) < 0.01);
    }

    // In detail:
    //     "make_quadrature: the classical rules, their exactness and their orders"
    //     "ega2d calculus: polar example 5 - the integral theorem"
    TEST_CASE("derivative example: an integral along a curve")
    {
        // the integral of f over [a, b]: the interval cut into cells, Simpson's rule on
        // each. The result has the type f returns.
        auto integral = [](auto const& f, double a, double b, int cells) {
            double const h = (b - a) / cells;
            quadrature_rule const simpson = make_quadrature(0.0, h, {0.0, h / 2.0, h});
            decltype(f(a)) sum{};
            for (int cell = 0; cell < cells; ++cell) {
                double const start = a + cell * h;
                sum = sum + integrate(simpson, [&](double s) { return f(start + s); });
            }
            return sum;
        };

        // one turn of a helix and its velocity
        auto x = [](double t) { return vec3d{std::cos(t), std::sin(t), 0.2 * t}; };
        auto v = [](double t) { return vec3d{-std::sin(t), std::cos(t), 0.2}; };
        double const t0 = 0.0, t1 = 2.0 * pi;

        // a vector is integrated as a whole: the velocity gives the displacement
        CHECK(nrm(integral(v, t0, t1, 100) - (x(t1) - x(t0))) < 1.0e-12);

        // the gradient along the curve, d_t phi(x(t)) = v . nabla phi, gives the
        // difference of phi between the two ends, whatever the curve
        auto phi = [](vec3d const& r) { return scalar3d(std::exp(r.z) * r.x + r.y); };
        auto along = [&](double t) { return dot(v(t), nabla_wdg(phi, x(t))); };
        double const difference = double(phi(x(t1))) - double(phi(x(t0)));
        auto error = [&](int cells) {
            return std::abs(double(integral(along, t0, t1, cells)) - difference);
        };
        fmt::println("    the gradient along a helix: error {:.1e} with 20 cells, {:.1e} "
                     "with 40",
                     error(20), error(40));
        CHECK(error(20) < 1.0e-5);
        CHECK(std::abs(std::log2(error(20) / error(40)) - 4.0) < 0.1); // of order four
    }

    // In detail:
    //     "grid_field: layout, wrap-around, refusal and sampling"
    //     "grid_field: the boundary kinds per end ..."
    //     "ega3d calculus: the reflection of a field in a plane, and the image past ..."
    //     "ega3d: Maxwell's equations on a grid -- conducting walls are the periodic ..."
    TEST_CASE("derivative example: the boundary of an axis and the conducting wall")
    {
        using gb = grid_boundary;
        double const h = 0.25;

        // eight nodes: on a periodic axis (the default) they cover a period of 8 h and
        // any index wraps; on a bounded one they span 7 h and an index outside is refused
        grid_field<value_t, 1> per({8}, {h});
        grid_field<value_t, 1> bnd({8}, {h}, {}, {gb::bounded});
        CHECK(per.length(0) == 8.0 * h);
        CHECK(bnd.length(0) == 7.0 * h);
        auto f = [](value_t x) { return std::sin(pi * x); }; // its period is 2 = 8 h
        per.sample(f);
        bnd.sample(f);
        CHECK(per(-1) == per(7));
        CHECK_THROWS_AS((void)bnd(-1), std::invalid_argument);

        // the first derivative of order two at the last node: with a sample from across
        // the period, or one-sided
        double const across = (per(0) - per(6)) / (2.0 * h);
        double const one_sided = (bnd(5) - 4.0 * bnd(6) + 3.0 * bnd(7)) / (2.0 * h);
        CHECK(std::abs(grid_derivative(per, 0, 1, 2)(7) - across) < 1.0e-13);
        CHECK(std::abs(grid_derivative(bnd, 0, 1, 2)(7) - one_sided) < 1.0e-13);

        // the two ends of an axis can differ, but a period has no ends: a grid refuses
        // periodic at one end alone
        auto grid_with = [&](axis_boundary ends) {
            return grid_field<value_t, 1>({8}, {h}, {}, {ends});
        };
        CHECK_NOTHROW((void)grid_with({gb::dirichlet, gb::neumann}));
        CHECK_THROWS_AS((void)grid_with(axis_boundary(gb::periodic, gb::bounded)),
                        std::invalid_argument);

        // past a conducting wall with the unit normal a the field is its image, the
        // negative of its reflection: a blade that contains a keeps its sign
        auto image = [](vec3d const& a, mvec3d const& A) {
            return mvec3d(-(mvec3d(a) * gr_inv(A) * mvec3d(a)));
        };
        CHECK(image(e1_3d, mvec3d(e1_3d)) == mvec3d(e1_3d));    // the normal E
        CHECK(image(e1_3d, mvec3d(e2_3d)) == -mvec3d(e2_3d));   // the tangential E
        CHECK(image(e1_3d, mvec3d(e23_3d)) == -mvec3d(e23_3d)); // the normal b
        CHECK(image(e1_3d, mvec3d(e12_3d)) == mvec3d(e12_3d));  // the tangential b

        // so the derivatives between two walls, at x = 0 and x = 1, are those of a
        // periodic grid of twice the length that holds the field and its image
        auto E = [](vec3d const& r) { // no tangential part on the walls
            return vec3d{std::exp(r.x), r.x * (1.0 - r.x) * std::cos(pi * r.y), 0.0};
        };
        auto E_and_image = [&](vec3d const& r) {
            if (r.x <= 1.0) return E(r);
            return gr1(image(e1_3d, mvec3d(E(vec3d{2.0 - r.x, r.y, r.z}))));
        };
        grid_field<vec3d, 3> walled({9, 8, 5}, {0.125, h, h}, {},
                                    {gb::conducting, gb::periodic, gb::periodic});
        grid_field<vec3d, 3> doubled({16, 8, 5}, {0.125, h, h});
        walled.sample(E);
        doubled.sample(E_and_image);
        auto const curl_walled = nabla_wdg(walled, 4);
        auto const curl_doubled = nabla_wdg(doubled, 4);
        double gap = 0.0;
        for (int i = 0; i < 9; ++i) {
            for (int j = 0; j < 8; ++j) {
                gap = std::max(gap,
                               double(nrm(curl_walled(i, j, 0) - curl_doubled(i, j, 0))));
            }
        }
        fmt::println(
            "    the curl between two walls and on the doubled grid: {:.1e} apart", gap);
        CHECK(gap < 1.0e-13);
        CHECK(nrm(curl_walled(0, 1, 0)) > 0.1); // there is a curl to compare
    }

    // In detail:
    //     "staggered_field: each component at its blade's cell, and the way to the ..."
    //     "fd schemes: dispersion of the central and the staggered first derivative, ..."
    TEST_CASE("derivative example: two placements")
    {
        // on the staggered placement a vector component sits on the edge along its axis,
        // a bivector component on the face it spans: half a spacing past the node along
        // each axis of the blade. The coordinates, sampled as a field, show where.
        double const h = 0.25;
        staggered_field<vec3d, 3> E({8, 8, 8}, {h, h, h});
        E.sample([](vec3d const& r) { return vec3d{r.x, r.x, r.x}; });
        CHECK(E(2, 0, 0).x == 2.5 * h); // e1, on the edge along x
        CHECK(E(2, 0, 0).y == 2.0 * h); // e2, on the edge along y
        auto B = grid_like<bivec3d>(E); // the same grid and placement
        B.sample([](vec3d const& r) { return bivec3d{r.x, r.x, r.x}; });
        CHECK(B(2, 0, 0).x == 2.0 * h); // e23, on the face of y and z
        CHECK(B(2, 0, 0).z == 2.5 * h); // e12, on the face of x and y

        // the zigzag (-1)^i has the derivative zero on the nodes, at every order; on the
        // staggered placement the same call sees it
        grid_field<scalar2d, 2> nodes({8, 8}, {h, h});
        staggered_field<scalar2d, 2> staggered({8, 8}, {h, h});
        for (int i = 0; i < 8; ++i) {
            for (int j = 0; j < 8; ++j) {
                nodes(i, j) = staggered(i, j) = scalar2d(i % 2 == 0 ? 1.0 : -1.0);
            }
        }
        for (int order : {2, 4, 6}) {
            CHECK(nrm(nabla_wdg(nodes, order)(3, 0)) < 1.0e-13);
        }
        CHECK(std::abs(nabla_wdg(staggered)(3, 0).x - 2.0 / h) < 1.0e-13);

        // a wave with eight points per wavelength: its derivative where it is steepest,
        // relative to the exact k, is the phase speed relative to c
        double const k = pi / (4.0 * h);
        auto speed = [&](auto& field, double steepest, int order) {
            field.sample(
                [&](vec2d const& r) { return scalar2d(std::sin(k * (r.x - steepest))); });
            return nabla_wdg(field, order)(0, 0).x / k;
        };
        double const kh = pi / 4.0;
        CHECK(std::abs(speed(nodes, 0.0, 2) - std::sin(kh) / kh) < 1.0e-12);
        CHECK(std::abs(speed(staggered, h / 2.0, 2) - 2.0 * std::sin(kh / 2.0) / kh) <
              1.0e-12);
        for (int order : {2, 4}) {
            double const slow_nodes = 100.0 * (1.0 - speed(nodes, 0.0, order));
            double const slow_staggered =
                100.0 * (1.0 - speed(staggered, h / 2.0, order));
            fmt::println("    order {}: the wave is {:.1f} % slow on the nodes, {:.2f} % "
                         "staggered",
                         order, slow_nodes, slow_staggered);
            // the staggered derivative errs four to seven times less
            CHECK(slow_nodes / slow_staggered > 3.8);
            CHECK(slow_nodes / slow_staggered < 7.2);
        }
    }

    // In detail:
    //     "grid_derivative: exact on polynomials, its order on periodic and bounded ..."
    //     "ega3d calculus: the grid operators are the sum over the axes"
    //     "ega3d calculus: nabla on a grid field -- a vacuum plane wave"
    TEST_CASE("derivative example: derivatives on a grid")
    {
        using gb = grid_boundary;
        auto A = [](vec3d const& r) {
            return vec3d{std::sin(r.y), r.x * r.z, std::exp(-r.x) * r.y};
        };
        auto curl_A = [](vec3d const& r) {
            return bivec3d{std::exp(-r.x) - r.x, std::exp(-r.x) * r.y,
                           r.z - std::cos(r.y)};
        };

        // the field at the nodes of the unit cube, n cells along each axis
        auto sampled = [&](std::size_t n) {
            value_t const h = 1.0 / value_t(n);
            grid_field<vec3d, 3> g({n + 1, n + 1, n + 1}, {h, h, h}, {},
                                   {gb::bounded, gb::bounded, gb::bounded});
            g.sample(A);
            return g;
        };

        // nabla is the sum of e_i times the derivative along axis i, at every node
        grid_field<vec3d, 3> const g = sampled(16);
        grid_field<mvec3d, 3> const N = nabla(g, 4);
        mvec3d sum{};
        vec3d const e[3] = {e1_3d, e2_3d, e3_3d};
        for (int i = 0; i < 3; ++i) {
            sum +=
                mvec3d(e[i]) * mvec3d(grid_derivative(g, std::size_t(i), 1, 4)(5, 0, 9));
        }
        CHECK(nrm(N(5, 0, 9) - sum) < 1.0e-12);

        // its parts alone, each in the type of its grade
        grid_field<scalar3d, 3> const divergence = nabla_contract(g, 4);
        grid_field<bivec3d, 3> const curl = nabla_wdg(g, 4);
        CHECK(std::abs(double(divergence(5, 0, 9) - gr0(N(5, 0, 9)))) < 1.0e-12);
        CHECK(nrm(curl(5, 0, 9) - gr2(N(5, 0, 9))) < 1.0e-12);

        // the largest error over all nodes, those at the ends of the axes included
        auto error = [&](std::size_t n, int order) {
            auto const c = nabla_wdg(sampled(n), order);
            double worst = 0.0;
            for (std::size_t lin = 0; lin < c.size(); ++lin) {
                vec3d const r = c.point(c.index_of(lin));
                worst = std::max(worst, double(nrm(c.values()[lin] - curl_A(r))));
            }
            return worst;
        };
        for (int order : {2, 4}) {
            double const measured = std::log2(error(16, order) / error(32, order));
            fmt::println(
                "    order {}: measured {:.2f}, the largest error {:.1e} with 32 "
                "cells",
                order, measured, error(32, order));
            CHECK(std::abs(measured - order) < 0.2);
        }

        // staggered: the curl of the edge field lands on the faces, where the bivector
        // components sit, and the divergence of a curl vanishes to rounding
        staggered_field<vec3d, 3> s({8, 8, 8}, {0.125, 0.125, 0.125}, {},
                                    {gb::bounded, gb::bounded, gb::bounded});
        s.sample(A);
        staggered_field<bivec3d, 3> const s_curl = nabla_wdg(s, 2);
        double const e12_there = curl_A(s.point({3, 4, 5}, 3u)).z; // 3u: along x and y
        CHECK(std::abs(s_curl(3, 4, 5).z - e12_there) < 1.0e-3);
        for (auto const& cell : nabla_wdg(s_curl, 2).values()) {
            CHECK(std::abs(double(cell)) < 1.0e-12);
        }
    }

    // In detail:
    //     "ega3d calculus: the discrete Gauss law ..."
    TEST_CASE("derivative example: integrals and the discrete Gauss law")
    {
        using gb = grid_boundary;
        std::array<axis_boundary, 3> const open{gb::bounded, gb::bounded, gb::bounded};
        value_t const h = 1.0 / 32.0; // the unit cube with 33 nodes along each axis

        // staggered: the divergence of order two, summed over the nodes' cells, is the
        // flux through the surface around them, for any field -- here random numbers
        staggered_field<vec3d, 3> any({12, 12, 12}, {0.1, 0.12, 0.09}, {}, open);
        std::mt19937 generator{1u};
        auto draw = [&] { return value_t(generator()) / 4294967296.0 - 0.5; };
        any.sample([&](vec3d const&) { return vec3d{draw(), draw(), draw()}; });
        double const flux = double(grid_flux(any, {1, 2, 3}, {9, 9, 10}));
        auto summed = [&](int order) {
            return double(
                grid_integral(nabla_contract(any, order), {1, 2, 3}, {9, 9, 10}));
        };
        fmt::println("    random numbers: flux {:.4f}, the summed divergence {:.1e} off",
                     flux, std::abs(flux - summed(2)));
        CHECK(std::abs(flux) > 1.0e-2);
        CHECK(std::abs(flux - summed(2)) < 1.0e-14);
        CHECK(std::abs(flux - summed(4)) > 1.0e-3); // of order two only

        // the field of a point charge q at c, with q / eps0 = 1: the flux through a
        // surface around it is 1, through one beside it 0
        auto coulomb = [](vec3d const& c) {
            return [c](vec3d const& r) {
                vec3d const d = r - c;
                return vec3d(d / (4.0 * pi * std::pow(nrm(d), 3)));
            };
        };
        vec3d const inside{0.5137, 0.4729, 0.5311}, outside{1.4, 0.5, 0.45};
        auto fluxes = [&](vec3d const& c) {
            grid_field<vec3d, 3> at_nodes({33, 33, 33}, {h, h, h}, {}, open);
            staggered_field<vec3d, 3> on_edges({33, 33, 33}, {h, h, h}, {}, open);
            at_nodes.sample(coulomb(c));
            on_edges.sample(coulomb(c));
            return std::array{double(grid_flux(at_nodes, {0, 0, 0}, {32, 32, 32}, 4)),
                              double(grid_flux(on_edges, {1, 1, 1}, {31, 31, 31})),
                              double(grid_integral(nabla_contract(on_edges, 2), {1, 1, 1},
                                                   {31, 31, 31}))};
        };
        auto const around = fluxes(inside), beside = fluxes(outside);
        fmt::println("    a point charge: 1 {:+.1e} on the nodes, 1 {:+.1e} staggered",
                     around[0] - 1.0, around[1] - 1.0);
        CHECK(std::abs(around[0] - 1.0) < 1.0e-6);
        CHECK(std::abs(around[1] - 1.0) < 5.0e-4);
        CHECK(std::abs(beside[0]) < 1.0e-6);
        CHECK(std::abs(beside[1]) < 5.0e-4);
        // Gauss's law on the grid: the charge the divergence finds is the flux
        CHECK(std::abs(around[2] - around[1]) < 1.0e-12);
        CHECK(std::abs(beside[2] - beside[1]) < 1.0e-12);
    }

    // In detail:
    //     "ega3d: the fundamental theorem of calculus on a box ..."
    //     "ega3d calculus: the discrete Gauss law ..."
    TEST_CASE("derivative example: an integral over a box")
    {
        auto E = [](vec3d const& r) {
            return vec3d{r.x * std::exp(r.y), r.y * r.z * r.z, std::sin(r.x)};
        };
        // nabla E = (exp(y) + z^2) - 2yz e23 - cos(x) e31 - x exp(y) e12, integrated over
        // the unit cube by hand
        double const c = std::exp(1.0) - 1.0; // the integral of exp over [0, 1]
        mvec3d const exact = mvec3d(scalar3d(c + 1.0 / 3.0)) +
                             mvec3d(bivec3d{-0.5, -std::sin(1.0), -c / 2.0});

        // the errors of both sides of the integral theorem, with n cells along each axis
        auto errors = [&](std::ptrdiff_t n) {
            using gb = grid_boundary;
            std::size_t const nodes = std::size_t(n) + 1;
            value_t const h = 1.0 / value_t(n);
            grid_field<vec3d, 3> g({nodes, nodes, nodes}, {h, h, h}, {},
                                   {gb::bounded, gb::bounded, gb::bounded});
            g.sample(E); // the field at the nodes

            // the derivative at every node, integrated over the nodes 0 to n
            int const order = 4;
            mvec3d const inside =
                grid_integral(nabla(g, order), {0, 0, 0}, {n, n, n}, order);
            // the integral of n E over the six faces, n the outward normal: the same. Its
            // scalar is the outflow, its bivector the integral of the curl
            mvec3d const surface = grid_surface_integral(g, {0, 0, 0}, {n, n, n}, order);
            return std::array{double(nrm(inside - exact)), double(nrm(surface - exact))};
        };
        auto const coarse = errors(32), fine = errors(64);
        fmt::println("    over the unit cube: error {:.1e} inside, {:.1e} on the surface "
                     "with 32 cells an axis, {:.1e} and {:.1e} with 64",
                     coarse[0], coarse[1], fine[0], fine[1]);
        for (std::size_t side : {0u, 1u}) {
            CHECK(fine[side] < 1.0e-8);
            CHECK(std::abs(std::log2(coarse[side] / fine[side]) - 4.0) < 0.3);
        }
    }

    // In detail:
    //     "grid_poisson_solve: a closed form -- the potential of a square with one ..."
    //     "set_dirichlet_values: the walls' nodes from the data, the lower axis at a ..."
    //     "grid_derivative: a neumann end -- the first derivative is the datum, the ..."
    TEST_CASE("derivative example: boundary conditions on a grid")
    {
        using gb = grid_boundary;
        // a square plate without a source, held at sin(pi y) on the wall x = 0 and at
        // zero on y = 0 and y = 1, insulated at x = 1; its solution in closed form
        auto exact = [](vec2d const& r) {
            return std::cosh(pi * (1.0 - r.x)) / std::cosh(pi) * std::sin(pi * r.y);
        };
        grid_boundary_data<scalar2d, 2> bc; // an end without a function: zero
        bc.set(0, grid_side::lo,
               [](vec2d const& r) { return scalar2d(std::sin(pi * r.y)); });

        auto plate = [&](std::size_t n, int order) {
            value_t const h = 1.0 / value_t(n - 1);
            // the source, zero, on a grid whose ends carry the kinds of the conditions
            grid_field<scalar2d, 2> rho(
                {n, n}, {h, h}, {},
                {axis_boundary{gb::dirichlet, gb::neumann}, gb::dirichlet});
            return grid_poisson_solve(rho, bc, {.order = order});
        };
        auto error = [&](std::size_t n, int order) {
            auto const u = plate(n, order);
            double worst = 0.0;
            for (std::size_t lin = 0; lin < u.size(); ++lin) {
                double const want = exact(u.point(u.index_of(lin)));
                worst = std::max(worst, std::abs(double(u.values()[lin]) - want));
            }
            return worst;
        };
        for (int order : {2, 4, 6}) {
            double const measured = std::log2(error(33, order) / error(65, order));
            fmt::println(
                "    order {}: measured {:.2f}, the largest error {:.1e} on 65^2 "
                "nodes",
                order, measured, error(65, order));
            CHECK(std::abs(measured - order) < 0.3);
        }

        // the operators read the Dirichlet values at the wall nodes and take the Neumann
        // data as an argument: here d_n u = 0, so no flow through the insulated wall
        auto const u = plate(17, 2);
        CHECK(std::abs(double(u(0, 8)) - 1.0) < 1.0e-14); // sin(pi / 2)
        auto const flow = nabla_wdg(u, bc);
        CHECK(flow(16, 8).x == 0.0);
        // the gradient has no prescribed derivative there: its end is a bounded one
        CHECK(flow.boundary(0) == axis_boundary(gb::dirichlet, gb::bounded));
        // the equation holds at every node that is not on a Dirichlet wall
        CHECK(std::abs(double(laplacian(u, bc)(16, 8))) < 1.0e-9);

        // the Dirichlet values written into a field that did not come from the solver
        auto w = grid_like<scalar2d>(u);
        set_dirichlet_values(w, bc);
        CHECK(w(0, 8) == u(0, 8));
    }

    // In detail:
    //     "grid_derivative: a neumann end -- the first derivative is the datum, the ..."
    //     "the image at a wall -- two orders for every derivative known there"
    //     "grid_poisson_solver: the operator is symmetric in the weighted inner ..."
    TEST_CASE("derivative example: the rows at a wall")
    {
        using gb = grid_boundary;
        // u = cos(x) between a Neumann wall at x = 0.3 and a Dirichlet wall
        auto second_at_wall = [](std::size_t n) {
            value_t const h = 1.0 / value_t(n - 1);
            grid_field<value_t, 1> u({n}, {h}, {0.3},
                                     {axis_boundary{gb::neumann, gb::dirichlet}});
            u.sample([](value_t x) { return std::cos(x); });
            value_t const q = std::sin(0.3); // d_n u = -d_x u at the lower end
            grid_boundary_data<value_t, 1> bc;
            bc.set(0, grid_side::lo, [q](value_t) { return q; });

            // the ghost node u_-1 = u_1 + 2 h q in the centered second difference
            double const row = 2.0 * (u(1) - u(0)) / (h * h) + 2.0 * q / h;
            double const got = grid_derivative(u, 0, 2, 2, bc)(0);
            CHECK(std::abs(got - row) < 1.0e-9);
            return std::abs(got + std::cos(0.3));
        };
        // of order one at the wall; the solution is of order two all the same
        CHECK(std::abs(std::log2(second_at_wall(65) / second_at_wall(129)) - 1.0) < 0.05);

        // the operator is symmetric in the inner product that weights a node on a Neumann
        // wall by 1/2, and only in it
        std::size_t const n = 9;
        grid_field<value_t, 1> x({n}, {0.125}, {},
                                 {axis_boundary{gb::neumann, gb::dirichlet}});
        auto y = grid_like<value_t>(x);
        for (int i = 0; i < 8; ++i) { // the Dirichlet node is not an unknown
            x(i) = std::sin(1.0 + 2.0 * i);
            y(i) = std::cos(3.0 * i);
        }
        grid_poisson_solver<value_t, 1> const solver(x);
        auto Ax = grid_like<value_t>(x), Ay = grid_like<value_t>(x);
        solver.apply(x, Ax);
        solver.apply(y, Ay);
        double const weighted = solver.inner(y, Ax) - solver.inner(x, Ay);
        double plain = 0.0;
        for (int i = 0; i < 8; ++i) {
            plain += y(i) * Ax(i) - x(i) * Ay(i);
        }
        fmt::println("    <y, A x> - <x, A y>: {:.1e} weighted, {:.1e} without weights",
                     weighted, plain);
        CHECK(std::abs(weighted) < 1.0e-11);
        CHECK(std::abs(plain) > 1.0);
    }

    // In detail:
    //     "grid_poisson_solve: a singular problem -- neumann or periodic on every ..."
    //     "grid_poisson_solve: refusals, and a run that does not converge"
    //     "grid_poisson_solve: one problem at three orders, in numbers"
    TEST_CASE("derivative example: the solver")
    {
        using gb = grid_boundary;
        // the singular case: Neumann walls all around. The source 3/2 x^2 on the unit
        // square has the total 1/2, so the outward derivatives have to add up to 1/2.
        auto removed = [](std::size_t n, double q) {
            value_t const h = 1.0 / value_t(n - 1);
            grid_field<value_t, 2> rho({n, n}, {h, h}, {}, {gb::neumann, gb::neumann});
            rho.sample([](vec2d const& r) { return r.x * r.x * 1.5; });
            grid_boundary_data<value_t, 2> bc;
            bc.set(0, grid_side::hi, [q](vec2d const&) { return q; });
            grid_solve_report report;
            (void)grid_poisson_solve(rho, bc, {}, &report);
            return std::abs(report.incompatibility);
        };
        fmt::println(
            "    incompatibility on 17^2 and 33^2 nodes: {:.1e}, {:.1e} for data "
            "that fit, {:.2f}, {:.2f} for data that do not",
            removed(17, 0.5), removed(33, 0.5), removed(17, 0.8), removed(33, 0.8));
        // it falls at the order of the scheme where the data satisfy the condition, and
        // stays where they contradict it
        CHECK(std::abs(std::log2(removed(17, 0.5) / removed(33, 0.5)) - 2.0) < 0.1);
        CHECK(removed(33, 0.8) > 0.2);

        // corners that contradict the equation: laplacian(u) = -1 with u = 0 on the sides
        // of a square. The largest error beside a corner falls at order two at any order
        // of the scheme, that at the center at order four.
        auto solve = [](std::size_t n) {
            value_t const h = 1.0 / value_t(n - 1);
            grid_field<value_t, 2> rho({n, n}, {h, h}, {},
                                       {gb::dirichlet, gb::dirichlet});
            rho.sample([](vec2d const&) { return -1.0; });
            return grid_poisson_solve(rho, {}, {.order = 6});
        };
        auto const reference = solve(257);
        auto center_and_largest = [&](std::ptrdiff_t cells) {
            auto const u = solve(std::size_t(cells) + 1);
            std::ptrdiff_t const step = 256 / cells;
            auto off = [&](std::ptrdiff_t i, std::ptrdiff_t j) {
                return std::abs(u(i, j) - reference(i * step, j * step));
            };
            double largest = 0.0;
            for (std::ptrdiff_t i = 0; i <= cells; ++i) {
                for (std::ptrdiff_t j = 0; j <= cells; ++j) {
                    largest = std::max(largest, off(i, j));
                }
            }
            return std::array{off(cells / 2, cells / 2), largest};
        };
        auto const coarse = center_and_largest(16), fine = center_and_largest(32);
        double const at_center = std::log2(coarse[0] / fine[0]);
        double const at_corner = std::log2(coarse[1] / fine[1]);
        fmt::println("    order 6 on a square with u = 0: measured {:.2f} at the center, "
                     "{:.2f} beside the corners",
                     at_center, at_corner);
        CHECK(std::abs(at_center - 4.0) < 0.3);
        CHECK(std::abs(at_corner - 2.0) < 0.3);
    }

    // In detail:
    //     "grid_poisson_solver: set up once, solved many times -- implicit diffusion ..."
    //     "grid_poisson_solver: implicit steps above order 2 -- the grid has to ..."
    TEST_CASE("derivative example: setup and solution")
    {
        using gb = grid_boundary;
        // the diffusion d_t u = lambda laplacian(u) between walls at u = 0 by implicit
        // Euler steps: laplacian(u) - kappa u = -kappa u_old, kappa = 1 / (lambda dt)
        std::size_t const n = 33;
        value_t const h = 1.0 / value_t(n - 1), lambda = 0.1, dt = 0.05;
        value_t const kappa = 1.0 / (lambda * dt);
        grid_field<value_t, 2> u({n, n}, {h, h}, {}, {gb::dirichlet, gb::dirichlet});
        u.sample([](vec2d const& r) { return std::sin(pi * r.x) * std::sin(pi * r.y); });

        // the setup is made once and serves every step
        grid_poisson_solver<value_t, 2> const solver(u, {.order = 4, .kappa = kappa});
        for (int step = 0; step < 20; ++step) {
            u = solver.solve(grid_map(u, [&](value_t v) { return -kappa * v; }));
        }
        // an implicit step divides this mode by 1 + 2 pi^2 lambda dt
        double const want = std::pow(1.0 + 2.0 * pi * pi * lambda * dt, -20.0);
        fmt::println("    after 20 steps {:.6f} in the middle, {:.6f} by the formula",
                     u(16, 16), want);
        CHECK(std::abs(u(16, 16) / want - 1.0) < 1.0e-5);
    }

    // In detail:
    //     "ega3d: Poisson's equation on a grid -- a charge between grounded and ..."
    TEST_CASE("derivative example: a charge between walls")
    {
        using gb = grid_boundary;
        std::size_t const n = 33;
        value_t const h = 1.0 / value_t(n - 1);
        // the unit cube, eps0 = 1: the walls in x and y grounded, those in z insulating
        grid_field<scalar3d, 3> rho({n, n, n}, {h, h, h}, {},
                                    {gb::dirichlet, gb::dirichlet, gb::neumann});
        rho.sample([](vec3d const& r) { // a Gaussian of total charge 1
            value_t const s = 0.1, d2 = nrm_sq(r - vec3d{0.5, 0.5, 0.5});
            value_t const c = std::pow(2.0 * pi * s * s, -1.5);
            return scalar3d(c * std::exp(-d2 / (2.0 * s * s)));
        });

        // the potential, laplacian(phi) = -rho, and the field E = -nabla phi
        grid_solve_report report;
        auto const phi = grid_poisson_solve(grid_map(rho, [](scalar3d q) { return -q; }),
                                            {}, {}, &report);
        auto const E = grid_map(nabla_wdg(phi), [](vec3d const& g) { return -g; });

        // Gauss's law: the flux through a box around the charge is the charge in it
        double const flux = double(grid_flux(E, {8, 8, 8}, {24, 24, 24}));
        double const charge = double(grid_integral(rho, {8, 8, 8}, {24, 24, 24}));
        fmt::println("    {} iterations: flux {:.12f}, charge {:.12f}", report.iterations,
                     flux, charge);
        CHECK(std::abs(flux - charge) < 1.0e-12);
        CHECK(E(16, 16, 0).z == 0.0); // no field line crosses the insulating wall
        CHECK(double(phi(0, 16, 16)) == 0.0);
    }

    // In detail:
    //     "ega3d: Poisson's equation on a grid -- a charge between grounded and ..."
    TEST_CASE("derivative example: an open domain")
    {
        using gb = grid_boundary;
        // the same charge without walls: its potential in closed form
        value_t const s = 0.1;
        auto free_space = [s](vec3d const& r) {
            value_t const d = nrm(r);
            if (d < 1.0e-12) return scalar3d(2.0 / (std::sqrt(2.0 * pi) * s * 4.0 * pi));
            return scalar3d(std::erf(d / (s * std::sqrt(2.0))) / (4.0 * pi * d));
        };
        // in a cube of the half width l, the values on its walls given or zero: the
        // relative errors of the potential at the charge and of the field beside it
        auto errors = [&](double l, std::size_t n, bool given) {
            value_t const h = 2.0 * l / value_t(n - 1);
            grid_field<scalar3d, 3> rhs({n, n, n}, {h, h, h}, {-l, -l, -l},
                                        {gb::dirichlet, gb::dirichlet, gb::dirichlet});
            rhs.sample([s](vec3d const& r) {
                value_t const c = std::pow(2.0 * pi * s * s, -1.5);
                return scalar3d(-c * std::exp(-nrm_sq(r) / (2.0 * s * s)));
            });
            grid_boundary_data<scalar3d, 3> bc;
            for (std::size_t axis = 0; given && axis < 3; ++axis) {
                bc.set(axis, grid_side::lo, free_space);
                bc.set(axis, grid_side::hi, free_space);
            }
            auto const phi = grid_poisson_solve(rhs, bc, {.order = 4});
            std::ptrdiff_t const m = std::ptrdiff_t(n - 1) / 2; // the center
            auto off = [](auto const& got, auto const& want) {
                return double(nrm(got - want) / nrm(want));
            };
            vec3d const beside{6.0 * h, 0.0, 0.0};
            return std::array{
                off(phi(m, m, m), free_space(vec3d{})),
                off(nabla_wdg(phi, 4)(m + 6, m, m), nabla_wdg<4>(free_space, beside))};
        };
        auto const given = errors(0.5, 33, true), grounded = errors(0.5, 33, false),
                   wider = errors(1.0, 65, false);
        fmt::println("    free-space values on the walls: the potential {:.1e} off, the "
                     "field {:.1e}",
                     given[0], given[1]);
        fmt::println("    grounded walls: the potential {:.3f} off, the field {:.4f}; at "
                     "twice the distance {:.3f} and {:.4f}",
                     grounded[0], grounded[1], wider[0], wider[1]);
        CHECK(given[0] < 1.0e-3);
        CHECK(given[1] < 1.0e-3);
        // grounded walls: off by about the potential 1 / (4 pi l) at their distance l,
        // nearly the same around the charge, so the field is far better
        double const at_walls = 1.0 / (4.0 * pi * 0.5) / double(free_space(vec3d{}));
        CHECK(std::abs(grounded[0] / at_walls - 1.0) < 0.2);
        CHECK(std::abs(grounded[0] / wider[0] - 2.0) < 0.1);
        CHECK(grounded[1] < grounded[0] / 10.0);
    }
}
