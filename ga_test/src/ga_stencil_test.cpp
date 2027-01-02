// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// Tests for the finite-difference stencil generator (ga/detail/ga_stencil.hpp) and
// the algebra-independent scheme layer built on it (ga/ga_usr_fd.hpp).
//
// Every case pins a stencil with a KNOWN closed form (weights, order, and leading
// truncation coefficient), so a regression in the Taylor-matching system or the
// leading-term detection shows up as a hard numeric mismatch. Further cases apply a
// stencil to an analytic function and check the measured convergence rate against the
// reported order.

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

#include "fmt/format.h"
#include "fmt/ranges.h" // printing the node sets

#include <algorithm>   // std::max, std::sort
#include <array>       // std::array
#include <cmath>       // std::sin, std::cos, std::abs, std::log2, std::cbrt
#include <cstdint>     // std::uint64_t
#include <limits>      // std::numeric_limits
#include <random>      // std::mt19937 (the seeded bvls sweep)
#include <stdexcept>   // std::invalid_argument
#include <tuple>       // std::tuple
#include <type_traits> // std::remove_cvref_t
#include <utility>     // std::pair
#include <vector>      // std::vector

#include "ga/detail/ga_solver.hpp"
#include "ga/detail/ga_stencil.hpp"
#include "ga/ga_usr_fd.hpp"
#include "ga/ga_usr_grid.hpp"
#include "ga/ga_usr_poisson.hpp"
#include "ga/ga_usr_utilities.hpp" // pi

#include "ga_grid_vtk_test.hpp"                 // the files of grid fields
#include "ga_qp_crawl_instances.hpp"            // the two instances of the crawl gate
#include "ga_qp_degenerate_cycle_instances.hpp" // the two of the cycle gate
#include "ga_qp_fixed_rows_instance.hpp"        // the one of the fixed-rows gate
#include "ga_qp_pinned_stop_instance.hpp"       // the one of the certified-stop gate
#include "ga_qp_zero_residual_instances.hpp"    // the two of the zero-residual gate

using namespace hd::ga;
using hd::ga::fact;
using hd::ga::stencil_lhs;
using hd::ga::stencil_t;


// A minimal stand-in for a multivector unknown: tridiag_solve() requires only T + T
// and double * T of the type it solves for, and this has exactly those two.
struct pair2_t {
    double u{0.0};
    double v{0.0};
};

inline pair2_t operator+(pair2_t const& a, pair2_t const& b)
{
    return {a.u + b.u, a.v + b.v};
}

inline pair2_t operator*(double s, pair2_t const& a) { return {s * a.u, s * a.v}; }

TEST_SUITE("fd stencil generator")
{

    TEST_CASE("fact")
    {
        CHECK(fact(0) == doctest::Approx(1.0));
        CHECK(fact(1) == doctest::Approx(1.0));
        CHECK(fact(5) == doctest::Approx(120.0));
        CHECK(fact(10) == doctest::Approx(3628800.0));

        // the table is a compile-time constant, so it is usable in constant
        // expressions -- and is immutable, so concurrent callers cannot race on it
        static_assert(fact(0) == 1.0);
        static_assert(fact(20) == 2432902008176640000.0); // last exact one in double
        static_assert(fact(171) == std::numeric_limits<double>::infinity());

        // accuracy is that of the iterated product all the way out, NOT of an
        // exp(log_gamma()) approximation, which loses five digits by n = 100
        double const exact100 = 9.33262154439441526817e157;
        CHECK(std::abs(fact(100) - exact100) / exact100 < 1.0e-15);

        // 170! is the last one a double can hold; past it the honest answer is inf
        CHECK(fact(170) < std::numeric_limits<double>::infinity());
        CHECK(fact(171) == std::numeric_limits<double>::infinity());

        // a negative argument is rejected rather than wrapped into a huge loop
        CHECK_THROWS_AS(fact(-1), std::invalid_argument);
    }

    TEST_CASE("central 3-point first derivative (explicit, order 2)")
    {
        // f'(x0) ~ ( f(x0+h) - f(x0-h) ) / (2h);  leading error  h^2/6 * f'''
        double const x0 = 0.0;
        double const h = 1.0;
        stencil_t const s(x0, stencil_lhs::f1, {x0 - h, x0, x0 + h}, {x0}, {});

        REQUIRE(s.wf0.size() == 3);
        CHECK(s.wf0[0] == doctest::Approx(-1.0 / (2.0 * h)).epsilon(1e-12));
        CHECK(s.wf0[1] == doctest::Approx(0.0).epsilon(1e-12));
        CHECK(s.wf0[2] == doctest::Approx(1.0 / (2.0 * h)).epsilon(1e-12));

        REQUIRE(s.wf1.size() == 1);
        CHECK(s.wf1[0] == doctest::Approx(1.0).epsilon(1e-12)); // normalized lhs

        CHECK(s.order == 2);
        CHECK(s.trunc_err == doctest::Approx(h * h / 6.0).epsilon(1e-12));
    }

    TEST_CASE("central 3-point second derivative (explicit, order 2)")
    {
        // f''(x0) ~ ( f(x0-h) - 2 f(x0) + f(x0+h) ) / h^2;  leading error  h^2/12 * f''''
        double const x0 = 0.0;
        double const h = 1.0;
        stencil_t const s(x0, stencil_lhs::f2, {x0 - h, x0, x0 + h}, {}, {x0});

        REQUIRE(s.wf0.size() == 3);
        CHECK(s.wf0[0] == doctest::Approx(1.0 / (h * h)).epsilon(1e-12));
        CHECK(s.wf0[1] == doctest::Approx(-2.0 / (h * h)).epsilon(1e-12));
        CHECK(s.wf0[2] == doctest::Approx(1.0 / (h * h)).epsilon(1e-12));

        REQUIRE(s.wf2.size() == 1);
        CHECK(s.wf2[0] == doctest::Approx(1.0).epsilon(1e-12)); // normalized lhs

        CHECK(s.order == 2);
        CHECK(s.trunc_err == doctest::Approx(h * h / 12.0).epsilon(1e-12));
    }

    TEST_CASE("one-sided 2-point first derivative (explicit, order 1)")
    {
        // f'(x0) ~ ( f(x0+h) - f(x0) ) / h;  leading error  h/2 * f''
        //
        // Pins the leading-term detection: the first non-vanishing residual order is
        // the one that counts (an overwriting scan would report order 2 here).
        double const x0 = 0.0;
        double const h = 1.0;
        stencil_t const s(x0, stencil_lhs::f1, {x0, x0 + h}, {x0}, {});

        REQUIRE(s.wf0.size() == 2);
        CHECK(s.wf0[0] == doctest::Approx(-1.0 / h).epsilon(1e-12));
        CHECK(s.wf0[1] == doctest::Approx(1.0 / h).epsilon(1e-12));

        CHECK(s.order == 1);
        CHECK(s.trunc_err == doctest::Approx(h / 2.0).epsilon(1e-12));
    }

    TEST_CASE("compact 3-point first derivative (implicit Pade scheme, order 4)")
    {
        // (1/6) f'(x0-h) + (2/3) f'(x0) + (1/6) f'(x0+h)
        //     ~ ( f(x0+h) - f(x0-h) ) / (2h)
        //
        // The classic 4th-order compact scheme in the lhs-sum-normalized form.
        // Exercises the lhs (sfact) path of the residual computation.
        double const x0 = 0.0;
        double const h = 1.0;
        stencil_t const s(x0, stencil_lhs::f1, {x0 - h, x0 + h}, {x0 - h, x0, x0 + h},
                          {});

        REQUIRE(s.wf0.size() == 2);
        CHECK(s.wf0[0] == doctest::Approx(-1.0 / (2.0 * h)).epsilon(1e-12));
        CHECK(s.wf0[1] == doctest::Approx(1.0 / (2.0 * h)).epsilon(1e-12));

        REQUIRE(s.wf1.size() == 3);
        CHECK(s.wf1[0] == doctest::Approx(1.0 / 6.0).epsilon(1e-12));
        CHECK(s.wf1[1] == doctest::Approx(2.0 / 3.0).epsilon(1e-12));
        CHECK(s.wf1[2] == doctest::Approx(1.0 / 6.0).epsilon(1e-12));
        CHECK(s.wf1[0] + s.wf1[1] + s.wf1[2] == doctest::Approx(1.0).epsilon(1e-12));

        CHECK(s.order == 4);
        CHECK(s.trunc_err == doctest::Approx(-std::pow(h, 4) / 180.0).epsilon(1e-12));
    }

    TEST_CASE("measured convergence rate matches the reported order")
    {
        // apply the one-sided 3-point stencil for f' to f = sin at x0 and measure the
        // convergence rate from two step sizes; it must match the reported order
        double const x0 = 0.3;

        auto fd_error = [&](double h) {
            stencil_t const s(x0, stencil_lhs::f1, {x0, x0 + h, x0 + 2.0 * h}, {x0}, {});
            double fd = 0.0;
            for (size_t j = 0; j < s.xf0.size(); ++j) {
                fd += s.wf0[j] * std::sin(s.xf0[j]);
            }
            return std::abs(fd - std::cos(x0));
        };

        // reported order (the residual test is relative, so any h reports it)
        stencil_t const s(x0, stencil_lhs::f1, {x0, x0 + 1.0, x0 + 2.0}, {x0}, {});
        CHECK(s.order == 2);

        double const e1 = fd_error(1.0e-3);
        double const e2 = fd_error(0.5e-3);
        double const rate = std::log2(e1 / e2);
        CHECK(rate == doctest::Approx(2.0).epsilon(0.05));
    }

    ////////////////////////////////////////////////////////////////////////////
    // order detection -- the property that used to be silently scale-dependent
    ////////////////////////////////////////////////////////////////////////////

    TEST_CASE("stencil_t: order detection is independent of the node scale")
    {
        // The residual test compares each Taylor order against the magnitude of the
        // contributions it cancels between. It must therefore report the SAME order
        // for the same stencil shape at any spacing -- an absolute threshold reports
        // order 0 once the spacing is small enough, which then reads as a valid
        // answer and poisons every step size derived from it.
        for (int e = 0; e <= 12; e += 2) {
            double const h = std::pow(10.0, -double(e));
            std::vector<double> nodes;
            for (int i = -2; i <= 2; ++i)
                nodes.push_back(double(i) * h);

            stencil_t const s(0.0, stencil_lhs::f1, nodes, {0.0}, {});
            CHECK(s.order == 4);
            // leading term of the 5-point central first difference: -h^4/30 f^(5)
            CHECK(s.trunc_err ==
                  doctest::Approx(-std::pow(h, 4) / 30.0).epsilon(1.0e-10).scale(0.0));
        }
    }

    TEST_CASE("stencil_t: wide stencils report their full order")
    {
        // A wide stencil has a SMALL leading coefficient, which an absolute test
        // cannot distinguish from zero. Both the natural and the unit-interval
        // layouts of the same 13-point stencil must report order 12.
        std::vector<double> wide, squeezed;
        for (int i = -6; i <= 6; ++i) {
            wide.push_back(double(i));
            squeezed.push_back(double(i) / 6.0); // |nodes| <= 1, tiny trunc_err
        }
        CHECK(stencil_t(0.0, stencil_lhs::f1, wide, {0.0}, {}).order == 12);

        stencil_t const sq(0.0, stencil_lhs::f1, squeezed, {0.0}, {});
        CHECK(sq.order == 12);
        CHECK(std::abs(sq.trunc_err) < 1.0e-6); // below the old absolute threshold
        CHECK(std::abs(sq.trunc_err) > 0.0);
    }

    TEST_CASE("stencil_t: an uncharacterizable stencil throws")
    {
        // fewer than two function samples cannot pin a derivative
        CHECK_THROWS_AS(stencil_t(0.0, stencil_lhs::f1, {0.0}, {0.0}, {}),
                        std::invalid_argument);
        // a node given twice leaves the share of each of the two open: in any of the
        // three sets, whatever the other nodes are. The second one used to come back
        // with the order 2 and the weights -1, -22203.5, 22204.5
        char const* const twice = "hd::ga::stencil_t: the points of a set must differ.";
        using lhs = stencil_lhs;
        CHECK_THROWS_WITH_AS(stencil_t(0.0, lhs::f1, {-1.0, -1.0, -1.0}, {0.0}, {}),
                             twice, std::invalid_argument);
        CHECK_THROWS_WITH_AS(stencil_t(0.3, lhs::f1, {0.0, 1.0, 1.0}, {0.5}, {}), twice,
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(stencil_t(0.0, lhs::f1, {-1.0, 1.0}, {0.0, 1.0, 1.0}, {}),
                             twice, std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            stencil_t(0.0, lhs::f1, {-1.0, 0.0, 1.0}, {0.0}, {-1.0, 1.0, -1.0}), twice,
            std::invalid_argument);
        // the same node in two sets is data of two kinds, and fine
        CHECK(stencil_t(0.0, lhs::f1, {-1.0, 0.0, 1.0}, {-1.0, 0.0, 1.0}, {}).order >= 4);
    }

    ////////////////////////////////////////////////////////////////////////////
    // the parts of stencil_t's model the scheme layer must keep reachable
    ////////////////////////////////////////////////////////////////////////////

    TEST_CASE("stencil_t: staggered stencil, x0 between the nodes")
    {
        // derivative at the MIDPOINT from samples on the half-offsets: the Yee-type
        // arrangement. Exact weights {+1/24, -9/8, +9/8, -1/24}, order 4.
        stencil_t const s(0.0, stencil_lhs::f1, {-1.5, -0.5, 0.5, 1.5}, {0.0}, {});
        CHECK(s.order == 4);
        CHECK(s.wf0[0] == doctest::Approx(1.0 / 24.0).epsilon(1.0e-12));
        CHECK(s.wf0[1] == doctest::Approx(-9.0 / 8.0).epsilon(1.0e-12));
        CHECK(s.wf0[2] == doctest::Approx(9.0 / 8.0).epsilon(1.0e-12));
        CHECK(s.wf0[3] == doctest::Approx(-1.0 / 24.0).epsilon(1.0e-12));

        // it reproduces the derivative of an analytic function at the midpoint
        double const h = 1.0e-3;
        double acc = 0.0;
        for (size_t k = 0; k < s.xf0.size(); ++k)
            acc += s.wf0[k] / h * std::sin(0.3 + s.xf0[k] * h);
        CHECK(acc == doctest::Approx(std::cos(0.3)).epsilon(1.0e-12));
    }

    TEST_CASE("stencil_t: mixed f / f'' data (Hermite) raises the order")
    {
        // three f samples alone give order 2 for f'; supplying f'' at +-1 as well
        // lifts the SAME f footprint to order 4
        stencil_t const plain(0.0, stencil_lhs::f1, {-1.0, 0.0, 1.0}, {0.0}, {});
        stencil_t const herm(0.0, stencil_lhs::f1, {-1.0, 0.0, 1.0}, {0.0}, {-1.0, 1.0});
        CHECK(plain.order == 2);
        CHECK(herm.order == 4);
        CHECK(herm.wf2.size() == 2);

        // and it is not merely a larger number: apply both to sin and compare
        double const h = 1.0e-2;
        auto apply = [&](stencil_t const& s) {
            double acc = 0.0;
            for (size_t k = 0; k < s.xf0.size(); ++k)
                acc += s.wf0[k] / h * std::sin(0.3 + s.xf0[k] * h);
            for (size_t k = 0; k < s.xf2.size(); ++k) // supplied f'' data
                acc += s.wf2[k] * h * (-std::sin(0.3 + s.xf2[k] * h));
            return std::abs(acc - std::cos(0.3));
        };
        CHECK(apply(herm) < apply(plain) / 100.0);
    }

    ////////////////////////////////////////////////////////////////////////////
    // the scheme layer (ga/ga_usr_fd.hpp)
    ////////////////////////////////////////////////////////////////////////////

    TEST_CASE("fd_scheme: central_scheme reports the order it was asked for")
    {
        // The regression this pins: central_scheme() used to normalise its nodes into
        // [-1, 1] and then read the order off an ABSOLUTE threshold, so every order
        // >= 8 silently came back as 0 -- and fd_step() then collapsed to eps.
        for (int deriv : {1, 2}) {
            for (int order = 2; order <= 12; order += 2) {
                auto const sc = central_scheme(deriv, order);
                CAPTURE(deriv);
                CAPTURE(order);
                CHECK(sc.order == order);
                CHECK(sc.trunc_err != 0.0);
                CHECK(sc.deriv == deriv);
                CHECK(sc.nodes.size() == std::size_t(order) + 1); // minimal centred
                CHECK(fd_step(sc, 1.0) > 1.0e-7); // never collapses towards eps
            }
        }
    }

    TEST_CASE("fd_scheme: fd_step uses the leading truncation coefficient")
    {
        // h_opt = ( d * sum|w| * eps / (p * |trunc_err|) )^(1/(p+d)). For the central
        // first difference sum|w| = 1, trunc_err = 1/6, p = 2, d = 1, which is the
        // textbook cbrt(3 eps) -- the exponent-only form eps^(1/3) misses by ~1.4x.
        auto const d1 = central_scheme(1, 2);
        CHECK(d1.trunc_err == doctest::Approx(1.0 / 6.0).epsilon(1.0e-12));

        double const e = std::numeric_limits<double>::epsilon();
        CHECK(fd_step(d1, 1.0) == doctest::Approx(std::cbrt(3.0 * e)).epsilon(1.0e-9));
        // the coefficient is what separates it from the exponent-only estimate: the
        // two differ by exactly cbrt(3), so a step that ignored trunc_err fails here
        CHECK(fd_step(d1, 1.0) / std::cbrt(e) ==
              doctest::Approx(std::cbrt(3.0)).epsilon(1.0e-9));

        // and it tracks the evaluation scale
        CHECK(fd_step(d1, 1000.0) == doctest::Approx(1000.0 * fd_step(d1, 1.0)));
    }

    TEST_CASE("fd_scheme: staggered and Hermite schemes are reachable")
    {
        // staggered_scheme(): x0 sits between the nodes, so none of them is 0
        auto const st = staggered_scheme(1, 4);
        CHECK(st.order == 4);
        CHECK(st.nodes.size() == 4);
        for (double n : st.nodes)
            CHECK(n != 0.0);
        CHECK(st.is_offset());
        CHECK(!st.is_compact());
        CHECK(!st.is_hermite());
        CHECK(staggered_scheme(2, 2).order >= 2);

        // it evaluates through apply_scheme like any other offset scheme
        double const h = 1.0e-3;
        double const got =
            apply_scheme<double>(st, [](double off) { return std::sin(0.3 + off); }, h);
        CHECK(got == doctest::Approx(std::cos(0.3)).epsilon(1.0e-11));

        // make_scheme(): the Hermite case, with f'' supplied as rhs data
        auto const hm = make_scheme(0.0, 1, {-1.0, 0.0, 1.0}, {0.0}, {-1.0, 1.0});
        CHECK(hm.is_hermite());
        CHECK(hm.order == 4);
        CHECK(hm.aux_deriv() == 2);
        CHECK(hm.aux_weights.size() == 2);
    }

    TEST_CASE("fd_scheme: apply_scheme rejects what it cannot evaluate")
    {
        auto sample = [](double) { return 1.0; };

        // implicit: needs a grid
        CHECK_THROWS_AS(apply_scheme<double>(compact_scheme(1), sample, 1.0e-3),
                        std::invalid_argument);
        // Hermite: a sampler of f alone cannot supply the derivative data
        CHECK_THROWS_AS(apply_scheme<double>(
                            make_scheme(0.0, 1, {-1.0, 0.0, 1.0}, {0.0}, {-1.0, 1.0}),
                            sample, 1.0e-3),
                        std::invalid_argument);
        // grid-bound: its nodes are absolute coordinates, not step multiples
        std::vector<double> x;
        for (int i = 0; i < 9; ++i)
            x.push_back(0.1 * double(i));
        CHECK_THROWS_AS(apply_scheme<double>(scheme_at(x, 4, 1), sample, 1.0e-3),
                        std::invalid_argument);
        // and a non-positive step is not a step
        CHECK_THROWS_AS(apply_scheme<double>(central_scheme(1, 2), sample, 0.0),
                        std::invalid_argument);
    }

    TEST_CASE("fd_scheme: scheme_at uses the minimal centred footprint")
    {
        // The regression this pins: a dead ternary made scheme_at() ask for order+2
        // nodes, so an interior order-2 stencil was a lopsided FOUR-point one rather
        // than the classical centred three-point difference.
        std::vector<double> x;
        for (int i = 0; i < 21; ++i)
            x.push_back(0.1 * double(i));

        for (int deriv : {1, 2}) {
            for (int order : {2, 4}) {
                auto const sc = scheme_at(x, 10, deriv, fd_kind::explicit_fd, order);
                CAPTURE(deriv);
                CAPTURE(order);
                CHECK(sc.nodes.size() == std::size_t(order) + 1);
                CHECK(sc.order == order);
                // centred on x[10]: the window starts order/2 nodes before it
                CHECK(sc.node0 == std::size_t(10 - order / 2));
                CHECK(sc.nodes.front() == doctest::Approx(x[10] - 0.1 * (order / 2)));
                CHECK(sc.nodes.back() == doctest::Approx(x[10] + 0.1 * (order / 2)));
            }
        }

        // a boundary node has no symmetry to lean on, so it is widened to order+deriv
        // to still reach the requested accuracy
        for (int deriv : {1, 2}) {
            auto const sc = scheme_at(x, 0, deriv, fd_kind::explicit_fd, 4);
            CAPTURE(deriv);
            CHECK(sc.node0 == 0);
            CHECK(sc.nodes.size() == std::size_t(4 + deriv));
            CHECK(sc.order == 4);
        }
    }

    TEST_CASE("fd_scheme: grid derivatives converge at the reported order")
    {
        // f = sin on a uniform grid; halving the spacing must drop the error by
        // 2^order for both the explicit and the compact path
        auto max_err = [](std::size_t n, int deriv, fd_kind kind, int order) {
            std::vector<double> x;
            std::vector<double> f;
            for (std::size_t i = 0; i < n; ++i) {
                double const xi = 0.2 + 2.0 * double(i) / double(n - 1);
                x.push_back(xi);
                f.push_back(std::sin(xi));
            }
            auto const d = fd_derivative(x, f, deriv, kind, order);
            double e = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                double const exact = (deriv == 1) ? std::cos(x[i]) : -std::sin(x[i]);
                e = std::max(e, std::abs(d[i] - exact));
            }
            return e;
        };

        for (int deriv : {1, 2}) {
            for (int order : {2, 4}) {
                double const e1 = max_err(41, deriv, fd_kind::explicit_fd, order);
                double const e2 = max_err(81, deriv, fd_kind::explicit_fd, order);
                double const rate = std::log2(e1 / e2);
                CAPTURE(deriv);
                CAPTURE(order);
                CHECK(rate == doctest::Approx(double(order)).epsilon(0.10));
            }
        }
    }

    TEST_CASE("fd_scheme: the stretched nodes of the stencil figure")
    {
        // ga_docu.pdf, "Evaluating the derivative numerically", the stencil figure: on
        // the stretched nodes -1.6, -0.7, 0, 0.5, 1.3 (in units of h) the FIRST
        // derivative keeps the order of five uniform nodes, the SECOND loses the order
        // a centered stencil gains from its symmetry; the three-node subset likewise.
        // Each order is the one the generator reports AND the one measured by halving
        // h, on f = exp(0.7 x) sin(1.3 x + 0.4) at x0 = 0.3.
        double const x0 = 0.3;
        auto f = [](double x) { return std::exp(0.7 * x) * std::sin(1.3 * x + 0.4); };
        auto exact = [](int d, double x) {
            double const s = std::sin(1.3 * x + 0.4), c = std::cos(1.3 * x + 0.4);
            double const g = (d == 1) ? 0.7 * s + 1.3 * c : -1.2 * s + 1.82 * c;
            return std::exp(0.7 * x) * g;
        };
        // the error of a scheme's weights applied at x0 with the step h, and the rate
        // from h = 0.025 to 0.0125
        auto err = [&](fd_scheme const& sc, double h) {
            double acc = 0.0;
            for (std::size_t i = 0; i < sc.nodes.size(); ++i) {
                acc += sc.weights[i] * f(x0 + sc.nodes[i] * h);
            }
            acc /= (sc.deriv == 1) ? h : h * h;
            return std::abs(acc - exact(sc.deriv, x0));
        };
        auto rate = [&](fd_scheme const& sc) {
            return std::log2(err(sc, 0.025) / err(sc, 0.0125));
        };

        struct row_t {
            std::vector<double> nodes;
            int deriv;
            int order;
        };
        std::vector<row_t> const rows = {
            {{-2, -1, 0, 1, 2}, 1, 4}, {{-1.6, -0.7, 0, 0.5, 1.3}, 1, 4},
            {{-1, 0, 1}, 1, 2},        {{-0.7, 0, 0.5}, 1, 2},
            {{-2, -1, 0, 1, 2}, 2, 4}, {{-1.6, -0.7, 0, 0.5, 1.3}, 2, 3},
            {{-1, 0, 1}, 2, 2},        {{-0.7, 0, 0.5}, 2, 1},
        };
        for (row_t const& r : rows) {
            fd_scheme const sc = make_scheme(0.0, r.deriv, r.nodes, {0.0});
            double const measured = rate(sc);
            CAPTURE(r.nodes);
            CAPTURE(r.deriv);
            CHECK(sc.order == r.order);
            CHECK(std::abs(measured - r.order) < 0.15);
            fmt::println("    f{} on {}: order {}, measured {:.2f}",
                         r.deriv == 1 ? "'" : "''", r.nodes, sc.order, measured);
        }

        // where the rule "a stretched grid costs one order" comes from for the first
        // derivative: the uniform-grid secant (f_1 - f_-1) / (x_1 - x_-1) applied to the
        // stretched nodes -0.7 h and 0.5 h is of order 1 -- the generated weights for the
        // same nodes are of order 2 (above)
        auto secant_err = [&](double h) {
            double const d = (f(x0 + 0.5 * h) - f(x0 - 0.7 * h)) / (1.2 * h);
            return std::abs(d - exact(1, x0));
        };
        double const secant_rate = std::log2(secant_err(0.025) / secant_err(0.0125));
        CHECK(std::abs(secant_rate - 1.0) < 0.15);
        fmt::println("    uniform-grid secant on the stretched nodes: measured {:.2f}",
                     secant_rate);
    }

    ////////////////////////////////////////////////////////////////////////////
    // the lean tridiagonal solver the compact schemes ask for
    ////////////////////////////////////////////////////////////////////////////

    TEST_CASE("tridiag_solve: agrees with the general dense solver")
    {
        // same system, both ways: the O(n) sweep must land where LU with partial
        // pivoting does, or it is not a solver but an approximation of one
        std::size_t const n = 6;
        std::vector<double> const a{0.0, -1.0, -2.0, -1.0, -3.0, -1.0};
        std::vector<double> const b{4.0, 5.0, 6.0, 4.5, 7.0, 3.0};
        std::vector<double> const c{-1.0, -2.0, -1.0, -1.5, -1.0, 0.0};
        std::vector<double> const d{1.0, -2.0, 3.0, 0.5, -1.0, 2.0};

        auto const x = tridiag_solve(a, b, c, d);

        std::vector<double> dense(n * n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            if (i > 0) dense[i * n + (i - 1)] = a[i];
            dense[i * n + i] = b[i];
            if (i + 1 < n) dense[i * n + (i + 1)] = c[i];
        }
        auto const x_lu = lu_solve(dense, d, n);

        for (std::size_t i = 0; i < n; ++i) {
            CHECK(x[i] == doctest::Approx(x_lu[i]).epsilon(1.0e-12));
        }

        // and it really satisfies the equations it was given
        for (std::size_t i = 0; i < n; ++i) {
            double lhs = b[i] * x[i];
            if (i > 0) lhs += a[i] * x[i - 1];
            if (i + 1 < n) lhs += c[i] * x[i + 1];
            CHECK(lhs == doctest::Approx(d[i]).epsilon(1.0e-12));
        }
    }

    TEST_CASE("tridiag_solve: steady advection-diffusion boundary layer")
    {
        // v u' = D u'' on [0,1] with u(0) = 0, u(1) = 1 -- the standard test for a
        // tridiagonal solve, because central differencing of both terms produces
        // exactly three diagonals and the answer is known in closed form:
        //
        //     u(x) = ( exp(Pe x) - 1 ) / ( exp(Pe) - 1 ),     Pe = v / D
        //
        // At Pe = 10 the solution is flat over most of the domain and turns up into a
        // boundary layer near x = 1, so a solver that merely produced a smooth curve
        // would not pass.
        double const v = 1.0, D = 0.1;
        double const Pe = v / D;

        auto exact = [&](double xx) {
            return (std::exp(Pe * xx) - 1.0) / (std::exp(Pe) - 1.0);
        };

        // assemble the rows from the fd weights themselves, which is how a caller
        // would build such a system
        auto max_err = [&](std::size_t n) {
            std::vector<double> x;
            for (std::size_t i = 0; i < n; ++i)
                x.push_back(double(i) / double(n - 1));

            std::vector<double> a(n, 0.0), b(n, 1.0), c(n, 0.0), d(n, 0.0);
            for (std::size_t i = 1; i + 1 < n; ++i) {
                auto const s1 = scheme_at(x, i, 1, fd_kind::explicit_fd, 2);
                auto const s2 = scheme_at(x, i, 2, fd_kind::explicit_fd, 2);
                // both are the centred three-point stencil on the same window
                REQUIRE(s1.nodes.size() == 3);
                REQUIRE(s2.nodes.size() == 3);
                REQUIRE(s1.node0 == i - 1);
                REQUIRE(s2.node0 == i - 1);

                a[i] = v * s1.weights[0] - D * s2.weights[0];
                b[i] = v * s1.weights[1] - D * s2.weights[1];
                c[i] = v * s1.weights[2] - D * s2.weights[2];
            }
            // Dirichlet rows: b = 1 already, only the values are needed. They also
            // make the system strictly dominant at the ends, which is what carries
            // the weakly dominant interior rows (|b| = |a| + |c| there).
            d[0] = exact(0.0);
            d[n - 1] = exact(1.0);

            auto const u = tridiag_solve(a, b, c, d);

            double e = 0.0;
            for (std::size_t i = 0; i < n; ++i)
                e = std::max(e, std::abs(u[i] - exact(x[i])));
            return e;
        };

        double const e51 = max_err(51);
        double const e101 = max_err(101);
        double const e201 = max_err(201);

        // the discretization is 2nd order, so each halving of h quarters the error
        CHECK(std::log2(e51 / e101) == doctest::Approx(2.0).epsilon(0.10));
        CHECK(std::log2(e101 / e201) == doctest::Approx(2.0).epsilon(0.10));
        CHECK(e201 < 1.0e-4);
    }

    TEST_CASE("tridiag_solve: advection-diffusion with a source term")
    {
        // The homogeneous case above has an interior right-hand side of ZERO, which
        // makes it blind to how the rhs is carried through the elimination -- drop
        // that term and the case still passes. So drive the same operator with a
        // manufactured solution, whose source is non-zero at every interior node:
        //
        //     u(x) = sin(2 pi x) + x        v u' - D u'' = s(x)
        //     s(x) = v (2 pi cos(2 pi x) + 1) + D 4 pi^2 sin(2 pi x)
        double const v = 1.0, D = 0.1;
        double const tp = 8.0 * std::atan(1.0); // 2 pi

        auto exact = [&](double xx) { return std::sin(tp * xx) + xx; };
        auto source = [&](double xx) {
            return v * (tp * std::cos(tp * xx) + 1.0) + D * tp * tp * std::sin(tp * xx);
        };

        auto max_err = [&](std::size_t n) {
            std::vector<double> x;
            for (std::size_t i = 0; i < n; ++i)
                x.push_back(double(i) / double(n - 1));

            std::vector<double> a(n, 0.0), b(n, 1.0), c(n, 0.0), d(n, 0.0);
            for (std::size_t i = 1; i + 1 < n; ++i) {
                auto const s1 = scheme_at(x, i, 1, fd_kind::explicit_fd, 2);
                auto const s2 = scheme_at(x, i, 2, fd_kind::explicit_fd, 2);
                a[i] = v * s1.weights[0] - D * s2.weights[0];
                b[i] = v * s1.weights[1] - D * s2.weights[1];
                c[i] = v * s1.weights[2] - D * s2.weights[2];
                d[i] = source(x[i]); // non-zero everywhere inside
            }
            d[0] = exact(0.0);
            d[n - 1] = exact(1.0);

            auto const u = tridiag_solve(a, b, c, d);

            double e = 0.0;
            for (std::size_t i = 0; i < n; ++i)
                e = std::max(e, std::abs(u[i] - exact(x[i])));
            return e;
        };

        double const e101 = max_err(101);
        double const e201 = max_err(201);
        CHECK(std::log2(e101 / e201) == doctest::Approx(2.0).epsilon(0.10));
        CHECK(e201 < 1.0e-3);
    }

    TEST_CASE("tridiag_solve: the unknowns need not be scalars")
    {
        // the coefficients are scalars while the unknowns carry structure -- the case
        // fd_derivative() needs, where each node holds a whole multivector
        std::size_t const n = 4;
        std::vector<double> const a{0.0, -1.0, -1.0, -1.0};
        std::vector<double> const b{2.0, 3.0, 3.0, 2.0};
        std::vector<double> const c{-1.0, -1.0, -1.0, 0.0};
        std::vector<pair2_t> d(n);
        for (std::size_t i = 0; i < n; ++i)
            d[i] = pair2_t{double(i) + 1.0, -2.0 * double(i)};

        auto const x = tridiag_solve(a, b, c, d);

        // Each component must solve the same scalar system. Pinned against the DENSE
        // solver, not against tridiag_solve on scalars -- comparing the routine with
        // itself would confirm only that it is generic, never that it is right.
        std::vector<double> dense(n * n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            if (i > 0) dense[i * n + (i - 1)] = a[i];
            dense[i * n + i] = b[i];
            if (i + 1 < n) dense[i * n + (i + 1)] = c[i];
        }
        std::vector<double> du(n), dv(n);
        for (std::size_t i = 0; i < n; ++i) {
            du[i] = d[i].u;
            dv[i] = d[i].v;
        }
        auto const xu = lu_solve(dense, du, n);
        auto const xv = lu_solve(dense, dv, n);
        for (std::size_t i = 0; i < n; ++i) {
            CHECK(x[i].u == doctest::Approx(xu[i]).epsilon(1.0e-12));
            CHECK(x[i].v == doctest::Approx(xv[i]).epsilon(1.0e-12));
        }
    }

    TEST_CASE("tridiag_solve: the two entries outside the matrix are ignored")
    {
        // a[0] and c[n-1] used to enter the size of their rows: a large number there made
        // the pivot look like zero, and the system was refused
        std::vector<double> const b{4.0, 5.0, 4.0}, d{1.0, 2.0, 3.0};
        auto const x = tridiag_solve(std::vector<double>{0.0, 1.0, 2.0}, b,
                                     std::vector<double>{1.0, 2.0, 0.0}, d);
        for (double const any : {1.0e20, std::numeric_limits<double>::quiet_NaN()}) {
            auto const y = tridiag_solve(std::vector<double>{any, 1.0, 2.0}, b,
                                         std::vector<double>{1.0, 2.0, any}, d);
            CHECK(y == x);
        }
    }

    TEST_CASE("det: of an integer matrix exact")
    {
        // against the expansion by the first row; cut off in the place of rounded, 377 of
        // these 2000 came out one too small in magnitude
        std::mt19937 gen(1);
        int wrong = 0;
        for (int k = 0; k < 2000; ++k) {
            std::array<int, 9> a{};
            for (int& v : a)
                v = static_cast<int>(gen() % 19u) - 9;
            int const exact = a[0] * (a[4] * a[8] - a[5] * a[7]) -
                              a[1] * (a[3] * a[8] - a[5] * a[6]) +
                              a[2] * (a[3] * a[7] - a[4] * a[6]);
            if (det(std::mdspan<int, std::dextents<size_t, 2>>(a.data(), 3, 3)) != exact)
                ++wrong;
        }
        CHECK(wrong == 0);
    }

    TEST_CASE("tridiag_solve: rejects a system it cannot solve")
    {
        std::vector<double> const ok3{1.0, 1.0, 1.0};
        std::vector<double> const ok3d{1.0, 2.0, 3.0};

        // mismatched operand lengths
        CHECK_THROWS_AS(tridiag_solve(std::vector<double>{1.0, 1.0}, ok3, ok3, ok3d),
                        hd::ga::Solver_error);
        // too small to be a tridiagonal system
        CHECK_THROWS_AS(tridiag_solve(std::vector<double>{1.0}, std::vector<double>{1.0},
                                      std::vector<double>{0.0}, std::vector<double>{1.0}),
                        hd::ga::Solver_error);
        // a singular system must not come back with a plausible-looking answer
        CHECK_THROWS_AS(tridiag_solve(std::vector<double>{0.0, 1.0, 1.0},
                                      std::vector<double>{0.0, 1.0, 1.0}, ok3, ok3d),
                        hd::ga::Solver_error);
        // ... a row of zeros and a number that is none
        CHECK_THROWS_AS(tridiag_solve(std::vector<double>{0.0, 0.0, 1.0},
                                      std::vector<double>{1.0, 0.0, 1.0},
                                      std::vector<double>{0.0, 0.0, 0.0}, ok3d),
                        hd::ga::Solver_error);
        CHECK_THROWS_AS(
            tridiag_solve(
                ok3,
                std::vector<double>{4.0, std::numeric_limits<double>::quiet_NaN(), 4.0},
                ok3, ok3d),
            hd::ga::Solver_error);
        // ... including one that only goes singular during the elimination
        CHECK_THROWS_AS(tridiag_solve(std::vector<double>{0.0, 1.0, 1.0},
                                      std::vector<double>{1.0, 1.0, 1.0},
                                      std::vector<double>{1.0, 1.0, 0.0}, ok3d),
                        hd::ga::Solver_error);
    }

    TEST_CASE("boundary conditions, explicit FD: the two Dirichlet routes agree")
    {
        // The boundary-row recipes documented at tridiag_solve() in ga_solver.hpp.
        // Route 1 keeps the boundary node as an unknown with an identity row; route 2
        // drops it and folds a[1]*g_0 / c[n-2]*g_1 into the right-hand side. They must
        // return the same interior values -- if they do not, one of the two recipes is
        // wrong and the comment is teaching a mistake.
        double const v = 1.0, D = 0.1;
        double const tp = 8.0 * std::atan(1.0); // 2 pi
        std::size_t const n = 81;

        auto exact = [&](double xx) { return std::sin(tp * xx) + xx; };
        auto source = [&](double xx) {
            return v * (tp * std::cos(tp * xx) + 1.0) + D * tp * tp * std::sin(tp * xx);
        };

        std::vector<double> x;
        for (std::size_t i = 0; i < n; ++i)
            x.push_back(double(i) / double(n - 1));

        // the interior rows are common to both routes
        std::vector<double> ai(n, 0.0), bi(n, 0.0), ci(n, 0.0), si(n, 0.0);
        for (std::size_t i = 1; i + 1 < n; ++i) {
            auto const s1 = scheme_at(x, i, 1, fd_kind::explicit_fd, 2);
            auto const s2 = scheme_at(x, i, 2, fd_kind::explicit_fd, 2);
            ai[i] = v * s1.weights[0] - D * s2.weights[0];
            bi[i] = v * s1.weights[1] - D * s2.weights[1];
            ci[i] = v * s1.weights[2] - D * s2.weights[2];
            si[i] = source(x[i]);
        }
        double const g0 = exact(0.0);
        double const g1 = exact(1.0);

        // --- route 1: identity rows, n unknowns -------------------------------------
        std::vector<double> a1 = ai, b1 = bi, c1 = ci, d1 = si;
        a1[0] = 0.0;
        b1[0] = 1.0;
        c1[0] = 0.0;
        d1[0] = g0;
        a1[n - 1] = 0.0;
        b1[n - 1] = 1.0;
        c1[n - 1] = 0.0;
        d1[n - 1] = g1;
        auto const u1 = tridiag_solve(a1, b1, c1, d1);

        // --- route 2: eliminate the known nodes, n-2 unknowns -----------------------
        std::size_t const m = n - 2;
        std::vector<double> a2(m), b2(m), c2(m), d2(m);
        for (std::size_t k = 0; k < m; ++k) {
            std::size_t const i = k + 1; // grid index of interior unknown k
            a2[k] = ai[i];
            b2[k] = bi[i];
            c2[k] = ci[i];
            d2[k] = si[i];
        }
        d2[0] -= a2[0] * g0; // the known left value moves to the rhs
        a2[0] = 0.0;
        d2[m - 1] -= c2[m - 1] * g1; // and the known right value likewise
        c2[m - 1] = 0.0;
        auto const u2 = tridiag_solve(a2, b2, c2, d2);

        for (std::size_t k = 0; k < m; ++k) {
            CHECK(u2[k] == doctest::Approx(u1[k + 1]).epsilon(1.0e-11));
        }
        // and route 1 reproduces the prescribed values exactly, being identity rows
        CHECK(u1[0] == doctest::Approx(g0).epsilon(1.0e-14));
        CHECK(u1[n - 1] == doctest::Approx(g1).epsilon(1.0e-14));
    }

    TEST_CASE("boundary conditions, explicit FD: Neumann restored to the band")
    {
        // Recipe 3 from the tridiag_solve() comment. The 2nd-order one-sided stencil
        // for u'(1) reaches back to column n-3, one past the band, so it is folded
        // against row n-2 -- the only other row touching that column. The gate is
        // that the result still converges at 2nd order: a 1st-order boundary row
        // would give a rate near 1, which is exactly what the elimination avoids.
        double const v = 1.0, D = 0.1;
        double const tp = 8.0 * std::atan(1.0); // 2 pi

        auto exact = [&](double xx) { return std::sin(tp * xx) + xx; };
        auto dexact = [&](double xx) { return tp * std::cos(tp * xx) + 1.0; };
        auto source = [&](double xx) {
            return v * (tp * std::cos(tp * xx) + 1.0) + D * tp * tp * std::sin(tp * xx);
        };

        auto max_err = [&](std::size_t n) {
            std::vector<double> x;
            for (std::size_t i = 0; i < n; ++i)
                x.push_back(double(i) / double(n - 1));

            std::vector<double> a(n, 0.0), b(n, 1.0), c(n, 0.0), d(n, 0.0);
            for (std::size_t i = 1; i + 1 < n; ++i) {
                auto const s1 = scheme_at(x, i, 1, fd_kind::explicit_fd, 2);
                auto const s2 = scheme_at(x, i, 2, fd_kind::explicit_fd, 2);
                a[i] = v * s1.weights[0] - D * s2.weights[0];
                b[i] = v * s1.weights[1] - D * s2.weights[1];
                c[i] = v * s1.weights[2] - D * s2.weights[2];
                d[i] = source(x[i]);
            }
            d[0] = exact(0.0); // Dirichlet on the left, identity row

            // Neumann on the right: the one-sided 2nd-order stencil for u'
            std::size_t const L = n - 1;
            auto const sN = scheme_at(x, L, 1, fd_kind::explicit_fd, 2);
            REQUIRE(sN.nodes.size() == 3);   // one-sided closure is order+deriv wide
            REQUIRE(sN.node0 == L - 2);      // and it reaches back to column L-2
            double const w0 = sN.weights[0]; // at column L-2 -- OUTSIDE the band
            double const w1 = sN.weights[1]; // at column L-1
            double const w2 = sN.weights[2]; // at column L

            // eliminate the out-of-band entry against row L-1, which also touches L-2
            double const f = w0 / a[L - 1];
            a[L] = w1 - f * b[L - 1];
            b[L] = w2 - f * c[L - 1];
            c[L] = 0.0;
            d[L] = dexact(1.0) - f * d[L - 1];

            auto const u = tridiag_solve(a, b, c, d);

            double e = 0.0;
            for (std::size_t i = 0; i < n; ++i)
                e = std::max(e, std::abs(u[i] - exact(x[i])));
            return e;
        };

        double const e101 = max_err(101);
        double const e201 = max_err(201);
        double const e401 = max_err(401);
        CHECK(std::log2(e101 / e201) == doctest::Approx(2.0).epsilon(0.15));
        CHECK(std::log2(e201 / e401) == doctest::Approx(2.0).epsilon(0.15));
        CHECK(e401 < 1.0e-3);
    }

    TEST_CASE("boundary conditions, explicit FD: Neumann built into the stencil")
    {
        // Recipe 4 from the tridiag_solve() comment, and the practical use of the
        // Hermite path in make_scheme(): rather than giving the boundary a row of its
        // own, generate its stencil already knowing u'(1). A supplied derivative is
        // worth one node of footprint, so u'' at the last node comes from {x_{L-1},
        // x_L} alone -- two columns, which is exactly what row L is allowed to touch.
        // No elimination step is needed at all.
        double const v = 1.0, D = 0.1;
        double const tp = 8.0 * std::atan(1.0); // 2 pi

        auto exact = [&](double xx) { return std::sin(tp * xx) + xx; };
        auto dexact = [&](double xx) { return tp * std::cos(tp * xx) + 1.0; };
        auto source = [&](double xx) {
            return v * (tp * std::cos(tp * xx) + 1.0) + D * tp * tp * std::sin(tp * xx);
        };

        auto max_err = [&](std::size_t n) {
            std::vector<double> x;
            for (std::size_t i = 0; i < n; ++i)
                x.push_back(double(i) / double(n - 1));

            std::vector<double> a(n, 0.0), b(n, 1.0), c(n, 0.0), d(n, 0.0);
            for (std::size_t i = 1; i + 1 < n; ++i) {
                auto const s1 = scheme_at(x, i, 1, fd_kind::explicit_fd, 2);
                auto const s2 = scheme_at(x, i, 2, fd_kind::explicit_fd, 2);
                a[i] = v * s1.weights[0] - D * s2.weights[0];
                b[i] = v * s1.weights[1] - D * s2.weights[1];
                c[i] = v * s1.weights[2] - D * s2.weights[2];
                d[i] = source(x[i]);
            }
            d[0] = exact(0.0); // Dirichlet on the left, identity row

            // the BC-aware stencil for u''(x_L), consuming the prescribed u'(x_L)
            std::size_t const L = n - 1;
            double const g = dexact(1.0);
            auto const sB = make_scheme(x[L], 2, {x[L - 1], x[L]}, {x[L]}, {x[L]});
            REQUIRE(sB.is_hermite());
            REQUIRE(sB.weights.size() == 2);     // two f columns: L-1 and L ...
            REQUIRE(sB.aux_weights.size() == 1); // ... plus the supplied derivative

            // v u'(x_L) - D u''(x_L) = s(x_L), with u'(x_L) = g known, so both the
            // advective term and the stencil's derivative term move to the rhs
            a[L] = -D * sB.weights[0];
            b[L] = -D * sB.weights[1];
            c[L] = 0.0;
            d[L] = source(x[L]) - v * g + D * sB.aux_weights[0] * g;

            auto const u = tridiag_solve(a, b, c, d);

            double e = 0.0;
            for (std::size_t i = 0; i < n; ++i)
                e = std::max(e, std::abs(u[i] - exact(x[i])));
            return e;
        };

        double const e101 = max_err(101);
        double const e201 = max_err(201);
        double const e401 = max_err(401);
        CHECK(std::log2(e101 / e201) == doctest::Approx(2.0).epsilon(0.15));
        CHECK(std::log2(e201 / e401) == doctest::Approx(2.0).epsilon(0.15));
        CHECK(e401 < 1.0e-3);

        // the footprint claim the recipe rests on: a supplied derivative is worth one
        // node. Same order, one column less -- which is what makes the row fit.
        auto const with_bc = make_scheme(0.0, 2, {0.0, 1.0}, {0.0}, {0.0});
        auto const without = make_scheme(0.0, 2, {0.0, 1.0, 2.0}, {0.0});
        CHECK(with_bc.order == without.order);
        CHECK(with_bc.weights.size() + 1 == without.weights.size());

        // and one order up it holds again: 3 f-nodes + u' reach what 4 f-nodes do
        auto const with_bc2 = make_scheme(0.0, 2, {0.0, 1.0, 2.0}, {0.0}, {0.0});
        auto const without2 = make_scheme(0.0, 2, {0.0, 1.0, 2.0, 3.0}, {0.0});
        CHECK(with_bc2.order == 2);
        CHECK(without2.order == 2);
        CHECK(with_bc2.weights.size() + 1 == without2.weights.size());
    }

    TEST_CASE("boundary conditions, compact FD: three closures that keep the band")
    {
        // A compact scheme states the derivative IMPLICITLY, so using one is a
        // tridiagonal solve and its "boundary condition" is a different animal than
        // for an explicit scheme: f is known everywhere, and what the first and last
        // rows need is a closure for the DERIVATIVE. Three routes, all inside the
        // band, worked through here on f = sin so the answer is known.
        //
        // The lesson the numbers carry: unlike the elliptic problem above -- where a
        // boundary row one order down cost nothing -- here the closure order caps the
        // GLOBAL order, because the implicit solve couples every node to every other.
        // That is why fd_derivative() closes at 4th order to match its interior.

        // closure: 0 = explicit one-sided, 1 = compact (Lele), 2 = prescribed
        auto max_err = [](std::size_t n, int closure, int expl_order) {
            std::vector<double> x, f;
            for (std::size_t i = 0; i < n; ++i) {
                double const xi = 0.2 + 2.0 * double(i) / double(n - 1);
                x.push_back(xi);
                f.push_back(std::sin(xi));
            }

            std::vector<double> a(n, 0.0), b(n, 1.0), c(n, 0.0), d(n, 0.0);

            // interior: the Pade scheme, its lhs going straight onto the diagonals
            for (std::size_t i = 1; i + 1 < n; ++i) {
                auto const sc = scheme_at(x, i, 1, fd_kind::compact_fd);
                a[i] = sc.lhs_weights[0];
                b[i] = sc.lhs_weights[1];
                c[i] = sc.lhs_weights[2];
                d[i] = sc.weights[0] * f[i - 1] + sc.weights[1] * f[i] +
                       sc.weights[2] * f[i + 1];
            }

            for (int side = 0; side < 2; ++side) {
                std::size_t const i = (side == 0) ? 0 : n - 1;

                if (closure == 0) {
                    // ROUTE A -- explicit one-sided closure. The row states the
                    // derivative outright, so its lhs is the identity and the whole
                    // stencil sits in the rhs. Trivially inside the band whatever its
                    // width, which is what makes it the default (fd_derivative uses
                    // it). Its ORDER is what the global order will be.
                    auto const sc = scheme_at(x, i, 1, fd_kind::explicit_fd, expl_order);
                    a[i] = 0.0;
                    b[i] = 1.0;
                    c[i] = 0.0;
                    d[i] = detail::gather_grid_scheme(sc, f);
                }
                else if (closure == 1) {
                    // ROUTE B -- a COMPACT closure: keep the derivative implicit at
                    // the boundary too, coupling f'_0 to f'_1 only. Two lhs nodes is
                    // exactly the two columns the corner row may touch. make_scheme
                    // generates the classical Lele closure from that description --
                    // f'_0 + 2 f'_1 = (-5 f_0 + 4 f_1 + f_2)/(2h), 3rd order.
                    std::size_t const j0 = (side == 0) ? 0 : n - 3;
                    std::vector<double> const rhs_n{x[j0], x[j0 + 1], x[j0 + 2]};
                    std::vector<double> const lhs_n =
                        (side == 0) ? std::vector<double>{x[0], x[1]}
                                    : std::vector<double>{x[n - 2], x[n - 1]};
                    auto const sc = make_scheme(x[i], 1, rhs_n, lhs_n);
                    CHECK(sc.is_compact());
                    CHECK(sc.order == 3);

                    if (side == 0) {
                        a[i] = 0.0;
                        b[i] = sc.lhs_weights[0]; // f'_0, the diagonal
                        c[i] = sc.lhs_weights[1]; // f'_1, the super-diagonal
                    }
                    else {
                        a[i] = sc.lhs_weights[0]; // f'_{n-2}, the sub-diagonal
                        b[i] = sc.lhs_weights[1]; // f'_{n-1}, the diagonal
                        c[i] = 0.0;
                    }
                    d[i] = sc.weights[0] * f[j0] + sc.weights[1] * f[j0 + 1] +
                           sc.weights[2] * f[j0 + 2];
                }
                else {
                    // ROUTE C -- the derivative is PRESCRIBED there (the physical
                    // boundary condition is known). Then no closure is needed at all:
                    // the row is the identity on the unknown itself.
                    a[i] = 0.0;
                    b[i] = 1.0;
                    c[i] = 0.0;
                    d[i] = std::cos(x[i]);
                }
            }

            auto const fp = tridiag_solve(a, b, c, d);
            double e = 0.0;
            for (std::size_t i = 0; i < n; ++i)
                e = std::max(e, std::abs(fp[i] - std::cos(x[i])));
            return e;
        };

        auto rate = [&](int closure, int ord) {
            return std::log2(max_err(81, closure, ord) / max_err(161, closure, ord));
        };

        // A 2nd-order explicit closure CAPS the 4th-order interior at 2 -- the whole
        // point of the note in fd_derivative(), pinned here rather than asserted
        CHECK(rate(0, 2) == doctest::Approx(2.0).epsilon(0.05));
        // ... while a 4th-order one lets the interior through
        CHECK(rate(0, 4) == doctest::Approx(4.0).epsilon(0.05));
        // the compact Lele closure is 3rd order, and that is what comes out globally
        CHECK(rate(1, 0) == doctest::Approx(3.0).epsilon(0.05));
        // a prescribed derivative costs nothing: full 4th order, and the most accurate
        CHECK(rate(2, 0) == doctest::Approx(4.0).epsilon(0.05));
        CHECK(max_err(161, 2, 0) < max_err(161, 0, 4));

        // and fd_derivative()'s own default closure lands where route A at order 4 does
        std::vector<double> x, f;
        for (std::size_t i = 0; i < 161; ++i) {
            double const xi = 0.2 + 2.0 * double(i) / 160.0;
            x.push_back(xi);
            f.push_back(std::sin(xi));
        }
        auto const fp = fd_derivative(x, f, 1, fd_kind::compact_fd);
        double e = 0.0;
        for (std::size_t i = 0; i < x.size(); ++i)
            e = std::max(e, std::abs(fp[i] - std::cos(x[i])));
        CHECK(e == doctest::Approx(max_err(161, 0, 4)).epsilon(1.0e-9).scale(0.0));
    }

    TEST_CASE("fd_scheme: the order test tells a derivative from a nearly right one")
    {
        // ga_docu.pdf, "Evaluating the derivative numerically": the central first
        // derivative of sin at x = 1. Against cos 1 the error falls by 4 per halving of
        // the step down to h = 1e-4; against a reference off by 1e-7 the ratio falls
        // toward 1: 3.69, 2.06 and 1.10 in the document. The step h0 of the second
        // derivative, (48 eps)^(1/4) = 3.2e-4, stands beside cbrt(3 eps) = 8.7e-6 for the
        // first.
        auto const sc = central_scheme(1, 2);
        auto residual = [&](double h, double off) {
            double const got =
                apply_scheme<double>(sc, [](double s) { return std::sin(1.0 + s); }, h);
            return std::abs(got - (std::cos(1.0) + off));
        };
        auto ratio = [&](double h, double off) {
            return residual(h, off) / residual(h / 2.0, off);
        };
        // rounding is 1e-16 / h against a residual of 0.09 h^2: 1e-4 is in the ratio at
        // h = 2e-4 (measured 3.999 to 4.000)
        for (double h : {0.1, 1.0e-2, 1.0e-3, 2.0e-4}) {
            CAPTURE(h);
            CHECK(std::abs(ratio(h, 0.0) - 4.0) < 0.02);
        }
        CHECK(std::abs(ratio(6.25e-3, 1.0e-7) - 3.69) < 0.01);
        CHECK(std::abs(ratio(1.5625e-3, 1.0e-7) - 2.06) < 0.01);
        CHECK(std::abs(ratio(3.90625e-4, 1.0e-7) - 1.10) < 0.01);
        CHECK(residual(8.7e-6, 0.0) < 5.0e-11); // near the best step

        double const e = std::numeric_limits<double>::epsilon();
        double const h0 = fd_step(central_scheme(2, 2), 1.0);
        CHECK(std::abs(h0 / std::pow(48.0 * e, 0.25) - 1.0) < 1.0e-9);
        CHECK(std::abs(h0 / 3.2e-4 - 1.0) < 0.01);
    }
}


/////////////////////////////////////////////////////////////////////////////////////////
// dense solver: lstsq_solve's rank guard, its damping, and nullspace_project
// (ga/detail/ga_solver.hpp) -- tested here beside tridiag_solve, the other shared solver
// primitive with no consumer-specific home.
/////////////////////////////////////////////////////////////////////////////////////////

// THE LEAST-SQUARES QP'S TWO ORACLES, shared by its gates below. Both are independent
// of the solver's own machinery: the brute force enumerates every active set, the
// certificate is the KKT system solved as a non-negative least squares.
namespace qp_gate {

struct problem { // min |A x - b|^2  s.t.  E x = e,  C x >= d,  lo <= x <= hi
    size_t n{};
    std::vector<value_t> A, b, E, e, C, d, lo, hi;
};

// every inequality as a ">=" row: C's rows, then the lower and the upper face of each
// bounded variable (an unbounded face is left out)
inline void ineq_rows(problem const& P, std::vector<std::vector<value_t>>& rows,
                      std::vector<value_t>& rhs)
{
    size_t const n = P.n, r = P.d.size();
    rows.clear();
    rhs.clear();
    for (size_t i = 0; i < r; ++i) {
        rows.emplace_back(P.C.begin() + std::ptrdiff_t(i * n),
                          P.C.begin() + std::ptrdiff_t((i + 1) * n));
        rhs.push_back(P.d[i]);
    }
    for (size_t j = 0; j < n; ++j) {
        std::vector<value_t> a(n, 0.0);
        if (std::isfinite(P.lo[j])) {
            a[j] = 1.0;
            rows.push_back(a);
            rhs.push_back(P.lo[j]);
        }
        if (std::isfinite(P.hi[j])) {
            a[j] = -1.0;
            rows.push_back(a);
            rhs.push_back(-P.hi[j]);
        }
    }
}

inline value_t resid2(problem const& P, std::vector<value_t> const& x)
{
    value_t s2 = 0.0;
    for (size_t i = 0; i < P.b.size(); ++i) {
        value_t acc = -P.b[i];
        for (size_t j = 0; j < P.n; ++j)
            acc += P.A[i * P.n + j] * x[j];
        s2 += acc * acc;
    }
    return s2;
}

inline bool feasible(problem const& P, std::vector<value_t> const& x, value_t tol = 1e-8)
{
    size_t const n = P.n;
    for (size_t i = 0; i < P.e.size(); ++i) {
        value_t acc = -P.e[i];
        for (size_t j = 0; j < n; ++j)
            acc += P.E[i * n + j] * x[j];
        if (std::abs(acc) > tol) return false;
    }
    std::vector<std::vector<value_t>> rows;
    std::vector<value_t> rhs;
    ineq_rows(P, rows, rhs);
    for (size_t i = 0; i < rows.size(); ++i) {
        value_t acc = -rhs[i];
        for (size_t j = 0; j < n; ++j)
            acc += rows[i][j] * x[j];
        if (acc < -tol) return false;
    }
    return true;
}

// THE BRUTE FORCE: every subset of the inequalities held as equalities beside E, that
// equality-constrained least squares solved through the null space, the feasible
// answers kept and the best residual^2 returned (+inf if none is feasible)
inline value_t best_active_set(problem const& P)
{
    size_t const n = P.n, p = P.b.size(), q = P.e.size();
    std::vector<std::vector<value_t>> rows;
    std::vector<value_t> rhs;
    ineq_rows(P, rows, rhs);
    value_t best = std::numeric_limits<value_t>::infinity();
    size_t const ni = rows.size();
    for (size_t mask = 0; mask < (size_t(1) << ni); ++mask) {
        std::vector<value_t> Es(P.E), es(P.e);
        size_t ks = q;
        for (size_t i = 0; i < ni; ++i)
            if (mask & (size_t(1) << i)) {
                Es.insert(Es.end(), rows[i].begin(), rows[i].end());
                es.push_back(rhs[i]);
                ++ks;
            }
        std::vector<value_t> x(n, 0.0);
        if (ks > 0) {
            x = lstsq_solve(Es, es, n);
            value_t rr = 0.0;
            for (size_t i = 0; i < ks; ++i) {
                value_t acc = -es[i];
                for (size_t j = 0; j < n; ++j)
                    acc += Es[i * n + j] * x[j];
                rr += acc * acc;
            }
            if (rr > 1e-16) continue; // an inconsistent subset
        }
        size_t rk = 0;
        std::vector<value_t> N;
        size_t k = n;
        if (ks > 0) {
            N = nullspace_basis(Es, ks, n, &rk);
            k = n - rk;
        }
        else {
            N.assign(n * n, 0.0);
            for (size_t j = 0; j < n; ++j)
                N[j * n + j] = 1.0;
        }
        if (k > 0) {
            std::vector<value_t> AN(p * k, 0.0), rb(p);
            for (size_t i = 0; i < p; ++i) {
                rb[i] = P.b[i];
                for (size_t j = 0; j < n; ++j)
                    rb[i] -= P.A[i * n + j] * x[j];
                for (size_t c = 0; c < k; ++c)
                    for (size_t j = 0; j < n; ++j)
                        AN[i * k + c] += P.A[i * n + j] * N[j * k + c];
            }
            auto const z = lstsq_solve(AN, rb, k);
            for (size_t j = 0; j < n; ++j)
                for (size_t c = 0; c < k; ++c)
                    x[j] += N[j * k + c] * z[c];
        }
        if (feasible(P, x)) best = std::min(best, resid2(P, x));
    }
    return best;
}

// THE KKT CERTIFICATE: at x, multipliers mu (free) on the equalities and lambda >= 0
// on the TIGHT inequalities with E^T mu + W^T lambda = grad f, grad f = A^T (A x - b),
// found as a non-negative least squares (bvls_solve). Returned: the residual of that
// system relative to the gradient's size. Zero means x is optimal -- a sufficient
// condition for a convex program, whatever the degeneracy of the tight set (a
// dependent W has many multiplier vectors; the NNLS finds a non-negative one if any
// exists, where a minimum-norm solve would not).
inline value_t kkt_residual(problem const& P, std::vector<value_t> const& x)
{
    size_t const n = P.n, q = P.e.size();
    value_t scale = 1.0;
    for (auto v : x)
        scale = std::max(scale, std::abs(v));
    std::vector<value_t> g(n, 0.0);
    for (size_t i = 0; i < P.b.size(); ++i) {
        value_t acc = -P.b[i];
        for (size_t j = 0; j < n; ++j)
            acc += P.A[i * n + j] * x[j];
        for (size_t j = 0; j < n; ++j)
            g[j] += P.A[i * n + j] * acc;
    }
    value_t gn = 0.0;
    for (auto v : g)
        gn = std::max(gn, std::abs(v));
    std::vector<std::vector<value_t>> rows;
    std::vector<value_t> rhs;
    ineq_rows(P, rows, rhs);
    std::vector<size_t> tight;
    for (size_t i = 0; i < rows.size(); ++i) {
        value_t acc = -rhs[i];
        for (size_t j = 0; j < n; ++j)
            acc += rows[i][j] * x[j];
        if (std::abs(acc) <= 1e-8 * scale) tight.push_back(i);
    }
    size_t const m = q + tight.size();
    if (m == 0) return gn / std::max(value_t(1.0), scale); // unconstrained: grad f = 0
    std::vector<value_t> M(n * m, 0.0), lo(m),
        hi(m, std::numeric_limits<value_t>::infinity());
    for (size_t i = 0; i < q; ++i) {
        lo[i] = -std::numeric_limits<value_t>::infinity();
        for (size_t j = 0; j < n; ++j)
            M[j * m + i] = P.E[i * n + j];
    }
    for (size_t t = 0; t < tight.size(); ++t) {
        lo[q + t] = 0.0;
        for (size_t j = 0; j < n; ++j)
            M[j * m + q + t] = rows[tight[t]][j];
    }
    auto const y = bvls_solve(M, g, m, lo, hi);
    value_t r2 = 0.0;
    for (size_t j = 0; j < n; ++j) {
        value_t acc = -g[j];
        for (size_t i = 0; i < m; ++i)
            acc += M[j * m + i] * y[i];
        r2 += acc * acc;
    }
    return std::sqrt(r2) / std::max(value_t(1.0), gn);
}

} // namespace qp_gate

TEST_SUITE("dense solver: lstsq_solve / nullspace_project")
{

    // build an m x ncols matrix (flat row-major) from a smooth, well-conditioned rule
    static auto make_A = [](size_t m, size_t ncols) {
        std::vector<double> A(m * ncols);
        for (size_t i = 0; i < m; ++i)
            for (size_t k = 0; k < ncols; ++k)
                A[i * ncols + k] = std::cos(0.7 * double(i) + 1.3 * double(k)) +
                                   0.4 * std::sin(double(i) * double(k));
        return A;
    };
    static auto residual = [](std::vector<double> const& A, std::vector<double> const& x,
                              std::vector<double> const& b, size_t ncols) {
        double e = 0.0;
        for (size_t i = 0; i < b.size(); ++i) {
            double s = 0.0;
            for (size_t k = 0; k < ncols; ++k)
                s += A[i * ncols + k] * x[k];
            e = std::max(e, std::abs(s - b[i]));
        }
        return e;
    };

    TEST_CASE("lstsq_solve: the three full-rank regimes still solve")
    {
        fmt::println("lstsq_solve: the three full-rank regimes still solve");

        // square and underdetermined must satisfy A x = b exactly; overdetermined is a
        // least-squares fit and generally will not, so it is checked by the normal
        // equations instead.
        { // square
            auto const A = make_A(5, 5);
            std::vector<double> b{0.3, -1.2, 0.8, 2.0, -0.5};
            CHECK(residual(A, lstsq_solve(A, b, 5), b, 5) == doctest::Approx(0.0));
        }
        { // underdetermined (minimum norm) -- exact, and no other exact solution is
            // shorter
            auto const A = make_A(4, 9);
            std::vector<double> b{0.3, -1.2, 0.8, 2.0};
            auto const x = lstsq_solve(A, b, 9);
            CHECK(residual(A, x, b, 9) == doctest::Approx(0.0));
            // minimum-norm: x must lie in the row space, i.e. x = A^T y for some y. Test
            // it by checking that adding any null-space vector only lengthens x.
            double nx = 0.0;
            for (double v : x)
                nx += v * v;
            auto const z = nullspace_project(A, std::vector<double>(9, 1.0), 4, 9);
            double nz = 0.0, dot = 0.0;
            for (size_t k = 0; k < 9; ++k) {
                nz += z[k] * z[k];
                dot += z[k] * x[k];
            }
            REQUIRE(nz > 1.0e-6); // the null space is non-trivial
            CHECK(dot ==
                  doctest::Approx(0.0).epsilon(1.0e-9)); // and x is orthogonal to it
            CHECK(nx > 0.0);
        }
        { // overdetermined (least squares): the residual is orthogonal to the columns
            auto const A = make_A(8, 3);
            std::vector<double> b{0.3, -1.2, 0.8, 2.0, -0.5, 1.1, 0.2, -0.9};
            auto const x = lstsq_solve(A, b, 3);
            for (size_t k = 0; k < 3; ++k) {
                double s = 0.0;
                for (size_t i = 0; i < 8; ++i) {
                    double r = -b[i];
                    for (size_t j = 0; j < 3; ++j)
                        r += A[i * 3 + j] * x[j];
                    s += A[i * 3 + k] * r;
                }
                CHECK(s == doctest::Approx(0.0)); // A^T (A x - b) = 0
            }
        }
        fmt::println("");
    }

    TEST_CASE("lstsq_solve: a rank-deficient input gets the minimum-norm answer (W1)")
    {
        fmt::println("lstsq_solve: a rank-deficient input gets the minimum-norm answer");

        // History: the normal-equation route could not form a pseudo-inverse without
        // full rank -- lu_decomp substituted TINY for the vanishing pivot and the answer
        // came back scaled by its reciprocal (measured: x0 = -9.04e+02 on a system whose
        // correct scale is 0.26). A guard then turned that into an exception. Now the
        // rank-revealing QR (complete orthogonal decomposition) returns A^+ b at ANY
        // rank: the least-squares solution of least norm, finite and continuous through
        // the singularity. The rank is reported by matrix_rank().
        auto A = make_A(6, 11);
        for (size_t k = 0; k < 11; ++k)
            A[5 * 11 + k] = A[4 * 11 + k]; // row 5 := row 4 -> rank 5 of 6
        std::vector<double> b{0.3, -1.2, 0.8, 2.0, -0.5, 1.4};
        CHECK(matrix_rank(A, 6, 11) == 5);

        auto const x = lstsq_solve(A, b, 11);
        REQUIRE(x.size() == 11u);
        double nmax = 0.0;
        for (double v : x)
            nmax = std::max(nmax, std::abs(v));
        CHECK(std::isfinite(nmax));
        CHECK(nmax < 10.0); // not the 1e+2..1e+3 blow-up of an unguarded TINY pivot
        // the rows are inconsistent (row 5 = row 4 with a different rhs), so the
        // residual is the least-squares one: A^T (A x - b) = 0
        for (size_t k = 0; k < 11; ++k) {
            double s = 0.0;
            for (size_t i = 0; i < 6; ++i) {
                double r = -b[i];
                for (size_t j = 0; j < 11; ++j)
                    r += A[i * 11 + j] * x[j];
                s += A[i * 11 + k] * r;
            }
            CHECK(s == doctest::Approx(0.0));
        }
        // and x is orthogonal to the null space of A (minimum norm)
        size_t rank = 0;
        auto const N = nullspace_basis(A, 6, 11, &rank);
        CHECK(rank == 5);
        REQUIRE(N.size() == 11u * 6u); // 11 x (11 - 5)
        for (size_t c = 0; c < 6; ++c) {
            double dot = 0.0, nn = 0.0;
            for (size_t j = 0; j < 11; ++j) {
                dot += x[j] * N[j * 6 + c];
                nn += N[j * 6 + c] * N[j * 6 + c];
            }
            CHECK(nn == doctest::Approx(1.0)); // orthonormal basis vectors
            CHECK(dot == doctest::Approx(0.0).epsilon(1e-9));
            for (size_t i = 0; i < 6; ++i) { // A N = 0
                double s = 0.0;
                for (size_t j = 0; j < 11; ++j)
                    s += A[i * 11 + j] * N[j * 6 + c];
                CHECK(s == doctest::Approx(0.0).epsilon(1e-9));
            }
        }

        // damping still selects the Tikhonov route: a finite answer of sane magnitude,
        // and a different estimator (shorter than A^+ b)
        auto const xd = lstsq_solve(A, b, 11, 1.0e-4);
        REQUIRE(xd.size() == 11u);
        double nd = 0.0, n0 = 0.0;
        for (size_t k = 0; k < 11; ++k) {
            nd += xd[k] * xd[k];
            n0 += x[k] * x[k];
        }
        CHECK(std::isfinite(nd));
        CHECK(nd < n0);
        fmt::println("  rank 5 of 6: |x|_max = {:.3f}, null space 6-dimensional, damped "
                     "|x| shorter",
                     nmax);
        fmt::println("");
    }

    TEST_CASE("minnorm_solve / matrix_rank: the pseudo-inverse, exactly, at every rank")
    {
        fmt::println("minnorm_solve / matrix_rank: the pseudo-inverse at every rank");

        // A = u v^T (rank 1): A^+ = v u^T / (|u|^2 |v|^2), so A^+ b is known in closed
        // form -- u = (1, 2), v = (1, 2), b = (1, 2): A^+ b = (0.2, 0.4)
        std::vector<double> const A{1.0, 2.0, 2.0, 4.0};
        std::vector<double> const b{1.0, 2.0};
        size_t rank = 99;
        auto const x = minnorm_solve(A, b, 2, &rank);
        CHECK(rank == 1);
        CHECK(x[0] == doctest::Approx(0.2).epsilon(1e-12));
        CHECK(x[1] == doctest::Approx(0.4).epsilon(1e-12));
        CHECK(matrix_rank(A, 2, 2) == 1);
        CHECK(matrix_rank(std::vector<double>{1.0, 2.0, 3.0, 4.0}, 2, 2) == 2);
        CHECK(matrix_rank(std::vector<double>(6, 0.0), 2, 3) == 0);

        // the full-rank regimes agree with the normal-equation route to round-off (the
        // consumers -- the closed-loop position, velocity and acceleration solves -- see
        // no change beyond that)
        auto normal_eq = [](std::vector<double> const& M, std::vector<double> const& r,
                            size_t ncols) {
            size_t const m = r.size();
            if (ncols > m) { // A^T (A A^T)^-1 b
                std::vector<double> G(m * m, 0.0);
                for (size_t i = 0; i < m; ++i)
                    for (size_t j = 0; j < m; ++j)
                        for (size_t k = 0; k < ncols; ++k)
                            G[i * m + j] += M[i * ncols + k] * M[j * ncols + k];
                auto const y = lu_solve(G, r, m);
                std::vector<double> xx(ncols, 0.0);
                for (size_t k = 0; k < ncols; ++k)
                    for (size_t i = 0; i < m; ++i)
                        xx[k] += M[i * ncols + k] * y[i];
                return xx;
            }
            std::vector<double> G(ncols * ncols, 0.0), c(ncols, 0.0); // (A^T A)^-1 A^T b
            for (size_t a = 0; a < ncols; ++a) {
                for (size_t i = 0; i < m; ++i)
                    c[a] += M[i * ncols + a] * r[i];
                for (size_t bb = 0; bb < ncols; ++bb)
                    for (size_t i = 0; i < m; ++i)
                        G[a * ncols + bb] += M[i * ncols + a] * M[i * ncols + bb];
            }
            return lu_solve(G, c, ncols);
        };
        {
            auto const M = make_A(4, 9);
            std::vector<double> const r{0.3, -1.2, 0.8, 2.0};
            auto const x1 = lstsq_solve(M, r, 9), x2 = normal_eq(M, r, 9);
            for (size_t k = 0; k < 9; ++k)
                CHECK(x1[k] == doctest::Approx(x2[k]).epsilon(1e-11));
        }
        {
            auto const M = make_A(8, 3);
            std::vector<double> const r{0.3, -1.2, 0.8, 2.0, -0.5, 1.1, 0.2, -0.9};
            auto const x1 = lstsq_solve(M, r, 3), x2 = normal_eq(M, r, 3);
            for (size_t k = 0; k < 3; ++k)
                CHECK(x1[k] == doctest::Approx(x2[k]).epsilon(1e-11));
        }

        // A SWEEP, because one fixed matrix per regime is not enough. Wherever the rank
        // is below the column count, the complete orthogonal decomposition factors [R11
        // R12]^T by a second QR, and that QR pivots its columns too. Applying its
        // permutation the wrong way round is invisible when the permutation is its own
        // inverse -- the identity, or one swap, as for the 4 x 9 case above -- and gave a
        // step that did not solve A x = b at all for a 6 x 9 constraint Jacobian whose
        // permutation was a longer cycle (a closed loop whose position Newton then
        // diverged from a 1e-6 error). Seeded pseudo-random entries, every
        // underdetermined shape up to 6 x 10: x must solve the system and equal A^T (A
        // A^T)^-1 b.
        std::uint64_t seed = 0x9E3779B97F4A7C15ull;
        auto rnd = [&seed]() {
            seed = seed * 6364136223846793005ull + 1442695040888963407ull;
            return double(seed >> 11) / double(std::uint64_t(1) << 53) * 2.0 - 1.0;
        };
        {
            size_t n_cases = 0;
            double worst_res = 0.0, worst_ne = 0.0;
            for (size_t m = 2; m <= 6; ++m)
                for (size_t nc = m + 1; nc <= 10; ++nc)
                    for (int rep = 0; rep < 20; ++rep, ++n_cases) {
                        std::vector<double> M(m * nc), r(m);
                        for (auto& v : M)
                            v = rnd();
                        for (auto& v : r)
                            v = rnd();
                        auto const x1 = lstsq_solve(M, r, nc), x2 = normal_eq(M, r, nc);
                        for (size_t i = 0; i < m; ++i) {
                            double acc = -r[i];
                            for (size_t k = 0; k < nc; ++k)
                                acc += M[i * nc + k] * x1[k];
                            worst_res = std::max(worst_res, std::abs(acc));
                        }
                        for (size_t k = 0; k < nc; ++k)
                            worst_ne = std::max(worst_ne, std::abs(x1[k] - x2[k]));
                    }
            CHECK(worst_res < 1e-9);
            CHECK(worst_ne < 1e-8);
            fmt::println("  {} underdetermined systems: max |A x - b| {:.1e}, max |x - "
                         "A^T (A A^T)^-1 b| {:.1e}",
                         n_cases, worst_res, worst_ne);
        }
        // ... and the RANK-DEFICIENT route through the same second QR, in both shapes:
        // A = U V^T of rank r. A^+ b is characterised by A^T (A x - b) = 0 (least
        // squares) and x orthogonal to the null space of A (least norm)
        {
            struct shape {
                size_t m, nc, r;
            };
            size_t n_cases = 0;
            double worst_ls = 0.0, worst_null = 0.0;
            for (shape const sh : {shape{8, 5, 3}, shape{5, 8, 3}, shape{6, 9, 4}})
                for (int rep = 0; rep < 20; ++rep, ++n_cases) {
                    std::vector<double> U(sh.m * sh.r), V(sh.nc * sh.r), bd(sh.m);
                    for (auto& v : U)
                        v = rnd();
                    for (auto& v : V)
                        v = rnd();
                    for (auto& v : bd)
                        v = rnd();
                    std::vector<double> Ad(sh.m * sh.nc, 0.0);
                    for (size_t i = 0; i < sh.m; ++i)
                        for (size_t j = 0; j < sh.nc; ++j)
                            for (size_t k = 0; k < sh.r; ++k)
                                Ad[i * sh.nc + j] += U[i * sh.r + k] * V[j * sh.r + k];
                    size_t rk = 0;
                    auto const xd = minnorm_solve(Ad, bd, sh.nc, &rk);
                    CHECK(rk == sh.r);
                    for (size_t k = 0; k < sh.nc; ++k) {
                        double s = 0.0;
                        for (size_t i = 0; i < sh.m; ++i) {
                            double res = -bd[i];
                            for (size_t j = 0; j < sh.nc; ++j)
                                res += Ad[i * sh.nc + j] * xd[j];
                            s += Ad[i * sh.nc + k] * res;
                        }
                        worst_ls = std::max(worst_ls, std::abs(s));
                    }
                    size_t const kn = sh.nc - sh.r;
                    auto const N = nullspace_basis(Ad, sh.m, sh.nc);
                    for (size_t c = 0; c < kn; ++c) {
                        double dot = 0.0;
                        for (size_t j = 0; j < sh.nc; ++j)
                            dot += xd[j] * N[j * kn + c];
                        worst_null = std::max(worst_null, std::abs(dot));
                    }
                }
            CHECK(worst_ls < 1e-9);
            CHECK(worst_null < 1e-9);
            fmt::println("  {} rank-deficient systems: max |A^T (A x - b)| {:.1e}, max "
                         "|x . null| {:.1e}",
                         n_cases, worst_ls, worst_null);
        }
        fmt::println("");
    }

    TEST_CASE("minnorm_solve: a pivot CYCLE in the second QR (regression)")
    {
        fmt::println(
            "minnorm_solve: a non-involutive pivot permutation in the second QR");

        // The constraint Jacobian at which a closed loop's position Newton diverged: two
        // welded segments on a floating base, 3 + 3 rows over the base's 3 coordinates
        // and six revolute joints, full row rank. Its complete orthogonal decomposition
        // factors [R11 R12]^T by a second, column-pivoted QR whose permutation is NOT its
        // own inverse -- the case in which reading the permutation the wrong way round
        // returned a step with |A x - b| as large as |b|. The property is checked first,
        // so a change to the pivoting cannot silently turn this into an easy matrix.
        std::vector<double> const A{
            0.0, 1.0, 0.84709984999997001, 0.84709984999997034, 0.45751514336235116, 0.0,
            0.0, 0.059999849999970031, 0.0,
            // row 1
            -1.0, 0.0, 0.28520005999992498, 0.28520005999992509, 0.19451513096493972, 0.0,
            0.0, 0.15000005999992508, 0.0,
            // row 2
            0.0, 0.0, 1.0, 1.0000000000000004, 1.0000000000000004, 0.0, 0.0,
            1.0000000000000004, 0.0,
            // row 3
            0.0, 1.0, 0.84709999999999974, 0.0, 0.0, 0.84710000000000019,
            0.44958470663761912, 0.0, 0.060000000000000026,
            // row 4
            -1.0, 0.0, 0.014799999999999982, 0.0, 0.0, 0.014799999999999987,
            0.059315070965014587, 0.0, 0.15000000000000005,
            // row 5
            0.0, 0.0, 1.0, 0.0, 0.0, 1.0000000000000004, 1.0000000000000004, 0.0,
            1.0000000000000004};
        std::vector<double> const b{-5.9999925083875638e-08, -1.5000002987711897e-07,
                                    -9.9999999999246369e-07, 0.0,
                                    -1.1666015375944028e-16, 0.0};
        size_t const m = 6, n = 9;

        // the property: the second QR's permutation is not an involution
        auto const f = hd::ga::detail::qr_decomp(A, m, n);
        REQUIRE(f.rank == m);
        std::vector<double> Tt(n * m, 0.0); // [R11 R12]^T, n x m
        for (size_t i = 0; i < m; ++i)
            for (size_t j = i; j < n; ++j)
                Tt[j * m + i] = f.qr[i * n + j];
        auto const g = hd::ga::detail::qr_decomp(Tt, n, m, 0.0);
        bool involution = true;
        for (size_t i = 0; i < m; ++i)
            involution = involution && (g.perm[g.perm[i]] == i);
        REQUIRE(!involution);

        // the solve: A x = b, and x = A^T (A A^T)^-1 b (the minimum-norm solution)
        auto const x = minnorm_solve(A, b, n);
        std::vector<double> AAt(m * m, 0.0);
        for (size_t i = 0; i < m; ++i)
            for (size_t k = 0; k < m; ++k)
                for (size_t j = 0; j < n; ++j)
                    AAt[i * m + k] += A[i * n + j] * A[k * n + j];
        auto const y = lu_solve(AAt, b, m);
        double bmax = 0.0, res = 0.0, dx = 0.0;
        for (size_t i = 0; i < m; ++i) {
            bmax = std::max(bmax, std::abs(b[i]));
            double acc = -b[i];
            for (size_t j = 0; j < n; ++j)
                acc += A[i * n + j] * x[j];
            res = std::max(res, std::abs(acc));
        }
        for (size_t j = 0; j < n; ++j) {
            double xn = 0.0;
            for (size_t i = 0; i < m; ++i)
                xn += A[i * n + j] * y[i];
            dx = std::max(dx, std::abs(x[j] - xn));
        }
        CHECK(res < 1e-12 * bmax);
        CHECK(dx < 1e-12 * bmax);
        fmt::println("  second-QR permutation not an involution; |A x - b| {:.1e} of |b| "
                     "{:.1e}, |x - A^T (A A^T)^-1 b| {:.1e}",
                     res, bmax, dx);
        fmt::println("");
    }

    TEST_CASE("kkt_solve: a rank-deficient constraint block is solved, not inflated (W1)")
    {
        fmt::println("kkt_solve: rank-deficient G -> unique x, minimum-norm multipliers");

        // M = I (2 x 2), G with two identical rows (rank 1 of 2): the bordered matrix is
        // singular. x is still unique -- the constraint G x = g fixes one direction, M
        // the rest -- and the two multipliers share one force, so the minimum-norm
        // split is equal halves. Before W1 this went through the LU's TINY pivot.
        std::vector<double> const M{1.0, 0.0, 0.0, 1.0};
        std::vector<double> const G{1.0, 1.0, 1.0, 1.0}; // 2 x 2, rows equal
        std::vector<double> const f{1.0, 3.0};
        std::vector<double> const g{2.0, 2.0}; // consistent: x1 + x2 = 2 twice
        std::vector<double> lambda;
        size_t rank = 99;
        auto const x = kkt_solve(M, G, f, g, 2, 2, &lambda, &rank);
        CHECK(rank == 1);
        // x = f - G^T lambda with x1 + x2 = 2: lambda_total = 1, x = (0, 2)
        CHECK(x[0] == doctest::Approx(0.0).epsilon(1e-12));
        CHECK(x[1] == doctest::Approx(2.0).epsilon(1e-12));
        CHECK(lambda.size() == 2);
        CHECK(lambda[0] == doctest::Approx(0.5).epsilon(1e-12)); // minimum-norm split
        CHECK(lambda[1] == doctest::Approx(0.5).epsilon(1e-12));

        // full row rank: the LU path, exact
        std::vector<double> const G2{1.0, 0.0, 0.0, 1.0};
        auto const x2 = kkt_solve(M, G2, f, g, 2, 2, &lambda, &rank);
        CHECK(rank == 2);
        CHECK(x2[0] == doctest::Approx(2.0));
        CHECK(x2[1] == doctest::Approx(2.0));
        fmt::println("");
    }

    TEST_CASE("kkt_solve: the independent rows are chosen at G's scale, not a subset's")
    {
        fmt::println("kkt_solve: a negligible leading row does not mask the real ones");

        // G = [[1e-14, 0], [1, 0], [0, 1]] has rank 2 at its own scale; its first row is
        // negligible there. Until 2026-10-27 the greedy selection judged each subset's
        // rank at that SUBSET's scale: the tiny row alone read as rank 1 and was kept,
        // both real rows were then dependent on it and dropped, and x = (0, 1) violated
        // the third row. The answer may not depend on where the tiny row stands.
        std::vector<double> const M{1.0, 0.0, 0.0, 1.0};
        std::vector<double> const f{1.0, 1.0}, g{0.0, 0.0, 0.0};
        std::vector<double> lambda;
        size_t rank = 0;
        for (auto const& G : {std::vector<double>{1.0e-14, 0.0, 1.0, 0.0, 0.0, 1.0},
                              std::vector<double>{1.0, 0.0, 0.0, 1.0, 1.0e-14, 0.0}}) {
            auto const x = kkt_solve(M, G, f, g, 2, 3, &lambda, &rank);
            CHECK(rank == 2);
            CHECK(std::abs(x[0]) < 1.0e-12);
            CHECK(std::abs(x[1]) < 1.0e-12);
            CHECK(kkt_factorize(M, G, 2, 3).keep.size() == 2);
            fmt::println("    rank {}, x = ({:.3e}, {:.3e})", rank, x[0], x[1]);
        }
        fmt::println("");
    }

    TEST_CASE("kkt_solve: the kept rows are the best-conditioned independent subset")
    {
        fmt::println(
            "kkt_solve: a nearly dependent row is not kept when a better one exists");

        // G = [[1, 0], [1, d], [0, 1]], rank 2. In the given order the second row is
        // independent only to d = 1e-10; the best pair is the first and the third. Until
        // 2026-10-27 the rows were kept greedily in order -- the first two here -- and
        // the reduced system amplified rounding by 1/d: x[1] came out 5.8e-8 off. The
        // pivoted QR of G^T keeps the well-conditioned pair (a body on four corners
        // presented exactly this, at 7e-11, and its accelerations reached 1e11).
        double const d = 1.0e-10;
        std::vector<double> const G{1.0, 0.0, 1.0, d, 0.0, 1.0}, M{1.0, 0.0, 0.0, 1.0};
        double const q0 = 0.3, q1 = -0.7;
        std::vector<double> const g{q0, q0 + d * q1, q1}, f{0.0, 0.0};
        std::vector<double> lambda;
        size_t rank = 0;
        auto const x = kkt_solve(M, G, f, g, 2, 3, &lambda, &rank);
        CHECK(rank == 2);
        CHECK(std::abs(x[0] - q0) < 1.0e-12);
        CHECK(std::abs(x[1] - q1) < 1.0e-12);
        auto const keep = kkt_factorize(M, G, 2, 3).keep;
        REQUIRE(keep.size() == 2);
        CHECK(keep[0] != 1); // the nearly dependent row is not among the kept
        CHECK(keep[1] != 1);
        fmt::println("    rank {}, error ({:.1e}, {:.1e}), kept rows {} and {}", rank,
                     std::abs(x[0] - q0), std::abs(x[1] - q1), keep[0], keep[1]);
        fmt::println("");
    }

    TEST_CASE("minnorm_solve / kkt_solve: a rank the caller has decided")
    {
        fmt::println("minnorm_solve / kkt_solve: a rank the caller has decided");

        // Two rows that are one but for d = 1e-9, asked for values 1e-12 apart. As two
        // equations they give y = 1e-3; as one, y is left alone and the residual stays.
        double const d = 1.0e-9;
        std::vector<double> const G{1.0, 0.0, 1.0, d}, b{1.0, 1.0 + 1.0e-12};
        size_t rank = 0;
        auto const two = minnorm_solve(G, b, 2, &rank);
        CHECK(rank == 2);
        CHECK(two[1] == doctest::Approx(1.0e-3).epsilon(1e-3).scale(0.0));
        auto const one = minnorm_solve(G, b, 2, &rank, 1.0e-12, 1);
        CHECK(rank == 1);
        CHECK(std::abs(one[0] - 1.0) < 1.0e-9);
        CHECK(std::abs(one[1]) < 1.0e-8);
        // a rank above the matrix's own changes nothing
        CHECK(minnorm_solve(G, b, 2, &rank, 1.0e-12, 5) == two);
        CHECK(rank == 2);
        // the motions one row leaves
        CHECK(nullspace_basis(G, 2, 2, &rank).empty());
        CHECK(nullspace_basis(G, 2, 2, &rank, 1.0e-12, 1).size() == 2);

        // the same in a bordered system: the force 0.5 along y moves it, or not
        std::vector<double> const M{1.0, 0.0, 0.0, 1.0}, f{0.0, 0.5}, g{0.0, 0.0};
        std::vector<double> lambda;
        auto x = kkt_solve(M, G, f, g, 2, 2, &lambda, &rank);
        CHECK(rank == 2);
        CHECK(std::abs(x[1]) < 1.0e-12);
        CHECK(std::abs(lambda[1]) > 1.0e8); // 0.5 / d
        x = kkt_solve(M, G, f, g, 2, 2, &lambda, &rank, 1);
        CHECK(rank == 1);
        CHECK(std::abs(x[1] - 0.5) < 1.0e-8);
        CHECK(std::abs(lambda[0]) + std::abs(lambda[1]) < 1.0e-8);
        fmt::println("");
    }

    TEST_CASE("detail::constraint_rank: a repeated constraint with an error, in any unit")
    {
        fmt::println(
            "detail::constraint_rank: a repeated constraint with an error, in any "
            "unit");

        // A plate in the plane, coordinates (x, y, angle), held at a point P and at one a
        // distance d above it: along the ground the rows (1, 0, 0) and (1, 0, -d) repeat
        // each other but for d. In a length unit in which the plate measures `unit`
        // instead of 1, every length is multiplied by that, and the answer stays.
        std::vector<char> const shift{1, 1, 0}, turns{0, 0, 0, 0, 1};
        for (double const unit : {1.0, 1.0e3, 1.0e6, 1.0e-3, 1.0e-6})
            for (double const d : {0.0, 1e-13, 1e-10, 1e-7, 1e-6, 1e-3, 1e-2}) {
                CAPTURE(unit);
                CAPTURE(d);
                size_t const held = (d < 1.0e-5) ? 2 : 3;
                // P at (0.5, 0) from the middle: 0.5 is the lever arm
                std::vector<double> G{1.0, 0.0, 0.0,       0.0, 1.0, 0.5 * unit,
                                      1.0, 0.0, -d * unit, 0.0, 1.0, 0.5 * unit};
                std::vector<char> const none(4, 0);
                CHECK(detail::constraint_rank(G, 4, 3, none, shift) == held);
                // P in the middle: the arm is the plate's own size
                G[5] = G[11] = 0.0;
                CHECK(detail::constraint_rank(G, 4, 3, none, shift, 0.3 * unit) == held);
                // ... and a fifth row that holds the angle
                for (double const x : {0.0, 0.0, 1.0})
                    G.push_back(x);
                CHECK(detail::constraint_rank(G, 5, 3, turns, shift, 0.3 * unit) == 3);
            }
        // the pivots as they are, against 1e-12: two constraints from d = 1e-10 on
        CHECK(matrix_rank(std::vector<double>{1.0, 0.0, 0.0, 1.0, 0.0, -1e-10}, 2, 3) ==
              2);
        fmt::println("");
    }

    TEST_CASE("lstsq_solve: damping is off by default and reduces to the exact solve")
    {
        fmt::println("lstsq_solve: damping is off by default and reduces to the exact "
                     "solve");

        // Every pre-existing call site passes no damping and must be bit-unchanged.
        auto const A = make_A(4, 9);
        std::vector<double> b{0.3, -1.2, 0.8, 2.0};
        auto const x0 = lstsq_solve(A, b, 9);
        auto const x1 = lstsq_solve(A, b, 9, 0.0);
        REQUIRE(x0.size() == x1.size());
        for (size_t k = 0; k < x0.size(); ++k)
            CHECK(x0[k] == x1[k]); // exact equality, not an approximation

        // a small damping perturbs the answer slightly and shrinks it (Tikhonov)
        auto const xd = lstsq_solve(A, b, 9, 1.0e-3);
        double n0 = 0.0, nd = 0.0;
        for (size_t k = 0; k < x0.size(); ++k) {
            n0 += x0[k] * x0[k];
            nd += xd[k] * xd[k];
        }
        CHECK(nd < n0);       // regularization shortens the solution
        CHECK(nd > 0.9 * n0); // but only slightly, at this damping
        fmt::println("");
    }

    TEST_CASE("lstsq_solve: damping applies to a square system too")
    {
        fmt::println("lstsq_solve: damping applies to a square system too");

        // A square system next to a singularity: the exact answer is the inverse of a
        // small pivot, the damped one stays bounded. Until 2026-10-27 a square A ignored
        // the damping and returned the exact answer for both.
        double const d = 1.0e-8;
        std::vector<double> const A{1.0, 1.0, 1.0, 1.0 + d};
        std::vector<double> const b{1.0, 1.0 - 1.0e-6};
        auto const x0 = lstsq_solve(A, b, 2);
        auto const xd = lstsq_solve(A, b, 2, 1.0e-6);
        double const n0 = std::hypot(x0[0], x0[1]), nd = std::hypot(xd[0], xd[1]);
        CHECK(n0 > 50.0);
        CHECK(nd < 2.0);
        // the damped answer is the Tikhonov one, (A^T A + l^2 I) x = A^T b with
        // l^2 = damping * trace(A^T A) / 2
        double const g00 = 2.0, g01 = 2.0 + d, g11 = 1.0 + (1.0 + d) * (1.0 + d);
        double const l2 = 1.0e-6 * (g00 + g11) / 2.0;
        double const r0 = b[0] + b[1], r1 = b[0] + (1.0 + d) * b[1];
        double const det = (g00 + l2) * (g11 + l2) - g01 * g01;
        CHECK(xd[0] == doctest::Approx(((g11 + l2) * r0 - g01 * r1) / det).epsilon(1e-9));
        CHECK(xd[1] == doctest::Approx(((g00 + l2) * r1 - g01 * r0) / det).epsilon(1e-9));
        fmt::println("    |x| exact {:.3f}, damped {:.6f}", n0, nd);
        fmt::println("");
    }

    TEST_CASE("nullspace_project: the result is invisible to A")
    {
        fmt::println("nullspace_project: the result is invisible to A");

        // v_ns = (I - A^+ A) v must satisfy A v_ns = 0: a secondary objective projected
        // this way cannot disturb the primary task. This is the redundancy-resolution
        // step; the same projector appears in the task-space control literature.
        auto const A = make_A(4, 9);
        std::vector<double> v(9);
        for (size_t k = 0; k < 9; ++k)
            v[k] = 0.4 * double(k) - 1.1;

        auto const vns = nullspace_project(A, v, 4, 9);
        REQUIRE(vns.size() == 9u);
        std::vector<double> const zero(4, 0.0);
        CHECK(residual(A, vns, zero, 9) == doctest::Approx(0.0).epsilon(1.0e-9));

        // idempotent: projecting again changes nothing
        auto const vns2 = nullspace_project(A, vns, 4, 9);
        for (size_t k = 0; k < 9; ++k)
            CHECK(vns2[k] == doctest::Approx(vns[k]).epsilon(1.0e-9));

        // and the removed part is exactly the task component
        for (size_t k = 0; k < 9; ++k)
            CHECK(std::isfinite(v[k] - vns[k]));

        // a full-rank SQUARE A has a trivial null space -> the projection is ~zero
        auto const S = make_A(5, 5);
        std::vector<double> w(5, 1.0);
        auto const wns = nullspace_project(S, w, 5, 5);
        for (double x : wns)
            CHECK(x == doctest::Approx(0.0).epsilon(1.0e-8));

        // wrong-sized v is rejected rather than read out of bounds
        CHECK_THROWS_AS(nullspace_project(A, std::vector<double>(3, 1.0), 4, 9),
                        Solver_error);
        fmt::println("");
    }

    TEST_CASE("qp_ls_solve: the constrained optimum under equalities, inequalities and "
              "a box")
    {
        fmt::println("qp_ls_solve: the least-squares QP vs every active set");

        value_t const inf = std::numeric_limits<value_t>::infinity();
        // 1. NO EQUALITIES, NO GENERAL ROWS: it is bvls_solve's problem, and its answer
        {
            std::vector<value_t> const A{2.0, 1.0, 1.0, -3.0, 0.5, 2.0, 1.0, 1.0, 1.0};
            std::vector<value_t> const b{1.0, 2.0, -1.0};
            std::vector<value_t> const lo{-0.2, -0.2, -0.2}, hi{0.2, 0.2, 0.2};
            auto const xb = bvls_solve(A, b, 3, lo, hi);
            std::vector<value_t> x(3, 0.0);
            qp_ls_solve(A, b, 3, {}, {}, {}, {}, lo, hi, x);
            for (size_t j = 0; j < 3; ++j)
                CHECK(x[j] == doctest::Approx(xb[j]).epsilon(1e-9));
            fmt::println("  box only: qp == bvls to 1e-9 ({:+.4f} {:+.4f} {:+.4f})", x[0],
                         x[1], x[2]);
        }

        // 2. AN EQUALITY, THE BOX LOOSE: the KKT conditions hold, A^T (A x - b) = E^T l
        {
            std::vector<value_t> const A{1.0, 2.0, 0.0, 0.0, 1.0, 3.0};
            std::vector<value_t> const b{1.0, 1.0};
            std::vector<value_t> const E{1.0, 1.0, 1.0};
            std::vector<value_t> const e{1.0};
            std::vector<value_t> const lo(3, -inf), hi(3, inf);
            std::vector<value_t> x{1.0, 0.0, 0.0}; // on the plane
            qp_ls_solve(A, b, 3, E, e, {}, {}, lo, hi, x);
            CHECK(x[0] + x[1] + x[2] == doctest::Approx(1.0).epsilon(1e-12));
            std::vector<value_t> g(3, 0.0); // A^T (A x - b) must be a multiple of (1,1,1)
            for (size_t j = 0; j < 3; ++j)
                for (size_t i = 0; i < 2; ++i) {
                    value_t acc = -b[i];
                    for (size_t k = 0; k < 3; ++k)
                        acc += A[i * 3 + k] * x[k];
                    g[j] += A[i * 3 + j] * acc;
                }
            CHECK(std::abs(g[0] - g[1]) < 1e-9);
            CHECK(std::abs(g[1] - g[2]) < 1e-9);
            fmt::println(
                "  one equality: KKT gradient ({:+.4f} {:+.4f} {:+.4f}) along E^T", g[0],
                g[1], g[2]);
        }

        // 3. AGAINST EVERY ACTIVE SET, seeded. Each problem is built around a point x_f
        //    inside its box: e = E x_f and d = C x_f - slack, so x_f is feasible and is
        //    the start. The brute force holds every subset of the inequalities (rows of
        //    C, box faces) as equalities beside E, solves that equality-constrained least
        //    squares through the null space, keeps the feasible answers and takes the
        //    best; the QP must match it. Also gated: the QP's answer is FEASIBLE.
        {
            std::mt19937 rng(20260923u); // seeded: a failure is reproducible
            std::uniform_real_distribution<value_t> u(-2.0, 2.0), w(0.1, 1.5);
            size_t const n = 3;
            size_t worse = 0, infeasible = 0, systems = 0, max_iters = 0, uncertified = 0;
            value_t worst_gap = 0.0, worst_cert = 0.0;
            for (size_t s = 0; s < 200; ++s) {
                size_t const p = 2 + (s % 3), q = s % 2, r = 2;
                std::vector<value_t> A(p * n), b(p), E(q * n), e(q), C(r * n), d(r);
                std::vector<value_t> lo(n), hi(n), xf(n);
                for (auto& v : A)
                    v = u(rng);
                for (auto& v : b)
                    v = u(rng);
                for (auto& v : E)
                    v = u(rng);
                for (auto& v : C)
                    v = u(rng);
                for (size_t j = 0; j < n; ++j) {
                    value_t const c = u(rng), h = w(rng);
                    lo[j] = c - h;
                    hi[j] = c + h;
                    xf[j] = c + (u(rng) / 2.0) * h * 0.9;
                }
                for (size_t i = 0; i < q; ++i) {
                    e[i] = 0.0;
                    for (size_t j = 0; j < n; ++j)
                        e[i] += E[i * n + j] * xf[j];
                }
                for (size_t i = 0; i < r; ++i) {
                    d[i] = -w(rng) * 0.5;
                    for (size_t j = 0; j < n; ++j)
                        d[i] += C[i * n + j] * xf[j];
                }
                qp_gate::problem const P{n, A, b, E, e, C, d, lo, hi};
                value_t const best = qp_gate::best_active_set(P); // the brute force
                // the QP, from the feasible point
                std::vector<value_t> x = xf;
                size_t iters = 0;
                qp_ls_solve(A, b, n, E, e, C, d, lo, hi, x, &iters);
                max_iters = std::max(max_iters, iters);
                ++systems;
                if (!qp_gate::feasible(P, x)) ++infeasible;
                value_t const got = qp_gate::resid2(P, x);
                value_t const gap = got - best;
                worst_gap = std::max(worst_gap, gap);
                if (gap > 1e-8 * std::max(value_t(1.0), best)) ++worse;
                // the second oracle: the KKT certificate at the answer
                value_t const cert = qp_gate::kkt_residual(P, x);
                worst_cert = std::max(worst_cert, cert);
                if (cert > 1e-7) ++uncertified;
            }
            fmt::println("  {} seeded systems (3 variables, 2-4 rows, 0-1 equalities, 2 "
                         "coupled rows, a box): {} worse than the best active set, {} "
                         "infeasible, worst gap {:.1e}, at most {} iterations",
                         systems, worse, infeasible, worst_gap, max_iters);
            fmt::println("  the KKT certificate: {} uncertified, worst residual {:.1e}",
                         uncertified, worst_cert);
            CHECK(worse == 0);
            CHECK(infeasible == 0);
            CHECK(uncertified == 0);
        }

        // 4. an infeasible start is refused, not silently repaired
        {
            std::vector<value_t> const A{1.0, 0.0, 0.0, 1.0}, b{0.0, 0.0};
            std::vector<value_t> const C{1.0, 1.0}, d{1.0};
            std::vector<value_t> const lo(2, -inf), hi(2, inf);
            std::vector<value_t> x{0.0, 0.0}; // x + y >= 1 fails at the origin
            CHECK_THROWS_AS(qp_ls_solve(A, b, 2, {}, {}, C, d, lo, hi, x), Solver_error);
            fmt::println("  an infeasible start throws");
        }

        // 5. ...and the refusal is judged at the ROW's scale, not at |x|'s. The equality
        //    1e8 * x0 = 100 has terms of order 100 while x is of order 1e-6: a start
        //    off by 3e-10 RELATIVE leaves a residual of 3e-8, which is ten digits of
        //    agreement and must be accepted (judged against max(|x|, 1) = 1 it was a
        //    violation); a start off by 1e-6 relative must still be refused.
        {
            std::vector<value_t> const A{1.0, 0.0, 0.0, 1.0}, b{0.0, 0.0};
            std::vector<value_t> const E{1.0e8, 0.0}, e{100.0};
            std::vector<value_t> const lo(2, -inf), hi(2, inf);
            std::vector<value_t> x{1.0e-6 * (1.0 + 3.0e-10), 0.0};
            CHECK_NOTHROW(qp_ls_solve(A, b, 2, E, e, {}, {}, lo, hi, x));
            CHECK(std::abs(x[0] - 1.0e-6) < 1.0e-14);
            CHECK(std::abs(x[1]) < 1.0e-14);
            std::vector<value_t> y{1.0e-6 * (1.0 + 1.0e-6), 0.0};
            CHECK_THROWS_AS(qp_ls_solve(A, b, 2, E, e, {}, {}, lo, hi, y), Solver_error);
            fmt::println("  a feasible start is judged at its row's scale");
        }

        // 6. the equalities' null space handed in (null_E) is the one the solver would
        //    compute: the same answer, bit for bit, in the same number of iterations
        {
            std::vector<value_t> const A{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
            std::vector<value_t> const b{2.0, -1.0, 0.5};
            std::vector<value_t> const E{1.0, 1.0, 1.0}, e{1.0};
            std::vector<value_t> const C{1.0, -1.0, 0.0}, d{0.5};
            std::vector<value_t> const lo{-inf, -0.25, -inf}, hi{inf, inf, 0.2};
            std::vector<value_t> x1{0.9, 0.0, 0.1}, x2 = x1;
            size_t it1 = 0, it2 = 0;
            qp_ls_solve(A, b, 3, E, e, C, d, lo, hi, x1, &it1);
            auto const Z = nullspace_basis(E, 1, 3);
            qp_ls_solve(A, b, 3, E, e, C, d, lo, hi, x2, &it2, 0, 1.0e-10, &Z);
            CHECK(x1 == x2);
            CHECK(it1 == it2);
            CHECK(std::abs(x1[0] + x1[1] + x1[2] - 1.0) < 1.0e-12); // on the equality
            std::vector<value_t> const bad{1.0, 0.0}; // not a multiple of ncols
            std::vector<value_t> x3{0.9, 0.0, 0.1};
            CHECK_THROWS_AS(
                qp_ls_solve(A, b, 3, E, e, C, d, lo, hi, x3, nullptr, 0, 1.0e-10, &bad),
                Solver_error);
            fmt::println("  a null space handed in gives the same answer ({} iterations)",
                         it1);
        }
        fmt::println("");
    }

    TEST_CASE("bvls_solve: the constrained optimum, not a clamped one")
    {
        fmt::println("bvls_solve: bounded-variable least squares vs every active set");

        value_t const inf = std::numeric_limits<value_t>::infinity();

        // 1. LOOSE BOUNDS ARE THE NEUTRAL VALUE: the answer is lstsq_solve's, exactly.
        {
            std::vector<value_t> const A{2.0, 1.0, 1.0, -3.0, 0.5, 2.0};
            std::vector<value_t> const b{1.0, 2.0};
            std::vector<value_t> const lo(3, -inf), hi(3, inf);
            auto const xu = lstsq_solve(A, b, 3);
            auto const xb = bvls_solve(A, b, 3, lo, hi);
            for (size_t j = 0; j < 3; ++j)
                CHECK(xb[j] == doctest::Approx(xu[j]).epsilon(1e-12));
            fmt::println("  unbounded: bvls == lstsq to 1e-12");
        }

        // 2. AGAINST EVERY ACTIVE SET. For n variables there are 3^n ways to call each
        //    one free, at its lower bound or at its upper bound; solving the free part
        //    of each and keeping the best FEASIBLE one is the constrained optimum by
        //    definition. A seeded sweep, so a failure is reproducible.
        auto brute = [&](std::vector<value_t> const& A, std::vector<value_t> const& b,
                         size_t n, std::vector<value_t> const& lo,
                         std::vector<value_t> const& hi) {
            size_t const m = b.size();
            auto resid = [&](std::vector<value_t> const& x) {
                value_t s2 = 0.0;
                for (size_t i = 0; i < m; ++i) {
                    value_t acc = -b[i];
                    for (size_t j = 0; j < n; ++j)
                        acc += A[i * n + j] * x[j];
                    s2 += acc * acc;
                }
                return s2;
            };
            value_t best = std::numeric_limits<value_t>::infinity();
            size_t combos = 1;
            for (size_t j = 0; j < n; ++j)
                combos *= 3;
            for (size_t k = 0; k < combos; ++k) {
                std::vector<value_t> x(n, 0.0);
                std::vector<size_t> fr;
                size_t t = k;
                bool ok = true;
                for (size_t j = 0; j < n; ++j, t /= 3) {
                    size_t const w = t % 3;
                    if (w == 0) fr.push_back(j);
                    else if (w == 1) {
                        if (lo[j] == -inf) {
                            ok = false;
                            break;
                        }
                        x[j] = lo[j];
                    }
                    else {
                        if (hi[j] == inf) {
                            ok = false;
                            break;
                        }
                        x[j] = hi[j];
                    }
                }
                if (!ok) continue;
                if (!fr.empty()) { // solve the free columns against what the rest leave
                    std::vector<value_t> Af(m * fr.size()), bf(m);
                    for (size_t i = 0; i < m; ++i) {
                        value_t held = 0.0;
                        for (size_t j = 0; j < n; ++j)
                            held += A[i * n + j] * x[j];
                        for (size_t c = 0; c < fr.size(); ++c)
                            held -= A[i * n + fr[c]] * x[fr[c]];
                        bf[i] = b[i] - held;
                        for (size_t c = 0; c < fr.size(); ++c)
                            Af[i * fr.size() + c] = A[i * n + fr[c]];
                    }
                    auto const xf = minnorm_solve(Af, bf, fr.size());
                    for (size_t c = 0; c < fr.size(); ++c)
                        x[fr[c]] = xf[c];
                }
                bool feasible = true;
                for (size_t j = 0; j < n; ++j)
                    if (x[j] < lo[j] - 1.0e-12 || x[j] > hi[j] + 1.0e-12)
                        feasible = false;
                if (feasible) best = std::min(best, resid(x));
            }
            return best;
        };

        std::mt19937 rng(20260920u); // seeded: a failure is reproducible
        std::uniform_real_distribution<value_t> u(-2.0, 2.0), w(0.1, 1.2);
        size_t bound_active = 0, worst_iters = 0;
        value_t worst_gap = 0.0;
        int const trials = 200;
        for (int t = 0; t < trials; ++t) {
            size_t const n = 2 + size_t(t % 3); // 2..4 variables
            size_t const m =
                1 + size_t((t / 3) % 4); // 1..4 rows: over- and under-determined
            std::vector<value_t> A(m * n), b(m), lo(n), hi(n);
            for (auto& v : A)
                v = u(rng);
            for (auto& v : b)
                v = u(rng);
            for (size_t j = 0; j < n; ++j) { // boxes tight enough to bind, often
                value_t const c = 0.25 * u(rng), r = w(rng);
                lo[j] = c - r;
                hi[j] = c + r;
            }
            size_t iters = 0;
            auto const x = bvls_solve(A, b, n, lo, hi, &iters);
            worst_iters = std::max(worst_iters, iters);
            // a cap this system cannot meet THROWS (it returned the point it stopped at
            // silently until 2026-09-24), with the count reported first
            if (iters > 1) {
                size_t it1 = 0;
                CHECK_THROWS_AS(bvls_solve(A, b, n, lo, hi, &it1, 1), Solver_error);
                CHECK(it1 == 1);
            }

            for (size_t j = 0; j < n; ++j) { // FEASIBLE, always
                CHECK(x[j] >= lo[j] - 1.0e-9);
                CHECK(x[j] <= hi[j] + 1.0e-9);
                if (std::abs(x[j] - lo[j]) < 1.0e-9 || std::abs(x[j] - hi[j]) < 1.0e-9)
                    ++bound_active;
            }
            value_t s2 = 0.0; // ... and OPTIMAL: its residual is the best of every set
            for (size_t i = 0; i < m; ++i) {
                value_t acc = -b[i];
                for (size_t j = 0; j < n; ++j)
                    acc += A[i * n + j] * x[j];
                s2 += acc * acc;
            }
            value_t const ref = brute(A, b, n, lo, hi);
            worst_gap = std::max(worst_gap, s2 - ref);
            CHECK(s2 <= ref + 1.0e-9);
        }
        CHECK(bound_active > 0); // the sweep really does reach its bounds
        fmt::println("  {} seeded systems, 2-4 variables x 1-4 rows: every answer "
                     "feasible, none worse than the best of all 3^n active sets "
                     "(worst excess {:.2e}); {} variables ended ON a bound; at most {} "
                     "iterations",
                     trials, worst_gap, bound_active, worst_iters);

        // 3. AND THE CLAMP IS NOT THE SAME ANSWER -- the case for having this at all.
        //    Measured over the SAME seeded sweep rather than on one hand-picked system,
        //    because a hand-picked one can happen to agree (the first attempt did).
        {
            std::mt19937 r2(20260920u);
            std::uniform_real_distribution<value_t> u2(-2.0, 2.0), w2(0.1, 1.2);
            value_t worst_excess = 0.0;
            int differed = 0;
            for (int t = 0; t < trials; ++t) {
                size_t const n = 2 + size_t(t % 3);
                size_t const m = 1 + size_t((t / 3) % 4);
                std::vector<value_t> A(m * n), b(m), lo(n), hi(n);
                for (auto& v : A)
                    v = u2(r2);
                for (auto& v : b)
                    v = u2(r2);
                for (size_t j = 0; j < n; ++j) {
                    value_t const c = 0.25 * u2(r2), rr = w2(r2);
                    lo[j] = c - rr;
                    hi[j] = c + rr;
                }
                auto res = [&](std::vector<value_t> const& x) {
                    value_t s2 = 0.0;
                    for (size_t i = 0; i < m; ++i) {
                        value_t acc = -b[i];
                        for (size_t j = 0; j < n; ++j)
                            acc += A[i * n + j] * x[j];
                        s2 += acc * acc;
                    }
                    return s2;
                };
                auto const xb = bvls_solve(A, b, n, lo, hi);
                auto xc = lstsq_solve(A, b, n); // solve, THEN cut
                for (size_t j = 0; j < n; ++j)
                    xc[j] = std::min(hi[j], std::max(lo[j], xc[j]));
                value_t const rb = res(xb), rc = res(xc);
                CHECK(rb <= rc + 1.0e-9); // the optimum is never worse than the clamp
                if (rc > rb + 1.0e-9) {
                    ++differed;
                    worst_excess = std::max(worst_excess, rc - rb);
                }
            }
            CHECK(differed > 0); // ... and it is STRICTLY better often enough to matter
            fmt::println("  solve-then-clamp is strictly worse on {} of {} systems, by "
                         "up to {:.3f} in residual^2 -- which is what a clamp costs and "
                         "why this exists",
                         differed, trials, worst_excess);
        }

        CHECK_THROWS_AS(bvls_solve(std::vector<value_t>{1.0}, std::vector<value_t>{1.0},
                                   1, std::vector<value_t>{2.0},
                                   std::vector<value_t>{1.0}),
                        Solver_error); // lo > hi
        fmt::println("");
    }

    TEST_CASE("bvls_solve: columns that depend on each other up to rounding")
    {
        // Pushes >= 0 on a line that are to add up to a force and a moment, the moment
        // partly about the line itself, which they cannot give. Seen from far away the
        // points leave their line by the rounding of their coordinates: the gradient
        // sees that, the solve drops it, and until 2026-12-25 a variable went on and off
        // its bound for ever (28 of these 1000 systems ran to max_iter and threw). The
        // reference: on the line itself two pushes always suffice, so it tries every
        // pair.
        fmt::println("bvls_solve: columns that depend on each other up to rounding");
        std::mt19937 rng(20261225u);
        std::uniform_real_distribution<value_t> u(-1.0, 1.0);
        value_t const inf = std::numeric_limits<value_t>::infinity();
        size_t const trials = 1000;
        value_t off = 0.0;
        for (size_t t = 0; t < trials; ++t) {
            CAPTURE(t);
            size_t const n = 3 + t % 6;
            value_t const away = std::pow(10.0, 2.0 + 2.0 * std::abs(u(rng))),
                          a = 3.0 * u(rng);
            std::vector<value_t> x(n), A(3 * n);
            for (size_t j = 0; j < n; ++j) {
                x[j] = 0.5 * u(rng);
                A[j] = (away + x[j]) - away;
                A[n + j] = (away + a * x[j]) - away;
                A[2 * n + j] = 1.0;
            }
            std::vector<value_t> const b{20.0 * u(rng), 20.0 * u(rng), 20.0 * u(rng)};
            auto const y = bvls_solve(A, b, n, std::vector<value_t>(n, 0.0),
                                      std::vector<value_t>(n, inf));
            auto left = [&](std::vector<value_t> const& N) { // |b - A N|, on the line
                std::array<value_t, 3> r{b[0], b[1], b[2]};
                for (size_t j = 0; j < n; ++j) {
                    r[0] -= x[j] * N[j];
                    r[1] -= a * x[j] * N[j];
                    r[2] -= N[j];
                }
                return std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
            };
            // along the line (1, a), of length s: columns (s x_j, 1), target (c, b_2)
            value_t const s = std::sqrt(1.0 + a * a), c = (b[0] + a * b[1]) / s;
            value_t best = left(std::vector<value_t>(n, 0.0));
            for (size_t i = 0; i < n; ++i)
                for (size_t j = i; j < n; ++j) {
                    std::vector<value_t> N(n, 0.0);
                    if (i == j) {
                        N[i] = (s * x[i] * c + b[2]) / (s * s * x[i] * x[i] + 1.0);
                    }
                    else {
                        N[i] = (c / s - x[j] * b[2]) / (x[i] - x[j]);
                        N[j] = b[2] - N[i];
                    }
                    if (N[i] >= 0.0 && N[j] >= 0.0) best = std::min(best, left(N));
                }
            for (value_t const v : y)
                CHECK(v >= 0.0);
            off = std::max(off, std::abs(left(y) - best));
        }
        CHECK(off < 1e-9);
        fmt::println(
            "  {} systems, 3 to 8 pushes 100 m to 10 km away: the best of every pair "
            "to {:.1e}",
            trials, off);
        fmt::println("");
    }

    TEST_CASE("qp_ls_solve: an active row dependent on the equalities does not cost a "
              "direction")
    {
        fmt::println(
            "qp_ls_solve: a box face numerically inside the equalities' row space");
        // x0 is fixed by an equality whose row leans 1e-13 out of the x0 axis, and the
        // box face x0 >= 1 is tight at the start -- the two rows are dependent at the
        // solver's rank tolerance (the face restricted to the equality's null space is
        // 1e-13 against rows of size 1). The objective pulls x1 and x2 to 5; nothing
        // constrains them, so the answer is (1, 5, 5). Judging the face's rank against
        // ITS OWN scale instead of the stack's counted it as independent, lost a free
        // direction, and stopped at a worse point with every multiplier "right" (a
        // symptom that hides well: with a sole on the ground, the load split between
        // its contact rows jumped from solve to solve while every acceleration stayed
        // unchanged).
        value_t const inf = std::numeric_limits<value_t>::infinity();
        std::vector<value_t> const A{1, 0, 0, 0, 1, 0, 0, 0, 1};
        std::vector<value_t> const b{1.0, 5.0, 5.0};
        std::vector<value_t> const E{1.0, 1.0e-13, 0.0};
        std::vector<value_t> const e{1.0};
        std::vector<value_t> const C, d;
        std::vector<value_t> const lo{1.0, -inf, -inf}, hi{inf, inf, inf};
        std::vector<value_t> x{1.0, 0.0, 0.0};
        size_t it = 0;
        qp_ls_solve(A, b, 3, E, e, C, d, lo, hi, x, &it);
        CHECK(x[0] == doctest::Approx(1.0).epsilon(1e-9));
        CHECK(x[1] == doctest::Approx(5.0).epsilon(1e-9));
        CHECK(x[2] == doctest::Approx(5.0).epsilon(1e-9));
        fmt::println("  x = ({:.6f}, {:.6f}, {:.6f}) in {} iterations", x[0], x[1], x[2],
                     it);
        fmt::println("");
    }

    TEST_CASE("qp_ls_solve: three instances that cycled at a degenerate vertex")
    {
        fmt::println("qp_ls_solve: instances from a lexicographic consumer that hit "
                     "max_iter");
        // Three instances a lexicographic consumer handed the solver on 2026-09-24,
        // each of which ran to its iteration cap and was returned silently -- true
        // cycles, the point not moving. Two defects, both in the step at a degenerate
        // vertex: the step's least squares judged A N's rank at A N's own scale (a
        // direction the level barely sees read as full rank; the step 2e16, blocked at
        // zero by the row just released), and a row released on a negative multiplier
        // re-blocking the very next step at zero length -- a lexicographic level's
        // objective is singular whenever it has fewer independent rows than the
        // freedom left, and the multiplier's sign then means nothing; such a row is
        // pinned until x moves. The gate: the iteration count bounded far below the
        // caps that were hit (520 / 660 / 700; measured 7 / 9 / 7 after the fixes),
        // the answer feasible for every row and box, and the objective never above the
        // start's. The x is printed, not asserted: a degenerate stop's point is a
        // property of the path.
        value_t const inf = std::numeric_limits<value_t>::infinity();
        struct instance {
            char const* note;
            bool optimal; // certified by the KKT oracle -- or a KNOWN non-optimal stop
            size_t n, q, p, r;
            std::vector<value_t> A, b, E, e, C, d, lo, hi, x;
        };
        std::vector<instance> const cases{
            {"one row in seven variables, six equalities, twelve rows -- the degenerate "
             "vertex: a row released on a multiplier of -2.05 re-blocked at zero length "
             "520 times",
             true,
             7,
             6,
             1,
             12,
             {0.38984533503991037, -1.0869123228235893, -0.38984533503898172,
              0.23346718095489591, -1.3793098313177086, -0.5490136140744013,
              2.017441405680009e-13},
             {799.80474293272255},
             {0.38679440703764589,
              0.21282902718464317,
              -0.38679440703756962,
              -0.20182514947710914,
              0.027823299564975562,
              -0.027764341048052019,
              0,
              0.21282902718495317,
              0.11710664370655087,
              -0.21282902718494956,
              -0.11105189072850234,
              0.015309440033471381,
              -0.015276998808902351,
              0,
              -0.3867944070374138,
              -0.21282902718498489,
              0.38679440703736967,
              0.20182514947714134,
              -0.02782329956554375,
              0.027764341047873793,
              0,
              -0.20182514947721,
              -0.11105189072847162,
              0.20182514947717978,
              0.10531018603260499,
              -0.014517897600330575,
              0.01448713368178689,
              0,
              0.027823299565776276,
              0.015309440032812368,
              -0.027823299565712552,
              -0.014517897600399409,
              0.0020014146651002084,
              -0.0019971735996615072,
              0,
              -0.027764341047823368,
              -0.015276998809119932,
              0.027764341047830484,
              0.014487133681798582,
              -0.0019971735997663465,
              0.0019929415207802876,
              0},
             {47.847152413708208, 26.327327170537764, -47.847152413625004,
              -24.966128031334751, 3.4417913773091682, -3.4344981043029965},
             {6.7141992782064808,    -17.570838675673404,   -6.0988789604632263,
              4.1280725461010732,    -22.640227947876262,   -8.8830563344499325,
              0.62192797576566561,   -6.7141992782064808,   17.570838675673404,
              6.0988789604632263,    -4.1280725461010732,   22.640227947876262,
              8.8830563344499325,    -0.62192797576566561,  -17.570838676304955,
              47.450393206113588,    16.806612015325385,    -10.743541131507646,
              60.817396517601274,    23.853359445142726,    0.34220847988113512,
              17.570838676304955,    -47.450393206113588,   -16.806612015325385,
              10.743541131507646,    -60.817396517601274,   -23.853359445142726,
              -0.34220847988113512,  -6.0988789604504019,   16.806612014690607,
              6.0502253093745662,    -3.760181734964207,    21.478017661242934,
              8.4359237290289837,    -0.62192797576559056,  6.0988789604504019,
              -16.806612014690607,   -6.0502253093745662,   3.760181734964207,
              -21.478017661242934,   -8.4359237290289837,   0.62192797576559056,
              4.1280725463269068,    -10.743541131727657,   -3.7601817351867162,
              2.631569870214455,     -13.862697332081805,   -5.4828505751933942,
              -0.32451530939504641,  -4.1280725463269068,   10.743541131727657,
              3.7601817351867162,    -2.631569870214455,    13.862697332081805,
              5.4828505751933942,    0.32451530939504641,   -22.640227948563059,
              60.817396517268364,    21.478017661939994,    -13.862697331723501,
              78.11223056439681,     30.621927480803087,    0.044737173186353736,
              22.640227948563059,    -60.817396517268364,   -21.478017661939994,
              13.862697331723501,    -78.11223056439681,    -30.621927480803087,
              -0.044737173186353736, -8.8830563347027436,   23.853359444967101,
              8.4359237292866673,    -5.4828505750425141,   30.621927480745359,
              12.115643561940125,    -0.044642373605254568, 8.8830563347027436,
              -23.853359444967101,   -8.4359237292866673,   5.4828505750425141,
              -30.621927480745359,   -12.115643561940125,   0.044642373605254568},
             {12292.51060087819, -13292.51060087819, -34569.992287181383,
              33569.992287181383, -12557.199333538701, 11557.199333538701,
              7590.274345248853, -8590.2743452488539, -44050.779425919041,
              43384.779425919041, -17929.246807323263, 17263.246807323263},
             {-inf, -inf, -inf, -inf, -inf, -inf, -inf},
             {inf, inf, inf, inf, inf, inf, inf},
             {-2016.059953380757, 4557.4011569032155, 2072.8657548432529,
              -3161.5397103098298, -3960.8420503310881, -4739.8554314901048,
              -288.53451286698896}},
            {"two rows in ten, a step of 2e16 along a direction the level barely saw -- "
             "660 iterations",
             true,
             10,
             2,
             2,
             20,
             {0.045708774399528383,    0.010698390481595517,    -0.021589219140434393,
              -0.0041044530598316736,  -0.0053442225067829967,  0.0047611535268402465,
              -0.0029244114272041922,  -0.0018941825828207067,  -7.6893669676175784e-05,
              -0.00023670179319863118, -0.028475381791517373,   0.012141351075460096,
              0.047702685981723759,    0.011865372971628268,    0.007503953936811629,
              -0.0020975046017005388,  -0.00025511934790719507, 0.0028801383588395995,
              0.00024510658808373387,  -7.3244521884172737e-05},
             {-674.93046687804565, 2416.2442232918993},
             {-0.063766781114249049,   -0.0044258586275163041,  0.23144921321704792,
              0.14933631541867831,     -0.014488988663207825,   0.0049950657535575088,
              -0.009293797481914506,   -0.00097429710124574134, -0.00027399956431664368,
              -0.00053205039936974469, 0.13954323539567198,     0.035353431702768293,
              -0.34065037877652632,    -0.23847312826353301,    0.021538968026440168,
              -0.0024565035461611572,  0.0095203545669964619,   0.0014683356430702879,
              0.00054761667539653157,  0.00038004447184680946},
             {450.64277116420226, 274.33869219629355},
             {0.40738332717474351,     0.067361367482486625,    -0.20360275615478673,
              -0.071461477306595078,   0.00096078740499203627,  -0.0085033281421647948,
              -0.0058027560991963821,  0.0069213486054706206,   4.6875247201032655e-05,
              -0.00018391319766798133, -0.40738332717474351,    -0.067361367482486625,
              0.20360275615478673,     0.071461477306595078,    -0.00096078740499203627,
              0.0085033281421647948,   0.0058027560991963821,   -0.0069213486054706206,
              -4.6875247201032655e-05, 0.00018391319766798133,  0.067361367484128243,
              0.14795696993697618,     -0.054401155645539545,   -0.016667769476565574,
              -0.0035972464577224412,  -0.00068564283055075467, -0.00018398880995895318,
              -0.00048398033730105776, -0.00013122456292935975, 5.7589849078780138e-05,
              -0.067361367484128243,   -0.14795696993697618,    0.054401155645539545,
              0.016667769476565574,    0.0035972464577224412,   0.00068564283055075467,
              0.00018398880995895318,  0.00048398033730105776,  0.00013122456292935975,
              -5.7589849078780138e-05, -0.20360275613192355,    -0.05440115563884447,
              0.6186029711953055,      0.20107049337493402,     -0.048932926561338068,
              0.011209170914560345,    -0.022073030947188776,   -0.0055722553322567481,
              -0.0011702490605061079,  -0.0010353612195920148,  0.20360275613192355,
              0.05440115563884447,     -0.6186029711953055,     -0.20107049337493402,
              0.048932926561338068,    -0.011209170914560345,   0.022073030947188776,
              0.0055722553322567481,   0.0011702490605061079,   0.0010353612195920148,
              -0.07146147729726951,    -0.016667769474310531,   0.20107049337642877,
              0.1002466733884928,      -0.013909125163296662,   0.0027934830826092101,
              -0.0066431547568627488,  -0.0012235157335156476,  -0.00033009919705652999,
              -0.00030884615123223809, 0.07146147729726951,     0.016667769474310531,
              -0.20107049337642877,    -0.1002466733884928,     0.013909125163296662,
              -0.0027934830826092101,  0.0066431547568627488,   0.0012235157335156476,
              0.00033009919705652999,  0.00030884615123223809,  0.00096078740216568612,
              -0.0035972464591909432,  -0.04893292655737521,    -0.01390912516248456,
              0.057315061871189565,    0.0017433571047419775,   0.01695110127587791,
              -0.001130403038498075,   0.0019401506752943591,   -8.0716761788470579e-05,
              -0.00096078740216568612, 0.0035972464591909432,   0.04893292655737521,
              0.01390912516248456,     -0.057315061871189565,   -0.0017433571047419775,
              -0.01695110127587791,    0.001130403038498075,    -0.0019401506752943591,
              8.0716761788470579e-05,  -0.0085033281404358219,  -0.00068564283019028238,
              0.011209170913007271,    0.0027934830818659518,   0.0017433571049802429,
              0.018410588987473612,    0.00063118101441003011,  -0.0022584593147172249,
              3.7287148456920487e-05,  -0.00012349047531054716, 0.0085033281404358219,
              0.00068564283019028238,  -0.011209170913007271,   -0.0027934830818659518,
              -0.0017433571049802429,  -0.018410588987473612,   -0.00063118101441003011,
              0.0022584593147172249,   -3.7287148456920487e-05, 0.00012349047531054716,
              -0.0058027561001721571,  -0.00018398881029366875, -0.022073030945797312,
              -0.0066431547564819692,  0.016951101276031177,    0.00063118101437654821,
              0.012431497031090378,    -0.00013706371934026402, 0.00066565883509689871,
              -6.2019391074960898e-05, 0.0058027561001721571,   0.00018398881029366875,
              0.022073030945797312,    0.0066431547564819692,   -0.016951101276031177,
              -0.00063118101437654821, -0.012431497031090378,   0.00013706371934026402,
              -0.00066565883509689871, 6.2019391074960898e-05,  0.0069213486048139228,
              -0.0004839803377738078,  -0.0055722553323817731,  -0.0012235157334175959,
              -0.001130403038682258,   -0.002258459314768839,   -0.0001370637193714956,
              0.013026539205061484,    -3.0753076454651029e-05, 0.00068510320768839996,
              -0.0069213486048139228,  0.0004839803377738078,   0.0055722553323817731,
              0.0012235157334175959,   0.001130403038682258,    0.002258459314768839,
              0.0001370637193714956,   -0.013026539205061484,   3.0753076454651029e-05,
              -0.00068510320768839996, 4.6875247130000838e-05,  -0.0001312245629632502,
              -0.0011702490603566374,  -0.00033009919702888592, 0.0019401506753001332,
              3.7287148450715564e-05,  0.00066565883509334069,  -3.0753076449568554e-05,
              0.00039421297095647924,  -1.1565994673434841e-06, -4.6875247130000838e-05,
              0.0001312245629632502,   0.0011702490603566374,   0.00033009919702888592,
              -0.0019401506753001332,  -3.7287148450715564e-05, -0.00066565883509334069,
              3.0753076449568554e-05,  -0.00039421297095647924, 1.1565994673434841e-06,
              -0.00018391319767009566, 5.7589849078533401e-05,  -0.0010353612196381111,
              -0.00030884615123650291, -8.071676178912247e-05,  -0.00012349047531549467,
              -6.2019391073972973e-05, 0.00068510320768829772,  -1.1565994672644584e-06,
              0.00039347919005606975,  0.00018391319767009566,  -5.7589849078533401e-05,
              0.0010353612196381111,   0.00030884615123650291,  8.071676178912247e-05,
              0.00012349047531549467,  6.2019391073972973e-05,  -0.00068510320768829772,
              1.1565994672644584e-06,  -0.00039347919005606975},
             {4986.7764521551871,  -5986.7764521551871, -1441.6212970721699,
              441.62129707216991,  -2342.3935600885898, 1342.39356008859,
              -733.26925643317907, -266.73074356682093, -842.05849545551473,
              -157.94150454448533, 530.12105276893567,  -1530.1210527689357,
              -879.67004582586833, -120.32995417413161, 9149.179500763883,
              -10149.179500763883, -436.17899130114648, -563.82100869885346,
              -770.09590290561573, -229.90409709438433},
             {-inf, -inf, -inf, -inf, -inf, -inf, -inf, -inf, -inf, -inf},
             {inf, inf, inf, inf, inf, inf, inf, inf, inf, inf},
             {2989.5912686633019, -283.06596181621569, 2794.7710732972378,
              -944.13148113080729, -4258.724743985118, 116669.5713742853,
              30676.468619336534, 767558.42432190024, -208540.71192219891,
              -874890.98763292818}},
            {"one row in ten, four equalities -- two near-dependent tight rows swapping, "
             "700 iterations",
             true,
             10,
             4,
             1,
             20,
             {-0.23148050774870493, -0.04716065146884893, -0.42717204717398494,
              -0.13812544008453101, -0.03887845775249444, -0.0068757767653958206,
              -0.0041970842707130321, -0.0044591269699904958, -0.0009678293707748671,
              -0.00052390671176092037},
             {28410.559344871683},
             {0.0050892491735549583,   -0.010669522803502713,  0.059127932967653819,
              0.033580440114302335,    -0.014415560898691157,  7.7805727987341976e-05,
              -0.0035787471038296816,  7.9943858274315473e-05, -0.00015363508111943328,
              -4.8461100841389854e-05, 0.15671108327992139,    0.017341157989692338,
              -0.42739001269038784,    -0.28381995902334334,   0.032210527005651968,
              -0.0069470260769658688,  0.0015719642379657319,  -0.0003804876378259702,
              0.00094074521300932415,  0.00010128350283545542, 0.037855610976709732,
              -0.0039938722964995843,  -0.021956596074653157,  -0.0054899701919268098,
              -0.0089122655004006193,  0.0010510807192665378,  -0.002984644459605518,
              0.00071113898153425876,  -1.663759638451471e-05, 2.569856398410853e-05,
              -0.025461767635223814,   -0.019773804357077145,  0.023419873054074836,
              0.0031576705343691678,   0.001613568510748791,   -0.012358193815379887,
              -0.0017310992232438104,  -0.0038897760898634779, 0.00017907315090603395,
              -0.00031102585410880938},
             {14941.730182803698, -19430.538621647702, 11103.20259209588,
              2362.6322094099155},
             {0.39977550333115008,     0.037883900304995707,    -0.21909668368664934,
              -0.07425376797281015,    -0.0086867594216956563,  -0.0080465942021062421,
              0.0020492627295790426,   -0.0045492047080683135,  -0.00052880125520873031,
              -0.00041416781675891154, -0.39977550333115008,    -0.037883900304995707,
              0.21909668368664934,     0.07425376797281015,     0.0086867594216956563,
              0.0080465942021062421,   -0.0020492627295790426,  0.0045492047080683135,
              0.00052880125520873031,  0.00041416781675891154,  0.037883900290043841,
              0.1458079518921912,      -0.015693320058927266,   -0.007500148913265974,
              -0.0024981684361799318,  -0.0076075678404826427,  -0.0016168987568019259,
              -0.0024979259671818097,  4.2416929548594823e-05,  -0.00021378741348091672,
              -0.037883900290043841,   -0.1458079518921912,     0.015693320058927266,
              0.007500148913265974,    0.0024981684361799318,   0.0076075678404826427,
              0.0016168987568019259,   0.0024979259671818097,   -4.2416929548594823e-05,
              0.00021378741348091672,  -0.21909668369932037,    -0.015693320078705872,
              0.66846225999373354,     0.21355377130485204,     -0.057707413212005586,
              0.020773870336589353,    -0.0026765229918564795,  0.0037744231450758214,
              -0.0016689620596387973,  7.3068733042644014e-05,  0.21909668369932037,
              0.015693320078705872,    -0.66846225999373354,    -0.21355377130485204,
              0.057707413212005586,    -0.020773870336589353,   0.0026765229918564795,
              -0.0037744231450758214,  0.0016689620596387973,   -7.3068733042644014e-05,
              -0.074253767974313975,   -0.007500148913960788,   0.21355377130581274,
              0.10323179983015118,     -0.017309961775259067,   0.0046739247209376684,
              -0.00091569641687392104, 0.00058557425401775339,  -0.00049530681860684197,
              -2.2934259211547322e-05, 0.074253767974313975,    0.007500148913960788,
              -0.21355377130581274,    -0.10323179983015118,    0.017309961775259067,
              -0.0046739247209376684,  0.00091569641687392104,  -0.00058557425401775339,
              0.00049530681860684197,  2.2934259211547322e-05,  -0.0086867594318294234,
              -0.002498168437417177,   -0.057707413209014333,   -0.017309961775085612,
              0.05048182791353429,     0.001977360133154134,    0.014392371195150465,
              0.00048865578163898211,  0.00069004872544152593,  1.1375459928939562e-05,
              0.0086867594318294234,   0.002498168437417177,    0.057707413209014333,
              0.017309961775085612,    -0.05048182791353429,    -0.001977360133154134,
              -0.014392371195150465,   -0.00048865578163898211, -0.00069004872544152593,
              -1.1375459928939562e-05, -0.0080465941949959246,  -0.0076075678385534376,
              0.020773870329186764,    0.004673924719512999,    0.0019773601330580997,
              0.084590262322372448,    -0.00054343808064370529, 0.031706513002610563,
              0.00010175146686142573,  0.0028394578330760193,   0.0080465941949959246,
              0.0076075678385534376,   -0.020773870329186764,   -0.004673924719512999,
              -0.0019773601330580997,  -0.084590262322372448,   0.00054343808064370529,
              -0.031706513002610563,   -0.00010175146686142573, -0.0028394578330760193,
              0.002049262726522168,    -0.0016168987566142032,  -0.0026765229914004424,
              -0.00091569641719441001, 0.014392371195324383,    -0.00054343808078594394,
              0.011225712948328637,    -0.00013720981247745923, -0.00021385958148184951,
              -1.4967576407667721e-05, -0.002049262726522168,   0.0016168987566142032,
              0.0026765229914004424,   0.00091569641719441001,  -0.014392371195324383,
              0.00054343808078594394,  -0.011225712948328637,   0.00013720981247745923,
              0.00021385958148184951,  1.4967576407667721e-05,  -0.0045492047067439024,
              -0.002497925966294513,   0.0037744231426413695,   0.00058557425364669301,
              0.00048865578175316183,  0.031706513002613811,    -0.00013720981241683984,
              0.014769194571577446,    2.4227490037062019e-05,  0.0015651059811973842,
              0.0045492047067439024,   0.002497925966294513,    -0.0037744231426413695,
              -0.00058557425364669301, -0.00048865578175316183, -0.031706513002613811,
              0.00013720981241683984,  -0.014769194571577446,   -2.4227490037062019e-05,
              -0.0015651059811973842,  -0.00052880125526940671, 4.2416929519943873e-05,
              -0.001668962059696947,   -0.00049530681861962938, 0.00069004872544741749,
              0.00010175146686811526,  -0.00021385958148367287, 2.4227490034842291e-05,
              0.00039243603990902852,  1.3810616242895751e-06,  0.00052880125526940671,
              -4.2416929519943873e-05, 0.001668962059696947,    0.00049530681861962938,
              -0.00069004872544741749, -0.00010175146686811526, 0.00021385958148367287,
              -2.4227490034842291e-05, -0.00039243603990902852, -1.3810616242895751e-06,
              -0.00041416781667167273, -0.00021378741340428368, 7.3068732860507833e-05,
              -2.2934259232673631e-05, 1.1375459938030684e-05,  0.0028394578330763996,
              -1.496757640181839e-05,  0.0015651059811973079,   1.3810616243772055e-06,
              0.00039410886132984735,  0.00041416781667167273,  0.00021378741340428368,
              -7.3068732860507833e-05, 2.2934259232673631e-05,  -1.1375459938030684e-05,
              -0.0028394578330763996,  1.496757640181839e-05,   -0.0015651059811973079,
              -1.3810616243772055e-06, -0.00039410886132984735},
             {4989.7204522348602,  -5989.7204522348602, 3276.8356492576427,
              -4276.8356492576422, 33449.373063940744,  -34449.373063940744,
              10013.197371839529,  -11013.197371839529, -56847.700998530236,
              55847.700998530236,  872.45490328728647,  -1872.4549032872865,
              -33011.364127830951, 32011.364127830948,  -505.76434719904904,
              -494.23565280095096, 156.57649890946914,  -1156.5764989094691,
              -673.05536676424754, -326.94463323575241},
             {-inf, -inf, -inf, -inf, -inf, -inf, -inf, -inf, -inf, -inf},
             {inf, inf, inf, inf, inf, inf, inf, inf, inf, inf},
             {14396.709110728343, -4702.4777184251852, 770.10216755068677,
              6478.4369573289569, -457802.62835092784, 233264.13400461801,
              -2262815.3433298939, -761701.06837676954, -18693.605608417321,
              2114030.5185981388}}};
        for (auto const& c : cases) {
            std::vector<value_t> x = c.x;
            size_t it = 0;
            auto res = [&](std::vector<value_t> const& xx) {
                value_t s = 0.0;
                for (size_t i = 0; i < c.p; ++i) {
                    value_t r = -c.b[i];
                    for (size_t j = 0; j < c.n; ++j)
                        r += c.A[i * c.n + j] * xx[j];
                    s += r * r;
                }
                return std::sqrt(s);
            };
            value_t const r0 = res(x);
            qp_ls_solve(c.A, c.b, c.n, c.E, c.e, c.C, c.d, c.lo, c.hi, x, &it);
            value_t const r1 = res(x);
            value_t scale = 1.0;
            for (auto v : x)
                scale = std::max(scale, std::abs(v));
            CHECK(it <= 40);
            CHECK(r1 <= r0 + 1.0e-9 * (1.0 + r0));
            // ... and OPTIMAL, by the KKT certificate -- which is what the iteration
            // bound and the feasibility cannot say about a stop with pinned rows. The
            // first instance was the KNOWN exception until 2026-10-02, pinned as
            // failing at 23 % off its KKT and blamed on the pins. Its cause was E's
            // rank: a projector of rank 1 whose second pivot sat at 1.3e-12 of the
            // first, counted as a second equality at the 1e-12 the null space was
            // taken at. Judged at the solver's own tolerance it has rank 1, and the
            // instance goes from |Ax - b| 19.99 to 1e-13 in five iterations -- in two
            // since the solver stops where the objective is met (2026-12-20).
            qp_gate::problem const P{c.n, c.A, c.b, c.E, c.e, c.C, c.d, c.lo, c.hi};
            value_t const cert = qp_gate::kkt_residual(P, x);
            CHECK(c.optimal); // no instance is a known non-optimal stop any more
            CHECK(cert <= 1.0e-7);
            for (size_t i = 0; i < c.q; ++i) {
                value_t s = -c.e[i];
                for (size_t j = 0; j < c.n; ++j)
                    s += c.E[i * c.n + j] * x[j];
                CHECK(std::abs(s) <= 1.0e-6 * scale);
            }
            for (size_t i = 0; i < c.r; ++i) {
                value_t s = -c.d[i];
                for (size_t j = 0; j < c.n; ++j)
                    s += c.C[i * c.n + j] * x[j];
                CHECK(s >= -1.0e-6 * scale);
            }
            for (size_t j = 0; j < c.n; ++j) {
                CHECK(x[j] >= c.lo[j] - 1.0e-6 * scale);
                CHECK(x[j] <= c.hi[j] + 1.0e-6 * scale);
            }
            fmt::println(
                "  n {} q {} p {} r {}: {} iterations, |Ax - b| {:.6g} -> {:.6g}, "
                "max|x| {:.4g}, KKT residual {:.1e} ({})",
                c.n, c.q, c.p, c.r, it, r0, r1, scale, cert, c.note);
            // ... and a cap the instance cannot meet THROWS instead of returning the
            // point it stopped at, as these did before, with the count reported first
            if (it >= 2) { // (a cap of the count it reports allows one pass too few)
                std::vector<value_t> x2 = c.x;
                size_t it2 = 0;
                CHECK_THROWS_AS(qp_ls_solve(c.A, c.b, c.n, c.E, c.e, c.C, c.d, c.lo, c.hi,
                                            x2, &it2, 2),
                                Solver_error);
                CHECK(it2 == 2);
            }
        }
        fmt::println("");
    }

    TEST_CASE("qp_ls_solve: two instances that crept at a nearly degenerate vertex")
    {
        fmt::println("qp_ls_solve: two instances from a lexicographic consumer that ran "
                     "into the cap of the time");
        // Two instances a lexicographic consumer handed the solver on 2026-12-11 (data in
        // ga_qp_crawl_instances.hpp), each of which threw at the cap of the time, 20 * (n
        // + q + r + 1) = 1660 -- not cycles: the objective fell monotonically, by steps
        // of 1e-4 against an x of 6e3. Two mechanisms. The SECOND instance: the ratio
        // test judged "approaching" against a bare tol, so a long step running along a
        // face blocked at zero length -- 2650 times, a . p of -1e-10 to -1e-7 against
        // terms of 3 to 1.6e3 for |p| about 2e3, i.e. rounding -- 14036 iterations;
        // judged against the dot product's terms, 57 at -O2 and 131 at -O3 (the path, not
        // the answer, depends on the rounding), the same optimum. The FIRST: a released
        // row truly almost tangent to the freed direction (cos 2e-6), its multiplier a
        // ratio of two small numbers -- it creeps whatever the test, 3344 iterations with
        // FMA (below), and the default cap is 100 * (n + q + r + 1) since. The
        // gate: no throw at the default cap, the second within 1000 iterations, the
        // answer feasible and AT the optimum. The first's count is printed, not bounded:
        // a creep's length is a property of the path.
        //
        // The first's optimum is CERTIFIED (2026-12-13): every working set of its ten
        // nearly active rows solved in 60-digit arithmetic, exactly one primal and dual
        // feasible -- the vertex of rows 0, 36, 38, 40, 42, 48, 49, 50 and 51 of C,
        // objective 1.0019017830709e+08, multipliers up to 1.9e13 (summing to 4.65e13:
        // the nine rows are nearly dependent, smallest singular value 3e-10). The path
        // depends on whether a * b + c is contracted into one FMA, and three were
        // measured over sixteen builds: 3344 iterations (clang at -O2 and up on arm64),
        // 388 (clang at -O0 and -O1, GCC at -O2 and up), 230 (no contraction: x86-64,
        // or -ffp-contract=off). Every one ends ON that vertex, its rows violated by
        // 7e-12 to 6.4e-11 -- inside the solver's tolerance -- which the multipliers
        // turn into 4.2e-6 to 3.1e-5 of the objective BELOW the optimum. So the
        // objective is checked in a band of 1e-4 on both sides of the optimum, and the
        // vertex by its rows, to 1e-9: the start lies 1.3e-7 above the optimum, inside
        // any band the paths fit in, but 135 off the vertex's rows -- which is checked
        // too. (Until 2026-12-13 the reference was the first path's own end point,
        // below the optimum, and the builds without contraction failed against it.)
        // The second's optimum is the same on all sixteen builds to 14 digits (29 to
        // 131 iterations), so its band is 1e-9; its vertex is not certified.
        //
        // THE FIRST IS SOLVED AT tol = 1e-12 HERE (2026-12-24). Its vertex exists only
        // for data exact to better than 3e-10, the nine rows' smallest singular value,
        // and since then the working set's rank is judged at `tol`: at the default 1e-10
        // the nine rows are eight, which is the next test case
        struct expect {
            qp_crawl::instance (*make)();
            double tol;
            size_t max_iters; // 0: the default cap
            value_t optimum;
            value_t band;                    // |objective - optimum| <= band * optimum
            std::vector<size_t> vertex_rows; // rows of C active at the optimum
        };
        std::vector<expect> const cases{{qp_crawl::instance_1,
                                         1.0e-12,
                                         0,
                                         value_t(1.0019017830709e+08),
                                         value_t(1.0e-4),
                                         {0, 36, 38, 40, 42, 48, 49, 50, 51}},
                                        {qp_crawl::instance_2,
                                         1.0e-10,
                                         1000,
                                         value_t(1.3567088994387e+05),
                                         value_t(1.0e-9),
                                         {}}};
        size_t k = 0;
        for (auto const& c : cases) {
            ++k;
            auto const in = c.make();
            size_t const n = in.n;
            std::vector<value_t> x = in.x0;
            size_t it = 0;
            bool threw = false;
            try {
                qp_ls_solve(in.A, in.b, n, in.E, in.e, in.C, in.d, in.lo, in.hi, x, &it,
                            0, c.tol, &in.null_E);
            }
            catch (Solver_error const&) {
                threw = true;
            }
            auto objective = [&](std::vector<value_t> const& v) {
                value_t o = 0.0;
                for (size_t i = 0; i < in.b.size(); ++i) {
                    value_t s = -in.b[i];
                    for (size_t j = 0; j < n; ++j)
                        s += in.A[i * n + j] * v[j];
                    o += s * s;
                }
                return o;
            };
            value_t eq = 0.0, worst = 0.0;
            for (size_t i = 0; i < in.e.size(); ++i) {
                value_t s = -in.e[i];
                for (size_t j = 0; j < n; ++j)
                    s += in.E[i * n + j] * x[j];
                eq = std::max(eq, std::abs(s));
            }
            for (size_t i = 0; i < in.d.size(); ++i) {
                value_t s = -in.d[i];
                for (size_t j = 0; j < n; ++j)
                    s += in.C[i * n + j] * x[j];
                worst = std::min(worst, s);
            }
            // the largest |C_i v - d_i| over the optimum's rows: 0 at its vertex
            auto off_vertex = [&](std::vector<value_t> const& v) {
                value_t m = 0.0;
                for (size_t i : c.vertex_rows) {
                    value_t s = -in.d[i];
                    for (size_t j = 0; j < n; ++j)
                        s += in.C[i * n + j] * v[j];
                    m = std::max(m, std::abs(s));
                }
                return m;
            };
            value_t const obj = objective(x), obj0 = objective(in.x0);
            value_t const gap = (obj - c.optimum) / c.optimum;
            fmt::println("    instance {}: {} iterations{}, objective {:.10e} (start "
                         "{:.10e}), relative to the optimum {:.1e}, |E x - e| {:.1e}, "
                         "worst row {:.1e}, off the vertex {:.1e} (start {:.1e})",
                         k, it, threw ? " -- THREW" : "", obj, obj0, gap, eq, worst,
                         off_vertex(x), off_vertex(in.x0));
            CAPTURE(k);
            CHECK(!threw);
            if (c.max_iters > 0) CHECK(it <= c.max_iters);
            CHECK(obj <= obj0);
            CHECK(std::abs(gap) <= c.band); // measured -3.1e-5 .. -4.2e-6 / 2e-14
            CHECK(eq < 1.0e-8);             // measured 1.8e-11 / 2.3e-9
            CHECK(worst > -1.0e-6); // measured -6.4e-11 / -5.2e-8, rows of terms ~10
            if (!c.vertex_rows.empty()) {
                CHECK(off_vertex(x) <= 1.0e-9); // measured 7.1e-12 .. 6.4e-11
                // the check sees a solve that stopped short: the start is feasible and
                // inside the objective's band, but not on the vertex
                CHECK(std::abs((obj0 - c.optimum) / c.optimum) <= c.band);
                CHECK(off_vertex(in.x0) > 1.0); // measured 135
            }
        }
    }

    TEST_CASE("qp_ls_solve: tol says how exact the data is -- nine rows that are eight")
    {
        fmt::println("qp_ls_solve: a vertex that exists only below the tolerance");
        // The first crept instance again, at the default tol = 1e-10. The nine rows of
        // its certified vertex are dependent to 3e-10 of their size, and an error of
        // 1e-10 in a right-hand side moves the optimum by its multipliers, up to 1.9e13,
        // times that: at the tolerance the caller states, the program does not say which
        // side of the ninth row it means. Until 2026-12-24 the working set's rank was
        // judged at 1e-12 whatever `tol` was, and the solver crept to that vertex, 236 to
        // 3350 iterations depending on the build's rounding, and could not certify it.
        // Judged at `tol` it holds eight of the nine rows and leaves the ninth by an
        // amount the test of a start allows, for an objective 60 % lower.
        //
        // The gate: a few iterations, the stop certified, every row within that test's
        // 100 tol of |x|, and an objective below the vertex's -- the falsifier: with the
        // rank at 1e-12 all but the third fail
        auto const in = qp_crawl::instance_1();
        size_t const n = in.n;
        std::vector<value_t> x = in.x0;
        size_t it = 0;
        bool certified = false;
        qp_ls_solve(in.A, in.b, n, in.E, in.e, in.C, in.d, in.lo, in.hi, x, &it, 0,
                    1.0e-10, &in.null_E, &certified);
        qp_gate::problem const P{n, in.A, in.b, in.E, in.e, in.C, in.d, in.lo, in.hi};
        value_t const obj = qp_gate::resid2(P, x), vertex = value_t(1.0019017830709e+08);
        value_t scale = 1.0;
        for (auto v : x)
            scale = std::max(scale, std::abs(v));
        fmt::println("    {} iterations, certified {}, objective {:.4e} (the vertex "
                     "{:.4e}), max|x| {:.4g}, rows within 1e-8 of it {}",
                     it, certified, obj, vertex, scale,
                     qp_gate::feasible(P, x, 1.0e-8 * scale));
        CHECK(it <= 40); // measured 7
        CHECK(certified);
        CHECK(qp_gate::feasible(P, x, 1.0e-8 * scale));
        CHECK(obj < 0.5 * vertex); // measured 0.403
        fmt::println("");
    }

    TEST_CASE("qp_ls_solve: dependent rows as computed -- fixed by the equalities, or a "
              "limit without room")
    {
        fmt::println("qp_ls_solve: rows dependent up to the rounding of their data");
        // A row whose normal lies in the equalities' row space is constant on E x = e: it
        // cannot block a step, and it cannot hold a multiplier. In floating point its
        // part in the null space is not zero but E's rounding over E's smallest singular
        // value, and until 2026-12-24 that remainder counted as a direction of its own
        // in the working set. Judged at `tol`, the row stays active and counts for none.
        // First the instance that showed it (ga_qp_fixed_rows_instance.hpp), at a cap
        // 1000 times what it needs now; the point x_opt there is feasible with a zero
        // objective, so the optimum is known. The solver before the rule threw at this
        // cap, and with a cap it could not reach it stopped at |A x - b| = 139 after
        // 93369 iterations
        {
            auto const in = qp_fixed_rows::instance_1();
            size_t const n = in.n;
            qp_gate::problem const P{n, in.A, in.b, in.E, in.e, in.C, in.d, in.lo, in.hi};
            std::vector<value_t> x = in.x0;
            size_t it = 0;
            bool threw = false, certified = false;
            try {
                qp_ls_solve(in.A, in.b, n, in.E, in.e, in.C, in.d, in.lo, in.hi, x, &it,
                            0, 1.0e-10, &in.null_E, &certified);
            }
            catch (Solver_error const&) {
                threw = true;
            }
            value_t scale = 1.0;
            for (auto v : x)
                scale = std::max(scale, std::abs(v));
            value_t const r0 = std::sqrt(qp_gate::resid2(P, in.x0)),
                          r1 = std::sqrt(qp_gate::resid2(P, x)),
                          ro = std::sqrt(qp_gate::resid2(P, in.x_opt));
            fmt::println("    the instance: {} iterations{}, |A x - b| {:.4g} -> {:.1e} "
                         "(the known optimum {:.1e}), max|x| {:.4g}, certified {}",
                         it, threw ? " -- THREW" : "", r0, r1, ro, scale, certified);
            CHECK(!threw);
            CHECK(it <= 40); // measured 7
            CHECK(certified);
            CHECK(ro <= 1.0e-6); // (the reference: feasible, and nothing left)
            CHECK(qp_gate::feasible(P, in.x_opt, 1.0e-8 * scale));
            CHECK(r1 <= 1.0e-9 * r0); // measured 3e-13 of 228
            CHECK(qp_gate::feasible(P, x, 1.0e-8 * scale));
        }
        // Then 600 seeded programs built that way, each AT a degenerate vertex: 8 to 11
        // variables, 2 to 4 equalities, one of them weak (a thousandth of the others), 14
        // to 21 rows of which most are tight at the start. Rows 0 and 3 are multiples of
        // the weak equality, 1 and 2 the two faces of a limit that leaves no room, and
        // those three relations hold to 3e-11 -- the noise a computed row carries. THE
        // ORACLE IS THE EXACT PROGRAM: the same one with the relations exact, where rows
        // 0 and 3 are constant and left out. The answer has to be an optimum of that, by
        // the KKT certificate. The solver before the rule misses it on 157 of the 600 and
        // cannot certify 73 of its stops
        std::mt19937 rng(20261224u);
        std::uniform_real_distribution<double> u(-2.0, 2.0);
        std::uniform_int_distribution<int> ui(-2, 2);
        size_t systems = 0, threw = 0, unproven = 0, infeasible = 0, wrong = 0,
               max_iters = 0;
        value_t worst_cert = 0.0;
        for (size_t s = 0; s < 600; ++s) {
            size_t const n = 8 + s % 4, q = 2 + (s / 3) % 3, p = 1 + (s / 9) % 3,
                         r = 14 + (s / 18) % 8;
            bool const ints = (s / 72) % 2; // small integers: many exact dependencies
            auto rnd = [&]() { return value_t(ints ? double(ui(rng)) : u(rng)); };
            auto noise = [&]() { return value_t(1.5e-11 * u(rng)); };
            value_t const inf = std::numeric_limits<value_t>::infinity();
            qp_gate::problem P; // the exact program
            P.n = n;
            P.A.resize(p * n);
            P.b.resize(p);
            P.E.resize(q * n);
            P.e.assign(q, 0.0);
            P.C.resize(r * n);
            P.d.assign(r, 0.0);
            P.lo.assign(n, -inf);
            P.hi.assign(n, inf);
            for (auto& v : P.A)
                v = rnd();
            for (auto& v : P.b)
                v = value_t(5.0 * u(rng));
            for (auto& v : P.E)
                v = rnd();
            for (auto& v : P.C)
                v = rnd();
            std::vector<value_t> xf(n);
            for (auto& v : xf)
                v = rnd();
            for (size_t j = 0; j < n; ++j) {
                P.E[j] *= value_t(1.0e-3);
                P.C[j] = P.E[j] * value_t(1500.0);
                P.C[3 * n + j] = P.E[j] * value_t(-900.0);
                P.C[n + j] = -P.C[2 * n + j];
            }
            auto Q = P; // the program as computed: the relations to 3e-11
            for (size_t j = 0; j < n; ++j) {
                Q.C[j] += noise();
                Q.C[3 * n + j] += noise();
                Q.C[n + j] += noise();
            }
            for (size_t i = 0; i < q; ++i)
                for (size_t j = 0; j < n; ++j)
                    P.e[i] += P.E[i * n + j] * xf[j];
            Q.e = P.e;
            for (size_t i = 0; i < r; ++i) {
                for (size_t j = 0; j < n; ++j) {
                    P.d[i] += P.C[i * n + j] * xf[j];
                    Q.d[i] += Q.C[i * n + j] * xf[j];
                }
                if (i == r - 1) { // (the last row has room)
                    P.d[i] -= value_t(0.5);
                    Q.d[i] -= value_t(0.5);
                }
            }
            for (size_t i : {size_t(3), size_t(0)}) { // constant on E x = e
                P.C.erase(P.C.begin() + std::ptrdiff_t(i * n),
                          P.C.begin() + std::ptrdiff_t((i + 1) * n));
                P.d.erase(P.d.begin() + std::ptrdiff_t(i));
            }
            std::vector<value_t> x = xf;
            size_t it = 0;
            bool certified = false;
            ++systems;
            try {
                qp_ls_solve(Q.A, Q.b, n, Q.E, Q.e, Q.C, Q.d, Q.lo, Q.hi, x, &it, 0,
                            1.0e-10, nullptr, &certified);
            }
            catch (Solver_error const&) {
                ++threw;
                continue;
            }
            max_iters = std::max(max_iters, it);
            value_t scale = 1.0;
            for (auto v : x)
                scale = std::max(scale, std::abs(v));
            if (!certified) ++unproven;
            if (!qp_gate::feasible(P, x, 1.0e-8 * scale)) ++infeasible;
            value_t const cert = qp_gate::kkt_residual(P, x);
            worst_cert = std::max(worst_cert, cert);
            if (cert > 1.0e-7) ++wrong;
        }
        fmt::println(
            "    {} seeded programs: {} threw, {} not certified, {} infeasible, "
            "{} not an optimum of the exact program (worst KKT residual {:.1e}), "
            "at most {} iterations",
            systems, threw, unproven, infeasible, wrong, worst_cert, max_iters);
        CHECK(threw == 0);
        CHECK(unproven == 0);
        CHECK(infeasible == 0);
        CHECK(wrong == 0);
        fmt::println("");
    }

    TEST_CASE("qp_ls_solve: a start a little off a row's face keeps the equalities")
    {
        // The test of a start lets a row be violated by 100 tol, since the answer of one
        // solve is the start of the next. Where such a row blocked the first step, x was
        // moved onto its face along the row's normal, by the offset over |a|: off the
        // equalities and the other active rows, and the shorter the row the farther --
        // until the next solve refused the point (2026-12-24, a consumer's instance).
        // The row keeps its offset now. By hand first: least (x + 10)^2 on x + y = 1
        // under 0.05 x >= 0, from x = -1e-7, which violates the row by 5e-9 (50 tol)
        {
            std::vector<value_t> const A{1.0, 0.0}, b{-10.0}, E{1.0, 1.0}, e{1.0},
                C{0.05, 0.0}, d{0.0}, open{-1.0e30, -1.0e30}, up{1.0e30, 1.0e30};
            std::vector<value_t> x{-1.0e-7, 1.0 + 1.0e-7};
            qp_ls_solve(A, b, 2, E, e, C, d, open, up, x);
            CHECK(std::abs(x[0] + x[1] - 1.0) <= 1.0e-15); // was 1e-7
            CHECK(x[0] == -1.0e-7);
            CHECK_NOTHROW(qp_ls_solve(A, b, 2, E, e, C, d, open, up, x)); // threw
        }
        // Then 400 seeded programs: 5 to 8 variables, 1 to 3 equalities, 12 rows whose
        // lengths range over three decades, of which three are violated by 50 tol at the
        // start. THE ORACLE is the program with those three rows moved to where the start
        // meets them: its answer, solved and certified, is this one's
        std::mt19937 rng(20261225u);
        std::uniform_real_distribution<double> u(-2.0, 2.0), dec(-3.0, 0.0);
        value_t const inf = std::numeric_limits<value_t>::infinity();
        size_t threw = 0, off_equality = 0, off_row = 0, refused = 0, other_optimum = 0,
               unproven = 0;
        value_t worst_eq = 0.0, worst_row = 0.0, worst_obj = 0.0;
        for (size_t s = 0; s < 400; ++s) {
            size_t const n = 5 + s % 4, q = 1 + (s / 4) % 3, p = 1 + (s / 12) % 3, r = 12;
            qp_gate::problem P;
            P.n = n;
            P.A.resize(p * n);
            P.b.resize(p);
            P.E.resize(q * n);
            P.e.assign(q, 0.0);
            P.C.resize(r * n);
            P.d.assign(r, 0.0);
            P.lo.assign(n, -inf);
            P.hi.assign(n, inf);
            for (auto* m : {&P.A, &P.E, &P.C})
                for (auto& v : *m)
                    v = value_t(u(rng));
            for (auto& v : P.b)
                v = value_t(5.0 * u(rng));
            std::vector<value_t> x0(n);
            value_t scale = 1.0;
            for (auto& v : x0) {
                v = value_t(u(rng));
                scale = std::max(scale, std::abs(v));
            }
            for (size_t i = 0; i < q; ++i)
                for (size_t j = 0; j < n; ++j)
                    P.e[i] += P.E[i * n + j] * x0[j];
            value_t const offset = 50.0 * 1.0e-10 * scale;
            for (size_t i = 0; i < r; ++i) {
                value_t const len = value_t(std::pow(10.0, dec(rng)));
                for (size_t j = 0; j < n; ++j) {
                    P.C[i * n + j] *= len;
                    P.d[i] += P.C[i * n + j] * x0[j];
                }
                if (i >= 3) P.d[i] -= len * value_t(0.05 + std::abs(u(rng)));
            }
            auto Q = P; // the program solved: rows 0 - 2 violated at x0
            for (size_t i = 0; i < 3; ++i)
                Q.d[i] += offset;
            auto x = x0, y = x0;
            bool certified = false;
            try {
                qp_ls_solve(Q.A, Q.b, n, Q.E, Q.e, Q.C, Q.d, Q.lo, Q.hi, x, nullptr, 0,
                            1.0e-10, nullptr, &certified);
                qp_ls_solve(P.A, P.b, n, P.E, P.e, P.C, P.d, P.lo, P.hi, y);
            }
            catch (Solver_error const&) {
                ++threw;
                continue;
            }
            unproven += !certified;
            for (auto v : x)
                scale = std::max(scale, std::abs(v));
            value_t eq = 0.0, row = 0.0;
            for (size_t i = 0; i < q; ++i) {
                value_t t = -Q.e[i];
                for (size_t j = 0; j < n; ++j)
                    t += Q.E[i * n + j] * x[j];
                eq = std::max(eq, std::abs(t) / scale);
            }
            for (size_t i = 0; i < r; ++i) {
                value_t t = Q.d[i];
                for (size_t j = 0; j < n; ++j)
                    t -= Q.C[i * n + j] * x[j];
                row = std::max(row, t / scale);
            }
            worst_eq = std::max(worst_eq, eq);
            worst_row = std::max(worst_row, row);
            off_equality += eq > 1.0e-13;
            off_row += row > 51.0e-10; // the start's offset, no more
            value_t const rx = std::sqrt(qp_gate::resid2(Q, x)),
                          ry = std::sqrt(qp_gate::resid2(P, y));
            worst_obj = std::max(worst_obj, std::abs(rx - ry) / (1.0 + ry));
            // (50 tol on a row of length 1e-3 is a shift of 5e-6 in x)
            other_optimum += std::abs(rx - ry) > 1.0e-5 * (1.0 + ry);
            try {
                qp_ls_solve(Q.A, Q.b, n, Q.E, Q.e, Q.C, Q.d, Q.lo, Q.hi, x);
            }
            catch (Solver_error const&) {
                ++refused;
            }
        }
        fmt::println(
            "qp_ls_solve: 400 starts off three rows by 50 tol: the equalities to "
            "{:.1e}, the rows to {:.1f} tol, the optimum to {:.1e}; threw {}, "
            "not certified {}, refused as the next start {}",
            worst_eq, worst_row / 1.0e-10, worst_obj, threw, unproven, refused);
        CHECK(threw == 0);
        CHECK(off_equality == 0);
        CHECK(off_row == 0);
        CHECK(other_optimum == 0);
        CHECK(unproven == 0);
        CHECK(refused == 0);
    }

    TEST_CASE("qp_ls_solve: two instances that looped at a zero residual")
    {
        fmt::println("qp_ls_solve: two instances from a lexicographic consumer that "
                     "looped at a zero residual");
        // Two instances a lexicographic consumer handed the solver (2026-12-16 and
        // 2026-12-20; data in ga_qp_zero_residual_instances.hpp), each of which ran
        // into every cap it was given -- the default, 20000 and 200000 iterations --
        // with |A x - b| at 1e-14 throughout, against right-hand sides of 24 and 92:
        // the first step met the rows to rounding, and x went on moving, by 1e-7 to
        // tens of units, along directions the rows do not see. A least-squares
        // objective cannot fall below zero, so that first point was an optimum; the
        // solver now stops where every row is met to the rounding of its own terms.
        // Neither a cycle at a degenerate vertex nor a creep: the multipliers were read
        // off a gradient that was rounding noise.
        //
        // The gate: no throw at the default cap and none at a cap of 3 (measured: 1
        // iteration each, with and without FMA contraction), both ending on the same
        // point; the rows met to 1e-12 of their right-hand side; the answer feasible
        // and certified by the KKT oracle. Against the solver without the rule both
        // instances throw at either cap and ten of the twenty checks fail (seen
        // 2026-12-20)
        size_t k = 0;
        for (auto make : {qp_zero_residual::instance_1, qp_zero_residual::instance_2}) {
            ++k;
            auto const in = make();
            size_t const n = in.n;
            auto row_gap = [&](std::vector<value_t> const& v) {
                value_t o = 0.0;
                for (size_t i = 0; i < in.b.size(); ++i) {
                    value_t s = -in.b[i];
                    for (size_t j = 0; j < n; ++j)
                        s += in.A[i * n + j] * v[j];
                    o += s * s;
                }
                return std::sqrt(o);
            };
            value_t bn = 0.0;
            for (value_t v : in.b)
                bn += v * v;
            bn = std::sqrt(bn);
            std::vector<value_t> x = in.x0;
            size_t it = 0;
            bool threw = false;
            try {
                qp_ls_solve(in.A, in.b, n, in.E, in.e, in.C, in.d, in.lo, in.hi, x, &it);
            }
            catch (Solver_error const&) {
                threw = true;
            }
            // the same solve under a cap of 3: it must not need the room it used to
            // fill, and it ends on the same point
            std::vector<value_t> x3 = in.x0;
            size_t it3 = 0;
            bool threw3 = false;
            try {
                qp_ls_solve(in.A, in.b, n, in.E, in.e, in.C, in.d, in.lo, in.hi, x3, &it3,
                            3);
            }
            catch (Solver_error const&) {
                threw3 = true;
            }
            value_t scale = 1.0, moved = 0.0, eq = 0.0, worst = 0.0, box = 0.0;
            for (size_t j = 0; j < n; ++j) {
                scale = std::max(scale, std::abs(x[j]));
                moved = std::max(moved, std::abs(x[j] - x3[j]));
                box = std::max({box, in.lo[j] - x[j], x[j] - in.hi[j]});
            }
            for (size_t i = 0; i < in.e.size(); ++i) {
                value_t s = -in.e[i];
                for (size_t j = 0; j < n; ++j)
                    s += in.E[i * n + j] * x[j];
                eq = std::max(eq, std::abs(s));
            }
            for (size_t i = 0; i < in.d.size(); ++i) {
                value_t s = -in.d[i];
                for (size_t j = 0; j < n; ++j)
                    s += in.C[i * n + j] * x[j];
                worst = std::min(worst, s);
            }
            qp_gate::problem const P{n, in.A, in.b, in.E, in.e, in.C, in.d, in.lo, in.hi};
            value_t const cert = qp_gate::kkt_residual(P, x);
            value_t const r0 = row_gap(in.x0), r1 = row_gap(x);
            fmt::println(
                "    instance {}: n {} p {} q {} r {}: {} iterations{}, |A x - b| "
                "{:.3e} -> {:.1e} of |b| = {:.4g}, max|x| {:.4g}, |E x - e| "
                "{:.1e}, worst row {:.1e}, KKT residual {:.1e}",
                k, n, in.b.size(), in.e.size(), in.d.size(), it, threw ? " -- THREW" : "",
                r0 / bn, r1 / bn, bn, scale, eq, worst, cert);
            CAPTURE(k);
            CHECK(!threw);
            CHECK(!threw3);
            CHECK(it <= 3);
            CHECK(it3 == it);
            CHECK(moved <= 1.0e-6 * scale); // (the same point: measured 0)
            CHECK(r1 <= 1.0e-12 * bn);      // measured 2e-15 / 3e-16 of |b|
            CHECK(eq <= 1.0e-8 * scale);
            CHECK(worst >= -1.0e-8 * scale);
            CHECK(box <= 1.0e-8 * scale);
            CHECK(cert <= 1.0e-7);
        }
        fmt::println("");
    }

    TEST_CASE("qp_ls_solve: a stop it cannot certify is reported")
    {
        fmt::println("qp_ls_solve: whether the stop is certified by the multipliers");
        // `certified_out` says whether the stop is proven to be an optimum: the objective
        // met, no inequality active, every active inequality's multiplier non-negative --
        // or, where the anti-cycling rule has PINNED a row whose multiplier is negative
        // and that test passes it over, other multipliers that prove the point. At a
        // degenerate vertex they are not unique, and a non-negative least squares over
        // all tight rows finds a set of them if there is one (2026-12-24; until then such
        // a stop was reported as not proven whatever it was).
        //
        // The instance of ga_qp_pinned_stop_instance.hpp ends so, after four iterations,
        // and is an optimum: certified, and by the independent KKT oracle too. The
        // falsifier is the instance of ga_qp_fixed_rows_instance.hpp solved at tol =
        // 1e-13, an accuracy its data do not have: the noise in its rows then counts, it
        // stops after 26 iterations at |A x - b| = 228 where 0 is feasible, and the flag
        // has to say so -- the solver returns the point and does not throw. The two
        // instances that stop at a met objective, and a program with no active inequality
        // at its optimum, are certified. And a solve that runs into its cap sets the flag
        // to false before it throws
        {
            auto const in = qp_pinned_stop::instance_1();
            std::vector<value_t> x = in.x0;
            size_t it = 0;
            bool certified = false;
            qp_ls_solve(in.A, in.b, in.n, in.E, in.e, in.C, in.d, in.lo, in.hi, x, &it, 0,
                        1.0e-10, &in.null_E, &certified);
            qp_gate::problem const P{in.n, in.A, in.b,  in.E, in.e,
                                     in.C, in.d, in.lo, in.hi};
            value_t const cert = qp_gate::kkt_residual(P, x);
            fmt::println("    the pinned stop: {} iterations, certified {}, KKT residual "
                         "{:.1e}",
                         it, certified, cert);
            CHECK(certified);
            CHECK(it <= 20);
            CHECK(cert <= 1.0e-7); // measured 1.8e-9
            // ... and without the output asked for, the same point, to the bit
            std::vector<value_t> x2 = in.x0;
            qp_ls_solve(in.A, in.b, in.n, in.E, in.e, in.C, in.d, in.lo, in.hi, x2,
                        nullptr, 0, 1.0e-10, &in.null_E);
            CHECK(x2 == x);
        }
        {
            auto const in = qp_fixed_rows::instance_1();
            std::vector<value_t> x = in.x0;
            size_t it = 0;
            bool certified = true;
            qp_ls_solve(in.A, in.b, in.n, in.E, in.e, in.C, in.d, in.lo, in.hi, x, &it, 0,
                        1.0e-13, &in.null_E, &certified);
            qp_gate::problem const P{in.n, in.A, in.b,  in.E, in.e,
                                     in.C, in.d, in.lo, in.hi};
            value_t const r = std::sqrt(qp_gate::resid2(P, x));
            fmt::println(
                "    a stop short of the optimum: {} iterations, certified {}, |A "
                "x - b| {:.4g} where 0 is feasible",
                it, certified, r);
            CHECK(!certified);
            CHECK(r > 100.0); // measured 228
        }
        for (auto make : {qp_zero_residual::instance_1, qp_zero_residual::instance_2}) {
            auto const in = make();
            std::vector<value_t> x = in.x0;
            bool certified = false;
            qp_ls_solve(in.A, in.b, in.n, in.E, in.e, in.C, in.d, in.lo, in.hi, x,
                        nullptr, 0, 1.0e-10, nullptr, &certified);
            CHECK(certified); // (the objective met)
        }
        {
            // min |x - (2, 3)|^2 with x >= 0: the unconstrained optimum, nothing active
            std::vector<value_t> const A{1.0, 0.0, 0.0, 1.0}, b{2.0, 3.0}, none;
            value_t const inf = std::numeric_limits<value_t>::infinity();
            std::vector<value_t> const lo{0.0, 0.0}, hi{inf, inf};
            std::vector<value_t> x{1.0, 1.0};
            bool certified = false;
            qp_ls_solve(A, b, 2, none, none, none, none, lo, hi, x, nullptr, 0, 1.0e-10,
                        nullptr, &certified);
            CHECK(certified);
            CHECK(std::abs(x[0] - 2.0) < 1.0e-12);
            // ... and the same program stopped by a cap of one iteration: false, thrown
            std::vector<value_t> x1{1.0, 1.0};
            bool flag = true;
            CHECK_THROWS_AS(qp_ls_solve(A, b, 2, none, none, none, none, lo, hi, x1,
                                        nullptr, 1, 1.0e-10, nullptr, &flag),
                            Solver_error);
            CHECK(!flag);
        }
        fmt::println("");
    }

    TEST_CASE("qp_ls_solve: a cycle over several rows at a degenerate vertex")
    {
        fmt::println("qp_ls_solve: a cycle over several rows at a degenerate vertex");
        // The anti-cycling rule pins a row that blocks at zero step right after its
        // release. A cycle over several rows passes it by: each release is blocked by
        // ANOTHER row, and the solve ran into any cap. Since 2026-12-25 a working set
        // that recurs while x stands still is recognized as the cycle, and the row about
        // to be released there is pinned. instance_1, a consumer's, went round at its
        // optimum, which is its start; instance_2 at |A x - b| = 7.9 where 0 is feasible,
        // so ending the solve at the cycle would be wrong. Data in
        // ga_qp_degenerate_cycle_instances.hpp. The oracle is the KKT certificate
        auto solve_and_check = [](qp_degenerate_cycle::instance const& in, size_t cap) {
            value_t const inf = std::numeric_limits<value_t>::infinity();
            std::vector<value_t> const lo(in.n, -inf), hi(in.n, inf);
            std::vector<value_t> x = in.x0;
            size_t it = 0;
            bool certified = false;
            CHECK_NOTHROW(qp_ls_solve(in.A, in.b, in.n, in.E, in.e, in.C, in.d, lo, hi, x,
                                      &it, 0, 1.0e-10, nullptr, &certified));
            qp_gate::problem const P{in.n, in.A, in.b, in.E, in.e, in.C, in.d, lo, hi};
            value_t scale = 1.0;
            for (auto v : x)
                scale = std::max(scale, std::abs(v));
            value_t const cert = qp_gate::kkt_residual(P, x);
            value_t const r = std::sqrt(qp_gate::resid2(P, x));
            fmt::println("    {} iterations, certified {}, |A x - b| {:.6g}, KKT "
                         "residual {:.1e}",
                         it, certified, r, cert);
            CHECK(certified);
            CHECK(it <= cap);
            CHECK(qp_gate::feasible(P, x, 1.0e-8 * scale));
            return std::pair{r, cert};
        };
        auto const first = qp_degenerate_cycle::instance_1();
        CHECK(solve_and_check(first, 100).second <= 1.0e-7);
        CHECK(solve_and_check(qp_degenerate_cycle::instance_2(), 300).first < 1.0e-9);

        // Then 6000 seeded objectives on the first instance's rows and start: one to
        // three rows with random coefficients, off their right-hand side by up to 10
        std::mt19937 rng(20261225u);
        std::uniform_real_distribution<double> u(-1.0, 1.0);
        size_t const n = first.n;
        size_t threw = 0, unproven = 0, infeasible = 0, wrong = 0, max_iters = 0;
        size_t const systems = 6000;
        value_t const inf = std::numeric_limits<value_t>::infinity();
        value_t worst_cert = 0.0;
        for (size_t s = 0; s < systems; ++s) {
            size_t const p = 1 + s % 3;
            qp_gate::problem P{n,
                               std::vector<value_t>(p * n),
                               std::vector<value_t>(p),
                               first.E,
                               first.e,
                               first.C,
                               first.d,
                               std::vector<value_t>(n, -inf),
                               std::vector<value_t>(n, inf)};
            for (auto& v : P.A)
                v = value_t(u(rng));
            for (size_t i = 0; i < p; ++i) {
                P.b[i] = value_t(10.0 * u(rng));
                for (size_t j = 0; j < n; ++j)
                    P.b[i] += P.A[i * n + j] * first.x0[j];
            }
            std::vector<value_t> x = first.x0;
            size_t it = 0;
            bool certified = false;
            try {
                qp_ls_solve(P.A, P.b, n, P.E, P.e, P.C, P.d, P.lo, P.hi, x, &it, 0,
                            1.0e-10, nullptr, &certified);
            }
            catch (Solver_error const&) {
                ++threw;
                continue;
            }
            max_iters = std::max(max_iters, it);
            value_t scale = 1.0;
            for (auto v : x)
                scale = std::max(scale, std::abs(v));
            if (!certified) ++unproven;
            if (!qp_gate::feasible(P, x, 1.0e-8 * scale)) ++infeasible;
            value_t const cert = qp_gate::kkt_residual(P, x);
            worst_cert = std::max(worst_cert, cert);
            if (cert > 1.0e-7) ++wrong;
        }
        fmt::println("    {} seeded objectives: {} threw, {} not certified, {} "
                     "infeasible, {} not an optimum (worst KKT residual {:.1e}), at most "
                     "{} iterations",
                     systems, threw, unproven, infeasible, wrong, worst_cert, max_iters);
        CHECK(threw == 0);
        CHECK(unproven == 0);
        CHECK(infeasible == 0);
        CHECK(wrong == 0);
        fmt::println("");
    }

    TEST_CASE("qp_ls_solve: degenerate vertices, seeded -- every active set and the "
              "KKT certificate")
    {
        fmt::println("qp_ls_solve: degenerate vertices, seeded");
        // The random sweep above never produces a DEGENERATE vertex -- tight rows that
        // are exactly dependent -- and that is the regime that cycled (2026-09-24). Here
        // each system is built AT one: the start x_f sits on one or two box faces, one
        // coupled row is an exact combination of those faces' normals and tight (so the
        // tight set is dependent by construction), a second coupled row is tight and
        // independent, a third has slack; the objective has FEWER rows than the freedom
        // left, so the level's Hessian is singular -- the other half of the cycle. Two
        // oracles: the brute force over every active set, and the KKT certificate at
        // the answer; and the solver must return (exhausting its cap throws).
        std::mt19937 rng(20260924u);
        std::uniform_real_distribution<value_t> u(-2.0, 2.0), w(0.1, 1.5);
        size_t worse = 0, infeasible = 0, uncertified = 0, systems = 0, max_iters = 0,
               threw = 0;
        value_t worst_gap = 0.0, worst_cert = 0.0;
        for (size_t s = 0; s < 200; ++s) {
            size_t const n = 3 + (s % 2), q = (s / 2) % 2,
                         p = 1 + ((s / 4) % 2 && n == 4), r = 3,
                         nt = 1 + (s / 8) % 2; // tight faces
            qp_gate::problem P;
            P.n = n;
            P.A.resize(p * n);
            P.b.resize(p);
            P.E.resize(q * n);
            P.e.resize(q);
            P.C.assign(r * n, 0.0);
            P.d.resize(r);
            P.lo.resize(n);
            P.hi.resize(n);
            std::vector<value_t> xf(n);
            for (auto& v : P.A)
                v = u(rng);
            for (auto& v : P.b)
                v = u(rng);
            for (auto& v : P.E)
                v = u(rng);
            for (size_t j = 0; j < n; ++j) {
                xf[j] = u(rng);
                value_t const h = w(rng);
                P.lo[j] = j < nt ? xf[j] : xf[j] - h; // the first nt faces TIGHT
                P.hi[j] = xf[j] + h;
            }
            for (size_t i = 0; i < q; ++i) {
                P.e[i] = 0.0;
                for (size_t j = 0; j < n; ++j)
                    P.e[i] += P.E[i * n + j] * xf[j];
            }
            // row 0: an exact positive combination of the tight faces' normals, tight
            for (size_t j = 0; j < nt; ++j)
                P.C[0 * n + j] = w(rng);
            // row 1: random, tight; row 2: random, with slack
            for (size_t j = 0; j < n; ++j) {
                P.C[1 * n + j] = u(rng);
                P.C[2 * n + j] = u(rng);
            }
            for (size_t i = 0; i < r; ++i) {
                P.d[i] = i == 2 ? -w(rng) * 0.5 : 0.0;
                for (size_t j = 0; j < n; ++j)
                    P.d[i] += P.C[i * n + j] * xf[j];
            }
            value_t const best = qp_gate::best_active_set(P);
            std::vector<value_t> x = xf;
            size_t iters = 0;
            try {
                qp_ls_solve(P.A, P.b, n, P.E, P.e, P.C, P.d, P.lo, P.hi, x, &iters);
            }
            catch (Solver_error const&) {
                ++threw;
                continue;
            }
            ++systems;
            max_iters = std::max(max_iters, iters);
            if (!qp_gate::feasible(P, x)) ++infeasible;
            value_t const gap = qp_gate::resid2(P, x) - best;
            worst_gap = std::max(worst_gap, gap);
            if (gap > 1e-8 * std::max(value_t(1.0), best)) ++worse;
            value_t const cert = qp_gate::kkt_residual(P, x);
            worst_cert = std::max(worst_cert, cert);
            if (cert > 1e-7) ++uncertified;
        }
        fmt::println("  {} systems at a degenerate vertex (3-4 variables, 1-2 objective "
                     "rows, 0-1 equalities, a dependent tight row, 1-2 tight faces): {} "
                     "threw, {} worse than the best active set, {} infeasible, {} "
                     "uncertified; worst gap {:.1e}, worst KKT residual {:.1e}, at most "
                     "{} iterations",
                     systems + threw, threw, worse, infeasible, uncertified, worst_gap,
                     worst_cert, max_iters);
        CHECK(threw == 0);
        CHECK(worse == 0);
        CHECK(infeasible == 0);
        CHECK(uncertified == 0);
        fmt::println("");
    }

    TEST_CASE("pseudo_inverse: one decomposition, the columns of minnorm_solve")
    {
        fmt::println("pseudo_inverse: A^+ from one factorization, at every rank");

        // seeded shapes: tall, wide, square, and rank-deficient by construction
        // (A = U V^T with r columns), each checked three ways -- every column of A^+ is
        // minnorm_solve(A, e_i) BIT FOR BIT (the same decomposition, applied), the two
        // Penrose identities A A^+ A = A and A^+ A A^+ = A^+ hold, and the rank is the
        // rank
        struct shape {
            size_t m, nc, r;
        };
        std::vector<shape> const shapes{{5, 3, 3}, {3, 5, 3}, {6, 6, 6}, {6, 6, 2},
                                        {4, 7, 2}, {7, 4, 1}, {5, 5, 0}};
        std::mt19937 rng(20260923u);
        std::uniform_real_distribution<double> uni(-1.0, 1.0);
        size_t checked = 0;
        double worst = 0.0;
        for (auto const& sh : shapes) {
            for (int trial = 0; trial < 20; ++trial) {
                std::vector<double> U(sh.m * sh.r), V(sh.nc * sh.r);
                for (auto& v : U)
                    v = uni(rng);
                for (auto& v : V)
                    v = uni(rng);
                std::vector<double> A(sh.m * sh.nc, 0.0);
                for (size_t i = 0; i < sh.m; ++i)
                    for (size_t j = 0; j < sh.nc; ++j)
                        for (size_t k = 0; k < sh.r; ++k)
                            A[i * sh.nc + j] += U[i * sh.r + k] * V[j * sh.r + k];
                size_t rk = 99;
                auto const P = pseudo_inverse(A, sh.m, sh.nc, &rk);
                CHECK(rk == sh.r);
                CHECK(P.size() == sh.nc * sh.m);
                for (size_t i = 0; i < sh.m; ++i) {
                    std::vector<double> e(sh.m, 0.0);
                    e[i] = 1.0;
                    auto const x = minnorm_solve(A, e, sh.nc);
                    for (size_t k = 0; k < sh.nc; ++k)
                        CHECK(P[k * sh.m + i] == x[k]); // exact
                }
                // ...and the null space it hands out on request is nullspace_basis's,
                // bit for bit, with the pseudo-inverse itself unchanged by the request
                {
                    std::vector<double> Nout{1.0}; // stale content must be replaced
                    auto const P2 =
                        pseudo_inverse(A, sh.m, sh.nc, nullptr, 1.0e-12, &Nout);
                    CHECK(P2 == P);
                    CHECK(Nout == nullspace_basis(A, sh.m, sh.nc));
                }
                // A A^+ A == A and A^+ A A^+ == A^+
                auto mul = [](std::vector<double> const& X, size_t xm, size_t xn,
                              std::vector<double> const& Y, size_t yn) {
                    std::vector<double> Z(xm * yn, 0.0);
                    for (size_t i = 0; i < xm; ++i)
                        for (size_t j = 0; j < yn; ++j)
                            for (size_t k = 0; k < xn; ++k)
                                Z[i * yn + j] += X[i * xn + k] * Y[k * yn + j];
                    return Z;
                };
                auto const AP = mul(A, sh.m, sh.nc, P, sh.m);
                auto const APA = mul(AP, sh.m, sh.m, A, sh.nc);
                auto const PA = mul(P, sh.nc, sh.m, A, sh.nc);
                auto const PAP = mul(PA, sh.nc, sh.nc, P, sh.m);
                for (size_t i = 0; i < A.size(); ++i)
                    worst = std::max(worst, std::abs(APA[i] - A[i]));
                for (size_t i = 0; i < P.size(); ++i)
                    worst = std::max(worst, std::abs(PAP[i] - P[i]));
                ++checked;
            }
        }
        CHECK(worst < 1.0e-10);
        fmt::println("  {} matrices over {} shapes: columns == minnorm_solve exactly, "
                     "Penrose residual {:.1e}",
                     checked, shapes.size(), worst);
        CHECK_THROWS_AS(pseudo_inverse(std::vector<double>{1.0, 2.0}, 2, 2),
                        Solver_error); // size mismatch
        fmt::println("");
    }

    TEST_CASE("sym_eigen: A = V diag(lambda) V^T with V orthonormal")
    {
        // seeded symmetric matrices of sizes 1 .. 8, positive definite (B B^T) and
        // indefinite (B + B^T): the reconstruction, the orthonormality and the eigen
        // equation A v_k = lambda_k v_k
        std::mt19937 rng(20261213);
        std::normal_distribution<double> nd(0.0, 1.0);
        double worst_recon = 0.0;
        double worst_orth = 0.0;
        double worst_eq = 0.0;
        double worst_rows = 0.0; // falsifier: V's ROWS taken as the eigenvectors
        for (size_t n = 1; n <= 8; ++n) {
            for (int rep = 0; rep < 40; ++rep) {
                std::vector<double> b(n * n);
                for (auto& x : b)
                    x = nd(rng);
                std::vector<double> a(n * n, 0.0);
                for (size_t i = 0; i < n; ++i)
                    for (size_t j = 0; j < n; ++j)
                        a[i * n + j] = rep % 2 == 0 ? b[i * n + j] + b[j * n + i] : 0.0;
                if (rep % 2 == 1) {
                    for (size_t i = 0; i < n; ++i)
                        for (size_t j = 0; j < n; ++j)
                            for (size_t k = 0; k < n; ++k)
                                a[i * n + j] += b[i * n + k] * b[j * n + k];
                }
                auto const e = detail::sym_eigen(a, n);
                auto const& v = e.vectors;
                double scale = 1.0; // the errors relative to the matrix's largest entry
                for (double const x : a)
                    scale = std::max(scale, std::abs(x));
                for (size_t i = 0; i < n; ++i) {
                    for (size_t j = 0; j < n; ++j) {
                        double recon = 0.0;
                        double orth = 0.0;
                        for (size_t k = 0; k < n; ++k) {
                            recon += v[i * n + k] * e.values[k] * v[j * n + k];
                            orth += v[k * n + i] * v[k * n + j];
                        }
                        worst_recon =
                            std::max(worst_recon, std::abs(recon - a[i * n + j]) / scale);
                        worst_orth = std::max(worst_orth, std::abs(orth - (i == j)));
                    }
                }
                for (size_t k = 0; k < n; ++k) {
                    for (size_t i = 0; i < n; ++i) {
                        double av = 0.0;
                        double ar = 0.0;
                        for (size_t j = 0; j < n; ++j) {
                            av += a[i * n + j] * v[j * n + k];
                            ar += a[i * n + j] * v[k * n + j];
                        }
                        worst_eq = std::max(
                            worst_eq, std::abs(av - e.values[k] * v[i * n + k]) / scale);
                        if (n > 1) {
                            worst_rows = std::max(
                                worst_rows,
                                std::abs(ar - e.values[k] * v[k * n + i]) / scale);
                        }
                    }
                }
            }
        }
        CHECK(worst_recon < 1e-13);
        CHECK(worst_orth < 1e-14);
        CHECK(worst_eq < 1e-13);
        CHECK(worst_rows > 0.1);
    }

    TEST_CASE("sym_eigen: known spectra, a double eigenvalue, float, refusals")
    {
        // a diagonal matrix needs no rotation; [[2, 1], [1, 2]] has 1 and 3
        auto const d =
            detail::sym_eigen(std::vector<double>{3, 0, 0, 0, -1, 0, 0, 0, 2}, 3);
        CHECK(d.values == std::vector<double>{3, -1, 2});
        CHECK(d.vectors == std::vector<double>{1, 0, 0, 0, 1, 0, 0, 0, 1});
        auto two = detail::sym_eigen(std::vector<double>{2, 1, 1, 2}, 2).values;
        std::sort(two.begin(), two.end());
        CHECK(std::abs(two[0] - 1.0) < 1e-15);
        CHECK(std::abs(two[1] - 3.0) < 1e-15);
        // a double eigenvalue: Q diag(1, 1, 2, 3) Q^T, Q a product of plane rotations
        std::vector<double> q{1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
        for (auto [i, j, phi] : {std::tuple{0, 1, 0.3},
                                 {1, 2, -0.7},
                                 {2, 3, 1.1},
                                 {0, 3, 0.45},
                                 {1, 3, -0.2}}) {
            double const c = std::cos(phi);
            double const sn = std::sin(phi);
            for (size_t k = 0; k < 4; ++k) {
                double const ki = q[k * 4 + size_t(i)];
                double const kj = q[k * 4 + size_t(j)];
                q[k * 4 + size_t(i)] = c * ki - sn * kj;
                q[k * 4 + size_t(j)] = sn * ki + c * kj;
            }
        }
        std::array<double, 4> const lam{1, 1, 2, 3};
        std::vector<double> a(16, 0.0);
        for (size_t i = 0; i < 4; ++i)
            for (size_t j = 0; j < 4; ++j)
                for (size_t k = 0; k < 4; ++k)
                    a[i * 4 + j] += q[i * 4 + k] * lam[k] * q[j * 4 + k];
        for (size_t i = 0; i < 4; ++i)
            for (size_t j = i + 1; j < 4; ++j)
                a[j * 4 + i] = a[i * 4 + j];
        auto vals = detail::sym_eigen(a, 4).values;
        std::sort(vals.begin(), vals.end());
        for (size_t k = 0; k < 4; ++k)
            CHECK(std::abs(vals[k] - lam[k]) < 1e-14);
        // float
        auto f = detail::sym_eigen(std::vector<float>{2, 1, 1, 2}, 2).values;
        std::sort(f.begin(), f.end());
        CHECK(std::abs(f[0] - 1.0f) < 1e-6f);
        CHECK(std::abs(f[1] - 3.0f) < 1e-6f);
        // refused, each for its own reason: not n x n, not symmetric (a matrix the
        // rotations would otherwise not diagonalize either -- the message tells the two
        // apart), no convergence in the sweeps allowed
        CHECK_THROWS_WITH_AS((void)detail::sym_eigen(std::vector<double>{1, 2, 3}, 2),
                             "sym_eigen: the matrix is not n x n", Solver_error);
        CHECK_THROWS_WITH_AS((void)detail::sym_eigen(std::vector<double>{1, 2, 0, 1}, 2),
                             "sym_eigen: the matrix is not symmetric", Solver_error);
        CHECK_THROWS_WITH_AS(
            (void)detail::sym_eigen(std::vector<double>{2, 1, 1, 2}, 2, 0),
            "sym_eigen: no convergence in max_sweeps sweeps", Solver_error);
        // ... but a diagonal matrix needs no sweep
        CHECK_NOTHROW((void)detail::sym_eigen(std::vector<double>{2, 0, 0, 5}, 2, 0));
    }

    TEST_CASE("generalized_sym_eigen: K V = M V diag(lambda), V^T M V = Id, ascending")
    {
        // seeded pencils of sizes 1 .. 8: K indefinite (B + B^T) or positive definite
        // (B B^T), M = C C^T + 0.1 Id positive definite. The eigen equation, the
        // M-orthonormality, the order; the Cholesky factor on its own
        std::mt19937 rng(20261222);
        std::normal_distribution<double> nd(0.0, 1.0);
        double worst_eq = 0.0;
        double worst_orth = 0.0;
        double worst_chol = 0.0;
        bool ascending = true;
        bool lower = true; // L lower triangular with a positive diagonal
        for (size_t n = 1; n <= 8; ++n) {
            for (int rep = 0; rep < 40; ++rep) {
                std::vector<double> b(n * n), c(n * n);
                for (auto& x : b)
                    x = nd(rng);
                for (auto& x : c)
                    x = nd(rng);
                std::vector<double> K(n * n, 0.0), M(n * n, 0.0);
                for (size_t i = 0; i < n; ++i) {
                    for (size_t j = 0; j < n; ++j) {
                        if (rep % 2 == 0) K[i * n + j] = b[i * n + j] + b[j * n + i];
                        for (size_t k = 0; k < n; ++k) {
                            M[i * n + j] += c[i * n + k] * c[j * n + k];
                            if (rep % 2 == 1) K[i * n + j] += b[i * n + k] * b[j * n + k];
                        }
                    }
                    M[i * n + i] += 0.1;
                }
                auto const [lambda, V] = generalized_sym_eigen(K, M, n);
                double sk = 0.0;
                double sm = 0.0;
                for (size_t i = 0; i < n * n; ++i) {
                    sk = std::max(sk, std::abs(K[i]));
                    sm = std::max(sm, std::abs(M[i]));
                }
                for (size_t k = 0; k < n; ++k) {
                    if (k > 0 && lambda[k] < lambda[k - 1]) ascending = false;
                    double vk = 0.0;
                    for (size_t j = 0; j < n; ++j)
                        vk = std::max(vk, std::abs(V[j * n + k]));
                    for (size_t i = 0; i < n; ++i) {
                        double kv = 0.0;
                        double mv = 0.0;
                        for (size_t j = 0; j < n; ++j) {
                            kv += K[i * n + j] * V[j * n + k];
                            mv += M[i * n + j] * V[j * n + k];
                        }
                        worst_eq = std::max(worst_eq,
                                            std::abs(kv - lambda[k] * mv) /
                                                ((sk + std::abs(lambda[k]) * sm) * vk));
                    }
                    for (size_t l = 0; l < n; ++l) {
                        double vmv = 0.0;
                        for (size_t i = 0; i < n; ++i)
                            for (size_t j = 0; j < n; ++j)
                                vmv += V[i * n + k] * M[i * n + j] * V[j * n + l];
                        worst_orth = std::max(worst_orth, std::abs(vmv - (k == l)));
                    }
                }
                auto const L = detail::cholesky(M, n);
                for (size_t i = 0; i < n; ++i) {
                    for (size_t j = 0; j < n; ++j) {
                        double llt = 0.0;
                        for (size_t k = 0; k < n; ++k)
                            llt += L[i * n + k] * L[j * n + k];
                        worst_chol =
                            std::max(worst_chol, std::abs(llt - M[i * n + j]) / sm);
                        if (j > i && L[i * n + j] != 0.0) lower = false;
                    }
                    if (!(L[i * n + i] > 0.0)) lower = false;
                }
            }
        }
        // measured 1.3e-14 (relative to (|K| + |lambda| |M|) |v|), 1.1e-14 (M's
        // condition, up to some 1e3, enters V^T M V; 1.4e-14 without fused multiply-add)
        // and 3.2e-16
        CHECK(worst_eq < 1.0e-13);
        CHECK(worst_orth < 1.0e-12);
        CHECK(worst_chol < 1.0e-15);
        CHECK(ascending);
        CHECK(lower);

        // falsifier: the ordinary problem of M^-1 K is not symmetric -- sym_eigen refuses
        // it, and its symmetric part has other eigenvalues
        size_t const n = 4;
        std::vector<double> b(n * n), c(n * n);
        for (auto& x : b)
            x = nd(rng);
        for (auto& x : c)
            x = nd(rng);
        std::vector<double> K(n * n, 0.0), M(n * n, 0.0);
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                for (size_t k = 0; k < n; ++k) {
                    K[i * n + j] += b[i * n + k] * b[j * n + k];
                    M[i * n + j] += c[i * n + k] * c[j * n + k];
                }
            }
            M[i * n + i] += 0.1;
        }
        std::vector<double> mk(n * n); // M^-1 K, column by column
        for (size_t j = 0; j < n; ++j) {
            std::vector<double> col(n);
            for (size_t i = 0; i < n; ++i)
                col[i] = K[i * n + j];
            auto const x = lu_solve(M, col, n);
            for (size_t i = 0; i < n; ++i)
                mk[i * n + j] = x[i];
        }
        CHECK_THROWS_WITH_AS((void)detail::sym_eigen(mk, n),
                             "sym_eigen: the matrix is not symmetric", Solver_error);
        std::vector<double> mk_sym(n * n);
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j)
                mk_sym[i * n + j] = 0.5 * (mk[i * n + j] + mk[j * n + i]);
        auto wrong = detail::sym_eigen(mk_sym, n).values;
        std::sort(wrong.begin(), wrong.end());
        auto const right = generalized_sym_eigen(K, M, n).first;
        double dev = 0.0;
        for (size_t k = 0; k < n; ++k)
            dev = std::max(dev, std::abs(wrong[k] - right[k]) / std::abs(right[n - 1]));
        CHECK(dev > 1.0e-2);
        fmt::println(
            "  320 pencils of sizes 1 .. 8: K V - M V diag(lambda) {:.1e}, "
            "V^T M V - Id {:.1e}, L L^T - M {:.1e}; the symmetric part of M^-1 K "
            "off by {:.2f} of the largest eigenvalue",
            worst_eq, worst_orth, worst_chol, dev);
    }

    TEST_CASE("generalized_sym_eigen: a double eigenvalue, a spread of 1e8, float, "
              "refusals")
    {
        // a double eigenvalue: M = L L^T and K = L Q diag(1, 1, 2, 3) Q^T L^T, L lower
        // triangular, Q a product of plane rotations -- the pencil's eigenvalues are
        // those of the diagonal, its eigenvectors L^-T Q
        std::vector<double> const L0{2.0,  0.0, 0.0, 0.0, 0.5, 1.5,  0.0, 0.0,
                                     -0.3, 0.2, 1.0, 0.0, 0.1, -0.4, 0.6, 0.8};
        std::vector<double> q{1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
        for (auto [i, j, phi] : {std::tuple{0, 1, 0.3},
                                 {1, 2, -0.7},
                                 {2, 3, 1.1},
                                 {0, 3, 0.45},
                                 {1, 3, -0.2}}) {
            double const cs = std::cos(phi);
            double const sn = std::sin(phi);
            for (size_t k = 0; k < 4; ++k) {
                double const ki = q[k * 4 + size_t(i)];
                double const kj = q[k * 4 + size_t(j)];
                q[k * 4 + size_t(i)] = cs * ki - sn * kj;
                q[k * 4 + size_t(j)] = sn * ki + cs * kj;
            }
        }
        std::array<double, 4> const lam{1, 1, 2, 3};
        std::vector<double> lq(16, 0.0), K(16, 0.0), M(16, 0.0);
        for (size_t i = 0; i < 4; ++i)
            for (size_t j = 0; j < 4; ++j)
                for (size_t k = 0; k < 4; ++k)
                    lq[i * 4 + j] += L0[i * 4 + k] * q[k * 4 + j];
        for (size_t i = 0; i < 4; ++i) {
            for (size_t j = 0; j < 4; ++j) {
                for (size_t k = 0; k < 4; ++k) {
                    K[i * 4 + j] += lq[i * 4 + k] * lam[k] * lq[j * 4 + k];
                    M[i * 4 + j] += L0[i * 4 + k] * L0[j * 4 + k];
                }
            }
        }
        for (size_t i = 0; i < 4; ++i) {
            for (size_t j = i + 1; j < 4; ++j) {
                K[j * 4 + i] = K[i * 4 + j];
                M[j * 4 + i] = M[i * 4 + j];
            }
        }
        auto const [ld, Vd] = generalized_sym_eigen(K, M, 4);
        double e_double = 0.0;
        for (size_t k = 0; k < 4; ++k)
            e_double = std::max(e_double, std::abs(ld[k] - lam[k]));
        double o_double = 0.0;
        for (size_t k = 0; k < 4; ++k) {
            for (size_t l = 0; l < 4; ++l) {
                double vmv = 0.0;
                for (size_t i = 0; i < 4; ++i)
                    for (size_t j = 0; j < 4; ++j)
                        vmv += Vd[i * 4 + k] * M[i * 4 + j] * Vd[j * 4 + l];
                o_double = std::max(o_double, std::abs(vmv - (k == l)));
            }
        }
        CHECK(e_double < 1.0e-14); // measured 2.7e-15 (1.8e-15 without fused mult.-add)
        CHECK(o_double < 1.0e-14); // measured 6.7e-16 (8.9e-16)

        // a spread of 1e8. A stiff spring (1e8) and a soft one (1) in a chain of two
        // masses: the soft mode is a property of the pencil to the last digit, the
        // closed form omega^2 = qc / (qa omega_hi^2) of det(K - omega^2 M) = 0 computes
        // it without cancellation, and the solver returns it to rounding -- sym_eigen's
        // stopping rule, relative to the whole matrix, loses nothing here
        double e_low = 0.0;
        double e_high = 0.0;
        for (auto [m1, m2] : {std::pair{1.0, 1.0}, {3.0, 0.5}}) {
            double const k1 = 1.0e8;
            double const k2 = 1.0;
            std::vector<double> const Kc{k1 + k2, -k2, -k2, k2};
            std::vector<double> const Mc{m1, 0.0, 0.0, m2};
            double const qa = m1 * m2;
            double const qb = (k1 + k2) * m2 + k2 * m1;
            double const qc = k1 * k2;
            double const hi = (qb + std::sqrt(qb * qb - 4.0 * qa * qc)) / (2.0 * qa);
            double const lo = qc / (qa * hi);
            auto const lc = generalized_sym_eigen(Kc, Mc, 2).first;
            e_low = std::max(e_low, std::abs(lc[0] - lo) / lo);
            e_high = std::max(e_high, std::abs(lc[1] - hi) / hi);
        }
        CHECK(e_low < 1.0e-15);  // measured 0
        CHECK(e_high < 1.0e-15); // measured 3.0e-16
        // ... while a pencil whose spread is mixed into every entry (eigenvalues 1 .. 1e8
        // through a full M and a rotation) carries the absolute error eps |K| that any
        // backward-stable solver carries: the smallest eigenvalue to about eps * 1e8
        std::mt19937 rng(20261222);
        std::normal_distribution<double> nd(0.0, 1.0);
        size_t const n = 5;
        std::array<double, 5> const spread{1.0, 10.0, 1.0e3, 1.0e6, 1.0e8};
        std::vector<double> b(n * n), Mm(n * n, 0.0), S(n * n, 0.0);
        for (auto& x : b)
            x = nd(rng);
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                for (size_t k = 0; k < n; ++k)
                    Mm[i * n + j] += b[i * n + k] * b[j * n + k];
                S[i * n + j] = b[i * n + j] + b[j * n + i];
            }
            Mm[i * n + i] += 1.0;
        }
        auto const Q = detail::sym_eigen(S, n).vectors; // orthonormal
        auto const Lm = detail::cholesky(Mm, n);
        std::vector<double> lqm(n * n, 0.0), Km(n * n, 0.0);
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j)
                for (size_t k = 0; k < n; ++k)
                    lqm[i * n + j] += Lm[i * n + k] * Q[k * n + j];
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j)
                for (size_t k = 0; k < n; ++k)
                    Km[i * n + j] += lqm[i * n + k] * spread[k] * lqm[j * n + k];
        for (size_t i = 0; i < n; ++i)
            for (size_t j = i + 1; j < n; ++j)
                Km[j * n + i] = Km[i * n + j];
        auto const lm = generalized_sym_eigen(Km, Mm, n).first;
        double const e_mixed = std::abs(lm[0] - spread[0]) / spread[0];
        CHECK(e_mixed < 2.0e-8); // measured 2.4e-9 (6.7e-10 without fused multiply-add);
                                 // eps * 1e8 = 2.2e-8
        CHECK(std::abs(lm[4] - spread[4]) / spread[4] < 1.0e-14);

        // float
        auto const f = generalized_sym_eigen(std::vector<float>{2, 1, 1, 2},
                                             std::vector<float>{2, 0, 0, 2}, 2)
                           .first;
        CHECK(std::abs(f[0] - 0.5f) < 1e-6f);
        CHECK(std::abs(f[1] - 1.5f) < 1e-6f);

        // refused, each with its own message
        std::vector<double> const I2{1, 0, 0, 1};
        CHECK_THROWS_WITH_AS(
            (void)generalized_sym_eigen(std::vector<double>{1, 2, 3}, I2, 2),
            "hd::ga::generalized_sym_eigen: K and M must be n x n", Solver_error);
        CHECK_THROWS_WITH_AS(
            (void)generalized_sym_eigen(I2, std::vector<double>{1, 0, 0}, 2),
            "hd::ga::generalized_sym_eigen: K and M must be n x n", Solver_error);
        CHECK_THROWS_WITH_AS(
            (void)generalized_sym_eigen(std::vector<double>{1, 2, 0, 1}, I2, 2),
            "hd::ga::generalized_sym_eigen: K is not symmetric", Solver_error);
        CHECK_THROWS_WITH_AS(
            (void)generalized_sym_eigen(I2, std::vector<double>{1, 0.5, 0, 1}, 2),
            "hd::ga::generalized_sym_eigen: M is not symmetric", Solver_error);
        for (auto const& Mbad : {std::vector<double>{1, 0, 0, -1},          // indefinite
                                 std::vector<double>{1, 0, 0, 0},           // singular
                                 std::vector<double>{1, 1, 1, 1 + 0x1p-52}, // pivot eps
                                 std::vector<double>{1, 0, 0, std::nan("")}}) {
            CHECK_THROWS_WITH_AS((void)generalized_sym_eigen(I2, Mbad, 2),
                                 "hd::ga::generalized_sym_eigen: M is not positive "
                                 "definite",
                                 Solver_error);
        }
        // ... but a pivot above n eps max(M_ii) is a matrix, however ill-conditioned
        CHECK_NOTHROW(
            (void)generalized_sym_eigen(I2, std::vector<double>{1, 1, 1, 1 + 1e-12}, 2));
        CHECK_THROWS_WITH_AS(
            (void)generalized_sym_eigen(std::vector<double>{2, 1, 1, 2}, I2, 2, 0),
            "hd::ga::generalized_sym_eigen: no convergence in max_sweeps sweeps",
            Solver_error);
        CHECK_THROWS_WITH_AS((void)detail::cholesky(std::vector<double>{1, 2, 3}, 2),
                             "cholesky: the matrix is not n x n", Solver_error);
        CHECK_THROWS_WITH_AS((void)detail::cholesky(std::vector<double>{1, 0, 0, -1}, 2),
                             "cholesky: the matrix is not positive definite",
                             Solver_error);
        fmt::println(
            "  a double eigenvalue to {:.1e} (M-orthonormal to {:.1e}); a spread "
            "of 1e8: the stiff-and-soft chain's soft mode to {:.1e}, a mixed "
            "pencil's smallest eigenvalue to {:.1e}",
            e_double, o_double, e_low, e_mixed);
    }
}
TEST_SUITE("quadrature from the stencil generator")
{
    TEST_CASE("make_quadrature: the classical rules, their exactness and their orders")
    {
        // stencil_t's compact mode as a quadrature generator (ga_usr_fd.hpp): the five
        // rules of the probe, their weights against the textbook, the order stencil_t
        // reports against the measured order of the composite rule
        double const g = 0.5 / std::sqrt(3.0);
        struct classical {
            char const* name;
            std::vector<double> nodes, d_nodes, weights, d_weights;
            int order;
        };
        std::vector<classical> const rules{
            {"trapezoid", {0.0, 1.0}, {}, {0.5, 0.5}, {}, 2},
            {"Simpson", {0.0, 0.5, 1.0}, {}, {1.0 / 6.0, 4.0 / 6.0, 1.0 / 6.0}, {}, 4},
            {"Simpson 3/8",
             {0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0},
             {},
             {0.125, 0.375, 0.375, 0.125},
             {},
             4},
            {"Gauss 2-point", {0.5 - g, 0.5 + g}, {}, {0.5, 0.5}, {}, 4},
            // integral = h/2 (f(a) + f(b)) - h^2/12 (f'(b) - f'(a))
            {"Euler-Maclaurin",
             {0.0, 1.0},
             {0.0, 1.0},
             {0.5, 0.5},
             {1.0 / 12.0, -1.0 / 12.0},
             4}};
        for (auto const& c : rules) {
            CAPTURE(c.name);
            quadrature_rule const r = make_quadrature(0.0, 1.0, c.nodes, c.d_nodes);
            CHECK(r.order == c.order);
            REQUIRE(r.weights.size() == c.weights.size());
            REQUIRE(r.d_weights.size() == c.d_weights.size());
            for (std::size_t j = 0; j < c.weights.size(); ++j)
                CHECK(r.weights[j] == doctest::Approx(c.weights[j]).epsilon(1.0e-13));
            for (std::size_t k = 0; k < c.d_weights.size(); ++k)
                CHECK(r.d_weights[k] == doctest::Approx(c.d_weights[k]).epsilon(1.0e-13));

            // exact for every power below the order, on an interval that is not [0, 1]
            // (the weights scale with its length, the f' weights with its square); the
            // power AT the order is not integrated exactly
            double const a = 0.3, b = 1.7;
            auto map = [&](double t) { return a + (b - a) * t; };
            std::vector<double> nodes, d_nodes;
            for (double t : c.nodes)
                nodes.push_back(map(t));
            for (double t : c.d_nodes)
                d_nodes.push_back(map(t));
            quadrature_rule const rab = make_quadrature(a, b, nodes, d_nodes);
            for (int k = 0; k <= c.order; ++k) {
                auto f = [k](double x) { return std::pow(x, k); };
                auto df = [k](double x) { return k == 0 ? 0.0 : k * std::pow(x, k - 1); };
                double const exact = (std::pow(b, k + 1) - std::pow(a, k + 1)) / (k + 1);
                double const got =
                    rab.d_nodes.empty() ? integrate(rab, f) : integrate(rab, f, df);
                CAPTURE(k);
                if (k < c.order) {
                    CHECK(std::abs(got - exact) < 1.0e-13 * std::abs(exact));
                }
                else {
                    CHECK(std::abs(got - exact) > 1.0e-6 * std::abs(exact));
                }
            }

            // the composite rule over N cells of [0, 1] on exp converges as h^order
            auto composite = [&](int N) {
                double const h = 1.0 / N, sum0 = 0.0;
                double sum = sum0;
                std::vector<double> cn, cd;
                for (double t : c.nodes)
                    cn.push_back(t * h);
                for (double t : c.d_nodes)
                    cd.push_back(t * h);
                quadrature_rule const cell = make_quadrature(0.0, h, cn, cd);
                for (int i = 0; i < N; ++i) {
                    auto f = [&](double x) { return std::exp(i * h + x); };
                    sum +=
                        cell.d_nodes.empty() ? integrate(cell, f) : integrate(cell, f, f);
                }
                return std::abs(sum - (std::exp(1.0) - 1.0));
            };
            double const measured = std::log2(composite(16) / composite(32));
            CHECK(measured == doctest::Approx(c.order).epsilon(0.02)); // 2.00 / 4.00
        }

        // printed with the spec forwarded to its numbers
        quadrature_rule const tz = make_quadrature(0.0, 1.0, {0.0, 1.0});
        CHECK(fmt::format("{}", tz) ==
              "quadrature_rule(order = 2, nodes = [0, 1], weights = [0.5, 0.5])");
        CHECK(fmt::format("{:.2f}", tz) ==
              "quadrature_rule(order = 2, nodes = [0.00, 1.00], weights = [0.50, 0.50])");

        // refused: an interval that is none, no nodes, a Hermite rule without f'
        CHECK_THROWS_AS((void)make_quadrature(1.0, 1.0, {1.0}), std::invalid_argument);
        CHECK_THROWS_AS((void)make_quadrature(0.0, 1.0, {}), std::invalid_argument);
        quadrature_rule const em = make_quadrature(0.0, 1.0, {0.0, 1.0}, {0.0, 1.0});
        CHECK_THROWS_AS((void)integrate(em, [](double x) { return x; }),
                        std::invalid_argument);
    }

    TEST_CASE("make_quadrature and stencil_t: points that determine no rule are refused")
    {
        // f at two points and f' at their midpoint: the product of the distances to the
        // two points has the data 0, 0, 0 there, so the data leave a polynomial of their
        // own degree open and the system is singular. Rounding solved it all the same,
        // with weights of 8e18 and the order 3 reported.
        char const* const refused = "hd::ga::stencil_t: the points determine no stencil "
                                    "(degenerate or ill-conditioned node set).";
        CHECK_THROWS_WITH_AS((void)make_quadrature(0.0, 1.0, {0.0, 1.0}, {0.5}), refused,
                             std::runtime_error);
        CHECK_THROWS_WITH_AS((void)make_quadrature(0.0, 1.0, {0.2, 0.8}, {0.5}), refused,
                             std::runtime_error);
        CHECK_THROWS_WITH_AS((void)make_quadrature(0.0, 1.0, {0.0, 1.0}, {0.0, 0.5, 1.0}),
                             refused, std::runtime_error);
        // the generator itself: f(0) and f''(0) from f(-1), f(1) and f'(0)
        using lhs = stencil_lhs;
        CHECK_THROWS_WITH_AS((void)stencil_t(0.0, lhs::f0, {-1.0, 1.0}, {0.0}, {}),
                             refused, std::runtime_error);
        CHECK_THROWS_WITH_AS((void)stencil_t(0.0, lhs::f2, {-1.0, 1.0}, {0.0}, {0.0}),
                             refused, std::runtime_error);

        // not refused: points near those, where a rule exists, however poor; a spacing
        // far from 1, and one that changes by nine orders of magnitude from point to
        // point
        CHECK(make_quadrature(0.0, 1.0, {0.0, 1.0}, {0.49}).order == 3);
        CHECK(make_quadrature(0.0, 1.0, {0.0, 1.0}, {0.25, 0.75}).order == 4);
        CHECK(stencil_t(0.0, lhs::f2, {-1.0e-9, 0.0, 1.0e-9}, {}, {0.0}).order == 2);
        CHECK(stencil_t(0.0, lhs::f2, {-1.0e9, 0.0, 1.0e9}, {}, {0.0}).order == 2);
        CHECK(stencil_t(0.0, lhs::f1, {0.0, 1.0e-9, 1.0}, {0.0}, {}).order == 2);
    }

    TEST_CASE(
        "make_quadrature: the trapezoid rule and its end correction on the integral "
        "of exp(x)")
    {
        // A worked example: the integral of exp over [0, 1], which is e - 1, on n cells.
        // Each cell by make_quadrature on its two ends (the trapezoid rule), and with f'
        // supplied at both ends (the corrected rule of Euler and Maclaurin; derivative
        // weights +h^2/12 at a and -h^2/12 at b). The f' terms stand on the right-hand
        // side of the stencil relation, so they enter the integral with a minus; kept
        // with the relation's own sign they double the trapezoid rule's error.
        value_t const exact = std::exp(value_t(1.0)) - 1.0;
        auto f = [](value_t x) { return std::exp(x); };
        auto errors = [&](int n) {
            value_t const h = 1.0 / value_t(n);
            value_t trap = 0.0, corr = 0.0, kept = 0.0;
            for (int k = 0; k < n; ++k) {
                value_t const a = value_t(k) * h, b = a + h;
                auto const t = make_quadrature(a, b, {a, b});
                auto const c = make_quadrature(a, b, {a, b}, {a, b});
                trap += integrate(t, f);
                corr += integrate(c, f, f);
                kept += integrate(t, f) - (c.d_weights[0] * f(a) + c.d_weights[1] * f(b));
            }
            return std::array<value_t, 3>{trap - exact, corr - exact, kept - exact};
        };
        auto const c = make_quadrature(0.0, 0.25, {0.0, 0.25}, {0.0, 0.25});
        CHECK(std::abs(c.d_weights[0] - 0.25 * 0.25 / 12.0) < 1.0e-15);
        CHECK(std::abs(c.d_weights[1] + 0.25 * 0.25 / 12.0) < 1.0e-15);
        auto const e4 = errors(4);
        auto const e32 = errors(32);
        // measured: 8.94e-3 / 1.40e-4, -9.31e-6 / -2.28e-9, 1.79e-2 / 2.80e-4
        CHECK(std::abs(e4[0] - 8.94e-3) < 0.01e-3);
        CHECK(std::abs(e4[1] + 9.31e-6) < 0.01e-6);
        CHECK(std::abs(e4[2] - 1.79e-2) < 0.01e-2);
        CHECK(std::abs(std::log2(e4[0] / e32[0]) / 3.0 - 2.0) < 0.01);
        CHECK(std::abs(std::log2(e4[1] / e32[1]) / 3.0 - 4.0) < 0.01);
        CHECK(std::abs(std::log2(e4[2] / e32[2]) / 3.0 - 2.0) < 0.01);
    }
}

TEST_SUITE("grid field")
{
    TEST_CASE("fd_step: a field that changes over a given length")
    {
        // h = h0 L max(1, |x| / L)^(1/(p+d)): the scheme's step for a field and a
        // position of size one, in units of L, growing with a root of the distance alone
        using hd::ga::field_length;
        fmt::println("fd_step: a field that changes over a given length");
        for (int const deriv : {1, 2}) {
            for (int const order : {2, 4}) {
                hd::ga::fd_scheme const sc = hd::ga::central_scheme(deriv, order);
                double const h0 = hd::ga::fd_step(sc, 0.0);
                for (double const L : {1.0e-3, 1.0, 40.0}) {
                    auto const h = [&](double x) {
                        return hd::ga::fd_step(sc, x, field_length(L));
                    };
                    CHECK(std::abs(h(0.0) / (h0 * L) - 1.0) < 1.0e-14);
                    CHECK(h(0.9 * L) == h(0.0));
                    CHECK(h(-3.0 * L) == h(3.0 * L));
                    CHECK(std::abs(h(1.0e6 * L) / h(0.0) -
                                   std::pow(1.0e6, 1.0 / (order + deriv))) < 1.0e-9);
                }
                // the length 1 at a position of size 1: the rule without a length
                CHECK(hd::ga::fd_step(sc, 0.5, field_length(1.0)) ==
                      hd::ga::fd_step(sc, 0.5));
            }
        }
        // what the operators use, the same rule with the scheme known to the compiler
        using diff = hd::ga::detail::central_diff<2, 4>;
        hd::ga::fd_scheme const sc = hd::ga::central_scheme(2, 4);
        for (double const x : {0.0, -7.0, 1.0e5}) {
            double const want = hd::ga::fd_step(sc, x, field_length(0.3));
            CHECK(std::abs(diff::step(x, field_length(0.3)) / want - 1.0) < 1.0e-12);
        }
        double const inf = std::numeric_limits<double>::infinity();
        for (double const L : {0.0, -1.0, inf, std::nan("")})
            CHECK_THROWS_AS(field_length{L}, std::invalid_argument);
    }

    TEST_CASE("central differences whose order the compiler knows")
    {
        // detail::central_diff has central_scheme()'s weights in closed form and
        // fd_step()'s constant as a root found at compile time: the same numbers as the
        // stencil generator's, at every order the operators are likely to be asked for
        fmt::println("central differences whose order the compiler knows");
        auto const check = []<int Deriv, int Order>(std::integral_constant<int, Deriv>,
                                                    std::integral_constant<int, Order>) {
            using diff = hd::ga::detail::central_diff<Deriv, Order>;
            hd::ga::fd_scheme const sc = hd::ga::central_scheme(Deriv, Order);
            CAPTURE(Deriv);
            CAPTURE(Order);
            REQUIRE(sc.nodes.size() == std::size_t(Order + 1));
            for (std::size_t q = 0; q < sc.nodes.size(); ++q) {
                int const k = int(sc.nodes[q]);
                double const pair = (k == 0) ? 0.0 : diff::weight(std::abs(k));
                double const want =
                    (Deriv == 1) ? ((k < 0) ? -pair : pair)
                                 : ((k == 0) ? diff::center * diff::weight(1) : pair);
                CHECK(std::abs(sc.weights[q] - want) < 1.0e-13);
            }
            CHECK(hd::ga::detail::is_central_scheme<Deriv, Order>(sc));
            hd::ga::fd_scheme changed = sc;
            changed.weights.back() *= 1.0 + 1.0e-9;
            CHECK(!hd::ga::detail::is_central_scheme<Deriv, Order>(changed));
            for (double const scale : {0.0, 0.5, -3.0, 1.0e6}) {
                double const want = hd::ga::fd_step(sc, scale);
                CHECK(std::abs(diff::step(scale) - want) < 1.0e-12 * want);
            }
        };
        [&]<int... K>(std::integer_sequence<int, K...>) {
            (check(std::integral_constant<int, 1>{},
                   std::integral_constant<int, 2 * K + 2>{}),
             ...);
            (check(std::integral_constant<int, 2>{},
                   std::integral_constant<int, 2 * K + 2>{}),
             ...);
        }(std::make_integer_sequence<int, 4>{});
    }

    TEST_CASE("grid_field: layout, wrap-around, refusal and sampling")
    {
        // a non-cubic grid, so a swapped axis order cannot coincide with the right one
        grid_field<vec3d, 3> g({3, 4, 5}, {0.5, 0.25, 0.1}, {1.0, -2.0, 0.3});
        using idx3 = grid_field<vec3d, 3>::index;

        // ---- 1. the layout: axis 0 fastest, every entry once, index_of inverts it ----
        CHECK(g.size() == 60);
        CHECK(g.linear({1, 0, 0}) == 1);
        CHECK(g.linear({0, 1, 0}) == 3);
        CHECK(g.linear({0, 0, 1}) == 12);
        std::vector<int> seen(g.size(), 0);
        bool inverted = true;
        for (std::ptrdiff_t k = 0; k < 5; ++k)
            for (std::ptrdiff_t j = 0; j < 4; ++j)
                for (std::ptrdiff_t i = 0; i < 3; ++i) {
                    std::size_t const lin = g.linear({i, j, k});
                    ++seen[lin];
                    inverted = inverted && g.index_of(lin) == idx3{i, j, k};
                }
        CHECK(inverted);
        CHECK(std::all_of(seen.begin(), seen.end(), [](int c) { return c == 1; }));
        CHECK_THROWS_AS((void)g.index_of(60), std::invalid_argument);

        // ---- 2. positions and sampling: every node holds f(origin + index h) ----------
        g.sample([](vec3d const& r) { return r; }); // the position field itself
        bool sampled = true;
        for (std::ptrdiff_t k = 0; k < 5; ++k)
            for (std::ptrdiff_t j = 0; j < 4; ++j)
                for (std::ptrdiff_t i = 0; i < 3; ++i) {
                    // the library's equality (a few ulps): a * b + c may or may not be
                    // contracted into one FMA, here and in the header alike
                    sampled = sampled && g(i, j, k) == vec3d{1.0 + value_t(i) * 0.5,
                                                             -2.0 + value_t(j) * 0.25,
                                                             0.3 + value_t(k) * 0.1};
                }
        CHECK(sampled);

        // ---- 3. wrap-around: a periodic axis takes every integer index modulo n -------
        CHECK(&g(-1, 0, 0) == &g(2, 0, 0));
        CHECK(&g(3, 4, 5) == &g(0, 0, 0));
        CHECK(&g(-7, 9, -11) == &g(2, 1, 4)); // -7 = 2 mod 3, 9 = 1 mod 4, -11 = 4 mod 5
        // ... the value repeats, the position does not: one spacing before the origin
        CHECK(g.point({-1, 0, 0}).x == 0.5);
        // a periodic field read at a wrapped index is the field at the unwrapped position
        grid_field<value_t, 1> p({16}, {pi / 8.0});
        p.sample([](value_t x) { return std::sin(x); });
        value_t worst = 0.0;
        for (std::ptrdiff_t i = -40; i <= 40; ++i)
            worst = std::max(worst, std::abs(p(i) - std::sin(p.point({i}))));
        CHECK(worst < 1.0e-14); // measured 2026-12-13: 1.1e-15
        CHECK(p.length(0) == doctest::Approx(2.0 * pi));

        // ---- 4. a bounded axis refuses an index outside 0 .. n - 1 --------------------
        grid_field<value_t, 2> b({4, 5}, {0.1, 0.2}, {},
                                 {grid_boundary::bounded, grid_boundary::periodic});
        CHECK_THROWS_AS((void)b(-1, 0), std::invalid_argument);
        CHECK_THROWS_AS((void)b(4, 0), std::invalid_argument);
        CHECK(&b(3, -1) == &b(3, 4)); // the periodic axis beside it still wraps
        CHECK(b.length(0) == doctest::Approx(0.3));
        CHECK(b.length(1) == doctest::Approx(1.0));
        b.sample([](vec2d const& r) { return r.x + 10.0 * r.y; });
        CHECK(std::abs(b(3, 2) - 4.3) < 1.0e-14); // 0.3 + 10 * 0.4

        // ---- 5. a grid without nodes, or with a spacing that is no length, is refused
        // --
        CHECK_THROWS_AS((grid_field<value_t, 1>({0}, {0.1})), std::invalid_argument);
        CHECK_THROWS_AS((grid_field<value_t, 1>({4}, {0.0})), std::invalid_argument);
        CHECK_THROWS_AS((grid_field<value_t, 1>({4}, {-0.1})), std::invalid_argument);
        CHECK_THROWS_AS(
            (grid_field<value_t, 1>({4}, {std::numeric_limits<value_t>::quiet_NaN()})),
            std::invalid_argument);
    }
}

TEST_SUITE("grid derivative")
{
    TEST_CASE("grid_derivative: exact on polynomials, its order on periodic and bounded "
              "axes")
    {
        // ---- 1. a bounded axis: every power up to the scheme's degree is
        // differentiated exactly -- the one-sided closures at both ends included -- and
        // the next power is not. The degree is the order for the first derivative and
        // one more for the second, which a centered scheme gains from symmetry and the
        // closures (order + 2 nodes) reach as well
        for (int deriv : {1, 2}) {
            for (int order : {2, 4, 6}) {
                CAPTURE(deriv);
                CAPTURE(order);
                grid_field<value_t, 1> g({13}, {0.15}, {-0.7}, {grid_boundary::bounded});
                int const degree = order + (deriv == 2 ? 1 : 0);
                for (int k = 0; k <= degree + 1; ++k) {
                    g.sample([k](value_t x) { return std::pow(x, k); });
                    auto const d = grid_derivative(g, 0, deriv, order);
                    value_t worst = 0.0, scale = 1.0;
                    for (std::ptrdiff_t i = 0; i < 13; ++i) {
                        value_t const x = g.point({i});
                        value_t const exact =
                            deriv == 1 ? (k == 0 ? 0.0 : k * std::pow(x, k - 1))
                                       : (k < 2 ? 0.0 : k * (k - 1) * std::pow(x, k - 2));
                        worst = std::max(worst, std::abs(d(i) - exact));
                        scale = std::max(scale, std::abs(exact));
                    }
                    CAPTURE(k);
                    if (k <= degree) {
                        CHECK(worst < 1.0e-10 * scale);
                    }
                    else {
                        CHECK(worst > 1.0e-8 * scale); // the first power it cannot reach
                    }
                }
            }
        }

        // ---- 2. a periodic axis: the measured order on a sine, N = 32 -> 64 --------
        auto periodic_error = [](int N, int deriv, int order) {
            value_t const L = 2.0 * pi;
            grid_field<value_t, 1> g({std::size_t(N)}, {L / N}, {0.3});
            g.sample([](value_t x) { return std::sin(3.0 * x); });
            auto const d = grid_derivative(g, 0, deriv, order);
            value_t worst = 0.0;
            for (std::ptrdiff_t i = 0; i < N; ++i) {
                value_t const x = g.point({i});
                value_t const exact =
                    deriv == 1 ? 3.0 * std::cos(3.0 * x) : -9.0 * std::sin(3.0 * x);
                worst = std::max(worst, std::abs(d(i) - exact));
            }
            return worst;
        };
        for (int deriv : {1, 2}) {
            for (int order : {2, 4, 6}) {
                value_t const measured = std::log2(periodic_error(32, deriv, order) /
                                                   periodic_error(64, deriv, order));
                CAPTURE(deriv);
                CAPTURE(order);
                // measured 1.98 / 3.95 / 5.92 (deriv 1), 1.98 / 3.96 / 5.94 (deriv 2)
                CHECK(std::abs(measured - order) < 0.1);
            }
        }

        // ---- 3. a bounded axis on a smooth non-periodic function: the same order
        // globally, the closures' error at the ends stated beside the interior's -------
        auto bounded_errors = [](int N, int deriv, int order) {
            grid_field<value_t, 1> g({std::size_t(N + 1)}, {1.0 / N}, {0.2},
                                     {grid_boundary::bounded});
            g.sample([](value_t x) { return std::exp(1.5 * x); });
            auto const d = grid_derivative(g, 0, deriv, order);
            value_t end = 0.0, inside = 0.0;
            for (std::ptrdiff_t i = 0; i <= N; ++i) {
                value_t const exact =
                    (deriv == 1 ? 1.5 : 2.25) * std::exp(1.5 * g.point({i}));
                value_t const e = std::abs(d(i) - exact);
                bool const near_end = i < order / 2 + 1 || i > N - order / 2 - 1;
                (near_end ? end : inside) = std::max(near_end ? end : inside, e);
            }
            return std::pair{end, inside};
        };
        for (int deriv : {1, 2}) {
            for (int order : {2, 4, 6}) {
                // N = 16 -> 32: at N = 64 the order-6 second derivative's interior
                // error (5.6e-12) meets the rounding floor eps |f| / h^2 ~ 2e-12
                auto const [e32, i32] = bounded_errors(16, deriv, order);
                auto const [e64, i64] = bounded_errors(32, deriv, order);
                CAPTURE(deriv);
                CAPTURE(order);
                // measured at the ends 1.95 / 3.89 / 5.82, inside 1.87 / 3.80 / 5.73
                // (deriv 1; deriv 2 within 0.03 of these): N = 16 is not yet asymptotic
                CHECK(std::abs(std::log2(e32 / e64) - order) < 0.3);
                CHECK(std::abs(std::log2(i32 / i64) - order) < 0.3);
                fmt::println(
                    "    grid_derivative, bounded: deriv {}, order {}: end error "
                    "{:.2e}, inside {:.2e} (N = 32)",
                    deriv, order, e64, i64);
            }
        }

        // ---- 4. a 3D grid: the derivative along each axis is the field's -------------
        grid_field<value_t, 3> g3(
            {16, 12, 10}, {0.1, 0.12, 0.15}, {0.0, -0.3, 0.2},
            {grid_boundary::periodic, grid_boundary::bounded, grid_boundary::bounded});
        g3.sample([](vec3d const& r) {
            return std::sin(2.0 * pi * r.x / 1.6) * r.y * r.y + r.z;
        });
        value_t w0 = 0.0, w1 = 0.0, w2 = 0.0;
        auto const d0 = grid_derivative(g3, 0, 1, 6);
        auto const d1 = grid_derivative(g3, 1, 1, 2); // exact: quadratic in y
        auto const d2 = grid_derivative(g3, 2, 1, 2); // exact: linear in z
        for (std::size_t lin = 0; lin < g3.size(); ++lin) {
            auto const idx = g3.index_of(lin);
            vec3d const r = g3.point(idx);
            value_t const s = std::sin(2.0 * pi * r.x / 1.6);
            value_t const c = std::cos(2.0 * pi * r.x / 1.6) * 2.0 * pi / 1.6;
            w0 = std::max(w0, std::abs(d0(idx) - c * r.y * r.y));
            w1 = std::max(w1, std::abs(d1(idx) - s * 2.0 * r.y));
            w2 = std::max(w2, std::abs(d2(idx) - 1.0));
        }
        CHECK(w0 < 2.0e-4);  // order 6, 16 points per period: measured 1.04e-4
        CHECK(w1 < 1.0e-12); // exact
        CHECK(w2 < 1.0e-12); // exact

        // ---- 5. refused: no such axis, a third derivative, an odd order, too few nodes
        // -
        CHECK_THROWS_AS((void)grid_derivative(g3, 3, 1), std::invalid_argument);
        CHECK_THROWS_AS((void)grid_derivative(g3, 0, 3), std::invalid_argument);
        CHECK_THROWS_AS((void)grid_derivative(g3, 0, 1, 3), std::invalid_argument);
        grid_field<value_t, 1> tiny({4}, {0.1});
        CHECK_THROWS_AS((void)grid_derivative(tiny, 0, 1, 4), std::invalid_argument);
    }

    TEST_CASE("fd schemes: the centered and the staggered schemes are exactly symmetric")
    {
        // On nodes placed symmetrically about x0 the weights are even (an interpolation,
        // a second derivative) or odd (a first derivative), and the middle weight of an
        // odd centered scheme is zero. The solve that finds them leaves a few ulps of
        // asymmetry, which central_scheme and staggered_scheme take out -- so a centered
        // first derivative applies 2m weights, not 2m + 1 with a middle one of 1e-16.
        auto check = [](fd_scheme const& sc, fd_scheme const& raw) {
            std::size_t const n = sc.weights.size();
            bool const odd = (sc.deriv % 2) != 0;
            double big = 0.0, moved = 0.0;
            for (std::size_t k = 0; k < n; ++k) {
                double const mirror = sc.weights[n - 1 - k];
                CHECK(sc.weights[k] == (odd ? -mirror : mirror));
                big = std::max(big, std::abs(raw.weights[k]));
                moved = std::max(moved, std::abs(sc.weights[k] - raw.weights[k]));
            }
            if (odd && n % 2 == 1) CHECK(sc.weights[n / 2] == 0.0);
            // the solve's own weights to a few ulps: measured 2026-12-13 up to 2.2e-15
            // relative, 4.3e-15 compiled without FMA contraction
            CHECK(moved <= 32.0 * std::numeric_limits<double>::epsilon() * big);
        };
        for (int order : {2, 4, 6, 8}) {
            CAPTURE(order);
            int const m = order / 2;
            for (int deriv : {1, 2}) {
                std::vector<double> nodes;
                for (int i = -m; i <= m; ++i)
                    nodes.push_back(double(i));
                check(central_scheme(deriv, order),
                      make_scheme(0.0, deriv, nodes, {0.0}));
            }
            for (int deriv : {0, 1, 2}) {
                int const ms = (deriv == 0) ? m : m + deriv - 1;
                std::vector<double> nodes;
                for (int i = -ms; i <= ms; ++i) {
                    if (i != 0)
                        nodes.push_back((i < 0) ? double(i) + 0.5 : double(i) - 0.5);
                }
                check(staggered_scheme(deriv, order),
                      make_scheme(0.0, deriv, nodes, {0.0}));
            }
        }
    }

    TEST_CASE("grid_field: a conducting axis -- the grid of a bounded one, a field by "
              "its blades")
    {
        // A conducting axis has its walls at the first and last node: its nodes, its
        // length and its half positions are a bounded axis's (the half position past the
        // last node lies outside), an index outside it is refused. Its derivatives take
        // their samples past a wall from the field's image, whose sign each component
        // takes from its blade -- a plain number has none, so it is refused there.
        grid_field<value_t, 1> per({7}, {0.5});
        grid_field<value_t, 1> bnd({7}, {0.5}, {}, {grid_boundary::bounded});
        grid_field<value_t, 1> wal({7}, {0.5}, {}, {grid_boundary::conducting});
        CHECK(per.length(0) == 3.5);
        CHECK(bnd.length(0) == 3.0);
        CHECK(wal.length(0) == 3.0);
        CHECK_THROWS_AS((void)wal(7), std::invalid_argument);
        CHECK_THROWS_AS((void)wal(-1), std::invalid_argument);
        CHECK_NOTHROW((void)per(7));
        CHECK_THROWS_AS((void)grid_derivative(wal, 0, 1, 2), std::invalid_argument);
        CHECK_NOTHROW((void)grid_derivative(bnd, 0, 1, 2));
        staggered_field<vec2d, 2> s({5, 4}, {1.0, 1.0}, {},
                                    {grid_boundary::conducting, grid_boundary::periodic});
        CHECK(s.holds({3, 0}, 1u));  // e1 at x = 3.5: inside
        CHECK(!s.holds({4, 0}, 1u)); // e1 at x = 4.5: past the wall
        CHECK(s.holds({4, 0}, 2u));  // e2 at x = 4: on the wall
        CHECK(s.holds({0, 3}, 2u));  // across the periodic y
    }

    TEST_CASE("grid_derivative: a bounded axis takes the centered scheme inside")
    {
        // Inside a bounded axis -- wherever the centered footprint fits -- the derivative
        // is the periodic axis's, the same weights on the same samples, to the bit; only
        // the closures near the ends differ.
        std::size_t const n = 23;
        value_t const h = 0.07;
        auto f = [](value_t x) { return std::sin(value_t(1.3) * x) + x * x; };
        grid_field<value_t, 1> per({n}, {h});
        grid_field<value_t, 1> bnd({n}, {h}, {}, {grid_boundary::bounded});
        per.sample(f);
        bnd.sample(f);
        for (int deriv : {1, 2}) {
            for (int order : {2, 4, 6}) {
                CAPTURE(deriv);
                CAPTURE(order);
                auto const dp = grid_derivative(per, 0, deriv, order);
                auto const db = grid_derivative(bnd, 0, deriv, order);
                std::size_t const m = std::size_t(order / 2);
                int same = 0;
                for (std::size_t i = m; i + m < n; ++i)
                    same += (dp.values()[i] == db.values()[i]) ? 1 : 0;
                CHECK(same == int(n - 2 * m));
                // the falsifier: at the first node the periodic scheme wraps, the bounded
                // one closes one-sidedly
                CHECK(dp.values()[0] != db.values()[0]);
            }
        }
    }

    TEST_CASE("fd schemes: the phase speed of a wave at eight points per wavelength")
    {
        // ga_docu.pdf, "Fields on a grid": a scheme turns exp(ikx) into i k' exp(ikx)
        // with its effective wavenumber k', and a discrete wave travels at c k'/k. At kh
        // = pi/4 the centered schemes of order 2 and 4 are 10 % and 1.2 % low, the
        // staggered ones 2.6 % and 0.17 %. At order 2, k'h = sin(kh) centered and 2
        // sin(kh/2) staggered; at the zigzag kh = pi that is 0 and 2.
        auto effective = [](fd_scheme const& sc, double kh) {
            double sum = 0.0;
            for (std::size_t i = 0; i < sc.nodes.size(); ++i)
                sum += sc.weights[i] * std::sin(sc.nodes[i] * kh);
            return sum;
        };
        double const kh = hd::ga::pi / 4.0;
        auto low = [&](fd_scheme const& sc) { // in percent
            return 100.0 * (1.0 - effective(sc, kh) / kh);
        };
        CHECK(std::abs(low(central_scheme(1, 2)) - 9.97) < 0.01);
        CHECK(std::abs(low(central_scheme(1, 4)) - 1.18) < 0.01);
        CHECK(std::abs(low(staggered_scheme(1, 2)) - 2.55) < 0.01);
        CHECK(std::abs(low(staggered_scheme(1, 4)) - 0.172) < 0.001);
        for (double const w : {0.3, kh, 2.0, double(hd::ga::pi)}) {
            CAPTURE(w);
            CHECK(std::abs(effective(central_scheme(1, 2), w) - std::sin(w)) < 1.0e-14);
            CHECK(std::abs(effective(staggered_scheme(1, 2), w) -
                           2.0 * std::sin(w / 2.0)) < 1.0e-14);
        }
        CHECK(std::abs(effective(central_scheme(1, 6), hd::ga::pi)) < 1.0e-14);
    }
}

TEST_SUITE("the layouts of a discretized field")
{
    TEST_CASE("fd schemes: dispersion of the central and the staggered first derivative, "
              "and the zigzag mode")
    {
        // A first-derivative scheme with offsets x_j (in steps h) and weights w_j maps
        // exp(i k x) to i kt exp(i k x), kt h = sum_j w_j sin(k h x_j): its dispersion.
        // The library's schemes against the textbook dispersion relations, and the
        // zigzag mode that tells a collocated layout from a staggered one
        auto kt = [](fd_scheme const& sc, double kh) {
            double s = 0.0;
            for (std::size_t j = 0; j < sc.nodes.size(); ++j)
                s += sc.weights[j] * std::sin(kh * sc.nodes[j]);
            return s;
        };
        fd_scheme const c2 = central_scheme(1, 2), c4 = central_scheme(1, 4);
        fd_scheme const s2 = staggered_scheme(1, 2), s4 = staggered_scheme(1, 4);
        for (double kh : {0.25 * pi, 0.5 * pi, 0.75 * pi, pi}) {
            CAPTURE(kh);
            CHECK(std::abs(kt(c2, kh) - std::sin(kh)) < 1.0e-14);
            CHECK(std::abs(kt(c4, kh) - (8.0 * std::sin(kh) - std::sin(2.0 * kh)) / 6.0) <
                  1.0e-14);
            CHECK(std::abs(kt(s2, kh) - 2.0 * std::sin(0.5 * kh)) < 1.0e-14);
            CHECK(std::abs(kt(s4, kh) - (27.0 * std::sin(0.5 * kh) - std::sin(1.5 * kh)) /
                                            12.0) < 1.0e-14);
        }
        // the zigzag (-1)^i, kh = pi: a centered collocated scheme cannot see it, the
        // staggered one resolves it
        CHECK(std::abs(kt(c2, pi)) < 1.0e-15);
        CHECK(std::abs(kt(c4, pi)) < 1.0e-15);
        CHECK(kt(s2, pi) == doctest::Approx(2.0));
        CHECK(kt(s4, pi) == doctest::Approx(7.0 / 3.0));

        // ... so on a periodic grid the zigzag is a frozen mode of grid_derivative, at
        // every order, while a resolved mode is not annihilated
        for (int order : {2, 4, 6}) {
            grid_field<value_t, 1> z({64}, {1.0 / 64.0});
            z.sample([&](value_t x) { return std::cos(64.0 * pi * x); }); // (-1)^i
            auto const dz = grid_derivative(z, 0, 1, order);
            value_t zig = 0.0;
            for (value_t v : dz.values())
                zig = std::max(zig, std::abs(v));
            CAPTURE(order);
            CHECK(zig < 1.0e-12); // measured 0 / 1.2e-14 / 7.6e-14: the rounding of cos
            z.sample([&](value_t x) { return std::cos(16.0 * pi * x); }); // kh = pi / 4
            auto const dr = grid_derivative(z, 0, 1, order);
            value_t res = 0.0;
            for (value_t v : dr.values())
                res = std::max(res, std::abs(v));
            CHECK(res > 10.0);
        }
    }
}

TEST_SUITE("the staggered grid field")
{
    TEST_CASE(
        "make_scheme: the interpolation mode (deriv 0) against Lagrange and Hermite "
        "interpolation")
    {
        // ---- 1. on any node set, the weights are the Lagrange basis at x0 ------------
        // (x0 between the nodes, off-center, and outside them: an extrapolation)
        std::vector<std::pair<std::vector<double>, double>> const sets{
            {{-1.0, 0.3, 1.7}, 0.9},
            {{0.0, 1.0, 2.0, 3.0}, 1.5},
            {{-2.5, -1.0, 0.5, 0.75, 3.0}, 0.1},
            {{0.0, 1.0, 2.0}, 2.6},
            {{0.0, 0.1, 0.35, 0.4, 0.8, 1.0}, 0.55}};
        double basis = 0.0, exact = 0.0;
        for (auto const& [x, x0] : sets) {
            fd_scheme const sc = make_scheme(x0, 0, x, {x0});
            CHECK(sc.deriv == 0);
            CHECK(sc.order == int(x.size())); // m samples: O(h^m)
            for (std::size_t k = 0; k < x.size(); ++k) {
                double l = 1.0;
                for (std::size_t j = 0; j < x.size(); ++j)
                    if (j != k) l *= (x0 - x[j]) / (x[k] - x[j]);
                basis = std::max(basis, std::abs(sc.weights[k] - l));
            }
            // exact for every degree below the order; the degree of the order misses
            // by its leading term, trunc_err * m!
            for (int deg = 0; deg <= sc.order; ++deg) {
                double sum = 0.0;
                for (std::size_t k = 0; k < x.size(); ++k)
                    sum += sc.weights[k] * std::pow(x[k] - x0, deg);
                double const want = (deg == 0) ? 1.0 : 0.0;
                if (deg < sc.order) {
                    exact = std::max(exact, std::abs(sum - want));
                }
                else {
                    CHECK(std::abs(sum - sc.trunc_err * fact(deg)) <
                          1.0e-12 * std::abs(sum));
                    CHECK(std::abs(sum) > 1.0e-6);
                }
            }
        }
        CHECK(basis < 1.0e-13); // measured 2026-12-13: 4.4e-15
        CHECK(exact < 1.0e-13); // measured 2.6e-15

        // ---- 2. the midpoint weights: staggered_scheme(0, order)
        // -----------------------
        auto same = [](std::vector<double> const& a, std::vector<double> const& b) {
            double w = 0.0;
            for (std::size_t k = 0; k < a.size(); ++k)
                w = std::max(w, std::abs(a[k] - b[k]));
            return a.size() == b.size() && w < 1.0e-15;
        };
        fd_scheme const m2 = staggered_scheme(0, 2), m4 = staggered_scheme(0, 4),
                        m6 = staggered_scheme(0, 6);
        CHECK(same(m2.weights, {0.5, 0.5}));
        CHECK(same(m4.weights, {-1.0 / 16.0, 9.0 / 16.0, 9.0 / 16.0, -1.0 / 16.0}));
        CHECK(same(m6.weights, {3.0 / 256.0, -25.0 / 256.0, 150.0 / 256.0, 150.0 / 256.0,
                                -25.0 / 256.0, 3.0 / 256.0}));
        CHECK(m2.order == 2);
        CHECK(m4.order == 4);
        CHECK(m6.order == 6);
        CHECK(m2.trunc_err == doctest::Approx(0.125)); // f(0) + h^2 f''(0) / 8

        // ---- 3. Hermite: f and f' at both ends of [0, 1], the value at 1/2
        // --------------- the cubic Hermite interpolant there: (f0 + f1) / 2 + (f0' -
        // f1') / 8
        fd_scheme const herm = make_scheme(0.5, 0, {0.0, 1.0}, {0.5}, {0.0, 1.0});
        CHECK(same(herm.weights, {0.5, 0.5}));
        CHECK(same(herm.aux_weights, {0.125, -0.125}));
        CHECK(herm.order == 4);
        CHECK(herm.aux_deriv() == 1);

        // ---- 4. applied, an interpolation carries no power of h ---------------------
        auto cubic = [](double x) { return 2.0 * x * x * x - x * x + 0.5 * x - 3.0; };
        double const at = 0.37, h = 0.1;
        double const v =
            apply_scheme<double>(m4, [&](double off) { return cubic(at + off); }, h);
        CHECK(std::abs(v - cubic(at)) < 1.0e-14);

        // ---- 5. refused: x0 on a node, a lhs other than {x0}, deriv 3, no balanced step
        CHECK_THROWS_WITH_AS(make_scheme(1.0, 0, {0.0, 1.0, 2.0}, {1.0}),
                             "hd::ga::stencil_t: an interpolation at one of its own f "
                             "points is that point's value; x0 must lie between them.",
                             std::invalid_argument);
        CHECK_THROWS_AS(make_scheme(0.5, 0, {0.0, 1.0}, {0.0}), std::invalid_argument);
        CHECK_THROWS_AS(make_scheme(0.5, 0, {0.0, 1.0}, {0.25, 0.5}),
                        std::invalid_argument);
        CHECK_THROWS_AS(make_scheme(0.5, 3, {0.0, 1.0, 2.0}, {0.5}),
                        std::invalid_argument);
        CHECK_THROWS_AS(make_scheme(0.5, 0, {0.0}, {0.5}), std::invalid_argument);
        CHECK_THROWS_AS(central_scheme(0, 2), std::invalid_argument); // x0 is a node
        CHECK_THROWS_AS(staggered_scheme(3, 2), std::invalid_argument);
        CHECK_THROWS_WITH_AS((void)fd_step(m4, 1.0),
                             "fd_step: an interpolation (deriv 0) has no balanced step",
                             std::invalid_argument);
    }

    TEST_CASE("staggered_field: each component at its blade's cell, and the way to the "
              "nodes and back")
    {
        using B3 = grid_boundary;
        // the largest component difference (the EGA norms live in the algebra headers)
        auto dist = [](auto const& a, auto const& b) {
            using T = std::remove_cvref_t<decltype(a)>;
            using G = detail::grid_blades<T>;
            value_t d = 0.0;
            for (std::size_t c = 0; c < G::axes.size(); ++c)
                d = std::max(d, std::abs(G::get(a, c) - G::get(b, c)));
            return d;
        };
        // ---- 1. the placement: half a spacing past the node along the blade's axes --
        staggered_field<vec3d, 3> E({4, 5, 6}, {0.5, 0.25, 0.1}, {1.0, -2.0, 0.3},
                                    {B3::bounded, B3::periodic, B3::bounded});
        CHECK(E.point({1, 2, 3}, 5u) ==
              vec3d{1.0 + 1.5 * 0.5, -2.0 + 2.0 * 0.25, 0.3 + 3.5 * 0.1}); // axes 0 and 2
        CHECK(E.point({1, 2, 3}, 0u) == E.point({1, 2, 3}));
        CHECK(!E.holds({3, 0, 0}, 1u)); // past the last node of the bounded axis 0
        CHECK(E.holds({3, 0, 0}, 2u));
        CHECK(E.holds({0, 4, 0}, 2u)); // the periodic axis 1 wraps
        CHECK(!E.holds({0, 0, 5}, 4u));
        CHECK(E.holds({2, 0, 4}, 5u));

        // sampling the position field: each component is its own coordinate at its own
        // position, and zero where that position lies off the grid
        E.sample([](vec3d const& r) { return r; });
        staggered_field<bivec3d, 3> Bf = grid_like<bivec3d>(E);
        Bf.sample([](vec3d const& r) { return bivec3d{r.x, r.y, r.z}; });
        bool placed = true, zero = true;
        for (std::size_t lin = 0; lin < E.size(); ++lin) {
            auto const idx = E.index_of(lin);
            vec3d const e = E.values()[lin];
            bivec3d const b = Bf.values()[lin];
            // e1 / e2 / e3 on the edges along x / y / z
            placed = placed && (!E.holds(idx, 1u) || e.x == E.point(idx, 1u).x);
            placed = placed && e.y == E.point(idx, 2u).y;
            placed = placed && (!E.holds(idx, 4u) || e.z == E.point(idx, 4u).z);
            // e23 / e31 / e12 on the faces
            placed = placed && (!E.holds(idx, 6u) || b.x == E.point(idx, 6u).x);
            placed = placed && (!E.holds(idx, 5u) || b.y == E.point(idx, 5u).y);
            placed = placed && (!E.holds(idx, 3u) || b.z == E.point(idx, 3u).z);
            zero = zero && (E.holds(idx, 1u) || e.x == 0.0);
            zero = zero && (E.holds(idx, 4u) || e.z == 0.0);
            zero = zero && (E.holds(idx, 6u) || b.x == 0.0);
            zero = zero && (E.holds(idx, 5u) || b.y == 0.0);
            zero = zero && (E.holds(idx, 3u) || b.z == 0.0);
        }
        CHECK(placed);
        CHECK(zero);

        // ---- 2. to_nodes / to_staggered: exact on polynomials of degree below the
        // order, the one-sided closures at every face of a bounded box included
        // --------------
        for (int order : {2, 4, 6}) {
            auto q = [order](value_t t, value_t c) { // degree order - 1
                value_t v = 0.0, tk = 1.0;
                for (int k = 0; k < order; ++k, tk *= t)
                    v += (c + value_t(k)) * tk / value_t(k + 1);
                return v;
            };
            auto P = [&](vec3d const& r) {
                return bivec3d{q(r.x, 0.5) * q(r.y, -0.3) * q(r.z, 0.2),
                               q(r.y, 1.0) * q(r.z, 0.7), q(r.x, -0.6) + q(r.y, 0.4)};
            };
            std::array<B3, 3> const box{B3::bounded, B3::bounded, B3::bounded};
            staggered_field<bivec3d, 3> S({8, 9, 8}, {0.11, 0.09, 0.12}, {-0.4, 0.1, 0.0},
                                          box);
            S.sample(P);
            grid_field<bivec3d, 3> N =
                detail::grid_like_as<bivec3d, grid_placement::nodes>(S);
            N.sample(P);
            auto const toN = to_nodes(S, order);
            auto const toS = to_staggered(N, order);
            value_t worst_n = 0.0, worst_s = 0.0;
            for (std::size_t lin = 0; lin < S.size(); ++lin) {
                worst_n = std::max(worst_n, dist(toN.values()[lin], N.values()[lin]));
                worst_s = std::max(worst_s, dist(toS.values()[lin], S.values()[lin]));
            }
            CAPTURE(order);
            CHECK(worst_n <
                  1.0e-12); // measured 8.9e-16 / 6.2e-15 / 2.5e-14, values to 13
            CHECK(worst_s < 1.0e-12); // measured 4.4e-16 / 1.8e-15 / 3.6e-15

            // ... and the degree of the order itself is not: the check can see an error
            auto pw = [order](value_t t) { return value_t(std::pow(t, order)); };
            staggered_field<vec2d, 2> S2({8, 8}, {0.1, 0.1}, {0.05, 0.0},
                                         {B3::bounded, B3::bounded});
            S2.sample([&](vec2d const& r) { return vec2d{pw(r.x), pw(r.y)}; });
            grid_field<vec2d, 2> N2 =
                detail::grid_like_as<vec2d, grid_placement::nodes>(S2);
            N2.sample([&](vec2d const& r) { return vec2d{pw(r.x), pw(r.y)}; });
            auto const back2 = to_nodes(S2, order);
            value_t miss = 0.0;
            for (std::size_t lin = 0; lin < S2.size(); ++lin)
                miss = std::max(miss, dist(back2.values()[lin], N2.values()[lin]));
            CHECK(miss > 1.0e-5); // measured 7.5e-3 / 6.6e-4 / 1.6e-4
        }

        // ---- 3. the round trip node -> staggered -> node converges at the order ------
        auto round_trip = [&dist](std::size_t n, int order) {
            value_t const tp = 2.0 * pi;
            auto f = [tp](vec2d const& r) {
                return vec2d{std::sin(tp * (r.x + 2.0 * r.y)),
                             std::cos(tp * (2.0 * r.x - r.y))};
            };
            grid_field<vec2d, 2> g({n, n}, {1.0 / value_t(n), 1.0 / value_t(n)});
            g.sample(f);
            auto const back = to_nodes(to_staggered(g, order), order);
            value_t worst = 0.0;
            for (std::size_t lin = 0; lin < g.size(); ++lin)
                worst = std::max(worst, dist(back.values()[lin], g.values()[lin]));
            return worst;
        };
        for (int order : {2, 4, 6}) {
            value_t const measured =
                std::log2(round_trip(16, order) / round_trip(32, order));
            CAPTURE(order);
            CHECK(std::abs(measured - order) < 0.05); // measured 1.986 / 3.986 / 5.974
        }

        // ---- 4. refused: a bounded axis too short for the order
        // ------------------------
        staggered_field<vec2d, 2> tiny({4, 8}, {0.1, 0.1}, {},
                                       {B3::bounded, B3::periodic});
        CHECK_NOTHROW((void)to_nodes(tiny, 2));
        CHECK_THROWS_WITH_AS((void)to_nodes(tiny, 4),
                             "staggered grid: an axis with 4 nodes holds 3 samples, "
                             "order 4 needs 4",
                             std::invalid_argument);
    }
}

TEST_SUITE("integrals over a grid")
{
    TEST_CASE(
        "grid_integral: Gregory-type rules at the grid's own nodes, exact below the "
        "order")
    {
        using B3 = grid_boundary;
        // ---- 1. the per-axis weights: the trapezoid at order 2; at order 4 the end
        // correction spans four nodes and the weights inside are h. Node 0 by hand: cell
        // [0, 1]'s window 0 .. 3 gives it 9/24, cell [1, 2]'s centered window 0 .. 3
        // gives it -1/24 (the cell rule (-1, 13, 13, -1) / 24), so 8/24 = 1/3
        // ----------------
        double const h = 0.125;
        auto const w2 = detail::grid_axis_weights(12, h, 2);
        auto const w4 = detail::grid_axis_weights(12, h, 4);
        double trap = 0.0, ends = 0.0, inner = 0.0;
        std::array<double, 4> const end4{1.0 / 3.0, 31.0 / 24.0, 5.0 / 6.0, 25.0 / 24.0};
        for (std::size_t i = 0; i < 12; ++i) {
            double const t = (i == 0 || i == 11) ? 0.5 * h : h;
            trap = std::max(trap, std::abs(w2[i] - t));
            if (i < 4) {
                ends = std::max(ends, std::abs(w4[i] - h * end4[i]));
                ends = std::max(ends, std::abs(w4[11 - i] - h * end4[i])); // symmetric
            }
            else if (i < 8) {
                inner = std::max(inner, std::abs(w4[i] - h));
            }
        }
        CHECK(trap < 1.0e-16);
        CHECK(ends < 1.0e-15);
        CHECK(inner < 1.0e-15);

        // ---- 2. exact on polynomials of degree below the order in each variable, on a
        // 3D box of a grid with one periodic axis -- and not at the order --------------
        for (int order : {2, 4, 6}) {
            auto poly = [](value_t t, int deg) { // 1 + t + ... + t^deg
                value_t v = 0.0, tk = 1.0;
                for (int k = 0; k <= deg; ++k, tk *= t)
                    v += tk;
                return v;
            };
            auto prim = [](value_t a, value_t b, int deg) { // its integral over [a, b]
                value_t v = 0.0;
                for (int k = 0; k <= deg; ++k)
                    v += (std::pow(b, k + 1) - std::pow(a, k + 1)) / value_t(k + 1);
                return v;
            };
            grid_field<value_t, 3> g({11, 12, 9}, {0.1, 0.08, 0.12}, {-0.3, 0.2, 0.05},
                                     {B3::bounded, B3::periodic, B3::bounded});
            int const d = order - 1;
            g.sample([&](vec3d const& r) {
                return poly(r.x, d) * poly(r.y, d) * poly(r.z, d);
            });
            // the box of nodes (1, 2, 0) .. (9, 10, 8)
            value_t const want =
                prim(-0.2, 0.6, d) * prim(0.36, 1.0, d) * prim(0.05, 1.01, d);
            value_t const got = grid_integral(g, {1, 2, 0}, {9, 10, 8}, order);
            CAPTURE(order);
            CHECK(std::abs(got - want) < 1.0e-13 * std::abs(want)); // measured <= 2.7e-15
            // one degree more along x is not exact
            g.sample([&](vec3d const& r) { return std::pow(r.x, value_t(order)); });
            value_t const px = grid_integral(g, {1, 2, 0}, {9, 10, 8}, order);
            value_t const want_x = (std::pow(value_t(0.6), value_t(order + 1)) -
                                    std::pow(value_t(-0.2), value_t(order + 1))) /
                                   value_t(order + 1) * 0.64 * 0.96;
            CHECK(std::abs(px - want_x) > 1.0e-9); // measured 8.2e-4 / 5.7e-6 / 1.4e-6
        }

        // ---- 3. the order under refinement, a smooth function on [0, 1] ---------------
        auto err = [](std::size_t n, int order) {
            grid_field<value_t, 1> g({n + 1}, {1.0 / value_t(n)}, {},
                                     {grid_boundary::bounded});
            g.sample([](value_t x) { return std::exp(x) * std::cos(3.0 * x); });
            // the exact integral of e^x cos 3x over [0, 1]
            value_t const want =
                (std::exp(1.0) * (std::cos(3.0) + 3.0 * std::sin(3.0)) - 1.0) / 10.0;
            return std::abs(grid_integral(g, {0}, {std::ptrdiff_t(n)}, order) - want);
        };
        for (int order : {2, 4, 6}) {
            value_t const measured = std::log2(err(32, order) / err(64, order));
            CAPTURE(order);
            CHECK(std::abs(measured - order) < 0.1); // measured 2.000 / 4.026 / 6.049
        }

        // ---- 4. a staggered scalar: the midpoint rule over the nodes' cells
        // -------------
        staggered_field<scalar3d, 3> s({6, 5, 4}, {0.5, 0.25, 0.2}, {1.0, 0.0, -1.0},
                                       {B3::bounded, B3::bounded, B3::periodic});
        s.sample([](vec3d const& r) { return scalar3d{2.0 + r.x - 3.0 * r.y + r.z}; });
        // nodes (1, 1, 0) .. (4, 3, 3): cells x in [1.25, 3.25], y in [0.125, 0.875],
        // z in [-1.1, -0.3]; the midpoint rule is exact on a linear function
        value_t const cells = 2.0 * 0.75 * 0.8;
        value_t const mean = 2.0 + 2.25 - 3.0 * 0.5 + (-0.7);
        CHECK(std::abs(value_t(grid_integral(s, {1, 1, 0}, {4, 3, 3})) - cells * mean) <
              1.0e-13);

        // ---- 5. refused: a box empty along an axis, too few nodes for the order
        // --------
        grid_field<value_t, 1> l({8}, {0.1}, {}, {grid_boundary::bounded});
        CHECK_THROWS_AS((void)grid_integral(l, {3}, {3}, 2), std::invalid_argument);
        CHECK_THROWS_WITH_AS((void)grid_integral(l, {0}, {4}, 6),
                             "grid_integral: an axis of 5 nodes, order 6 needs 6",
                             std::invalid_argument);
    }
}

TEST_SUITE("boundary conditions on a grid")
{
    using GB = grid_boundary;

    // components compared exactly (operator== on the value types is relative, five to
    // ten ulps; these gates ask for the same bits)
    inline bool same_bits(value_t a, value_t b) { return a == b; }
    inline bool same_bits(vec2d const& a, vec2d const& b)
    {
        return a.x == b.x && a.y == b.y;
    }

    TEST_CASE("grid_field: the boundary kinds per end -- pairs, refusals, one kind for "
              "both ends")
    {
        grid_field<value_t, 1> g({6}, {0.5}, {},
                                 {axis_boundary{GB::dirichlet, GB::neumann}});
        CHECK(g.boundary(0).lo == GB::dirichlet);
        CHECK(g.boundary(0).hi == GB::neumann);
        CHECK(g.boundary(0).at(grid_side::hi) == GB::neumann);
        CHECK(g.length(0) == 2.5);
        CHECK_THROWS_AS((void)g(6), std::invalid_argument);
        CHECK_THROWS_AS((void)g(-1), std::invalid_argument);
        // a single kind means both ends; comparing with one kind asks for both
        grid_field<value_t, 2> b({4, 5}, {1.0, 1.0}, {}, {GB::bounded, GB::periodic});
        CHECK(b.boundary(0) == GB::bounded);
        CHECK(b.boundary(0) == axis_boundary{GB::bounded, GB::bounded});
        CHECK(!(b.boundary(0) == GB::dirichlet));
        CHECK(!(g.boundary(0) == GB::dirichlet)); // only one end is
        CHECK(g.boundary(0).has(GB::dirichlet));
        // a field made from another keeps the kinds of both ends
        grid_field<value_t, 2> m(
            {4, 5}, {1.0, 1.0}, {},
            {axis_boundary{GB::neumann, GB::dirichlet}, GB::periodic});
        auto const like = grid_like<vec2d>(m);
        CHECK(like.boundary(0) == axis_boundary{GB::neumann, GB::dirichlet});
        CHECK(like.boundary(1) == GB::periodic);
        // periodic and conducting only in pairs; a staggered field takes neither new kind
        auto half_period = [] {
            return grid_field<value_t, 1>({6}, {0.5}, {},
                                          {axis_boundary{GB::periodic, GB::dirichlet}});
        };
        CHECK_THROWS_WITH_AS(
            half_period(),
            "grid_field: axis 0 is periodic at one end only -- a period, "
            "and the walls of an image, take both ends",
            std::invalid_argument);
        auto half_wall = [] {
            return grid_field<vec2d, 2>(
                {6, 4}, {0.5, 0.5}, {},
                {GB::periodic, axis_boundary{GB::neumann, GB::conducting}});
        };
        CHECK_THROWS_WITH_AS(half_wall(),
                             "grid_field: axis 1 is conducting at one end only -- a "
                             "period, and the walls of an image, take both ends",
                             std::invalid_argument);
        auto stag = [] {
            return staggered_field<vec2d, 2>({4, 5}, {1.0, 1.0}, {},
                                             {GB::dirichlet, GB::periodic});
        };
        CHECK_THROWS_WITH_AS(stag(),
                             "grid_field: a staggered field takes periodic, bounded and "
                             "conducting axes; axis 0 has a dirichlet or neumann end",
                             std::invalid_argument);
        auto stag_ok = [] {
            return staggered_field<vec2d, 2>({4, 5}, {1.0, 1.0}, {},
                                             {GB::bounded, GB::conducting});
        };
        CHECK_NOTHROW((void)stag_ok());
    }

    TEST_CASE("grid_derivative: a dirichlet end differences as a bounded end, at every "
              "order")
    {
        // The wall nodes of a dirichlet end hold the prescribed values, and the
        // derivatives close one-sidedly there exactly as at a bounded end: the same rows,
        // the same bits, at either end, at every order and for both derivatives.
        std::array<std::size_t, 2> const n{13, 11};
        std::array<value_t, 2> const h{0.11, 0.09};
        std::array<value_t, 2> const o{0.2, -0.1};
        auto f = [](vec2d const& r) {
            return vec2d{std::sin(1.3 * r.x) * r.y, std::exp(0.4 * r.x) + r.y * r.y};
        };
        grid_field<vec2d, 2> bnd(n, h, o, {GB::bounded, GB::bounded});
        grid_field<vec2d, 2> one(n, h, o,
                                 {axis_boundary{GB::dirichlet, GB::bounded},
                                  axis_boundary{GB::bounded, GB::dirichlet}});
        grid_field<vec2d, 2> two(n, h, o, {GB::dirichlet, GB::dirichlet});
        bnd.sample(f);
        one.sample(f);
        two.sample(f);
        int same = 0, total = 0;
        for (std::size_t axis : {0u, 1u}) {
            for (int deriv : {1, 2}) {
                for (int order : {2, 4, 6}) {
                    auto const a = grid_derivative(bnd, axis, deriv, order);
                    auto const b = grid_derivative(one, axis, deriv, order);
                    auto const c = grid_derivative(two, axis, deriv, order);
                    for (std::size_t lin = 0; lin < a.size(); ++lin) {
                        same += (same_bits(a.values()[lin], b.values()[lin]) &&
                                 same_bits(a.values()[lin], c.values()[lin]))
                                    ? 1
                                    : 0;
                        ++total;
                    }
                }
            }
        }
        CHECK(same == total);
    }

    TEST_CASE("grid_derivative: a neumann end -- the first derivative is the datum, the "
              "second the ghost-node row")
    {
        // u = 1.5 - 0.7 x + 0.9 x^2 + d x^3 on nodes x0 .. x0 + 8 h. The data are the
        // OUTWARD normal derivatives: -u'(xl) at the lower end, +u'(xr) at the upper.
        std::size_t const n = 9;
        value_t const h = 0.25;
        value_t const x0 = 0.5;
        value_t const xl = x0;
        value_t const xr = x0 + value_t(n - 1) * h;
        auto u = [](value_t x, value_t d) {
            return 1.5 - 0.7 * x + 0.9 * x * x + d * x * x * x;
        };
        auto du = [](value_t x, value_t d) { return -0.7 + 1.8 * x + 3.0 * d * x * x; };
        auto make = [&](value_t d, grid_boundary kind) {
            grid_field<value_t, 1> g({n}, {h}, {x0}, {kind});
            g.sample([&](value_t x) { return u(x, d); });
            return g;
        };
        auto data_for = [&](value_t d) {
            grid_boundary_data<value_t, 1> bc;
            bc.set(0, grid_side::lo, [&, d](value_t const&) { return -du(xl, d); });
            bc.set(0, grid_side::hi, [&, d](value_t const&) { return du(xr, d); });
            return bc;
        };
        auto const g = make(0.0, GB::neumann);
        auto const b = make(0.0, GB::bounded);
        auto const bc = data_for(0.0);

        // the first derivative at a wall node IS the datum, to the bit (compared with
        // what the data return: du() evaluated here may be fused differently)
        auto const d1 = grid_derivative(g, 0, 1, 2, bc);
        CHECK(d1(0) == -bc(0, grid_side::lo, xl));
        CHECK(d1(n - 1) == bc(0, grid_side::hi, xr));
        // the second derivative at a wall node: the ghost-node row, exact on a quadratic
        auto const d2 = grid_derivative(g, 0, 2, 2, bc);
        CHECK(std::abs(d2(0) - 1.8) < 1.0e-12);
        CHECK(std::abs(d2(n - 1) - 1.8) < 1.0e-12);
        // every other node as at a bounded end, to the bit
        auto const b1 = grid_derivative(b, 0, 1, 2);
        auto const b2 = grid_derivative(b, 0, 2, 2);
        int same = 0;
        for (std::size_t i = 1; i + 1 < n; ++i)
            same += (d1(i) == b1(i) && d2(i) == b2(i)) ? 1 : 0;
        CHECK(same == int(n - 2));
        // the row itself: 2 (u_1 - u_0) / h^2 + 2 q / h, q the outward datum
        CHECK(std::abs(d2(0) - (2.0 * (g(1) - g(0)) / (h * h) +
                                2.0 * (-du(xl, 0.0)) / h)) < 1.0e-12);
        // without data the end is homogeneous
        auto const z1 = grid_derivative(g, 0, 1, 2);
        auto const z2 = grid_derivative(g, 0, 2, 2);
        CHECK(z1(0) == 0.0);
        CHECK(z1(n - 1) == 0.0);
        CHECK(std::abs(z2(n - 1) - 2.0 * (g(n - 2) - g(n - 1)) / (h * h)) < 1.0e-12);

        // the falsifier: on a cubic the wall row misses u'' by exactly 2 d h -- order 1
        // at the wall node (a solve keeps order 2: the solver's gates)
        value_t const d = 0.4;
        auto const gc = make(d, GB::neumann);
        auto const c2 = grid_derivative(gc, 0, 2, 2, data_for(d));
        value_t const exact_l = 1.8 + 6.0 * d * xl;
        value_t const exact_r = 1.8 + 6.0 * d * xr;
        CHECK(std::abs((c2(0) - exact_l) - 2.0 * d * h) < 1.0e-11);
        CHECK(std::abs((c2(n - 1) - exact_r) + 2.0 * d * h) < 1.0e-11);

        // in the plane the datum is read at the wall node's own position
        grid_field<scalar2d, 2> s(
            {6, 5}, {0.3, 0.2}, {0.1, 0.4},
            {GB::periodic, axis_boundary{GB::dirichlet, GB::neumann}});
        grid_boundary_data<scalar2d, 2> sb;
        sb.set(1, grid_side::hi,
               [](vec2d const& r) { return scalar2d(std::cos(r.x) + r.y); });
        auto const s1 = grid_derivative(s, 1, 1, 2, sb);
        int at_wall = 0;
        for (std::ptrdiff_t i = 0; i < 6; ++i) {
            value_t const want = std::cos(0.1 + value_t(i) * 0.3) + (0.4 + 4.0 * 0.2);
            at_wall += (std::abs(value_t(s1(i, 4)) - want) < 1.0e-14) ? 1 : 0;
        }
        CHECK(at_wall == 6);
    }

    TEST_CASE("grid_derivative: a neumann end above order 2 -- the datum in the place of "
              "one value")
    {
        // Near a neumann end one derivative is known beside the values, so a row needs
        // order + deriv - 1 values and the datum where a bounded end's closure takes
        // order + deriv values: as many conditions, exact on the same polynomials.
        std::size_t const n = 13;
        value_t const h = 0.25;
        value_t const x0 = -1.0;
        value_t const xr = x0 + value_t(n - 1) * h;
        for (int order : {4, 6}) {
            for (int deriv : {1, 2}) {
                CAPTURE(order);
                CAPTURE(deriv);
                // the polynomial sum over k of c_k (x / 2)^k up to `degree`, its
                // derivatives, on the grid with the given ends
                auto poly = [](value_t x, int degree, int d) {
                    double s = 0.0;
                    for (int k = d; k <= degree; ++k) {
                        double f = 0.7 + 0.1 * double(k);
                        for (int j = 0; j < d; ++j)
                            f *= double(k - j) * 0.5;
                        s += f * std::pow(0.5 * x, k - d);
                    }
                    return s;
                };
                auto worst = [&](int degree, axis_boundary ends) {
                    grid_field<value_t, 1> g({n}, {h}, {x0}, {ends});
                    g.sample([&](value_t x) { return poly(x, degree, 0); });
                    grid_boundary_data<value_t, 1> bc;
                    bc.set(0, grid_side::lo,
                           [&](value_t const&) { return -poly(x0, degree, 1); });
                    bc.set(0, grid_side::hi,
                           [&](value_t const&) { return poly(xr, degree, 1); });
                    auto const r = grid_derivative(g, 0, deriv, order, bc);
                    if (deriv == 1 && ends.lo == GB::neumann)
                        CHECK(r(0) == -bc(0, grid_side::lo, x0)); // the datum, to the bit
                    double e = 0.0;
                    for (std::size_t i = 0; i < n; ++i)
                        e = std::max(
                            e, std::abs(r(i) - poly(x0 + value_t(i) * h, degree, deriv)));
                    return e;
                };
                int const exact = order + deriv - 1;
                for (axis_boundary ends :
                     {axis_boundary{GB::neumann}, axis_boundary{GB::neumann, GB::bounded},
                      axis_boundary{GB::dirichlet, GB::neumann}}) {
                    CHECK(worst(exact, ends) < 1.0e-10);
                    // the falsifier: one degree more is past every near-wall row
                    CHECK(worst(exact + 1, ends) > 1.0e-6);
                }
                // away from the ends the rows are the centered ones, as at a bounded end
                auto f = [](value_t x) { return std::exp(std::sin(2.0 * x)); };
                grid_field<value_t, 1> gn({n}, {h}, {x0}, {GB::neumann});
                grid_field<value_t, 1> gb({n}, {h}, {x0}, {GB::bounded});
                gn.sample(f);
                gb.sample(f);
                auto const rn = grid_derivative(gn, 0, deriv, order);
                auto const rb = grid_derivative(gb, 0, deriv, order);
                int same = 0;
                std::size_t const m = std::size_t(order / 2);
                for (std::size_t i = m; i + m < n; ++i)
                    same += (rn(i) == rb(i)) ? 1 : 0;
                CHECK(same == int(n - 2 * m));
            }
        }
        // the order near the walls, and the error against the closure on values alone:
        // the error over the order / 2 nodes at either end of [0, 1]
        auto near_error = [&](std::size_t k, int deriv, int order, grid_boundary kind) {
            value_t const hk = 1.0 / value_t(k - 1);
            auto d = [&](value_t x, int j) {
                double const c = std::cos(2.0 * x), s = std::sin(2.0 * x);
                return ((j == 0)   ? 1.0
                        : (j == 1) ? 2.0 * c
                                   : 4.0 * c * c - 4.0 * s) *
                       std::exp(s);
            };
            grid_field<value_t, 1> g({k}, {hk}, {}, {kind});
            g.sample([&](value_t x) { return d(x, 0); });
            grid_boundary_data<value_t, 1> bc;
            bc.set(0, grid_side::lo, [&](value_t const&) { return -d(0.0, 1); });
            bc.set(0, grid_side::hi, [&](value_t const&) { return d(1.0, 1); });
            auto const r = grid_derivative(g, 0, deriv, order, bc);
            double e = 0.0;
            std::size_t const m = std::size_t(order / 2);
            for (std::size_t i = 0; i < k; ++i) {
                if (i < m || i + m >= k)
                    e = std::max(e, std::abs(r(i) - d(value_t(i) * hk, deriv)));
            }
            return e;
        };
        for (int deriv : {1, 2}) {
            for (int order : {4, 6}) {
                CAPTURE(order);
                CAPTURE(deriv);
                double const e33 = near_error(33, deriv, order, GB::neumann);
                double const e65 = near_error(65, deriv, order, GB::neumann);
                // measured 33 -> 65: 3.94, 5.91 (first), 4.58, 6.96 (second derivative,
                // whose leading term still falls: 4.41, 5.90 at 129)
                CHECK(std::log2(e33 / e65) > double(order) - 0.2);
                // measured at 65: 12, 30 (first), 14, 20 (second) times the error without
                CHECK(near_error(65, deriv, order, GB::bounded) > 8.0 * e65);
            }
        }
    }

    TEST_CASE("set_dirichlet_values: the walls' nodes from the data, the lower axis at a "
              "corner")
    {
        grid_field<value_t, 2> u(
            {4, 5}, {0.5, 0.25}, {1.0, 2.0},
            {GB::dirichlet, axis_boundary{GB::dirichlet, GB::neumann}});
        for (auto& v : u.values())
            v = 7.0;
        grid_boundary_data<value_t, 2> bc;
        bc.set(0, grid_side::lo, [](vec2d const& r) { return 100.0 + r.y; });
        bc.set(0, grid_side::hi, [](vec2d const& r) { return 200.0 + r.y; });
        bc.set(1, grid_side::lo, [](vec2d const& r) { return 300.0 + r.x; });
        bc.set(1, grid_side::hi, [](vec2d const&) { return -1.0; }); // a neumann end
        set_dirichlet_values(u, bc);
        CHECK(u(0, 0) == 100.0 + 2.0);  // corner: axis 0's lower wall
        CHECK(u(3, 0) == 200.0 + 2.0);  // corner: axis 0's upper wall
        CHECK(u(0, 3) == 100.0 + 2.75); // on axis 0's lower wall
        CHECK(u(2, 0) == 300.0 + 2.0);  // on axis 1's lower wall: x = 1 + 2 * 0.5
        CHECK(u(2, 4) == 7.0);          // the neumann end: untouched
        CHECK(u(1, 2) == 7.0);          // inside: untouched
        // an end without data is homogeneous
        grid_field<value_t, 1> w({5}, {0.1}, {}, {GB::dirichlet});
        w.values().assign(5, 3.0);
        set_dirichlet_values(w, grid_boundary_data<value_t, 1>{});
        CHECK(w(0) == 0.0);
        CHECK(w(4) == 0.0);
        CHECK(w(2) == 3.0);
    }
}

TEST_SUITE("the boundary-value problem on a grid")
{
    using GB = grid_boundary;

    TEST_CASE("grid_poisson_solve: in 1D the tridiagonal recipes, to rounding")
    {
        // The rows the solver applies, assembled by hand as the boundary recipes at
        // tridiag_solve() build them: an identity row at a dirichlet node, the centered
        // rows, and at a neumann node the row with u' supplied, its datum moved to the
        // right-hand side. The solver must return what the tridiagonal solve returns.
        std::size_t const n = 41;
        value_t const h = 1.0 / 40.0;
        value_t const kappa = 0.7;
        value_t const g0 = 0.3, g1 = -0.8, q1 = 1.1;
        auto f = [](value_t x) { return std::sin(3.0 * x) + 2.0 * x; };
        grid_solve_options opt;
        opt.kappa = kappa;
        for (bool neumann_hi : {false, true}) {
            CAPTURE(neumann_hi);
            grid_field<value_t, 1> rho(
                {n}, {h}, {},
                {axis_boundary{GB::dirichlet, neumann_hi ? GB::neumann : GB::dirichlet}});
            rho.sample(f);
            grid_boundary_data<value_t, 1> bc;
            bc.set(0, grid_side::lo, [&](value_t const&) { return g0; });
            bc.set(0, grid_side::hi,
                   [&](value_t const&) { return neumann_hi ? q1 : g1; });
            auto const u = grid_poisson_solve(rho, bc, opt);

            std::vector<double> a(n, 0.0), b(n, 0.0), c(n, 0.0), d(n, 0.0);
            b[0] = 1.0;
            d[0] = g0;
            for (std::size_t i = 1; i + 1 < n; ++i) {
                a[i] = 1.0 / (h * h);
                b[i] = -2.0 / (h * h) - kappa;
                c[i] = 1.0 / (h * h);
                d[i] = rho(i);
            }
            if (neumann_hi) {
                a[n - 1] = 2.0 / (h * h);
                b[n - 1] = -2.0 / (h * h) - kappa;
                d[n - 1] = rho(n - 1) - 2.0 * q1 / h;
            }
            else {
                b[n - 1] = 1.0;
                d[n - 1] = g1;
            }
            auto const t = tridiag_solve(a, b, c, d);
            double diff = 0.0, scale = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                diff = std::max(diff, std::abs(u(i) - t[i]));
                scale = std::max(scale, std::abs(t[i]));
            }
            CHECK(diff < 1.0e-11 * scale);
            CHECK(u(0) == g0); // the dirichlet node holds its datum
        }
    }

    TEST_CASE(
        "grid_poisson_solve: order 2 on manufactured solutions -- dirichlet, neumann, "
        "mixed, periodic, kappa, in 1D, 2D and 3D")
    {
        auto rate = [](double coarse, double fine) { return std::log2(coarse / fine); };

        // ---- 1D: u = cos 2x + x^3 on [0, 1], every pair of ends
        auto u1 = [](value_t x) { return std::cos(2.0 * x) + x * x * x; };
        auto du1 = [](value_t x) { return -2.0 * std::sin(2.0 * x) + 3.0 * x * x; };
        auto lap1 = [](value_t x) { return -4.0 * std::cos(2.0 * x) + 6.0 * x; };
        auto err1 = [&](std::size_t n, axis_boundary k, value_t kappa) {
            value_t const h = 1.0 / value_t(n - 1);
            grid_field<value_t, 1> rho({n}, {h}, {}, {k});
            rho.sample([&](value_t x) { return lap1(x) - kappa * u1(x); });
            grid_boundary_data<value_t, 1> bc;
            bc.set(0, grid_side::lo, [&](value_t const& x) {
                return k.lo == GB::dirichlet ? u1(x) : -du1(x);
            });
            bc.set(0, grid_side::hi, [&](value_t const& x) {
                return k.hi == GB::dirichlet ? u1(x) : du1(x);
            });
            grid_solve_options opt;
            opt.kappa = kappa;
            auto const s = grid_poisson_solve(rho, bc, opt);
            double e = 0.0;
            for (std::size_t i = 0; i < n; ++i)
                e = std::max(e, std::abs(s(i) - u1(value_t(i) * h)));
            return e;
        };
        struct case1 {
            axis_boundary k;
            value_t kappa;
        };
        for (case1 const& c : {case1{{GB::dirichlet, GB::dirichlet}, 0.0},
                               case1{{GB::neumann, GB::dirichlet}, 0.0},
                               case1{{GB::dirichlet, GB::neumann}, 0.0},
                               case1{{GB::neumann, GB::neumann}, 1.0}}) {
            CAPTURE(int(c.k.lo));
            CAPTURE(int(c.k.hi));
            double const e33 = err1(33, c.k, c.kappa);
            double const e65 = err1(65, c.k, c.kappa);
            // measured: 2.000 in every case, 17 -> 129
            CHECK(std::abs(rate(e33, e65) - 2.0) < 0.02);
        }

        // ---- 2D on [0, 1]^2: x dirichlet / neumann, y neumann / dirichlet
        auto u2 = [](vec2d const& r) {
            return std::sin(1.3 * r.x) * std::cosh(0.7 * r.y) + r.x * r.y * r.y;
        };
        auto ux2 = [](vec2d const& r) {
            return 1.3 * std::cos(1.3 * r.x) * std::cosh(0.7 * r.y) + r.y * r.y;
        };
        auto uy2 = [](vec2d const& r) {
            return 0.7 * std::sin(1.3 * r.x) * std::sinh(0.7 * r.y) + 2.0 * r.x * r.y;
        };
        auto lap2 = [](vec2d const& r) {
            return -1.2 * std::sin(1.3 * r.x) * std::cosh(0.7 * r.y) + 2.0 * r.x;
        };
        auto err2 = [&](std::size_t n) {
            value_t const h = 1.0 / value_t(n - 1);
            grid_field<value_t, 2> rho({n, n}, {h, h}, {},
                                       {axis_boundary{GB::dirichlet, GB::neumann},
                                        axis_boundary{GB::neumann, GB::dirichlet}});
            rho.sample(lap2);
            grid_boundary_data<value_t, 2> bc;
            bc.set(0, grid_side::lo, u2);
            bc.set(0, grid_side::hi, ux2);
            bc.set(1, grid_side::lo, [&](vec2d const& r) { return -uy2(r); });
            bc.set(1, grid_side::hi, u2);
            auto const s = grid_poisson_solve(rho, bc);
            double e = 0.0;
            for (std::size_t lin = 0; lin < s.size(); ++lin)
                e = std::max(e, std::abs(s.values()[lin] - u2(s.point(s.index_of(lin)))));
            return e;
        };
        // measured: 1.999, 2.000, 2.000 (17 -> 129), 7.7e-6 at 129
        CHECK(std::abs(rate(err2(17), err2(33)) - 2.0) < 0.02);

        // ---- 2D, x periodic: u = sin(2 pi x) e^y + y^2, y dirichlet / neumann
        value_t const tp = 2.0 * pi;
        auto u3 = [&](vec2d const& r) {
            return std::sin(tp * r.x) * std::exp(r.y) + r.y * r.y;
        };
        auto err3 = [&](std::size_t n) {
            grid_field<value_t, 2> rho(
                {n, n + 1}, {1.0 / value_t(n), 1.0 / value_t(n)}, {},
                {GB::periodic, axis_boundary{GB::dirichlet, GB::neumann}});
            rho.sample([&](vec2d const& r) {
                return (1.0 - tp * tp) * std::sin(tp * r.x) * std::exp(r.y) + 2.0;
            });
            grid_boundary_data<value_t, 2> bc;
            bc.set(1, grid_side::lo, u3);
            bc.set(1, grid_side::hi, [&](vec2d const& r) {
                return std::sin(tp * r.x) * std::exp(r.y) + 2.0 * r.y;
            });
            auto const s = grid_poisson_solve(rho, bc);
            double e = 0.0;
            for (std::size_t lin = 0; lin < s.size(); ++lin)
                e = std::max(e, std::abs(s.values()[lin] - u3(s.point(s.index_of(lin)))));
            return e;
        };
        CHECK(std::abs(rate(err3(16), err3(32)) - 2.0) < 0.05);

        // ---- 3D on [0, 1]^3: x dirichlet, y neumann / dirichlet, z dirichlet / neumann
        auto u4 = [](vec3d const& r) {
            return std::sin(r.x) * std::cos(1.1 * r.y) * std::exp(0.5 * r.z) + r.x * r.z;
        };
        auto err4 = [&](std::size_t n) {
            value_t const h = 1.0 / value_t(n - 1);
            grid_field<value_t, 3> rho({n, n, n}, {h, h, h}, {},
                                       {GB::dirichlet,
                                        axis_boundary{GB::neumann, GB::dirichlet},
                                        axis_boundary{GB::dirichlet, GB::neumann}});
            rho.sample([](vec3d const& r) {
                return -1.96 * std::sin(r.x) * std::cos(1.1 * r.y) * std::exp(0.5 * r.z);
            });
            grid_boundary_data<value_t, 3> bc;
            bc.set(0, grid_side::lo, u4);
            bc.set(0, grid_side::hi, u4);
            bc.set(1, grid_side::lo, [](vec3d const& r) { // -d_y u at y = 0
                return 1.1 * std::sin(r.x) * std::sin(1.1 * r.y) * std::exp(0.5 * r.z);
            });
            bc.set(1, grid_side::hi, u4);
            bc.set(2, grid_side::lo, u4);
            bc.set(2, grid_side::hi, [](vec3d const& r) { // +d_z u at z = 1
                return 0.5 * std::sin(r.x) * std::cos(1.1 * r.y) * std::exp(0.5 * r.z) +
                       r.x;
            });
            auto const s = grid_poisson_solve(rho, bc);
            double e = 0.0;
            for (std::size_t lin = 0; lin < s.size(); ++lin)
                e = std::max(e, std::abs(s.values()[lin] - u4(s.point(s.index_of(lin)))));
            return e;
        };
        CHECK(std::abs(rate(err4(9), err4(17)) - 2.0) < 0.05);
    }

    TEST_CASE("the image at a wall -- two orders for every derivative known there")
    {
        // The centered second derivative of order p takes samples past a wall. Taylor's
        // series about the wall gives them from the samples inside and the derivatives at
        // the wall: the even ones at a dirichlet wall, u(-x) = -u(x) + 2 sum x^j / j!
        // u^(j)(0), the odd ones at a neumann wall, u(-x) = u(x) - 2 sum x^j / j!
        // u^(j)(0). Assembled here by hand for u'' = rho on [0, 1], u = cos 2x + x^3,
        // with the first 1 .. p / 2 of them: the solution converges at twice their
        // number, up to the order of the scheme. grid_poisson_solve() takes all p / 2.
        auto u = [](double x, int d) { // the d-th derivative of cos 2x + x^3
            double const cube[4] = {x * x * x, 3.0 * x * x, 6.0 * x, 6.0};
            return std::pow(2.0, d) * std::cos(2.0 * x + 0.5 * pi * d) +
                   ((d < 4) ? cube[d] : 0.0);
        };
        auto error = [&](int p, int known, bool neumann, int n) {
            int const m = p / 2;
            double const h = 1.0 / double(n);
            fd_scheme const sc = central_scheme(2, p);
            std::size_t const N = std::size_t(n) + 1;
            std::vector<double> a(N * N, 0.0), b(N, 0.0);
            for (int i = 0; i <= n; ++i) {
                std::size_t const row = std::size_t(i) * N;
                if (i == n || (i == 0 && !neumann)) { // x = 1: dirichlet throughout
                    a[row + std::size_t(i)] = 1.0;
                    b[std::size_t(i)] = u(double(i) * h, 0);
                    continue;
                }
                b[std::size_t(i)] = u(double(i) * h, 2);
                for (int k = -m; k <= m; ++k) {
                    double const w = sc.weights[std::size_t(k + m)] / (h * h);
                    int const j = i + k;
                    if (j >= 0 && j <= n) {
                        a[row + std::size_t(j)] += w;
                        continue;
                    }
                    bool const even = (j < 0) && neumann; // how the image continues
                    double const wall = (j < 0) ? 0.0 : 1.0;
                    double const x = double(j) * h - wall; // the sample from the wall
                    int const image = (j < 0) ? -j : 2 * n - j;
                    a[row + std::size_t(image)] += even ? w : -w;
                    double term = 0.0, factorial = 1.0;
                    for (int d = 0; d < 2 * known; ++d) {
                        if (d > 0) factorial *= double(d);
                        if ((d % 2 == 1) == even)
                            term += 2.0 * std::pow(x, d) / factorial * u(wall, d);
                    }
                    b[std::size_t(i)] -= w * term;
                }
            }
            auto const s = lu_solve(a, b, N);
            double e = 0.0;
            for (int i = 0; i <= n; ++i)
                e = std::max(e, std::abs(s[std::size_t(i)] - u(double(i) * h, 0)));
            return e;
        };
        for (bool neumann : {false, true}) {
            for (int p : {4, 6}) {
                for (int known = 1; known <= p / 2; ++known) {
                    CAPTURE(neumann);
                    CAPTURE(p);
                    CAPTURE(known);
                    double const rate = std::log2(error(p, known, neumann, 16) /
                                                  error(p, known, neumann, 32));
                    CAPTURE(rate);
                    // measured: 1.89, 1.93 | 2.00, 2.00 with one, 3.99, 3.84 | 4.00,
                    // 4.02 with two, 5.97 | 6.00 with three (dirichlet | neumann)
                    CHECK(std::abs(rate - 2.0 * double(known)) < 0.25);
                }
            }
        }
    }

    TEST_CASE(
        "grid_poisson_solve: orders 4 and 6 -- the derivatives the equation gives on "
        "the walls")
    {
        // Above order 2 the centered row takes samples past the wall at every order; they
        // come from the image, completed by the derivatives known on the wall: the datum,
        // and from the equation d_n^2 u = rho + kappa g - L g (dirichlet) or d_n^3 u =
        // d_n rho + (kappa - L) d_n u (neumann), L the Laplacian along the wall, and so
        // on. Each term left out costs two orders, so the rates gate every one of them:
        // rho's (everywhere), kappa's (kappa > 0), L's (data that vary along a wall).
        auto wave = [](value_t x, value_t y, value_t z, int dx, int dy, int dz) {
            auto c = [](double a, double t, int d) { // the d-th derivative of cos(a t)
                double const s = std::pow(a, d);
                return (d == 0) ? std::cos(a * t) : s * std::cos(a * t + 0.5 * pi * d);
            };
            return c(2.0, x + 0.15, dx) * std::exp(y) * c(1.0, z - 1.1, dz) +
                   0.5 * c(1.5, x - 0.4, dx) * c(3.0, y + 0.2, dy) * c(1.0, z + 0.3, dz);
        };
        auto solve_error = [&]<std::size_t D>(std::array<axis_boundary, D> const& k,
                                              std::size_t n, int order, value_t kappa) {
            value_t const h = 1.0 / value_t(n - 1);
            std::array<std::size_t, D> ext{};
            std::array<value_t, D> sp{};
            for (std::size_t a = 0; a < D; ++a) {
                ext[a] = n;
                sp[a] = h;
            }
            // on a line and in the plane the other coordinates stay put
            auto at = [&](auto const& r, int dx, int dy, int dz) {
                if constexpr (D == 1) return wave(r, 0.7, 0.6, dx, dy, dz);
                else if constexpr (D == 2) return wave(r.x, r.y, 0.6, dx, dy, dz);
                else return wave(r.x, r.y, r.z, dx, dy, dz);
            };
            grid_field<value_t, D> rho(ext, sp, {}, k);
            rho.sample([&](auto const& r) {
                value_t s = at(r, 2, 0, 0) - kappa * at(r, 0, 0, 0);
                if constexpr (D >= 2) s += at(r, 0, 2, 0);
                if constexpr (D >= 3) s += at(r, 0, 0, 2);
                return s;
            });
            grid_boundary_data<value_t, D> bc;
            for (std::size_t a = 0; a < D; ++a) {
                for (grid_side const side : {grid_side::lo, grid_side::hi}) {
                    value_t const out = (side == grid_side::lo) ? -1.0 : 1.0;
                    bool const held = (k[a].at(side) == GB::dirichlet);
                    bc.set(a, side, [=](auto const& r) {
                        return held ? at(r, 0, 0, 0)
                                    : out * at(r, a == 0, a == 1, a == 2);
                    });
                }
            }
            grid_solve_options opt;
            opt.order = order;
            opt.kappa = kappa;
            auto const u = grid_poisson_solve(rho, bc, opt);
            double e = 0.0;
            for (std::size_t lin = 0; lin < u.size(); ++lin)
                e = std::max(
                    e, std::abs(u.values()[lin] - at(u.point(u.index_of(lin)), 0, 0, 0)));
            return e;
        };
        axis_boundary const dir = GB::dirichlet, neu = GB::neumann;
        axis_boundary const dn{GB::dirichlet, GB::neumann},
            nd{GB::neumann, GB::dirichlet};
        auto check = [&](auto const& k, std::size_t n, value_t kappa, double slack) {
            CAPTURE(k.size());
            CAPTURE(kappa);
            for (int order : {4, 6}) {
                CAPTURE(order);
                double const coarse = solve_error(k, n, order, kappa);
                double const fine = solve_error(k, 2 * n - 1, order, kappa);
                CAPTURE(coarse);
                CAPTURE(fine);
                CHECK(std::log2(coarse / fine) > double(order) - slack);
            }
        };
        using K1 = std::array<axis_boundary, 1>;
        using K2 = std::array<axis_boundary, 2>;
        using K3 = std::array<axis_boundary, 3>;
        // measured: order 4 3.89 - 4.49, order 6 5.79 - 6.26 (a term left out: 2 and 4)
        check(K1{dir}, 17, 0.0, 0.3);
        check(K1{nd}, 17, 0.0, 0.3);
        check(K1{dir}, 17, 5.0, 0.3); // kappa on a dirichlet wall
        check(K1{neu}, 17, 5.0, 0.3); // and on a neumann one
        check(K2{dir, dir}, 17, 0.0, 0.3);
        check(K2{dn, nd}, 17, 0.0, 0.3);
        check(K2{neu, neu}, 17, 2.0, 0.3);
        check(K3{dir, nd, dn}, 9, 0.5, 0.4);
        // what the order buys on one grid, 33^2: measured 6.9e-4, 4.4e-7, 4.7e-9
        double const e2 = solve_error(K2{dn, nd}, 33, 2, 0.0);
        double const e4 = solve_error(K2{dn, nd}, 33, 4, 0.0);
        double const e6 = solve_error(K2{dn, nd}, 33, 6, 0.0);
        CAPTURE(e2);
        CAPTURE(e4);
        CAPTURE(e6);
        CHECK(e2 > 200.0 * e4);
        CHECK(e4 > 50.0 * e6);

        // across a period no derivative is needed: sin(2 pi x) is an eigenvector of the
        // centered difference, its eigenvalue the row's, w_0 + 2 sum w_k cos(2 pi k h)
        std::size_t const np = 16;
        value_t const hp = 1.0 / value_t(np);
        grid_field<value_t, 1> rp({np}, {hp});
        rp.sample([](value_t x) { return std::sin(2.0 * pi * x); });
        double const w[2][4] = {{-5.0 / 2.0, 4.0 / 3.0, -1.0 / 12.0, 0.0},
                                {-49.0 / 18.0, 3.0 / 2.0, -3.0 / 20.0, 1.0 / 90.0}};
        for (int q = 0; q < 2; ++q) {
            grid_solve_options opt;
            opt.order = 4 + 2 * q;
            auto const u = grid_poisson_solve(rp, {}, opt);
            double lam = w[q][0];
            for (int k = 1; k < 4; ++k)
                lam += 2.0 * w[q][k] * std::cos(2.0 * pi * double(k) * hp);
            lam /= hp * hp;
            double diff = 0.0;
            for (std::size_t i = 0; i < np; ++i)
                diff = std::max(diff, std::abs(u(i) - rp(i) / lam));
            CHECK(diff < 1.0e-14);
        }
    }

    TEST_CASE(
        "grid_poisson_solve: orders 4 and 6 -- the end corrections of the trapezoid "
        "rule in the discrete Gauss law, and a corner that is not smooth")
    {
        // (1) u'' = e^x with neumann data at both ends: the solvability condition is the
        // trapezoid sum of the source against the flux, and the known derivatives add the
        // Euler-Maclaurin end corrections, -h^2/12 (rho'(1) - rho'(0)) at order 4. What
        // is left of the condition -- the incompatible part the solver removes and
        // reports, relative to the totals of |rho| and |q| -- is that rule's error.
        auto left = [](std::size_t n, int order, value_t q0 = -1.0) {
            value_t const h = 1.0 / value_t(n - 1);
            grid_field<value_t, 1> rho({n}, {h}, {}, {GB::neumann});
            rho.sample([](value_t x) { return std::exp(x); });
            grid_boundary_data<value_t, 1> bc;
            bc.set(0, grid_side::lo, [q0](value_t const&) { return q0; });
            bc.set(0, grid_side::hi, [](value_t const&) { return std::exp(1.0); });
            grid_solve_options opt;
            opt.order = order;
            grid_solve_report rep;
            (void)grid_poisson_solve(rho, bc, opt, &rep);
            return double(rep.incompatibility);
        };
        // measured 17 -> 33: 2.01, 3.93, 5.82
        CHECK(std::abs(std::log2(left(17, 2) / left(33, 2)) - 2.0) < 0.1);
        CHECK(std::abs(std::log2(left(17, 4) / left(33, 4)) - 4.0) < 0.2);
        CHECK(std::abs(std::log2(left(17, 6) / left(33, 6)) - 6.0) < 0.3);
        // data that contradict the condition leave a number that does not fall: the flux
        // at x = 0 with the wrong sign, source e - 1 against flux e + 1, a defect of 2
        // relative to the totals 2 e, so 1 / e at every spacing and order. (Relative to
        // the norm of the right-hand side, whose wall rows hold 2 q / h, it fell as
        // sqrt(h), like the error of a correct problem.)
        for (int order : {2, 4, 6}) {
            for (std::size_t n : {17u, 33u, 129u})
                CHECK(std::abs(left(n, order, 1.0) - std::exp(-1.0)) < 1.0e-3);
        }
        // and a quartic: at order 4 every term is exact, at order 2 not
        for (int order : {2, 4}) {
            grid_field<value_t, 2> rho({11, 13}, {0.1, 0.1}, {},
                                       {GB::neumann, GB::neumann});
            rho.sample([](vec2d const& r) { return 12.0 * (r.x * r.x + r.y * r.y); });
            grid_boundary_data<value_t, 2> bc;
            bc.set(0, grid_side::hi,
                   [](vec2d const& r) { return 4.0 * std::pow(r.x, 3); });
            bc.set(1, grid_side::hi,
                   [](vec2d const& r) { return 4.0 * std::pow(r.y, 3); });
            grid_solve_options opt;
            opt.order = order;
            grid_solve_report rep;
            auto const u = grid_poisson_solve(rho, bc, opt, &rep);
            double lo = 1.0e300, hi = -1.0e300;
            for (std::size_t lin = 0; lin < u.size(); ++lin) {
                vec2d const r = u.point(u.index_of(lin));
                double const d = u.values()[lin] - std::pow(r.x, 4) - std::pow(r.y, 4);
                lo = std::min(lo, d);
                hi = std::max(hi, d);
            }
            if (order == 4) {
                CHECK(rep.incompatibility < 1.0e-13);
                CHECK(hi - lo < 1.0e-10); // a constant: the mean
            }
            else {
                CHECK(rep.incompatibility > 1.0e-4);
                CHECK(hi - lo > 1.0e-4);
            }
        }

        // (2) the order is that of a solution smooth up to the walls. laplacian(u) = -1
        // with u = 0 on the square's sides asks both second derivatives to vanish in the
        // corners and to sum to -1: the solution has a logarithm there. The center, far
        // from the corners, converges at order 4 at orders 4 and 6 alike, order 6 with a
        // seventh of the error; the largest error, beside a corner, at order 2.
        double exact = 0.0;
        for (int k = 1; k < 2000; k += 2) {
            double const kp = k * pi;
            exact += ((k % 4 == 1) ? 4.0 : -4.0) / (kp * kp * kp) *
                     (1.0 - 1.0 / std::cosh(0.5 * kp));
        }
        auto center = [&](std::size_t n, int order) {
            value_t const h = 1.0 / value_t(n - 1);
            grid_field<value_t, 2> rho({n, n}, {h, h}, {},
                                       {GB::dirichlet, GB::dirichlet});
            for (auto& v : rho.values())
                v = -1.0;
            grid_solve_options opt;
            opt.order = order;
            auto const u = grid_poisson_solve(rho, {}, opt);
            return std::abs(u(std::ptrdiff_t(n / 2), std::ptrdiff_t(n / 2)) - exact);
        };
        double const c2 = std::log2(center(17, 2) / center(33, 2));
        double const c4 = std::log2(center(17, 4) / center(33, 4));
        double const c6 = std::log2(center(17, 6) / center(33, 6));
        CAPTURE(c2);
        CAPTURE(c4);
        CAPTURE(c6);
        CHECK(std::abs(c2 - 2.0) < 0.1);
        CHECK(std::abs(c4 - 4.0) < 0.2);
        CHECK(std::abs(c6 - 4.0) < 0.2);
        CHECK(center(33, 4) > 4.0 * center(33, 6)); // measured 6.7

        // the largest error over the grid and the center's, against a series: {largest,
        // center} as rates from 17 to 33 nodes
        using kinds = std::array<axis_boundary, 2>;
        auto rates = [](kinds const& k, grid_boundary_data<value_t, 2> const& bc,
                        value_t source, int order, auto const& series) {
            double largest[2], middle[2];
            for (int j = 0; j < 2; ++j) {
                std::size_t const n = (j == 0) ? 17 : 33;
                value_t const h = 1.0 / value_t(n - 1);
                grid_field<value_t, 2> rho({n, n}, {h, h}, {}, k);
                for (auto& v : rho.values())
                    v = source;
                grid_solve_options opt;
                opt.order = order;
                auto const u = grid_poisson_solve(rho, bc, opt);
                largest[j] = 0.0;
                for (std::size_t lin = 0; lin < u.size(); ++lin) {
                    vec2d const r = u.point(u.index_of(lin));
                    largest[j] = std::max(largest[j],
                                          std::abs(u.values()[lin] - series(r.x, r.y)));
                }
                std::ptrdiff_t const c = std::ptrdiff_t(n / 2);
                middle[j] = std::abs(u(c, c) - series(0.5, 0.5));
            }
            return std::array<double, 2>{std::log2(largest[0] / largest[1]),
                                         std::log2(middle[0] / middle[1])};
        };
        // rho = -1, u = 0 on every side: x (1 - x) / 2 and a sum that removes it at y =
        // 0, 1
        auto held = [](double x, double y) {
            double s = 0.5 * x * (1.0 - x);
            double const d = std::min(y, 1.0 - y);
            for (int k = 1; k < 6000; k += 2) {
                double const kp = k * pi;
                s -= 4.0 / (kp * kp * kp) * std::sin(kp * x) *
                     (std::exp(-kp * d) + std::exp(-kp * (1.0 - d))) /
                     (1.0 + std::exp(-kp));
            }
            return s;
        };
        CHECK(std::abs(held(0.5, 0.5) - exact) < 1.0e-9);
        // no source, u = 0 on three sides and the outward flux q = 1 on the fourth, x =
        // 1: u = 0 along the neighboring sides asks q = 0 in the corners
        auto flux = [](double x, double y) {
            double s = 0.0;
            for (int k = 1; k < 40001; k += 2) {
                double const kp = k * pi, e = std::exp(kp * (x - 1.0));
                s += 4.0 / (kp * kp) * std::sin(kp * y) * e *
                     (1.0 - std::exp(-2.0 * kp * x)) / (1.0 + std::exp(-2.0 * kp));
                if (e < 1.0e-18) break;
            }
            return s;
        };
        kinds const all_held{GB::dirichlet, GB::dirichlet};
        kinds const one_flux{axis_boundary{GB::dirichlet, GB::neumann}, GB::dirichlet};
        grid_boundary_data<value_t, 2> one, sine;
        one.set(0, grid_side::hi, [](vec2d const&) { return 1.0; });
        sine.set(0, grid_side::hi, [](vec2d const& r) { return std::sin(pi * r.y); });
        for (int order : {2, 4, 6}) {
            CAPTURE(order);
            // measured 1.99 / 2.00 / 2.00
            auto const a = rates(all_held, {}, -1.0, order, held);
            CHECK(std::abs(a[0] - 2.0) < 0.1);
            // measured 1.01 at every order beside the corner, 1.99 / 1.99 / 2.00 in the
            // middle
            auto const b = rates(one_flux, one, 0.0, order, flux);
            CHECK(std::abs(b[0] - 1.0) < 0.1);
            CHECK(std::abs(b[1] - 2.0) < 0.1);
            // the same walls with a flux that vanishes in the corners: each order is
            // kept, measured 1.99 / 3.97 / 5.98
            auto const c = rates(one_flux, sine, 0.0, order, [](double x, double y) {
                return std::sinh(pi * x) / (pi * std::cosh(pi)) * std::sin(pi * y);
            });
            CHECK(std::abs(c[0] - double(order)) < 0.1);
        }
    }

    TEST_CASE("grid_poisson_solve: a closed form -- the potential of a square with one "
              "side held at V0")
    {
        // Laplace's equation in the unit square, u = 1 on y = 1 and 0 on the other three
        // sides. The four problems with one side at 1, rotated into each other, sum to u
        // = 1 everywhere, so at the center each gives exactly 1/4 -- on the grid as well
        // (the corners, where the data jump, enter no row). Elsewhere the series
        //
        //     u = sum over odd k of 4 / (k pi) sin(k pi x) sinh(k pi y) / sinh(k pi)
        //
        // at (0.5, 0.75), against which the error falls at order 2.
        auto series = [](value_t x, value_t y) {
            double s = 0.0;
            for (int k = 1; k < 400; k += 2) {
                double const kp = k * pi;
                s += 4.0 / kp * std::sin(kp * x) * std::exp(kp * (y - 1.0)) *
                     (1.0 - std::exp(-2.0 * kp * y)) / (1.0 - std::exp(-2.0 * kp));
            }
            return s;
        };
        auto solve = [](std::size_t n) {
            value_t const h = 1.0 / value_t(n - 1);
            grid_field<value_t, 2> rho({n, n}, {h, h}, {},
                                       {GB::dirichlet, GB::dirichlet});
            grid_boundary_data<value_t, 2> bc;
            bc.set(1, grid_side::hi, [](vec2d const&) { return 1.0; });
            return grid_poisson_solve(rho, bc);
        };
        double e[3];
        std::size_t const ns[3] = {17, 33, 65};
        for (int j = 0; j < 3; ++j) {
            auto const u = solve(ns[j]);
            std::ptrdiff_t const c = std::ptrdiff_t(ns[j] / 2);
            std::ptrdiff_t const q = std::ptrdiff_t(3 * (ns[j] - 1) / 4);
            CHECK(std::abs(u(c, c) - 0.25) < 1.0e-12); // measured 6.6e-15 .. 3.2e-14
            e[j] = std::abs(u(c, q) - series(0.5, 0.75));
        }
        // measured: 1.2e-3, 3.1e-4, 7.7e-5 -- ratios 3.92, 3.98
        CHECK(std::abs(std::log2(e[0] / e[1]) - 2.0) < 0.1);
        CHECK(std::abs(std::log2(e[1] / e[2]) - 2.0) < 0.05);
    }

    TEST_CASE("grid_poisson_solve: a singular problem -- neumann or periodic on every "
              "wall, the discrete Gauss law")
    {
        // Without a dirichlet node and with kappa = 0 the solution is fixed only up to a
        // constant, and exists only where the source's weighted sum equals the walls'
        // flux -- the trapezoid rule on both sides, so the condition is the discrete
        // Gauss law and holds exactly. The solver returns the zero-mean solution and
        // reports the right-hand side's removed part.
        std::size_t const n = 21;
        value_t const h = 1.0 / value_t(n - 1);
        grid_field<value_t, 2> shape({n, n}, {h, h}, {}, {GB::neumann, GB::neumann});
        grid_poisson_solver<value_t, 2> const solver(shape);
        grid_field<value_t, 2> one = shape;
        for (auto& v : one.values())
            v = 1.0;
        auto mean = [&](grid_field<value_t, 2> const& f) {
            return solver.inner(f, one) / solver.inner(one, one);
        };

        // (1) u = x^2 + y^2: rho = 4, outward fluxes 0 at the lower walls and 2 at the
        // upper ones -- compatible on the grid exactly, and every row exact on a
        // quadratic, so the solve returns u - mean(u) to the solver's tolerance
        grid_field<value_t, 2> rho = shape;
        for (auto& v : rho.values())
            v = 4.0;
        grid_boundary_data<value_t, 2> bc;
        bc.set(0, grid_side::hi, [](vec2d const&) { return 2.0; });
        bc.set(1, grid_side::hi, [](vec2d const&) { return 2.0; });
        grid_solve_report rep;
        auto const s = solver.solve(rho, bc, &rep);
        grid_field<value_t, 2> u = shape;
        u.sample([](vec2d const& r) { return r.x * r.x + r.y * r.y; });
        value_t const mu = mean(u);
        double diff = 0.0;
        for (std::size_t lin = 0; lin < u.size(); ++lin)
            diff = std::max(diff, std::abs(s.values()[lin] - (u.values()[lin] - mu)));
        CHECK(diff < 1.0e-10);
        CHECK(rep.incompatibility < 1.0e-13);
        CHECK(std::abs(mean(s)) < 1.0e-13);

        // (2) the same source shifted by 0.5: incompatible -- the removed part reported,
        // the solution the compatible one
        grid_field<value_t, 2> rho2 = shape;
        for (auto& v : rho2.values())
            v = 4.5;
        grid_solve_report rep2;
        auto const s2 = solver.solve(rho2, bc, &rep2);
        double diff2 = 0.0;
        for (std::size_t lin = 0; lin < u.size(); ++lin)
            diff2 = std::max(diff2, std::abs(s2.values()[lin] - s.values()[lin]));
        CHECK(diff2 < 1.0e-10);
        // the removed part, the shift's total 0.5, against the totals of the source, 4.5,
        // and of the fluxes, 2 + 2: every one of them exact by the trapezoid rule
        CHECK(std::abs(rep2.incompatibility - 0.5 / 8.5) < 1.0e-13); // 0.0588
        // a source whose total is zero: the totals of its magnitude keep the number small
        grid_field<value_t, 2> rho0 = shape;
        rho0.sample([](vec2d const& r) { return std::cos(pi * r.x); });
        grid_solve_report rep0;
        (void)solver.solve(rho0, {}, &rep0);
        CHECK(rep0.incompatibility < 1.0e-14);

        // (3) periodic in both axes: sin(2 pi x) cos(2 pi y) is an eigenvector of the
        // five-point Laplacian, eigenvalue -(8 / h^2) sin^2(pi h), so the solution is
        // rho over it, exactly
        std::size_t const m = 24;
        value_t const hp = 1.0 / value_t(m);
        grid_field<value_t, 2> rp({m, m}, {hp, hp});
        rp.sample([](vec2d const& r) {
            return std::sin(2.0 * pi * r.x) * std::cos(2.0 * pi * r.y);
        });
        grid_solve_report rep3;
        auto const sp = grid_poisson_solve(rp, {}, {}, &rep3);
        value_t const lam = -8.0 / (hp * hp) * std::sin(pi * hp) * std::sin(pi * hp);
        double diff3 = 0.0, scale3 = 0.0;
        for (std::size_t lin = 0; lin < sp.size(); ++lin) {
            diff3 = std::max(diff3, std::abs(sp.values()[lin] - rp.values()[lin] / lam));
            scale3 = std::max(scale3, std::abs(rp.values()[lin] / lam));
        }
        CHECK(diff3 < 1.0e-12 * scale3);
        CHECK(rep3.incompatibility < 1.0e-13);
    }

    TEST_CASE(
        "grid_poisson_solve: an open domain -- the free-space potential as dirichlet "
        "data, or walls far away")
    {
        // A Gaussian charge (sigma 0.1, total 1, eps0 = 1) in free space: no wall, the
        // potential phi = erf(r / (sigma sqrt 2)) / (4 pi r) vanishing at infinity. On a
        // box the condition at infinity is replaced: (1) by the free-space potential
        // itself as dirichlet data on the walls -- the grid solution then converges to
        // the free-space one at order 2; (2) by phi = 0 on walls far away -- the error is
        // about the potential the charge leaves at the walls, 1 / (4 pi L), and halves
        // only when the box's half-width L doubles.
        double const sig = 0.1;
        auto phi = [&](vec3d const& r) {
            double const d = std::sqrt(r.x * r.x + r.y * r.y + r.z * r.z);
            if (d < 1.0e-12) return std::sqrt(2.0 / pi) / (4.0 * pi * sig);
            return std::erf(d / (sig * std::sqrt(2.0))) / (4.0 * pi * d);
        };
        // the least and the greatest value of u - phi over the inner box [-1/4, 1/4]^3
        auto range = [&](double L, double h, bool free_space_walls, int order) {
            std::size_t const n = std::size_t(std::lround(2.0 * L / h)) + 1;
            grid_field<value_t, 3> rhs({n, n, n}, {h, h, h}, {-L, -L, -L},
                                       {GB::dirichlet, GB::dirichlet, GB::dirichlet});
            rhs.sample([&](vec3d const& r) {
                return -std::exp(-(r.x * r.x + r.y * r.y + r.z * r.z) /
                                 (2.0 * sig * sig)) /
                       std::pow(2.0 * pi * sig * sig, 1.5);
            });
            grid_boundary_data<value_t, 3> bc;
            if (free_space_walls) {
                for (std::size_t a = 0; a < 3; ++a) {
                    bc.set(a, grid_side::lo, phi);
                    bc.set(a, grid_side::hi, phi);
                }
            }
            grid_solve_options opt;
            opt.order = order;
            auto const u = grid_poisson_solve(rhs, bc, opt);
            std::array<double, 2> e{1.0e300, -1.0e300};
            for (std::size_t lin = 0; lin < u.size(); ++lin) {
                vec3d const r = u.point(u.index_of(lin));
                if (std::abs(r.x) <= 0.25 + 1e-9 && std::abs(r.y) <= 0.25 + 1e-9 &&
                    std::abs(r.z) <= 0.25 + 1e-9) {
                    e[0] = std::min(e[0], double(u.values()[lin] - phi(r)));
                    e[1] = std::max(e[1], double(u.values()[lin] - phi(r)));
                }
            }
            return e;
        };
        auto err = [&](double L, double h, bool free_space_walls, int order = 2) {
            auto const e = range(L, h, free_space_walls, order);
            return std::max(std::abs(e[0]), std::abs(e[1]));
        };
        // (1) measured: 1.28e-2, 3.11e-3, 7.71e-4 at h = 1/16, 1/32, 1/64 -- 2.04, 2.01
        double const e16 = err(0.5, 1.0 / 16.0, true);
        double const e32 = err(0.5, 1.0 / 32.0, true);
        CHECK(std::abs(std::log2(e16 / e32) - 2.0) < 0.1);
        // at order 4: 1.24e-3, 8.36e-5 -- 3.89 (3.97 to h = 1/64)
        double const f16 = err(0.5, 1.0 / 16.0, true, 4);
        double const f32 = err(0.5, 1.0 / 32.0, true, 4);
        CHECK(std::abs(std::log2(f16 / f32) - 4.0) < 0.2);
        // (2) measured: 0.139, 0.070 at L = 0.5, 1 (h = 1/16) -- 1 / (4 pi L) is 0.159,
        // 0.080; 0.035 and 0.018 at L = 2 and 4
        double const w05 = err(0.5, 1.0 / 16.0, false);
        double const w10 = err(1.0, 1.0 / 16.0, false);
        CHECK(std::abs(w05 / w10 - 2.0) < 0.1);
        CHECK(w05 > 0.8 / (4.0 * pi * 0.5));
        CHECK(w05 > 10.0 * e16);
        // that error is nearly the same everywhere around the charge -- the difference of
        // the two solutions has no source in the box -- so the field E = -nabla phi keeps
        // little of it: at order 4 and L = 1 it varies by 0.0014 of its 0.070
        auto const s = range(1.0, 1.0 / 16.0, false, 4);
        CHECK(s[1] < -0.8 / (4.0 * pi));
        CHECK(s[1] - s[0] < 0.05 * std::abs(s[0]));
    }

    TEST_CASE("grid_poisson_solver: the operator is symmetric in the weighted inner "
              "product, and only in it")
    {
        // The reason conjugate gradients apply: <x, A y>_H = <A x, y>_H, H halving the
        // weight of a node per neumann or conducting wall it lies on. The plain sum is
        // not symmetric wherever such a wall is -- the falsifier.
        std::mt19937 gen(20261214u);
        std::uniform_real_distribution<double> dist(-1.0, 1.0);
        auto check_at = [&](auto shape, int order) {
            using F = decltype(shape);
            grid_solve_options opt;
            opt.order = order;
            grid_poisson_solver<typename F::value_type, 2> const solver(shape, opt);
            F r1 = shape, r2 = shape, x = shape, y = shape, ax = shape, ay = shape;
            for (auto* f : {&r1, &r2}) {
                for (auto& v : f->values()) {
                    if constexpr (std::is_same_v<typename F::value_type, value_t>)
                        v = dist(gen);
                    else v = vec2d{dist(gen), dist(gen)};
                }
            }
            // x and y in the space of the unknowns (zero where a wall fixes a value)
            solver.apply(r1, x);
            solver.apply(r2, y);
            solver.apply(x, ax);
            solver.apply(y, ay);
            double const xay = solver.inner(x, ay);
            double const axy = solver.inner(ax, y);
            CHECK(std::abs(xay - axy) < 1.0e-12 * std::abs(xay));
            F one = shape;
            for (auto& v : one.values()) {
                if constexpr (std::is_same_v<typename F::value_type, value_t>) v = 1.0;
                else v = vec2d{1.0, 1.0};
            }
            // the plain sum (every weight 1): not symmetric
            auto plain = [](F const& a, F const& b) {
                double s = 0.0;
                for (std::size_t lin = 0; lin < a.size(); ++lin) {
                    if constexpr (std::is_same_v<typename F::value_type, value_t>)
                        s += a.values()[lin] * b.values()[lin];
                    else
                        s += a.values()[lin].x * b.values()[lin].x +
                             a.values()[lin].y * b.values()[lin].y;
                }
                return s;
            };
            return std::abs(plain(x, ay) - plain(ax, y)) / std::abs(plain(x, ay));
        };
        // the image is symmetric at every order, the known derivatives are not in it
        auto check = [&](auto const& shape) {
            return std::min({check_at(shape, 2), check_at(shape, 4), check_at(shape, 6)});
        };
        // measured: weighted below 2e-15, the plain sum at order 2 0.115 / 0.516 / 0.054
        CHECK(check(grid_field<value_t, 2>(
                  {9, 11}, {0.1, 0.12}, {},
                  {axis_boundary{GB::dirichlet, GB::neumann}, GB::neumann})) > 1.0e-4);
        CHECK(check(grid_field<vec2d, 2>(
                  {10, 9}, {0.2, 0.1}, {},
                  {GB::conducting, axis_boundary{GB::neumann, GB::dirichlet}})) > 1.0e-4);
        CHECK(check(grid_field<value_t, 2>(
                  {8, 9}, {0.2, 0.1}, {},
                  {GB::periodic, axis_boundary{GB::neumann, GB::dirichlet}})) > 1.0e-4);
    }

    TEST_CASE("grid_poisson_solver: set up once, solved many times -- implicit diffusion "
              "steps")
    {
        // (u_new - u_old) / dt = laplacian(u_new) is laplacian(u_new) - u_new / dt =
        // -u_old / dt: kappa = 1 / dt. The mode sin(pi x) between two held ends decays by
        // 1 / (1 + dt lambda) per step, lambda = (4 / h^2) sin^2(pi h / 2) the discrete
        // Laplacian's eigenvalue -- the solver object, set up once, takes every step.
        std::size_t const n = 33;
        value_t const h = 1.0 / value_t(n - 1);
        value_t const dt = 0.01;
        grid_field<value_t, 1> u({n}, {h}, {}, {GB::dirichlet});
        u.sample([](value_t x) { return std::sin(pi * x); });
        auto const u0 = u;
        grid_solve_options opt;
        opt.kappa = 1.0 / dt;
        grid_poisson_solver<value_t, 1> const solver(u, opt);
        value_t const lam =
            4.0 / (h * h) * std::sin(pi * h / 2.0) * std::sin(pi * h / 2.0);
        value_t factor = 1.0;
        for (int step = 0; step < 5; ++step) {
            grid_field<value_t, 1> rho = u;
            for (auto& v : rho.values())
                v = -v / dt;
            auto const next = solver.solve(rho);
            if (step == 0) { // the one-off form: the same setup, the same bits
                auto const once = grid_poisson_solve(rho, {}, opt);
                int same = 0;
                for (std::size_t i = 0; i < n; ++i)
                    same += (once(i) == next(i)) ? 1 : 0;
                CHECK(same == int(n));
            }
            u = next;
            factor /= (1.0 + dt * lam);
        }
        double diff = 0.0;
        for (std::size_t i = 0; i < n; ++i)
            diff = std::max(diff, std::abs(u(i) - factor * u0(i)));
        CHECK(diff < 1.0e-12);
    }

    TEST_CASE("grid_poisson_solver: implicit steps above order 2 -- the grid has to "
              "resolve them")
    {
        // A step of u_t = D laplacian(u) has kappa = 1 / (D dt) and rho = -kappa u_old.
        // At orders 4 and 6 the derivatives known on a wall then come from u_old on the
        // grid, by one-sided differences, times kappa and, at order 6, kappa^2 -- so a
        // step much shorter than h^2 / D amplifies the differences' error. growth() is
        // the factor per step of the mode that grows most, from a random field.
        auto growth = []<std::size_t D>(std::integral_constant<std::size_t, D>,
                                        std::size_t n, axis_boundary const& ends,
                                        int order, value_t kappa_h2, int steps) {
            value_t const h = 1.0 / value_t(n - 1);
            std::array<std::size_t, D> extent;
            std::array<value_t, D> spacing;
            std::array<axis_boundary, D> walls;
            extent.fill(n);
            spacing.fill(h);
            walls.fill(ends);
            grid_field<value_t, D> u(extent, spacing, {}, walls);
            std::mt19937 gen(20261215u);
            std::uniform_real_distribution<double> dist(-1.0, 1.0);
            for (auto& v : u.values())
                v = dist(gen);
            grid_solve_options opt;
            opt.order = order;
            opt.kappa = kappa_h2 / (h * h);
            grid_poisson_solver<value_t, D> const step(u, opt);
            double factor = 0.0;
            for (int s = 0; s < steps; ++s) {
                u = step.solve(grid_map(u, [&](value_t v) { return -opt.kappa * v; }));
                factor = 0.0;
                for (value_t const v : u.values())
                    factor = std::max(factor, double(std::abs(v)));
                for (auto& v : u.values())
                    v /= factor;
            }
            return factor;
        };
        std::integral_constant<std::size_t, 1> const line;
        std::integral_constant<std::size_t, 3> const space;
        axis_boundary const held{GB::dirichlet}, flux{GB::neumann};
        axis_boundary const mixed{GB::dirichlet, GB::neumann};
        for (int order : {2, 4, 6}) {
            CAPTURE(order);
            // dt = h^2 / D, the limit the header states, and a tenth of it: no growth
            for (value_t const k : {1.0, 10.0}) {
                for (axis_boundary const& ends : {held, flux, mixed})
                    CHECK(growth(line, 33, ends, order, k, 200) < 1.0 + 1.0e-9);
            }
            CHECK(growth(space, 11, flux, order, 1.0, 60) < 1.0 + 1.0e-9);
        }
        // shorter steps: orders 2 and 4 still do not grow, order 6 does at a neumann wall
        // -- measured 3.816 per step at h^2 / (100 D), 34.4 at h^2 / (1000 D)
        for (int order : {2, 4})
            CHECK(growth(line, 33, flux, order, 1000.0, 200) < 1.0 + 1.0e-9);
        CHECK(std::abs(growth(line, 33, flux, 6, 100.0, 60) - 3.816) < 0.01);

        // one step after the value at x = 0 has jumped from 0 to 1, at h^2 / (100 D): the
        // solution lies between 0 and 1; order 4 undershoots by 0.070, order 2 does not
        auto least = [](int order) {
            std::size_t const n = 65;
            value_t const h = 1.0 / value_t(n - 1);
            grid_field<value_t, 1> rho({n}, {h}, {}, {GB::dirichlet});
            grid_boundary_data<value_t, 1> bc;
            bc.set(0, grid_side::lo, [](value_t const&) { return 1.0; });
            grid_solve_options opt;
            opt.order = order;
            opt.kappa = 100.0 / (h * h);
            auto const u = grid_poisson_solve(rho, bc, opt);
            return double(*std::min_element(u.values().begin(), u.values().end()));
        };
        CHECK(least(2) > -1.0e-12);
        CHECK(least(4) < -0.05);
    }

    TEST_CASE(
        "grid_poisson_solve: the report's residual is that of the solution returned")
    {
        std::size_t const n = 129;
        value_t const h = 1.0 / value_t(n - 1);
        grid_field<value_t, 2> rho({n, n}, {h, h}, {}, {GB::dirichlet, GB::dirichlet});
        rho.sample([](vec2d const& r) { return std::exp(r.x * r.y); });
        auto solve = [&](value_t tolerance, int order) {
            grid_solve_options opt;
            opt.tolerance = tolerance;
            opt.order = order;
            grid_poisson_solver<value_t, 2> const solver(rho, opt);
            grid_solve_report rep;
            auto const u = solver.solve(rho, {}, &rep);
            auto const plain = solver.solve(rho); // asking for the report changes nothing
            CHECK(u.values() == plain.values());
            // |rho - A u| / |rho| by the solver's own operator: at order 2 and with zero
            // data rho is the right-hand side
            grid_field<value_t, 2> r = rho;
            solver.apply(u, r);
            for (std::size_t lin = 0; lin < r.size(); ++lin)
                r.values()[lin] = rho.values()[lin] - r.values()[lin];
            double const own = std::sqrt(solver.inner(r, r) / solver.inner(rho, rho));
            return std::array<double, 2>{double(rep.residual), own};
        };
        // a tolerance above rounding is reached
        auto const loose = solve(1.0e-8, 2);
        CHECK(std::abs(loose[0] - loose[1]) < 1.0e-6 * loose[1]);
        CHECK(loose[0] < 1.01e-8);
        // the default one, 2.2e-13, is below what rounding allows on this grid: the
        // iteration's running residual reaches it, the solution's stays at 3e-12
        auto const tight = solve(0.0, 2);
        CHECK(std::abs(tight[0] - tight[1]) < 1.0e-6 * tight[1]);
        CHECK(tight[0] > 5.0e-13);
        CHECK(tight[0] < 5.0e-11);
    }

    TEST_CASE("grid_poisson_solve: refusals, and a run that does not converge")
    {
        auto bounded = [] {
            grid_field<value_t, 1> r({9}, {0.1}, {},
                                     {axis_boundary{GB::dirichlet, GB::bounded}});
            return grid_poisson_solve(r);
        };
        CHECK_THROWS_WITH_AS(bounded(),
                             "grid_poisson_solve: axis 0 has a bounded end, which "
                             "prescribes nothing -- give every end a condition "
                             "(dirichlet, neumann, conducting or periodic)",
                             std::invalid_argument);
        grid_field<value_t, 1> r({9}, {0.1}, {}, {GB::dirichlet});
        grid_solve_options o4;
        for (int order : {0, 3, 8}) {
            o4.order = order;
            CHECK_THROWS_WITH_AS((void)grid_poisson_solve(r, {}, o4),
                                 ("grid_poisson_solve: the differences are of order 2, 4 "
                                  "or 6, not " +
                                  std::to_string(order))
                                     .c_str(),
                                 std::invalid_argument);
        }
        o4.order = 4;
        auto few4 = [&] {
            grid_field<value_t, 1> s({5}, {0.1}, {}, {GB::dirichlet});
            return grid_poisson_solve(s, {}, o4);
        };
        CHECK_THROWS_WITH_AS(few4(), "grid_poisson_solve: axis 0 has 5 nodes, it needs 6",
                             std::invalid_argument);
        for (value_t k : {value_t(-1.0), std::numeric_limits<value_t>::quiet_NaN(),
                          std::numeric_limits<value_t>::infinity()}) {
            grid_solve_options ok;
            ok.kappa = k;
            CHECK_THROWS_WITH_AS((void)grid_poisson_solve(r, {}, ok),
                                 "grid_poisson_solve: kappa must be finite and >= 0",
                                 std::invalid_argument);
        }
        auto few = [] {
            grid_field<value_t, 1> s({3}, {0.1}, {}, {GB::dirichlet});
            return grid_poisson_solve(s);
        };
        CHECK_THROWS_WITH_AS(few(), "grid_poisson_solve: axis 0 has 3 nodes, it needs 4",
                             std::invalid_argument);
        auto plain_wall = [] {
            grid_field<value_t, 2> s({5, 5}, {0.1, 0.1}, {},
                                     {GB::conducting, GB::dirichlet});
            return grid_poisson_solve(s);
        };
        CHECK_THROWS_AS(plain_wall(), std::invalid_argument);
        grid_poisson_solver<value_t, 1> const solver(r);
        grid_field<value_t, 1> other({9}, {0.2}, {}, {GB::dirichlet});
        CHECK_THROWS_WITH_AS((void)solver.solve(other),
                             "grid_poisson_solve: rho is not on the grid of the setup",
                             std::invalid_argument);
        // data on an end that takes none: a period, a conducting wall
        auto stray = [](grid_boundary kind, grid_side side) {
            grid_field<scalar2d, 2> s({9, 9}, {0.1, 0.1}, {}, {GB::dirichlet, kind});
            grid_boundary_data<scalar2d, 2> bc;
            bc.set(1, side, [](vec2d const&) { return scalar2d(1.0); });
            return grid_poisson_solve(s, bc);
        };
        CHECK_THROWS_WITH_AS(stray(GB::conducting, grid_side::lo),
                             "grid_poisson_solve: data at the lower end of axis 1, which "
                             "is neither a dirichlet nor a neumann one and takes none",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(stray(GB::periodic, grid_side::hi),
                             "grid_poisson_solve: data at the upper end of axis 1, which "
                             "is neither a dirichlet nor a neumann one and takes none",
                             std::invalid_argument);
        // a source or a datum that is not finite
        char const* const not_finite =
            "grid_poisson_solve: the right-hand side is not finite -- rho or the "
            "boundary data hold an infinite or an undefined value";
        for (value_t bad : {std::numeric_limits<value_t>::quiet_NaN(),
                            std::numeric_limits<value_t>::infinity()}) {
            grid_field<value_t, 1> s = r;
            s(4) = bad;
            CHECK_THROWS_WITH_AS((void)grid_poisson_solve(s), not_finite,
                                 std::invalid_argument);
            grid_boundary_data<value_t, 1> bc;
            bc.set(0, grid_side::lo, [bad](value_t const&) { return bad; });
            CHECK_THROWS_WITH_AS((void)grid_poisson_solve(r, bc), not_finite,
                                 std::invalid_argument);
        }
        // the order is the options' first member: {4} is order 4, not kappa = 4
        grid_solve_options const four{4};
        CHECK(four.order == 4);
        CHECK(four.kappa == 0.0);
        // two iterations are too few for 33 nodes
        grid_field<value_t, 1> big({33}, {0.03}, {}, {GB::dirichlet});
        big.sample([](value_t x) { return std::sin(3.0 * x); });
        grid_solve_options o2;
        o2.max_iterations = 2;
        bool thrown = false;
        try {
            (void)grid_poisson_solve(big, {}, o2);
        }
        catch (std::runtime_error const& e) {
            std::string const what = e.what();
            thrown = what.starts_with(
                "grid_poisson_solve: no convergence in 2 iterations, the relative "
                "residual ");
            CHECK(what.ends_with(" against 2.2e-13"));
        }
        CHECK(thrown);
    }

    TEST_CASE("grid_poisson_solve: one problem at three orders, in numbers")
    {
        // ga_docu.pdf, "Boundary conditions", the table of one problem at three orders: u
        // = cos(2x + 0.3) e^y sin(z + 0.4) + x^3 y^2 in the unit cube, dirichlet walls in
        // x, at y = 1 and at z = 0, neumann walls at y = 0 and z = 1. The largest error
        // is 2.6e-6 at order 4 and 9.0e-9 at order 6, both on 17^3 nodes, and 5.3e-6 at
        // order 2 on 129^3. That last solve takes seconds and is ga_bench_poisson_grid's;
        // here order 2 runs on 17^3 and 33^3, whose errors fall to it at their order.
        // The iterations, 128 and 136 for the two, grow with the nodes per axis.
        auto wave = [](vec3d const& r) {
            return std::cos(2.0 * r.x + 0.3) * std::exp(r.y) * std::sin(r.z + 0.4);
        };
        auto u = [&](vec3d const& r) {
            return value_t(wave(r) + r.x * r.x * r.x * r.y * r.y);
        };
        struct run {
            double error;
            double iterations;
        };
        auto solve = [&](std::size_t n, int order) {
            value_t const h = 1.0 / value_t(n - 1);
            grid_field<value_t, 3> rho({n, n, n}, {h, h, h}, {},
                                       {GB::dirichlet,
                                        axis_boundary{GB::neumann, GB::dirichlet},
                                        axis_boundary{GB::dirichlet, GB::neumann}});
            rho.sample([&](vec3d const& r) { // -4 + 1 - 1 times the wave
                return value_t(-4.0 * wave(r) + 6.0 * r.x * r.y * r.y +
                               2.0 * r.x * r.x * r.x);
            });
            grid_boundary_data<value_t, 3> bc;
            bc.set(0, grid_side::lo, u);
            bc.set(0, grid_side::hi, u);
            bc.set(1, grid_side::hi, u);
            bc.set(2, grid_side::lo, u);
            bc.set(1, grid_side::lo, [&](vec3d const& r) { // the outward normal is -e2
                return value_t(-(wave(r) + 2.0 * r.x * r.x * r.x * r.y));
            });
            bc.set(2, grid_side::hi, [](vec3d const& r) {
                return value_t(std::cos(2.0 * r.x + 0.3) * std::exp(r.y) *
                               std::cos(r.z + 0.4));
            });
            grid_solve_options opt;
            opt.order = order;
            grid_solve_report report;
            auto const s = grid_poisson_solve(rho, bc, opt, &report);
            double worst = 0.0;
            for (std::size_t lin = 0; lin < s.size(); ++lin)
                worst = std::max(worst,
                                 std::abs(s.values()[lin] - u(s.point(s.index_of(lin)))));
            return run{worst, double(report.iterations)};
        };
        run const four = solve(17, 4), six = solve(17, 6);
        CHECK(std::abs(four.error / 2.6e-6 - 1.0) < 0.02);
        CHECK(std::abs(six.error / 9.0e-9 - 1.0) < 0.02);
        CHECK(std::abs(four.iterations - 128.0) < 10.0);
        CHECK(std::abs(six.iterations - 136.0) < 10.0);
        run const coarse = solve(17, 2), fine = solve(33, 2);
        CHECK(std::abs(std::log2(coarse.error / fine.error) - 2.0) < 0.05);
        CHECK(std::abs(fine.error / 16.0 / 5.3e-6 - 1.0) < 0.05); // on 129^3
        CHECK(std::abs(fine.iterations / coarse.iterations - 2.0) < 0.2);
    }
}

#include "ga_derivative_examples_test.hpp" // ga_docu.pdf's examples
#include "ga_numerics_preconditions_test.hpp"
