// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include "ga/ga_cga.hpp"
#include "ga_test_tolerance.hpp" // value_t_is_double

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::cga; // use specific operations of CGA (Conformal Algebra)

/////////////////////////////////////////////////////////////////////////////////////////
// the literature's conformal notation as library calls: the rows of ga_docu.pdf,
// appendix "Translating the literature", that no other test pins
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("CGA translation: the literature's notation")
{
    TEST_CASE(
        "cga3dc: the literature's conformal point, special conformal map and dilation")
    {
        // Hestenes & Sobczyk's conformal point F(x) = x^2 n + 2 x - nbar, with n = e5 and
        // nbar = -2 e4 in the library's basis, is twice round_point3dc(x, 0). Their
        // special conformal map x (1 - c x)^-1 is get_transversion(t) with c = -t, Doran
        // & Lasenby's x (1 + a x)^-1 (10.84) is it with a = t. D&L's dilation maps x to
        // e^-alpha x (10.73): get_dilation(0, exp(-alpha)).
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        auto dist = [](vec3d const& p, vec3d const& q) {
            return std::hypot(p.x - q.x, p.y - q.y, p.z - q.z);
        };
        // the position of a round point (its vector part over its e4 coefficient)
        auto position = [](vec3dc const& X) {
            return vec3d{X.x / X.w, X.y / X.w, X.z / X.w};
        };
        vec3d const x{0.4, -1.1, 0.7};
        value_t const xx = value_t(ega::dot(x, x));
        vec3dc const F = xx * e5_3dc + vec3dc(2.0 * x.x, 2.0 * x.y, 2.0 * x.z, 0.0, 0.0) +
                         2.0 * e4_3dc;
        CHECK(F == 2.0 * round_point3dc(x.x, x.y, x.z, value_t(0)));

        // the special conformal map in the literature's form, in ega3d
        vec3d const t{0.3, 0.5, -0.2};
        // x (1 + t x)^-1, the literature's form, with ega3d's operators
        auto literature_form = [](vec3d const& xv, vec3d const& tv) {
            using namespace hd::ga::ega;
            mvec3d_e const d = mvec3d_e(scalar3d(1.0), bivec3d{}) + mvec3d_e(tv * xv);
            return gr1(mvec3d(xv) * mvec3d(inv(d)));
        };
        vec3d const x_dl = literature_form(x, t);
        vec3d const x_lib = position(transform(round_point3dc(x.x, x.y, x.z, value_t(0)),
                                               get_transversion(t.x, t.y, t.z)));
        CHECK(dist(x_lib, x_dl) < 1.0e-14);

        // the dilation
        value_t const al = 0.35;
        vec3d const x_dil = position(
            transform(round_point3dc(x.x, x.y, x.z, value_t(0)),
                      get_dilation(value_t(0), value_t(0), value_t(0), std::exp(-al))));
        CHECK(dist(x_dil, vec3d{std::exp(-al) * x.x, std::exp(-al) * x.y,
                                std::exp(-al) * x.z}) < 1.0e-14);

        // FALSIFICATION: the transversion with the parameter's sign of H&S read as the
        // library's misses
        vec3d const x_wrong =
            position(transform(round_point3dc(x.x, x.y, x.z, value_t(0)),
                               get_transversion(-t.x, -t.y, -t.z)));
        CHECK(dist(x_wrong, x_dl) > 0.1);
    }

    TEST_CASE(
        "cga3dc: the literature's radius of a circle and the scalar part of a product")
    {
        // Doran & Lasenby read a circle's squared radius off the GEOMETRIC square of the
        // trivector L through three points, rho^2 = -L^2 / (L ^ n)^2 (10.106), and the
        // angle of two rounds off <L1 L2>_0 (10.134). The library's radius_sq agrees; its
        // dot carries the reversion, so for trivectors dot(L1, L2) = -<L1 L2>_0, and an
        // angle read off dot alone is the supplement.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        value_t const r = 1.7;
        auto on_circle = [r](value_t phi) {
            return round_point3dc(0.3 + r * std::cos(phi), -0.2 + r * std::sin(phi), 0.5,
                                  0.0);
        };
        trivec3dc const L = wdg(wdg(on_circle(0.1), on_circle(1.9)), on_circle(4.0));
        mvec3dc const L2 = mvec3dc(L) * mvec3dc(L);
        quadvec3dc const Ln = wdg(L, e5_3dc);
        mvec3dc const Ln2 = mvec3dc(Ln) * mvec3dc(Ln);
        value_t const rho_sq = -value_t(gr0(L2)) / value_t(gr0(Ln2));
        CHECK(rho_sq == doctest::Approx(r * r).epsilon(1.0e-12));
        CHECK(value_t(radius_sq(L)) == doctest::Approx(r * r).epsilon(1.0e-12));

        trivec3dc const L_other = wdg(
            wdg(round_point3dc(0.0, 0.0, 0.0, 0.0), round_point3dc(1.0, 0.5, 0.2, 0.0)),
            round_point3dc(-0.4, 0.9, 1.1, 0.0));
        value_t const s = value_t(gr0(mvec3dc(L) * mvec3dc(L_other)));
        CHECK(s == doctest::Approx(-value_t(dot(L, L_other))).epsilon(1.0e-12));

        // FALSIFICATION: the book's formula, minus sign included, with dot in place of
        // the geometric squares gives -rho^2 (the reversion flips grade 3, not grade 4)
        value_t const rho_sq_dot = -value_t(dot(L, L)) / value_t(dot(Ln, Ln));
        CHECK(std::abs(rho_sq_dot - r * r) > 0.1);
    }
}
