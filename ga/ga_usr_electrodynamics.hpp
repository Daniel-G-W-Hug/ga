#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <cmath>     // std::sqrt
#include <stdexcept> // std::invalid_argument

#include "ga_usr_consts.hpp"     // g4_4ds, g14_4ds, g24_4ds, g34_4ds
#include "ga_usr_types.hpp"      // vec3d, vec4ds, bivec4ds, mvec4ds_e
#include "ga_value_t.hpp"        // value_t
#include "sta/ga_sta4ds_ops.hpp" // the geometric product, gr1, r_dual

/////////////////////////////////////////////////////////////////////////////////////////
// Electrodynamics in the space-time algebra STA4DS: the electromagnetic field as one
// bivector, a particle's four-velocity, the Lorentz force on it and the rotor equation
// of its motion. SI units, the speed of light a defaulted argument: a caller in natural
// units passes c = 1 and gets the same expressions.
//
// THE FIELD. With the relative vectors sigma_k = g_k ^ g4 (k = 1, 2, 3; each squares to
// +1, together they span a copy of ega3d), the electric field E [V/m] and the flux
// density b [T] form the field bivector [T]
//
//     F = sum_k (E_k / c) sigma_k + sum_k b_k r_dual(sigma_k) ,
//
// the documentation's form (ga_docu.pdf, "The spacetime derivative"). In components, E
// on the time-space bivectors g14, g24, g34 with a plus and b on the space-space
// bivectors g23, g31, g12 with a minus. The DUAL carries ega3d's b <-> dual(b) over; the
// complement differs from it in sign on the time-space bivectors and would reverse
// Ampere's law. The PAIR of signs is fixed by the force law below, not by the field's
// transformation law, which a doubly wrong pair (+b with the opposite boost) satisfies
// too.
//
// THE FOUR-VELOCITY of a particle moving at v [m/s] is u = gamma (c g4 + v), with
// gamma = 1 / sqrt(1 - v^2 / c^2), so that u . u = c^2.
//
// THE LORENTZ FORCE on a charge q [C] is the proper force K = dp/dtau = q gr1(F u) [N]:
// its spatial part is gamma q (E + v x b), its time part gamma q E . v / c (the power,
// divided by c), and K . u = 0, so the motion keeps u . u = c^2.
//
// THE ROTOR EQUATION. Carried by a rotor R, u = c transform(g4, R) and
//
//     dR/dtau = (q / 2m) F R ,
//
// whose derivative of u is K / m again. For a constant F it integrates in closed form to
// R(tau) = exp((q tau / 2m) F) R(0): one exp of a general bivector, a boost times a
// rotation. Integrate it with rk4_step (ga_usr_utilities.hpp) and keep the rotor on its
// group by the versor norm sqrt(gr0(rev(R) R)), which sqrt(nrm_sq(R)) equals.
//
// provides:
//
// - speed_of_light                  : c in vacuum, 299792458 m/s (exact)
// - faraday_bivector(E, b, c)       : the field bivector F from E [V/m] and b [T]
// - electric_field(F, c)            : E back from F, the inverse's electric half
// - magnetic_field(F)               : b back from F, its magnetic half
// - four_velocity(v, c)             : u = gamma (c g4 + v); refuses |v| >= c
// - lorentz_force(F, u, q)          : the proper force K = q gr1(F u)
// - lorentz_rotor_rate(F, R, q, m)  : dR/dtau = (q / 2m) F R
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga {

inline value_t const speed_of_light = 299792458.0; // [m/s], exact by the SI definition

// F = sum_k (E_k / c) sigma_k + sum_k b_k r_dual(sigma_k), sigma_k = g_k ^ g4 [T]
inline bivec4ds faraday_bivector(vec3d const& E, vec3d const& b,
                                 value_t c = speed_of_light)
{
    using namespace sta;
    bivec4ds const electric =
        (E.x / c) * g14_4ds + (E.y / c) * g24_4ds + (E.z / c) * g34_4ds;
    bivec4ds const magnetic =
        b.x * r_dual(g14_4ds) + b.y * r_dual(g24_4ds) + b.z * r_dual(g34_4ds);
    return electric + magnetic;
}

// The inverse of faraday_bivector: each component is F's coefficient on the basis
// bivector faraday_bivector puts it on, read with the scalar product, under which the six
// basis bivectors are orthogonal -- so the convention keeps one home. With them, a field
// transformation is one sandwich: transform(F, R), then E and b read back.
inline vec3d electric_field(bivec4ds const& F, value_t c = speed_of_light)
{
    using namespace sta;
    auto coeff = [&F](bivec4ds const& g) {
        return value_t(dot(F, g)) / value_t(dot(g, g));
    };
    return vec3d{c * coeff(g14_4ds), c * coeff(g24_4ds), c * coeff(g34_4ds)};
}

inline vec3d magnetic_field(bivec4ds const& F)
{
    using namespace sta;
    auto coeff = [&F](bivec4ds const& g) {
        return value_t(dot(F, g)) / value_t(dot(g, g));
    };
    return vec3d{coeff(r_dual(g14_4ds)), coeff(r_dual(g24_4ds)), coeff(r_dual(g34_4ds))};
}

// u = gamma (c g4 + v), gamma = 1 / sqrt(1 - v^2 / c^2) [m/s]; |v| < c is required
inline vec4ds four_velocity(vec3d const& v, value_t c = speed_of_light)
{
    value_t const beta_sq = (v.x * v.x + v.y * v.y + v.z * v.z) / (c * c);
    if (!(beta_sq < 1.0)) { // also refuses NaN
        throw std::invalid_argument(
            "four_velocity: the speed must be smaller than the speed of light");
    }
    value_t const gamma = 1.0 / std::sqrt(1.0 - beta_sq);
    return vec4ds{gamma * v.x, gamma * v.y, gamma * v.z, gamma * c};
}

// the proper force on a charge q moving with four-velocity u in the field F,
// K = dp/dtau = q gr1(F u) [N]
inline vec4ds lorentz_force(bivec4ds const& F, vec4ds const& u, value_t q)
{
    using namespace sta;
    return q * gr1(F * u);
}

// the rotor equation of a charge q of mass m in the field F: dR/dtau = (q / 2m) F R,
// u = c transform(g4, R)
inline mvec4ds_e lorentz_rotor_rate(bivec4ds const& F, mvec4ds_e const& R, value_t q,
                                    value_t m)
{
    using namespace sta;
    return (value_t(0.5) * q / m) * (F * R);
}

} // namespace hd::ga
