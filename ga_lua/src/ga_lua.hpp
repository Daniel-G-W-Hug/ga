#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// GCC compatibility: Include <climits> before Lua headers to ensure LLONG_MAX is defined
#include <climits>
#include <cmath> // std::cosh/sinh/tanh, supplied when Lua's own were removed in 5.4

#define SOL_ALL_SAFETIES_ON 1
#include "sol/sol.hpp"

#include "ga/ga_cga.hpp"
#include "ga/ga_ega.hpp"
#include "ga/ga_pga.hpp"
#include "ga/ga_sta.hpp"

////////////////////////////////////////////////////////////////////////////////
// register basic types, geometric operations and constants
// of user-defined types with lua
////////////////////////////////////////////////////////////////////////////////
// EGA type registration functions
void register_2d_types(sol::state& lua);
void register_3d_types(sol::state& lua);
// PGA type registration functions
void register_2dp_types(sol::state& lua);
void register_3dp_types(sol::state& lua);
// STA type registration (G(1,3,0): scalar4ds ... mvec4ds)
void register_4ds_types(sol::state& lua);

// CGA type registration (G(3,1,0) / G(4,1,0): scalar2dc ... mvec3dc)
void register_2dc_types(sol::state& lua);
void register_3dc_types(sol::state& lua);
// PGA geometric convenience types (point / vector / line / plane subclasses)
void register_convenience_types(sol::state& lua);
// PGA physics pure-data structs (pose / kin_state / joint_state / loop_constraint)
// and their scoped enums (joint / constraint)
void register_physics_pods(sol::state& lua);
// geodesy: the ellipsoid, geodetic positions, ECEF <-> ENU, the projections onto the
// tangent plane and the transverse Mercator (types, functions and constants)
void register_geodesics(sol::state& lua);
// magnetostatics: line currents, segments, dipoles, the stress sandwich and wrench
void register_magnetostatics(sol::state& lua);
// electrodynamics in STA: the field bivector, four-velocity, Lorentz force, rotor EOM
void register_electrodynamics(sol::state& lua);
// Function and constant registration
void register_functions(sol::state& lua);
void register_constants(sol::state& lua);
// Lua-level forwarders (templates that cannot be sol::resolve-bound)
void register_forwarders(sol::state& lua);


////////////////////////////////////////////////////////////////////////////////
// 2d types
////////////////////////////////////////////////////////////////////////////////
void register_2d_types(sol::state& lua)
{
    using namespace hd::ga;
    using namespace hd::ga::ega;

    lua.new_usertype<scalar2d>(
        "scalar2d",
        sol::constructors<scalar2d(), scalar2d(value_t const&), scalar2d(value_t&&)>(),
        "copy", [](const scalar2d& s) { return scalar2d(s); },
        sol::meta_function::to_string,
        [](scalar2d const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<scalar2d(scalar2d)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<scalar2d(scalar2d, scalar2d)>(operator+),
                      sol::resolve<mvec2d(scalar2d, vec2d const&)>(operator+),
                      sol::resolve<mvec2d_e(scalar2d, pscalar2d)>(operator+),
                      sol::resolve<mvec2d_e(scalar2d, mvec2d_e const&)>(operator+),
                      sol::resolve<mvec2d(scalar2d, mvec2d const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<scalar2d(scalar2d, scalar2d)>(operator-),
                      sol::resolve<mvec2d(scalar2d, vec2d const&)>(operator-),
                      sol::resolve<mvec2d_e(scalar2d, pscalar2d)>(operator-),
                      sol::resolve<mvec2d_e(scalar2d, mvec2d_e const&)>(operator-),
                      sol::resolve<mvec2d(scalar2d, mvec2d const&)>(operator-)),
        sol::meta_function::power_of,
        sol::overload(sol::resolve<scalar2d(scalar2d, scalar2d)>(wdg),
                      sol::resolve<vec2d(scalar2d, vec2d const&)>(wdg),
                      sol::resolve<pscalar2d(scalar2d, pscalar2d)>(wdg),
                      sol::resolve<mvec2d_e(scalar2d, mvec2d_e const&)>(wdg),
                      sol::resolve<mvec2d(scalar2d, mvec2d const&)>(wdg)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<scalar2d(scalar2d, scalar2d)>(operator*),
                      sol::resolve<vec2d(scalar2d, vec2d const&)>(operator*),
                      sol::resolve<pscalar2d(scalar2d, pscalar2d)>(operator*)),
        sol::meta_function::division,
        sol::resolve<scalar2d(scalar2d, value_t)>(operator/),
        sol::meta_function::bitwise_left_shift,
        sol::overload(sol::resolve<vec2d(scalar2d, vec2d const&)>(operator<<),
                      sol::resolve<pscalar2d(scalar2d, pscalar2d)>(operator<<),
                      sol::resolve<mvec2d_e(scalar2d, mvec2d_e const&)>(operator<<),
                      sol::resolve<mvec2d(scalar2d, mvec2d const&)>(operator<<)),
        sol::meta_function::bitwise_right_shift,
        sol::overload(sol::resolve<scalar2d(scalar2d, pscalar2d)>(operator>>),
                      sol::resolve<scalar2d(scalar2d, vec2d const&)>(operator>>)));


    lua.new_usertype<vec2d>(
        "vec2d",
        sol::constructors<vec2d(), vec2d(value_t, value_t), vec2d(vec2d const&),
                          vec2d(vec2d&&)>(),
        "copy", [](const vec2d& v) { return vec2d(v); },
        // component access
        "x", &vec2d::x, "y", &vec2d::y, sol::meta_function::to_string,
        [](vec2d const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<vec2d(vec2d const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec2d(vec2d const&, scalar2d)>(operator+),
                      sol::resolve<vec2d(vec2d const&, vec2d const&)>(operator+),
                      sol::resolve<mvec2d(vec2d const&, pscalar2d)>(operator+),
                      sol::resolve<mvec2d(vec2d const&, mvec2d_e const&)>(operator+),
                      sol::resolve<mvec2d(vec2d const&, mvec2d const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec2d(vec2d const&, scalar2d)>(operator-),
                      sol::resolve<vec2d(vec2d const&, vec2d const&)>(operator-),
                      sol::resolve<mvec2d(vec2d const&, pscalar2d)>(operator-),
                      sol::resolve<mvec2d(vec2d const&, mvec2d_e const&)>(operator-),
                      sol::resolve<mvec2d(vec2d const&, mvec2d const&)>(operator-)),
        sol::meta_function::power_of,
        sol::overload(sol::resolve<vec2d(vec2d const&, scalar2d)>(wdg),
                      sol::resolve<pscalar2d(vec2d const&, vec2d const&)>(wdg),
                      sol::resolve<scalar2d(vec2d const&, pscalar2d)>(wdg),
                      sol::resolve<vec2d(vec2d const&, mvec2d_e const&)>(wdg),
                      sol::resolve<mvec2d(vec2d const&, mvec2d const&)>(wdg)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<vec2d(vec2d const&, value_t)>(operator*),
                      sol::resolve<vec2d(value_t, vec2d const&)>(operator*),
                      // operator* must be assigned to type with first complex arg
                      sol::resolve<vec2d(vec2d const&, mvec2d_e const&)>(operator*),
                      sol::resolve<mvec2d(vec2d const&, mvec2d const&)>(operator*),
                      sol::resolve<mvec2d_e(vec2d const&, vec2d const&)>(operator*),
                      sol::resolve<vec2d(vec2d const&, pscalar2d)>(operator*)),
        sol::meta_function::division,
        sol::resolve<vec2d(vec2d const&, value_t)>(operator/),
        sol::meta_function::bitwise_left_shift,
        sol::overload(sol::resolve<scalar2d(vec2d const&, vec2d const&)>(operator<<),
                      sol::resolve<vec2d(vec2d const&, pscalar2d)>(operator<<),
                      sol::resolve<scalar2d(vec2d const&, scalar2d)>(operator<<),
                      sol::resolve<mvec2d(vec2d const&, mvec2d const&)>(operator<<)),
        sol::meta_function::bitwise_right_shift,
        sol::overload(sol::resolve<vec2d(vec2d const&, scalar2d)>(operator>>),
                      sol::resolve<scalar2d(vec2d const&, vec2d const&)>(operator>>),
                      sol::resolve<scalar2d(vec2d const&, pscalar2d)>(operator>>)));


    lua.new_usertype<pscalar2d>(
        "pscalar2d",
        sol::constructors<pscalar2d(), pscalar2d(value_t const&), pscalar2d(value_t&&)>(),
        "copy", [](const pscalar2d& ps) { return pscalar2d(ps); },
        sol::meta_function::to_string,
        [](pscalar2d const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<pscalar2d(pscalar2d)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec2d_e(pscalar2d, scalar2d)>(operator+),
                      sol::resolve<mvec2d(pscalar2d, vec2d const&)>(operator+),
                      sol::resolve<pscalar2d(pscalar2d, pscalar2d)>(operator+),
                      sol::resolve<mvec2d_e(pscalar2d, mvec2d_e const&)>(operator+),
                      sol::resolve<mvec2d(pscalar2d, mvec2d const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec2d_e(pscalar2d, scalar2d)>(operator-),
                      sol::resolve<mvec2d(pscalar2d, vec2d const&)>(operator-),
                      sol::resolve<pscalar2d(pscalar2d, pscalar2d)>(operator-),
                      sol::resolve<mvec2d_e(pscalar2d, mvec2d_e const&)>(operator-),
                      sol::resolve<mvec2d(pscalar2d, mvec2d const&)>(operator-)),
        sol::meta_function::power_of,
        sol::overload(sol::resolve<pscalar2d(pscalar2d, scalar2d)>(wdg),
                      sol::resolve<scalar2d(pscalar2d, vec2d const&)>(wdg),
                      sol::resolve<scalar2d(pscalar2d, pscalar2d)>(wdg),
                      sol::resolve<pscalar2d(pscalar2d, mvec2d_e const&)>(wdg),
                      sol::resolve<pscalar2d(pscalar2d, mvec2d const&)>(wdg)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<pscalar2d(pscalar2d, value_t)>(operator*),
                      sol::resolve<pscalar2d(value_t, pscalar2d)>(operator*),
                      // operator* must be assigned to type with first complex arg
                      sol::resolve<mvec2d(pscalar2d, mvec2d const&)>(operator*),
                      sol::resolve<mvec2d_e(pscalar2d, mvec2d_e const&)>(operator*),
                      sol::resolve<vec2d(pscalar2d, vec2d const&)>(operator*),
                      sol::resolve<pscalar2d(pscalar2d, scalar2d)>(operator*),
                      sol::resolve<scalar2d(pscalar2d, pscalar2d)>(operator*)),
        sol::meta_function::division,
        sol::resolve<pscalar2d(pscalar2d, value_t)>(operator/),
        sol::meta_function::bitwise_left_shift,
        sol::overload(sol::resolve<scalar2d(pscalar2d, scalar2d)>(operator<<),
                      sol::resolve<scalar2d(pscalar2d, vec2d const&)>(operator<<)),
        sol::meta_function::bitwise_right_shift,
        sol::overload(sol::resolve<vec2d(pscalar2d, vec2d const&)>(operator>>),
                      sol::resolve<pscalar2d(pscalar2d, scalar2d)>(operator>>)));


    lua.new_usertype<mvec2d_e>(
        "mvec2d_e",
        sol::constructors<mvec2d_e(), mvec2d_e(value_t, value_t),
                          mvec2d_e(mvec2d_e const&), mvec2d_e(mvec2d_e&&),
                          mvec2d_e(scalar2d), mvec2d_e(pscalar2d),
                          mvec2d_e(scalar2d, pscalar2d)>(),
        "copy", [](const mvec2d_e& obj) { return mvec2d_e(obj); },
        // component access
        "c0", &mvec2d_e::c0, "c1", &mvec2d_e::c1, sol::meta_function::to_string,
        [](mvec2d_e const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<mvec2d_e(mvec2d_e const&)>(operator-), sol::meta_function::addition,

        sol::overload(sol::resolve<mvec2d_e(mvec2d_e const&, scalar2d)>(operator+),
                      sol::resolve<mvec2d(mvec2d_e const&, vec2d const&)>(operator+),
                      sol::resolve<mvec2d_e(mvec2d_e const&, pscalar2d)>(operator+),
                      sol::resolve<mvec2d_e(mvec2d_e const&, mvec2d_e const&)>(operator+),
                      sol::resolve<mvec2d(mvec2d_e const&, mvec2d const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec2d_e(mvec2d_e const&, scalar2d)>(operator-),
                      sol::resolve<mvec2d(mvec2d_e const&, vec2d const&)>(operator-),
                      sol::resolve<mvec2d_e(mvec2d_e const&, pscalar2d)>(operator-),
                      sol::resolve<mvec2d_e(mvec2d_e const&, mvec2d_e const&)>(operator-),
                      sol::resolve<mvec2d(mvec2d_e const&, mvec2d const&)>(operator-)),
        sol::meta_function::power_of,
        sol::overload(sol::resolve<mvec2d_e(mvec2d_e const&, scalar2d)>(wdg),
                      sol::resolve<vec2d(mvec2d_e const&, vec2d const&)>(wdg),
                      sol::resolve<pscalar2d(mvec2d_e const&, pscalar2d)>(wdg),
                      sol::resolve<mvec2d_e(mvec2d_e const&, mvec2d_e const&)>(wdg),
                      sol::resolve<mvec2d(mvec2d_e const&, mvec2d const&)>(wdg)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec2d_e(mvec2d_e const&, value_t)>(operator*),
                      sol::resolve<mvec2d_e(value_t, mvec2d_e const&)>(operator*),
                      // operator* must be assigned to type with first complex arg
                      sol::resolve<vec2d(mvec2d_e const&, vec2d const&)>(operator*),
                      sol::resolve<mvec2d_e(mvec2d_e const&, mvec2d_e const&)>(operator*),
                      sol::resolve<mvec2d_e(mvec2d_e const&, pscalar2d)>(operator*),
                      sol::resolve<mvec2d(mvec2d_e const&, mvec2d const&)>(operator*),
                      sol::resolve<vec2d(mvec2d_e const&, vec2d const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec2d_e(mvec2d_e const&, value_t)>(operator/),
        sol::meta_function::bitwise_right_shift,
        sol::resolve<mvec2d_e(mvec2d_e const&, scalar2d)>(operator>>));


    lua.new_usertype<mvec2d>(
        "mvec2d",
        sol::constructors<mvec2d(), mvec2d(value_t, value_t, value_t, value_t),
                          mvec2d(mvec2d const&), mvec2d(mvec2d&&), mvec2d(scalar2d),
                          mvec2d(vec2d const&), mvec2d(pscalar2d),
                          mvec2d(scalar2d, pscalar2d), mvec2d(mvec2d_e const&),
                          mvec2d(scalar2d, vec2d const&, pscalar2d)>(),
        "copy", [](const mvec2d& obj) { return mvec2d(obj); },
        // component access
        "c0", &mvec2d::c0, "c1", &mvec2d::c1, "c2", &mvec2d::c2, "c3", &mvec2d::c3,
        sol::meta_function::to_string,
        [](mvec2d const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<mvec2d(mvec2d const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec2d(mvec2d const&, scalar2d)>(operator+),
                      sol::resolve<mvec2d(mvec2d const&, vec2d const&)>(operator+),
                      sol::resolve<mvec2d(mvec2d const&, pscalar2d)>(operator+),
                      sol::resolve<mvec2d(mvec2d const&, mvec2d_e const&)>(operator+),
                      sol::resolve<mvec2d(mvec2d const&, mvec2d const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec2d(mvec2d const&, scalar2d)>(operator-),
                      sol::resolve<mvec2d(mvec2d const&, vec2d const&)>(operator-),
                      sol::resolve<mvec2d(mvec2d const&, pscalar2d)>(operator-),
                      sol::resolve<mvec2d(mvec2d const&, mvec2d_e const&)>(operator-),
                      sol::resolve<mvec2d(mvec2d const&, mvec2d const&)>(operator-)),
        sol::meta_function::power_of,
        sol::overload(sol::resolve<mvec2d(mvec2d const&, mvec2d const&)>(wdg),
                      sol::resolve<mvec2d(mvec2d const&, vec2d const&)>(wdg)),
        sol::meta_function::power_of,
        sol::overload(sol::resolve<mvec2d(mvec2d const&, scalar2d)>(wdg),
                      sol::resolve<mvec2d(mvec2d const&, vec2d const&)>(wdg),
                      sol::resolve<pscalar2d(mvec2d const&, pscalar2d)>(wdg),
                      sol::resolve<mvec2d(mvec2d const&, mvec2d_e const&)>(wdg),
                      sol::resolve<mvec2d(mvec2d const&, mvec2d const&)>(wdg)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec2d(mvec2d const&, value_t)>(operator*),
                      sol::resolve<mvec2d(value_t, mvec2d const&)>(operator*),
                      // operator* must be assigned to type with first complex arg
                      sol::resolve<mvec2d(mvec2d const&, vec2d const&)>(operator*),
                      sol::resolve<mvec2d(mvec2d const&, mvec2d const&)>(operator*),
                      sol::resolve<mvec2d(mvec2d const&, pscalar2d)>(operator*),
                      sol::resolve<mvec2d(mvec2d const&, mvec2d_e const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec2d(mvec2d const&, value_t)>(operator/),
        sol::meta_function::bitwise_left_shift,
        sol::resolve<mvec2d(mvec2d const&, mvec2d const&)>(operator<<),
        sol::meta_function::bitwise_right_shift,
        sol::overload(sol::resolve<mvec2d(mvec2d const&, scalar2d)>(operator>>),
                      sol::resolve<mvec2d(mvec2d const&, vec2d const&)>(operator>>),
                      sol::resolve<mvec2d(mvec2d const&, mvec2d const&)>(operator>>)));
}


////////////////////////////////////////////////////////////////////////////////
// 3d types
////////////////////////////////////////////////////////////////////////////////
void register_3d_types(sol::state& lua)
{
    using namespace hd::ga;
    using namespace hd::ga::ega;

    lua.new_usertype<scalar3d>(
        "scalar3d",
        sol::constructors<scalar3d(), scalar3d(value_t const&), scalar3d(value_t&&)>(),
        "copy", [](const scalar3d& obj) { return scalar3d(obj); },
        sol::meta_function::to_string,
        [](scalar3d const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<scalar3d(scalar3d)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<scalar3d(scalar3d, scalar3d)>(operator+),
                      sol::resolve<mvec3d(scalar3d, vec3d const&)>(operator+),
                      sol::resolve<mvec3d_e(scalar3d, bivec3d const&)>(operator+),
                      sol::resolve<mvec3d(scalar3d, pscalar3d)>(operator+),
                      sol::resolve<mvec3d_e(scalar3d, mvec3d_e const&)>(operator+),
                      sol::resolve<mvec3d(scalar3d, mvec3d_u const&)>(operator+),
                      sol::resolve<mvec3d(scalar3d, mvec3d const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<scalar3d(scalar3d, scalar3d)>(operator-),
                      sol::resolve<mvec3d(scalar3d, vec3d const&)>(operator-),
                      sol::resolve<mvec3d_e(scalar3d, bivec3d const&)>(operator-),
                      sol::resolve<mvec3d(scalar3d, pscalar3d)>(operator-),
                      sol::resolve<mvec3d_e(scalar3d, mvec3d_e const&)>(operator-),
                      sol::resolve<mvec3d(scalar3d, mvec3d_u const&)>(operator-),
                      sol::resolve<mvec3d(scalar3d, mvec3d const&)>(operator-)),
        sol::meta_function::power_of,
        sol::overload(sol::resolve<scalar3d(scalar3d, scalar3d)>(wdg),
                      sol::resolve<vec3d(scalar3d, vec3d const&)>(wdg),
                      sol::resolve<bivec3d(scalar3d, bivec3d const&)>(wdg),
                      sol::resolve<pscalar3d(scalar3d, pscalar3d)>(wdg),
                      sol::resolve<mvec3d(scalar3d, mvec3d const&)>(wdg)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<scalar3d(scalar3d, scalar3d)>(operator*),
                      sol::resolve<vec3d(scalar3d, vec3d const&)>(operator*),
                      sol::resolve<bivec3d(scalar3d, bivec3d const&)>(operator*),
                      sol::resolve<pscalar3d(scalar3d, pscalar3d)>(operator*)),
        sol::meta_function::division,
        sol::resolve<scalar3d(scalar3d, value_t)>(operator/),
        sol::meta_function::bitwise_left_shift,
        sol::overload(sol::resolve<scalar3d(scalar3d, scalar3d)>(operator<<),
                      sol::resolve<vec3d(scalar3d, vec3d const&)>(operator<<),
                      sol::resolve<bivec3d(scalar3d, bivec3d const&)>(operator<<),
                      sol::resolve<pscalar3d(scalar3d, pscalar3d)>(operator<<),
                      sol::resolve<mvec3d_e(scalar3d, mvec3d_e const&)>(operator<<),
                      sol::resolve<mvec3d_u(scalar3d, mvec3d_u const&)>(operator<<),
                      sol::resolve<mvec3d(scalar3d, mvec3d const&)>(operator<<)),
        sol::meta_function::bitwise_right_shift,
        sol::overload(sol::resolve<scalar3d(scalar3d, pscalar3d)>(operator>>),
                      sol::resolve<scalar3d(scalar3d, bivec3d const&)>(operator>>),
                      sol::resolve<scalar3d(scalar3d, vec3d const&)>(operator>>)));


    lua.new_usertype<vec3d>(
        "vec3d",
        sol::constructors<vec3d(), vec3d(value_t, value_t, value_t), vec3d(vec3d const&),
                          vec3d(vec3d&&)>(),
        "copy", [](const vec3d& obj) { return vec3d(obj); },
        // component access
        "x", &vec3d::x, "y", &vec3d::y, "z", &vec3d::z, sol::meta_function::to_string,
        [](vec3d const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<vec3d(vec3d const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec3d(vec3d const&, scalar3d)>(operator+),
                      sol::resolve<vec3d(vec3d const&, vec3d const&)>(operator+),
                      sol::resolve<mvec3d(vec3d const&, bivec3d const&)>(operator+),
                      sol::resolve<mvec3d_u(vec3d const&, pscalar3d)>(operator+),
                      sol::resolve<mvec3d(vec3d const&, mvec3d_e const&)>(operator+),
                      sol::resolve<mvec3d_u(vec3d const&, mvec3d_u const&)>(operator+),
                      sol::resolve<mvec3d(vec3d const&, mvec3d const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec3d(vec3d const&, scalar3d)>(operator-),
                      sol::resolve<vec3d(vec3d const&, vec3d const&)>(operator-),
                      sol::resolve<mvec3d(vec3d const&, bivec3d const&)>(operator-),
                      sol::resolve<mvec3d_u(vec3d const&, pscalar3d)>(operator-),
                      sol::resolve<mvec3d(vec3d const&, mvec3d_e const&)>(operator-),
                      sol::resolve<mvec3d_u(vec3d const&, mvec3d_u const&)>(operator-),
                      sol::resolve<mvec3d(vec3d const&, mvec3d const&)>(operator-)),
        sol::meta_function::power_of,
        sol::overload(sol::resolve<vec3d(vec3d const&, scalar3d)>(wdg),
                      sol::resolve<bivec3d(vec3d const&, vec3d const&)>(wdg),
                      sol::resolve<pscalar3d(vec3d const&, bivec3d const&)>(wdg),
                      sol::resolve<scalar3d(vec3d const&, pscalar3d)>(wdg),
                      sol::resolve<mvec3d(vec3d const&, mvec3d const&)>(wdg)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<vec3d(vec3d const&, value_t)>(operator*),
                      sol::resolve<vec3d(value_t, vec3d const&)>(operator*),
                      sol::resolve<mvec3d_e(vec3d const&, vec3d const&)>(operator*),
                      sol::resolve<mvec3d_u(vec3d const&, bivec3d const&)>(operator*),
                      sol::resolve<bivec3d(vec3d const&, pscalar3d)>(operator*),
                      sol::resolve<mvec3d(vec3d const&, mvec3d const&)>(operator*),
                      sol::resolve<mvec3d_u(vec3d const&, mvec3d_e const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<vec3d(vec3d const&, value_t)>(operator/),
        sol::meta_function::bitwise_left_shift,
        sol::overload(sol::resolve<scalar3d(vec3d const&, vec3d const&)>(operator<<),
                      sol::resolve<vec3d(vec3d const&, bivec3d const&)>(operator<<),
                      sol::resolve<bivec3d(vec3d const&, pscalar3d)>(operator<<),
                      sol::resolve<scalar3d(vec3d const&, scalar3d)>(operator<<),
                      sol::resolve<mvec3d(vec3d const&, mvec3d const&)>(operator<<)),
        sol::meta_function::bitwise_right_shift,
        sol::overload(sol::resolve<vec3d(vec3d const&, scalar3d)>(operator>>),
                      sol::resolve<scalar3d(vec3d const&, vec3d const&)>(operator>>),
                      sol::resolve<scalar3d(vec3d const&, pscalar3d)>(operator>>),
                      sol::resolve<scalar3d(vec3d const&, bivec3d const&)>(operator>>)));


    lua.new_usertype<bivec3d>(
        "bivec3d",
        sol::constructors<bivec3d(), bivec3d(value_t, value_t, value_t),
                          bivec3d(bivec3d const&), bivec3d(bivec3d&&)>(),
        "copy", [](const bivec3d& obj) { return bivec3d(obj); },
        // component access
        "x", &bivec3d::x, "y", &bivec3d::y, "z", &bivec3d::z,
        sol::meta_function::to_string,
        [](bivec3d const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<bivec3d(bivec3d const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec3d_e(bivec3d const&, scalar3d)>(operator+),
                      sol::resolve<mvec3d(bivec3d const&, vec3d const&)>(operator+),
                      sol::resolve<bivec3d(bivec3d const&, bivec3d const&)>(operator+),
                      sol::resolve<mvec3d(bivec3d const&, pscalar3d)>(operator+),
                      sol::resolve<mvec3d_e(bivec3d const&, mvec3d_e const&)>(operator+),
                      sol::resolve<mvec3d(bivec3d const&, mvec3d_u const&)>(operator+),
                      sol::resolve<mvec3d(bivec3d const&, mvec3d const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec3d_e(bivec3d const&, scalar3d)>(operator-),
                      sol::resolve<mvec3d(bivec3d const&, vec3d const&)>(operator-),
                      sol::resolve<bivec3d(bivec3d const&, bivec3d const&)>(operator-),
                      sol::resolve<mvec3d(bivec3d const&, pscalar3d)>(operator-),
                      sol::resolve<mvec3d_e(bivec3d const&, mvec3d_e const&)>(operator-),
                      sol::resolve<mvec3d(bivec3d const&, mvec3d_u const&)>(operator-),
                      sol::resolve<mvec3d(bivec3d const&, mvec3d const&)>(operator-)),
        sol::meta_function::power_of,
        sol::overload(sol::resolve<bivec3d(bivec3d const&, scalar3d)>(wdg),
                      sol::resolve<pscalar3d(bivec3d const&, vec3d const&)>(wdg),
                      sol::resolve<scalar3d(bivec3d const&, bivec3d const&)>(wdg),
                      sol::resolve<scalar3d(bivec3d const&, pscalar3d)>(wdg),
                      sol::resolve<mvec3d(bivec3d const&, mvec3d const&)>(wdg)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<bivec3d(bivec3d const&, value_t)>(operator*),
                      sol::resolve<bivec3d(value_t, bivec3d const&)>(operator*),
                      sol::resolve<mvec3d_u(bivec3d const&, vec3d const&)>(operator*),
                      sol::resolve<mvec3d_e(bivec3d const&, bivec3d const&)>(operator*),
                      sol::resolve<vec3d(bivec3d const&, pscalar3d)>(operator*),
                      sol::resolve<mvec3d_e(bivec3d const&, mvec3d_e const&)>(operator*),
                      sol::resolve<mvec3d(bivec3d const&, mvec3d const&)>(operator*),
                      sol::resolve<mvec3d_u(bivec3d const&, mvec3d_u const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<bivec3d(bivec3d const&, value_t)>(operator/),
        sol::meta_function::bitwise_left_shift,
        sol::overload(sol::resolve<scalar3d(bivec3d const&, bivec3d const&)>(operator<<),
                      sol::resolve<vec3d(bivec3d const&, pscalar3d)>(operator<<),
                      sol::resolve<scalar3d(bivec3d const&, scalar3d)>(operator<<),
                      sol::resolve<scalar3d(bivec3d const&, vec3d const&)>(operator<<),
                      sol::resolve<mvec3d(bivec3d const&, mvec3d const&)>(operator<<)),
        sol::meta_function::bitwise_right_shift,
        sol::overload(sol::resolve<bivec3d(bivec3d const&, scalar3d)>(operator>>),
                      sol::resolve<scalar3d(bivec3d const&, bivec3d const&)>(operator>>),
                      sol::resolve<vec3d(bivec3d const&, vec3d const&)>(operator>>),
                      sol::resolve<scalar3d(bivec3d const&, pscalar3d)>(operator>>)));

    lua.new_usertype<pscalar3d>(
        "pscalar3d",
        sol::constructors<pscalar3d(), pscalar3d(value_t const&), pscalar3d(value_t&&)>(),
        "copy", [](const pscalar3d& obj) { return pscalar3d(obj); },
        sol::meta_function::to_string,
        [](pscalar3d const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<pscalar3d(pscalar3d)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec3d(pscalar3d, scalar3d)>(operator+),
                      sol::resolve<mvec3d_u(pscalar3d, vec3d const&)>(operator+),
                      sol::resolve<mvec3d(pscalar3d, bivec3d const&)>(operator+),
                      sol::resolve<pscalar3d(pscalar3d, pscalar3d)>(operator+),
                      sol::resolve<mvec3d(pscalar3d, mvec3d_e const&)>(operator+),
                      sol::resolve<mvec3d_u(pscalar3d, mvec3d_u const&)>(operator+),
                      sol::resolve<mvec3d(pscalar3d, mvec3d const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec3d(pscalar3d, scalar3d)>(operator-),
                      sol::resolve<mvec3d_u(pscalar3d, vec3d const&)>(operator-),
                      sol::resolve<mvec3d(pscalar3d, bivec3d const&)>(operator-),
                      sol::resolve<pscalar3d(pscalar3d, pscalar3d)>(operator-),
                      sol::resolve<mvec3d(pscalar3d, mvec3d_e const&)>(operator-),
                      sol::resolve<mvec3d_u(pscalar3d, mvec3d_u const&)>(operator-),
                      sol::resolve<mvec3d(pscalar3d, mvec3d const&)>(operator-)),
        sol::meta_function::power_of,
        sol::overload(sol::resolve<pscalar3d(pscalar3d, scalar3d)>(wdg),
                      sol::resolve<scalar3d(pscalar3d, vec3d const&)>(wdg),
                      sol::resolve<scalar3d(pscalar3d, bivec3d const&)>(wdg),
                      sol::resolve<scalar3d(pscalar3d, pscalar3d)>(wdg)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<pscalar3d(pscalar3d, value_t)>(operator*),
                      sol::resolve<pscalar3d(value_t, pscalar3d)>(operator*),
                      // operator* must be assigned to type with first complex arg
                      sol::resolve<bivec3d(pscalar3d, vec3d const&)>(operator*),
                      sol::resolve<vec3d(pscalar3d, bivec3d const&)>(operator*),
                      sol::resolve<mvec3d_e(pscalar3d, mvec3d_u const&)>(operator*),
                      sol::resolve<mvec3d_u(pscalar3d, mvec3d_e const&)>(operator*),
                      sol::resolve<mvec3d(pscalar3d, mvec3d const&)>(operator*),
                      sol::resolve<scalar3d(pscalar3d, pscalar3d)>(operator*),
                      sol::resolve<pscalar3d(pscalar3d, scalar3d)>(operator*)),
        sol::meta_function::division,
        sol::resolve<pscalar3d(pscalar3d, value_t)>(operator/),
        sol::meta_function::bitwise_left_shift,
        sol::overload(sol::resolve<scalar3d(pscalar3d, scalar3d)>(operator<<),
                      sol::resolve<scalar3d(pscalar3d, vec3d const&)>(operator<<),
                      sol::resolve<scalar3d(pscalar3d, bivec3d const&)>(operator<<)),
        sol::meta_function::bitwise_right_shift,
        sol::overload(sol::resolve<pscalar3d(pscalar3d, scalar3d)>(operator>>),
                      sol::resolve<bivec3d(pscalar3d, vec3d const&)>(operator>>),
                      sol::resolve<vec3d(pscalar3d, bivec3d const&)>(operator>>)));


    lua.new_usertype<mvec3d_e>(
        "mvec3d_e",
        sol::constructors<mvec3d_e(), mvec3d_e(value_t, value_t, value_t, value_t),
                          mvec3d_e(mvec3d_e const&), mvec3d_e(mvec3d_e&&),
                          mvec3d_e(scalar3d), mvec3d_e(bivec3d const&),
                          mvec3d_e(scalar3d, bivec3d const&)>(),
        "copy", [](const mvec3d_e& obj) { return mvec3d_e(obj); },
        // component access
        "c0", &mvec3d_e::c0, "c1", &mvec3d_e::c1, "c2", &mvec3d_e::c2, "c3",
        &mvec3d_e::c3, sol::meta_function::to_string,
        [](mvec3d_e const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<mvec3d_e(mvec3d_e const&)>(operator-), sol::meta_function::addition,

        sol::overload(sol::resolve<mvec3d_e(mvec3d_e const&, scalar3d)>(operator+),
                      sol::resolve<mvec3d(mvec3d_e const&, vec3d const&)>(operator+),
                      sol::resolve<mvec3d_e(mvec3d_e const&, bivec3d const&)>(operator+),
                      sol::resolve<mvec3d(mvec3d_e const&, pscalar3d)>(operator+),
                      sol::resolve<mvec3d_e(mvec3d_e const&, mvec3d_e const&)>(operator+),
                      sol::resolve<mvec3d(mvec3d_e const&, mvec3d_u const&)>(operator+),
                      sol::resolve<mvec3d(mvec3d_e const&, mvec3d const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec3d_e(mvec3d_e const&, scalar3d)>(operator-),
                      sol::resolve<mvec3d(mvec3d_e const&, vec3d const&)>(operator-),
                      sol::resolve<mvec3d_e(mvec3d_e const&, bivec3d const&)>(operator-),
                      sol::resolve<mvec3d(mvec3d_e const&, pscalar3d)>(operator-),
                      sol::resolve<mvec3d_e(mvec3d_e const&, mvec3d_e const&)>(operator-),
                      sol::resolve<mvec3d(mvec3d_e const&, mvec3d_u const&)>(operator-),
                      sol::resolve<mvec3d(mvec3d_e const&, mvec3d const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(
            sol::resolve<mvec3d_e(mvec3d_e const&, value_t)>(operator*),
            sol::resolve<mvec3d_e(value_t, mvec3d_e const&)>(operator*),
            sol::resolve<mvec3d_u(mvec3d_e const&, pscalar3d)>(operator*),
            sol::resolve<mvec3d_u(mvec3d_e const&, vec3d const&)>(operator*),
            sol::resolve<mvec3d_e(mvec3d_e const&, bivec3d const&)>(operator*),
            sol::resolve<mvec3d_e(mvec3d_e const&, mvec3d_e const&)>(operator*),
            sol::resolve<mvec3d(mvec3d_e const&, mvec3d const&)>(operator*),
            sol::resolve<mvec3d_u(mvec3d_e const&, mvec3d_u const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec3d_e(mvec3d_e const&, value_t)>(operator/),
        sol::meta_function::bitwise_right_shift,
        sol::resolve<mvec3d_e(mvec3d_e const&, scalar3d)>(operator>>));


    lua.new_usertype<mvec3d_u>(
        "mvec3d_u",
        sol::constructors<mvec3d_u(), mvec3d_u(value_t, value_t, value_t, value_t),
                          mvec3d_u(mvec3d_u const&), mvec3d_u(mvec3d_u&&),
                          mvec3d_u(vec3d const&), mvec3d_u(pscalar3d),
                          mvec3d_u(vec3d const&, pscalar3d)>(),
        "copy", [](const mvec3d_u& obj) { return mvec3d_u(obj); },
#// component access
        "c0", &mvec3d_u::c0, "c1", &mvec3d_u::c1, "c2", &mvec3d_u::c2, "c3",
        &mvec3d_u::c3, sol::meta_function::to_string,
        [](mvec3d_u const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<mvec3d_u(mvec3d_u const&)>(operator-), sol::meta_function::addition,

        sol::overload(sol::resolve<mvec3d(mvec3d_u const&, scalar3d)>(operator+),
                      sol::resolve<mvec3d_u(mvec3d_u const&, vec3d const&)>(operator+),
                      sol::resolve<mvec3d(mvec3d_u const&, bivec3d const&)>(operator+),
                      sol::resolve<mvec3d_u(mvec3d_u const&, pscalar3d)>(operator+),
                      sol::resolve<mvec3d(mvec3d_u const&, mvec3d_e const&)>(operator+),
                      sol::resolve<mvec3d_u(mvec3d_u const&, mvec3d_u const&)>(operator+),
                      sol::resolve<mvec3d(mvec3d_u const&, mvec3d const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec3d(mvec3d_u const&, scalar3d)>(operator-),
                      sol::resolve<mvec3d_u(mvec3d_u const&, vec3d const&)>(operator-),
                      sol::resolve<mvec3d(mvec3d_u const&, bivec3d const&)>(operator-),
                      sol::resolve<mvec3d_u(mvec3d_u const&, pscalar3d)>(operator-),
                      sol::resolve<mvec3d(mvec3d_u const&, mvec3d_e const&)>(operator-),
                      sol::resolve<mvec3d_u(mvec3d_u const&, mvec3d_u const&)>(operator-),
                      sol::resolve<mvec3d(mvec3d_u const&, mvec3d const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec3d_u(mvec3d_u const&, value_t)>(operator*),
                      sol::resolve<mvec3d_u(value_t, mvec3d_u const&)>(operator*),
                      sol::resolve<mvec3d_e(mvec3d_u const&, pscalar3d)>(operator*),
                      sol::resolve<mvec3d_e(mvec3d_u const&, mvec3d_u const&)>(operator*),
                      sol::resolve<mvec3d_u(mvec3d_u const&, mvec3d_e const&)>(operator*),
                      sol::resolve<mvec3d_u(mvec3d_u const&, bivec3d const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec3d_u(mvec3d_u const&, value_t)>(operator/),
        sol::meta_function::bitwise_right_shift,
        sol::resolve<mvec3d_u(mvec3d_u const&, scalar3d)>(operator>>));


    lua.new_usertype<mvec3d>(
        "mvec3d",
        sol::constructors<mvec3d(),
                          mvec3d(value_t, value_t, value_t, value_t, value_t, value_t,
                                 value_t, value_t),
                          mvec3d(mvec3d const&), mvec3d(mvec3d&&), mvec3d(scalar3d),
                          mvec3d(vec3d const&), mvec3d(bivec3d const&), mvec3d(pscalar3d),
                          mvec3d(scalar3d, bivec3d const&), mvec3d(mvec3d_e const&),
                          mvec3d(vec3d const&, pscalar3d), mvec3d(mvec3d_u const&),
                          mvec3d(scalar3d, vec3d const&, bivec3d const&, pscalar3d)>(),
        "copy", [](const mvec3d& obj) { return mvec3d(obj); },
        // component access
        "c0", &mvec3d::c0, "c1", &mvec3d::c1, "c2", &mvec3d::c2, "c3", &mvec3d::c3, "c4",
        &mvec3d::c4, "c5", &mvec3d::c5, "c6", &mvec3d::c6, "c7", &mvec3d::c7,
        sol::meta_function::to_string,
        [](mvec3d const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<mvec3d(mvec3d const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec3d(mvec3d const&, scalar3d)>(operator+),
                      sol::resolve<mvec3d(mvec3d const&, vec3d const&)>(operator+),
                      sol::resolve<mvec3d(mvec3d const&, bivec3d const&)>(operator+),
                      sol::resolve<mvec3d(mvec3d const&, pscalar3d)>(operator+),
                      sol::resolve<mvec3d(mvec3d const&, mvec3d_e const&)>(operator+),
                      sol::resolve<mvec3d(mvec3d const&, mvec3d_u const&)>(operator+),
                      sol::resolve<mvec3d(mvec3d const&, mvec3d const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec3d(mvec3d const&, scalar3d)>(operator-),
                      sol::resolve<mvec3d(mvec3d const&, vec3d const&)>(operator-),
                      sol::resolve<mvec3d(mvec3d const&, bivec3d const&)>(operator-),
                      sol::resolve<mvec3d(mvec3d const&, pscalar3d)>(operator-),
                      sol::resolve<mvec3d(mvec3d const&, mvec3d_e const&)>(operator-),
                      sol::resolve<mvec3d(mvec3d const&, mvec3d_u const&)>(operator-),
                      sol::resolve<mvec3d(mvec3d const&, mvec3d const&)>(operator-)),
        sol::meta_function::power_of,
        sol::overload(sol::resolve<mvec3d(mvec3d const&, vec3d const&)>(wdg),
                      sol::resolve<mvec3d(mvec3d const&, bivec3d const&)>(wdg),
                      sol::resolve<mvec3d(mvec3d const&, mvec3d const&)>(wdg)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec3d(mvec3d const&, value_t)>(operator*),
                      sol::resolve<mvec3d(value_t, mvec3d const&)>(operator*),
                      sol::resolve<mvec3d(mvec3d const&, mvec3d const&)>(operator*),
                      sol::resolve<mvec3d(mvec3d const&, mvec3d_e const&)>(operator*),
                      sol::resolve<mvec3d(mvec3d const&, mvec3d_u const&)>(operator*),
                      sol::resolve<mvec3d(mvec3d const&, vec3d const&)>(operator*),
                      sol::resolve<mvec3d(mvec3d const&, bivec3d const&)>(operator*),
                      sol::resolve<mvec3d(mvec3d const&, pscalar3d)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec3d(mvec3d const&, value_t)>(operator/),
        sol::meta_function::bitwise_left_shift,
        sol::resolve<mvec3d(mvec3d const&, mvec3d const&)>(operator<<),
        sol::meta_function::bitwise_right_shift,
        sol::overload(sol::resolve<mvec3d(mvec3d const&, scalar3d)>(operator>>),
                      sol::resolve<mvec3d(mvec3d const&, vec3d const&)>(operator>>),
                      sol::resolve<mvec3d(mvec3d const&, bivec3d const&)>(operator>>),
                      sol::resolve<mvec3d(mvec3d const&, mvec3d const&)>(operator>>)));
}


////////////////////////////////////////////////////////////////////////////////
// 2dp PGA types
////////////////////////////////////////////////////////////////////////////////
void register_2dp_types(sol::state& lua)
{
    using namespace hd::ga;
    using namespace hd::ga::pga;

    // Basic scalar type
    lua.new_usertype<scalar2dp>(
        "scalar2dp",
        sol::constructors<scalar2dp(), scalar2dp(value_t const&), scalar2dp(value_t&&)>(),
        "copy", [](const scalar2dp& obj) { return scalar2dp(obj); },
        sol::meta_function::to_string,
        [](scalar2dp const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<scalar2dp(scalar2dp)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<scalar2dp(scalar2dp, scalar2dp)>(operator+),
                      sol::resolve<mvec2dp(scalar2dp, vec2dp const&)>(operator+),
                      sol::resolve<mvec2dp_e(scalar2dp, bivec2dp const&)>(operator+),
                      sol::resolve<dualnum2dp(scalar2dp, pscalar2dp)>(operator+),
                      sol::resolve<dualnum2dp(scalar2dp, dualnum2dp const&)>(operator+),
                      sol::resolve<mvec2dp_e(scalar2dp, mvec2dp_e const&)>(operator+),
                      sol::resolve<mvec2dp(scalar2dp, mvec2dp_u const&)>(operator+),
                      sol::resolve<mvec2dp(scalar2dp, mvec2dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<scalar2dp(scalar2dp, scalar2dp)>(operator-),
                      sol::resolve<mvec2dp(scalar2dp, vec2dp const&)>(operator-),
                      sol::resolve<mvec2dp_e(scalar2dp, bivec2dp const&)>(operator-),
                      sol::resolve<dualnum2dp(scalar2dp, pscalar2dp)>(operator-),
                      sol::resolve<dualnum2dp(scalar2dp, dualnum2dp const&)>(operator-),
                      sol::resolve<mvec2dp_e(scalar2dp, mvec2dp_e const&)>(operator-),
                      sol::resolve<mvec2dp(scalar2dp, mvec2dp_u const&)>(operator-),
                      sol::resolve<mvec2dp(scalar2dp, mvec2dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<scalar2dp(scalar2dp, scalar2dp)>(operator*),
                      sol::resolve<scalar2dp(scalar2dp, value_t)>(operator*),
                      sol::resolve<scalar2dp(value_t, scalar2dp)>(operator*)),
        sol::meta_function::division,
        sol::resolve<scalar2dp(scalar2dp, value_t)>(operator/));

    // Vector type with x,y,z components
    lua.new_usertype<vec2dp>(
        "vec2dp",
        sol::constructors<vec2dp(), vec2dp(value_t, value_t, value_t),
                          vec2dp(vec2dp const&), vec2dp(vec2dp&&)>(),
        "copy", [](const vec2dp& obj) { return vec2dp(obj); },
        // component access
        "x", &vec2dp::x, "y", &vec2dp::y, "z", &vec2dp::z, sol::meta_function::to_string,
        [](vec2dp const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<vec2dp(vec2dp const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec2dp(vec2dp const&, scalar2dp)>(operator+),
                      sol::resolve<vec2dp(vec2dp const&, vec2dp const&)>(operator+),
                      sol::resolve<mvec2dp(vec2dp const&, bivec2dp const&)>(operator+),
                      sol::resolve<mvec2dp_u(vec2dp const&, pscalar2dp)>(operator+),
                      sol::resolve<mvec2dp(vec2dp const&, dualnum2dp const&)>(operator+),
                      sol::resolve<mvec2dp(vec2dp const&, mvec2dp_e const&)>(operator+),
                      sol::resolve<mvec2dp_u(vec2dp const&, mvec2dp_u const&)>(operator+),
                      sol::resolve<mvec2dp(vec2dp const&, mvec2dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec2dp(vec2dp const&, scalar2dp)>(operator-),
                      sol::resolve<vec2dp(vec2dp const&, vec2dp const&)>(operator-),
                      sol::resolve<mvec2dp(vec2dp const&, bivec2dp const&)>(operator-),
                      sol::resolve<mvec2dp_u(vec2dp const&, pscalar2dp)>(operator-),
                      sol::resolve<mvec2dp(vec2dp const&, dualnum2dp const&)>(operator-),
                      sol::resolve<mvec2dp(vec2dp const&, mvec2dp_e const&)>(operator-),
                      sol::resolve<mvec2dp_u(vec2dp const&, mvec2dp_u const&)>(operator-),
                      sol::resolve<mvec2dp(vec2dp const&, mvec2dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<vec2dp(vec2dp const&, value_t)>(operator*),
                      sol::resolve<vec2dp(value_t, vec2dp const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<vec2dp(vec2dp const&, value_t)>(operator/),
        sol::meta_function::power_of,
        sol::resolve<bivec2dp(vec2dp const&, vec2dp const&)>(wdg));

    // Bivector type with x,y,z components
    lua.new_usertype<bivec2dp>(
        "bivec2dp",
        sol::constructors<bivec2dp(), bivec2dp(value_t, value_t, value_t),
                          bivec2dp(bivec2dp const&), bivec2dp(bivec2dp&&)>(),
        "copy", [](const bivec2dp& obj) { return bivec2dp(obj); },
        // component access
        "x", &bivec2dp::x, "y", &bivec2dp::y, "z", &bivec2dp::z,
        sol::meta_function::to_string,
        [](bivec2dp const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<bivec2dp(bivec2dp const&)>(operator-), sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec2dp_e(bivec2dp const&, scalar2dp)>(operator+),
            sol::resolve<mvec2dp(bivec2dp const&, vec2dp const&)>(operator+),
            sol::resolve<bivec2dp(bivec2dp const&, bivec2dp const&)>(operator+),
            sol::resolve<mvec2dp(bivec2dp const&, pscalar2dp)>(operator+),
            sol::resolve<mvec2dp(bivec2dp const&, dualnum2dp const&)>(operator+),
            sol::resolve<mvec2dp_e(bivec2dp const&, mvec2dp_e const&)>(operator+),
            sol::resolve<mvec2dp(bivec2dp const&, mvec2dp_u const&)>(operator+),
            sol::resolve<mvec2dp(bivec2dp const&, mvec2dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec2dp_e(bivec2dp const&, scalar2dp)>(operator-),
            sol::resolve<mvec2dp(bivec2dp const&, vec2dp const&)>(operator-),
            sol::resolve<bivec2dp(bivec2dp const&, bivec2dp const&)>(operator-),
            sol::resolve<mvec2dp(bivec2dp const&, pscalar2dp)>(operator-),
            sol::resolve<mvec2dp(bivec2dp const&, dualnum2dp const&)>(operator-),
            sol::resolve<mvec2dp_e(bivec2dp const&, mvec2dp_e const&)>(operator-),
            sol::resolve<mvec2dp(bivec2dp const&, mvec2dp_u const&)>(operator-),
            sol::resolve<mvec2dp(bivec2dp const&, mvec2dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<bivec2dp(bivec2dp const&, value_t)>(operator*),
                      sol::resolve<bivec2dp(value_t, bivec2dp const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<bivec2dp(bivec2dp const&, value_t)>(operator/));

    // Pseudoscalar type
    lua.new_usertype<pscalar2dp>(
        "pscalar2dp",
        sol::constructors<pscalar2dp(), pscalar2dp(value_t const&),
                          pscalar2dp(value_t&&)>(),
        "copy", [](const pscalar2dp& obj) { return pscalar2dp(obj); },
        sol::meta_function::to_string,
        [](pscalar2dp const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<pscalar2dp(pscalar2dp)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<dualnum2dp(pscalar2dp, scalar2dp)>(operator+),
                      sol::resolve<mvec2dp_u(pscalar2dp, vec2dp const&)>(operator+),
                      sol::resolve<mvec2dp(pscalar2dp, bivec2dp const&)>(operator+),
                      sol::resolve<pscalar2dp(pscalar2dp, pscalar2dp)>(operator+),
                      sol::resolve<dualnum2dp(pscalar2dp, dualnum2dp const&)>(operator+),
                      sol::resolve<mvec2dp(pscalar2dp, mvec2dp_e const&)>(operator+),
                      sol::resolve<mvec2dp_u(pscalar2dp, mvec2dp_u const&)>(operator+),
                      sol::resolve<mvec2dp(pscalar2dp, mvec2dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<dualnum2dp(pscalar2dp, scalar2dp)>(operator-),
                      sol::resolve<mvec2dp_u(pscalar2dp, vec2dp const&)>(operator-),
                      sol::resolve<mvec2dp(pscalar2dp, bivec2dp const&)>(operator-),
                      sol::resolve<pscalar2dp(pscalar2dp, pscalar2dp)>(operator-),
                      sol::resolve<dualnum2dp(pscalar2dp, dualnum2dp const&)>(operator-),
                      sol::resolve<mvec2dp(pscalar2dp, mvec2dp_e const&)>(operator-),
                      sol::resolve<mvec2dp_u(pscalar2dp, mvec2dp_u const&)>(operator-),
                      sol::resolve<mvec2dp(pscalar2dp, mvec2dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<pscalar2dp(pscalar2dp, value_t)>(operator*),
                      sol::resolve<pscalar2dp(value_t, pscalar2dp)>(operator*)),
        sol::meta_function::division,
        sol::resolve<pscalar2dp(pscalar2dp, value_t)>(operator/));

    // Dual numbers (for PGA-specific calculations)
    lua.new_usertype<dualnum2dp>(
        "dualnum2dp",
        sol::constructors<dualnum2dp(), dualnum2dp(value_t, value_t),
                          dualnum2dp(scalar2dp), dualnum2dp(pscalar2dp),
                          dualnum2dp(scalar2dp, pscalar2dp),
                          dualnum2dp(dualnum2dp const&), dualnum2dp(dualnum2dp&&)>(),
        "copy", [](const dualnum2dp& obj) { return dualnum2dp(obj); },
        // component access
        "c0", &dualnum2dp::c0, "c1", &dualnum2dp::c1, sol::meta_function::to_string,
        [](dualnum2dp const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<dualnum2dp(dualnum2dp const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<dualnum2dp(dualnum2dp const&, scalar2dp)>(operator+),
            sol::resolve<mvec2dp(dualnum2dp const&, vec2dp const&)>(operator+),
            sol::resolve<mvec2dp(dualnum2dp const&, bivec2dp const&)>(operator+),
            sol::resolve<dualnum2dp(dualnum2dp const&, pscalar2dp)>(operator+),
            sol::resolve<dualnum2dp(dualnum2dp const&, dualnum2dp const&)>(operator+),
            sol::resolve<mvec2dp(dualnum2dp const&, mvec2dp_e const&)>(operator+),
            sol::resolve<mvec2dp(dualnum2dp const&, mvec2dp_u const&)>(operator+),
            sol::resolve<mvec2dp(dualnum2dp const&, mvec2dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<dualnum2dp(dualnum2dp const&, scalar2dp)>(operator-),
            sol::resolve<mvec2dp(dualnum2dp const&, vec2dp const&)>(operator-),
            sol::resolve<mvec2dp(dualnum2dp const&, bivec2dp const&)>(operator-),
            sol::resolve<dualnum2dp(dualnum2dp const&, pscalar2dp)>(operator-),
            sol::resolve<dualnum2dp(dualnum2dp const&, dualnum2dp const&)>(operator-),
            sol::resolve<mvec2dp(dualnum2dp const&, mvec2dp_e const&)>(operator-),
            sol::resolve<mvec2dp(dualnum2dp const&, mvec2dp_u const&)>(operator-),
            sol::resolve<mvec2dp(dualnum2dp const&, mvec2dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<dualnum2dp(dualnum2dp const&, value_t)>(operator*),
                      sol::resolve<dualnum2dp(value_t, dualnum2dp const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<dualnum2dp(dualnum2dp const&, value_t)>(operator/));

    // PGA 2DP multivector types
    lua.new_usertype<mvec2dp_e>(
        "mvec2dp_e",
        sol::constructors<mvec2dp_e(), mvec2dp_e(value_t, value_t, value_t, value_t),
                          mvec2dp_e(mvec2dp_e const&), mvec2dp_e(mvec2dp_e&&),
                          mvec2dp_e(scalar2dp), mvec2dp_e(bivec2dp const&),
                          mvec2dp_e(scalar2dp, bivec2dp const&)>(),
        "copy", [](const mvec2dp_e& obj) { return mvec2dp_e(obj); },
        // component access
        "c0", &mvec2dp_e::c0, "c1", &mvec2dp_e::c1, "c2", &mvec2dp_e::c2, "c3",
        &mvec2dp_e::c3, sol::meta_function::to_string,
        [](mvec2dp_e const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<mvec2dp_e(mvec2dp_e const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec2dp_e(mvec2dp_e const&, scalar2dp)>(operator+),
            sol::resolve<mvec2dp(mvec2dp_e const&, vec2dp const&)>(operator+),
            sol::resolve<mvec2dp_e(mvec2dp_e const&, bivec2dp const&)>(operator+),
            sol::resolve<mvec2dp(mvec2dp_e const&, pscalar2dp)>(operator+),
            sol::resolve<mvec2dp(mvec2dp_e const&, dualnum2dp const&)>(operator+),
            sol::resolve<mvec2dp_e(mvec2dp_e const&, mvec2dp_e const&)>(operator+),
            sol::resolve<mvec2dp(mvec2dp_e const&, mvec2dp_u const&)>(operator+),
            sol::resolve<mvec2dp(mvec2dp_e const&, mvec2dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec2dp_e(mvec2dp_e const&, scalar2dp)>(operator-),
            sol::resolve<mvec2dp(mvec2dp_e const&, vec2dp const&)>(operator-),
            sol::resolve<mvec2dp_e(mvec2dp_e const&, bivec2dp const&)>(operator-),
            sol::resolve<mvec2dp(mvec2dp_e const&, pscalar2dp)>(operator-),
            sol::resolve<mvec2dp(mvec2dp_e const&, dualnum2dp const&)>(operator-),
            sol::resolve<mvec2dp_e(mvec2dp_e const&, mvec2dp_e const&)>(operator-),
            sol::resolve<mvec2dp(mvec2dp_e const&, mvec2dp_u const&)>(operator-),
            sol::resolve<mvec2dp(mvec2dp_e const&, mvec2dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(
            sol::resolve<mvec2dp_e(mvec2dp_e const&, value_t)>(operator*),
            sol::resolve<mvec2dp_e(value_t, mvec2dp_e const&)>(operator*),
            sol::resolve<mvec2dp_e(mvec2dp_e const&, mvec2dp_e const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec2dp_e(mvec2dp_e const&, value_t)>(operator/));

    lua.new_usertype<mvec2dp_u>(
        "mvec2dp_u",
        sol::constructors<mvec2dp_u(), mvec2dp_u(value_t, value_t, value_t, value_t),
                          mvec2dp_u(mvec2dp_u const&), mvec2dp_u(mvec2dp_u&&),
                          mvec2dp_u(vec2dp const&), mvec2dp_u(pscalar2dp),
                          mvec2dp_u(vec2dp const&, pscalar2dp)>(),
        "copy", [](const mvec2dp_u& obj) { return mvec2dp_u(obj); },
        // component access
        "c0", &mvec2dp_u::c0, "c1", &mvec2dp_u::c1, "c2", &mvec2dp_u::c2, "c3",
        &mvec2dp_u::c3, sol::meta_function::to_string,
        [](mvec2dp_u const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<mvec2dp_u(mvec2dp_u const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec2dp(mvec2dp_u const&, scalar2dp)>(operator+),
            sol::resolve<mvec2dp_u(mvec2dp_u const&, vec2dp const&)>(operator+),
            sol::resolve<mvec2dp(mvec2dp_u const&, bivec2dp const&)>(operator+),
            sol::resolve<mvec2dp_u(mvec2dp_u const&, pscalar2dp)>(operator+),
            sol::resolve<mvec2dp(mvec2dp_u const&, dualnum2dp const&)>(operator+),
            sol::resolve<mvec2dp(mvec2dp_u const&, mvec2dp_e const&)>(operator+),
            sol::resolve<mvec2dp_u(mvec2dp_u const&, mvec2dp_u const&)>(operator+),
            sol::resolve<mvec2dp(mvec2dp_u const&, mvec2dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec2dp(mvec2dp_u const&, scalar2dp)>(operator-),
            sol::resolve<mvec2dp_u(mvec2dp_u const&, vec2dp const&)>(operator-),
            sol::resolve<mvec2dp(mvec2dp_u const&, bivec2dp const&)>(operator-),
            sol::resolve<mvec2dp_u(mvec2dp_u const&, pscalar2dp)>(operator-),
            sol::resolve<mvec2dp(mvec2dp_u const&, dualnum2dp const&)>(operator-),
            sol::resolve<mvec2dp(mvec2dp_u const&, mvec2dp_e const&)>(operator-),
            sol::resolve<mvec2dp_u(mvec2dp_u const&, mvec2dp_u const&)>(operator-),
            sol::resolve<mvec2dp(mvec2dp_u const&, mvec2dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec2dp_u(mvec2dp_u const&, value_t)>(operator*),
                      sol::resolve<mvec2dp_u(value_t, mvec2dp_u const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec2dp_u(mvec2dp_u const&, value_t)>(operator/));

    lua.new_usertype<mvec2dp>(
        "mvec2dp",
        sol::constructors<mvec2dp(),
                          mvec2dp(value_t, value_t, value_t, value_t, value_t, value_t,
                                  value_t, value_t),
                          mvec2dp(mvec2dp const&), mvec2dp(mvec2dp&&), mvec2dp(scalar2dp),
                          mvec2dp(vec2dp const&), mvec2dp(bivec2dp const&),
                          mvec2dp(pscalar2dp), mvec2dp(mvec2dp_e const&),
                          mvec2dp(mvec2dp_u const&)>(),
        "copy", [](const mvec2dp& obj) { return mvec2dp(obj); },
        // component access
        "c0", &mvec2dp::c0, "c1", &mvec2dp::c1, "c2", &mvec2dp::c2, "c3", &mvec2dp::c3,
        "c4", &mvec2dp::c4, "c5", &mvec2dp::c5, "c6", &mvec2dp::c6, "c7", &mvec2dp::c7,
        sol::meta_function::to_string,
        [](mvec2dp const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<mvec2dp(mvec2dp const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec2dp(mvec2dp const&, scalar2dp)>(operator+),
                      sol::resolve<mvec2dp(mvec2dp const&, vec2dp const&)>(operator+),
                      sol::resolve<mvec2dp(mvec2dp const&, bivec2dp const&)>(operator+),
                      sol::resolve<mvec2dp(mvec2dp const&, pscalar2dp)>(operator+),
                      sol::resolve<mvec2dp(mvec2dp const&, dualnum2dp const&)>(operator+),
                      sol::resolve<mvec2dp(mvec2dp const&, mvec2dp_e const&)>(operator+),
                      sol::resolve<mvec2dp(mvec2dp const&, mvec2dp_u const&)>(operator+),
                      sol::resolve<mvec2dp(mvec2dp const&, mvec2dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec2dp(mvec2dp const&, scalar2dp)>(operator-),
                      sol::resolve<mvec2dp(mvec2dp const&, vec2dp const&)>(operator-),
                      sol::resolve<mvec2dp(mvec2dp const&, bivec2dp const&)>(operator-),
                      sol::resolve<mvec2dp(mvec2dp const&, pscalar2dp)>(operator-),
                      sol::resolve<mvec2dp(mvec2dp const&, dualnum2dp const&)>(operator-),
                      sol::resolve<mvec2dp(mvec2dp const&, mvec2dp_e const&)>(operator-),
                      sol::resolve<mvec2dp(mvec2dp const&, mvec2dp_u const&)>(operator-),
                      sol::resolve<mvec2dp(mvec2dp const&, mvec2dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec2dp(mvec2dp const&, value_t)>(operator*),
                      sol::resolve<mvec2dp(value_t, mvec2dp const&)>(operator*),
                      sol::resolve<mvec2dp(mvec2dp const&, mvec2dp const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec2dp(mvec2dp const&, value_t)>(operator/));
}


////////////////////////////////////////////////////////////////////////////////
// 3dp PGA types
////////////////////////////////////////////////////////////////////////////////
void register_3dp_types(sol::state& lua)
{
    using namespace hd::ga;
    using namespace hd::ga::pga;

    // Basic scalar type
    lua.new_usertype<scalar3dp>(
        "scalar3dp",
        sol::constructors<scalar3dp(), scalar3dp(value_t const&), scalar3dp(value_t&&)>(),
        "copy", [](const scalar3dp& obj) { return scalar3dp(obj); },
        sol::meta_function::to_string,
        [](scalar3dp const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<scalar3dp(scalar3dp)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<scalar3dp(scalar3dp, scalar3dp)>(operator+),
                      sol::resolve<mvec3dp(scalar3dp, vec3dp const&)>(operator+),
                      sol::resolve<mvec3dp_e(scalar3dp, bivec3dp const&)>(operator+),
                      sol::resolve<mvec3dp(scalar3dp, trivec3dp const&)>(operator+),
                      sol::resolve<dualnum3dp(scalar3dp, pscalar3dp)>(operator+),
                      sol::resolve<dualnum3dp(scalar3dp, dualnum3dp const&)>(operator+),
                      sol::resolve<mvec3dp_e(scalar3dp, mvec3dp_e const&)>(operator+),
                      sol::resolve<mvec3dp(scalar3dp, mvec3dp_u const&)>(operator+),
                      sol::resolve<mvec3dp(scalar3dp, mvec3dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<scalar3dp(scalar3dp, scalar3dp)>(operator-),
                      sol::resolve<mvec3dp(scalar3dp, vec3dp const&)>(operator-),
                      sol::resolve<mvec3dp_e(scalar3dp, bivec3dp const&)>(operator-),
                      sol::resolve<mvec3dp(scalar3dp, trivec3dp const&)>(operator-),
                      sol::resolve<dualnum3dp(scalar3dp, pscalar3dp)>(operator-),
                      sol::resolve<dualnum3dp(scalar3dp, dualnum3dp const&)>(operator-),
                      sol::resolve<mvec3dp_e(scalar3dp, mvec3dp_e const&)>(operator-),
                      sol::resolve<mvec3dp(scalar3dp, mvec3dp_u const&)>(operator-),
                      sol::resolve<mvec3dp(scalar3dp, mvec3dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<scalar3dp(scalar3dp, scalar3dp)>(operator*),
                      sol::resolve<scalar3dp(scalar3dp, value_t)>(operator*),
                      sol::resolve<scalar3dp(value_t, scalar3dp)>(operator*)),
        sol::meta_function::division,
        sol::resolve<scalar3dp(scalar3dp, value_t)>(operator/));

    // Vector type with x,y,z,w components
    lua.new_usertype<vec3dp>(
        "vec3dp",
        sol::constructors<vec3dp(), vec3dp(value_t, value_t, value_t, value_t),
                          vec3dp(vec3dp const&), vec3dp(vec3dp&&)>(),
        "copy", [](const vec3dp& obj) { return vec3dp(obj); },
        // component access
        "x", &vec3dp::x, "y", &vec3dp::y, "z", &vec3dp::z, "w", &vec3dp::w,
        sol::meta_function::to_string,
        [](vec3dp const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<vec3dp(vec3dp const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec3dp(vec3dp const&, scalar3dp)>(operator+),
                      sol::resolve<vec3dp(vec3dp const&, vec3dp const&)>(operator+),
                      sol::resolve<mvec3dp(vec3dp const&, bivec3dp const&)>(operator+),
                      sol::resolve<mvec3dp_u(vec3dp const&, trivec3dp const&)>(operator+),
                      sol::resolve<mvec3dp(vec3dp const&, pscalar3dp)>(operator+),
                      sol::resolve<mvec3dp(vec3dp const&, dualnum3dp const&)>(operator+),
                      sol::resolve<mvec3dp(vec3dp const&, mvec3dp_e const&)>(operator+),
                      sol::resolve<mvec3dp_u(vec3dp const&, mvec3dp_u const&)>(operator+),
                      sol::resolve<mvec3dp(vec3dp const&, mvec3dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec3dp(vec3dp const&, scalar3dp)>(operator-),
                      sol::resolve<vec3dp(vec3dp const&, vec3dp const&)>(operator-),
                      sol::resolve<mvec3dp(vec3dp const&, bivec3dp const&)>(operator-),
                      sol::resolve<mvec3dp_u(vec3dp const&, trivec3dp const&)>(operator-),
                      sol::resolve<mvec3dp(vec3dp const&, pscalar3dp)>(operator-),
                      sol::resolve<mvec3dp(vec3dp const&, dualnum3dp const&)>(operator-),
                      sol::resolve<mvec3dp(vec3dp const&, mvec3dp_e const&)>(operator-),
                      sol::resolve<mvec3dp_u(vec3dp const&, mvec3dp_u const&)>(operator-),
                      sol::resolve<mvec3dp(vec3dp const&, mvec3dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<vec3dp(vec3dp const&, value_t)>(operator*),
                      sol::resolve<vec3dp(value_t, vec3dp const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<vec3dp(vec3dp const&, value_t)>(operator/),
        sol::meta_function::power_of,
        sol::resolve<bivec3dp(vec3dp const&, vec3dp const&)>(wdg));

    // Bivector type with vx,vy,vz,mx,my,mz components
    lua.new_usertype<bivec3dp>(
        "bivec3dp",
        sol::constructors<bivec3dp(),
                          bivec3dp(value_t, value_t, value_t, value_t, value_t, value_t),
                          bivec3dp(bivec3dp const&), bivec3dp(bivec3dp&&)>(),
        "copy", [](const bivec3dp& obj) { return bivec3dp(obj); },
        // component access
        "vx", &bivec3dp::vx, "vy", &bivec3dp::vy, "vz", &bivec3dp::vz, "mx",
        &bivec3dp::mx, "my", &bivec3dp::my, "mz", &bivec3dp::mz,
        sol::meta_function::to_string,
        [](bivec3dp const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<bivec3dp(bivec3dp const&)>(operator-), sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec3dp_e(bivec3dp const&, scalar3dp)>(operator+),
            sol::resolve<mvec3dp(bivec3dp const&, vec3dp const&)>(operator+),
            sol::resolve<bivec3dp(bivec3dp const&, bivec3dp const&)>(operator+),
            sol::resolve<mvec3dp(bivec3dp const&, trivec3dp const&)>(operator+),
            sol::resolve<mvec3dp_e(bivec3dp const&, pscalar3dp)>(operator+),
            sol::resolve<mvec3dp_e(bivec3dp const&, dualnum3dp const&)>(operator+),
            sol::resolve<mvec3dp_e(bivec3dp const&, mvec3dp_e const&)>(operator+),
            sol::resolve<mvec3dp(bivec3dp const&, mvec3dp_u const&)>(operator+),
            sol::resolve<mvec3dp(bivec3dp const&, mvec3dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec3dp_e(bivec3dp const&, scalar3dp)>(operator-),
            sol::resolve<mvec3dp(bivec3dp const&, vec3dp const&)>(operator-),
            sol::resolve<bivec3dp(bivec3dp const&, bivec3dp const&)>(operator-),
            sol::resolve<mvec3dp(bivec3dp const&, trivec3dp const&)>(operator-),
            sol::resolve<mvec3dp_e(bivec3dp const&, pscalar3dp)>(operator-),
            sol::resolve<mvec3dp_e(bivec3dp const&, dualnum3dp const&)>(operator-),
            sol::resolve<mvec3dp_e(bivec3dp const&, mvec3dp_e const&)>(operator-),
            sol::resolve<mvec3dp(bivec3dp const&, mvec3dp_u const&)>(operator-),
            sol::resolve<mvec3dp(bivec3dp const&, mvec3dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<bivec3dp(bivec3dp const&, value_t)>(operator*),
                      sol::resolve<bivec3dp(value_t, bivec3dp const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<bivec3dp(bivec3dp const&, value_t)>(operator/));

    // Trivector type with x,y,z,w components
    lua.new_usertype<trivec3dp>(
        "trivec3dp",
        sol::constructors<trivec3dp(), trivec3dp(value_t, value_t, value_t, value_t),
                          trivec3dp(trivec3dp const&), trivec3dp(trivec3dp&&)>(),
        "copy", [](const trivec3dp& obj) { return trivec3dp(obj); },
        // component access
        "x", &trivec3dp::x, "y", &trivec3dp::y, "z", &trivec3dp::z, "w", &trivec3dp::w,
        sol::meta_function::to_string,
        [](trivec3dp const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<trivec3dp(trivec3dp const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec3dp(trivec3dp const&, scalar3dp)>(operator+),
            sol::resolve<mvec3dp_u(trivec3dp const&, vec3dp const&)>(operator+),
            sol::resolve<mvec3dp(trivec3dp const&, bivec3dp const&)>(operator+),
            sol::resolve<trivec3dp(trivec3dp const&, trivec3dp const&)>(operator+),
            sol::resolve<mvec3dp(trivec3dp const&, pscalar3dp)>(operator+),
            sol::resolve<mvec3dp(trivec3dp const&, dualnum3dp const&)>(operator+),
            sol::resolve<mvec3dp(trivec3dp const&, mvec3dp_e const&)>(operator+),
            sol::resolve<mvec3dp_u(trivec3dp const&, mvec3dp_u const&)>(operator+),
            sol::resolve<mvec3dp(trivec3dp const&, mvec3dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec3dp(trivec3dp const&, scalar3dp)>(operator-),
            sol::resolve<mvec3dp_u(trivec3dp const&, vec3dp const&)>(operator-),
            sol::resolve<mvec3dp(trivec3dp const&, bivec3dp const&)>(operator-),
            sol::resolve<trivec3dp(trivec3dp const&, trivec3dp const&)>(operator-),
            sol::resolve<mvec3dp(trivec3dp const&, pscalar3dp)>(operator-),
            sol::resolve<mvec3dp(trivec3dp const&, dualnum3dp const&)>(operator-),
            sol::resolve<mvec3dp(trivec3dp const&, mvec3dp_e const&)>(operator-),
            sol::resolve<mvec3dp_u(trivec3dp const&, mvec3dp_u const&)>(operator-),
            sol::resolve<mvec3dp(trivec3dp const&, mvec3dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<trivec3dp(trivec3dp const&, value_t)>(operator*),
                      sol::resolve<trivec3dp(value_t, trivec3dp const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<trivec3dp(trivec3dp const&, value_t)>(operator/));

    // Pseudoscalar type
    lua.new_usertype<pscalar3dp>(
        "pscalar3dp",
        sol::constructors<pscalar3dp(), pscalar3dp(value_t const&),
                          pscalar3dp(value_t&&)>(),
        "copy", [](const pscalar3dp& obj) { return pscalar3dp(obj); },
        sol::meta_function::to_string,
        [](pscalar3dp const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<pscalar3dp(pscalar3dp)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<dualnum3dp(pscalar3dp, scalar3dp)>(operator+),
                      sol::resolve<mvec3dp(pscalar3dp, vec3dp const&)>(operator+),
                      sol::resolve<mvec3dp_e(pscalar3dp, bivec3dp const&)>(operator+),
                      sol::resolve<mvec3dp(pscalar3dp, trivec3dp const&)>(operator+),
                      sol::resolve<pscalar3dp(pscalar3dp, pscalar3dp)>(operator+),
                      sol::resolve<dualnum3dp(pscalar3dp, dualnum3dp const&)>(operator+),
                      sol::resolve<mvec3dp_e(pscalar3dp, mvec3dp_e const&)>(operator+),
                      sol::resolve<mvec3dp(pscalar3dp, mvec3dp_u const&)>(operator+),
                      sol::resolve<mvec3dp(pscalar3dp, mvec3dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<dualnum3dp(pscalar3dp, scalar3dp)>(operator-),
                      sol::resolve<mvec3dp(pscalar3dp, vec3dp const&)>(operator-),
                      sol::resolve<mvec3dp_e(pscalar3dp, bivec3dp const&)>(operator-),
                      sol::resolve<mvec3dp(pscalar3dp, trivec3dp const&)>(operator-),
                      sol::resolve<pscalar3dp(pscalar3dp, pscalar3dp)>(operator-),
                      sol::resolve<dualnum3dp(pscalar3dp, dualnum3dp const&)>(operator-),
                      sol::resolve<mvec3dp_e(pscalar3dp, mvec3dp_e const&)>(operator-),
                      sol::resolve<mvec3dp(pscalar3dp, mvec3dp_u const&)>(operator-),
                      sol::resolve<mvec3dp(pscalar3dp, mvec3dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<pscalar3dp(pscalar3dp, value_t)>(operator*),
                      sol::resolve<pscalar3dp(value_t, pscalar3dp)>(operator*)),
        sol::meta_function::division,
        sol::resolve<pscalar3dp(pscalar3dp, value_t)>(operator/));

    // Dual numbers (for PGA-specific calculations)
    lua.new_usertype<dualnum3dp>(
        "dualnum3dp",
        sol::constructors<dualnum3dp(), dualnum3dp(value_t, value_t),
                          dualnum3dp(scalar3dp), dualnum3dp(pscalar3dp),
                          dualnum3dp(scalar3dp, pscalar3dp),
                          dualnum3dp(dualnum3dp const&), dualnum3dp(dualnum3dp&&)>(),
        "copy", [](const dualnum3dp& obj) { return dualnum3dp(obj); },
        // component access
        "c0", &dualnum3dp::c0, "c1", &dualnum3dp::c1, sol::meta_function::to_string,
        [](dualnum3dp const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<dualnum3dp(dualnum3dp const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<dualnum3dp(dualnum3dp const&, scalar3dp)>(operator+),
            sol::resolve<mvec3dp(dualnum3dp const&, vec3dp const&)>(operator+),
            sol::resolve<mvec3dp_e(dualnum3dp const&, bivec3dp const&)>(operator+),
            sol::resolve<mvec3dp(dualnum3dp const&, trivec3dp const&)>(operator+),
            sol::resolve<dualnum3dp(dualnum3dp const&, pscalar3dp)>(operator+),
            sol::resolve<dualnum3dp(dualnum3dp const&, dualnum3dp const&)>(operator+),
            sol::resolve<mvec3dp_e(dualnum3dp const&, mvec3dp_e const&)>(operator+),
            sol::resolve<mvec3dp(dualnum3dp const&, mvec3dp_u const&)>(operator+),
            sol::resolve<mvec3dp(dualnum3dp const&, mvec3dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<dualnum3dp(dualnum3dp const&, scalar3dp)>(operator-),
            sol::resolve<mvec3dp(dualnum3dp const&, vec3dp const&)>(operator-),
            sol::resolve<mvec3dp_e(dualnum3dp const&, bivec3dp const&)>(operator-),
            sol::resolve<mvec3dp(dualnum3dp const&, trivec3dp const&)>(operator-),
            sol::resolve<dualnum3dp(dualnum3dp const&, pscalar3dp)>(operator-),
            sol::resolve<dualnum3dp(dualnum3dp const&, dualnum3dp const&)>(operator-),
            sol::resolve<mvec3dp_e(dualnum3dp const&, mvec3dp_e const&)>(operator-),
            sol::resolve<mvec3dp(dualnum3dp const&, mvec3dp_u const&)>(operator-),
            sol::resolve<mvec3dp(dualnum3dp const&, mvec3dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<dualnum3dp(dualnum3dp const&, value_t)>(operator*),
                      sol::resolve<dualnum3dp(value_t, dualnum3dp const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<dualnum3dp(dualnum3dp const&, value_t)>(operator/));

    // PGA 3DP multivector types
    lua.new_usertype<mvec3dp_e>(
        "mvec3dp_e",
        sol::constructors<mvec3dp_e(),
                          mvec3dp_e(value_t, value_t, value_t, value_t, value_t, value_t,
                                    value_t, value_t),
                          mvec3dp_e(mvec3dp_e const&), mvec3dp_e(mvec3dp_e&&),
                          mvec3dp_e(scalar3dp), mvec3dp_e(bivec3dp const&),
                          mvec3dp_e(pscalar3dp), mvec3dp_e(scalar3dp, bivec3dp const&),
                          mvec3dp_e(bivec3dp const&, pscalar3dp),
                          mvec3dp_e(scalar3dp, pscalar3dp),
                          mvec3dp_e(scalar3dp, bivec3dp const&, pscalar3dp)>(),
        "copy", [](const mvec3dp_e& obj) { return mvec3dp_e(obj); },
        // component access
        "c0", &mvec3dp_e::c0, "c1", &mvec3dp_e::c1, "c2", &mvec3dp_e::c2, "c3",
        &mvec3dp_e::c3, "c4", &mvec3dp_e::c4, "c5", &mvec3dp_e::c5, "c6", &mvec3dp_e::c6,
        "c7", &mvec3dp_e::c7, sol::meta_function::to_string,
        [](mvec3dp_e const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<mvec3dp_e(mvec3dp_e const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec3dp_e(mvec3dp_e const&, scalar3dp)>(operator+),
            sol::resolve<mvec3dp(mvec3dp_e const&, vec3dp const&)>(operator+),
            sol::resolve<mvec3dp_e(mvec3dp_e const&, bivec3dp const&)>(operator+),
            sol::resolve<mvec3dp(mvec3dp_e const&, trivec3dp const&)>(operator+),
            sol::resolve<mvec3dp_e(mvec3dp_e const&, pscalar3dp)>(operator+),
            sol::resolve<mvec3dp_e(mvec3dp_e const&, dualnum3dp const&)>(operator+),
            sol::resolve<mvec3dp_e(mvec3dp_e const&, mvec3dp_e const&)>(operator+),
            sol::resolve<mvec3dp(mvec3dp_e const&, mvec3dp_u const&)>(operator+),
            sol::resolve<mvec3dp(mvec3dp_e const&, mvec3dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec3dp_e(mvec3dp_e const&, scalar3dp)>(operator-),
            sol::resolve<mvec3dp(mvec3dp_e const&, vec3dp const&)>(operator-),
            sol::resolve<mvec3dp_e(mvec3dp_e const&, bivec3dp const&)>(operator-),
            sol::resolve<mvec3dp(mvec3dp_e const&, trivec3dp const&)>(operator-),
            sol::resolve<mvec3dp_e(mvec3dp_e const&, pscalar3dp)>(operator-),
            sol::resolve<mvec3dp_e(mvec3dp_e const&, dualnum3dp const&)>(operator-),
            sol::resolve<mvec3dp_e(mvec3dp_e const&, mvec3dp_e const&)>(operator-),
            sol::resolve<mvec3dp(mvec3dp_e const&, mvec3dp_u const&)>(operator-),
            sol::resolve<mvec3dp(mvec3dp_e const&, mvec3dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(
            sol::resolve<mvec3dp_e(mvec3dp_e const&, value_t)>(operator*),
            sol::resolve<mvec3dp_e(value_t, mvec3dp_e const&)>(operator*),
            sol::resolve<mvec3dp_e(mvec3dp_e const&, mvec3dp_e const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec3dp_e(mvec3dp_e const&, value_t)>(operator/));

    lua.new_usertype<mvec3dp_u>(
        "mvec3dp_u",
        sol::constructors<mvec3dp_u(),
                          mvec3dp_u(value_t, value_t, value_t, value_t, value_t, value_t,
                                    value_t, value_t),
                          mvec3dp_u(mvec3dp_u const&), mvec3dp_u(mvec3dp_u&&),
                          mvec3dp_u(vec3dp const&), mvec3dp_u(trivec3dp const&),
                          mvec3dp_u(vec3dp const&, trivec3dp const&)>(),
        "copy", [](const mvec3dp_u& obj) { return mvec3dp_u(obj); },
        // component access
        "c0", &mvec3dp_u::c0, "c1", &mvec3dp_u::c1, "c2", &mvec3dp_u::c2, "c3",
        &mvec3dp_u::c3, "c4", &mvec3dp_u::c4, "c5", &mvec3dp_u::c5, "c6", &mvec3dp_u::c6,
        "c7", &mvec3dp_u::c7, sol::meta_function::to_string,
        [](mvec3dp_u const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<mvec3dp_u(mvec3dp_u const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec3dp(mvec3dp_u const&, scalar3dp)>(operator+),
            sol::resolve<mvec3dp_u(mvec3dp_u const&, vec3dp const&)>(operator+),
            sol::resolve<mvec3dp(mvec3dp_u const&, bivec3dp const&)>(operator+),
            sol::resolve<mvec3dp_u(mvec3dp_u const&, trivec3dp const&)>(operator+),
            sol::resolve<mvec3dp(mvec3dp_u const&, pscalar3dp)>(operator+),
            sol::resolve<mvec3dp(mvec3dp_u const&, dualnum3dp const&)>(operator+),
            sol::resolve<mvec3dp(mvec3dp_u const&, mvec3dp_e const&)>(operator+),
            sol::resolve<mvec3dp_u(mvec3dp_u const&, mvec3dp_u const&)>(operator+),
            sol::resolve<mvec3dp(mvec3dp_u const&, mvec3dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec3dp(mvec3dp_u const&, scalar3dp)>(operator-),
            sol::resolve<mvec3dp_u(mvec3dp_u const&, vec3dp const&)>(operator-),
            sol::resolve<mvec3dp(mvec3dp_u const&, bivec3dp const&)>(operator-),
            sol::resolve<mvec3dp_u(mvec3dp_u const&, trivec3dp const&)>(operator-),
            sol::resolve<mvec3dp(mvec3dp_u const&, pscalar3dp)>(operator-),
            sol::resolve<mvec3dp(mvec3dp_u const&, dualnum3dp const&)>(operator-),
            sol::resolve<mvec3dp(mvec3dp_u const&, mvec3dp_e const&)>(operator-),
            sol::resolve<mvec3dp_u(mvec3dp_u const&, mvec3dp_u const&)>(operator-),
            sol::resolve<mvec3dp(mvec3dp_u const&, mvec3dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec3dp_u(mvec3dp_u const&, value_t)>(operator*),
                      sol::resolve<mvec3dp_u(value_t, mvec3dp_u const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec3dp_u(mvec3dp_u const&, value_t)>(operator/));

    lua.new_usertype<mvec3dp>(
        "mvec3dp",
        sol::constructors<mvec3dp(),
                          mvec3dp(value_t, value_t, value_t, value_t, value_t, value_t,
                                  value_t, value_t, value_t, value_t, value_t, value_t,
                                  value_t, value_t, value_t, value_t),
                          mvec3dp(mvec3dp const&), mvec3dp(mvec3dp&&), mvec3dp(scalar3dp),
                          mvec3dp(vec3dp const&), mvec3dp(bivec3dp const&),
                          mvec3dp(trivec3dp const&), mvec3dp(pscalar3dp),
                          mvec3dp(mvec3dp_e const&), mvec3dp(mvec3dp_u const&)>(),
        "copy", [](const mvec3dp& obj) { return mvec3dp(obj); },
        // component access
        "c0", &mvec3dp::c0, "c1", &mvec3dp::c1, "c2", &mvec3dp::c2, "c3", &mvec3dp::c3,
        "c4", &mvec3dp::c4, "c5", &mvec3dp::c5, "c6", &mvec3dp::c6, "c7", &mvec3dp::c7,
        "c8", &mvec3dp::c8, "c9", &mvec3dp::c9, "c10", &mvec3dp::c10, "c11",
        &mvec3dp::c11, "c12", &mvec3dp::c12, "c13", &mvec3dp::c13, "c14", &mvec3dp::c14,
        "c15", &mvec3dp::c15, sol::meta_function::to_string,
        [](mvec3dp const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<mvec3dp(mvec3dp const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec3dp(mvec3dp const&, scalar3dp)>(operator+),
                      sol::resolve<mvec3dp(mvec3dp const&, vec3dp const&)>(operator+),
                      sol::resolve<mvec3dp(mvec3dp const&, bivec3dp const&)>(operator+),
                      sol::resolve<mvec3dp(mvec3dp const&, trivec3dp const&)>(operator+),
                      sol::resolve<mvec3dp(mvec3dp const&, pscalar3dp)>(operator+),
                      sol::resolve<mvec3dp(mvec3dp const&, dualnum3dp const&)>(operator+),
                      sol::resolve<mvec3dp(mvec3dp const&, mvec3dp_e const&)>(operator+),
                      sol::resolve<mvec3dp(mvec3dp const&, mvec3dp_u const&)>(operator+),
                      sol::resolve<mvec3dp(mvec3dp const&, mvec3dp const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec3dp(mvec3dp const&, scalar3dp)>(operator-),
                      sol::resolve<mvec3dp(mvec3dp const&, vec3dp const&)>(operator-),
                      sol::resolve<mvec3dp(mvec3dp const&, bivec3dp const&)>(operator-),
                      sol::resolve<mvec3dp(mvec3dp const&, trivec3dp const&)>(operator-),
                      sol::resolve<mvec3dp(mvec3dp const&, pscalar3dp)>(operator-),
                      sol::resolve<mvec3dp(mvec3dp const&, dualnum3dp const&)>(operator-),
                      sol::resolve<mvec3dp(mvec3dp const&, mvec3dp_e const&)>(operator-),
                      sol::resolve<mvec3dp(mvec3dp const&, mvec3dp_u const&)>(operator-),
                      sol::resolve<mvec3dp(mvec3dp const&, mvec3dp const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec3dp(mvec3dp const&, value_t)>(operator*),
                      sol::resolve<mvec3dp(value_t, mvec3dp const&)>(operator*),
                      sol::resolve<mvec3dp(mvec3dp const&, mvec3dp const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec3dp(mvec3dp const&, value_t)>(operator/));
}


////////////////////////////////////////////////////////////////////////////////
// functions commonly used across 2d and 3d types
////////////////////////////////////////////////////////////////////////////////
void register_functions(sol::state& lua)
{
    // Free functions live in per-algebra tables, mirroring hd::ga::{ega,pga,cga,sta} in
    // C++ and the ga_py submodules: ega.wdg(a, b), cga.rgpr(m, x), and so on. Types and
    // constants keep their global names.
    //
    // This also keeps every sol::overload set small. One flat namespace put all 308
    // wdg overloads in a single set, and sol::overload holds them in a std::tuple whose
    // instantiation exceeded MSVC's complexity limit (C1202) -- measured ceiling: 225
    // entries compile, 268 do not, and the limit is per-expression, so neither splitting
    // the translation unit nor nesting sol::overload avoids it. Split by algebra the
    // largest set is far below that.
    auto ega = lua["ega"].get_or_create<sol::table>();
    auto pga = lua["pga"].get_or_create<sol::table>();
    auto cga = lua["cga"].get_or_create<sol::table>();
    auto sta = lua["sta"].get_or_create<sol::table>();

    // math.cosh/sinh/tanh were deprecated in Lua 5.3 and REMOVED in 5.4: they exist only
    // where Lua was built with LUA_COMPAT_MATHLIB, which the stock makefile enables but
    // many binary distributions do not -- so the same script runs on one machine and
    // fails with "attempt to call a nil value" on another. Nothing loadable restores
    // them (the lua-compat projects backport NEWER APIs onto older Luas, not the
    // reverse), but since we embed the interpreter we can simply supply them. Hyperbolic
    // functions are not incidental here: they are what a boost rapidity is expressed in.
    // Defined only when absent, so a compat-enabled Lua keeps its own.
    auto math_tbl = lua["math"].get_or_create<sol::table>();
    if (!math_tbl["cosh"].valid())
        math_tbl.set_function("cosh", [](double x) { return std::cosh(x); });
    if (!math_tbl["sinh"].valid())
        math_tbl.set_function("sinh", [](double x) { return std::sinh(x); });
    if (!math_tbl["tanh"].valid())
        math_tbl.set_function("tanh", [](double x) { return std::tanh(x); });

    using namespace hd::ga;
    using namespace hd::ga::ega;
    using namespace hd::ga::pga;
    using namespace hd::ga::cga;
    using namespace hd::ga::sta;

    ega.set_function("nrm_sq", sol::overload(
                                   // EGA 2D types
                                   sol::resolve<value_t(scalar2d)>(nrm_sq),
                                   sol::resolve<value_t(vec2d const&)>(nrm_sq),
                                   sol::resolve<value_t(pscalar2d)>(nrm_sq),
                                   sol::resolve<value_t(mvec2d_e const&)>(nrm_sq),
                                   sol::resolve<value_t(mvec2d const&)>(nrm_sq),
                                   // EGA 3D types
                                   sol::resolve<value_t(scalar3d)>(nrm_sq),
                                   sol::resolve<value_t(vec3d const&)>(nrm_sq),
                                   sol::resolve<value_t(bivec3d const&)>(nrm_sq),
                                   sol::resolve<value_t(pscalar3d)>(nrm_sq),
                                   sol::resolve<value_t(mvec3d_e const&)>(nrm_sq),
                                   sol::resolve<value_t(mvec3d_u const&)>(nrm_sq),
                                   sol::resolve<value_t(mvec3d const&)>(nrm_sq)));
    sta.set_function("nrm_sq", sol::overload(
                                   // sta
                                   sol::resolve<value_t(scalar4ds)>(nrm_sq),
                                   sol::resolve<value_t(vec4ds const&)>(nrm_sq),
                                   sol::resolve<value_t(bivec4ds const&)>(nrm_sq),
                                   sol::resolve<value_t(trivec4ds const&)>(nrm_sq),
                                   sol::resolve<value_t(pscalar4ds)>(nrm_sq),
                                   sol::resolve<value_t(mvec4ds_e const&)>(nrm_sq),
                                   sol::resolve<value_t(mvec4ds_u const&)>(nrm_sq),
                                   sol::resolve<value_t(mvec4ds const&)>(nrm_sq)));

    ega.set_function("nrm", sol::overload(
                                // EGA 2D types
                                sol::resolve<value_t(scalar2d)>(nrm),
                                sol::resolve<value_t(vec2d const&)>(nrm),
                                sol::resolve<value_t(pscalar2d)>(nrm),
                                sol::resolve<value_t(mvec2d_e const&)>(nrm),
                                sol::resolve<value_t(mvec2d const&)>(nrm),
                                // EGA 3D types
                                sol::resolve<value_t(scalar3d)>(nrm),
                                sol::resolve<value_t(vec3d const&)>(nrm),
                                sol::resolve<value_t(bivec3d const&)>(nrm),
                                sol::resolve<value_t(pscalar3d)>(nrm),
                                sol::resolve<value_t(mvec3d_e const&)>(nrm),
                                sol::resolve<value_t(mvec3d_u const&)>(nrm),
                                sol::resolve<value_t(mvec3d const&)>(nrm)));
    sta.set_function("nrm", sol::overload(
                                // sta
                                sol::resolve<value_t(scalar4ds)>(nrm),
                                sol::resolve<value_t(vec4ds const&)>(nrm),
                                sol::resolve<value_t(bivec4ds const&)>(nrm),
                                sol::resolve<value_t(trivec4ds const&)>(nrm),
                                sol::resolve<value_t(pscalar4ds)>(nrm),
                                sol::resolve<value_t(mvec4ds_e const&)>(nrm),
                                sol::resolve<value_t(mvec4ds_u const&)>(nrm),
                                sol::resolve<value_t(mvec4ds const&)>(nrm)));

    pga.set_function("bulk_nrm_sq",
                     sol::overload(
                         // PGA 2DP types: use bulk_nrm_sq()
                         sol::resolve<value_t(scalar2dp)>(bulk_nrm_sq),
                         sol::resolve<value_t(vec2dp const&)>(bulk_nrm_sq),
                         sol::resolve<value_t(bivec2dp const&)>(bulk_nrm_sq),
                         sol::resolve<value_t(pscalar2dp)>(bulk_nrm_sq),
                         sol::resolve<value_t(mvec2dp_e const&)>(bulk_nrm_sq),
                         sol::resolve<value_t(mvec2dp_u const&)>(bulk_nrm_sq),
                         sol::resolve<value_t(mvec2dp const&)>(bulk_nrm_sq),
                         // sol::resolve<value_t(dualnum2dp const&)>(bulk_nrm_sq),
                         // PGA 3DP types: use bulk_nrm_sq()
                         sol::resolve<value_t(scalar3dp)>(bulk_nrm_sq),
                         sol::resolve<value_t(vec3dp const&)>(bulk_nrm_sq),
                         sol::resolve<value_t(bivec3dp const&)>(bulk_nrm_sq),
                         sol::resolve<value_t(trivec3dp const&)>(bulk_nrm_sq),
                         sol::resolve<value_t(pscalar3dp)>(bulk_nrm_sq),
                         sol::resolve<value_t(mvec3dp_e const&)>(bulk_nrm_sq),
                         sol::resolve<value_t(mvec3dp_u const&)>(bulk_nrm_sq),
                         sol::resolve<value_t(mvec3dp const&)>(bulk_nrm_sq)
                         // , sol::resolve<value_t(dualnum3dp const&)>(bulk_nrm_sq)
                         ));

    pga.set_function("weight_nrm_sq",
                     sol::overload(
                         // PGA 2DP types: use weight_nrm_sq()
                         sol::resolve<value_t(scalar2dp)>(weight_nrm_sq),
                         sol::resolve<value_t(vec2dp const&)>(weight_nrm_sq),
                         sol::resolve<value_t(bivec2dp const&)>(weight_nrm_sq),
                         sol::resolve<value_t(pscalar2dp)>(weight_nrm_sq),
                         sol::resolve<value_t(mvec2dp_e const&)>(weight_nrm_sq),
                         sol::resolve<value_t(mvec2dp_u const&)>(weight_nrm_sq),
                         sol::resolve<value_t(mvec2dp const&)>(weight_nrm_sq),
                         // sol::resolve<value_t(dualnum2dp const&)>(weight_nrm_sq),
                         // PGA 3DP types: use weight_nrm_sq()
                         sol::resolve<value_t(scalar3dp)>(weight_nrm_sq),
                         sol::resolve<value_t(vec3dp const&)>(weight_nrm_sq),
                         sol::resolve<value_t(bivec3dp const&)>(weight_nrm_sq),
                         sol::resolve<value_t(trivec3dp const&)>(weight_nrm_sq),
                         sol::resolve<value_t(pscalar3dp)>(weight_nrm_sq),
                         sol::resolve<value_t(mvec3dp_e const&)>(weight_nrm_sq),
                         sol::resolve<value_t(mvec3dp_u const&)>(weight_nrm_sq),
                         sol::resolve<value_t(mvec3dp const&)>(weight_nrm_sq)
                         // , sol::resolve<value_t(dualnum3dp const&)>(weight_nrm_sq)
                         ));

    pga.set_function("geom_nrm_sq",
                     sol::overload(
                         // PGA 2DP types: use geom_nrm_sq()
                         sol::resolve<value_t(scalar2dp)>(geom_nrm_sq),
                         sol::resolve<value_t(vec2dp const&)>(geom_nrm_sq),
                         sol::resolve<value_t(bivec2dp const&)>(geom_nrm_sq),
                         sol::resolve<value_t(pscalar2dp)>(geom_nrm_sq),
                         sol::resolve<value_t(mvec2dp_e const&)>(geom_nrm_sq),
                         sol::resolve<value_t(mvec2dp_u const&)>(geom_nrm_sq),
                         sol::resolve<value_t(mvec2dp const&)>(geom_nrm_sq),
                         // sol::resolve<value_t(dualnum2dp const&)>(geom_nrm_sq),
                         // PGA 3DP types: use geom_nrm_sq()
                         sol::resolve<value_t(scalar3dp)>(geom_nrm_sq),
                         sol::resolve<value_t(vec3dp const&)>(geom_nrm_sq),
                         sol::resolve<value_t(bivec3dp const&)>(geom_nrm_sq),
                         sol::resolve<value_t(trivec3dp const&)>(geom_nrm_sq),
                         sol::resolve<value_t(pscalar3dp)>(geom_nrm_sq),
                         sol::resolve<value_t(mvec3dp_e const&)>(geom_nrm_sq),
                         sol::resolve<value_t(mvec3dp_u const&)>(geom_nrm_sq),
                         sol::resolve<value_t(mvec3dp const&)>(geom_nrm_sq)
                         // , sol::resolve<value_t(dualnum3dp const&)>(geom_nrm_sq)
                         ));


    pga.set_function("bulk_nrm",
                     sol::overload(
                         // PGA 2DP types: use bulk_nrm()
                         sol::resolve<scalar2dp(scalar2dp)>(bulk_nrm),
                         sol::resolve<scalar2dp(vec2dp const&)>(bulk_nrm),
                         sol::resolve<scalar2dp(bivec2dp const&)>(bulk_nrm),
                         sol::resolve<scalar2dp(pscalar2dp)>(bulk_nrm),
                         sol::resolve<scalar2dp(mvec2dp_e const&)>(bulk_nrm),
                         sol::resolve<scalar2dp(mvec2dp_u const&)>(bulk_nrm),
                         sol::resolve<scalar2dp(mvec2dp const&)>(bulk_nrm),
                         // sol::resolve<scalar2dp(dualnum2dp const&)>(bulk_nrm),
                         // PGA 3DP types: use bulk_nrm()
                         sol::resolve<scalar3dp(scalar3dp)>(bulk_nrm),
                         sol::resolve<scalar3dp(vec3dp const&)>(bulk_nrm),
                         sol::resolve<scalar3dp(bivec3dp const&)>(bulk_nrm),
                         sol::resolve<scalar3dp(trivec3dp const&)>(bulk_nrm),
                         sol::resolve<scalar3dp(pscalar3dp)>(bulk_nrm),
                         sol::resolve<scalar3dp(mvec3dp_e const&)>(bulk_nrm),
                         sol::resolve<scalar3dp(mvec3dp_u const&)>(bulk_nrm),
                         sol::resolve<scalar3dp(mvec3dp const&)>(bulk_nrm)
                         // , sol::resolve<scalar3dp(dualnum3dp const&)>(bulk_nrm)
                         ));

    pga.set_function("weight_nrm",
                     sol::overload(
                         // PGA 2DP types: use weight_nrm()
                         sol::resolve<pscalar2dp(scalar2dp)>(weight_nrm),
                         sol::resolve<pscalar2dp(vec2dp const&)>(weight_nrm),
                         sol::resolve<pscalar2dp(bivec2dp const&)>(weight_nrm),
                         sol::resolve<pscalar2dp(pscalar2dp)>(weight_nrm),
                         sol::resolve<pscalar2dp(mvec2dp_e const&)>(weight_nrm),
                         sol::resolve<pscalar2dp(mvec2dp_u const&)>(weight_nrm),
                         sol::resolve<pscalar2dp(mvec2dp const&)>(weight_nrm),
                         //  sol::resolve<pscalar2dp(dualnum2dp const&)>(weight_nrm),
                         // PGA 3DP types: use weight_nrm()
                         sol::resolve<pscalar3dp(scalar3dp)>(weight_nrm),
                         sol::resolve<pscalar3dp(vec3dp const&)>(weight_nrm),
                         sol::resolve<pscalar3dp(bivec3dp const&)>(weight_nrm),
                         sol::resolve<pscalar3dp(trivec3dp const&)>(weight_nrm),
                         sol::resolve<pscalar3dp(pscalar3dp)>(weight_nrm),
                         sol::resolve<pscalar3dp(mvec3dp_e const&)>(weight_nrm),
                         sol::resolve<pscalar3dp(mvec3dp_u const&)>(weight_nrm),
                         sol::resolve<pscalar3dp(mvec3dp const&)>(weight_nrm)
                         // , sol::resolve<pscalar3dp(dualnum3dp const&)>(weight_nrm)
                         ));

    pga.set_function("geom_nrm",
                     sol::overload(
                         // PGA 2DP types: use geom_nrm()
                         sol::resolve<dualnum2dp(scalar2dp)>(geom_nrm),
                         sol::resolve<dualnum2dp(vec2dp const&)>(geom_nrm),
                         sol::resolve<dualnum2dp(bivec2dp const&)>(geom_nrm),
                         sol::resolve<dualnum2dp(pscalar2dp)>(geom_nrm),
                         sol::resolve<dualnum2dp(mvec2dp_e const&)>(geom_nrm),
                         sol::resolve<dualnum2dp(mvec2dp_u const&)>(geom_nrm),
                         sol::resolve<dualnum2dp(mvec2dp const&)>(geom_nrm),
                         //  sol::resolve<dualnum2dp(dualnum2dp const&)>(geom_nrm),
                         // PGA 3DP types: use geom_nrm()
                         sol::resolve<dualnum3dp(scalar3dp)>(geom_nrm),
                         sol::resolve<dualnum3dp(vec3dp const&)>(geom_nrm),
                         sol::resolve<dualnum3dp(bivec3dp const&)>(geom_nrm),
                         sol::resolve<dualnum3dp(trivec3dp const&)>(geom_nrm),
                         sol::resolve<dualnum3dp(pscalar3dp)>(geom_nrm),
                         sol::resolve<dualnum3dp(mvec3dp_e const&)>(geom_nrm),
                         sol::resolve<dualnum3dp(mvec3dp_u const&)>(geom_nrm),
                         sol::resolve<dualnum3dp(mvec3dp const&)>(geom_nrm)
                         // , sol::resolve<dualnum3dp(dualnum3dp const&)>(geom_nrm)
                         ));

    // normalization in EGA
    ega.set_function("normalize", sol::overload(
                                      // EGA 2D types
                                      sol::resolve<scalar2d(scalar2d)>(normalize),
                                      sol::resolve<vec2d(vec2d const&)>(normalize),
                                      sol::resolve<pscalar2d(pscalar2d)>(normalize),
                                      // EGA 3D types
                                      sol::resolve<scalar3d(scalar3d)>(normalize),
                                      sol::resolve<vec3d(vec3d const&)>(normalize),
                                      sol::resolve<bivec3d(bivec3d const&)>(normalize),
                                      sol::resolve<pscalar3d(pscalar3d)>(normalize),
                                      // ega
                                      sol::resolve<mvec2d_e(mvec2d_e const&)>(normalize),
                                      sol::resolve<mvec2d(mvec2d const&)>(normalize),
                                      sol::resolve<mvec3d_e(mvec3d_e const&)>(normalize),
                                      sol::resolve<mvec3d_u(mvec3d_u const&)>(normalize),
                                      sol::resolve<mvec3d(mvec3d const&)>(normalize)));
    sta.set_function("normalize",
                     sol::overload(
                         // sta
                         sol::resolve<scalar4ds(scalar4ds)>(normalize),
                         sol::resolve<vec4ds(vec4ds const&)>(normalize),
                         sol::resolve<bivec4ds(bivec4ds const&)>(normalize),
                         sol::resolve<trivec4ds(trivec4ds const&)>(normalize)));

    // bulk_normalization in PGA
    pga.set_function("bulk_normalize",
                     sol::overload(
                         // PGA 2DP types
                         sol::resolve<scalar2dp(scalar2dp)>(bulk_normalize),
                         sol::resolve<vec2dp(vec2dp const&)>(bulk_normalize),
                         sol::resolve<bivec2dp(bivec2dp const&)>(bulk_normalize),
                         //  sol::resolve<pscalar2dp(pscalar2dp)>(bulk_normalize),
                         sol::resolve<mvec2dp_e(mvec2dp_e const&)>(bulk_normalize),
                         sol::resolve<mvec2dp_u(mvec2dp_u const&)>(bulk_normalize),
                         sol::resolve<mvec2dp(mvec2dp const&)>(bulk_normalize),
                         // PGA 3DP types
                         sol::resolve<scalar3dp(scalar3dp)>(bulk_normalize),
                         sol::resolve<vec3dp(vec3dp const&)>(bulk_normalize),
                         sol::resolve<bivec3dp(bivec3dp const&)>(bulk_normalize),
                         sol::resolve<trivec3dp(trivec3dp const&)>(bulk_normalize),
                         //  sol::resolve<pscalar3dp(pscalar3dp)>(bulk_normalize),
                         sol::resolve<mvec3dp_e(mvec3dp_e const&)>(bulk_normalize),
                         sol::resolve<mvec3dp_u(mvec3dp_u const&)>(bulk_normalize),
                         sol::resolve<mvec3dp(mvec3dp const&)>(bulk_normalize)));

    // PGA unitize functions (analogue to EGA normalize, but for weight == 1.0)
    // = weight_normalize()
    ega.set_function("unitize",
                     sol::overload(sol::resolve<line2d(line2d const&)>(unitize),
                                   sol::resolve<line3d(line3d const&)>(unitize),
                                   sol::resolve<plane3d(plane3d const&)>(unitize)));
    pga.set_function("unitize",
                     sol::overload(
                         // PGA 2DP types
                         sol::resolve<vec2dp(vec2dp const&)>(unitize),
                         sol::resolve<bivec2dp(bivec2dp const&)>(unitize),
                         sol::resolve<pscalar2dp(pscalar2dp)>(unitize),
                         sol::resolve<mvec2dp_e(mvec2dp_e const&)>(unitize),
                         sol::resolve<mvec2dp_u(mvec2dp_u const&)>(unitize),
                         sol::resolve<mvec2dp(mvec2dp const&)>(unitize),
                         sol::resolve<point2dp(point2dp const&)>(unitize),
                         sol::resolve<dualnum2dp(dualnum2dp const&)>(unitize),
                         // PGA 3DP types
                         sol::resolve<vec3dp(vec3dp const&)>(unitize),
                         sol::resolve<bivec3dp(bivec3dp const&)>(unitize),
                         sol::resolve<trivec3dp(trivec3dp const&)>(unitize),
                         sol::resolve<pscalar3dp(pscalar3dp)>(unitize),
                         sol::resolve<mvec3dp_e(mvec3dp_e const&)>(unitize),
                         sol::resolve<mvec3dp_u(mvec3dp_u const&)>(unitize),
                         sol::resolve<mvec3dp(mvec3dp const&)>(unitize),
                         sol::resolve<point3dp(point3dp const&)>(unitize),
                         sol::resolve<dualnum3dp(dualnum3dp const&)>(unitize)));
    cga.set_function("unitize",
                     sol::overload(
                         // cga
                         sol::resolve<vec2dc(vec2dc const&)>(unitize),
                         sol::resolve<bivec2dc(bivec2dc const&)>(unitize),
                         sol::resolve<trivec2dc(trivec2dc const&)>(unitize),
                         sol::resolve<vec3dc(vec3dc const&)>(unitize),
                         sol::resolve<bivec3dc(bivec3dc const&)>(unitize),
                         sol::resolve<trivec3dc(trivec3dc const&)>(unitize),
                         sol::resolve<quadvec3dc(quadvec3dc const&)>(unitize)));

    ////////////////////////////////////////////////////////////////////////////////
    // PGA-specific bulk and weight operations
    ////////////////////////////////////////////////////////////////////////////////

    pga.set_function("bulk", sol::overload(
                                 // PGA 2DP bulk operations
                                 sol::resolve<scalar2dp(scalar2dp)>(bulk),
                                 sol::resolve<vec2dp(vec2dp const&)>(bulk),
                                 sol::resolve<bivec2dp(bivec2dp const&)>(bulk),
                                 sol::resolve<pscalar2dp(pscalar2dp)>(bulk),
                                 sol::resolve<mvec2dp_e(mvec2dp_e const&)>(bulk),
                                 sol::resolve<mvec2dp_u(mvec2dp_u const&)>(bulk),
                                 sol::resolve<mvec2dp(mvec2dp const&)>(bulk),
                                 // PGA 3DP bulk operations
                                 sol::resolve<scalar3dp(scalar3dp)>(bulk),
                                 sol::resolve<vec3dp(vec3dp const&)>(bulk),
                                 sol::resolve<bivec3dp(bivec3dp const&)>(bulk),
                                 sol::resolve<trivec3dp(trivec3dp const&)>(bulk),
                                 sol::resolve<pscalar3dp(pscalar3dp)>(bulk),
                                 sol::resolve<mvec3dp_e(mvec3dp_e const&)>(bulk),
                                 sol::resolve<mvec3dp_u(mvec3dp_u const&)>(bulk),
                                 sol::resolve<mvec3dp(mvec3dp const&)>(bulk)));

    pga.set_function("weight", sol::overload(
                                   // PGA 2DP weight operations
                                   sol::resolve<scalar2dp(scalar2dp)>(weight),
                                   sol::resolve<vec2dp(vec2dp const&)>(weight),
                                   sol::resolve<bivec2dp(bivec2dp const&)>(weight),
                                   sol::resolve<pscalar2dp(pscalar2dp)>(weight),
                                   sol::resolve<mvec2dp_e(mvec2dp_e const&)>(weight),
                                   sol::resolve<mvec2dp_u(mvec2dp_u const&)>(weight),
                                   sol::resolve<mvec2dp(mvec2dp const&)>(weight),
                                   // PGA 3DP weight operations
                                   sol::resolve<scalar3dp(scalar3dp)>(weight),
                                   sol::resolve<vec3dp(vec3dp const&)>(weight),
                                   sol::resolve<bivec3dp(bivec3dp const&)>(weight),
                                   sol::resolve<trivec3dp(trivec3dp const&)>(weight),
                                   sol::resolve<pscalar3dp(pscalar3dp)>(weight),
                                   sol::resolve<mvec3dp_e(mvec3dp_e const&)>(weight),
                                   sol::resolve<mvec3dp_u(mvec3dp_u const&)>(weight),
                                   sol::resolve<mvec3dp(mvec3dp const&)>(weight)));


    ////////////////////////////////////////////////////////////////////////////////
    // PGA-specific dual operations
    ////////////////////////////////////////////////////////////////////////////////

    pga.set_function("bulk_dual",
                     sol::overload(
                         // PGA 2DP bulk_dual operations
                         sol::resolve<pscalar2dp(scalar2dp)>(bulk_dual),
                         sol::resolve<bivec2dp(vec2dp const&)>(bulk_dual),
                         sol::resolve<vec2dp(bivec2dp const&)>(bulk_dual),
                         sol::resolve<scalar2dp(pscalar2dp)>(bulk_dual),
                         // pga
                         sol::resolve<mvec2dp_u(mvec2dp_e const&)>(bulk_dual),
                         sol::resolve<mvec2dp_e(mvec2dp_u const&)>(bulk_dual),
                         sol::resolve<mvec2dp(mvec2dp const&)>(bulk_dual)));

    pga.set_function("weight_dual",
                     sol::overload(
                         // PGA 2DP weight_dual operations
                         sol::resolve<pscalar2dp(scalar2dp)>(weight_dual),
                         sol::resolve<bivec2dp(vec2dp const&)>(weight_dual),
                         sol::resolve<vec2dp(bivec2dp const&)>(weight_dual),
                         sol::resolve<scalar2dp(pscalar2dp)>(weight_dual),
                         // pga
                         sol::resolve<mvec2dp_u(mvec2dp_e const&)>(weight_dual),
                         sol::resolve<mvec2dp_e(mvec2dp_u const&)>(weight_dual),
                         sol::resolve<mvec2dp(mvec2dp const&)>(weight_dual)));


    pga.set_function("r_bulk_dual",
                     sol::overload(
                         // PGA 3DP bulk_dual operations
                         sol::resolve<pscalar3dp(scalar3dp)>(r_bulk_dual),
                         sol::resolve<trivec3dp(vec3dp const&)>(r_bulk_dual),
                         sol::resolve<bivec3dp(bivec3dp const&)>(r_bulk_dual),
                         sol::resolve<vec3dp(trivec3dp const&)>(r_bulk_dual),
                         sol::resolve<scalar3dp(pscalar3dp)>(r_bulk_dual),
                         // pga
                         sol::resolve<mvec3dp_e(mvec3dp_e const&)>(r_bulk_dual),
                         sol::resolve<mvec3dp_u(mvec3dp_u const&)>(r_bulk_dual),
                         sol::resolve<mvec3dp(mvec3dp const&)>(r_bulk_dual)));

    pga.set_function("r_weight_dual",
                     sol::overload(
                         // PGA 3DP weight_dual operations
                         sol::resolve<pscalar3dp(scalar3dp)>(r_weight_dual),
                         sol::resolve<trivec3dp(vec3dp const&)>(r_weight_dual),
                         sol::resolve<bivec3dp(bivec3dp const&)>(r_weight_dual),
                         sol::resolve<vec3dp(trivec3dp const&)>(r_weight_dual),
                         sol::resolve<scalar3dp(pscalar3dp)>(r_weight_dual),
                         // pga
                         sol::resolve<mvec3dp_e(mvec3dp_e const&)>(r_weight_dual),
                         sol::resolve<mvec3dp_u(mvec3dp_u const&)>(r_weight_dual),
                         sol::resolve<mvec3dp(mvec3dp const&)>(r_weight_dual)));

    pga.set_function("l_bulk_dual",
                     sol::overload(
                         // PGA 3DP bulk_dual operations
                         sol::resolve<pscalar3dp(scalar3dp)>(l_bulk_dual),
                         sol::resolve<trivec3dp(vec3dp const&)>(l_bulk_dual),
                         sol::resolve<bivec3dp(bivec3dp const&)>(l_bulk_dual),
                         sol::resolve<vec3dp(trivec3dp const&)>(l_bulk_dual),
                         sol::resolve<scalar3dp(pscalar3dp)>(l_bulk_dual),
                         // pga
                         sol::resolve<mvec3dp_e(mvec3dp_e const&)>(l_bulk_dual),
                         sol::resolve<mvec3dp_u(mvec3dp_u const&)>(l_bulk_dual),
                         sol::resolve<mvec3dp(mvec3dp const&)>(l_bulk_dual)));

    pga.set_function("l_weight_dual",
                     sol::overload(
                         // PGA 3DP weight_dual operations
                         sol::resolve<pscalar3dp(scalar3dp)>(l_weight_dual),
                         sol::resolve<trivec3dp(vec3dp const&)>(l_weight_dual),
                         sol::resolve<bivec3dp(bivec3dp const&)>(l_weight_dual),
                         sol::resolve<vec3dp(trivec3dp const&)>(l_weight_dual),
                         sol::resolve<scalar3dp(pscalar3dp)>(l_weight_dual),
                         // pga
                         sol::resolve<mvec3dp_e(mvec3dp_e const&)>(l_weight_dual),
                         sol::resolve<mvec3dp_u(mvec3dp_u const&)>(l_weight_dual),
                         sol::resolve<mvec3dp(mvec3dp const&)>(l_weight_dual)));


    ////////////////////////////////////////////////////////////////////////////////
    // grade operations on multivectors
    ////////////////////////////////////////////////////////////////////////////////
    ega.set_function("gr0", sol::overload(
                                // EGA grade 0 operations
                                sol::resolve<scalar2d(mvec2d_e const&)>(gr0),
                                sol::resolve<scalar2d(mvec2d const&)>(gr0),
                                sol::resolve<scalar3d(mvec3d_e const&)>(gr0),
                                sol::resolve<scalar3d(mvec3d const&)>(gr0)));
    pga.set_function("gr0", sol::overload(
                                // PGA grade 0 operations
                                sol::resolve<scalar2dp(mvec2dp_e const&)>(gr0),
                                sol::resolve<scalar2dp(mvec2dp const&)>(gr0),
                                sol::resolve<scalar2dp(dualnum2dp const&)>(gr0),
                                sol::resolve<scalar3dp(mvec3dp_e const&)>(gr0),
                                sol::resolve<scalar3dp(mvec3dp const&)>(gr0),
                                sol::resolve<scalar3dp(dualnum3dp const&)>(gr0)));

    ega.set_function("gr1", sol::overload(
                                // EGA grade 1 operations
                                sol::resolve<vec2d(mvec2d const&)>(gr1),
                                sol::resolve<vec3d(mvec3d_u const&)>(gr1),
                                sol::resolve<vec3d(mvec3d const&)>(gr1)));
    pga.set_function("gr1", sol::overload(
                                // PGA grade 1 operations
                                sol::resolve<vec2dp(mvec2dp_u const&)>(gr1),
                                sol::resolve<vec2dp(mvec2dp const&)>(gr1),
                                sol::resolve<vec3dp(mvec3dp_u const&)>(gr1),
                                sol::resolve<vec3dp(mvec3dp const&)>(gr1)));

    ega.set_function("gr2", sol::overload(
                                // EGA grade 2 operations
                                sol::resolve<pscalar2d(mvec2d_e const&)>(gr2),
                                sol::resolve<pscalar2d(mvec2d const&)>(gr2),
                                sol::resolve<bivec3d(mvec3d_e const&)>(gr2),
                                sol::resolve<bivec3d(mvec3d const&)>(gr2)));
    pga.set_function("gr2", sol::overload(
                                // PGA grade 2 operations
                                sol::resolve<bivec2dp(mvec2dp_e const&)>(gr2),
                                sol::resolve<bivec2dp(mvec2dp const&)>(gr2),
                                sol::resolve<bivec3dp(mvec3dp_e const&)>(gr2),
                                sol::resolve<bivec3dp(mvec3dp const&)>(gr2)));

    ega.set_function("gr3", sol::overload(
                                // EGA grade 3 operations
                                sol::resolve<pscalar3d(mvec3d_u const&)>(gr3),
                                sol::resolve<pscalar3d(mvec3d const&)>(gr3)));
    pga.set_function("gr3", sol::overload(
                                // PGA 2DP grade 3 operations
                                sol::resolve<pscalar2dp(mvec2dp_u const&)>(gr3),
                                sol::resolve<pscalar2dp(mvec2dp const&)>(gr3),
                                sol::resolve<pscalar2dp(dualnum2dp const&)>(gr3),
                                // PGA 3DP grade 3 operations
                                sol::resolve<trivec3dp(mvec3dp_u const&)>(gr3),
                                sol::resolve<trivec3dp(mvec3dp const&)>(gr3)));

    // PGA-specific grade 4 operation (only for 3DP)
    pga.set_function("gr4", sol::overload(
                                // PGA grade 4 operations
                                sol::resolve<pscalar3dp(mvec3dp_e const&)>(gr4),
                                sol::resolve<pscalar3dp(mvec3dp const&)>(gr4),
                                sol::resolve<pscalar3dp(dualnum3dp const&)>(gr4)));


    ////////////////////////////////////////////////////////////////////////////////
    // grade operations on multivectors (gr_inv, rev, inv)
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function("gr_inv", sol::overload(
                                   // EGA grade inversion operations
                                   sol::resolve<scalar2d(scalar2d)>(gr_inv),
                                   sol::resolve<vec2d(vec2d const&)>(gr_inv),
                                   sol::resolve<pscalar2d(pscalar2d)>(gr_inv),
                                   sol::resolve<mvec2d_e(mvec2d_e const&)>(gr_inv),
                                   sol::resolve<mvec2d(mvec2d const&)>(gr_inv),
                                   sol::resolve<scalar3d(scalar3d)>(gr_inv),
                                   sol::resolve<vec3d(vec3d const&)>(gr_inv),
                                   sol::resolve<bivec3d(bivec3d const&)>(gr_inv),
                                   sol::resolve<pscalar3d(pscalar3d)>(gr_inv),
                                   sol::resolve<mvec3d_e(mvec3d_e const&)>(gr_inv),
                                   sol::resolve<mvec3d_u(mvec3d_u const&)>(gr_inv),
                                   sol::resolve<mvec3d(mvec3d const&)>(gr_inv)));
    pga.set_function("gr_inv", sol::overload(
                                   // PGA grade inversion operations
                                   sol::resolve<scalar2dp(scalar2dp)>(gr_inv),
                                   sol::resolve<vec2dp(vec2dp const&)>(gr_inv),
                                   sol::resolve<bivec2dp(bivec2dp const&)>(gr_inv),
                                   sol::resolve<pscalar2dp(pscalar2dp)>(gr_inv),
                                   sol::resolve<mvec2dp_e(mvec2dp_e const&)>(gr_inv),
                                   sol::resolve<mvec2dp_u(mvec2dp_u const&)>(gr_inv),
                                   sol::resolve<mvec2dp(mvec2dp const&)>(gr_inv),
                                   sol::resolve<scalar3dp(scalar3dp)>(gr_inv),
                                   sol::resolve<vec3dp(vec3dp const&)>(gr_inv),
                                   sol::resolve<bivec3dp(bivec3dp const&)>(gr_inv),
                                   sol::resolve<trivec3dp(trivec3dp const&)>(gr_inv),
                                   sol::resolve<pscalar3dp(pscalar3dp)>(gr_inv),
                                   sol::resolve<mvec3dp_e(mvec3dp_e const&)>(gr_inv),
                                   sol::resolve<mvec3dp_u(mvec3dp_u const&)>(gr_inv),
                                   sol::resolve<mvec3dp(mvec3dp const&)>(gr_inv)));
    cga.set_function("gr_inv", sol::overload(
                                   // cga
                                   sol::resolve<scalar2dc(scalar2dc)>(gr_inv),
                                   sol::resolve<vec2dc(vec2dc const&)>(gr_inv),
                                   sol::resolve<bivec2dc(bivec2dc const&)>(gr_inv),
                                   sol::resolve<trivec2dc(trivec2dc const&)>(gr_inv),
                                   sol::resolve<pscalar2dc(pscalar2dc)>(gr_inv),
                                   sol::resolve<mvec2dc_e(mvec2dc_e const&)>(gr_inv),
                                   sol::resolve<mvec2dc_u(mvec2dc_u const&)>(gr_inv),
                                   sol::resolve<mvec2dc(mvec2dc const&)>(gr_inv),
                                   sol::resolve<scalar3dc(scalar3dc)>(gr_inv),
                                   sol::resolve<vec3dc(vec3dc const&)>(gr_inv),
                                   sol::resolve<bivec3dc(bivec3dc const&)>(gr_inv),
                                   sol::resolve<trivec3dc(trivec3dc const&)>(gr_inv),
                                   sol::resolve<quadvec3dc(quadvec3dc const&)>(gr_inv),
                                   sol::resolve<pscalar3dc(pscalar3dc)>(gr_inv),
                                   sol::resolve<mvec3dc_e(mvec3dc_e const&)>(gr_inv),
                                   sol::resolve<mvec3dc_u(mvec3dc_u const&)>(gr_inv),
                                   sol::resolve<mvec3dc(mvec3dc const&)>(gr_inv)));
    sta.set_function("gr_inv", sol::overload(
                                   // sta
                                   sol::resolve<scalar4ds(scalar4ds)>(gr_inv),
                                   sol::resolve<vec4ds(vec4ds const&)>(gr_inv),
                                   sol::resolve<bivec4ds(bivec4ds const&)>(gr_inv),
                                   sol::resolve<trivec4ds(trivec4ds const&)>(gr_inv),
                                   sol::resolve<pscalar4ds(pscalar4ds)>(gr_inv),
                                   sol::resolve<mvec4ds_e(mvec4ds_e const&)>(gr_inv),
                                   sol::resolve<mvec4ds_u(mvec4ds_u const&)>(gr_inv),
                                   sol::resolve<mvec4ds(mvec4ds const&)>(gr_inv)));

    ega.set_function("rev", sol::overload(
                                // EGA reverse operations
                                sol::resolve<scalar2d(scalar2d)>(rev),
                                sol::resolve<vec2d(vec2d const&)>(rev),
                                sol::resolve<pscalar2d(pscalar2d)>(rev),
                                sol::resolve<mvec2d_e(mvec2d_e const&)>(rev),
                                sol::resolve<mvec2d(mvec2d const&)>(rev),
                                sol::resolve<scalar3d(scalar3d)>(rev),
                                sol::resolve<vec3d(vec3d const&)>(rev),
                                sol::resolve<bivec3d(bivec3d const&)>(rev),
                                sol::resolve<pscalar3d(pscalar3d)>(rev),
                                sol::resolve<mvec3d_e(mvec3d_e const&)>(rev),
                                sol::resolve<mvec3d_u(mvec3d_u const&)>(rev),
                                sol::resolve<mvec3d(mvec3d const&)>(rev)));
    pga.set_function("rev", sol::overload(
                                // PGA reverse operations
                                sol::resolve<scalar2dp(scalar2dp)>(rev),
                                sol::resolve<vec2dp(vec2dp const&)>(rev),
                                sol::resolve<bivec2dp(bivec2dp const&)>(rev),
                                sol::resolve<pscalar2dp(pscalar2dp)>(rev),
                                sol::resolve<mvec2dp_e(mvec2dp_e const&)>(rev),
                                sol::resolve<mvec2dp_u(mvec2dp_u const&)>(rev),
                                sol::resolve<mvec2dp(mvec2dp const&)>(rev),
                                sol::resolve<scalar3dp(scalar3dp)>(rev),
                                sol::resolve<vec3dp(vec3dp const&)>(rev),
                                sol::resolve<bivec3dp(bivec3dp const&)>(rev),
                                sol::resolve<trivec3dp(trivec3dp const&)>(rev),
                                sol::resolve<pscalar3dp(pscalar3dp)>(rev),
                                sol::resolve<mvec3dp_e(mvec3dp_e const&)>(rev),
                                sol::resolve<mvec3dp_u(mvec3dp_u const&)>(rev),
                                sol::resolve<mvec3dp(mvec3dp const&)>(rev)));
    cga.set_function("rev", sol::overload(
                                // cga
                                sol::resolve<scalar2dc(scalar2dc)>(rev),
                                sol::resolve<vec2dc(vec2dc const&)>(rev),
                                sol::resolve<bivec2dc(bivec2dc const&)>(rev),
                                sol::resolve<trivec2dc(trivec2dc const&)>(rev),
                                sol::resolve<pscalar2dc(pscalar2dc)>(rev),
                                sol::resolve<mvec2dc_e(mvec2dc_e const&)>(rev),
                                sol::resolve<mvec2dc_u(mvec2dc_u const&)>(rev),
                                sol::resolve<mvec2dc(mvec2dc const&)>(rev),
                                sol::resolve<scalar3dc(scalar3dc)>(rev),
                                sol::resolve<vec3dc(vec3dc const&)>(rev),
                                sol::resolve<bivec3dc(bivec3dc const&)>(rev),
                                sol::resolve<trivec3dc(trivec3dc const&)>(rev),
                                sol::resolve<quadvec3dc(quadvec3dc const&)>(rev),
                                sol::resolve<pscalar3dc(pscalar3dc)>(rev),
                                sol::resolve<mvec3dc_e(mvec3dc_e const&)>(rev),
                                sol::resolve<mvec3dc_u(mvec3dc_u const&)>(rev),
                                sol::resolve<mvec3dc(mvec3dc const&)>(rev)));
    sta.set_function("rev", sol::overload(
                                // sta
                                sol::resolve<scalar4ds(scalar4ds)>(rev),
                                sol::resolve<vec4ds(vec4ds const&)>(rev),
                                sol::resolve<bivec4ds(bivec4ds const&)>(rev),
                                sol::resolve<trivec4ds(trivec4ds const&)>(rev),
                                sol::resolve<pscalar4ds(pscalar4ds)>(rev),
                                sol::resolve<mvec4ds_e(mvec4ds_e const&)>(rev),
                                sol::resolve<mvec4ds_u(mvec4ds_u const&)>(rev),
                                sol::resolve<mvec4ds(mvec4ds const&)>(rev)));

    ega.set_function("conj", sol::overload(
                                 // EGA conjugation operations
                                 sol::resolve<scalar2d(scalar2d)>(conj),
                                 sol::resolve<vec2d(vec2d const&)>(conj),
                                 sol::resolve<pscalar2d(pscalar2d)>(conj),
                                 sol::resolve<mvec2d_e(mvec2d_e const&)>(conj),
                                 sol::resolve<mvec2d(mvec2d const&)>(conj),
                                 sol::resolve<scalar3d(scalar3d)>(conj),
                                 sol::resolve<vec3d(vec3d const&)>(conj),
                                 sol::resolve<bivec3d(bivec3d const&)>(conj),
                                 sol::resolve<pscalar3d(pscalar3d)>(conj),
                                 sol::resolve<mvec3d_e(mvec3d_e const&)>(conj),
                                 sol::resolve<mvec3d_u(mvec3d_u const&)>(conj),
                                 sol::resolve<mvec3d(mvec3d const&)>(conj)));
    pga.set_function("conj", sol::overload(
                                 // PGA conjugation operations
                                 sol::resolve<scalar2dp(scalar2dp)>(conj),
                                 sol::resolve<vec2dp(vec2dp const&)>(conj),
                                 sol::resolve<bivec2dp(bivec2dp const&)>(conj),
                                 sol::resolve<pscalar2dp(pscalar2dp)>(conj),
                                 sol::resolve<mvec2dp_e(mvec2dp_e const&)>(conj),
                                 sol::resolve<mvec2dp_u(mvec2dp_u const&)>(conj),
                                 sol::resolve<mvec2dp(mvec2dp const&)>(conj),
                                 sol::resolve<scalar3dp(scalar3dp)>(conj),
                                 sol::resolve<vec3dp(vec3dp const&)>(conj),
                                 sol::resolve<bivec3dp(bivec3dp const&)>(conj),
                                 sol::resolve<trivec3dp(trivec3dp const&)>(conj),
                                 sol::resolve<pscalar3dp(pscalar3dp)>(conj),
                                 sol::resolve<mvec3dp_e(mvec3dp_e const&)>(conj),
                                 sol::resolve<mvec3dp_u(mvec3dp_u const&)>(conj),
                                 sol::resolve<mvec3dp(mvec3dp const&)>(conj)));
    cga.set_function("conj", sol::overload(
                                 // cga
                                 sol::resolve<scalar2dc(scalar2dc)>(conj),
                                 sol::resolve<vec2dc(vec2dc const&)>(conj),
                                 sol::resolve<bivec2dc(bivec2dc const&)>(conj),
                                 sol::resolve<trivec2dc(trivec2dc const&)>(conj),
                                 sol::resolve<pscalar2dc(pscalar2dc)>(conj),
                                 sol::resolve<mvec2dc_e(mvec2dc_e const&)>(conj),
                                 sol::resolve<mvec2dc_u(mvec2dc_u const&)>(conj),
                                 sol::resolve<mvec2dc(mvec2dc const&)>(conj),
                                 sol::resolve<scalar3dc(scalar3dc)>(conj),
                                 sol::resolve<vec3dc(vec3dc const&)>(conj),
                                 sol::resolve<bivec3dc(bivec3dc const&)>(conj),
                                 sol::resolve<trivec3dc(trivec3dc const&)>(conj),
                                 sol::resolve<quadvec3dc(quadvec3dc const&)>(conj),
                                 sol::resolve<pscalar3dc(pscalar3dc)>(conj),
                                 sol::resolve<mvec3dc_e(mvec3dc_e const&)>(conj),
                                 sol::resolve<mvec3dc_u(mvec3dc_u const&)>(conj),
                                 sol::resolve<mvec3dc(mvec3dc const&)>(conj)));
    sta.set_function("conj", sol::overload(
                                 // sta
                                 sol::resolve<scalar4ds(scalar4ds)>(conj),
                                 sol::resolve<vec4ds(vec4ds const&)>(conj),
                                 sol::resolve<bivec4ds(bivec4ds const&)>(conj),
                                 sol::resolve<trivec4ds(trivec4ds const&)>(conj),
                                 sol::resolve<pscalar4ds(pscalar4ds)>(conj),
                                 sol::resolve<mvec4ds_e(mvec4ds_e const&)>(conj),
                                 sol::resolve<mvec4ds_u(mvec4ds_u const&)>(conj),
                                 sol::resolve<mvec4ds(mvec4ds const&)>(conj)));


    ////////////////////////////////////////////////////////////////////////////////
    // scalar product (dot)
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function("dot",
                     sol::overload(
                         // EGA dot products
                         sol::resolve<scalar2d(scalar2d, scalar2d)>(dot),
                         sol::resolve<scalar2d(vec2d const&, vec2d const&)>(dot),
                         sol::resolve<scalar2d(pscalar2d, pscalar2d)>(dot),
                         sol::resolve<scalar2d(mvec2d const&, mvec2d const&)>(dot),
                         sol::resolve<scalar3d(scalar3d, scalar3d)>(dot),
                         sol::resolve<scalar3d(vec3d const&, vec3d const&)>(dot),
                         sol::resolve<scalar3d(bivec3d const&, bivec3d const&)>(dot),
                         sol::resolve<scalar3d(pscalar3d, pscalar3d)>(dot),
                         sol::resolve<scalar3d(mvec3d const&, mvec3d const&)>(dot),
                         // ega
                         sol::resolve<scalar2d(mvec2d_e const&, mvec2d_e const&)>(dot),
                         sol::resolve<scalar3d(mvec3d_e const&, mvec3d_e const&)>(dot),
                         sol::resolve<scalar3d(mvec3d_u const&, mvec3d_u const&)>(dot)));
    pga.set_function(
        "dot", sol::overload(
                   // PGA dot products (basic operations)
                   sol::resolve<scalar2dp(scalar2dp, scalar2dp)>(dot),
                   sol::resolve<scalar2dp(vec2dp const&, vec2dp const&)>(dot),
                   sol::resolve<scalar2dp(bivec2dp const&, bivec2dp const&)>(dot),
                   sol::resolve<scalar2dp(pscalar2dp, pscalar2dp)>(dot),
                   sol::resolve<scalar3dp(scalar3dp, scalar3dp)>(dot),
                   sol::resolve<scalar3dp(vec3dp const&, vec3dp const&)>(dot),
                   sol::resolve<scalar3dp(bivec3dp const&, bivec3dp const&)>(dot),
                   sol::resolve<scalar3dp(trivec3dp const&, trivec3dp const&)>(dot),
                   sol::resolve<scalar3dp(pscalar3dp, pscalar3dp)>(dot),
                   // pga
                   sol::resolve<scalar2dp(mvec2dp const&, mvec2dp const&)>(dot),
                   sol::resolve<scalar2dp(mvec2dp_e const&, mvec2dp_e const&)>(dot),
                   sol::resolve<scalar2dp(mvec2dp_u const&, mvec2dp_u const&)>(dot),
                   sol::resolve<scalar3dp(mvec3dp const&, mvec3dp const&)>(dot),
                   sol::resolve<scalar3dp(mvec3dp_e const&, mvec3dp_e const&)>(dot),
                   sol::resolve<scalar3dp(mvec3dp_u const&, mvec3dp_u const&)>(dot)));
    cga.set_function(
        "dot", sol::overload(
                   // cga
                   sol::resolve<scalar2dc(mvec2dc const&, mvec2dc const&)>(dot),
                   sol::resolve<scalar2dc(mvec2dc_e const&, mvec2dc_e const&)>(dot),
                   sol::resolve<scalar2dc(mvec2dc_u const&, mvec2dc_u const&)>(dot),
                   sol::resolve<scalar2dc(pscalar2dc, pscalar2dc)>(dot),
                   sol::resolve<scalar2dc(trivec2dc const&, trivec2dc const&)>(dot),
                   sol::resolve<scalar2dc(bivec2dc const&, bivec2dc const&)>(dot),
                   sol::resolve<scalar2dc(vec2dc const&, vec2dc const&)>(dot),
                   sol::resolve<scalar2dc(scalar2dc, scalar2dc)>(dot),
                   sol::resolve<scalar3dc(mvec3dc const&, mvec3dc const&)>(dot),
                   sol::resolve<scalar3dc(mvec3dc_e const&, mvec3dc_e const&)>(dot),
                   sol::resolve<scalar3dc(mvec3dc_u const&, mvec3dc_u const&)>(dot),
                   sol::resolve<scalar3dc(pscalar3dc, pscalar3dc)>(dot),
                   sol::resolve<scalar3dc(quadvec3dc const&, quadvec3dc const&)>(dot),
                   sol::resolve<scalar3dc(trivec3dc const&, trivec3dc const&)>(dot),
                   sol::resolve<scalar3dc(bivec3dc const&, bivec3dc const&)>(dot),
                   sol::resolve<scalar3dc(vec3dc const&, vec3dc const&)>(dot),
                   sol::resolve<scalar3dc(scalar3dc, scalar3dc)>(dot)));
    sta.set_function("dot",
                     sol::overload(
                         // sta
                         sol::resolve<scalar4ds(mvec4ds const&, mvec4ds const&)>(dot),
                         sol::resolve<scalar4ds(mvec4ds_e const&, mvec4ds_e const&)>(dot),
                         sol::resolve<scalar4ds(mvec4ds_u const&, mvec4ds_u const&)>(dot),
                         sol::resolve<scalar4ds(pscalar4ds, pscalar4ds)>(dot),
                         sol::resolve<scalar4ds(trivec4ds const&, trivec4ds const&)>(dot),
                         sol::resolve<scalar4ds(bivec4ds const&, bivec4ds const&)>(dot),
                         sol::resolve<scalar4ds(vec4ds const&, vec4ds const&)>(dot),
                         sol::resolve<scalar4ds(scalar4ds, scalar4ds)>(dot)));


    ////////////////////////////////////////////////////////////////////////////////
    // wedge product (= outer product) (wdg)
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function("wdg",
                     sol::overload(
                         // EGA 2D wedge products
                         sol::resolve<mvec2d(mvec2d const&, mvec2d const&)>(wdg),
                         sol::resolve<mvec2d(mvec2d const&, mvec2d_e const&)>(wdg),
                         sol::resolve<mvec2d(mvec2d_e const&, mvec2d const&)>(wdg),
                         sol::resolve<pscalar2d(mvec2d const&, pscalar2d)>(wdg),
                         sol::resolve<pscalar2d(pscalar2d, mvec2d const&)>(wdg),
                         sol::resolve<mvec2d(mvec2d const&, vec2d const&)>(wdg),
                         sol::resolve<mvec2d(vec2d const&, mvec2d const&)>(wdg),
                         sol::resolve<mvec2d(mvec2d const&, scalar2d)>(wdg),
                         sol::resolve<mvec2d(scalar2d, mvec2d const&)>(wdg),
                         sol::resolve<mvec2d_e(mvec2d_e const&, mvec2d_e const&)>(wdg),
                         sol::resolve<pscalar2d(mvec2d_e const&, pscalar2d)>(wdg),
                         sol::resolve<pscalar2d(pscalar2d, mvec2d_e const&)>(wdg),
                         sol::resolve<vec2d(mvec2d_e const&, vec2d const&)>(wdg),
                         sol::resolve<vec2d(vec2d const&, mvec2d_e const&)>(wdg),
                         sol::resolve<mvec2d_e(mvec2d_e const&, scalar2d)>(wdg),
                         sol::resolve<mvec2d_e(scalar2d, mvec2d_e const&)>(wdg),
                         sol::resolve<scalar2d(pscalar2d, pscalar2d)>(wdg),
                         sol::resolve<scalar2d(pscalar2d, vec2d const&)>(wdg),
                         sol::resolve<scalar2d(vec2d const&, pscalar2d)>(wdg),
                         sol::resolve<pscalar2d(pscalar2d, scalar2d)>(wdg),
                         sol::resolve<pscalar2d(scalar2d, pscalar2d)>(wdg),
                         sol::resolve<pscalar2d(vec2d const&, vec2d const&)>(wdg),
                         sol::resolve<vec2d(vec2d const&, scalar2d)>(wdg),
                         sol::resolve<vec2d(scalar2d, vec2d const&)>(wdg),
                         sol::resolve<scalar2d(scalar2d, scalar2d)>(wdg),
                         // EGA 3D wedge products
                         sol::resolve<mvec3d(mvec3d const&, mvec3d const&)>(wdg),
                         sol::resolve<mvec3d(mvec3d const&, bivec3d const&)>(wdg),
                         sol::resolve<mvec3d(bivec3d const&, mvec3d const&)>(wdg),
                         sol::resolve<mvec3d(mvec3d const&, vec3d const&)>(wdg),
                         sol::resolve<mvec3d(vec3d const&, mvec3d const&)>(wdg),
                         sol::resolve<mvec3d(mvec3d const&, scalar3d)>(wdg),
                         sol::resolve<mvec3d(scalar3d, mvec3d const&)>(wdg),
                         sol::resolve<scalar3d(pscalar3d, pscalar3d)>(wdg),
                         sol::resolve<scalar3d(pscalar3d, bivec3d const&)>(wdg),
                         sol::resolve<scalar3d(bivec3d const&, pscalar3d)>(wdg),
                         sol::resolve<scalar3d(pscalar3d, vec3d const&)>(wdg),
                         sol::resolve<scalar3d(vec3d const&, pscalar3d)>(wdg),
                         sol::resolve<pscalar3d(pscalar3d, scalar3d)>(wdg),
                         sol::resolve<pscalar3d(scalar3d, pscalar3d)>(wdg),
                         sol::resolve<scalar3d(bivec3d const&, bivec3d const&)>(wdg),
                         sol::resolve<pscalar3d(bivec3d const&, vec3d const&)>(wdg),
                         sol::resolve<pscalar3d(vec3d const&, bivec3d const&)>(wdg),
                         sol::resolve<bivec3d(bivec3d const&, scalar3d)>(wdg),
                         sol::resolve<bivec3d(scalar3d, bivec3d const&)>(wdg),
                         sol::resolve<bivec3d(vec3d const&, vec3d const&)>(wdg),
                         sol::resolve<vec3d(vec3d const&, scalar3d)>(wdg),
                         sol::resolve<vec3d(scalar3d, vec3d const&)>(wdg),
                         sol::resolve<scalar3d(scalar3d, scalar3d)>(wdg),
                         // Geometric alias functions pga2dp
                         sol::resolve<line2d(point2d const&, point2d const&)>(wdg),
                         // Geometric alias functions pga3dp
                         sol::resolve<plane3d(line3d const&, point3d const&)>(wdg),
                         sol::resolve<plane3d(point3d const&, line3d const&)>(wdg),
                         sol::resolve<line3d(point3d const&, point3d const&)>(wdg),
                         // ega
                         sol::resolve<mvec3d(mvec3d const&, mvec3d_e const&)>(wdg),
                         sol::resolve<mvec3d(mvec3d_e const&, mvec3d const&)>(wdg),
                         sol::resolve<mvec3d(mvec3d const&, mvec3d_u const&)>(wdg),
                         sol::resolve<mvec3d(mvec3d_u const&, mvec3d const&)>(wdg),
                         sol::resolve<pscalar3d(mvec3d const&, pscalar3d)>(wdg),
                         sol::resolve<pscalar3d(pscalar3d, mvec3d const&)>(wdg),
                         sol::resolve<mvec3d_e(mvec3d_e const&, mvec3d_e const&)>(wdg),
                         sol::resolve<mvec3d_u(mvec3d_e const&, mvec3d_u const&)>(wdg),
                         sol::resolve<mvec3d_u(mvec3d_u const&, mvec3d_e const&)>(wdg),
                         sol::resolve<pscalar3d(mvec3d_e const&, pscalar3d)>(wdg),
                         sol::resolve<pscalar3d(pscalar3d, mvec3d_e const&)>(wdg),
                         sol::resolve<bivec3d(mvec3d_e const&, bivec3d const&)>(wdg),
                         sol::resolve<bivec3d(bivec3d const&, mvec3d_e const&)>(wdg),
                         sol::resolve<mvec3d_u(mvec3d_e const&, vec3d const&)>(wdg),
                         sol::resolve<mvec3d_u(vec3d const&, mvec3d_e const&)>(wdg),
                         sol::resolve<mvec3d_e(mvec3d_e const&, scalar3d)>(wdg),
                         sol::resolve<mvec3d_e(scalar3d, mvec3d_e const&)>(wdg),
                         sol::resolve<bivec3d(mvec3d_u const&, mvec3d_u const&)>(wdg),
                         sol::resolve<scalar3d(mvec3d_u const&, pscalar3d)>(wdg),
                         sol::resolve<scalar3d(pscalar3d, mvec3d_u const&)>(wdg),
                         sol::resolve<pscalar3d(mvec3d_u const&, bivec3d const&)>(wdg),
                         sol::resolve<pscalar3d(bivec3d const&, mvec3d_u const&)>(wdg),
                         sol::resolve<bivec3d(mvec3d_u const&, vec3d const&)>(wdg),
                         sol::resolve<bivec3d(vec3d const&, mvec3d_u const&)>(wdg),
                         sol::resolve<mvec3d_u(mvec3d_u const&, scalar3d)>(wdg),
                         sol::resolve<mvec3d_u(scalar3d, mvec3d_u const&)>(wdg)));
    pga.set_function(
        "wdg", sol::overload(
                   // PGA 2DP wedge products
                   sol::resolve<mvec2dp(mvec2dp const&, mvec2dp const&)>(wdg),
                   sol::resolve<mvec2dp_e(mvec2dp_e const&, mvec2dp_e const&)>(wdg),
                   sol::resolve<bivec2dp(mvec2dp_u const&, mvec2dp_u const&)>(wdg),
                   sol::resolve<scalar2dp(pscalar2dp, pscalar2dp)>(wdg),
                   sol::resolve<scalar2dp(pscalar2dp, bivec2dp const&)>(wdg),
                   sol::resolve<scalar2dp(bivec2dp const&, pscalar2dp)>(wdg),
                   sol::resolve<scalar2dp(pscalar2dp, vec2dp const&)>(wdg),
                   sol::resolve<scalar2dp(vec2dp const&, pscalar2dp)>(wdg),
                   sol::resolve<pscalar2dp(pscalar2dp, scalar2dp)>(wdg),
                   sol::resolve<pscalar2dp(scalar2dp, pscalar2dp)>(wdg),
                   sol::resolve<scalar2dp(bivec2dp const&, bivec2dp const&)>(wdg),
                   sol::resolve<pscalar2dp(bivec2dp const&, vec2dp const&)>(wdg),
                   sol::resolve<pscalar2dp(vec2dp const&, bivec2dp const&)>(wdg),
                   sol::resolve<bivec2dp(bivec2dp const&, scalar2dp)>(wdg),
                   sol::resolve<bivec2dp(scalar2dp, bivec2dp const&)>(wdg),
                   sol::resolve<bivec2dp(vec2dp const&, vec2dp const&)>(wdg),
                   sol::resolve<vec2dp(vec2dp const&, scalar2dp)>(wdg),
                   sol::resolve<vec2dp(scalar2dp, vec2dp const&)>(wdg),
                   sol::resolve<scalar2dp(scalar2dp, scalar2dp)>(wdg),
                   // PGA 3DP wedge products
                   sol::resolve<mvec3dp(mvec3dp const&, mvec3dp const&)>(wdg),
                   sol::resolve<mvec3dp_e(mvec3dp_e const&, mvec3dp_e const&)>(wdg),
                   sol::resolve<mvec3dp_e(mvec3dp_u const&, mvec3dp_u const&)>(wdg),
                   sol::resolve<scalar3dp(pscalar3dp, pscalar3dp)>(wdg),
                   sol::resolve<scalar3dp(pscalar3dp, trivec3dp const&)>(wdg),
                   sol::resolve<scalar3dp(trivec3dp const&, pscalar3dp)>(wdg),
                   sol::resolve<scalar3dp(pscalar3dp, bivec3dp const&)>(wdg),
                   sol::resolve<scalar3dp(bivec3dp const&, pscalar3dp)>(wdg),
                   sol::resolve<scalar3dp(pscalar3dp, vec3dp const&)>(wdg),
                   sol::resolve<scalar3dp(vec3dp const&, pscalar3dp)>(wdg),
                   sol::resolve<pscalar3dp(pscalar3dp, scalar3dp)>(wdg),
                   sol::resolve<pscalar3dp(scalar3dp, pscalar3dp)>(wdg),
                   sol::resolve<scalar3dp(trivec3dp const&, trivec3dp const&)>(wdg),
                   sol::resolve<scalar3dp(trivec3dp const&, bivec3dp const&)>(wdg),
                   sol::resolve<scalar3dp(bivec3dp const&, trivec3dp const&)>(wdg),
                   sol::resolve<pscalar3dp(trivec3dp const&, vec3dp const&)>(wdg),
                   sol::resolve<pscalar3dp(vec3dp const&, trivec3dp const&)>(wdg),
                   sol::resolve<trivec3dp(trivec3dp const&, scalar3dp)>(wdg),
                   sol::resolve<trivec3dp(scalar3dp, trivec3dp const&)>(wdg),
                   sol::resolve<pscalar3dp(bivec3dp const&, bivec3dp const&)>(wdg),
                   sol::resolve<trivec3dp(bivec3dp const&, vec3dp const&)>(wdg),
                   sol::resolve<trivec3dp(vec3dp const&, bivec3dp const&)>(wdg),
                   sol::resolve<bivec3dp(bivec3dp const&, scalar3dp)>(wdg),
                   sol::resolve<bivec3dp(scalar3dp, bivec3dp const&)>(wdg),
                   sol::resolve<bivec3dp(vec3dp const&, vec3dp const&)>(wdg),
                   sol::resolve<vec3dp(vec3dp const&, scalar3dp)>(wdg),
                   sol::resolve<vec3dp(scalar3dp, vec3dp const&)>(wdg),
                   sol::resolve<scalar3dp(scalar3dp, scalar3dp)>(wdg),
                   // pga
                   sol::resolve<mvec2dp(mvec2dp const&, mvec2dp_e const&)>(wdg),
                   sol::resolve<mvec2dp(mvec2dp_e const&, mvec2dp const&)>(wdg),
                   sol::resolve<mvec2dp(mvec2dp const&, mvec2dp_u const&)>(wdg),
                   sol::resolve<mvec2dp(mvec2dp_u const&, mvec2dp const&)>(wdg),
                   sol::resolve<pscalar2dp(mvec2dp const&, pscalar2dp)>(wdg),
                   sol::resolve<pscalar2dp(pscalar2dp, mvec2dp const&)>(wdg),
                   sol::resolve<mvec2dp(mvec2dp const&, bivec2dp const&)>(wdg),
                   sol::resolve<mvec2dp(bivec2dp const&, mvec2dp const&)>(wdg),
                   sol::resolve<mvec2dp(mvec2dp const&, vec2dp const&)>(wdg),
                   sol::resolve<mvec2dp(vec2dp const&, mvec2dp const&)>(wdg),
                   sol::resolve<mvec2dp(mvec2dp const&, scalar2dp)>(wdg),
                   sol::resolve<mvec2dp(scalar2dp, mvec2dp const&)>(wdg),
                   sol::resolve<mvec2dp_u(mvec2dp_e const&, mvec2dp_u const&)>(wdg),
                   sol::resolve<mvec2dp_u(mvec2dp_u const&, mvec2dp_e const&)>(wdg),
                   sol::resolve<pscalar2dp(mvec2dp_e const&, pscalar2dp)>(wdg),
                   sol::resolve<pscalar2dp(pscalar2dp, mvec2dp_e const&)>(wdg),
                   sol::resolve<bivec2dp(mvec2dp_e const&, bivec2dp const&)>(wdg),
                   sol::resolve<bivec2dp(bivec2dp const&, mvec2dp_e const&)>(wdg),
                   sol::resolve<mvec2dp_u(mvec2dp_e const&, vec2dp const&)>(wdg),
                   sol::resolve<mvec2dp_u(vec2dp const&, mvec2dp_e const&)>(wdg),
                   sol::resolve<mvec2dp_e(mvec2dp_e const&, scalar2dp)>(wdg),
                   sol::resolve<mvec2dp_e(scalar2dp, mvec2dp_e const&)>(wdg),
                   sol::resolve<scalar2dp(mvec2dp_u const&, pscalar2dp)>(wdg),
                   sol::resolve<scalar2dp(pscalar2dp, mvec2dp_u const&)>(wdg),
                   sol::resolve<pscalar2dp(mvec2dp_u const&, bivec2dp const&)>(wdg),
                   sol::resolve<pscalar2dp(bivec2dp const&, mvec2dp_u const&)>(wdg),
                   sol::resolve<bivec2dp(mvec2dp_u const&, vec2dp const&)>(wdg),
                   sol::resolve<bivec2dp(vec2dp const&, mvec2dp_u const&)>(wdg),
                   sol::resolve<mvec2dp_u(mvec2dp_u const&, scalar2dp)>(wdg),
                   sol::resolve<mvec2dp_u(scalar2dp, mvec2dp_u const&)>(wdg),
                   sol::resolve<mvec3dp(mvec3dp const&, mvec3dp_e const&)>(wdg),
                   sol::resolve<mvec3dp(mvec3dp_e const&, mvec3dp const&)>(wdg),
                   sol::resolve<mvec3dp(mvec3dp const&, mvec3dp_u const&)>(wdg),
                   sol::resolve<mvec3dp(mvec3dp_u const&, mvec3dp const&)>(wdg),
                   sol::resolve<pscalar3dp(mvec3dp const&, pscalar3dp)>(wdg),
                   sol::resolve<pscalar3dp(pscalar3dp, mvec3dp const&)>(wdg),
                   sol::resolve<mvec3dp(mvec3dp const&, trivec3dp const&)>(wdg),
                   sol::resolve<mvec3dp(trivec3dp const&, mvec3dp const&)>(wdg),
                   sol::resolve<mvec3dp(mvec3dp const&, bivec3dp const&)>(wdg),
                   sol::resolve<mvec3dp(bivec3dp const&, mvec3dp const&)>(wdg),
                   sol::resolve<mvec3dp(mvec3dp const&, vec3dp const&)>(wdg),
                   sol::resolve<mvec3dp(vec3dp const&, mvec3dp const&)>(wdg),
                   sol::resolve<mvec3dp(mvec3dp const&, scalar3dp)>(wdg),
                   sol::resolve<mvec3dp(scalar3dp, mvec3dp const&)>(wdg),
                   sol::resolve<mvec3dp_u(mvec3dp_e const&, mvec3dp_u const&)>(wdg),
                   sol::resolve<mvec3dp_u(mvec3dp_u const&, mvec3dp_e const&)>(wdg),
                   sol::resolve<pscalar3dp(mvec3dp_e const&, pscalar3dp)>(wdg),
                   sol::resolve<pscalar3dp(pscalar3dp, mvec3dp_e const&)>(wdg),
                   sol::resolve<trivec3dp(mvec3dp_e const&, trivec3dp const&)>(wdg),
                   sol::resolve<trivec3dp(trivec3dp const&, mvec3dp_e const&)>(wdg),
                   sol::resolve<mvec3dp_e(mvec3dp_e const&, bivec3dp const&)>(wdg),
                   sol::resolve<mvec3dp_e(bivec3dp const&, mvec3dp_e const&)>(wdg),
                   sol::resolve<mvec3dp_u(mvec3dp_e const&, vec3dp const&)>(wdg),
                   sol::resolve<mvec3dp_u(vec3dp const&, mvec3dp_e const&)>(wdg),
                   sol::resolve<mvec3dp_e(mvec3dp_e const&, scalar3dp)>(wdg),
                   sol::resolve<mvec3dp_e(scalar3dp, mvec3dp_e const&)>(wdg),
                   sol::resolve<scalar3dp(mvec3dp_u const&, pscalar3dp)>(wdg),
                   sol::resolve<scalar3dp(pscalar3dp, mvec3dp_u const&)>(wdg),
                   sol::resolve<pscalar3dp(mvec3dp_u const&, trivec3dp const&)>(wdg),
                   sol::resolve<pscalar3dp(trivec3dp const&, mvec3dp_u const&)>(wdg),
                   sol::resolve<trivec3dp(mvec3dp_u const&, bivec3dp const&)>(wdg),
                   sol::resolve<trivec3dp(bivec3dp const&, mvec3dp_u const&)>(wdg),
                   sol::resolve<mvec3dp_e(mvec3dp_u const&, vec3dp const&)>(wdg),
                   sol::resolve<mvec3dp_e(vec3dp const&, mvec3dp_u const&)>(wdg),
                   sol::resolve<mvec3dp_u(mvec3dp_u const&, scalar3dp)>(wdg),
                   sol::resolve<mvec3dp_u(scalar3dp, mvec3dp_u const&)>(wdg)));
    cga.set_function(
        "wdg", sol::overload(
                   // cga
                   sol::resolve<mvec2dc(mvec2dc const&, mvec2dc const&)>(wdg),
                   sol::resolve<mvec2dc(mvec2dc const&, mvec2dc_e const&)>(wdg),
                   sol::resolve<mvec2dc(mvec2dc_e const&, mvec2dc const&)>(wdg),
                   sol::resolve<mvec2dc(mvec2dc const&, mvec2dc_u const&)>(wdg),
                   sol::resolve<mvec2dc(mvec2dc_u const&, mvec2dc const&)>(wdg),
                   sol::resolve<pscalar2dc(mvec2dc const&, pscalar2dc)>(wdg),
                   sol::resolve<pscalar2dc(pscalar2dc, mvec2dc const&)>(wdg),
                   sol::resolve<mvec2dc(mvec2dc const&, trivec2dc const&)>(wdg),
                   sol::resolve<mvec2dc(trivec2dc const&, mvec2dc const&)>(wdg),
                   sol::resolve<mvec2dc(mvec2dc const&, bivec2dc const&)>(wdg),
                   sol::resolve<mvec2dc(bivec2dc const&, mvec2dc const&)>(wdg),
                   sol::resolve<mvec2dc(mvec2dc const&, vec2dc const&)>(wdg),
                   sol::resolve<mvec2dc(vec2dc const&, mvec2dc const&)>(wdg),
                   sol::resolve<mvec2dc(mvec2dc const&, scalar2dc)>(wdg),
                   sol::resolve<mvec2dc(scalar2dc, mvec2dc const&)>(wdg),
                   sol::resolve<mvec2dc_e(mvec2dc_e const&, mvec2dc_e const&)>(wdg),
                   sol::resolve<mvec2dc_u(mvec2dc_e const&, mvec2dc_u const&)>(wdg),
                   sol::resolve<mvec2dc_u(mvec2dc_u const&, mvec2dc_e const&)>(wdg),
                   sol::resolve<pscalar2dc(mvec2dc_e const&, pscalar2dc)>(wdg),
                   sol::resolve<pscalar2dc(pscalar2dc, mvec2dc_e const&)>(wdg),
                   sol::resolve<trivec2dc(mvec2dc_e const&, trivec2dc const&)>(wdg),
                   sol::resolve<trivec2dc(trivec2dc const&, mvec2dc_e const&)>(wdg),
                   sol::resolve<mvec2dc_e(mvec2dc_e const&, bivec2dc const&)>(wdg),
                   sol::resolve<mvec2dc_e(bivec2dc const&, mvec2dc_e const&)>(wdg),
                   sol::resolve<mvec2dc_u(mvec2dc_e const&, vec2dc const&)>(wdg),
                   sol::resolve<mvec2dc_u(vec2dc const&, mvec2dc_e const&)>(wdg),
                   sol::resolve<mvec2dc_e(mvec2dc_e const&, scalar2dc)>(wdg),
                   sol::resolve<mvec2dc_e(scalar2dc, mvec2dc_e const&)>(wdg),
                   sol::resolve<mvec2dc_e(mvec2dc_u const&, mvec2dc_u const&)>(wdg),
                   sol::resolve<scalar2dc(mvec2dc_u const&, pscalar2dc)>(wdg),
                   sol::resolve<scalar2dc(pscalar2dc, mvec2dc_u const&)>(wdg),
                   sol::resolve<pscalar2dc(mvec2dc_u const&, trivec2dc const&)>(wdg),
                   sol::resolve<pscalar2dc(trivec2dc const&, mvec2dc_u const&)>(wdg),
                   sol::resolve<trivec2dc(mvec2dc_u const&, bivec2dc const&)>(wdg),
                   sol::resolve<trivec2dc(bivec2dc const&, mvec2dc_u const&)>(wdg),
                   sol::resolve<mvec2dc_e(mvec2dc_u const&, vec2dc const&)>(wdg),
                   sol::resolve<mvec2dc_e(vec2dc const&, mvec2dc_u const&)>(wdg),
                   sol::resolve<mvec2dc_u(mvec2dc_u const&, scalar2dc)>(wdg),
                   sol::resolve<mvec2dc_u(scalar2dc, mvec2dc_u const&)>(wdg),
                   sol::resolve<scalar2dc(pscalar2dc, pscalar2dc)>(wdg),
                   sol::resolve<scalar2dc(pscalar2dc, trivec2dc const&)>(wdg),
                   sol::resolve<scalar2dc(trivec2dc const&, pscalar2dc)>(wdg),
                   sol::resolve<scalar2dc(pscalar2dc, bivec2dc const&)>(wdg),
                   sol::resolve<scalar2dc(bivec2dc const&, pscalar2dc)>(wdg),
                   sol::resolve<scalar2dc(pscalar2dc, vec2dc const&)>(wdg),
                   sol::resolve<scalar2dc(vec2dc const&, pscalar2dc)>(wdg),
                   sol::resolve<pscalar2dc(pscalar2dc, scalar2dc)>(wdg),
                   sol::resolve<pscalar2dc(scalar2dc, pscalar2dc)>(wdg),
                   sol::resolve<scalar2dc(trivec2dc const&, trivec2dc const&)>(wdg),
                   sol::resolve<scalar2dc(trivec2dc const&, bivec2dc const&)>(wdg),
                   sol::resolve<scalar2dc(bivec2dc const&, trivec2dc const&)>(wdg),
                   sol::resolve<pscalar2dc(trivec2dc const&, vec2dc const&)>(wdg),
                   sol::resolve<pscalar2dc(vec2dc const&, trivec2dc const&)>(wdg),
                   sol::resolve<trivec2dc(trivec2dc const&, scalar2dc)>(wdg),
                   sol::resolve<trivec2dc(scalar2dc, trivec2dc const&)>(wdg),
                   sol::resolve<pscalar2dc(bivec2dc const&, bivec2dc const&)>(wdg),
                   sol::resolve<trivec2dc(bivec2dc const&, vec2dc const&)>(wdg),
                   sol::resolve<trivec2dc(vec2dc const&, bivec2dc const&)>(wdg),
                   sol::resolve<bivec2dc(bivec2dc const&, scalar2dc)>(wdg),
                   sol::resolve<bivec2dc(scalar2dc, bivec2dc const&)>(wdg),
                   sol::resolve<bivec2dc(vec2dc const&, vec2dc const&)>(wdg),
                   sol::resolve<vec2dc(vec2dc const&, scalar2dc)>(wdg),
                   sol::resolve<vec2dc(scalar2dc, vec2dc const&)>(wdg),
                   sol::resolve<scalar2dc(scalar2dc, scalar2dc)>(wdg),
                   sol::resolve<mvec3dc(mvec3dc const&, mvec3dc const&)>(wdg),
                   sol::resolve<mvec3dc(mvec3dc const&, mvec3dc_e const&)>(wdg),
                   sol::resolve<mvec3dc(mvec3dc_e const&, mvec3dc const&)>(wdg),
                   sol::resolve<mvec3dc(mvec3dc const&, mvec3dc_u const&)>(wdg),
                   sol::resolve<mvec3dc(mvec3dc_u const&, mvec3dc const&)>(wdg),
                   sol::resolve<mvec3dc(mvec3dc const&, pscalar3dc)>(wdg),
                   sol::resolve<mvec3dc(pscalar3dc, mvec3dc const&)>(wdg),
                   sol::resolve<mvec3dc(mvec3dc const&, quadvec3dc const&)>(wdg),
                   sol::resolve<mvec3dc(quadvec3dc const&, mvec3dc const&)>(wdg),
                   sol::resolve<mvec3dc(mvec3dc const&, trivec3dc const&)>(wdg),
                   sol::resolve<mvec3dc(trivec3dc const&, mvec3dc const&)>(wdg),
                   sol::resolve<mvec3dc(mvec3dc const&, bivec3dc const&)>(wdg),
                   sol::resolve<mvec3dc(bivec3dc const&, mvec3dc const&)>(wdg),
                   sol::resolve<mvec3dc(mvec3dc const&, vec3dc const&)>(wdg),
                   sol::resolve<mvec3dc(vec3dc const&, mvec3dc const&)>(wdg),
                   sol::resolve<mvec3dc(mvec3dc const&, scalar3dc)>(wdg),
                   sol::resolve<mvec3dc(scalar3dc, mvec3dc const&)>(wdg),
                   sol::resolve<mvec3dc_e(mvec3dc_e const&, mvec3dc_e const&)>(wdg),
                   sol::resolve<mvec3dc_u(mvec3dc_e const&, mvec3dc_u const&)>(wdg),
                   sol::resolve<mvec3dc_u(mvec3dc_u const&, mvec3dc_e const&)>(wdg),
                   sol::resolve<mvec3dc_u(mvec3dc_e const&, pscalar3dc)>(wdg),
                   sol::resolve<mvec3dc_u(pscalar3dc, mvec3dc_e const&)>(wdg),
                   sol::resolve<mvec3dc_e(mvec3dc_e const&, quadvec3dc const&)>(wdg),
                   sol::resolve<mvec3dc_e(quadvec3dc const&, mvec3dc_e const&)>(wdg),
                   sol::resolve<mvec3dc_u(mvec3dc_e const&, trivec3dc const&)>(wdg),
                   sol::resolve<mvec3dc_u(trivec3dc const&, mvec3dc_e const&)>(wdg),
                   sol::resolve<mvec3dc_e(mvec3dc_e const&, bivec3dc const&)>(wdg),
                   sol::resolve<mvec3dc_e(bivec3dc const&, mvec3dc_e const&)>(wdg),
                   sol::resolve<mvec3dc_u(mvec3dc_e const&, vec3dc const&)>(wdg),
                   sol::resolve<mvec3dc_u(vec3dc const&, mvec3dc_e const&)>(wdg),
                   sol::resolve<mvec3dc_e(mvec3dc_e const&, scalar3dc)>(wdg),
                   sol::resolve<mvec3dc_e(scalar3dc, mvec3dc_e const&)>(wdg),
                   sol::resolve<mvec3dc_e(mvec3dc_u const&, mvec3dc_u const&)>(wdg),
                   sol::resolve<scalar3dc(mvec3dc_u const&, pscalar3dc)>(wdg),
                   sol::resolve<scalar3dc(pscalar3dc, mvec3dc_u const&)>(wdg),
                   sol::resolve<mvec3dc_u(mvec3dc_u const&, quadvec3dc const&)>(wdg),
                   sol::resolve<mvec3dc_u(quadvec3dc const&, mvec3dc_u const&)>(wdg),
                   sol::resolve<mvec3dc_e(mvec3dc_u const&, trivec3dc const&)>(wdg),
                   sol::resolve<mvec3dc_e(trivec3dc const&, mvec3dc_u const&)>(wdg),
                   sol::resolve<mvec3dc_u(mvec3dc_u const&, bivec3dc const&)>(wdg),
                   sol::resolve<mvec3dc_u(bivec3dc const&, mvec3dc_u const&)>(wdg),
                   sol::resolve<mvec3dc_e(mvec3dc_u const&, vec3dc const&)>(wdg),
                   sol::resolve<mvec3dc_e(vec3dc const&, mvec3dc_u const&)>(wdg),
                   sol::resolve<mvec3dc_u(mvec3dc_u const&, scalar3dc)>(wdg),
                   sol::resolve<mvec3dc_u(scalar3dc, mvec3dc_u const&)>(wdg),
                   sol::resolve<scalar3dc(pscalar3dc, pscalar3dc)>(wdg),
                   sol::resolve<scalar3dc(pscalar3dc, quadvec3dc const&)>(wdg),
                   sol::resolve<scalar3dc(quadvec3dc const&, pscalar3dc)>(wdg),
                   sol::resolve<scalar3dc(pscalar3dc, trivec3dc const&)>(wdg),
                   sol::resolve<scalar3dc(trivec3dc const&, pscalar3dc)>(wdg),
                   sol::resolve<scalar3dc(pscalar3dc, bivec3dc const&)>(wdg),
                   sol::resolve<scalar3dc(bivec3dc const&, pscalar3dc)>(wdg),
                   sol::resolve<scalar3dc(pscalar3dc, vec3dc const&)>(wdg),
                   sol::resolve<scalar3dc(vec3dc const&, pscalar3dc)>(wdg),
                   sol::resolve<pscalar3dc(pscalar3dc, scalar3dc)>(wdg),
                   sol::resolve<pscalar3dc(scalar3dc, pscalar3dc)>(wdg),
                   sol::resolve<scalar3dc(quadvec3dc const&, quadvec3dc const&)>(wdg),
                   sol::resolve<scalar3dc(quadvec3dc const&, trivec3dc const&)>(wdg),
                   sol::resolve<scalar3dc(trivec3dc const&, quadvec3dc const&)>(wdg),
                   sol::resolve<scalar3dc(quadvec3dc const&, bivec3dc const&)>(wdg),
                   sol::resolve<scalar3dc(bivec3dc const&, quadvec3dc const&)>(wdg),
                   sol::resolve<pscalar3dc(quadvec3dc const&, vec3dc const&)>(wdg),
                   sol::resolve<pscalar3dc(vec3dc const&, quadvec3dc const&)>(wdg),
                   sol::resolve<quadvec3dc(quadvec3dc const&, scalar3dc)>(wdg),
                   sol::resolve<quadvec3dc(scalar3dc, quadvec3dc const&)>(wdg),
                   sol::resolve<scalar3dc(trivec3dc const&, trivec3dc const&)>(wdg),
                   sol::resolve<pscalar3dc(trivec3dc const&, bivec3dc const&)>(wdg),
                   sol::resolve<pscalar3dc(bivec3dc const&, trivec3dc const&)>(wdg),
                   sol::resolve<quadvec3dc(trivec3dc const&, vec3dc const&)>(wdg),
                   sol::resolve<quadvec3dc(vec3dc const&, trivec3dc const&)>(wdg),
                   sol::resolve<trivec3dc(trivec3dc const&, scalar3dc)>(wdg),
                   sol::resolve<trivec3dc(scalar3dc, trivec3dc const&)>(wdg),
                   sol::resolve<quadvec3dc(bivec3dc const&, bivec3dc const&)>(wdg),
                   sol::resolve<trivec3dc(bivec3dc const&, vec3dc const&)>(wdg),
                   sol::resolve<trivec3dc(vec3dc const&, bivec3dc const&)>(wdg),
                   sol::resolve<bivec3dc(bivec3dc const&, scalar3dc)>(wdg),
                   sol::resolve<bivec3dc(scalar3dc, bivec3dc const&)>(wdg),
                   sol::resolve<bivec3dc(vec3dc const&, vec3dc const&)>(wdg),
                   sol::resolve<vec3dc(vec3dc const&, scalar3dc)>(wdg),
                   sol::resolve<vec3dc(scalar3dc, vec3dc const&)>(wdg),
                   sol::resolve<scalar3dc(scalar3dc, scalar3dc)>(wdg)));
    sta.set_function(
        "wdg", sol::overload(
                   // sta
                   sol::resolve<mvec4ds(mvec4ds const&, mvec4ds const&)>(wdg),
                   sol::resolve<mvec4ds(mvec4ds const&, mvec4ds_e const&)>(wdg),
                   sol::resolve<mvec4ds(mvec4ds_e const&, mvec4ds const&)>(wdg),
                   sol::resolve<mvec4ds(mvec4ds const&, mvec4ds_u const&)>(wdg),
                   sol::resolve<mvec4ds(mvec4ds_u const&, mvec4ds const&)>(wdg),
                   sol::resolve<pscalar4ds(mvec4ds const&, pscalar4ds)>(wdg),
                   sol::resolve<pscalar4ds(pscalar4ds, mvec4ds const&)>(wdg),
                   sol::resolve<mvec4ds(mvec4ds const&, trivec4ds const&)>(wdg),
                   sol::resolve<mvec4ds(trivec4ds const&, mvec4ds const&)>(wdg),
                   sol::resolve<mvec4ds(mvec4ds const&, bivec4ds const&)>(wdg),
                   sol::resolve<mvec4ds(bivec4ds const&, mvec4ds const&)>(wdg),
                   sol::resolve<mvec4ds(mvec4ds const&, vec4ds const&)>(wdg),
                   sol::resolve<mvec4ds(vec4ds const&, mvec4ds const&)>(wdg),
                   sol::resolve<mvec4ds(mvec4ds const&, scalar4ds)>(wdg),
                   sol::resolve<mvec4ds(scalar4ds, mvec4ds const&)>(wdg),
                   sol::resolve<mvec4ds_e(mvec4ds_e const&, mvec4ds_e const&)>(wdg),
                   sol::resolve<mvec4ds_u(mvec4ds_e const&, mvec4ds_u const&)>(wdg),
                   sol::resolve<mvec4ds_u(mvec4ds_u const&, mvec4ds_e const&)>(wdg),
                   sol::resolve<pscalar4ds(mvec4ds_e const&, pscalar4ds)>(wdg),
                   sol::resolve<pscalar4ds(pscalar4ds, mvec4ds_e const&)>(wdg),
                   sol::resolve<trivec4ds(mvec4ds_e const&, trivec4ds const&)>(wdg),
                   sol::resolve<trivec4ds(trivec4ds const&, mvec4ds_e const&)>(wdg),
                   sol::resolve<mvec4ds_e(mvec4ds_e const&, bivec4ds const&)>(wdg),
                   sol::resolve<mvec4ds_e(bivec4ds const&, mvec4ds_e const&)>(wdg),
                   sol::resolve<mvec4ds_u(mvec4ds_e const&, vec4ds const&)>(wdg),
                   sol::resolve<mvec4ds_u(vec4ds const&, mvec4ds_e const&)>(wdg),
                   sol::resolve<mvec4ds_e(mvec4ds_e const&, scalar4ds)>(wdg),
                   sol::resolve<mvec4ds_e(scalar4ds, mvec4ds_e const&)>(wdg),
                   sol::resolve<mvec4ds_e(mvec4ds_u const&, mvec4ds_u const&)>(wdg),
                   sol::resolve<scalar4ds(mvec4ds_u const&, pscalar4ds)>(wdg),
                   sol::resolve<scalar4ds(pscalar4ds, mvec4ds_u const&)>(wdg),
                   sol::resolve<pscalar4ds(mvec4ds_u const&, trivec4ds const&)>(wdg),
                   sol::resolve<pscalar4ds(trivec4ds const&, mvec4ds_u const&)>(wdg),
                   sol::resolve<trivec4ds(mvec4ds_u const&, bivec4ds const&)>(wdg),
                   sol::resolve<trivec4ds(bivec4ds const&, mvec4ds_u const&)>(wdg),
                   sol::resolve<mvec4ds_e(mvec4ds_u const&, vec4ds const&)>(wdg),
                   sol::resolve<mvec4ds_e(vec4ds const&, mvec4ds_u const&)>(wdg),
                   sol::resolve<mvec4ds_u(mvec4ds_u const&, scalar4ds)>(wdg),
                   sol::resolve<mvec4ds_u(scalar4ds, mvec4ds_u const&)>(wdg),
                   sol::resolve<scalar4ds(pscalar4ds, pscalar4ds)>(wdg),
                   sol::resolve<scalar4ds(pscalar4ds, trivec4ds const&)>(wdg),
                   sol::resolve<scalar4ds(trivec4ds const&, pscalar4ds)>(wdg),
                   sol::resolve<scalar4ds(pscalar4ds, bivec4ds const&)>(wdg),
                   sol::resolve<scalar4ds(bivec4ds const&, pscalar4ds)>(wdg),
                   sol::resolve<scalar4ds(pscalar4ds, vec4ds const&)>(wdg),
                   sol::resolve<scalar4ds(vec4ds const&, pscalar4ds)>(wdg),
                   sol::resolve<pscalar4ds(pscalar4ds, scalar4ds)>(wdg),
                   sol::resolve<pscalar4ds(scalar4ds, pscalar4ds)>(wdg),
                   sol::resolve<scalar4ds(trivec4ds const&, trivec4ds const&)>(wdg),
                   sol::resolve<scalar4ds(trivec4ds const&, bivec4ds const&)>(wdg),
                   sol::resolve<scalar4ds(bivec4ds const&, trivec4ds const&)>(wdg),
                   sol::resolve<pscalar4ds(trivec4ds const&, vec4ds const&)>(wdg),
                   sol::resolve<pscalar4ds(vec4ds const&, trivec4ds const&)>(wdg),
                   sol::resolve<trivec4ds(trivec4ds const&, scalar4ds)>(wdg),
                   sol::resolve<trivec4ds(scalar4ds, trivec4ds const&)>(wdg),
                   sol::resolve<pscalar4ds(bivec4ds const&, bivec4ds const&)>(wdg),
                   sol::resolve<trivec4ds(bivec4ds const&, vec4ds const&)>(wdg),
                   sol::resolve<trivec4ds(vec4ds const&, bivec4ds const&)>(wdg),
                   sol::resolve<bivec4ds(bivec4ds const&, scalar4ds)>(wdg),
                   sol::resolve<bivec4ds(scalar4ds, bivec4ds const&)>(wdg),
                   sol::resolve<bivec4ds(vec4ds const&, vec4ds const&)>(wdg),
                   sol::resolve<vec4ds(vec4ds const&, scalar4ds)>(wdg),
                   sol::resolve<vec4ds(scalar4ds, vec4ds const&)>(wdg),
                   sol::resolve<scalar4ds(scalar4ds, scalar4ds)>(wdg)));

    // join as convenience alias for wdg()
    ega.set_function(
        "join",
        sol::overload(sol::resolve<line2d(point2d const&, point2d const&)>(join),
                      sol::resolve<plane3d(line3d const&, point3d const&)>(join),
                      sol::resolve<plane3d(point3d const&, line3d const&)>(join),
                      sol::resolve<line3d(point3d const&, point3d const&)>(join)));
    pga.set_function("join",
                     sol::overload(
                         // join as convenience alias for pga2dp
                         sol::resolve<pscalar2dp(bivec2dp const&, vec2dp const&)>(join),
                         sol::resolve<pscalar2dp(vec2dp const&, bivec2dp const&)>(join),
                         sol::resolve<bivec2dp(vec2dp const&, vec2dp const&)>(join),
                         // join as convenience alias for pga3dp
                         sol::resolve<pscalar3dp(trivec3dp const&, vec3dp const&)>(join),
                         sol::resolve<pscalar3dp(vec3dp const&, trivec3dp const&)>(join),
                         sol::resolve<trivec3dp(bivec3dp const&, vec3dp const&)>(join),
                         sol::resolve<trivec3dp(vec3dp const&, bivec3dp const&)>(join),
                         sol::resolve<bivec3dp(vec3dp const&, vec3dp const&)>(join)));

    ////////////////////////////////////////////////////////////////////////////////
    // regressive wedge product (= outer product for complements) (rwdg)
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function("rwdg",
                     sol::overload(
                         // EGA 2D regressive wedge products
                         sol::resolve<mvec2d(mvec2d const&, mvec2d const&)>(rwdg),
                         sol::resolve<pscalar2d(pscalar2d, pscalar2d)>(rwdg),
                         sol::resolve<vec2d(pscalar2d, vec2d const&)>(rwdg),
                         sol::resolve<vec2d(vec2d const&, pscalar2d)>(rwdg),
                         sol::resolve<scalar2d(pscalar2d, scalar2d)>(rwdg),
                         sol::resolve<scalar2d(scalar2d, pscalar2d)>(rwdg),
                         sol::resolve<scalar2d(vec2d const&, vec2d const&)>(rwdg),
                         sol::resolve<scalar2d(vec2d const&, scalar2d)>(rwdg),
                         sol::resolve<scalar2d(scalar2d, vec2d const&)>(rwdg),
                         sol::resolve<scalar2d(scalar2d, scalar2d)>(rwdg),
                         // EGA 3D regressive wedge products
                         sol::resolve<mvec3d(mvec3d const&, mvec3d const&)>(rwdg),
                         sol::resolve<pscalar3d(pscalar3d, pscalar3d)>(rwdg),
                         sol::resolve<bivec3d(pscalar3d, bivec3d const&)>(rwdg),
                         sol::resolve<bivec3d(bivec3d const&, pscalar3d)>(rwdg),
                         sol::resolve<vec3d(pscalar3d, vec3d const&)>(rwdg),
                         sol::resolve<vec3d(vec3d const&, pscalar3d)>(rwdg),
                         sol::resolve<scalar3d(pscalar3d, scalar3d)>(rwdg),
                         sol::resolve<scalar3d(scalar3d, pscalar3d)>(rwdg),
                         sol::resolve<vec3d(bivec3d const&, bivec3d const&)>(rwdg),
                         sol::resolve<scalar3d(bivec3d const&, vec3d const&)>(rwdg),
                         sol::resolve<scalar3d(vec3d const&, bivec3d const&)>(rwdg),
                         sol::resolve<scalar3d(bivec3d const&, scalar3d)>(rwdg),
                         sol::resolve<scalar3d(scalar3d, bivec3d const&)>(rwdg),
                         sol::resolve<scalar3d(vec3d const&, vec3d const&)>(rwdg),
                         sol::resolve<scalar3d(vec3d const&, scalar3d)>(rwdg),
                         sol::resolve<scalar3d(scalar3d, vec3d const&)>(rwdg),
                         sol::resolve<scalar3d(scalar3d, scalar3d)>(rwdg),
                         // ega
                         sol::resolve<mvec2d(mvec2d const&, mvec2d_e const&)>(rwdg),
                         sol::resolve<mvec2d(mvec2d_e const&, mvec2d const&)>(rwdg),
                         sol::resolve<mvec2d(mvec2d const&, pscalar2d)>(rwdg),
                         sol::resolve<mvec2d(pscalar2d, mvec2d const&)>(rwdg),
                         sol::resolve<mvec2d(mvec2d const&, vec2d const&)>(rwdg),
                         sol::resolve<mvec2d(vec2d const&, mvec2d const&)>(rwdg),
                         sol::resolve<scalar2d(mvec2d const&, scalar2d)>(rwdg),
                         sol::resolve<scalar2d(scalar2d, mvec2d const&)>(rwdg),
                         sol::resolve<mvec2d_e(mvec2d_e const&, mvec2d_e const&)>(rwdg),
                         sol::resolve<mvec2d_e(mvec2d_e const&, pscalar2d)>(rwdg),
                         sol::resolve<mvec2d_e(pscalar2d, mvec2d_e const&)>(rwdg),
                         sol::resolve<vec2d(mvec2d_e const&, vec2d const&)>(rwdg),
                         sol::resolve<vec2d(vec2d const&, mvec2d_e const&)>(rwdg),
                         sol::resolve<scalar2d(mvec2d_e const&, scalar2d)>(rwdg),
                         sol::resolve<scalar2d(scalar2d, mvec2d_e const&)>(rwdg),
                         sol::resolve<mvec3d(mvec3d const&, mvec3d_e const&)>(rwdg),
                         sol::resolve<mvec3d(mvec3d_e const&, mvec3d const&)>(rwdg),
                         sol::resolve<mvec3d(mvec3d const&, mvec3d_u const&)>(rwdg),
                         sol::resolve<mvec3d(mvec3d_u const&, mvec3d const&)>(rwdg),
                         sol::resolve<mvec3d(mvec3d const&, pscalar3d)>(rwdg),
                         sol::resolve<mvec3d(pscalar3d, mvec3d const&)>(rwdg),
                         sol::resolve<mvec3d(mvec3d const&, bivec3d const&)>(rwdg),
                         sol::resolve<mvec3d(bivec3d const&, mvec3d const&)>(rwdg),
                         sol::resolve<mvec3d(mvec3d const&, vec3d const&)>(rwdg),
                         sol::resolve<mvec3d(vec3d const&, mvec3d const&)>(rwdg),
                         sol::resolve<scalar3d(mvec3d const&, scalar3d)>(rwdg),
                         sol::resolve<scalar3d(scalar3d, mvec3d const&)>(rwdg),
                         sol::resolve<vec3d(mvec3d_e const&, mvec3d_e const&)>(rwdg),
                         sol::resolve<mvec3d_e(mvec3d_e const&, mvec3d_u const&)>(rwdg),
                         sol::resolve<mvec3d_e(mvec3d_u const&, mvec3d_e const&)>(rwdg),
                         sol::resolve<mvec3d_e(mvec3d_e const&, pscalar3d)>(rwdg),
                         sol::resolve<mvec3d_e(pscalar3d, mvec3d_e const&)>(rwdg),
                         sol::resolve<vec3d(mvec3d_e const&, bivec3d const&)>(rwdg),
                         sol::resolve<vec3d(bivec3d const&, mvec3d_e const&)>(rwdg),
                         sol::resolve<scalar3d(mvec3d_e const&, vec3d const&)>(rwdg),
                         sol::resolve<scalar3d(vec3d const&, mvec3d_e const&)>(rwdg),
                         sol::resolve<scalar3d(mvec3d_e const&, scalar3d)>(rwdg),
                         sol::resolve<scalar3d(scalar3d, mvec3d_e const&)>(rwdg),
                         sol::resolve<mvec3d_u(mvec3d_u const&, mvec3d_u const&)>(rwdg),
                         sol::resolve<mvec3d_u(mvec3d_u const&, pscalar3d)>(rwdg),
                         sol::resolve<mvec3d_u(pscalar3d, mvec3d_u const&)>(rwdg),
                         sol::resolve<mvec3d_e(mvec3d_u const&, bivec3d const&)>(rwdg),
                         sol::resolve<mvec3d_e(bivec3d const&, mvec3d_u const&)>(rwdg),
                         sol::resolve<vec3d(mvec3d_u const&, vec3d const&)>(rwdg),
                         sol::resolve<vec3d(vec3d const&, mvec3d_u const&)>(rwdg),
                         sol::resolve<scalar3d(mvec3d_u const&, scalar3d)>(rwdg),
                         sol::resolve<scalar3d(scalar3d, mvec3d_u const&)>(rwdg)));
    pga.set_function(
        "rwdg", sol::overload(
                    // PGA 2DP regressive wedge products
                    sol::resolve<mvec2dp(mvec2dp const&, mvec2dp const&)>(rwdg),
                    sol::resolve<vec2dp(mvec2dp_e const&, mvec2dp_e const&)>(rwdg),
                    sol::resolve<mvec2dp_u(mvec2dp_u const&, mvec2dp_u const&)>(rwdg),
                    //
                    sol::resolve<pscalar2dp(pscalar2dp, pscalar2dp)>(rwdg),
                    sol::resolve<bivec2dp(pscalar2dp, bivec2dp const&)>(rwdg),
                    sol::resolve<bivec2dp(bivec2dp const&, pscalar2dp)>(rwdg),
                    sol::resolve<vec2dp(pscalar2dp, vec2dp const&)>(rwdg),
                    sol::resolve<vec2dp(vec2dp const&, pscalar2dp)>(rwdg),
                    sol::resolve<scalar2dp(pscalar2dp, scalar2dp)>(rwdg),
                    sol::resolve<scalar2dp(scalar2dp, pscalar2dp)>(rwdg),
                    //
                    sol::resolve<vec2dp(bivec2dp const&, bivec2dp const&)>(rwdg),
                    sol::resolve<scalar2dp(bivec2dp const&, vec2dp const&)>(rwdg),
                    sol::resolve<scalar2dp(vec2dp const&, bivec2dp const&)>(rwdg),
                    sol::resolve<scalar2dp(bivec2dp const&, scalar2dp)>(rwdg),
                    sol::resolve<scalar2dp(scalar2dp, bivec2dp const&)>(rwdg),
                    sol::resolve<scalar2dp(vec2dp const&, vec2dp const&)>(rwdg),
                    sol::resolve<scalar2dp(vec2dp const&, scalar2dp)>(rwdg),
                    sol::resolve<scalar2dp(scalar2dp, vec2dp const&)>(rwdg),
                    sol::resolve<scalar2dp(scalar2dp, scalar2dp)>(rwdg),
                    // PGA 3DP regressive wedge products
                    sol::resolve<mvec3dp(mvec3dp const&, mvec3dp const&)>(rwdg),
                    sol::resolve<mvec3dp_e(mvec3dp_e const&, mvec3dp_e const&)>(rwdg),
                    sol::resolve<mvec3dp_e(mvec3dp_u const&, mvec3dp_u const&)>(rwdg),
                    //
                    sol::resolve<pscalar3dp(pscalar3dp, pscalar3dp)>(rwdg),
                    sol::resolve<trivec3dp(pscalar3dp, trivec3dp const&)>(rwdg),
                    sol::resolve<trivec3dp(trivec3dp const&, pscalar3dp)>(rwdg),
                    sol::resolve<bivec3dp(pscalar3dp, bivec3dp const&)>(rwdg),
                    sol::resolve<bivec3dp(bivec3dp const&, pscalar3dp)>(rwdg),
                    sol::resolve<vec3dp(pscalar3dp, vec3dp const&)>(rwdg),
                    sol::resolve<vec3dp(vec3dp const&, pscalar3dp)>(rwdg),
                    sol::resolve<scalar3dp(pscalar3dp, scalar3dp)>(rwdg),
                    sol::resolve<scalar3dp(scalar3dp, pscalar3dp)>(rwdg),
                    //
                    sol::resolve<bivec3dp(trivec3dp const&, trivec3dp const&)>(rwdg),
                    sol::resolve<vec3dp(trivec3dp const&, bivec3dp const&)>(rwdg),
                    sol::resolve<vec3dp(bivec3dp const&, trivec3dp const&)>(rwdg),
                    sol::resolve<scalar3dp(trivec3dp const&, vec3dp const&)>(rwdg),
                    sol::resolve<scalar3dp(vec3dp const&, trivec3dp const&)>(rwdg),
                    sol::resolve<scalar3dp(trivec3dp const&, scalar3dp)>(rwdg),
                    sol::resolve<scalar3dp(scalar3dp, trivec3dp const&)>(rwdg),
                    sol::resolve<scalar3dp(bivec3dp const&, bivec3dp const&)>(rwdg),
                    sol::resolve<scalar3dp(bivec3dp const&, vec3dp const&)>(rwdg),
                    sol::resolve<scalar3dp(vec3dp const&, bivec3dp const&)>(rwdg),
                    sol::resolve<scalar3dp(vec3dp const&, vec3dp const&)>(rwdg),
                    sol::resolve<scalar3dp(vec3dp const&, scalar3dp)>(rwdg),
                    sol::resolve<scalar3dp(scalar3dp, vec3dp const&)>(rwdg),
                    sol::resolve<scalar3dp(scalar3dp, scalar3dp)>(rwdg),
                    // pga
                    sol::resolve<mvec2dp(mvec2dp const&, mvec2dp_e const&)>(rwdg),
                    sol::resolve<mvec2dp(mvec2dp_e const&, mvec2dp const&)>(rwdg),
                    sol::resolve<mvec2dp(mvec2dp const&, mvec2dp_u const&)>(rwdg),
                    sol::resolve<mvec2dp(mvec2dp_u const&, mvec2dp const&)>(rwdg),
                    sol::resolve<mvec2dp(mvec2dp const&, pscalar2dp)>(rwdg),
                    sol::resolve<mvec2dp(pscalar2dp, mvec2dp const&)>(rwdg),
                    sol::resolve<mvec2dp(mvec2dp const&, bivec2dp const&)>(rwdg),
                    sol::resolve<mvec2dp(bivec2dp const&, mvec2dp const&)>(rwdg),
                    sol::resolve<mvec2dp(mvec2dp const&, vec2dp const&)>(rwdg),
                    sol::resolve<mvec2dp(vec2dp const&, mvec2dp const&)>(rwdg),
                    sol::resolve<scalar2dp(mvec2dp const&, scalar2dp)>(rwdg),
                    sol::resolve<scalar2dp(scalar2dp, mvec2dp const&)>(rwdg),
                    sol::resolve<mvec2dp_e(mvec2dp_e const&, mvec2dp_u const&)>(rwdg),
                    sol::resolve<mvec2dp_e(mvec2dp_u const&, mvec2dp_e const&)>(rwdg),
                    sol::resolve<mvec2dp_e(mvec2dp_e const&, pscalar2dp)>(rwdg),
                    sol::resolve<mvec2dp_e(pscalar2dp, mvec2dp_e const&)>(rwdg),
                    sol::resolve<vec2dp(mvec2dp_e const&, bivec2dp const&)>(rwdg),
                    sol::resolve<vec2dp(bivec2dp const&, mvec2dp_e const&)>(rwdg),
                    sol::resolve<scalar2dp(mvec2dp_e const&, vec2dp const&)>(rwdg),
                    sol::resolve<scalar2dp(vec2dp const&, mvec2dp_e const&)>(rwdg),
                    sol::resolve<scalar2dp(mvec2dp_e const&, scalar2dp)>(rwdg),
                    sol::resolve<scalar2dp(scalar2dp, mvec2dp_e const&)>(rwdg),
                    sol::resolve<mvec2dp_u(mvec2dp_u const&, pscalar2dp)>(rwdg),
                    sol::resolve<mvec2dp_u(pscalar2dp, mvec2dp_u const&)>(rwdg),
                    sol::resolve<mvec2dp_e(mvec2dp_u const&, bivec2dp const&)>(rwdg),
                    sol::resolve<mvec2dp_e(bivec2dp const&, mvec2dp_u const&)>(rwdg),
                    sol::resolve<vec2dp(mvec2dp_u const&, vec2dp const&)>(rwdg),
                    sol::resolve<vec2dp(vec2dp const&, mvec2dp_u const&)>(rwdg),
                    sol::resolve<scalar2dp(mvec2dp_u const&, scalar2dp)>(rwdg),
                    sol::resolve<scalar2dp(scalar2dp, mvec2dp_u const&)>(rwdg),
                    sol::resolve<mvec3dp(mvec3dp const&, mvec3dp_e const&)>(rwdg),
                    sol::resolve<mvec3dp(mvec3dp_e const&, mvec3dp const&)>(rwdg),
                    sol::resolve<mvec3dp(mvec3dp const&, mvec3dp_u const&)>(rwdg),
                    sol::resolve<mvec3dp(mvec3dp_u const&, mvec3dp const&)>(rwdg),
                    sol::resolve<mvec3dp(mvec3dp const&, pscalar3dp)>(rwdg),
                    sol::resolve<mvec3dp(pscalar3dp, mvec3dp const&)>(rwdg),
                    sol::resolve<mvec3dp(mvec3dp const&, trivec3dp const&)>(rwdg),
                    sol::resolve<mvec3dp(trivec3dp const&, mvec3dp const&)>(rwdg),
                    sol::resolve<mvec3dp(mvec3dp const&, bivec3dp const&)>(rwdg),
                    sol::resolve<mvec3dp(bivec3dp const&, mvec3dp const&)>(rwdg),
                    sol::resolve<mvec3dp(mvec3dp const&, vec3dp const&)>(rwdg),
                    sol::resolve<mvec3dp(vec3dp const&, mvec3dp const&)>(rwdg),
                    sol::resolve<scalar3dp(mvec3dp const&, scalar3dp)>(rwdg),
                    sol::resolve<scalar3dp(scalar3dp, mvec3dp const&)>(rwdg),
                    sol::resolve<mvec3dp_u(mvec3dp_e const&, mvec3dp_u const&)>(rwdg),
                    sol::resolve<mvec3dp_u(mvec3dp_u const&, mvec3dp_e const&)>(rwdg),
                    sol::resolve<mvec3dp_e(mvec3dp_e const&, pscalar3dp)>(rwdg),
                    sol::resolve<mvec3dp_e(pscalar3dp, mvec3dp_e const&)>(rwdg),
                    sol::resolve<mvec3dp_u(mvec3dp_e const&, trivec3dp const&)>(rwdg),
                    sol::resolve<mvec3dp_u(trivec3dp const&, mvec3dp_e const&)>(rwdg),
                    sol::resolve<mvec3dp_e(mvec3dp_e const&, bivec3dp const&)>(rwdg),
                    sol::resolve<mvec3dp_e(bivec3dp const&, mvec3dp_e const&)>(rwdg),
                    sol::resolve<vec3dp(mvec3dp_e const&, vec3dp const&)>(rwdg),
                    sol::resolve<vec3dp(vec3dp const&, mvec3dp_e const&)>(rwdg),
                    sol::resolve<scalar3dp(mvec3dp_e const&, scalar3dp)>(rwdg),
                    sol::resolve<scalar3dp(scalar3dp, mvec3dp_e const&)>(rwdg),
                    sol::resolve<mvec3dp_u(mvec3dp_u const&, pscalar3dp)>(rwdg),
                    sol::resolve<mvec3dp_u(pscalar3dp, mvec3dp_u const&)>(rwdg),
                    sol::resolve<mvec3dp_e(mvec3dp_u const&, trivec3dp const&)>(rwdg),
                    sol::resolve<mvec3dp_e(trivec3dp const&, mvec3dp_u const&)>(rwdg),
                    sol::resolve<vec3dp(mvec3dp_u const&, bivec3dp const&)>(rwdg),
                    sol::resolve<vec3dp(bivec3dp const&, mvec3dp_u const&)>(rwdg),
                    sol::resolve<scalar3dp(mvec3dp_u const&, vec3dp const&)>(rwdg),
                    sol::resolve<scalar3dp(vec3dp const&, mvec3dp_u const&)>(rwdg),
                    sol::resolve<scalar3dp(mvec3dp_u const&, scalar3dp)>(rwdg),
                    sol::resolve<scalar3dp(scalar3dp, mvec3dp_u const&)>(rwdg),
                    sol::resolve<scalar3dp(bivec3dp const&, scalar3dp)>(rwdg),
                    sol::resolve<scalar3dp(scalar3dp, bivec3dp const&)>(rwdg)));
    cga.set_function(
        "rwdg", sol::overload(
                    // cga
                    sol::resolve<mvec2dc(mvec2dc const&, mvec2dc const&)>(rwdg),
                    sol::resolve<mvec2dc(mvec2dc const&, mvec2dc_e const&)>(rwdg),
                    sol::resolve<mvec2dc(mvec2dc_e const&, mvec2dc const&)>(rwdg),
                    sol::resolve<mvec2dc(mvec2dc const&, mvec2dc_u const&)>(rwdg),
                    sol::resolve<mvec2dc(mvec2dc_u const&, mvec2dc const&)>(rwdg),
                    sol::resolve<mvec2dc(mvec2dc const&, pscalar2dc)>(rwdg),
                    sol::resolve<mvec2dc(pscalar2dc, mvec2dc const&)>(rwdg),
                    sol::resolve<mvec2dc(mvec2dc const&, trivec2dc const&)>(rwdg),
                    sol::resolve<mvec2dc(trivec2dc const&, mvec2dc const&)>(rwdg),
                    sol::resolve<mvec2dc(mvec2dc const&, bivec2dc const&)>(rwdg),
                    sol::resolve<mvec2dc(bivec2dc const&, mvec2dc const&)>(rwdg),
                    sol::resolve<mvec2dc(mvec2dc const&, vec2dc const&)>(rwdg),
                    sol::resolve<mvec2dc(vec2dc const&, mvec2dc const&)>(rwdg),
                    sol::resolve<scalar2dc(mvec2dc const&, scalar2dc)>(rwdg),
                    sol::resolve<scalar2dc(scalar2dc, mvec2dc const&)>(rwdg),
                    sol::resolve<mvec2dc_e(mvec2dc_e const&, mvec2dc_e const&)>(rwdg),
                    sol::resolve<mvec2dc_u(mvec2dc_e const&, mvec2dc_u const&)>(rwdg),
                    sol::resolve<mvec2dc_u(mvec2dc_u const&, mvec2dc_e const&)>(rwdg),
                    sol::resolve<mvec2dc_e(mvec2dc_e const&, pscalar2dc)>(rwdg),
                    sol::resolve<mvec2dc_e(pscalar2dc, mvec2dc_e const&)>(rwdg),
                    sol::resolve<mvec2dc_u(mvec2dc_e const&, trivec2dc const&)>(rwdg),
                    sol::resolve<mvec2dc_u(trivec2dc const&, mvec2dc_e const&)>(rwdg),
                    sol::resolve<mvec2dc_e(mvec2dc_e const&, bivec2dc const&)>(rwdg),
                    sol::resolve<mvec2dc_e(bivec2dc const&, mvec2dc_e const&)>(rwdg),
                    sol::resolve<vec2dc(mvec2dc_e const&, vec2dc const&)>(rwdg),
                    sol::resolve<vec2dc(vec2dc const&, mvec2dc_e const&)>(rwdg),
                    sol::resolve<scalar2dc(mvec2dc_e const&, scalar2dc)>(rwdg),
                    sol::resolve<scalar2dc(scalar2dc, mvec2dc_e const&)>(rwdg),
                    sol::resolve<mvec2dc_e(mvec2dc_u const&, mvec2dc_u const&)>(rwdg),
                    sol::resolve<mvec2dc_u(mvec2dc_u const&, pscalar2dc)>(rwdg),
                    sol::resolve<mvec2dc_u(pscalar2dc, mvec2dc_u const&)>(rwdg),
                    sol::resolve<mvec2dc_e(mvec2dc_u const&, trivec2dc const&)>(rwdg),
                    sol::resolve<mvec2dc_e(trivec2dc const&, mvec2dc_u const&)>(rwdg),
                    sol::resolve<vec2dc(mvec2dc_u const&, bivec2dc const&)>(rwdg),
                    sol::resolve<vec2dc(bivec2dc const&, mvec2dc_u const&)>(rwdg),
                    sol::resolve<scalar2dc(mvec2dc_u const&, vec2dc const&)>(rwdg),
                    sol::resolve<scalar2dc(vec2dc const&, mvec2dc_u const&)>(rwdg),
                    sol::resolve<scalar2dc(mvec2dc_u const&, scalar2dc)>(rwdg),
                    sol::resolve<scalar2dc(scalar2dc, mvec2dc_u const&)>(rwdg),
                    sol::resolve<pscalar2dc(pscalar2dc, pscalar2dc)>(rwdg),
                    sol::resolve<trivec2dc(pscalar2dc, trivec2dc const&)>(rwdg),
                    sol::resolve<trivec2dc(trivec2dc const&, pscalar2dc)>(rwdg),
                    sol::resolve<bivec2dc(pscalar2dc, bivec2dc const&)>(rwdg),
                    sol::resolve<bivec2dc(bivec2dc const&, pscalar2dc)>(rwdg),
                    sol::resolve<vec2dc(pscalar2dc, vec2dc const&)>(rwdg),
                    sol::resolve<vec2dc(vec2dc const&, pscalar2dc)>(rwdg),
                    sol::resolve<scalar2dc(pscalar2dc, scalar2dc)>(rwdg),
                    sol::resolve<scalar2dc(scalar2dc, pscalar2dc)>(rwdg),
                    sol::resolve<bivec2dc(trivec2dc const&, trivec2dc const&)>(rwdg),
                    sol::resolve<vec2dc(trivec2dc const&, bivec2dc const&)>(rwdg),
                    sol::resolve<vec2dc(bivec2dc const&, trivec2dc const&)>(rwdg),
                    sol::resolve<scalar2dc(trivec2dc const&, vec2dc const&)>(rwdg),
                    sol::resolve<scalar2dc(vec2dc const&, trivec2dc const&)>(rwdg),
                    sol::resolve<scalar2dc(trivec2dc const&, scalar2dc)>(rwdg),
                    sol::resolve<scalar2dc(scalar2dc, trivec2dc const&)>(rwdg),
                    sol::resolve<scalar2dc(bivec2dc const&, bivec2dc const&)>(rwdg),
                    sol::resolve<scalar2dc(bivec2dc const&, vec2dc const&)>(rwdg),
                    sol::resolve<scalar2dc(vec2dc const&, bivec2dc const&)>(rwdg),
                    sol::resolve<scalar2dc(bivec2dc const&, scalar2dc)>(rwdg),
                    sol::resolve<scalar2dc(scalar2dc, bivec2dc const&)>(rwdg),
                    sol::resolve<scalar2dc(vec2dc const&, vec2dc const&)>(rwdg),
                    sol::resolve<scalar2dc(vec2dc const&, scalar2dc)>(rwdg),
                    sol::resolve<scalar2dc(scalar2dc, vec2dc const&)>(rwdg),
                    sol::resolve<scalar2dc(scalar2dc, scalar2dc)>(rwdg),
                    sol::resolve<mvec3dc(mvec3dc const&, mvec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc(mvec3dc const&, mvec3dc_e const&)>(rwdg),
                    sol::resolve<mvec3dc(mvec3dc_e const&, mvec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc(mvec3dc const&, mvec3dc_u const&)>(rwdg),
                    sol::resolve<mvec3dc(mvec3dc_u const&, mvec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc(mvec3dc const&, pscalar3dc)>(rwdg),
                    sol::resolve<mvec3dc(pscalar3dc, mvec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc(mvec3dc const&, quadvec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc(quadvec3dc const&, mvec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc(mvec3dc const&, trivec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc(trivec3dc const&, mvec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc(mvec3dc const&, bivec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc(bivec3dc const&, mvec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc(mvec3dc const&, vec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc(vec3dc const&, mvec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc(mvec3dc const&, scalar3dc)>(rwdg),
                    sol::resolve<mvec3dc(scalar3dc, mvec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc_u(mvec3dc_e const&, mvec3dc_e const&)>(rwdg),
                    sol::resolve<mvec3dc_e(mvec3dc_e const&, mvec3dc_u const&)>(rwdg),
                    sol::resolve<mvec3dc_e(mvec3dc_u const&, mvec3dc_e const&)>(rwdg),
                    sol::resolve<mvec3dc_e(mvec3dc_e const&, pscalar3dc)>(rwdg),
                    sol::resolve<mvec3dc_e(pscalar3dc, mvec3dc_e const&)>(rwdg),
                    sol::resolve<mvec3dc_u(mvec3dc_e const&, quadvec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc_u(quadvec3dc const&, mvec3dc_e const&)>(rwdg),
                    sol::resolve<mvec3dc_e(mvec3dc_e const&, trivec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc_e(trivec3dc const&, mvec3dc_e const&)>(rwdg),
                    sol::resolve<mvec3dc_u(mvec3dc_e const&, bivec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc_u(bivec3dc const&, mvec3dc_e const&)>(rwdg),
                    sol::resolve<mvec3dc_e(mvec3dc_e const&, vec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc_e(vec3dc const&, mvec3dc_e const&)>(rwdg),
                    sol::resolve<scalar3dc(mvec3dc_e const&, scalar3dc)>(rwdg),
                    sol::resolve<scalar3dc(scalar3dc, mvec3dc_e const&)>(rwdg),
                    sol::resolve<mvec3dc_u(mvec3dc_u const&, mvec3dc_u const&)>(rwdg),
                    sol::resolve<mvec3dc_u(mvec3dc_u const&, pscalar3dc)>(rwdg),
                    sol::resolve<mvec3dc_u(pscalar3dc, mvec3dc_u const&)>(rwdg),
                    sol::resolve<mvec3dc_e(mvec3dc_u const&, quadvec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc_e(quadvec3dc const&, mvec3dc_u const&)>(rwdg),
                    sol::resolve<mvec3dc_u(mvec3dc_u const&, trivec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc_u(trivec3dc const&, mvec3dc_u const&)>(rwdg),
                    sol::resolve<mvec3dc_e(mvec3dc_u const&, bivec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc_e(bivec3dc const&, mvec3dc_u const&)>(rwdg),
                    sol::resolve<mvec3dc_u(mvec3dc_u const&, vec3dc const&)>(rwdg),
                    sol::resolve<mvec3dc_u(vec3dc const&, mvec3dc_u const&)>(rwdg),
                    sol::resolve<mvec3dc_e(mvec3dc_u const&, scalar3dc)>(rwdg),
                    sol::resolve<mvec3dc_e(scalar3dc, mvec3dc_u const&)>(rwdg),
                    sol::resolve<pscalar3dc(pscalar3dc, pscalar3dc)>(rwdg),
                    sol::resolve<quadvec3dc(pscalar3dc, quadvec3dc const&)>(rwdg),
                    sol::resolve<quadvec3dc(quadvec3dc const&, pscalar3dc)>(rwdg),
                    sol::resolve<trivec3dc(pscalar3dc, trivec3dc const&)>(rwdg),
                    sol::resolve<trivec3dc(trivec3dc const&, pscalar3dc)>(rwdg),
                    sol::resolve<bivec3dc(pscalar3dc, bivec3dc const&)>(rwdg),
                    sol::resolve<bivec3dc(bivec3dc const&, pscalar3dc)>(rwdg),
                    sol::resolve<vec3dc(pscalar3dc, vec3dc const&)>(rwdg),
                    sol::resolve<vec3dc(vec3dc const&, pscalar3dc)>(rwdg),
                    sol::resolve<scalar3dc(pscalar3dc, scalar3dc)>(rwdg),
                    sol::resolve<scalar3dc(scalar3dc, pscalar3dc)>(rwdg),
                    sol::resolve<trivec3dc(quadvec3dc const&, quadvec3dc const&)>(rwdg),
                    sol::resolve<bivec3dc(quadvec3dc const&, trivec3dc const&)>(rwdg),
                    sol::resolve<bivec3dc(trivec3dc const&, quadvec3dc const&)>(rwdg),
                    sol::resolve<vec3dc(quadvec3dc const&, bivec3dc const&)>(rwdg),
                    sol::resolve<vec3dc(bivec3dc const&, quadvec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(quadvec3dc const&, vec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(vec3dc const&, quadvec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(quadvec3dc const&, scalar3dc)>(rwdg),
                    sol::resolve<scalar3dc(scalar3dc, quadvec3dc const&)>(rwdg),
                    sol::resolve<vec3dc(trivec3dc const&, trivec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(trivec3dc const&, bivec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(bivec3dc const&, trivec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(trivec3dc const&, vec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(vec3dc const&, trivec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(trivec3dc const&, scalar3dc)>(rwdg),
                    sol::resolve<scalar3dc(scalar3dc, trivec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(bivec3dc const&, bivec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(bivec3dc const&, vec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(vec3dc const&, bivec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(bivec3dc const&, scalar3dc)>(rwdg),
                    sol::resolve<scalar3dc(scalar3dc, bivec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(vec3dc const&, vec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(vec3dc const&, scalar3dc)>(rwdg),
                    sol::resolve<scalar3dc(scalar3dc, vec3dc const&)>(rwdg),
                    sol::resolve<scalar3dc(scalar3dc, scalar3dc)>(rwdg)));
    sta.set_function(
        "rwdg", sol::overload(
                    // sta
                    sol::resolve<mvec4ds(mvec4ds const&, mvec4ds const&)>(rwdg),
                    sol::resolve<mvec4ds(mvec4ds const&, mvec4ds_e const&)>(rwdg),
                    sol::resolve<mvec4ds(mvec4ds_e const&, mvec4ds const&)>(rwdg),
                    sol::resolve<mvec4ds(mvec4ds const&, mvec4ds_u const&)>(rwdg),
                    sol::resolve<mvec4ds(mvec4ds_u const&, mvec4ds const&)>(rwdg),
                    sol::resolve<mvec4ds(mvec4ds const&, pscalar4ds)>(rwdg),
                    sol::resolve<mvec4ds(pscalar4ds, mvec4ds const&)>(rwdg),
                    sol::resolve<mvec4ds(mvec4ds const&, trivec4ds const&)>(rwdg),
                    sol::resolve<mvec4ds(trivec4ds const&, mvec4ds const&)>(rwdg),
                    sol::resolve<mvec4ds(mvec4ds const&, bivec4ds const&)>(rwdg),
                    sol::resolve<mvec4ds(bivec4ds const&, mvec4ds const&)>(rwdg),
                    sol::resolve<mvec4ds(mvec4ds const&, vec4ds const&)>(rwdg),
                    sol::resolve<mvec4ds(vec4ds const&, mvec4ds const&)>(rwdg),
                    sol::resolve<scalar4ds(mvec4ds const&, scalar4ds)>(rwdg),
                    sol::resolve<scalar4ds(scalar4ds, mvec4ds const&)>(rwdg),
                    sol::resolve<mvec4ds_e(mvec4ds_e const&, mvec4ds_e const&)>(rwdg),
                    sol::resolve<mvec4ds_u(mvec4ds_e const&, mvec4ds_u const&)>(rwdg),
                    sol::resolve<mvec4ds_u(mvec4ds_u const&, mvec4ds_e const&)>(rwdg),
                    sol::resolve<mvec4ds_e(mvec4ds_e const&, pscalar4ds)>(rwdg),
                    sol::resolve<mvec4ds_e(pscalar4ds, mvec4ds_e const&)>(rwdg),
                    sol::resolve<mvec4ds_u(mvec4ds_e const&, trivec4ds const&)>(rwdg),
                    sol::resolve<mvec4ds_u(trivec4ds const&, mvec4ds_e const&)>(rwdg),
                    sol::resolve<mvec4ds_e(mvec4ds_e const&, bivec4ds const&)>(rwdg),
                    sol::resolve<mvec4ds_e(bivec4ds const&, mvec4ds_e const&)>(rwdg),
                    sol::resolve<vec4ds(mvec4ds_e const&, vec4ds const&)>(rwdg),
                    sol::resolve<vec4ds(vec4ds const&, mvec4ds_e const&)>(rwdg),
                    sol::resolve<scalar4ds(mvec4ds_e const&, scalar4ds)>(rwdg),
                    sol::resolve<scalar4ds(scalar4ds, mvec4ds_e const&)>(rwdg),
                    sol::resolve<mvec4ds_e(mvec4ds_u const&, mvec4ds_u const&)>(rwdg),
                    sol::resolve<mvec4ds_u(mvec4ds_u const&, pscalar4ds)>(rwdg),
                    sol::resolve<mvec4ds_u(pscalar4ds, mvec4ds_u const&)>(rwdg),
                    sol::resolve<mvec4ds_e(mvec4ds_u const&, trivec4ds const&)>(rwdg),
                    sol::resolve<mvec4ds_e(trivec4ds const&, mvec4ds_u const&)>(rwdg),
                    sol::resolve<vec4ds(mvec4ds_u const&, bivec4ds const&)>(rwdg),
                    sol::resolve<vec4ds(bivec4ds const&, mvec4ds_u const&)>(rwdg),
                    sol::resolve<scalar4ds(mvec4ds_u const&, vec4ds const&)>(rwdg),
                    sol::resolve<scalar4ds(vec4ds const&, mvec4ds_u const&)>(rwdg),
                    sol::resolve<scalar4ds(mvec4ds_u const&, scalar4ds)>(rwdg),
                    sol::resolve<scalar4ds(scalar4ds, mvec4ds_u const&)>(rwdg),
                    sol::resolve<pscalar4ds(pscalar4ds, pscalar4ds)>(rwdg),
                    sol::resolve<trivec4ds(pscalar4ds, trivec4ds const&)>(rwdg),
                    sol::resolve<trivec4ds(trivec4ds const&, pscalar4ds)>(rwdg),
                    sol::resolve<bivec4ds(pscalar4ds, bivec4ds const&)>(rwdg),
                    sol::resolve<bivec4ds(bivec4ds const&, pscalar4ds)>(rwdg),
                    sol::resolve<vec4ds(pscalar4ds, vec4ds const&)>(rwdg),
                    sol::resolve<vec4ds(vec4ds const&, pscalar4ds)>(rwdg),
                    sol::resolve<scalar4ds(pscalar4ds, scalar4ds)>(rwdg),
                    sol::resolve<scalar4ds(scalar4ds, pscalar4ds)>(rwdg),
                    sol::resolve<bivec4ds(trivec4ds const&, trivec4ds const&)>(rwdg),
                    sol::resolve<vec4ds(trivec4ds const&, bivec4ds const&)>(rwdg),
                    sol::resolve<vec4ds(bivec4ds const&, trivec4ds const&)>(rwdg),
                    sol::resolve<scalar4ds(trivec4ds const&, vec4ds const&)>(rwdg),
                    sol::resolve<scalar4ds(vec4ds const&, trivec4ds const&)>(rwdg),
                    sol::resolve<scalar4ds(trivec4ds const&, scalar4ds)>(rwdg),
                    sol::resolve<scalar4ds(scalar4ds, trivec4ds const&)>(rwdg),
                    sol::resolve<scalar4ds(bivec4ds const&, bivec4ds const&)>(rwdg),
                    sol::resolve<scalar4ds(bivec4ds const&, vec4ds const&)>(rwdg),
                    sol::resolve<scalar4ds(vec4ds const&, bivec4ds const&)>(rwdg),
                    sol::resolve<scalar4ds(bivec4ds const&, scalar4ds)>(rwdg),
                    sol::resolve<scalar4ds(scalar4ds, bivec4ds const&)>(rwdg),
                    sol::resolve<scalar4ds(vec4ds const&, vec4ds const&)>(rwdg),
                    sol::resolve<scalar4ds(vec4ds const&, scalar4ds)>(rwdg),
                    sol::resolve<scalar4ds(scalar4ds, vec4ds const&)>(rwdg),
                    sol::resolve<scalar4ds(scalar4ds, scalar4ds)>(rwdg)));

    // meet as convenience alias for rwdg()
    ega.set_function(
        "meet",
        sol::overload(sol::resolve<line3d(plane3d const&, plane3d const&)>(meet)));
    pga.set_function("meet",
                     sol::overload(
                         // PGA 2DP
                         sol::resolve<vec2dp(bivec2dp const&, bivec2dp const&)>(meet),
                         sol::resolve<vec2dp(line2d const&, line2d const&)>(meet),
                         // PGA 3DP
                         sol::resolve<bivec3dp(trivec3dp const&, trivec3dp const&)>(meet),
                         sol::resolve<vec3dp(trivec3dp const&, bivec3dp const&)>(meet),
                         sol::resolve<vec3dp(bivec3dp const&, trivec3dp const&)>(meet),
                         sol::resolve<vec3dp(plane3d const&, line3d const&)>(meet),
                         sol::resolve<vec3dp(line3d const&, plane3d const&)>(meet)));

    ////////////////////////////////////////////////////////////////////////////////
    // other products (inner, fat_dot, cmt, cross)
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function("cmt",
                     sol::overload(
                         // 2D commutator operations
                         sol::resolve<mvec2d(mvec2d const&, mvec2d const&)>(cmt),
                         sol::resolve<vec2d(pscalar2d, vec2d const&)>(cmt),
                         sol::resolve<vec2d(vec2d const&, pscalar2d)>(cmt),
                         sol::resolve<pscalar2d(vec2d const&, vec2d const&)>(cmt),
                         // 3D commutator operations
                         sol::resolve<mvec3d(mvec3d const&, mvec3d const&)>(cmt),
                         sol::resolve<bivec3d(bivec3d const&, bivec3d const&)>(cmt),
                         sol::resolve<vec3d(bivec3d const&, vec3d const&)>(cmt),
                         sol::resolve<vec3d(vec3d const&, bivec3d const&)>(cmt),
                         sol::resolve<bivec3d(vec3d const&, vec3d const&)>(cmt)));
    pga.set_function("cmt",
                     sol::overload(
                         // PGA 2DP commutator operations
                         sol::resolve<mvec2dp(mvec2dp const&, mvec2dp const&)>(cmt),
                         sol::resolve<bivec2dp(bivec2dp const&, bivec2dp const&)>(cmt),
                         sol::resolve<vec2dp(bivec2dp const&, vec2dp const&)>(cmt),
                         sol::resolve<vec2dp(vec2dp const&, bivec2dp const&)>(cmt),
                         sol::resolve<bivec2dp(vec2dp const&, vec2dp const&)>(cmt),
                         // PGA 3DP commutator operations
                         sol::resolve<mvec3dp(mvec3dp const&, mvec3dp const&)>(cmt),
                         sol::resolve<bivec3dp(trivec3dp const&, trivec3dp const&)>(cmt),
                         sol::resolve<trivec3dp(trivec3dp const&, bivec3dp const&)>(cmt),
                         sol::resolve<trivec3dp(bivec3dp const&, trivec3dp const&)>(cmt),
                         sol::resolve<pscalar3dp(trivec3dp const&, vec3dp const&)>(cmt),
                         sol::resolve<pscalar3dp(vec3dp const&, trivec3dp const&)>(cmt),
                         sol::resolve<bivec3dp(bivec3dp const&, bivec3dp const&)>(cmt),
                         sol::resolve<vec3dp(bivec3dp const&, vec3dp const&)>(cmt),
                         sol::resolve<vec3dp(vec3dp const&, bivec3dp const&)>(cmt),
                         sol::resolve<bivec3dp(vec3dp const&, vec3dp const&)>(cmt),
                         // pga
                         sol::resolve<vec3dp(pscalar3dp, trivec3dp const&)>(cmt),
                         sol::resolve<vec3dp(trivec3dp const&, pscalar3dp)>(cmt),
                         sol::resolve<trivec3dp(pscalar3dp, vec3dp const&)>(cmt),
                         sol::resolve<trivec3dp(vec3dp const&, pscalar3dp)>(cmt)));
    cga.set_function(
        "cmt", sol::overload(
                   // cga
                   sol::resolve<mvec2dc(mvec2dc const&, mvec2dc const&)>(cmt),
                   sol::resolve<scalar2dc(pscalar2dc, pscalar2dc)>(cmt),
                   sol::resolve<vec2dc(pscalar2dc, trivec2dc const&)>(cmt),
                   sol::resolve<vec2dc(trivec2dc const&, pscalar2dc)>(cmt),
                   sol::resolve<scalar2dc(pscalar2dc, bivec2dc const&)>(cmt),
                   sol::resolve<scalar2dc(bivec2dc const&, pscalar2dc)>(cmt),
                   sol::resolve<trivec2dc(pscalar2dc, vec2dc const&)>(cmt),
                   sol::resolve<trivec2dc(vec2dc const&, pscalar2dc)>(cmt),
                   sol::resolve<pscalar2dc(pscalar2dc, scalar2dc)>(cmt),
                   sol::resolve<pscalar2dc(scalar2dc, pscalar2dc)>(cmt),
                   sol::resolve<bivec2dc(trivec2dc const&, trivec2dc const&)>(cmt),
                   sol::resolve<trivec2dc(trivec2dc const&, bivec2dc const&)>(cmt),
                   sol::resolve<trivec2dc(bivec2dc const&, trivec2dc const&)>(cmt),
                   sol::resolve<pscalar2dc(trivec2dc const&, vec2dc const&)>(cmt),
                   sol::resolve<pscalar2dc(vec2dc const&, trivec2dc const&)>(cmt),
                   sol::resolve<scalar2dc(trivec2dc const&, scalar2dc)>(cmt),
                   sol::resolve<scalar2dc(scalar2dc, trivec2dc const&)>(cmt),
                   sol::resolve<bivec2dc(bivec2dc const&, bivec2dc const&)>(cmt),
                   sol::resolve<vec2dc(bivec2dc const&, vec2dc const&)>(cmt),
                   sol::resolve<vec2dc(vec2dc const&, bivec2dc const&)>(cmt),
                   sol::resolve<scalar2dc(bivec2dc const&, scalar2dc)>(cmt),
                   sol::resolve<scalar2dc(scalar2dc, bivec2dc const&)>(cmt),
                   sol::resolve<bivec2dc(vec2dc const&, vec2dc const&)>(cmt),
                   sol::resolve<scalar2dc(vec2dc const&, scalar2dc)>(cmt),
                   sol::resolve<scalar2dc(scalar2dc, vec2dc const&)>(cmt),
                   sol::resolve<scalar2dc(scalar2dc, scalar2dc)>(cmt),
                   sol::resolve<mvec3dc(mvec3dc const&, mvec3dc const&)>(cmt),
                   sol::resolve<scalar3dc(pscalar3dc, pscalar3dc)>(cmt),
                   sol::resolve<scalar3dc(pscalar3dc, quadvec3dc const&)>(cmt),
                   sol::resolve<scalar3dc(quadvec3dc const&, pscalar3dc)>(cmt),
                   sol::resolve<scalar3dc(pscalar3dc, trivec3dc const&)>(cmt),
                   sol::resolve<scalar3dc(trivec3dc const&, pscalar3dc)>(cmt),
                   sol::resolve<scalar3dc(pscalar3dc, bivec3dc const&)>(cmt),
                   sol::resolve<scalar3dc(bivec3dc const&, pscalar3dc)>(cmt),
                   sol::resolve<scalar3dc(pscalar3dc, vec3dc const&)>(cmt),
                   sol::resolve<scalar3dc(vec3dc const&, pscalar3dc)>(cmt),
                   sol::resolve<scalar3dc(pscalar3dc, scalar3dc)>(cmt),
                   sol::resolve<scalar3dc(scalar3dc, pscalar3dc)>(cmt),
                   sol::resolve<bivec3dc(quadvec3dc const&, quadvec3dc const&)>(cmt),
                   sol::resolve<vec3dc(quadvec3dc const&, trivec3dc const&)>(cmt),
                   sol::resolve<vec3dc(trivec3dc const&, quadvec3dc const&)>(cmt),
                   sol::resolve<quadvec3dc(quadvec3dc const&, bivec3dc const&)>(cmt),
                   sol::resolve<quadvec3dc(bivec3dc const&, quadvec3dc const&)>(cmt),
                   sol::resolve<trivec3dc(quadvec3dc const&, vec3dc const&)>(cmt),
                   sol::resolve<trivec3dc(vec3dc const&, quadvec3dc const&)>(cmt),
                   sol::resolve<scalar3dc(quadvec3dc const&, scalar3dc)>(cmt),
                   sol::resolve<scalar3dc(scalar3dc, quadvec3dc const&)>(cmt),
                   sol::resolve<bivec3dc(trivec3dc const&, trivec3dc const&)>(cmt),
                   sol::resolve<trivec3dc(trivec3dc const&, bivec3dc const&)>(cmt),
                   sol::resolve<trivec3dc(bivec3dc const&, trivec3dc const&)>(cmt),
                   sol::resolve<quadvec3dc(trivec3dc const&, vec3dc const&)>(cmt),
                   sol::resolve<quadvec3dc(vec3dc const&, trivec3dc const&)>(cmt),
                   sol::resolve<scalar3dc(trivec3dc const&, scalar3dc)>(cmt),
                   sol::resolve<scalar3dc(scalar3dc, trivec3dc const&)>(cmt),
                   sol::resolve<bivec3dc(bivec3dc const&, bivec3dc const&)>(cmt),
                   sol::resolve<vec3dc(bivec3dc const&, vec3dc const&)>(cmt),
                   sol::resolve<vec3dc(vec3dc const&, bivec3dc const&)>(cmt),
                   sol::resolve<scalar3dc(bivec3dc const&, scalar3dc)>(cmt),
                   sol::resolve<scalar3dc(scalar3dc, bivec3dc const&)>(cmt),
                   sol::resolve<bivec3dc(vec3dc const&, vec3dc const&)>(cmt),
                   sol::resolve<scalar3dc(vec3dc const&, scalar3dc)>(cmt),
                   sol::resolve<scalar3dc(scalar3dc, vec3dc const&)>(cmt),
                   sol::resolve<scalar3dc(scalar3dc, scalar3dc)>(cmt)));
    sta.set_function("cmt",
                     sol::overload(
                         // sta
                         sol::resolve<mvec4ds(mvec4ds const&, mvec4ds const&)>(cmt),
                         sol::resolve<scalar4ds(pscalar4ds, pscalar4ds)>(cmt),
                         sol::resolve<vec4ds(pscalar4ds, trivec4ds const&)>(cmt),
                         sol::resolve<vec4ds(trivec4ds const&, pscalar4ds)>(cmt),
                         sol::resolve<scalar4ds(pscalar4ds, bivec4ds const&)>(cmt),
                         sol::resolve<scalar4ds(bivec4ds const&, pscalar4ds)>(cmt),
                         sol::resolve<trivec4ds(pscalar4ds, vec4ds const&)>(cmt),
                         sol::resolve<trivec4ds(vec4ds const&, pscalar4ds)>(cmt),
                         sol::resolve<pscalar4ds(pscalar4ds, scalar4ds)>(cmt),
                         sol::resolve<pscalar4ds(scalar4ds, pscalar4ds)>(cmt),
                         sol::resolve<bivec4ds(trivec4ds const&, trivec4ds const&)>(cmt),
                         sol::resolve<trivec4ds(trivec4ds const&, bivec4ds const&)>(cmt),
                         sol::resolve<trivec4ds(bivec4ds const&, trivec4ds const&)>(cmt),
                         sol::resolve<pscalar4ds(trivec4ds const&, vec4ds const&)>(cmt),
                         sol::resolve<pscalar4ds(vec4ds const&, trivec4ds const&)>(cmt),
                         sol::resolve<scalar4ds(trivec4ds const&, scalar4ds)>(cmt),
                         sol::resolve<scalar4ds(scalar4ds, trivec4ds const&)>(cmt),
                         sol::resolve<bivec4ds(bivec4ds const&, bivec4ds const&)>(cmt),
                         sol::resolve<vec4ds(bivec4ds const&, vec4ds const&)>(cmt),
                         sol::resolve<vec4ds(vec4ds const&, bivec4ds const&)>(cmt),
                         sol::resolve<scalar4ds(bivec4ds const&, scalar4ds)>(cmt),
                         sol::resolve<scalar4ds(scalar4ds, bivec4ds const&)>(cmt),
                         sol::resolve<bivec4ds(vec4ds const&, vec4ds const&)>(cmt),
                         sol::resolve<scalar4ds(vec4ds const&, scalar4ds)>(cmt),
                         sol::resolve<scalar4ds(scalar4ds, vec4ds const&)>(cmt),
                         sol::resolve<scalar4ds(scalar4ds, scalar4ds)>(cmt)));

    ega.set_function("cross", sol::resolve<vec3d(vec3d const&, vec3d const&)>(cross));

    ////////////////////////////////////////////////////////////////////////////////
    // attitude and support for pga
    ////////////////////////////////////////////////////////////////////////////////

    pga.set_function("att", sol::overload(
                                // PGA 2DP attitude
                                sol::resolve<scalar2dp(vec2dp const&)>(att),
                                sol::resolve<vec2dp(bivec2dp const&)>(att),
                                sol::resolve<bivec2dp(pscalar2dp)>(att),
                                // PGA 3DP attitude
                                sol::resolve<scalar3dp(vec3dp const&)>(att),
                                sol::resolve<vec3dp(bivec3dp const&)>(att),
                                sol::resolve<bivec3dp(trivec3dp const&)>(att),
                                sol::resolve<trivec3dp(pscalar3dp)>(att)));
    cga.set_function("att", sol::overload(
                                // cga
                                sol::resolve<scalar2dc(vec2dc const&)>(att),
                                sol::resolve<vec2dc(bivec2dc const&)>(att),
                                sol::resolve<bivec2dc(trivec2dc const&)>(att),
                                sol::resolve<scalar3dc(vec3dc const&)>(att),
                                sol::resolve<vec3dc(bivec3dc const&)>(att),
                                sol::resolve<bivec3dc(trivec3dc const&)>(att),
                                sol::resolve<trivec3dc(quadvec3dc const&)>(att)));

    pga.set_function("sup", sol::overload(
                                // PGA 2DP support
                                sol::resolve<vec2dp(bivec2dp const&)>(sup),
                                // PGA 3DP support
                                sol::resolve<vec3dp(bivec3dp const&)>(sup),
                                sol::resolve<vec3dp(trivec3dp const&)>(sup)));

    // the Euclidean (ega) content of a pga object -- the return trip of the lift, which
    // is a ctor (vec3dp(v, 1) for a point, vec3dp(v, 0) for a direction). WHICH part
    // comes back is decided by the RETURN TYPE, so each name needs no argument beyond
    // the object: a line's to_vec3d is its direction and its to_bivec3d its moment; a
    // plane's to_vec3d its normal and its to_scalar3d its offset. to_vec3d(vec3dp) asks
    // about the weight the way try_unitize does -- a point gives its position, an ideal
    // vector its direction.
    pga.set_function("to_vec2d",
                     sol::overload(sol::resolve<vec2d(vec2dp const&)>(to_vec2d),
                                   sol::resolve<vec2d(bivec2dp const&)>(to_vec2d)));
    pga.set_function("to_pscalar2d",
                     sol::resolve<pscalar2d(bivec2dp const&)>(to_pscalar2d));
    pga.set_function("to_vec3d",
                     sol::overload(sol::resolve<vec3d(vec3dp const&)>(to_vec3d),
                                   sol::resolve<vec3d(bivec3dp const&)>(to_vec3d),
                                   sol::resolve<vec3d(trivec3dp const&)>(to_vec3d)));
    pga.set_function("to_bivec3d", sol::resolve<bivec3d(bivec3dp const&)>(to_bivec3d));
    pga.set_function("to_scalar3d",
                     sol::resolve<scalar3d(trivec3dp const&)>(to_scalar3d));

    ////////////////////////////////////////////////////////////////////////////////
    // projections, antiprojections and distances
    //
    // These are declared in the library as fully generic forwarding templates
    // (decltype(auto) f(arg1&&, arg2&&)), so sol::resolve has no overload to pick and
    // each instantiation is named by a lambda instead -- one per meaningful grade pair,
    // with gr(a) < gr(b) for a projection and gr(a) > gr(b) for an antiprojection.
    //
    // They used to be reimplemented in the Lua prelude below, and that reimplementation
    // had drifted: it divided by an IDEAL target's weight, where the library divides only
    // above safe_epsilon^2 (detail::by_weight_sq), and it carried no blade-target check,
    // so a projection onto a non-blade returned a plausible wrong answer instead of
    // throwing. Binding the library function makes both impossible.
    ////////////////////////////////////////////////////////////////////////////////

    pga.set_function("ortho_proj2dp",
                     sol::overload([](vec2dp const& a, bivec2dp const& b) {
                         return ortho_proj2dp(a, b);
                     }));
    pga.set_function("central_proj2dp",
                     sol::overload([](vec2dp const& a, bivec2dp const& b) {
                         return central_proj2dp(a, b);
                     }));
    pga.set_function("ortho_antiproj2dp",
                     sol::overload([](bivec2dp const& a, vec2dp const& b) {
                         return ortho_antiproj2dp(a, b);
                     }));
    pga.set_function("central_antiproj2dp",
                     sol::overload([](bivec2dp const& a, vec2dp const& b) {
                         return central_antiproj2dp(a, b);
                     }));

    pga.set_function(
        "ortho_proj3dp",
        sol::overload(
            [](vec3dp const& a, bivec3dp const& b) { return ortho_proj3dp(a, b); },
            [](vec3dp const& a, trivec3dp const& b) { return ortho_proj3dp(a, b); },
            [](bivec3dp const& a, trivec3dp const& b) { return ortho_proj3dp(a, b); }));
    pga.set_function(
        "central_proj3dp",
        sol::overload(
            [](vec3dp const& a, bivec3dp const& b) { return central_proj3dp(a, b); },
            [](vec3dp const& a, trivec3dp const& b) { return central_proj3dp(a, b); },
            [](bivec3dp const& a, trivec3dp const& b) { return central_proj3dp(a, b); }));
    pga.set_function(
        "ortho_antiproj3dp",
        sol::overload(
            [](bivec3dp const& a, vec3dp const& b) { return ortho_antiproj3dp(a, b); },
            [](trivec3dp const& a, vec3dp const& b) { return ortho_antiproj3dp(a, b); },
            [](trivec3dp const& a, bivec3dp const& b) {
                return ortho_antiproj3dp(a, b);
            }));
    pga.set_function(
        "central_antiproj3dp",
        sol::overload(
            [](bivec3dp const& a, vec3dp const& b) { return central_antiproj3dp(a, b); },
            [](trivec3dp const& a, vec3dp const& b) { return central_antiproj3dp(a, b); },
            [](trivec3dp const& a, bivec3dp const& b) {
                return central_antiproj3dp(a, b);
            }));

    // the same operation in ega3d (one higher-grade target below the pseudoscalar) and
    // in sta4ds; the metric dual replaces the weight dual there
    ega.set_function("ortho_proj3d", sol::overload([](vec3d const& a, bivec3d const& b) {
                         return hd::ga::ega::ortho_proj3d(a, b);
                     }));
    sta.set_function("ortho_proj4ds", sol::overload(
                                          [](vec4ds const& a, bivec4ds const& b) {
                                              return hd::ga::sta::ortho_proj4ds(a, b);
                                          },
                                          [](vec4ds const& a, trivec4ds const& b) {
                                              return hd::ga::sta::ortho_proj4ds(a, b);
                                          },
                                          [](bivec4ds const& a, trivec4ds const& b) {
                                              return hd::ga::sta::ortho_proj4ds(a, b);
                                          }));

    // the euclidean distance as a homogeneous magnitude. The library dispatches on the
    // grade sum with if constexpr; the pairs whose sum exceeds the pseudoscalar (line to
    // line in 2dp, line to plane and plane to plane in 3dp) have no expression there and
    // so no binding here either
    pga.set_function(
        "dist2dp",
        sol::overload([](vec2dp const& a, vec2dp const& b) { return dist2dp(a, b); },
                      [](vec2dp const& a, bivec2dp const& b) { return dist2dp(a, b); },
                      [](bivec2dp const& a, vec2dp const& b) { return dist2dp(a, b); }));
    pga.set_function(
        "dist3dp",
        sol::overload([](vec3dp const& a, vec3dp const& b) { return dist3dp(a, b); },
                      [](vec3dp const& a, bivec3dp const& b) { return dist3dp(a, b); },
                      [](vec3dp const& a, trivec3dp const& b) { return dist3dp(a, b); },
                      [](bivec3dp const& a, vec3dp const& b) { return dist3dp(a, b); },
                      [](bivec3dp const& a, bivec3dp const& b) { return dist3dp(a, b); },
                      [](trivec3dp const& a, vec3dp const& b) { return dist3dp(a, b); }));

    // distances of bounded objects: two segments, and a point or a segment from a
    // convex region given by its faces -- a table of lines (2dp) or planes (3dp), as
    // box_faces returns it. The segment form reports where and on which face through
    // out-parameters in C++; here it returns (distance, t, face), the face counted
    // from 1 as Lua counts.
    pga.set_function(
        "segment_distance",
        sol::overload(sol::resolve<value_t(vec2dp const&, vec2dp const&, vec2dp const&,
                                           vec2dp const&)>(segment_distance),
                      sol::resolve<value_t(vec3dp const&, vec3dp const&, vec3dp const&,
                                           vec3dp const&)>(segment_distance)));
    pga.set_function(
        "box_faces",
        sol::overload(
            [](value_t dx, value_t dy, vec2dp const& centre) {
                auto const f = box_faces(dx, dy, centre);
                return sol::as_table(std::vector<bivec2dp>(f.begin(), f.end()));
            },
            [](value_t dx, value_t dy, value_t dz, vec3dp const& centre) {
                auto const f = box_faces(dx, dy, dz, centre);
                return sol::as_table(std::vector<trivec3dp>(f.begin(), f.end()));
            }));
    auto faces_of = [](sol::table const& t, auto proto) {
        std::vector<decltype(proto)> v;
        v.reserve(t.size());
        for (size_t i = 1; i <= t.size(); ++i)
            v.push_back(t.get<decltype(proto)>(i));
        return v;
    };
    pga.set_function("convex_distance",
                     sol::overload(
                         [=](sol::table const& t, vec2dp const& P) {
                             return convex_distance(faces_of(t, bivec2dp{}), P);
                         },
                         [=](sol::table const& t, vec3dp const& P) {
                             return convex_distance(faces_of(t, trivec3dp{}), P);
                         },
                         [=](sol::table const& t, vec2dp const& A, vec2dp const& B) {
                             value_t where = 0.0;
                             size_t face = 0;
                             value_t const d = convex_distance(faces_of(t, bivec2dp{}), A,
                                                               B, &where, &face);
                             return std::make_tuple(d, where, face + 1);
                         },
                         [=](sol::table const& t, vec3dp const& A, vec3dp const& B) {
                             value_t where = 0.0;
                             size_t face = 0;
                             value_t const d = convex_distance(faces_of(t, trivec3dp{}),
                                                               A, B, &where, &face);
                             return std::make_tuple(d, where, face + 1);
                         }));

    // try_unitize reports whether it divided through a trailing bool* out-parameter,
    // which has no place in a Lua signature; here it returns the pair (object, unitized),
    // Lua's own idiom for a result plus a status. The projections' documentation points
    // at it: a result may legitimately be ideal, and unitize() would refuse that.
    pga.set_function("try_unitize", sol::overload(
                                        [](vec2dp const& v) {
                                            bool u = false;
                                            auto const r = try_unitize(v, &u);
                                            return std::make_tuple(r, u);
                                        },
                                        [](bivec2dp const& B) {
                                            bool u = false;
                                            auto const r = try_unitize(B, &u);
                                            return std::make_tuple(r, u);
                                        },
                                        [](vec3dp const& v) {
                                            bool u = false;
                                            auto const r = try_unitize(v, &u);
                                            return std::make_tuple(r, u);
                                        },
                                        [](bivec3dp const& B) {
                                            bool u = false;
                                            auto const r = try_unitize(B, &u);
                                            return std::make_tuple(r, u);
                                        },
                                        [](trivec3dp const& t) {
                                            bool u = false;
                                            auto const r = try_unitize(t, &u);
                                            return std::make_tuple(r, u);
                                        }));

    ////////////////////////////////////////////////////////////////////////////////
    // angles and rotations
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function("angle",
                     sol::overload(
                         // EGA angle functions
                         sol::resolve<value_t(vec2d const&, vec2d const&)>(angle),
                         sol::resolve<value_t(vec3d const&, vec3d const&)>(angle),
                         sol::resolve<value_t(bivec3d const&, bivec3d const&)>(angle),
                         sol::resolve<value_t(vec3d const&, bivec3d const&)>(angle),
                         sol::resolve<value_t(bivec3d const&, vec3d const&)>(angle)));
    pga.set_function(
        "angle", sol::overload(
                     // PGA angle functions
                     sol::resolve<value_t(vec2dp const&, vec2dp const&)>(angle),
                     sol::resolve<value_t(bivec2dp const&, bivec2dp const&)>(angle),
                     sol::resolve<value_t(vec3dp const&, vec3dp const&)>(angle),
                     sol::resolve<value_t(bivec3dp const&, bivec3dp const&)>(angle),
                     sol::resolve<value_t(trivec3dp const&, bivec3dp const&)>(angle),
                     sol::resolve<value_t(bivec3dp const&, trivec3dp const&)>(angle),
                     sol::resolve<value_t(trivec3dp const&, trivec3dp const&)>(angle)));
    sta.set_function("angle",
                     sol::overload(
                         // sta
                         sol::resolve<value_t(vec4ds const&, vec4ds const&)>(angle)));

    ega.set_function("angle_to_re", sol::resolve<value_t(mvec2d_e const&)>(angle_to_re));

    ega.set_function("exp",
                     sol::overload(sol::resolve<mvec2d_e(pscalar2d, value_t)>(exp),
                                   sol::resolve<mvec3d_e(bivec3d const&, value_t)>(exp),
                                   // ega
                                   sol::resolve<mvec2d_e(pscalar2d)>(exp),
                                   sol::resolve<mvec2d(mvec2d const&)>(exp),
                                   sol::resolve<mvec3d_e(bivec3d const&)>(exp),
                                   sol::resolve<mvec3d(pscalar3d)>(exp),
                                   sol::resolve<mvec3d(mvec3d const&)>(exp)));
    sta.set_function("exp", sol::overload(
                                // sta
                                sol::resolve<mvec4ds_e(bivec4ds const&)>(exp),
                                // sta
                                sol::resolve<mvec4ds_e(pscalar4ds)>(exp)));

    ega.set_function(
        "get_rotor",
        sol::overload(sol::resolve<mvec2d_e(pscalar2d, value_t)>(get_rotor),
                      sol::resolve<mvec3d_e(bivec3d const&, value_t)>(get_rotor)));

    // the Euler angles of an ega3d rotor and back: proper Euler angles (ZYZ) and yaw,
    // pitch, roll (ZYX); the angles come as a table of three numbers
    ega.set_function("euler_zyz",
                     sol::resolve<std::array<value_t, 3>(mvec3d_e const&)>(euler_zyz));
    ega.set_function("euler_zyx",
                     sol::resolve<std::array<value_t, 3>(mvec3d_e const&)>(euler_zyx));
    ega.set_function(
        "rotor_from_euler_zyz",
        sol::resolve<mvec3d_e(value_t, value_t, value_t)>(rotor_from_euler_zyz));
    ega.set_function(
        "rotor_from_euler_zyx",
        sol::resolve<mvec3d_e(value_t, value_t, value_t)>(rotor_from_euler_zyx));
    sta.set_function("get_rotor",
                     sol::overload(
                         // sta
                         sol::resolve<mvec4ds_e(bivec4ds const&, value_t)>(get_rotor)));

    ega.set_function(
        "rotate",
        sol::overload(sol::resolve<vec2d(vec2d const&, mvec2d_e const&)>(rotate),
                      sol::resolve<mvec2d(mvec2d const&, mvec2d_e const&)>(rotate),
                      sol::resolve<vec3d(vec3d const&, mvec3d_e const&)>(rotate),
                      sol::resolve<bivec3d(bivec3d const&, mvec3d_e const&)>(rotate),
                      sol::resolve<mvec3d(mvec3d const&, mvec3d_e const&)>(rotate)));

    // PGA motor functions (analogue to EGA get_rotor)
    pga.set_function(
        "get_motor",
        sol::overload(
            // PGA 2DP motor functions
            sol::resolve<mvec2dp_u(vec2dp const&, value_t)>(get_motor),
            sol::resolve<mvec2dp_u(vec2dp const&)>(get_motor),
            // PGA 3DP motor functions
            sol::resolve<mvec3dp_e(bivec3dp const&, value_t)>(get_motor),
            sol::resolve<mvec3dp_e(vec3dp const&)>(get_motor),
            // pga
            sol::resolve<mvec2dp_u(vector2d const&)>(get_motor),
            sol::resolve<mvec3dp_e(vector3d const&)>(get_motor),
            sol::resolve<mvec3dp_e(bivec3dp const&, value_t, value_t)>(get_motor)));

    pga.set_function(
        "get_motor_from_lines",
        sol::resolve<mvec2dp_u(bivec2dp const&, bivec2dp const&)>(get_motor_from_lines));

    pga.set_function("get_motor_from_planes",
                     sol::resolve<mvec3dp_e(trivec3dp const&, trivec3dp const&)>(
                         get_motor_from_planes));

    // PGA movement functions (analogue to EGA rotate)
    pga.set_function(
        "move2dp",
        sol::overload(
            sol::resolve<vec2dp(vec2dp const&, mvec2dp_u const&)>(move2dp),
            sol::resolve<bivec2dp(bivec2dp const&, mvec2dp_u const&)>(move2dp),
            // pga
            sol::resolve<mvec2dp_u(mvec2dp_u const&, mvec2dp_u const&)>(move2dp),
            sol::resolve<mvec2dp(mvec2dp const&, mvec2dp_u const&)>(move2dp)));

    pga.set_function(
        "move3dp",
        sol::overload(
            sol::resolve<vec3dp(vec3dp const&, mvec3dp_e const&)>(move3dp),
            sol::resolve<bivec3dp(bivec3dp const&, mvec3dp_e const&)>(move3dp),
            sol::resolve<trivec3dp(trivec3dp const&, mvec3dp_e const&)>(move3dp),
            // pga
            sol::resolve<mvec3dp_e(mvec3dp_e const&, mvec3dp_e const&)>(move3dp),
            sol::resolve<mvec3dp(mvec3dp const&, mvec3dp_e const&)>(move3dp)));

    ////////////////////////////////////////////////////////////////////////////////
    // dualization operations
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function("dual", sol::overload(sol::resolve<scalar3d(pscalar3d)>(dual),
                                           sol::resolve<vec3d(bivec3d const&)>(dual),
                                           sol::resolve<bivec3d(vec3d const&)>(dual),
                                           sol::resolve<pscalar3d(scalar3d)>(dual),
                                           sol::resolve<mvec3d_u(mvec3d_e const&)>(dual),
                                           sol::resolve<mvec3d_e(mvec3d_u const&)>(dual),
                                           sol::resolve<mvec3d(mvec3d const&)>(dual)));
    cga.set_function("dual", sol::overload(
                                 // cga
                                 sol::resolve<pscalar3dc(scalar3dc)>(dual),
                                 sol::resolve<quadvec3dc(vec3dc const&)>(dual),
                                 sol::resolve<trivec3dc(bivec3dc const&)>(dual),
                                 sol::resolve<bivec3dc(trivec3dc const&)>(dual),
                                 sol::resolve<vec3dc(quadvec3dc const&)>(dual),
                                 sol::resolve<scalar3dc(pscalar3dc)>(dual),
                                 sol::resolve<mvec3dc_u(mvec3dc_e const&)>(dual),
                                 sol::resolve<mvec3dc_e(mvec3dc_u const&)>(dual),
                                 sol::resolve<mvec3dc(mvec3dc const&)>(dual)));

    ega.set_function("l_dual",
                     sol::overload(sol::resolve<scalar2d(pscalar2d)>(l_dual),
                                   sol::resolve<vec2d(vec2d const&)>(l_dual),
                                   sol::resolve<pscalar2d(scalar2d)>(l_dual),
                                   sol::resolve<mvec2d_e(mvec2d_e const&)>(l_dual),
                                   sol::resolve<mvec2d(mvec2d const&)>(l_dual)));
    cga.set_function("l_dual", sol::overload(
                                   // cga
                                   sol::resolve<pscalar2dc(scalar2dc)>(l_dual),
                                   sol::resolve<trivec2dc(vec2dc const&)>(l_dual),
                                   sol::resolve<bivec2dc(bivec2dc const&)>(l_dual),
                                   sol::resolve<vec2dc(trivec2dc const&)>(l_dual),
                                   sol::resolve<scalar2dc(pscalar2dc)>(l_dual),
                                   sol::resolve<mvec2dc_e(mvec2dc_e const&)>(l_dual),
                                   sol::resolve<mvec2dc_u(mvec2dc_u const&)>(l_dual),
                                   sol::resolve<mvec2dc(mvec2dc const&)>(l_dual)));
    sta.set_function("l_dual", sol::overload(
                                   // sta
                                   sol::resolve<pscalar4ds(scalar4ds)>(l_dual),
                                   sol::resolve<trivec4ds(vec4ds const&)>(l_dual),
                                   sol::resolve<bivec4ds(bivec4ds const&)>(l_dual),
                                   sol::resolve<vec4ds(trivec4ds const&)>(l_dual),
                                   sol::resolve<scalar4ds(pscalar4ds)>(l_dual),
                                   sol::resolve<mvec4ds_e(mvec4ds_e const&)>(l_dual),
                                   sol::resolve<mvec4ds_u(mvec4ds_u const&)>(l_dual),
                                   sol::resolve<mvec4ds(mvec4ds const&)>(l_dual)));

    ega.set_function("r_dual",
                     sol::overload(sol::resolve<scalar2d(pscalar2d)>(r_dual),
                                   sol::resolve<vec2d(vec2d const&)>(r_dual),
                                   sol::resolve<pscalar2d(scalar2d)>(r_dual),
                                   sol::resolve<mvec2d_e(mvec2d_e const&)>(r_dual),
                                   sol::resolve<mvec2d(mvec2d const&)>(r_dual)));
    cga.set_function("r_dual", sol::overload(
                                   // cga
                                   sol::resolve<pscalar2dc(scalar2dc)>(r_dual),
                                   sol::resolve<trivec2dc(vec2dc const&)>(r_dual),
                                   sol::resolve<bivec2dc(bivec2dc const&)>(r_dual),
                                   sol::resolve<vec2dc(trivec2dc const&)>(r_dual),
                                   sol::resolve<scalar2dc(pscalar2dc)>(r_dual),
                                   sol::resolve<mvec2dc_e(mvec2dc_e const&)>(r_dual),
                                   sol::resolve<mvec2dc_u(mvec2dc_u const&)>(r_dual),
                                   sol::resolve<mvec2dc(mvec2dc const&)>(r_dual)));
    sta.set_function("r_dual", sol::overload(
                                   // sta
                                   sol::resolve<pscalar4ds(scalar4ds)>(r_dual),
                                   sol::resolve<trivec4ds(vec4ds const&)>(r_dual),
                                   sol::resolve<bivec4ds(bivec4ds const&)>(r_dual),
                                   sol::resolve<vec4ds(trivec4ds const&)>(r_dual),
                                   sol::resolve<scalar4ds(pscalar4ds)>(r_dual),
                                   sol::resolve<mvec4ds_e(mvec4ds_e const&)>(r_dual),
                                   sol::resolve<mvec4ds_u(mvec4ds_u const&)>(r_dual),
                                   sol::resolve<mvec4ds(mvec4ds const&)>(r_dual)));

    // the un-duals: the inverse of the dual of the same handedness (sta4ds: below)
    ega.set_function("l_undual",
                     sol::overload(sol::resolve<scalar2d(pscalar2d)>(l_undual),
                                   sol::resolve<vec2d(vec2d const&)>(l_undual),
                                   sol::resolve<pscalar2d(scalar2d)>(l_undual),
                                   sol::resolve<mvec2d_e(mvec2d_e const&)>(l_undual),
                                   sol::resolve<mvec2d(mvec2d const&)>(l_undual)));
    ega.set_function("r_undual",
                     sol::overload(sol::resolve<scalar2d(pscalar2d)>(r_undual),
                                   sol::resolve<vec2d(vec2d const&)>(r_undual),
                                   sol::resolve<pscalar2d(scalar2d)>(r_undual),
                                   sol::resolve<mvec2d_e(mvec2d_e const&)>(r_undual),
                                   sol::resolve<mvec2d(mvec2d const&)>(r_undual)));
    ega.set_function("undual",
                     sol::overload(sol::resolve<scalar3d(pscalar3d)>(undual),
                                   sol::resolve<vec3d(bivec3d const&)>(undual),
                                   sol::resolve<bivec3d(vec3d const&)>(undual),
                                   sol::resolve<pscalar3d(scalar3d)>(undual),
                                   sol::resolve<mvec3d_u(mvec3d_e const&)>(undual),
                                   sol::resolve<mvec3d_e(mvec3d_u const&)>(undual),
                                   sol::resolve<mvec3d(mvec3d const&)>(undual)));
    cga.set_function("l_undual", sol::overload(
                                     // cga
                                     sol::resolve<pscalar2dc(scalar2dc)>(l_undual),
                                     sol::resolve<trivec2dc(vec2dc const&)>(l_undual),
                                     sol::resolve<bivec2dc(bivec2dc const&)>(l_undual),
                                     sol::resolve<vec2dc(trivec2dc const&)>(l_undual),
                                     sol::resolve<scalar2dc(pscalar2dc)>(l_undual),
                                     sol::resolve<mvec2dc_e(mvec2dc_e const&)>(l_undual),
                                     sol::resolve<mvec2dc_u(mvec2dc_u const&)>(l_undual),
                                     sol::resolve<mvec2dc(mvec2dc const&)>(l_undual)));
    cga.set_function("r_undual", sol::overload(
                                     // cga
                                     sol::resolve<pscalar2dc(scalar2dc)>(r_undual),
                                     sol::resolve<trivec2dc(vec2dc const&)>(r_undual),
                                     sol::resolve<bivec2dc(bivec2dc const&)>(r_undual),
                                     sol::resolve<vec2dc(trivec2dc const&)>(r_undual),
                                     sol::resolve<scalar2dc(pscalar2dc)>(r_undual),
                                     sol::resolve<mvec2dc_e(mvec2dc_e const&)>(r_undual),
                                     sol::resolve<mvec2dc_u(mvec2dc_u const&)>(r_undual),
                                     sol::resolve<mvec2dc(mvec2dc const&)>(r_undual)));
    cga.set_function("undual", sol::overload(
                                   // cga
                                   sol::resolve<pscalar3dc(scalar3dc)>(undual),
                                   sol::resolve<quadvec3dc(vec3dc const&)>(undual),
                                   sol::resolve<trivec3dc(bivec3dc const&)>(undual),
                                   sol::resolve<bivec3dc(trivec3dc const&)>(undual),
                                   sol::resolve<vec3dc(quadvec3dc const&)>(undual),
                                   sol::resolve<scalar3dc(pscalar3dc)>(undual),
                                   sol::resolve<mvec3dc_u(mvec3dc_e const&)>(undual),
                                   sol::resolve<mvec3dc_e(mvec3dc_u const&)>(undual),
                                   sol::resolve<mvec3dc(mvec3dc const&)>(undual)));

    ////////////////////////////////////////////////////////////////////////////////
    // complement operations
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function("r_cmpl", sol::overload(
                                   // EGA 2D r_cmpl functions
                                   sol::resolve<pscalar2d(scalar2d)>(r_cmpl),
                                   sol::resolve<vec2d(vec2d const&)>(r_cmpl),
                                   sol::resolve<scalar2d(pscalar2d)>(r_cmpl),
                                   sol::resolve<mvec2d_e(mvec2d_e const&)>(r_cmpl),
                                   sol::resolve<mvec2d(mvec2d const&)>(r_cmpl)));
    pga.set_function("r_cmpl", sol::overload(
                                   // PGA 3DP r_cmpl functions (8 total)
                                   sol::resolve<pscalar3dp(scalar3dp)>(r_cmpl),
                                   sol::resolve<trivec3dp(vec3dp const&)>(r_cmpl),
                                   sol::resolve<bivec3dp(bivec3dp const&)>(r_cmpl),
                                   sol::resolve<vec3dp(trivec3dp const&)>(r_cmpl),
                                   sol::resolve<scalar3dp(pscalar3dp)>(r_cmpl),
                                   sol::resolve<mvec3dp_u(mvec3dp_u const&)>(r_cmpl),
                                   sol::resolve<mvec3dp_e(mvec3dp_e const&)>(r_cmpl),
                                   sol::resolve<mvec3dp(mvec3dp const&)>(r_cmpl)));
    cga.set_function("r_cmpl", sol::overload(
                                   // cga
                                   sol::resolve<pscalar2dc(scalar2dc)>(r_cmpl),
                                   sol::resolve<trivec2dc(vec2dc const&)>(r_cmpl),
                                   sol::resolve<bivec2dc(bivec2dc const&)>(r_cmpl),
                                   sol::resolve<vec2dc(trivec2dc const&)>(r_cmpl),
                                   sol::resolve<scalar2dc(pscalar2dc)>(r_cmpl),
                                   sol::resolve<mvec2dc_e(mvec2dc_e const&)>(r_cmpl),
                                   sol::resolve<mvec2dc_u(mvec2dc_u const&)>(r_cmpl),
                                   sol::resolve<mvec2dc(mvec2dc const&)>(r_cmpl)));
    sta.set_function("r_cmpl", sol::overload(
                                   // sta
                                   sol::resolve<pscalar4ds(scalar4ds)>(r_cmpl),
                                   sol::resolve<trivec4ds(vec4ds const&)>(r_cmpl),
                                   sol::resolve<bivec4ds(bivec4ds const&)>(r_cmpl),
                                   sol::resolve<vec4ds(trivec4ds const&)>(r_cmpl),
                                   sol::resolve<scalar4ds(pscalar4ds)>(r_cmpl),
                                   sol::resolve<mvec4ds_u(mvec4ds_u const&)>(r_cmpl),
                                   sol::resolve<mvec4ds_e(mvec4ds_e const&)>(r_cmpl),
                                   sol::resolve<mvec4ds(mvec4ds const&)>(r_cmpl)));

    ega.set_function("l_cmpl", sol::overload(
                                   // EGA 2D l_cmpl functions
                                   sol::resolve<pscalar2d(scalar2d)>(l_cmpl),
                                   sol::resolve<vec2d(vec2d const&)>(l_cmpl),
                                   sol::resolve<scalar2d(pscalar2d)>(l_cmpl),
                                   sol::resolve<mvec2d_e(mvec2d_e const&)>(l_cmpl),
                                   sol::resolve<mvec2d(mvec2d const&)>(l_cmpl)));
    pga.set_function("l_cmpl", sol::overload(
                                   // PGA 3DP l_cmpl functions (8 total)
                                   sol::resolve<pscalar3dp(scalar3dp)>(l_cmpl),
                                   sol::resolve<trivec3dp(vec3dp const&)>(l_cmpl),
                                   sol::resolve<bivec3dp(bivec3dp const&)>(l_cmpl),
                                   sol::resolve<vec3dp(trivec3dp const&)>(l_cmpl),
                                   sol::resolve<scalar3dp(pscalar3dp)>(l_cmpl),
                                   sol::resolve<mvec3dp_u(mvec3dp_u const&)>(l_cmpl),
                                   sol::resolve<mvec3dp_e(mvec3dp_e const&)>(l_cmpl),
                                   sol::resolve<mvec3dp(mvec3dp const&)>(l_cmpl)));
    cga.set_function("l_cmpl", sol::overload(
                                   // cga
                                   sol::resolve<pscalar2dc(scalar2dc)>(l_cmpl),
                                   sol::resolve<trivec2dc(vec2dc const&)>(l_cmpl),
                                   sol::resolve<bivec2dc(bivec2dc const&)>(l_cmpl),
                                   sol::resolve<vec2dc(trivec2dc const&)>(l_cmpl),
                                   sol::resolve<scalar2dc(pscalar2dc)>(l_cmpl),
                                   sol::resolve<mvec2dc_e(mvec2dc_e const&)>(l_cmpl),
                                   sol::resolve<mvec2dc_u(mvec2dc_u const&)>(l_cmpl),
                                   sol::resolve<mvec2dc(mvec2dc const&)>(l_cmpl)));
    sta.set_function("l_cmpl", sol::overload(
                                   // sta
                                   sol::resolve<pscalar4ds(scalar4ds)>(l_cmpl),
                                   sol::resolve<trivec4ds(vec4ds const&)>(l_cmpl),
                                   sol::resolve<bivec4ds(bivec4ds const&)>(l_cmpl),
                                   sol::resolve<vec4ds(trivec4ds const&)>(l_cmpl),
                                   sol::resolve<scalar4ds(pscalar4ds)>(l_cmpl),
                                   sol::resolve<mvec4ds_u(mvec4ds_u const&)>(l_cmpl),
                                   sol::resolve<mvec4ds_e(mvec4ds_e const&)>(l_cmpl),
                                   sol::resolve<mvec4ds(mvec4ds const&)>(l_cmpl)));

    ega.set_function("cmpl", sol::overload(
                                 // EGA 3D cmpl functions
                                 sol::resolve<pscalar3d(scalar3d)>(cmpl),
                                 sol::resolve<bivec3d(vec3d const&)>(cmpl),
                                 sol::resolve<vec3d(bivec3d const&)>(cmpl),
                                 sol::resolve<scalar3d(pscalar3d)>(cmpl),
                                 sol::resolve<mvec3d_u(mvec3d_e const&)>(cmpl),
                                 sol::resolve<mvec3d_e(mvec3d_u const&)>(cmpl),
                                 sol::resolve<mvec3d(mvec3d const&)>(cmpl)));
    pga.set_function("cmpl", sol::overload(
                                 // PGA 2DP cmpl functions (7 total)
                                 sol::resolve<pscalar2dp(scalar2dp)>(cmpl),
                                 sol::resolve<bivec2dp(vec2dp const&)>(cmpl),
                                 sol::resolve<vec2dp(bivec2dp const&)>(cmpl),
                                 sol::resolve<scalar2dp(pscalar2dp)>(cmpl),
                                 sol::resolve<mvec2dp_u(mvec2dp_e const&)>(cmpl),
                                 sol::resolve<mvec2dp_e(mvec2dp_u const&)>(cmpl),
                                 sol::resolve<mvec2dp(mvec2dp const&)>(cmpl)));
    cga.set_function("cmpl", sol::overload(
                                 // cga
                                 sol::resolve<pscalar3dc(scalar3dc)>(cmpl),
                                 sol::resolve<quadvec3dc(vec3dc const&)>(cmpl),
                                 sol::resolve<trivec3dc(bivec3dc const&)>(cmpl),
                                 sol::resolve<bivec3dc(trivec3dc const&)>(cmpl),
                                 sol::resolve<vec3dc(quadvec3dc const&)>(cmpl),
                                 sol::resolve<scalar3dc(pscalar3dc)>(cmpl),
                                 sol::resolve<mvec3dc_u(mvec3dc_e const&)>(cmpl),
                                 sol::resolve<mvec3dc_e(mvec3dc_u const&)>(cmpl),
                                 sol::resolve<mvec3dc(mvec3dc const&)>(cmpl)));

    ////////////////////////////////////////////////////////////////////////////////
    // projections, rejections and reflections
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function(
        "project_onto",
        sol::overload(
            // EGA projection functions
            sol::resolve<vec2d(vec2d const&, vec2d const&)>(project_onto),
            sol::resolve<vec3d(vec3d const&, vec3d const&)>(project_onto),
            sol::resolve<vec3d(vec3d const&, bivec3d const&)>(project_onto),
            sol::resolve<bivec3d(bivec3d const&, bivec3d const&)>(project_onto)));
    pga.set_function(
        "project_onto",
        sol::overload(
            // PGA 2DP projection functions
            sol::resolve<vec2dp(vec2dp const&, vec2dp const&)>(project_onto),
            sol::resolve<vec2dp(vec2dp const&, bivec2dp const&)>(project_onto),
            // PGA 3DP projection functions
            sol::resolve<vec3dp(vec3dp const&, vec3dp const&)>(project_onto),
            sol::resolve<vec3dp(vec3dp const&, bivec3dp const&)>(project_onto),
            sol::resolve<vec3dp(vec3dp const&, trivec3dp const&)>(project_onto),
            // pga
            sol::resolve<bivec3dp(bivec3dp const&, trivec3dp const&)>(project_onto)));
    sta.set_function(
        "project_onto",
        sol::overload(
            // sta
            sol::resolve<vec4ds(vec4ds const&, vec4ds const&)>(project_onto),
            sol::resolve<vec4ds(vec4ds const&, bivec4ds const&)>(project_onto),
            sol::resolve<vec4ds(vec4ds const&, trivec4ds const&)>(project_onto),
            sol::resolve<bivec4ds(bivec4ds const&, trivec4ds const&)>(project_onto)));

    ega.set_function(
        "reject_from",
        sol::overload(
            // EGA rejection functions
            sol::resolve<vec2d(vec2d const&, vec2d const&)>(reject_from),
            sol::resolve<vec3d(vec3d const&, vec3d const&)>(reject_from),
            sol::resolve<vec3d(vec3d const&, bivec3d const&)>(reject_from),
            sol::resolve<bivec3d(bivec3d const&, bivec3d const&)>(reject_from)));
    pga.set_function(
        "reject_from",
        sol::overload(
            // PGA 2DP rejection functions
            sol::resolve<vec2dp(vec2dp const&, vec2dp const&)>(reject_from),
            sol::resolve<vec2dp(vec2dp const&, bivec2dp const&)>(reject_from),
            // PGA 3DP rejection functions
            sol::resolve<vec3dp(vec3dp const&, vec3dp const&)>(reject_from),
            sol::resolve<vec3dp(vec3dp const&, bivec3dp const&)>(reject_from),
            sol::resolve<vec3dp(vec3dp const&, trivec3dp const&)>(reject_from),
            sol::resolve<bivec3dp(bivec3dp const&, trivec3dp const&)>(reject_from)));
    sta.set_function(
        "reject_from",
        sol::overload(
            // sta
            sol::resolve<vec4ds(vec4ds const&, vec4ds const&)>(reject_from),
            sol::resolve<vec4ds(vec4ds const&, bivec4ds const&)>(reject_from),
            sol::resolve<vec4ds(vec4ds const&, trivec4ds const&)>(reject_from),
            sol::resolve<bivec4ds(bivec4ds const&, trivec4ds const&)>(reject_from)));

    ega.set_function(
        "reflect_on",
        sol::overload(
            // EGA 2D reflection functions
            sol::resolve<vec2d(vec2d const&, vec2d const&)>(reflect_on),
            // EGA 3D reflection functions
            sol::resolve<vec3d(vec3d const&, vec3d const&)>(reflect_on),
            sol::resolve<vec3d(vec3d const&, bivec3d const&)>(reflect_on),
            sol::resolve<bivec3d(bivec3d const&, bivec3d const&)>(reflect_on)));
    pga.set_function(
        "reflect_on",
        sol::overload(
            // PGA 2DP reflection functions
            sol::resolve<vec2dp(vec2dp const&, bivec2dp const&)>(reflect_on),
            sol::resolve<bivec2dp(bivec2dp const&, bivec2dp const&)>(reflect_on),
            // PGA 3DP reflection functions
            sol::resolve<vec3dp(vec3dp const&, trivec3dp const&)>(reflect_on),
            sol::resolve<bivec3dp(bivec3dp const&, trivec3dp const&)>(reflect_on),
            sol::resolve<trivec3dp(trivec3dp const&, trivec3dp const&)>(reflect_on)));
    sta.set_function(
        "reflect_on",
        sol::overload(
            // sta
            sol::resolve<vec4ds(vec4ds const&, vec4ds const&)>(reflect_on),
            sol::resolve<vec4ds(vec4ds const&, trivec4ds const&)>(reflect_on),
            sol::resolve<vec4ds(vec4ds const&, bivec4ds const&)>(reflect_on),
            sol::resolve<bivec4ds(bivec4ds const&, bivec4ds const&)>(reflect_on)));

    ega.set_function(
        "reflect_on_vec",
        sol::overload(sol::resolve<vec2d(vec2d const&, vec2d const&)>(reflect_on_vec),
                      sol::resolve<vec3d(vec3d const&, vec3d const&)>(reflect_on_vec)));
    sta.set_function(
        "reflect_on_vec",
        sol::overload(
            // sta
            sol::resolve<vec4ds(vec4ds const&, vec4ds const&)>(reflect_on_vec)));

    ////////////////////////////////////////////////////////////////////////////////
    // testing for congruence
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function(
        "is_congruent",
        sol::overload(
            // EGA 2D congruence (with explicit tolerance)
            sol::resolve<bool(scalar2d, scalar2d, value_t)>(is_congruent),
            sol::resolve<bool(vec2d const&, vec2d const&, value_t)>(is_congruent),
            sol::resolve<bool(pscalar2d, pscalar2d, value_t)>(is_congruent),
            // EGA 2D congruence (with default tolerance)
            [](scalar2d a, scalar2d b) { return is_congruent(a, b); },
            [](vec2d const& a, vec2d const& b) { return is_congruent(a, b); },
            [](pscalar2d a, pscalar2d b) { return is_congruent(a, b); },
            // EGA 3D congruence (with explicit tolerance)
            sol::resolve<bool(scalar3d, scalar3d, value_t)>(is_congruent),
            sol::resolve<bool(vec3d const&, vec3d const&, value_t)>(is_congruent),
            sol::resolve<bool(bivec3d const&, bivec3d const&, value_t)>(is_congruent),
            sol::resolve<bool(pscalar3d, pscalar3d, value_t)>(is_congruent),
            // EGA 3D congruence (with default tolerance)
            [](scalar3d a, scalar3d b) { return is_congruent(a, b); },
            [](vec3d const& a, vec3d const& b) { return is_congruent(a, b); },
            [](bivec3d const& a, bivec3d const& b) { return is_congruent(a, b); },
            [](pscalar3d a, pscalar3d b) { return is_congruent(a, b); }));
    // is a pga3dp bivector a line at all? (Pluecker condition; 3d has no such question)
    pga.set_function(
        "is_simple",
        sol::overload([](bivec3dp const& B) { return is_simple(B); },
                      sol::resolve<bool(bivec3dp const&, value_t)>(is_simple)));

    pga.set_function(
        "is_congruent",
        sol::overload(
            // PGA 2DP congruence (with explicit tolerance)
            sol::resolve<bool(scalar2dp, scalar2dp, value_t)>(is_congruent),
            sol::resolve<bool(vec2dp const&, vec2dp const&, value_t)>(is_congruent),
            sol::resolve<bool(bivec2dp const&, bivec2dp const&, value_t)>(is_congruent),
            sol::resolve<bool(pscalar2dp, pscalar2dp, value_t)>(is_congruent),
            // PGA 2DP congruence (with default tolerance)
            [](scalar2dp a, scalar2dp b) { return is_congruent(a, b); },
            [](vec2dp const& a, vec2dp const& b) { return is_congruent(a, b); },
            [](bivec2dp const& a, bivec2dp const& b) { return is_congruent(a, b); },
            [](pscalar2dp a, pscalar2dp b) { return is_congruent(a, b); },
            // PGA 3DP congruence (with explicit tolerance)
            sol::resolve<bool(scalar3dp, scalar3dp, value_t)>(is_congruent),
            sol::resolve<bool(vec3dp const&, vec3dp const&, value_t)>(is_congruent),
            sol::resolve<bool(bivec3dp const&, bivec3dp const&, value_t)>(is_congruent),
            sol::resolve<bool(trivec3dp const&, trivec3dp const&, value_t)>(is_congruent),
            sol::resolve<bool(pscalar3dp, pscalar3dp, value_t)>(is_congruent),
            // PGA 3DP congruence (with default tolerance)
            [](scalar3dp a, scalar3dp b) { return is_congruent(a, b); },
            [](vec3dp const& a, vec3dp const& b) { return is_congruent(a, b); },
            [](bivec3dp const& a, bivec3dp const& b) { return is_congruent(a, b); },
            [](trivec3dp const& a, trivec3dp const& b) { return is_congruent(a, b); },
            [](pscalar3dp a, pscalar3dp b) { return is_congruent(a, b); }));
    cga.set_function(
        "is_congruent",
        sol::overload(
            // cga
            sol::resolve<bool(scalar2dc, scalar2dc, value_t)>(is_congruent),
            sol::resolve<bool(vec2dc const&, vec2dc const&, value_t)>(is_congruent),
            sol::resolve<bool(bivec2dc const&, bivec2dc const&, value_t)>(is_congruent),
            sol::resolve<bool(trivec2dc const&, trivec2dc const&, value_t)>(is_congruent),
            sol::resolve<bool(pscalar2dc, pscalar2dc, value_t)>(is_congruent),
            sol::resolve<bool(scalar3dc, scalar3dc, value_t)>(is_congruent),
            sol::resolve<bool(vec3dc const&, vec3dc const&, value_t)>(is_congruent),
            sol::resolve<bool(bivec3dc const&, bivec3dc const&, value_t)>(is_congruent),
            sol::resolve<bool(trivec3dc const&, trivec3dc const&, value_t)>(is_congruent),
            sol::resolve<bool(quadvec3dc const&, quadvec3dc const&, value_t)>(
                is_congruent),
            sol::resolve<bool(pscalar3dc, pscalar3dc, value_t)>(is_congruent)));
    sta.set_function(
        "is_congruent",
        sol::overload(
            // sta
            sol::resolve<bool(scalar4ds, scalar4ds, value_t)>(is_congruent),
            sol::resolve<bool(vec4ds const&, vec4ds const&, value_t)>(is_congruent),
            sol::resolve<bool(bivec4ds const&, bivec4ds const&, value_t)>(is_congruent),
            sol::resolve<bool(trivec4ds const&, trivec4ds const&, value_t)>(is_congruent),
            sol::resolve<bool(pscalar4ds, pscalar4ds, value_t)>(is_congruent)));

    ////////////////////////////////////////////////////////////////////////////////
    // common helper functions for scripting in lua
    ////////////////////////////////////////////////////////////////////////////////

    // convert scalars & pscalars into numeric values for further calculations
    ega.set_function("to_val", sol::overload(
                                   // EGA to_val operations
                                   sol::resolve<value_t(scalar2d)>(to_val),
                                   sol::resolve<value_t(scalar3d)>(to_val),
                                   sol::resolve<value_t(pscalar2d)>(to_val),
                                   sol::resolve<value_t(pscalar3d)>(to_val)));
    pga.set_function("to_val", sol::overload(
                                   // PGA to_val operations
                                   sol::resolve<value_t(scalar2dp)>(to_val),
                                   sol::resolve<value_t(scalar3dp)>(to_val),
                                   sol::resolve<value_t(pscalar2dp)>(to_val),
                                   sol::resolve<value_t(pscalar3dp)>(to_val)));

    lua.set_function("rad2deg", &rad2deg);
    lua.set_function("deg2rad", &deg2rad);

    ////////////////////////////////////////////////////////////////////////////////
    // Critical missing functions - Only verified existing functions
    ////////////////////////////////////////////////////////////////////////////////

    // inv() - Multiplicative inverse (only existing overloads verified)
    ega.set_function("inv", sol::overload(
                                // EGA 2D types
                                sol::resolve<scalar2d(scalar2d)>(inv),
                                sol::resolve<vec2d(vec2d const&)>(inv),
                                sol::resolve<pscalar2d(pscalar2d)>(inv),
                                sol::resolve<mvec2d_e(mvec2d_e const&)>(inv),
                                sol::resolve<mvec2d(mvec2d const&)>(inv),
                                // EGA 3D types
                                sol::resolve<scalar3d(scalar3d)>(inv),
                                sol::resolve<vec3d(vec3d const&)>(inv),
                                sol::resolve<bivec3d(bivec3d const&)>(inv),
                                sol::resolve<pscalar3d(pscalar3d)>(inv),
                                sol::resolve<mvec3d_e(mvec3d_e const&)>(inv),
                                sol::resolve<mvec3d_u(mvec3d_u const&)>(inv),
                                sol::resolve<mvec3d(mvec3d const&)>(inv)));
    pga.set_function("inv", sol::overload(
                                // PGA 2DP types (NO inv(pscalar2dp))
                                sol::resolve<scalar2dp(scalar2dp)>(inv),
                                sol::resolve<vec2dp(vec2dp const&)>(inv),
                                sol::resolve<bivec2dp(bivec2dp const&)>(inv),
                                sol::resolve<mvec2dp_e(mvec2dp_e const&)>(inv),
                                sol::resolve<mvec2dp_u(mvec2dp_u const&)>(inv),
                                sol::resolve<mvec2dp(mvec2dp const&)>(inv),
                                // PGA 3DP types (NO inv(pscalar3dp))
                                sol::resolve<scalar3dp(scalar3dp)>(inv),
                                sol::resolve<vec3dp(vec3dp const&)>(inv),
                                sol::resolve<bivec3dp(bivec3dp const&)>(inv),
                                sol::resolve<trivec3dp(trivec3dp const&)>(inv),
                                sol::resolve<mvec3dp_e(mvec3dp_e const&)>(inv),
                                sol::resolve<mvec3dp_u(mvec3dp_u const&)>(inv),
                                sol::resolve<mvec3dp(mvec3dp const&)>(inv)));
    cga.set_function("inv", sol::overload(
                                // cga
                                sol::resolve<scalar2dc(scalar2dc)>(inv),
                                sol::resolve<vec2dc(vec2dc const&)>(inv),
                                sol::resolve<bivec2dc(bivec2dc const&)>(inv),
                                sol::resolve<trivec2dc(trivec2dc const&)>(inv),
                                sol::resolve<pscalar2dc(pscalar2dc)>(inv),
                                sol::resolve<mvec2dc_e(mvec2dc_e const&)>(inv),
                                sol::resolve<mvec2dc_u(mvec2dc_u const&)>(inv),
                                sol::resolve<mvec2dc(mvec2dc const&)>(inv),
                                sol::resolve<scalar3dc(scalar3dc)>(inv),
                                sol::resolve<vec3dc(vec3dc const&)>(inv),
                                sol::resolve<bivec3dc(bivec3dc const&)>(inv),
                                sol::resolve<trivec3dc(trivec3dc const&)>(inv),
                                sol::resolve<quadvec3dc(quadvec3dc const&)>(inv),
                                sol::resolve<pscalar3dc(pscalar3dc)>(inv),
                                sol::resolve<mvec3dc_e(mvec3dc_e const&)>(inv),
                                sol::resolve<mvec3dc_u(mvec3dc_u const&)>(inv),
                                sol::resolve<mvec3dc(mvec3dc const&)>(inv)));
    sta.set_function("inv", sol::overload(
                                // sta
                                sol::resolve<scalar4ds(scalar4ds)>(inv),
                                sol::resolve<vec4ds(vec4ds const&)>(inv),
                                sol::resolve<bivec4ds(bivec4ds const&)>(inv),
                                sol::resolve<trivec4ds(trivec4ds const&)>(inv),
                                sol::resolve<pscalar4ds(pscalar4ds)>(inv),
                                sol::resolve<mvec4ds_e(mvec4ds_e const&)>(inv),
                                sol::resolve<mvec4ds_u(mvec4ds_u const&)>(inv),
                                sol::resolve<mvec4ds(mvec4ds const&)>(inv)));


    // rrev() - Regressive reversion (verified existing signatures - PGA only)
    pga.set_function("rrev", sol::overload(
                                 // PGA 2DP types (verified signatures)
                                 sol::resolve<scalar2dp(scalar2dp)>(rrev),
                                 sol::resolve<vec2dp(vec2dp const&)>(rrev),
                                 sol::resolve<bivec2dp(bivec2dp const&)>(rrev),
                                 sol::resolve<pscalar2dp(pscalar2dp)>(rrev),
                                 sol::resolve<mvec2dp_e(mvec2dp_e const&)>(rrev),
                                 sol::resolve<mvec2dp_u(mvec2dp_u const&)>(rrev),
                                 sol::resolve<mvec2dp(mvec2dp const&)>(rrev),
                                 // PGA 3DP types (verified signatures)
                                 sol::resolve<scalar3dp(scalar3dp)>(rrev),
                                 sol::resolve<vec3dp(vec3dp const&)>(rrev),
                                 sol::resolve<bivec3dp(bivec3dp const&)>(rrev),
                                 sol::resolve<trivec3dp(trivec3dp const&)>(rrev),
                                 sol::resolve<pscalar3dp(pscalar3dp)>(rrev),
                                 sol::resolve<mvec3dp_e(mvec3dp_e const&)>(rrev),
                                 sol::resolve<mvec3dp_u(mvec3dp_u const&)>(rrev),
                                 sol::resolve<mvec3dp(mvec3dp const&)>(rrev)));
    cga.set_function("rrev", sol::overload(
                                 // cga
                                 sol::resolve<scalar2dc(scalar2dc)>(rrev),
                                 sol::resolve<vec2dc(vec2dc const&)>(rrev),
                                 sol::resolve<bivec2dc(bivec2dc const&)>(rrev),
                                 sol::resolve<trivec2dc(trivec2dc const&)>(rrev),
                                 sol::resolve<pscalar2dc(pscalar2dc)>(rrev),
                                 sol::resolve<mvec2dc_e(mvec2dc_e const&)>(rrev),
                                 sol::resolve<mvec2dc_u(mvec2dc_u const&)>(rrev),
                                 sol::resolve<mvec2dc(mvec2dc const&)>(rrev),
                                 sol::resolve<scalar3dc(scalar3dc)>(rrev),
                                 sol::resolve<vec3dc(vec3dc const&)>(rrev),
                                 sol::resolve<bivec3dc(bivec3dc const&)>(rrev),
                                 sol::resolve<trivec3dc(trivec3dc const&)>(rrev),
                                 sol::resolve<quadvec3dc(quadvec3dc const&)>(rrev),
                                 sol::resolve<pscalar3dc(pscalar3dc)>(rrev),
                                 sol::resolve<mvec3dc_e(mvec3dc_e const&)>(rrev),
                                 sol::resolve<mvec3dc_u(mvec3dc_u const&)>(rrev),
                                 sol::resolve<mvec3dc(mvec3dc const&)>(rrev)));
    sta.set_function("rrev", sol::overload(
                                 // sta
                                 sol::resolve<scalar4ds(scalar4ds)>(rrev),
                                 sol::resolve<vec4ds(vec4ds const&)>(rrev),
                                 sol::resolve<bivec4ds(bivec4ds const&)>(rrev),
                                 sol::resolve<trivec4ds(trivec4ds const&)>(rrev),
                                 sol::resolve<pscalar4ds(pscalar4ds)>(rrev),
                                 sol::resolve<mvec4ds_e(mvec4ds_e const&)>(rrev),
                                 sol::resolve<mvec4ds_u(mvec4ds_u const&)>(rrev),
                                 sol::resolve<mvec4ds(mvec4ds const&)>(rrev)));

    pga.set_function(
        "rdot", sol::overload(
                    // PGA 2DP types (verified signatures)
                    sol::resolve<pscalar2dp(mvec2dp const&, mvec2dp const&)>(rdot),
                    sol::resolve<pscalar2dp(mvec2dp_e const&, mvec2dp_e const&)>(rdot),
                    sol::resolve<pscalar2dp(mvec2dp_u const&, mvec2dp_u const&)>(rdot),
                    sol::resolve<pscalar2dp(pscalar2dp, pscalar2dp)>(rdot),
                    sol::resolve<pscalar2dp(bivec2dp const&, bivec2dp const&)>(rdot),
                    sol::resolve<pscalar2dp(vec2dp const&, vec2dp const&)>(rdot),
                    // PGA 3DP types (verified signatures)
                    sol::resolve<pscalar3dp(mvec3dp const&, mvec3dp const&)>(rdot),
                    sol::resolve<pscalar3dp(mvec3dp_e const&, mvec3dp_e const&)>(rdot),
                    sol::resolve<pscalar3dp(mvec3dp_u const&, mvec3dp_u const&)>(rdot),
                    sol::resolve<pscalar3dp(pscalar3dp, pscalar3dp)>(rdot),
                    sol::resolve<pscalar3dp(trivec3dp const&, trivec3dp const&)>(rdot),
                    sol::resolve<pscalar3dp(bivec3dp const&, bivec3dp const&)>(rdot),
                    sol::resolve<pscalar3dp(vec3dp const&, vec3dp const&)>(rdot),
                    // pga
                    sol::resolve<pscalar2dp(scalar2dp, scalar2dp)>(rdot),
                    sol::resolve<pscalar3dp(scalar3dp, scalar3dp)>(rdot)));
    cga.set_function(
        "rdot", sol::overload(
                    // cga
                    sol::resolve<pscalar2dc(mvec2dc const&, mvec2dc const&)>(rdot),
                    sol::resolve<pscalar2dc(mvec2dc_e const&, mvec2dc_e const&)>(rdot),
                    sol::resolve<pscalar2dc(mvec2dc_u const&, mvec2dc_u const&)>(rdot),
                    sol::resolve<pscalar2dc(pscalar2dc, pscalar2dc)>(rdot),
                    sol::resolve<pscalar2dc(trivec2dc const&, trivec2dc const&)>(rdot),
                    sol::resolve<pscalar2dc(bivec2dc const&, bivec2dc const&)>(rdot),
                    sol::resolve<pscalar2dc(vec2dc const&, vec2dc const&)>(rdot),
                    sol::resolve<pscalar2dc(scalar2dc, scalar2dc)>(rdot),
                    sol::resolve<pscalar3dc(mvec3dc const&, mvec3dc const&)>(rdot),
                    sol::resolve<pscalar3dc(mvec3dc_e const&, mvec3dc_e const&)>(rdot),
                    sol::resolve<pscalar3dc(mvec3dc_u const&, mvec3dc_u const&)>(rdot),
                    sol::resolve<pscalar3dc(pscalar3dc, pscalar3dc)>(rdot),
                    sol::resolve<pscalar3dc(quadvec3dc const&, quadvec3dc const&)>(rdot),
                    sol::resolve<pscalar3dc(trivec3dc const&, trivec3dc const&)>(rdot),
                    sol::resolve<pscalar3dc(bivec3dc const&, bivec3dc const&)>(rdot),
                    sol::resolve<pscalar3dc(vec3dc const&, vec3dc const&)>(rdot),
                    sol::resolve<pscalar3dc(scalar3dc, scalar3dc)>(rdot)));

    pga.set_function("rcmt",
                     sol::overload(
                         // PGA 2DP types (verified signatures)
                         sol::resolve<mvec2dp(mvec2dp const&, mvec2dp const&)>(rcmt),
                         sol::resolve<vec2dp(bivec2dp const&, bivec2dp const&)>(rcmt),
                         sol::resolve<bivec2dp(bivec2dp const&, vec2dp const&)>(rcmt),
                         sol::resolve<bivec2dp(vec2dp const&, bivec2dp const&)>(rcmt),
                         sol::resolve<vec2dp(vec2dp const&, vec2dp const&)>(rcmt),
                         // PGA 3DP types (verified signatures)
                         sol::resolve<mvec3dp(mvec3dp const&, mvec3dp const&)>(rcmt),
                         sol::resolve<bivec3dp(trivec3dp const&, trivec3dp const&)>(rcmt),
                         sol::resolve<trivec3dp(trivec3dp const&, bivec3dp const&)>(rcmt),
                         sol::resolve<trivec3dp(bivec3dp const&, trivec3dp const&)>(rcmt),
                         sol::resolve<bivec3dp(bivec3dp const&, bivec3dp const&)>(rcmt),
                         sol::resolve<vec3dp(bivec3dp const&, vec3dp const&)>(rcmt),
                         sol::resolve<vec3dp(vec3dp const&, bivec3dp const&)>(rcmt),
                         sol::resolve<bivec3dp(vec3dp const&, vec3dp const&)>(rcmt)));
    cga.set_function(
        "rcmt", sol::overload(
                    // cga
                    sol::resolve<mvec2dc(mvec2dc const&, mvec2dc const&)>(rcmt),
                    sol::resolve<scalar2dc(pscalar2dc, pscalar2dc)>(rcmt),
                    sol::resolve<scalar2dc(pscalar2dc, trivec2dc const&)>(rcmt),
                    sol::resolve<scalar2dc(trivec2dc const&, pscalar2dc)>(rcmt),
                    sol::resolve<scalar2dc(pscalar2dc, bivec2dc const&)>(rcmt),
                    sol::resolve<scalar2dc(bivec2dc const&, pscalar2dc)>(rcmt),
                    sol::resolve<scalar2dc(pscalar2dc, vec2dc const&)>(rcmt),
                    sol::resolve<scalar2dc(vec2dc const&, pscalar2dc)>(rcmt),
                    sol::resolve<scalar2dc(pscalar2dc, scalar2dc)>(rcmt),
                    sol::resolve<scalar2dc(scalar2dc, pscalar2dc)>(rcmt),
                    sol::resolve<bivec2dc(trivec2dc const&, trivec2dc const&)>(rcmt),
                    sol::resolve<trivec2dc(trivec2dc const&, bivec2dc const&)>(rcmt),
                    sol::resolve<trivec2dc(bivec2dc const&, trivec2dc const&)>(rcmt),
                    sol::resolve<scalar2dc(trivec2dc const&, vec2dc const&)>(rcmt),
                    sol::resolve<scalar2dc(vec2dc const&, trivec2dc const&)>(rcmt),
                    sol::resolve<vec2dc(trivec2dc const&, scalar2dc)>(rcmt),
                    sol::resolve<vec2dc(scalar2dc, trivec2dc const&)>(rcmt),
                    sol::resolve<bivec2dc(bivec2dc const&, bivec2dc const&)>(rcmt),
                    sol::resolve<vec2dc(bivec2dc const&, vec2dc const&)>(rcmt),
                    sol::resolve<vec2dc(vec2dc const&, bivec2dc const&)>(rcmt),
                    sol::resolve<scalar2dc(bivec2dc const&, scalar2dc)>(rcmt),
                    sol::resolve<scalar2dc(scalar2dc, bivec2dc const&)>(rcmt),
                    sol::resolve<bivec2dc(vec2dc const&, vec2dc const&)>(rcmt),
                    sol::resolve<trivec2dc(vec2dc const&, scalar2dc)>(rcmt),
                    sol::resolve<trivec2dc(scalar2dc, vec2dc const&)>(rcmt),
                    sol::resolve<scalar2dc(scalar2dc, scalar2dc)>(rcmt),
                    sol::resolve<mvec3dc(mvec3dc const&, mvec3dc const&)>(rcmt),
                    sol::resolve<scalar3dc(pscalar3dc, pscalar3dc)>(rcmt),
                    sol::resolve<scalar3dc(pscalar3dc, quadvec3dc const&)>(rcmt),
                    sol::resolve<scalar3dc(quadvec3dc const&, pscalar3dc)>(rcmt),
                    sol::resolve<scalar3dc(pscalar3dc, trivec3dc const&)>(rcmt),
                    sol::resolve<scalar3dc(trivec3dc const&, pscalar3dc)>(rcmt),
                    sol::resolve<scalar3dc(pscalar3dc, bivec3dc const&)>(rcmt),
                    sol::resolve<scalar3dc(bivec3dc const&, pscalar3dc)>(rcmt),
                    sol::resolve<scalar3dc(pscalar3dc, vec3dc const&)>(rcmt),
                    sol::resolve<scalar3dc(vec3dc const&, pscalar3dc)>(rcmt),
                    sol::resolve<scalar3dc(pscalar3dc, scalar3dc)>(rcmt),
                    sol::resolve<scalar3dc(scalar3dc, pscalar3dc)>(rcmt),
                    sol::resolve<trivec3dc(quadvec3dc const&, quadvec3dc const&)>(rcmt),
                    sol::resolve<quadvec3dc(quadvec3dc const&, trivec3dc const&)>(rcmt),
                    sol::resolve<quadvec3dc(trivec3dc const&, quadvec3dc const&)>(rcmt),
                    sol::resolve<vec3dc(quadvec3dc const&, bivec3dc const&)>(rcmt),
                    sol::resolve<vec3dc(bivec3dc const&, quadvec3dc const&)>(rcmt),
                    sol::resolve<bivec3dc(quadvec3dc const&, vec3dc const&)>(rcmt),
                    sol::resolve<bivec3dc(vec3dc const&, quadvec3dc const&)>(rcmt),
                    sol::resolve<scalar3dc(quadvec3dc const&, scalar3dc)>(rcmt),
                    sol::resolve<scalar3dc(scalar3dc, quadvec3dc const&)>(rcmt),
                    sol::resolve<trivec3dc(trivec3dc const&, trivec3dc const&)>(rcmt),
                    sol::resolve<bivec3dc(trivec3dc const&, bivec3dc const&)>(rcmt),
                    sol::resolve<bivec3dc(bivec3dc const&, trivec3dc const&)>(rcmt),
                    sol::resolve<vec3dc(trivec3dc const&, vec3dc const&)>(rcmt),
                    sol::resolve<vec3dc(vec3dc const&, trivec3dc const&)>(rcmt),
                    sol::resolve<scalar3dc(trivec3dc const&, scalar3dc)>(rcmt),
                    sol::resolve<scalar3dc(scalar3dc, trivec3dc const&)>(rcmt),
                    sol::resolve<trivec3dc(bivec3dc const&, bivec3dc const&)>(rcmt),
                    sol::resolve<quadvec3dc(bivec3dc const&, vec3dc const&)>(rcmt),
                    sol::resolve<quadvec3dc(vec3dc const&, bivec3dc const&)>(rcmt),
                    sol::resolve<scalar3dc(bivec3dc const&, scalar3dc)>(rcmt),
                    sol::resolve<scalar3dc(scalar3dc, bivec3dc const&)>(rcmt),
                    sol::resolve<trivec3dc(vec3dc const&, vec3dc const&)>(rcmt),
                    sol::resolve<scalar3dc(vec3dc const&, scalar3dc)>(rcmt),
                    sol::resolve<scalar3dc(scalar3dc, vec3dc const&)>(rcmt),
                    sol::resolve<scalar3dc(scalar3dc, scalar3dc)>(rcmt)));

    pga.set_function(
        "rgpr", sol::overload(
                    // PGA 2DP types (verified signatures - starting with basic ones)
                    sol::resolve<mvec2dp(mvec2dp const&, mvec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp(mvec2dp const&, mvec2dp_u const&)>(rgpr),
                    sol::resolve<mvec2dp(mvec2dp_u const&, mvec2dp const&)>(rgpr),
                    //
                    sol::resolve<mvec2dp_u(mvec2dp_e const&, mvec2dp_e const&)>(rgpr),
                    sol::resolve<mvec2dp_u(mvec2dp_u const&, mvec2dp_u const&)>(rgpr),
                    sol::resolve<mvec2dp_e(mvec2dp_e const&, mvec2dp_u const&)>(rgpr),
                    sol::resolve<mvec2dp_e(mvec2dp_u const&, mvec2dp_e const&)>(rgpr),
                    sol::resolve<mvec2dp_u(mvec2dp_e const&, bivec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp_u(bivec2dp const&, mvec2dp_e const&)>(rgpr),
                    sol::resolve<mvec2dp_e(mvec2dp_u const&, bivec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp_e(bivec2dp const&, mvec2dp_u const&)>(rgpr),
                    sol::resolve<mvec2dp_e(mvec2dp_e const&, vec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp_e(vec2dp const&, mvec2dp_e const&)>(rgpr),
                    sol::resolve<mvec2dp_u(mvec2dp_u const&, vec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp_u(vec2dp const&, mvec2dp_u const&)>(rgpr),
                    sol::resolve<vec2dp(mvec2dp_e const&, scalar2dp)>(rgpr),
                    sol::resolve<vec2dp(scalar2dp, mvec2dp_e const&)>(rgpr),
                    sol::resolve<mvec2dp_e(mvec2dp_u const&, scalar2dp)>(rgpr),
                    sol::resolve<mvec2dp_e(scalar2dp, mvec2dp_u const&)>(rgpr),
                    //
                    sol::resolve<pscalar2dp(pscalar2dp, pscalar2dp)>(rgpr),
                    sol::resolve<bivec2dp(pscalar2dp, bivec2dp const&)>(rgpr),
                    sol::resolve<bivec2dp(bivec2dp const&, pscalar2dp)>(rgpr),
                    sol::resolve<vec2dp(pscalar2dp, vec2dp const&)>(rgpr),
                    sol::resolve<vec2dp(vec2dp const&, pscalar2dp)>(rgpr),
                    sol::resolve<scalar2dp(pscalar2dp, scalar2dp)>(rgpr),
                    sol::resolve<scalar2dp(scalar2dp, pscalar2dp)>(rgpr),
                    //
                    sol::resolve<mvec2dp_u(bivec2dp const&, bivec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp_e(bivec2dp const&, vec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp_e(vec2dp const&, bivec2dp const&)>(rgpr),
                    sol::resolve<vec2dp(bivec2dp const&, scalar2dp)>(rgpr),
                    sol::resolve<vec2dp(scalar2dp, bivec2dp const&)>(rgpr),
                    //
                    sol::resolve<mvec2dp_u(vec2dp const&, vec2dp const&)>(rgpr),
                    sol::resolve<bivec2dp(vec2dp const&, scalar2dp)>(rgpr),
                    sol::resolve<bivec2dp(scalar2dp, vec2dp const&)>(rgpr),
                    //
                    sol::resolve<pscalar2dp(scalar2dp, scalar2dp)>(rgpr),
                    // PGA 3DP types (verified signatures - starting with basic ones)
                    sol::resolve<mvec3dp(mvec3dp const&, mvec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp(mvec3dp_e const&, mvec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp(mvec3dp const&, mvec3dp_e const&)>(rgpr),
                    //
                    sol::resolve<mvec3dp_e(mvec3dp_e const&, mvec3dp_e const&)>(rgpr),
                    sol::resolve<mvec3dp_u(mvec3dp_u const&, mvec3dp_e const&)>(rgpr),
                    sol::resolve<mvec3dp_u(mvec3dp_e const&, trivec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp_u(trivec3dp const&, mvec3dp_e const&)>(rgpr),
                    sol::resolve<mvec3dp_e(mvec3dp_u const&, trivec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp_e(trivec3dp const&, mvec3dp_u const&)>(rgpr),
                    sol::resolve<mvec3dp_e(mvec3dp_e const&, bivec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp_e(bivec3dp const&, mvec3dp_e const&)>(rgpr),
                    sol::resolve<mvec3dp_u(mvec3dp_u const&, bivec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp_u(bivec3dp const&, mvec3dp_u const&)>(rgpr),
                    sol::resolve<mvec3dp_u(mvec3dp_e const&, vec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp_u(vec3dp const&, mvec3dp_e const&)>(rgpr),
                    sol::resolve<mvec3dp_e(mvec3dp_e const&, scalar3dp)>(rgpr),
                    sol::resolve<mvec3dp_e(scalar3dp, mvec3dp_e const&)>(rgpr),
                    sol::resolve<mvec3dp_u(mvec3dp_u const&, scalar3dp)>(rgpr),
                    sol::resolve<mvec3dp_u(scalar3dp, mvec3dp_u const&)>(rgpr),
                    //
                    sol::resolve<pscalar3dp(pscalar3dp, pscalar3dp)>(rgpr),
                    sol::resolve<trivec3dp(pscalar3dp, trivec3dp const&)>(rgpr),
                    sol::resolve<trivec3dp(trivec3dp const&, pscalar3dp)>(rgpr),
                    sol::resolve<bivec3dp(pscalar3dp, bivec3dp const&)>(rgpr),
                    sol::resolve<bivec3dp(bivec3dp const&, pscalar3dp)>(rgpr),
                    sol::resolve<vec3dp(pscalar3dp, vec3dp const&)>(rgpr),
                    sol::resolve<vec3dp(vec3dp const&, pscalar3dp)>(rgpr),
                    sol::resolve<scalar3dp(pscalar3dp, scalar3dp)>(rgpr),
                    sol::resolve<scalar3dp(scalar3dp, pscalar3dp)>(rgpr),
                    //
                    sol::resolve<mvec3dp_e(trivec3dp const&, trivec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp_u(trivec3dp const&, bivec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp_u(bivec3dp const&, trivec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp_e(trivec3dp const&, vec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp_e(vec3dp const&, trivec3dp const&)>(rgpr),
                    sol::resolve<vec3dp(trivec3dp const&, scalar3dp)>(rgpr),
                    sol::resolve<vec3dp(scalar3dp, trivec3dp const&)>(rgpr),
                    //
                    sol::resolve<mvec3dp_e(bivec3dp const&, bivec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp_u(bivec3dp const&, vec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp_u(vec3dp const&, bivec3dp const&)>(rgpr),
                    sol::resolve<bivec3dp(bivec3dp const&, scalar3dp)>(rgpr),
                    sol::resolve<bivec3dp(scalar3dp, bivec3dp const&)>(rgpr),
                    //
                    sol::resolve<mvec3dp_e(vec3dp const&, vec3dp const&)>(rgpr),
                    sol::resolve<trivec3dp(vec3dp const&, scalar3dp)>(rgpr),
                    sol::resolve<trivec3dp(scalar3dp, vec3dp const&)>(rgpr),
                    //
                    sol::resolve<pscalar3dp(scalar3dp, scalar3dp)>(rgpr),
                    // pga
                    sol::resolve<mvec2dp(mvec2dp const&, mvec2dp_e const&)>(rgpr),
                    sol::resolve<mvec2dp(mvec2dp_e const&, mvec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp(mvec2dp const&, pscalar2dp)>(rgpr),
                    sol::resolve<mvec2dp(pscalar2dp, mvec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp(mvec2dp const&, bivec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp(bivec2dp const&, mvec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp(mvec2dp const&, vec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp(vec2dp const&, mvec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp(mvec2dp const&, scalar2dp)>(rgpr),
                    sol::resolve<mvec2dp(scalar2dp, mvec2dp const&)>(rgpr),
                    sol::resolve<mvec2dp_e(mvec2dp_e const&, pscalar2dp)>(rgpr),
                    sol::resolve<mvec2dp_e(pscalar2dp, mvec2dp_e const&)>(rgpr),
                    sol::resolve<mvec2dp_u(mvec2dp_u const&, pscalar2dp)>(rgpr),
                    sol::resolve<mvec2dp_u(pscalar2dp, mvec2dp_u const&)>(rgpr),
                    sol::resolve<mvec3dp(mvec3dp const&, mvec3dp_u const&)>(rgpr),
                    sol::resolve<mvec3dp(mvec3dp_u const&, mvec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp(mvec3dp const&, pscalar3dp)>(rgpr),
                    sol::resolve<mvec3dp(pscalar3dp, mvec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp(mvec3dp const&, trivec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp(trivec3dp const&, mvec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp(mvec3dp const&, bivec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp(bivec3dp const&, mvec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp(mvec3dp const&, vec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp(vec3dp const&, mvec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp(mvec3dp const&, scalar3dp)>(rgpr),
                    sol::resolve<mvec3dp(scalar3dp, mvec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp_u(mvec3dp_e const&, mvec3dp_u const&)>(rgpr),
                    sol::resolve<mvec3dp_e(mvec3dp_e const&, pscalar3dp)>(rgpr),
                    sol::resolve<mvec3dp_e(pscalar3dp, mvec3dp_e const&)>(rgpr),
                    sol::resolve<mvec3dp_e(mvec3dp_u const&, mvec3dp_u const&)>(rgpr),
                    sol::resolve<mvec3dp_u(mvec3dp_u const&, pscalar3dp)>(rgpr),
                    sol::resolve<mvec3dp_u(pscalar3dp, mvec3dp_u const&)>(rgpr),
                    sol::resolve<mvec3dp_e(mvec3dp_u const&, vec3dp const&)>(rgpr),
                    sol::resolve<mvec3dp_e(vec3dp const&, mvec3dp_u const&)>(rgpr)));
    cga.set_function(
        "rgpr", sol::overload(
                    // cga
                    sol::resolve<mvec2dc(mvec2dc const&, mvec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc(mvec2dc const&, mvec2dc_e const&)>(rgpr),
                    sol::resolve<mvec2dc(mvec2dc_e const&, mvec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc(mvec2dc const&, mvec2dc_u const&)>(rgpr),
                    sol::resolve<mvec2dc(mvec2dc_u const&, mvec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc(mvec2dc const&, pscalar2dc)>(rgpr),
                    sol::resolve<mvec2dc(pscalar2dc, mvec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc(mvec2dc const&, trivec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc(trivec2dc const&, mvec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc(mvec2dc const&, bivec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc(bivec2dc const&, mvec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc(mvec2dc const&, vec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc(vec2dc const&, mvec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc(mvec2dc const&, scalar2dc)>(rgpr),
                    sol::resolve<mvec2dc(scalar2dc, mvec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_e(mvec2dc_e const&, mvec2dc_e const&)>(rgpr),
                    sol::resolve<mvec2dc_u(mvec2dc_e const&, mvec2dc_u const&)>(rgpr),
                    sol::resolve<mvec2dc_u(mvec2dc_u const&, mvec2dc_e const&)>(rgpr),
                    sol::resolve<mvec2dc_e(mvec2dc_e const&, pscalar2dc)>(rgpr),
                    sol::resolve<mvec2dc_e(pscalar2dc, mvec2dc_e const&)>(rgpr),
                    sol::resolve<mvec2dc_u(mvec2dc_e const&, trivec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_u(trivec2dc const&, mvec2dc_e const&)>(rgpr),
                    sol::resolve<mvec2dc_e(mvec2dc_e const&, bivec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_e(bivec2dc const&, mvec2dc_e const&)>(rgpr),
                    sol::resolve<mvec2dc_u(mvec2dc_e const&, vec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_u(vec2dc const&, mvec2dc_e const&)>(rgpr),
                    sol::resolve<mvec2dc_e(mvec2dc_e const&, scalar2dc)>(rgpr),
                    sol::resolve<mvec2dc_e(scalar2dc, mvec2dc_e const&)>(rgpr),
                    sol::resolve<mvec2dc_e(mvec2dc_u const&, mvec2dc_u const&)>(rgpr),
                    sol::resolve<mvec2dc_u(mvec2dc_u const&, pscalar2dc)>(rgpr),
                    sol::resolve<mvec2dc_u(pscalar2dc, mvec2dc_u const&)>(rgpr),
                    sol::resolve<mvec2dc_e(mvec2dc_u const&, trivec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_e(trivec2dc const&, mvec2dc_u const&)>(rgpr),
                    sol::resolve<mvec2dc_u(mvec2dc_u const&, bivec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_u(bivec2dc const&, mvec2dc_u const&)>(rgpr),
                    sol::resolve<mvec2dc_e(mvec2dc_u const&, vec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_e(vec2dc const&, mvec2dc_u const&)>(rgpr),
                    sol::resolve<mvec2dc_u(mvec2dc_u const&, scalar2dc)>(rgpr),
                    sol::resolve<mvec2dc_u(scalar2dc, mvec2dc_u const&)>(rgpr),
                    sol::resolve<pscalar2dc(pscalar2dc, pscalar2dc)>(rgpr),
                    sol::resolve<trivec2dc(pscalar2dc, trivec2dc const&)>(rgpr),
                    sol::resolve<trivec2dc(trivec2dc const&, pscalar2dc)>(rgpr),
                    sol::resolve<bivec2dc(pscalar2dc, bivec2dc const&)>(rgpr),
                    sol::resolve<bivec2dc(bivec2dc const&, pscalar2dc)>(rgpr),
                    sol::resolve<vec2dc(pscalar2dc, vec2dc const&)>(rgpr),
                    sol::resolve<vec2dc(vec2dc const&, pscalar2dc)>(rgpr),
                    sol::resolve<scalar2dc(pscalar2dc, scalar2dc)>(rgpr),
                    sol::resolve<scalar2dc(scalar2dc, pscalar2dc)>(rgpr),
                    sol::resolve<mvec2dc_e(trivec2dc const&, trivec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_u(trivec2dc const&, bivec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_u(bivec2dc const&, trivec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_e(trivec2dc const&, vec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_e(vec2dc const&, trivec2dc const&)>(rgpr),
                    sol::resolve<vec2dc(trivec2dc const&, scalar2dc)>(rgpr),
                    sol::resolve<vec2dc(scalar2dc, trivec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_e(bivec2dc const&, bivec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_u(bivec2dc const&, vec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_u(vec2dc const&, bivec2dc const&)>(rgpr),
                    sol::resolve<bivec2dc(bivec2dc const&, scalar2dc)>(rgpr),
                    sol::resolve<bivec2dc(scalar2dc, bivec2dc const&)>(rgpr),
                    sol::resolve<mvec2dc_e(vec2dc const&, vec2dc const&)>(rgpr),
                    sol::resolve<trivec2dc(vec2dc const&, scalar2dc)>(rgpr),
                    sol::resolve<trivec2dc(scalar2dc, vec2dc const&)>(rgpr),
                    sol::resolve<pscalar2dc(scalar2dc, scalar2dc)>(rgpr),
                    sol::resolve<mvec3dc(mvec3dc const&, mvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc(mvec3dc const&, mvec3dc_e const&)>(rgpr),
                    sol::resolve<mvec3dc(mvec3dc_e const&, mvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc(mvec3dc const&, mvec3dc_u const&)>(rgpr),
                    sol::resolve<mvec3dc(mvec3dc_u const&, mvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc(mvec3dc const&, pscalar3dc)>(rgpr),
                    sol::resolve<mvec3dc(pscalar3dc, mvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc(mvec3dc const&, quadvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc(quadvec3dc const&, mvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc(mvec3dc const&, trivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc(trivec3dc const&, mvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc(mvec3dc const&, bivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc(bivec3dc const&, mvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc(mvec3dc const&, vec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc(vec3dc const&, mvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc(mvec3dc const&, scalar3dc)>(rgpr),
                    sol::resolve<mvec3dc(scalar3dc, mvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_u(mvec3dc_e const&, mvec3dc_e const&)>(rgpr),
                    sol::resolve<mvec3dc_e(mvec3dc_e const&, mvec3dc_u const&)>(rgpr),
                    sol::resolve<mvec3dc_e(mvec3dc_u const&, mvec3dc_e const&)>(rgpr),
                    sol::resolve<mvec3dc_e(mvec3dc_e const&, pscalar3dc)>(rgpr),
                    sol::resolve<mvec3dc_e(pscalar3dc, mvec3dc_e const&)>(rgpr),
                    sol::resolve<mvec3dc_u(mvec3dc_e const&, quadvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_u(quadvec3dc const&, mvec3dc_e const&)>(rgpr),
                    sol::resolve<mvec3dc_e(mvec3dc_e const&, trivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_e(trivec3dc const&, mvec3dc_e const&)>(rgpr),
                    sol::resolve<mvec3dc_u(mvec3dc_e const&, bivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_u(bivec3dc const&, mvec3dc_e const&)>(rgpr),
                    sol::resolve<mvec3dc_e(mvec3dc_e const&, vec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_e(vec3dc const&, mvec3dc_e const&)>(rgpr),
                    sol::resolve<mvec3dc_u(mvec3dc_e const&, scalar3dc)>(rgpr),
                    sol::resolve<mvec3dc_u(scalar3dc, mvec3dc_e const&)>(rgpr),
                    sol::resolve<mvec3dc_u(mvec3dc_u const&, mvec3dc_u const&)>(rgpr),
                    sol::resolve<mvec3dc_u(mvec3dc_u const&, pscalar3dc)>(rgpr),
                    sol::resolve<mvec3dc_u(pscalar3dc, mvec3dc_u const&)>(rgpr),
                    sol::resolve<mvec3dc_e(mvec3dc_u const&, quadvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_e(quadvec3dc const&, mvec3dc_u const&)>(rgpr),
                    sol::resolve<mvec3dc_u(mvec3dc_u const&, trivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_u(trivec3dc const&, mvec3dc_u const&)>(rgpr),
                    sol::resolve<mvec3dc_e(mvec3dc_u const&, bivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_e(bivec3dc const&, mvec3dc_u const&)>(rgpr),
                    sol::resolve<mvec3dc_u(mvec3dc_u const&, vec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_u(vec3dc const&, mvec3dc_u const&)>(rgpr),
                    sol::resolve<mvec3dc_e(mvec3dc_u const&, scalar3dc)>(rgpr),
                    sol::resolve<mvec3dc_e(scalar3dc, mvec3dc_u const&)>(rgpr),
                    sol::resolve<pscalar3dc(pscalar3dc, pscalar3dc)>(rgpr),
                    sol::resolve<quadvec3dc(pscalar3dc, quadvec3dc const&)>(rgpr),
                    sol::resolve<quadvec3dc(quadvec3dc const&, pscalar3dc)>(rgpr),
                    sol::resolve<trivec3dc(pscalar3dc, trivec3dc const&)>(rgpr),
                    sol::resolve<trivec3dc(trivec3dc const&, pscalar3dc)>(rgpr),
                    sol::resolve<bivec3dc(pscalar3dc, bivec3dc const&)>(rgpr),
                    sol::resolve<bivec3dc(bivec3dc const&, pscalar3dc)>(rgpr),
                    sol::resolve<vec3dc(pscalar3dc, vec3dc const&)>(rgpr),
                    sol::resolve<vec3dc(vec3dc const&, pscalar3dc)>(rgpr),
                    sol::resolve<scalar3dc(pscalar3dc, scalar3dc)>(rgpr),
                    sol::resolve<scalar3dc(scalar3dc, pscalar3dc)>(rgpr),
                    sol::resolve<mvec3dc_u(quadvec3dc const&, quadvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_e(quadvec3dc const&, trivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_e(trivec3dc const&, quadvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_u(quadvec3dc const&, bivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_u(bivec3dc const&, quadvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_e(quadvec3dc const&, vec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_e(vec3dc const&, quadvec3dc const&)>(rgpr),
                    sol::resolve<vec3dc(quadvec3dc const&, scalar3dc)>(rgpr),
                    sol::resolve<vec3dc(scalar3dc, quadvec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_u(trivec3dc const&, trivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_e(trivec3dc const&, bivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_e(bivec3dc const&, trivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_u(trivec3dc const&, vec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_u(vec3dc const&, trivec3dc const&)>(rgpr),
                    sol::resolve<bivec3dc(trivec3dc const&, scalar3dc)>(rgpr),
                    sol::resolve<bivec3dc(scalar3dc, trivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_u(bivec3dc const&, bivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_e(bivec3dc const&, vec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_e(vec3dc const&, bivec3dc const&)>(rgpr),
                    sol::resolve<trivec3dc(bivec3dc const&, scalar3dc)>(rgpr),
                    sol::resolve<trivec3dc(scalar3dc, bivec3dc const&)>(rgpr),
                    sol::resolve<mvec3dc_u(vec3dc const&, vec3dc const&)>(rgpr),
                    sol::resolve<quadvec3dc(vec3dc const&, scalar3dc)>(rgpr),
                    sol::resolve<quadvec3dc(scalar3dc, vec3dc const&)>(rgpr),
                    sol::resolve<pscalar3dc(scalar3dc, scalar3dc)>(rgpr)));

    // ---- Phase 1: EGA function parity with ga_py (generated via
    // utilities/gen_lua_overloads.py) ----
    ega.set_function(
        "gs_orthogonal",
        sol::overload(
            sol::resolve<std::vector<vec2d>(vec2d const&, vec2d const&)>(gs_orthogonal),
            sol::resolve<std::vector<vec3d>(vec3d const&, vec3d const&)>(gs_orthogonal),
            sol::resolve<std::vector<vec3d>(vec3d const&, vec3d const&, vec3d const&)>(
                gs_orthogonal)));

    ega.set_function(
        "gs_orthonormal",
        sol::overload(
            sol::resolve<std::vector<vec2d>(vec2d const&, vec2d const&)>(gs_orthonormal),
            sol::resolve<std::vector<vec3d>(vec3d const&, vec3d const&)>(gs_orthonormal),
            sol::resolve<std::vector<vec3d>(vec3d const&, vec3d const&, vec3d const&)>(
                gs_orthonormal)));

    ega.set_function(
        "l_expand",
        sol::overload(sol::resolve<bivec3d(bivec3d const&, vec3d const&)>(l_expand)));

    ega.set_function(
        "r_expand",
        sol::overload(sol::resolve<bivec3d(vec3d const&, bivec3d const&)>(r_expand)));

    ega.set_function(
        "rotate_opt",
        sol::overload(
            sol::resolve<vec2d(vec2d const&, mvec2d_e const&)>(rotate_opt),
            sol::resolve<std::vector<vec2d>(std::vector<vec2d> const&, mvec2d_e const&)>(
                rotate_opt),
            sol::resolve<vec3d(vec3d const&, mvec3d_e const&)>(rotate_opt),
            sol::resolve<std::vector<vec3d>(std::vector<vec3d> const&, mvec3d_e const&)>(
                rotate_opt),
            sol::resolve<bivec3d(bivec3d const&, mvec3d_e const&)>(rotate_opt),
            sol::resolve<std::vector<bivec3d>(std::vector<bivec3d> const&,
                                              mvec3d_e const&)>(rotate_opt)));

    ega.set_function("log", sol::overload(sol::resolve<pscalar2d(mvec2d_e const&)>(log),
                                          sol::resolve<bivec3d(mvec3d_e const&)>(log)));
    sta.set_function("log", sol::overload(
                                // sta
                                sol::resolve<bivec4ds(mvec4ds_e const&)>(log)));

    ega.set_function("sqrt",
                     sol::overload(sol::resolve<mvec2d_e(mvec2d_e const&)>(sqrt),
                                   sol::resolve<mvec3d_e(mvec3d_e const&)>(sqrt)));
    sta.set_function("sqrt", sol::overload(
                                 // sta
                                 sol::resolve<mvec4ds_e(mvec4ds_e const&)>(sqrt)));

    // pga versor exponential/logarithm/sqrt w.r.t. the regressive geometric product
    pga.set_function("rexp",
                     sol::overload(sol::resolve<mvec2dp_u(vec2dp const&)>(rexp),
                                   sol::resolve<mvec3dp_e(bivec3dp const&)>(rexp)));
    cga.set_function("rexp", sol::overload(
                                 // cga
                                 sol::resolve<mvec2dc_e(bivec2dc const&)>(rexp),
                                 sol::resolve<mvec3dc_u(trivec3dc const&)>(rexp)));
    pga.set_function("rlog",
                     sol::overload(sol::resolve<vec2dp(mvec2dp_u const&)>(rlog),
                                   sol::resolve<bivec3dp(mvec3dp_e const&)>(rlog)));
    // reading a motion off a motor as a number: the shortest motion, the error between
    // two motors in body / world axes, the generator continued through whole turns
    pga.set_function(
        "rlog_shortest",
        sol::overload(sol::resolve<vec2dp(mvec2dp_u const&)>(rlog_shortest),
                      sol::resolve<bivec3dp(mvec3dp_e const&)>(rlog_shortest)));
    // a motor's turn about a direction: the twist of swing and twist
    pga.set_function("turn_about",
                     sol::resolve<value_t(mvec3dp_e const&, vec3dp const&)>(turn_about));
    pga.set_function(
        "motion_error_body",
        sol::overload(
            sol::resolve<vec2dp(mvec2dp_u const&, mvec2dp_u const&)>(motion_error_body),
            sol::resolve<bivec3dp(mvec3dp_e const&, mvec3dp_e const&)>(
                motion_error_body)));
    pga.set_function(
        "motion_error_world",
        sol::overload(
            sol::resolve<vec2dp(mvec2dp_u const&, mvec2dp_u const&)>(motion_error_world),
            sol::resolve<bivec3dp(mvec3dp_e const&, mvec3dp_e const&)>(
                motion_error_world)));
    pga.set_function(
        "rlog_continued",
        sol::overload(
            sol::resolve<vec2dp(mvec2dp_u const&, vec2dp const&)>(rlog_continued),
            sol::resolve<bivec3dp(mvec3dp_e const&, bivec3dp const&)>(rlog_continued)));
    cga.set_function("rlog", sol::overload(
                                 // cga
                                 sol::resolve<bivec2dc(mvec2dc_e const&)>(rlog),
                                 sol::resolve<trivec3dc(mvec3dc_u const&)>(rlog)));
    pga.set_function("rsqrt",
                     sol::overload(sol::resolve<mvec2dp_u(mvec2dp_u const&)>(rsqrt),
                                   sol::resolve<mvec3dp_e(mvec3dp_e const&)>(rsqrt)));
    cga.set_function("rsqrt", sol::overload(
                                  // cga
                                  sol::resolve<mvec2dc_e(mvec2dc_e const&)>(rsqrt),
                                  sol::resolve<mvec3dc_u(mvec3dc_u const&)>(rsqrt)));

    ega.set_function(
        "twdg1",
        sol::overload(sol::resolve<vec2d(pscalar2d, vec2d const&)>(twdg1),
                      sol::resolve<vec2d(vec2d const&, pscalar2d)>(twdg1),
                      sol::resolve<scalar2d(vec2d const&, vec2d const&)>(twdg1),
                      sol::resolve<bivec3d(pscalar3d, vec3d const&)>(twdg1),
                      sol::resolve<bivec3d(vec3d const&, pscalar3d)>(twdg1),
                      sol::resolve<bivec3d(bivec3d const&, bivec3d const&)>(twdg1),
                      sol::resolve<vec3d(bivec3d const&, vec3d const&)>(twdg1),
                      sol::resolve<vec3d(vec3d const&, bivec3d const&)>(twdg1),
                      sol::resolve<scalar3d(vec3d const&, vec3d const&)>(twdg1)));
    pga.set_function(
        "twdg1",
        sol::overload(sol::resolve<bivec2dp(pscalar2dp, vec2dp const&)>(twdg1),
                      sol::resolve<bivec2dp(vec2dp const&, pscalar2dp)>(twdg1),
                      sol::resolve<bivec2dp(bivec2dp const&, bivec2dp const&)>(twdg1),
                      sol::resolve<vec2dp(bivec2dp const&, vec2dp const&)>(twdg1),
                      sol::resolve<vec2dp(vec2dp const&, bivec2dp const&)>(twdg1),
                      sol::resolve<scalar2dp(vec2dp const&, vec2dp const&)>(twdg1),
                      sol::resolve<trivec3dp(pscalar3dp, vec3dp const&)>(twdg1),
                      sol::resolve<trivec3dp(vec3dp const&, pscalar3dp)>(twdg1),
                      sol::resolve<bivec3dp(trivec3dp const&, vec3dp const&)>(twdg1),
                      sol::resolve<bivec3dp(vec3dp const&, trivec3dp const&)>(twdg1),
                      sol::resolve<trivec3dp(trivec3dp const&, bivec3dp const&)>(twdg1),
                      sol::resolve<trivec3dp(bivec3dp const&, trivec3dp const&)>(twdg1),
                      sol::resolve<bivec3dp(bivec3dp const&, bivec3dp const&)>(twdg1),
                      sol::resolve<vec3dp(bivec3dp const&, vec3dp const&)>(twdg1),
                      sol::resolve<vec3dp(vec3dp const&, bivec3dp const&)>(twdg1),
                      sol::resolve<scalar3dp(vec3dp const&, vec3dp const&)>(twdg1)));

    ega.set_function(
        "rtwdg1",
        sol::overload(sol::resolve<pscalar2d(vec2d const&, vec2d const&)>(rtwdg1),
                      sol::resolve<vec2d(vec2d const&, scalar2d)>(rtwdg1),
                      sol::resolve<vec2d(scalar2d, vec2d const&)>(rtwdg1),
                      sol::resolve<pscalar3d(bivec3d const&, bivec3d const&)>(rtwdg1),
                      sol::resolve<bivec3d(bivec3d const&, vec3d const&)>(rtwdg1),
                      sol::resolve<bivec3d(vec3d const&, bivec3d const&)>(rtwdg1),
                      sol::resolve<vec3d(bivec3d const&, scalar3d)>(rtwdg1),
                      sol::resolve<vec3d(scalar3d, bivec3d const&)>(rtwdg1),
                      sol::resolve<vec3d(vec3d const&, vec3d const&)>(rtwdg1)));
    pga.set_function(
        "rtwdg1",
        sol::overload(
            sol::resolve<pscalar2dp(bivec2dp const&, bivec2dp const&)>(rtwdg1),
            sol::resolve<bivec2dp(bivec2dp const&, vec2dp const&)>(rtwdg1),
            sol::resolve<bivec2dp(vec2dp const&, bivec2dp const&)>(rtwdg1),
            sol::resolve<vec2dp(bivec2dp const&, scalar2dp)>(rtwdg1),
            sol::resolve<vec2dp(scalar2dp, bivec2dp const&)>(rtwdg1),
            sol::resolve<vec2dp(vec2dp const&, vec2dp const&)>(rtwdg1),
            sol::resolve<pscalar3dp(trivec3dp const&, trivec3dp const&)>(rtwdg1),
            sol::resolve<trivec3dp(trivec3dp const&, bivec3dp const&)>(rtwdg1),
            sol::resolve<trivec3dp(bivec3dp const&, trivec3dp const&)>(rtwdg1),
            sol::resolve<bivec3dp(trivec3dp const&, vec3dp const&)>(rtwdg1),
            sol::resolve<bivec3dp(vec3dp const&, trivec3dp const&)>(rtwdg1),
            sol::resolve<vec3dp(trivec3dp const&, scalar3dp)>(rtwdg1),
            sol::resolve<vec3dp(scalar3dp, trivec3dp const&)>(rtwdg1),
            sol::resolve<bivec3dp(bivec3dp const&, bivec3dp const&)>(rtwdg1),
            sol::resolve<vec3dp(bivec3dp const&, vec3dp const&)>(rtwdg1),
            sol::resolve<vec3dp(vec3dp const&, bivec3dp const&)>(rtwdg1)));

    // the transwedge products in CGA and STA too (all seven algebras have them; until
    // 2026-10-29 Lua bound only the ega and pga tables), drafted by
    // utilities/gen_lua_overloads.py
    cga.set_function(
        "twdg1",
        sol::overload(sol::resolve<trivec2dc(pscalar2dc, vec2dc const&)>(twdg1),
                      sol::resolve<trivec2dc(vec2dc const&, pscalar2dc)>(twdg1),
                      sol::resolve<bivec2dc(trivec2dc const&, vec2dc const&)>(twdg1),
                      sol::resolve<bivec2dc(vec2dc const&, trivec2dc const&)>(twdg1),
                      sol::resolve<trivec2dc(trivec2dc const&, bivec2dc const&)>(twdg1),
                      sol::resolve<trivec2dc(bivec2dc const&, trivec2dc const&)>(twdg1),
                      sol::resolve<bivec2dc(bivec2dc const&, bivec2dc const&)>(twdg1),
                      sol::resolve<vec2dc(bivec2dc const&, vec2dc const&)>(twdg1),
                      sol::resolve<vec2dc(vec2dc const&, bivec2dc const&)>(twdg1),
                      sol::resolve<scalar2dc(vec2dc const&, vec2dc const&)>(twdg1),
                      sol::resolve<quadvec3dc(pscalar3dc, vec3dc const&)>(twdg1),
                      sol::resolve<quadvec3dc(vec3dc const&, pscalar3dc)>(twdg1),
                      sol::resolve<bivec3dc(trivec3dc const&, vec3dc const&)>(twdg1),
                      sol::resolve<bivec3dc(vec3dc const&, trivec3dc const&)>(twdg1),
                      sol::resolve<trivec3dc(trivec3dc const&, bivec3dc const&)>(twdg1),
                      sol::resolve<trivec3dc(bivec3dc const&, trivec3dc const&)>(twdg1),
                      sol::resolve<bivec3dc(bivec3dc const&, bivec3dc const&)>(twdg1),
                      sol::resolve<vec3dc(bivec3dc const&, vec3dc const&)>(twdg1),
                      sol::resolve<vec3dc(vec3dc const&, bivec3dc const&)>(twdg1),
                      sol::resolve<scalar3dc(vec3dc const&, vec3dc const&)>(twdg1)));
    cga.set_function(
        "rtwdg1",
        sol::overload(
            sol::resolve<pscalar2dc(trivec2dc const&, trivec2dc const&)>(rtwdg1),
            sol::resolve<trivec2dc(trivec2dc const&, bivec2dc const&)>(rtwdg1),
            sol::resolve<trivec2dc(bivec2dc const&, trivec2dc const&)>(rtwdg1),
            sol::resolve<bivec2dc(trivec2dc const&, vec2dc const&)>(rtwdg1),
            sol::resolve<bivec2dc(vec2dc const&, trivec2dc const&)>(rtwdg1),
            sol::resolve<vec2dc(trivec2dc const&, scalar2dc)>(rtwdg1),
            sol::resolve<vec2dc(scalar2dc, trivec2dc const&)>(rtwdg1),
            sol::resolve<bivec2dc(bivec2dc const&, bivec2dc const&)>(rtwdg1),
            sol::resolve<vec2dc(bivec2dc const&, vec2dc const&)>(rtwdg1),
            sol::resolve<vec2dc(vec2dc const&, bivec2dc const&)>(rtwdg1),
            sol::resolve<trivec3dc(trivec3dc const&, trivec3dc const&)>(rtwdg1),
            sol::resolve<bivec3dc(trivec3dc const&, bivec3dc const&)>(rtwdg1),
            sol::resolve<bivec3dc(bivec3dc const&, trivec3dc const&)>(rtwdg1),
            sol::resolve<vec3dc(trivec3dc const&, vec3dc const&)>(rtwdg1),
            sol::resolve<vec3dc(vec3dc const&, trivec3dc const&)>(rtwdg1),
            sol::resolve<vec3dc(bivec3dc const&, bivec3dc const&)>(rtwdg1)));
    sta.set_function(
        "twdg1",
        sol::overload(sol::resolve<trivec4ds(pscalar4ds, vec4ds const&)>(twdg1),
                      sol::resolve<trivec4ds(vec4ds const&, pscalar4ds)>(twdg1),
                      sol::resolve<bivec4ds(trivec4ds const&, vec4ds const&)>(twdg1),
                      sol::resolve<bivec4ds(vec4ds const&, trivec4ds const&)>(twdg1),
                      sol::resolve<trivec4ds(trivec4ds const&, bivec4ds const&)>(twdg1),
                      sol::resolve<trivec4ds(bivec4ds const&, trivec4ds const&)>(twdg1),
                      sol::resolve<bivec4ds(bivec4ds const&, bivec4ds const&)>(twdg1),
                      sol::resolve<vec4ds(bivec4ds const&, vec4ds const&)>(twdg1),
                      sol::resolve<vec4ds(vec4ds const&, bivec4ds const&)>(twdg1),
                      sol::resolve<scalar4ds(vec4ds const&, vec4ds const&)>(twdg1)));
    sta.set_function(
        "rtwdg1",
        sol::overload(
            sol::resolve<pscalar4ds(trivec4ds const&, trivec4ds const&)>(rtwdg1),
            sol::resolve<trivec4ds(trivec4ds const&, bivec4ds const&)>(rtwdg1),
            sol::resolve<trivec4ds(bivec4ds const&, trivec4ds const&)>(rtwdg1),
            sol::resolve<bivec4ds(trivec4ds const&, vec4ds const&)>(rtwdg1),
            sol::resolve<bivec4ds(vec4ds const&, trivec4ds const&)>(rtwdg1),
            sol::resolve<vec4ds(trivec4ds const&, scalar4ds)>(rtwdg1),
            sol::resolve<vec4ds(scalar4ds, trivec4ds const&)>(rtwdg1),
            sol::resolve<bivec4ds(bivec4ds const&, bivec4ds const&)>(rtwdg1),
            sol::resolve<vec4ds(bivec4ds const&, vec4ds const&)>(rtwdg1),
            sol::resolve<vec4ds(vec4ds const&, bivec4ds const&)>(rtwdg1)));
    // STA's metric-free gauge, the sum of the squared coefficients
    sta.set_function("coeff_sq",
                     sol::overload(sol::resolve<value_t(scalar4ds)>(coeff_sq),
                                   sol::resolve<value_t(vec4ds const&)>(coeff_sq),
                                   sol::resolve<value_t(bivec4ds const&)>(coeff_sq),
                                   sol::resolve<value_t(trivec4ds const&)>(coeff_sq),
                                   sol::resolve<value_t(pscalar4ds)>(coeff_sq),
                                   sol::resolve<value_t(mvec4ds_e const&)>(coeff_sq),
                                   sol::resolve<value_t(mvec4ds_u const&)>(coeff_sq),
                                   sol::resolve<value_t(mvec4ds const&)>(coeff_sq)));
    // cos / sin of an EGA multivector
    ega.set_function("cos", sol::overload(sol::resolve<mvec2d(mvec2d const&)>(cos),
                                          sol::resolve<mvec3d(mvec3d const&)>(cos)));
    ega.set_function("sin", sol::overload(sol::resolve<mvec2d(mvec2d const&)>(sin),
                                          sol::resolve<mvec3d(mvec3d const&)>(sin)));

    // ---- Phase 2a: PGA function parity with ga_py (generated via
    // utilities/gen_lua_overloads.py) ----

    // gr(): grade of a graded object (top-level hd::ga; also used by the dist
    // forwarders in register_forwarders())
    ega.set_function("gr", sol::overload(
                               // EGA
                               sol::resolve<size_t(scalar2d)>(gr),
                               sol::resolve<size_t(vec2d const&)>(gr),
                               sol::resolve<size_t(pscalar2d)>(gr),
                               sol::resolve<size_t(scalar3d)>(gr),
                               sol::resolve<size_t(vec3d const&)>(gr),
                               sol::resolve<size_t(bivec3d const&)>(gr),
                               sol::resolve<size_t(pscalar3d)>(gr)));
    pga.set_function("gr", sol::overload(
                               // PGA
                               sol::resolve<size_t(scalar2dp)>(gr),
                               sol::resolve<size_t(vec2dp const&)>(gr),
                               sol::resolve<size_t(bivec2dp const&)>(gr),
                               sol::resolve<size_t(pscalar2dp)>(gr),
                               sol::resolve<size_t(scalar3dp)>(gr),
                               sol::resolve<size_t(vec3dp const&)>(gr),
                               sol::resolve<size_t(bivec3dp const&)>(gr),
                               sol::resolve<size_t(trivec3dp const&)>(gr),
                               sol::resolve<size_t(pscalar3dp)>(gr)));
    sta.set_function("gr", sol::overload(
                               // STA
                               sol::resolve<size_t(scalar4ds)>(gr),
                               sol::resolve<size_t(vec4ds const&)>(gr),
                               sol::resolve<size_t(bivec4ds const&)>(gr),
                               sol::resolve<size_t(trivec4ds const&)>(gr),
                               sol::resolve<size_t(pscalar4ds)>(gr)));
    cga.set_function("gr", sol::overload(
                               // CGA
                               sol::resolve<size_t(scalar2dc)>(gr),
                               sol::resolve<size_t(vec2dc const&)>(gr),
                               sol::resolve<size_t(bivec2dc const&)>(gr),
                               sol::resolve<size_t(trivec2dc const&)>(gr),
                               sol::resolve<size_t(pscalar2dc)>(gr),
                               sol::resolve<size_t(scalar3dc)>(gr),
                               sol::resolve<size_t(vec3dc const&)>(gr),
                               sol::resolve<size_t(bivec3dc const&)>(gr),
                               sol::resolve<size_t(trivec3dc const&)>(gr),
                               sol::resolve<size_t(quadvec3dc const&)>(gr),
                               sol::resolve<size_t(pscalar3dc)>(gr)));

    pga.set_function("rinv",
                     sol::overload(sol::resolve<vec2dp(vec2dp const&)>(rinv),
                                   sol::resolve<bivec2dp(bivec2dp const&)>(rinv),
                                   sol::resolve<pscalar2dp(pscalar2dp)>(rinv),
                                   sol::resolve<mvec2dp_e(mvec2dp_e const&)>(rinv),
                                   sol::resolve<mvec2dp_u(mvec2dp_u const&)>(rinv),
                                   sol::resolve<mvec2dp(mvec2dp const&)>(rinv),
                                   sol::resolve<vec3dp(vec3dp const&)>(rinv),
                                   sol::resolve<bivec3dp(bivec3dp const&)>(rinv),
                                   sol::resolve<trivec3dp(trivec3dp const&)>(rinv),
                                   sol::resolve<pscalar3dp(pscalar3dp)>(rinv),
                                   sol::resolve<mvec3dp_e(mvec3dp_e const&)>(rinv),
                                   sol::resolve<mvec3dp_u(mvec3dp_u const&)>(rinv),
                                   sol::resolve<mvec3dp(mvec3dp const&)>(rinv)));
    cga.set_function("rinv", sol::overload(
                                 // cga
                                 sol::resolve<scalar2dc(scalar2dc)>(rinv),
                                 sol::resolve<vec2dc(vec2dc const&)>(rinv),
                                 sol::resolve<bivec2dc(bivec2dc const&)>(rinv),
                                 sol::resolve<trivec2dc(trivec2dc const&)>(rinv),
                                 sol::resolve<pscalar2dc(pscalar2dc)>(rinv),
                                 sol::resolve<mvec2dc_e(mvec2dc_e const&)>(rinv),
                                 sol::resolve<mvec2dc_u(mvec2dc_u const&)>(rinv),
                                 sol::resolve<mvec2dc(mvec2dc const&)>(rinv),
                                 sol::resolve<scalar3dc(scalar3dc)>(rinv),
                                 sol::resolve<vec3dc(vec3dc const&)>(rinv),
                                 sol::resolve<bivec3dc(bivec3dc const&)>(rinv),
                                 sol::resolve<trivec3dc(trivec3dc const&)>(rinv),
                                 sol::resolve<quadvec3dc(quadvec3dc const&)>(rinv),
                                 sol::resolve<pscalar3dc(pscalar3dc)>(rinv),
                                 sol::resolve<mvec3dc_e(mvec3dc_e const&)>(rinv),
                                 sol::resolve<mvec3dc_u(mvec3dc_u const&)>(rinv),
                                 sol::resolve<mvec3dc(mvec3dc const&)>(rinv)));

    pga.set_function(
        "move2dp_opt",
        sol::overload(
            sol::resolve<vec2dp(vec2dp const&, mvec2dp_u const&)>(move2dp_opt),
            sol::resolve<bivec2dp(bivec2dp const&, mvec2dp_u const&)>(move2dp_opt)));

    pga.set_function(
        "move3dp_opt",
        sol::overload(
            sol::resolve<vec3dp(vec3dp const&, mvec3dp_e const&)>(move3dp_opt),
            sol::resolve<bivec3dp(bivec3dp const&, mvec3dp_e const&)>(move3dp_opt),
            sol::resolve<trivec3dp(trivec3dp const&, mvec3dp_e const&)>(move3dp_opt)));

    pga.set_function(
        "invert_on",
        sol::overload(
            sol::resolve<vec2dp(vec2dp const&, vec2dp const&)>(invert_on),
            sol::resolve<bivec2dp(bivec2dp const&, vec2dp const&)>(invert_on),
            sol::resolve<vec3dp(vec3dp const&, vec3dp const&)>(invert_on),
            sol::resolve<bivec3dp(bivec3dp const&, vec3dp const&)>(invert_on),
            sol::resolve<trivec3dp(trivec3dp const&, vec3dp const&)>(invert_on)));
    cga.set_function(
        "invert_on",
        sol::overload(
            // cga
            sol::resolve<vec2dc(vec2dc const&, trivec2dc const&)>(invert_on),
            sol::resolve<bivec2dc(bivec2dc const&, trivec2dc const&)>(invert_on),
            sol::resolve<trivec2dc(trivec2dc const&, trivec2dc const&)>(invert_on),
            sol::resolve<vec3dc(vec3dc const&, quadvec3dc const&)>(invert_on),
            sol::resolve<bivec3dc(bivec3dc const&, quadvec3dc const&)>(invert_on),
            sol::resolve<trivec3dc(trivec3dc const&, quadvec3dc const&)>(invert_on),
            sol::resolve<quadvec3dc(quadvec3dc const&, quadvec3dc const&)>(invert_on)));

    // expand(): join of a point with a line/plane into the higher-grade flat
    // (operates on the PGA convenience types registered in
    // register_convenience_types -- hence the pga table, matching ga_py's pga.expand)
    pga.set_function(
        "expand",
        sol::overload(sol::resolve<line2d(point2d const&, line2d const&)>(expand),
                      sol::resolve<line3d(point3d const&, plane3d const&)>(expand),
                      sol::resolve<plane3d(point3d const&, line3d const&)>(expand),
                      sol::resolve<plane3d(line3d const&, plane3d const&)>(expand)));

    // pose <-> motor conversions (operate on the pose PODs)
    pga.set_function("motor_from_pose2dp",
                     sol::resolve<mvec2dp_u(pose2dp const&)>(motor_from_pose2dp));
    pga.set_function("motor_from_pose3dp",
                     sol::resolve<mvec3dp_e(pose3dp const&)>(motor_from_pose3dp));
    pga.set_function("pose2dp_from_motor",
                     sol::resolve<pose2dp(mvec2dp_u const&)>(pose2dp_from_motor));
    pga.set_function("pose3dp_from_motor",
                     sol::resolve<pose3dp(mvec3dp_e const&)>(pose3dp_from_motor));

    // ---- Phase 3c: STA-only functions (generated via utilities/gen_lua_overloads.py)
    // ----
    sta.set_function(
        "get_boost",
        sol::overload(sol::resolve<mvec4ds_e(bivec4ds const&, value_t)>(get_boost)));

    // the causal predicates take their tolerance explicitly as a second argument, like
    // is_congruent; the one-argument form keeps the default (eps_congruent)
    sta.set_function(
        "is_lightlike",
        sol::overload([](vec4ds const& v) { return is_lightlike(v); },
                      [](bivec4ds const& B) { return is_lightlike(B); },
                      [](trivec4ds const& t) { return is_lightlike(t); },
                      sol::resolve<bool(vec4ds const&, value_t)>(is_lightlike),
                      sol::resolve<bool(bivec4ds const&, value_t)>(is_lightlike),
                      sol::resolve<bool(trivec4ds const&, value_t)>(is_lightlike)));

    // the causal predicates take their tolerance explicitly as a second argument, like
    // is_congruent; the one-argument form keeps the default (eps_congruent)
    sta.set_function(
        "is_spacelike",
        sol::overload([](vec4ds const& v) { return is_spacelike(v); },
                      [](bivec4ds const& B) { return is_spacelike(B); },
                      [](trivec4ds const& t) { return is_spacelike(t); },
                      sol::resolve<bool(vec4ds const&, value_t)>(is_spacelike),
                      sol::resolve<bool(bivec4ds const&, value_t)>(is_spacelike),
                      sol::resolve<bool(trivec4ds const&, value_t)>(is_spacelike)));

    // the causal predicates take their tolerance explicitly as a second argument, like
    // is_congruent; the one-argument form keeps the default (eps_congruent)
    sta.set_function(
        "is_timelike",
        sol::overload([](vec4ds const& v) { return is_timelike(v); },
                      [](bivec4ds const& B) { return is_timelike(B); },
                      [](trivec4ds const& t) { return is_timelike(t); },
                      sol::resolve<bool(vec4ds const&, value_t)>(is_timelike),
                      sol::resolve<bool(bivec4ds const&, value_t)>(is_timelike),
                      sol::resolve<bool(trivec4ds const&, value_t)>(is_timelike)));

    sta.set_function("l_undual",
                     sol::overload(sol::resolve<pscalar4ds(scalar4ds)>(l_undual),
                                   sol::resolve<trivec4ds(vec4ds const&)>(l_undual),
                                   sol::resolve<bivec4ds(bivec4ds const&)>(l_undual),
                                   sol::resolve<vec4ds(trivec4ds const&)>(l_undual),
                                   sol::resolve<scalar4ds(pscalar4ds)>(l_undual),
                                   sol::resolve<mvec4ds_e(mvec4ds_e const&)>(l_undual),
                                   sol::resolve<mvec4ds_u(mvec4ds_u const&)>(l_undual),
                                   sol::resolve<mvec4ds(mvec4ds const&)>(l_undual)));

    sta.set_function("r_undual",
                     sol::overload(sol::resolve<pscalar4ds(scalar4ds)>(r_undual),
                                   sol::resolve<trivec4ds(vec4ds const&)>(r_undual),
                                   sol::resolve<bivec4ds(bivec4ds const&)>(r_undual),
                                   sol::resolve<vec4ds(trivec4ds const&)>(r_undual),
                                   sol::resolve<scalar4ds(pscalar4ds)>(r_undual),
                                   sol::resolve<mvec4ds_e(mvec4ds_e const&)>(r_undual),
                                   sol::resolve<mvec4ds_u(mvec4ds_u const&)>(r_undual),
                                   sol::resolve<mvec4ds(mvec4ds const&)>(r_undual)));

    sta.set_function(
        "rapidity",
        sol::overload(sol::resolve<value_t(vec4ds const&, vec4ds const&)>(rapidity)));

    sta.set_function("rel_bivec_split",
                     sol::overload(sol::resolve<bivec4ds(bivec4ds const&, vec4ds const&)>(
                         rel_bivec_split)));

    sta.set_function("rel_vec_split",
                     sol::overload(sol::resolve<bivec4ds(bivec4ds const&, vec4ds const&)>(
                         rel_vec_split)));

    sta.set_function(
        "space_split",
        sol::overload(sol::resolve<bivec4ds(vec4ds const&, vec4ds const&)>(space_split)));

    sta.set_function(
        "time_split",
        sol::overload(sol::resolve<scalar4ds(vec4ds const&, vec4ds const&)>(time_split)));

    cga.set_function(
        "transform",
        sol::overload(
            // cga
            sol::resolve<vec2dc(vec2dc const&, mvec2dc_e const&)>(transform),
            sol::resolve<bivec2dc(bivec2dc const&, mvec2dc_e const&)>(transform),
            sol::resolve<trivec2dc(trivec2dc const&, mvec2dc_e const&)>(transform),
            sol::resolve<vec3dc(vec3dc const&, mvec3dc_u const&)>(transform),
            sol::resolve<bivec3dc(bivec3dc const&, mvec3dc_u const&)>(transform),
            sol::resolve<trivec3dc(trivec3dc const&, mvec3dc_u const&)>(transform),
            sol::resolve<quadvec3dc(quadvec3dc const&, mvec3dc_u const&)>(transform)));
    sta.set_function(
        "transform",
        sol::overload(
            sol::resolve<vec4ds(vec4ds const&, mvec4ds_e const&)>(transform),
            sol::resolve<bivec4ds(bivec4ds const&, mvec4ds_e const&)>(transform),
            sol::resolve<trivec4ds(trivec4ds const&, mvec4ds_e const&)>(transform),
            sol::resolve<mvec4ds(mvec4ds const&, mvec4ds_e const&)>(transform)));

    sta.set_function(
        "transform_opt",
        sol::overload(
            sol::resolve<vec4ds(vec4ds const&, mvec4ds_e const&)>(transform_opt),
            sol::resolve<trivec4ds(trivec4ds const&, mvec4ds_e const&)>(transform_opt),
            sol::resolve<bivec4ds(bivec4ds const&, mvec4ds_e const&)>(transform_opt),
            sol::resolve<std::vector<vec4ds>(std::vector<vec4ds> const&,
                                             mvec4ds_e const&)>(transform_opt),
            sol::resolve<std::vector<trivec4ds>(std::vector<trivec4ds> const&,
                                                mvec4ds_e const&)>(transform_opt),
            sol::resolve<std::vector<bivec4ds>(std::vector<bivec4ds> const&,
                                               mvec4ds_e const&)>(transform_opt)));

    // ---- Phase 4: top-level helpers (unit conversions, rgr, sign). The
    // solver/integrator free functions lu_solve/lstsq_solve/rk4_* are skipped
    // (matrix/vector-span args don't map well to a Lua REPL). ----
    lua.set_function("Hz2radps", sol::overload(sol::resolve<value_t(value_t)>(Hz2radps)));

    lua.set_function("radps2Hz", sol::overload(sol::resolve<value_t(value_t)>(radps2Hz)));

    lua.set_function("radps2rpm",
                     sol::overload(sol::resolve<value_t(value_t)>(radps2rpm)));

    lua.set_function("rpm2radps",
                     sol::overload(sol::resolve<value_t(value_t)>(rpm2radps)));

    pga.set_function("rgr", sol::overload(sol::resolve<size_t(scalar2dp)>(rgr),
                                          sol::resolve<size_t(vec2dp const&)>(rgr),
                                          sol::resolve<size_t(bivec2dp const&)>(rgr),
                                          sol::resolve<size_t(pscalar2dp)>(rgr),
                                          sol::resolve<size_t(scalar3dp)>(rgr),
                                          sol::resolve<size_t(vec3dp const&)>(rgr),
                                          sol::resolve<size_t(bivec3dp const&)>(rgr),
                                          sol::resolve<size_t(trivec3dp const&)>(rgr),
                                          sol::resolve<size_t(pscalar3dp)>(rgr)));
    cga.set_function("rgr", sol::overload(sol::resolve<size_t(scalar2dc)>(rgr),
                                          sol::resolve<size_t(vec2dc const&)>(rgr),
                                          sol::resolve<size_t(bivec2dc const&)>(rgr),
                                          sol::resolve<size_t(trivec2dc const&)>(rgr),
                                          sol::resolve<size_t(pscalar2dc)>(rgr),
                                          sol::resolve<size_t(scalar3dc)>(rgr),
                                          sol::resolve<size_t(vec3dc const&)>(rgr),
                                          sol::resolve<size_t(bivec3dc const&)>(rgr),
                                          sol::resolve<size_t(trivec3dc const&)>(rgr),
                                          sol::resolve<size_t(quadvec3dc const&)>(rgr),
                                          sol::resolve<size_t(pscalar3dc)>(rgr)));

    lua.set_function("sign", sol::resolve<value_t(value_t)>(sign));
    // sign() is never zero (+1 at 0); signum() is the classical three-valued one
    lua.set_function("signum", sol::resolve<value_t(value_t)>(signum));

    // sizing a spring-damper for an explicit integrator: the critical damper of a
    // spring-inertia pair, and the stiffest spring an inertia carries at a step (its
    // stability margin `ratio` defaults to 1, as in C++)
    lua.set_function("critical_damping", &critical_damping);
    lua.set_function(
        "max_explicit_stiffness",
        sol::overload([](value_t I, value_t dt) { return max_explicit_stiffness(I, dt); },
                      [](value_t I, value_t dt, value_t ratio) {
                          return max_explicit_stiffness(I, dt, ratio);
                      }));
    // the viability (braking) bound: the largest acceleration from which a stop within
    // `distance` is still possible at the braking acceleration a_max, one step of dt late
    lua.set_function("stopping_accel_bound", &stopping_accel_bound);

    // Note:
    // - Geometric product is only available as operator*, not as
    // gpr() function
    // - Left/right contractions are only available as operator<<
    // and operator>>
    // - Many operations have both function and operator forms
    // available

    // ---- CGA (cga2dc / cga3dc) and the cross-algebra comparison tests ----
    cga.set_function("antidual",
                     sol::overload(sol::resolve<pscalar3dc(scalar3dc)>(antidual),
                                   sol::resolve<quadvec3dc(vec3dc const&)>(antidual),
                                   sol::resolve<trivec3dc(bivec3dc const&)>(antidual),
                                   sol::resolve<bivec3dc(trivec3dc const&)>(antidual),
                                   sol::resolve<vec3dc(quadvec3dc const&)>(antidual),
                                   sol::resolve<scalar3dc(pscalar3dc)>(antidual),
                                   sol::resolve<mvec3dc_u(mvec3dc_e const&)>(antidual),
                                   sol::resolve<mvec3dc_e(mvec3dc_u const&)>(antidual),
                                   sol::resolve<mvec3dc(mvec3dc const&)>(antidual)));

    cga.set_function("car",
                     sol::overload(sol::resolve<bivec2dc(vec2dc const&)>(car),
                                   sol::resolve<trivec2dc(bivec2dc const&)>(car),
                                   sol::resolve<pscalar2dc(trivec2dc const&)>(car),
                                   sol::resolve<trivec3dc(bivec3dc const&)>(car),
                                   sol::resolve<bivec3dc(vec3dc const&)>(car),
                                   sol::resolve<quadvec3dc(trivec3dc const&)>(car),
                                   sol::resolve<pscalar3dc(quadvec3dc const&)>(car)));

    cga.set_function("cconj",
                     sol::overload(sol::resolve<vec2dc(vec2dc const&)>(cconj),
                                   sol::resolve<bivec2dc(bivec2dc const&)>(cconj),
                                   sol::resolve<trivec2dc(trivec2dc const&)>(cconj),
                                   sol::resolve<vec3dc(vec3dc const&)>(cconj),
                                   sol::resolve<bivec3dc(bivec3dc const&)>(cconj),
                                   sol::resolve<trivec3dc(trivec3dc const&)>(cconj),
                                   sol::resolve<quadvec3dc(quadvec3dc const&)>(cconj)));

    cga.set_function("ccr",
                     sol::overload(sol::resolve<pscalar2dc(vec2dc const&)>(ccr),
                                   sol::resolve<trivec2dc(bivec2dc const&)>(ccr),
                                   sol::resolve<bivec2dc(trivec2dc const&)>(ccr),
                                   sol::resolve<pscalar3dc(vec3dc const&)>(ccr),
                                   sol::resolve<quadvec3dc(bivec3dc const&)>(ccr),
                                   sol::resolve<trivec3dc(trivec3dc const&)>(ccr),
                                   sol::resolve<bivec3dc(quadvec3dc const&)>(ccr)));

    cga.set_function("cen", sol::overload(sol::resolve<vec2dc(vec2dc const&)>(cen),
                                          sol::resolve<vec2dc(bivec2dc const&)>(cen),
                                          sol::resolve<vec2dc(trivec2dc const&)>(cen),
                                          sol::resolve<vec3dc(vec3dc const&)>(cen),
                                          sol::resolve<vec3dc(bivec3dc const&)>(cen),
                                          sol::resolve<vec3dc(trivec3dc const&)>(cen),
                                          sol::resolve<vec3dc(quadvec3dc const&)>(cen)));

    cga.set_function("is_flat",
                     sol::overload(
                         sol::resolve<bool(vec2dc const&, value_t)>(is_flat),
                         sol::resolve<bool(bivec2dc const&, value_t)>(is_flat),
                         sol::resolve<bool(trivec2dc const&, value_t)>(is_flat),
                         sol::resolve<bool(vec3dc const&, value_t)>(is_flat),
                         sol::resolve<bool(bivec3dc const&, value_t)>(is_flat),
                         sol::resolve<bool(trivec3dc const&, value_t)>(is_flat),
                         sol::resolve<bool(quadvec3dc const&, value_t)>(is_flat),
                         // default-tolerance forms (Lua has no default args)
                         [](vec2dc const& u) { return is_flat(u); },
                         [](bivec2dc const& u) { return is_flat(u); },
                         [](trivec2dc const& u) { return is_flat(u); },
                         [](vec3dc const& u) { return is_flat(u); },
                         [](bivec3dc const& u) { return is_flat(u); },
                         [](trivec3dc const& u) { return is_flat(u); },
                         [](quadvec3dc const& u) { return is_flat(u); }));

    cga.set_function("is_degenerate",
                     sol::overload(
                         sol::resolve<bool(vec2dc const&, value_t)>(is_degenerate),
                         sol::resolve<bool(bivec2dc const&, value_t)>(is_degenerate),
                         sol::resolve<bool(trivec2dc const&, value_t)>(is_degenerate),
                         sol::resolve<bool(vec3dc const&, value_t)>(is_degenerate),
                         sol::resolve<bool(bivec3dc const&, value_t)>(is_degenerate),
                         sol::resolve<bool(trivec3dc const&, value_t)>(is_degenerate),
                         sol::resolve<bool(quadvec3dc const&, value_t)>(is_degenerate),
                         // default-tolerance forms (Lua has no default args)
                         [](vec2dc const& u) { return is_degenerate(u); },
                         [](bivec2dc const& u) { return is_degenerate(u); },
                         [](trivec2dc const& u) { return is_degenerate(u); },
                         [](vec3dc const& u) { return is_degenerate(u); },
                         [](bivec3dc const& u) { return is_degenerate(u); },
                         [](trivec3dc const& u) { return is_degenerate(u); },
                         [](quadvec3dc const& u) { return is_degenerate(u); }));

    cga.set_function("is_round",
                     sol::overload(
                         sol::resolve<bool(vec2dc const&, value_t)>(is_round),
                         sol::resolve<bool(bivec2dc const&, value_t)>(is_round),
                         sol::resolve<bool(trivec2dc const&, value_t)>(is_round),
                         sol::resolve<bool(vec3dc const&, value_t)>(is_round),
                         sol::resolve<bool(bivec3dc const&, value_t)>(is_round),
                         sol::resolve<bool(trivec3dc const&, value_t)>(is_round),
                         sol::resolve<bool(quadvec3dc const&, value_t)>(is_round),
                         // default-tolerance forms (Lua has no default args)
                         [](vec2dc const& u) { return is_round(u); },
                         [](bivec2dc const& u) { return is_round(u); },
                         [](trivec2dc const& u) { return is_round(u); },
                         [](vec3dc const& u) { return is_round(u); },
                         [](bivec3dc const& u) { return is_round(u); },
                         [](trivec3dc const& u) { return is_round(u); },
                         [](quadvec3dc const& u) { return is_round(u); }));

    cga.set_function("radius",
                     sol::overload(sol::resolve<value_t(vec2dc const&)>(radius),
                                   sol::resolve<value_t(bivec2dc const&)>(radius),
                                   sol::resolve<value_t(trivec2dc const&)>(radius),
                                   sol::resolve<value_t(vec3dc const&)>(radius),
                                   sol::resolve<value_t(bivec3dc const&)>(radius),
                                   sol::resolve<value_t(trivec3dc const&)>(radius),
                                   sol::resolve<value_t(quadvec3dc const&)>(radius)));

    cga.set_function("position",
                     sol::overload(sol::resolve<vec2d(vec2dc const&)>(position),
                                   sol::resolve<vec2d(bivec2dc const&)>(position),
                                   sol::resolve<vec2d(trivec2dc const&)>(position),
                                   sol::resolve<vec3d(vec3dc const&)>(position),
                                   sol::resolve<vec3d(bivec3dc const&)>(position),
                                   sol::resolve<vec3d(trivec3dc const&)>(position),
                                   sol::resolve<vec3d(quadvec3dc const&)>(position)));

    cga.set_function("direction",
                     sol::overload(sol::resolve<vec2d(bivec2dc const&)>(direction),
                                   sol::resolve<vec2d(trivec2dc const&)>(direction),
                                   sol::resolve<vec3d(bivec3dc const&)>(direction),
                                   sol::resolve<vec3d(trivec3dc const&)>(direction),
                                   sol::resolve<vec3d(quadvec3dc const&)>(direction)));

    cga.set_function(
        "line2dc",
        sol::overload(
            sol::resolve<trivec2dc(value_t, value_t, value_t, value_t)>(line2dc),
            sol::resolve<trivec2dc(vec2d const&, vec2d const&)>(line2dc)));

    cga.set_function("center_nrm",
                     sol::overload(sol::resolve<value_t(vec2dc const&)>(center_nrm),
                                   sol::resolve<value_t(bivec2dc const&)>(center_nrm),
                                   sol::resolve<value_t(trivec2dc const&)>(center_nrm),
                                   sol::resolve<value_t(vec3dc const&)>(center_nrm),
                                   sol::resolve<value_t(bivec3dc const&)>(center_nrm),
                                   sol::resolve<value_t(trivec3dc const&)>(center_nrm),
                                   sol::resolve<value_t(quadvec3dc const&)>(center_nrm)));

    cga.set_function(
        "center_nrm_sq",
        sol::overload(sol::resolve<value_t(vec2dc const&)>(center_nrm_sq),
                      sol::resolve<value_t(bivec2dc const&)>(center_nrm_sq),
                      sol::resolve<value_t(trivec2dc const&)>(center_nrm_sq),
                      sol::resolve<value_t(vec3dc const&)>(center_nrm_sq),
                      sol::resolve<value_t(bivec3dc const&)>(center_nrm_sq),
                      sol::resolve<value_t(trivec3dc const&)>(center_nrm_sq),
                      sol::resolve<value_t(quadvec3dc const&)>(center_nrm_sq)));

    cga.set_function(
        "circle2dc",
        sol::overload(sol::resolve<trivec2dc(value_t, value_t, value_t)>(circle2dc),
                      // cga
                      sol::resolve<trivec2dc(vec2d const&, value_t)>(circle2dc)));

    cga.set_function(
        "circle3dc",
        sol::overload(
            sol::resolve<trivec3dc(value_t, value_t, value_t, value_t, value_t, value_t,
                                   value_t)>(circle3dc),
            // cga
            sol::resolve<trivec3dc(vec3d const&, value_t, vec3d const&)>(circle3dc)));

    cga.set_function("con",
                     sol::overload(sol::resolve<trivec2dc(vec2dc const&)>(con),
                                   sol::resolve<trivec2dc(bivec2dc const&)>(con),
                                   sol::resolve<trivec2dc(trivec2dc const&)>(con),
                                   sol::resolve<quadvec3dc(vec3dc const&)>(con),
                                   sol::resolve<quadvec3dc(bivec3dc const&)>(con),
                                   sol::resolve<quadvec3dc(trivec3dc const&)>(con),
                                   sol::resolve<quadvec3dc(quadvec3dc const&)>(con)));

    cga.set_function(
        "dipole2dc",
        sol::overload(
            sol::resolve<bivec2dc(value_t, value_t, value_t, value_t, value_t)>(
                dipole2dc),
            // cga
            sol::resolve<bivec2dc(vec2d const&, value_t, vec2d const&)>(dipole2dc)));

    cga.set_function(
        "dipole3dc",
        sol::overload(
            sol::resolve<bivec3dc(value_t, value_t, value_t, value_t, value_t, value_t,
                                  value_t)>(dipole3dc),
            // cga
            sol::resolve<bivec3dc(vec3d const&, value_t, vec3d const&)>(dipole3dc)));

    cga.set_function(
        "flat_bulk",
        sol::overload(sol::resolve<vec2dc(vec2dc const&)>(flat_bulk),
                      sol::resolve<bivec2dc(bivec2dc const&)>(flat_bulk),
                      sol::resolve<trivec2dc(trivec2dc const&)>(flat_bulk),
                      sol::resolve<vec3dc(vec3dc const&)>(flat_bulk),
                      sol::resolve<bivec3dc(bivec3dc const&)>(flat_bulk),
                      sol::resolve<trivec3dc(trivec3dc const&)>(flat_bulk),
                      sol::resolve<quadvec3dc(quadvec3dc const&)>(flat_bulk)));

    cga.set_function(
        "flat_bulk_nrm",
        sol::overload(sol::resolve<value_t(vec2dc const&)>(flat_bulk_nrm),
                      sol::resolve<value_t(bivec2dc const&)>(flat_bulk_nrm),
                      sol::resolve<value_t(trivec2dc const&)>(flat_bulk_nrm),
                      sol::resolve<value_t(vec3dc const&)>(flat_bulk_nrm),
                      sol::resolve<value_t(bivec3dc const&)>(flat_bulk_nrm),
                      sol::resolve<value_t(trivec3dc const&)>(flat_bulk_nrm),
                      sol::resolve<value_t(quadvec3dc const&)>(flat_bulk_nrm)));

    cga.set_function(
        "flat_bulk_nrm_sq",
        sol::overload(sol::resolve<value_t(vec2dc const&)>(flat_bulk_nrm_sq),
                      sol::resolve<value_t(bivec2dc const&)>(flat_bulk_nrm_sq),
                      sol::resolve<value_t(trivec2dc const&)>(flat_bulk_nrm_sq),
                      sol::resolve<value_t(vec3dc const&)>(flat_bulk_nrm_sq),
                      sol::resolve<value_t(bivec3dc const&)>(flat_bulk_nrm_sq),
                      sol::resolve<value_t(trivec3dc const&)>(flat_bulk_nrm_sq),
                      sol::resolve<value_t(quadvec3dc const&)>(flat_bulk_nrm_sq)));

    cga.set_function(
        "flat_point2dc",
        sol::overload(sol::resolve<bivec2dc(value_t, value_t)>(flat_point2dc),
                      // cga
                      sol::resolve<bivec2dc(vec2d const&)>(flat_point2dc)));

    cga.set_function(
        "flat_point3dc",
        sol::overload(sol::resolve<bivec3dc(value_t, value_t, value_t)>(flat_point3dc),
                      // cga
                      sol::resolve<bivec3dc(vec3d const&)>(flat_point3dc)));

    cga.set_function(
        "flat_weight",
        sol::overload(sol::resolve<vec2dc(vec2dc const&)>(flat_weight),
                      sol::resolve<bivec2dc(bivec2dc const&)>(flat_weight),
                      sol::resolve<trivec2dc(trivec2dc const&)>(flat_weight),
                      sol::resolve<vec3dc(vec3dc const&)>(flat_weight),
                      sol::resolve<bivec3dc(bivec3dc const&)>(flat_weight),
                      sol::resolve<trivec3dc(trivec3dc const&)>(flat_weight),
                      sol::resolve<quadvec3dc(quadvec3dc const&)>(flat_weight)));

    cga.set_function(
        "flat_weight_nrm",
        sol::overload(sol::resolve<value_t(vec2dc const&)>(flat_weight_nrm),
                      sol::resolve<value_t(bivec2dc const&)>(flat_weight_nrm),
                      sol::resolve<value_t(trivec2dc const&)>(flat_weight_nrm),
                      sol::resolve<value_t(vec3dc const&)>(flat_weight_nrm),
                      sol::resolve<value_t(bivec3dc const&)>(flat_weight_nrm),
                      sol::resolve<value_t(trivec3dc const&)>(flat_weight_nrm),
                      sol::resolve<value_t(quadvec3dc const&)>(flat_weight_nrm)));

    cga.set_function(
        "flat_weight_nrm_sq",
        sol::overload(sol::resolve<value_t(vec2dc const&)>(flat_weight_nrm_sq),
                      sol::resolve<value_t(bivec2dc const&)>(flat_weight_nrm_sq),
                      sol::resolve<value_t(trivec2dc const&)>(flat_weight_nrm_sq),
                      sol::resolve<value_t(vec3dc const&)>(flat_weight_nrm_sq),
                      sol::resolve<value_t(bivec3dc const&)>(flat_weight_nrm_sq),
                      sol::resolve<value_t(trivec3dc const&)>(flat_weight_nrm_sq),
                      sol::resolve<value_t(quadvec3dc const&)>(flat_weight_nrm_sq)));

    cga.set_function(
        "get_dilation",
        sol::overload(
            sol::resolve<mvec2dc_e(value_t, value_t, value_t)>(get_dilation),
            sol::resolve<mvec3dc_u(value_t, value_t, value_t, value_t)>(get_dilation)));

    cga.set_function(
        "get_loxodromic",
        sol::overload(
            sol::resolve<mvec3dc_u(bivec3dc const&, value_t, value_t)>(get_loxodromic)));

    cga.set_function(
        "get_rotation",
        sol::overload(sol::resolve<mvec2dc_e(value_t, value_t, value_t)>(get_rotation),
                      sol::resolve<mvec3dc_u(value_t, value_t, value_t, value_t, value_t,
                                             value_t, value_t)>(get_rotation)));

    cga.set_function(
        "get_translation",
        sol::overload(
            sol::resolve<mvec2dc_e(value_t, value_t)>(get_translation),
            sol::resolve<mvec3dc_u(value_t, value_t, value_t)>(get_translation)));

    cga.set_function("get_transversion",
                     sol::overload(sol::resolve<mvec3dc_u(value_t, value_t, value_t)>(
                         get_transversion)));

    cga.set_function("l_antidual",
                     sol::overload(sol::resolve<pscalar2dc(scalar2dc)>(l_antidual),
                                   sol::resolve<trivec2dc(vec2dc const&)>(l_antidual),
                                   sol::resolve<bivec2dc(bivec2dc const&)>(l_antidual),
                                   sol::resolve<vec2dc(trivec2dc const&)>(l_antidual),
                                   sol::resolve<scalar2dc(pscalar2dc)>(l_antidual),
                                   sol::resolve<mvec2dc_e(mvec2dc_e const&)>(l_antidual),
                                   sol::resolve<mvec2dc_u(mvec2dc_u const&)>(l_antidual),
                                   sol::resolve<mvec2dc(mvec2dc const&)>(l_antidual)));

    cga.set_function(
        "line3dc",
        sol::overload(
            sol::resolve<trivec3dc(value_t, value_t, value_t, value_t, value_t, value_t)>(
                line3dc),
            // cga
            sol::resolve<trivec3dc(vec3d const&, vec3d const&)>(line3dc)));

    cga.set_function("par",
                     sol::overload(sol::resolve<vec2dc(vec2dc const&)>(par),
                                   sol::resolve<bivec2dc(bivec2dc const&)>(par),
                                   sol::resolve<trivec2dc(trivec2dc const&)>(par),
                                   sol::resolve<vec3dc(vec3dc const&)>(par),
                                   sol::resolve<bivec3dc(bivec3dc const&)>(par),
                                   sol::resolve<trivec3dc(trivec3dc const&)>(par),
                                   sol::resolve<quadvec3dc(quadvec3dc const&)>(par)));

    cga.set_function(
        "plane3dc",
        sol::overload(
            sol::resolve<quadvec3dc(value_t, value_t, value_t, value_t)>(plane3dc),
            // cga
            sol::resolve<quadvec3dc(vec3d const&, value_t)>(plane3dc)));

    cga.set_function("r_antidual",
                     sol::overload(sol::resolve<pscalar2dc(scalar2dc)>(r_antidual),
                                   sol::resolve<trivec2dc(vec2dc const&)>(r_antidual),
                                   sol::resolve<bivec2dc(bivec2dc const&)>(r_antidual),
                                   sol::resolve<vec2dc(trivec2dc const&)>(r_antidual),
                                   sol::resolve<scalar2dc(pscalar2dc)>(r_antidual),
                                   sol::resolve<mvec2dc_e(mvec2dc_e const&)>(r_antidual),
                                   sol::resolve<mvec2dc_u(mvec2dc_u const&)>(r_antidual),
                                   sol::resolve<mvec2dc(mvec2dc const&)>(r_antidual)));

    cga.set_function(
        "radius_nrm_sq",
        sol::overload(sol::resolve<value_t(vec2dc const&)>(radius_nrm_sq),
                      sol::resolve<value_t(bivec2dc const&)>(radius_nrm_sq),
                      sol::resolve<value_t(trivec2dc const&)>(radius_nrm_sq),
                      sol::resolve<value_t(vec3dc const&)>(radius_nrm_sq),
                      sol::resolve<value_t(bivec3dc const&)>(radius_nrm_sq),
                      sol::resolve<value_t(trivec3dc const&)>(radius_nrm_sq),
                      sol::resolve<value_t(quadvec3dc const&)>(radius_nrm_sq)));

    cga.set_function("radius_sq",
                     sol::overload(sol::resolve<value_t(vec2dc const&)>(radius_sq),
                                   sol::resolve<value_t(bivec2dc const&)>(radius_sq),
                                   sol::resolve<value_t(trivec2dc const&)>(radius_sq),
                                   sol::resolve<value_t(vec3dc const&)>(radius_sq),
                                   sol::resolve<value_t(bivec3dc const&)>(radius_sq),
                                   sol::resolve<value_t(trivec3dc const&)>(radius_sq),
                                   sol::resolve<value_t(quadvec3dc const&)>(radius_sq)));
    // worked constructions: a dipole's two points and the two-link inverse kinematics
    // as a circle / sphere meet (std::pair -> two Lua return values)
    cga.set_function("dipole_points",
                     sol::overload([](bivec2dc const& d) { return dipole_points(d); },
                                   [](bivec3dc const& d) { return dipole_points(d); }));
    cga.set_function("two_link_ik2dc",
                     [](value_t bx, value_t by, value_t tx, value_t ty, value_t L1,
                        value_t L2) { return two_link_ik2dc(bx, by, tx, ty, L1, L2); });
    cga.set_function("two_link_ik3dc",
                     [](value_t bx, value_t by, value_t bz, value_t tx, value_t ty,
                        value_t tz, value_t L1, value_t L2, quadvec3dc const& plane) {
                         return two_link_ik3dc(bx, by, bz, tx, ty, tz, L1, L2, plane);
                     });

    cga.set_function(
        "round_bulk",
        sol::overload(sol::resolve<vec2dc(vec2dc const&)>(round_bulk),
                      sol::resolve<bivec2dc(bivec2dc const&)>(round_bulk),
                      sol::resolve<trivec2dc(trivec2dc const&)>(round_bulk),
                      sol::resolve<vec3dc(vec3dc const&)>(round_bulk),
                      sol::resolve<bivec3dc(bivec3dc const&)>(round_bulk),
                      sol::resolve<trivec3dc(trivec3dc const&)>(round_bulk),
                      sol::resolve<quadvec3dc(quadvec3dc const&)>(round_bulk)));

    cga.set_function(
        "round_bulk_nrm",
        sol::overload(sol::resolve<value_t(vec2dc const&)>(round_bulk_nrm),
                      sol::resolve<value_t(bivec2dc const&)>(round_bulk_nrm),
                      sol::resolve<value_t(trivec2dc const&)>(round_bulk_nrm),
                      sol::resolve<value_t(vec3dc const&)>(round_bulk_nrm),
                      sol::resolve<value_t(bivec3dc const&)>(round_bulk_nrm),
                      sol::resolve<value_t(trivec3dc const&)>(round_bulk_nrm),
                      sol::resolve<value_t(quadvec3dc const&)>(round_bulk_nrm)));

    cga.set_function(
        "round_bulk_nrm_sq",
        sol::overload(sol::resolve<value_t(vec2dc const&)>(round_bulk_nrm_sq),
                      sol::resolve<value_t(bivec2dc const&)>(round_bulk_nrm_sq),
                      sol::resolve<value_t(trivec2dc const&)>(round_bulk_nrm_sq),
                      sol::resolve<value_t(vec3dc const&)>(round_bulk_nrm_sq),
                      sol::resolve<value_t(bivec3dc const&)>(round_bulk_nrm_sq),
                      sol::resolve<value_t(trivec3dc const&)>(round_bulk_nrm_sq),
                      sol::resolve<value_t(quadvec3dc const&)>(round_bulk_nrm_sq)));

    cga.set_function(
        "round_point2dc",
        sol::overload(sol::resolve<vec2dc(value_t, value_t, value_t)>(round_point2dc),
                      // cga
                      sol::resolve<vec2dc(vec2d const&, value_t)>(round_point2dc)));

    cga.set_function(
        "round_point3dc",
        sol::overload(
            sol::resolve<vec3dc(value_t, value_t, value_t, value_t)>(round_point3dc),
            // cga
            sol::resolve<vec3dc(vec3d const&, value_t)>(round_point3dc)));

    cga.set_function(
        "round_weight",
        sol::overload(sol::resolve<vec2dc(vec2dc const&)>(round_weight),
                      sol::resolve<bivec2dc(bivec2dc const&)>(round_weight),
                      sol::resolve<trivec2dc(trivec2dc const&)>(round_weight),
                      sol::resolve<vec3dc(vec3dc const&)>(round_weight),
                      sol::resolve<bivec3dc(bivec3dc const&)>(round_weight),
                      sol::resolve<trivec3dc(trivec3dc const&)>(round_weight),
                      sol::resolve<quadvec3dc(quadvec3dc const&)>(round_weight)));

    cga.set_function(
        "round_weight_nrm",
        sol::overload(sol::resolve<value_t(vec2dc const&)>(round_weight_nrm),
                      sol::resolve<value_t(bivec2dc const&)>(round_weight_nrm),
                      sol::resolve<value_t(trivec2dc const&)>(round_weight_nrm),
                      sol::resolve<value_t(vec3dc const&)>(round_weight_nrm),
                      sol::resolve<value_t(bivec3dc const&)>(round_weight_nrm),
                      sol::resolve<value_t(trivec3dc const&)>(round_weight_nrm),
                      sol::resolve<value_t(quadvec3dc const&)>(round_weight_nrm)));

    cga.set_function(
        "round_weight_nrm_sq",
        sol::overload(sol::resolve<value_t(vec2dc const&)>(round_weight_nrm_sq),
                      sol::resolve<value_t(bivec2dc const&)>(round_weight_nrm_sq),
                      sol::resolve<value_t(trivec2dc const&)>(round_weight_nrm_sq),
                      sol::resolve<value_t(vec3dc const&)>(round_weight_nrm_sq),
                      sol::resolve<value_t(bivec3dc const&)>(round_weight_nrm_sq),
                      sol::resolve<value_t(trivec3dc const&)>(round_weight_nrm_sq),
                      sol::resolve<value_t(quadvec3dc const&)>(round_weight_nrm_sq)));

    cga.set_function(
        "sphere3dc",
        sol::overload(
            sol::resolve<quadvec3dc(value_t, value_t, value_t, value_t)>(sphere3dc),
            // cga
            sol::resolve<quadvec3dc(vec3d const&, value_t)>(sphere3dc)));

    ega.set_function(
        "is_close",
        sol::overload(
            sol::resolve<bool(scalar2d, scalar2d, value_t)>(is_close),
            sol::resolve<bool(vec2d const&, vec2d const&, value_t)>(is_close),
            sol::resolve<bool(pscalar2d, pscalar2d, value_t)>(is_close),
            sol::resolve<bool(mvec2d_e const&, mvec2d_e const&, value_t)>(is_close),
            sol::resolve<bool(scalar3d, scalar3d, value_t)>(is_close),
            sol::resolve<bool(vec3d const&, vec3d const&, value_t)>(is_close),
            sol::resolve<bool(bivec3d const&, bivec3d const&, value_t)>(is_close),
            sol::resolve<bool(pscalar3d, pscalar3d, value_t)>(is_close),
            sol::resolve<bool(mvec3d_e const&, mvec3d_e const&, value_t)>(is_close),
            // ega
            sol::resolve<bool(mvec2d const&, mvec2d const&, value_t)>(is_close),
            sol::resolve<bool(mvec3d_u const&, mvec3d_u const&, value_t)>(is_close),
            sol::resolve<bool(mvec3d const&, mvec3d const&, value_t)>(is_close),
            // default-tolerance forms (Lua has no default args)
            [](scalar2d a, scalar2d b) { return is_close(a, b); },
            [](vec2d const& a, vec2d const& b) { return is_close(a, b); },
            [](pscalar2d a, pscalar2d b) { return is_close(a, b); },
            [](mvec2d_e const& a, mvec2d_e const& b) { return is_close(a, b); },
            [](scalar3d a, scalar3d b) { return is_close(a, b); },
            [](vec3d const& a, vec3d const& b) { return is_close(a, b); },
            [](bivec3d const& a, bivec3d const& b) { return is_close(a, b); },
            [](pscalar3d a, pscalar3d b) { return is_close(a, b); },
            [](mvec3d_e const& a, mvec3d_e const& b) { return is_close(a, b); },
            [](mvec2d const& a, mvec2d const& b) { return is_close(a, b); },
            [](mvec3d_u const& a, mvec3d_u const& b) { return is_close(a, b); },
            [](mvec3d const& a, mvec3d const& b) { return is_close(a, b); }));
    pga.set_function(
        "is_close",
        sol::overload(
            sol::resolve<bool(scalar2dp, scalar2dp, value_t)>(is_close),
            sol::resolve<bool(vec2dp const&, vec2dp const&, value_t)>(is_close),
            sol::resolve<bool(bivec2dp const&, bivec2dp const&, value_t)>(is_close),
            sol::resolve<bool(pscalar2dp, pscalar2dp, value_t)>(is_close),
            sol::resolve<bool(mvec2dp_u const&, mvec2dp_u const&, value_t)>(is_close),
            sol::resolve<bool(scalar3dp, scalar3dp, value_t)>(is_close),
            sol::resolve<bool(vec3dp const&, vec3dp const&, value_t)>(is_close),
            sol::resolve<bool(bivec3dp const&, bivec3dp const&, value_t)>(is_close),
            sol::resolve<bool(trivec3dp const&, trivec3dp const&, value_t)>(is_close),
            sol::resolve<bool(pscalar3dp, pscalar3dp, value_t)>(is_close),
            sol::resolve<bool(mvec3dp_e const&, mvec3dp_e const&, value_t)>(is_close),
            // pga
            sol::resolve<bool(mvec2dp_e const&, mvec2dp_e const&, value_t)>(is_close),
            sol::resolve<bool(mvec2dp const&, mvec2dp const&, value_t)>(is_close),
            sol::resolve<bool(mvec3dp_u const&, mvec3dp_u const&, value_t)>(is_close),
            sol::resolve<bool(mvec3dp const&, mvec3dp const&, value_t)>(is_close),
            // default-tolerance forms (Lua has no default args)
            [](scalar2dp a, scalar2dp b) { return is_close(a, b); },
            [](vec2dp const& a, vec2dp const& b) { return is_close(a, b); },
            [](bivec2dp const& a, bivec2dp const& b) { return is_close(a, b); },
            [](pscalar2dp a, pscalar2dp b) { return is_close(a, b); },
            [](mvec2dp_u const& a, mvec2dp_u const& b) { return is_close(a, b); },
            [](scalar3dp a, scalar3dp b) { return is_close(a, b); },
            [](vec3dp const& a, vec3dp const& b) { return is_close(a, b); },
            [](bivec3dp const& a, bivec3dp const& b) { return is_close(a, b); },
            [](trivec3dp const& a, trivec3dp const& b) { return is_close(a, b); },
            [](pscalar3dp a, pscalar3dp b) { return is_close(a, b); },
            [](mvec3dp_e const& a, mvec3dp_e const& b) { return is_close(a, b); },
            [](mvec2dp_e const& a, mvec2dp_e const& b) { return is_close(a, b); },
            [](mvec2dp const& a, mvec2dp const& b) { return is_close(a, b); },
            [](mvec3dp_u const& a, mvec3dp_u const& b) { return is_close(a, b); },
            [](mvec3dp const& a, mvec3dp const& b) { return is_close(a, b); }));
    cga.set_function(
        "is_close",
        sol::overload(
            sol::resolve<bool(scalar2dc, scalar2dc, value_t)>(is_close),
            sol::resolve<bool(vec2dc const&, vec2dc const&, value_t)>(is_close),
            sol::resolve<bool(bivec2dc const&, bivec2dc const&, value_t)>(is_close),
            sol::resolve<bool(trivec2dc const&, trivec2dc const&, value_t)>(is_close),
            sol::resolve<bool(pscalar2dc, pscalar2dc, value_t)>(is_close),
            sol::resolve<bool(mvec2dc_e const&, mvec2dc_e const&, value_t)>(is_close),
            sol::resolve<bool(mvec2dc_u const&, mvec2dc_u const&, value_t)>(is_close),
            sol::resolve<bool(mvec2dc const&, mvec2dc const&, value_t)>(is_close),
            sol::resolve<bool(scalar3dc, scalar3dc, value_t)>(is_close),
            sol::resolve<bool(vec3dc const&, vec3dc const&, value_t)>(is_close),
            sol::resolve<bool(bivec3dc const&, bivec3dc const&, value_t)>(is_close),
            sol::resolve<bool(trivec3dc const&, trivec3dc const&, value_t)>(is_close),
            sol::resolve<bool(quadvec3dc const&, quadvec3dc const&, value_t)>(is_close),
            sol::resolve<bool(pscalar3dc, pscalar3dc, value_t)>(is_close),
            sol::resolve<bool(mvec3dc_e const&, mvec3dc_e const&, value_t)>(is_close),
            sol::resolve<bool(mvec3dc_u const&, mvec3dc_u const&, value_t)>(is_close),
            sol::resolve<bool(mvec3dc const&, mvec3dc const&, value_t)>(is_close),
            // default-tolerance forms (Lua has no default args)
            [](scalar2dc a, scalar2dc b) { return is_close(a, b); },
            [](vec2dc const& a, vec2dc const& b) { return is_close(a, b); },
            [](bivec2dc const& a, bivec2dc const& b) { return is_close(a, b); },
            [](trivec2dc const& a, trivec2dc const& b) { return is_close(a, b); },
            [](pscalar2dc a, pscalar2dc b) { return is_close(a, b); },
            [](mvec2dc_e const& a, mvec2dc_e const& b) { return is_close(a, b); },
            [](mvec2dc_u const& a, mvec2dc_u const& b) { return is_close(a, b); },
            [](mvec2dc const& a, mvec2dc const& b) { return is_close(a, b); },
            [](scalar3dc a, scalar3dc b) { return is_close(a, b); },
            [](vec3dc const& a, vec3dc const& b) { return is_close(a, b); },
            [](bivec3dc const& a, bivec3dc const& b) { return is_close(a, b); },
            [](trivec3dc const& a, trivec3dc const& b) { return is_close(a, b); },
            [](quadvec3dc const& a, quadvec3dc const& b) { return is_close(a, b); },
            [](pscalar3dc a, pscalar3dc b) { return is_close(a, b); },
            [](mvec3dc_e const& a, mvec3dc_e const& b) { return is_close(a, b); },
            [](mvec3dc_u const& a, mvec3dc_u const& b) { return is_close(a, b); },
            [](mvec3dc const& a, mvec3dc const& b) { return is_close(a, b); }));
    sta.set_function(
        "is_close",
        sol::overload(
            sol::resolve<bool(scalar4ds, scalar4ds, value_t)>(is_close),
            sol::resolve<bool(vec4ds const&, vec4ds const&, value_t)>(is_close),
            sol::resolve<bool(bivec4ds const&, bivec4ds const&, value_t)>(is_close),
            sol::resolve<bool(trivec4ds const&, trivec4ds const&, value_t)>(is_close),
            sol::resolve<bool(pscalar4ds, pscalar4ds, value_t)>(is_close),
            sol::resolve<bool(mvec4ds_e const&, mvec4ds_e const&, value_t)>(is_close),
            // sta
            sol::resolve<bool(mvec4ds_u const&, mvec4ds_u const&, value_t)>(is_close),
            sol::resolve<bool(mvec4ds const&, mvec4ds const&, value_t)>(is_close),
            // default-tolerance forms (Lua has no default args)
            [](scalar4ds a, scalar4ds b) { return is_close(a, b); },
            [](vec4ds const& a, vec4ds const& b) { return is_close(a, b); },
            [](bivec4ds const& a, bivec4ds const& b) { return is_close(a, b); },
            [](trivec4ds const& a, trivec4ds const& b) { return is_close(a, b); },
            [](pscalar4ds a, pscalar4ds b) { return is_close(a, b); },
            [](mvec4ds_e const& a, mvec4ds_e const& b) { return is_close(a, b); },
            [](mvec4ds_u const& a, mvec4ds_u const& b) { return is_close(a, b); },
            [](mvec4ds const& a, mvec4ds const& b) { return is_close(a, b); }));

    cga.set_function(
        "is_same_transform",
        sol::overload(sol::resolve<bool(mvec2dc_e const&, mvec2dc_e const&, value_t)>(
                          is_same_transform),
                      sol::resolve<bool(mvec3dc_u const&, mvec3dc_u const&, value_t)>(
                          is_same_transform)));
    sta.set_function(
        "is_same_transform",
        sol::overload(sol::resolve<bool(mvec4ds_e const&, mvec4ds_e const&, value_t)>(
            is_same_transform)));

    ega.set_function(
        "is_same_rotation",
        sol::overload(sol::resolve<bool(mvec2d_e const&, mvec2d_e const&, value_t)>(
                          is_same_rotation),
                      sol::resolve<bool(mvec3d_e const&, mvec3d_e const&, value_t)>(
                          is_same_rotation)));

    pga.set_function(
        "is_same_motion",
        sol::overload(sol::resolve<bool(mvec2dp_u const&, mvec2dp_u const&, value_t)>(
                          is_same_motion),
                      sol::resolve<bool(mvec3dp_e const&, mvec3dp_e const&, value_t)>(
                          is_same_motion)));

    // the torque of a force line about a point: bulk(F) - r ^ att(F), the same
    // expression in 2d and 3d
    pga.set_function(
        "moment_about",
        sol::overload(
            sol::resolve<bivec2dp(vec2dp const&, bivec2dp const&)>(moment_about),
            sol::resolve<bivec3dp(vec3dp const&, bivec3dp const&)>(moment_about)));
    // a torque lifted to the bivector of zero weight whose bulk is it
    lua.set_function("couple", sol::overload([](pscalar2d M) { return couple(M); },
                                             [](bivec3d const& M) { return couple(M); }));

    // STA bivector structure: a simple bivector is a pure rotation or a pure boost,
    // and a general one splits into the two commuting parts
    sta.set_function(
        "is_simple",
        sol::overload([](bivec4ds const& B) { return is_simple(B); },
                      sol::resolve<bool(bivec4ds const&, value_t)>(is_simple)));
    sta.set_function("boost_part",
                     sol::overload(sol::resolve<bivec4ds(bivec4ds const&)>(boost_part)));
    sta.set_function("rot_part",
                     sol::overload(sol::resolve<bivec4ds(bivec4ds const&)>(rot_part)));

    // the dual basis of a frame: the vectors r_i with dot(a_i, r_j) = delta_ij.
    // Throws on a degenerate (linearly dependent) frame, which reaches Lua as an error.
    ega.set_function(
        "reciprocal_frame",
        sol::overload(
            sol::resolve<std::array<vec2d, 2>(vec2d const&, vec2d const&)>(
                reciprocal_frame),
            sol::resolve<std::array<vec3d, 3>(vec3d const&, vec3d const&, vec3d const&)>(
                reciprocal_frame)));

    // the dual basis of a spacetime frame: returns the four reciprocal vectors
    sta.set_function(
        "reciprocal_frame",
        sol::overload(sol::resolve<std::array<vec4ds, 4>(vec4ds const&, vec4ds const&,
                                                         vec4ds const&, vec4ds const&)>(
            reciprocal_frame)));
}

////////////////////////////////////////////////////////////////////////////////
// make defined constants available as global variables in lua
////////////////////////////////////////////////////////////////////////////////
void register_constants(sol::state& lua)
{
    // TODO: manipulate global lua metatable such that these entries
    //       cannot be modified by the user

    using namespace hd::ga;
    using namespace hd::ga::ega;
    using namespace hd::ga::cga;

    // general constants
    lua["eps"] = eps;                     // this is from ga_value_t.hpp,
                                          // while all else is from ga_usr_consts.hpp
    lua["eps_congruent"] = eps_congruent; // is_congruent's default tolerance

    // 2d constants
    lua["e1_2d"] = e1_2d; // as 2d vector
    lua["e2_2d"] = e2_2d;
    lua["x_dir_2d"] = x_dir_2d;
    lua["y_dir_2d"] = y_dir_2d;
    lua["O_2d"] = O_2d;

    lua["e1_2d_mv"] = e1_2d_mv; // as 2d multivector
    lua["e2_2d_mv"] = e2_2d_mv;

    lua["I_2d"] = I_2d; // as pscalar2d
    lua["e12_2d"] = I_2d;
    lua["I_2d_mv"] = I_2d_mv;     // as 2d multivector
    lua["I_2d_mv_e"] = I_2d_mv_e; // as even-grade 2d multivector

    lua["one_2d"] = one_2d;           // scalar 1
    lua["one_2d_mv"] = one_2d_mv;     // 1 as 2d multivector
    lua["one_2d_mv_e"] = one_2d_mv_e; // 1 as even-grade 2d multivector

    // 3d constants
    lua["e1_3d"] = e1_3d; // as 3d vector
    lua["e2_3d"] = e2_3d;
    lua["e3_3d"] = e3_3d;
    lua["x_dir_3d"] = x_dir_3d;
    lua["y_dir_3d"] = y_dir_3d;
    lua["z_dir_3d"] = z_dir_3d;
    lua["O_3d"] = O_3d;

    lua["e1_3d_mv"] = e1_3d_mv; // as 3d multivector
    lua["e2_3d_mv"] = e2_3d_mv;
    lua["e3_3d_mv"] = e3_3d_mv;

    lua["e23_3d"] = e23_3d; // as 3d bivector
    lua["e31_3d"] = e31_3d;
    lua["e12_3d"] = e12_3d;
    lua["yz_3d"] = yz_3d;
    lua["zx_3d"] = zx_3d;
    lua["xy_3d"] = xy_3d;


    lua["e23_3d_mv"] = e23_3d_mv; // as 3d multivector
    lua["e31_3d_mv"] = e31_3d_mv;
    lua["e12_3d_mv"] = e12_3d_mv;
    lua["e23_3d_mv_e"] = e23_3d_mv_e; // as even-grade 3d multivector
    lua["e31_3d_mv_e"] = e31_3d_mv_e;
    lua["e12_3d_mv_e"] = e12_3d_mv_e;

    lua["I_3d"] = I_3d; // as pscalar3d
    lua["e123_3d"] = e123_3d;
    lua["I_3d_mv"] = I_3d_mv;     // as 3d multivector
    lua["I_3d_mv_u"] = I_3d_mv_u; // as odd-grade 3d multivector

    lua["one_3d"] = one_3d;           // scalar 1
    lua["one_3d_mv"] = one_3d_mv;     // 1 as 3d multivector
    lua["one_3d_mv_e"] = one_3d_mv_e; // 1 as even-grade 3d multivector

    ////////////////////////////////////////////////////////////////////////////////
    // PGA 2dp constants
    ////////////////////////////////////////////////////////////////////////////////
    using namespace hd::ga::pga;

    // 2dp basis vectors
    lua["e1_2dp"] = e1_2dp;
    lua["e2_2dp"] = e2_2dp;
    lua["e3_2dp"] = e3_2dp;
    lua["O_2dp"] = O_2dp;

    // 2dp direction vectors
    lua["x_dir_2dp"] = x_dir_2dp;
    lua["y_dir_2dp"] = y_dir_2dp;

    // 2dp multivector versions
    lua["e1_2dp_mv"] = e1_2dp_mv;
    lua["e2_2dp_mv"] = e2_2dp_mv;
    lua["e3_2dp_mv"] = e3_2dp_mv;

    // 2dp bivectors
    lua["e31_2dp"] = e31_2dp;
    lua["e32_2dp"] = e32_2dp;
    lua["e12_2dp"] = e12_2dp;

    // 2dp axes as bivectors
    lua["x_axis_2dp"] = x_axis_2dp;
    lua["y_axis_2dp"] = y_axis_2dp;
    lua["H_2dp"] = H_2dp;

    // 2dp multivector / even-grade forms of bivectors
    lua["e31_2dp_mv"] = e31_2dp_mv;
    lua["e31_2dp_mv_e"] = e31_2dp_mv_e;
    lua["e32_2dp_mv"] = e32_2dp_mv;
    lua["e32_2dp_mv_e"] = e32_2dp_mv_e;
    lua["e12_2dp_mv"] = e12_2dp_mv;
    lua["e12_2dp_mv_e"] = e12_2dp_mv_e;

    // 2dp pseudoscalar
    lua["I_2dp"] = I_2dp;
    lua["e321_2dp"] = e321_2dp;
    lua["I_2dp_mv"] = I_2dp_mv;
    lua["I_2dp_mv_u"] = I_2dp_mv_u;

    // 2dp scalar one
    lua["one_2dp"] = one_2dp;
    lua["one_2dp_mv"] = one_2dp_mv;
    lua["one_2dp_mv_e"] = one_2dp_mv_e;

    ////////////////////////////////////////////////////////////////////////////////
    // PGA 3dp constants
    ////////////////////////////////////////////////////////////////////////////////

    // 3dp basis vectors
    lua["e1_3dp"] = e1_3dp;
    lua["e2_3dp"] = e2_3dp;
    lua["e3_3dp"] = e3_3dp;
    lua["e4_3dp"] = e4_3dp;
    lua["O_3dp"] = O_3dp;

    // 3dp direction vectors
    lua["x_dir_3dp"] = x_dir_3dp;
    lua["y_dir_3dp"] = y_dir_3dp;
    lua["z_dir_3dp"] = z_dir_3dp;

    // 3dp multivector versions
    lua["e1_3dp_mv"] = e1_3dp_mv;
    lua["e2_3dp_mv"] = e2_3dp_mv;
    lua["e3_3dp_mv"] = e3_3dp_mv;
    lua["e4_3dp_mv"] = e4_3dp_mv;

    // 3dp bivectors
    lua["e41_3dp"] = e41_3dp;
    lua["e42_3dp"] = e42_3dp;
    lua["e43_3dp"] = e43_3dp;
    lua["e23_3dp"] = e23_3dp;
    lua["e31_3dp"] = e31_3dp;
    lua["e12_3dp"] = e12_3dp;

    // 3dp axes as bivectors
    lua["x_axis_3dp"] = x_axis_3dp;
    lua["y_axis_3dp"] = y_axis_3dp;
    lua["z_axis_3dp"] = z_axis_3dp;

    // 3dp trivectors
    lua["e423_3dp"] = e423_3dp;
    lua["e431_3dp"] = e431_3dp;
    lua["e412_3dp"] = e412_3dp;
    lua["e321_3dp"] = e321_3dp;

    // 3dp planes
    lua["yz_3dp"] = yz_3dp;
    lua["zx_3dp"] = zx_3dp;
    lua["xy_3dp"] = xy_3dp;
    lua["H_3dp"] = H_3dp;

    // 3dp pseudoscalar
    lua["I_3dp"] = I_3dp;
    lua["e1234_3dp"] = e1234_3dp;

    // 3dp multivector / even-grade forms of bivectors
    lua["e41_3dp_mv"] = e41_3dp_mv;
    lua["e41_3dp_mv_e"] = e41_3dp_mv_e;
    lua["e42_3dp_mv"] = e42_3dp_mv;
    lua["e42_3dp_mv_e"] = e42_3dp_mv_e;
    lua["e43_3dp_mv"] = e43_3dp_mv;
    lua["e43_3dp_mv_e"] = e43_3dp_mv_e;
    lua["e23_3dp_mv"] = e23_3dp_mv;
    lua["e23_3dp_mv_e"] = e23_3dp_mv_e;
    lua["e31_3dp_mv"] = e31_3dp_mv;
    lua["e31_3dp_mv_e"] = e31_3dp_mv_e;
    lua["e12_3dp_mv"] = e12_3dp_mv;
    lua["e12_3dp_mv_e"] = e12_3dp_mv_e;

    // 3dp multivector forms of trivectors
    lua["e423_3dp_mv"] = e423_3dp_mv;
    lua["e431_3dp_mv"] = e431_3dp_mv;
    lua["e412_3dp_mv"] = e412_3dp_mv;
    lua["e321_3dp_mv"] = e321_3dp_mv;

    // 3dp pseudoscalar multivector forms
    lua["I_3dp_mv"] = I_3dp_mv;
    lua["I_3dp_mv_e"] = I_3dp_mv_e;

    // 3dp scalar one
    lua["one_3dp"] = one_3dp;
    lua["one_3dp_mv"] = one_3dp_mv;
    lua["one_3dp_mv_e"] = one_3dp_mv_e;

    ////////////////////////////////////////////////////////////////////////////////
    // STA constants (G(1,3,0))
    ////////////////////////////////////////////////////////////////////////////////
    using namespace hd::ga::sta;

    // STA basis vectors (g1..g4 spacelike/timelike)
    lua["g1_4ds"] = g1_4ds;
    lua["g2_4ds"] = g2_4ds;
    lua["g3_4ds"] = g3_4ds;
    lua["g4_4ds"] = g4_4ds;

    // STA basis vectors as multivectors
    lua["g1_4ds_mv"] = g1_4ds_mv;
    lua["g2_4ds_mv"] = g2_4ds_mv;
    lua["g3_4ds_mv"] = g3_4ds_mv;
    lua["g4_4ds_mv"] = g4_4ds_mv;

    // STA direction vectors
    lua["x_dir_4ds"] = x_dir_4ds;
    lua["y_dir_4ds"] = y_dir_4ds;
    lua["z_dir_4ds"] = z_dir_4ds;
    lua["t_dir_4ds"] = t_dir_4ds;

    // STA bivectors
    lua["g14_4ds"] = g14_4ds;
    lua["g24_4ds"] = g24_4ds;
    lua["g34_4ds"] = g34_4ds;
    lua["g23_4ds"] = g23_4ds;
    lua["g31_4ds"] = g31_4ds;
    lua["g12_4ds"] = g12_4ds;

    // STA bivectors as multivectors
    lua["g14_4ds_mv"] = g14_4ds_mv;
    lua["g24_4ds_mv"] = g24_4ds_mv;
    lua["g34_4ds_mv"] = g34_4ds_mv;
    lua["g23_4ds_mv"] = g23_4ds_mv;
    lua["g31_4ds_mv"] = g31_4ds_mv;
    lua["g12_4ds_mv"] = g12_4ds_mv;

    // STA bivectors as even-grade multivectors
    lua["g14_4ds_mv_e"] = g14_4ds_mv_e;
    lua["g24_4ds_mv_e"] = g24_4ds_mv_e;
    lua["g34_4ds_mv_e"] = g34_4ds_mv_e;
    lua["g23_4ds_mv_e"] = g23_4ds_mv_e;
    lua["g31_4ds_mv_e"] = g31_4ds_mv_e;
    lua["g12_4ds_mv_e"] = g12_4ds_mv_e;

    // STA trivectors
    lua["g234_4ds"] = g234_4ds;
    lua["g314_4ds"] = g314_4ds;
    lua["g124_4ds"] = g124_4ds;
    lua["g123_4ds"] = g123_4ds;

    // STA trivectors as multivectors
    lua["g234_4ds_mv"] = g234_4ds_mv;
    lua["g314_4ds_mv"] = g314_4ds_mv;
    lua["g124_4ds_mv"] = g124_4ds_mv;
    lua["g123_4ds_mv"] = g123_4ds_mv;

    // STA pseudoscalar
    lua["I_4ds"] = I_4ds;
    lua["g1234_4ds"] = g1234_4ds;
    lua["I_4ds_mv"] = I_4ds_mv;
    lua["I_4ds_mv_e"] = I_4ds_mv_e;

    // STA scalar one
    lua["one_4ds"] = one_4ds;
    lua["one_4ds_mv"] = one_4ds_mv;
    lua["one_4ds_mv_e"] = one_4ds_mv_e;

    // cga2dc constants
    lua["e1_2dc"] = e1_2dc;
    lua["e2_2dc"] = e2_2dc;
    lua["e3_2dc"] = e3_2dc;
    lua["e4_2dc"] = e4_2dc;
    lua["e1_2dc_mv"] = e1_2dc_mv;
    lua["e2_2dc_mv"] = e2_2dc_mv;
    lua["e3_2dc_mv"] = e3_2dc_mv;
    lua["e4_2dc_mv"] = e4_2dc_mv;
    lua["e31_2dc"] = e31_2dc;
    lua["e32_2dc"] = e32_2dc;
    lua["e12_2dc"] = e12_2dc;
    lua["e14_2dc"] = e14_2dc;
    lua["e24_2dc"] = e24_2dc;
    lua["e34_2dc"] = e34_2dc;
    lua["e31_2dc_mv"] = e31_2dc_mv;
    lua["e32_2dc_mv"] = e32_2dc_mv;
    lua["e12_2dc_mv"] = e12_2dc_mv;
    lua["e14_2dc_mv"] = e14_2dc_mv;
    lua["e24_2dc_mv"] = e24_2dc_mv;
    lua["e34_2dc_mv"] = e34_2dc_mv;
    lua["e31_2dc_mv_e"] = e31_2dc_mv_e;
    lua["e32_2dc_mv_e"] = e32_2dc_mv_e;
    lua["e12_2dc_mv_e"] = e12_2dc_mv_e;
    lua["e14_2dc_mv_e"] = e14_2dc_mv_e;
    lua["e24_2dc_mv_e"] = e24_2dc_mv_e;
    lua["e34_2dc_mv_e"] = e34_2dc_mv_e;
    lua["e314_2dc"] = e314_2dc;
    lua["e324_2dc"] = e324_2dc;
    lua["e124_2dc"] = e124_2dc;
    lua["e321_2dc"] = e321_2dc;
    lua["e314_2dc_mv"] = e314_2dc_mv;
    lua["e324_2dc_mv"] = e324_2dc_mv;
    lua["e124_2dc_mv"] = e124_2dc_mv;
    lua["e321_2dc_mv"] = e321_2dc_mv;
    lua["e314_2dc_mv_u"] = e314_2dc_mv_u;
    lua["e324_2dc_mv_u"] = e324_2dc_mv_u;
    lua["e124_2dc_mv_u"] = e124_2dc_mv_u;
    lua["e321_2dc_mv_u"] = e321_2dc_mv_u;
    lua["one_2dc"] = one_2dc;
    lua["one_2dc_mv"] = one_2dc_mv;
    lua["one_2dc_mv_e"] = one_2dc_mv_e;
    lua["e1234_2dc"] = e1234_2dc;
    lua["I_2dc"] = I_2dc;
    lua["I_2dc_mv"] = I_2dc_mv;
    lua["I_2dc_mv_e"] = I_2dc_mv_e;

    // cga3dc constants
    lua["e1_3dc"] = e1_3dc;
    lua["e2_3dc"] = e2_3dc;
    lua["e3_3dc"] = e3_3dc;
    lua["e4_3dc"] = e4_3dc;
    lua["e5_3dc"] = e5_3dc;
    lua["e_plus_3dc"] = e_plus_3dc; // the orthonormal pair of the null basis
    lua["e_minus_3dc"] = e_minus_3dc;
    lua["e1_3dc_mv"] = e1_3dc_mv;
    lua["e2_3dc_mv"] = e2_3dc_mv;
    lua["e3_3dc_mv"] = e3_3dc_mv;
    lua["e4_3dc_mv"] = e4_3dc_mv;
    lua["e5_3dc_mv"] = e5_3dc_mv;
    lua["e41_3dc"] = e41_3dc;
    lua["e42_3dc"] = e42_3dc;
    lua["e43_3dc"] = e43_3dc;
    lua["e23_3dc"] = e23_3dc;
    lua["e31_3dc"] = e31_3dc;
    lua["e12_3dc"] = e12_3dc;
    lua["e15_3dc"] = e15_3dc;
    lua["e25_3dc"] = e25_3dc;
    lua["e35_3dc"] = e35_3dc;
    lua["e45_3dc"] = e45_3dc;
    lua["e41_3dc_mv"] = e41_3dc_mv;
    lua["e42_3dc_mv"] = e42_3dc_mv;
    lua["e43_3dc_mv"] = e43_3dc_mv;
    lua["e23_3dc_mv"] = e23_3dc_mv;
    lua["e31_3dc_mv"] = e31_3dc_mv;
    lua["e12_3dc_mv"] = e12_3dc_mv;
    lua["e15_3dc_mv"] = e15_3dc_mv;
    lua["e25_3dc_mv"] = e25_3dc_mv;
    lua["e35_3dc_mv"] = e35_3dc_mv;
    lua["e45_3dc_mv"] = e45_3dc_mv;
    lua["e41_3dc_mv_e"] = e41_3dc_mv_e;
    lua["e42_3dc_mv_e"] = e42_3dc_mv_e;
    lua["e43_3dc_mv_e"] = e43_3dc_mv_e;
    lua["e23_3dc_mv_e"] = e23_3dc_mv_e;
    lua["e31_3dc_mv_e"] = e31_3dc_mv_e;
    lua["e12_3dc_mv_e"] = e12_3dc_mv_e;
    lua["e15_3dc_mv_e"] = e15_3dc_mv_e;
    lua["e25_3dc_mv_e"] = e25_3dc_mv_e;
    lua["e35_3dc_mv_e"] = e35_3dc_mv_e;
    lua["e45_3dc_mv_e"] = e45_3dc_mv_e;
    lua["e415_3dc"] = e415_3dc;
    lua["e425_3dc"] = e425_3dc;
    lua["e435_3dc"] = e435_3dc;
    lua["e235_3dc"] = e235_3dc;
    lua["e315_3dc"] = e315_3dc;
    lua["e125_3dc"] = e125_3dc;
    lua["e423_3dc"] = e423_3dc;
    lua["e431_3dc"] = e431_3dc;
    lua["e412_3dc"] = e412_3dc;
    lua["e321_3dc"] = e321_3dc;
    lua["e415_3dc_mv"] = e415_3dc_mv;
    lua["e425_3dc_mv"] = e425_3dc_mv;
    lua["e435_3dc_mv"] = e435_3dc_mv;
    lua["e235_3dc_mv"] = e235_3dc_mv;
    lua["e315_3dc_mv"] = e315_3dc_mv;
    lua["e125_3dc_mv"] = e125_3dc_mv;
    lua["e423_3dc_mv"] = e423_3dc_mv;
    lua["e431_3dc_mv"] = e431_3dc_mv;
    lua["e412_3dc_mv"] = e412_3dc_mv;
    lua["e321_3dc_mv"] = e321_3dc_mv;
    lua["e415_3dc_mv_u"] = e415_3dc_mv_u;
    lua["e425_3dc_mv_u"] = e425_3dc_mv_u;
    lua["e435_3dc_mv_u"] = e435_3dc_mv_u;
    lua["e235_3dc_mv_u"] = e235_3dc_mv_u;
    lua["e315_3dc_mv_u"] = e315_3dc_mv_u;
    lua["e125_3dc_mv_u"] = e125_3dc_mv_u;
    lua["e423_3dc_mv_u"] = e423_3dc_mv_u;
    lua["e431_3dc_mv_u"] = e431_3dc_mv_u;
    lua["e412_3dc_mv_u"] = e412_3dc_mv_u;
    lua["e321_3dc_mv_u"] = e321_3dc_mv_u;
    lua["e4235_3dc"] = e4235_3dc;
    lua["e4315_3dc"] = e4315_3dc;
    lua["e4125_3dc"] = e4125_3dc;
    lua["e3215_3dc"] = e3215_3dc;
    lua["e1234_3dc"] = e1234_3dc;
    lua["e4235_3dc_mv"] = e4235_3dc_mv;
    lua["e4315_3dc_mv"] = e4315_3dc_mv;
    lua["e4125_3dc_mv"] = e4125_3dc_mv;
    lua["e3215_3dc_mv"] = e3215_3dc_mv;
    lua["e1234_3dc_mv"] = e1234_3dc_mv;
    lua["e4235_3dc_mv_e"] = e4235_3dc_mv_e;
    lua["e4315_3dc_mv_e"] = e4315_3dc_mv_e;
    lua["e4125_3dc_mv_e"] = e4125_3dc_mv_e;
    lua["e3215_3dc_mv_e"] = e3215_3dc_mv_e;
    lua["e1234_3dc_mv_e"] = e1234_3dc_mv_e;
    lua["one_3dc"] = one_3dc;
    lua["one_3dc_mv"] = one_3dc_mv;
    lua["one_3dc_mv_e"] = one_3dc_mv_e;
    lua["e12345_3dc"] = e12345_3dc;
    lua["I_3dc"] = I_3dc;
    lua["I_3dc_mv"] = I_3dc_mv;
    lua["I_3dc_mv_u"] = I_3dc_mv_u;
}

////////////////////////////////////////////////////////////////////////////////
// Lua-level forwarders for the PGA contraction / expansion / projection /
// distance products. These are generic C++ `if constexpr` templates that cannot
// be bound by sol::resolve, so - exactly as the Python wrapper does in
// ga_py/python/ga_py/__init__.py - they are defined as thin Lua functions over the
// already-registered primitives (rwdg, wdg, the bulk/weight duals, unitize, the
// norms, att, gr). One definition works for every operand type because those
// primitives are themselves overloaded.
//
// pga2dp is odd-dimensional (single bulk_dual / weight_dual); pga3dp is
// even-dimensional (left/right l_bulk_dual / r_bulk_dual / l_weight_dual /
// r_weight_dual). The contraction/expansion side must match the operand side.
////////////////////////////////////////////////////////////////////////////////
void register_forwarders(sol::state& lua)
{
    // These live in the per-algebra tables, like every other operation and like
    // ga_py's pga.* / sta.* -- and every call INSIDE them must be qualified too:
    // after the move to per-algebra tables nothing is global any more, so an
    // unqualified rwdg() here is a nil call at RUNTIME. No input script exercises
    // these forwarders, so only calling them catches it
    // (ga_lua/input/test_forwarders.lua).
    lua.script(R"lua(
        -- PGA 2dp bulk/weight contractions:  rwdg(dual(a), b) / rwdg(a, dual(b))
        function pga.l_bulk_contract2dp(a, b)   return pga.rwdg(pga.bulk_dual(a), b)   end
        function pga.l_weight_contract2dp(a, b) return pga.rwdg(pga.weight_dual(a), b) end
        function pga.r_bulk_contract2dp(a, b)   return pga.rwdg(a, pga.bulk_dual(b))   end
        function pga.r_weight_contract2dp(a, b) return pga.rwdg(a, pga.weight_dual(b)) end

        -- PGA 2dp bulk/weight expansions:  wdg(dual(a), b) / wdg(a, dual(b))
        function pga.l_bulk_expand2dp(a, b)   return pga.wdg(pga.bulk_dual(a), b)   end
        function pga.l_weight_expand2dp(a, b) return pga.wdg(pga.weight_dual(a), b) end
        function pga.r_bulk_expand2dp(a, b)   return pga.wdg(a, pga.bulk_dual(b))   end
        function pga.r_weight_expand2dp(a, b) return pga.wdg(a, pga.weight_dual(b)) end

        -- PGA 3dp bulk/weight contractions (left/right complement variants)
        function pga.l_bulk_contract3dp(a, b)
            return pga.rwdg(pga.l_bulk_dual(a), b)
        end
        function pga.l_weight_contract3dp(a, b)
            return pga.rwdg(pga.l_weight_dual(a), b)
        end
        function pga.r_bulk_contract3dp(a, b)
            return pga.rwdg(a, pga.r_bulk_dual(b))
        end
        function pga.r_weight_contract3dp(a, b)
            return pga.rwdg(a, pga.r_weight_dual(b))
        end

        -- PGA 3dp bulk/weight expansions
        function pga.l_bulk_expand3dp(a, b)   return pga.wdg(pga.l_bulk_dual(a), b)   end
        function pga.l_weight_expand3dp(a, b) return pga.wdg(pga.l_weight_dual(a), b) end
        function pga.r_bulk_expand3dp(a, b)   return pga.wdg(a, pga.r_bulk_dual(b))   end
        function pga.r_weight_expand3dp(a, b) return pga.wdg(a, pga.r_weight_dual(b)) end

        -- NOTE what is NOT here any more: the projection / antiprojection families
        -- and dist2dp / dist3dp used to be reimplemented in this prelude. They are
        -- bound from C++ now (see "projections, antiprojections and distances"
        -- above), because their bodies carry a threshold, a blade-target guard and
        -- an if-constexpr dispatch that a prelude can only reproduce by copying
        -- constants -- and when it did, it drifted. What stays here is the other
        -- kind: each function below is a one-line composition of already-bound
        -- primitives, identical to its C++ body, so it cannot drift, and it covers
        -- every grade pair the composed rwdg / wdg / dual accept.

        -- STA4D expansions (generic C++ templates, mirroring ga_py's forwarders):
        --   l_expand4ds(a,b) = wdg(l_dual(a), b) ;  r_expand4ds(a,b) = wdg(a, r_dual(b))
        function sta.l_expand4ds(a, b) return sta.wdg(sta.l_dual(a), b) end
        function sta.r_expand4ds(a, b) return sta.wdg(a, sta.r_dual(b)) end

        -- CGA expansions (generic C++ templates, mirroring ga_py's forwarders); the
        -- 5d algebra takes the one dual for both sides, as its C++ forms do:
        --   l_expand2dc(a,b) = wdg(l_dual(a), b) ;  r_expand2dc(a,b) = wdg(a, r_dual(b))
        --   l_expand3dc(a,b) = wdg(dual(a), b)   ;  r_expand3dc(a,b) = wdg(a, dual(b))
        function cga.l_expand2dc(a, b) return cga.wdg(cga.l_dual(a), b) end
        function cga.r_expand2dc(a, b) return cga.wdg(a, cga.r_dual(b)) end
        function cga.l_expand3dc(a, b) return cga.wdg(cga.dual(a), b) end
        function cga.r_expand3dc(a, b) return cga.wdg(a, cga.dual(b)) end
    )lua");
}

////////////////////////////////////////////////////////////////////////////////
// PGA geometric convenience types: point / vector / line / plane. Each is a
// subclass of an already-registered value type (e.g. Point2dp : Vec2dp); it adds
// convenient coordinate constructors, and sol::base_classes lets every operation
// bound for the base accept the derived type (results come back as the base type,
// matching GA semantics). Must run AFTER the base value types are registered.
////////////////////////////////////////////////////////////////////////////////
void register_convenience_types(sol::state& lua)
{
    using namespace hd::ga;
    using namespace hd::ga::ega;
    using namespace hd::ga::pga;

    // 2d points / vectors (subclasses of the EGA Vec2d) and the 2dp line
    lua.new_usertype<point2d>(
        "point2d", sol::constructors<point2d(), point2d(value_t, value_t)>(),
        sol::base_classes, sol::bases<vec2d>(), sol::meta_function::to_string,
        [](point2d const& p) { return fmt::format("{}", p); },
        // operators inherited from vec2d: sol::base_classes converts a point2d
        // argument to vec2d, but Lua only reaches a metamethod present on THIS
        // metatable, so the set is repeated here
        sol::meta_function::addition,
        sol::overload(sol::resolve<mvec2d(vec2d const&, scalar2d)>(operator+),
                      sol::resolve<vec2d(vec2d const&, vec2d const&)>(operator+),
                      sol::resolve<mvec2d(vec2d const&, pscalar2d)>(operator+),
                      sol::resolve<mvec2d(vec2d const&, mvec2d_e const&)>(operator+),
                      sol::resolve<mvec2d(vec2d const&, mvec2d const&)>(operator+)),
        sol::meta_function::subtraction,
        sol::overload(sol::resolve<mvec2d(vec2d const&, scalar2d)>(operator-),
                      sol::resolve<vec2d(vec2d const&, vec2d const&)>(operator-),
                      sol::resolve<mvec2d(vec2d const&, pscalar2d)>(operator-),
                      sol::resolve<mvec2d(vec2d const&, mvec2d_e const&)>(operator-),
                      sol::resolve<mvec2d(vec2d const&, mvec2d const&)>(operator-)));

    lua.new_usertype<vector2d>(
        "vector2d", sol::constructors<vector2d(), vector2d(value_t, value_t)>(),
        sol::base_classes, sol::bases<vec2d>(), sol::meta_function::to_string,
        [](vector2d const& v) { return fmt::format("{}", v); },
        // operators inherited from vec2d: sol::base_classes converts a vector2d
        // argument to vec2d, but Lua only reaches a metamethod present on THIS
        // metatable, so the set is repeated here
        sol::meta_function::addition,
        sol::overload(sol::resolve<mvec2d(vec2d const&, scalar2d)>(operator+),
                      sol::resolve<vec2d(vec2d const&, vec2d const&)>(operator+),
                      sol::resolve<mvec2d(vec2d const&, pscalar2d)>(operator+),
                      sol::resolve<mvec2d(vec2d const&, mvec2d_e const&)>(operator+),
                      sol::resolve<mvec2d(vec2d const&, mvec2d const&)>(operator+)),
        sol::meta_function::subtraction,
        sol::overload(sol::resolve<mvec2d(vec2d const&, scalar2d)>(operator-),
                      sol::resolve<vec2d(vec2d const&, vec2d const&)>(operator-),
                      sol::resolve<mvec2d(vec2d const&, pscalar2d)>(operator-),
                      sol::resolve<mvec2d(vec2d const&, mvec2d_e const&)>(operator-),
                      sol::resolve<mvec2d(vec2d const&, mvec2d const&)>(operator-)));

    lua.new_usertype<point2dp>(
        "point2dp", sol::constructors<point2dp(), point2dp(value_t, value_t, value_t)>(),
        sol::base_classes, sol::bases<vec2dp>(), sol::meta_function::to_string,
        [](point2dp const& p) { return fmt::format("{}", p); },
        // operators inherited from vec2dp: sol::base_classes converts a point2dp
        // argument to vec2dp, but Lua only reaches a metamethod present on THIS
        // metatable, so the set is repeated here
        sol::meta_function::addition,
        sol::overload(sol::resolve<mvec2dp(vec2dp const&, scalar2dp)>(operator+),
                      sol::resolve<vec2dp(vec2dp const&, vec2dp const&)>(operator+),
                      sol::resolve<mvec2dp(vec2dp const&, bivec2dp const&)>(operator+),
                      sol::resolve<mvec2dp_u(vec2dp const&, pscalar2dp)>(operator+),
                      sol::resolve<mvec2dp(vec2dp const&, dualnum2dp const&)>(operator+),
                      sol::resolve<mvec2dp(vec2dp const&, mvec2dp_e const&)>(operator+),
                      sol::resolve<mvec2dp_u(vec2dp const&, mvec2dp_u const&)>(operator+),
                      sol::resolve<mvec2dp(vec2dp const&, mvec2dp const&)>(operator+)),
        sol::meta_function::subtraction,
        sol::overload(sol::resolve<mvec2dp(vec2dp const&, scalar2dp)>(operator-),
                      sol::resolve<vec2dp(vec2dp const&, vec2dp const&)>(operator-),
                      sol::resolve<mvec2dp(vec2dp const&, bivec2dp const&)>(operator-),
                      sol::resolve<mvec2dp_u(vec2dp const&, pscalar2dp)>(operator-),
                      sol::resolve<mvec2dp(vec2dp const&, dualnum2dp const&)>(operator-),
                      sol::resolve<mvec2dp(vec2dp const&, mvec2dp_e const&)>(operator-),
                      sol::resolve<mvec2dp_u(vec2dp const&, mvec2dp_u const&)>(operator-),
                      sol::resolve<mvec2dp(vec2dp const&, mvec2dp const&)>(operator-)));

    lua.new_usertype<line2d>(
        "line2d", sol::constructors<line2d(), line2d(value_t, value_t, value_t)>(),
        sol::base_classes, sol::bases<bivec2dp>(), sol::meta_function::to_string,
        [](line2d const& l) { return fmt::format("{}", l); },
        // operators inherited from bivec2dp: sol::base_classes converts a line2d
        // argument to bivec2dp, but Lua only reaches a metamethod present on THIS
        // metatable, so the set is repeated here
        sol::meta_function::addition,
        sol::overload(
            sol::resolve<mvec2dp_e(bivec2dp const&, scalar2dp)>(operator+),
            sol::resolve<mvec2dp(bivec2dp const&, vec2dp const&)>(operator+),
            sol::resolve<bivec2dp(bivec2dp const&, bivec2dp const&)>(operator+),
            sol::resolve<mvec2dp(bivec2dp const&, pscalar2dp)>(operator+),
            sol::resolve<mvec2dp(bivec2dp const&, dualnum2dp const&)>(operator+),
            sol::resolve<mvec2dp_e(bivec2dp const&, mvec2dp_e const&)>(operator+),
            sol::resolve<mvec2dp(bivec2dp const&, mvec2dp_u const&)>(operator+),
            sol::resolve<mvec2dp(bivec2dp const&, mvec2dp const&)>(operator+)),
        sol::meta_function::subtraction,
        sol::overload(
            sol::resolve<mvec2dp_e(bivec2dp const&, scalar2dp)>(operator-),
            sol::resolve<mvec2dp(bivec2dp const&, vec2dp const&)>(operator-),
            sol::resolve<bivec2dp(bivec2dp const&, bivec2dp const&)>(operator-),
            sol::resolve<mvec2dp(bivec2dp const&, pscalar2dp)>(operator-),
            sol::resolve<mvec2dp(bivec2dp const&, dualnum2dp const&)>(operator-),
            sol::resolve<mvec2dp_e(bivec2dp const&, mvec2dp_e const&)>(operator-),
            sol::resolve<mvec2dp(bivec2dp const&, mvec2dp_u const&)>(operator-),
            sol::resolve<mvec2dp(bivec2dp const&, mvec2dp const&)>(operator-)));

    // 3d points / vectors (subclasses of the EGA Vec3d), the 3dp line and plane
    lua.new_usertype<point3d>(
        "point3d", sol::constructors<point3d(), point3d(value_t, value_t, value_t)>(),
        sol::base_classes, sol::bases<vec3d>(), sol::meta_function::to_string,
        [](point3d const& p) { return fmt::format("{}", p); },
        // operators inherited from vec3d: sol::base_classes converts a point3d
        // argument to vec3d, but Lua only reaches a metamethod present on THIS
        // metatable, so the set is repeated here
        sol::meta_function::addition,
        sol::overload(sol::resolve<mvec3d(vec3d const&, scalar3d)>(operator+),
                      sol::resolve<vec3d(vec3d const&, vec3d const&)>(operator+),
                      sol::resolve<mvec3d(vec3d const&, bivec3d const&)>(operator+),
                      sol::resolve<mvec3d_u(vec3d const&, pscalar3d)>(operator+),
                      sol::resolve<mvec3d(vec3d const&, mvec3d_e const&)>(operator+),
                      sol::resolve<mvec3d_u(vec3d const&, mvec3d_u const&)>(operator+),
                      sol::resolve<mvec3d(vec3d const&, mvec3d const&)>(operator+)),
        sol::meta_function::subtraction,
        sol::overload(sol::resolve<mvec3d(vec3d const&, scalar3d)>(operator-),
                      sol::resolve<vec3d(vec3d const&, vec3d const&)>(operator-),
                      sol::resolve<mvec3d(vec3d const&, bivec3d const&)>(operator-),
                      sol::resolve<mvec3d_u(vec3d const&, pscalar3d)>(operator-),
                      sol::resolve<mvec3d(vec3d const&, mvec3d_e const&)>(operator-),
                      sol::resolve<mvec3d_u(vec3d const&, mvec3d_u const&)>(operator-),
                      sol::resolve<mvec3d(vec3d const&, mvec3d const&)>(operator-)));

    lua.new_usertype<vector3d>(
        "vector3d", sol::constructors<vector3d(), vector3d(value_t, value_t, value_t)>(),
        sol::base_classes, sol::bases<vec3d>(), sol::meta_function::to_string,
        [](vector3d const& v) { return fmt::format("{}", v); },
        // operators inherited from vec3d: sol::base_classes converts a vector3d
        // argument to vec3d, but Lua only reaches a metamethod present on THIS
        // metatable, so the set is repeated here
        sol::meta_function::addition,
        sol::overload(sol::resolve<mvec3d(vec3d const&, scalar3d)>(operator+),
                      sol::resolve<vec3d(vec3d const&, vec3d const&)>(operator+),
                      sol::resolve<mvec3d(vec3d const&, bivec3d const&)>(operator+),
                      sol::resolve<mvec3d_u(vec3d const&, pscalar3d)>(operator+),
                      sol::resolve<mvec3d(vec3d const&, mvec3d_e const&)>(operator+),
                      sol::resolve<mvec3d_u(vec3d const&, mvec3d_u const&)>(operator+),
                      sol::resolve<mvec3d(vec3d const&, mvec3d const&)>(operator+)),
        sol::meta_function::subtraction,
        sol::overload(sol::resolve<mvec3d(vec3d const&, scalar3d)>(operator-),
                      sol::resolve<vec3d(vec3d const&, vec3d const&)>(operator-),
                      sol::resolve<mvec3d(vec3d const&, bivec3d const&)>(operator-),
                      sol::resolve<mvec3d_u(vec3d const&, pscalar3d)>(operator-),
                      sol::resolve<mvec3d(vec3d const&, mvec3d_e const&)>(operator-),
                      sol::resolve<mvec3d_u(vec3d const&, mvec3d_u const&)>(operator-),
                      sol::resolve<mvec3d(vec3d const&, mvec3d const&)>(operator-)));

    lua.new_usertype<point3dp>(
        "point3dp",
        sol::constructors<point3dp(), point3dp(value_t, value_t, value_t, value_t)>(),
        sol::base_classes, sol::bases<vec3dp>(), sol::meta_function::to_string,
        [](point3dp const& p) { return fmt::format("{}", p); },
        // operators inherited from vec3dp: sol::base_classes converts a point3dp
        // argument to vec3dp, but Lua only reaches a metamethod present on THIS
        // metatable, so the set is repeated here
        sol::meta_function::addition,
        sol::overload(sol::resolve<mvec3dp(vec3dp const&, scalar3dp)>(operator+),
                      sol::resolve<vec3dp(vec3dp const&, vec3dp const&)>(operator+),
                      sol::resolve<mvec3dp(vec3dp const&, bivec3dp const&)>(operator+),
                      sol::resolve<mvec3dp_u(vec3dp const&, trivec3dp const&)>(operator+),
                      sol::resolve<mvec3dp(vec3dp const&, pscalar3dp)>(operator+),
                      sol::resolve<mvec3dp(vec3dp const&, dualnum3dp const&)>(operator+),
                      sol::resolve<mvec3dp(vec3dp const&, mvec3dp_e const&)>(operator+),
                      sol::resolve<mvec3dp_u(vec3dp const&, mvec3dp_u const&)>(operator+),
                      sol::resolve<mvec3dp(vec3dp const&, mvec3dp const&)>(operator+)),
        sol::meta_function::subtraction,
        sol::overload(sol::resolve<mvec3dp(vec3dp const&, scalar3dp)>(operator-),
                      sol::resolve<vec3dp(vec3dp const&, vec3dp const&)>(operator-),
                      sol::resolve<mvec3dp(vec3dp const&, bivec3dp const&)>(operator-),
                      sol::resolve<mvec3dp_u(vec3dp const&, trivec3dp const&)>(operator-),
                      sol::resolve<mvec3dp(vec3dp const&, pscalar3dp)>(operator-),
                      sol::resolve<mvec3dp(vec3dp const&, dualnum3dp const&)>(operator-),
                      sol::resolve<mvec3dp(vec3dp const&, mvec3dp_e const&)>(operator-),
                      sol::resolve<mvec3dp_u(vec3dp const&, mvec3dp_u const&)>(operator-),
                      sol::resolve<mvec3dp(vec3dp const&, mvec3dp const&)>(operator-)));

    lua.new_usertype<line3d>(
        "line3d",
        sol::constructors<line3d(),
                          line3d(value_t, value_t, value_t, value_t, value_t, value_t)>(),
        sol::base_classes, sol::bases<bivec3dp>(), sol::meta_function::to_string,
        [](line3d const& l) { return fmt::format("{}", l); },
        // operators inherited from bivec3dp: sol::base_classes converts a line3d
        // argument to bivec3dp, but Lua only reaches a metamethod present on THIS
        // metatable, so the set is repeated here
        sol::meta_function::addition,
        sol::overload(
            sol::resolve<mvec3dp_e(bivec3dp const&, scalar3dp)>(operator+),
            sol::resolve<mvec3dp(bivec3dp const&, vec3dp const&)>(operator+),
            sol::resolve<bivec3dp(bivec3dp const&, bivec3dp const&)>(operator+),
            sol::resolve<mvec3dp(bivec3dp const&, trivec3dp const&)>(operator+),
            sol::resolve<mvec3dp_e(bivec3dp const&, pscalar3dp)>(operator+),
            sol::resolve<mvec3dp_e(bivec3dp const&, dualnum3dp const&)>(operator+),
            sol::resolve<mvec3dp_e(bivec3dp const&, mvec3dp_e const&)>(operator+),
            sol::resolve<mvec3dp(bivec3dp const&, mvec3dp_u const&)>(operator+),
            sol::resolve<mvec3dp(bivec3dp const&, mvec3dp const&)>(operator+)),
        sol::meta_function::subtraction,
        sol::overload(
            sol::resolve<mvec3dp_e(bivec3dp const&, scalar3dp)>(operator-),
            sol::resolve<mvec3dp(bivec3dp const&, vec3dp const&)>(operator-),
            sol::resolve<bivec3dp(bivec3dp const&, bivec3dp const&)>(operator-),
            sol::resolve<mvec3dp(bivec3dp const&, trivec3dp const&)>(operator-),
            sol::resolve<mvec3dp_e(bivec3dp const&, pscalar3dp)>(operator-),
            sol::resolve<mvec3dp_e(bivec3dp const&, dualnum3dp const&)>(operator-),
            sol::resolve<mvec3dp_e(bivec3dp const&, mvec3dp_e const&)>(operator-),
            sol::resolve<mvec3dp(bivec3dp const&, mvec3dp_u const&)>(operator-),
            sol::resolve<mvec3dp(bivec3dp const&, mvec3dp const&)>(operator-)));

    lua.new_usertype<plane3d>(
        "plane3d",
        sol::constructors<plane3d(), plane3d(value_t, value_t, value_t, value_t)>(),
        sol::base_classes, sol::bases<trivec3dp>(), sol::meta_function::to_string,
        [](plane3d const& p) { return fmt::format("{}", p); },
        // operators inherited from trivec3dp: sol::base_classes converts a plane3d
        // argument to trivec3dp, but Lua only reaches a metamethod present on THIS
        // metatable, so the set is repeated here
        sol::meta_function::addition,
        sol::overload(
            sol::resolve<mvec3dp(trivec3dp const&, scalar3dp)>(operator+),
            sol::resolve<mvec3dp_u(trivec3dp const&, vec3dp const&)>(operator+),
            sol::resolve<mvec3dp(trivec3dp const&, bivec3dp const&)>(operator+),
            sol::resolve<trivec3dp(trivec3dp const&, trivec3dp const&)>(operator+),
            sol::resolve<mvec3dp(trivec3dp const&, pscalar3dp)>(operator+),
            sol::resolve<mvec3dp(trivec3dp const&, dualnum3dp const&)>(operator+),
            sol::resolve<mvec3dp(trivec3dp const&, mvec3dp_e const&)>(operator+),
            sol::resolve<mvec3dp_u(trivec3dp const&, mvec3dp_u const&)>(operator+),
            sol::resolve<mvec3dp(trivec3dp const&, mvec3dp const&)>(operator+)),
        sol::meta_function::subtraction,
        sol::overload(
            sol::resolve<mvec3dp(trivec3dp const&, scalar3dp)>(operator-),
            sol::resolve<mvec3dp_u(trivec3dp const&, vec3dp const&)>(operator-),
            sol::resolve<mvec3dp(trivec3dp const&, bivec3dp const&)>(operator-),
            sol::resolve<trivec3dp(trivec3dp const&, trivec3dp const&)>(operator-),
            sol::resolve<mvec3dp(trivec3dp const&, pscalar3dp)>(operator-),
            sol::resolve<mvec3dp(trivec3dp const&, dualnum3dp const&)>(operator-),
            sol::resolve<mvec3dp(trivec3dp const&, mvec3dp_e const&)>(operator-),
            sol::resolve<mvec3dp_u(trivec3dp const&, mvec3dp_u const&)>(operator-),
            sol::resolve<mvec3dp(trivec3dp const&, mvec3dp const&)>(operator-)));
}
////////////////////////////////////////////////////////////////////////////////
// PGA physics pure-data structs (mirrors the ga_py POD bindings): pose,
// kin_state, joint_state, loop_constraint - each exposed with its constructors,
// read/write fields and a to_string. The scoped enums used as fields (joint type,
// constraint type) are registered first. The stateful *_system classes and the
// inertia matrix type are NOT bound (matching ga_py's POD-only policy), and the
// dynamics free functions (make_*_body / get_*_inertia / compute_omega_dot) are
// intentionally skipped.
////////////////////////////////////////////////////////////////////////////////
void register_physics_pods(sol::state& lua)
{
    using namespace hd::ga;
    using namespace hd::ga::pga;

    // scoped enums used as POD fields
    lua.new_enum<joint2dp>("joint2dp", {{"free", joint2dp::free},
                                        {"revolute", joint2dp::revolute},
                                        {"prismatic", joint2dp::prismatic}});
    // the motor joints (helical .. planar) since 2026-08-26; Lua listed only the first
    // three until 2026-10-29
    lua.new_enum<joint3dp>("joint3dp", {{"free", joint3dp::free},
                                        {"revolute", joint3dp::revolute},
                                        {"prismatic", joint3dp::prismatic},
                                        {"helical", joint3dp::helical},
                                        {"cylindrical", joint3dp::cylindrical},
                                        {"spherical", joint3dp::spherical},
                                        {"planar", joint3dp::planar}});
    lua.new_enum<constraint2dp>("constraint2dp",
                                {{"coincidence", constraint2dp::coincidence},
                                 {"distance", constraint2dp::distance},
                                 {"frame", constraint2dp::frame}});
    lua.new_enum<constraint3dp>("constraint3dp",
                                {{"coincidence", constraint3dp::coincidence},
                                 {"distance", constraint3dp::distance},
                                 {"frame", constraint3dp::frame}});
    // the kind of a ground contact: a pin or a welded flat foot
    lua.new_enum<contact_kind2dp>("contact_kind2dp", {{"point", contact_kind2dp::point},
                                                      {"flat", contact_kind2dp::flat}});
    lua.new_enum<contact_kind3dp>("contact_kind3dp", {{"point", contact_kind3dp::point},
                                                      {"flat", contact_kind3dp::flat}});

    // Chasles' screw axis of a motor or twist, and the mobility of a set of screws
    lua.new_usertype<screw_axis2dp>(
        "screw_axis2dp",
        sol::constructors<screw_axis2dp(), screw_axis2dp(vec2dp, value_t, vec2dp)>(),
        "centre", &screw_axis2dp::centre, "angle", &screw_axis2dp::angle, "translation",
        &screw_axis2dp::translation, sol::meta_function::to_string,
        [](screw_axis2dp const& s) { return fmt::format("{}", s); });
    lua.new_usertype<screw_axis3dp>(
        "screw_axis3dp",
        sol::constructors<screw_axis3dp(), screw_axis3dp(bivec3dp, value_t, value_t)>(),
        "axis", &screw_axis3dp::axis, "angle", &screw_axis3dp::angle, "dist",
        &screw_axis3dp::dist, "pitch", &screw_axis3dp::pitch,
        sol::meta_function::to_string,
        [](screw_axis3dp const& s) { return fmt::format("{}", s); });
    lua.new_usertype<screw_system2dp>(
        "screw_system2dp",
        sol::constructors<screw_system2dp(), screw_system2dp(size_t, size_t)>(), "span",
        &screw_system2dp::span, "closure", &screw_system2dp::closure,
        sol::meta_function::to_string,
        [](screw_system2dp const& s) { return fmt::format("{}", s); });
    lua.new_usertype<screw_system3dp>(
        "screw_system3dp",
        sol::constructors<screw_system3dp(), screw_system3dp(size_t, size_t)>(), "span",
        &screw_system3dp::span, "closure", &screw_system3dp::closure,
        sol::meta_function::to_string,
        [](screw_system3dp const& s) { return fmt::format("{}", s); });
    {
        auto pga = lua["pga"].get_or_create<sol::table>();
        pga.set_function(
            "screw_axis",
            sol::overload(sol::resolve<screw_axis2dp(vec2dp const&)>(screw_axis),
                          sol::resolve<screw_axis2dp(mvec2dp_u const&)>(screw_axis),
                          sol::resolve<screw_axis3dp(bivec3dp const&)>(screw_axis),
                          sol::resolve<screw_axis3dp(mvec3dp_e const&)>(screw_axis)));
        // the screws as a Lua table -- sol2 does not convert a table into a container
        // of usertypes by itself, so it is read here, and the first element's type picks
        // the dimension; without rtol the C++ default applies
        auto screws_of = [](sol::table const& t, auto proto) {
            std::vector<decltype(proto)> v;
            v.reserve(t.size());
            for (size_t i = 1; i <= t.size(); ++i)
                v.push_back(t.get<decltype(proto)>(i));
            return v;
        };
        auto is_2d = [](sol::table const& t) {
            return t.size() > 0 && t.get<sol::object>(1).is<vec2dp>();
        };
        pga.set_function(
            "screw_system",
            sol::overload(
                [=](sol::table const& t, sol::this_state L) {
                    return is_2d(t)
                               ? sol::make_object(L, screw_system(screws_of(t, vec2dp{})))
                               : sol::make_object(L,
                                                  screw_system(screws_of(t, bivec3dp{})));
                },
                [=](sol::table const& t, value_t rtol, sol::this_state L) {
                    return is_2d(t)
                               ? sol::make_object(
                                     L, screw_system(screws_of(t, vec2dp{}), rtol))
                               : sol::make_object(
                                     L, screw_system(screws_of(t, bivec3dp{}), rtol));
                }));
    }

    // pose: rigid placement (origin + orientation)
    lua.new_usertype<pose2dp>(
        "pose2dp", sol::constructors<pose2dp(), pose2dp(vec2dp const&, value_t)>(),
        "origin", &pose2dp::origin, "phi", &pose2dp::phi, sol::meta_function::to_string,
        [](pose2dp const& p) { return fmt::format("{}", p); });

    lua.new_usertype<pose3dp>(
        "pose3dp", sol::constructors<pose3dp(), pose3dp(vec3dp const&, vec3dp const&)>(),
        "origin", &pose3dp::origin, "rot", &pose3dp::rot, sol::meta_function::to_string,
        [](pose3dp const& p) { return fmt::format("{}", p); });

    // kin_state: velocity / acceleration kinematic state
    lua.new_usertype<kin_state2dp>(
        "kin_state2dp",
        sol::constructors<kin_state2dp(),
                          kin_state2dp(vec2dp const&, vec2dp const&, value_t, value_t)>(),
        "vel", &kin_state2dp::vel, "acc", &kin_state2dp::acc, "omega",
        &kin_state2dp::omega, "alpha", &kin_state2dp::alpha,
        sol::meta_function::to_string,
        [](kin_state2dp const& k) { return fmt::format("{}", k); });

    lua.new_usertype<kin_state3dp>(
        "kin_state3dp",
        sol::constructors<kin_state3dp(), kin_state3dp(vec3dp const&, vec3dp const&,
                                                       vec3dp const&, vec3dp const&)>(),
        "vel", &kin_state3dp::vel, "acc", &kin_state3dp::acc, "omega",
        &kin_state3dp::omega, "alpha", &kin_state3dp::alpha,
        sol::meta_function::to_string,
        [](kin_state3dp const& k) { return fmt::format("{}", k); });

    // joint_range / joint_drive: a joint's own specification -- where it may go, and what
    // its actuator can deliver. Aggregates whose every member has a default (the
    // unrestricted joint, the ideal actuator), so, as for joint_state below, the
    // factories default-construct and assign what they are given.
    lua.new_usertype<joint_range2dp>(
        "joint_range2dp", sol::call_constructor,
        sol::factories([]() { return joint_range2dp{}; },
                       [](value_t lo, value_t hi) {
                           joint_range2dp r{};
                           r.lo = lo;
                           r.hi = hi;
                           return r;
                       },
                       [](value_t lo, value_t hi, value_t k_stop, value_t c_stop) {
                           joint_range2dp r{};
                           r.lo = lo;
                           r.hi = hi;
                           r.k_stop = k_stop;
                           r.c_stop = c_stop;
                           return r;
                       }),
        "lo", &joint_range2dp::lo, "hi", &joint_range2dp::hi, "k_stop",
        &joint_range2dp::k_stop, "c_stop", &joint_range2dp::c_stop,
        sol::meta_function::to_string,
        [](joint_range2dp const& r) { return fmt::format("{}", r); });

    lua.new_usertype<joint_range3dp>(
        "joint_range3dp", sol::call_constructor,
        sol::factories([]() { return joint_range3dp{}; },
                       [](value_t lo, value_t hi) {
                           joint_range3dp r{};
                           r.lo = lo;
                           r.hi = hi;
                           return r;
                       },
                       [](value_t lo, value_t hi, value_t k_stop, value_t c_stop) {
                           joint_range3dp r{};
                           r.lo = lo;
                           r.hi = hi;
                           r.k_stop = k_stop;
                           r.c_stop = c_stop;
                           return r;
                       }),
        "lo", &joint_range3dp::lo, "hi", &joint_range3dp::hi, "k_stop",
        &joint_range3dp::k_stop, "c_stop", &joint_range3dp::c_stop,
        sol::meta_function::to_string,
        [](joint_range3dp const& r) { return fmt::format("{}", r); });

    lua.new_usertype<joint_drive2dp>(
        "joint_drive2dp", sol::call_constructor,
        sol::factories([]() { return joint_drive2dp{}; }), "tau_max",
        &joint_drive2dp::tau_max, "qd_max", &joint_drive2dp::qd_max, "qdd_max",
        &joint_drive2dp::qdd_max, "armature", &joint_drive2dp::armature, "actuated",
        &joint_drive2dp::actuated, sol::meta_function::to_string,
        [](joint_drive2dp const& d) { return fmt::format("{}", d); });

    lua.new_usertype<joint_drive3dp>(
        "joint_drive3dp", sol::call_constructor,
        sol::factories([]() { return joint_drive3dp{}; }), "tau_max",
        &joint_drive3dp::tau_max, "qd_max", &joint_drive3dp::qd_max, "qdd_max",
        &joint_drive3dp::qdd_max, "armature", &joint_drive3dp::armature, "actuated",
        &joint_drive3dp::actuated, sol::meta_function::to_string,
        [](joint_drive3dp const& d) { return fmt::format("{}", d); });

    // does a restriction say anything at all? (the neutral value is the unrestricted
    // joint)
    {
        auto pga = lua["pga"].get_or_create<sol::table>();
        pga.set_function("is_unrestricted",
                         sol::overload(sol::resolve<bool(joint_range2dp const&)>(
                                           &hd::ga::pga::is_unrestricted),
                                       sol::resolve<bool(joint_range3dp const&)>(
                                           &hd::ga::pga::is_unrestricted)));
    }

    // joint_state: per-joint configuration + dynamics parameters
    // (factories rather than sol::constructors: the struct is an aggregate whose
    // remaining members -- the joint's own specification, and the motor-joint screws,
    // rates and motor -- are defaulted, and the 8-argument form is an aggregate
    // initialisation, which sol's placement-new cannot express)
    //
    // The factory DEFAULT-CONSTRUCTS and then assigns the eight it is given, rather
    // than listing every member positionally: a positional braced list names all of
    // them, so adding a member to the joint record breaks this line -- with -Werror,
    // loudly, but in a file nobody editing the joint tier would think to open. This
    // form takes each new member's own default and needs no edit.
    lua.new_usertype<joint_state2dp>(
        "joint_state2dp", sol::call_constructor,
        sol::factories([]() { return joint_state2dp{}; },
                       [](joint2dp const& t, vec2dp const& s, mvec2dp_u const& r,
                          value_t phi, value_t om, value_t k, value_t c, value_t q0) {
                           joint_state2dp j{};
                           j.type = t;
                           j.screw_b = s;
                           j.rest = r;
                           j.phi = phi;
                           j.omega = om;
                           j.stiffness = k;
                           j.damping = c;
                           j.q_rest = q0;
                           return j;
                       }),
        "type", &joint_state2dp::type, "screw_b", &joint_state2dp::screw_b, "rest",
        &joint_state2dp::rest, "phi", &joint_state2dp::phi, "omega",
        &joint_state2dp::omega, "stiffness", &joint_state2dp::stiffness, "damping",
        &joint_state2dp::damping, "q_rest", &joint_state2dp::q_rest, "screws",
        &joint_state2dp::screws, "rate", &joint_state2dp::rate, "M", &joint_state2dp::M,
        "range", &joint_state2dp::range, "drive", &joint_state2dp::drive,
        sol::meta_function::to_string,
        [](joint_state2dp const& j) { return fmt::format("{}", j); });

    lua.new_usertype<joint_state3dp>(
        "joint_state3dp", sol::call_constructor,
        sol::factories([]() { return joint_state3dp{}; },
                       [](joint3dp const& t, bivec3dp const& s, mvec3dp_e const& r,
                          value_t phi, value_t om, value_t k, value_t c, value_t q0) {
                           joint_state3dp j{};
                           j.type = t;
                           j.screw_b = s;
                           j.rest = r;
                           j.phi = phi;
                           j.omega = om;
                           j.stiffness = k;
                           j.damping = c;
                           j.q_rest = q0;
                           return j;
                       }),
        "type", &joint_state3dp::type, "screw_b", &joint_state3dp::screw_b, "rest",
        &joint_state3dp::rest, "phi", &joint_state3dp::phi, "omega",
        &joint_state3dp::omega, "stiffness", &joint_state3dp::stiffness, "damping",
        &joint_state3dp::damping, "q_rest", &joint_state3dp::q_rest, "screws",
        &joint_state3dp::screws, "rate", &joint_state3dp::rate, "M", &joint_state3dp::M,
        "range", &joint_state3dp::range, "drive", &joint_state3dp::drive,
        sol::meta_function::to_string,
        [](joint_state3dp const& j) { return fmt::format("{}", j); });

    // loop_constraint: kinematic loop-closure spec
    lua.new_usertype<loop_constraint2dp>(
        "loop_constraint2dp",
        sol::constructors<loop_constraint2dp(),
                          loop_constraint2dp(int, vec2dp const&, int, vec2dp const&,
                                             constraint2dp const&),
                          loop_constraint2dp(int, vec2dp const&, int, vec2dp const&,
                                             constraint2dp const&, value_t, bool)>(),
        "frame_a", &loop_constraint2dp::frame_a, "anchor_a",
        &loop_constraint2dp::anchor_a, "frame_b", &loop_constraint2dp::frame_b,
        "anchor_b", &loop_constraint2dp::anchor_b, "type", &loop_constraint2dp::type,
        "length", &loop_constraint2dp::length, "active", &loop_constraint2dp::active,
        sol::meta_function::to_string,
        [](loop_constraint2dp const& c) { return fmt::format("{}", c); });

    lua.new_usertype<loop_constraint3dp>(
        "loop_constraint3dp",
        sol::constructors<loop_constraint3dp(),
                          loop_constraint3dp(int, vec3dp const&, int, vec3dp const&,
                                             constraint3dp const&),
                          loop_constraint3dp(int, vec3dp const&, int, vec3dp const&,
                                             constraint3dp const&, value_t, bool)>(),
        "frame_a", &loop_constraint3dp::frame_a, "anchor_a",
        &loop_constraint3dp::anchor_a, "frame_b", &loop_constraint3dp::frame_b,
        "anchor_b", &loop_constraint3dp::anchor_b, "type", &loop_constraint3dp::type,
        "length", &loop_constraint3dp::length, "active", &loop_constraint3dp::active,
        sol::meta_function::to_string,
        [](loop_constraint3dp const& c) { return fmt::format("{}", c); });
}

void register_4ds_types(sol::state& lua)
{
    using namespace hd::ga;
    using namespace hd::ga::sta;

    // Basic scalar type
    lua.new_usertype<scalar4ds>(
        "scalar4ds",
        sol::constructors<scalar4ds(), scalar4ds(value_t const&), scalar4ds(value_t&&)>(),
        "copy", [](const scalar4ds& obj) { return scalar4ds(obj); },
        sol::meta_function::to_string,
        [](scalar4ds const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<scalar4ds(scalar4ds)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<scalar4ds(scalar4ds, scalar4ds)>(operator+),
                      sol::resolve<mvec4ds(scalar4ds, vec4ds const&)>(operator+),
                      sol::resolve<mvec4ds_e(scalar4ds, bivec4ds const&)>(operator+),
                      sol::resolve<mvec4ds(scalar4ds, trivec4ds const&)>(operator+),
                      sol::resolve<mvec4ds_e(scalar4ds, pscalar4ds)>(operator+),
                      sol::resolve<mvec4ds_e(scalar4ds, mvec4ds_e const&)>(operator+),
                      sol::resolve<mvec4ds(scalar4ds, mvec4ds_u const&)>(operator+),
                      sol::resolve<mvec4ds(scalar4ds, mvec4ds const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<scalar4ds(scalar4ds, scalar4ds)>(operator-),
                      sol::resolve<mvec4ds(scalar4ds, vec4ds const&)>(operator-),
                      sol::resolve<mvec4ds_e(scalar4ds, bivec4ds const&)>(operator-),
                      sol::resolve<mvec4ds(scalar4ds, trivec4ds const&)>(operator-),
                      sol::resolve<mvec4ds_e(scalar4ds, pscalar4ds)>(operator-),
                      sol::resolve<mvec4ds_e(scalar4ds, mvec4ds_e const&)>(operator-),
                      sol::resolve<mvec4ds(scalar4ds, mvec4ds_u const&)>(operator-),
                      sol::resolve<mvec4ds(scalar4ds, mvec4ds const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<scalar4ds(scalar4ds, scalar4ds)>(operator*),
                      sol::resolve<scalar4ds(scalar4ds, value_t)>(operator*),
                      sol::resolve<scalar4ds(value_t, scalar4ds)>(operator*)),
        sol::meta_function::division,
        sol::resolve<scalar4ds(scalar4ds, value_t)>(operator/));

    // Vector type with x,y,z,w components
    lua.new_usertype<vec4ds>(
        "vec4ds",
        sol::constructors<vec4ds(), vec4ds(value_t, value_t, value_t, value_t),
                          vec4ds(vec4ds const&), vec4ds(vec4ds&&)>(),
        "copy", [](const vec4ds& obj) { return vec4ds(obj); },
        // component access
        "x", &vec4ds::x, "y", &vec4ds::y, "z", &vec4ds::z, "w", &vec4ds::w,
        sol::meta_function::to_string,
        [](vec4ds const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<vec4ds(vec4ds const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec4ds(vec4ds const&, scalar4ds)>(operator+),
                      sol::resolve<vec4ds(vec4ds const&, vec4ds const&)>(operator+),
                      sol::resolve<mvec4ds(vec4ds const&, bivec4ds const&)>(operator+),
                      sol::resolve<mvec4ds_u(vec4ds const&, trivec4ds const&)>(operator+),
                      sol::resolve<mvec4ds(vec4ds const&, pscalar4ds)>(operator+),
                      sol::resolve<mvec4ds(vec4ds const&, mvec4ds_e const&)>(operator+),
                      sol::resolve<mvec4ds_u(vec4ds const&, mvec4ds_u const&)>(operator+),
                      sol::resolve<mvec4ds(vec4ds const&, mvec4ds const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec4ds(vec4ds const&, scalar4ds)>(operator-),
                      sol::resolve<vec4ds(vec4ds const&, vec4ds const&)>(operator-),
                      sol::resolve<mvec4ds(vec4ds const&, bivec4ds const&)>(operator-),
                      sol::resolve<mvec4ds_u(vec4ds const&, trivec4ds const&)>(operator-),
                      sol::resolve<mvec4ds(vec4ds const&, pscalar4ds)>(operator-),
                      sol::resolve<mvec4ds(vec4ds const&, mvec4ds_e const&)>(operator-),
                      sol::resolve<mvec4ds_u(vec4ds const&, mvec4ds_u const&)>(operator-),
                      sol::resolve<mvec4ds(vec4ds const&, mvec4ds const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<vec4ds(vec4ds const&, value_t)>(operator*),
                      sol::resolve<vec4ds(value_t, vec4ds const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<vec4ds(vec4ds const&, value_t)>(operator/),
        sol::meta_function::power_of,
        sol::resolve<bivec4ds(vec4ds const&, vec4ds const&)>(wdg));

    // Bivector type with vx,vy,vz,mx,my,mz components
    lua.new_usertype<bivec4ds>(
        "bivec4ds",
        sol::constructors<bivec4ds(),
                          bivec4ds(value_t, value_t, value_t, value_t, value_t, value_t),
                          bivec4ds(bivec4ds const&), bivec4ds(bivec4ds&&)>(),
        "copy", [](const bivec4ds& obj) { return bivec4ds(obj); },
        // component access
        "vx", &bivec4ds::vx, "vy", &bivec4ds::vy, "vz", &bivec4ds::vz, "mx",
        &bivec4ds::mx, "my", &bivec4ds::my, "mz", &bivec4ds::mz,
        sol::meta_function::to_string,
        [](bivec4ds const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<bivec4ds(bivec4ds const&)>(operator-), sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec4ds_e(bivec4ds const&, scalar4ds)>(operator+),
            sol::resolve<mvec4ds(bivec4ds const&, vec4ds const&)>(operator+),
            sol::resolve<bivec4ds(bivec4ds const&, bivec4ds const&)>(operator+),
            sol::resolve<mvec4ds(bivec4ds const&, trivec4ds const&)>(operator+),
            sol::resolve<mvec4ds_e(bivec4ds const&, pscalar4ds)>(operator+),
            sol::resolve<mvec4ds_e(bivec4ds const&, mvec4ds_e const&)>(operator+),
            sol::resolve<mvec4ds(bivec4ds const&, mvec4ds_u const&)>(operator+),
            sol::resolve<mvec4ds(bivec4ds const&, mvec4ds const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec4ds_e(bivec4ds const&, scalar4ds)>(operator-),
            sol::resolve<mvec4ds(bivec4ds const&, vec4ds const&)>(operator-),
            sol::resolve<bivec4ds(bivec4ds const&, bivec4ds const&)>(operator-),
            sol::resolve<mvec4ds(bivec4ds const&, trivec4ds const&)>(operator-),
            sol::resolve<mvec4ds_e(bivec4ds const&, pscalar4ds)>(operator-),
            sol::resolve<mvec4ds_e(bivec4ds const&, mvec4ds_e const&)>(operator-),
            sol::resolve<mvec4ds(bivec4ds const&, mvec4ds_u const&)>(operator-),
            sol::resolve<mvec4ds(bivec4ds const&, mvec4ds const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<bivec4ds(bivec4ds const&, value_t)>(operator*),
                      sol::resolve<bivec4ds(value_t, bivec4ds const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<bivec4ds(bivec4ds const&, value_t)>(operator/));

    // Trivector type with x,y,z,w components
    lua.new_usertype<trivec4ds>(
        "trivec4ds",
        sol::constructors<trivec4ds(), trivec4ds(value_t, value_t, value_t, value_t),
                          trivec4ds(trivec4ds const&), trivec4ds(trivec4ds&&)>(),
        "copy", [](const trivec4ds& obj) { return trivec4ds(obj); },
        // component access
        "x", &trivec4ds::x, "y", &trivec4ds::y, "z", &trivec4ds::z, "w", &trivec4ds::w,
        sol::meta_function::to_string,
        [](trivec4ds const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<trivec4ds(trivec4ds const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec4ds(trivec4ds const&, scalar4ds)>(operator+),
            sol::resolve<mvec4ds_u(trivec4ds const&, vec4ds const&)>(operator+),
            sol::resolve<mvec4ds(trivec4ds const&, bivec4ds const&)>(operator+),
            sol::resolve<trivec4ds(trivec4ds const&, trivec4ds const&)>(operator+),
            sol::resolve<mvec4ds(trivec4ds const&, pscalar4ds)>(operator+),
            sol::resolve<mvec4ds(trivec4ds const&, mvec4ds_e const&)>(operator+),
            sol::resolve<mvec4ds_u(trivec4ds const&, mvec4ds_u const&)>(operator+),
            sol::resolve<mvec4ds(trivec4ds const&, mvec4ds const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec4ds(trivec4ds const&, scalar4ds)>(operator-),
            sol::resolve<mvec4ds_u(trivec4ds const&, vec4ds const&)>(operator-),
            sol::resolve<mvec4ds(trivec4ds const&, bivec4ds const&)>(operator-),
            sol::resolve<trivec4ds(trivec4ds const&, trivec4ds const&)>(operator-),
            sol::resolve<mvec4ds(trivec4ds const&, pscalar4ds)>(operator-),
            sol::resolve<mvec4ds(trivec4ds const&, mvec4ds_e const&)>(operator-),
            sol::resolve<mvec4ds_u(trivec4ds const&, mvec4ds_u const&)>(operator-),
            sol::resolve<mvec4ds(trivec4ds const&, mvec4ds const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<trivec4ds(trivec4ds const&, value_t)>(operator*),
                      sol::resolve<trivec4ds(value_t, trivec4ds const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<trivec4ds(trivec4ds const&, value_t)>(operator/));

    // Pseudoscalar type
    lua.new_usertype<pscalar4ds>(
        "pscalar4ds",
        sol::constructors<pscalar4ds(), pscalar4ds(value_t const&),
                          pscalar4ds(value_t&&)>(),
        "copy", [](const pscalar4ds& obj) { return pscalar4ds(obj); },
        sol::meta_function::to_string,
        [](pscalar4ds const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<pscalar4ds(pscalar4ds)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec4ds_e(pscalar4ds, scalar4ds)>(operator+),
                      sol::resolve<mvec4ds(pscalar4ds, vec4ds const&)>(operator+),
                      sol::resolve<mvec4ds_e(pscalar4ds, bivec4ds const&)>(operator+),
                      sol::resolve<mvec4ds(pscalar4ds, trivec4ds const&)>(operator+),
                      sol::resolve<pscalar4ds(pscalar4ds, pscalar4ds)>(operator+),
                      sol::resolve<mvec4ds_e(pscalar4ds, mvec4ds_e const&)>(operator+),
                      sol::resolve<mvec4ds(pscalar4ds, mvec4ds_u const&)>(operator+),
                      sol::resolve<mvec4ds(pscalar4ds, mvec4ds const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec4ds_e(pscalar4ds, scalar4ds)>(operator-),
                      sol::resolve<mvec4ds(pscalar4ds, vec4ds const&)>(operator-),
                      sol::resolve<mvec4ds_e(pscalar4ds, bivec4ds const&)>(operator-),
                      sol::resolve<mvec4ds(pscalar4ds, trivec4ds const&)>(operator-),
                      sol::resolve<pscalar4ds(pscalar4ds, pscalar4ds)>(operator-),
                      sol::resolve<mvec4ds_e(pscalar4ds, mvec4ds_e const&)>(operator-),
                      sol::resolve<mvec4ds(pscalar4ds, mvec4ds_u const&)>(operator-),
                      sol::resolve<mvec4ds(pscalar4ds, mvec4ds const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<pscalar4ds(pscalar4ds, value_t)>(operator*),
                      sol::resolve<pscalar4ds(value_t, pscalar4ds)>(operator*)),
        sol::meta_function::division,
        sol::resolve<pscalar4ds(pscalar4ds, value_t)>(operator/));

    // PGA 3DP multivector types
    lua.new_usertype<mvec4ds_e>(
        "mvec4ds_e",
        sol::constructors<mvec4ds_e(),
                          mvec4ds_e(value_t, value_t, value_t, value_t, value_t, value_t,
                                    value_t, value_t),
                          mvec4ds_e(mvec4ds_e const&), mvec4ds_e(mvec4ds_e&&),
                          mvec4ds_e(scalar4ds), mvec4ds_e(bivec4ds const&),
                          mvec4ds_e(pscalar4ds), mvec4ds_e(scalar4ds, bivec4ds const&),
                          mvec4ds_e(bivec4ds const&, pscalar4ds),
                          mvec4ds_e(scalar4ds, pscalar4ds),
                          mvec4ds_e(scalar4ds, bivec4ds const&, pscalar4ds)>(),
        "copy", [](const mvec4ds_e& obj) { return mvec4ds_e(obj); },
        // component access
        "c0", &mvec4ds_e::c0, "c1", &mvec4ds_e::c1, "c2", &mvec4ds_e::c2, "c3",
        &mvec4ds_e::c3, "c4", &mvec4ds_e::c4, "c5", &mvec4ds_e::c5, "c6", &mvec4ds_e::c6,
        "c7", &mvec4ds_e::c7, sol::meta_function::to_string,
        [](mvec4ds_e const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<mvec4ds_e(mvec4ds_e const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec4ds_e(mvec4ds_e const&, scalar4ds)>(operator+),
            sol::resolve<mvec4ds(mvec4ds_e const&, vec4ds const&)>(operator+),
            sol::resolve<mvec4ds_e(mvec4ds_e const&, bivec4ds const&)>(operator+),
            sol::resolve<mvec4ds(mvec4ds_e const&, trivec4ds const&)>(operator+),
            sol::resolve<mvec4ds_e(mvec4ds_e const&, pscalar4ds)>(operator+),
            sol::resolve<mvec4ds_e(mvec4ds_e const&, mvec4ds_e const&)>(operator+),
            sol::resolve<mvec4ds(mvec4ds_e const&, mvec4ds_u const&)>(operator+),
            sol::resolve<mvec4ds(mvec4ds_e const&, mvec4ds const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec4ds_e(mvec4ds_e const&, scalar4ds)>(operator-),
            sol::resolve<mvec4ds(mvec4ds_e const&, vec4ds const&)>(operator-),
            sol::resolve<mvec4ds_e(mvec4ds_e const&, bivec4ds const&)>(operator-),
            sol::resolve<mvec4ds(mvec4ds_e const&, trivec4ds const&)>(operator-),
            sol::resolve<mvec4ds_e(mvec4ds_e const&, pscalar4ds)>(operator-),
            sol::resolve<mvec4ds_e(mvec4ds_e const&, mvec4ds_e const&)>(operator-),
            sol::resolve<mvec4ds(mvec4ds_e const&, mvec4ds_u const&)>(operator-),
            sol::resolve<mvec4ds(mvec4ds_e const&, mvec4ds const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(
            sol::resolve<mvec4ds_e(mvec4ds_e const&, value_t)>(operator*),
            sol::resolve<mvec4ds_e(value_t, mvec4ds_e const&)>(operator*),
            sol::resolve<mvec4ds_e(mvec4ds_e const&, mvec4ds_e const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec4ds_e(mvec4ds_e const&, value_t)>(operator/));

    lua.new_usertype<mvec4ds_u>(
        "mvec4ds_u",
        sol::constructors<mvec4ds_u(),
                          mvec4ds_u(value_t, value_t, value_t, value_t, value_t, value_t,
                                    value_t, value_t),
                          mvec4ds_u(mvec4ds_u const&), mvec4ds_u(mvec4ds_u&&),
                          mvec4ds_u(vec4ds const&), mvec4ds_u(trivec4ds const&),
                          mvec4ds_u(vec4ds const&, trivec4ds const&)>(),
        "copy", [](const mvec4ds_u& obj) { return mvec4ds_u(obj); },
        // component access
        "c0", &mvec4ds_u::c0, "c1", &mvec4ds_u::c1, "c2", &mvec4ds_u::c2, "c3",
        &mvec4ds_u::c3, "c4", &mvec4ds_u::c4, "c5", &mvec4ds_u::c5, "c6", &mvec4ds_u::c6,
        "c7", &mvec4ds_u::c7, sol::meta_function::to_string,
        [](mvec4ds_u const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<mvec4ds_u(mvec4ds_u const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec4ds(mvec4ds_u const&, scalar4ds)>(operator+),
            sol::resolve<mvec4ds_u(mvec4ds_u const&, vec4ds const&)>(operator+),
            sol::resolve<mvec4ds(mvec4ds_u const&, bivec4ds const&)>(operator+),
            sol::resolve<mvec4ds_u(mvec4ds_u const&, trivec4ds const&)>(operator+),
            sol::resolve<mvec4ds(mvec4ds_u const&, pscalar4ds)>(operator+),
            sol::resolve<mvec4ds(mvec4ds_u const&, mvec4ds_e const&)>(operator+),
            sol::resolve<mvec4ds_u(mvec4ds_u const&, mvec4ds_u const&)>(operator+),
            sol::resolve<mvec4ds(mvec4ds_u const&, mvec4ds const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec4ds(mvec4ds_u const&, scalar4ds)>(operator-),
            sol::resolve<mvec4ds_u(mvec4ds_u const&, vec4ds const&)>(operator-),
            sol::resolve<mvec4ds(mvec4ds_u const&, bivec4ds const&)>(operator-),
            sol::resolve<mvec4ds_u(mvec4ds_u const&, trivec4ds const&)>(operator-),
            sol::resolve<mvec4ds(mvec4ds_u const&, pscalar4ds)>(operator-),
            sol::resolve<mvec4ds(mvec4ds_u const&, mvec4ds_e const&)>(operator-),
            sol::resolve<mvec4ds_u(mvec4ds_u const&, mvec4ds_u const&)>(operator-),
            sol::resolve<mvec4ds(mvec4ds_u const&, mvec4ds const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec4ds_u(mvec4ds_u const&, value_t)>(operator*),
                      sol::resolve<mvec4ds_u(value_t, mvec4ds_u const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec4ds_u(mvec4ds_u const&, value_t)>(operator/));

    lua.new_usertype<mvec4ds>(
        "mvec4ds",
        sol::constructors<mvec4ds(),
                          mvec4ds(value_t, value_t, value_t, value_t, value_t, value_t,
                                  value_t, value_t, value_t, value_t, value_t, value_t,
                                  value_t, value_t, value_t, value_t),
                          mvec4ds(mvec4ds const&), mvec4ds(mvec4ds&&), mvec4ds(scalar4ds),
                          mvec4ds(vec4ds const&), mvec4ds(bivec4ds const&),
                          mvec4ds(trivec4ds const&), mvec4ds(pscalar4ds),
                          mvec4ds(mvec4ds_e const&), mvec4ds(mvec4ds_u const&)>(),
        "copy", [](const mvec4ds& obj) { return mvec4ds(obj); },
        // component access
        "c0", &mvec4ds::c0, "c1", &mvec4ds::c1, "c2", &mvec4ds::c2, "c3", &mvec4ds::c3,
        "c4", &mvec4ds::c4, "c5", &mvec4ds::c5, "c6", &mvec4ds::c6, "c7", &mvec4ds::c7,
        "c8", &mvec4ds::c8, "c9", &mvec4ds::c9, "c10", &mvec4ds::c10, "c11",
        &mvec4ds::c11, "c12", &mvec4ds::c12, "c13", &mvec4ds::c13, "c14", &mvec4ds::c14,
        "c15", &mvec4ds::c15, sol::meta_function::to_string,
        [](mvec4ds const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<mvec4ds(mvec4ds const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec4ds(mvec4ds const&, scalar4ds)>(operator+),
                      sol::resolve<mvec4ds(mvec4ds const&, vec4ds const&)>(operator+),
                      sol::resolve<mvec4ds(mvec4ds const&, bivec4ds const&)>(operator+),
                      sol::resolve<mvec4ds(mvec4ds const&, trivec4ds const&)>(operator+),
                      sol::resolve<mvec4ds(mvec4ds const&, pscalar4ds)>(operator+),
                      sol::resolve<mvec4ds(mvec4ds const&, mvec4ds_e const&)>(operator+),
                      sol::resolve<mvec4ds(mvec4ds const&, mvec4ds_u const&)>(operator+),
                      sol::resolve<mvec4ds(mvec4ds const&, mvec4ds const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec4ds(mvec4ds const&, scalar4ds)>(operator-),
                      sol::resolve<mvec4ds(mvec4ds const&, vec4ds const&)>(operator-),
                      sol::resolve<mvec4ds(mvec4ds const&, bivec4ds const&)>(operator-),
                      sol::resolve<mvec4ds(mvec4ds const&, trivec4ds const&)>(operator-),
                      sol::resolve<mvec4ds(mvec4ds const&, pscalar4ds)>(operator-),
                      sol::resolve<mvec4ds(mvec4ds const&, mvec4ds_e const&)>(operator-),
                      sol::resolve<mvec4ds(mvec4ds const&, mvec4ds_u const&)>(operator-),
                      sol::resolve<mvec4ds(mvec4ds const&, mvec4ds const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec4ds(mvec4ds const&, value_t)>(operator*),
                      sol::resolve<mvec4ds(value_t, mvec4ds const&)>(operator*),
                      sol::resolve<mvec4ds(mvec4ds const&, mvec4ds const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec4ds(mvec4ds const&, value_t)>(operator/));
}

// CGA2DC type registration (G(3,1,0): conformal algebra of 2d Euclidean space)
void register_2dc_types(sol::state& lua)
{
    using namespace hd::ga;
    using namespace hd::ga::cga;

    lua.new_usertype<scalar2dc>(
        "scalar2dc",
        sol::constructors<scalar2dc(), scalar2dc(value_t const&), scalar2dc(value_t&&)>(),
        "copy", [](const scalar2dc& obj) { return scalar2dc(obj); },
        sol::meta_function::to_string,
        [](scalar2dc const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<scalar2dc(scalar2dc)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<scalar2dc(scalar2dc, scalar2dc)>(operator+),
                      sol::resolve<mvec2dc(scalar2dc, vec2dc const&)>(operator+),
                      sol::resolve<mvec2dc_e(scalar2dc, bivec2dc const&)>(operator+),
                      sol::resolve<mvec2dc(scalar2dc, trivec2dc const&)>(operator+),
                      sol::resolve<mvec2dc_e(scalar2dc, pscalar2dc)>(operator+),
                      sol::resolve<mvec2dc_e(scalar2dc, mvec2dc_e const&)>(operator+),
                      sol::resolve<mvec2dc(scalar2dc, mvec2dc_u const&)>(operator+),
                      sol::resolve<mvec2dc(scalar2dc, mvec2dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<scalar2dc(scalar2dc, scalar2dc)>(operator-),
                      sol::resolve<mvec2dc(scalar2dc, vec2dc const&)>(operator-),
                      sol::resolve<mvec2dc_e(scalar2dc, bivec2dc const&)>(operator-),
                      sol::resolve<mvec2dc(scalar2dc, trivec2dc const&)>(operator-),
                      sol::resolve<mvec2dc_e(scalar2dc, pscalar2dc)>(operator-),
                      sol::resolve<mvec2dc_e(scalar2dc, mvec2dc_e const&)>(operator-),
                      sol::resolve<mvec2dc(scalar2dc, mvec2dc_u const&)>(operator-),
                      sol::resolve<mvec2dc(scalar2dc, mvec2dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<scalar2dc(scalar2dc, scalar2dc)>(operator*),
                      sol::resolve<scalar2dc(scalar2dc, value_t)>(operator*),
                      sol::resolve<scalar2dc(value_t, scalar2dc)>(operator*)),
        sol::meta_function::division,
        sol::resolve<scalar2dc(scalar2dc, value_t)>(operator/));

    lua.new_usertype<vec2dc>(
        "vec2dc",
        sol::constructors<vec2dc(), vec2dc(value_t, value_t, value_t, value_t),
                          vec2dc(vec2dc const&), vec2dc(vec2dc&&)>(),
        "copy", [](const vec2dc& obj) { return vec2dc(obj); }, "x", &vec2dc::x, "y",
        &vec2dc::y, "z", &vec2dc::z, "w", &vec2dc::w, sol::meta_function::to_string,
        [](vec2dc const& v) { return fmt::format("{}", v); },
        sol::meta_function::power_of,
        sol::resolve<bivec2dc(vec2dc const&, vec2dc const&)>(wdg),
        sol::meta_function::unary_minus, sol::resolve<vec2dc(vec2dc const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec2dc(vec2dc const&, scalar2dc)>(operator+),
                      sol::resolve<vec2dc(vec2dc const&, vec2dc const&)>(operator+),
                      sol::resolve<mvec2dc(vec2dc const&, bivec2dc const&)>(operator+),
                      sol::resolve<mvec2dc_u(vec2dc const&, trivec2dc const&)>(operator+),
                      sol::resolve<mvec2dc(vec2dc const&, pscalar2dc)>(operator+),
                      sol::resolve<mvec2dc(vec2dc const&, mvec2dc_e const&)>(operator+),
                      sol::resolve<mvec2dc_u(vec2dc const&, mvec2dc_u const&)>(operator+),
                      sol::resolve<mvec2dc(vec2dc const&, mvec2dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec2dc(vec2dc const&, scalar2dc)>(operator-),
                      sol::resolve<vec2dc(vec2dc const&, vec2dc const&)>(operator-),
                      sol::resolve<mvec2dc(vec2dc const&, bivec2dc const&)>(operator-),
                      sol::resolve<mvec2dc_u(vec2dc const&, trivec2dc const&)>(operator-),
                      sol::resolve<mvec2dc(vec2dc const&, pscalar2dc)>(operator-),
                      sol::resolve<mvec2dc(vec2dc const&, mvec2dc_e const&)>(operator-),
                      sol::resolve<mvec2dc_u(vec2dc const&, mvec2dc_u const&)>(operator-),
                      sol::resolve<mvec2dc(vec2dc const&, mvec2dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<vec2dc(vec2dc const&, value_t)>(operator*),
                      sol::resolve<vec2dc(value_t, vec2dc const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<vec2dc(vec2dc const&, value_t)>(operator/));

    lua.new_usertype<bivec2dc>(
        "bivec2dc",
        sol::constructors<bivec2dc(),
                          bivec2dc(value_t, value_t, value_t, value_t, value_t, value_t),
                          bivec2dc(bivec2dc const&), bivec2dc(bivec2dc&&)>(),
        "copy", [](const bivec2dc& obj) { return bivec2dc(obj); }, "vx", &bivec2dc::vx,
        "vy", &bivec2dc::vy, "vz", &bivec2dc::vz, "mx", &bivec2dc::mx, "my",
        &bivec2dc::my, "mz", &bivec2dc::mz, sol::meta_function::to_string,
        [](bivec2dc const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<bivec2dc(bivec2dc const&)>(operator-), sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec2dc_e(bivec2dc const&, scalar2dc)>(operator+),
            sol::resolve<mvec2dc(bivec2dc const&, vec2dc const&)>(operator+),
            sol::resolve<bivec2dc(bivec2dc const&, bivec2dc const&)>(operator+),
            sol::resolve<mvec2dc(bivec2dc const&, trivec2dc const&)>(operator+),
            sol::resolve<mvec2dc_e(bivec2dc const&, pscalar2dc)>(operator+),
            sol::resolve<mvec2dc_e(bivec2dc const&, mvec2dc_e const&)>(operator+),
            sol::resolve<mvec2dc(bivec2dc const&, mvec2dc_u const&)>(operator+),
            sol::resolve<mvec2dc(bivec2dc const&, mvec2dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec2dc_e(bivec2dc const&, scalar2dc)>(operator-),
            sol::resolve<mvec2dc(bivec2dc const&, vec2dc const&)>(operator-),
            sol::resolve<bivec2dc(bivec2dc const&, bivec2dc const&)>(operator-),
            sol::resolve<mvec2dc(bivec2dc const&, trivec2dc const&)>(operator-),
            sol::resolve<mvec2dc_e(bivec2dc const&, pscalar2dc)>(operator-),
            sol::resolve<mvec2dc_e(bivec2dc const&, mvec2dc_e const&)>(operator-),
            sol::resolve<mvec2dc(bivec2dc const&, mvec2dc_u const&)>(operator-),
            sol::resolve<mvec2dc(bivec2dc const&, mvec2dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<bivec2dc(bivec2dc const&, value_t)>(operator*),
                      sol::resolve<bivec2dc(value_t, bivec2dc const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<bivec2dc(bivec2dc const&, value_t)>(operator/));

    lua.new_usertype<trivec2dc>(
        "trivec2dc",
        sol::constructors<trivec2dc(), trivec2dc(value_t, value_t, value_t, value_t),
                          trivec2dc(trivec2dc const&), trivec2dc(trivec2dc&&)>(),
        "copy", [](const trivec2dc& obj) { return trivec2dc(obj); }, "x", &trivec2dc::x,
        "y", &trivec2dc::y, "z", &trivec2dc::z, "w", &trivec2dc::w,
        sol::meta_function::to_string,
        [](trivec2dc const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<trivec2dc(trivec2dc const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec2dc(trivec2dc const&, scalar2dc)>(operator+),
            sol::resolve<mvec2dc_u(trivec2dc const&, vec2dc const&)>(operator+),
            sol::resolve<mvec2dc(trivec2dc const&, bivec2dc const&)>(operator+),
            sol::resolve<trivec2dc(trivec2dc const&, trivec2dc const&)>(operator+),
            sol::resolve<mvec2dc(trivec2dc const&, pscalar2dc)>(operator+),
            sol::resolve<mvec2dc(trivec2dc const&, mvec2dc_e const&)>(operator+),
            sol::resolve<mvec2dc_u(trivec2dc const&, mvec2dc_u const&)>(operator+),
            sol::resolve<mvec2dc(trivec2dc const&, mvec2dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec2dc(trivec2dc const&, scalar2dc)>(operator-),
            sol::resolve<mvec2dc_u(trivec2dc const&, vec2dc const&)>(operator-),
            sol::resolve<mvec2dc(trivec2dc const&, bivec2dc const&)>(operator-),
            sol::resolve<trivec2dc(trivec2dc const&, trivec2dc const&)>(operator-),
            sol::resolve<mvec2dc(trivec2dc const&, pscalar2dc)>(operator-),
            sol::resolve<mvec2dc(trivec2dc const&, mvec2dc_e const&)>(operator-),
            sol::resolve<mvec2dc_u(trivec2dc const&, mvec2dc_u const&)>(operator-),
            sol::resolve<mvec2dc(trivec2dc const&, mvec2dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<trivec2dc(trivec2dc const&, value_t)>(operator*),
                      sol::resolve<trivec2dc(value_t, trivec2dc const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<trivec2dc(trivec2dc const&, value_t)>(operator/));

    lua.new_usertype<pscalar2dc>(
        "pscalar2dc",
        sol::constructors<pscalar2dc(), pscalar2dc(value_t const&),
                          pscalar2dc(value_t&&)>(),
        "copy", [](const pscalar2dc& obj) { return pscalar2dc(obj); },
        sol::meta_function::to_string,
        [](pscalar2dc const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<pscalar2dc(pscalar2dc)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec2dc_e(pscalar2dc, scalar2dc)>(operator+),
                      sol::resolve<mvec2dc(pscalar2dc, vec2dc const&)>(operator+),
                      sol::resolve<mvec2dc_e(pscalar2dc, bivec2dc const&)>(operator+),
                      sol::resolve<mvec2dc(pscalar2dc, trivec2dc const&)>(operator+),
                      sol::resolve<pscalar2dc(pscalar2dc, pscalar2dc)>(operator+),
                      sol::resolve<mvec2dc_e(pscalar2dc, mvec2dc_e const&)>(operator+),
                      sol::resolve<mvec2dc(pscalar2dc, mvec2dc_u const&)>(operator+),
                      sol::resolve<mvec2dc(pscalar2dc, mvec2dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec2dc_e(pscalar2dc, scalar2dc)>(operator-),
                      sol::resolve<mvec2dc(pscalar2dc, vec2dc const&)>(operator-),
                      sol::resolve<mvec2dc_e(pscalar2dc, bivec2dc const&)>(operator-),
                      sol::resolve<mvec2dc(pscalar2dc, trivec2dc const&)>(operator-),
                      sol::resolve<pscalar2dc(pscalar2dc, pscalar2dc)>(operator-),
                      sol::resolve<mvec2dc_e(pscalar2dc, mvec2dc_e const&)>(operator-),
                      sol::resolve<mvec2dc(pscalar2dc, mvec2dc_u const&)>(operator-),
                      sol::resolve<mvec2dc(pscalar2dc, mvec2dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<scalar2dc(pscalar2dc, pscalar2dc)>(operator*),
                      sol::resolve<pscalar2dc(pscalar2dc, value_t)>(operator*),
                      sol::resolve<pscalar2dc(value_t, pscalar2dc)>(operator*)),
        sol::meta_function::division,
        sol::resolve<pscalar2dc(pscalar2dc, value_t)>(operator/));

    lua.new_usertype<mvec2dc_e>(
        "mvec2dc_e",
        sol::constructors<mvec2dc_e(),
                          mvec2dc_e(value_t, value_t, value_t, value_t, value_t, value_t,
                                    value_t, value_t),
                          mvec2dc_e(mvec2dc_e const&), mvec2dc_e(mvec2dc_e&&)>(),
        "copy", [](const mvec2dc_e& obj) { return mvec2dc_e(obj); }, "c0", &mvec2dc_e::c0,
        "c1", &mvec2dc_e::c1, "c2", &mvec2dc_e::c2, "c3", &mvec2dc_e::c3, "c4",
        &mvec2dc_e::c4, "c5", &mvec2dc_e::c5, "c6", &mvec2dc_e::c6, "c7", &mvec2dc_e::c7,
        sol::meta_function::to_string,
        [](mvec2dc_e const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<mvec2dc_e(mvec2dc_e const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec2dc_e(mvec2dc_e const&, scalar2dc)>(operator+),
            sol::resolve<mvec2dc(mvec2dc_e const&, vec2dc const&)>(operator+),
            sol::resolve<mvec2dc_e(mvec2dc_e const&, bivec2dc const&)>(operator+),
            sol::resolve<mvec2dc(mvec2dc_e const&, trivec2dc const&)>(operator+),
            sol::resolve<mvec2dc_e(mvec2dc_e const&, pscalar2dc)>(operator+),
            sol::resolve<mvec2dc_e(mvec2dc_e const&, mvec2dc_e const&)>(operator+),
            sol::resolve<mvec2dc(mvec2dc_e const&, mvec2dc_u const&)>(operator+),
            sol::resolve<mvec2dc(mvec2dc_e const&, mvec2dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec2dc_e(mvec2dc_e const&, scalar2dc)>(operator-),
            sol::resolve<mvec2dc(mvec2dc_e const&, vec2dc const&)>(operator-),
            sol::resolve<mvec2dc_e(mvec2dc_e const&, bivec2dc const&)>(operator-),
            sol::resolve<mvec2dc(mvec2dc_e const&, trivec2dc const&)>(operator-),
            sol::resolve<mvec2dc_e(mvec2dc_e const&, pscalar2dc)>(operator-),
            sol::resolve<mvec2dc_e(mvec2dc_e const&, mvec2dc_e const&)>(operator-),
            sol::resolve<mvec2dc(mvec2dc_e const&, mvec2dc_u const&)>(operator-),
            sol::resolve<mvec2dc(mvec2dc_e const&, mvec2dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(
            sol::resolve<mvec2dc_e(mvec2dc_e const&, value_t)>(operator*),
            sol::resolve<mvec2dc_e(value_t, mvec2dc_e const&)>(operator*),
            sol::resolve<mvec2dc_e(mvec2dc_e const&, mvec2dc_e const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec2dc_e(mvec2dc_e const&, value_t)>(operator/));

    lua.new_usertype<mvec2dc_u>(
        "mvec2dc_u",
        sol::constructors<mvec2dc_u(),
                          mvec2dc_u(value_t, value_t, value_t, value_t, value_t, value_t,
                                    value_t, value_t),
                          mvec2dc_u(mvec2dc_u const&), mvec2dc_u(mvec2dc_u&&)>(),
        "copy", [](const mvec2dc_u& obj) { return mvec2dc_u(obj); }, "c0", &mvec2dc_u::c0,
        "c1", &mvec2dc_u::c1, "c2", &mvec2dc_u::c2, "c3", &mvec2dc_u::c3, "c4",
        &mvec2dc_u::c4, "c5", &mvec2dc_u::c5, "c6", &mvec2dc_u::c6, "c7", &mvec2dc_u::c7,
        sol::meta_function::to_string,
        [](mvec2dc_u const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<mvec2dc_u(mvec2dc_u const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec2dc(mvec2dc_u const&, scalar2dc)>(operator+),
            sol::resolve<mvec2dc_u(mvec2dc_u const&, vec2dc const&)>(operator+),
            sol::resolve<mvec2dc(mvec2dc_u const&, bivec2dc const&)>(operator+),
            sol::resolve<mvec2dc_u(mvec2dc_u const&, trivec2dc const&)>(operator+),
            sol::resolve<mvec2dc(mvec2dc_u const&, pscalar2dc)>(operator+),
            sol::resolve<mvec2dc(mvec2dc_u const&, mvec2dc_e const&)>(operator+),
            sol::resolve<mvec2dc_u(mvec2dc_u const&, mvec2dc_u const&)>(operator+),
            sol::resolve<mvec2dc(mvec2dc_u const&, mvec2dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec2dc(mvec2dc_u const&, scalar2dc)>(operator-),
            sol::resolve<mvec2dc_u(mvec2dc_u const&, vec2dc const&)>(operator-),
            sol::resolve<mvec2dc(mvec2dc_u const&, bivec2dc const&)>(operator-),
            sol::resolve<mvec2dc_u(mvec2dc_u const&, trivec2dc const&)>(operator-),
            sol::resolve<mvec2dc(mvec2dc_u const&, pscalar2dc)>(operator-),
            sol::resolve<mvec2dc(mvec2dc_u const&, mvec2dc_e const&)>(operator-),
            sol::resolve<mvec2dc_u(mvec2dc_u const&, mvec2dc_u const&)>(operator-),
            sol::resolve<mvec2dc(mvec2dc_u const&, mvec2dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec2dc_u(mvec2dc_u const&, value_t)>(operator*),
                      sol::resolve<mvec2dc_u(value_t, mvec2dc_u const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec2dc_u(mvec2dc_u const&, value_t)>(operator/));

    lua.new_usertype<mvec2dc>(
        "mvec2dc",
        sol::constructors<mvec2dc(),
                          mvec2dc(value_t, value_t, value_t, value_t, value_t, value_t,
                                  value_t, value_t, value_t, value_t, value_t, value_t,
                                  value_t, value_t, value_t, value_t),
                          mvec2dc(mvec2dc const&), mvec2dc(mvec2dc&&)>(),
        "copy", [](const mvec2dc& obj) { return mvec2dc(obj); }, "c0", &mvec2dc::c0, "c1",
        &mvec2dc::c1, "c2", &mvec2dc::c2, "c3", &mvec2dc::c3, "c4", &mvec2dc::c4, "c5",
        &mvec2dc::c5, "c6", &mvec2dc::c6, "c7", &mvec2dc::c7, "c8", &mvec2dc::c8, "c9",
        &mvec2dc::c9, "c10", &mvec2dc::c10, "c11", &mvec2dc::c11, "c12", &mvec2dc::c12,
        "c13", &mvec2dc::c13, "c14", &mvec2dc::c14, "c15", &mvec2dc::c15,
        sol::meta_function::to_string,
        [](mvec2dc const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<mvec2dc(mvec2dc const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec2dc(mvec2dc const&, scalar2dc)>(operator+),
                      sol::resolve<mvec2dc(mvec2dc const&, vec2dc const&)>(operator+),
                      sol::resolve<mvec2dc(mvec2dc const&, bivec2dc const&)>(operator+),
                      sol::resolve<mvec2dc(mvec2dc const&, trivec2dc const&)>(operator+),
                      sol::resolve<mvec2dc(mvec2dc const&, pscalar2dc)>(operator+),
                      sol::resolve<mvec2dc(mvec2dc const&, mvec2dc_e const&)>(operator+),
                      sol::resolve<mvec2dc(mvec2dc const&, mvec2dc_u const&)>(operator+),
                      sol::resolve<mvec2dc(mvec2dc const&, mvec2dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec2dc(mvec2dc const&, scalar2dc)>(operator-),
                      sol::resolve<mvec2dc(mvec2dc const&, vec2dc const&)>(operator-),
                      sol::resolve<mvec2dc(mvec2dc const&, bivec2dc const&)>(operator-),
                      sol::resolve<mvec2dc(mvec2dc const&, trivec2dc const&)>(operator-),
                      sol::resolve<mvec2dc(mvec2dc const&, pscalar2dc)>(operator-),
                      sol::resolve<mvec2dc(mvec2dc const&, mvec2dc_e const&)>(operator-),
                      sol::resolve<mvec2dc(mvec2dc const&, mvec2dc_u const&)>(operator-),
                      sol::resolve<mvec2dc(mvec2dc const&, mvec2dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec2dc(mvec2dc const&, value_t)>(operator*),
                      sol::resolve<mvec2dc(value_t, mvec2dc const&)>(operator*),
                      sol::resolve<mvec2dc(mvec2dc const&, mvec2dc const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec2dc(mvec2dc const&, value_t)>(operator/));
}

// CGA3DC type registration (G(4,1,0): conformal algebra of 3d Euclidean space)
void register_3dc_types(sol::state& lua)
{
    using namespace hd::ga;
    using namespace hd::ga::cga;

    lua.new_usertype<scalar3dc>(
        "scalar3dc",
        sol::constructors<scalar3dc(), scalar3dc(value_t const&), scalar3dc(value_t&&)>(),
        "copy", [](const scalar3dc& obj) { return scalar3dc(obj); },
        sol::meta_function::to_string,
        [](scalar3dc const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<scalar3dc(scalar3dc)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<scalar3dc(scalar3dc, scalar3dc)>(operator+),
                      sol::resolve<mvec3dc(scalar3dc, vec3dc const&)>(operator+),
                      sol::resolve<mvec3dc_e(scalar3dc, bivec3dc const&)>(operator+),
                      sol::resolve<mvec3dc(scalar3dc, trivec3dc const&)>(operator+),
                      sol::resolve<mvec3dc_e(scalar3dc, quadvec3dc const&)>(operator+),
                      sol::resolve<mvec3dc(scalar3dc, pscalar3dc)>(operator+),
                      sol::resolve<mvec3dc_e(scalar3dc, mvec3dc_e const&)>(operator+),
                      sol::resolve<mvec3dc(scalar3dc, mvec3dc_u const&)>(operator+),
                      sol::resolve<mvec3dc(scalar3dc, mvec3dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<scalar3dc(scalar3dc, scalar3dc)>(operator-),
                      sol::resolve<mvec3dc(scalar3dc, vec3dc const&)>(operator-),
                      sol::resolve<mvec3dc_e(scalar3dc, bivec3dc const&)>(operator-),
                      sol::resolve<mvec3dc(scalar3dc, trivec3dc const&)>(operator-),
                      sol::resolve<mvec3dc_e(scalar3dc, quadvec3dc const&)>(operator-),
                      sol::resolve<mvec3dc(scalar3dc, pscalar3dc)>(operator-),
                      sol::resolve<mvec3dc_e(scalar3dc, mvec3dc_e const&)>(operator-),
                      sol::resolve<mvec3dc(scalar3dc, mvec3dc_u const&)>(operator-),
                      sol::resolve<mvec3dc(scalar3dc, mvec3dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<scalar3dc(scalar3dc, scalar3dc)>(operator*),
                      sol::resolve<scalar3dc(scalar3dc, value_t)>(operator*),
                      sol::resolve<scalar3dc(value_t, scalar3dc)>(operator*)),
        sol::meta_function::division,
        sol::resolve<scalar3dc(scalar3dc, value_t)>(operator/));

    lua.new_usertype<vec3dc>(
        "vec3dc",
        sol::constructors<vec3dc(), vec3dc(value_t, value_t, value_t, value_t, value_t),
                          vec3dc(vec3dc const&), vec3dc(vec3dc&&)>(),
        "copy", [](const vec3dc& obj) { return vec3dc(obj); }, "x", &vec3dc::x, "y",
        &vec3dc::y, "z", &vec3dc::z, "w", &vec3dc::w, "u", &vec3dc::u,
        sol::meta_function::to_string,
        [](vec3dc const& v) { return fmt::format("{}", v); },
        sol::meta_function::power_of,
        sol::resolve<bivec3dc(vec3dc const&, vec3dc const&)>(wdg),
        sol::meta_function::unary_minus, sol::resolve<vec3dc(vec3dc const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec3dc(vec3dc const&, scalar3dc)>(operator+),
                      sol::resolve<vec3dc(vec3dc const&, vec3dc const&)>(operator+),
                      sol::resolve<mvec3dc(vec3dc const&, bivec3dc const&)>(operator+),
                      sol::resolve<mvec3dc_u(vec3dc const&, trivec3dc const&)>(operator+),
                      sol::resolve<mvec3dc(vec3dc const&, quadvec3dc const&)>(operator+),
                      sol::resolve<mvec3dc_u(vec3dc const&, pscalar3dc)>(operator+),
                      sol::resolve<mvec3dc(vec3dc const&, mvec3dc_e const&)>(operator+),
                      sol::resolve<mvec3dc_u(vec3dc const&, mvec3dc_u const&)>(operator+),
                      sol::resolve<mvec3dc(vec3dc const&, mvec3dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec3dc(vec3dc const&, scalar3dc)>(operator-),
                      sol::resolve<vec3dc(vec3dc const&, vec3dc const&)>(operator-),
                      sol::resolve<mvec3dc(vec3dc const&, bivec3dc const&)>(operator-),
                      sol::resolve<mvec3dc_u(vec3dc const&, trivec3dc const&)>(operator-),
                      sol::resolve<mvec3dc(vec3dc const&, quadvec3dc const&)>(operator-),
                      sol::resolve<mvec3dc_u(vec3dc const&, pscalar3dc)>(operator-),
                      sol::resolve<mvec3dc(vec3dc const&, mvec3dc_e const&)>(operator-),
                      sol::resolve<mvec3dc_u(vec3dc const&, mvec3dc_u const&)>(operator-),
                      sol::resolve<mvec3dc(vec3dc const&, mvec3dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<vec3dc(vec3dc const&, value_t)>(operator*),
                      sol::resolve<vec3dc(value_t, vec3dc const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<vec3dc(vec3dc const&, value_t)>(operator/));

    lua.new_usertype<bivec3dc>(
        "bivec3dc",
        sol::constructors<bivec3dc(),
                          bivec3dc(value_t, value_t, value_t, value_t, value_t, value_t,
                                   value_t, value_t, value_t, value_t),
                          bivec3dc(bivec3dc const&), bivec3dc(bivec3dc&&)>(),
        "copy", [](const bivec3dc& obj) { return bivec3dc(obj); }, "vx", &bivec3dc::vx,
        "vy", &bivec3dc::vy, "vz", &bivec3dc::vz, "mx", &bivec3dc::mx, "my",
        &bivec3dc::my, "mz", &bivec3dc::mz, "px", &bivec3dc::px, "py", &bivec3dc::py,
        "pz", &bivec3dc::pz, "pw", &bivec3dc::pw, sol::meta_function::to_string,
        [](bivec3dc const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<bivec3dc(bivec3dc const&)>(operator-), sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec3dc_e(bivec3dc const&, scalar3dc)>(operator+),
            sol::resolve<mvec3dc(bivec3dc const&, vec3dc const&)>(operator+),
            sol::resolve<bivec3dc(bivec3dc const&, bivec3dc const&)>(operator+),
            sol::resolve<mvec3dc(bivec3dc const&, trivec3dc const&)>(operator+),
            sol::resolve<mvec3dc_e(bivec3dc const&, quadvec3dc const&)>(operator+),
            sol::resolve<mvec3dc(bivec3dc const&, pscalar3dc)>(operator+),
            sol::resolve<mvec3dc_e(bivec3dc const&, mvec3dc_e const&)>(operator+),
            sol::resolve<mvec3dc(bivec3dc const&, mvec3dc_u const&)>(operator+),
            sol::resolve<mvec3dc(bivec3dc const&, mvec3dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec3dc_e(bivec3dc const&, scalar3dc)>(operator-),
            sol::resolve<mvec3dc(bivec3dc const&, vec3dc const&)>(operator-),
            sol::resolve<bivec3dc(bivec3dc const&, bivec3dc const&)>(operator-),
            sol::resolve<mvec3dc(bivec3dc const&, trivec3dc const&)>(operator-),
            sol::resolve<mvec3dc_e(bivec3dc const&, quadvec3dc const&)>(operator-),
            sol::resolve<mvec3dc(bivec3dc const&, pscalar3dc)>(operator-),
            sol::resolve<mvec3dc_e(bivec3dc const&, mvec3dc_e const&)>(operator-),
            sol::resolve<mvec3dc(bivec3dc const&, mvec3dc_u const&)>(operator-),
            sol::resolve<mvec3dc(bivec3dc const&, mvec3dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<bivec3dc(bivec3dc const&, value_t)>(operator*),
                      sol::resolve<bivec3dc(value_t, bivec3dc const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<bivec3dc(bivec3dc const&, value_t)>(operator/));

    lua.new_usertype<trivec3dc>(
        "trivec3dc",
        sol::constructors<trivec3dc(),
                          trivec3dc(value_t, value_t, value_t, value_t, value_t, value_t,
                                    value_t, value_t, value_t, value_t),
                          trivec3dc(trivec3dc const&), trivec3dc(trivec3dc&&)>(),
        "copy", [](const trivec3dc& obj) { return trivec3dc(obj); }, "vx", &trivec3dc::vx,
        "vy", &trivec3dc::vy, "vz", &trivec3dc::vz, "mx", &trivec3dc::mx, "my",
        &trivec3dc::my, "mz", &trivec3dc::mz, "px", &trivec3dc::px, "py", &trivec3dc::py,
        "pz", &trivec3dc::pz, "pw", &trivec3dc::pw, sol::meta_function::to_string,
        [](trivec3dc const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<trivec3dc(trivec3dc const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec3dc(trivec3dc const&, scalar3dc)>(operator+),
            sol::resolve<mvec3dc_u(trivec3dc const&, vec3dc const&)>(operator+),
            sol::resolve<mvec3dc(trivec3dc const&, bivec3dc const&)>(operator+),
            sol::resolve<trivec3dc(trivec3dc const&, trivec3dc const&)>(operator+),
            sol::resolve<mvec3dc(trivec3dc const&, quadvec3dc const&)>(operator+),
            sol::resolve<mvec3dc_u(trivec3dc const&, pscalar3dc)>(operator+),
            sol::resolve<mvec3dc(trivec3dc const&, mvec3dc_e const&)>(operator+),
            sol::resolve<mvec3dc_u(trivec3dc const&, mvec3dc_u const&)>(operator+),
            sol::resolve<mvec3dc(trivec3dc const&, mvec3dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec3dc(trivec3dc const&, scalar3dc)>(operator-),
            sol::resolve<mvec3dc_u(trivec3dc const&, vec3dc const&)>(operator-),
            sol::resolve<mvec3dc(trivec3dc const&, bivec3dc const&)>(operator-),
            sol::resolve<trivec3dc(trivec3dc const&, trivec3dc const&)>(operator-),
            sol::resolve<mvec3dc(trivec3dc const&, quadvec3dc const&)>(operator-),
            sol::resolve<mvec3dc_u(trivec3dc const&, pscalar3dc)>(operator-),
            sol::resolve<mvec3dc(trivec3dc const&, mvec3dc_e const&)>(operator-),
            sol::resolve<mvec3dc_u(trivec3dc const&, mvec3dc_u const&)>(operator-),
            sol::resolve<mvec3dc(trivec3dc const&, mvec3dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<trivec3dc(trivec3dc const&, value_t)>(operator*),
                      sol::resolve<trivec3dc(value_t, trivec3dc const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<trivec3dc(trivec3dc const&, value_t)>(operator/));

    lua.new_usertype<quadvec3dc>(
        "quadvec3dc",
        sol::constructors<quadvec3dc(),
                          quadvec3dc(value_t, value_t, value_t, value_t, value_t),
                          quadvec3dc(quadvec3dc const&), quadvec3dc(quadvec3dc&&)>(),
        "copy", [](const quadvec3dc& obj) { return quadvec3dc(obj); }, "x",
        &quadvec3dc::x, "y", &quadvec3dc::y, "z", &quadvec3dc::z, "w", &quadvec3dc::w,
        "u", &quadvec3dc::u, sol::meta_function::to_string,
        [](quadvec3dc const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<quadvec3dc(quadvec3dc const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec3dc_e(quadvec3dc const&, scalar3dc)>(operator+),
            sol::resolve<mvec3dc(quadvec3dc const&, vec3dc const&)>(operator+),
            sol::resolve<mvec3dc_e(quadvec3dc const&, bivec3dc const&)>(operator+),
            sol::resolve<mvec3dc(quadvec3dc const&, trivec3dc const&)>(operator+),
            sol::resolve<quadvec3dc(quadvec3dc const&, quadvec3dc const&)>(operator+),
            sol::resolve<mvec3dc(quadvec3dc const&, pscalar3dc)>(operator+),
            sol::resolve<mvec3dc_e(quadvec3dc const&, mvec3dc_e const&)>(operator+),
            sol::resolve<mvec3dc(quadvec3dc const&, mvec3dc_u const&)>(operator+),
            sol::resolve<mvec3dc(quadvec3dc const&, mvec3dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec3dc_e(quadvec3dc const&, scalar3dc)>(operator-),
            sol::resolve<mvec3dc(quadvec3dc const&, vec3dc const&)>(operator-),
            sol::resolve<mvec3dc_e(quadvec3dc const&, bivec3dc const&)>(operator-),
            sol::resolve<mvec3dc(quadvec3dc const&, trivec3dc const&)>(operator-),
            sol::resolve<quadvec3dc(quadvec3dc const&, quadvec3dc const&)>(operator-),
            sol::resolve<mvec3dc(quadvec3dc const&, pscalar3dc)>(operator-),
            sol::resolve<mvec3dc_e(quadvec3dc const&, mvec3dc_e const&)>(operator-),
            sol::resolve<mvec3dc(quadvec3dc const&, mvec3dc_u const&)>(operator-),
            sol::resolve<mvec3dc(quadvec3dc const&, mvec3dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<quadvec3dc(quadvec3dc const&, value_t)>(operator*),
                      sol::resolve<quadvec3dc(value_t, quadvec3dc const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<quadvec3dc(quadvec3dc const&, value_t)>(operator/));

    lua.new_usertype<pscalar3dc>(
        "pscalar3dc",
        sol::constructors<pscalar3dc(), pscalar3dc(value_t const&),
                          pscalar3dc(value_t&&)>(),
        "copy", [](const pscalar3dc& obj) { return pscalar3dc(obj); },
        sol::meta_function::to_string,
        [](pscalar3dc const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<pscalar3dc(pscalar3dc)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec3dc(pscalar3dc, scalar3dc)>(operator+),
                      sol::resolve<mvec3dc_u(pscalar3dc, vec3dc const&)>(operator+),
                      sol::resolve<mvec3dc(pscalar3dc, bivec3dc const&)>(operator+),
                      sol::resolve<mvec3dc_u(pscalar3dc, trivec3dc const&)>(operator+),
                      sol::resolve<mvec3dc(pscalar3dc, quadvec3dc const&)>(operator+),
                      sol::resolve<pscalar3dc(pscalar3dc, pscalar3dc)>(operator+),
                      sol::resolve<mvec3dc(pscalar3dc, mvec3dc_e const&)>(operator+),
                      sol::resolve<mvec3dc_u(pscalar3dc, mvec3dc_u const&)>(operator+),
                      sol::resolve<mvec3dc(pscalar3dc, mvec3dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec3dc(pscalar3dc, scalar3dc)>(operator-),
                      sol::resolve<mvec3dc_u(pscalar3dc, vec3dc const&)>(operator-),
                      sol::resolve<mvec3dc(pscalar3dc, bivec3dc const&)>(operator-),
                      sol::resolve<mvec3dc_u(pscalar3dc, trivec3dc const&)>(operator-),
                      sol::resolve<mvec3dc(pscalar3dc, quadvec3dc const&)>(operator-),
                      sol::resolve<pscalar3dc(pscalar3dc, pscalar3dc)>(operator-),
                      sol::resolve<mvec3dc(pscalar3dc, mvec3dc_e const&)>(operator-),
                      sol::resolve<mvec3dc_u(pscalar3dc, mvec3dc_u const&)>(operator-),
                      sol::resolve<mvec3dc(pscalar3dc, mvec3dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<scalar3dc(pscalar3dc, pscalar3dc)>(operator*),
                      sol::resolve<pscalar3dc(pscalar3dc, value_t)>(operator*),
                      sol::resolve<pscalar3dc(value_t, pscalar3dc)>(operator*)),
        sol::meta_function::division,
        sol::resolve<pscalar3dc(pscalar3dc, value_t)>(operator/));

    lua.new_usertype<mvec3dc_e>(
        "mvec3dc_e",
        sol::constructors<mvec3dc_e(),
                          mvec3dc_e(value_t, value_t, value_t, value_t, value_t, value_t,
                                    value_t, value_t, value_t, value_t, value_t, value_t,
                                    value_t, value_t, value_t, value_t),
                          mvec3dc_e(mvec3dc_e const&), mvec3dc_e(mvec3dc_e&&)>(),
        "copy", [](const mvec3dc_e& obj) { return mvec3dc_e(obj); }, "c0", &mvec3dc_e::c0,
        "c1", &mvec3dc_e::c1, "c2", &mvec3dc_e::c2, "c3", &mvec3dc_e::c3, "c4",
        &mvec3dc_e::c4, "c5", &mvec3dc_e::c5, "c6", &mvec3dc_e::c6, "c7", &mvec3dc_e::c7,
        "c8", &mvec3dc_e::c8, "c9", &mvec3dc_e::c9, "c10", &mvec3dc_e::c10, "c11",
        &mvec3dc_e::c11, "c12", &mvec3dc_e::c12, "c13", &mvec3dc_e::c13, "c14",
        &mvec3dc_e::c14, "c15", &mvec3dc_e::c15, sol::meta_function::to_string,
        [](mvec3dc_e const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<mvec3dc_e(mvec3dc_e const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec3dc_e(mvec3dc_e const&, scalar3dc)>(operator+),
            sol::resolve<mvec3dc(mvec3dc_e const&, vec3dc const&)>(operator+),
            sol::resolve<mvec3dc_e(mvec3dc_e const&, bivec3dc const&)>(operator+),
            sol::resolve<mvec3dc(mvec3dc_e const&, trivec3dc const&)>(operator+),
            sol::resolve<mvec3dc_e(mvec3dc_e const&, quadvec3dc const&)>(operator+),
            sol::resolve<mvec3dc(mvec3dc_e const&, pscalar3dc)>(operator+),
            sol::resolve<mvec3dc_e(mvec3dc_e const&, mvec3dc_e const&)>(operator+),
            sol::resolve<mvec3dc(mvec3dc_e const&, mvec3dc_u const&)>(operator+),
            sol::resolve<mvec3dc(mvec3dc_e const&, mvec3dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec3dc_e(mvec3dc_e const&, scalar3dc)>(operator-),
            sol::resolve<mvec3dc(mvec3dc_e const&, vec3dc const&)>(operator-),
            sol::resolve<mvec3dc_e(mvec3dc_e const&, bivec3dc const&)>(operator-),
            sol::resolve<mvec3dc(mvec3dc_e const&, trivec3dc const&)>(operator-),
            sol::resolve<mvec3dc_e(mvec3dc_e const&, quadvec3dc const&)>(operator-),
            sol::resolve<mvec3dc(mvec3dc_e const&, pscalar3dc)>(operator-),
            sol::resolve<mvec3dc_e(mvec3dc_e const&, mvec3dc_e const&)>(operator-),
            sol::resolve<mvec3dc(mvec3dc_e const&, mvec3dc_u const&)>(operator-),
            sol::resolve<mvec3dc(mvec3dc_e const&, mvec3dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(
            sol::resolve<mvec3dc_e(mvec3dc_e const&, value_t)>(operator*),
            sol::resolve<mvec3dc_e(value_t, mvec3dc_e const&)>(operator*),
            sol::resolve<mvec3dc_e(mvec3dc_e const&, mvec3dc_e const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec3dc_e(mvec3dc_e const&, value_t)>(operator/));

    lua.new_usertype<mvec3dc_u>(
        "mvec3dc_u",
        sol::constructors<mvec3dc_u(),
                          mvec3dc_u(value_t, value_t, value_t, value_t, value_t, value_t,
                                    value_t, value_t, value_t, value_t, value_t, value_t,
                                    value_t, value_t, value_t, value_t),
                          mvec3dc_u(mvec3dc_u const&), mvec3dc_u(mvec3dc_u&&)>(),
        "copy", [](const mvec3dc_u& obj) { return mvec3dc_u(obj); }, "c0", &mvec3dc_u::c0,
        "c1", &mvec3dc_u::c1, "c2", &mvec3dc_u::c2, "c3", &mvec3dc_u::c3, "c4",
        &mvec3dc_u::c4, "c5", &mvec3dc_u::c5, "c6", &mvec3dc_u::c6, "c7", &mvec3dc_u::c7,
        "c8", &mvec3dc_u::c8, "c9", &mvec3dc_u::c9, "c10", &mvec3dc_u::c10, "c11",
        &mvec3dc_u::c11, "c12", &mvec3dc_u::c12, "c13", &mvec3dc_u::c13, "c14",
        &mvec3dc_u::c14, "c15", &mvec3dc_u::c15, sol::meta_function::to_string,
        [](mvec3dc_u const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus,
        sol::resolve<mvec3dc_u(mvec3dc_u const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(
            sol::resolve<mvec3dc(mvec3dc_u const&, scalar3dc)>(operator+),
            sol::resolve<mvec3dc_u(mvec3dc_u const&, vec3dc const&)>(operator+),
            sol::resolve<mvec3dc(mvec3dc_u const&, bivec3dc const&)>(operator+),
            sol::resolve<mvec3dc_u(mvec3dc_u const&, trivec3dc const&)>(operator+),
            sol::resolve<mvec3dc(mvec3dc_u const&, quadvec3dc const&)>(operator+),
            sol::resolve<mvec3dc_u(mvec3dc_u const&, pscalar3dc)>(operator+),
            sol::resolve<mvec3dc(mvec3dc_u const&, mvec3dc_e const&)>(operator+),
            sol::resolve<mvec3dc_u(mvec3dc_u const&, mvec3dc_u const&)>(operator+),
            sol::resolve<mvec3dc(mvec3dc_u const&, mvec3dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(
            sol::resolve<mvec3dc(mvec3dc_u const&, scalar3dc)>(operator-),
            sol::resolve<mvec3dc_u(mvec3dc_u const&, vec3dc const&)>(operator-),
            sol::resolve<mvec3dc(mvec3dc_u const&, bivec3dc const&)>(operator-),
            sol::resolve<mvec3dc_u(mvec3dc_u const&, trivec3dc const&)>(operator-),
            sol::resolve<mvec3dc(mvec3dc_u const&, quadvec3dc const&)>(operator-),
            sol::resolve<mvec3dc_u(mvec3dc_u const&, pscalar3dc)>(operator-),
            sol::resolve<mvec3dc(mvec3dc_u const&, mvec3dc_e const&)>(operator-),
            sol::resolve<mvec3dc_u(mvec3dc_u const&, mvec3dc_u const&)>(operator-),
            sol::resolve<mvec3dc(mvec3dc_u const&, mvec3dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec3dc_u(mvec3dc_u const&, value_t)>(operator*),
                      sol::resolve<mvec3dc_u(value_t, mvec3dc_u const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec3dc_u(mvec3dc_u const&, value_t)>(operator/));

    lua.new_usertype<mvec3dc>(
        "mvec3dc",
        sol::constructors<mvec3dc(),
                          mvec3dc(value_t, value_t, value_t, value_t, value_t, value_t,
                                  value_t, value_t, value_t, value_t, value_t, value_t,
                                  value_t, value_t, value_t, value_t, value_t, value_t,
                                  value_t, value_t, value_t, value_t, value_t, value_t,
                                  value_t, value_t, value_t, value_t, value_t, value_t,
                                  value_t, value_t),
                          mvec3dc(mvec3dc const&), mvec3dc(mvec3dc&&)>(),
        "copy", [](const mvec3dc& obj) { return mvec3dc(obj); }, "c0", &mvec3dc::c0, "c1",
        &mvec3dc::c1, "c2", &mvec3dc::c2, "c3", &mvec3dc::c3, "c4", &mvec3dc::c4, "c5",
        &mvec3dc::c5, "c6", &mvec3dc::c6, "c7", &mvec3dc::c7, "c8", &mvec3dc::c8, "c9",
        &mvec3dc::c9, "c10", &mvec3dc::c10, "c11", &mvec3dc::c11, "c12", &mvec3dc::c12,
        "c13", &mvec3dc::c13, "c14", &mvec3dc::c14, "c15", &mvec3dc::c15, "c16",
        &mvec3dc::c16, "c17", &mvec3dc::c17, "c18", &mvec3dc::c18, "c19", &mvec3dc::c19,
        "c20", &mvec3dc::c20, "c21", &mvec3dc::c21, "c22", &mvec3dc::c22, "c23",
        &mvec3dc::c23, "c24", &mvec3dc::c24, "c25", &mvec3dc::c25, "c26", &mvec3dc::c26,
        "c27", &mvec3dc::c27, "c28", &mvec3dc::c28, "c29", &mvec3dc::c29, "c30",
        &mvec3dc::c30, "c31", &mvec3dc::c31, sol::meta_function::to_string,
        [](mvec3dc const& v) { return fmt::format("{}", v); },
        sol::meta_function::unary_minus, sol::resolve<mvec3dc(mvec3dc const&)>(operator-),
        sol::meta_function::addition,

        sol::overload(sol::resolve<mvec3dc(mvec3dc const&, scalar3dc)>(operator+),
                      sol::resolve<mvec3dc(mvec3dc const&, vec3dc const&)>(operator+),
                      sol::resolve<mvec3dc(mvec3dc const&, bivec3dc const&)>(operator+),
                      sol::resolve<mvec3dc(mvec3dc const&, trivec3dc const&)>(operator+),
                      sol::resolve<mvec3dc(mvec3dc const&, quadvec3dc const&)>(operator+),
                      sol::resolve<mvec3dc(mvec3dc const&, pscalar3dc)>(operator+),
                      sol::resolve<mvec3dc(mvec3dc const&, mvec3dc_e const&)>(operator+),
                      sol::resolve<mvec3dc(mvec3dc const&, mvec3dc_u const&)>(operator+),
                      sol::resolve<mvec3dc(mvec3dc const&, mvec3dc const&)>(operator+)),
        sol::meta_function::subtraction,

        sol::overload(sol::resolve<mvec3dc(mvec3dc const&, scalar3dc)>(operator-),
                      sol::resolve<mvec3dc(mvec3dc const&, vec3dc const&)>(operator-),
                      sol::resolve<mvec3dc(mvec3dc const&, bivec3dc const&)>(operator-),
                      sol::resolve<mvec3dc(mvec3dc const&, trivec3dc const&)>(operator-),
                      sol::resolve<mvec3dc(mvec3dc const&, quadvec3dc const&)>(operator-),
                      sol::resolve<mvec3dc(mvec3dc const&, pscalar3dc)>(operator-),
                      sol::resolve<mvec3dc(mvec3dc const&, mvec3dc_e const&)>(operator-),
                      sol::resolve<mvec3dc(mvec3dc const&, mvec3dc_u const&)>(operator-),
                      sol::resolve<mvec3dc(mvec3dc const&, mvec3dc const&)>(operator-)),
        sol::meta_function::multiplication,
        sol::overload(sol::resolve<mvec3dc(mvec3dc const&, value_t)>(operator*),
                      sol::resolve<mvec3dc(value_t, mvec3dc const&)>(operator*),
                      sol::resolve<mvec3dc(mvec3dc const&, mvec3dc const&)>(operator*)),
        sol::meta_function::division,
        sol::resolve<mvec3dc(mvec3dc const&, value_t)>(operator/));
}


////////////////////////////////////////////////////////////////////////////////
// geodesy (ga_usr_geodesics.hpp)
////////////////////////////////////////////////////////////////////////////////
//
// The types and constants keep their global names, the functions go where ga_py has
// them: the ECEF / ENU frames and the projections onto the tangent plane in `pga`, the
// position helpers and the transverse Mercator at the top. Every function that takes
// the ellipsoid in C++ takes it here too, as an optional last argument defaulting to
// wgs84 -- the C++ default, which the Python bindings cannot carry. unproject returns
// nil where the C++ form reports a miss through its bool* out-parameter, and the
// functions returning a std::vector return a Lua table.

void register_geodesics(sol::state& lua)
{
    using namespace hd::ga;
    using namespace hd::ga::pga;

    // ---- types
    lua.new_enum<geo_angle>("geo_angle", {{"latitude", geo_angle::latitude},
                                          {"longitude", geo_angle::longitude}});
    lua.new_enum<azimuthal>("azimuthal", {{"orthographic", azimuthal::orthographic},
                                          {"gnomonic", azimuthal::gnomonic},
                                          {"stereographic", azimuthal::stereographic},
                                          {"perspective", azimuthal::perspective}});

    lua.new_usertype<ellipsoid>(
        "ellipsoid", sol::call_constructor,
        sol::factories([](value_t a, value_t b) { return ellipsoid{a, b}; }), "new",
        sol::factories([](value_t a, value_t b) { return ellipsoid{a, b}; }), "r_equator",
        &ellipsoid::r_equator, "r_pole", &ellipsoid::r_pole, "flattening",
        &ellipsoid::flattening, "e_sq", &ellipsoid::e_sq, "radius", &ellipsoid::radius,
        "N", &ellipsoid::N, "geocentric_lat", &ellipsoid::geocentric_lat,
        sol::meta_function::equal_to,
        [](ellipsoid const& a, ellipsoid const& b) { return a == b; },
        sol::meta_function::to_string,
        [](ellipsoid const& e) { return fmt::format("{}", e); });

    lua.new_usertype<geo_pos>("geo_pos", sol::call_constructor,
                              sol::factories([]() { return geo_pos{}; },
                                             [](value_t lat, value_t lon, value_t h) {
                                                 return geo_pos{lat, lon, h};
                                             }),
                              "new",
                              sol::factories([]() { return geo_pos{}; },
                                             [](value_t lat, value_t lon, value_t h) {
                                                 return geo_pos{lat, lon, h};
                                             }),
                              "lat", &geo_pos::lat, "lon", &geo_pos::lon, "height",
                              &geo_pos::height, sol::meta_function::to_string,
                              [](geo_pos const& p) { return fmt::format("{}", p); });

    lua.new_usertype<geo_pos2dp>(
        "geo_pos2dp", sol::call_constructor,
        sol::factories([]() { return geo_pos2dp{}; },
                       [](value_t lat, value_t h) { return geo_pos2dp{lat, h}; }),
        "new",
        sol::factories([]() { return geo_pos2dp{}; },
                       [](value_t lat, value_t h) { return geo_pos2dp{lat, h}; }),
        "lat", &geo_pos2dp::lat, "height", &geo_pos2dp::height,
        sol::meta_function::to_string,
        [](geo_pos2dp const& p) { return fmt::format("{}", p); });

    lua.new_usertype<geo_pos_dms>(
        "geo_pos_dms", sol::call_constructor,
        sol::factories([](std::string const& lat, std::string const& lon, value_t h) {
            return geo_pos_dms{lat, lon, h};
        }),
        "new",
        sol::factories([](std::string const& lat, std::string const& lon, value_t h) {
            return geo_pos_dms{lat, lon, h};
        }),
        "lat", &geo_pos_dms::lat, "lon", &geo_pos_dms::lon, "height",
        &geo_pos_dms::height, sol::meta_function::to_string,
        [](geo_pos_dms const& p) { return fmt::format("{}", p); });
    // the meridian-section twin: a latitude in dms text and a height
    lua.new_usertype<geo_pos_dms2dp>(
        "geo_pos_dms2dp", sol::call_constructor,
        sol::factories(
            [](std::string const& lat, value_t h) { return geo_pos_dms2dp{lat, h}; }),
        "new", sol::factories([](std::string const& lat, value_t h) {
            return geo_pos_dms2dp{lat, h};
        }),
        "lat", &geo_pos_dms2dp::lat, "height", &geo_pos_dms2dp::height,
        sol::meta_function::to_string,
        [](geo_pos_dms2dp const& p) { return fmt::format("{}", p); });

    lua.new_usertype<enu_frame>("enu_frame", sol::no_constructor, "east",
                                &enu_frame::east, "north", &enu_frame::north, "up",
                                &enu_frame::up, sol::meta_function::to_string,
                                [](enu_frame const& f) { return fmt::format("{}", f); });

    lua.new_usertype<un_frame>("un_frame", sol::no_constructor, "up", &un_frame::up,
                               "north", &un_frame::north, sol::meta_function::to_string,
                               [](un_frame const& f) { return fmt::format("{}", f); });

    lua.new_usertype<azimuthal_options>(
        "azimuthal_options", sol::call_constructor,
        sol::factories([]() { return azimuthal_options{}; },
                       [](value_t height, value_t max_angle) {
                           return azimuthal_options{height, max_angle};
                       }),
        "new",
        sol::factories([]() { return azimuthal_options{}; },
                       [](value_t height, value_t max_angle) {
                           return azimuthal_options{height, max_angle};
                       }),
        "height", &azimuthal_options::height, "max_angle", &azimuthal_options::max_angle,
        sol::meta_function::to_string,
        [](azimuthal_options const& o) { return fmt::format("{}", o); });

    lua.new_usertype<azimuthal_map>(
        "azimuthal_map", sol::no_constructor, "station", &azimuthal_map::station, "el",
        &azimuthal_map::el, "kind", &azimuthal_map::kind, "M", &azimuthal_map::M, "C",
        &azimuthal_map::C, "limit", &azimuthal_map::limit, sol::meta_function::to_string,
        [](azimuthal_map const& m) { return fmt::format("{}", m); });

    lua.new_usertype<transverse_mercator>(
        "transverse_mercator", sol::call_constructor,
        sol::factories(
            []() { return transverse_mercator{}; },
            [](value_t lat0, value_t lon0, value_t k0, value_t fe, value_t fn) {
                return transverse_mercator{lat0, lon0, k0, fe, fn};
            }),
        "new",
        sol::factories(
            []() { return transverse_mercator{}; },
            [](value_t lat0, value_t lon0, value_t k0, value_t fe, value_t fn) {
                return transverse_mercator{lat0, lon0, k0, fe, fn};
            }),
        "lat0", &transverse_mercator::lat0, "lon0", &transverse_mercator::lon0, "k0",
        &transverse_mercator::k0, "false_easting", &transverse_mercator::false_easting,
        "false_northing", &transverse_mercator::false_northing,
        sol::meta_function::to_string,
        [](transverse_mercator const& t) { return fmt::format("{}", t); });

    lua.new_usertype<lambert_azimuthal>(
        "lambert_azimuthal", sol::call_constructor,
        sol::factories([]() { return lambert_azimuthal{}; },
                       [](value_t lat0, value_t lon0, value_t fe, value_t fn) {
                           return lambert_azimuthal{lat0, lon0, fe, fn};
                       }),
        "new",
        sol::factories([]() { return lambert_azimuthal{}; },
                       [](value_t lat0, value_t lon0, value_t fe, value_t fn) {
                           return lambert_azimuthal{lat0, lon0, fe, fn};
                       }),
        "lat0", &lambert_azimuthal::lat0, "lon0", &lambert_azimuthal::lon0,
        "false_easting", &lambert_azimuthal::false_easting, "false_northing",
        &lambert_azimuthal::false_northing, sol::meta_function::to_string,
        [](lambert_azimuthal const& m) { return fmt::format("{}", m); });

    lua.new_usertype<geodesic_solution>(
        "geodesic_solution", sol::no_constructor, "s12", &geodesic_solution::s12, "azi1",
        &geodesic_solution::azi1, "azi2", &geodesic_solution::azi2,
        sol::meta_function::to_string,
        [](geodesic_solution const& g) { return fmt::format("{}", g); });

    lua.new_usertype<geodesic_destination>(
        "geodesic_destination", sol::no_constructor, "pos", &geodesic_destination::pos,
        "azi2", &geodesic_destination::azi2, sol::meta_function::to_string,
        [](geodesic_destination const& d) { return fmt::format("{}", d); });

    lua.new_usertype<azimuthal_equidistant>(
        "azimuthal_equidistant", sol::call_constructor,
        sol::factories([]() { return azimuthal_equidistant{}; },
                       [](value_t lat0, value_t lon0, value_t fe, value_t fn) {
                           return azimuthal_equidistant{lat0, lon0, fe, fn};
                       }),
        "new",
        sol::factories([]() { return azimuthal_equidistant{}; },
                       [](value_t lat0, value_t lon0, value_t fe, value_t fn) {
                           return azimuthal_equidistant{lat0, lon0, fe, fn};
                       }),
        "lat0", &azimuthal_equidistant::lat0, "lon0", &azimuthal_equidistant::lon0,
        "false_easting", &azimuthal_equidistant::false_easting, "false_northing",
        &azimuthal_equidistant::false_northing, sol::meta_function::to_string,
        [](azimuthal_equidistant const& m) { return fmt::format("{}", m); });

    lua.new_usertype<helmert7>(
        "helmert7", sol::call_constructor,
        sol::factories([]() { return helmert7{}; },
                       [](value_t tx, value_t ty, value_t tz, value_t rx, value_t ry,
                          value_t rz,
                          value_t ds) { return helmert7{tx, ty, tz, rx, ry, rz, ds}; }),
        "new",
        sol::factories([]() { return helmert7{}; },
                       [](value_t tx, value_t ty, value_t tz, value_t rx, value_t ry,
                          value_t rz,
                          value_t ds) { return helmert7{tx, ty, tz, rx, ry, rz, ds}; }),
        "tx", &helmert7::tx, "ty", &helmert7::ty, "tz", &helmert7::tz, "rx",
        &helmert7::rx, "ry", &helmert7::ry, "rz", &helmert7::rz, "ds", &helmert7::ds,
        sol::meta_function::to_string,
        [](helmert7 const& h) { return fmt::format("{}", h); });

    lua.new_usertype<helmert_transform>(
        "helmert_transform", sol::no_constructor, "M", &helmert_transform::M, "scale",
        &helmert_transform::scale, sol::meta_function::to_string,
        [](helmert_transform const& t) { return fmt::format("{}", t); });

    // ---- functions in pga: ECEF <-> ENU, the meridian section, the projections
    auto pga = lua["pga"].get_or_create<sol::table>();

    pga.set_function(
        "geo_to_ecef",
        sol::overload(
            [](geo_pos const& p) { return geo_to_ecef(p); },
            [](geo_pos const& p, ellipsoid const& el) { return geo_to_ecef(p, el); },
            [](geo_pos2dp const& p) { return geo_to_ecef(p); },
            [](geo_pos2dp const& p, ellipsoid const& el) { return geo_to_ecef(p, el); }));
    pga.set_function(
        "ecef_to_geo",
        sol::overload(
            [](vec3dp const& P) { return ecef_to_geo(P); },
            [](vec3dp const& P, ellipsoid const& el) { return ecef_to_geo(P, el); },
            [](vec2dp const& P) { return ecef_to_geo(P); },
            [](vec2dp const& P, ellipsoid const& el) { return ecef_to_geo(P, el); }));
    pga.set_function("enu_at", sol::overload([](vec3dp const& P) { return enu_at(P); },
                                             [](vec3dp const& P, ellipsoid const& el) {
                                                 return enu_at(P, el);
                                             },
                                             [](geo_pos const& p) { return enu_at(p); },
                                             [](geo_pos const& p, ellipsoid const& el) {
                                                 return enu_at(p, el);
                                             }));
    pga.set_function("enu_basis_at",
                     sol::overload([](geo_pos const& p) { return enu_basis_at(p); },
                                   [](geo_pos const& p, ellipsoid const& el) {
                                       return enu_basis_at(p, el);
                                   }));
    pga.set_function("enu_to_ecef_motor",
                     sol::overload([](geo_pos const& p) { return enu_to_ecef_motor(p); },
                                   [](geo_pos const& p, ellipsoid const& el) {
                                       return enu_to_ecef_motor(p, el);
                                   }));
    pga.set_function("enu_motor_at",
                     sol::overload([](vec3dp const& P) { return enu_motor_at(P); },
                                   [](vec3dp const& P, ellipsoid const& el) {
                                       return enu_motor_at(P, el);
                                   }));
    pga.set_function("un_at", sol::overload([](vec2dp const& P) { return un_at(P); },
                                            [](vec2dp const& P, ellipsoid const& el) {
                                                return un_at(P, el);
                                            },
                                            [](geo_pos2dp const& p) { return un_at(p); },
                                            [](geo_pos2dp const& p, ellipsoid const& el) {
                                                return un_at(p, el);
                                            }));
    pga.set_function("un_basis_at",
                     sol::overload([](geo_pos2dp const& p) { return un_basis_at(p); },
                                   [](geo_pos2dp const& p, ellipsoid const& el) {
                                       return un_basis_at(p, el);
                                   }));
    pga.set_function(
        "un_to_ecef_motor",
        sol::overload([](geo_pos2dp const& p) { return un_to_ecef_motor(p); },
                      [](geo_pos2dp const& p, ellipsoid const& el) {
                          return un_to_ecef_motor(p, el);
                      }));
    pga.set_function("un_motor_at",
                     sol::overload([](vec2dp const& P) { return un_motor_at(P); },
                                   [](vec2dp const& P, ellipsoid const& el) {
                                       return un_motor_at(P, el);
                                   }));

    pga.set_function(
        "make_azimuthal_map",
        sol::overload(
            [](geo_pos const& s, azimuthal k) { return make_azimuthal_map(s, k); },
            [](geo_pos const& s, azimuthal k, ellipsoid const& el) {
                return make_azimuthal_map(s, k, el);
            },
            [](geo_pos const& s, azimuthal k, ellipsoid const& el,
               azimuthal_options const& o) { return make_azimuthal_map(s, k, el, o); }));
    pga.set_function("to_local", [](azimuthal_map const& m, vec3dp const& P) {
        return to_local(m, P);
    });
    pga.set_function("is_drawable", [](azimuthal_map const& m, vec3dp const& P) {
        return is_drawable(m, P);
    });
    pga.set_function(
        "project",
        sol::overload(
            [](azimuthal_map const& m, vec3dp const& P) { return project(m, P); },
            [](azimuthal_map const& m, geo_pos const& p) { return project(m, p); }));
    pga.set_function("clip_at", [](vec3dp const& A, vec3dp const& B, trivec3dp const& t) {
        return clip_at(A, B, t);
    });
    pga.set_function(
        "unproject",
        [](azimuthal_map const& m, vec2d const& x) -> sol::optional<geo_pos> {
            bool hit = false;
            geo_pos const p = unproject(m, x, &hit);
            if (!hit) return sol::nullopt;
            return p;
        });
    pga.set_function("limit_outline", sol::overload(
                                          [](azimuthal_map const& m) {
                                              return sol::as_table(limit_outline(m));
                                          },
                                          [](azimuthal_map const& m, size_t n) {
                                              return sol::as_table(limit_outline(m, n));
                                          }));

    // ---- top-level functions: positions and the transverse Mercator
    lua.set_function("densify", [](geo_pos const& a, geo_pos const& b, value_t step) {
        return sol::as_table(densify(a, b, step));
    });
    lua.set_function(
        "distance_from_geocenter",
        sol::overload([](geo_pos const& p) { return distance_from_geocenter(p); },
                      [](geo_pos const& p, ellipsoid const& el) {
                          return distance_from_geocenter(p, el);
                      },
                      [](geo_pos2dp const& p) { return distance_from_geocenter(p); },
                      [](geo_pos2dp const& p, ellipsoid const& el) {
                          return distance_from_geocenter(p, el);
                      }));
    lua.set_function(
        "to_geo_pos",
        sol::overload(
            [](geo_pos_dms const& p) { return to_geo_pos(p); },
            [](geo_pos_dms const& p, value_t n) { return to_geo_pos(p, n); },
            [](geo_pos_dms2dp const& p) { return to_geo_pos(p); },
            [](geo_pos_dms2dp const& p, value_t n) { return to_geo_pos(p, n); }));
    // angles in degree/minute/second text (e.g. "52°31'12\"N"); the seconds' decimals
    // default to 1 as in C++
    lua.set_function("dms2deg", [](std::string const& s, geo_angle which) {
        return dms2deg(s, which);
    });
    lua.set_function("dms2rad", [](std::string const& s, geo_angle which) {
        return dms2rad(s, which);
    });
    lua.set_function(
        "deg2dms",
        sol::overload([](value_t d, geo_angle which) { return deg2dms(d, which); },
                      [](value_t d, geo_angle which, int decimals) {
                          return deg2dms(d, which, decimals);
                      }));
    lua.set_function(
        "rad2dms",
        sol::overload([](value_t r, geo_angle which) { return rad2dms(r, which); },
                      [](value_t r, geo_angle which, int decimals) {
                          return rad2dms(r, which, decimals);
                      }));
    lua.set_function("utm_zone", sol::overload([](int zone) { return utm_zone(zone); },
                                               [](int zone, bool north) {
                                                   return utm_zone(zone, north);
                                               }));
    lua.set_function(
        "tm_forward",
        sol::overload([](geo_pos const& p,
                         transverse_mercator const& t) { return tm_forward(p, t); },
                      [](geo_pos const& p, transverse_mercator const& t,
                         ellipsoid const& el) { return tm_forward(p, t, el); }));
    lua.set_function(
        "tm_inverse",
        sol::overload(
            [](vec2d const& x, transverse_mercator const& t) { return tm_inverse(x, t); },
            [](vec2d const& x, transverse_mercator const& t, ellipsoid const& el) {
                return tm_inverse(x, t, el);
            }));
    lua.set_function("laea_at", [](geo_pos const& c) { return laea_at(c); });
    lua.set_function("etrs89_laea", []() { return etrs89_laea(); });
    lua.set_function(
        "laea_forward",
        sol::overload([](geo_pos const& p,
                         lambert_azimuthal const& m) { return laea_forward(p, m); },
                      [](geo_pos const& p, lambert_azimuthal const& m,
                         ellipsoid const& el) { return laea_forward(p, m, el); }));
    lua.set_function(
        "laea_inverse",
        sol::overload(
            [](vec2d const& x, lambert_azimuthal const& m) { return laea_inverse(x, m); },
            [](vec2d const& x, lambert_azimuthal const& m, ellipsoid const& el) {
                return laea_inverse(x, m, el);
            }));

    lua.set_function(
        "geodesic_inverse",
        sol::overload(
            [](geo_pos const& a, geo_pos const& b) { return geodesic_inverse(a, b); },
            [](geo_pos const& a, geo_pos const& b, ellipsoid const& el) {
                return geodesic_inverse(a, b, el);
            }));
    lua.set_function(
        "geodesic_direct",
        sol::overload(
            [](geo_pos const& a, value_t azi1, value_t s12) {
                return geodesic_direct(a, azi1, s12);
            },
            [](geo_pos const& a, value_t azi1, value_t s12, ellipsoid const& el) {
                return geodesic_direct(a, azi1, s12, el);
            }));
    lua.set_function(
        "geodesic_path",
        sol::overload(
            [](geo_pos const& a, geo_pos const& b, value_t step) {
                return sol::as_table(geodesic_path(a, b, step));
            },
            [](geo_pos const& a, geo_pos const& b, value_t step, ellipsoid const& el) {
                return sol::as_table(geodesic_path(a, b, step, el));
            }));
    lua.set_function("aeqd_at", [](geo_pos const& c) { return aeqd_at(c); });
    lua.set_function(
        "aeqd_forward",
        sol::overload([](geo_pos const& p,
                         azimuthal_equidistant const& m) { return aeqd_forward(p, m); },
                      [](geo_pos const& p, azimuthal_equidistant const& m,
                         ellipsoid const& el) { return aeqd_forward(p, m, el); }));
    lua.set_function(
        "aeqd_inverse",
        sol::overload([](vec2d const& x,
                         azimuthal_equidistant const& m) { return aeqd_inverse(x, m); },
                      [](vec2d const& x, azimuthal_equidistant const& m,
                         ellipsoid const& el) { return aeqd_inverse(x, m, el); }));

    // ---- datum transformation in pga: one motor sandwich plus a scale
    pga.set_function("make_helmert7", [](value_t tx, value_t ty, value_t tz, value_t rx,
                                         value_t ry, value_t rz, value_t ds) {
        return make_helmert7(tx, ty, tz, rx, ry, rz, ds);
    });
    pga.set_function("helmert_position_vector", [](vec3dp const& X, helmert7 const& h) {
        return helmert_position_vector(X, h);
    });
    pga.set_function("helmert_coordinate_frame", [](vec3dp const& X, helmert7 const& h) {
        return helmert_coordinate_frame(X, h);
    });
    pga.set_function("helmert_position_vector_inverse",
                     [](vec3dp const& X, helmert7 const& h) {
                         return helmert_position_vector_inverse(X, h);
                     });
    pga.set_function("helmert_coordinate_frame_inverse",
                     [](vec3dp const& X, helmert7 const& h) {
                         return helmert_coordinate_frame_inverse(X, h);
                     });
    pga.set_function("helmert_transform_position_vector", [](helmert7 const& h) {
        return helmert_transform_position_vector(h);
    });
    pga.set_function("helmert_transform_coordinate_frame", [](helmert7 const& h) {
        return helmert_transform_coordinate_frame(h);
    });
    pga.set_function("helmert_apply", [](vec3dp const& X, helmert_transform const& t) {
        return helmert_apply(X, t);
    });
    pga.set_function("helmert_apply_inverse",
                     [](vec3dp const& X, helmert_transform const& t) {
                         return helmert_apply_inverse(X, t);
                     });

    // ---- constants (after their type)
    lua["wgs84"] = wgs84;
    lua["grs80"] = grs80;
}


////////////////////////////////////////////////////////////////////////////////
// magnetostatics (ga_usr_magnetostatics.hpp)
////////////////////////////////////////////////////////////////////////////////
//
// The data types and the functions at the top level, as in ga_py; mu0 a global
// number (Lua can carry it, the Python generator skips primitive constants). The
// sums over sets of currents take a Lua table, the quadrature rules and the
// equivalent-current builders return one, and stress_wrench and box_wrench take the
// FIELD as a Lua function of the point -- the C++ template parameter, which Python
// cannot bind. The 2D and 3D forms of one name are overloads, told apart by the
// argument types (vec2d / vec3d, contour_point / surface_point).

// a Lua table of usertypes as a std::vector (sol2 does not convert a table into a
// container of usertypes by itself)
template <typename T> inline std::vector<T> ms_vector_of(sol::table const& t)
{
    std::vector<T> v;
    v.reserve(t.size());
    for (size_t i = 1; i <= t.size(); ++i)
        v.push_back(t.get<T>(i));
    return v;
}

void register_magnetostatics(sol::state& lua)
{
    using namespace hd::ga;

    // ---- types
    lua.new_usertype<line_current>(
        "line_current", sol::call_constructor,
        sol::factories([]() { return line_current{}; },
                       [](vec2d const& p, pscalar2d I) { return line_current{p, I}; }),
        "new",
        sol::factories([]() { return line_current{}; },
                       [](vec2d const& p, pscalar2d I) { return line_current{p, I}; }),
        "p", &line_current::p, "I", &line_current::I, sol::meta_function::to_string,
        [](line_current const& c) { return fmt::format("{}", c); });

    lua.new_usertype<contour_point>(
        "contour_point", sol::call_constructor,
        sol::factories([]() { return contour_point{}; },
                       [](vec2d const& P, vec2d const& n, value_t ds) {
                           return contour_point{P, n, ds};
                       }),
        "new",
        sol::factories([]() { return contour_point{}; },
                       [](vec2d const& P, vec2d const& n, value_t ds) {
                           return contour_point{P, n, ds};
                       }),
        "P", &contour_point::P, "n", &contour_point::n, "ds", &contour_point::ds,
        sol::meta_function::to_string,
        [](contour_point const& q) { return fmt::format("{}", q); });

    lua.new_usertype<current_segment>(
        "current_segment", sol::call_constructor,
        sol::factories([]() { return current_segment{}; },
                       [](vec3d const& a, vec3d const& b, value_t I) {
                           return current_segment{a, b, I};
                       }),
        "new",
        sol::factories([]() { return current_segment{}; },
                       [](vec3d const& a, vec3d const& b, value_t I) {
                           return current_segment{a, b, I};
                       }),
        "a", &current_segment::a, "b", &current_segment::b, "I", &current_segment::I,
        sol::meta_function::to_string,
        [](current_segment const& s) { return fmt::format("{}", s); });

    lua.new_usertype<surface_point>(
        "surface_point", sol::call_constructor,
        sol::factories([]() { return surface_point{}; },
                       [](vec3d const& P, vec3d const& n, value_t dA) {
                           return surface_point{P, n, dA};
                       }),
        "new",
        sol::factories([]() { return surface_point{}; },
                       [](vec3d const& P, vec3d const& n, value_t dA) {
                           return surface_point{P, n, dA};
                       }),
        "P", &surface_point::P, "n", &surface_point::n, "dA", &surface_point::dA,
        sol::meta_function::to_string,
        [](surface_point const& q) { return fmt::format("{}", q); });

    // the box's orientation R defaults to the identity rotor, as in C++
    lua.new_usertype<magnetised_box>(
        "magnetised_box", sol::call_constructor,
        sol::factories([]() { return magnetised_box{}; },
                       [](vec3d const& c, vec3d const& h, mvec3d_e const& R,
                          vec3d const& m) { return magnetised_box{c, h, R, m}; }),
        "new",
        sol::factories([]() { return magnetised_box{}; },
                       [](vec3d const& c, vec3d const& h, mvec3d_e const& R,
                          vec3d const& m) { return magnetised_box{c, h, R, m}; }),
        "c", &magnetised_box::c, "h", &magnetised_box::h, "R", &magnetised_box::R, "m",
        &magnetised_box::m, sol::meta_function::to_string,
        [](magnetised_box const& q) { return fmt::format("{}", q); });

    // ---- functions
    lua.set_function("b_line_current", [](vec2d const& r, line_current const& c) {
        return b_line_current(r, c);
    });
    lua.set_function("A_line_current", [](vec2d const& r, line_current const& c) {
        return A_line_current(r, c);
    });
    lua.set_function("b_line_currents", [](vec2d const& r, sol::table const& cs) {
        return b_line_currents(r, ms_vector_of<line_current>(cs));
    });
    lua.set_function("b_segment", [](vec3d const& r, current_segment const& s) {
        return b_segment(r, s);
    });
    lua.set_function("A_segment", [](vec3d const& r, current_segment const& s) {
        return A_segment(r, s);
    });
    lua.set_function("b_segments", [](vec3d const& r, sol::table const& ss) {
        return b_segments(r, ms_vector_of<current_segment>(ss));
    });
    lua.set_function(
        "lorentz_force",
        sol::overload(
            [](vec2d const& b, pscalar2d I) { return lorentz_force(b, I); },
            [](vec3d const& b, vec3d const& I_dl) { return lorentz_force(b, I_dl); }));
    lua.set_function(
        "traction",
        sol::overload([](vec2d const& b, vec2d const& n) { return traction(b, n); },
                      [](vec3d const& b, vec3d const& n) { return traction(b, n); }));
    lua.set_function(
        "surface_current",
        sol::overload(
            [](vec2d const& m, vec2d const& n) { return surface_current(m, n); },
            [](vec3d const& m, vec3d const& n) { return surface_current(m, n); }));
    lua.set_function(
        "b_dipole",
        sol::overload([](vec3d const& r, vec3d const& mu) { return b_dipole(r, mu); },
                      [](vec3d const& r, bivec3d const& m) { return b_dipole(r, m); }));
    lua.set_function("dipole_coupling",
                     [](vec3d const& r, bivec3d const& mi, bivec3d const& mj) {
                         return dipole_coupling(r, mi, mj);
                     });
    lua.set_function(
        "dipole_force",
        sol::overload([](vec3d const& r, vec3d const& mi,
                         vec3d const& mj) { return dipole_force(r, mi, mj); },
                      [](vec3d const& r, bivec3d const& mi, bivec3d const& mj) {
                          return dipole_force(r, mi, mj);
                      }));
    lua.set_function(
        "dipole_wrench",
        sol::overload([](vec3d const& pi_, vec3d const& mi, vec3d const& pj,
                         vec3d const& mj) { return dipole_wrench(pi_, mi, pj, mj); },
                      [](vec3d const& pi_, bivec3d const& mi, vec3d const& pj,
                         bivec3d const& mj) { return dipole_wrench(pi_, mi, pj, mj); }));
    lua.set_function("circle_contour", [](vec2d const& c, value_t R, size_t N) {
        return sol::as_table(circle_contour(c, R, N));
    });
    lua.set_function("sphere_surface",
                     [](vec3d const& c, value_t R, size_t panels, size_t N_phi) {
                         return sol::as_table(sphere_surface(c, R, panels, N_phi));
                     });
    lua.set_function("circle_loop",
                     [](vec3d const& c, vec3d const& n, value_t R, size_t N, value_t I) {
                         return sol::as_table(circle_loop(c, n, R, N, I));
                     });
    lua.set_function("magnetised_disc_currents",
                     [](vec2d const& c, value_t R, vec2d const& m, size_t N) {
                         return sol::as_table(magnetised_disc_currents(c, R, m, N));
                     });
    lua.set_function(
        "magnetised_sphere_currents",
        [](vec3d const& c, value_t R, vec3d const& m, size_t panels, size_t N_seg) {
            return sol::as_table(magnetised_sphere_currents(c, R, m, panels, N_seg));
        });
    // the field a Lua function of the point; the dimension read off the table's first
    // element (two table overloads could not be told apart)
    lua.set_function(
        "stress_wrench",
        [](sol::protected_function b, sol::table const& q,
           sol::this_state ts) -> sol::object {
            sol::state_view L(ts);
            if (q.size() == 0) throw std::invalid_argument("stress_wrench: empty rule");
            if (q.get<sol::object>(1).is<contour_point>()) {
                auto const c = ms_vector_of<contour_point>(q);
                return sol::make_object(
                    L, stress_wrench([&](vec2d const& P) { return b(P).get<vec2d>(); },
                                     std::span<contour_point const>(c)));
            }
            auto const sp = ms_vector_of<surface_point>(q);
            return sol::make_object(
                L, stress_wrench([&](vec3d const& P) { return b(P).get<vec3d>(); },
                                 std::span<surface_point const>(sp)));
        });
    lua.set_function(
        "b_box", [](vec3d const& r, magnetised_box const& box) { return b_box(r, box); });
    // the field a Lua function of the point, like stress_wrench; panels per face side
    // optional (1, as in C++)
    lua.set_function(
        "box_wrench",
        sol::overload(
            [](sol::protected_function b, magnetised_box const& box) {
                return box_wrench([&](vec3d const& P) { return b(P).get<vec3d>(); }, box);
            },
            [](sol::protected_function b, magnetised_box const& box, size_t panels) {
                return box_wrench([&](vec3d const& P) { return b(P).get<vec3d>(); }, box,
                                  panels);
            }));

    // ---- constants
    lua["mu0"] = mu0;
}

void register_electrodynamics(sol::state& lua)
{
    using namespace hd::ga;

    // the speed of light defaults to SI, as in C++; pass 1.0 for natural units
    lua.set_function("faraday_bivector",
                     sol::overload([](vec3d const& E,
                                      vec3d const& b) { return faraday_bivector(E, b); },
                                   [](vec3d const& E, vec3d const& b, value_t c) {
                                       return faraday_bivector(E, b, c);
                                   }));
    // ... and its inverse, E and b read back from F
    lua.set_function(
        "electric_field",
        sol::overload([](bivec4ds const& F) { return electric_field(F); },
                      [](bivec4ds const& F, value_t c) { return electric_field(F, c); }));
    lua.set_function("magnetic_field",
                     [](bivec4ds const& F) { return magnetic_field(F); });
    lua.set_function(
        "four_velocity",
        sol::overload([](vec3d const& v) { return four_velocity(v); },
                      [](vec3d const& v, value_t c) { return four_velocity(v, c); }));
    lua.set_function("lorentz_rotor_rate",
                     [](bivec4ds const& F, mvec4ds_e const& R, value_t q, value_t m) {
                         return lorentz_rotor_rate(F, R, q, m);
                     });
    // lorentz_force is one name for three forces: it REPLACES the set
    // register_magnetostatics made, adding the relativistic proper force to the
    // force per length on a line current and the force on a current element
    lua.set_function(
        "lorentz_force",
        sol::overload(
            [](vec2d const& b, pscalar2d I) { return lorentz_force(b, I); },
            [](vec3d const& b, vec3d const& I_dl) { return lorentz_force(b, I_dl); },
            [](bivec4ds const& F, vec4ds const& u, value_t q) {
                return lorentz_force(F, u, q);
            }));

    // ---- constants
    lua["speed_of_light"] = speed_of_light;
}
