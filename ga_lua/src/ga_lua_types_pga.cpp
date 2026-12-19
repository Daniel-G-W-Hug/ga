// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// ga_lua_types_pga.cpp -- the value types of the projective algebras (2dp, 3dp) in Lua

#include "ga_lua.hpp"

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
