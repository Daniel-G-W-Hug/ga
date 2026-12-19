// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// ga_lua_electrodynamics.cpp -- electrodynamics in space-time algebra in Lua

#include "ga_lua.hpp"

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
