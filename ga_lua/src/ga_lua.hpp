#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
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
//
// Only the declarations: every function is defined in a ga_lua_*.cpp of its own subject.
// sol2 instantiates so much for a binding that all of them in one translation unit were
// the slowest step of a full build (GCC 16: 329 s and 17 GB of memory for that one file);
// apart, the files compile side by side at a few GB each. So a new binding goes into the
// file of its subject, and a new subject gets a file of its own (and its line in
// CMakeLists.txt).
////////////////////////////////////////////////////////////////////////////////
// EGA type registration functions (ga_lua_types_ega.cpp)
void register_2d_types(sol::state& lua);
void register_3d_types(sol::state& lua);
// PGA type registration functions (ga_lua_types_pga.cpp)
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
// the parts of register_functions by topic, for all algebras (ga_lua_functions_*.cpp):
// norms, parts and involutions; the products; projections, motions and duals; inverses
// and regressive forms; transforms and conversions; the CGA functions and the comparisons
void register_functions_basics(sol::state& lua);
void register_functions_products(sol::state& lua);
void register_functions_geometry(sol::state& lua);
void register_functions_regressive(sol::state& lua);
void register_functions_transforms(sol::state& lua);
void register_functions_cga(sol::state& lua);
// Lua-level forwarders (templates that cannot be sol::resolve-bound)
void register_forwarders(sol::state& lua);
