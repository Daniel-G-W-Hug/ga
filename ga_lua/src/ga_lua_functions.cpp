// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// ga_lua_functions.cpp -- the functions shared by the algebras: the tables they live in,
// and the files they are bound in

#include "ga_lua.hpp"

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
    //
    // Each part below takes the tables it fills, creating them on first use.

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

    register_functions_basics(lua);
    register_functions_products(lua);
    register_functions_geometry(lua);
    register_functions_regressive(lua);
    register_functions_transforms(lua);
    register_functions_cga(lua);
}
