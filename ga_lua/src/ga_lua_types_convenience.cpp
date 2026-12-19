// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// ga_lua_types_convenience.cpp -- the points, vectors, lines and planes of the projective
// algebras in Lua

#include "ga_lua.hpp"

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
