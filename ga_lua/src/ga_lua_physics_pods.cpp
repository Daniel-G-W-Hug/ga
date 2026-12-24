// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// ga_lua_physics_pods.cpp -- the pure-data structs of the rigid-body mechanics in Lua

#include "ga_lua.hpp"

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
                                 {"frame", constraint2dp::frame},
                                 {"on_line", constraint2dp::on_line},
                                 {"rolling_disc", constraint2dp::rolling_disc}});
    lua.new_enum<constraint3dp>("constraint3dp",
                                {{"coincidence", constraint3dp::coincidence},
                                 {"distance", constraint3dp::distance},
                                 {"frame", constraint3dp::frame},
                                 {"on_plane", constraint3dp::on_plane},
                                 {"rolling_ball", constraint3dp::rolling_ball},
                                 {"wheel_on_plane", constraint3dp::wheel_on_plane},
                                 {"rolling_wheel", constraint3dp::rolling_wheel}});
    // the kind of a ground contact: a pin, a welded flat foot, or a rolling disc (3D: a
    // ball or a wheel)
    lua.new_enum<contact_kind2dp>("contact_kind2dp", {{"point", contact_kind2dp::point},
                                                      {"flat", contact_kind2dp::flat},
                                                      {"disc", contact_kind2dp::disc}});
    lua.new_enum<contact_kind3dp>("contact_kind3dp", {{"point", contact_kind3dp::point},
                                                      {"flat", contact_kind3dp::flat},
                                                      {"ball", contact_kind3dp::ball},
                                                      {"wheel", contact_kind3dp::wheel}});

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
