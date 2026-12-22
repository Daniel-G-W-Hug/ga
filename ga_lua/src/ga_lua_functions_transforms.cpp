// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// ga_lua_functions_transforms.cpp -- frames made orthogonal, logarithms and roots, the
// transwedge products, the batch transforms, poses, boosts and splits, unit conversions

#include "ga_lua.hpp"

void register_functions_transforms(sol::state& lua)
{
    auto ega = lua["ega"].get_or_create<sol::table>();
    auto pga = lua["pga"].get_or_create<sol::table>();
    auto cga = lua["cga"].get_or_create<sol::table>();
    auto sta = lua["sta"].get_or_create<sol::table>();

    using namespace hd::ga;
    using namespace hd::ga::ega;
    using namespace hd::ga::pga;
    using namespace hd::ga::cga;
    using namespace hd::ga::sta;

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
    // the generator of the transformation's shorter representative (pga: rlog_shortest)
    ega.set_function("log_shortest",
                     sol::overload(sol::resolve<pscalar2d(mvec2d_e const&)>(log_shortest),
                                   sol::resolve<bivec3d(mvec3d_e const&)>(log_shortest)));
    sta.set_function("log_shortest",
                     sol::resolve<bivec4ds(mvec4ds_e const&)>(log_shortest));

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
}
