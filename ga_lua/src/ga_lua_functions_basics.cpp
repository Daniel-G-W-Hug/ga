// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// ga_lua_functions_basics.cpp -- norms and unitization, bulk and weight, the parts by
// grade, the involutions

#include "ga_lua.hpp"

void register_functions_basics(sol::state& lua)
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
}
