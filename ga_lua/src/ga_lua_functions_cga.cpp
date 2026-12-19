// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// ga_lua_functions_cga.cpp -- the functions of the conformal algebras alone, and the
// comparisons of all algebras

#include "ga_lua.hpp"

void register_functions_cga(sol::state& lua)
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
