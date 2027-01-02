// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include "fmt/format.h"

#include "ga/ga_pga.hpp"

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::pga; // use specific operations of PGA (Projective GA)

/////////////////////////////////////////////////////////////////////////////////////////
// pga3dp mechanics formatters: the enums, the value structs, the frame tree and the
// kinematic system (whose formatter decodes each stored twist back into omega and v).
// Every spec is also given at RUN time: a compile-time checked format string runs the
// formatter's parse() only during compilation, so without fmt::runtime that code never
// executes.
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("PGA3DP mechanics formatting")
{
    // the same text whether the spec is checked at compile time or parsed at run time
    auto const same_at_runtime = [](auto const& x) {
        CHECK(fmt::format(fmt::runtime("{}"), x) == fmt::format("{}", x));
        CHECK(fmt::format(fmt::runtime("{:.2f}"), x) == fmt::format("{:.2f}", x));
    };

    TEST_CASE("pga3dp: the mechanics enums print their enumerator names")
    {
        CHECK(fmt::format("{}", joint3dp::free) == "free");
        CHECK(fmt::format("{}", joint3dp::revolute) == "revolute");
        CHECK(fmt::format("{}", joint3dp::prismatic) == "prismatic");
        CHECK(fmt::format("{}", joint3dp::helical) == "helical");
        CHECK(fmt::format("{}", joint3dp::cylindrical) == "cylindrical");
        CHECK(fmt::format("{}", joint3dp::spherical) == "spherical");
        CHECK(fmt::format("{}", joint3dp::planar) == "planar");
        CHECK(fmt::format("{}", constraint3dp::coincidence) == "coincidence");
        CHECK(fmt::format("{}", constraint3dp::distance) == "distance");
        CHECK(fmt::format("{}", constraint3dp::frame) == "frame");
        CHECK(fmt::format("{}", constraint3dp::on_plane) == "on_plane");
        CHECK(fmt::format("{}", contact_kind3dp::point) == "point");
        CHECK(fmt::format("{}", contact_kind3dp::flat) == "flat");
        CHECK(fmt::format("{}", contact_event3dp::touchdown) == "touchdown");
        CHECK(fmt::format("{}", contact_event3dp::lift_off) == "lift_off");
        CHECK(fmt::format("{}", contact_event3dp::slip) == "slip");
        CHECK(fmt::format("{}", contact_event3dp::stick) == "stick");
        CHECK(fmt::format("{}", integrator_kind::rk4) == "rk4");
        CHECK(fmt::format("{}", integrator_kind::abm2) == "abm2");

        CHECK(fmt::format("[{:^9}]", joint3dp::helical) == "[ helical ]");
        CHECK(fmt::format(fmt::runtime("[{:>6}]"), integrator_kind::abm2) == "[  abm2]");
        CHECK_THROWS_AS((void)fmt::format(fmt::runtime("{:.2f}"), joint3dp::free),
                        fmt::format_error);
    }

    TEST_CASE("pga3dp: formatting of the mechanics value structs")
    {
        pose3dp const p{vec3dp(1, -2, 0.5, 1), vec3dp(0, 0, 0.25, 0)};
        CHECK(fmt::format("{}", p) ==
              "pose3dp(origin = Vec3dp(1,-2,0.5,1), rot = Vec3dp(0,0,0.25,0))");
        CHECK(
            fmt::format("{:.1f}", p) ==
            "pose3dp(origin = Vec3dp(1.0,-2.0,0.5,1.0), rot = Vec3dp(0.0,0.0,0.2,0.0))");
        same_at_runtime(p);

        kin_state3dp const k{.vel = vec3dp(1, 0, 0, 0),
                             .acc = vec3dp(0, -2, 0, 0),
                             .omega = vec3dp(0, 0, 3, 0),
                             .alpha = vec3dp(0.5, 0, 0, 0)};
        CHECK(fmt::format("{}", k) ==
              "kin_state3dp(vel = Vec3dp(1,0,0,0), acc = Vec3dp(0,-2,0,0), "
              "omega = Vec3dp(0,0,3,0), alpha = Vec3dp(0.5,0,0,0))");
        same_at_runtime(k);

        joint_state3dp j;
        j.type = joint3dp::helical;
        j.screw_b = bivec3dp(0, 0, 1, 0, 0, 0.5);
        j.rest = mvec3dp_e(1, 0, 0, 0, 0, 0, 0, 0);
        j.phi = -0.5;
        j.omega = 2;
        CHECK(fmt::format("{}", j) ==
              "joint_state3dp(type = helical, screw_b = BiVec3dp(0,0,1,0,0,0.5), "
              "rest = MVec3dp_E(1,0,0,0,0,0,0,0), phi = -0.5, omega = 2)");
        same_at_runtime(j);

        screw_axis3dp const s{bivec3dp(0, 0, 1, 0, 0, 0), 0.5, 2};
        CHECK(fmt::format("{}", s) ==
              "screw_axis3dp(axis = BiVec3dp(0,0,1,0,0,0), angle = 0.5, dist = 2)");
        same_at_runtime(s);

        screw_system3dp const sys{6, 6};
        CHECK(fmt::format("{:.3f}", sys) == "screw_system3dp(span = 6, closure = 6)");
        same_at_runtime(sys);

        loop_constraint3dp const c{
            1, vec3dp(1, 0, 0, 1), 3, vec3dp(0, 1, 0, 1), constraint3dp::frame, 0, true};
        CHECK(fmt::format("{}", c) ==
              "loop_constraint3dp(frame_a = 1, anchor_a = Vec3dp(1,0,0,1), frame_b = 3, "
              "anchor_b = Vec3dp(0,1,0,1), type = frame, length = 0, active = true)");
        same_at_runtime(c);

        body3dp const b = make_cuboid_body(2.0, 1.0, 2.0, 3.0);
        std::string const bs = fmt::format("{:.3f}", b);
        CHECK(bs.starts_with("body3dp(mass = 2.000, I = "));
        CHECK(bs.find(", I_inv = ") != std::string::npos);
        same_at_runtime(b);

        mesh_mass_properties3dp mp;
        mp.volume = 2;
        mp.mass = 3;
        mp.center = vec3dp(1, 2, 3, 1);
        std::string const ms = fmt::format("{}", mp);
        CHECK(ms.starts_with("mesh_mass_properties3dp(volume = 2, mass = 3, center = "
                             "Vec3dp(1,2,3,1), inertia = "));
        same_at_runtime(mp);

        principal_axes3dp pa;
        pa.moments = {0.25, 0.5, 0.75};
        CHECK(fmt::format("{:.2f}", pa) ==
              "principal_axes3dp(motor = MVec3dp_E(0.00,0.00,0.00,0.00,0.00,0.00,0.00,"
              "1.00), moments = (0.25, 0.50, 0.75))");
        same_at_runtime(pa);
    }

    TEST_CASE("pga3dp: formatting of a frame tree")
    {
        static_frame3dp const f("A", vec3dp(1, 2, 3, 1), vec3dp(0, 0, 0.5, 0));
        CHECK(fmt::format("{}", f) ==
              "static_frame3dp(name = 'A', origin = Vec3dp(1,2,3,1), "
              "rot = Vec3dp(0,0,0.5,0))");
        same_at_runtime(f);

        static_system3dp sys;
        CHECK(fmt::format("{}", sys) == "static_system3dp()");

        sys.add_frame(static_frame3dp("W"));
        sys.add_frame(static_frame3dp("B", vec3dp(1, 0, 0, 1)));
        // one line per frame; the root names itself as its parent
        CHECK(fmt::format("{:.1f}", sys) ==
              "static_system3dp(\n"
              "    rf[0] (parent 0) = static_frame3dp(name = 'W', "
              "origin = Vec3dp(0.0,0.0,0.0,1.0), rot = Vec3dp(0.0,0.0,0.0,0.0))\n"
              "    rf[1] (parent 0) = static_frame3dp(name = 'B', "
              "origin = Vec3dp(1.0,0.0,0.0,1.0), rot = Vec3dp(0.0,0.0,0.0,0.0))\n"
              ")");
        same_at_runtime(sys);
    }

    TEST_CASE("pga3dp: formatting of a kinematic system decodes omega and v")
    {
        kinematic_system3dp ks;
        CHECK(fmt::format("{}", ks) == "kinematic_system3dp()");

        // a frame AT its parent's origin, so the relative twist carries the state as
        // given: omega about e3, v along e1, alpha about e1, a along -e2
        ks.add_frame(static_frame3dp("W"));
        ks.add_frame(static_frame3dp("B"), kin_state3dp{.vel = vec3dp(1, 0, 0, 0),
                                                        .acc = vec3dp(0, -2, 0, 0),
                                                        .omega = vec3dp(0, 0, 3, 0),
                                                        .alpha = vec3dp(0.5, 0, 0, 0)});
        std::string const s = fmt::format("{}", ks);
        CHECK(s.starts_with("kinematic_system3dp(\n    rf[0] (parent 0) = "));
        CHECK(s.find("  | rel omega = (0, 0, 0), v = (0, 0, 0); alpha = (0, 0, 0), "
                     "a = (0, 0, 0)\n") != std::string::npos);
        CHECK(s.find("  | rel omega = (0, 0, 3), v = (1, 0, 0); alpha = (0.5, 0, 0), "
                     "a = (0, -2, 0)\n") != std::string::npos);
        CHECK(s.ends_with("\n)"));
        same_at_runtime(ks);
    }

    TEST_CASE("pga3dp: a numeric spec reaches every field of a joint's range and drive")
    {
        joint_range3dp r;
        r.lo = -1.5;
        r.hi = 2.25;
        r.k_stop = 100.0;
        r.c_stop = 0.5;
        CHECK(fmt::format("{:.2f}", r) == "joint_range3dp(lo = -1.50, hi = 2.25, "
                                          "k_stop = 100.00, c_stop = 0.50)");
        same_at_runtime(r);

        joint_drive3dp dr;
        dr.tau_max = 3.0;
        dr.qd_max = 4.5;
        dr.qdd_max = 6.0;
        dr.armature = 0.125;
        dr.actuated = false;
        CHECK(fmt::format("{:.1f}", dr) ==
              "joint_drive3dp(tau_max = 3.0, qd_max = 4.5, qdd_max = 6.0, "
              "armature = 0.1, actuated = false)");
        same_at_runtime(dr);
    }

    // Every field below has a value of its own, so one printed in another's place shows,
    // and the spec must reach each of them. All values are exact in float too.
    TEST_CASE("geodesy: formatting of the map projections and the datum transformation")
    {
        azimuthal_options const o{.height = 1000.5, .max_angle = 0.25};
        CHECK(fmt::format("{}", o) ==
              "azimuthal_options(height = 1000.5 m, max_angle = 0.25 rad)");
        CHECK(fmt::format("{:.0f}", o) ==
              "azimuthal_options(height = 1000 m, max_angle = 0 rad)");
        same_at_runtime(o);

        transverse_mercator const tm{.lat0 = 0.5,
                                     .lon0 = -0.25,
                                     .k0 = 0.75,
                                     .false_easting = 500000,
                                     .false_northing = 1000};
        CHECK(fmt::format("{}", tm) ==
              "transverse_mercator(lat0 = 0.5 rad, lon0 = -0.25 rad, k0 = 0.75, "
              "false_easting = 500000 m, false_northing = 1000 m)");
        CHECK(fmt::format("{:.2f}", tm) ==
              "transverse_mercator(lat0 = 0.50 rad, lon0 = -0.25 rad, k0 = 0.75, "
              "false_easting = 500000.00 m, false_northing = 1000.00 m)");
        same_at_runtime(tm);

        lambert_azimuthal const la{
            .lat0 = 0.5, .lon0 = -0.25, .false_easting = 4000, .false_northing = 3000};
        CHECK(fmt::format("{}", la) ==
              "lambert_azimuthal(lat0 = 0.5 rad, lon0 = -0.25 rad, false_easting = 4000 "
              "m, false_northing = 3000 m)");
        CHECK(fmt::format("{:.1f}", la) ==
              "lambert_azimuthal(lat0 = 0.5 rad, lon0 = -0.2 rad, false_easting = 4000.0 "
              "m, false_northing = 3000.0 m)");
        same_at_runtime(la);

        azimuthal_equidistant const ae{
            .lat0 = 0.5, .lon0 = -0.25, .false_easting = 4000, .false_northing = 3000};
        CHECK(fmt::format("{}", ae) ==
              "azimuthal_equidistant(lat0 = 0.5 rad, lon0 = -0.25 rad, false_easting = "
              "4000 m, false_northing = 3000 m)");
        CHECK(fmt::format("{:.2f}", ae) ==
              "azimuthal_equidistant(lat0 = 0.50 rad, lon0 = -0.25 rad, false_easting = "
              "4000.00 m, false_northing = 3000.00 m)");
        same_at_runtime(ae);

        helmert7 const h{
            .tx = 1, .ty = -2, .tz = 3, .rx = 0.5, .ry = -0.25, .rz = 0.125, .ds = 4};
        CHECK(fmt::format("{}", h) ==
              "helmert7(t = (1, -2, 3) m, r = (0.5, -0.25, 0.125) rad, ds = 4)");
        CHECK(fmt::format("{:.3f}", h) ==
              "helmert7(t = (1.000, -2.000, 3.000) m, r = (0.500, -0.250, 0.125) rad, "
              "ds = 4.000)");
        same_at_runtime(h);

        geo_pos const at{.lat = 0.5, .lon = -0.25, .height = 100};
        azimuthal_map const m{.station = at,
                              .el = wgs84,
                              .kind = azimuthal::gnomonic,
                              .M = {},
                              .C = vec3dp(1, -2, 0.5, 1),
                              .limit = trivec3dp(0, 0, 1, -3)};
        CHECK(fmt::format("{}", m) ==
              "azimuthal_map(gnomonic, station = geo_pos(lat = 0.5 rad, lon = -0.25 rad, "
              "height = 100 m), C = Vec3dp(1,-2,0.5,1), limit = TriVec3dp(0,0,1,-3))");
        CHECK(fmt::format("{:.2f}", m) ==
              "azimuthal_map(gnomonic, station = geo_pos(lat = 0.50 rad, lon = -0.25 "
              "rad, height = 100.00 m), C = Vec3dp(1.00,-2.00,0.50,1.00), limit = "
              "TriVec3dp(0.00,0.00,1.00,-3.00))");
        same_at_runtime(m);
    }

    TEST_CASE("geodesy: formatting of the geodesic problems; exact equality of positions")
    {
        geodesic_solution const s{.s12 = 1500, .azi1 = 0.5, .azi2 = -0.25};
        CHECK(fmt::format("{}", s) ==
              "geodesic_solution(s12 = 1500 m, azi1 = 0.5 rad, azi2 = -0.25 rad)");
        CHECK(fmt::format("{:.2f}", s) ==
              "geodesic_solution(s12 = 1500.00 m, azi1 = 0.50 rad, azi2 = -0.25 rad)");
        same_at_runtime(s);

        geo_pos const at{.lat = 0.5, .lon = -0.25, .height = 100};
        geodesic_destination const d{.pos = at, .azi2 = 0.125};
        CHECK(fmt::format("{}", d) ==
              "geodesic_destination(pos = geo_pos(lat = 0.5 rad, lon = -0.25 rad, height "
              "= 100 m), azi2 = 0.125 rad)");
        CHECK(fmt::format("{:.3f}", d) ==
              "geodesic_destination(pos = geo_pos(lat = 0.500 rad, lon = -0.250 rad, "
              "height = 100.000 m), azi2 = 0.125 rad)");
        same_at_runtime(d);

        // == is exact and looks at every field
        CHECK(at == geo_pos{.lat = 0.5, .lon = -0.25, .height = 100});
        CHECK_FALSE(at == geo_pos{.lat = 0.25, .lon = -0.25, .height = 100});
        CHECK_FALSE(at == geo_pos{.lat = 0.5, .lon = 0.25, .height = 100});
        CHECK_FALSE(at == geo_pos{.lat = 0.5, .lon = -0.25, .height = 101});
        CHECK(wgs84 == ellipsoid{wgs84.r_equator, wgs84.r_pole});
        CHECK_FALSE(wgs84 == ellipsoid{wgs84.r_equator + value_t(1.0), wgs84.r_pole});
        CHECK_FALSE(wgs84 == ellipsoid{wgs84.r_equator, wgs84.r_pole - value_t(1.0)});
    }

    TEST_CASE("orbits: formatting of the state, the elements, a look angle, the spinor")
    {
        orbit_state const st{
            .x = vec3d(7000, -20, 0.5), .v = vec3d(1, 7.5, -0.25), .t = 60};
        CHECK(fmt::format("{}", st) ==
              "orbit_state(x = Vec3d(7000,-20,0.5) m, v = Vec3d(1,7.5,-0.25) m/s, t = 60 "
              "s)");
        CHECK(fmt::format("{:.2f}", st) ==
              "orbit_state(x = Vec3d(7000.00,-20.00,0.50) m, v = Vec3d(1.00,7.50,-0.25) "
              "m/s, t = 60.00 s)");
        same_at_runtime(st);

        kepler_elements const el{
            .a = 7000, .e = 0.125, .i = 0.5, .raan = -0.25, .argp = 1.5, .nu = 3};
        CHECK(fmt::format("{}", el) ==
              "kepler_elements(a = 7000 m, e = 0.125, i = 0.5 rad, raan = -0.25 rad, "
              "argp = 1.5 rad, nu = 3 rad)");
        CHECK(fmt::format("{:.3f}", el) ==
              "kepler_elements(a = 7000.000 m, e = 0.125, i = 0.500 rad, raan = -0.250 "
              "rad, argp = 1.500 rad, nu = 3.000 rad)");
        same_at_runtime(el);

        look_angle const lo{.azimuth = 0.5, .elevation = -0.25, .range = 1200};
        CHECK(fmt::format("{}", lo) ==
              "look_angle(azimuth = 0.5 rad, elevation = -0.25 rad, range = 1200 m)");
        CHECK(fmt::format("{:.2f}", lo) ==
              "look_angle(azimuth = 0.50 rad, elevation = -0.25 rad, range = 1200.00 m)");
        same_at_runtime(lo);

        ks_state const ks{.U = mvec3d_e(1, -2, 0.5, 3),
                          .Up = mvec3d_e(0.25, 4, -5, 6),
                          .E = -8,
                          .tau = 9};
        CHECK(fmt::format("{}", ks) ==
              "ks_state(U = MVec3d_E(1,-2,0.5,3), Up = MVec3d_E(0.25,4,-5,6), E = -8 "
              "m^2/s^2, tau = 9 s)");
        CHECK(fmt::format("{:.2f}", ks) ==
              "ks_state(U = MVec3d_E(1.00,-2.00,0.50,3.00), Up = "
              "MVec3d_E(0.25,4.00,-5.00,6.00), E = -8.00 m^2/s^2, tau = 9.00 s)");
        same_at_runtime(ks);
    }

    TEST_CASE("magnetostatics 3d: formatting of a segment, a surface point, a magnet")
    {
        current_segment const s{.a = vec3d(1, -2, 0.5), .b = vec3d(3, 4, -5), .I = 6};
        CHECK(fmt::format("{}", s) ==
              "current_segment(a = Vec3d(1,-2,0.5), b = Vec3d(3,4,-5), I = 6)");
        CHECK(fmt::format("{:.1f}", s) == "current_segment(a = Vec3d(1.0,-2.0,0.5), b = "
                                          "Vec3d(3.0,4.0,-5.0), I = 6.0)");
        same_at_runtime(s);

        surface_point const p{.P = vec3d(1, -2, 0.5), .n = vec3d(0, 0, -1), .dA = 0.25};
        CHECK(fmt::format("{}", p) ==
              "surface_point(P = Vec3d(1,-2,0.5), n = Vec3d(0,0,-1), dA = 0.25)");
        CHECK(fmt::format("{:.2f}", p) == "surface_point(P = Vec3d(1.00,-2.00,0.50), n = "
                                          "Vec3d(0.00,0.00,-1.00), dA = 0.25)");
        same_at_runtime(p);

        magnetised_box const b{.c = vec3d(1, -2, 0.5),
                               .h = vec3d(3, 4, 5),
                               .R = mvec3d_e(0.5, -0.5, 0.5, 0.25),
                               .m = vec3d(0, 0, 7)};
        CHECK(fmt::format("{}", b) ==
              "magnetised_box(c = Vec3d(1,-2,0.5), h = Vec3d(3,4,5), R = "
              "MVec3d_E(0.5,-0.5,0.5,0.25), m = Vec3d(0,0,7))");
        CHECK(fmt::format("{:.2f}", b) ==
              "magnetised_box(c = Vec3d(1.00,-2.00,0.50), h = Vec3d(3.00,4.00,5.00), R = "
              "MVec3d_E(0.50,-0.50,0.50,0.25), m = Vec3d(0.00,0.00,7.00))");
        same_at_runtime(b);
    }
}
