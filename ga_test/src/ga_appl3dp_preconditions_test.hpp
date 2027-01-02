// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include "ga/ga_pga.hpp"

#include "ga_appl3dp_mass_properties_test.hpp" // its meshes

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::pga; // use specific operations of PGA (Projective GA)

/////////////////////////////////////////////////////////////////////////////////////////
// pga3dp mechanics: the inputs each entry point refuses, with the message pinned so that
// an unrelated error cannot pass for the guard under test
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("PGA3DP mechanics preconditions")
{
    TEST_CASE("pga3dp: a frame tree refuses malformed frames, names and indices")
    {
        CHECK_THROWS_WITH_AS(static_frame3dp("A", vec3dp(1.0, 2.0, 3.0, 2.0)),
                             doctest::Contains("Unitized projective point expected"),
                             std::runtime_error);

        static_system3dp sys;
        CHECK_THROWS_WITH_AS((void)sys.get_pos_trafo(0, 0),
                             doctest::Contains("Index range"), std::runtime_error);

        sys.add_frame(static_frame3dp("W"));
        CHECK_THROWS_WITH_AS(sys.add_frame(static_frame3dp("B"), 1),
                             doctest::Contains("parent_idx must refer"),
                             std::runtime_error);
        // names are unique: they are how a frame is found again
        CHECK_THROWS_WITH_AS(sys.add_frame(static_frame3dp("W")),
                             doctest::Contains("must be unique"), std::runtime_error);
        sys.add_frame(static_frame3dp("B", vec3dp(0.0, 1.0, 0.0, 1.0)), 0);
        CHECK(sys.index_of("B") == 1);
        CHECK_THROWS_WITH_AS((void)sys.index_of("C"),
                             doctest::Contains("no frame named 'C'"), std::runtime_error);
        CHECK_NOTHROW((void)sys.get_pos_trafo(1, 0));
        CHECK_THROWS_WITH_AS((void)sys.get_pos_trafo(2, 0),
                             doctest::Contains("Index range"), std::runtime_error);
    }

    TEST_CASE(
        "pga3dp: a joint builder refuses a pivot or an axis its screw would misread")
    {
        // the screw is linear in the pivot and in the axis, so their scale and sign are
        // the joint's: each of these was built silently until 2026-12-24
        auto const box = make_cuboid_body(1.0, 1.0, 1.0, 1.0);
        vec3dp const e3{0.0, 0.0, 1.0, 0.0};
        dynamic_system3dp s;
        s.add_frame(static_frame3dp("W"));
        static_frame3dp const f("B", vec3dp(0.0, 1.0, 0.0, 1.0));

        auto refused = [&](auto const& build, std::string const& message) {
            CAPTURE(message);
            CHECK_THROWS_WITH_AS(build(), doctest::Contains(message.c_str()),
                                 std::invalid_argument);
            // nothing was added: a refused call can be corrected and repeated
            CHECK(s.size() == 1);
            CHECK(s.dof_coords().empty());
        };
        std::string const at = "add_revolute_body: frame 'B': the ";

        // exchanged; a direction for the pivot; the same point at another weight, which
        // would reverse the joint (-1) or double its angles (2)
        refused([&] { s.add_revolute_body(f, box, e3, O_3dp); },
                at + "pivot must be a unitized point (w = 1), got w = 0 (a direction: "
                     "are pivot and axis exchanged?)");
        refused([&] { s.add_revolute_body(f, box, -O_3dp, e3); }, "got w = -1");
        refused([&] { s.add_revolute_body(f, box, 2.0 * O_3dp, e3); }, "got w = 2");
        // a point for the axis; a length that is not one, also by a hand-rounded entry
        refused([&] { s.add_revolute_body(f, box, O_3dp, O_3dp); },
                at + "axis must have w = 0 (a direction), got w = 1");
        refused([&] { s.add_revolute_body(f, box, O_3dp, 2.0 * e3); },
                at + "axis must have unit length, got 2");
        refused([&] { s.add_revolute_body(f, box, O_3dp, vec3dp{}); }, "length, got 0");
        refused(
            [&] { s.add_revolute_body(f, box, O_3dp, vec3dp{0.7071, 0.7071, 0.0, 0.0}); },
            "unit length, got 0.99999");
        refused([&] { s.add_revolute_body(f, box, O_3dp, (1.0 + 1.0e-9) * e3); },
                "unit length, got 1.000000001");
        // not a number is neither
        value_t const nan = std::numeric_limits<value_t>::quiet_NaN();
        refused([&] { s.add_revolute_body(f, box, vec3dp{0.0, 0.0, 0.0, nan}, e3); },
                "the pivot must be");
        refused([&] { s.add_revolute_body(f, box, O_3dp, vec3dp{0.0, nan, 1.0, 0.0}); },
                "the axis must have unit length");

        // every other builder, on each of its arguments
        refused([&] { s.add_helical_body(f, box, e3, e3, 0.1); },
                "add_helical_body: frame 'B': the pivot");
        refused([&] { s.add_helical_body(f, box, O_3dp, 2.0 * e3, 0.1); },
                "add_helical_body: frame 'B': the axis");
        refused([&] { s.add_cylindrical_body(f, box, e3, e3); },
                "add_cylindrical_body: frame 'B': the pivot");
        refused([&] { s.add_cylindrical_body(f, box, O_3dp, 2.0 * e3); },
                "add_cylindrical_body: frame 'B': the axis");
        refused([&] { s.add_spherical_body(f, box, e3); },
                "add_spherical_body: frame 'B': the pivot");
        refused([&] { s.add_planar_body(f, box, e3, e3); },
                "add_planar_body: frame 'B': the pivot");
        refused([&] { s.add_planar_body(f, box, O_3dp, 2.0 * e3); },
                "add_planar_body: frame 'B': the normal");
        refused([&] { s.add_prismatic_body(f, box, O_3dp); },
                "add_prismatic_body: frame 'B': the direction must have w = 0");
        refused([&] { s.add_prismatic_body(f, box, 2.0 * e3); },
                "add_prismatic_body: frame 'B': the direction must have unit length");

        // the closed-loop layer builds through the same calls
        closed_loop_system3dp cl;
        cl.add_frame(static_frame3dp("W"));
        CHECK_THROWS_WITH_AS(cl.add_revolute_body(f, box, e3, O_3dp),
                             doctest::Contains("exchanged"), std::invalid_argument);

        // computed input passes: a direction normalized, both moved by a long chain of
        // motors, the pivot unitized afterwards
        vec3dp pivot{0.3, -0.2, 0.7, 1.0};
        vec3dp axis = bulk_normalize(vec3dp{1.0, 2.0, 3.0, 0.0});
        for (int k = 0; k < 200; ++k) {
            auto const M = get_motor(wdg(vec3dp{0.1, 0.2, 0.3, 1.0},
                                         bulk_normalize(vec3dp{3.0, 1.0, -2.0, 0.0})),
                                     0.37 + 0.01 * k);
            pivot = unitize(move3dp(pivot, M));
            axis = move3dp(axis, M);
        }
        CHECK(value_t(bulk_nrm(axis)) != 1.0); // rounding is there to be tolerated
        CHECK_NOTHROW(s.add_revolute_body(f, box, pivot, axis));
        CHECK(s.dof_coords().size() == 1);
    }

    TEST_CASE("pga3dp: a single point mass at the origin has no inverse inertia")
    {
        auto const I = get_point_inertia(2.0, vec3dp(0.0, 0.0, 0.0, 1.0));
        CHECK(det(I.view()) == 0.0);
        CHECK_THROWS_WITH_AS((void)get_inertia_inverse(I), doctest::Contains("singular"),
                             std::invalid_argument);
    }

    TEST_CASE("pga3dp: get_inertia_inverse refuses a singular map relative to its scale")
    {
        // one point mass OFF the origin: no zero row, det() ~1e-75 instead of 0
        auto const single = get_point_inertia(3.0, vec3dp(1.0, 2.0, 0.5, 1.0));
        CHECK(det(single.view()) != 0.0);
        CHECK_THROWS_WITH_AS((void)get_inertia_inverse(single),
                             doctest::Contains("singular"), std::invalid_argument);
        // two point masses still leave the rotation about their joining line free
        auto pair = get_point_inertia(1.0, vec3dp(1.0, 2.0, 0.5, 1.0));
        pair += get_point_inertia(1.0, vec3dp(-0.5, 0.25, 1.0, 1.0));
        CHECK_THROWS_AS((void)get_inertia_inverse(pair), std::invalid_argument);

        // three non-collinear point masses span every motion: invertible at any mass unit
        for (value_t const m : {1.0e-9, 1.0, 1.0e9}) {
            auto I = get_point_inertia(m, vec3dp(1.0, 2.0, 0.5, 1.0));
            I += get_point_inertia(m, vec3dp(-0.5, 0.25, 1.0, 1.0));
            I += get_point_inertia(m, vec3dp(0.3, -1.0, -0.7, 1.0));
            CHECK_NOTHROW((void)get_inertia_inverse(I));
        }
        // a thin body is not a singular one
        CHECK_NOTHROW((void)make_cuboid_body(2.0, 1.0, 1.0e-4, 1.0e-4));
    }

    TEST_CASE("pga3dp: inverse_dynamics needs one acceleration per dof coordinate")
    {
        dynamic_system3dp s;
        s.add_frame(static_frame3dp("W"));
        s.add_body(static_frame3dp("B"), make_cuboid_body(1.0, 1.0, 1.0, 1.0));
        REQUIRE(s.dof_coords().size() == 6);
        CHECK_NOTHROW((void)s.inverse_dynamics(std::vector<value_t>(6, 0.0)));
        CHECK_THROWS_WITH_AS((void)s.inverse_dynamics(std::vector<value_t>(7, 0.0)),
                             doctest::Contains("one entry per dof coordinate (6), got 7"),
                             std::invalid_argument);
    }

    TEST_CASE("pga3dp: an impact needs one value per active row; a restitution lies in "
              "[0, 1]")
    {
        closed_loop_system3dp cl;
        cl.system().set_gravity(vec3dp{});
        cl.add_frame(static_frame3dp("W"));
        cl.add_body(static_frame3dp("B", vec3dp{0.0, 0.0, 0.05, 1.0}),
                    make_cuboid_body(1.0, 0.1, 0.1, 0.1));
        size_t const b = cl.index_of("B");
        size_t const c = cl.add_loop_constraint(
            loop_constraint3dp{b, vec3dp{0.0, 0.0, -0.05, 1.0}, cl.index_of("W"),
                               vec3dp{0.0, 0.0, 0.0, 1.0}, constraint3dp::coincidence});
        cl.set_loop_active(c, true);
        REQUIRE(cl.constraint_rows() == 3);
        CHECK_NOTHROW((void)cl.impact(std::vector<value_t>(3, 0.5)));
        CHECK_THROWS_WITH_AS((void)cl.impact(std::vector<value_t>(2, 0.5)),
                             "closed_loop_system3dp::impact: 2 values for 3 active rows",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)cl.impact_to(std::vector<value_t>(4, 0.0)),
            "closed_loop_system3dp::impact_to: 4 values for 3 active rows",
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            cl.apply_impulse(std::vector<value_t>(2, 0.0)),
            "closed_loop_system3dp::apply_impulse: 2 values for 3 active rows",
            std::invalid_argument);
        cl.set_loop_active(c, false);
        ground_contact3dp gc(cl,
                             ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                             vec3dp{1.0, 0.0, 0.0, 1.0},
                                                             vec3dp{0.0, 1.0, 0.0, 1.0}));
        for (value_t const e : {value_t(-0.1), value_t(1.5)})
            CHECK_THROWS_WITH_AS((void)gc.add({.frame = b,
                                               .point_b = vec3dp{0.0, 0.0, -0.05, 1.0},
                                               .restitution = e}),
                                 "ground_contact3dp::add: the restitution must lie in "
                                 "[0, 1], 0 plastic, 1 "
                                 "elastic",
                                 std::invalid_argument);
        CHECK_NOTHROW((void)gc.add(
            {.frame = b, .point_b = vec3dp{0.0, 0.0, -0.05, 1.0}, .restitution = 1.0}));
    }

    TEST_CASE("pga3dp: friction is refused where it is not modeled, or negative")
    {
        closed_loop_system3dp cl;
        cl.add_frame(static_frame3dp("W"));
        cl.add_body(static_frame3dp("B", vec3dp{0.0, 0.0, 0.05, 1.0}),
                    make_cuboid_body(1.0, 0.1, 0.1, 0.1));
        size_t const b = cl.index_of("B");
        size_t const pin = cl.add_loop_constraint(
            loop_constraint3dp{b, vec3dp{0.0, 0.0, -0.05, 1.0}, cl.index_of("W"),
                               vec3dp{0.0, 0.0, 0.0, 1.0}, constraint3dp::coincidence});
        size_t const pl = cl.add_loop_constraint(
            loop_constraint3dp{b, vec3dp{0.0, 0.0, -0.05, 1.0}, cl.index_of("W"),
                               vec3dp{0.0, 0.0, 0.0, 1.0}, constraint3dp::on_plane});
        CHECK_THROWS_WITH_AS(cl.set_loop_friction(pin, 0.5),
                             "closed_loop_system3dp::set_loop_friction: friction acts on "
                             "an on_plane or wheel_on_plane constraint only",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(cl.set_loop_friction(pl, -0.1),
                             "closed_loop_system3dp::set_loop_friction: the friction "
                             "coefficient must not be negative",
                             std::invalid_argument);
        CHECK_NOTHROW(cl.set_loop_friction(pl, 0.0));
        cl.set_loop_active(pin, false);
        cl.set_loop_active(pl, false);
        ground_contact3dp gc(cl,
                             ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                             vec3dp{1.0, 0.0, 0.0, 1.0},
                                                             vec3dp{0.0, 1.0, 0.0, 1.0}));
        vec3dp const pt{0.0, 0.0, -0.05, 1.0};
        CHECK_THROWS_WITH_AS(
            (void)gc.add({.frame = b, .point_b = pt, .mu = -0.2}),
            "ground_contact3dp::add: the friction coefficient must not be negative",
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)gc.add({.frame = b,
                          .point_b = pt,
                          .kind = contact_kind3dp::flat,
                          .half_length = 0.05,
                          .half_width = 0.05,
                          .mu = 0.5}),
            "ground_contact3dp::add: friction is not modeled for a flat contact",
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)gc.add({.frame = b, .point_b = pt, .mu = 0.5, .mu_static = 0.4}),
            "ground_contact3dp::add: the static friction coefficient "
            "must not be below the kinetic one",
            std::invalid_argument);
        size_t const c = gc.add({.frame = b, .point_b = pt, .mu = 0.5});
        CHECK_THROWS_WITH_AS(
            gc.set_kind(c, contact_kind3dp::flat),
            "ground_contact3dp::set_kind: friction is not modeled for a flat contact",
            std::invalid_argument);
    }

    TEST_CASE("pga3dp: rolling is refused where it is not modeled")
    {
        // a ball or a wheel needs a radius, rolls on a fixed plane, and does not lie flat
        closed_loop_system3dp cl;
        cl.add_frame(static_frame3dp("W"));
        cl.add_body(static_frame3dp("B", vec3dp{0.0, 0.0, 0.1, 1.0}),
                    make_cuboid_body(1.0, 0.1, 0.1, 0.1));
        size_t const w = cl.index_of("W");
        cl.add_body(static_frame3dp("T", vec3dp{0.0, 0.0, -1.0, 1.0}),
                    make_cuboid_body(1.0, 0.1, 0.1, 0.1), kin_state3dp{}, w);
        size_t const b = cl.index_of("B");
        size_t const t = cl.index_of("T"); // a free body: a moving plane
        vec3dp const O{0.0, 0.0, 0.0, 1.0};
        CHECK_THROWS_WITH_AS(
            (void)cl.add_loop_constraint(
                loop_constraint3dp{b, O, w, O, constraint3dp::rolling_ball, -0.1}),
            "closed_loop_system3dp::add_loop_constraint: the radius must not be negative",
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)cl.add_loop_constraint(
                loop_constraint3dp{b, O, w, O, constraint3dp::on_plane, -0.1}),
            "closed_loop_system3dp::add_loop_constraint: the radius must not be negative",
            std::invalid_argument);
        for (auto const k : {constraint3dp::rolling_ball, constraint3dp::wheel_on_plane,
                             constraint3dp::rolling_wheel})
            CHECK_THROWS_WITH_AS(
                (void)cl.add_loop_constraint(loop_constraint3dp{b, O, t, O, k, 0.1}),
                "closed_loop_system3dp::add_loop_constraint: a ball or a wheel rolls or "
                "slides on a fixed plane only (frame b moves)",
                std::invalid_argument);
        // a wheel lying flat (its axis along the plane's normal) has no lowest point
        size_t const wl = cl.add_loop_constraint(
            loop_constraint3dp{b, O, w, O, constraint3dp::rolling_wheel, 0.1});
        CHECK_THROWS_WITH_AS((void)cl.joint_accelerations(),
                             "closed_loop_system3dp: a wheel lying flat on its plane "
                             "touches it along its rim, not at a point",
                             std::runtime_error);
        cl.set_loop_active(wl, false);
        // a plane on a driven joint moves too; a drive may be set after the loop, so it
        // is refused where the loop is evaluated
        cl.add_revolute_body(static_frame3dp("D", vec3dp{0.0, 0.0, -2.0, 1.0}),
                             make_cuboid_body(1.0, 0.1, 0.1, 0.1), O_3dp,
                             vec3dp{0.0, 0.0, 1.0, 0.0}, 0.0, 0.0, w);
        size_t const d = cl.index_of("D");
        cl.system().set_driven_rate(d, 1.0);
        size_t const dl = cl.add_loop_constraint(
            loop_constraint3dp{b, O, d, O, constraint3dp::rolling_ball, 0.1});
        CHECK_THROWS_WITH_AS(
            (void)cl.joint_accelerations(),
            "closed_loop_system3dp: a ball or a wheel rolls or slides on "
            "a fixed plane only (frame b moves)",
            std::invalid_argument);
        cl.set_loop_active(dl, false);

        ground_contact3dp gc(cl,
                             ground_contact3dp::ground_plane(vec3dp{0.0, 0.0, 0.0, 1.0},
                                                             vec3dp{1.0, 0.0, 0.0, 1.0},
                                                             vec3dp{0.0, 1.0, 0.0, 1.0}));
        for (auto const k : {contact_kind3dp::ball, contact_kind3dp::wheel})
            CHECK_THROWS_WITH_AS(
                (void)gc.add({.frame = b, .point_b = O, .kind = k}),
                "ground_contact3dp::add: a ball or a wheel needs a positive radius",
                std::invalid_argument);
        size_t const ball = gc.add(
            {.frame = b, .point_b = O, .kind = contact_kind3dp::ball, .radius = 0.1});
        size_t const pt = gc.add({.frame = b, .point_b = O});
        CHECK_THROWS_WITH_AS(gc.set_kind(ball, contact_kind3dp::point),
                             "ground_contact3dp::set_kind: a ball or a wheel is made by "
                             "add() and keeps its kind",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(gc.set_kind(pt, contact_kind3dp::wheel),
                             "ground_contact3dp::set_kind: a ball or a wheel is made by "
                             "add() and keeps its kind",
                             std::invalid_argument);
    }
}

TEST_SUITE("PGA3DP: mass properties preconditions")
{
    using namespace mass_props;

    TEST_CASE("mass properties: the meshes refused, with the message pinned")
    {
        // one triangle of a closed tetrahedron the other way round: its edges run in its
        // neighbours' directions
        mesh flipped = tetrahedron();
        std::swap(flipped.f[0][1], flipped.f[0][2]);
        CHECK_THROWS_WITH_AS((void)props(flipped),
                             doctest::Contains("is used twice in one direction"),
                             std::invalid_argument);
        // a box with one triangle missing: a hole
        mesh open = box(vec3d{0, 0, 0}, 1, 1, 1);
        open.f.pop_back();
        CHECK_THROWS_WITH_AS((void)props(open),
                             doctest::Contains("the mesh is not closed"),
                             std::invalid_argument);
        // closed and consistent, but inside out
        CHECK_THROWS_WITH_AS((void)props(reversed(box(vec3d{0, 0, 0}, 1, 1, 1))),
                             doctest::Contains("the volume is not positive"),
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS((void)props(mesh{}),
                             doctest::Contains("the volume is not positive"),
                             std::invalid_argument);
        mesh wrong_index = tetrahedron();
        wrong_index.f[0][0] = 7;
        CHECK_THROWS_WITH_AS(
            (void)props(wrong_index),
            doctest::Contains("the triangle index 7 refers to no vertex"),
            std::invalid_argument);
        mesh repeated = tetrahedron();
        repeated.f[0][1] = repeated.f[0][0];
        CHECK_THROWS_WITH_AS((void)props(repeated),
                             doctest::Contains("a triangle repeats a vertex"),
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS((void)props(tetrahedron(), 0.0),
                             doctest::Contains("the density must be positive"),
                             std::invalid_argument);
        // the accepted mesh beside them: nothing refused
        CHECK_NOTHROW((void)props(tetrahedron()));
    }
}
