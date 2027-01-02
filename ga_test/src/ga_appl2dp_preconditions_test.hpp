// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include "ga/ga_pga.hpp"

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::pga; // use specific operations of PGA (Projective GA)

/////////////////////////////////////////////////////////////////////////////////////////
// pga2dp mechanics and geodesics: the inputs each entry point refuses, with the message
// pinned so that an unrelated error cannot pass for the guard under test
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("PGA2DP mechanics preconditions")
{
    TEST_CASE("pga2dp: a frame tree refuses malformed frames and indices")
    {
        // a frame's origin is a unitized point
        CHECK_THROWS_WITH_AS(static_frame2dp("A", vec2dp(1.0, 2.0, 2.0)),
                             doctest::Contains("Unitized projective point expected"),
                             std::runtime_error);

        static_system2dp sys;
        // an empty system has no transformation, not even the identity
        CHECK_THROWS_WITH_AS((void)sys.get_pos_trafo(0, 0),
                             doctest::Contains("Index range"), std::runtime_error);

        sys.add_frame(static_frame2dp("W"));
        // a parent must already exist
        CHECK_THROWS_WITH_AS(sys.add_frame(static_frame2dp("B"), 3),
                             doctest::Contains("parent_idx must refer"),
                             std::runtime_error);
        sys.add_frame(static_frame2dp("B", vec2dp(1.0, 0.0, 1.0)), 0);
        CHECK_NOTHROW((void)sys.get_pos_trafo(1, 0));
        CHECK_THROWS_WITH_AS((void)sys.get_pos_trafo(0, 2),
                             doctest::Contains("Index range"), std::runtime_error);
    }

    TEST_CASE("pga2dp: a joint builder refuses a pivot or a direction its screw would "
              "misread")
    {
        // the screw is linear in the pivot or the direction, so their scale and sign are
        // the joint's: each of these was built silently until 2026-12-24
        auto const plate = make_plate_body(1.0, 1.0, 1.0);
        vec2dp const e1{1.0, 0.0, 0.0};
        dynamic_system2dp s;
        s.add_frame(static_frame2dp("W"));
        static_frame2dp const f("B", vec2dp(0.0, 1.0, 1.0));

        auto refused = [&](auto const& build, std::string const& message) {
            CAPTURE(message);
            CHECK_THROWS_WITH_AS(build(), doctest::Contains(message.c_str()),
                                 std::invalid_argument);
            // nothing was added: a refused call can be corrected and repeated
            CHECK(s.size() == 1);
            CHECK(s.dof_coords().empty());
        };

        // a direction for the pivot (the hinge would be a slider); the same point at
        // another weight, which would reverse the joint (-1) or double its angles (2)
        refused([&] { s.add_revolute_body(f, plate, e1); },
                "add_revolute_body: frame 'B': the pivot must be a unitized point "
                "(z = 1), got z = 0 (a direction, not a point)");
        refused([&] { s.add_revolute_body(f, plate, -O_2dp); }, "got z = -1");
        refused([&] { s.add_revolute_body(f, plate, 2.0 * O_2dp); }, "got z = 2");
        // a point for the direction; a length that is not one
        refused([&] { s.add_prismatic_body(f, plate, O_2dp); },
                "add_prismatic_body: frame 'B': the direction must have z = 0 (a "
                "direction), got z = 1");
        refused([&] { s.add_prismatic_body(f, plate, 2.0 * e1); },
                "the direction must have unit length, got 2");
        refused([&] { s.add_prismatic_body(f, plate, vec2dp{}); }, "length, got 0");
        refused([&] { s.add_prismatic_body(f, plate, vec2dp{0.7071, 0.7071, 0.0}); },
                "unit length, got 0.99999");
        value_t const nan = std::numeric_limits<value_t>::quiet_NaN();
        refused([&] { s.add_revolute_body(f, plate, vec2dp{0.0, 0.0, nan}); },
                "the pivot must be");
        refused([&] { s.add_prismatic_body(f, plate, vec2dp{1.0, nan, 0.0}); },
                "the direction must have unit length");

        // the closed-loop layer builds through the same calls
        closed_loop_system2dp cl;
        cl.add_frame(static_frame2dp("W"));
        CHECK_THROWS_WITH_AS(cl.add_revolute_body(f, plate, e1),
                             doctest::Contains("a direction, not a point"),
                             std::invalid_argument);

        // computed input passes: a direction normalized, a pivot unitized
        CHECK_NOTHROW(s.add_revolute_body(f, plate, unitize(vec2dp{0.3, 0.7, 3.0})));
        CHECK_NOTHROW(s.add_prismatic_body(static_frame2dp("C"), plate,
                                           bulk_normalize(vec2dp{1.0, 3.0, 0.0})));
        CHECK(s.dof_coords().size() == 2);
    }

    TEST_CASE("pga2dp: a single point mass at the origin has no inverse inertia")
    {
        // every row of the point-mass map vanishes but the two rotational couplings, so
        // the determinant is exactly zero
        auto const I = get_point_inertia(2.0, vec2dp(0.0, 0.0, 1.0));
        CHECK(det(I.view()) == 0.0);
        CHECK_THROWS_WITH_AS((void)get_inertia_inverse(I), doctest::Contains("singular"),
                             std::invalid_argument);
    }

    TEST_CASE("pga2dp: get_inertia_inverse refuses a singular map relative to its scale")
    {
        // one point mass OFF the origin: no zero row, and det() returns a rounding-level
        // ~1e-20 instead of 0 -- an exact-zero test let this through with entries of 2e20
        auto const single = get_point_inertia(3.0, vec2dp(1.0, 2.0, 1.0));
        CHECK(det(single.view()) != 0.0);
        CHECK_THROWS_WITH_AS((void)get_inertia_inverse(single),
                             doctest::Contains("singular"), std::invalid_argument);
        // ... at any mass: the test is relative
        CHECK_THROWS_AS(
            (void)get_inertia_inverse(get_point_inertia(1.0e6, vec2dp(1.0, 2.0, 1.0))),
            std::invalid_argument);

        // two point masses span the plane's motions: invertible, at any mass unit
        for (value_t const m : {1.0e-9, 1.0, 1.0e9}) {
            auto I = get_point_inertia(m, vec2dp(1.0, 2.0, 1.0));
            I += get_point_inertia(m, vec2dp(-0.5, 0.25, 1.0));
            CHECK_NOTHROW((void)get_inertia_inverse(I));
        }
        // a thin body is not a singular one (a diagonal inertia passes however unequal)
        CHECK_NOTHROW((void)make_plate_body(2.0, 1.0, 1.0e-4));
    }

    TEST_CASE("pga2dp: inverse_dynamics needs one acceleration per dof coordinate")
    {
        dynamic_system2dp s;
        s.add_frame(static_frame2dp("W"));
        s.add_body(static_frame2dp("B"), make_disc_body(1.0, 0.5)); // a free body
        REQUIRE(s.dof_coords().size() == 3);
        CHECK_NOTHROW((void)s.inverse_dynamics(std::vector<value_t>(3, 0.0)));
        CHECK_THROWS_WITH_AS((void)s.inverse_dynamics(std::vector<value_t>(2, 0.0)),
                             doctest::Contains("one entry per dof coordinate (3), got 2"),
                             std::invalid_argument);
    }

    TEST_CASE("pga2dp: an impact needs one value per active row; a restitution lies in "
              "[0, 1]")
    {
        closed_loop_system2dp cl;
        cl.system().set_gravity(vec2dp{});
        cl.add_frame(static_frame2dp("W"));
        cl.add_body(static_frame2dp("B", vec2dp{0.0, 0.05, 1.0}, 0.0),
                    make_disc_body(1.0, 0.05));
        size_t const b = cl.index_of("B");
        size_t const c = cl.add_loop_constraint(
            loop_constraint2dp{b, vec2dp{0.0, -0.05, 1.0}, cl.index_of("W"),
                               vec2dp{0.0, 0.0, 1.0}, constraint2dp::coincidence});
        cl.set_loop_active(c, true);
        REQUIRE(cl.constraint_rows() == 2);
        CHECK_NOTHROW((void)cl.impact(std::vector<value_t>(2, 0.5)));
        CHECK_THROWS_WITH_AS((void)cl.impact(std::vector<value_t>(3, 0.5)),
                             "closed_loop_system2dp::impact: 3 values for 2 active rows",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)cl.impact_to(std::vector<value_t>(1, 0.0)),
            "closed_loop_system2dp::impact_to: 1 values for 2 active rows",
            std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            cl.apply_impulse(std::vector<value_t>(3, 0.0)),
            "closed_loop_system2dp::apply_impulse: 3 values for 2 active rows",
            std::invalid_argument);
        cl.set_loop_active(c, false);
        ground_contact2dp gc(cl, ground_contact2dp::ground_line(vec2dp{0.0, 0.0, 1.0},
                                                                vec2dp{1.0, 0.0, 1.0}));
        for (value_t const e : {value_t(-0.1), value_t(1.5)})
            CHECK_THROWS_WITH_AS(
                (void)gc.add(
                    {.frame = b, .point_b = vec2dp{0.0, -0.05, 1.0}, .restitution = e}),
                "ground_contact2dp::add: the restitution must lie in [0, 1], 0 plastic, "
                "1 "
                "elastic",
                std::invalid_argument);
        CHECK_NOTHROW((void)gc.add(
            {.frame = b, .point_b = vec2dp{0.0, -0.05, 1.0}, .restitution = 1.0}));
    }

    TEST_CASE("pga2dp: friction is refused where it is not modeled, or negative")
    {
        closed_loop_system2dp cl;
        cl.add_frame(static_frame2dp("W"));
        cl.add_body(static_frame2dp("B", vec2dp{0.0, 0.05, 1.0}),
                    make_plate_body(1.0, 0.1, 0.1));
        size_t const b = cl.index_of("B"), w = cl.index_of("W");
        vec2dp const pt{0.0, -0.05, 1.0};
        size_t const pin = cl.add_loop_constraint(
            loop_constraint2dp{b, pt, w, O_2dp, constraint2dp::coincidence});
        size_t const line = cl.add_loop_constraint(
            loop_constraint2dp{b, pt, w, O_2dp, constraint2dp::on_line});
        CHECK_THROWS_WITH_AS(cl.set_loop_friction(pin, 0.5),
                             "closed_loop_system2dp::set_loop_friction: friction acts on "
                             "an on_line constraint only",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(cl.set_loop_friction(line, -0.1),
                             "closed_loop_system2dp::set_loop_friction: the friction "
                             "coefficient must not be negative",
                             std::invalid_argument);
        CHECK_NOTHROW(cl.set_loop_friction(line, 0.0));
        cl.set_loop_active(pin, false);
        cl.set_loop_active(line, false);
        ground_contact2dp gc(
            cl, ground_contact2dp::ground_line(O_2dp, vec2dp{1.0, 0.0, 1.0}));
        CHECK_THROWS_WITH_AS(
            (void)gc.add({.frame = b, .point_b = pt, .mu = -0.2}),
            "ground_contact2dp::add: the friction coefficient must not be negative",
            std::invalid_argument);
        for (bool const segment : {false, true})
            CHECK_THROWS_WITH_AS(
                (void)gc.add(
                    {.frame = b,
                     .point_b = pt,
                     .kind = segment ? contact_kind2dp::point : contact_kind2dp::flat,
                     .half_length = 0.05,
                     .segment = segment,
                     .end_b = vec2dp{0.05, -0.05, 1.0},
                     .mu = 0.5}),
                "ground_contact2dp::add: friction is not modeled for a flat contact or a "
                "segment",
                std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)gc.add({.frame = b, .point_b = pt, .mu = 0.5, .mu_static = 0.4}),
            "ground_contact2dp::add: the static friction coefficient must not be below "
            "the kinetic one",
            std::invalid_argument);
        size_t const c = gc.add({.frame = b, .point_b = pt, .mu = 0.5});
        CHECK_THROWS_WITH_AS(
            gc.set_kind(c, contact_kind2dp::flat),
            "ground_contact2dp::set_kind: friction is not modeled for a flat contact",
            std::invalid_argument);
    }

    TEST_CASE("pga2dp: rolling is refused where it is not modeled")
    {
        // a disc needs a radius and rolls on a fixed line
        closed_loop_system2dp cl;
        cl.add_frame(static_frame2dp("W"));
        size_t const w = cl.index_of("W");
        cl.add_body(static_frame2dp("B", vec2dp{0.0, 0.1, 1.0}),
                    make_disc_body(1.0, 0.1));
        cl.add_body(static_frame2dp("T", vec2dp{0.0, -1.0, 1.0}),
                    make_plate_body(1.0, 0.1, 0.1), kin_state2dp{}, w);
        size_t const b = cl.index_of("B");
        size_t const t = cl.index_of("T"); // a free body: a moving line
        for (auto const k : {constraint2dp::rolling_disc, constraint2dp::on_line})
            CHECK_THROWS_WITH_AS(
                (void)cl.add_loop_constraint(
                    loop_constraint2dp{b, O_2dp, w, O_2dp, k, -0.1}),
                "closed_loop_system2dp::add_loop_constraint: the radius must not be "
                "negative",
                std::invalid_argument);
        CHECK_THROWS_WITH_AS(
            (void)cl.add_loop_constraint(
                loop_constraint2dp{b, O_2dp, t, O_2dp, constraint2dp::rolling_disc, 0.1}),
            "closed_loop_system2dp::add_loop_constraint: a disc rolls on a fixed line "
            "only (frame b moves)",
            std::invalid_argument);
        // a line on a driven joint moves too; a drive may be set after the loop, so it is
        // refused where the loop is evaluated
        cl.add_revolute_body(static_frame2dp("D", vec2dp{0.0, -2.0, 1.0}),
                             make_plate_body(1.0, 0.1, 0.1), O_2dp, 0.0, 0.0, w);
        size_t const d = cl.index_of("D");
        cl.system().set_driven_rate(d, 1.0);
        size_t const dl = cl.add_loop_constraint(
            loop_constraint2dp{b, O_2dp, d, O_2dp, constraint2dp::rolling_disc, 0.1});
        CHECK_THROWS_WITH_AS((void)cl.joint_accelerations(),
                             "closed_loop_system2dp: a disc rolls on a fixed line only "
                             "(frame b moves)",
                             std::invalid_argument);
        cl.set_loop_active(dl, false);

        ground_contact2dp gc(
            cl, ground_contact2dp::ground_line(O_2dp, vec2dp{1.0, 0.0, 1.0}));
        CHECK_THROWS_WITH_AS(
            (void)gc.add({.frame = b, .point_b = O_2dp, .kind = contact_kind2dp::disc}),
            "ground_contact2dp::add: a disc needs a positive radius",
            std::invalid_argument);
        size_t const disc = gc.add(
            {.frame = b, .point_b = O_2dp, .kind = contact_kind2dp::disc, .radius = 0.1});
        size_t const pt = gc.add({.frame = b, .point_b = O_2dp});
        for (size_t const c : {disc, pt})
            CHECK_THROWS_WITH_AS(
                gc.set_kind(c,
                            c == disc ? contact_kind2dp::point : contact_kind2dp::disc),
                "ground_contact2dp::set_kind: a disc is made by add() and keeps its kind",
                std::invalid_argument);
    }

    TEST_CASE("geodesics: dms2deg and deg2dms refuse what they cannot read or write")
    {
        // a lone decimal point is not a number
        CHECK_THROWS_WITH_AS((void)dms2deg(".N", geo_angle::latitude),
                             doctest::Contains("malformed number"),
                             std::invalid_argument);
        // nothing may follow the hemisphere letter
        CHECK_THROWS_WITH_AS((void)dms2deg("52.5N x", geo_angle::latitude),
                             doctest::Contains("trailing characters"),
                             std::invalid_argument);
        // a longitude beyond a full turn
        CHECK_THROWS_WITH_AS((void)dms2deg("400E", geo_angle::longitude),
                             doctest::Contains("longitude outside"),
                             std::invalid_argument);
        CHECK(dms2deg("359.5E", geo_angle::longitude) == 359.5);

        // the seconds' resolution is 0..9 decimals
        CHECK_THROWS_AS((void)deg2dms(52.5, geo_angle::latitude, 10),
                        std::invalid_argument);
        CHECK_THROWS_AS((void)deg2dms(52.5, geo_angle::latitude, -1),
                        std::invalid_argument);
        CHECK(deg2dms(52.5, geo_angle::latitude, 9) == "52°30'00.000000000\"N");
    }
}
