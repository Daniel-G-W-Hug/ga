// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// What a sliding and a rolling contact cost per step, against a pinned one. One body, a
// ball (m = 1, a = 0.1, I = 2/5 m a^2) or a disc wheel (1/2 m a^2 about its axis), on a
// level floor, gravity -z, dt = 1 ms; each state holds for the whole trial:
//
//   at rest       -- the ball on its lowest point
//   sliding       -- launched at 2 m/s without spin, mu = 0.01: the slip ends after
//                    5.8 s (the ball) and 6.8 s (the wheel), beyond the trial's 2 s
//   rolling       -- launched rolling at 1 m/s
//
// Two layers. The closed-loop layer alone (closed_loop_system3dp::step), the cost of the
// rows: a free body (no rows), a pin (coincidence, 3 rows), a point on the plane at the
// radius (on_plane, 1 row) without and with friction (the non-symmetric solve), the
// rolling rows of a ball and a wheel (3 rows), a sliding wheel (wheel_on_plane with
// friction). The contact layer (ground_contact3dp::step), what a user pays: the same
// states with their event tests -- the touchdown search's heights, the lift-off rule, and
// with friction the cone test of a sticking contact or the slip's end of a sliding one.
//
// Each row: the median over the trials of the time per step, the fastest trial, and the
// ratio of the medians to the pin of its layer. Before anything is timed every arm is run
// once and its state checked at the end (still at rest, still sliding, still rolling, no
// event beyond its engagement). Run it on a quiet machine. On demand only
// (EXCLUDE_FROM_ALL):
//
//     cmake --build build --target ga_bench_contact_friction
//     ./build/ga_test/ga_bench_contact_friction
/////////////////////////////////////////////////////////////////////////////////////////

#include "ga/ga_pga.hpp"

#include <algorithm>  // std::sort, std::min_element
#include <chrono>     // std::chrono::steady_clock
#include <cmath>      // std::abs, std::hypot
#include <cstdlib>    // EXIT_FAILURE
#include <functional> // std::function
#include <limits>     // std::numeric_limits
#include <string>     // std::string
#include <utility>    // std::move
#include <vector>     // std::vector

#include <fmt/format.h>

using namespace hd::ga;
using namespace hd::ga::pga;

namespace {

constexpr value_t k_g = 9.81, k_m = 1.0, k_a = 0.1, k_dt = 1e-3;
constexpr int k_steps = 2000; // 2 s per trial
constexpr int k_trials = 15;
constexpr value_t k_no_mu = std::numeric_limits<value_t>::infinity();

enum class body { ball, wheel };
enum class state { rest, sliding, rolling };

// the body on the level floor, centre at height a: a ball, or a disc wheel with its axis
// along y (a turn about x by -90 degrees: its own x axis is the world's, its own z axis
// the world's y, so rolling along +x spins it about its own z)
closed_loop_system3dp scene(body b, state s)
{
    closed_loop_system3dp cl;
    cl.system().set_gravity(vec3dp{0.0, 0.0, -k_g, 0.0});
    cl.add_frame(static_frame3dp("W"));
    value_t const v = (s == state::sliding) ? 2.0 : (s == state::rolling) ? 1.0 : 0.0;
    value_t const w = (s == state::rolling) ? v / k_a : 0.0;
    if (b == body::ball) {
        value_t const I = 0.4 * k_m * k_a * k_a;
        cl.add_body(static_frame3dp("body", vec3dp{0.0, 0.0, k_a, 1.0}),
                    make_body_from_inertia(k_m, I, I, I),
                    kin_state3dp{.vel = vec3dp{v, 0.0, 0.0, 0.0},
                                 .omega = vec3dp{0.0, w, 0.0, 0.0}},
                    0);
    }
    else
        cl.add_body(static_frame3dp("body", vec3dp{0.0, 0.0, k_a, 1.0},
                                    vec3dp{-pi / 2, 0.0, 0.0, 0.0}),
                    make_body_from_inertia(k_m, 0.25 * k_m * k_a * k_a,
                                           0.25 * k_m * k_a * k_a, 0.5 * k_m * k_a * k_a),
                    kin_state3dp{.vel = vec3dp{v, 0.0, 0.0, 0.0},
                                 .omega = vec3dp{0.0, 0.0, w, 0.0}},
                    0);
    return cl;
}

// the world velocity of the lowest point (the body's material point there)
vec3dp contact_velocity(closed_loop_system3dp& cl)
{
    vec3dp const P = unitize(move3dp(O_3dp, cl.system().get_pos_trafo(1, 0)));
    return cl.system().point_velocity(vec3dp{P.x, P.y, P.z - k_a, 1.0}, 1);
}

// --- the closed-loop arms --------------------------------------------------------------

enum class rows { none, pin, plane, plane_friction, roll, wheel_roll, wheel_slide };

closed_loop_system3dp loop_scene(rows r)
{
    body const b =
        (r == rows::wheel_roll || r == rows::wheel_slide) ? body::wheel : body::ball;
    state const s = (r == rows::none || r == rows::pin)          ? state::rest
                    : (r == rows::roll || r == rows::wheel_roll) ? state::rolling
                                                                 : state::sliding;
    closed_loop_system3dp cl = scene(b, s);
    vec3dp const below{0.0, 0.0, -k_a, 1.0}; // the lowest point in the ball's frame
    switch (r) {
        case rows::none:
            break;
        case rows::pin:
            (void)cl.add_loop_constraint(
                loop_constraint3dp{1, below, 0, O_3dp, constraint3dp::coincidence});
            break;
        case rows::plane:
        case rows::plane_friction: {
            size_t const c = cl.add_loop_constraint(
                loop_constraint3dp{1, O_3dp, 0, O_3dp, constraint3dp::on_plane, k_a});
            if (r == rows::plane_friction) cl.set_loop_friction(c, 0.01);
            break;
        }
        case rows::roll:
            (void)cl.add_loop_constraint(
                loop_constraint3dp{1, O_3dp, 0, O_3dp, constraint3dp::rolling_ball, k_a});
            break;
        case rows::wheel_roll:
            (void)cl.add_loop_constraint(loop_constraint3dp{
                1, O_3dp, 0, O_3dp, constraint3dp::rolling_wheel, k_a});
            break;
        case rows::wheel_slide: {
            size_t const c = cl.add_loop_constraint(loop_constraint3dp{
                1, O_3dp, 0, O_3dp, constraint3dp::wheel_on_plane, k_a});
            cl.set_loop_friction(c, 0.01);
            break;
        }
    }
    return cl;
}

// --- the contact-layer arms ------------------------------------------------------------

struct contact_arm {
    contact_kind3dp kind;
    value_t mu;
    state s;
};

ground_contact3dp::spec contact_spec(contact_arm const& c)
{
    ground_contact3dp::spec sp{
        .frame = 1, .point_b = O_3dp, .kind = c.kind, .mu = c.mu, .radius = k_a};
    if (c.kind == contact_kind3dp::point) {
        sp.point_b = vec3dp{0.0, 0.0, -k_a, 1.0}; // the ball's lowest point
        sp.radius = 0.0;
    }
    return sp;
}

auto const floor_plane = ground_contact3dp::ground_plane(
    vec3dp{0.0, 0.0, 0.0, 1.0}, vec3dp{1.0, 0.0, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 1.0});

// --- timing ----------------------------------------------------------------------------

struct arm {
    std::string name;
    std::function<double()> trial; // builds its scene, returns ns per step
    std::vector<double> ns;
};

double median(std::vector<double> v)
{
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

template <class F> double time_steps(F&& step)
{
    auto const t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < k_steps; ++i)
        step();
    return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0)
               .count() /
           k_steps;
}

int k_failures = 0;
void expect(bool ok, std::string const& what)
{
    if (!ok) {
        fmt::println("  FAILED: {}", what);
        ++k_failures;
    }
}

} // namespace

int main()
{
    fmt::println("ga_bench_contact_friction: {} steps of {} s per trial, {} trials, the "
                 "median",
                 k_steps, k_dt, k_trials);

    struct loop_case {
        std::string name;
        rows r;
    };
    std::vector<loop_case> const loops{
        {"free body (no rows)", rows::none},
        {"pin, at rest (baseline)", rows::pin},
        {"on_plane, sliding, no friction", rows::plane},
        {"on_plane, sliding, mu = 0.01", rows::plane_friction},
        {"rolling_ball, rolling", rows::roll},
        {"rolling_wheel, rolling", rows::wheel_roll},
        {"wheel_on_plane, sliding, mu = 0.01", rows::wheel_slide}};
    struct layer_case {
        std::string name;
        contact_arm c;
    };
    std::vector<layer_case> const layer{
        {"point, at rest (baseline)", {contact_kind3dp::point, k_no_mu, state::rest}},
        {"point, mu = 0.5, sticking", {contact_kind3dp::point, 0.5, state::rest}},
        {"ball, rolling", {contact_kind3dp::ball, k_no_mu, state::rolling}},
        {"ball, mu = 0.5, rolling", {contact_kind3dp::ball, 0.5, state::rolling}},
        {"ball, mu = 0.01, sliding", {contact_kind3dp::ball, 0.01, state::sliding}},
        {"wheel, rolling", {contact_kind3dp::wheel, k_no_mu, state::rolling}},
        {"wheel, mu = 0.5, rolling", {contact_kind3dp::wheel, 0.5, state::rolling}},
        {"wheel, mu = 0.01, sliding", {contact_kind3dp::wheel, 0.01, state::sliding}}};

    // every arm once, its state checked at the end of a trial
    fmt::println("\nthe states at the end of a trial:");
    for (auto const& lc : loops) {
        closed_loop_system3dp cl = loop_scene(lc.r);
        for (int i = 0; i < k_steps; ++i)
            cl.step(k_dt);
        vec3dp const vC = contact_velocity(cl);
        value_t const slip = std::hypot(vC.x, vC.y);
        bool const ok =
            (lc.r == rows::none) ? true
            : (lc.r == rows::pin || lc.r == rows::roll || lc.r == rows::wheel_roll)
                ? slip < 1e-9 && cl.residual_norm() < 1e-9
                : slip > 0.1 && cl.residual_norm() < 1e-9;
        expect(ok, lc.name);
        fmt::println("  {:<38} contact point {:.3e} m/s", lc.name, slip);
    }
    for (auto const& lc : layer) {
        closed_loop_system3dp cl =
            scene(lc.c.kind == contact_kind3dp::wheel ? body::wheel : body::ball, lc.c.s);
        ground_contact3dp gc(cl, floor_plane);
        gc.add(contact_spec(lc.c));
        gc.engage(0);
        for (int i = 0; i < k_steps; ++i)
            gc.step(k_dt);
        bool const sliding = lc.c.s == state::sliding;
        size_t const events = sliding ? 2u : 1u; // the engagement, and a slip
        expect(gc.active(0) && gc.sliding(0) == sliding && gc.events().size() == events,
               lc.name);
        vec3dp const vC = contact_velocity(cl);
        fmt::println("  {:<38} {}, contact point {:.3e} m/s, {} event(s)", lc.name,
                     gc.sliding(0) ? "sliding" : "sticking", std::hypot(vC.x, vC.y),
                     gc.events().size());
    }
    if (k_failures > 0) {
        fmt::println("\n{} arm(s) not in their state: nothing timed", k_failures);
        return EXIT_FAILURE;
    }

    double sink = 0;
    std::vector<arm> loop_arms, layer_arms;
    for (auto const& lc : loops)
        loop_arms.push_back({lc.name,
                             [&sink, r = lc.r] {
                                 closed_loop_system3dp cl = loop_scene(r);
                                 double const ns = time_steps([&] { cl.step(k_dt); });
                                 sink += cl.system().time();
                                 return ns;
                             },
                             {}});
    for (auto const& lc : layer)
        layer_arms.push_back(
            {lc.name,
             [&sink, c = lc.c] {
                 closed_loop_system3dp cl = scene(
                     c.kind == contact_kind3dp::wheel ? body::wheel : body::ball, c.s);
                 ground_contact3dp gc(cl, floor_plane);
                 gc.add(contact_spec(c));
                 gc.engage(0);
                 double const ns = time_steps([&] { gc.step(k_dt); });
                 sink += cl.system().time();
                 return ns;
             },
             {}});
    for (int t = 0; t < k_trials; ++t) {
        for (auto& x : loop_arms)
            x.ns.push_back(x.trial());
        for (auto& x : layer_arms)
            x.ns.push_back(x.trial());
    }
    auto table = [](std::string const& title, std::vector<arm> const& arms, size_t base) {
        double const ref = median(arms[base].ns);
        fmt::println("\n{}: microseconds per step", title);
        fmt::println("  {:<38} {:>9} {:>9} {:>8}", "arm", "median", "fastest", "ratio");
        for (auto const& x : arms)
            fmt::println("  {:<38} {:9.3f} {:9.3f} {:8.2f}", x.name, median(x.ns) * 1e-3,
                         *std::min_element(x.ns.begin(), x.ns.end()) * 1e-3,
                         median(x.ns) / ref);
    };
    table("the closed-loop layer (closed_loop_system3dp::step)", loop_arms, 1);
    table("the contact layer (ground_contact3dp::step)", layer_arms, 0);
    fmt::println("\nchecksum {:.6e}", sink);
    return 0;
}
