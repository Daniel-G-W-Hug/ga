// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <algorithm> // std::max
#include <array>
#include <cmath>
#include <exception>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include "ga/ga_pga.hpp"

/////////////////////////////////////////////////////////////////////////////////////////
// Several contacts with friction landing together, or one beside others that slide or
// rest already, in the plane and in space: closed forms, random contact sets given to the
// solve itself, and random boxes and hinged pairs of boxes dropped on a ground.
/////////////////////////////////////////////////////////////////////////////////////////

namespace landing_test {

using namespace hd::ga;
using namespace hd::ga::pga;

inline constexpr value_t grav = 9.81;

// uniform draws that are the same on every platform (the standard's distributions are
// not)
struct draws {
    std::mt19937 gen;
    explicit draws(unsigned seed) : gen(seed) {}
    value_t operator()(value_t a, value_t b)
    {
        return a + (b - a) * value_t(gen()) / 4294967296.0;
    }
    bool one_in(unsigned n) { return gen() % n == 0; }
};

inline bivec2dp flat_line()
{
    return ground_contact2dp::ground_line(O_2dp, vec2dp{1.0, 0.0, 1.0});
}
inline trivec3dp flat_plane()
{
    return ground_contact3dp::ground_plane(O_3dp, vec3dp{1.0, 0.0, 0.0, 1.0},
                                           vec3dp{0.0, 1.0, 0.0, 1.0});
}

// what a dropped scene did
struct drop_result {
    value_t gain{0.0}; // the most energy one step added
    size_t events{0};
    bool refused{false}; // Painleve's paradox: the step threw
    std::string error;   // any other exception
};

template <typename System, typename Contact>
drop_result run_drop(System& cl, Contact& gc, int steps)
{
    drop_result r;
    value_t E = cl.system().total_energy();
    try {
        for (int i = 0; i < steps; ++i) {
            gc.step(1e-3);
            value_t const now = cl.system().total_energy();
            r.gain = std::max(r.gain, now - E);
            E = now;
        }
    }
    catch (std::exception const& x) {
        r.error = x.what();
        r.refused = r.error.find("Painleve") != std::string::npos;
        if (r.refused) r.error.clear();
    }
    r.events = gc.events().size();
    return r;
}

// the shape, the friction and the start of a dropped box or pair
struct drop_spec {
    value_t hx, hy, hz, mu, e, stat, slope, vx, vz, om, an;
    bool pair, mixed;
    explicit drop_spec(draws& u) :
        hx(u(0.05, 0.3)), hy(u(0.05, 0.3)), hz(u(0.03, 0.2)), mu(u(0.02, 0.9)),
        e((u.gen() % 2) ? value_t(0.0) : u(0.0, 0.9)), pair(u.one_in(3))
    {
        stat = (u.gen() % 2) ? 1.0 : 1.25;
        slope = u(-0.2, 0.2);
        mixed = u.one_in(3);
        vx = u(-2.0, 2.0);
        vz = u(-2.0, 0.0);
        om = u(-6.0, 6.0);
        an = u(-3.0, 3.0);
    }
};

// a tumbling box, or two hinged with a spring and a little damping, all corners rubbing
inline drop_result drop2d(unsigned seed, int steps)
{
    draws u(seed);
    drop_spec const s(u);
    closed_loop_system2dp cl;
    cl.system().set_gravity(
        vec2dp{grav * std::sin(s.slope), -grav * std::cos(s.slope), 0.0});
    cl.add_frame(static_frame2dp("W"));
    value_t const H = std::hypot(s.hx, s.hz) + 0.01 + (s.pair ? 2.0 * s.hx + 0.1 : 0.0);
    value_t const c = std::cos(s.an), sn = std::sin(s.an);
    cl.add_body(
        static_frame2dp("b", vec2dp{0.0, H, 1.0}, s.an),
        make_plate_body(1.0, 2.0 * s.hx, 2.0 * s.hz),
        kin_state2dp{.vel = vec2dp{s.vx * c + s.vz * sn, -s.vx * sn + s.vz * c, 0.0},
                     .omega = s.om},
        0);
    if (s.pair) {
        // (in two statements: the order of the draws is the order of the scene)
        value_t const mass = u(0.3, 1.5);
        value_t const angle = u(-1.0, 1.0);
        cl.add_revolute_body(static_frame2dp("c", vec2dp{2.0 * s.hx + 0.02, 0.0, 1.0}),
                             make_plate_body(mass, 2.0 * s.hx, 2.0 * s.hz),
                             vec2dp{-s.hx - 0.01, 0.0, 1.0}, angle, 0.0, 1);
        cl.system().set_joint_spring_damper(2, 12.0, 0.1, 0.0);
    }
    ground_contact2dp gc(cl, flat_line());
    for (size_t f = 1; f <= (s.pair ? 2u : 1u); ++f)
        for (int q = 0; q < 4; ++q) {
            value_t const m = s.mixed ? u(0.02, 0.9) : s.mu;
            gc.add(
                {.frame = f,
                 .point_b = vec2dp{(q & 1) ? s.hx : -s.hx, (q & 2) ? s.hz : -s.hz, 1.0},
                 .restitution = s.e,
                 .mu = m,
                 .mu_static = m * s.stat});
        }
    return run_drop(cl, gc, steps);
}

inline drop_result drop3d(unsigned seed, int steps)
{
    draws u(seed);
    drop_spec const s(u);
    closed_loop_system3dp cl;
    cl.system().set_gravity(
        vec3dp{grav * std::sin(s.slope), 0.0, -grav * std::cos(s.slope), 0.0});
    cl.add_frame(static_frame3dp("W"));
    value_t const H = std::sqrt(s.hx * s.hx + s.hy * s.hy + s.hz * s.hz) + 0.01 +
                      (s.pair ? 2.0 * s.hx + 0.1 : 0.0);
    value_t const ay = u(-1.5, 1.5), az = u(-3.0, 3.0), vy = u(-1.0, 1.0);
    value_t const wy = u(-6.0, 6.0), wz = u(-6.0, 6.0);
    cl.add_body(static_frame3dp("b", vec3dp{0.0, 0.0, H, 1.0}, vec3dp{s.an, ay, az, 0.0}),
                make_cuboid_body(1.0, 2.0 * s.hx, 2.0 * s.hy, 2.0 * s.hz),
                kin_state3dp{.vel = vec3dp{s.vx, vy, s.vz, 0.0},
                             .omega = vec3dp{s.om, wy, wz, 0.0}},
                0);
    if (s.pair) {
        value_t const mass = u(0.3, 1.5);
        value_t const angle = u(-1.0, 1.0);
        cl.add_revolute_body(
            static_frame3dp("c", vec3dp{2.0 * s.hx + 0.02, 0.0, 0.0, 1.0}),
            make_cuboid_body(mass, 2.0 * s.hx, 2.0 * s.hy, 2.0 * s.hz),
            vec3dp{-s.hx - 0.01, 0.0, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 0.0}, angle, 0.0,
            1);
        cl.system().set_joint_spring_damper(2, 12.0, 0.1, 0.0);
    }
    ground_contact3dp gc(cl, flat_plane());
    for (size_t f = 1; f <= (s.pair ? 2u : 1u); ++f)
        for (int q = 0; q < 8; ++q) {
            value_t const m = s.mixed ? u(0.02, 0.9) : s.mu;
            gc.add({.frame = f,
                    .point_b = vec3dp{(q & 1) ? s.hx : -s.hx, (q & 2) ? s.hy : -s.hy,
                                      (q & 4) ? s.hz : -s.hz, 1.0},
                    .restitution = s.e,
                    .mu = m,
                    .mu_static = m * s.stat});
        }
    return run_drop(cl, gc, steps);
}

// what the landing rule did with random contact sets
struct contact_sets {
    int sets{0}, leave{0}, slide{0}, stick{0};
    double closes{0.0};  // the fastest closing of a contact afterwards
    double gain{0.0};    // the energy gained, relative
    double off{0.0};     // the rates against the ones the impulses give
    double outside{0.0}; // an impulse outside its friction cone, in threshold masses
    double largest{0.0}; // the largest impulse
};

// Bodies with a diagonal mass matrix, the second hinged to the first, landing on the
// corners of their lower faces with random velocities, restitutions and friction (three
// in five sticking with some_stick); some of the corners are on the ground already.
inline contact_sets random_contact_sets(int count, bool some_stick)
{
    namespace dt = hd::ga::detail;
    using vec = std::vector<double>;
    double const threshold = 1.0e-2;
    draws u(1);
    contact_sets all;
    for (int c = 0; c < count; ++c) {
        size_t const dim = u.one_in(2) ? 2 : 3, nb = u.one_in(2) ? 1 : 2;
        size_t const nd = (dim == 2) ? 3 : 6, n = nb * nd;
        vec Minv(n), masses;
        for (size_t b = 0; b < nb; ++b) {
            double const m = u(0.3, 2.0);
            masses.push_back(m);
            for (size_t k = 0; k < nd; ++k)
                Minv[b * nd + k] = 1.0 / (k < dim ? m : m * u(0.005, 0.03));
        }
        // the velocity of body b's point r along t, times s, added to a row
        using arr = std::array<double, 3>;
        auto add = [&](vec& g, size_t b, arr const& r, arr const& t, double s) {
            double* const x = g.data() + b * nd;
            if (dim == 2) {
                x[0] += s * t[0];
                x[1] += s * t[2];
                x[2] += s * (r[0] * t[2] - r[2] * t[0]);
                return;
            }
            for (size_t k = 0; k < 3; ++k) {
                size_t const i = (k + 1) % 3, j = (k + 2) % 3;
                x[k] += s * t[k];
                x[3 + k] += s * (r[i] * t[j] - r[j] * t[i]);
            }
        };
        std::vector<arr> axes{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
        if (dim == 2) axes.erase(axes.begin() + 1);
        double const hx = u(0.05, 0.4), hy = u(0.05, 0.4), hz = u(0.02, 0.3);
        std::vector<vec> rows;
        if (nb == 2)
            for (auto const& t : axes) {
                vec g(n, 0.0);
                add(g, 0, {hx + 0.02, 0.0, 0.01}, t, 1.0);
                add(g, 1, {-hx - 0.02, 0.0, 0.01}, t, -1.0);
                rows.push_back(g);
            }
        size_t const hinge = rows.size();
        double const mu = u(0.0, 1.2), e = u.one_in(2) ? 0.0 : u(0.0, 1.0);
        unsigned const kind = unsigned(u.gen() % 4);
        std::vector<dt::landing> lands;
        for (size_t b = 0; b < nb; ++b)
            for (int q = 0; q < (dim == 2 ? 2 : 4); ++q) {
                if (u.one_in(5)) continue;
                arr const r{(q & 1) ? hx : -hx, dim == 2 ? 0.0 : ((q & 2) ? hy : -hy),
                            -hz};
                dt::landing l;
                l.first = rows.size();
                l.count = dim;
                l.normal = l.first + dim - 1;
                l.e = (kind == 0) ? u(0.0, 1.0) : e;
                l.mu = (kind == 1) ? u(0.0, 1.2) : mu;
                l.mu_static = (kind == 2) ? 1.3 * l.mu : l.mu;
                if (some_stick && u.gen() % 5 < 3)
                    l.mu = l.mu_static = std::numeric_limits<double>::infinity();
                lands.push_back(l);
                for (auto const& t : axes) {
                    vec g(n, 0.0);
                    add(g, b, r, t, 1.0);
                    rows.push_back(g);
                }
            }
        if (lands.empty()) continue;
        ++all.sets;
        size_t const m = rows.size();
        vec M(n * n, 0.0), G;
        for (size_t k = 0; k < n; ++k)
            M[k * (n + 1)] = 1.0 / Minv[k];
        for (auto const& g : rows)
            G.insert(G.end(), g.begin(), g.end());
        vec v(n);
        for (double& x : v)
            x = u(-1.0, 1.0);
        for (size_t b = 0; b < nb; ++b)
            v[b * nd + dim - 1] = u(-1.0, -0.2);
        auto rates = [&](vec const& w) {
            vec r(m, 0.0);
            for (size_t i = 0; i < m; ++i)
                for (size_t k = 0; k < n; ++k)
                    r[i] += rows[i][k] * w[k];
            return r;
        };
        auto after = [&](vec w, vec const& P) {
            for (size_t i = 0; i < P.size(); ++i)
                for (size_t k = 0; k < n; ++k)
                    w[k] += Minv[k] * rows[i][k] * P[i];
            return w;
        };
        if (hinge > 0) { // the hinge closed before
            vec S(hinge * hinge, 0.0), b = rates(v);
            b.resize(hinge);
            for (size_t i = 0; i < hinge; ++i) {
                b[i] = -b[i];
                for (size_t j = 0; j < hinge; ++j)
                    for (size_t k = 0; k < n; ++k)
                        S[i * hinge + j] += rows[i][k] * Minv[k] * rows[j][k];
            }
            v = after(v, hd::ga::lu_solve(S, b, hinge));
        }
        auto energy = [&](vec const& w) {
            double T = 0.0;
            for (size_t k = 0; k < n; ++k)
                T += 0.5 * w[k] * w[k] / Minv[k];
            return T;
        };
        vec Gv = rates(v);
        dt::landing_result const r = dt::landing_rates(M, G, Gv, n, lands, threshold);
        vec const w = after(v, r.impulses), got = rates(w);
        for (size_t i = 0; i < m; ++i)
            all.off = std::max(all.off, std::abs(got[i] - r.rates[i]));
        all.gain = std::max(all.gain, energy(w) / energy(v) - 1.0);
        for (double const x : r.impulses) // (a NaN counts as infinite)
            all.largest = std::isfinite(x) ? std::max(all.largest, std::abs(x))
                                           : std::numeric_limits<double>::infinity();
        double const unit = threshold * *std::max_element(masses.begin(), masses.end());
        for (size_t i = 0; i < lands.size(); ++i) {
            dt::landing const& l = lands[i];
            all.closes = std::max(all.closes, -r.rates[l.normal]);
            double along = 0.0;
            for (size_t k = l.first; k < l.normal; ++k)
                along = std::hypot(along, r.impulses[k]);
            double const P = r.impulses[l.normal], cone = std::max(l.mu, l.mu_static);
            if (cone < std::numeric_limits<double>::infinity())
                all.outside = std::max(
                    all.outside, std::max(-P, along - cone * std::max(P, 0.0)) / unit);
            ++(r.leaves[i] ? all.leave : r.slips[i] ? all.slide : all.stick);
        }
    }
    return all;
}

} // namespace landing_test

TEST_SUITE("PGA2DP / PGA3DP: several contacts with friction landing together")
{
    using namespace landing_test;

    TEST_CASE("ground contact - a box landing flat while it slides")
    {
        fmt::println("ground contact - a box landing flat while it slides");
        // No gravity, so the impact is all there is. Landing on its whole face at u with
        // the slip v0, the box takes the impulse m u (1 + e) from the ground and mu times
        // that against its slip, spread over the corners so that it does not turn:
        //
        //     v = v0 - mu (1 + e) u,   or 0 where the friction reaches that far
        //
        // (where it stops and bounces, the corners' impulses differ and turn it, so that
        // case is left out). In space it slides along a direction of its own, and the
        // friction with it.
        value_t const u = 0.7, h = 0.05;
        struct landing_case {
            value_t v0, mu, e;
        };
        for (auto const& c : {landing_case{2.0, 0.3, 0.0}, landing_case{2.0, 0.3, 0.5},
                              landing_case{0.1, 0.3, 0.0}}) {
            CAPTURE(c.v0);
            CAPTURE(c.e);
            value_t const left = std::max(c.v0 - c.mu * (1.0 + c.e) * u, value_t(0.0));

            closed_loop_system2dp cl2;
            cl2.system().set_gravity(vec2dp{});
            cl2.add_frame(static_frame2dp("W"));
            cl2.add_body(static_frame2dp("b", vec2dp{0.0, h + 1e-3, 1.0}, 0.0),
                         make_plate_body(1.3, 0.4, 2.0 * h),
                         kin_state2dp{.vel = vec2dp{c.v0, -u, 0.0}}, 0);
            ground_contact2dp gc2(cl2, flat_line());
            for (value_t const x : {value_t(-0.2), value_t(0.2)})
                gc2.add({.frame = 1,
                         .point_b = vec2dp{x, -h, 1.0},
                         .restitution = c.e,
                         .mu = c.mu});
            for (int i = 0; i < 3; ++i)
                gc2.step(1e-3);
            for (value_t const x : {value_t(-0.2), value_t(0.2)}) {
                vec2dp const P = unitize(
                    move2dp(vec2dp{x, 0.0, 1.0}, cl2.system().get_pos_trafo(1, 0)));
                vec2dp const v = cl2.system().point_velocity(P, 1);
                CHECK(std::abs(v.x - left) < 1e-12);
                CHECK(std::abs(v.y - c.e * u) < 1e-12);
            }

            closed_loop_system3dp cl3;
            cl3.system().set_gravity(vec3dp{});
            cl3.add_frame(static_frame3dp("W"));
            cl3.add_body(static_frame3dp("b", vec3dp{0.0, 0.0, h + 1e-3, 1.0}),
                         make_cuboid_body(1.3, 0.4, 0.3, 2.0 * h),
                         kin_state3dp{.vel = vec3dp{0.6 * c.v0, 0.8 * c.v0, -u, 0.0}}, 0);
            ground_contact3dp gc3(cl3, flat_plane());
            for (int q = 0; q < 4; ++q)
                gc3.add({.frame = 1,
                         .point_b = vec3dp{(q & 1) ? 0.2 : -0.2, (q & 2) ? 0.15 : -0.15,
                                           -h, 1.0},
                         .restitution = c.e,
                         .mu = c.mu});
            for (int i = 0; i < 3; ++i)
                gc3.step(1e-3);
            for (value_t const x : {value_t(-0.2), value_t(0.2)}) {
                vec3dp const P = unitize(
                    move3dp(vec3dp{x, 0.1, 0.0, 1.0}, cl3.system().get_pos_trafo(1, 0)));
                vec3dp const v = cl3.system().point_velocity(P, 1);
                CHECK(std::abs(v.x - 0.6 * left) < 1e-12);
                CHECK(std::abs(v.y - 0.8 * left) < 1e-12);
                CHECK(std::abs(v.z - c.e * u) < 1e-12);
            }
        }
        fmt::println("");
    }

    TEST_CASE("ground contact - one more corner lands beside three that slide")
    {
        // Two boxes hinged together slide on three of their corners; the fourth, on the
        // ground as well, lands in the first step. It has nothing to stop, and the pair
        // slides on with the friction of its weight, v = v0 - mu g t. (The late corner is
        // one of the two in the middle: without an outer one the pair would tip.)
        fmt::println("ground contact - one more corner lands beside three that slide");
        value_t const mu = 0.33, v0 = 0.5, T = 0.1;
        for (size_t const late : {1, 2}) {
            CAPTURE(late);
            closed_loop_system2dp cl;
            cl.system().set_gravity(vec2dp{0.0, -grav, 0.0});
            cl.add_frame(static_frame2dp("W"));
            cl.add_body(static_frame2dp("b", vec2dp{-0.2, 0.05, 1.0}),
                        make_plate_body(1.0, 0.36, 0.1),
                        kin_state2dp{.vel = vec2dp{v0, 0.0, 0.0}}, 0);
            cl.add_revolute_body(static_frame2dp("c", vec2dp{0.4, 0.0, 1.0}),
                                 make_plate_body(0.4, 0.36, 0.1), vec2dp{-0.2, 0.03, 1.0},
                                 0.0, 0.0, 1);
            ground_contact2dp gc(cl, flat_line());
            for (size_t const f : {1, 2})
                for (value_t const x : {value_t(-0.18), value_t(0.18)})
                    gc.add({.frame = f, .point_b = vec2dp{x, -0.05, 1.0}, .mu = mu});
            std::vector<size_t> down;
            for (size_t c = 0; c < 4; ++c)
                if (c != late) down.push_back(c);
            gc.engage(down);
            for (int i = 0; i < 100; ++i)
                gc.step(1e-3);
            for (size_t const f : {1, 2}) {
                vec2dp const P = unitize(move2dp(O_2dp, cl.system().get_pos_trafo(f, 0)));
                vec2dp const v = cl.system().point_velocity(P, f);
                CHECK(std::abs(v.x - (v0 - mu * grav * T)) < 1e-10);
                CHECK(std::abs(v.y) < 1e-10);
            }
        }
        fmt::println("");
    }

    TEST_CASE("ground contact - slips that end within the simultaneity window")
    {
        // Two blocks on the ground, one 1e-7 faster than the other: they stop a tenth of
        // the window (1e-6 s) apart, together; with a negative window one by one.
        fmt::println("ground contact - slips that end within the simultaneity window");
        value_t const mu = 0.4, v0 = 0.6, T = v0 / (mu * grav);
        for (bool const window : {true, false}) {
            CAPTURE(window);
            auto check = [&](auto& gc, auto stick) {
                if (!window) gc.set_simultaneity(-1.0);
                std::vector<size_t> all(gc.count());
                for (size_t i = 0; i < all.size(); ++i)
                    all[i] = i;
                gc.engage(all);
                for (int i = 0; i < 200; ++i)
                    gc.step(1e-3);
                std::vector<value_t> t;
                for (auto const& ev : gc.events())
                    if (ev.kind == stick) t.push_back(ev.t);
                REQUIRE(t.size() == gc.count());
                CHECK(std::abs(t.front() - T) < 1e-9);
                CHECK((t.back() == t.front()) == window);
                CHECK(std::abs(t.back() - T) < 2e-8);
            };
            closed_loop_system2dp cl2;
            cl2.system().set_gravity(vec2dp{0.0, -grav, 0.0});
            cl2.add_frame(static_frame2dp("W"));
            closed_loop_system3dp cl3;
            cl3.system().set_gravity(vec3dp{0.0, 0.0, -grav, 0.0});
            cl3.add_frame(static_frame3dp("W"));
            for (size_t b = 0; b < 2; ++b) {
                value_t const v = v0 * (1.0 + 1e-7 * value_t(b));
                std::string const name = b ? "b" : "a";
                cl2.add_body(static_frame2dp(name, vec2dp{value_t(b), 0.05, 1.0}),
                             make_plate_body(1.0, 0.4, 0.1),
                             kin_state2dp{.vel = vec2dp{v, 0.0, 0.0}}, 0);
                cl3.add_body(static_frame3dp(name, vec3dp{value_t(b), 0.0, 0.05, 1.0}),
                             make_cuboid_body(1.0, 0.4, 0.3, 0.1),
                             kin_state3dp{.vel = vec3dp{0.6 * v, 0.8 * v, 0.0, 0.0}}, 0);
            }
            ground_contact2dp gc2(cl2, flat_line());
            ground_contact3dp gc3(cl3, flat_plane());
            for (size_t f = 1; f <= 2; ++f)
                for (int q = 0; q < 4; ++q) {
                    if (q < 2)
                        gc2.add({.frame = f,
                                 .point_b = vec2dp{q ? 0.2 : -0.2, -0.05, 1.0},
                                 .mu = mu});
                    gc3.add({.frame = f,
                             .point_b = vec3dp{(q & 1) ? 0.2 : -0.2,
                                               (q & 2) ? 0.15 : -0.15, -0.05, 1.0},
                             .mu = mu});
                }
            check(gc2, contact_event2dp::stick);
            check(gc3, contact_event3dp::stick);
        }
        fmt::println("");
    }

    TEST_CASE("closed_loop_system - an impulse given instead of solved for")
    {
        // What impact() returns, applied to a copy that has not had it, leaves the same
        // velocities; half of it leaves the constraints half their rates.
        fmt::println("closed_loop_system - an impulse given instead of solved for");
        auto check = [](auto& cl, auto const& bodies) {
            auto twin = cl;
            std::vector<value_t> const before = cl.constraint_rates();
            std::vector<value_t> half = cl.impact(0.5);
            twin.apply_impulse(half);
            for (size_t const f : bodies)
                CHECK(is_close(cl.system().twist_world(f), twin.system().twist_world(f),
                               1e-12));
            std::vector<value_t> const after = twin.constraint_rates();
            REQUIRE(after.size() == before.size());
            for (size_t i = 0; i < after.size(); ++i) {
                CHECK(std::abs(before[i]) > 1e-3);
                CHECK(std::abs(after[i] + 0.5 * before[i]) < 1e-12);
            }
        };
        closed_loop_system2dp cl2;
        cl2.add_frame(static_frame2dp("W"));
        cl2.add_body(static_frame2dp("b", vec2dp{0.1, 0.4, 1.0}, 0.3),
                     make_plate_body(1.3, 0.4, 0.1),
                     kin_state2dp{.vel = vec2dp{0.7, -0.4, 0.0}, .omega = 1.1}, 0);
        cl2.add_revolute_body(static_frame2dp("c", vec2dp{0.4, 0.0, 1.0}),
                              make_plate_body(0.4, 0.3, 0.1), vec2dp{-0.2, 0.0, 1.0}, 0.5,
                              -2.0, 1);
        vec2dp const p2{0.1, -0.05, 1.0};
        cl2.add_loop_constraint({2, p2, 0,
                                 unitize(move2dp(p2, cl2.system().get_pos_trafo(2, 0))),
                                 constraint2dp::coincidence});
        check(cl2, std::vector<size_t>{1, 2});

        closed_loop_system3dp cl3;
        cl3.add_frame(static_frame3dp("W"));
        cl3.add_body(
            static_frame3dp("b", vec3dp{0.1, 0.2, 0.4, 1.0}, vec3dp{0.3, -0.2, 0.5, 0.0}),
            make_cuboid_body(1.3, 0.4, 0.3, 0.1),
            kin_state3dp{.vel = vec3dp{0.7, 0.2, -0.4, 0.0},
                         .omega = vec3dp{1.1, -0.3, 0.8, 0.0}},
            0);
        cl3.add_revolute_body(static_frame3dp("c", vec3dp{0.4, 0.0, 0.0, 1.0}),
                              make_cuboid_body(0.4, 0.3, 0.2, 0.1),
                              vec3dp{-0.2, 0.0, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 0.0},
                              0.5, -2.0, 1);
        vec3dp const p3{0.1, 0.05, -0.05, 1.0};
        cl3.add_loop_constraint({2, p3, 0,
                                 unitize(move3dp(p3, cl3.system().get_pos_trafo(2, 0))),
                                 constraint3dp::coincidence});
        check(cl3, std::vector<size_t>{1, 2});
        fmt::println("");
    }

    TEST_CASE("detail::landing_rates - random contact sets")
    {
        // Whatever the answer: no contact closes afterwards; every impulse pushes, within
        // its friction cone; the impulses give the velocities; no energy is gained. The
        // correction that takes the openings below the threshold out may pull: by the
        // threshold times a mass or so, the unit of the third number.
        fmt::println("detail::landing_rates - random contact sets");
        contact_sets const s = random_contact_sets(4000, false);
        CHECK(s.sets > 3800);
        CHECK(s.closes < 1e-10);
        CHECK(s.off < 1e-9);
        CHECK(s.gain < 1e-10);
        CHECK(s.outside < 3.0);
        CHECK(s.leave > 1000);
        CHECK(s.slide > 1000);
        CHECK(s.stick > 200);
        fmt::println("  {} contact sets: {} contacts leave, {} slide on, {} stay; energy "
                     "gained at most {:.1e}, the rates off by {:.1e}, an impulse outside "
                     "its cone by {:.1e} threshold masses",
                     s.sets, s.leave, s.slide, s.stick, s.gain, s.off, s.outside);
        fmt::println("");
    }

    TEST_CASE("detail::landing_rates - contact sets of which some stick")
    {
        // Two corners of a body that stick hold a third one along the ground already.
        // What is left of its inverse inertia is a rounding, which must not be divided
        // by: that gave impulses without bound. The masses are 2 kg at most and the
        // velocities some m/s, so an impulse of 100 N s has no place here.
        fmt::println("detail::landing_rates - contact sets of which some stick");
        contact_sets const s = random_contact_sets(8000, true);
        CHECK(s.sets > 7600);
        CHECK(s.closes < 1e-10);
        CHECK(s.off < 1e-9);
        CHECK(s.gain < 1e-9);
        CHECK(s.largest < 100.0);
        CHECK(s.leave > 1000);
        CHECK(s.slide > 1000);
        CHECK(s.stick > 200);
        fmt::println(
            "  {} contact sets: {} contacts leave, {} slide on, {} stay; energy "
            "gained at most {:.1e}, the rates off by {:.1e}, the largest impulse "
            "{:.1f} N s",
            s.sets, s.leave, s.slide, s.stick, s.gain, s.off, s.largest);
        fmt::println("");
    }

    TEST_CASE("detail::take_out_held - a contact that can move along one line only")
    {
        // A point of a door slides across its threshold: of the two directions along the
        // ground the hinge leaves one, u, and across it the inverse inertia is a rounding
        // r, zero included. The friction acts along u, as in the plane.
        fmt::println(
            "detail::take_out_held - a contact that can move along one line only");
        namespace dt = hd::ga::detail;
        double const free = 2.0, d = 0.5, v = 0.3, N = 1.0;
        for (double const turn : {0.0, 0.4, 1.5, 2.2})
            for (double const r : {0.0, 1e-17, -1e-17, 1e-12})
                for (double const mu : {0.2, 2.0}) { // slides on, or comes to rest
                    CAPTURE(turn);
                    CAPTURE(r);
                    double const x = std::cos(turn), y = std::sin(turn);
                    dt::slip_response<double> q{2,
                                                {v * x - 1e-9 * y, v * y + 1e-9 * x},
                                                {N},
                                                {d * x * x + r * y * y, (d - r) * x * y,
                                                 (d - r) * x * y, d * y * y + r * x * x},
                                                {0.0, 0.0},
                                                {free}};
                    std::vector<dt::slip_end<double>> c(1);
                    c[0].mu = c[0].mu_rest = mu;
                    dt::take_out_held(q, c);
                    REQUIRE(dt::slip_ends(q, c, 1.0));
                    double const p = std::min(mu * N, v / d);
                    CHECK(std::abs(c[0].p[0] - p * x) < 1e-12);
                    CHECK(std::abs(c[0].p[1] - p * y) < 1e-12);
                    CHECK(c[0].slides == (mu * N < v / d));
                }
        // the plane's one direction, held: nothing is left to rub
        dt::slip_response<double> q{1, {1e-9}, {N}, {1e-17}, {0.0}, {free}};
        std::vector<dt::slip_end<double>> c(1);
        c[0].mu = c[0].mu_rest = 0.4;
        dt::take_out_held(q, c);
        REQUIRE(dt::slip_ends(q, c, 1.0));
        CHECK(c[0].p[0] == 0.0);
        CHECK_FALSE(c[0].slides);
        // two directions that are free stay as they are
        dt::slip_response<double> const w{
            2, {0.1, -0.2}, {N}, {0.5, 0.1, 0.1, 0.4}, {0.0, 0.0}, {free}};
        dt::slip_response<double> same = w;
        std::vector<dt::slip_end<double>> f(1);
        dt::take_out_held(same, f);
        CHECK(same.D == w.D);
        CHECK(same.a0 == w.a0);
        fmt::println("");
    }

    TEST_CASE("ground contact - boxes and hinged pairs dropped at random")
    {
        // Tumbling onto a slope with random friction and restitution, for 1.5 s in the
        // plane and 0.8 s in space. No step adds energy, none loops over its events, and
        // the friction is refused (Painleve's paradox) in few scenes: those where a
        // contact would have to let go within a step. The seeds listed one by one failed
        // while the layer was built: events without end, or a gain of energy.
        fmt::println("ground contact - boxes and hinged pairs dropped at random");
        std::vector<unsigned> in_plane{100993, 100203, 100565}, in_space;
        std::vector<unsigned> const long_ones{100041, 100107, 100199, 100214,
                                              100270, 200007, 200221, 200235};
        for (unsigned s = 0; s < 60; ++s)
            in_plane.push_back(100000 + s);
        for (unsigned s = 0; s < 24; ++s)
            in_space.push_back(100000 + s);
        int refused = 0;
        size_t events = 0;
        auto check = [&](drop_result const& r) {
            CHECK(r.gain < 1e-7);
            CHECK(r.error == "");
            refused += r.refused ? 1 : 0;
            events += r.events;
        };
        for (unsigned const s : in_plane) {
            CAPTURE(s);
            check(drop2d(s, 1500));
        }
        CHECK(refused <= 1);
        for (unsigned const s : in_space) {
            CAPTURE(s);
            check(drop3d(s, 800));
        }
        for (unsigned const s : long_ones) {
            CAPTURE(s);
            check(drop3d(s, 1500));
        }
        CHECK(refused <= 3);
        fmt::println("  {} scenes, {} events, {} refused",
                     in_plane.size() + in_space.size() + long_ones.size(), events,
                     refused);
        fmt::println("");
    }
}
