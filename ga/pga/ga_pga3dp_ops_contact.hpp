#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// Unilateral ground contact for PGA3DP -- a SEPARATE, ADDITIVE layer on top of
// closed_loop_system3dp, for the feet of a walking or hopping mechanism (the one
// surface such a model touches). A contact is an INEQUALITY, in two halves
// (Featherstone, Rigid Body Dynamics Algorithms, ch. 11): the point may not go below
// the ground, h(P) >= 0, and the ground can only push, the normal reaction >= 0. Both
// are handled by EVENTS on the equality machinery of the closed-loop layer:
//
//   - touchdown: a contact point crossing the ground line downward is located by
//     bisection on the last step (the system itself is reset to the pre-event state
//     for each trial, so a law registered on it reads the state being stepped), the
//     loop constraint is anchored at the crossing point
//     projected onto the ground and switched on WITH THE IMPACT MAP
//     (activate_loop_with_impact): the closing velocity is absorbed, plastically. A
//     contact with a restitution e rebounds: the ground gives back e^2 of the work its
//     normal impulse took (Stronge's energetic restitution; for a ball or a disc the
//     normal velocity times e). Contacts that feel each other's impulses rebound with
//     e times the normal impulse each took (Poisson's), scaled down where that would add
//     energy; so an impact never adds energy. A rebound faster than
//     bounce_threshold() leaves the ground at once, a slower one stays (a ball's bounces
//     would otherwise never end: infinitely many of them in a finite time). Along the
//     ground the contact sticks; with a friction coefficient mu it slides, stops or
//     turns back during the impact, and a contact left sliding slides on.
//
//     The ground only pushes in an impact too, at the contacts that land and at those
//     that are down already: a landing may set the latter sliding, stop them or lift
//     them off. So a block rocks from corner to corner, the one that lands lifting the
//     one behind. A sticking contact that would have to be pulled down where it lands
//     is stopped along the ground alone, and leaves. set_hold_in_impacts() holds what is
//     down instead, as if the ground could pull for that instant;
//
//   - lift-off: an active contact whose normal reaction turns to a pull is released where
//     it is (Selig's criterion, lambda_y -> 0), once the pull exceeds
//     release_threshold(): the mass of the object the contact belongs to (the box; the
//     whole robot, not its foot) times release_acceleration(), 1e-6 m/s^2, which only
//     keeps round-off from asking, for a light object as for a heavy one -- provided it
//     would SEPARATE: the system, with the constraint removed, is stepped
//     briefly and restored, and the contact is released only if its point then moves away
//     from the ground, faster than 2e-8 m/s after 1e-4 s: at 2e-4 m/s^2 (a contact that
//     pulls but would sink straight back is a RESTING contact and stays; without this
//     test a landed foot at zero load was released and re-landed every millisecond); it
//     left with a velocity and may land again at once (a hop, with its impact and
//     events). A contact released by hand (release()) that only sags lands again just the
//     same: it is a resting contact, and the separation test keeps it there until
//     something really lifts it. Several contacts may hold a body down together, each
//     kept by the others (a box's rear corners, pushed past tipping): where one pulls and
//     none would separate alone, those that pull are let go one after another until none
//     does, and released together if all of them rise then (lifting_together()).
//
// Two contact KINDS: a `point` contact is a coincidence loop (a ball joint, 3 rows: the
// foot may rotate about it), a `flat` contact is a frame loop (a weld to a fixed
// ground frame posed under the foot in its orientation, 6 rows: a flat foot whose
// ankle carries a moment). The flat kind reports its centre of pressure -- the moment
// about the two in-plane axes over the normal force, a 2-vector in the ground plane --
// and flags TIPPING when that leaves the foot rectangle (|cop_x| > half_length or
// |cop_y| > half_width); the transition to an edge contact is left to the caller.
// Two more, `ball` and `wheel`, are round bodies touching the ground at their lowest
// point: a rolling loop at their centre.
//
// FRICTION: with a coefficient spec.mu a contact sticks while the ground's force lies
// inside the friction cone, abs(F_t) <= mu_static F_n, and slides outside it, its point
// held on the ground alone and the ground pulling with mu F_n against the slip. Both
// changes are events (slip, stick), located by bisection as a touchdown is. A flat
// contact knows no friction: it sticks.
//
// SEVERAL contacts on one rigid body leave the division of the ground's force among them
// open (a box on its corners); its motion is determined. A contact at rest slips only if
// no division keeps every contact inside its cone; force() and normal_force() report one
// division, the smallest in the least-squares sense. Which contacts start to slide, and
// which way, is one question for all of them, as is what an impact does to those it
// reaches (detail::slip_ends(), detail::landing_rates()): each only pushes, within its
// friction cone. One that pulls, until it is released, has no friction. Slips that end
// within the simultaneity window end together.
//
// The ground is a PLANE (trivec3dp), so a slope is as natural as a floor: the signed
// height of a point is the incidence wdg(P, Pi) (a point on the plane has zero, above
// = the side the plane's normal points to, P0 -> P1 -> P2 right-handed), the landing
// point is project_onto(P, Pi), and the upward normal is the height's gradient. EVERY
// point of a mechanism that can reach the ground is registered as a contact -- feet,
// knees, the corners of a torso: a falling mechanism then lands on whatever touches
// first and lies on the ground, instead of sinking through it.

#include "../detail/ga_friction_solve.hpp" // hd::ga::detail::cones_admit, slip_ends
#include "../detail/ga_impact.hpp"         // hd::ga::detail::landing_rates
#include "../detail/ga_solver.hpp"         // hd::ga::matrix_rank
#include "../ga_usr_consts.hpp"            // O_3dp
#include "../ga_usr_types.hpp"             // value_t type aliases
#include "../ga_value_t.hpp"               // value_t
#include "ga_pga3dp_ops_constraints.hpp"   // closed_loop_system3dp

#include <algorithm> // std::clamp, std::min, std::max, std::find_if
#include <array>     // std::array
#include <cmath>     // std::abs, std::sqrt
#include <cstddef>   // size_t
#include <limits>    // std::numeric_limits
#include <stdexcept> // std::invalid_argument
#include <string>
#include <utility> // std::pair, std::move
#include <vector>

/////////////////////////////////////////////////////////////////////////////////////////
// provides unilateral ground-contact operations:
//
// - contact_kind3dp                     -> point (a pin) / flat (a weld: the flat foot)
//                                          / ball / wheel (a rolling loop)
// - ground_contact3dp                   -> the event layer: step(), heights, reactions,
//                                          the centre of pressure, the unilateral switch;
//                                          its nested spec (which frame point touches,
//                                          of which kind) and event (a touchdown /
//                                          lift-off record) -- nested so the binding
//                                          generator leaves them with the class
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::pga {

enum class contact_kind3dp { point, flat, ball, wheel };

// what a contact event records: a touchdown, a lift-off, and for a point contact with
// friction the start of sliding (slip) and its end (stick)
enum class contact_event3dp { touchdown, lift_off, slip, stick };

class ground_contact3dp {

  public:

    struct spec {
        size_t frame{0};                    // the frame carrying the contact point
        vec3dp point_b{0.0, 0.0, 0.0, 1.0}; // the point in that frame's coordinates
        contact_kind3dp kind{contact_kind3dp::point};
        value_t half_length{0.0}; // flat: the foot's half extents along its own x
        value_t half_width{0.0};  // and y (the centre of pressure may not leave the
                                  // rectangle -- tipping otherwise)
        bool unilateral{true};    // false: a BILATERAL pin that may pull (a clamped
                                  // foot, or a held-torso statics whose pins pull by
                                  // construction) -- it lands and can be released by
                                  // hand, but the lift-off rule leaves it alone
        value_t restitution{0.0}; // 0 <= e <= 1, 0 plastic, 1 elastic: at touchdown the
                                  // ground returns e^2 of the work of the normal
                                  // impulse (Stronge) -- e times the normal velocity
                                  // for a ball or a disc --, to a contact that feels
                                  // another one's impulse e times its normal impulse
                                  // (Poisson)
        // Coulomb friction of a point contact, a ball or a wheel: mu kinetic, mu_static
        // the limit of sticking (negative: mu). Infinite, the default: the contact
        // sticks (a ball and a wheel roll) whatever pulls along the ground. It acts
        // during a touchdown's impact too
        value_t mu{std::numeric_limits<value_t>::infinity()};
        value_t mu_static{-1.0};
        // a ball or a wheel: its radius about point_b, its centre (a wheel turns about
        // its frame's z axis); it touches the ground at its lowest point and rolls
        value_t radius{0.0};
    };

    struct event {
        value_t t{};                  // simulation time of the event
        size_t contact{};             // which contact
        bool touchdown{};             // true: touchdown (with impact), false: lift-off
        vec3dp point{};               // the world point it happened at
        std::vector<value_t> impulse; // touchdown: the impact map's Lambda (all rows)
        // the four kinds; `touchdown` above is true for the first only, so a reader that
        // takes every other event for a lift-off misreads slip and stick
        contact_event3dp kind{contact_event3dp::touchdown};
    };

    // the ground line and the tree frame the contacts are anchored to (the world root)
    ground_contact3dp(closed_loop_system3dp& cl, trivec3dp const& ground,
                      size_t ground_frame = 0) :
        cl_{&cl}, Pi_{unitize(ground)}, ground_frame_{ground_frame}
    {
        // the upward normal is the gradient of the height, which is linear in P
        n_ = vec3dp{height_of(vec3dp{1.0, 0.0, 0.0, 0.0}),
                    height_of(vec3dp{0.0, 1.0, 0.0, 0.0}),
                    height_of(vec3dp{0.0, 0.0, 1.0, 0.0}), 0.0};
        value_t const nn = std::sqrt(n_.x * n_.x + n_.y * n_.y + n_.z * n_.z);
        n_ = vec3dp{n_.x / nn, n_.y / nn, n_.z / nn, 0.0};
    }

    // A COPY OF THE LAYER, ATTACHED TO A COPY OF ITS SYSTEM -- a forecast run on a copied
    // state. The layer acts through a pointer to its system, so a plain copy would keep
    // stepping the ORIGINAL; that is why the plain copy is not public. `cl` must be a
    // copy of the system this layer was built on: the contacts' loop constraints and
    // ground frames live there, by index (a system with a different loop count is
    // refused). Functions registered on the system are copied as they are, so one that
    // captured the original system by reference still reads the original.
    ground_contact3dp(ground_contact3dp const& other, closed_loop_system3dp& cl) :
        ground_contact3dp(other)
    {
        if (cl.loop_count() != other.cl_->loop_count())
            throw std::invalid_argument(
                "ground_contact3dp: the system is not a copy of the layer's system");
        cl_ = &cl;
    }
    ground_contact3dp& operator=(ground_contact3dp const&) = delete;

    // the ground plane through three points; ABOVE the ground is the side the normal
    // of P0 -> P1 -> P2 (right-handed) points to (a floor z = z0: (0,0,z0), (1,0,z0),
    // (0,1,z0))
    static trivec3dp ground_plane(vec3dp const& P0, vec3dp const& P1, vec3dp const& P2)
    {
        return unitize(wdg(wdg(P0, P1), P2));
    }

    // signed height of a world point above the ground: the incidence of the point
    // with the plane (zero on it, positive above)
    value_t height(vec3dp const& P_world) const { return height_of(unitize(P_world)); }

    vec3dp const& normal() const { return n_; } // the upward unit normal
    trivec3dp const& ground() const { return Pi_; }

    // register a contact (its loop constraints are added to the system, inactive);
    // returns the contact index
    size_t add(spec const& sp)
    {
        if (!(sp.restitution >= 0.0 && sp.restitution <= 1.0))
            throw std::invalid_argument(
                "ground_contact3dp::add: the restitution must lie "
                "in [0, 1], 0 plastic, 1 elastic");
        if (!(sp.mu >= 0.0))
            throw std::invalid_argument(
                "ground_contact3dp::add: the friction coefficient must not be negative");
        bool const friction = sp.mu < std::numeric_limits<value_t>::infinity();
        bool const round =
            sp.kind == contact_kind3dp::ball || sp.kind == contact_kind3dp::wheel;
        if (friction && sp.kind == contact_kind3dp::flat)
            throw std::invalid_argument(
                "ground_contact3dp::add: friction is not modeled for a flat contact");
        if (round && !(sp.radius > 0.0))
            throw std::invalid_argument(
                "ground_contact3dp::add: a ball or a wheel needs a positive radius");
        if (friction && sp.mu_static >= 0.0 && sp.mu_static < sp.mu)
            throw std::invalid_argument("ground_contact3dp::add: the static friction "
                                        "coefficient must not be below the kinetic one");
        contact c;
        c.spec = sp;
        if (friction && !(c.spec.mu_static >= 0.0)) c.spec.mu_static = sp.mu;
        vec3dp const P = point_world(sp.frame, sp.point_b);
        c.pin = cl_->add_loop_constraint(loop_constraint3dp{
            sp.frame, sp.point_b, ground_frame_, P, constraint3dp::coincidence});
        cl_->set_loop_active(c.pin, false);
        if (sp.kind == contact_kind3dp::flat) {
            std::string const name = "ground_contact_" + std::to_string(contacts_.size());
            cl_->add_frame(static_frame3dp(name, P), ground_frame_);
            c.ground = cl_->index_of(name);
            c.weld = cl_->add_loop_constraint(loop_constraint3dp{
                sp.frame, sp.point_b, c.ground, O_3dp, constraint3dp::frame});
            cl_->set_loop_active(c.weld, false);
        }
        if (round) {
            // its sticking state: it rolls (its pin, above, is never engaged)
            c.roll = cl_->add_loop_constraint(loop_constraint3dp{
                sp.frame, sp.point_b, plane_frame(), O_3dp,
                sp.kind == contact_kind3dp::ball ? constraint3dp::rolling_ball
                                                 : constraint3dp::rolling_wheel,
                sp.radius});
            cl_->set_loop_active(c.roll, false);
        }
        if (friction) {
            // its sliding state: the point (a ball's or a wheel's lowest point) on the
            // ground plane, friction against the slip
            c.slide = cl_->add_loop_constraint(loop_constraint3dp{
                sp.frame, sp.point_b, plane_frame(), O_3dp,
                sp.kind == contact_kind3dp::wheel ? constraint3dp::wheel_on_plane
                                                  : constraint3dp::on_plane,
                round ? sp.radius : value_t(0.0)});
            cl_->set_loop_active(c.slide, false);
            cl_->set_loop_one_sided(c.slide, sp.unilateral);
            has_friction_ = true;
        }
        contacts_.push_back(c);
        return contacts_.size() - 1;
    }

    // Advance the system by dt with the contact events resolved in order: each
    // touchdown is located by bisection on the sub-interval it happens in, applied,
    // and the remainder of dt is integrated on -- so a landing is exact in time rather
    // than late by up to one step. Contacts reaching the ground within simultaneity() of
    // the first are engaged TOGETHER, in one impact map (see touchdown). Lift-offs are
    // checked at the end of the step.
    void step(value_t dt, value_t tol = value_t(1e-10))
    {
        value_t remaining = dt;
        // EVERY event of the step is resolved, however many there are. Until 2026-10-27
        // the loop stopped after 16 and left the rest of dt unintegrated, silently --
        // twenty discs landing in one step left the clock at half of it. The cap below
        // guards only against an event that re-fires without the clock moving, and
        // reaching it THROWS: a step the layer did not finish is not a step.
        size_t constexpr max_events = 4096;
        size_t guard = 0;
        // the multipliers of the last interval's end, when its friction test solved at
        // that state and configuration: the lift-off rule below reads them instead of
        // solving again. Not kept for the next step: the caller may change a force
        // between two steps without moving the state, so each step's start solves anew
        std::vector<value_t> lam_end;
        bool end_current = false;
        while (remaining > 0.0) {
            if (++guard > max_events)
                throw std::runtime_error(
                    "ground_contact3dp::step: more than 4096 contact events in "
                    "one step -- an event that re-fires without "
                    "the clock moving");
            // friction: which contacts at rest stick and which start to slide now; each
            // sliding one's direction at the interval's start
            bool const friction = has_friction_;
            std::vector<slip_start> starts;
            bool held = false;
            if (friction) {
                bool const synced = settle_all(remaining);
                starts = hold_slips(remaining, synced, held);
            }
            closed_loop_system3dp const before = *cl_;
            std::vector<value_t> h0(contacts_.size());
            for (size_t c = 0; c < contacts_.size(); ++c)
                h0[c] = contact_height(c);
            cl_->step(remaining);
            // which of them are through the ground at the end of the interval, read
            // before the search moves the system
            std::vector<char> below(contacts_.size());
            for (size_t c = 0; c < contacts_.size(); ++c)
                below[c] = sunk(c);
            // and the friction changes at the end
            friction_change change;
            if (friction) change = friction_changes(starts, lam_end);
            // the first contact that crossed the ground downward in this interval
            size_t hit = contacts_.size();
            value_t tau = remaining;
            bool searched = false;
            std::vector<value_t> t_cross(contacts_.size(), value_t(-1.0));
            for (size_t c = 0; c < contacts_.size(); ++c) {
                // (h0 >= -1e-9: a foot released at the ground line sits at a height
                // of round-off size, possibly negative; it must still be able to land)
                if (contacts_[c].active || h0[c] < -1e-9 || !below[c]) continue;
                // bisection on tau in (0, remaining]: not crossed at 0, crossed at
                // remaining. Each trial steps THE SYSTEM ITSELF from the pre-event
                // state, so a law reading it through a captured reference sees the
                // state being stepped (until 2026-10-27 the trials stepped copies,
                // whose laws read this system at the END of the interval)
                value_t lo = 0.0, hi = remaining;
                searched = true;
                try {
                    for (int i = 0; i < 60 && hi - lo > tol; ++i) {
                        value_t const mid = 0.5 * (lo + hi);
                        *cl_ = before;
                        cl_->step(mid);
                        if (sunk(c)) hi = mid;
                        else lo = mid;
                    }
                }
                catch (...) {
                    *cl_ = before; // a failed trial leaves the step's starting state
                    throw;
                }
                t_cross[c] = hi;
                if (hi < tau) {
                    tau = hi;
                    hit = c;
                }
            }
            // the first friction change, located the same way
            if (!change.turned.empty() || change.overloaded) {
                searched = true;
                value_t lo = 0.0, hi = remaining;
                std::vector<size_t> stopping;
                try {
                    for (int j = 0; j < 60 && hi - lo > tol; ++j) {
                        value_t const mid = 0.5 * (lo + hi);
                        *cl_ = before;
                        cl_->step(mid);
                        if (friction_changed(change, starts)) hi = mid;
                        else lo = mid;
                    }
                    if (hit == contacts_.size() || hi < tau) {
                        // the slips that end within the simultaneity window of the first
                        // (a negative window: at that instant only) end with it
                        *cl_ = before;
                        cl_->step(hi);
                        stopping = turned_back(change.turned, starts);
                        if (!stopping.empty() && simultaneity_ > 0.0 &&
                            stopping.size() < change.turned.size()) {
                            *cl_ = before;
                            cl_->step(std::min(hi + simultaneity_, remaining));
                            stopping = turned_back(change.turned, starts);
                            *cl_ = before;
                            cl_->step(hi);
                        }
                    }
                }
                catch (...) {
                    *cl_ = before;
                    throw;
                }
                if (hit == contacts_.size() || hi < tau) {
                    if (!stopping.empty()) {
                        end_slow_slips(stopping, tol);
                        stick(stopping);
                    }
                    remaining -= hi;
                    if (!(remaining > 0.0)) settle_all();
                    continue;
                }
            }
            if (hit == contacts_.size()) {
                // no event: the whole interval is done (re-stepped if a search moved it)
                if (searched) {
                    *cl_ = before;
                    cl_->step(remaining);
                }
                // the friction test's solve is the lift-off rule's: the same state, and
                // the same configuration once no slip was held in this interval (a
                // re-step after a search leaves the step's own accelerations, so it
                // solves again)
                end_current = friction && !held && !searched && !lam_end.empty();
                break;
            }
            // every contact crossing within the simultaneity window of the first lands
            // with it (a negative window: the first one alone)
            std::vector<size_t> landing{hit};
            for (size_t c = 0; c < contacts_.size(); ++c)
                if (c != hit && t_cross[c] >= 0.0 && t_cross[c] <= tau + simultaneity_)
                    landing.push_back(c);
            *cl_ = before;
            cl_->step(tau);
            touchdown(landing);
            remaining -= tau;
        }
        if (has_friction_) release_held_slips();
        // lift-off: an active contact whose normal reaction pulls is released
        if (end_current) read_reactions(lam_end);
        else read_reactions();
        bool released = false, held_down = false;
        for (size_t c = 0; c < contacts_.size(); ++c) {
            if (!pulled(c)) continue;
            if (would_separate(c)) {
                release(c);
                released = true;
            }
            else held_down = true;
        }
        if (held_down && !released)
            for (size_t const c : lifting_together())
                release(c);
    }

    // switch an ACTIVE contact's kind at run time (a pin becoming a flat foot when the
    // other leg lifts, and back): flat engages the weld with the impact map (the
    // foot's angular velocity is absorbed), point drops the angular row
    void set_kind(size_t idx, contact_kind3dp kind)
    {
        contact& c = contacts_[idx];
        if (c.roll != npos || kind == contact_kind3dp::ball ||
            kind == contact_kind3dp::wheel)
            throw std::invalid_argument("ground_contact3dp::set_kind: a ball or a wheel "
                                        "is made by add() and keeps its kind");
        if (c.slide != npos && kind == contact_kind3dp::flat)
            throw std::invalid_argument("ground_contact3dp::set_kind: friction is not "
                                        "modeled for a flat contact");
        if (c.weld == npos && kind == contact_kind3dp::flat) {
            // a point contact promoted to flat: create its weld on demand
            std::string const name = "ground_contact_" + std::to_string(idx);
            cl_->add_frame(static_frame3dp(name, contact_point(idx)), ground_frame_);
            c.ground = cl_->index_of(name);
            c.weld = cl_->add_loop_constraint(loop_constraint3dp{
                c.spec.frame, c.spec.point_b, c.ground, O_3dp, constraint3dp::frame});
            cl_->set_loop_active(c.weld, false);
        }
        c.spec.kind = kind;
        if (!c.active) return;
        if (kind == contact_kind3dp::flat) {
            pose_ground_frame(idx, contact_point(idx));
            cl_->set_loop_active(c.pin, false);
            cl_->activate_loop_with_impact(c.weld, 0.0);
        }
        else {
            cl_->set_loop_anchors(c.pin, c.spec.point_b, contact_point(idx));
            if (c.weld != npos) cl_->set_loop_active(c.weld, false);
            cl_->set_loop_active(c.pin, true);
        }
        read_reactions();
    }

    // engage a contact where its point is NOW, without an impact -- the initial
    // placement of a foot standing on the ground (the point must be on the ground to
    // round-off; a point above or below it would jump). Recorded as a touchdown event
    // with no impulse. What a body stands or slides on is engaged together (idxs): on
    // some of its contacts only, it is another problem.
    void engage(size_t idx) { engage(std::vector<size_t>{idx}); }
    void engage(std::vector<size_t> const& idxs)
    {
        bool placed = false, settle = false;
        for (size_t const idx : idxs) {
            if (contacts_[idx].active) continue;
            placed = true;
            settle = place(idx) || settle;
        }
        if (settle) settle_all(0.0, true);
        if (placed) read_reactions();
    }

    // release a contact by hand (a foot lifted by its muscles rather than pulled off)
    void release(size_t idx)
    {
        contact& c = contacts_[idx];
        if (!c.active) return;
        deactivate(c);
        c.active = false;
        c.sliding = false;
        c.normal_force = 0.0;
        c.moment = vec3dp{};
        events_.push_back({cl_->system().time(),
                           idx,
                           false,
                           contact_point(idx),
                           {},
                           contact_event3dp::lift_off});
    }

    // --- queries ---------------------------------------------------------------

    size_t count() const { return contacts_.size(); }
    bool active(size_t idx) const { return contacts_[idx].active; }
    // a contact with friction: whether it slides (on its on_plane loop) or sticks
    bool sliding(size_t idx) const { return contacts_[idx].sliding; }
    contact_kind3dp kind(size_t idx) const { return contacts_[idx].spec.kind; }
    vec3dp contact_point(size_t idx) const { return spec_point(idx); }
    value_t contact_height(size_t idx) const { return height(contact_point(idx)); }

    // SIMULTANEOUS TOUCHDOWNS. Contacts that reach the ground within this time of the
    // first one in a step are engaged together and resolved by ONE impact map. Resolved
    // one after the other, simultaneous impacts come out order-dependent -- a level rod
    // falling flat puts the pinned-end impulse, about a quarter of m v, on whichever end
    // is taken first, where the combined map gives each end half. Default 1 microsecond
    // (simultaneous to well within any control step); a negative window resolves every
    // contact on its own, in the order found.
    void set_simultaneity(value_t window) { simultaneity_ = window; }
    value_t simultaneity() const { return simultaneity_; }

    // the reaction the ground exerts on the contact point (world), from the last
    // multipliers read: the force, its normal component, and (flat) the moment
    // vector (world)
    vec3dp force(size_t idx) const { return contacts_[idx].force; }
    value_t normal_force(size_t idx) const { return contacts_[idx].normal_force; }
    vec3dp moment(size_t idx) const { return contacts_[idx].moment; }

    // flat: the centre of pressure in the FOOT's own axes (x, y of the contact frame),
    // the in-plane moment over the normal force (0 when unloaded), and whether it has
    // left the foot rectangle
    vec3dp cop(size_t idx) const
    {
        auto const& c = contacts_[idx];
        if (c.normal_force <= 0.0) return vec3dp{};
        // the pressure centre r is where the normal force N alone reproduces the
        // weld's couple T about the contact point: T = r x (N e_z), so T_x = r_y N and
        // T_y = -r_x N, i.e. r = (-T_y, T_x) / N in the foot frame. (Written with the
        // signs the other way round until 2026-09-18, it mirrored the pressure through
        // the contact point; a rod welded by one end read its pressure centre on the
        // side away from its mass. Only the magnitude had been gated.)
        auto const M = cl_->system().get_pos_trafo(c.spec.frame, 0);
        vec3dp const mb = move3dp(c.moment, rrev(M)); // the couple in the foot frame
        return vec3dp{-mb.y / c.normal_force, mb.x / c.normal_force, 0.0, 0.0};
    }
    bool tipping(size_t idx) const
    {
        auto const& c = contacts_[idx];
        if (!c.active || c.spec.kind != contact_kind3dp::flat) return false;
        vec3dp const p = cop(idx);
        return std::abs(p.x) > c.spec.half_length || std::abs(p.y) > c.spec.half_width;
    }

    // The net wrench the ground exerts, summed over the ACTIVE contacts: each
    // contact's force line wdg(P_i, f_i), plus -- for a flat foot -- its ankle
    // couple. A couple is a weight-zero bivector (its moment is the same about EVERY
    // point), which is what makes it addable to a force line without a reference
    // point. The sum is ONE bivector carrying both resultants, the force as its
    // weight (att) and the moment as its bulk. Same expression as the 2D case.
    bivec3dp reaction_wrench() const
    {
        bivec3dp W{};
        for (size_t i = 0; i < contacts_.size(); ++i) {
            if (!contacts_[i].active) continue;
            auto const& m = contacts_[i].moment;
            W += wdg(contact_point(i), contacts_[i].force) +
                 bivec3dp{0.0, 0.0, 0.0, m.x, m.y, m.z};
        }
        return W;
    }

    // The zero-moment point: the point of the ground where the net ground reaction
    // exerts no moment TANGENTIAL to it -- the MEET of the reaction wrench with the
    // ground, exactly as in 2D and by the same one-line expression:
    //
    //     ZMP = rwdg(reaction_wrench(), ground())
    //
    // The 3D definition is weaker than the 2D one and the meet tracks the difference
    // by itself. Two feet pushing and rubbing sum to a SCREW, not to a force line:
    // its moment cannot be made to vanish at any point, so there is no line of action
    // to intersect, and the classical definition accordingly asks only that the two
    // GROUND-TANGENTIAL components vanish -- the ground carries a torque about its
    // own normal through friction. The meet delivers precisely that, because
    //
    //     rwdg(couple along n, ground()) == 0        (a TANGENTIAL couple does not)
    //
    // so the regressive product annihilates exactly the one moment component the
    // definition permits to survive and no other. Measured on a frictional
    // two-contact stance: the full moment at the returned point is purely normal
    // (0, 0, -0.189 N m), its tangential part 1e-16, and 5 cm away 16.5 N m.
    // Nothing is projected out by hand and the same code stands in both dimensions;
    // in 2D there is no normal component to discard in the first place. Exact on a
    // SLOPE, since ground() is whatever plane was built. Tedrake's centre-of-pressure
    // formula sum(p_i N_i)/sum(N_i) is its special case for point contacts on level
    // ground, with or without friction: a tangential force lies in the ground, so it has
    // no tangential moment about a ground point. On a slope that formula, written with
    // world positions and vertical force components, is exact only without friction.
    //
    // Returned unitized (w == 1) whenever the ground carries load. With the
    // resultant parallel to the ground there is no such point and the raw meet is
    // returned at infinity (w == 0) -- test .w before using .x/.y/.z.
    vec3dp zmp() const
    {
        vec3dp const X = rwdg(reaction_wrench(), Pi_);
        return (std::abs(X.w) > eps) ? unitize(X) : X;
    }

    // switch a contact between unilateral (lets go when it pulls) and bilateral (a pin
    // that may pull: released by hand only) at run time -- a foot about to be lifted
    // by its muscles is made unilateral so the lift-off rule lets it go
    void set_unilateral(size_t idx, bool on)
    {
        contacts_[idx].spec.unilateral = on;
        if (contacts_[idx].slide != npos)
            cl_->set_loop_one_sided(contacts_[idx].slide, on);
    }
    bool unilateral(size_t idx) const { return contacts_[idx].spec.unilateral; }
    // The pull (a negative normal reaction) at which a unilateral contact is released, as
    // an acceleration: the pull per mass of the object the contact belongs to
    // (closed_loop_system3dp::object_mass()). Small, it leaves the decision to the
    // separation test, which asks for a rise of 2e-4 m/s^2; 0 asks that test at the first
    // tensile round-off
    void set_release_acceleration(value_t a) { release_acceleration_ = a; }
    value_t release_acceleration() const { return release_acceleration_; }
    // and as a force, for the contact idx: that acceleration times its object's mass
    value_t release_threshold(size_t idx) const
    {
        return release_acceleration_ * cl_->object_mass(contacts_[idx].spec.frame);
    }
    // the rebound speed (along the normal, in velocity units) above which a contact with
    // a restitution leaves the ground at its touchdown; a slower rebound stays engaged.
    // Keep it above 0: with a restitution below 1 the bounces, each shorter by that
    // factor, would never end, though all of them together take a finite time, and step()
    // throws when it gets there
    void set_bounce_threshold(value_t v) { bounce_threshold_ = v; }
    value_t bounce_threshold() const { return bounce_threshold_; }

    // In an impact the ground only pushes, at what lands and at what is down already:
    // where a contact would have to pull it leaves the ground (a block rocks from corner
    // to corner, and lifts the one behind as the other lands). On: what is down, and what
    // lands without a restitution or friction, holds through an impact as if the ground
    // could pull for that instant -- the model of a foot that its soft sole and the leg
    // pressing on it keep there, which rigid bodies know nothing of. It says nothing
    // about the time between impacts, where the lift-off rule applies as ever.
    void set_hold_in_impacts(bool on) { hold_in_impacts_ = on; }
    bool hold_in_impacts() const { return hold_in_impacts_; }

    // the loop-constraint indices behind a contact: the coincidence pin, and (flat)
    // the frame weld -- size_t(-1) while none has been created. A caller building
    // per-row quantities on the closed-loop layer (a commanded reaction lambda_d)
    // finds the contact's lambda block at constraint_row_offset(pin_loop(idx)).
    size_t pin_loop(size_t idx) const { return contacts_[idx].pin; }
    size_t weld_loop(size_t idx) const { return contacts_[idx].weld; }
    size_t roll_loop(size_t idx) const { return contacts_[idx].roll; }
    std::vector<event> const& events() const { return events_; }

    // refresh the reactions from the system's current state (step() does it)
    void read_reactions()
    {
        std::vector<value_t> lam;
        cl_->joint_accelerations(&lam);
        read_reactions(lam);
    }

    // the same, from the multipliers of a solve the caller already holds (the
    // lambda of joint_accelerations / sync_accelerations at the current state) --
    // no second solve
    //
    // Every active loop of the system holds its own block of rows, a contact's or not
    // (see the 2D layer): the offset advances by the loop's own row count.
    void read_reactions(std::vector<value_t> const& lam)
    {
        size_t r = 0;
        for (size_t k = 0; k < cl_->loop_count(); ++k) {
            if (!cl_->loop_active(k)) continue;
            bool const weld = cl_->loop(k).type == constraint3dp::frame;
            size_t const rows = closed_loop_system3dp::rows_of(cl_->loop(k));
            for (auto& c : contacts_) {
                if (k == c.slide) {
                    // sliding: the normal force -lambda n, friction against the slip s
                    vec3dp const s = cl_->slip_direction(k);
                    value_t const l = lam[r], f = -friction(c, l);
                    c.force = vec3dp{-l * n_.x + f * s.x, -l * n_.y + f * s.y,
                                     -l * n_.z + f * s.z, 0.0};
                    c.normal_force = -l;
                    c.moment = vec3dp{};
                    continue;
                }
                if (k == c.roll) {
                    // rolling: its rows are the contact point's velocity along t1, t2, n
                    c.force = vec3dp{
                        -lam[r] * t1_.x - lam[r + 1] * t2_.x - lam[r + 2] * n_.x,
                        -lam[r] * t1_.y - lam[r + 1] * t2_.y - lam[r + 2] * n_.y,
                        -lam[r] * t1_.z - lam[r + 1] * t2_.z - lam[r + 2] * n_.z, 0.0};
                    c.normal_force = -lam[r + 2];
                    c.moment = vec3dp{};
                    continue;
                }
                if (k != c.pin && k != c.weld) continue;
                c.force = vec3dp{-lam[r], -lam[r + 1], -lam[r + 2], 0.0}; // on the foot
                c.normal_force = c.force.x * n_.x + c.force.y * n_.y + c.force.z * n_.z;
                c.moment =
                    weld ? vec3dp{-lam[r + 3], -lam[r + 4], -lam[r + 5], 0.0} : vec3dp{};
            }
            r += rows;
        }
    }

  private:

    // the plain copy still points at the original system: reached only through the
    // re-attaching copy above
    ground_contact3dp(ground_contact3dp const&) = default;

    static constexpr size_t npos = size_t(-1);

    struct contact {
        // the type qualified: named `spec` unqualified, the member would change what
        // `spec` means inside contact (ill-formed, no diagnostic required; GCC warns)
        ground_contact3dp::spec spec;
        size_t pin{npos};    // the coincidence loop
        size_t weld{npos};   // the frame loop (flat), npos if none yet
        size_t ground{npos}; // the fixed ground frame of the weld
        size_t slide{npos};  // the on_plane loop of a contact with friction, npos if none
        size_t roll{npos};   // a ball's or a wheel's rolling loop (its sticking state)
        bool active{false};
        bool sliding{false};   // active with friction: on the slide loop, not the pin
        bool stiff{false};     // sliding too slowly for its direction to be followed
        bool unsettled{false}; // sticks beyond its cone, as sliding is no answer either
        vec3dp slip_hint{};    // the direction it slides in, or starts to slide in
        // how fast friction can change its slip (an acceleration), as last measured; at
        // the start of a slip not yet
        value_t drag{std::numeric_limits<value_t>::infinity()};
        vec3dp force{};
        value_t normal_force{0.0};
        vec3dp moment{};
    };

    // the ground pulls at the contact, by more than the threshold, and may not
    bool pulled(size_t idx) const
    {
        contact const& c = contacts_[idx];
        return c.active && c.spec.unilateral && c.normal_force < 0.0 &&
               c.normal_force < -release_threshold(idx);
    }

    // how fast the contact points leave the ground after a short trial step without their
    // constraints. A trial ON THE SYSTEM, restored afterwards, as in step()'s search.
    // (The speed, not the height gained: a resting point's height carries the rounding of
    // its coordinates, its speed next to none.)
    std::vector<value_t> speeds_up(std::vector<size_t> const& idxs)
    {
        closed_loop_system3dp const saved = *cl_;
        try {
            for (size_t const idx : idxs)
                deactivate(contacts_[idx]);
            cl_->step(separation_dt_);
            std::vector<value_t> v;
            for (size_t const idx : idxs)
                v.push_back(rise(idx));
            *cl_ = saved;
            return v;
        }
        catch (...) {
            *cl_ = saved;
            throw;
        }
    }
    // the separation test of the lift-off rule: does the contact point move away from the
    // ground once its constraint is removed?
    bool would_separate(size_t idx) { return speeds_up({idx})[0] > separation_speed_; }

    // THE CONTACTS THAT LEAVE TOGETHER, where one pulls and none would separate alone.
    // Contacts can hold a body down between them, each kept by the others (the two rear
    // corners of a box pushed past tipping); and their forces do not say which ones
    // leave, since the division of the ground's force among the contacts of one body is
    // open. So the one that pulls most is let go, the forces are solved again without it,
    // and so on until none pulls. Those let go leave, if all of them rise in a trial
    // step; one that does not is held again, for good, and the search goes on. A contact
    // that pushes once the others are gone is never let go: a loaded foot stays down,
    // whatever the other one does.
    std::vector<size_t> lifting_together()
    {
        closed_loop_system3dp const saved = *cl_;
        std::vector<contact> const before = contacts_;
        std::vector<size_t> up;
        std::vector<int> stays(contacts_.size(), 0);
        auto restore = [&]() {
            *cl_ = saved;
            contacts_ = before;
        };
        try {
            for (;;) {
                // the forces without those let go
                for (size_t const c : up) {
                    deactivate(contacts_[c]);
                    contacts_[c].active = false;
                }
                if (!up.empty()) read_reactions();
                size_t most = npos;
                for (size_t c = 0; c < contacts_.size(); ++c)
                    if (pulled(c) && !stays[c] &&
                        (most == npos ||
                         contacts_[c].normal_force < contacts_[most].normal_force))
                        most = c;
                restore();
                if (most != npos) {
                    up.push_back(most);
                    continue;
                }
                if (up.size() < 2) return {}; // (one alone has been asked already)
                std::vector<value_t> const v = speeds_up(up);
                auto const slowest = std::min_element(v.begin(), v.end());
                // (one next to the line the body turns about rises by little)
                if (*slowest > value_t(1e-3) * separation_speed_) {
                    if (*std::max_element(v.begin(), v.end()) > separation_speed_)
                        return up;
                    return {};
                }
                stays[up[size_t(slowest - v.begin())]] = 1;
                up.erase(up.begin() + (slowest - v.begin()));
            }
        }
        catch (...) {
            restore();
            throw;
        }
    }

    // --- friction: the stick and slip states of a point contact with friction ------

    static value_t norm3(vec3dp const& v)
    {
        return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
    }
    static value_t dot3(vec3dp const& a, vec3dp const& b)
    {
        return a.x * b.x + a.y * b.y + a.z * b.z;
    }

    // the tangential part of a contact's reaction (world), from the last reactions read
    vec3dp tangential_force(contact const& c) const
    {
        value_t const fn = c.normal_force;
        return vec3dp{c.force.x - fn * n_.x, c.force.y - fn * n_.y, c.force.z - fn * n_.z,
                      0.0};
    }

    // a sliding contact's friction at its normal multiplier: the ground cannot pull, so a
    // unilateral contact has none where lambda > 0
    static value_t friction(contact const& c, value_t lambda)
    {
        if (c.spec.unilateral && lambda > 0.0) return 0.0;
        return c.spec.mu * std::abs(lambda);
    }

    // a sticking contact's cone margin, abs(F_t) - mu_static F_n: positive, the cone
    // cannot hold it. One that does not press holds nothing along the ground, up to
    // rounding (size: the contacts' largest force); that it pulls is the lift-off rule's.
    // A bilateral pin that pulls holds.
    value_t cone_margin(contact const& c, value_t size) const
    {
        value_t const t = norm3(tangential_force(c));
        if (!(c.normal_force > 0.0))
            return c.spec.unilateral ? t - value_t(1e-9) * (value_t(1.0) + size)
                                     : value_t(-1.0);
        return t - c.spec.mu_static * c.normal_force;
    }

    // The sticking contacts that cannot hold, at the multipliers lam of the current
    // state (whose reactions are read here): those outside their cones, unless they only
    // are so in the split of the forces the solver returned and another split of the same
    // total keeps every contact inside its cone, to the relative tolerance tol. Rigid
    // contacts on one body leave the split open; it is asked for only where it is. A
    // contact that pulls may do so in the other split as well, without friction: that it
    // leaves is the lift-off rule's to say.
    std::vector<size_t> overloaded(std::vector<value_t> const& lam, value_t tol)
    {
        read_reactions(lam);
        std::vector<size_t> over;
        value_t size = 0.0;
        for (auto const& c : contacts_)
            if (c.active) size = std::max(size, norm3(c.force));
        for (size_t i = 0; i < contacts_.size(); ++i) {
            contact const& c = contacts_[i];
            if (c.active && c.slide != npos && !c.sliding && !c.unsettled &&
                cone_margin(c, size) > 0.0)
                over.push_back(i);
        }
        if (!over.empty() && another_split_holds(lam, tol)) over.clear();
        return over;
    }
    bool another_split_holds(std::vector<value_t> const& lam, value_t tol)
    {
        size_t const m = lam.size();
        std::vector<value_t> const W = cl_->force_jacobian(lam);
        size_t const n = W.size() / m;
        if (cl_->constraint_rank(W) == m) return false; // the only split
        // the generalized force of the direction u on the rows r, r + 1 and r + 2
        auto on_rows = [&W, n](size_t r, vec3dp const& u) {
            std::vector<value_t> q(n);
            for (size_t k = 0; k < n; ++k)
                q[k] = u.x * W[r * n + k] + u.y * W[(r + 1) * n + k] +
                       u.z * W[(r + 2) * n + k];
            return q;
        };
        auto row = [&W, n](size_t r) {
            return std::vector<value_t>(W.begin() + long(r * n),
                                        W.begin() + long(r * n + n));
        };
        std::vector<value_t> Q(n, 0.0);
        for (size_t r = 0; r < m; ++r)
            for (size_t k = 0; k < n; ++k)
                Q[k] -= lam[r] * W[r * n + k];
        auto const [t1, t2] = tangents();
        std::vector<std::vector<value_t>> free, pushes;
        std::vector<hd::ga::detail::force_cone<value_t>> cones;
        size_t r = 0;
        for (size_t k = 0; k < cl_->loop_count(); ++k) {
            if (!cl_->loop_active(k)) continue;
            size_t const rows = closed_loop_system3dp::rows_of(cl_->loop(k));
            auto const c =
                std::find_if(contacts_.begin(), contacts_.end(), [k](contact const& ci) {
                    return k == ci.pin || k == ci.weld || k == ci.slide || k == ci.roll;
                });
            size_t used = 0; // the loop's rows that are the ground's push and friction
            if (c != contacts_.end() && k == c->slide) {
                bool const pulls = !(c->normal_force > 0.0);
                (c->spec.unilateral && !pulls ? pushes : free).push_back(row(r));
                used = 1;
            }
            else if (c != contacts_.end()) {
                bool const rolls = k == c->roll;
                auto const normal = rolls ? row(r + 2) : on_rows(r, n_);
                std::vector<std::vector<value_t>> along{
                    rolls ? row(r) : on_rows(r, t1), rolls ? row(r + 1) : on_rows(r, t2)};
                bool const rubs = c->slide != npos, pulls = !(c->normal_force > 0.0);
                if (!rubs) free.insert(free.end(), along.begin(), along.end());
                if (!c->spec.unilateral || pulls) free.push_back(normal);
                if (rubs && (!c->spec.unilateral || !pulls))
                    cones.push_back({normal, std::move(along), c->spec.mu_static});
                else if (!rubs && !pulls) pushes.push_back(normal);
                used = 3;
            }
            for (size_t i = used; i < rows; ++i)
                free.push_back(row(r + i));
            r += rows;
        }
        return hd::ga::detail::cones_admit(Q, free, pushes, cones, tol);
    }

    // a sliding contact at an interval's start: the way it slides, and whether it was
    // still at rest
    struct slip_start {
        vec3dp dir{};
        bool rest{false};
    };
    // The sliding contacts at an interval's start. settle_all() has set the directions
    // the slow ones keep over it; another one that may END within it -- its rate along
    // its direction, extrapolated, turns it back -- keeps its own: it then crosses zero,
    // where a direction read from the velocity would flip inside the integrator's stages.
    // (held: set when one is; synced: settle_all's solve left the accelerations of this
    // state and configuration in the tree)
    std::vector<slip_start> hold_slips(value_t dt, bool synced, bool& held)
    {
        std::vector<slip_start> d(contacts_.size());
        for (auto const& c : contacts_)
            if (c.active && c.sliding && !c.stiff && !synced) {
                cl_->sync_accelerations();
                synced = true;
            }
        for (size_t i = 0; i < contacts_.size(); ++i) {
            contact& c = contacts_[i];
            if (!c.active || !c.sliding) continue;
            c.slip_hint = cl_->slip_direction(c.slide);
            d[i] = {c.slip_hint, cl_->slip_at_rest(c.slide)};
            bool const holds =
                c.stiff || dot3(cl_->slip_velocity(c.slide), c.slip_hint) +
                                   dot3(cl_->slip_rate(c.slide), c.slip_hint) * dt <=
                               0.0;
            held = held || holds;
            cl_->set_loop_friction(c.slide, c.spec.mu, c.slip_hint, holds);
        }
        return d;
    }

    // Every sliding contact as detail::slip_ends() takes it, its direction fixed, and how
    // the slips respond to their friction.
    struct slip_set {
        std::vector<size_t> idx;
        std::vector<hd::ga::detail::slip_end<value_t>> ends;
        hd::ga::detail::slip_response<value_t> response;
    };
    slip_set sliding_contacts()
    {
        slip_set s;
        std::vector<size_t> loops;
        auto const [t1, t2] = tangents();
        for (size_t i = 0; i < contacts_.size(); ++i) {
            contact const& c = contacts_[i];
            if (!c.active || !c.sliding) continue;
            bool const rest = cl_->slip_at_rest(c.slide);
            vec3dp const v = rest ? vec3dp{} : cl_->slip_velocity(c.slide);
            vec3dp const d = cl_->slip_direction(c.slide);
            s.idx.push_back(i);
            loops.push_back(c.slide);
            s.ends.push_back({.v = {dot3(v, t1), dot3(v, t2)},
                              .mu = c.spec.mu,
                              .mu_rest = rest ? c.spec.mu_static : c.spec.mu,
                              .dir = {dot3(d, t1), dot3(d, t2)},
                              .fixed = true});
        }
        s.response = cl_->slip_response(loops, t1, t2);
        return s;
    }
    // how fast friction can change each slip, at the loads found with them
    void measure_drag(slip_set const& s)
    {
        size_t const k = s.idx.size();
        for (size_t i = 0; i < k; ++i) {
            contact& c = contacts_[s.idx[i]];
            value_t part = 0.0;
            for (size_t a = 0; a < 2; ++a)
                for (size_t b = 0; b < 2; ++b)
                    part += std::abs(s.response.D[(2 * i + a) * 2 * k + 2 * i + b]);
            c.drag = part * c.spec.mu * s.ends[i].N;
            // (one carrying nothing has no friction: asked again when it does)
            if (!(c.drag > 0.0)) c.drag = std::numeric_limits<value_t>::infinity();
        }
    }
    vec3dp along(std::array<value_t, 2> const& d) const
    {
        auto const [t1, t2] = tangents();
        return vec3dp{d[0] * t1.x + d[1] * t2.x, d[0] * t1.y + d[1] * t2.y,
                      d[0] * t1.z + d[1] * t2.z, 0.0};
    }

    // The directions of the slips the integrator cannot follow over dt, those slower than
    // what friction can change in that time, as every slip is that has just started or is
    // about to end. There the direction is stiff: friction turns the velocity by more
    // than a step can resolve, and a sideways error is multiplied at every step. Each
    // keeps the direction it will have at the interval's end, found for all contacts
    // together (detail::slip_ends), since those on one body turn each other's slips; one
    // that stops within the interval, or passes through rest, keeps its present one.
    // (rest: the contacts at rest, which take part and are left sticking)
    void turn_slips(value_t dt, std::vector<size_t> const& rest)
    {
        bool slow = false;
        for (auto& c : contacts_) {
            c.stiff = false;
            if (c.active && c.sliding)
                slow = slow || norm3(cl_->slip_velocity(c.slide)) < 2.0 * c.drag * dt;
        }
        if (!slow) return;
        for (size_t const i : rest)
            set_sliding(i, vec3dp{});
        slip_set s = sliding_contacts();
        size_t const k = s.idx.size();
        // (the loads of the present directions)
        hd::ga::detail::slip_ends(s.response, s.ends, dt);
        measure_drag(s);
        for (size_t i = 0; i < k; ++i) {
            contact& c = contacts_[s.idx[i]];
            c.stiff = norm3(cl_->slip_velocity(c.slide)) < c.drag * dt;
            s.ends[i].fixed = !c.stiff;
        }
        hd::ga::detail::slip_ends(s.response, s.ends, dt);
        for (size_t i = 0; i < k; ++i) {
            contact& c = contacts_[s.idx[i]];
            if (!c.stiff) continue;
            vec3dp const now = cl_->slip_direction(c.slide), end = along(s.ends[i].dir);
            hold_slip(s.idx[i], (s.ends[i].slides && dot3(end, now) > 0.0) ? end : now);
        }
        for (size_t const i : rest)
            set_sticking(i);
    }

    // The contacts idxs, at rest and set sliding: which of them get going under the
    // present forces and where to, found for all of them together. The others stick
    // again.
    bool start_slips(std::vector<size_t> const& idxs)
    {
        slip_set s = sliding_contacts();
        for (size_t i = 0; i < s.idx.size(); ++i)
            s.ends[i].fixed = std::find(idxs.begin(), idxs.end(), s.idx[i]) == idxs.end();
        bool const found = hd::ga::detail::slip_ends(s.response, s.ends, value_t(1.0));
        measure_drag(s);
        for (size_t i = 0; i < s.idx.size(); ++i) {
            if (s.ends[i].fixed) continue;
            if (s.ends[i].slides) hold_slip(s.idx[i], along(s.ends[i].dir));
            else set_sticking(s.idx[i]);
            contacts_[s.idx[i]].stiff = s.ends[i].slides;
        }
        return found;
    }

    // Add to the contacts whose slips end now those slower than friction can change
    // within the search's resolution tol: they have ended too. Two that end each other's
    // in turn do so in ever shorter times, which the search cannot separate. (a slip that
    // ends was slow at the interval's start, where the drag of all of them was measured)
    void end_slow_slips(std::vector<size_t>& stopping, value_t tol) const
    {
        for (size_t i = 0; i < contacts_.size(); ++i) {
            contact const& c = contacts_[i];
            if (!c.active || !c.sliding || !std::isfinite(c.drag)) continue;
            if (norm3(cl_->slip_velocity(c.slide)) <= c.drag * tol &&
                std::find(stopping.begin(), stopping.end(), i) == stopping.end())
                stopping.push_back(i);
        }
    }

    // a sliding contact's direction, kept until settle_all() asks again
    void hold_slip(size_t idx, vec3dp const& dir)
    {
        contact& c = contacts_[idx];
        c.slip_hint = dir;
        cl_->set_loop_friction(c.slide, c.spec.mu, dir, true);
    }
    // every sliding direction follows the velocity again
    void release_held_slips()
    {
        for (auto const& c : contacts_)
            if (c.active && c.sliding)
                cl_->set_loop_friction(c.slide, c.spec.mu, c.slip_hint, false);
    }

    // the contacts among idxs whose slip has turned back against its start (one that
    // started at rest: by more than rounding)
    std::vector<size_t> turned_back(std::vector<size_t> const& idxs,
                                    std::vector<slip_start> const& starts)
    {
        std::vector<size_t> back;
        for (size_t const i : idxs) {
            value_t const v = dot3(cl_->slip_velocity(contacts_[i].slide), starts[i].dir);
            if (starts[i].rest ? v < 0.0 && !cl_->slip_at_rest(contacts_[i].slide)
                               : v <= 0.0)
                back.push_back(i);
        }
        return back;
    }

    // what changed by an interval's end: the contacts whose slip turned back, and
    // whether a sticking one no longer holds
    struct friction_change {
        std::vector<size_t> turned;
        bool overloaded{false};
    };
    // Only a sticking contact's cone test needs the reactions; their multipliers are
    // handed out (lam, empty when nothing sticks) for the lift-off rule at the same state
    friction_change friction_changes(std::vector<slip_start> const& starts,
                                     std::vector<value_t>& lam)
    {
        lam.clear();
        std::vector<size_t> slides;
        bool sticks = false;
        for (size_t i = 0; i < contacts_.size(); ++i) {
            contact const& c = contacts_[i];
            if (!c.active || c.slide == npos) continue;
            if (c.sliding) slides.push_back(i);
            else sticks = true;
        }
        friction_change f{turned_back(slides, starts), false};
        if (sticks) {
            cl_->joint_accelerations(&lam);
            f.overloaded = !overloaded(lam, split_tol_).empty();
        }
        return f;
    }
    // the same test at a trial state of the search, for what had changed at the end
    bool friction_changed(friction_change const& f, std::vector<slip_start> const& starts)
    {
        if (!turned_back(f.turned, starts).empty()) return true;
        if (!f.overloaded) return false;
        std::vector<value_t> lam;
        cl_->joint_accelerations(&lam);
        return !overloaded(lam, split_tol_).empty();
    }

    // Where start_slips() has no consistent answer for the contacts idxs (there may be
    // none while another contact pulls): one whose slip would turn back at once sticks,
    // and so does one that sticks although it cannot hold, both until the next event.
    // Their tests would end every interval as soon as it began. The second is asked of
    // the forces that act now, also where an answer was found: the one found may need a
    // contact that slides to pull, which it does not do, or be made of rounding, where
    // the other contacts hold this one along the ground already. Leaves the
    // accelerations of the final configuration in the tree.
    void hold_unsettled(std::vector<size_t> const& idxs, bool found)
    {
        std::vector<value_t> lam;
        for (bool again = true; again;) {
            again = false;
            cl_->sync_accelerations(&lam);
            if (found) break;
            for (size_t const i : idxs) {
                if (!contacts_[i].sliding || dot3(cl_->slip_rate(contacts_[i].slide),
                                                  contacts_[i].slip_hint) > 0.0)
                    continue;
                set_sticking(i);
                contacts_[i].unsettled = again = true;
            }
        }
        for (size_t const i : overloaded(lam, split_tol_))
            contacts_[i].unsettled = true;
    }

    // Which of the contacts at rest stick and which start to slide, at the current
    // state; a change is recorded as an event. All of them stick at first; those that
    // cannot hold (overloaded()) start to slide, which loads the others, until every
    // sticking one holds. The direction is first taken against the reaction that held the
    // contact, then solved for: the velocity its sliding friction leaves must grow along
    // it (slip_ends()). One set sliding that the
    // others then push the other way sticks again. Returns whether the tree holds the
    // accelerations of the final configuration. While contacts are being placed one by
    // one (engage()), a slip that the next one undoes at the same time is no event.
    bool settle_all(value_t dt = 0.0, bool placing = false)
    {
        release_held_slips(); // (an event ended the interval they were held for)
        for (auto& c : contacts_)
            c.unsettled = false;
        std::vector<size_t> rest;
        std::vector<char> slid;
        for (size_t i = 0; i < contacts_.size(); ++i) {
            contact const& c = contacts_[i];
            if (!c.active || c.slide == npos) continue;
            if (c.sliding && !cl_->slip_at_rest(c.slide)) continue;
            rest.push_back(i);
            slid.push_back(c.sliding ? 1 : 0);
        }
        for (size_t const i : rest)
            if (contacts_[i].sliding) set_sticking(i);
        if (dt > 0.0) turn_slips(dt, rest);
        if (rest.empty()) return false;
        bool synced = false;
        for (auto const& c : contacts_)
            synced = synced || (c.active && c.sliding);
        std::vector<value_t> lam;
        if (synced) cl_->sync_accelerations(&lam);
        else cl_->joint_accelerations(&lam);
        if (!overloaded(lam, split_tol_).empty()) {
            // which of them get going, and where to, is one question for all of them
            for (size_t const i : rest)
                set_sliding(i, -tangential_force(contacts_[i]));
            hold_unsettled(rest, start_slips(rest));
            synced = true;
        }
        for (size_t k = 0; k < rest.size(); ++k) {
            size_t const i = rest[k];
            if (contacts_[i].sliding == (slid[k] != 0)) continue;
            if (placing && slid[k] && undo_slip(i)) continue;
            record(i, slid[k] ? contact_event3dp::stick : contact_event3dp::slip);
        }
        return synced;
    }

    // a contact set on the ground where its point is, for engage(); returns whether the
    // cones have to decide if it stays there
    bool place(size_t idx)
    {
        contact& c = contacts_[idx];
        vec3dp const at = unitize(project_onto(contact_point(idx), Pi_));
        hold(idx, at);
        c.active = true;
        events_.push_back(
            {cl_->system().time(), idx, true, at, {}, contact_event3dp::touchdown});
        if (c.slide != npos) {
            // with friction a point moving along the ground engages sliding; for those at
            // rest the cones decide, anew with every contact engaged
            vec3dp const v =
                cl_->system().point_velocity(contact_point(idx), c.spec.frame);
            value_t const vn = dot3(v, n_);
            vec3dp const vt{v.x - vn * n_.x, v.y - vn * n_.y, v.z - vn * n_.z, 0.0};
            if (norm3(vt) > value_t(1e-12) * (value_t(1.0) + norm3(v))) {
                set_sliding(idx, vt);
                record(idx, contact_event3dp::slip);
            }
            else return true;
        }
        return false;
    }

    // a contact with friction onto its slide loop (dir: the way it goes), or back onto
    // what it sticks with, where it is
    void set_sliding(size_t idx, vec3dp const& dir)
    {
        contact& c = contacts_[idx];
        value_t const dn = norm3(dir);
        c.slip_hint =
            (dn > 0.0) ? vec3dp{dir.x / dn, dir.y / dn, dir.z / dn, 0.0} : vec3dp{};
        cl_->set_loop_active(c.pin, false);
        if (c.roll != npos) cl_->set_loop_active(c.roll, false);
        cl_->set_loop_friction(c.slide, c.spec.mu, c.slip_hint);
        c.drag = std::numeric_limits<value_t>::infinity();
        cl_->set_loop_active(c.slide, true);
        c.sliding = true;
    }
    void set_sticking(size_t idx)
    {
        cl_->set_loop_active(contacts_[idx].slide, false);
        hold(idx, unitize(project_onto(contact_point(idx), Pi_)));
        contacts_[idx].sliding = false;
    }
    void record(size_t idx, contact_event3dp kind)
    {
        events_.push_back(
            {cl_->system().time(), idx, false, contact_point(idx), {}, kind});
    }

    // drop contact idx's last event if it is a slip at the present time
    bool undo_slip(size_t idx)
    {
        for (size_t e = events_.size(); e-- > 0;) {
            if (events_[e].contact != idx) continue;
            if (events_[e].kind != contact_event3dp::slip ||
                events_[e].t != cl_->system().time())
                return false;
            events_.erase(events_.begin() + long(e));
            return true;
        }
        return false;
    }

    // sliding contacts stick where they are, together: what the search's resolution left
    // of their slips is removed by one plastic impact
    void stick(std::vector<size_t> const& idxs)
    {
        for (size_t const i : idxs)
            set_sticking(i);
        cl_->impact(0.0);
        for (size_t const i : idxs)
            record(i, contact_event3dp::stick);
    }

    value_t height_of(vec3dp const& P) const { return value_t(wdg(P, Pi_)); }
    // how fast a contact rises
    value_t rise(size_t idx) const
    {
        return height_of(
            cl_->system().point_velocity(spec_point(idx), contacts_[idx].spec.frame));
    }
    // whether a contact is through the ground: below it, and on its way down unless it
    // is deeper than a contact on the ground may sit. One that an impact let go starts a
    // rounding below the ground, and where it rises slowly it stays there for a while: it
    // has not landed again
    bool sunk(size_t idx) const
    {
        value_t const h = contact_height(idx);
        return h < 0.0 && (h < value_t(-1e-9) || rise(idx) < 0.0);
    }

    // the frame the sliding contacts slide on: on the ground plane, its z axis the upward
    // normal (the turn about e3 x n by the angle between them), made once, when the first
    // contact with friction is added
    size_t plane_frame()
    {
        if (plane_frame_ != npos) return plane_frame_;
        vec3dp const P0 = unitize(project_onto(O_3dp, Pi_));
        value_t const cz = std::clamp(n_.z, value_t(-1.0), value_t(1.0));
        value_t const angle = std::acos(cz);
        value_t const ax = -n_.y, ay = n_.x; // e3 x n
        value_t const an = std::sqrt(ax * ax + ay * ay);
        vec3dp const turn = (an > value_t(1e-12))
                                ? vec3dp{ax / an * angle, ay / an * angle, 0.0, 0.0}
                            : (cz > 0.0) ? vec3dp{}
                                         : vec3dp{angle, 0.0, 0.0, 0.0};
        std::string const name = "ground_contact_plane";
        cl_->add_frame(static_frame3dp(name, P0, turn), ground_frame_);
        plane_frame_ = cl_->index_of(name);
        auto const M = cl_->system().get_pos_trafo(plane_frame_, 0);
        vec3dp const a1 = move3dp(vec3dp{1.0, 0.0, 0.0, 0.0}, M);
        vec3dp const a2 = move3dp(vec3dp{0.0, 1.0, 0.0, 0.0}, M);
        t1_ = vec3dp{a1.x, a1.y, a1.z, 0.0};
        t2_ = vec3dp{a2.x, a2.y, a2.z, 0.0};
        return plane_frame_;
    }

    vec3dp point_world(size_t frame, vec3dp const& point_b) const
    {
        return unitize(move3dp(point_b, cl_->system().get_pos_trafo(frame, 0)));
    }
    // the contact's registered point in the world, at the system's current state
    // the world point a contact touches with: its point, or a ball's or a wheel's lowest
    // point -- P - r n, or P + r d with d the unit rejection of -n from the wheel's axis
    // (its frame's z axis; lying flat it has no lowest point, and P - r n stands in)
    vec3dp spec_point(size_t idx) const
    {
        auto const& s = contacts_[idx].spec;
        vec3dp const P = point_world(s.frame, s.point_b);
        if (s.kind != contact_kind3dp::ball && s.kind != contact_kind3dp::wheel) return P;
        vec3dp d{-n_.x, -n_.y, -n_.z, 0.0};
        if (s.kind == contact_kind3dp::wheel) {
            vec3dp const u = move3dp(vec3dp{0.0, 0.0, 1.0, 0.0},
                                     cl_->system().get_pos_trafo(s.frame, 0));
            value_t const nu = n_.x * u.x + n_.y * u.y + n_.z * u.z;
            vec3dp const w{n_.x - nu * u.x, n_.y - nu * u.y, n_.z - nu * u.z, 0.0};
            value_t const wn = std::sqrt(w.x * w.x + w.y * w.y + w.z * w.z);
            if (wn > value_t(1e-12)) d = vec3dp{-w.x / wn, -w.y / wn, -w.z / wn, 0.0};
        }
        return vec3dp{P.x + s.radius * d.x, P.y + s.radius * d.y, P.z + s.radius * d.z,
                      1.0};
    }

    // a contact's sticking state, switched on at its landing point at: the weld (flat),
    // the rolling loop (a ball or a wheel), or the pin anchored at at
    void hold(size_t idx, vec3dp const& at)
    {
        contact const& c = contacts_[idx];
        if (c.spec.kind == contact_kind3dp::flat) {
            pose_ground_frame(idx, at);
            cl_->set_loop_active(c.weld, true);
        }
        else if (c.roll != npos) cl_->set_loop_active(c.roll, true);
        else {
            cl_->set_loop_anchors(c.pin, c.spec.point_b, at);
            cl_->set_loop_active(c.pin, true);
        }
    }
    size_t holding_loop(contact const& c) const
    {
        if (c.spec.kind == contact_kind3dp::flat) return c.weld;
        return (c.roll != npos) ? c.roll : c.pin;
    }
    // an impact reaches every contact of the bodies it moves: those that are down take
    // part with the landed ones, since the ground only pushes at them too -- a bilateral
    // one without friction excepted, which holds. A sliding one is held for it by what it
    // sticks with; appended to idxs
    void hold_for_impact(std::vector<size_t>& idxs)
    {
        size_t const landed = idxs.size();
        for (size_t i = 0; i < contacts_.size(); ++i) {
            contact const& c = contacts_[i];
            if (!c.active ||
                (c.slide == npos && (!c.spec.unilateral || hold_in_impacts_)) ||
                std::find(idxs.begin(), idxs.begin() + long(landed), i) !=
                    idxs.begin() + long(landed))
                continue;
            if (c.sliding) {
                cl_->set_loop_active(c.slide, false);
                hold(i, unitize(project_onto(contact_point(i), Pi_)));
            }
            idxs.push_back(i);
        }
    }
    // every loop of a contact off
    void deactivate(contact const& c)
    {
        cl_->set_loop_active(c.pin, false);
        for (size_t const k : {c.weld, c.slide, c.roll})
            if (k != npos) cl_->set_loop_active(k, false);
    }

    // the weld's ground frame: at the landing point, in the contact frame's orientation
    // (so the weld engages without a jump)
    void pose_ground_frame(size_t idx, vec3dp const& at)
    {
        contact const& c = contacts_[idx];
        auto M = cl_->system().get_pos_trafo(c.spec.frame, 0);
        if (value_t(gr4(M)) < 0.0) M = -M; // the near sheet of the double cover
        pose3dp p = pose3dp_from_motor(M);
        p.origin = at;
        cl_->system().set_pose(c.ground, p);
    }

    // touchdown of the contacts idxs at the current state (their points on or just below
    // the ground; one landing within the simultaneity window may still sit above it by
    // that window's travel, which the next step's position projection closes): each is
    // anchored at its projection onto the ground plane and switched on, and ONE impact
    // resolves them together. Each event records that shared Lambda (all active rows).
    // Where neither a restitution nor a friction coefficient takes part and every contact
    // pushes, the impact is plastic and sticks, impact(0); otherwise
    // detail::landing_rates() gives the impulses and the velocities they leave, for the
    // landed contacts and, with e = 0, those that are down already, and apply_impulse()
    // applies them. The restitution
    // is the energetic one (Stronge) for a contact on its own and the ratio of the normal
    // impulses (Poisson) for contacts that feel each other, bounded so that the energy
    // never increases; with a coefficient
    // mu a contact point slides, stops or turns back DURING the impact. A contact that
    // leaves faster than bounce_threshold() is released at once, recorded as a lift-off
    // at the same time; a slower one stays, at rest along the normal, and slides on if
    // the impact left it a slip.
    void touchdown(std::vector<size_t> const& idxs)
    {
        std::vector<vec3dp> at;
        at.reserve(idxs.size());
        for (size_t idx : idxs) {
            contact& c = contacts_[idx];
            vec3dp const landing = unitize(project_onto(contact_point(idx), Pi_));
            hold(idx, landing);
            c.active = true;
            at.push_back(landing);
        }
        impact_outcome const out = resolve_impact(idxs);
        for (size_t k = 0; k < idxs.size(); ++k)
            events_.push_back({cl_->system().time(), idxs[k], true, at[k], out.Lambda,
                               contact_event3dp::touchdown});
        for (size_t const idx : out.leaving)
            release(idx);
        // a contact the impact left sliding slides on; for those at rest, the landed and
        // any other, the cones decide
        for (size_t const idx : out.stopped) {
            contacts_[idx].sliding = false;
            record(idx, contact_event3dp::stick);
        }
        for (auto const& [idx, vt] : out.slipping) {
            if (!contacts_[idx].sliding) record(idx, contact_event3dp::slip);
            set_sliding(idx, vt);
        }
        if (has_friction_) settle_all();
    }

    // what an impact leaves
    struct impact_outcome {
        std::vector<value_t> Lambda; // the multipliers of every active row
        std::vector<size_t> leaving; // the contacts that leave the ground
        std::vector<size_t> stopped; // sliding contacts at rest now
        std::vector<std::pair<size_t, vec3dp>> slipping; // ... and those that slide on
    };

    // The impact of the contacts idxs that just landed, its velocities written back.
    // Without a restitution or a friction coefficient it is plastic and sticks,
    // impact(0), as long as every contact pushes in it.
    impact_outcome resolve_impact(std::vector<size_t> const& idxs)
    {
        bool plastic = true;
        for (size_t const idx : idxs)
            plastic = plastic && !(contacts_[idx].spec.restitution > 0.0);
        for (auto const& c : contacts_)
            plastic = plastic && !(c.active && c.slide != npos);
        if (!plastic) return landing_impact(idxs);
        impact_outcome held;
        if (hold_in_impacts_) {
            held.Lambda = cl_->impact(0.0);
            return held;
        }
        closed_loop_system3dp const before = *cl_;
        held.Lambda = cl_->impact(0.0);
        if (!pulls(held.Lambda)) return held;
        *cl_ = before;
        return landing_impact(idxs);
    }

    // whether a unilateral contact would have to pull for the impulse Lambda of an
    // impact, by more than its rounding
    bool pulls(std::vector<value_t> const& Lambda) const
    {
        value_t most = 0.0, least = 0.0;
        for (contact const& c : contacts_) {
            if (!c.active) continue;
            size_t const r = cl_->constraint_row_offset(holding_loop(c));
            value_t const P =
                (c.roll != npos)
                    ? -Lambda[r + 2]
                    : -(Lambda[r] * n_.x + Lambda[r + 1] * n_.y + Lambda[r + 2] * n_.z);
            most = std::max(most, std::abs(P));
            if (c.spec.unilateral) least = std::min(least, P);
        }
        return least < value_t(-1e-12) * most;
    }

    // The impact with every contact pushing only, by detail::landing_rates(): the landed
    // contacts and, with e = 0, those that are down already
    impact_outcome landing_impact(std::vector<size_t> const& idxs)
    {
        // (one that neither slides nor rebounds holds instead, through its rows, where it
        // is bilateral or hold_in_impacts() is on -- as hold_for_impact() has it for
        // those that are down)
        std::vector<size_t> parts;
        for (size_t const idx : idxs)
            if ((contacts_[idx].spec.unilateral && !hold_in_impacts_) ||
                contacts_[idx].slide != npos || contacts_[idx].spec.restitution > 0.0)
                parts.push_back(idx);
        size_t const landed = parts.size();
        hold_for_impact(parts);
        std::vector<value_t> const G_in = cl_->constraint_jacobian();
        std::vector<value_t> const Gv_in = cl_->constraint_rates();
        std::vector<value_t> const M_in = cl_->system().mass_bias().first;
        std::vector<double> G(G_in.begin(), G_in.end());
        std::vector<double> Gv(Gv_in.begin(), Gv_in.end());
        size_t const n = G.size() / Gv.size();
        // the first three rows of a pin and a weld are the point's world velocity:
        // turned into its components along t1, t2 and n, as a rolling loop's are
        auto const [t1, t2] = tangents();
        std::array<vec3dp, 3> const axes{t1, t2, n_};
        auto turned = [&axes](auto const& x, size_t at0, size_t stride) {
            std::array<double, 3> y{};
            for (size_t i = 0; i < 3; ++i)
                y[i] = double(axes[i].x) * x[at0] + double(axes[i].y) * x[at0 + stride] +
                       double(axes[i].z) * x[at0 + 2 * stride];
            return y;
        };
        std::vector<hd::ga::detail::landing> lands;
        for (size_t const idx : parts) {
            contact const& c = contacts_[idx];
            size_t const loop = holding_loop(c);
            size_t const r = cl_->constraint_row_offset(loop);
            if (c.roll == npos) {
                auto const y = turned(Gv, r, 1);
                for (size_t i = 0; i < 3; ++i)
                    Gv[r + i] = y[i];
                for (size_t k = 0; k < n; ++k) {
                    auto const col = turned(G, r * n + k, n);
                    for (size_t i = 0; i < 3; ++i)
                        G[(r + i) * n + k] = col[i];
                }
            }
            lands.push_back({r, closed_loop_system3dp::rows_of(cl_->loop(loop)), r + 2,
                             lands.size() < landed ? double(c.spec.restitution) : 0.0,
                             double(c.spec.mu), double(c.spec.mu_static)});
        }
        auto const after =
            hd::ga::detail::landing_rates(std::vector<double>(M_in.begin(), M_in.end()),
                                          G, Gv, n, lands, double(bounce_threshold_));

        // the impulses on the bodies, as the multipliers Lambda = -P in the rows' axes
        impact_outcome out;
        for (double const p : after.impulses)
            out.Lambda.push_back(value_t(-p));
        auto world = [&](value_t a, value_t b, value_t c) {
            return vec3dp{a * t1.x + b * t2.x + c * n_.x, a * t1.y + b * t2.y + c * n_.y,
                          a * t1.z + b * t2.z + c * n_.z, 0.0};
        };
        for (size_t k = 0; k < parts.size(); ++k) {
            size_t const r = lands[k].first;
            if (after.leaves[k]) out.leaving.push_back(parts[k]);
            else if (after.slips[k])
                out.slipping.push_back(
                    {parts[k],
                     world(value_t(after.rates[r]), value_t(after.rates[r + 1]), 0.0)});
            else if (contacts_[parts[k]].sliding) out.stopped.push_back(parts[k]);
            if (contacts_[parts[k]].roll != npos) continue;
            vec3dp const l = world(out.Lambda[r], out.Lambda[r + 1], out.Lambda[r + 2]);
            out.Lambda[r] = l.x;
            out.Lambda[r + 1] = l.y;
            out.Lambda[r + 2] = l.z;
        }
        cl_->apply_impulse(out.Lambda);
        return out;
    }

    // two unit directions along the ground: the plane frame's, once there is one
    std::pair<vec3dp, vec3dp> tangents() const
    {
        if (plane_frame_ != npos) return {t1_, t2_};
        // the axis furthest from the normal, made perpendicular to it
        value_t const ax = std::abs(n_.x), ay = std::abs(n_.y), az = std::abs(n_.z);
        vec3dp const e = (ax <= ay && ax <= az) ? e1_3dp : (ay <= az) ? e2_3dp : e3_3dp;
        value_t const en = e.x * n_.x + e.y * n_.y + e.z * n_.z;
        vec3dp const w{e.x - en * n_.x, e.y - en * n_.y, e.z - en * n_.z, 0.0};
        value_t const wn = norm3(w);
        vec3dp const a{w.x / wn, w.y / wn, w.z / wn, 0.0};
        return {a, vec3dp{n_.y * a.z - n_.z * a.y, n_.z * a.x - n_.x * a.z,
                          n_.x * a.y - n_.y * a.x, 0.0}};
    }

    closed_loop_system3dp* cl_;
    trivec3dp Pi_;
    vec3dp n_{0.0, 0.0, 1.0, 0.0};
    size_t ground_frame_;
    std::vector<contact> contacts_;
    std::vector<event> events_;
    value_t release_acceleration_{value_t(1e-6)}; // the pull per mass of its object
    size_t plane_frame_{npos};                    // what sliding contacts slide on (lazy)
    bool has_friction_{false};                    // a contact with friction exists
    vec3dp t1_{}, t2_{};          // the plane frame's x and y axes (world)
    bool hold_in_impacts_{false}; // what is down holds in an impact (set_hold_...)
    value_t bounce_threshold_{value_t(1e-2)}; // a slower rebound stays (set_bounce_...)
    value_t separation_dt_{value_t(1e-4)};    // the trial step of would_separate
    value_t separation_speed_{value_t(2e-8)}; // ... and the speed it asks for
    value_t simultaneity_{value_t(1e-6)}; // contacts landing together (set_simultaneity)
    // the relative tolerance another split of the contact forces is accepted at
    static constexpr value_t split_tol_ =
        std::max(value_t(1e-10), value_t(1e3) * std::numeric_limits<value_t>::epsilon());
};

} // namespace hd::ga::pga
