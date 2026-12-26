#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// Unilateral ground contact for PGA2DP -- a SEPARATE, ADDITIVE layer on top of
// closed_loop_system2dp, for the feet of a walking or hopping mechanism (the one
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
//     one behind; a flat segment is its two ends there, each pushing on its own. A
//     sticking contact that would have to be pulled down where it lands is stopped along
//     the ground alone, and leaves. set_hold_in_impacts() holds what is down instead, as
//     if the ground could pull for that instant;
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
//     kept by the others (the rear and the middle one of three on an edge, pushed past
//     tipping): where one pulls and none would separate alone, those that pull are let go
//     one after another until none does, and released together if all of them rise then
//     (lifting_together()).
//
// Two contact KINDS: a `point` contact is a coincidence loop (a pin: the foot may
// rotate about it), a `flat` contact is a frame loop (a weld to a fixed ground frame
// posed under the foot at its heading: a flat foot whose ankle carries a moment).
// The flat kind reports its centre of pressure, moment / normal force, and flags
// TIPPING when that leaves the foot (|cop| > half_length); the transition to a point
// contact at the edge is left to the caller (a gait decides what a tipping foot does).
// A third kind, `disc`, is a round body touching the ground at its lowest point: a
// rolling_disc loop at its centre.
//
// FRICTION: with a coefficient spec.mu a contact sticks while the ground's force lies
// inside the friction cone, abs(F_t) <= mu_static F_n, and slides outside it, its point
// held on the ground alone and the ground pulling with mu F_n against the slip. Both
// changes are events (slip, stick), located by bisection as a touchdown is. A flat
// contact and a segment know no friction: they stick.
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
// A SEGMENT contact (spec.segment, a second point end_b) is a rigid segment standing on
// the ground line -- a sole, an edge, a rod -- and the layer runs its transitions: while
// only one end is down that end is a pin; when the other end lands, or both land within
// the simultaneity window, the segment is WELDED flat at its first point, at the exact
// touchdown and inside the same impact map; a flat segment whose centre of pressure lies
// beyond one of its ends ROLLS onto a pin at that end (a lift-off of the other end); and
// a segment lifts off by the rule of every contact. Two pins on one rigid segment would
// over-constrain it -- four rows on three degrees of freedom, exactly dependent while the
// segment is level and NEARLY dependent once it tilts by a hair, where the solve returns
// enormous reactions -- so the modes never hold more than three rows.
//
// The ground is a LINE (bivec2dp), so a slope is as natural as a floor: the signed
// height of a point is the incidence wdg(P, L) (a point on the line has zero, above =
// to the left of the line's direction P0 -> P1), the landing point is project_onto(P,
// L), and the upward normal is the height's gradient. EVERY point of a mechanism that
// can reach the ground is registered as a contact -- feet, knees, the corners of a
// torso: a falling mechanism then lands on whatever touches first and lies on the
// ground, instead of sinking through it.

#include "../detail/ga_friction_solve.hpp" // hd::ga::detail::cones_admit, slip_ends
#include "../detail/ga_impact.hpp"         // hd::ga::detail::landing_rates
#include "../detail/ga_solver.hpp"         // hd::ga::matrix_rank
#include "../ga_usr_consts.hpp"            // O_2dp
#include "../ga_usr_types.hpp"             // value_t type aliases
#include "../ga_value_t.hpp"               // value_t
#include "ga_pga2dp_ops_constraints.hpp"   // closed_loop_system2dp

#include <algorithm> // std::min, std::max, std::find_if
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
// - contact_kind2dp                     -> point (a pin) / flat (a weld: the flat foot) /
//                                          disc (a rolling loop);
//                                          a SEGMENT spec (a second point) switches
//                                          between the two by itself
// - ground_contact2dp                   -> the event layer: step(), heights, reactions,
//                                          the centre of pressure, the unilateral switch;
//                                          its nested spec (which frame point touches,
//                                          of which kind) and event (a touchdown /
//                                          lift-off record) -- nested so the binding
//                                          generator leaves them with the class
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::pga {

enum class contact_kind2dp { point, flat, disc };

// what an event of a ground contact is: a touchdown (with impact), a lift-off, and for a
// contact with friction the start (slip) and the end (stick) of its sliding
enum class contact_event2dp { touchdown, lift_off, slip, stick };

class ground_contact2dp {

  public:

    struct spec {
        size_t frame{0};               // the frame carrying the contact point
        vec2dp point_b{0.0, 0.0, 1.0}; // the point in that frame's coordinates
        contact_kind2dp kind{contact_kind2dp::point};
        value_t half_length{0.0}; // flat: the foot's half length (the centre of
                                  // pressure may not leave +-half_length -- tipping)
        bool unilateral{true};    // false: a BILATERAL pin that may pull (a clamped
                                  // foot, or a held-torso statics whose pins pull by
                                  // construction) -- it lands and can be released by
                                  // hand, but the lift-off rule leaves it alone
        // a SEGMENT: the rigid segment from point_b to end_b (the same frame) standing on
        // the ground -- the layer switches it between a pin at either end and a weld at
        // point_b (see the header); `kind` and `half_length` are not used by it
        bool segment{false};
        vec2dp end_b{0.0, 0.0, 1.0};
        value_t restitution{0.0}; // 0 <= e <= 1, 0 plastic, 1 elastic: at touchdown the
                                  // ground returns e^2 of the work of the normal
                                  // impulse (Stronge) -- e times the normal velocity
                                  // for a ball or a disc --, to a contact that feels
                                  // another one's impulse e times its normal impulse
                                  // (Poisson)
        // Coulomb friction of a point contact or a disc: mu kinetic, mu_static the limit
        // of sticking (negative: mu). Infinite, the default: the contact sticks (a disc
        // rolls) whatever pulls along the ground. It acts
        // during a touchdown's impact too
        value_t mu{std::numeric_limits<value_t>::infinity()};
        value_t mu_static{-1.0};
        // a disc: its radius about point_b, its centre; it touches the ground at its
        // lowest point and rolls
        value_t radius{0.0};
    };

    struct event {
        value_t t{};                  // simulation time of the event
        size_t contact{};             // which contact
        bool touchdown{};             // true: touchdown (with impact), false: lift-off
        vec2dp point{};               // the world point it happened at
        std::vector<value_t> impulse; // touchdown: the impact map's Lambda (all rows)
        size_t end{0}; // a segment: the end it happened at (0 = point_b, 1 = end_b)
        // the four kinds; `touchdown` above is true for the first only, so a reader that
        // knows touchdowns and lift-offs alone has to skip slip and stick
        contact_event2dp kind{contact_event2dp::touchdown};
    };

    // the ground line and the tree frame the contacts are anchored to (the world root)
    ground_contact2dp(closed_loop_system2dp& cl, bivec2dp const& ground,
                      size_t ground_frame = 0) :
        cl_{&cl}, L_{unitize(ground)}, ground_frame_{ground_frame}
    {
        // the upward normal is the gradient of the height, which is linear in P
        n_ = vec2dp{height_of(vec2dp{1.0, 0.0, 0.0}), height_of(vec2dp{0.0, 1.0, 0.0}),
                    0.0};
        value_t const nn = std::sqrt(n_.x * n_.x + n_.y * n_.y);
        n_ = vec2dp{n_.x / nn, n_.y / nn, 0.0};
    }

    // A COPY OF THE LAYER, ATTACHED TO A COPY OF ITS SYSTEM -- a forecast run on a copied
    // state. The layer acts through a pointer to its system, so a plain copy would keep
    // stepping the ORIGINAL; that is why the plain copy is not public. `cl` must be a
    // copy of the system this layer was built on: the contacts' loop constraints and
    // ground frames live there, by index (a system with a different loop count is
    // refused). Functions registered on the system are copied as they are, so one that
    // captured the original system by reference still reads the original.
    ground_contact2dp(ground_contact2dp const& other, closed_loop_system2dp& cl) :
        ground_contact2dp(other)
    {
        if (cl.loop_count() != other.cl_->loop_count())
            throw std::invalid_argument(
                "ground_contact2dp: the system is not a copy of the layer's system");
        cl_ = &cl;
    }
    ground_contact2dp& operator=(ground_contact2dp const&) = delete;

    // the ground line through two points; ABOVE the ground is to the left of P0 -> P1
    // (a floor: P0 = (0, y0), P1 = (1, y0))
    static bivec2dp ground_line(vec2dp const& P0, vec2dp const& P1)
    {
        return unitize(wdg(P0, P1));
    }

    // signed height of a world point above the ground: the incidence of the point
    // with the line (zero on it, positive above)
    value_t height(vec2dp const& P_world) const { return height_of(unitize(P_world)); }

    vec2dp const& normal() const { return n_; } // the upward unit normal
    bivec2dp const& ground() const { return L_; }

    // register a contact (its loop constraints are added to the system, inactive);
    // returns the contact index
    size_t add(spec const& sp)
    {
        if (!(sp.restitution >= 0.0 && sp.restitution <= 1.0))
            throw std::invalid_argument(
                "ground_contact2dp::add: the restitution must lie "
                "in [0, 1], 0 plastic, 1 elastic");
        bool const friction = sp.mu < std::numeric_limits<value_t>::infinity();
        bool const disc = sp.kind == contact_kind2dp::disc && !sp.segment;
        if (!(sp.mu >= 0.0))
            throw std::invalid_argument(
                "ground_contact2dp::add: the friction coefficient must not be negative");
        if (friction && (sp.kind == contact_kind2dp::flat || sp.segment))
            throw std::invalid_argument("ground_contact2dp::add: friction is not modeled "
                                        "for a flat contact or a segment");
        if (disc && !(sp.radius > 0.0))
            throw std::invalid_argument(
                "ground_contact2dp::add: a disc needs a positive radius");
        if (friction && sp.mu_static >= 0.0 && sp.mu_static < sp.mu)
            throw std::invalid_argument("ground_contact2dp::add: the static friction "
                                        "coefficient must not be below the kinetic one");
        contact c;
        c.spec = sp;
        if (friction && !(c.spec.mu_static >= 0.0)) c.spec.mu_static = sp.mu;
        vec2dp const P = point_world(sp.frame, sp.point_b);
        c.pin = cl_->add_loop_constraint(loop_constraint2dp{
            sp.frame, sp.point_b, ground_frame_, P, constraint2dp::coincidence});
        cl_->set_loop_active(c.pin, false);
        if (sp.segment) c.spec.kind = contact_kind2dp::point; // its state, not a choice
        if (sp.kind == contact_kind2dp::flat || sp.segment) {
            std::string const name = "ground_contact_" + std::to_string(contacts_.size());
            cl_->add_frame(static_frame2dp(name, P, 0.0), ground_frame_);
            c.ground = cl_->index_of(name);
            c.weld = cl_->add_loop_constraint(loop_constraint2dp{
                sp.frame, sp.point_b, c.ground, O_2dp, constraint2dp::frame});
            cl_->set_loop_active(c.weld, false);
        }
        if (disc) {
            // its sticking state: it rolls (its pin, above, is never engaged)
            c.roll = cl_->add_loop_constraint(
                loop_constraint2dp{sp.frame, sp.point_b, line_frame(), O_2dp,
                                   constraint2dp::rolling_disc, sp.radius});
            cl_->set_loop_active(c.roll, false);
        }
        if (friction) {
            // its sliding state: the point (a disc's lowest point) on the ground line,
            // friction against the slip
            c.slide = cl_->add_loop_constraint(loop_constraint2dp{
                sp.frame, sp.point_b, line_frame(), O_2dp, constraint2dp::on_line,
                disc ? sp.radius : value_t(0.0)});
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
                    "ground_contact2dp::step: more than 4096 contact events in "
                    "one step -- an event that re-fires without "
                    "the clock moving");
            // friction: which contacts at rest stick and which start to slide now; each
            // sliding one keeps its direction over the interval
            bool const friction = has_friction_;
            std::vector<slip_start> starts;
            if (friction) {
                settle_all();
                starts = hold_slips();
            }
            closed_loop_system2dp const before = *cl_;
            // the points that may touch down: an inactive contact's point; a segment's
            // two ends while it is off the ground, its free end while one end is pinned
            std::vector<landing> cand;
            for (size_t c = 0; c < contacts_.size(); ++c) {
                contact const& k = contacts_[c];
                if (!k.active) {
                    cand.push_back({c, 0});
                    if (k.spec.segment) cand.push_back({c, 1});
                }
                else if (k.spec.segment && k.pinned_end >= 0)
                    cand.push_back({c, size_t(1 - k.pinned_end)});
            }
            std::vector<value_t> h0(cand.size());
            for (size_t i = 0; i < cand.size(); ++i)
                h0[i] = height(end_point(cand[i].idx, cand[i].end));
            cl_->step(remaining);
            // which of them are through the ground at the end of the interval, read
            // before the search moves the system
            std::vector<char> below(cand.size());
            for (size_t i = 0; i < cand.size(); ++i)
                below[i] = sunk(cand[i].idx, cand[i].end);
            // and the friction changes at the end
            friction_change change;
            if (friction) change = friction_changes(starts, lam_end);
            // the first point that crossed the ground downward in this interval
            size_t hit = cand.size();
            value_t tau = remaining;
            bool searched = false;
            std::vector<value_t> t_cross(cand.size(), value_t(-1.0));
            for (size_t i = 0; i < cand.size(); ++i) {
                // (h0 >= -1e-9: a foot released at the ground line sits at a height
                // of round-off size, possibly negative; it must still be able to land)
                if (h0[i] < -1e-9 || !below[i]) continue;
                // bisection on tau in (0, remaining]: not crossed at 0, crossed at
                // remaining. Each trial steps THE SYSTEM ITSELF from the pre-event
                // state, so a law registered on it that reads it through a captured
                // reference sees the state being stepped. (Until 2026-10-27 the trials
                // stepped copies, whose laws still read this system -- at the END of
                // the interval: the touchdown was located under a frozen law.)
                value_t lo = 0.0, hi = remaining;
                searched = true;
                try {
                    for (int j = 0; j < 60 && hi - lo > tol; ++j) {
                        value_t const mid = 0.5 * (lo + hi);
                        *cl_ = before;
                        cl_->step(mid);
                        if (sunk(cand[i].idx, cand[i].end)) hi = mid;
                        else lo = mid;
                    }
                }
                catch (...) {
                    *cl_ = before; // a failed trial leaves the step's starting state
                    throw;
                }
                t_cross[i] = hi;
                if (hi < tau) {
                    tau = hi;
                    hit = i;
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
                    if (hit == cand.size() || hi < tau) {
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
                if (hit == cand.size() || hi < tau) {
                    if (!stopping.empty()) {
                        end_slow_slips(stopping, tol);
                        stick(stopping);
                    }
                    remaining -= hi;
                    if (!(remaining > 0.0)) settle_all();
                    continue;
                }
            }
            if (hit == cand.size()) {
                // no event: the whole interval is done (re-stepped if a search moved it)
                if (searched) {
                    *cl_ = before;
                    cl_->step(remaining);
                }
                // the friction test's solve is the lift-off rule's: the same state and
                // the same configuration (a re-step after a search solves again)
                end_current = friction && !searched && !lam_end.empty();
                break;
            }
            // every point crossing within the simultaneity window of the first lands
            // with it (a negative window: the first one alone)
            std::vector<landing> lands{cand[hit]};
            for (size_t i = 0; i < cand.size(); ++i)
                if (i != hit && t_cross[i] >= 0.0 && t_cross[i] <= tau + simultaneity_)
                    lands.push_back(cand[i]);
            *cl_ = before;
            cl_->step(tau);
            touchdown(lands);
            remaining -= tau;
        }
        // lift-off: an active contact whose normal reaction pulls is released; a flat
        // segment whose centre of pressure lies beyond an end rolls onto that end
        //
        // THE ROLL IS INDEPENDENT OF `unilateral`, and the release below is not. That is
        // deliberate: `unilateral` says whether the ground may PULL at this contact, i.e.
        // whether the lift-off rule applies to it, while a segment's pin-or-weld is the
        // segment's own kinematic state -- the thing that makes it a segment rather than
        // two pins. A caller that switches a segment to bilateral for a while (to keep a
        // contact from vanishing while its load goes to zero) therefore still gets the
        // roll when the centre of pressure leaves an end, which is what keeps the
        // constraint set consistent with where the load actually is. If a segment must
        // stay welded flat regardless, do not model it as a contact: weld it with a
        // `frame` loop closure, which has no rules of its own.
        if (has_friction_) release_held_slips();
        if (end_current) read_reactions(lam_end);
        else read_reactions();
        bool rolled = false, released = false, held_down = false;
        for (size_t c = 0; c < contacts_.size(); ++c) {
            // (whatever the sign of the TOTAL normal force: a segment lifted at one end
            // and pressed at the other pulls in total and must still roll -- measured, a
            // sole at N -4.5 N, one end -9.7 N, stayed welded when this required N > 0)
            if (contacts_[c].active && contacts_[c].spec.segment &&
                contacts_[c].spec.kind == contact_kind2dp::flat && roll_if_beyond(c)) {
                rolled = true;
                continue; // its reaction is re-read below before anything else acts
            }
            if (!pulled(c)) continue;
            if (would_separate(c)) {
                release(c);
                released = true;
            }
            else held_down = true;
        }
        if (rolled) read_reactions();
        else if (held_down && !released)
            for (size_t const c : lifting_together())
                release(c);
    }

    // switch an ACTIVE contact's kind at run time (a pin becoming a flat foot when the
    // other leg lifts, and back): flat engages the weld with the impact map (the
    // foot's angular velocity is absorbed), point drops the angular row
    void set_kind(size_t idx, contact_kind2dp kind)
    {
        contact& c = contacts_[idx];
        if (c.spec.segment)
            throw std::invalid_argument("ground_contact2dp::set_kind: a segment's kind "
                                        "follows its contact state");
        if (c.roll != npos || kind == contact_kind2dp::disc)
            throw std::invalid_argument("ground_contact2dp::set_kind: a disc is made by "
                                        "add() and keeps its kind");
        if (c.slide != npos && kind == contact_kind2dp::flat)
            throw std::invalid_argument("ground_contact2dp::set_kind: friction is not "
                                        "modeled for a flat contact");
        if (c.weld == npos && kind == contact_kind2dp::flat) {
            // a point contact promoted to flat: create its weld on demand
            std::string const name = "ground_contact_" + std::to_string(idx);
            cl_->add_frame(static_frame2dp(name, contact_point(idx), 0.0), ground_frame_);
            c.ground = cl_->index_of(name);
            c.weld = cl_->add_loop_constraint(loop_constraint2dp{
                c.spec.frame, c.spec.point_b, c.ground, O_2dp, constraint2dp::frame});
            cl_->set_loop_active(c.weld, false);
        }
        c.spec.kind = kind;
        if (!c.active) return;
        if (kind == contact_kind2dp::flat) {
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
        if (settle) settle_all(true);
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
        c.moment = 0.0;
        size_t const end = (c.spec.segment && c.pinned_end == 1) ? 1 : 0;
        events_.push_back({cl_->system().time(),
                           idx,
                           false,
                           contact_point(idx),
                           {},
                           end,
                           contact_event2dp::lift_off});
        if (c.spec.segment) {
            c.pinned_end = -1;
            c.spec.kind = contact_kind2dp::point;
        }
    }

    // --- queries ---------------------------------------------------------------

    size_t count() const { return contacts_.size(); }
    bool active(size_t idx) const { return contacts_[idx].active; }
    // a contact with friction: whether it slides (on its on_line loop) or sticks
    bool sliding(size_t idx) const { return contacts_[idx].sliding; }
    contact_kind2dp kind(size_t idx) const { return contacts_[idx].spec.kind; }
    // the contact's point in the world: point_b -- for a segment the pinned end (point_b
    // while flat or off the ground), for a disc its lowest point -- where its reaction
    // acts
    vec2dp contact_point(size_t idx) const
    {
        auto const& c = contacts_[idx];
        if (c.roll != npos) return end_point(idx, 0);
        return point_world(c.spec.frame, (c.spec.segment && c.pinned_end == 1)
                                             ? c.spec.end_b
                                             : c.spec.point_b);
    }
    // a segment's end in the world (0 = point_b, 1 = end_b; any contact's end 0 is its
    // point), and the end it is pinned at (-1: off the ground, or flat)
    vec2dp end_point(size_t idx, size_t end) const
    {
        auto const& s = contacts_[idx].spec;
        vec2dp const P =
            point_world(s.frame, (s.segment && end == 1) ? s.end_b : s.point_b);
        if (contacts_[idx].roll == npos) return P;
        return vec2dp{P.x - s.radius * n_.x, P.y - s.radius * n_.y, 1.0};
    }
    int pinned_end(size_t idx) const { return contacts_[idx].pinned_end; }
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
    vec2dp force(size_t idx) const { return contacts_[idx].force; }
    value_t normal_force(size_t idx) const { return contacts_[idx].normal_force; }
    value_t moment(size_t idx) const { return contacts_[idx].moment; }

    // flat: the centre of pressure along the foot, moment / normal force (0 when the
    // foot is unloaded), and whether it has left the foot
    value_t cop(size_t idx) const
    {
        auto const& c = contacts_[idx];
        return (c.normal_force > 0.0) ? c.moment / c.normal_force : 0.0;
    }
    bool tipping(size_t idx) const
    {
        auto const& c = contacts_[idx];
        // (a segment does not tip: it rolls onto its end by itself)
        return c.active && !c.spec.segment && c.spec.kind == contact_kind2dp::flat &&
               std::abs(cop(idx)) > c.spec.half_length;
    }

    // The net wrench the ground exerts, summed over the ACTIVE contacts: each
    // contact's force line wdg(P_i, f_i), plus -- for a flat foot -- its ankle
    // couple. A couple is the weight-zero bivector m*e12: its moment is m about
    // EVERY point, which is what makes it addable to a force line without a
    // reference point. The sum is ONE bivector carrying both resultants, the force
    // as its weight (att) and the moment as its bulk, so a caller needs no separate
    // force and torque accumulator. A null bivector while nothing touches.
    bivec2dp reaction_wrench() const
    {
        bivec2dp W{};
        for (size_t i = 0; i < contacts_.size(); ++i) {
            if (!contacts_[i].active) continue;
            W += wdg(contact_point(i), contacts_[i].force) +
                 bivec2dp{0.0, 0.0, contacts_[i].moment};
        }
        return W;
    }

    // The zero-moment point: the point of the ground about which the net ground
    // reaction exerts no moment. IN THE PLANE a wrench simply IS its line of action
    // -- the moment about a point has the single component e12, so killing it is the
    // entire condition -- and the ZMP is therefore the MEET of that line with the
    // ground:
    //
    //     ZMP = rwdg(reaction_wrench(), ground())
    //
    // No moment balance is solved and no coordinate frame is chosen; it is exact for
    // an arbitrarily slanted resultant and on a SLOPE, since ground() is whatever
    // line was built. Tedrake's centre-of-pressure formula sum(p_i N_i)/sum(N_i) is
    // its special case for point contacts on level ground, with or without friction: a
    // tangential force runs along the ground, so it has no moment about a point of it.
    // On a slope that formula, written with world positions and vertical force
    // components, is exact only without friction.
    //
    // The 3D header carries the SAME expression, though it earns it differently:
    // there the definition weakens to "no TANGENTIAL moment", and the meet tracks
    // that by annihilating the couple along the ground normal -- see its zmp().
    //
    // Returned unitized (w == 1) whenever the ground carries load. With no net
    // normal load the reaction line is parallel to the ground and the honest answer
    // is the point at infinity where they meet, so the raw meet is returned with
    // w == 0 -- test .z before using .x/.y.
    vec2dp zmp() const
    {
        vec2dp const X = rwdg(reaction_wrench(), L_);
        return (std::abs(X.z) > eps) ? unitize(X) : X;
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
    // (closed_loop_system2dp::object_mass()). Small, it leaves the decision to the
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
    // (a disc rolls on its rolling loop instead of the pin)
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
    // Every active loop of the system holds its own block of rows, a contact's or not: a
    // distance loop holds one, so the offset is advanced by the loop's own row count
    // (until 2026-10-27 every loop counted as a pin or a weld, and a distance loop
    // registered before a contact shifted its reading by a row -- the pin's x read as y).
    void read_reactions(std::vector<value_t> const& lam)
    {
        size_t r = 0;
        for (size_t k = 0; k < cl_->loop_count(); ++k) {
            if (!cl_->loop_active(k)) continue;
            bool const weld = cl_->loop(k).type == constraint2dp::frame;
            size_t const rows = closed_loop_system2dp::rows_of(cl_->loop(k));
            for (auto& c : contacts_) {
                if (k == c.slide || k == c.roll) {
                    // sliding: the normal force -lambda n and friction against the slip
                    // along the ground t; rolling: -(lambda_t, lambda_n)
                    value_t const l = lam[k == c.slide ? r : r + 1];
                    value_t const f =
                        (k == c.slide) ? -friction(c, l) * cl_->slip_sign(k) : -lam[r];
                    c.force = vec2dp{-l * n_.x + f * n_.y, -l * n_.y - f * n_.x, 0.0};
                    c.normal_force = -l;
                    c.moment = 0.0;
                    continue;
                }
                if (k != c.pin && k != c.weld) continue;
                c.force = vec2dp{-lam[r], -lam[r + 1], 0.0}; // -lambda: on the foot
                c.normal_force = c.force.x * n_.x + c.force.y * n_.y;
                c.moment = weld ? -lam[r + 2] : 0.0;
            }
            r += rows;
        }
    }

  private:

    // the plain copy still points at the original system: reached only through the
    // re-attaching copy above
    ground_contact2dp(ground_contact2dp const&) = default;

    static constexpr size_t npos = size_t(-1);

    struct contact {
        // the type qualified: named `spec` unqualified, the member would change what
        // `spec` means inside contact (ill-formed, no diagnostic required; GCC warns)
        ground_contact2dp::spec spec;
        size_t pin{npos};    // the coincidence loop
        size_t weld{npos};   // the frame loop (flat), npos if none yet
        size_t ground{npos}; // the fixed ground frame of the weld
        size_t slide{npos};  // the on_line loop of a contact with friction, npos if none
        size_t roll{npos};   // a disc's rolling loop (its sticking state)
        bool active{false};
        bool sliding{false};    // active with friction: on the slide loop, not the pin
        bool unsettled{false};  // sticks beyond its cone, as sliding is no answer either
        value_t slip_hint{0.0}; // the sign it slides with, or starts to slide with
        vec2dp force{};
        value_t normal_force{0.0};
        value_t moment{0.0};
        int pinned_end{-1}; // a segment: the end its pin holds (-1: off, or flat)
    };
    // a point that may touch down: the contact, and (a segment) which end
    struct landing {
        size_t idx{0};
        size_t end{0};
    };

    // the ground pulls at the contact, by more than the threshold, and may not
    bool pulled(size_t idx) const
    {
        contact const& c = contacts_[idx];
        return c.active && c.spec.unilateral && c.normal_force < 0.0 &&
               c.normal_force < -release_threshold(idx);
    }

    // how fast the contact points leave the ground after a short trial step without their
    // constraints. A trial ON THE SYSTEM, which is restored afterwards -- as in step()'s
    // search, so that a law reading the system through a captured reference sees the
    // trial's state, not a frozen one. (The speed, not the height gained: a resting
    // point's height carries the rounding of its coordinates, its speed next to none.)
    std::vector<value_t> speeds_up(std::vector<size_t> const& idxs)
    {
        closed_loop_system2dp const saved = *cl_;
        // the point that must rise: the contact's; a pinned segment's pinned end; a flat
        // segment's SLOWER end (lifting one end only is a roll, not a lift-off)
        auto speed = [&](size_t idx) {
            contact const& c = contacts_[idx];
            if (!c.spec.segment) return rise(idx, 0);
            if (c.pinned_end >= 0) return rise(idx, size_t(c.pinned_end));
            return std::min(rise(idx, 0), rise(idx, 1));
        };
        try {
            for (size_t const idx : idxs)
                deactivate(contacts_[idx]);
            cl_->step(separation_dt_);
            std::vector<value_t> v;
            for (size_t const idx : idxs)
                v.push_back(speed(idx));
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
    // Two contacts can hold a body down between them, each kept by the other; and their
    // forces do not say which ones leave, since the division of the ground's force among
    // the contacts of one body is open (three points on an edge pushed past tipping: the
    // rear one pulls, the middle one seems to push, and both leave). So the one that
    // pulls most is let go, the forces are solved again without it, and so on until none
    // pulls. Those let go leave, if all of them rise in a trial step; one that does not
    // is held again, for good, and the search goes on. A contact that pushes once the
    // others are gone is never let go: a loaded foot stays down, whatever the other one
    // does.
    std::vector<size_t> lifting_together()
    {
        closed_loop_system2dp const saved = *cl_;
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

    // A flat segment rolls onto one end when the other end PULLS. The weld's reaction --
    // normal force N and moment m about point_b -- is the same as two normal forces at
    // the ends,
    //
    //     F_B = m / s_B,    F_A = N - F_B,
    //
    // s_B the segment's extent along the ground tangent t = (n.y, -n.x) (the direction in
    // which a force line through point_b + s t carries the moment s N about point_b, so
    // cop() = m / N is that s). An end pulling by more than release_threshold() lets go
    // while the other end still pushes: the weld goes, the pin holds the pushing end
    // where it is (a subset of the weld's rows, which the velocities already satisfy --
    // no impact), and the lifted end's lift-off is recorded. The total N may be a pull
    // (lifted at one end, pressed at the other). Both ends pulling is not a roll: the
    // whole segment leaves by the lift-off rule. Returns whether it rolled.
    bool roll_if_beyond(size_t idx)
    {
        contact const& c = contacts_[idx];
        value_t const sB = extent(idx);
        if (std::abs(sB) < 1e-9) return false; // a segment standing on end has no lever
        value_t const F_B = c.moment / sB, F_A = c.normal_force - F_B;
        if (!(std::min(F_A, F_B) < 0.0)) return false;
        value_t const pull = release_threshold(idx);
        bool const A_lifts = F_A < -pull, B_lifts = F_B < -pull;
        if (A_lifts == B_lifts) return false;
        roll_onto(idx, A_lifts ? 1 : 0); // onto B, onto A
        return true;
    }
    // a flat segment onto the pin at its end pe, the other end's lift-off recorded
    void roll_onto(size_t idx, size_t pe)
    {
        contact& c = contacts_[idx];
        size_t const other = 1 - pe;
        cl_->set_loop_active(c.weld, false);
        cl_->set_loop_anchors(c.pin, pe == 1 ? c.spec.end_b : c.spec.point_b,
                              unitize(project_onto(end_point(idx, pe), L_)));
        cl_->set_loop_active(c.pin, true);
        c.spec.kind = contact_kind2dp::point;
        c.pinned_end = int(pe);
        c.moment = 0.0;
        events_.push_back({cl_->system().time(),
                           idx,
                           false,
                           end_point(idx, other),
                           {},
                           other,
                           contact_event2dp::lift_off});
    }

    // a segment's extent s_B along the ground tangent t = (n.y, -n.x), from point_b to
    // end_b
    value_t extent(size_t idx) const
    {
        vec2dp const A = end_point(idx, 0), B = end_point(idx, 1);
        return (B.x - A.x) * n_.y - (B.y - A.y) * n_.x;
    }
    // a segment down on both ends (not one standing on end, which has no lever)
    bool two_ends(size_t idx) const
    {
        contact const& c = contacts_[idx];
        return c.active && c.spec.segment && c.pinned_end < 0 &&
               std::abs(extent(idx)) >= value_t(1e-9);
    }

    // --- friction: the stick and slip states of a point contact or a disc --------------
    //
    // As in ground_contact3dp; a sliding direction is a sign here, along the ground's
    // direction t = (n.y, -n.x), the line frame's x axis.

    // the tangential part of a contact's reaction, from the last reactions read
    value_t tangential_force(contact const& c) const
    {
        return c.force.x * n_.y - c.force.y * n_.x;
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
        value_t const t = std::abs(tangential_force(c));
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
            if (c.active) size = std::max(size, std::hypot(c.force.x, c.force.y));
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
        // the generalized force of a (x, y) on the rows r and r + 1
        auto on_rows = [&W, n](size_t r, value_t x, value_t y) {
            std::vector<value_t> q(n);
            for (size_t k = 0; k < n; ++k)
                q[k] = x * W[r * n + k] + y * W[(r + 1) * n + k];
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
        std::vector<std::vector<value_t>> free, pushes;
        std::vector<hd::ga::detail::force_cone<value_t>> cones;
        size_t r = 0;
        for (size_t k = 0; k < cl_->loop_count(); ++k) {
            if (!cl_->loop_active(k)) continue;
            size_t const rows = closed_loop_system2dp::rows_of(cl_->loop(k));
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
                auto const normal = rolls ? row(r + 1) : on_rows(r, n_.x, n_.y);
                auto const along = rolls ? row(r) : on_rows(r, n_.y, -n_.x);
                bool const rubs = c->slide != npos, pulls = !(c->normal_force > 0.0);
                if (!rubs) free.push_back(along);
                if (!c->spec.unilateral || pulls) free.push_back(normal);
                if (rubs && (!c->spec.unilateral || !pulls))
                    cones.push_back({normal, {along}, c->spec.mu_static});
                else if (!rubs && !pulls) pushes.push_back(normal);
                used = 2;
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
        value_t dir{0.0};
        bool rest{false};
    };
    // The sliding contacts at an interval's start, each held at its direction over the
    // interval: a slip that ends then crosses zero, where a sign read from the velocity
    // would flip inside the integrator's stages.
    std::vector<slip_start> hold_slips()
    {
        std::vector<slip_start> d(contacts_.size());
        for (size_t i = 0; i < contacts_.size(); ++i) {
            contact& c = contacts_[i];
            if (!c.active || !c.sliding) continue;
            c.slip_hint = cl_->slip_sign(c.slide);
            d[i] = {c.slip_hint, cl_->slip_at_rest(c.slide)};
            cl_->set_loop_friction(c.slide, c.spec.mu, c.slip_hint, true);
        }
        return d;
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
            value_t const v = cl_->slip_velocity(contacts_[i].slide) * starts[i].dir;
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
        for (size_t i = 0; i < contacts_.size(); ++i) {
            contact const& c = contacts_[i];
            if (!c.active || !c.sliding) continue;
            bool const rest = cl_->slip_at_rest(c.slide);
            s.idx.push_back(i);
            loops.push_back(c.slide);
            s.ends.push_back(
                {.v = {rest ? value_t(0.0) : cl_->slip_velocity(c.slide), value_t(0.0)},
                 .mu = c.spec.mu,
                 .mu_rest = rest ? c.spec.mu_static : c.spec.mu,
                 .dir = {cl_->slip_sign(c.slide), value_t(0.0)},
                 .fixed = true});
        }
        s.response = cl_->slip_response(loops);
        return s;
    }

    // The contacts idxs, at rest and set sliding: which of them get going under the
    // present forces and which way, found for all of them together, since contacts on one
    // body turn each other's slips. The others stick again.
    bool start_slips(std::vector<size_t> const& idxs)
    {
        slip_set s = sliding_contacts();
        for (size_t i = 0; i < s.idx.size(); ++i)
            s.ends[i].fixed = std::find(idxs.begin(), idxs.end(), s.idx[i]) == idxs.end();
        bool const found = hd::ga::detail::slip_ends(s.response, s.ends, value_t(1.0));
        for (size_t i = 0; i < s.idx.size(); ++i) {
            if (s.ends[i].fixed) continue;
            if (s.ends[i].slides) set_sliding(s.idx[i], s.ends[i].dir[0]);
            else set_sticking(s.idx[i]);
        }
        return found;
    }

    // Add to the contacts whose slips end now those slower than friction can change
    // within the search's resolution tol: they have ended too. Two that end each other's
    // in turn do so in ever shorter times, which the search cannot separate.
    void end_slow_slips(std::vector<size_t>& stopping, value_t tol)
    {
        size_t sliding = 0;
        for (auto const& c : contacts_)
            sliding += (c.active && c.sliding) ? 1 : 0;
        if (sliding <= stopping.size()) return;
        slip_set s = sliding_contacts();
        size_t const k = s.idx.size();
        hd::ga::detail::slip_ends(s.response, s.ends, value_t(1.0));
        for (size_t i = 0; i < k; ++i) {
            value_t const drag = std::abs(s.response.D[i * k + i]) *
                                 contacts_[s.idx[i]].spec.mu * s.ends[i].N;
            if (std::abs(cl_->slip_velocity(contacts_[s.idx[i]].slide)) <= drag * tol &&
                std::find(stopping.begin(), stopping.end(), s.idx[i]) == stopping.end())
                stopping.push_back(s.idx[i]);
        }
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
                if (!contacts_[i].sliding ||
                    cl_->slip_rate(contacts_[i].slide) * contacts_[i].slip_hint > 0.0)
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
    // others then push the other way sticks again. While contacts are being placed one by
    // one (engage()), a slip that the next one undoes at the same time is no event.
    void settle_all(bool placing = false)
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
        if (rest.empty()) return;
        for (size_t const i : rest)
            if (contacts_[i].sliding) set_sticking(i);
        bool slides = false;
        for (auto const& c : contacts_)
            slides = slides || (c.active && c.sliding);
        std::vector<value_t> lam;
        if (slides) cl_->sync_accelerations(&lam);
        else cl_->joint_accelerations(&lam);
        if (!overloaded(lam, split_tol_).empty()) {
            // which of them get going, and which way, is one question for all of them
            for (size_t const i : rest)
                set_sliding(i, -tangential_force(contacts_[i]));
            hold_unsettled(rest, start_slips(rest));
        }
        for (size_t k = 0; k < rest.size(); ++k) {
            size_t const i = rest[k];
            if (contacts_[i].sliding == (slid[k] != 0)) continue;
            if (placing && slid[k] && undo_slip(i)) continue;
            record(i, slid[k] ? contact_event2dp::stick : contact_event2dp::slip);
        }
    }

    // a contact set on the ground where its point is, for engage(); returns whether the
    // cones have to decide if it stays there
    bool place(size_t idx)
    {
        contact& c = contacts_[idx];
        if (c.spec.segment) {
            // both ends on the ground: flat, welded at point_b; otherwise a pin at the
            // lower end
            value_t const h_0 = height(end_point(idx, 0)),
                          h_1 = height(end_point(idx, 1));
            if (std::abs(h_0) < 1e-6 && std::abs(h_1) < 1e-6) {
                vec2dp const at = unitize(project_onto(end_point(idx, 0), L_));
                pose_ground_frame(idx, at);
                cl_->set_loop_active(c.weld, true);
                c.spec.kind = contact_kind2dp::flat;
                c.pinned_end = -1;
                c.active = true;
                events_.push_back({cl_->system().time(),
                                   idx,
                                   true,
                                   at,
                                   {},
                                   0,
                                   contact_event2dp::touchdown});
            }
            else {
                size_t const e = (h_1 < h_0) ? 1 : 0;
                vec2dp const at = unitize(project_onto(end_point(idx, e), L_));
                cl_->set_loop_anchors(c.pin, e == 1 ? c.spec.end_b : c.spec.point_b, at);
                cl_->set_loop_active(c.pin, true);
                c.pinned_end = int(e);
                c.active = true;
                events_.push_back({cl_->system().time(),
                                   idx,
                                   true,
                                   at,
                                   {},
                                   e,
                                   contact_event2dp::touchdown});
            }
            return false;
        }
        vec2dp const at = unitize(project_onto(contact_point(idx), L_));
        hold(idx, at);
        c.active = true;
        events_.push_back(
            {cl_->system().time(), idx, true, at, {}, 0, contact_event2dp::touchdown});
        if (c.slide != npos) {
            // with friction a point moving along the ground engages sliding; for those at
            // rest the cones decide, anew with every contact engaged
            vec2dp const v =
                cl_->system().point_velocity(contact_point(idx), c.spec.frame);
            value_t const vt = v.x * n_.y - v.y * n_.x;
            value_t const vv = std::sqrt(v.x * v.x + v.y * v.y);
            if (std::abs(vt) > value_t(1e-12) * (value_t(1.0) + vv)) {
                set_sliding(idx, vt);
                record(idx, contact_event2dp::slip);
            }
            else return true;
        }
        return false;
    }

    // a contact with friction onto its slide loop (dir: the way it goes), or back onto
    // what it sticks with, where it is
    void set_sliding(size_t idx, value_t dir)
    {
        contact& c = contacts_[idx];
        c.slip_hint = value_t(signum(dir));
        cl_->set_loop_active(c.pin, false);
        if (c.roll != npos) cl_->set_loop_active(c.roll, false);
        cl_->set_loop_friction(c.slide, c.spec.mu, c.slip_hint);
        cl_->set_loop_active(c.slide, true);
        c.sliding = true;
    }
    void set_sticking(size_t idx)
    {
        cl_->set_loop_active(contacts_[idx].slide, false);
        hold(idx, unitize(project_onto(contact_point(idx), L_)));
        contacts_[idx].sliding = false;
    }
    void record(size_t idx, contact_event2dp kind)
    {
        events_.push_back(
            {cl_->system().time(), idx, false, contact_point(idx), {}, 0, kind});
    }

    // drop contact idx's last event if it is a slip at the present time
    bool undo_slip(size_t idx)
    {
        for (size_t e = events_.size(); e-- > 0;) {
            if (events_[e].contact != idx) continue;
            if (events_[e].kind != contact_event2dp::slip ||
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
            record(i, contact_event2dp::stick);
    }

    // the frame the sliding and rolling contacts move on: on the ground line, its x axis
    // along it and its y axis the upward normal; made once, when first needed
    size_t line_frame()
    {
        if (line_frame_ != npos) return line_frame_;
        std::string const name = "ground_contact_line";
        cl_->add_frame(static_frame2dp(name, unitize(project_onto(O_2dp, L_)),
                                       std::atan2(-n_.x, n_.y)),
                       ground_frame_);
        line_frame_ = cl_->index_of(name);
        return line_frame_;
    }

    // a contact's sticking state (not a segment's), switched on at its landing point: the
    // weld (flat), the rolling loop (a disc), or the pin anchored there
    void hold(size_t idx, vec2dp const& at)
    {
        contact const& c = contacts_[idx];
        if (c.spec.kind == contact_kind2dp::flat) {
            pose_ground_frame(idx, at);
            cl_->set_loop_active(c.weld, true);
        }
        else if (c.roll != npos) cl_->set_loop_active(c.roll, true);
        else {
            cl_->set_loop_anchors(c.pin, c.spec.point_b, at);
            cl_->set_loop_active(c.pin, true);
        }
    }
    // the loop that holds a contact while it sticks
    size_t holding_loop(contact const& c) const
    {
        if (c.spec.kind == contact_kind2dp::flat) return c.weld;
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
                hold(i, unitize(project_onto(contact_point(i), L_)));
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

    value_t height_of(vec2dp const& P) const { return -value_t(wdg(P, L_)); }
    // how fast an end of a contact rises
    value_t rise(size_t idx, size_t end) const
    {
        return height_of(
            cl_->system().point_velocity(end_point(idx, end), contacts_[idx].spec.frame));
    }
    // whether an end of a contact is through the ground: below it, and on its way down
    // unless it is deeper than a contact on the ground may sit. One that an impact let go
    // starts a rounding below the ground, and where it rises slowly it stays there for a
    // while: it has not landed again
    bool sunk(size_t idx, size_t end) const
    {
        value_t const h = height(end_point(idx, end));
        return h < 0.0 && (h < value_t(-1e-9) || rise(idx, end) < 0.0);
    }

    vec2dp point_world(size_t frame, vec2dp const& point_b) const
    {
        return unitize(move2dp(point_b, cl_->system().get_pos_trafo(frame, 0)));
    }

    // the weld's ground frame: at the landing point, with the contact frame's heading
    // (so the weld engages without a jump)
    void pose_ground_frame(size_t idx, vec2dp const& at)
    {
        contact const& c = contacts_[idx];
        auto M = cl_->system().get_pos_trafo(c.spec.frame, 0);
        if (value_t(gr3(M)) < 0.0) M = -M; // the near sheet of the double cover
        cl_->system().set_pose(c.ground, at, 2.0 * rlog(M).z);
    }

    // touchdown of the contacts idxs at the current state (their points on or just below
    // the ground; one landing within the simultaneity window may still sit above it by
    // that window's travel, which the next step's position projection closes): each is
    // anchored at its projection onto the ground line and switched on, and ONE impact
    // resolves them together. Each event records that shared Lambda (all active rows).
    // A segment's end landing: a pin at that end while the segment is off the ground and
    // its other end is not landing with it; the WELD (at point_b) when the other end is
    // already pinned or lands in the same window.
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
    void touchdown(std::vector<landing> const& lands)
    {
        std::vector<vec2dp> at;
        at.reserve(lands.size());
        for (size_t k = 0; k < lands.size(); ++k) {
            size_t const idx = lands[k].idx, end = lands[k].end;
            contact& c = contacts_[idx];
            vec2dp const P_land = unitize(project_onto(end_point(idx, end), L_));
            at.push_back(P_land);
            if (!c.spec.segment) {
                hold(idx, P_land);
                c.active = true;
                continue;
            }
            bool both_now = false;
            for (auto const& l : lands)
                both_now = both_now || (l.idx == idx && l.end != end);
            bool const other_pinned = c.active && c.pinned_end == int(1 - end);
            if (both_now || other_pinned) {
                if (c.spec.kind != contact_kind2dp::flat) { // weld once
                    cl_->set_loop_active(c.pin, false);
                    pose_ground_frame(idx, unitize(project_onto(end_point(idx, 0), L_)));
                    cl_->set_loop_active(c.weld, true);
                    c.spec.kind = contact_kind2dp::flat;
                    c.pinned_end = -1;
                }
            }
            else {
                cl_->set_loop_anchors(c.pin, end == 1 ? c.spec.end_b : c.spec.point_b,
                                      P_land);
                cl_->set_loop_active(c.pin, true);
                c.pinned_end = int(end);
            }
            c.active = true;
        }
        impact_outcome const out = resolve_impact(lands);
        for (size_t k = 0; k < lands.size(); ++k)
            events_.push_back({cl_->system().time(), lands[k].idx, true, at[k],
                               out.Lambda, lands[k].end, contact_event2dp::touchdown});
        for (size_t const idx : out.leaving)
            release(idx);
        for (landing const& l : out.lifted)
            roll_onto(l.idx, 1 - l.end);
        // a contact the impact left sliding slides on; for those at rest, the landed and
        // any other, the cones decide
        for (size_t const idx : out.stopped) {
            contacts_[idx].sliding = false;
            record(idx, contact_event2dp::stick);
        }
        for (auto const& [idx, vt] : out.slipping) {
            if (!contacts_[idx].sliding) record(idx, contact_event2dp::slip);
            set_sliding(idx, vt);
        }
        if (has_friction_) settle_all();
    }

    // what an impact leaves
    struct impact_outcome {
        std::vector<value_t> Lambda; // the multipliers of every active row
        std::vector<size_t> leaving; // the contacts that leave the ground
        std::vector<landing> lifted; // a flat segment's end that does, alone
        std::vector<size_t> stopped; // sliding contacts at rest now
        std::vector<std::pair<size_t, value_t>> slipping; // ... and those that slide on
    };

    // The impact of the contacts that just landed, its velocities written back. Without a
    // restitution or a friction coefficient it is plastic and sticks, impact(0), as long
    // as every contact pushes in it.
    impact_outcome resolve_impact(std::vector<landing> const& lands)
    {
        bool plastic = true;
        for (auto const& l : lands)
            plastic = plastic && !(contacts_[l.idx].spec.restitution > 0.0);
        for (auto const& c : contacts_)
            plastic = plastic && !(c.active && c.slide != npos);
        if (!plastic) return landing_impact(lands);
        impact_outcome held;
        if (hold_in_impacts_) {
            held.Lambda = cl_->impact(0.0);
            return held;
        }
        closed_loop_system2dp const before = *cl_;
        held.Lambda = cl_->impact(0.0);
        if (!pulls(held.Lambda)) return held;
        *cl_ = before;
        return landing_impact(lands);
    }

    // whether a unilateral contact, or one end of a flat segment, would have to pull for
    // the impulse Lambda of an impact, by more than its rounding
    bool pulls(std::vector<value_t> const& Lambda) const
    {
        value_t most = 0.0, least = 0.0;
        auto count = [&](value_t P, bool unilateral) {
            most = std::max(most, std::abs(P));
            if (unilateral) least = std::min(least, P);
        };
        for (size_t i = 0; i < contacts_.size(); ++i) {
            contact const& c = contacts_[i];
            if (!c.active) continue;
            size_t const r = cl_->constraint_row_offset(holding_loop(c));
            value_t const P = (c.roll != npos)
                                  ? -Lambda[r + 1]
                                  : -(Lambda[r] * n_.x + Lambda[r + 1] * n_.y);
            if (two_ends(i)) {
                value_t const P_B = -Lambda[r + 2] / extent(i);
                count(P - P_B, c.spec.unilateral);
                count(P_B, c.spec.unilateral);
            }
            else count(P, c.spec.unilateral);
        }
        return least < value_t(-1e-12) * most;
    }

    // The impact with every contact pushing only, by detail::landing_rates(): the landed
    // contacts and, with e = 0, those that are down already
    impact_outcome landing_impact(std::vector<landing> const& lands)
    {
        // (one that neither slides nor rebounds holds instead, through its rows, where it
        // is bilateral or hold_in_impacts() is on -- as hold_for_impact() has it for
        // those that are down)
        std::vector<size_t> parts; // (a segment's two ends landing are one contact)
        for (auto const& l : lands)
            if (std::find(parts.begin(), parts.end(), l.idx) == parts.end() &&
                ((contacts_[l.idx].spec.unilateral && !hold_in_impacts_) ||
                 contacts_[l.idx].slide != npos ||
                 contacts_[l.idx].spec.restitution > 0.0))
                parts.push_back(l.idx);
        hold_for_impact(parts);
        auto restitution = [&](size_t idx, size_t end) { // (end 2: whichever landed)
            for (auto const& l : lands)
                if (l.idx == idx && (end == 2 || l.end == end))
                    return double(contacts_[idx].spec.restitution);
            return 0.0;
        };

        std::vector<value_t> const G_in = cl_->constraint_jacobian();
        std::vector<value_t> const Gv_in = cl_->constraint_rates();
        std::vector<value_t> const M_in = cl_->system().mass_bias().first;
        size_t const m = Gv_in.size(), n = G_in.size() / m;
        std::vector<double> G(G_in.begin(), G_in.end());
        std::vector<double> Gv(Gv_in.begin(), Gv_in.end());
        // the first two rows of a pin and a weld are the point's world velocity: turned
        // into its components along the ground, (n.y, -n.x), and the normal (a rolling
        // loop's rows are these already)
        double const nx = n_.x, ny = n_.y;
        auto turn = [nx, ny](double& x, double& y) {
            double const t = ny * x - nx * y;
            y = nx * x + ny * y;
            x = t;
        };
        auto by_ends = [this](size_t idx) { return two_ends(idx) && !hold_in_impacts_; };
        // a flat segment is its two ends, each pushing on its own: the weld's rows (v_t,
        // v_n, w), w the rate of turn, become (v_t, v_n) of its first end and
        // (v_t, v_n + s_B w) of the other one
        std::vector<value_t> split(m, 0.0); // s_B, at the row of w
        for (size_t const idx : parts) {
            contact const& c = contacts_[idx];
            if (c.roll != npos) continue;
            size_t const r = cl_->constraint_row_offset(holding_loop(c));
            turn(Gv[r], Gv[r + 1]);
            for (size_t k = 0; k < n; ++k)
                turn(G[r * n + k], G[(r + 1) * n + k]);
            if (by_ends(idx)) split[r + 2] = extent(idx);
        }
        std::vector<double> Ge, Gve;                   // the rows with the ends'
        std::vector<size_t> row(m);                    // where each row went
        auto add = [&](size_t i, double s, size_t j) { // row i plus s times row j
            Gve.push_back(Gv[i] + (s != 0.0 ? s * Gv[j] : 0.0));
            for (size_t k = 0; k < n; ++k)
                Ge.push_back(G[i * n + k] + (s != 0.0 ? s * G[j * n + k] : 0.0));
        };
        for (size_t i = 0; i < m; ++i) {
            row[i] = Gve.size();
            if (split[i] == 0.0) add(i, 0.0, i);
            else {
                add(i - 2, 0.0, i);
                add(i - 1, double(split[i]), i);
            }
        }
        std::vector<hd::ga::detail::landing> hits;
        std::vector<landing> whose; // each one's contact and, for a flat segment, the end
        for (size_t const idx : parts) {
            contact const& c = contacts_[idx];
            size_t const loop = holding_loop(c);
            size_t const r = row[cl_->constraint_row_offset(loop)];
            auto hit = [&](size_t first, size_t count, size_t end) {
                hits.push_back({.first = first,
                                .count = count,
                                .normal = first + 1,
                                .e = restitution(idx, end),
                                .mu = double(c.spec.mu),
                                .mu_static = double(c.spec.mu_static)});
                whose.push_back({idx, end});
            };
            if (by_ends(idx)) {
                hit(r, 2, 0);
                hit(r + 2, 2, 1);
            }
            else hit(r, closed_loop_system2dp::rows_of(cl_->loop(loop)), 2);
        }
        auto const after =
            hd::ga::detail::landing_rates(std::vector<double>(M_in.begin(), M_in.end()),
                                          Ge, Gve, n, hits, double(bounce_threshold_));

        // the impulses on the bodies, as the multipliers Lambda = -P in the rows' axes
        impact_outcome out;
        for (size_t i = 0; i < m; ++i) {
            double const P = after.impulses[row[i]];
            if (split[i] == 0.0) {
                out.Lambda.push_back(value_t(-P));
                continue;
            }
            double const P_n = after.impulses[row[i] + 1];
            out.Lambda[i - 2] -= value_t(P);
            out.Lambda[i - 1] -= value_t(P_n);
            out.Lambda.push_back(-split[i] * value_t(P_n));
        }
        for (size_t k = 0; k < hits.size(); ++k) {
            size_t const idx = whose[k].idx;
            contact const& c = contacts_[idx];
            if (by_ends(idx)) {
                if (whose[k].end == 1) continue; // (with its first end)
                bool const l0 = after.leaves[k], l1 = after.leaves[k + 1];
                if (l0 && l1) out.leaving.push_back(idx);
                else if (l0 || l1) out.lifted.push_back({idx, l1 ? size_t(1) : 0});
            }
            else if (after.leaves[k]) out.leaving.push_back(idx);
            else if (after.slips[k])
                out.slipping.push_back({idx, value_t(after.rates[hits[k].first])});
            else if (c.sliding) out.stopped.push_back(idx);
            if (c.roll != npos) continue;
            size_t const r = cl_->constraint_row_offset(holding_loop(c));
            value_t const lt = out.Lambda[r], ln = out.Lambda[r + 1];
            out.Lambda[r] = ln * n_.x + lt * n_.y;
            out.Lambda[r + 1] = ln * n_.y - lt * n_.x;
        }
        cl_->apply_impulse(out.Lambda);
        return out;
    }

    closed_loop_system2dp* cl_;
    bivec2dp L_;
    vec2dp n_{0.0, 1.0, 0.0};
    size_t ground_frame_;
    size_t line_frame_{npos};  // what sliding and rolling contacts move on (lazy)
    bool has_friction_{false}; // a contact with friction exists
    std::vector<contact> contacts_;
    std::vector<event> events_;
    value_t release_acceleration_{value_t(1e-6)}; // the pull per mass of its object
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
