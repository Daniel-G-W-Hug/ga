#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// Closed-loop (parallel mechanism) layer for PGA3DP -- the 3D counterpart of
// ga_pga2dp_ops_constraints.hpp. Same classes, methods and algorithms; only the
// representation changes (vec3dp points with weight w, twist3dp = BiVec3dp screw axes,
// move3dp, mvec3dp_e motors, and 3 residual components per coincidence instead of 2, 6
// per frame instead of 3). The dimension-agnostic numeric kernels (lstsq_solve /
// kkt_solve, in detail/ga_solver.hpp) are shared verbatim with the 2D layer.
// closed_loop_system3dp HAS-A dynamic_system3dp (composition) as its spanning tree and
// closes kinematic loops by registering loop-closure constraints between existing tree
// frames.
//
// As in 2D, everything is built on the constraint residual g(q) and its Jacobian G =
// dg/dq (columns = the spatial-Jacobian partials velocity_field(S_j, P) of the open-loop
// assembly), with three tiers of solve:
//
//   - position. assemble() Newton-solves g(q) = 0 for a consistent closed configuration.
//
//   - kinematics. solve_velocities() / solve_accelerations() distribute a driver joint's
//     rate / acceleration via G q-dot = 0 and G q-ddot = -G-dot q-dot.
//
//   - dynamics. joint_accelerations() / step() solve the bordered acceleration-level KKT
//     system for the joint accelerations and the constraint (Lagrange) forces (M / tau
//     from the open-loop assemble_mass_bias), integrating by RK4 with post-step GGL
//     projection (position + velocity).
//
//   - impacts. impact() applies the impulsive velocity jump a newly active (or violated)
//     constraint demands -- the same bordered system at velocity level, mass-weighted,
//     with a coefficient of restitution -- and reports the impulses.
//
// A loop closure is a JOINT between two tree frames (Featherstone ch. 8): its kind is
// the subspace of relative motion it removes, and its rows in g / G are that
// constraint-force subspace (see constraint3dp). A constraint can be switched off and
// on at run time (loop_constraint3dp::active), with the row count m following.
//
// The tree's generalised coordinates are dynamic_system3dp::coord -- one per screw of
// every dynamic joint, so a floating base (a free joint with mass) or a spherical joint
// takes part in the loop closure like a revolute one; the layer indexes q, q-dot, q-ddot
// and the Jacobian columns by those coordinates.

#include "../detail/ga_friction_solve.hpp" // hd::ga::detail::friction_solve
#include "../detail/ga_solver.hpp"     // hd::ga::lstsq_solve / kkt_solve (shared solvers)
#include "../ga_usr_types.hpp"         // value_t type aliases
#include "../ga_usr_utilities.hpp"     // hd::ga::rk4_step (shared RK4 integrator)
#include "../ga_value_t.hpp"           // value_t
#include "ga_pga3dp_ops_mechanics.hpp" // dynamic_system3dp (the reused spanning tree)

#include <algorithm> // std::max
#include <cmath>     // std::abs, std::sqrt
#include <cstddef>   // size_t
#include <stdexcept> // std::runtime_error, std::invalid_argument
#include <string>
#include <vector>

/////////////////////////////////////////////////////////////////////////////////////////
// provides the OPT-IN closed-loop (KKT) layer on top of the pga3dp mechanics:
//
// dynamic_system3dp integrates a spanning TREE. This header adds the loop closures that
// turn the tree into a mechanism, solved as a constrained system. Open-loop users never
// include it.
//
// - constraint3dp         -> the closure kinds: coincidence (pin / ball), distance (rod),
//                            frame (weld) -- each removing its own subspace of relative
//                            motion, i.e. contributing its rows of G
// - loop_constraint3dp    -> one closure: the two frames, their anchors, kind, length,
//                            and whether it is currently active
// - closed_loop_system3dp -> the solver
//
// Building it (the tree-side calls are forwarded to the wrapped dynamic_system3dp):
//
// - add_frame(), add_body(), add_revolute_body(), add_prismatic_body(), index_of()
// - add_loop_constraint(), set_loop_active(), set_loop_anchors()
// - set_joint(), set_joint_rate(), joint_rate()
//
// Solving:
//
// - assemble()            -> close the loops from an approximate posture (tolerates a
//                           sub-millimetre least-squares stall at a singular
//                           configuration)
// - solve_velocities()    -> the constrained velocities
// - joint_accelerations() -> the KKT accelerations, optionally with the multipliers
// - sync_accelerations()  -> write them into the per-frame accel twists, so
//                           point_acceleration() reports the CONSTRAINED dynamics
// - set_accelerations()   -> write given accelerations into the accel twists
// - dynamics_response()   -> the same KKT system factored once: q-ddot, lambda, and
//                            delta(dtau), a force change's response by back-substitution
// - step()                -> one integration step of the constrained system
// - impact(e) /           -> impulsive velocity jump a newly active constraint demands
//   activate_loop_with_impact(c, e)
// - impact(e_rows),       -> the same with a restitution per active row, or onto
//   impact_to(target)        prescribed row velocities (a rebound along a contact normal)
// - apply_impulse(Lambda)  -> the velocity jump of an impulse solved for elsewhere
//
// Reading the constraint system out (what an external law needs):
//
// - constraint_rows(), active_loop_count()
// - constraint_rank()       -> how many of the active rows hold by themselves: the one
//                                decision the forces, the velocities and the position
//                                correction share; constraint_rank(W) for other rows
// - object_mass(idx)          -> the mass of the object a frame belongs to
// - constraint_jacobian()     -> the active G, row-major over dof_coords()
// - constraint_rates()        -> the active rows' velocities G q-dot
// - constraint_row_offset(c)  -> where one closure's rows / lambda block start
// - force_jacobian(lambda)    -> the rows W the constraint forces act through: G, a
//                                sliding row's with its friction
// - slip_response(loops)      -> how several slips and their normal forces answer the
//                                friction on them (detail::slip_ends())
// - residual(), residual_norm(), separation(), rod_axis(), anchor_world()
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::pga {

// Loop-closure constraint kinds -- each a subspace of relative motion removed between
// the two anchors, i.e. the rows of g and G it contributes (Featherstone's constraint-
// force subspace T of the loop joint):
//
//   coincidence : the two anchor POINTS coincide (3 rows) -- a spherical / ball joint.
//                 Rotation about the point stays free.
//
//   distance    : the two anchors keep the DISTANCE `length` (1 row) -- a rigid rod, a
//                 Stewart-Gough leg of fixed length; the multiplier is the rod force.
//
//   frame       : a WELD -- the two bodies are rigidly attached to each other (6 rows).
//                 Position: anchor_a and anchor_b coincide in the world, as for
//                 coincidence. Orientation: frame_a and frame_b have the same world
//                 orientation (the anchors only locate the attachment point; they do
//                 not rotate the frames, so a weld between frames built with different
//                 orientations must be closed by assemble() or built to match). Every
//                 relative dof of the loop is removed -- the zero-dof loop joint: a tool
//                 fixed in a hand, a foot standing flat, a rigid coupler.
//
//   on_plane    : anchor a stays ON THE PLANE through anchor b perpendicular to frame b's
//                 z axis (1 row) -- a point sliding on a surface, the normal row of a
//                 point contact with the tangential motion free. With a radius `length`
//                 it is a BALL of that radius about anchor a touching the plane at its
//                 lowest point. With a friction coefficient (set_loop_friction) the plane
//                 also exerts Coulomb friction against the sliding, at the contact point.
//
//   rolling_ball: the ball of radius `length` about anchor a ROLLS on that plane (3
//   rows):
//                 its material point at the contact point C = P - length n is at rest,
//                 in the plane's tangents (frame b's x and y axes) and its normal. The
//                 normal row is a position constraint, the tangential ones velocity-only
//                 (nonholonomic: the ball may roll anywhere). Frame b must be fixed.
//
//   wheel_on_plane / rolling_wheel: the same for a WHEEL, a disc of radius `length`
//                 about anchor a turning about frame a's z axis u: it touches the plane
//                 at the lowest point of its rim, C = P + length d, d the unit rejection
//                 of -n from u. wheel_on_plane (1 row) slides on the plane, rolling_wheel
//                 (3 rows) rolls. Frame b must be fixed; a wheel lying flat is refused.
//
// Multiplier convention (joint_accelerations): the KKT system is M q-ddot + G^T lambda
// = tau, so the constraint force on the system is -G^T lambda. Per kind, on anchor a:
// coincidence -- the force -lambda (x, y, z); distance -- the force -lambda n along the
// rod axis n from anchor b to anchor a, so lambda > 0 is TENSION; frame -- the force
// -lambda_F (3) at the anchor and the couple -lambda_M (3, world axes); on_plane -- the
// force -lambda n along frame b's z axis n (lambda < 0 presses the point onto the plane),
// and with friction mu lambda s against the unit sliding velocity s; rolling_ball and
// rolling_wheel -- the force -(lambda_0 t1 + lambda_1 t2 + lambda_2 n) at the contact
// point; wheel_on_plane -- -lambda n there. Anchor b receives the opposite.
//
// Point-on-line, point-on-plane and parallel/perpendicular are natural further members
// (vanishing wdg/rwdg/dot expressions), added when a mechanism needs them.
enum class constraint3dp {
    coincidence,
    distance,
    frame,
    on_plane,
    rolling_ball,
    wheel_on_plane,
    rolling_wheel
};

// Loop-closure constraint descriptor: anchor point anchor_a (given in frame_a's
// coordinates) must satisfy `type` against anchor point anchor_b (in frame_b's
// coordinates). For coincidence the two anchors must coincide in world coordinates -- the
// loop-closure condition for a Stewart-Gough leg pinned to the platform; for distance
// they keep `length` apart; for frame the two frames coincide at the anchors.
//
// `active` switches the constraint on and off at run time (contact state). An inactive
// constraint contributes no rows -- the system behaves exactly as if it had not been
// added -- while keeping its index.
//
// A pure-data aggregate (all public fields) with an fmt formatter, so it is also exposed
// in the Python wrapper (ga_py). Adding a field here widens the bound constructor
// (CLAUDE.md, "Adding a FIELD to an already-bound pure-data struct").
struct loop_constraint3dp {
    size_t frame_a;  // tree frame holding anchor a
    vec3dp anchor_a; // anchor point in frame_a coordinates (unitized, w = 1)
    size_t frame_b;  // tree frame holding anchor b
    vec3dp anchor_b; // anchor point in frame_b coordinates (unitized, w = 1)
    constraint3dp type{constraint3dp::coincidence};
    value_t length{0.0}; // the rod length (distance kind only)
    bool active{true};   // contributes rows to g / G when true
};


// A closed-loop / parallel mechanism: an open-chain spanning tree (the reused
// dynamic_system3dp) plus loop-closure constraints between tree frames. Build the tree
// through the familiar forwarded API, then close loops with add_loop_constraint(...).
class closed_loop_system3dp {

    using coord = dynamic_system3dp::coord;

    dynamic_system3dp tree_;                // the open-chain spanning tree (reused as-is)
    std::vector<loop_constraint3dp> loops_; // the extra closure edges
    std::vector<value_t> loop_mu_;          // per loop: Coulomb friction (on_plane only)
    std::vector<vec3dp> loop_slip_hint_;    // per loop: the sliding direction at rest
    std::vector<char> loop_slip_held_;      // per loop: the direction held at the hint
    std::vector<char> loop_one_sided_;      // per loop: friction only while it presses

  public:

    closed_loop_system3dp() = default;

    // --- build the spanning tree (forward the familiar dynamic_system3dp builders)
    // ------

    void add_frame(static_frame3dp const& f,
                   size_t parent_idx = dynamic_system3dp::prev_frame)
    {
        tree_.add_frame(f, parent_idx);
    }

    void add_body(static_frame3dp const& f, body3dp const& b,
                  kin_state3dp const& k = kin_state3dp{},
                  size_t parent_idx = dynamic_system3dp::prev_frame)
    {
        tree_.add_body(f, b, k, parent_idx);
    }

    // revolute hinge about the body-fixed axis line through `pivot_b` (a finite point,
    // w = 1) along unit direction `axis_b` (w = 0)
    void add_revolute_body(static_frame3dp const& f, body3dp const& b,
                           vec3dp const& pivot_b, vec3dp const& axis_b,
                           value_t phi0 = 0.0, value_t omega0 = 0.0,
                           size_t parent_idx = dynamic_system3dp::prev_frame)
    {
        tree_.add_revolute_body(f, b, pivot_b, axis_b, phi0, omega0, parent_idx);
    }

    void add_prismatic_body(static_frame3dp const& f, body3dp const& b, vec3dp const& dir,
                            value_t s0 = 0.0, value_t v0 = 0.0,
                            size_t parent_idx = dynamic_system3dp::prev_frame)
    {
        tree_.add_prismatic_body(f, b, dir, s0, v0, parent_idx);
    }

    void add_spherical_body(static_frame3dp const& f, body3dp const& b,
                            vec3dp const& pivot_b,
                            size_t parent_idx = dynamic_system3dp::prev_frame)
    {
        tree_.add_spherical_body(f, b, pivot_b, parent_idx);
    }

    size_t index_of(std::string const& frame_name) const
    {
        return tree_.index_of(frame_name);
    }

    // --- close loops
    // --------------------------------------------------------------------

    // register a loop-closure constraint between two existing tree frames; returns its
    // index (stable for the life of the system, also while inactive)
    size_t add_loop_constraint(loop_constraint3dp const& c)
    {
        bool const round = c.type == constraint3dp::rolling_ball ||
                           c.type == constraint3dp::wheel_on_plane ||
                           c.type == constraint3dp::rolling_wheel;
        if ((round || c.type == constraint3dp::on_plane) && !(c.length >= 0.0))
            throw std::invalid_argument("closed_loop_system3dp::add_loop_constraint: the "
                                        "radius must not be negative");
        if (round)
            for (auto const& d : tree_.dof_coords())
                if (tree_.is_ancestor(d.frame, c.frame_b))
                    throw std::invalid_argument(
                        "closed_loop_system3dp::add_loop_constraint: a ball or a wheel "
                        "rolls or slides on a fixed plane only (frame b moves)");
        loops_.push_back(c);
        loop_mu_.push_back(0.0);
        loop_slip_hint_.push_back(vec3dp{});
        loop_slip_held_.push_back(0);
        loop_one_sided_.push_back(0);
        return loops_.size() - 1;
    }

    // switch constraint c on / off (contact state). Off: it contributes no rows and the
    // system behaves as if it were absent; on: it takes part again. The multipliers
    // returned by joint_accelerations() are those of the ACTIVE constraints, in index
    // order, each contributing rows_of(loop(c)) entries.
    void set_loop_active(size_t c, bool on) { loops_.at(c).active = on; }
    bool loop_active(size_t c) const { return loops_.at(c).active; }

    // move a constraint's anchors (a contact that closes at a NEW point each time -- a
    // foot touching down further along the ground). The kind and the frames stay; the
    // typical sequence is set_loop_anchors, then activate_loop_with_impact.
    void set_loop_anchors(size_t c, vec3dp const& anchor_a, vec3dp const& anchor_b)
    {
        loops_.at(c).anchor_a = anchor_a;
        loops_.at(c).anchor_b = anchor_b;
    }

    // Coulomb FRICTION on an on_plane or wheel_on_plane constraint: while it is active
    // its point slides,
    // and the plane resists with the force mu |lambda| against the sliding velocity,
    // applied at the point (on anchor a mu lambda s, s the unit sliding velocity relative
    // to frame b; lambda < 0 presses). The force follows the normal multiplier, so the
    // dynamics solve is no longer symmetric (kkt_dynamics); mu = 0, the default, is
    // frictionless. `slip_hint` is the sliding direction while the sliding velocity is
    // still zero -- a point that starts to slide moves against the friction that held
    // it. With `held` the friction acts along slip_hint whatever the velocity: an
    // event search that must see a slip END holds it over the interval, since a direction
    // read from a velocity passing through zero flips inside the integrator's stages and
    // the slip never crosses zero. It acts in the dynamics only: impact() knows no
    // friction (a ground contact's touchdown does, detail::landing_rates()). Refused for
    // another kind and for a negative mu.
    void set_loop_friction(size_t c, value_t mu, vec3dp const& slip_hint = vec3dp{},
                           bool held = false)
    {
        if (loops_.at(c).type != constraint3dp::on_plane &&
            loops_.at(c).type != constraint3dp::wheel_on_plane)
            throw std::invalid_argument(
                "closed_loop_system3dp::set_loop_friction: friction acts on an on_plane "
                "or wheel_on_plane constraint only");
        if (!(mu >= 0.0))
            throw std::invalid_argument(
                "closed_loop_system3dp::set_loop_friction: the friction coefficient must "
                "not be negative");
        loop_mu_[c] = mu;
        loop_slip_hint_[c] = vec3dp{slip_hint.x, slip_hint.y, slip_hint.z, 0.0};
        loop_slip_held_[c] = held ? 1 : 0;
    }
    value_t loop_friction(size_t c) const { return loop_mu_.at(c); }

    // Whether the surface behind such a constraint is one-sided -- the ground, which
    // cannot pull: then it rubs only while it presses (lambda < 0), and a point it would
    // have to hold back slides without friction. False, the default: mu |lambda| either
    // way (a slot).
    void set_loop_one_sided(size_t c, bool one_sided)
    {
        loop_one_sided_.at(c) = one_sided ? 1 : 0;
    }

    // The SLIDING VELOCITY of an on_plane constraint's point: its velocity relative to
    // frame b's material point there, without the component along the plane's normal
    // (world, w = 0).
    vec3dp slip_velocity(size_t c)
    {
        auto const w = tree_.world_forward_pass();
        return slip_velocity(loops_.at(c), w);
    }

    // Whether that velocity is zero to rounding: below 1e-12 (1 + the point's speed), in
    // units of velocity. A slip brought to rest keeps a remainder in some direction,
    // which says nothing about the way the point will go next.
    bool slip_at_rest(size_t c)
    {
        return slip_at_rest(loops_.at(c), tree_.world_forward_pass());
    }

    // The unit direction (world, w = 0) the friction of an on_plane or wheel_on_plane
    // constraint takes the point to slide in: the slip velocity's, or the hint of
    // set_loop_friction() at rest or while held (zero without one: no friction).
    vec3dp slip_direction(size_t c)
    {
        return slip_direction(c, tree_.world_forward_pass());
    }

    // The rate of the sliding velocity, tangential, at the accelerations last written
    // into the tree (call sync_accelerations() first): the material acceleration at the
    // contact point plus omega x (C-dot - V(C)), the contact point moving over a ball or
    // a wheel. Exact on a fixed plane; on a moving one (an on_plane point) without the
    // plane's turning.
    vec3dp slip_rate(size_t c)
    {
        auto const w = tree_.world_forward_pass();
        auto const& lc = loops_.at(c);
        auto const rg = round_geometry(lc, w, true);
        vec3dp const C = friction_point(lc, w);
        vec3dp const aa =
            dynamic_system3dp::accel_field(w.V[lc.frame_a], w.A[lc.frame_a], C);
        vec3dp const ab =
            dynamic_system3dp::accel_field(w.V[lc.frame_b], w.A[lc.frame_b], C);
        vec3dp const wc = dynamic_system3dp::velocity_field(w.V[lc.frame_a], rg.Cdot_rel);
        vec3dp const a{aa.x - ab.x + wc.x, aa.y - ab.y + wc.y, aa.z - ab.z + wc.z, 0.0};
        vec3dp const n = plane_normal(w.M[lc.frame_b]);
        value_t const an = dot3(n, a);
        return vec3dp{a.x - an * n.x, a.y - an * n.y, a.z - an * n.z, 0.0};
    }

    // drive a 1-dof joint to a generalised coordinate q (set q, refresh the kinematic
    // state); a motor joint is posed through system().set_joint_motor()
    void set_joint(size_t joint_frame, value_t q) { tree_.set_joint(joint_frame, q); }

    value_t joint_phi(size_t joint_frame) const { return tree_.joint_phi(joint_frame); }

    // set the generalised RATE q-dot of a 1-dof joint (the driver / independent joints);
    // refresh its relative velocity twist. The dependent rates come from
    // solve_velocities().
    void set_joint_rate(size_t joint_frame, value_t qdot)
    {
        tree_.set_joint_rate(joint_frame, qdot);
    }

    value_t joint_rate(size_t joint_frame) const
    {
        return tree_.joint_omega(joint_frame);
    }

    size_t loop_count() const { return loops_.size(); } // registered, active or not

    // First row index of constraint c in g / G / lambda (active constraints in
    // registration order, rows_of() each) -- the row mapping a caller needs to
    // address one constraint's block, e.g. a commanded reaction lambda_d. For an
    // inactive constraint (no rows) it returns constraint_rows().
    size_t constraint_row_offset(size_t c) const
    {
        if (!loops_.at(c).active) return constraint_rows();
        size_t r = 0;
        for (size_t k = 0; k < c; ++k)
            if (loops_[k].active) r += rows_of(loops_[k]);
        return r;
    }
    // The mass of the OBJECT frame idx belongs to: of every body that joints and active
    // loops connect it with. What is fixed, or moves as prescribed whatever acts on it,
    // connects nothing: two boxes on one floor are two objects. A mechanism is one, its
    // foot's object the whole of it. 0 for a frame no force moves.
    value_t object_mass(size_t idx) const
    {
        size_t const n = tree_.size();
        if (idx >= n)
            throw std::invalid_argument("closed_loop_system3dp::object_mass: frame " +
                                        std::to_string(idx) + " does not exist");
        // what the forces move: a frame with a coordinate at its own joint or above it
        // (a parent's index is smaller)
        std::vector<char> moves(n, 0), in(n, 0);
        for (size_t const f : tree_.dof_joints())
            moves[f] = 1;
        for (size_t i = 1; i < n; ++i)
            if (moves[tree_.parent(i)]) moves[i] = 1;
        if (!moves[idx]) return 0.0;
        in[idx] = 1;
        bool grown = true;
        auto connect = [&](size_t a, size_t b) {
            if (!moves[a] || !moves[b] || in[a] == in[b]) return;
            in[a] = in[b] = 1;
            grown = true;
        };
        while (grown) {
            grown = false;
            for (size_t i = n; i-- > 1;)
                connect(i, tree_.parent(i));
            for (auto const& lc : loops_)
                if (lc.active) connect(lc.frame_a, lc.frame_b);
        }
        value_t m = 0.0;
        for (size_t i = 0; i < n; ++i)
            if (in[i]) m += tree_.body_props(i).mass;
        return m;
    }
    size_t active_loop_count() const
    {
        size_t n = 0;
        for (auto const& lc : loops_)
            if (lc.active) ++n;
        return n;
    }
    loop_constraint3dp const& loop(size_t c) const { return loops_.at(c); }

    // rows a constraint of this kind contributes to g / G (its constraint subspace)
    static size_t rows_of(loop_constraint3dp const& lc)
    {
        switch (lc.type) {
            case constraint3dp::coincidence:
                return 3;
            case constraint3dp::distance:
                return 1;
            case constraint3dp::frame:
                return 6;
            case constraint3dp::on_plane:
            case constraint3dp::wheel_on_plane:
                return 1;
            case constraint3dp::rolling_ball:
            case constraint3dp::rolling_wheel:
                return 3;
        }
        return 0;
    }

    // m: the total number of active constraint rows (the size of g and of lambda)
    size_t constraint_rows() const
    {
        size_t m = 0;
        for (auto const& lc : loops_)
            if (lc.active) m += rows_of(lc);
        return m;
    }

    // Rank of the active constraint Jacobian over the dof coordinates -- the number of
    // independent constraints at THIS configuration (Featherstone 8.10: it varies as the
    // mechanism moves, and mobility = n - rank). Below constraint_rows() the multipliers
    // are only determined up to the dependence; joint_accelerations() then returns
    // their minimum-norm values.
    size_t constraint_rank()
    {
        auto const rc = tree_.dof_coords();
        size_t const m = constraint_rows();
        if (m == 0 || rc.empty()) return 0;
        return rank_of(rc, constraint_jacobian(rc));
    }

    // The same for other rows W over dof_coords() in the active rows' order, such as
    // force_jacobian()'s.
    size_t constraint_rank(std::vector<value_t> const& W) const
    {
        return rank_of(tree_.dof_coords(), W);
    }

    // The active constraint Jacobian G (m x n, row-major; m = constraint_rows(),
    // columns over dof_coords() in their order) -- the G of
    //
    //     M(q) q-ddot = RHS(q, q-dot) + tau - G^T lambda,        G q-ddot = bias
    //
    // (the lambda convention of joint_accelerations(): a loaded foot has lambda_y < 0).
    // Together with the tree's mass_bias() this is the whole constrained equation of
    // motion read off for an external law (computed torque commanding a desired
    // reaction G^T lambda_d). The row blocks follow the active constraints in
    // registration order, rows_of() each.
    std::vector<value_t> constraint_jacobian()
    {
        return constraint_jacobian(tree_.dof_coords());
    }

    // The rows W (m x n) the constraint forces act through, -W^T lambda the generalized
    // force they exert at the multipliers lambda: G, except that a sliding row carries
    // its friction along, G_r - mu s . dP/dq (see friction_dynamics).
    std::vector<value_t> force_jacobian(std::vector<value_t> const& lambda)
    {
        auto const rc = tree_.dof_coords();
        std::vector<value_t> const G = constraint_jacobian(rc);
        std::vector<hd::ga::detail::sliding_row> sliding;
        std::vector<value_t> W = friction_rows(rc, G, sliding);
        hd::ga::detail::oppose_slips(W, G, sliding, lambda);
        return W;
    }

    // How the slip rates of the sliding constraints `loops` and their normal forces
    // follow from forces at their points along the unit directions t1 and t2 of the
    // plane, their own friction off (every other one's as it is): what a caller needs
    // that looks for the directions several slips take. Writes the accelerations with
    // that friction off into the tree.
    hd::ga::detail::slip_response<value_t>
    slip_response(std::vector<size_t> const& loops, vec3dp const& t1, vec3dp const& t2)
    {
        size_t const k = loops.size();
        auto const mu = loop_mu_;
        auto const hint = loop_slip_hint_;
        auto const held = loop_slip_held_;
        auto const rc = tree_.dof_coords();
        size_t const n = rc.size();
        auto const [M, tau] = tree_.assemble_mass_bias(rc);
        std::vector<value_t> const G = constraint_jacobian(rc);
        std::vector<value_t> gbias = constraint_bias();
        for (value_t& g : gbias)
            g = -g;
        // the rows of the points' motion along t1 and t2: what unit friction adds
        std::vector<hd::ga::detail::sliding_row> sliding, all;
        for (size_t const c : loops)
            set_loop_friction(c, 0.0);
        std::vector<value_t> const W = friction_rows(rc, G, sliding);
        std::vector<std::vector<value_t>> J(2 * k), pulled(2 * k, tau);
        for (size_t d = 0; d < 2; ++d) {
            for (size_t const c : loops)
                set_loop_friction(c, 1.0, d == 0 ? t1 : t2, true);
            std::vector<value_t> const Wd = friction_rows(rc, G, all);
            for (size_t i = 0; i < k; ++i) {
                size_t const r = constraint_row_offset(loops[i]);
                auto& Ji = J[2 * i + d];
                for (size_t j = 0; j < n; ++j) {
                    Ji.push_back(W[r * n + j] - Wd[r * n + j]);
                    pulled[2 * i + d][j] -= Ji[j];
                }
            }
        }
        loop_mu_ = mu;
        loop_slip_hint_ = hint;
        loop_slip_held_ = held;

        std::vector<value_t> lam;
        std::vector<std::pair<std::vector<value_t>, std::vector<value_t>>> with;
        std::vector<value_t> const qdd =
            hd::ga::detail::friction_solve(M, G, W, tau, gbias, sliding, rank_of(rc, G),
                                           "closed_loop_system3dp", &lam, pulled, &with);
        set_accelerations(qdd);
        hd::ga::detail::slip_response<value_t> s;
        s.nt = 2;
        s.D.resize(4 * k * k);
        s.E.resize(2 * k * k);
        for (size_t i = 0; i < k; ++i) {
            vec3dp const a = slip_rate(loops[i]);
            s.a0.push_back(dot3(a, t1));
            s.a0.push_back(dot3(a, t2));
            size_t const r = constraint_row_offset(loops[i]);
            s.N0.push_back(-lam[r]);
            for (size_t q = 0; q < 2 * k; ++q) {
                s.E[i * 2 * k + q] = lam[r] - with[q].second[r];
                for (size_t d = 0; d < 2; ++d) {
                    value_t x = 0.0;
                    for (size_t j = 0; j < n; ++j)
                        x += J[2 * i + d][j] * (qdd[j] - with[q].first[j]);
                    s.D[(2 * i + d) * 2 * k + q] = x;
                }
            }
        }
        return s;
    }

    // access the underlying spanning tree for diagnostics shared with the open-loop tier
    dynamic_system3dp& system() { return tree_; }
    dynamic_system3dp const& system() const { return tree_; }

    // --- constraint evaluation (position level)
    // -----------------------------------------

    // Residual g(q), one block per ACTIVE constraint in index order: coincidence -- the
    // unitized world-coordinate difference P_a - P_b (3 rows); distance -- |P_a - P_b| -
    // length (1 row); frame -- P_a - P_b (3 rows) and the relative rotation vector of the
    // two frames, axis * angle in world coordinates (3 rows). g == 0 <=> every active
    // loop is closed. Length constraint_rows().
    std::vector<value_t> residual()
    {
        std::vector<value_t> g(constraint_rows());
        size_t r = 0;
        for (auto const& lc : loops_) {
            if (!lc.active) continue;
            vec3dp const Pa = anchor_world(lc.frame_a, lc.anchor_a);
            vec3dp const Pb = anchor_world(lc.frame_b, lc.anchor_b);
            switch (lc.type) {
                case constraint3dp::coincidence:
                    g[r++] = Pa.x - Pb.x;
                    g[r++] = Pa.y - Pb.y;
                    g[r++] = Pa.z - Pb.z;
                    break;
                case constraint3dp::distance:
                    g[r++] = separation(Pa, Pb) - lc.length;
                    break;
                case constraint3dp::frame: {
                    g[r++] = Pa.x - Pb.x;
                    g[r++] = Pa.y - Pb.y;
                    g[r++] = Pa.z - Pb.z;
                    vec3dp const rot = relative_rotation(lc.frame_a, lc.frame_b);
                    g[r++] = rot.x;
                    g[r++] = rot.y;
                    g[r++] = rot.z;
                    break;
                }
                case constraint3dp::on_plane: {
                    vec3dp const n = plane_normal(tree_.get_pos_trafo(lc.frame_b, 0));
                    g[r++] = n.x * (Pa.x - Pb.x) + n.y * (Pa.y - Pb.y) +
                             n.z * (Pa.z - Pb.z) - lc.length;
                    break;
                }
                case constraint3dp::rolling_ball:
                case constraint3dp::rolling_wheel:
                case constraint3dp::wheel_on_plane: {
                    // only the height of the contact point is a position residual; the
                    // tangential rows of a rolling body constrain its velocity alone
                    auto const rg = round_geometry(lc, tree_.world_forward_pass(), false);
                    vec3dp const h{rg.C.x - Pb.x, rg.C.y - Pb.y, rg.C.z - Pb.z, 0.0};
                    if (lc.type != constraint3dp::wheel_on_plane) {
                        g[r++] = 0.0;
                        g[r++] = 0.0;
                    }
                    g[r++] = dot3(rg.n, h);
                    break;
                }
            }
        }
        return g;
    }

    // infinity norm of the residual (the closure error ‖g‖)
    value_t residual_norm()
    {
        value_t n = 0.0;
        for (value_t const gi : residual())
            n = std::max(n, std::abs(gi));
        return n;
    }

    // Assemble a consistent closed configuration: hold the `driven` joints fixed and
    // solve the remaining (dependent) coordinates so that g(q) = 0, by Newton iteration
    // on the constraint Jacobian G (the relative partial velocities velocity_field(S_j,
    // P_a) - velocity_field(S_j, P_b), reused from the open-loop spatial Jacobian). Each
    // Newton increment is applied as a coordinate step -- q += delta for a 1-dof joint,
    // the retraction M <- M (x) rexp(1/2 delta . S) for a motor joint. Returns the
    // achieved residual norm ‖g‖. Throws if Newton does not converge within max_iter.
    value_t assemble(std::vector<size_t> const& driven = {}, value_t tol = value_t(1e-12),
                     size_t max_iter = 50, value_t stall_tol = value_t(1e-3))
    {
        std::vector<coord> const dep = dependent_coords(driven);

        for (size_t it = 0; it <= max_iter; ++it) {
            std::vector<value_t> const g = residual();
            value_t gnorm = 0.0;
            for (value_t const gi : g)
                gnorm = std::max(gnorm, std::abs(gi));
            if (gnorm < tol) return gnorm;
            if (it == max_iter) break;

            // Newton step: solve G_dep * delta = -g for the dependent increments
            std::vector<value_t> const G = constraint_jacobian(dep);
            std::vector<value_t> b(g.size());
            for (size_t i = 0; i < g.size(); ++i)
                b[i] = -g[i];
            std::vector<value_t> const delta = corrected(dep, G, b);
            tree_.increment_coords(dep, delta);
        }
        // A rank-deficient closure (a straightened knee, an over-constrained loop)
        // leaves a component of g outside the constraint Jacobian's row space, and
        // the min-norm Newton STALLS at that least-squares floor rather than
        // converging. A sub-millimetre floor is the singular configuration's
        // answer, not a failure (a legged mechanism drifting near a knee lock can
        // stall at a few times 1e-4, and a throw there would end the simulation) --
        // return the achieved residual. A large floor still throws.
        {
            std::vector<value_t> const g = residual();
            value_t gnorm = 0.0;
            for (value_t const gi : g)
                gnorm = std::max(gnorm, std::abs(gi));
            if (gnorm < stall_tol) return gnorm;
        }
        throw std::runtime_error(
            std::string(
                "closed_loop_system3dp::assemble: Newton did not converge within ") +
            std::to_string(max_iter) + std::string(" iterations (residual ") +
            std::to_string(residual_norm()) + std::string(")"));
    }

    // --- velocity / acceleration distribution (kinematic closed loop)
    // -------------------

    // Distribute the driver joint rates to the dependent coordinate rates enforcing
    // G q-dot = 0:
    //     G_dep q-dot_dep = -G_drv q-dot_drv.
    // The solved dependent rates are written into the tree and returned. Pre:
    // assemble()d.
    std::vector<value_t> solve_velocities(std::vector<size_t> const& driven = {})
    {
        std::vector<coord> const drv = tree_.coords_of(driven);
        std::vector<coord> const dep = dependent_coords(driven);
        size_t const m = constraint_rows();

        std::vector<value_t> const Gdrv = constraint_jacobian(drv);
        std::vector<value_t> rhs(m, 0.0);
        for (size_t i = 0; i < m; ++i)
            for (size_t k = 0; k < drv.size(); ++k)
                rhs[i] -= Gdrv[i * drv.size() + k] * tree_.coord_rate(drv[k]);

        std::vector<value_t> const Gdep = constraint_jacobian(dep);
        std::vector<value_t> const qdot_dep = corrected(dep, Gdep, rhs);
        write_rates(dep, qdot_dep);
        return qdot_dep;
    }

    // Distribute the driver joint accelerations to the dependent ones enforcing
    //     G_dep q-ddot_dep = -G_drv q-ddot_drv - G-dot q-dot,
    // with the velocity-product term read off as the second derivative of the residual
    // at dependent q-ddot = 0 (driven q-ddot prescribed) through the kinematic layer's
    // acceleration fields. `driven_accels` are the prescribed q-ddot of the driven
    // joints' coordinates (parallel to coords_of(driven); missing entries default to 0).
    // Pre: solve_velocities() has run.
    std::vector<value_t>
    solve_accelerations(std::vector<size_t> const& driven = {},
                        std::vector<value_t> const& driven_accels = {})
    {
        std::vector<coord> const drv = tree_.coords_of(driven);
        std::vector<coord> const dep = dependent_coords(driven);

        for (auto const& c : dep)
            tree_.set_accel_twist(c.frame, twist3dp{});
        for (auto const& c : drv)
            tree_.set_accel_twist(c.frame, twist3dp{});
        for (size_t k = 0; k < drv.size(); ++k) {
            value_t const qdd = (k < driven_accels.size()) ? driven_accels[k] : 0.0;
            tree_.set_accel_twist(drv[k].frame, tree_.relative_accel_twist(drv[k].frame) +
                                                    qdd * tree_.screw_of(drv[k]));
        }

        std::vector<value_t> rhs = relative_accelerations();
        for (value_t& v : rhs)
            v = -v;

        std::vector<value_t> const Gdep = constraint_jacobian(dep);
        std::vector<value_t> const qddot_dep = corrected(dep, Gdep, rhs);
        for (size_t k = 0; k < dep.size(); ++k)
            tree_.set_accel_twist(dep[k].frame,
                                  tree_.relative_accel_twist(dep[k].frame) +
                                      qddot_dep[k] * tree_.screw_of(dep[k]));
        return qddot_dep;
    }

    // --- dynamic closed loop (constrained forward dynamics + integration)
    // ---------------

    // Constrained forward dynamics at the current state: solve the acceleration-level KKT
    // system for the coordinate accelerations q-ddot and the Lagrange multipliers lambda
    // (the constraint / leg forces). M(q), tau(q,q-dot) come from the open-loop assembly
    // (assemble_mass_bias), G from constraint_jacobian, and -G-dot q-dot from
    // constraint_bias. Returns q-ddot (dof_coords() order); writes lambda if requested --
    // one block per ACTIVE constraint, rows_of() entries each, with the sign convention
    // stated at constraint3dp (the force on anchor a is -lambda).
    std::vector<value_t> joint_accelerations(std::vector<value_t>* lambda_out = nullptr)
    {
        return kkt_dynamics(tree_.dof_coords(), lambda_out);
    }

    // The CONSTRAINED analogue of dynamic_system3dp::sync_accelerations(): solve the
    // KKT accelerations and write them into the per-frame relative acceleration
    // twists, so point_acceleration / centre_of_mass_acceleration then report the
    // actual constrained dynamics rather than the velocity-product bias left after
    // step(). The base class's version cannot serve here: it runs the FREE forward
    // dynamics, which for a mechanism standing on two closed contacts is a different
    // problem with a different answer. Call it before reading any acceleration field
    // -- for visualisation, and for a controller that measures a task's response
    // rather than differentiating a Jacobian for it. Writes lambda if requested (as
    // joint_accelerations does), so a caller that also needs the constraint forces
    // of this same solve does not run it a second time.
    std::vector<value_t> sync_accelerations(std::vector<value_t>* lambda_out = nullptr)
    {
        auto const qdd = joint_accelerations(lambda_out);
        set_accelerations(qdd);
        return qdd;
    }

    // sync_accelerations' write half: given joint accelerations (dof_coords() order)
    // written into the per-frame relative acceleration twists, so the acceleration
    // fields read them -- for an answer the caller already has, such as
    // dynamics_response().qdd plus a delta, without solving again
    void set_accelerations(std::vector<value_t> const& qdd)
    {
        auto const rc = tree_.dof_coords();
        for (auto const& c : rc)
            tree_.set_accel_twist(c.frame, twist3dp{});
        for (size_t c = 0; c < rc.size(); ++c)
            tree_.set_accel_twist(rc[c].frame, tree_.relative_accel_twist(rc[c].frame) +
                                                   qdd[c] * tree_.screw_of(rc[c]));
    }

    // THE CONSTRAINED RESPONSE at the current state, FACTORED ONCE: the KKT system of
    // joint_accelerations() -- M, G and the constraint bias at this configuration and
    // velocity -- factored by kkt_factorize, with its solution at the present forces.
    // q-ddot and lambda equal joint_accelerations(&lambda) bit for bit. delta(dtau)
    // answers what a CHANGE of the generalised forces (dof_coords() order) changes,
    // by back-substitution alone -- linear in dtau, since the constraint rows' right-hand
    // side does not depend on it; the multipliers' change too if asked for. This is
    // the read a controller needs when it probes how each actuator moves each task:
    // one factorization and a back-substitution per column, where re-solving the
    // dynamics per column repeats the assembly, G, the bias and the factorization.
    // Same bias-pass side effect as joint_accelerations().
    struct response {
        std::vector<value_t> qdd;    // the joint accelerations at the present forces
        std::vector<value_t> lambda; // their multipliers (joint_accelerations' layout)
        kkt_factor<value_t> kkt;     // the factored system

        std::vector<value_t> delta(std::vector<value_t> const& dtau,
                                   std::vector<value_t>* dlambda = nullptr) const
        {
            std::vector<value_t> const g(kkt.m, value_t(0.0));
            return kkt.solve(dtau, g, dlambda);
        }
    };
    response dynamics_response()
    {
        if (friction_active())
            throw std::runtime_error(
                "closed_loop_system3dp::dynamics_response: not with sliding friction "
                "active (its solve is not symmetric)");
        auto const rc = tree_.dof_coords();
        size_t const n = rc.size();
        size_t const m = constraint_rows();
        auto const mb = tree_.assemble_mass_bias(rc);
        std::vector<value_t> const G = constraint_jacobian(rc);
        std::vector<value_t> const gd = constraint_bias();
        std::vector<value_t> gbias(m);
        for (size_t c = 0; c < m; ++c)
            gbias[c] = -gd[c];
        response r;
        r.kkt = hd::ga::kkt_factorize(mb.first, G, n, m, /*multipliers=*/true,
                                      rank_of(rc, G));
        r.qdd = r.kkt.solve(mb.second, gbias, &r.lambda);
        return r;
    }

    // Advance the closed-loop system by dt: RK4 (shared rk4_step) on the tree's
    // coordinate state with the constrained KKT solve at each sub-step, then post-step
    // GGL projection (position by min-norm Newton, velocity by q-dot <- q-dot - G⁺(G
    // q-dot)) for energy-clean drift control. That projection is for ROUND-OFF only: a
    // constraint switched on while the velocities disagree with it is an impact, and
    // impact() (the mass-weighted jump) must be applied before the next step -- see
    // activate_loop_with_impact().
    //
    // Kinematically DRIVEN joints are prescribed at every stage time and at the end, as
    // the open tree's step does (until 2026-10-27 they were never advanced; see the 2D
    // layer).
    void step(value_t dt)
    {
        auto const rc = tree_.dof_coords();
        size_t const n = rc.size();
        value_t const t0 = tree_.time();
        if (n == 0) { // nothing to integrate: the clock and the driven joints still move
            tree_.set_time(t0 + dt);
            tree_.apply_driven_joints();
            return;
        }

        std::vector<value_t> u;
        tree_.read_state(rc, u);
        tree_.stage_M_.clear(); // (a step that threw may have left a stage behind)
        // the stage time goes into the tree's clock so a time-varying applied wrench is
        // sampled at the stage time (as dynamic_system's step does); advanced by dt after
        auto f = [&](value_t t, std::vector<value_t> const& uu,
                     std::vector<value_t>& du) {
            tree_.set_time(t);
            tree_.apply_driven_joints(); // the moving base at this stage time
            tree_.write_state(rc, uu);
            auto const qdd = kkt_dynamics(rc, nullptr);
            tree_.state_rates(rc, uu, qdd, du);
        };
        rk4_integrator(2 * n).step(f, u, t0, dt);
        tree_.set_time(t0 + dt);
        tree_.commit_state(rc, u);
        tree_.apply_driven_joints(); // the driven joints at t + dt, before the projection

        if (constraint_rows() > 0) {
            assemble(/*driven*/ {}); // position: min-norm Newton -> g ~ 0
            project_velocities(rc);  // velocity:  q-dot <- q-dot - G⁺(G q-dot)
        }
    }


    // The IMPACT MAP: the impulsive velocity jump the active constraints demand when the
    // current rates violate G q-dot = 0 (a constraint that just appeared -- a foot
    // touching down -- or velocities set by hand). Featherstone sec. 11.7: over the
    // instant the configuration is frozen and momentum balance reads
    //
    //     M (q-dot+ - q-dot-) = -Gᵀ Λ,        G q-dot+ = -e G q-dot-
    //
    // with the impulse Λ per constraint row and the coefficient of restitution e (0:
    // plastic, the default -- the rows then stick; 1: elastic). Written for the jump
    // dq = q-dot+ - q-dot- this is the bordered system of joint_accelerations with a
    // zero top rhs and -(1 + e) G q-dot- below, so the shared rank-aware kkt_solve
    // does it (min-norm at a dependent row set); a consistent state gives dq = 0
    // EXACTLY, so touching down at zero closing velocity leaves the state untouched.
    // Λ follows the multiplier convention of joint_accelerations: the impulse on the
    // system is -Gᵀ Λ (a loaded foot has Λ_y < 0 like its λ_y). The kinetic energy
    // changes by -1/2 (1 - e)/(1 + e) dqᵀ M dq <= 0 (both halves of the map inserted
    // into T+ - T-): all of 1/2 dqᵀ M dq is lost in a plastic impact, nothing in an
    // elastic one. The rates are written back; the position is unchanged (an impact is
    // instantaneous). Returns Λ, one block per active row set.
    //
    // e acts on EVERY active row. On a point contact (a coincidence loop) the rows
    // include the tangential directions, so e > 0 reverses the sliding velocity as well:
    // e = 1 is the bounce of a perfectly rough elastic ball, which keeps its kinetic
    // energy, and 0 < e < 1 returns -e times the tangential velocity too. The overloads
    // below take a restitution per row, impact(e_rows), or the row velocities after the
    // impact, impact_to(target). Neither keeps the energy from rising in
    // general: a contact whose tangential and normal directions the inertia couples can
    // come out faster than it went in (ground_contact3dp's touchdown computes impulses
    // that cannot, detail::landing_rates()).
    //
    // This is distinct from the drift stabilisation of step(): that projection is the
    // Euclidean min-norm correction in coordinate space and is right for round-off, not
    // for physics -- a light foot and a heavy torso would be corrected alike.
    std::vector<value_t> impact(value_t e = 0.0)
    {
        return impact_with([e](size_t, value_t Gv) { return -(1.0 + e) * Gv; });
    }

    // A restitution PER ACTIVE ROW: G q-dot+ = -e_i G q-dot- row by row, e with one entry
    // per row of constraint_rows() (refused otherwise). impact(e) is the case of equal
    // entries.
    std::vector<value_t> impact(std::vector<value_t> const& e)
    {
        require_row_count(e, "impact");
        return impact_with([&e](size_t i, value_t Gv) { return -(1.0 + e[i]) * Gv; });
    }

    // The impact onto PRESCRIBED row velocities: G q-dot+ = target, one entry per row of
    // constraint_rows() (refused otherwise). The impulse and the energy change follow as
    // for impact(e); a target that asks a row for more than it had before adds energy,
    // so a rebound is at most the closing velocity -- the caller's choice to make.
    std::vector<value_t> impact_to(std::vector<value_t> const& target)
    {
        require_row_count(target, "impact_to");
        return impact_with([&target](size_t i, value_t Gv) { return target[i] - Gv; });
    }

    // The impulse Λ itself given, one entry per row of constraint_rows() (refused
    // otherwise), in the convention of impact(): q-dot+ = q-dot- - M⁻¹ Gᵀ Λ. Which
    // velocities it leaves is the caller's business (detail::landing_rates()).
    void apply_impulse(std::vector<value_t> const& Lambda)
    {
        require_row_count(Lambda, "apply_impulse");
        auto const rc = tree_.dof_coords();
        size_t const n = rc.size();
        if (n == 0 || Lambda.empty()) return;
        std::vector<value_t> const G = constraint_jacobian(rc);
        std::vector<value_t> p(n, 0.0), qd(n);
        for (size_t i = 0; i < Lambda.size(); ++i)
            for (size_t k = 0; k < n; ++k)
                p[k] -= G[i * n + k] * Lambda[i];
        std::vector<value_t> const dq =
            hd::ga::lu_solve(tree_.assemble_mass_bias(rc).first, p, n);
        for (size_t k = 0; k < n; ++k)
            qd[k] = tree_.coord_rate(rc[k]) + dq[k];
        write_rates(rc, qd);
    }

    // The velocities of the active rows, G q-dot = d/dt residual() (constraint_rows()
    // entries, the rows' order): what an impact acts on. For a coincidence, the relative
    // world velocity of the two anchors.
    std::vector<value_t> constraint_rates()
    {
        auto const rc = tree_.dof_coords();
        size_t const n = rc.size();
        size_t const m = constraint_rows();
        std::vector<value_t> Gv(m, 0.0);
        if (n == 0 || m == 0) return Gv;
        std::vector<value_t> const G = constraint_jacobian(rc);
        for (size_t i = 0; i < m; ++i)
            for (size_t k = 0; k < n; ++k)
                Gv[i] += G[i * n + k] * tree_.coord_rate(rc[k]);
        return Gv;
    }

    // touchdown in one call: switch constraint c on and resolve the velocities it now
    // demands (impact with restitution e). The anchors must already coincide (g ~ 0 for
    // that constraint) -- an impact fixes velocities, not positions.
    std::vector<value_t> activate_loop_with_impact(size_t c, value_t e = 0.0)
    {
        set_loop_active(c, true);
        return impact(e);
    }

  private:

    // the impact map, the bottom right-hand side given row by row from the row's velocity
    // G q-dot- (shared by impact(e), impact(e_rows) and impact_to)
    template <typename Rhs> std::vector<value_t> impact_with(Rhs const& rhs)
    {
        auto const rc = tree_.dof_coords();
        size_t const n = rc.size();
        size_t const m = constraint_rows();
        if (n == 0 || m == 0) return {};

        auto const mb = tree_.assemble_mass_bias(rc); // M (n*n); the bias is unused
        std::vector<value_t> const& M = mb.first;
        std::vector<value_t> const G = constraint_jacobian(rc);

        std::vector<value_t> qd(n), Gv(m, 0.0);
        for (size_t k = 0; k < n; ++k)
            qd[k] = tree_.coord_rate(rc[k]);
        for (size_t i = 0; i < m; ++i)
            for (size_t k = 0; k < n; ++k)
                Gv[i] += G[i * n + k] * qd[k];

        std::vector<value_t> const zero(n, 0.0);
        std::vector<value_t> gb(m);
        for (size_t i = 0; i < m; ++i)
            gb[i] = rhs(i, Gv[i]);

        std::vector<value_t> Lambda;
        std::vector<value_t> const dq =
            hd::ga::kkt_solve(M, G, zero, gb, n, m, &Lambda, nullptr, rank_of(rc, G));
        for (size_t k = 0; k < n; ++k)
            qd[k] += dq[k];
        write_rates(rc, qd);
        return Lambda;
    }

    // How many of the rows G (over the coordinates rc) hold by themselves
    // (hd::ga::detail::constraint_rank()): the same answer for the forces, the velocities
    // and the position correction.
    size_t rank_of(std::vector<coord> const& rc, std::vector<value_t> const& G) const
    {
        if (G.empty()) return 0;
        std::vector<char> angular, shift;
        angular.reserve(G.size() / rc.size());
        shift.reserve(rc.size());
        for (auto const& lc : loops_)
            for (size_t i = 0; lc.active && i < rows_of(lc); ++i)
                angular.push_back(lc.type == constraint3dp::frame && i >= 3);
        for (auto const& c : rc) {
            twist3dp const screw = tree_.screw_of(c);
            shift.push_back(!(screw.vx != value_t(0.0) || screw.vy != value_t(0.0) ||
                              screw.vz != value_t(0.0)));
        }
        value_t k2 = 0.0; // the largest squared radius of gyration, tr(J) / (2 m)
        for (size_t i = 0; i < tree_.size(); ++i) {
            body3dp const& b = tree_.body_props(i);
            auto const v = b.I.view();
            if (b.mass > 0.0)
                k2 = std::max(k2, value_t(0.5) * (v[3, 0] + v[4, 1] + v[5, 2]) / b.mass);
        }
        return hd::ga::detail::constraint_rank(G, angular.size(), rc.size(), angular,
                                               shift, std::sqrt(double(k2)));
    }

    // the smallest change of the coordinates rc that gives the rows G the change b, G⁺ b
    std::vector<value_t> corrected(std::vector<coord> const& rc,
                                   std::vector<value_t> const& G,
                                   std::vector<value_t> const& b) const
    {
        return hd::ga::minnorm_solve(G, b, rc.size(), nullptr, 1.0e-12, rank_of(rc, G));
    }

    void require_row_count(std::vector<value_t> const& v, char const* what)
    {
        if (v.size() != constraint_rows())
            throw std::invalid_argument(std::string("closed_loop_system3dp::") + what +
                                        ": " + std::to_string(v.size()) + " values for " +
                                        std::to_string(constraint_rows()) +
                                        " active rows");
    }

    // world-coordinate, unitized (w = 1) position of an anchor point of a tree frame
    vec3dp anchor_world(size_t frame, vec3dp const& anchor)
    {
        return unitize(move3dp(anchor, tree_.get_pos_trafo(frame, 0)));
    }

    // the world direction of a frame's z axis (w = 0): the normal of an on_plane
    // constraint's plane, given the frame's world motor
    static vec3dp plane_normal(mvec3dp_e const& M)
    {
        vec3dp const n = move3dp(vec3dp{0.0, 0.0, 1.0, 0.0}, M);
        return vec3dp{n.x, n.y, n.z, 0.0};
    }

    static value_t dot3(vec3dp const& a, vec3dp const& b)
    {
        return a.x * b.x + a.y * b.y + a.z * b.z;
    }

    // a frame's axis i (0, 1, 2: x, y, z) as a world direction (w = 0)
    static vec3dp frame_axis(mvec3dp_e const& M, int i)
    {
        vec3dp const e{value_t(i == 0), value_t(i == 1), value_t(i == 2), value_t(0.0)};
        vec3dp const a = move3dp(e, M);
        return vec3dp{a.x, a.y, a.z, 0.0};
    }

    static bool is_round(constraint3dp t)
    {
        return t == constraint3dp::rolling_ball || t == constraint3dp::wheel_on_plane ||
               t == constraint3dp::rolling_wheel;
    }
    static bool is_wheel(constraint3dp t)
    {
        return t == constraint3dp::wheel_on_plane || t == constraint3dp::rolling_wheel;
    }

    // A round body on its plane (the kinds above, and on_plane as a ball of radius
    // `length`): the plane's normal n and tangents t1, t2 (frame b's z, x, y axes), the
    // body's centre P, the contact point C -- a ball's P - a n, a wheel's P + a d with d
    // the unit rejection of -n from its axis u (frame a's z axis) -- and, with rates,
    // the velocity of C relative to the body's material point there, C-dot - V(C), the
    // term its acceleration rows need. Frame b is fixed (its normal does not turn).
    struct round_contact {
        vec3dp n, t1, t2, P, C, Cdot_rel;
    };
    round_contact round_geometry(loop_constraint3dp const& lc,
                                 dynamic_system3dp::world_pass const& w, bool rates)
    {
        // frame b is fixed: no degree of freedom above it (refused when the loop was
        // added) and no driven joint, which may be prescribed after that
        for (size_t f = lc.frame_b;; f = tree_.parent(f)) {
            if (tree_.is_driven(f))
                throw std::invalid_argument(
                    "closed_loop_system3dp: a ball or a wheel rolls or slides on a fixed "
                    "plane only (frame b moves)");
            if (tree_.parent(f) == f) break;
        }
        round_contact r;
        r.n = frame_axis(w.M[lc.frame_b], 2);
        r.t1 = frame_axis(w.M[lc.frame_b], 0);
        r.t2 = frame_axis(w.M[lc.frame_b], 1);
        r.P = unitize(move3dp(lc.anchor_a, w.M[lc.frame_a]));
        value_t const a = lc.length;
        twist3dp const& V = w.V[lc.frame_a];
        vec3dp Cdot{};
        if (is_wheel(lc.type)) {
            vec3dp const u = frame_axis(w.M[lc.frame_a], 2);
            value_t const nu = dot3(r.n, u);
            vec3dp const wv{r.n.x - nu * u.x, r.n.y - nu * u.y, r.n.z - nu * u.z, 0.0};
            value_t const wn = std::sqrt(dot3(wv, wv));
            if (!(wn > value_t(1e-12)))
                throw std::runtime_error(
                    "closed_loop_system3dp: a wheel lying flat on its "
                    "plane touches it along its rim, not at a point");
            r.C = vec3dp{r.P.x - a * wv.x / wn, r.P.y - a * wv.y / wn,
                         r.P.z - a * wv.z / wn, 1.0};
            if (rates) {
                // d = -w / |w|, w = n - (n . u) u, n fixed and u-dot = omega x u
                vec3dp const ud = dynamic_system3dp::velocity_field(V, u);
                value_t const nud = dot3(r.n, ud);
                vec3dp const wd{-nud * u.x - nu * ud.x, -nud * u.y - nu * ud.y,
                                -nud * u.z - nu * ud.z, 0.0};
                value_t const along = dot3(wd, wv) / (wn * wn);
                vec3dp const dd{-(wd.x - along * wv.x) / wn, -(wd.y - along * wv.y) / wn,
                                -(wd.z - along * wv.z) / wn, 0.0};
                vec3dp const vP = dynamic_system3dp::velocity_field(V, r.P);
                Cdot = vec3dp{vP.x + a * dd.x, vP.y + a * dd.y, vP.z + a * dd.z, 0.0};
            }
        }
        else {
            r.C = vec3dp{r.P.x - a * r.n.x, r.P.y - a * r.n.y, r.P.z - a * r.n.z, 1.0};
            if (rates) Cdot = dynamic_system3dp::velocity_field(V, r.P);
        }
        if (rates) {
            vec3dp const vC = dynamic_system3dp::velocity_field(V, r.C);
            r.Cdot_rel = vec3dp{Cdot.x - vC.x, Cdot.y - vC.y, Cdot.z - vC.z, 0.0};
        }
        return r;
    }

    // the point friction acts at: an on_plane constraint's (anchor a, or a ball's lowest
    // point), a sliding wheel's
    vec3dp friction_point(loop_constraint3dp const& lc,
                          dynamic_system3dp::world_pass const& w)
    {
        if (lc.type == constraint3dp::wheel_on_plane)
            return round_geometry(lc, w, false).C;
        vec3dp const Pa = unitize(move3dp(lc.anchor_a, w.M[lc.frame_a]));
        if (lc.length == 0.0) return Pa;
        vec3dp const n = plane_normal(w.M[lc.frame_b]);
        return vec3dp{Pa.x - lc.length * n.x, Pa.y - lc.length * n.y,
                      Pa.z - lc.length * n.z, 1.0};
    }

    // the sliding velocity of an on_plane constraint's point at the pass's state (see
    // slip_velocity(c))
    vec3dp slip_velocity(loop_constraint3dp const& lc,
                         dynamic_system3dp::world_pass const& w)
    {
        vec3dp const Pa = friction_point(lc, w);
        vec3dp const va = dynamic_system3dp::velocity_field(w.V[lc.frame_a], Pa);
        vec3dp const vb = dynamic_system3dp::velocity_field(w.V[lc.frame_b], Pa);
        vec3dp const n = plane_normal(w.M[lc.frame_b]);
        vec3dp const v{va.x - vb.x, va.y - vb.y, va.z - vb.z, 0.0};
        value_t const vn = dot3(n, v);
        return vec3dp{v.x - vn * n.x, v.y - vn * n.y, v.z - vn * n.z, 0.0};
    }

    bool slip_at_rest(loop_constraint3dp const& lc,
                      dynamic_system3dp::world_pass const& w)
    {
        vec3dp const va =
            dynamic_system3dp::velocity_field(w.V[lc.frame_a], friction_point(lc, w));
        vec3dp const v = slip_velocity(lc, w);
        return std::sqrt(dot3(v, v)) <=
               value_t(1e-12) * (value_t(1.0) + std::sqrt(dot3(va, va)));
    }

    vec3dp slip_direction(size_t c, dynamic_system3dp::world_pass const& w)
    {
        auto const& lc = loops_.at(c);
        vec3dp const s = (loop_slip_held_[c] || slip_at_rest(lc, w))
                             ? loop_slip_hint_[c]
                             : slip_velocity(lc, w);
        value_t const sn = std::sqrt(dot3(s, s));
        return (sn > 0.0) ? vec3dp{s.x / sn, s.y / sn, s.z / sn, 0.0} : vec3dp{};
    }

    // whether an active on_plane constraint carries friction (the non-symmetric solve)
    bool friction_active() const
    {
        for (size_t c = 0; c < loops_.size(); ++c)
            if (loops_[c].active && loop_mu_[c] > 0.0) return true;
        return false;
    }

    // Euclidean separation of two unitized points: the bulk norm of their difference (a
    // direction, w = 0)
    static value_t separation(vec3dp const& Pa, vec3dp const& Pb)
    {
        return value_t(bulk_nrm(vec3dp{Pa.x - Pb.x, Pa.y - Pb.y, Pa.z - Pb.z, 0.0}));
    }

    // unit direction from P_b to P_a (the rod axis of a distance constraint)
    static vec3dp rod_axis(vec3dp const& Pa, vec3dp const& Pb)
    {
        value_t const L = separation(Pa, Pb);
        return vec3dp{(Pa.x - Pb.x) / L, (Pa.y - Pb.y) / L, (Pa.z - Pb.z) / L, 0.0};
    }

    // Relative rotation of frame fa against frame fb as a world-frame rotation vector
    // (axis * angle, w = 0), from the world motor that carries frame b's orientation to
    // frame a's, M_a (x) rrev(M_b). The motor is rexp(1/2 B), so the rotation vector is
    // twice the log's weight (direction) part -- the translation lives in the bulk. Its
    // time derivative at closure is the difference of the world angular velocities,
    // which is what the frame kind's angular rows of G carry.
    //
    // Motors double-cover the motions: M and -M move everything identically, and a joint
    // passing through +-pi puts its motor on the far sheet, so the relative motor of two
    // frames with EQUAL orientation can arrive as -1. Its log would then report a full
    // turn as the residual and the position projection would "close" it by turning
    // joints through whole revolutions (measured in 2D as a sudden energy jump).
    // Normalising the sign so the identity-like component is positive picks the near
    // sheet -- and that component is the PSEUDOSCALAR, the rgpr identity (the scalar
    // part of the identity motor is zero here; testing gr0 instead broke the closure).
    vec3dp relative_rotation(size_t fa, size_t fb)
    {
        auto M = rgpr(tree_.get_pos_trafo(fa, 0), rrev(tree_.get_pos_trafo(fb, 0)));
        if (value_t(gr4(M)) < 0.0) M = -M;
        twist3dp const B = rlog(M);
        return vec3dp{value_t(2.0) * B.vx, value_t(2.0) * B.vy, value_t(2.0) * B.vz, 0.0};
    }

    // write coordinate rates into the tree (per coordinate, then refresh each joint once)
    void write_rates(std::vector<coord> const& rc, std::vector<value_t> const& rates)
    {
        for (size_t k = 0; k < rc.size(); ++k)
            tree_.set_coord_rate(rc[k], rates[k]);
        for (auto const& c : rc)
            tree_.apply_joint_state(c.frame);
    }

    // Solve the bordered acceleration-level KKT system for q-ddot (and lambda) at the
    // current state -- see joint_accelerations(). `rc` is the coordinate list (all dof
    // coordinates for dynamics). Reuses the open-loop M / tau (assemble_mass_bias), G
    // (constraint_jacobian) and -G-dot q-dot (constraint_bias).
    std::vector<value_t> kkt_dynamics(std::vector<coord> const& rc,
                                      std::vector<value_t>* lambda_out)
    {
        size_t const n = rc.size();
        size_t const m = constraint_rows();

        // M (n*n) and tau (n) from the open-loop assembly; this also runs the bias pass
        // (zeroes the chain's relative accel twists), the q-ddot = 0 state
        // constraint_bias() needs below.
        auto const mb = tree_.assemble_mass_bias(rc);
        std::vector<value_t> const& M = mb.first;
        std::vector<value_t> const& tau = mb.second;

        std::vector<value_t> const G = constraint_jacobian(rc);
        std::vector<value_t> const gd = constraint_bias(); // G-dot q-dot (m)

        std::vector<value_t> gbias(m);
        for (size_t c = 0; c < m; ++c)
            gbias[c] = -gd[c];

        if (!friction_active())
            return hd::ga::kkt_solve(M, G, tau, gbias, n, m, lambda_out, nullptr,
                                     rank_of(rc, G));
        return friction_dynamics(rc, M, G, tau, gbias, lambda_out);
    }

    // The dynamics with SLIDING FRICTION. A sliding on_plane row r pushes with -lambda_r
    // n and rubs with mu lambda_r s at its point, so the force side carries the row
    //
    //     W_r = G_r - mu s . (dP_a/dq - dP_b/dq)        (dP_b at P_a: frame b's point)
    //
    // while the constraint side keeps G_r:  M q-ddot + Wᵀ lambda = tau,  G q-ddot =
    // gbias -- solved, and Painleve's paradox refused, by detail::friction_solve().
    std::vector<value_t>
    friction_dynamics(std::vector<coord> const& rc, std::vector<value_t> const& M,
                      std::vector<value_t> const& G, std::vector<value_t> const& tau,
                      std::vector<value_t> const& gbias, std::vector<value_t>* lambda_out)
    {
        std::vector<hd::ga::detail::sliding_row> sliding;
        std::vector<value_t> const W = friction_rows(rc, G, sliding);
        return hd::ga::detail::friction_solve(M, G, W, tau, gbias, sliding,
                                              rank_of(rc, G), "closed_loop_system3dp",
                                              lambda_out);
    }

    // W of friction_dynamics; sliding: per row, the loop behind a sliding row, or -1
    std::vector<value_t> friction_rows(std::vector<coord> const& rc,
                                       std::vector<value_t> const& G,
                                       std::vector<hd::ga::detail::sliding_row>& sliding)
    {
        size_t const n = rc.size();
        auto const w = tree_.world_forward_pass();
        std::vector<twist3dp> S(n);
        for (size_t k = 0; k < n; ++k)
            S[k] = move3dp(tree_.screw_of(rc[k]), w.M[rc[k].frame]);

        std::vector<value_t> W = G;
        sliding.assign(constraint_rows(), {});
        size_t r = 0;
        for (size_t c = 0; c < loops_.size(); ++c) {
            auto const& lc = loops_[c];
            if (!lc.active) continue;
            if (loop_mu_[c] > 0.0) {
                vec3dp const s = slip_direction(c, w);
                if (dot3(s, s) > 0.0) {
                    vec3dp const Pa = friction_point(lc, w);
                    for (size_t k = 0; k < n; ++k) {
                        size_t const j = rc[k].frame;
                        vec3dp dP{};
                        if (tree_.is_ancestor(j, lc.frame_a))
                            dP = dynamic_system3dp::velocity_field(S[k], Pa);
                        if (tree_.is_ancestor(j, lc.frame_b)) {
                            vec3dp const db = dynamic_system3dp::velocity_field(S[k], Pa);
                            dP = vec3dp{dP.x - db.x, dP.y - db.y, dP.z - db.z, 0.0};
                        }
                        W[r * n + k] -= loop_mu_[c] * dot3(s, dP);
                    }
                    sliding[r] = {int(c), loop_one_sided_[c] != 0};
                }
            }
            r += rows_of(lc);
        }
        return W;
    }

    // Second time derivative of the residual at the CURRENT accel-twist configuration,
    // one block per active constraint (length m): the relative anchor acceleration for
    // the point rows; for distance
    //
    //     n . (a_a - a_b) + (|v_rel|^2 - (n . v_rel)^2) / |d|      n = d / |d|
    //
    // (the transverse relative velocity's centripetal term); for the angular rows of
    // frame the relative world angular acceleration (the weight slots of the world
    // acceleration twists). With every dof joint's relative accel twist zeroed this is
    // G-dot q-dot (constraint_bias); with the driven accelerations prescribed it is what
    // solve_accelerations needs.
    std::vector<value_t> relative_accelerations()
    {
        std::vector<value_t> gd(constraint_rows(), 0.0);
        // one forward pass for every frame's world motor and twists (a point query per
        // anchor walked to the root again)
        auto const w = tree_.world_forward_pass();
        size_t r = 0;
        for (auto const& lc : loops_) {
            if (!lc.active) continue;
            vec3dp const Pa = unitize(move3dp(lc.anchor_a, w.M[lc.frame_a]));
            vec3dp const Pb = unitize(move3dp(lc.anchor_b, w.M[lc.frame_b]));
            vec3dp const aa =
                dynamic_system3dp::accel_field(w.V[lc.frame_a], w.A[lc.frame_a], Pa);
            vec3dp const ab =
                dynamic_system3dp::accel_field(w.V[lc.frame_b], w.A[lc.frame_b], Pb);
            switch (lc.type) {
                case constraint3dp::coincidence:
                    gd[r++] = aa.x - ab.x;
                    gd[r++] = aa.y - ab.y;
                    gd[r++] = aa.z - ab.z;
                    break;
                case constraint3dp::distance: {
                    vec3dp const n = rod_axis(Pa, Pb);
                    value_t const L = separation(Pa, Pb);
                    vec3dp const va =
                        dynamic_system3dp::velocity_field(w.V[lc.frame_a], Pa);
                    vec3dp const vb =
                        dynamic_system3dp::velocity_field(w.V[lc.frame_b], Pb);
                    value_t const vx = va.x - vb.x, vy = va.y - vb.y, vz = va.z - vb.z;
                    value_t const vn = n.x * vx + n.y * vy + n.z * vz;
                    gd[r++] = n.x * (aa.x - ab.x) + n.y * (aa.y - ab.y) +
                              n.z * (aa.z - ab.z) +
                              (vx * vx + vy * vy + vz * vz - vn * vn) / L;
                    break;
                }
                case constraint3dp::frame: {
                    gd[r++] = aa.x - ab.x;
                    gd[r++] = aa.y - ab.y;
                    gd[r++] = aa.z - ab.z;
                    twist3dp const Aa = w.A[lc.frame_a];
                    twist3dp const Ab = w.A[lc.frame_b];
                    gd[r++] = Aa.vx - Ab.vx;
                    gd[r++] = Aa.vy - Ab.vy;
                    gd[r++] = Aa.vz - Ab.vz;
                    break;
                }
                case constraint3dp::on_plane: {
                    // d2/dt2 [n . d], d = P_a - P_b: n . d'' + 2 n' . d' + n'' . d
                    vec3dp const n = plane_normal(w.M[lc.frame_b]);
                    vec3dp const nd =
                        dynamic_system3dp::velocity_field(w.V[lc.frame_b], n);
                    vec3dp const ndd = dynamic_system3dp::accel_field(w.V[lc.frame_b],
                                                                      w.A[lc.frame_b], n);
                    vec3dp const va =
                        dynamic_system3dp::velocity_field(w.V[lc.frame_a], Pa);
                    vec3dp const vb =
                        dynamic_system3dp::velocity_field(w.V[lc.frame_b], Pb);
                    vec3dp const d{Pa.x - Pb.x, Pa.y - Pb.y, Pa.z - Pb.z, 0.0};
                    vec3dp const dd{va.x - vb.x, va.y - vb.y, va.z - vb.z, 0.0};
                    vec3dp const ddd{aa.x - ab.x, aa.y - ab.y, aa.z - ab.z, 0.0};
                    gd[r++] = dot3(n, ddd) + 2.0 * dot3(nd, dd) + dot3(ndd, d);
                    break;
                }
                case constraint3dp::rolling_ball:
                case constraint3dp::rolling_wheel:
                case constraint3dp::wheel_on_plane: {
                    // d/dt of the material velocity at the moving contact point C:
                    // the material acceleration there, plus omega x (C-dot - V(C)) --
                    // the contact point moving over the body (frame b is fixed)
                    auto const rg = round_geometry(lc, w, true);
                    vec3dp const ac = dynamic_system3dp::accel_field(
                        w.V[lc.frame_a], w.A[lc.frame_a], rg.C);
                    vec3dp const wc =
                        dynamic_system3dp::velocity_field(w.V[lc.frame_a], rg.Cdot_rel);
                    vec3dp const acc{ac.x + wc.x, ac.y + wc.y, ac.z + wc.z, 0.0};
                    if (lc.type != constraint3dp::wheel_on_plane) {
                        gd[r++] = dot3(rg.t1, acc);
                        gd[r++] = dot3(rg.t2, acc);
                    }
                    gd[r++] = dot3(rg.n, acc);
                    break;
                }
            }
        }
        return gd;
    }

    // Velocity-product term G-dot q-dot (length m): relative_accelerations() at
    // q-ddot = 0. With every dof joint's relative accel twist zeroed, point_acceleration
    // returns exactly the Coriolis/centripetal part.
    std::vector<value_t> constraint_bias()
    {
        for (size_t const j : tree_.dof_joints())
            tree_.set_accel_twist(j, twist3dp{});
        return relative_accelerations();
    }

    // Project the coordinate rates onto the constraint tangent space (enforce G q-dot =
    // 0): q-dot <- q-dot - G⁺(G q-dot). Removes velocity drift with no energy injection.
    void project_velocities(std::vector<coord> const& rc)
    {
        size_t const n = rc.size();
        size_t const m = constraint_rows();
        std::vector<value_t> const G = constraint_jacobian(rc);

        std::vector<value_t> qd(n), Gv(m, 0.0);
        for (size_t k = 0; k < n; ++k)
            qd[k] = tree_.coord_rate(rc[k]);
        for (size_t i = 0; i < m; ++i)
            for (size_t k = 0; k < n; ++k)
                Gv[i] += G[i * n + k] * qd[k];

        std::vector<value_t> const dqd = corrected(rc, G, Gv); // G⁺(G q-dot)
        for (size_t k = 0; k < n; ++k)
            qd[k] -= dqd[k];
        write_rates(rc, qd);
    }

    // the dof coordinates NOT belonging to a `driven` joint -- the ones assemble() /
    // the solvers solve for
    std::vector<coord> dependent_coords(std::vector<size_t> const& driven) const
    {
        std::vector<coord> dep;
        for (auto const& c : tree_.dof_coords()) {
            bool is_driven = false;
            for (size_t const d : driven)
                if (d == c.frame) {
                    is_driven = true;
                    break;
                }
            if (!is_driven) dep.push_back(c);
        }
        return dep;
    }

    // Constraint Jacobian G (m x ndep, row-major), m = constraint_rows(), columns
    // indexed by the coordinates `dep`, one row block per active constraint. The point
    // rows of column k are the relative partial velocity of the two anchors w.r.t.
    // coordinate dep[k]:
    //
    //     dP_a/dq_j - dP_b/dq_j = velocity_field(S_j, P_a) - velocity_field(S_j, P_b)
    //
    // (each term present only when the coordinate's joint is an ancestor of the
    // anchor's frame), where S_j is the coordinate's world screw -- the SAME column that
    // builds the open-loop mass matrix and bias forces (assemble_mass_bias). The
    // distance row is that relative velocity projected on the rod axis n; the angular
    // rows of frame are the relative angular rate, the weight slots (vx, vy, vz) of the
    // world screw with the same ancestor test.
    std::vector<value_t> constraint_jacobian(std::vector<coord> const& dep)
    {
        size_t const m = constraint_rows();
        size_t const ndep = dep.size();
        std::vector<value_t> G(m * ndep, 0.0);

        // one forward pass for every frame's world motor (world_screw and anchor_world
        // walked each coordinate's and each anchor's frame to the root again)
        auto const w = tree_.world_forward_pass();
        std::vector<twist3dp> S(ndep);
        for (size_t k = 0; k < ndep; ++k)
            S[k] = move3dp(tree_.screw_of(dep[k]), w.M[dep[k].frame]);

        size_t r = 0;
        for (auto const& lc : loops_) {
            if (!lc.active) continue;
            vec3dp const Pa = unitize(move3dp(lc.anchor_a, w.M[lc.frame_a]));
            vec3dp const Pb = unitize(move3dp(lc.anchor_b, w.M[lc.frame_b]));
            vec3dp const n = (lc.type == constraint3dp::distance) ? rod_axis(Pa, Pb)
                             : (lc.type == constraint3dp::on_plane)
                                 ? plane_normal(w.M[lc.frame_b])
                                 : vec3dp{};
            round_contact const rg =
                is_round(lc.type) ? round_geometry(lc, w, false) : round_contact{};
            for (size_t k = 0; k < ndep; ++k) {
                size_t const j = dep[k].frame;
                bool const on_a = tree_.is_ancestor(j, lc.frame_a);
                bool const on_b = tree_.is_ancestor(j, lc.frame_b);
                vec3dp dPa{};
                vec3dp dPb{};
                if (on_a) dPa = dynamic_system3dp::velocity_field(S[k], Pa);
                if (on_b) dPb = dynamic_system3dp::velocity_field(S[k], Pb);
                value_t const dx = dPa.x - dPb.x, dy = dPa.y - dPb.y, dz = dPa.z - dPb.z;
                switch (lc.type) {
                    case constraint3dp::coincidence:
                        G[(r + 0) * ndep + k] = dx;
                        G[(r + 1) * ndep + k] = dy;
                        G[(r + 2) * ndep + k] = dz;
                        break;
                    case constraint3dp::distance:
                        G[r * ndep + k] = n.x * dx + n.y * dy + n.z * dz;
                        break;
                    case constraint3dp::frame: {
                        G[(r + 0) * ndep + k] = dx;
                        G[(r + 1) * ndep + k] = dy;
                        G[(r + 2) * ndep + k] = dz;
                        value_t const sa = on_a ? 1.0 : 0.0, sb = on_b ? 1.0 : 0.0;
                        G[(r + 3) * ndep + k] = (sa - sb) * S[k].vx;
                        G[(r + 4) * ndep + k] = (sa - sb) * S[k].vy;
                        G[(r + 5) * ndep + k] = (sa - sb) * S[k].vz;
                        break;
                    }
                    case constraint3dp::on_plane: {
                        // d/dq [n . (P_a - P_b)]: the normal component of the relative
                        // partial velocity, and the plane's normal turning with frame b
                        value_t gk = n.x * dx + n.y * dy + n.z * dz;
                        if (on_b) {
                            vec3dp const dn = dynamic_system3dp::velocity_field(S[k], n);
                            gk += dn.x * (Pa.x - Pb.x) + dn.y * (Pa.y - Pb.y) +
                                  dn.z * (Pa.z - Pb.z);
                        }
                        G[r * ndep + k] = gk;
                        break;
                    }
                    case constraint3dp::rolling_ball:
                    case constraint3dp::rolling_wheel:
                    case constraint3dp::wheel_on_plane: {
                        // the body's material velocity at the contact point, in the
                        // plane's tangents and normal (frame b is fixed: nothing on b)
                        vec3dp const dC =
                            on_a ? dynamic_system3dp::velocity_field(S[k], rg.C)
                                 : vec3dp{};
                        if (lc.type == constraint3dp::wheel_on_plane)
                            G[r * ndep + k] = dot3(rg.n, dC);
                        else {
                            G[(r + 0) * ndep + k] = dot3(rg.t1, dC);
                            G[(r + 1) * ndep + k] = dot3(rg.t2, dC);
                            G[(r + 2) * ndep + k] = dot3(rg.n, dC);
                        }
                        break;
                    }
                }
            }
            r += rows_of(lc);
        }
        return G;
    }
};

} // namespace hd::ga::pga
