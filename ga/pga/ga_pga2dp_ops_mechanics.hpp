#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "../detail/ga_solver.hpp" // hd::ga::lu_decomp / lu_backsubs / det
#include "../ga_usr_types.hpp"     // value_t type aliases
#include "../ga_usr_utilities.hpp" // hd::ga::rk4_step (shared RK4 integrator)
#include "../ga_value_t.hpp"       // for value_t used in convenience type alias
#include "fmt/format.h"            // fmt::format (the refusals' messages)
#include "ga_pga2dp_ops.hpp"

#include <algorithm> // std::find, std::min, std::max
#include <array>
#include <cmath>      // std::abs
#include <functional> // std::function (time-varying applied wrench)
#include <limits>     // std::numeric_limits
#include <mdspan>
#include <span> // std::span (per-frame coordinate lists)
#include <stdexcept>
#include <string>
#include <unordered_map> // std::unordered_map (frame name -> index)
#include <utility>       // std::pair, std::move (assemble_mass_bias return)
#include <vector>

/////////////////////////////////////////////////////////////////////////////////////////
// provides pga2dp rigid-body mechanics, built on the pga2dp ops:
//
// The classes form ONE inheritance chain, each layer adding state to the one below;
// pick the lowest that answers the question.
//
// - static_frame2dp     -> one frame posed vs. its parent (name + pose2dp)
// - static_system2dp    -> a tree of them: add_frame(), index_of(), frame(), parent(),
//                          get_pos_trafo() between any two frames
// - kinematic_system2dp -> + a relative twist per frame: set_state()/set_twist(),
//                          point_velocity(), point_acceleration(), twist_world()
// - dynamic_system2dp   -> + mass and forces: add_body(), add_revolute_body(),
//                          add_prismatic_body(), step(), and the read-offs below
//
// Value types the chain is built from:
//
// - Inertia2dp<T>       -> the body inertia map (3x3); get_point_inertia(),
//                          get_plate_inertia(), get_disc_inertia(), get_inertia_inverse()
// - pose2dp             -> a frame's pose vs. its parent
// - kin_state2dp        -> its momentary velocity / acceleration
// - body2dp             -> a body's inertial record; make_plate_body(),
//                          make_disc_body(), make_point_body2dp(),
//                          make_body_from_inertia()
// - joint2dp /          -> the reduced-coordinate joint of a body vs. its parent
//   joint_state2dp
// - joint_range2dp      -> where a 1-dof joint MAY GO (an interval on q plus the
//                          one-sided STOP that realizes it; neutral value
//                          (-inf, +inf) with no stop, i.e. the unrestricted joint).
//                          is_unrestricted() asks whether it says anything at all
// - joint_drive2dp      -> what its actuator CAN DELIVER (force / rate / rate-change
//                          bounds, reflected inertia; neutral value an ideal drive)
// - grounded_spring2dp  -> the body-point-to-ground spring/damper element
// - screw_axis2dp       -> Chasles' axis of a motor or a twist; screw_axis()
// - screw_system2dp     -> span and Lie closure of a set of joint screws; screw_system()
//
// Free functions:
//
// - motor_from_pose2dp() / pose2dp_from_motor() -> the pose <-> motor converters
// - moment_about(R, F)  -> the torque of a force line about a point
// - couple(M)           -> the wrench of a torque alone (ga_pga2dp_ops.hpp)
// - compute_omega_dot() -> the angular acceleration of a moving frame
// - linearize(sys, opt) -> M dq'' + (D + G) dq' + (K + N) dq = 0 about the state
//                          (linearize_options2dp in, linearization2dp out)
// - modal_analysis(sys) -> the normal modes K phi = omega^2 M phi about an equilibrium
//                          (modes2dp)
//
// Read-offs on dynamic_system2dp (the ones an external law consumes):
//
// - total_mass(), centre_of_mass(), centre_of_mass_velocity(),
//   centre_of_mass_acceleration()
// - gravity_wrench()                -> gravity as ONE wrench
// - kinetic_energy(), potential_energy(), total_energy(), momentum_world()
// - total_momentum()                -> the whole mechanism's momentum as ONE bivector
// - jacobian_columns() / jacobian() -> a frame's space or body Jacobian
// - mass_matrix(), mass_bias()      -> the joint-space equation of motion
// - mass_bias_direct()              -> the same, by the O(n^3) reference sum
// - joint_accelerations()           -> forward dynamics, articulated-body algorithm
// - inverse_dynamics(qdd)           -> the joint forces for qdd, recursive Newton-Euler
// - coriolis_matrix()               -> C(q, qdot), Mdot - 2C skew
// - joint_torques()                 -> the registered actuator torques, per coordinate
//
// The joint's own specification: set_joint_range(), set_joint_drive() -- both
// validate, and set_joint() clamps into the range.
//
// Force elements: set_joint_spring_damper(), set_applied_wrench(), set_joint_torque(),
// add_grounded_spring(), set_driven_rate(), and the protected extra_wrenches() seam a
// subclass overrides for application-specific wrenches.
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::pga {

// Forward declaration of the (optional) closed-loop layer in
// ga_pga2dp_ops_constraints.hpp. dynamic_system2dp grants it friendship so the
// constrained KKT / assembly solver can reuse the tree's private assembly seam
// (assemble_mass_bias, the joint screws, dof_joints/is_ancestor, apply_joint_state)
// WITHOUT widening the open-loop public API. Open-loop users never include the
// constraints header.
class closed_loop_system2dp;

////////////////////////////////////////////////////////////////////////////////
// Moment of a force line about a point.
//
// A force f applied at the point P is the line F = wdg(P, f) (ga_docu, "Modeling
// force and torque"): its weight carries f, its bulk (the e12 component) the moment
// about the origin. The moment about an arbitrary point R is
//
//     tau_F(R) = bulk[(Q - R) ^ f]      Q any point on F (eq. action_line_moment_simple)
//              = bulk(F) - r ^ att(F)   r = the direction O -> R
//
// since bulk(F) = q ^ f and the wedge is linear -- so no point on the line has to be
// found. The result is a FREE bivector (weight zero) whose e12 component (.z) is the
// scalar torque of F at R, with the physical sign (r x f). The planar incidence R ^ F
// (eq. action_line_moment_planar) is the same quantity up to the orientation of the
// pseudoscalar: wdg(R, F) returns -tau_F(R) in this algebra's e321, so use this
// function when the sign matters. Force lines add, so moment_about(R, sum of force
// lines) is the resultant torque about R, and a body pivoted at R is in static
// equilibrium when it vanishes. Same expression as the 3D case.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dp<T> moment_about(Vec2dp<T> const& R, BiVec2dp<T> const& F)
{
    Vec2dp<T> const Ru = unitize(R);
    Vec2dp<T> const r{Ru.x, Ru.y, T(0.0)};
    return bulk(F) - wdg(r, att(F));
}

////////////////////////////////////////////////////////////////////////////////
// Inertia2dp: Inertia matrix for 2D projective GA (3x3 matrix)
//
// Used for rigid body dynamics in PGA2DP. The inertia map I[Omega] maps the
// rate of change Omega (a Vec2dp) to the momentum (a BiVec2dp).
//
// From ga_docu.pdf, "Modeling linear and angular momentum" (the component form):
// I_2D = m * [  0        Xz^2      -Xy*Xz    ]
//            [ -Xz^2      0         Xx*Xz    ]
//            [ -Xx*Xz    -Xy*Xz    Xx^2+Xy^2 ]
//
// where X = (Xx, Xy, Xz) is the position vector with Xz as homogeneous coord.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
struct Inertia2dp {
    std::array<T, 9> data{}; // row-major storage (3x3 matrix)

    // Default constructor (zero matrix)
    constexpr Inertia2dp() = default;

    // element-wise equality (lets a record holding an inertia map default its own)
    constexpr bool operator==(Inertia2dp const&) const = default;

    // Accumulate inertia from another point mass
    constexpr Inertia2dp& operator+=(Inertia2dp const& other)
    {
        for (size_t i = 0; i < 9; ++i) {
            data[i] += other.data[i];
        }
        return *this;
    }

    // Subtract inertia contribution
    constexpr Inertia2dp& operator-=(Inertia2dp const& other)
    {
        for (size_t i = 0; i < 9; ++i) {
            data[i] -= other.data[i];
        }
        return *this;
    }

    // mdspan accessor for 2D indexing (mutable)
    auto view() { return std::mdspan<T, std::extents<size_t, 3, 3>>{data.data()}; }

    // mdspan accessor for 2D indexing (const)
    auto view() const
    {
        return std::mdspan<T const, std::extents<size_t, 3, 3>>{data.data()};
    }

    // Apply inertia map: I[Omega]
    // (map rate of change vector Omega to momentum bivector in 2D)
    BiVec2dp<T> operator()(Vec2dp<T> const& Omega) const
    {
        auto I = view();
        return BiVec2dp<T>{I[0, 0] * Omega.x + I[0, 1] * Omega.y + I[0, 2] * Omega.z,
                           I[1, 0] * Omega.x + I[1, 1] * Omega.y + I[1, 2] * Omega.z,
                           I[2, 0] * Omega.x + I[2, 1] * Omega.y + I[2, 2] * Omega.z};
    }

    // Apply inverse inertia map: I_inv[arg]
    // (map momentum bivector arg to vector Omega in 2D)
    Vec2dp<T> operator()(BiVec2dp<T> const& arg) const
    {
        auto I = view();
        return Vec2dp<T>{I[0, 0] * arg.x + I[0, 1] * arg.y + I[0, 2] * arg.z,
                         I[1, 0] * arg.x + I[1, 1] * arg.y + I[1, 2] * arg.z,
                         I[2, 0] * arg.x + I[2, 1] * arg.y + I[2, 2] * arg.z};
    }
};


// Create inertia matrix for a point mass at position X with mass m
// Pre: X should be unitized (X.z = 1 for finite points)
template <typename T>
    requires(numeric_type<T>)
Inertia2dp<T> get_point_inertia(T m, Vec2dp<T> const& X)
{
    T const Xx = X.x;
    T const Xy = X.y;
    T const Xz = X.z;

    Inertia2dp<T> I;
    auto v = I.view();

    // Row 0: [0, Xz^2, -Xy*Xz]
    v[0, 0] = T{0};
    v[0, 1] = m * Xz * Xz;
    v[0, 2] = -m * Xy * Xz;

    // Row 1: [-Xz^2, 0, Xx*Xz]
    v[1, 0] = -m * Xz * Xz;
    v[1, 1] = T{0};
    v[1, 2] = m * Xx * Xz;

    // Row 2: [-Xx*Xz, -Xy*Xz, Xx^2+Xy^2]
    v[2, 0] = -m * Xx * Xz;
    v[2, 1] = -m * Xy * Xz;
    v[2, 2] = m * (Xx * Xx + Xy * Xy);

    return I;
}


// Create inertia matrix for a uniform flat rectangular plate centered at the origin.
//
// The plate has width w along e1 (x-direction) and height h along e2 (y-direction).
// It is assumed to be centered at the origin in the body frame (Xz = 1).
//
// This is the exact continuous limit of accumulating point masses over the plate area.
// Derivation: integrate get_point_inertia over the area element dA = dx dy,
// using mean(x^2) = w^2/12, mean(y^2) = h^2/12, mean(x) = mean(y) = 0 at origin.
//
// Base result about cm / body origin O_b = (0,0,1):
//
//   I_cm = m * [  0    1         0        ]
//              [ -1    0         0        ]
//              [  0    0    (w^2+h^2)/12  ]
//
// I[0,1] =  m : total mass (Newton p = mv, e2 -> e23)
// I[1,0] = -m : total mass (Newton p = mv, e1 -> e31, opposite sign)
// I[2,2] = m*(w^2+h^2)/12 : moment of inertia about centroid (classical rectangle
// formula)
//
// Optional P_pivot parameter (default = body origin = cm):
// When P_pivot != O_b, the scalar parallel-axis (Steiner) correction is applied:
//
//   I_pivot[2,2] = J_cm + m*(Px² + Py²)
//
// All other entries remain equal to I_cm (the upper-left 2×2 mass block and the
// zero off-diagonal coupling terms are unchanged). For a body constrained to rotate
// about a fixed pivot Q_b in 2D, compute_omega_dot then yields α = τ_pivot /
// I_pivot[2,2] exactly -- but ONLY when the applied wrench is the COUPLE of the
// pivot moment τ_pivot (each applied force plus its opposite through the pivot, as
// the test "pga2dp: combined motion (rigid 1-body system)" builds it). With the
// applied forces alone α is wrong: gravity through the centre of mass has no moment
// about the body origin, so a hanging body gets α = 0. And the rate returned (at
// rest (0, 0, α)) is a turn about the body origin, the centre of mass; the pivot
// needs α Q_b, so the caller imposes the constraint by projecting onto Q_b. A revolute
// joint (dynamic_system2dp::add_revolute_body) handles the pivot without either step.
template <typename T>
    requires(numeric_type<T>)
Inertia2dp<T> get_plate_inertia(T m, T w, T h,
                                Vec2dp<T> const& P_pivot = Vec2dp<T>{T{0}, T{0}, T{1}})
{
    Inertia2dp<T> I;
    auto v = I.view();

    // Row 0: [0, m, 0]
    v[0, 0] = T{0};
    v[0, 1] = m;
    v[0, 2] = T{0};

    // Row 1: [-m, 0, 0]
    v[1, 0] = -m;
    v[1, 1] = T{0};
    v[1, 2] = T{0};

    // Row 2: [0, 0, m*(w^2+h^2)/12]
    v[2, 0] = T{0};
    v[2, 1] = T{0};
    v[2, 2] = m * (w * w + h * h) / T{12};

    // Apply parallel-axis (Steiner) correction if pivot differs from body origin (cm).
    // For a body constrained to rotate about a fixed pivot Q_b (body frame),
    // only the scalar moment I[2,2] gains the Steiner term m*r²:
    //   I[2,2] = J_cm + m*(Px² + Py²)
    // The off-diagonal coupling terms (I[0,2], I[1,2] etc.) must NOT be added here.
    // Adding them via get_point_inertia(m, P_pivot) would make I[Omega] = (0,0,J_cm*ω)
    // instead of (0,0,I_pivot_zz*ω), causing I_inv[2,2] = 1/J_cm instead of
    // 1/I_pivot_zz — a factor of ~4 error in angular acceleration for a square plate.
    Vec2dp<T> const O_b{T{0}, T{0}, T{1}};
    if (P_pivot.x != O_b.x || P_pivot.y != O_b.y) {
        v[2, 2] += m * (P_pivot.x * P_pivot.x + P_pivot.y * P_pivot.y);
    }

    return I;
}


// Inertia map of a uniform DISC of radius r (in the e1-e2 plane) and total mass m, body
// origin at the centre. The 2D moment about the out-of-plane axis through the centroid is
// the polar moment J = m r^2 / 2. Same layout and optional parallel-axis (Steiner)
// convention as get_plate_inertia -- only the scalar I[2,2] differs.
template <typename T>
    requires(numeric_type<T>)
Inertia2dp<T> get_disc_inertia(T m, T r,
                               Vec2dp<T> const& P_pivot = Vec2dp<T>{T{0}, T{0}, T{1}})
{
    Inertia2dp<T> I;
    auto v = I.view();

    // Row 0: [0, m, 0]
    v[0, 0] = T{0};
    v[0, 1] = m;
    v[0, 2] = T{0};

    // Row 1: [-m, 0, 0]
    v[1, 0] = -m;
    v[1, 1] = T{0};
    v[1, 2] = T{0};

    // Row 2: [0, 0, m r^2 / 2]  (polar moment of a disc about the centroid)
    v[2, 0] = T{0};
    v[2, 1] = T{0};
    v[2, 2] = m * r * r / T{2};

    // Scalar parallel-axis (Steiner) correction on the moment only (see get_plate_inertia
    // for why the off-diagonal coupling terms must NOT be added here).
    Vec2dp<T> const O_b{T{0}, T{0}, T{1}};
    if (P_pivot.x != O_b.x || P_pivot.y != O_b.y) {
        v[2, 2] += m * (P_pivot.x * P_pivot.x + P_pivot.y * P_pivot.y);
    }

    return I;
}


// Get inverse of inertia matrix using LU decomposition
// Solves I * I_inv = Identity by back-substitution for each column
//
// Throws std::invalid_argument if the inertia matrix is numerically singular:
//
//     |det(I)| <= 1e3 * eps * prod_i |row_i(I)|
//
// i.e. relative to Hadamard's bound, the largest |det| rows of these lengths can have.
// The test is scale-free (the same for any mass or length unit) and equals 1 for a
// diagonal inertia however unequal its entries, so a thin body is never refused -- only
// nearly dependent rows are. An exact zero cannot be asked for: the LU behind det()
// substitutes a tiny pivot, so a singular map (one point mass) returns ~1e-20, not 0.
template <typename T>
    requires(numeric_type<T>)
Inertia2dp<T> get_inertia_inverse(Inertia2dp<T> const& I)
{
    auto const v = I.view();
    T const d = hd::ga::det(v);
    T hadamard = T(1);
    for (size_t i = 0; i < 3; ++i) {
        T row_sq = T(0);
        for (size_t j = 0; j < 3; ++j)
            row_sq += v[i, j] * v[i, j];
        hadamard *= std::sqrt(row_sq);
    }
    // the negated comparison also refuses a NaN
    if (!(std::abs(d) > T(1.0e3) * std::numeric_limits<T>::epsilon() * hadamard)) {
        throw std::invalid_argument(
            "get_inertia_inverse: singular inertia matrix (|det| within 1e3 eps of "
            "Hadamard's bound)");
    }

    // Copy data for LU decomposition (modifies in place)
    std::array<double, 9> A_data;
    for (size_t i = 0; i < 9; ++i) {
        A_data[i] = static_cast<double>(I.data[i]);
    }
    std::array<int, 3> perm;

    auto A = std::mdspan<double, std::dextents<size_t, 2>>{A_data.data(), 3, 3};
    auto perm_view = std::mdspan<int, std::dextents<size_t, 1>>{perm.data(), 3};

    hd::ga::lu_decomp(A, perm_view);

    // Solve for each column of identity matrix to get inverse
    Inertia2dp<T> I_inv;
    auto A_const =
        std::mdspan<double const, std::dextents<size_t, 2>>{A_data.data(), 3, 3};
    auto perm_const = std::mdspan<int const, std::dextents<size_t, 1>>{perm.data(), 3};

    for (size_t col = 0; col < 3; ++col) {
        std::array<double, 3> e = {0.0, 0.0, 0.0};
        e[col] = 1.0;
        auto e_view = std::mdspan<double, std::dextents<size_t, 1>>{e.data(), 3};
        hd::ga::lu_backsubs(A_const, perm_const, e_view);

        // Store column in row-major format
        for (size_t row = 0; row < 3; ++row) {
            I_inv.data[row * 3 + col] = static_cast<T>(e[row]);
        }
    }
    return I_inv;
}


////////////////////////////////////////////////////////////////////////////////
// ODE right-hand side helpers for 2D rigid body dynamics
//
//   Omega_dot = I_inv[ F - rcmt(Omega, I[Omega]) ]
////////////////////////////////////////////////////////////////////////////////

// Compute Omega_dot = I_inv[ F - rcmt(Omega, I[Omega]) ]
// where F is the applied force/torque F = wdg(Q,f), Omega is the current rate of change,
// I is the inertia matrix, and I_inv is its inverse
template <typename T>
    requires(numeric_type<T>)
Vec2dp<T> compute_omega_dot(Inertia2dp<T> const& I_inv, BiVec2dp<T> const& F,
                            Vec2dp<T> const& Omega, Inertia2dp<T> const& I)
{
    // Omega_dot = I_inv[ F - rcmt(Omega, I[Omega]) ]
    BiVec2dp<T> I_Omega = I(Omega);
    BiVec2dp<T> rhs = F - rcmt(Omega, I_Omega);
    return I_inv(rhs); // returns the change rate Omega
}


/////////////////////////////////////////////////////////////////////////////////////////
// static_frame2dp / static_system2dp: a tree of right-handed coordinate frames, each
// posed RELATIVE to its parent. Provides rigid coordinate transformations between frames.
/////////////////////////////////////////////////////////////////////////////////////////

struct pose2dp {
    vec2dp origin; // origin of frame in parent coordinates
    value_t phi;   // orientation of frame vs. parent coordinates, [phi]: rad
};

////////////////////////////////////////////////////////////////////////////////
// The screw axis of a planar motion: every rigid displacement of the plane is a rotation
// by `angle` about a CENTRE point, or a pure translation (a rotation about a point at
// infinity). In 2D PGA the generator of a motor is that centre scaled by the angle,
//
//     B = angle * C          M = rexp(1/2 B)        C the unitized centre (z = 1)
//
// so the twist's z slot is the angle (rate) and its x, y slots are the centre's
// coordinates times it: the centre is the generator unitized. rexp/rlog work on the
// HALF generator; screw_axis() returns the full angle from a motor, of its shortest
// representative (|angle| <= pi) -- what get_motor(C, angle) takes, so the motion
// round-trips -- and the rate from a twist. For a
// translation (angle == 0) the generator is an ideal point and `translation` carries
// the displacement vector (a direction, z = 0): twist2dp is (-v.y, v.x, omega), so the
// displacement is (B.y, -B.x).
////////////////////////////////////////////////////////////////////////////////

struct screw_axis2dp {
    vec2dp centre;      // unitized centre of rotation (z = 1); the ideal point (z = 0)
                        // for a translation
    value_t angle{0.0}; // rotation angle (motor) or angular rate (twist), rad
    vec2dp translation; // for a translation: the displacement (motor) / velocity
                        // (twist) vector, z = 0; zero for a rotation
};

// screw axis of a generator B (a twist); a rate below eps, 1.1e-15 in double and 6e-7 in
// float, is read as a translation (the 3D header says why), a slower twist by scaling it
inline screw_axis2dp screw_axis(vec2dp const& B)
{
    if (std::abs(B.z) < eps) {
        return screw_axis2dp{vec2dp{B.x, B.y, 0.0}, 0.0, vec2dp{B.y, -B.x, 0.0}};
    }
    return screw_axis2dp{vec2dp{B.x / B.z, B.y / B.z, 1.0}, B.z, vec2dp{}};
}

// screw axis of a motor: the full angle of the motion's SHORTEST representative,
// 2 * rlog_shortest(M), in [-pi, pi]. M and -M are one motion and give the same answer;
// rlog() would read them a full turn apart (until 2026-10-28)
inline screw_axis2dp screw_axis(mvec2dp_u const& M)
{
    return screw_axis(2.0 * rlog_shortest(M));
}

////////////////////////////////////////////////////////////////////////////////
// Screw systems and mobility in the plane (see the 3D header for the account): the
// span of a set of joint screws (twist2dp vectors) and its closure under the bracket
// rcmt. The planar algebra se(2) is 3-dimensional, so a closure can grow at most to 3.
////////////////////////////////////////////////////////////////////////////////

struct screw_system2dp {
    size_t span;    // dim Delta_1
    size_t closure; // dim Delta_inf
};

inline screw_system2dp screw_system(std::vector<vec2dp> const& screws,
                                    double rtol = 1.0e-10)
{
    auto rank_of = [&](std::vector<vec2dp> const& S) {
        std::vector<value_t> A(3 * S.size());
        for (size_t k = 0; k < S.size(); ++k) {
            A[0 * S.size() + k] = S[k].x;
            A[1 * S.size() + k] = S[k].y;
            A[2 * S.size() + k] = S[k].z;
        }
        return S.empty() ? size_t(0) : hd::ga::matrix_rank(A, 3, S.size(), rtol);
    };
    std::vector<vec2dp> S = screws;
    size_t const span = rank_of(S);
    size_t dim = span;
    for (;;) {
        std::vector<vec2dp> next = S;
        for (size_t i = 0; i < S.size(); ++i)
            for (size_t j = i + 1; j < S.size(); ++j)
                next.push_back(rcmt(S[i], S[j]));
        size_t const d = rank_of(next);
        if (d == dim || d >= 3) {
            dim = d;
            break;
        }
        dim = d;
        S = next;
    }
    return screw_system2dp{span, dim};
}


// Build the body->parent motor M = translate(origin) (x) rotate(phi) from a pose. The
// rotation about the parent origin is rexp(0.5 * vec2dp(0,0,phi)); the translation by
// origin is rexp(0.5 * vec2dp(-origin.y, origin.x, 0)). Parallel to the 3D
// motor_from_pose3dp (the 2D rotation generator is a scalar phi where 3D uses an
// axis*angle bivector). Inverse of pose2dp_from_motor. (static_system2dp::step_pos_trafo
// returns its regressive reverse, the parent->child transform.)
inline mvec2dp_u motor_from_pose2dp(pose2dp const& p)
{
    auto const M_rot = rexp(0.5 * vec2dp(0.0, 0.0, p.phi));
    auto const M_tra = rexp(0.5 * vec2dp(-p.origin.y, p.origin.x, 0.0));
    return rgpr(M_tra, M_rot); // rotate about origin, then translate -> body->parent
}

// Decode a body->parent motor M into a pose (origin, phi). The origin is where the body
// origin lands, unitized: move2dp(O, M); the orientation is the angle of the rotated e1
// axis (a vector, so translation-invariant): atan2 of move2dp(e1, M). The 2D analog of
// the 3D pose3dp_from_motor -- here the rotation read-off is a single atan2 (no rotor
// axis-angle extraction needed). Inverse of motor_from_pose2dp.
inline pose2dp pose2dp_from_motor(mvec2dp_u const& M)
{
    auto const o = move2dp(O_2dp, M);                  // body origin in parent coords
    auto const e1 = move2dp(vec2dp{1.0, 0.0, 0.0}, M); // rotated e1 direction
    return pose2dp{vec2dp{o.x / o.z, o.y / o.z, 1.0}, std::atan2(e1.y, e1.x)};
}


class static_frame2dp {

    // Static basis frame, a coordinate system (cs) w/o change over time.
    // Cs parent frame is assumed to be right-handed with e1 in x-direction, e2 rotated
    // by 90° anti-clockwise vs. e1 defining positive phi direction in direction of e12

    std::string name; // display name (default: 'I' = inertial frame)

    // pose vs. parent coordinate system (remember: ALLWAYS relative to parent system!)
    pose2dp pose;

  public:

    static_frame2dp(std::string frame_name = "I", vec2dp const& origin_in_parent = O_2dp,
                    value_t angle_vs_parent = value_t(0.0)) :
        name(frame_name), pose(origin_in_parent, angle_vs_parent)
    {
        if (pose.origin.z != 1.0) {
            throw std::runtime_error(
                std::string("static_frame2dp: Unitized projective point expected. "
                            "Provided origin.z == ") +
                std::to_string(pose.origin.z));
        }
    }

    std::string const& get_name() const { return name; }
    pose2dp get_pose() const { return pose; }

    // reposition the frame relative to its parent (origin is expected unitized, z = 1)
    void set_pose(vec2dp const& new_origin, value_t new_phi)
    {
        pose.origin = new_origin;
        pose.phi = new_phi;
    }
};


class static_system2dp {

    std::vector<static_frame2dp> vfr; // reference frames (index 0 == root)
    std::vector<size_t> parent_of;    // parent frame index per frame (root: itself)
    std::unordered_map<std::string, size_t> name_to_idx; // frame name -> index

  public:

    static_system2dp() = default; // create an empty system

    // sentinel for add_frame: select the default parent (the previously added frame)
    static size_t constexpr prev_frame = std::numeric_limits<size_t>::max();

    // Add a frame to the system. By default its parent is the previously added frame, so
    // a plain sequence of add_frame() calls builds a linear dependency chain
    //
    //   rf[0] (root) -> rf[1] -> rf[2] -> ...
    //
    // Pass an explicit parent_idx to branch the tree off an earlier frame instead. This
    // allows for example a robots with two arms both linked to a body frame that can
    // rotate vs. the world system. The coordinate transform between arbitrary systems in
    // the tree will work automatically based on the parent->child relationships).
    //
    // A frame's pose is always interpreted RELATIVE to its parent (see static_frame2dp).
    // The first frame added is the root; its parent is itself (a self-loop terminating
    // the upward walk in get_pos_trafo).
    void add_frame(static_frame2dp const& rf, size_t parent_idx = prev_frame)
    {
        size_t const new_idx = vfr.size();
        if (parent_idx == prev_frame) {
            parent_idx =
                (new_idx == 0) ? 0 : new_idx - 1; // default: previous (root: self)
        }
        else if (parent_idx >= new_idx) {
            throw std::runtime_error(
                std::string("static_system2dp: parent_idx must refer to an already added "
                            "frame in [0,") +
                std::to_string(new_idx) + std::string("), but provided parent_idx == ") +
                std::to_string(parent_idx));
        }
        if (name_to_idx.contains(rf.get_name())) {
            throw std::runtime_error(
                std::string("static_system2dp: frame name must be unique, but '") +
                rf.get_name() + std::string("' was already added"));
        }
        name_to_idx.emplace(rf.get_name(), new_idx);
        vfr.push_back(rf);
        parent_of.push_back(parent_idx);
    }

    // Look up a frame index by its name (throws if no such frame exists). Lets callers
    // address frames by name instead of raw index, e.g. get_pos_trafo("H0", "P").
    size_t index_of(std::string const& frame_name) const
    {
        auto const it = name_to_idx.find(frame_name);
        if (it == name_to_idx.end()) {
            throw std::runtime_error(std::string("static_system2dp: no frame named '") +
                                     frame_name + std::string("'"));
        }
        return it->second;
    }

    // Return a point transformation M for a point p_from (or vector) in system from_idx
    // to a point p_to (or vector) in system to_idx, by walking the frame tree: up from
    // `from` to the lowest common ancestor (LCA), then down to `to`.
    //
    //   Forward transformation:   from_idx is an ancestor of to_idx   (down only)
    //   Identity transformation:  from_idx == to_idx
    //   Backward transformation:  to_idx is an ancestor of from_idx   (up only)
    //   General (branching) case: from/to in different subtrees    (up to LCA, then down)
    //
    // A linear chain is the degenerate tree where each parent is the predecessor: then
    // the LCA is the shallower frame, one segment is empty, and this reduces to the
    // consecutive-index composition.
    //
    // To be used as "p_to = move2dp(p_from, M);" with M as returned from get_pos_trafo()
    //
    mvec2dp_u get_pos_trafo(size_t from_idx, size_t to_idx) const
    {
        // check permissible range
        // (at least one static_frame2dp required for identity, otherwise at least two)
        if (vfr.empty() || from_idx >= vfr.size() || to_idx >= vfr.size()) {
            throw std::runtime_error(
                std::string("static_system2dp: Index range of static_frame2dp must be "
                            "within permissible limits [0,") +
                std::to_string(vfr.size()) + std::string("), but provided from_idx == ") +
                std::to_string(from_idx) + std::string(", to_idx == ") +
                std::to_string(to_idx));
        }

        // identity transformation (M is the pseudoscalar, the neutral element of rgpr())
        if (from_idx == to_idx) return I_2dp_mv_u; // unit pseudoscalar = identity trafo

        // `to` a ROOT -- the commonest call, a frame's pose in the world: from's chain
        // reaches it, so walk straight up; the same steps in the same order as below,
        // without building the ancestor chain (an allocation on every call)
        if (parent_of[to_idx] == to_idx) {
            mvec2dp_u M_up = I_2dp_mv_u;
            size_t node = from_idx;
            while (node != to_idx && parent_of[node] != node) {
                M_up = rgpr(rrev(step_pos_trafo(node)), M_up);
                node = parent_of[node];
            }
            if (node == to_idx) return rgpr(mvec2dp_u(I_2dp_mv_u), M_up);
        }

        // ancestor chain of `to` (incl. to and the root); used to locate the LCA
        auto const to_chain = ancestor_chain(to_idx); // [to, parent(to), ..., root]

        // M_up: from -> LCA. Each child -> parent step is rrev(step_pos_trafo(child)).
        // A step further up is applied AFTER the accumulated motor -> multiplied on the
        // LEFT (regressive sandwich: move2dp(move2dp(p, A), B) == move2dp(p, rgpr(B,
        // A))).
        mvec2dp_u M_up = I_2dp_mv_u;
        size_t node = from_idx;
        while (std::find(to_chain.begin(), to_chain.end(), node) == to_chain.end()) {
            M_up = rgpr(rrev(step_pos_trafo(node)), M_up);
            node = parent_of[node];
        }
        size_t const lca = node;

        // M_down: LCA -> to. Each parent -> child step is step_pos_trafo(child). Walk the
        // prefix of to_chain above the LCA; the deepest child (to) is applied last and so
        // ends up on the far LEFT (rgpr is associative, so left-folding preserves order).
        mvec2dp_u M_down = I_2dp_mv_u;
        for (size_t j = 0; to_chain[j] != lca; ++j) {
            M_down = rgpr(M_down, step_pos_trafo(to_chain[j]));
        }

        // apply the up-segment first, then the down-segment
        return rgpr(M_down, M_up);
    }

    // Name-addressed convenience overload of get_pos_trafo (resolves names to indices).
    mvec2dp_u get_pos_trafo(std::string const& from_name,
                            std::string const& to_name) const
    {
        return get_pos_trafo(index_of(from_name), index_of(to_name));
    }

    // Single-step rigid coordinate change from parent(child_idx) to frame child_idx,
    // built from child_idx's pose -- stored RELATIVE to its parent (see static_frame2dp:
    // "pose vs. parent coordinate system"). The parent->child transform is the regressive
    // reverse of the body->parent motor built by motor_from_pose2dp.
    //
    // Translation and rotation are COMPOSED, not summed as generators: they do not
    // commute (Baker-Campbell-Hausdorff), so the single-exp form would be a screw about a
    // wrong centre. The composition reduces correctly to a pure translation (phi == 0) or
    // pure rotation (origin == parent origin).
    mvec2dp_u step_pos_trafo(size_t child_idx) const
    {
        return rrev(motor_from_pose2dp(vfr[child_idx].get_pose())); // parent -> child
    }

    // True if every frame's parent is its predecessor, i.e. the system is a plain linear
    // chain rather than a branching tree (root counts as linear).
    bool is_linear_chain() const
    {
        for (size_t i = 1; i < parent_of.size(); ++i) {
            if (parent_of[i] != i - 1) return false;
        }
        return true;
    }

    // at least two reference frames are required for transformations between them
    bool is_valid_for_transformations() const { return vfr.size() >= 2; }

    // read-only access (used by the fmt formatter and callers)
    size_t size() const { return vfr.size(); }
    bool empty() const { return vfr.empty(); }
    static_frame2dp const& frame(size_t idx) const { return vfr[idx]; }
    size_t parent(size_t idx) const { return parent_of[idx]; }

    // reposition frame idx relative to its parent (origin expected unitized, z = 1)
    void set_pose(size_t idx, vec2dp const& origin, value_t phi)
    {
        vfr[idx].set_pose(origin, phi);
    }

    // reposition frame idx from a pose2dp (parallel to the 3D set_pose(idx, pose3dp))
    void set_pose(size_t idx, pose2dp const& p) { vfr[idx].set_pose(p.origin, p.phi); }

  private:

    // chain of ancestors from idx up to the root: [idx, parent(idx), ..., root]
    std::vector<size_t> ancestor_chain(size_t idx) const
    {
        std::vector<size_t> chain{idx};
        while (parent_of[idx] != idx) { // root is its own parent
            idx = parent_of[idx];
            chain.push_back(idx);
        }
        return chain;
    }
};


/////////////////////////////////////////////////////////////////////////////////////////
// kinematic_system2dp: a static_system2dp augmented with a momentary kinematic state per
// frame (velocity & acceleration, linear & angular), all RELATIVE to the parent. Pure
// kinematics -- no forces (that is dynamic_system2dp).
//
// The initial pose of each frame comes from its static_frame2dp (inherited); the
// kinematic state is layered on top.
/////////////////////////////////////////////////////////////////////////////////////////

// A 2dp twist (instantaneous screw: angular + linear velocity, or their accelerations).
// It is stored in a vec2dp, but with a SPECIAL interpretation -- it is NOT an ordinary
// point/vector. In the right-handed plane omega > 0 is counter-clockwise in a
// right-handed system, i.e. in the positive direction of the bivector e12.
//
// The components encode the pga2dp motor generator twist2dp(.x, .y, .z) = (-v_y, v_x,
// omega) so that M = rexp(0.5 * twist) is the motor and move2dp(twist, M) is its adjoint.
// Decode as omega = .z and v = (.y, -.x). The alias documents this intent at every
// signature and adds no overloads (its type IS vec2dp).
using twist2dp = vec2dp;


// Momentary kinematic state of a frame RELATIVE to its parent (physical inputs): the
// components of its BODY twist, packed by to_twist().
//
// The linear quantities are directions (z = 0) in the frame's OWN axes, not the
// parent's: vel = (1, 0) on a frame turned by 90 degrees against its parent moves its
// origin along the parent's y. acc is the rate of change of those body components, not
// the acceleration of the origin: a frame with vel = (1, 0), omega = 1 and acc = 0
// turns on a circle, its origin accelerating at omega * |vel| towards the centre.
// The angular quantities are scalars relative to the parent.
//
// Carries NO pose -- the pose is held by the frame's static_frame2dp.
struct kin_state2dp {
    vec2dp vel{};       // velocity of the frame origin vs. parent, own axes
    vec2dp acc{};       // d/dt of vel's components (the body twist's rate)
    value_t omega{0.0}; // angular velocity vs. parent [rad/s]
    value_t alpha{0.0}; // angular acceleration vs. parent [rad/s^2]
};


class kinematic_system2dp : public static_system2dp {

    // Relative velocity / acceleration twists per frame (see twist2dp for the encoding).
    // One entry per frame, kept in sync with the base frame list via the add_frame
    // overrides below.
    std::vector<twist2dp> rel_vtwist; // from (linear velocity, angular velocity)
    std::vector<twist2dp> rel_atwist; // from (linear acceleration, angular acceleration)

  public:

    // pack a (linear velocity, angular velocity) pair into a relative twist (see
    // twist2dp)
    static twist2dp to_twist(vec2dp const& v, value_t omega)
    {
        return twist2dp(-v.y, v.x,
                        omega); // 2D builder (the only dimension-specific piece)
    }

    // add a frame together with its momentary kinematic state (relative to the parent);
    // the frame's static_frame2dp still provides the initial pose
    void add_frame(static_frame2dp const& f, kin_state2dp const& k,
                   size_t parent_idx = prev_frame)
    {
        static_system2dp::add_frame(f, parent_idx);
        rel_vtwist.push_back(to_twist(k.vel, k.omega));
        rel_atwist.push_back(to_twist(k.acc, k.alpha));
    }

    // add a frame at rest (zero kinematic state) -- hides the base add_frame so the
    // parallel rel_vtwist vector always stays in sync
    void add_frame(static_frame2dp const& f, size_t parent_idx = prev_frame)
    {
        add_frame(f, kin_state2dp{}, parent_idx);
    }

    // set / replace the momentary kinematic state (relative to the parent) of an
    // already-added frame -- e.g. build a static tree first, then drive a joint
    void set_state(size_t idx, kin_state2dp const& k)
    {
        rel_vtwist[idx] = to_twist(k.vel, k.omega);
        rel_atwist[idx] = to_twist(k.acc, k.alpha);
    }

    void set_state(std::string const& frame_name, kin_state2dp const& k)
    {
        set_state(index_of(frame_name), k);
    }

    // set the relative velocity twist directly (the Lie-algebra-native setter; see
    // twist2dp). The physical alternative is set_state(...). Leaves the relative
    // acceleration unchanged.
    void set_twist(size_t idx, twist2dp const& B) { rel_vtwist[idx] = B; }

    void set_twist(std::string const& frame_name, twist2dp const& B)
    {
        rel_vtwist[index_of(frame_name)] = B;
    }

    // set the relative ACCELERATION twist directly (Lie-algebra-native; parallel to
    // set_twist). Used by the dynamics tier to set q-ddot per frame for the Newton-Euler
    // acceleration pass, and to zero it for the velocity-product (bias) pass.
    void set_accel_twist(size_t idx, twist2dp const& B) { rel_atwist[idx] = B; }

    // Advance the system by one time step dt (in-place evolution). Prescribed-motion
    // kinematics only -- no forces; the root frame (index 0) is left unchanged.
    //
    // Each non-root frame's relative pose is evolved on the motor manifold by its
    // body-frame relative twist:
    //
    //     P_new = P (x) rexp(0.5 * B_rel * dt)        [P = body->parent motor]
    //
    // which is EXACT for a constant twist (N steps of dt == one step of N*dt). Its
    // relative velocity twist is then ramped by the relative acceleration (explicit
    // Euler):
    //
    //     B_rel += B_accel * dt
    void step(value_t dt)
    {
        for (size_t i = 1; i < size(); ++i) { // frame 0 is the root (left unchanged)
            // evolve the body->parent relative motor by the relative twist over dt
            auto const P = rrev(step_pos_trafo(i)); // T(origin) (x) R(phi)
            auto const P_new = rgpr(P, rexp(0.5 * rel_vtwist[i] * dt));
            // decode the new relative pose (origin, phi) and store it
            set_pose(i, pose2dp_from_motor(P_new));
            // ramp the relative velocity by the (constant) relative acceleration
            rel_vtwist[i] = rel_vtwist[i] + rel_atwist[i] * dt;
        }
    }

    // World-frame velocity twist of frame idx: the sum along the root -> idx path of each
    // relative twist transported into the world frame by that frame's world motor (the
    // adjoint move2dp). Spatial twists add (Lie algebra), so V_i = V_parent + Ad(xi_i).
    twist2dp twist_world(size_t idx) const
    {
        twist2dp V{};
        for (size_t n = idx; parent(n) != n; n = parent(n)) {
            V = V + move2dp(rel_vtwist[n], get_pos_trafo(n, 0)); // Ad_{M_n}(xi_n)
        }
        return V;
    }

    twist2dp twist_world(std::string const& frame_name) const
    {
        return twist_world(index_of(frame_name));
    }

    // Velocity field of a twist V at point X -- the PGA rate of change of a point:
    //
    //   Xdot = rcmt(V, X)        (ga_docu.pdf, "Motion in PGA")
    //
    // In 2D PGA the twist is a vector (twist2dp) and rcmt(vec, vec) -> vec; the argument
    // ORDER matters: rcmt(V, X) == -rcmt(X, V).
    static vec2dp velocity_field(twist2dp const& V, vec2dp const& X)
    {
        return rcmt(V, X);
    }

    // Acceleration field at point X of a rigid body with velocity twist V and
    // acceleration twist A (ga_docu.pdf, "Moving coordinate systems"):
    //
    //   a(X) = rcmt(A, X)              [frame/Euler (alpha x r) + origin acceleration]
    //        + rcmt(V, rcmt(V, X))     [centripetal:  rcmt(Omega, rcmt(Omega, r))]
    static vec2dp accel_field(twist2dp const& V, twist2dp const& A, vec2dp const& X)
    {
        return rcmt(A, X) + rcmt(V, rcmt(V, X));
    }

    // Velocity of a world-space point X rigidly attached to frame idx. (The
    // dimension-neutral rcmt form is a later refinement; this explicit field is exact.)
    vec2dp point_velocity(vec2dp const& X_world, size_t idx) const
    {
        return velocity_field(twist_world(idx), X_world);
    }

    vec2dp point_velocity(vec2dp const& X_world, std::string const& frame_name) const
    {
        return point_velocity(X_world, index_of(frame_name));
    }

    // Velocity of a point P that is rigidly attached to frame `src` (given in src's
    // coordinates), as MEASURED BY an observer riding frame `obs`, expressed in obs's
    // coordinates. This is the rotating-frame transport theorem: the relative velocity is
    //
    //   v_rel = velocity_field(V_src - V_obs, P_world)   (a free vector, in world)
    //
    // then rotated into obs. Subtracting the velocity the obs-frame imparts at P (its
    // origin motion plus its rotation) means an observer reads zero for any point fixed
    // in their own frame, and reads the absolute world velocity when obs is the inertial
    // root.
    vec2dp relative_point_velocity(vec2dp const& P_src, size_t src, size_t obs) const
    {
        auto const P_world = move2dp(P_src, get_pos_trafo(src, 0));
        auto const v_rel_world =
            velocity_field(twist_world(src) - twist_world(obs), P_world);
        return move2dp(v_rel_world, get_pos_trafo(0, obs)); // express in obs coordinates
    }

    vec2dp relative_point_velocity(vec2dp const& P_src, std::string const& src_name,
                                   std::string const& obs_name) const
    {
        return relative_point_velocity(P_src, index_of(src_name), index_of(obs_name));
    }

    // World-frame acceleration twist A = dV/dt of frame idx (angular acceleration in
    // A.z).
    twist2dp accel_twist_world(size_t idx) const { return world_VA(idx).A; }

    twist2dp accel_twist_world(std::string const& frame_name) const
    {
        return accel_twist_world(index_of(frame_name));
    }

    // Acceleration of a world-space point X rigidly attached to frame idx. Planar rigid-
    // body acceleration field: the linear field of the acceleration twist A, plus the
    // centripetal term -w^2 * (X - centre) carried by the velocity twist V = (a, b, w):
    //
    //   a(X) = field(A, X) + w * (V.x - w*X.x, V.y - w*X.y)
    //
    // (field(A,X) supplies the tangential alpha x r and linear-acceleration parts).
    vec2dp point_acceleration(vec2dp const& X_world, size_t idx) const
    {
        auto const va = world_VA(idx);
        return accel_field(va.V, va.A, X_world);
    }

    vec2dp point_acceleration(vec2dp const& X_world, std::string const& frame_name) const
    {
        return point_acceleration(X_world, index_of(frame_name));
    }

    // Acceleration of a point P rigidly attached to frame `src` (given in src's
    // coordinates), as MEASURED BY an observer riding frame `obs`, expressed in obs's
    // coordinates. Rotating-frame transport theorem for acceleration:
    //
    //   a_rel = a_abs - a_transport - 2*w_obs x v_rel        (all in world, then -> obs)
    //
    // where a_abs/a_transport are the accel fields of src/obs at P, v_rel the world
    // relative velocity, w_obs the observer's angular rate, and 2*w_obs x v_rel the
    // Coriolis term. (The centrifugal -w_obs^2 r contribution is contained in
    // -a_transport.) Reads zero for a point fixed in obs; equals the absolute world
    // acceleration when obs is the root.
    vec2dp relative_point_acceleration(vec2dp const& P_src, size_t src, size_t obs) const
    {
        auto const P_world = move2dp(P_src, get_pos_trafo(src, 0));
        auto const vs = world_VA(src);
        auto const vo = world_VA(obs);
        auto const a_abs = accel_field(vs.V, vs.A, P_world); // world accel of P
        auto const a_tr = accel_field(vo.V, vo.A, P_world);  // obs-frame accel at P
        auto const v_rel =
            velocity_field(vs.V - vo.V, P_world);      // world relative velocity
        auto const coriolis = 2.0 * rcmt(vo.V, v_rel); // 2 * rcmt(Omega_obs, v_rel)
        auto const a_rel_world = a_abs - a_tr - coriolis;
        return move2dp(a_rel_world, get_pos_trafo(0, obs)); // express in obs coordinates
    }

    vec2dp relative_point_acceleration(vec2dp const& P_src, std::string const& src_name,
                                       std::string const& obs_name) const
    {
        return relative_point_acceleration(P_src, index_of(src_name), index_of(obs_name));
    }

    // True if frame idx is (instantaneously) an inertial frame: it neither rotates nor
    // accelerates relative to the inertial root. It becomes NON-inertial as soon as any
    // of these is non-zero in the world frame: angular velocity, angular acceleration, or
    // the linear acceleration of its origin. A constant non-zero linear velocity stays
    // inertial. tol is the absolute zero-tolerance (default loose enough to survive the
    // rounding accumulated by the motor transport).
    bool is_inertial_frame(size_t idx, value_t tol = value_t(1e-9))
    {
        auto const O_world = move2dp(O_2dp, get_pos_trafo(idx, 0));
        auto const a_O = point_acceleration(O_world, idx); // accel of the frame origin
        return std::abs(twist_world(idx).z) < tol          // no world angular velocity
               &&
               std::abs(accel_twist_world(idx).z) < tol // no world angular acceleration
               && std::abs(a_O.x) < tol &&
               std::abs(a_O.y) < tol; // origin not accelerating
    }

    bool is_inertial_frame(std::string const& frame_name, value_t tol = value_t(1e-9))
    {
        return is_inertial_frame(index_of(frame_name), tol);
    }

    // True if EVERY frame in the system is inertial (whole-system check).
    bool is_inertial_system(value_t tol = value_t(1e-9))
    {
        for (size_t idx = 0; idx < size(); ++idx)
            if (!is_inertial_frame(idx, tol)) return false;
        return true;
    }

    // read-only access to the stored relative twists of a frame (see twist2dp for the
    // encoding; used by the fmt formatter). Decode as omega = .z, v = (.y, -.x).
    twist2dp relative_twist(size_t idx) const { return rel_vtwist[idx]; }

    twist2dp relative_accel_twist(size_t idx) const { return rel_atwist[idx]; }

    twist2dp relative_twist(std::string const& frame_name) const
    {
        return relative_twist(index_of(frame_name));
    }

    twist2dp relative_accel_twist(std::string const& frame_name) const
    {
        return relative_accel_twist(index_of(frame_name));
    }

  private:

    // World velocity & acceleration twists of frame idx, propagated root -> idx by the
    // recursive Newton-Euler relations (twists transported to world by the adjoint):
    //
    //   V_i = V_parent + Ad(xi_i) A_i = A_parent + Ad(xidot_i) + [V_i, Ad(xi_i)]
    //   (Coriolis / centrifugal coupling)
    //
    //  The se(2) twist Lie bracket [.,.] is the regressive commutator rcmt(.,.) on twists
    struct world_va2dp {
        twist2dp V; // velocity twist
        twist2dp A; // acceleration twist
    };

    world_va2dp world_VA(size_t idx) const
    {
        // root -> idx by recursion on the parent: the operations of a walk along the
        // path in the same order, without building the path (an allocation per call)
        if (parent(idx) == idx)
            return {twist2dp{}, twist2dp{}}; // the root contributes nothing
        world_va2dp va = world_VA(parent(idx));
        auto const M = get_pos_trafo(idx, 0);
        auto const zeta = move2dp(rel_vtwist[idx], M);    // Ad(xi_n)     world rel. vel
        auto const zetadot = move2dp(rel_atwist[idx], M); // Ad(xidot_n)  world rel. acc
        va.V = va.V + zeta;
        va.A = va.A + zetadot + rcmt(va.V, zeta); // rcmt: the twist Lie bracket [V, zeta]
        return va;
    }
};


/////////////////////////////////////////////////////////////////////////////////////////
// dynamic_system2dp: the forces/inertia tier on top of kinematic_system2dp. Each body
// carries an inertia map and a mass; a frame's relative acceleration twist is no longer
// PRESCRIBED (as in the kinematic layer) but COMPUTED from the applied wrench via the
// se(2) Euler equation
//
//   Omega_dot = I^-1[ W - rcmt(Omega, I(Omega)) ]            (= compute_omega_dot)
//
// and integrated with RK4. The Coriolis/centrifugal coupling sits entirely in the
// regressive commutator rcmt(Omega, I(Omega)) -- "twists do not commute" -- the
// geometric-algebra showcase of this tier.
//
// Bodies are either FREE (unconstrained, integrated independently under gravity) or
// connected to a parent by a 1-DOF JOINT into an articulated chain (coupled forward
// dynamics), with force elements (spring/damper, applied wrench, grounded spring, and
// subclass-provided elements via extra_wrenches()) feeding the generalised force. The
// pose is evolved on the motor manifold; the integration state is the Lie-algebra pair
// (B, Omega).
/////////////////////////////////////////////////////////////////////////////////////////

// Rigid-body inertial properties of a frame (body frame, about the body origin = cm).
struct body2dp {
    Inertia2dp<value_t> I;     // inertia map: body twist -> body momentum
    Inertia2dp<value_t> I_inv; // its inverse (cached)
    value_t mass{0.0};         // total mass (gravity + energy)
};

// Build a body2dp for a uniform rectangular plate (width w along e1, height h along e2)
// of total mass m, with the body origin at the centre of mass.
//
// m = 0 builds a MASSLESS body: a carrier link that can hold a joint (a fictitious link
// composing multi-dof joints, a massless coupler) without contributing inertia. Its
// inverse inertia is left zero -- the inverse serves only the free-body integrator,
// which never runs for a massless body -- rather than refused. A dof joint that moves
// no inertia at all is still refused, at forward_dynamics, since its mass-matrix row is
// zero.
inline body2dp make_plate_body(value_t m, value_t w, value_t h)
{
    auto const I = get_plate_inertia(m, w, h); // about cm (default pivot = body origin)
    return body2dp{I, (m > 0.0) ? get_inertia_inverse(I) : Inertia2dp<value_t>{}, m};
}

// Build a body2dp for a uniform disc (radius r) of total mass m, body origin at the
// centre. m = 0 builds a massless carrier, as for make_plate_body.
inline body2dp make_disc_body(value_t m, value_t r)
{
    auto const I = get_disc_inertia(m, r); // about cm (default pivot = body origin)
    return body2dp{I, (m > 0.0) ? get_inertia_inverse(I) : Inertia2dp<value_t>{}, m};
}

// Build a body2dp from its mass and moment of inertia I_zz about the centre of mass --
// the form a robot description supplies (a planar body has one moment). The shape
// builders above are special cases. Body origin at the cm.
inline body2dp make_body_from_inertia(value_t m, value_t Izz)
{
    Inertia2dp<value_t> I;
    auto v = I.view();
    v[0, 1] = m;
    v[1, 0] = -m;
    v[2, 2] = Izz;
    return body2dp{I, (m > 0.0) ? get_inertia_inverse(I) : Inertia2dp<value_t>{}, m};
}

// Build a body2dp for a POINT mass m at the body origin. The point mass itself was
// always available -- get_point_inertia(m, X) is the inertia MAP of a point mass at X --
// what was missing is the BODY: a point at its own frame origin has linear inertia only,
// no rotational inertia (a rotation about its own centre carries no energy), so its
// inertia map is singular and the eager inverse the builders used to take threw. The
// inverse serves only the free-body integrator, which a point body never enters: it has
// no orientation to integrate, so it cannot be a free body. It may sit in a chain -- a
// hip mass, a foot mass, a payload, the three masses of a compass-gait walker -- where
// the joint moving it supplies the lever arm and the mass matrix stays regular. Its
// inverse inertia is left zero. Named by dimension because the 2D and 3D builders would
// otherwise share one signature (the shape builders differ by arity).
inline body2dp make_point_body2dp(value_t m)
{
    return body2dp{get_point_inertia(m, O_2dp), Inertia2dp<value_t>{}, m};
}

// Joint type connecting a body to its parent (the reduced-coordinate degrees of freedom).
// Both 1-DOF kinds run through the SAME code -- only the screw generator differs (the PGA
// unification of rotation and translation): M(q) = rest (x) rexp(1/2 q * screw), relative
// twist = q-dot * screw, Jacobian = velocity_field(screw, .).
//
//   free      : the FLOATING body -- all three planar freedoms (se(2)), a MOTOR joint:
//               no scalar coordinates, the configuration IS the relative motor M and
//               the state three rates on the basis twists, integrated by the retraction
//               M <- M (x) rexp(1/2 B), dB/dt = dexp^-1(B) Omega (the free-body
//               integrator's, D0). add_body() with a mass makes one; a free frame
//               WITHOUT mass (add_frame) is a rigid attachment and contributes no
//               coordinates. The 3D header carries the full joint table (helical,
//               cylindrical, spherical, planar); in the plane only free is multi-dof.
//
//   revolute  : 1-DOF hinge; screw = a FINITE point Q_b (z = 1); q rotates about Q_b.
//
//   prismatic : 1-DOF slider; screw = IDEAL point/direction (z = 0); q translates it.
enum class joint2dp { free, revolute, prismatic };

// The joint's RESTRICTION: WHERE IT MAY GO -- a closed interval on the generalised
// coordinate q of a 1-dof joint (revolute, prismatic), in the units q carries (rad for
// a hinge, m for a slider). The 3D twin is joint_range3dp: same fields, same neutral
// value, one more joint kind to serve (helical).
//
// The unrestricted joint is NOT the absence of a restriction: it is this type's NEUTRAL
// value, the interval (-inf, +inf). Restricting a joint is then a change of
// SPECIFICATION and never a change of kind -- a model that states no limits behaves
// exactly as it did, and a model that states them needs no new joint type to say so.
//
// The bound belongs against the joint's own UNWRAPPED phi, never against the logarithm
// of its motor: rlog wraps, so a hinge turned three times carries the same relative
// motor as one turned once and would read as sitting at zero. phi does not wrap --
// set_joint() writes it and joint_motor(idx, q) builds the motor FROM it.
//
// A scalar interval is what a hinge's or a slider's limit IS, and a pseudoscalar adds
// nothing to it. The NAMES are this library's rather than a description format's --
// `lower` / `upper` there, `lo` / `hi` here beside `phi`, `omega` and `q_rest` -- on
// the principle that a format's spelling is the importer's problem and should be
// resolved in exactly one place instead of travelling through the model. In the plane
// the free joint is the only one whose
// configuration is a MOTOR rather than a scalar, and its restriction is a region of its
// screw subspace -- a box and an angle -- which is its own type, not a wider interval.
//
// FIELDS ONLY, and that is a constraint rather than a preference: the binding
// generator's "pure data struct" test rejects a struct carrying any member function,
// and a field whose type it cannot resolve makes it drop the ENCLOSING struct with no
// message at all. Hence the free operator== below, which joint_state2dp's generated
// equality needs and which a member would have cost the binding.
struct joint_range2dp {
    value_t lo{-std::numeric_limits<value_t>::infinity()}; // lowest admissible q
    value_t hi{std::numeric_limits<value_t>::infinity()};  // highest admissible q

    // The STOP that realizes the bound in the dynamics: a one-sided spring-damper
    // engaging only where the coordinate has left its interval,
    //
    //     tau += min(0, -k_stop (q - hi) - c_stop q-dot)     above the top
    //     tau += max(0, -k_stop (q - lo) - c_stop q-dot)     below the bottom
    //
    // and nothing at all inside it. The clamp on the sign is what makes it a STOP
    // rather than a spring: a stop may only push the joint back INTO its range, never
    // pull it in, and without the clamp the damper does exactly that on the way out --
    // the same unilateral condition the ground contact enforces on a foot that may not
    // be pulled down. Both zero by default, which is the restriction STATED but not
    // realized: the bound is then a fact about the model that nothing enforces.
    //
    // c_stop belongs to the LINK THIS JOINT STOPS and not to the chain below it: size
    // it with critical_damping(k_stop, I_link) and check c dt / I against the explicit
    // integrator's stability bound, which a damper sized on the wrong inertia reaches
    // long before the physics complains.
    value_t k_stop{0.0}; // [N m / rad] or [N / m] -- 0: stated, not enforced
    value_t c_stop{0.0}; // [N m s / rad] or [N s / m]
};

inline bool operator==(joint_range2dp const& a, joint_range2dp const& b)
{
    return a.lo == b.lo && a.hi == b.hi && a.k_stop == b.k_stop && a.c_stop == b.c_stop;
}

// Does this restriction say anything at all? The neutral value -- an unbounded interval
// with no stop -- is the unrestricted joint, and a joint holding it behaves exactly as a
// joint that was never given one. Used where a restriction's MEANING matters rather than
// its presence: a motor joint may hold the neutral value harmlessly (it says nothing) but
// cannot be given a scalar interval, since its configuration is a motor over a subspace
// and not a coordinate (see set_joint_range).
inline bool is_unrestricted(joint_range2dp const& r)
{
    return r.lo == -std::numeric_limits<value_t>::infinity() &&
           r.hi == std::numeric_limits<value_t>::infinity();
}

// The joint's ACTUATOR CAPABILITY: WHAT ITS PHYSICAL REALIZATION CAN DELIVER on the way
// to wherever the restriction lets it go. Three tiers, kept apart on purpose -- the
// geometry says where a joint IS, joint_range2dp where it MAY GO, and this what it CAN
// DO. A model stating the first two and not the third describes a mechanism nobody can
// build. The 3D twin is joint_drive3dp: same fields, same neutral value.
//
// The neutral value is an IDEAL actuator (unbounded force, unbounded speed, unbounded
// acceleration, no reflected inertia), the same kind of neutral value joint_range2dp
// carries, so a model that states nothing behaves as it did.
//
// Held SEPARATELY from the restriction rather than merged into one record, because the
// two are separately authored and separately overridden wherever this is done well: one
// says what the joint may not exceed, the other what pushes it, and a deployment
// override tightens the first without touching the second.
//
// `armature` is the odd row and deliberately so: it is NOT a bound. A gear ratio N and
// a rotor inertia I_rotor arrive as the reflected inertia N^2 I_rotor, which changes
// the MASS MATRIX rather than limiting it, so its place is that matrix's own diagonal
// at assembly and nowhere in a per-tick check.
//
// `actuated` is likewise not a bound: a PASSIVE joint has no capability at all, which
// is a different statement from an unbounded one. It is the one field the system itself
// enforces: set_joint_torque refuses a torque on a passive joint, and set_joint_drive
// refuses to make a joint passive while a torque is registered on it. The bounds are
// the controller's to hold; the system integrates whatever torque it is given.
struct joint_drive2dp {
    value_t tau_max{std::numeric_limits<value_t>::infinity()}; // largest generalised
                                                               // force it may be asked
                                                               // for [N m] / [N]
    value_t qd_max{std::numeric_limits<value_t>::infinity()};  // largest rate [1/s]
    value_t qdd_max{std::numeric_limits<value_t>::infinity()}; // largest rate change
    value_t armature{0.0}; // reflected rotor inertia N^2 I_rotor (mass-matrix diagonal)
    bool actuated{true};   // false: passive, no actuator at all
};

inline bool operator==(joint_drive2dp const& a, joint_drive2dp const& b)
{
    return a.tau_max == b.tau_max && a.qd_max == b.qd_max && a.qdd_max == b.qdd_max &&
           a.armature == b.armature && a.actuated == b.actuated;
}

// Per-frame joint state (parallel to the body[] list). One source of truth per family:
// phi / omega for a 1-dof joint (springs, drives and joint_phi read them), the motor M
// and the rates for a motor joint; apply_joint_state() writes whichever applies into the
// base pose + relative twist.
struct joint_state2dp {
    joint2dp type{joint2dp::free};
    // joint screw generator (a twist2dp), in the body frame: a finite point (z = 1) for a
    // revolute hinge, an ideal point / direction (z = 0) for a prismatic slider. The same
    // field drives both via the same exponential -- see joint2dp above.
    vec2dp screw_b{0.0, 0.0, 1.0};
    mvec2dp_u rest;     // body->parent motor at q = 0 (the reference pose)
    value_t phi{0.0};   // generalised coordinate q (revolute angle / prismatic distance)
    value_t omega{0.0}; // generalised rate q-dot


    // Optional linear force elements acting on the generalised coordinate q, folded into
    // the joint-space generalised force tau:
    //
    //     tau += -stiffness * (q - q_rest)  -  damping * q-dot
    //
    // A torsional spring/damper for a revolute joint, a linear spring/damper for a
    // prismatic slider (the PGA unification carries through). All default to zero, so the
    // gravity/bias-only path is byte-unchanged. The spring also contributes its potential
    // 1/2 k (q - q_rest)^2 to potential_energy(); the damper is dissipative.
    value_t stiffness{0.0}; // generalised spring constant k
    value_t damping{0.0};   // generalised damping constant c
    value_t q_rest{0.0};    // spring rest coordinate q0

    // The joint's own SPECIFICATION, beside the force element above: where it may go
    // (range) and what its actuator can deliver (drive). Both hold their NEUTRAL values
    // by default -- unrestricted, ideal -- so a joint that states neither behaves
    // exactly as it did. Two objects rather than one: see joint_range2dp /
    // joint_drive2dp for what each means and why they are kept apart.
    joint_range2dp range{};
    joint_drive2dp drive{};

    // motor joints (free): the k body-frame screws spanning the motion subspace, the k
    // generalised rates on them, and the body->parent motor M that IS the configuration
    // (the truth; there is no q). Empty for a 1-dof joint and for a rigid frame.
    std::vector<vec2dp> screws;
    std::vector<value_t> rate;
    mvec2dp_u M;
};

// A GROUNDED spatial spring + damper (2D twin of grounded_spring3dp): a linear
// spring/damper tying a body-fixed point P (anchor_b, body frame) to a fixed anchor P0
// (p0_world) in the inertial frame. Configuration-dependent -- at every sub-step it reads
// the live world position/velocity of P and produces the restoring force (world axes,
// anisotropic stiffness)
//
//     F = -[k.x dx, k.y dy] - c v_P ,   d = P_world - P0 ,   v_P = point velocity
//
// applied as the force line (wrench) wdg(P_world, F). The wrench acts at the physical
// attachment point, so a translational stiffness AND a tilt stiffness (lever arm of P
// about the body origin) emerge from one element. Contributes its potential
// 1/2 (k.x dx^2 + k.y dy^2) to potential_energy(); the damper is dissipative.
struct grounded_spring2dp {
    vec2dp anchor_b{O_2dp}; // body-fixed attachment point (z = 1, body frame)
    vec2dp p0_world{O_2dp}; // inertial anchor / rest position (z = 1, world frame)
    vec2dp k{};             // anisotropic stiffness along world e1/e2
    value_t c{0.0};         // linear (isotropic) damping on the point velocity
};


class dynamic_system2dp : public kinematic_system2dp {

  public:

    // THE FORCE FUNCTIONS a caller registers (set_applied_wrench, set_joint_torque) come
    // in two forms. A FUNCTION OF TIME (`*_fn`, fn(t)) gets the clock only. A LAW
    // (`*_law`, law(s, t), since 2026-10-27) also gets `s`, the system it acts on:
    //
    //     sys.set_joint_torque(j, [j, k, c, q0](dynamic_system2dp const& s, value_t) {
    //         return -k * (s.joint_phi(j) - q0) - c * s.joint_omega(j);
    //     });
    //
    // `s` is the system being stepped: the RK4 stage, the trial of a contact layer's
    // event search (ground_contact2dp steps the system itself and restores it), and
    // in a COPY -- a forecast, or any trial a caller runs on one -- the copy, which
    // carries the law along. A feedback law therefore reads its state from `s`. A
    // function of time that reads a system through a captured reference reads THAT
    // system wherever it runs: in a copy it reads the original, which stands still
    // while the copy runs, so the copy integrates a frozen law. That form is right for
    // a law of time alone, or on a system that is never copied.
    //
    // Either form is evaluated at every RK4 stage and on every trial, so it must be a
    // function of the state and the time; one that accumulates inside its closure
    // counts the trials. Clear with an empty function of either form, e.g.
    // set_joint_torque(j, torque_fn{}) -- a bare {} or nullptr is ambiguous.
    using wrench_fn = std::function<bivec2dp(value_t)>;
    using wrench_law = std::function<bivec2dp(dynamic_system2dp const&, value_t)>;
    using torque_fn = std::function<value_t(value_t)>;
    using torque_law = std::function<value_t(dynamic_system2dp const&, value_t)>;
    using torque_vec_fn = std::function<std::vector<value_t>(value_t)>;
    using torque_vec_law =
        std::function<std::vector<value_t>(dynamic_system2dp const&, value_t)>;

  private:

    // The optional closed-loop layer (ga_pga2dp_ops_constraints.hpp) composes a
    // dynamic_system2dp as its spanning tree and reuses this class's private assembly
    // seam (assemble_mass_bias, the joint screws, dof_joints/is_ancestor,
    // apply_joint_state) to build the loop-closure constraint Jacobian and the
    // constrained dynamics on top -- without those internals becoming public API.
    friend class closed_loop_system2dp;

    std::vector<body2dp> body;         // per-frame inertial properties (index = frame)
    std::vector<joint_state2dp> joint; // per-frame joint state (index = frame)
    vec2dp grav{0.0, -9.81, 0.0}; // uniform gravity field [world frame, z = 0 direction]

    // Optional time-varying applied wrench per frame (world frame), folded into tau as an
    // external generalised force. Sparse map (frame index -> wrench function of time); a
    // frame without an entry has no applied wrench. The simulation clock `time_` is the
    // argument passed at each RK4 sub-step (set transiently by coupled_step). Only the
    // jointed (assemble_mass_bias) path consumes it; free bodies see gravity only.
    // (stored as laws: a function of time is wrapped into one that ignores the system)
    std::unordered_map<size_t, wrench_law> wrench_;

    // Optional ACTUATOR torque per joint, folded into tau directly: a motor at a joint
    // acts equally and oppositely on parent and child, so in joint space it IS the
    // generalised force on that coordinate (no projection). Two forms: a scalar
    // function of time for a coordinate joint (revolute / prismatic), a vector
    // of one value per screw for a motor joint. Evaluated at each RK4 sub-step time;
    // a driven joint ignores it (its coordinate is prescribed). An actuator is not
    // conservative: its work integral(tau q-dot dt) is what total_energy() changes by.
    // (stored as laws, as wrench_ is)
    std::unordered_map<size_t, torque_law> torque_;
    std::unordered_map<size_t, torque_vec_law> torque_v_;

    // a motor joint's configuration at the integrator stage being evaluated: during a
    // step its motor M stays the step's start (the generator B accumulates on top of
    // it), so joint_motor() returns this instead while a step runs. Written by
    // write_state, cleared by commit_state; empty between steps.
    std::unordered_map<size_t, mvec2dp_u> stage_M_;
    value_t time_{0.0}; // simulation clock [s], advanced by step()

    // a PASSIVE joint (joint_drive2dp::actuated == false) has no actuator, so a torque
    // registered on it would be a force nothing in the model can exert: refused, loudly,
    // rather than ignored
    void refuse_if_passive(size_t idx) const
    {
        if (!joint[idx].drive.actuated)
            throw std::runtime_error("dynamic_system2dp: joint " + std::to_string(idx) +
                                     " is passive (joint_drive2dp::actuated == "
                                     "false) and takes no actuator torque.");
    }

    // Optional KINEMATICALLY DRIVEN joints: a 1-DOF joint whose coordinate is PRESCRIBED
    // q(t) = q0 + rate*t (constant rate) rather than integrated from the dynamics -- a
    // motor-driven spin or a steady feed. A joint is "driven" iff it appears in this map
    // (it keeps its revolute/prismatic screw machinery, but is excluded from dof_joints
    // and instead re-evaluated from q(t) at each sub-step). The driven motion is a moving
    // base for the dynamic sub-chain below it: its velocity (omega*screw) propagates into
    // the descendants' Newton-Euler bias, so centrifugal/Coriolis/gyroscopic effects
    // emerge. (Constant rate => zero joint acceleration; a general prescribed q(t) with
    // q-ddot != 0 is a future extension.)
    struct driven_spec {
        value_t rate{0.0}; // prescribed q-dot
        value_t q0{0.0};   // q at t = 0
    };
    std::unordered_map<size_t, driven_spec> driven_;

    // Optional GROUNDED spatial springs/dampers per frame (a frame may carry several).
    // Configuration-dependent: their restoring wrench is recomputed from the live
    // pose/velocity at each RK4 sub-step, so it is folded into assemble_mass_bias like an
    // applied wrench, NOT prescribed as a function of time. See grounded_spring2dp.
    std::unordered_map<size_t, std::vector<grounded_spring2dp>> springs_;

  public:

    dynamic_system2dp() = default;

    // Virtual so an application subclass can be owned and deleted polymorphically. Copy
    // and move stay the defaults: a user-declared destructor would otherwise suppress the
    // implicit moves and turn every move into a copy.
    virtual ~dynamic_system2dp() = default;
    dynamic_system2dp(dynamic_system2dp const&) = default;
    dynamic_system2dp(dynamic_system2dp&&) = default;
    dynamic_system2dp& operator=(dynamic_system2dp const&) = default;
    dynamic_system2dp& operator=(dynamic_system2dp&&) = default;

    // add a frame WITHOUT inertia (e.g. the inertial root); keeps body[]/joint[] in sync
    // with the base frame list. Mirrors the two base add_frame overloads.
    void add_frame(static_frame2dp const& f, kin_state2dp const& k,
                   size_t parent_idx = prev_frame)
    {
        kinematic_system2dp::add_frame(f, k, parent_idx);
        body.push_back(body2dp{});
        joint.push_back(joint_state2dp{});
    }

    void add_frame(static_frame2dp const& f, size_t parent_idx = prev_frame)
    {
        kinematic_system2dp::add_frame(f, parent_idx);
        body.push_back(body2dp{});
        joint.push_back(joint_state2dp{});
    }

    // add a free (3-DOF) dynamic rigid body: pose + inertial properties + initial state.
    // It is a FREE JOINT to its parent -- a floating base if the parent is the world, a
    // floating body inside an assembly otherwise -- and takes part in the coupled solve
    // like every other joint, so it may carry jointed children. Its three screws are the
    // basis twists of the body frame, so its rates are the body twist's components. A
    // body of zero mass is a rigid attachment, not a joint.
    void add_body(static_frame2dp const& f, body2dp const& b,
                  kin_state2dp const& k = kin_state2dp{}, size_t parent_idx = prev_frame)
    {
        add_frame(f, k, parent_idx);
        size_t const idx = size() - 1;
        body[idx] = b;
        if (b.mass > 0.0) {
            joint_state2dp js;
            js.type = joint2dp::free;
            js.screws = {vec2dp{1.0, 0.0, 0.0}, vec2dp{0.0, 1.0, 0.0},
                         vec2dp{0.0, 0.0, 1.0}};
            twist2dp const V = relative_twist(idx);
            js.rate = {V.x, V.y, V.z};
            js.M = rrev(step_pos_trafo(idx));
            joint[idx] = js;
        }
    }

    // The joint builders below take a pivot as a unitized point (z = 1) and a direction
    // as a unit direction (z = 0), in the body's coordinates, and refuse anything else
    // (std::invalid_argument) before they add the frame, so that a refused call leaves
    // the system as it was. A joint's screw is linear in both: a pivot of weight -1 is
    // the same point and a direction of length 2 the same direction, but the first would
    // reverse the joint and the second double every displacement; a pivot of weight 0
    // would make the hinge a slider.

    // add a revolute-jointed body: a 1-DOF hinge about the body-fixed pivot Q_b. The
    // frame `f` provides the REST pose (q = 0); the body then rotates about Q_b by q. The
    // joint screw is the pivot point itself (a finite point, z = 1) -- rexp(1/2 q Q_b) is
    // a rotation. The effective hinge inertia (Steiner) emerges automatically from the
    // spatial Jacobian in the forward dynamics; nothing extra to precompute.
    void add_revolute_body(static_frame2dp const& f, body2dp const& b,
                           vec2dp const& pivot_b, value_t phi0 = 0.0,
                           value_t omega0 = 0.0, size_t parent_idx = prev_frame)
    {
        require_pivot("add_revolute_body", f, pivot_b);
        add_screw_joint(f, b, joint2dp::revolute, pivot_b, phi0, omega0, parent_idx);
    }

    // add a prismatic-jointed body: a 1-DOF slider along the body-fixed unit direction
    // `dir`. The joint screw is the translation generator (an ideal point, z = 0):
    // rexp(1/2 s * screw) is a pure translation by s along dir. The machinery is
    // IDENTICAL to the revolute joint -- only the generator differs (the PGA
    // unification).
    void add_prismatic_body(static_frame2dp const& f, body2dp const& b, vec2dp const& dir,
                            value_t s0 = 0.0, value_t v0 = 0.0,
                            size_t parent_idx = prev_frame)
    {
        require_unit_direction("add_prismatic_body", f, "direction", dir);
        // translation generator along dir: to_twist(dir, 0) = (-dir.y, dir.x, 0)
        add_screw_joint(f, b, joint2dp::prismatic, vec2dp{-dir.y, dir.x, 0.0}, s0, v0,
                        parent_idx);
    }

    void set_gravity(vec2dp const& g) { grav = g; } // g is a direction (z = 0)
    vec2dp gravity() const { return grav; }

    // Attach an applied wrench (world frame) to frame `idx`, folded into tau as an
    // external generalised force projected onto each supporting joint screw. The wrench
    // is a bivec2dp (force/moment); for a pure force F through a point P use
    // wdg(P, F). Two forms (see wrench_law): a function of time, or a law handed the
    // system it acts on -- the form for a wrench that depends on the state, a force line
    // through a body's live position. Pass an empty function to clear.
    void set_applied_wrench(size_t idx, wrench_fn fn)
    {
        if (fn)
            wrench_[idx] = [f = std::move(fn)](dynamic_system2dp const&, value_t t) {
                return f(t);
            };
        else wrench_.erase(idx);
    }
    void set_applied_wrench(size_t idx, wrench_law law)
    {
        if (law) wrench_[idx] = std::move(law);
        else wrench_.erase(idx);
    }

    // Attach an actuator torque (generalised force) to joint `idx`: tau_j += fn(t) on a
    // coordinate joint, or law(s, t) handed the system it acts on (see torque_law) --
    // the form for a feedback law, which reads its state from `s`. Pass an empty
    // function to clear. Refused on a passive joint (joint_drive2dp::actuated == false).
    void set_joint_torque(size_t idx, torque_fn fn)
    {
        if (fn) {
            refuse_if_passive(idx);
            torque_[idx] = [f = std::move(fn)](dynamic_system2dp const&, value_t t) {
                return f(t);
            };
        }
        else torque_.erase(idx);
    }
    void set_joint_torque(size_t idx, torque_law law)
    {
        if (law) {
            refuse_if_passive(idx);
            torque_[idx] = std::move(law);
        }
        else torque_.erase(idx);
    }
    // the motor-joint forms: one generalised force per screw of joint `idx` (the
    // joint's `screws` order), tau_{idx,k} += fn(t)[k] or law(s, t)[k]
    void set_joint_torque(size_t idx, torque_vec_fn fn)
    {
        if (fn) {
            refuse_if_passive(idx);
            torque_v_[idx] = [f = std::move(fn)](dynamic_system2dp const&, value_t t) {
                return f(t);
            };
        }
        else torque_v_.erase(idx);
    }
    void set_joint_torque(size_t idx, torque_vec_law law)
    {
        if (law) {
            refuse_if_passive(idx);
            torque_v_[idx] = std::move(law);
        }
        else torque_v_.erase(idx);
    }

    value_t time() const { return time_; }  // simulation clock [s]
    void set_time(value_t t) { time_ = t; } // reset / seed the clock

    // Make a 1-DOF joint KINEMATICALLY DRIVEN at constant rate: q(t) = q0 + rate*t. The
    // joint must already exist (added via add_revolute_body / add_prismatic_body); it is
    // then excluded from the dynamic DOFs and prescribed instead, acting as a moving base
    // for the dynamic sub-chain below it. Use for a motor-driven spin or a steady feed.
    void set_driven_rate(size_t idx, value_t rate, value_t q0 = 0.0)
    {
        driven_[idx] = driven_spec{rate, q0};
        apply_driven_joints(); // seed the joint state at the current clock
    }

    void clear_driven_joint(size_t idx) { driven_.erase(idx); }
    bool is_driven(size_t idx) const { return driven_.count(idx) != 0; }

    value_t joint_phi(size_t idx) const { return joint[idx].phi; }     // revolute angle
    value_t joint_omega(size_t idx) const { return joint[idx].omega; } // revolute rate
    joint_state2dp const& joint_props(size_t idx) const { return joint[idx]; }
    // a frame's inertial record (inertia map, its inverse, the mass; mass 0 for a
    // massless frame) -- for diagnostics such as a centre of mass or a weight sum
    body2dp const& body_props(size_t idx) const { return body[idx]; }

    // A generalised coordinate: the joint frame it belongs to and which of that joint's
    // screws it drives (k = 0 for a 1-dof joint). The coupled solve, the mass matrix, the
    // Jacobians and the constraint layer all index by these; a 1-dof-only system has one
    // per joint, in frame order, so nothing about it moves.
    struct coord {
        size_t frame;
        size_t k;
    };

    // number of generalised coordinates a joint contributes (0: driven, or a rigid frame)
    size_t joint_dof(size_t idx) const
    {
        if (driven_.count(idx) != 0) return 0;
        switch (joint[idx].type) {
            case joint2dp::revolute:
            case joint2dp::prismatic:
                return 1;
            default:
                return joint[idx].screws.size(); // free: 3 with mass, 0 for a rigid frame
        }
    }

    // The DYNAMIC generalised coordinates, in frame order then screw order -- the
    // unknowns of the forward dynamics. Kinematically driven joints (in driven_) are
    // excluded: they are prescribed, not solved for.
    std::vector<coord> dof_coords() const
    {
        std::vector<coord> rc;
        size_t count = 0;
        for (size_t i = 1; i < size(); ++i)
            count += joint_dof(i);
        rc.reserve(count); // one allocation, not one per doubling
        for (size_t i = 1; i < size(); ++i)
            for (size_t k = 0, n = joint_dof(i); k < n; ++k)
                rc.push_back(coord{i, k});
        return rc;
    }

    // Frame indices of the dynamic joints (each once, however many coordinates it has)
    std::vector<size_t> dof_joints() const
    {
        std::vector<size_t> rj;
        rj.reserve(size()); // one allocation, not one per doubling
        for (size_t i = 1; i < size(); ++i)
            if (joint_dof(i) > 0) rj.push_back(i);
        return rj;
    }

    // motor joints: the k rates on the joint's screws (read / set; the relative twist is
    // refreshed). A 1-dof joint uses joint_omega / set_joint_rate.
    std::vector<value_t> const& joint_rates(size_t idx) const { return joint[idx].rate; }
    void set_joint_rates(size_t idx, std::vector<value_t> const& rates)
    {
        joint[idx].rate = rates;
        apply_joint_state(idx);
    }
    // motor joints: the body->parent motor (the configuration); set + refresh the pose
    //
    // Inside a step -- in a force law evaluated at an RK4 stage -- joint_motor() is the
    // stage's configuration, as joint_phi() / joint_rates() are; the joint's committed
    // motor M is the step's start until the step ends (until 2026-10-27 joint_motor()
    // returned M there too, so a law reading it saw the configuration frozen at the
    // step's start).
    mvec2dp_u const& joint_motor(size_t idx) const
    {
        auto const it = stage_M_.find(idx);
        return it != stage_M_.end() ? it->second : joint[idx].M;
    }
    void set_joint_motor(size_t idx, mvec2dp_u const& M)
    {
        joint[idx].M = M;
        stage_M_.erase(idx);
        apply_joint_state(idx);
    }

    // Set a joint's generalised coordinate / rate and refresh the kinematic state (pose
    // + relative twist), so every query downstream is consistent. The way to pose a
    // mechanism from outside the integrator -- an IK step, a finite-difference probe.
    void set_joint(size_t idx, value_t q)
    {
        // CLAMPED into the joint's restriction, which is a no-op at the neutral value.
        // A clamp rather than a refusal because this is how a mechanism is POSED from
        // outside the integrator -- an IK step, a finite-difference probe -- and a
        // solver stepping marginally past a bound should land on it, not throw in the
        // middle of an iteration. Building a joint outside its range IS refused, by
        // set_joint_range.
        auto const& r = joint[idx].range;
        joint[idx].phi = (q < r.lo) ? r.lo : (q > r.hi) ? r.hi : q;
        apply_joint_state(idx);
    }
    void set_joint_rate(size_t idx, value_t qdot)
    {
        joint[idx].omega = qdot;
        apply_joint_state(idx);
    }

    // Attach a linear spring + damper to a 1-DOF joint's generalised coordinate q:
    // tau += -k*(q - q0) - c*q-dot. Additive to the gravity/bias generalised forces; the
    // coupled forward dynamics and step() pick it up automatically. A revolute or
    // prismatic joint takes one. The planar FREE joint, the only motor joint in 2D, does
    // not: its rotation and translation do not commute, and -k theta on the coordinates
    // of its motion is not the force of the potential 1/2 k |theta|^2 there (the 3D
    // planar and free joints, measured, drift in energy independently of the step).
    // Until 2026-10-27 a spring set on it was ignored silently; now it is refused, and
    // k = c = 0 (taking springs down) stays allowed.
    void set_joint_spring_damper(size_t idx, value_t k, value_t c, value_t q0 = 0.0)
    {
        if (!joint[idx].screws.empty()) {
            if (k != 0.0 || c != 0.0 || q0 != 0.0)
                throw std::runtime_error(
                    "dynamic_system2dp: a spring on a free joint is not provided (its "
                    "rotation and translation do not commute; no conservative spring "
                    "on its coordinates).");
            return;
        }
        joint[idx].stiffness = k;
        joint[idx].damping = c;
        joint[idx].q_rest = q0;
    }

    // Attach the joint's own SPECIFICATION: its RESTRICTION (where the coordinate may
    // go, joint_range2dp) and its actuator CAPABILITY (what the drive can deliver,
    // joint_drive2dp). Both hold their NEUTRAL values -- unrestricted, ideal -- until
    // one is set, so a joint that is never given either behaves exactly as it did.
    // Read back through joint_props(idx). Stating them is a change of SPECIFICATION and
    // never a change of joint kind, which is why they are setters on an existing joint
    // rather than arguments of the add_*_body calls.
    void set_joint_range(size_t idx, joint_range2dp const& r)
    {
        if (!(r.lo <= r.hi))
            throw std::runtime_error(
                "dynamic_system2dp: a joint range must have lo <= hi.");
        if (r.k_stop < 0.0 || r.c_stop < 0.0)
            throw std::runtime_error("dynamic_system2dp: a joint stop's stiffness and "
                                     "damping must not be negative.");
        // A MOTOR joint has no scalar coordinate to bound -- its configuration is a
        // motor over a subspace, and its restriction is a region of that subspace (a
        // cone, a box), which is a different object. Holding the NEUTRAL value is
        // harmless there, because it says nothing; being given an interval is not, and
        // refusing it here is the difference between a modelling error that is reported
        // and one that looks exactly like a stated restriction while doing nothing.
        if (!joint[idx].screws.empty() && !is_unrestricted(r))
            throw std::runtime_error(
                "dynamic_system2dp: a scalar joint range cannot restrict a motor "
                "joint (cylindrical / spherical / planar / free) -- its restriction is a "
                "region of its screw subspace, which this type does not express.");
        // and the model refuses to be BUILT outside its own restriction: a joint already
        // standing where the new bound forbids is a specification error, not a state to
        // be silently corrected
        if (joint[idx].screws.empty() && (joint[idx].phi < r.lo || joint[idx].phi > r.hi))
            throw std::runtime_error(std::string("dynamic_system2dp: joint coordinate ") +
                                     std::to_string(joint[idx].phi) +
                                     " lies outside the range [" + std::to_string(r.lo) +
                                     ", " + std::to_string(r.hi) +
                                     "] it is being given.");
        joint[idx].range = r;
    }

    void set_joint_drive(size_t idx, joint_drive2dp const& dr)
    {
        if (dr.tau_max < 0.0 || dr.qd_max < 0.0 || dr.qdd_max < 0.0 || dr.armature < 0.0)
            throw std::runtime_error(
                "dynamic_system2dp: an actuator capability must not be negative (the "
                "neutral value is an ideal drive: infinite bounds, zero armature).");
        // a PASSIVE joint takes no actuator torque, whichever is stated first: a torque
        // already registered on it is refused here, a later one by set_joint_torque
        if (!dr.actuated && (torque_.contains(idx) || torque_v_.contains(idx)))
            throw std::runtime_error("dynamic_system2dp: joint " + std::to_string(idx) +
                                     " carries an actuator torque and cannot be made "
                                     "passive (actuated = false); clear the torque "
                                     "first.");
        joint[idx].drive = dr;
    }

    // Attach a GROUNDED spatial spring + damper to frame `idx`: a body-fixed point
    // `anchor_b` (body frame, z = 1) tied to the inertial anchor `p0_world` by
    // anisotropic stiffness `k` (world axes) and isotropic damping `c`. If `p0_world` is
    // omitted the current world position of the attachment point is taken as the rest
    // position. A frame may carry several. See grounded_spring2dp for the force law.
    void add_grounded_spring(size_t idx, vec2dp const& anchor_b, vec2dp const& k,
                             value_t c = 0.0)
    {
        vec2dp const p0 = unitize(move2dp(anchor_b, get_pos_trafo(idx, 0)));
        springs_[idx].push_back(grounded_spring2dp{anchor_b, p0, k, c});
    }

    void add_grounded_spring(size_t idx, vec2dp const& anchor_b, vec2dp const& p0_world,
                             vec2dp const& k, value_t c)
    {
        springs_[idx].push_back(grounded_spring2dp{anchor_b, p0_world, k, c});
    }

    void clear_grounded_springs(size_t idx) { springs_.erase(idx); }

    // Current angular acceleration of revolute joint `idx`, from the COUPLED joint-space
    // forward dynamics at the present state (no integration).
    value_t joint_accel(size_t idx)
    {
        auto const rc = dof_coords();
        auto const qdd = forward_dynamics(rc);
        for (size_t c = 0; c < rc.size(); ++c)
            if (rc[c].frame == idx && rc[c].k == 0) return qdd[c];
        return 0.0;
    }

    // all generalised accelerations of the dof coordinates (dof_coords() order)
    std::vector<value_t> joint_accelerations() { return forward_dynamics(dof_coords()); }

    // Recompute the joint accelerations from the applied forces (forward dynamics) and
    // write them into the per-frame relative acceleration twists, so accel_twist_world /
    // point_acceleration then return the ACTUAL dynamic accelerations (not just the
    // velocity-product bias left after step()). Call this before reading accelerations
    // for force / acceleration visualisation.
    void sync_accelerations()
    {
        auto const rc = dof_coords();
        auto const qdd = forward_dynamics(rc); // zeroes rel_atwist internally
        for (size_t c = 0; c < rc.size(); ++c) {
            twist2dp const a = qdd[c] * screw_of(rc[c]);
            set_accel_twist(rc[c].frame,
                            (rc[c].k == 0) ? a : relative_accel_twist(rc[c].frame) + a);
        }
    }

    // Advance the system by dt: every dynamic joint -- 1-dof and free (floating) -- is
    // integrated together in the coupled joint-space forward dynamics. RK4 throughout.
    void step(value_t dt)
    {
        auto const rc = dof_coords();
        if (!rc.empty())
            coupled_step(rc, dt); // uses time_ for sub-step wrench/drive eval
        time_ += dt;              // advance the clock (coupled_step restores it to t0)
        apply_driven_joints();    // prescribe the driven joints at t + dt (final state)
    }

    // --- mass distribution ------------------------------------------------------------
    //
    // The total mass, the centre of mass, and gravity as ONE wrench -- the sum of the
    // force lines wdg(C_i, m_i g) -- so a moment about any point is one moment_about():
    // about the centre of mass it vanishes, which is the test. The centre of mass is
    // the projective point sum: with every body origin (its centre of mass) unitized,
    // sum m_i C_i has the WEIGHT sum m_i, so unitizing the sum IS the mass-weighted
    // mean -- no division, the weight carries the mass.
    value_t total_mass() const
    {
        value_t m = 0.0;
        for (size_t i = 0; i < size(); ++i)
            m += body[i].mass;
        return m;
    }

    vec2dp centre_of_mass() const
    {
        vec2dp acc{}; // sum of m_i C_i: a point of weight sum m_i
        for (size_t i = 0; i < size(); ++i)
            if (body[i].mass > 0.0)
                acc = acc + body[i].mass * unitize(move2dp(O_2dp, get_pos_trafo(i, 0)));
        return (total_mass() > 0.0) ? unitize(acc) : O_2dp;
    }

    // Its velocity and acceleration: the same mass weighting applied to the bodies'
    // own, v_C = sum m_i v(C_i) / sum m_i and likewise for a_C -- so the three agree
    // by construction. Both are DIRECTIONS (weight zero), not points. The
    // acceleration is the dynamic one: it reflects the current gravity, force
    // elements, constraint reactions and registered joint torques, so with the
    // actuators off it is what the mechanism does by itself. Newton's law for the
    // whole mechanism reads total_mass() * a_C = the net external force, which is
    // the resultant of gravity_wrench() and the reactions -- the centroidal statement
    // a walking controller commands.
    vec2dp centre_of_mass_velocity() const
    {
        vec2dp v{};
        value_t const M = total_mass();
        if (M <= 0.0) return v;
        // one forward pass for every frame's world motor and twists -- a point_velocity
        // per body walked each body to the root again
        auto const w = world_forward_pass();
        for (size_t i = 0; i < size(); ++i) {
            if (body[i].mass <= 0.0) continue;
            vec2dp const C = unitize(move2dp(O_2dp, w.M[i]));
            v = v + body[i].mass * velocity_field(w.V[i], C);
        }
        return v / M;
    }

    vec2dp centre_of_mass_acceleration() const
    {
        vec2dp a{};
        value_t const M = total_mass();
        if (M <= 0.0) return a;
        // one forward pass for every frame's world motor and twists -- a
        // point_acceleration per body walked each body to the root again
        auto const w = world_forward_pass();
        for (size_t i = 0; i < size(); ++i) {
            if (body[i].mass <= 0.0) continue;
            vec2dp const C = unitize(move2dp(O_2dp, w.M[i]));
            a = a + body[i].mass * accel_field(w.V[i], w.A[i], C);
        }
        return a / M;
    }

    bivec2dp gravity_wrench() const
    {
        bivec2dp W{};
        for (size_t i = 0; i < size(); ++i) {
            if (body[i].mass <= 0.0) continue;
            vec2dp const c = unitize(move2dp(O_2dp, get_pos_trafo(i, 0)));
            W = W + wdg(c, body[i].mass * grav);
        }
        return W;
    }

    // The momentum of the whole mechanism as ONE bivector, the sum of the bodies'
    // momentum_world(). Its weight is the linear momentum, total_mass() times
    // centre_of_mass_velocity(); its moment about a point R, moment_about(R, P), is the
    // angular momentum about R. Newton-Euler for the whole mechanism is one equation,
    // dP/dt = the sum of the external wrenches (gravity_wrench() plus reactions and
    // applied wrenches), so in free flight the moment about the centre of mass is
    // conserved whatever the joints do. A sum over some of the bodies is not: it misses
    // the momentum the joints exchange with the rest.
    bivec2dp total_momentum() const
    {
        bivec2dp P{};
        for (size_t i = 1; i < size(); ++i)
            if (body[i].mass > 0.0) P = P + momentum_world(i);
        return P;
    }

    // --- energy diagnostics (inertial / world frame) ---------------------------------

    // total kinetic energy: sum over bodies of 1/2 <V_body, I(V_body)>, the spatial
    // inertia-map quadratic form (= 1/2 m|v_cm|^2 + 1/2 I_cm omega^2), evaluated with the
    // body twist V_body = the world twist pulled into the body frame where the inertia
    // map lives. Same form as in 3D.
    value_t kinetic_energy() const
    {
        value_t ke = 0.0;
        for (size_t i = 1; i < size(); ++i) {
            auto const Minv = rrev(get_pos_trafo(i, 0));       // world -> body i
            twist2dp const Vb = move2dp(twist_world(i), Minv); // body twist of body i
            ke += 0.5 * spatial_dot(Vb, body[i].I(Vb));
        }
        return ke;
    }

    // total gravitational potential energy: sum over bodies of  -m (g . r_cm)
    value_t potential_energy() const
    {
        value_t pe = 0.0;
        for (size_t i = 1; i < size(); ++i) {
            vec2dp const cm_w = move2dp(O_2dp, get_pos_trafo(i, 0));
            pe += -body[i].mass * (grav.x * cm_w.x + grav.y * cm_w.y);
            // joint-spring potential 1/2 k (q - q0)^2 (zero unless a spring is attached)
            value_t const dq = joint[i].phi - joint[i].q_rest;
            pe += 0.5 * joint[i].stiffness * dq * dq;
            // and the STOP's, 1/2 k_stop d^2 over the penetration d -- zero inside the
            // restriction, and zero altogether unless a stop was stated. Without it an
            // energy gate would read a stop's stored work as a loss.
            auto const& r = joint[i].range;
            value_t const d_stop = (joint[i].phi > r.hi)   ? joint[i].phi - r.hi
                                   : (joint[i].phi < r.lo) ? joint[i].phi - r.lo
                                                           : value_t(0.0);
            pe += 0.5 * r.k_stop * d_stop * d_stop;
        }
        // grounded-spring potential 1/2 (k.x dx^2 + k.y dy^2)
        for (auto const& [fi, sps] : springs_) {
            auto const M = get_pos_trafo(fi, 0);
            for (auto const& sp : sps) {
                vec2dp const P = unitize(move2dp(sp.anchor_b, M));
                vec2dp const d = P - sp.p0_world;
                pe += 0.5 * (sp.k.x * d.x * d.x + sp.k.y * d.y * d.y);
            }
        }
        return pe;
    }

    value_t total_energy() const { return kinetic_energy() + potential_energy(); }

    // World-frame momentum bivector of body idx: the body momentum I(V_body) transported
    // to the world frame by the adjoint. Summed over the bodies of a free-floating
    // assembly it is CONSERVED (no gravity, no external wrench) -- the gate for the
    // floating base, complementing energy conservation. Same form as in 3D.
    bivec2dp momentum_world(size_t idx) const
    {
        auto const M = get_pos_trafo(idx, 0);                   // body -> world
        twist2dp const Vb = move2dp(twist_world(idx), rrev(M)); // body twist
        return move2dp(body[idx].I(Vb), M);                     // momentum back to world
    }

    // --- the Jacobian ---------------------------------------------------------------
    //
    // The columns of the (space) Jacobian of a frame f are the world joint screws of its
    // ancestor dof joints, S_j = move2dp(screw_b, M_j) -- the twist the frame acquires
    // per unit rate of joint j; the same columns assemble_mass_bias() and mass_matrix()
    // build. The BODY Jacobian pulls every column into frame f, J_b = Ad(rrev(M_f)) J_s.
    // Columns of joints that are not ancestors of f are zero; the order is dof_joints()
    // order. jacobian_columns() returns the columns as twists, jacobian() the flat 3 x n
    // row-major matrix (rows = the twist components x, y, z = the angular rate in the z
    // slot) the shared solvers consume, and jacobian(f, cols) the column subset. Same
    // construction as the 3D case.
    std::vector<twist2dp> jacobian_columns(size_t f, bool body_form = false)
    {
        auto const rc = dof_coords();
        std::vector<twist2dp> J(rc.size());
        mvec2dp_u const Mf_inv = body_form ? rrev(get_pos_trafo(f, 0)) : mvec2dp_u{};
        for (size_t c = 0; c < rc.size(); ++c) {
            if (!is_ancestor(rc[c].frame, f)) continue;
            twist2dp const S = world_screw(rc[c]);
            J[c] = body_form ? move2dp(S, Mf_inv) : S;
        }
        return J;
    }

    // flat 3 x n row-major Jacobian of frame f (see jacobian_columns)
    std::vector<value_t> jacobian(size_t f, bool body_form = false)
    {
        auto const cols = jacobian_columns(f, body_form);
        size_t const n = cols.size();
        std::vector<value_t> J(3 * n, 0.0);
        for (size_t j = 0; j < n; ++j) {
            J[0 * n + j] = cols[j].x;
            J[1 * n + j] = cols[j].y;
            J[2 * n + j] = cols[j].z;
        }
        return J;
    }

    // flat 3 x k row-major Jacobian restricted to the joints `joints` (frame indices, in
    // the given order): every screw of a listed joint is a column, so a motor joint takes
    // several and k is the number of screws; a frame without a dof joint one zero column
    std::vector<value_t> jacobian(size_t f, std::vector<size_t> const& joints,
                                  bool body_form = false)
    {
        auto const rc = dof_coords();
        auto const cols = jacobian_columns(f, body_form);
        size_t const none = rc.size();
        std::vector<size_t> sel; // the selected coordinates, in the order of `joints`
        for (size_t const jt : joints) {
            size_t const before = sel.size();
            for (size_t i = 0; i < rc.size(); ++i)
                if (rc[i].frame == jt) sel.push_back(i);
            if (sel.size() == before) sel.push_back(none); // not a dof joint: zero column
        }
        size_t const k = sel.size();
        std::vector<value_t> J(3 * k, 0.0);
        for (size_t c = 0; c < k; ++c) {
            if (sel[c] == none) continue;
            auto const& col = cols[sel[c]];
            J[0 * k + c] = col.x;
            J[1 * k + c] = col.y;
            J[2 * k + c] = col.z;
        }
        return J;
    }

    // The joint-space mass matrix over dof_coords() (n x n, row-major) of the dof joints'
    // bodies -- a DRIVEN joint's body is left out, which is where it differs from
    // mass_bias()'s M -- plus the actuators' reflected inertia on the diagonal. The
    // composite rigid body algorithm, as the recursive assembly: composite world inertias
    // from the leaves up, each column walked up its coordinate's ancestors, O(n^2). No
    // side effect.
    std::vector<value_t> mass_matrix()
    {
        auto const rc = dof_coords();
        size_t const n = rc.size();
        auto const w = world_forward_pass();
        size_t const nf = size();
        std::vector<twist2dp> S(n);
        for (size_t c = 0; c < n; ++c)
            S[c] = move2dp(screw_of(rc[c]), w.M[rc[c].frame]);
        std::vector<Inertia2dp<value_t>> Ic(nf);
        for (size_t const fb : dof_joints())
            add_world_inertia(Ic[fb], fb, w.M[fb]);
        for (size_t f = nf; f-- > 1;) {
            size_t const p = parent(f);
            if (p == f) continue;
            Ic[p] += Ic[f];
        }
        auto const fc = group_by_frame(rc, nf);
        std::vector<value_t> Mmat(n * n, 0.0);
        for (size_t k = 0; k < n; ++k) {
            size_t const fk = rc[k].frame;
            bivec2dp const F = Ic[fk](S[k]);
            for (size_t j : fc.of(fk))
                Mmat[j * n + k] = spatial_dot(S[j], F);
            for (size_t f = fk; parent(f) != f;) {
                f = parent(f);
                for (size_t j : fc.of(f)) {
                    value_t const m = spatial_dot(S[j], F);
                    Mmat[j * n + k] = m;
                    Mmat[k * n + j] = m;
                }
            }
        }
        // the actuators' reflected inertia, exactly as the assembly adds it
        for (size_t j = 0; j < n; ++j)
            Mmat[j * n + j] += joint[rc[j].frame].drive.armature;
        return Mmat;
    }

    // The joint-space equation of motion, read off in one assembly pass: returns
    // { M (n*n, row-major), RHS (n) } over dof_coords(), the quantities of
    //
    //     M(q) q-ddot = RHS(q, q-dot) + tau        (open chain; a closed loop
    //                                               subtracts G^T lambda)
    //
    // RHS carries gravity, the velocity-product (Coriolis/centripetal) bias, the
    // joint springs/dampers, the applied wrenches and the grounded springs -- i.e.
    // the whole passive right-hand side; classical robotics' bias h(q, q-dot) is
    // -RHS plus the actuator-independent forces, sign per the equation above. The
    // actuator torques registered via set_joint_torque are EXCLUDED by design: a
    // feedback law that computes tau from this accessor (computed torque,
    // gravity compensation) must not see its own output in the bias. Unlike
    // mass_matrix(), M here includes the inertia of kinematically DRIVEN joints
    // (the moving-base contribution) -- it is exactly the matrix forward dynamics
    // solves. Same bias-pass side effect as the assembly (rel_atwist zeroed).
    std::pair<std::vector<value_t>, std::vector<value_t>> mass_bias()
    {
        return assemble_mass_bias(dof_coords(), /*with_joint_torques=*/false);
    }
    // the same {M, RHS} by the DIRECT assembly -- the virtual-work sum over every body
    // and every pair of coordinates, O(n^3) -- kept as the reference the recursive
    // assembly behind mass_bias() is gated against (equal to rounding); nothing in the
    // dynamics calls it
    std::pair<std::vector<value_t>, std::vector<value_t>> mass_bias_direct()
    {
        return assemble_mass_bias_direct(dof_coords(), /*with_joint_torques=*/false);
    }

    // the registered actuator torques (set_joint_torque) at the current clock, one entry
    // per dof coordinate (dof_coords() order) -- what the actuators add to the right-hand
    // side of M q-ddot = RHS + tau, and what mass_bias() leaves out. A controller that
    // probes its plant by setting a torque reads here what the setting changed.
    std::vector<value_t> joint_torques() const
    {
        auto const rc = dof_coords();
        std::vector<value_t> tau(rc.size(), value_t(0.0));
        add_joint_torques(rc, tau);
        return tau;
    }

    // INVERSE DYNAMICS by the recursive Newton-Euler algorithm (O(n), no mass matrix
    // formed): the generalised forces tau that give the dof coordinates (dof_coords()
    // order) the accelerations qdd, in mass_bias()'s convention M q-ddot = RHS + tau --
    // the registered actuator torques EXCLUDED, as there. The 3D twin's recursion (see
    // there) with the planar body wrench of body_bias_wrench. Same bias-pass side
    // effect as the assembly.
    std::vector<value_t> inverse_dynamics(std::vector<value_t> const& qdd)
    {
        auto const rc = dof_coords();
        size_t const n = rc.size();
        if (qdd.size() != n)
            throw std::invalid_argument(
                "dynamic_system2dp::inverse_dynamics: qdd needs one entry per dof "
                "coordinate (" +
                std::to_string(n) + "), got " + std::to_string(qdd.size()));
        twist2dp const z{};
        for (size_t c = 0; c < n; ++c)
            set_accel_twist(rc[c].frame, z);
        auto const w = world_forward_pass();
        size_t const nf = size();
        std::vector<twist2dp> S(n);
        for (size_t c = 0; c < n; ++c)
            S[c] = move2dp(screw_of(rc[c]), w.M[rc[c].frame]);
        std::vector<twist2dp> Aq(nf, z); // each frame's own S q-ddot
        for (size_t c = 0; c < n; ++c)
            Aq[rc[c].frame] += qdd[c] * S[c];
        std::vector<twist2dp> A(nf, z);
        for (size_t f = 0; f < nf; ++f) {
            size_t const p = parent(f);
            A[f] = ((p == f) ? z : A[p]) + w.c[f] + Aq[f];
        }
        std::vector<bivec2dp> F(nf, bivec2dp{});
        for (size_t fb : inertia_bodies()) {
            auto const M = w.M[fb];
            F[fb] +=
                move2dp(body[fb].I(move2dp(A[fb], rrev(M))), M) + body_bias_wrench(fb, w);
        }
        for (auto const& [fi, W] : frame_wrenches())
            F[fi] -= W;
        for (size_t f = nf; f-- > 1;) {
            size_t const p = parent(f);
            if (p != f) F[p] += F[f];
        }
        std::vector<value_t> Q(n, 0.0);
        add_joint_forces(rc, Q, /*with_joint_torques=*/false);
        std::vector<value_t> tau(n);
        for (size_t c = 0; c < n; ++c)
            tau[c] = spatial_dot(S[c], F[rc[c].frame]) +
                     joint[rc[c].frame].drive.armature * qdd[c] - Q[c];
        return tau;
    }

    // THE CORIOLIS MATRIX C(q, q-dot), n x n row-major over dof_coords(): the
    // Christoffel-consistent factorization of the velocity-product forces, Mdot - 2C
    // skew. The 3D twin's construction (see there) on the plane's 3 x 3 maps,
    //
    //     C = sum_i J_i^T ( I_i Jdot_i + B_i(v_i) J_i )
    //     B(v) x = 1/2 ( [v, I x] - I [v, x] + [x, I v] )        ([a, b] = rcmt(a, b))
    //
    // C q-dot is the velocity-product part of the bias where nothing moves but the
    // coordinates; Mdot - 2C stays skew with a driven joint too. O(n^2). Inertia2dp
    // serves as the 3 x 3 map B.
    std::vector<value_t> coriolis_matrix()
    {
        auto const rc = dof_coords();
        size_t const n = rc.size();
        auto const w = world_forward_pass();
        size_t const nf = size();
        std::vector<twist2dp> S(n), Sd(n);
        for (size_t c = 0; c < n; ++c) {
            S[c] = move2dp(screw_of(rc[c]), w.M[rc[c].frame]);
            Sd[c] = rcmt(w.V[rc[c].frame], S[c]);
        }
        static twist2dp const basis[3] = {
            twist2dp{1.0, 0.0, 0.0}, twist2dp{0.0, 1.0, 0.0}, twist2dp{0.0, 0.0, 1.0}};
        std::vector<Inertia2dp<value_t>> Ic(nf), Bc(nf);
        for (size_t fb : inertia_bodies()) {
            Inertia2dp<value_t> Ib;
            add_world_inertia(Ib, fb, w.M[fb]);
            twist2dp const v = w.V[fb];
            bivec2dp const h = Ib(v);
            auto bv = Bc[fb].view();
            for (size_t cc = 0; cc < 3; ++cc) {
                twist2dp const& x = basis[cc];
                bivec2dp const b = 0.5 * (rcmt(v, Ib(x)) - Ib(rcmt(v, x)) + rcmt(x, h));
                bv[0, cc] += b.x;
                bv[1, cc] += b.y;
                bv[2, cc] += b.z;
            }
            Ic[fb] += Ib;
        }
        for (size_t f = nf; f-- > 1;) {
            size_t const p = parent(f);
            if (p == f) continue;
            Ic[p] += Ic[f];
            Bc[p] += Bc[f];
        }
        auto const fc = group_by_frame(rc, nf);
        std::vector<value_t> C(n * n, 0.0);
        for (size_t k = 0; k < n; ++k) {
            size_t const fk = rc[k].frame;
            bivec2dp const Fk = Ic[fk](Sd[k]) + Bc[fk](S[k]);
            for (size_t j : fc.of(fk))
                C[j * n + k] = spatial_dot(S[j], Fk);
            for (size_t f = fk; parent(f) != f;) {
                f = parent(f);
                for (size_t j : fc.of(f)) {
                    C[j * n + k] = spatial_dot(S[j], Fk);
                    C[k * n + j] = spatial_dot(S[k], Ic[fk](Sd[j]) + Bc[fk](S[j]));
                }
            }
        }
        return C;
    }

  protected:

    // Extension point for a subclass: inject configuration-dependent world
    // wrenches into the force assembly, evaluated at each RK4 sub-step. Each
    // returned (frame_idx, wrench) pair is folded onto that frame's supporting
    // joints exactly like an applied wrench (same spatial_dot(S_j, W) pairing).
    // The generic base contributes none; a subclass overrides this to add its
    // own force elements without the base knowing anything about them.
    virtual std::vector<std::pair<size_t, bivec2dp>> extra_wrenches() { return {}; }

  private:

    // Spatial (reciprocal / Klein) pairing of a velocity twist with a momentum or
    // wrench bivector -> scalar. This is the dimension-agnostic inertia-map quadratic
    // form: with mom = I(xi), the value <xi, I(xi)> equals 2x the kinetic energy of a
    // body moving with body twist xi -- the mass AND the angular term are carried
    // uniformly by the inertia map I, with no separate m|v|^2 + I_cm*w^2 split. This is
    // the form that lifts UNCHANGED to 3D (I becomes the 6x6 Inertia3dp, the pairing the
    // BiVec3dp screw reciprocal product). In PGA2DP the pairing is the regressive product
    //
    //   spatial_dot(xi, mom) = -rwdg(xi, mom) = xi.y*mom.x - xi.x*mom.y + xi.z*mom.z.
    static value_t spatial_dot(twist2dp const& xi, bivec2dp const& mom)
    {
        return -value_t(rwdg(xi, mom));
    }
    // ... and the scale the rounding of spatial_dot(S, I(S)) carries: |S|_1^2 times the
    // sum of the inertia map's entries in absolute value -- a bound of every product the
    // quadratic form sums, so a form that cancels to ~0 (a mass ON the axis) can be told
    // from one that is small (the forward dynamics' refusal of a joint that moves no
    // inertia). Built from the inertia, not from I(S): on the axis I(S) cancels too.
    static value_t inertia_form_gauge(twist2dp const& S, Inertia2dp<value_t> const& I)
    {
        value_t g = 0.0;
        for (twist2dp const e : {twist2dp{1.0, 0.0, 0.0}, twist2dp{0.0, 1.0, 0.0},
                                 twist2dp{0.0, 0.0, 1.0}}) {
            bivec2dp const w = I(e);
            g += std::abs(w.x) + std::abs(w.y) + std::abs(w.z);
        }
        value_t const s = std::abs(S.x) + std::abs(S.y) + std::abs(S.z);
        return s * s * g;
    }

    // --- generalised coordinates: the seam every solver walks -------------------------
    //
    // A coordinate is (frame, k): the k-th screw of that joint. For a 1-dof joint the
    // screw is screw_b and the rate omega; for a motor joint screws[k] and rate[k]. The
    // helpers below are the ONLY place the two families are told apart, so the assembly,
    // the Jacobians and the integrator are written once over coordinates. Same
    // construction as the 3D case.

    twist2dp const& screw_of(coord c) const
    {
        auto const& js = joint[c.frame];
        return js.screws.empty() ? js.screw_b : js.screws[c.k];
    }
    twist2dp world_screw(coord c)
    {
        return move2dp(screw_of(c), get_pos_trafo(c.frame, 0));
    }

    value_t coord_rate(coord c) const
    {
        auto const& js = joint[c.frame];
        return js.screws.empty() ? js.omega : js.rate[c.k];
    }
    void set_coord_rate(coord c, value_t v)
    {
        auto& js = joint[c.frame];
        if (js.screws.empty()) js.omega = v;
        else js.rate[c.k] = v;
    }

    // coordinates of a body-frame twist in a motor joint's screw basis (least squares on
    // the 3 x k system; exact for a twist in the subspace)
    std::vector<value_t> coords_in_screws(size_t idx, twist2dp const& B) const
    {
        auto const& S = joint[idx].screws;
        size_t const k = S.size();
        std::vector<value_t> A(3 * k), b{B.x, B.y, B.z};
        for (size_t j = 0; j < k; ++j) {
            A[0 * k + j] = S[j].x;
            A[1 * k + j] = S[j].y;
            A[2 * k + j] = S[j].z;
        }
        return hd::ga::minnorm_solve(A, b, k);
    }

    // The integrator state of the coordinates `rc`: u = [positions..., rates...]; the
    // positions of a 1-dof joint its q, of a motor joint the coordinates of the generator
    // B since the last commit (M(t) = M (x) rexp(1/2 B), B restarting at 0 each step).
    // dq/dt = q-dot resp. dB/dt = dexp^-1(B) Omega (the free-body retraction, D0).
    void read_state(std::vector<coord> const& rc, std::vector<value_t>& u) const
    {
        size_t const n = rc.size();
        u.assign(2 * n, 0.0);
        for (size_t c = 0; c < n; ++c) {
            auto const& js = joint[rc[c].frame];
            u[c] = js.screws.empty() ? js.phi : 0.0;
            u[n + c] = coord_rate(rc[c]);
        }
    }

    void write_state(std::vector<coord> const& rc, std::vector<value_t> const& u)
    {
        size_t const n = rc.size();
        for (size_t c = 0; c < n; ++c) {
            auto& js = joint[rc[c].frame];
            if (js.screws.empty()) {
                js.phi = u[c];
                js.omega = u[n + c];
                apply_joint_state(rc[c].frame);
                continue;
            }
            js.rate[rc[c].k] = u[n + c];
            if (rc[c].k + 1 == js.screws.size()) {
                twist2dp B{};
                for (size_t k = 0; k < js.screws.size(); ++k)
                    B = B + u[c - (js.screws.size() - 1) + k] * js.screws[k];
                auto const& Ms = stage_M_[rc[c].frame] = rgpr(js.M, rexp(0.5 * B));
                set_pose(rc[c].frame, pose2dp_from_motor(Ms));
                twist2dp V{};
                for (size_t k = 0; k < js.screws.size(); ++k)
                    V = V + js.rate[k] * js.screws[k];
                set_twist(rc[c].frame, V);
            }
        }
    }

    void state_rates(std::vector<coord> const& rc, std::vector<value_t> const& u,
                     std::vector<value_t> const& qdd, std::vector<value_t>& du) const
    {
        size_t const n = rc.size();
        for (size_t c = 0; c < n; ++c) {
            auto const& js = joint[rc[c].frame];
            du[n + c] = qdd[c];
            if (js.screws.empty()) {
                du[c] = u[n + c];
                continue;
            }
            if (rc[c].k == 0) {
                size_t const K = js.screws.size();
                twist2dp B{}, Om{};
                for (size_t k = 0; k < K; ++k) {
                    B = B + u[c + k] * js.screws[k];
                    Om = Om + u[n + c + k] * js.screws[k];
                }
                twist2dp const c1 = rcmt(B, Om);
                twist2dp const Bdot = Om + 0.5 * c1 + (1.0 / 12.0) * rcmt(B, c1);
                auto const bd = coords_in_screws(rc[c].frame, Bdot);
                for (size_t k = 0; k < K; ++k)
                    du[c + k] = bd[k];
            }
        }
    }

    void commit_state(std::vector<coord> const& rc, std::vector<value_t> const& u)
    {
        size_t const n = rc.size();
        for (size_t c = 0; c < n; ++c) {
            auto& js = joint[rc[c].frame];
            if (js.screws.empty()) {
                js.phi = u[c];
                js.omega = u[n + c];
                apply_joint_state(rc[c].frame);
                continue;
            }
            js.rate[rc[c].k] = u[n + c];
            if (rc[c].k + 1 == js.screws.size()) {
                twist2dp B{};
                for (size_t k = 0; k < js.screws.size(); ++k)
                    B = B + u[c - (js.screws.size() - 1) + k] * js.screws[k];
                js.M = rgpr(js.M, rexp(0.5 * B)); // re-anchor: B restarts at 0
                apply_joint_state(rc[c].frame);
            }
        }
        stage_M_.clear(); // the step is committed: joint_motor() is M again
    }

    // the coordinates of the given joint frames, in dof_coords() order
    std::vector<coord> coords_of(std::vector<size_t> const& frames) const
    {
        std::vector<coord> out;
        for (auto const& c : dof_coords())
            if (std::find(frames.begin(), frames.end(), c.frame) != frames.end())
                out.push_back(c);
        return out;
    }

    // Move the coordinates `rc` by `delta` (a Newton / projection step): q += delta for a
    // 1-dof joint, M <- M (x) rexp(1/2 sum delta_k S_k) for a motor joint.
    void increment_coords(std::vector<coord> const& rc, std::vector<value_t> const& delta)
    {
        for (size_t c = 0; c < rc.size(); ++c) {
            auto& js = joint[rc[c].frame];
            if (js.screws.empty()) {
                js.phi += delta[c];
                apply_joint_state(rc[c].frame);
                continue;
            }
            if (rc[c].k + 1 == js.screws.size()) {
                twist2dp B{};
                for (size_t k = 0; k < js.screws.size(); ++k)
                    B = B + delta[c - (js.screws.size() - 1) + k] * js.screws[k];
                js.M = rgpr(js.M, rexp(0.5 * B));
                apply_joint_state(rc[c].frame);
            }
        }
    }

    // the joint builders' preconditions (stated above add_revolute_body), to a computed
    // point's or direction's rounding; what passes is used as given
    static void require_pivot(char const* builder, static_frame2dp const& f,
                              vec2dp const& pivot)
    {
        if (std::abs(pivot.z - value_t(1.0)) <= eps_congruent) return;
        throw std::invalid_argument(fmt::format(
            "dynamic_system2dp::{}: frame '{}': the pivot must be a unitized point "
            "(z = 1), got z = {}{}",
            builder, f.get_name(), pivot.z,
            std::abs(pivot.z) <= eps_congruent ? " (a direction, not a point)" : ""));
    }
    static void require_unit_direction(char const* builder, static_frame2dp const& f,
                                       char const* what, vec2dp const& d)
    {
        if (!(std::abs(d.z) <= eps_congruent))
            throw std::invalid_argument(
                fmt::format("dynamic_system2dp::{}: frame '{}': the {} must have "
                            "z = 0 (a direction), got z = {}",
                            builder, f.get_name(), what, d.z));
        value_t const length = value_t(bulk_nrm(d));
        if (!(std::abs(length - value_t(1.0)) <= eps_congruent))
            throw std::invalid_argument(
                fmt::format("dynamic_system2dp::{}: frame '{}': the {} must have "
                            "unit length, got {}",
                            builder, f.get_name(), what, length));
    }

    // shared constructor for the 1-DOF screw joints (revolute / prismatic): the ONLY
    // difference between them is the screw generator passed in.
    void add_screw_joint(static_frame2dp const& f, body2dp const& b, joint2dp type,
                         vec2dp const& screw_b, value_t q0, value_t qdot0,
                         size_t parent_idx)
    {
        add_frame(f, parent_idx);
        size_t const idx = size() - 1;
        body[idx] = b;
        joint_state2dp js;
        js.type = type;
        js.screw_b = screw_b;
        js.rest = rrev(step_pos_trafo(idx)); // body->parent motor at the rest pose
        js.phi = q0;
        js.omega = qdot0;
        joint[idx] = js;
        apply_joint_state(idx); // write q0/qdot0 into the base pose + twist
    }

    // body->parent motor at generalised coordinate q: M(q) = rest (x) rexp(1/2 q *
    // screw). The SAME exponential builds a rotation (revolute, screw = finite point) or
    // a translation (prismatic, screw = ideal point); the operators do not change.
    mvec2dp_u joint_motor(size_t idx, value_t q) const
    {
        return rgpr(joint[idx].rest, rexp(0.5 * q * joint[idx].screw_b));
    }

    // Write the joint state into the base pose + relative twist, so all kinematic
    // queries (get_pos_trafo, twist_world, point_velocity, energy) stay valid: (q, q-dot)
    // for a 1-dof joint, (M, rates) for a motor joint; a rigid frame is left alone.
    void apply_joint_state(size_t idx)
    {
        auto const& js = joint[idx];
        if (!js.screws.empty()) { // motor joint: the motor IS the configuration
            set_pose(idx, pose2dp_from_motor(js.M));
            twist2dp V{};
            for (size_t k = 0; k < js.screws.size(); ++k)
                V = V + js.rate[k] * js.screws[k];
            set_twist(idx, V);
            return;
        }
        if (js.type == joint2dp::free) return;   // a rigid frame (no mass): nothing to do
        auto const M = joint_motor(idx, js.phi); // body->parent motor at q
        set_pose(idx, pose2dp_from_motor(M));
        set_twist(idx, js.omega * js.screw_b); // rel twist = q-dot * screw
    }

    // Re-evaluate every kinematically driven joint at the current clock time_: write its
    // prescribed q(t) = q0 + rate*t and q-dot = rate into the joint state (pose +
    // relative twist). The relative acceleration stays zero (constant rate), so the
    // driven joint's velocity propagates into the descendants' bias while adding no
    // prescribed q-ddot.
    void apply_driven_joints()
    {
        for (auto const& [idx, d] : driven_) {
            joint[idx].phi = d.q0 + d.rate * time_;
            joint[idx].omega = d.rate;
            apply_joint_state(idx);
        }
    }


    // Is joint frame `jf` on the path from body `bf` up to the root (inclusive)?
    bool is_ancestor(size_t jf, size_t bf) const
    {
        for (size_t n = bf;; n = parent(n)) {
            if (n == jf) return true;
            if (parent(n) == n) return false; // reached the root
        }
    }

    // THE DIRECT ASSEMBLY (the reference behind mass_bias_direct(); the dynamics run on
    // the recursive assemble_mass_bias below, which is gated equal to this to rounding).
    // The joint-space mass matrix M(q) and the generalised-force RHS for the coordinates
    // `rc`, by virtual work over the bodies (all quantities GA-native):
    //
    //   M[j][k] = sum_i  spatial_dot( S_j^body_i , I_i( S_k^body_i ) )  over bodies i
    //             having BOTH joints j,k as ancestors  (the spatial inertia-map form);
    //   RHS[j]  = sum_i m_i ( vcm_i(S_j) . g  -  vcm_i(S_j) . b_cm_i )  over bodies i
    //   having
    //             joint j as ancestor  (gravity generalised force minus Coriolis bias).
    //
    // S_j = move2dp(Q_j, M_{j->world}) is the world joint screw; S_j^body_i =
    // move2dp(S_j, rrev(M_i)) transports it into body i's frame (where its inertia map
    // I_i lives); vcm_i(S) = velocity_field(S, cm_i) is the cm velocity per unit joint
    // rate (a spatial-Jacobian column); b_cm_i is the velocity-product
    // (Coriolis/centripetal) cm acceleration at q-ddot = 0. Pre: the joint state (phi,
    // omega) is already applied to the base pose + relative twist.
    //
    // SIDE EFFECT: as the recursive assembly's, the bias pass zeroes the chain's relative
    // accel twists (rel_atwist).
    std::pair<std::vector<value_t>, std::vector<value_t>>
    assemble_mass_bias_direct(std::vector<coord> const& rc,
                              bool with_joint_torques = true)
    {
        size_t const n = rc.size();

        // velocity-product (bias) pass: zero the relative accel twists so the world accel
        // queries return only the q-ddot-independent Coriolis/centripetal part.
        for (size_t c = 0; c < n; ++c)
            set_accel_twist(rc[c].frame, twist2dp{});

        // World screws of the dof coordinates (the n unknowns).
        std::vector<vec2dp> S(n);
        for (size_t c = 0; c < n; ++c)
            S[c] = world_screw(rc[c]);

        // Inertia-bearing bodies: the dof joints AND the kinematically DRIVEN joints. A
        // driven joint is a MOVING BASE -- its body inertia still loads its ancestor dof
        // joints and its prescribed velocity feeds their centripetal/Coriolis bias.
        // Omitting driven bodies would silently drop their inertia (and make the mass
        // matrix singular if a driven joint carries the only inertia below a dof joint).
        std::vector<size_t> bl = dof_joints(); // each dynamic joint's body once
        for (auto const& [idx, d] : driven_)
            bl.push_back(idx);
        size_t const nb = bl.size();

        std::vector<vec2dp> cm(nb), bcm(nb);
        std::vector<mvec2dp_u> Minv(nb); // world -> body i motor
        std::vector<value_t> mass(nb);
        for (size_t i = 0; i < nb; ++i) {
            size_t const fb = bl[i];
            auto const M = get_pos_trafo(fb, 0);
            cm[i] = move2dp(O_2dp, M);
            bcm[i] = point_acceleration(cm[i], fb); // bias cm accel (rel_atwist = 0)
            Minv[i] = rrev(M);
            mass[i] = body[fb].mass;
        }

        std::vector<value_t> Mmat(n * n, 0.0), RHS(n, 0.0);
        for (size_t j = 0; j < n; ++j) {
            for (size_t i = 0; i < nb; ++i) { // contribution of body i to coordinate j
                if (!is_ancestor(rc[j].frame, bl[i])) continue;
                vec2dp const vj = velocity_field(S[j], cm[i]); // rcmt(S_j, cm_i)
                RHS[j] += mass[i] * (vj.x * grav.x + vj.y * grav.y) -
                          mass[i] * (vj.x * bcm[i].x + vj.y * bcm[i].y);
                auto const& I = body[bl[i]].I; // inertia about body i's cm (body frame)
                twist2dp const xj = move2dp(S[j], Minv[i]); // joint-j screw in body i
                for (size_t k = 0; k < n; ++k) {
                    if (!is_ancestor(rc[k].frame, bl[i])) continue;
                    twist2dp const xk = move2dp(S[k], Minv[i]);
                    // inertia-map quadratic form: carries mass + angular term uniformly
                    // (no S.z split), and is the form that lifts unchanged to 3D.
                    Mmat[j * n + k] += spatial_dot(xj, I(xk));
                }
            }
        }

        add_generalized_forces(rc, S, Mmat, RHS, with_joint_torques);
        return {std::move(Mmat), std::move(RHS)};
    }

    // The terms BOTH assemblies add after the inertial ones -- the reflected inertia on
    // the diagonal, the joints' springs, dampers and stops, the actuator torques, and
    // every external wrench (applied, grounded springs) projected onto the world screws
    // S of the coordinates `rc` -- shared so the direct and the recursive assembly cannot
    // drift apart in anything but the inertial sums.
    void add_generalized_forces(std::vector<coord> const& rc,
                                std::vector<vec2dp> const& S, std::vector<value_t>& Mmat,
                                std::vector<value_t>& RHS, bool with_joint_torques)
    {
        size_t const n = rc.size();
        // REFLECTED INERTIA (the actuator's rotor seen through its gear, N^2 I_rotor):
        // not a bound but a mass, so its place is the mass matrix's own DIAGONAL at
        // assembly -- the idiom the established libraries share, and the reason a geared
        // joint is harder to accelerate than its link alone suggests. Zero by default,
        // so the matrix is byte-unchanged for an ideal drive.
        for (size_t j = 0; j < n; ++j)
            Mmat[j * n + j] += joint[rc[j].frame].drive.armature;

        add_joint_forces(rc, RHS, with_joint_torques);

        // the external wrenches: W on frame fi contributes the generalised force
        // spatial_dot(S_j, W) to every coordinate j that supports fi (j's frame an
        // ancestor of fi) -- the rate of work of W under unit joint rate, the pairing
        // that yields the gravity term too
        for (auto const& [fi, W] : frame_wrenches())
            for (size_t j = 0; j < n; ++j)
                if (is_ancestor(rc[j].frame, fi)) RHS[j] += spatial_dot(S[j], W);
    }

    // The generalised forces that act on the coordinates themselves, added onto RHS (one
    // entry per coordinate of rc): each joint's spring/damper and stop, and -- unless
    // with_joint_torques is false -- its actuator torques. Shared by the assemblies and
    // the articulated-body recursion.
    void add_joint_forces(std::vector<coord> const& rc, std::vector<value_t>& RHS,
                          bool with_joint_torques)
    {
        size_t const n = rc.size();
        // linear spring/damper generalised forces on each joint coordinate (additive,
        // diagonal in joint space): tau_j += -k_j (q_j - q0_j) - c_j q-dot_j. Zero unless
        // a spring/damper was attached via set_joint_spring_damper.
        for (size_t j = 0; j < n; ++j) {
            auto const& js = joint[rc[j].frame];
            if (!js.screws.empty()) continue; // motor joints carry no coordinate spring
            RHS[j] += -js.stiffness * (js.phi - js.q_rest) - js.damping * js.omega;
            // the joint's own STOP: a one-sided spring-damper that engages only outside
            // the restriction and may only push the coordinate back INTO it, never pull
            // it in (see joint_range's comment for why the sign is clamped). Zero
            // unless a stop stiffness or damping was stated, and never touched inside
            // the range -- an unbounded interval cannot be left.
            auto const& r = js.range;
            if (r.k_stop > 0.0 || r.c_stop > 0.0) {
                if (js.phi > r.hi)
                    RHS[j] += std::min(value_t(0.0),
                                       -r.k_stop * (js.phi - r.hi) - r.c_stop * js.omega);
                else if (js.phi < r.lo)
                    RHS[j] += std::max(value_t(0.0),
                                       -r.k_stop * (js.phi - r.lo) - r.c_stop * js.omega);
            }
        }

        // actuator torques (generalised forces at the joints, evaluated at the current
        // clock time_): a coordinate joint's scalar, a motor joint's per-screw vector.
        // Zero unless a torque was attached via set_joint_torque. Skipped for the
        // mass_bias() accessor (with_joint_torques = false).
        if (with_joint_torques) add_joint_torques(rc, RHS);
    }

    // the registered actuator torques (set_joint_torque, evaluated at the current clock
    // time_) added onto RHS, one entry per coordinate of rc: a coordinate joint's
    // scalar, a motor joint's per-screw vector
    void add_joint_torques(std::vector<coord> const& rc, std::vector<value_t>& RHS) const
    {
        if (torque_.empty() && torque_v_.empty()) return;
        for (size_t j = 0; j < rc.size(); ++j) {
            if (auto const it = torque_.find(rc[j].frame);
                it != torque_.end() && it->second && joint[rc[j].frame].screws.empty())
                RHS[j] += it->second(*this, time_);
            if (auto const it = torque_v_.find(rc[j].frame);
                it != torque_v_.end() && it->second) {
                auto const tv = it->second(*this, time_);
                if (rc[j].k < tv.size()) RHS[j] += tv[rc[j].k];
            }
        }
    }

    // The external wrenches acting on frames, world frame, in a fixed order: the applied
    // wrenches (evaluated at the current clock time_), the grounded springs/dampers
    // (recomputed from the live state, not a function of time) and the subclass's
    // extra_wrenches(). Shared by the assemblies (projected onto the supporting
    // coordinates) and the articulated-body recursion (applied to the frame's body).
    std::vector<std::pair<size_t, bivec2dp>> frame_wrenches()
    {
        std::vector<std::pair<size_t, bivec2dp>> out;
        for (auto const& [fi, fn] : wrench_)
            if (fn) out.emplace_back(fi, fn(*this, time_));
        // grounded spatial springs/dampers: for each spring on frame fi, the live world
        // attachment point P and its velocity v_P give the restoring force F (world-axis
        // anisotropic stiffness + isotropic damping); the force line wdg(P, F) is the
        // wrench
        for (auto const& [fi, sps] : springs_) {
            auto const M = get_pos_trafo(fi, 0);
            twist2dp const Vw = twist_world(fi); // world velocity twist of frame fi
            for (auto const& sp : sps) {
                vec2dp const P = unitize(move2dp(sp.anchor_b, M)); // world point (z = 1)
                vec2dp const v = velocity_field(Vw, P);            // world point velocity
                vec2dp const F{-sp.k.x * (P.x - sp.p0_world.x) - sp.c * v.x,
                               -sp.k.y * (P.y - sp.p0_world.y) - sp.c * v.y, 0.0};
                out.emplace_back(fi, wdg(P, F));
            }
        }
        // application-specific external wrenches contributed by a subclass. Empty in the
        // generic base.
        for (auto const& fw : extra_wrenches())
            out.push_back(fw);
        return out;
    }

    // THE RECURSIVE ASSEMBLY (O(n) bias, O(n^2) mass matrix; the composite rigid body
    // algorithm and the Newton-Euler backward pass), the same {M, RHS} as
    // assemble_mass_bias_direct to rounding -- the 3D assembly's construction, see there:
    // body i contributes to coordinate j exactly when it lies in the SUBTREE of j's
    // frame, so per frame
    //
    //     I_c(f) = sum of the world inertia maps of the bodies in f's subtree
    //     F_c(f) = sum of their force lines wdg(c_i, m_i (g - a_i))
    //
    // accumulated once from the leaves up, and M[j][k] = <S_j, I_c(f) S_k> with f the
    // deeper of the two frames (0 when neither is an ancestor of the other), RHS[j] =
    // <S_j, F_c(frame j)>. In the plane the velocity-product bias is the centre of
    // mass's bias acceleration a_i alone -- angular velocities add, so there is no
    // gyroscopic term -- which is why F_c is a sum of force lines.
    //
    // SIDE EFFECT: this runs the bias pass, zeroing the chain's relative accel twists
    // (rel_atwist) so the world accel queries return only the q-ddot-independent part.
    //
    // Split out of forward_dynamics() as the reuse seam for the closed-loop layer
    // (ga_pga2dp_ops_constraints.hpp): the constrained KKT solver assembles on top of
    // this without duplicating the inertia-map assembly. Private (the public read-only
    // view is mass_bias()); the closed-loop layer reaches it through friendship (see the
    // forward declaration above). Returns { Mmat (n*n, row-major), RHS (n) }.
    // with_joint_torques = false skips the set_joint_torque fold (the mass_bias()
    // accessor: a feedback law reading the assembly must not see its own torque).
    std::pair<std::vector<value_t>, std::vector<value_t>>
    assemble_mass_bias(std::vector<coord> const& rc, bool with_joint_torques = true)
    {
        size_t const n = rc.size();
        for (size_t c = 0; c < n; ++c)
            set_accel_twist(rc[c].frame, twist2dp{});

        size_t const nf = size();
        auto const wp = world_forward_pass();
        auto const& Mw = wp.M;
        auto const& Vw = wp.V;
        auto const& Aw = wp.A;
        std::vector<vec2dp> S(n);
        for (size_t c = 0; c < n; ++c)
            S[c] = move2dp(screw_of(rc[c]), Mw[rc[c].frame]);

        std::vector<Inertia2dp<value_t>> Ic(nf);
        std::vector<bivec2dp> Fc(nf, bivec2dp{});
        for (size_t fb : inertia_bodies()) {
            auto const M = Mw[fb];
            add_world_inertia(Ic[fb], fb, M);
            vec2dp const cm = move2dp(O_2dp, M);
            vec2dp const acm = accel_field(Vw[fb], Aw[fb], cm); // bias (rel_atwist = 0)
            value_t const m = body[fb].mass;
            Fc[fb] += wdg(cm, vec2dp{m * (grav.x - acm.x), m * (grav.y - acm.y), 0.0});
        }
        for (size_t f = nf; f-- > 1;) {
            size_t const p = parent(f);
            if (p == f) continue;
            Ic[p] += Ic[f];
            Fc[p] += Fc[f];
        }

        // the mass matrix by the composite rigid body algorithm (see the 3D assembly)
        auto const fc = group_by_frame(rc, nf);
        std::vector<value_t> Mmat(n * n, 0.0), RHS(n, 0.0);
        for (size_t k = 0; k < n; ++k) {
            size_t const fk = rc[k].frame;
            bivec2dp const F = Ic[fk](S[k]);
            for (size_t j : fc.of(fk))
                Mmat[j * n + k] = spatial_dot(S[j], F);
            for (size_t f = fk; parent(f) != f;) {
                f = parent(f);
                for (size_t j : fc.of(f)) {
                    value_t const m = spatial_dot(S[j], F);
                    Mmat[j * n + k] = m;
                    Mmat[k * n + j] = m;
                }
            }
            RHS[k] = spatial_dot(S[k], Fc[fk]);
        }
        add_generalized_forces(rc, S, Mmat, RHS, with_joint_torques);
        return {std::move(Mmat), std::move(RHS)};
    }

    // ONE FORWARD PASS, parents first (see the 3D twin): every frame's world motor M,
    // velocity V and acceleration A by world_VA's own update, plus c, the part of A a
    // frame adds over its parent's that its own coordinates' accelerations do not carry.
    // Roots contribute nothing (V = A = c = 0).
    struct world_pass {
        std::vector<mvec2dp_u> M;
        std::vector<twist2dp> V, A, c;
    };
    world_pass world_forward_pass() const
    {
        size_t const nf = size();
        twist2dp const z{};
        world_pass w{std::vector<mvec2dp_u>(nf), std::vector<twist2dp>(nf, z),
                     std::vector<twist2dp>(nf, z), std::vector<twist2dp>(nf, z)};
        for (size_t f = 0; f < nf; ++f) {
            size_t const p = parent(f);
            if (p == f) {
                w.M[f] = get_pos_trafo(f, 0);
                continue;
            }
            w.M[f] = rgpr(w.M[p], rrev(step_pos_trafo(f)));
            twist2dp const zeta = move2dp(relative_twist(f), w.M[f]);
            twist2dp const zetadot = move2dp(relative_accel_twist(f), w.M[f]);
            w.V[f] = w.V[p] + zeta;
            w.A[f] = w.A[p] + zetadot + rcmt(w.V[f], zeta);
            w.c[f] = zetadot + rcmt(w.V[f], zeta);
        }
        return w;
    }

    // each frame's coordinates in rc (ascending, as rc lists them), flat: frame f's are
    // of(f) -- the per-frame lists the recursions walk, in two allocations rather than
    // one per frame
    struct frame_coords {
        std::vector<size_t> off, idx;
        std::span<size_t const> of(size_t f) const
        {
            return {idx.data() + off[f], off[f + 1] - off[f]};
        }
    };
    static frame_coords group_by_frame(std::vector<coord> const& rc, size_t nf)
    {
        frame_coords g;
        g.off.assign(nf + 1, 0);
        for (auto const& c : rc)
            ++g.off[c.frame + 1];
        for (size_t f = 0; f < nf; ++f)
            g.off[f + 1] += g.off[f];
        g.idx.resize(rc.size());
        std::vector<size_t> fill(g.off.begin(), g.off.end() - 1);
        for (size_t c = 0; c < rc.size(); ++c)
            g.idx[fill[rc[c].frame]++] = c;
        return g;
    }

    // the inertia-bearing bodies: the dof joints' frames AND the driven joints'
    std::vector<size_t> inertia_bodies() const
    {
        std::vector<size_t> bl = dof_joints();
        for (auto const& [idx, d] : driven_)
            bl.push_back(idx);
        return bl;
    }

    // add body fb's inertia map, carried to the world by its motor M, onto Iw: the 3x3
    // on the bivector basis, column c = move(I(move(e_c, M^-1)), M)
    void add_world_inertia(Inertia2dp<value_t>& Iw, size_t fb, mvec2dp_u const& M) const
    {
        static twist2dp const basis[3] = {
            twist2dp{1.0, 0.0, 0.0}, twist2dp{0.0, 1.0, 0.0}, twist2dp{0.0, 0.0, 1.0}};
        auto const Minv = rrev(M);
        auto const& I = body[fb].I;
        auto v = Iw.view();
        for (size_t c = 0; c < 3; ++c) {
            bivec2dp const w = move2dp(I(move2dp(basis[c], Minv)), M);
            v[0, c] += w.x;
            v[1, c] += w.y;
            v[2, c] += w.z;
        }
    }

    // body fb's wrench equation in the world is f = I_w A + p. The planar model keeps
    // the assembly's: the velocity-product part of the net wrench is the force line
    // through the centre of mass carrying m times its bias acceleration (angular
    // velocities add in the plane), so p = wdg(c, m (a_c - g)) - I_w A_bias, which makes
    // f = I_w (A - A_bias) + wdg(c, m (a_c - g))
    bivec2dp body_bias_wrench(size_t fb, world_pass const& w) const
    {
        auto const M = w.M[fb];
        auto const& I = body[fb].I;
        vec2dp const cm = move2dp(O_2dp, M);
        vec2dp const acm = accel_field(w.V[fb], w.A[fb], cm);
        value_t const m = body[fb].mass;
        return wdg(cm, vec2dp{m * (acm.x - grav.x), m * (acm.y - grav.y), 0.0}) -
               move2dp(I(move2dp(w.A[fb], rrev(M))), M);
    }

    // JOINT-SPACE FORWARD DYNAMICS by THE ARTICULATED-BODY ALGORITHM (O(n)), the 3D
    // twin's recursion on the plane's 3x3 inertia maps -- see there for the formulas,
    // the refusal of a joint that moves no inertia and what it replaced. The result is
    // the assembly's M^-1 (RHS + tau) to rounding. Same bias-pass side effect.
    std::vector<value_t> forward_dynamics(std::vector<coord> const& rc)
    {
        size_t const n = rc.size();
        twist2dp const z{};
        for (size_t c = 0; c < n; ++c)
            set_accel_twist(rc[c].frame, z);
        auto const w = world_forward_pass();
        size_t const nf = size();
        auto const fc = group_by_frame(rc, nf);
        std::vector<twist2dp> S(n);
        for (size_t c = 0; c < n; ++c)
            S[c] = move2dp(screw_of(rc[c]), w.M[rc[c].frame]);
        std::vector<value_t> Q(n, 0.0);
        add_joint_forces(rc, Q, /*with_joint_torques=*/true);

        std::vector<Inertia2dp<value_t>> IA(nf);
        std::vector<bivec2dp> pA(nf, bivec2dp{});
        for (size_t fb : inertia_bodies()) {
            add_world_inertia(IA[fb], fb, w.M[fb]);
            pA[fb] += body_bias_wrench(fb, w);
        }
        for (auto const& [fi, W] : frame_wrenches())
            pA[fi] -= W;

        static twist2dp const basis[3] = {
            twist2dp{1.0, 0.0, 0.0}, twist2dp{0.0, 1.0, 0.0}, twist2dp{0.0, 0.0, 1.0}};
        // per frame: its coordinates' U = I^A S, W_a = sum_b D^-1_ab U_b, D^-1 and u, in
        // fixed storage (k <= 3) -- the recursion allocates nothing for a frame whose
        // joint has one coordinate, and inverts its D by one division
        struct art {
            std::array<bivec2dp, 3> U{};
            std::array<bivec2dp, 3> W{};
            std::array<value_t, 9> Dinv{};
            std::array<value_t, 3> u{};
        };
        std::vector<art> ar(nf);
        for (size_t f = nf; f-- > 0;) {
            size_t const p = parent(f);
            auto const cs = fc.of(f);
            size_t const k = cs.size();
            Inertia2dp<value_t> Ia = IA[f];
            bivec2dp pa = pA[f];
            if (k > 0) {
                auto& ra = ar[f];
                std::array<value_t, 9> D{};
                for (size_t a = 0; a < k; ++a)
                    ra.U[a] = IA[f](S[cs[a]]);
                for (size_t a = 0; a < k; ++a) {
                    for (size_t b = 0; b < k; ++b)
                        D[a * k + b] = spatial_dot(S[cs[a]], ra.U[b]);
                    D[a * k + a] += joint[f].drive.armature;
                    ra.u[a] = Q[cs[a]] - spatial_dot(S[cs[a]], pA[f]);
                    // judged against the rounding its own terms carry, not against 0:
                    // a mass ON the axis cancels to +-1e-16, not to 0, and until
                    // 2026-10-27 that passed and returned accelerations of ~1e16
                    value_t const gauge =
                        inertia_form_gauge(S[cs[a]], IA[f]) + joint[f].drive.armature;
                    if (!(D[a * k + a] > value_t(64.0) * eps * gauge))
                        throw std::runtime_error(
                            std::string("dynamic_system2dp: joint '") +
                            frame(f).get_name() +
                            "' moves no inertia (every body it carries is massless, or "
                            "their mass sits on its axis), so the mass matrix is "
                            "singular. Give a link below it a mass, or drive the joint "
                            "(set_driven_rate).");
                }
                if (k == 1) ra.Dinv[0] = value_t(1.0) / D[0];
                else {
                    std::vector<value_t> const Dv(D.begin(), D.begin() + k * k);
                    for (size_t b = 0; b < k; ++b) {
                        std::vector<value_t> e(k, 0.0);
                        e[b] = 1.0;
                        auto const col = hd::ga::lu_solve(Dv, e, k);
                        for (size_t a = 0; a < k; ++a)
                            ra.Dinv[a * k + b] = col[a];
                    }
                }
                for (size_t a = 0; a < k; ++a) {
                    bivec2dp Wa = bivec2dp{};
                    for (size_t b = 0; b < k; ++b)
                        Wa += ra.Dinv[a * k + b] * ra.U[b];
                    ra.W[a] = Wa;
                }
                // I^a = I^A - sum_a U_a <., W_a>, column by column on the twist basis
                auto v = Ia.view();
                for (size_t cc = 0; cc < 3; ++cc) {
                    bivec2dp d = bivec2dp{};
                    for (size_t a = 0; a < k; ++a)
                        d += spatial_dot(basis[cc], ra.W[a]) * ra.U[a];
                    v[0, cc] -= d.x;
                    v[1, cc] -= d.y;
                    v[2, cc] -= d.z;
                }
                pa += Ia(w.c[f]);
                for (size_t a = 0; a < k; ++a) {
                    value_t s = 0.0;
                    for (size_t b = 0; b < k; ++b)
                        s += ra.Dinv[a * k + b] * ra.u[b];
                    pa += s * ra.U[a];
                }
            }
            else {
                pa += IA[f](w.c[f]);
            }
            if (p == f) continue; // a root hands on nothing
            IA[p] += Ia;
            pA[p] += pa;
        }

        std::vector<twist2dp> A(nf, z);
        std::vector<value_t> qdd(n, 0.0);
        for (size_t f = 0; f < nf; ++f) {
            size_t const p = parent(f);
            twist2dp a = ((p == f) ? z : A[p]) + w.c[f];
            auto const cs = fc.of(f);
            size_t const k = cs.size();
            if (k > 0) {
                auto const& ra = ar[f];
                std::array<value_t, 3> rr{};
                for (size_t b = 0; b < k; ++b)
                    rr[b] = ra.u[b] - spatial_dot(a, ra.U[b]);
                for (size_t ai = 0; ai < k; ++ai) {
                    value_t s = 0.0;
                    for (size_t b = 0; b < k; ++b)
                        s += ra.Dinv[ai * k + b] * rr[b];
                    qdd[cs[ai]] = s;
                }
                for (size_t ai = 0; ai < k; ++ai)
                    a += qdd[cs[ai]] * S[cs[ai]];
            }
            A[f] = a;
        }
        return qdd;
    }

    // Integrate the coupled coordinates `rc` over dt via the shared rk4_step. The state
    // is u = [positions..., rates...] (read_state): for a 1-dof joint (q, q-dot), for a
    // motor joint (the generator coordinates since the last commit, the rates); the
    // derivative is (q-dot, q-ddot) resp. (dexp^-1(B) Omega, q-ddot) (state_rates),
    // recomputed each sub-step by writing u into the joints, refreshing the poses +
    // twists, and solving the coupled forward dynamics. After the step the motor joints'
    // generators are folded into their motors (commit_state), so a floating body is
    // integrated exactly as the standalone free-body integrator did -- fourth order on
    // the group -- while sharing the mass matrix with the joints it carries.
    void coupled_step(std::vector<coord> const& rc, value_t dt)
    {
        size_t const n = rc.size();
        std::vector<value_t> u_mem, uh_mem(2 * 2 * n), rhs_mem(2 * n);
        read_state(rc, u_mem);
        stage_M_.clear(); // (a step that threw may have left a stage behind)
        auto u = std::mdspan<value_t, std::dextents<size_t, 1>>(u_mem.data(), 2 * n);
        auto uh = std::mdspan<value_t, std::dextents<size_t, 2>>(uh_mem.data(), 2, 2 * n);
        auto const rhs =
            std::mdspan<value_t const, std::dextents<size_t, 1>>(rhs_mem.data(), 2 * n);

        // thread the RK4 sub-step time into time_ so a time-varying applied wrench is
        // sampled at the correct stage time; restore the clock on exit (step() advances
        // it by dt). t_i + {0, dt/2, dt/2, dt} for the four stages.
        value_t const t0 = time_;
        for (size_t s = 1; s <= 4; ++s) {
            time_ = rk4_get_time(t0, dt, s - 1);
            apply_driven_joints(); // prescribe the moving base at this stage time
            write_state(rc, u_mem);
            auto const qdd = forward_dynamics(rc);
            state_rates(rc, u_mem, qdd, rhs_mem);
            rk4_step(u, uh, rhs, dt, s);
        }
        time_ = t0;
        commit_state(rc, u_mem); // integrated state -> joints + kinematic layers
    }
};

/////////////////////////////////////////////////////////////////////////////////////////
// SMALL OSCILLATIONS about a state of a dynamic_system2dp: the linearized equation of
// motion (linearize) and the normal modes about an equilibrium (modal_analysis).
//
// The dynamics of the dof coordinates q (dof_coords() order) is the residual
//
//     r(q, q', q'') = inverse_dynamics(q'') - joint_torques() = 0
//
// -- the generalized forces a drive would have to add for q'', less those the
// registered actuators do add (mass_bias()'s convention, M q'' = RHS + tau). Expanded to
// first order about the state (q0, q0') and its accelerations q_dd0 =
// joint_accelerations(), at which r = 0:
//
//     M dq'' + (D + G) dq' + (K + N) dq = 0
//
//     K + N = dr/dq    (at q0', q_dd0)   K symmetric: stiffness,  N skew: circulatory
//     D + G = dr/dq'   (at q0,  q_dd0)   D symmetric: damping,    G skew: gyroscopic
//
// M = mass_bias().first, the matrix the forward dynamics solves: it keeps the inertia of
// kinematically DRIVEN joints below a dof joint, which mass_matrix() leaves out (a
// rotor spun by a driven joint on a massless carrier: mass_matrix() is singular). Both
// derivatives are central differences of r, so they see every force the dynamics sees
// -- gravity, joint springs, dampers and stops, grounded springs, applied wrenches and
// torques given as laws of the state (a PD hold), and the extra_wrenches() seam. A
// coordinate joint is perturbed by set_joint, the FREE joint (the motor joint of the
// plane) in the integrator's own chart, M0 (x) rexp(1/2 h S_k) with S_k its k-th
// body-frame screw (a twist2dp, the plane's twists being vectors): its coordinates are
// those of the step's generator B, zero at the state, with the joint's rates as their
// rates there. (Where a motor joint MOVES, B' = Omega + 1/2 [B, Omega] adds a term
// linear in B that these matrices do not carry; at rest it vanishes.) A driven joint
// stays where the clock puts it -- a moving base, not a coordinate.
//
// The central difference errs by O(h^2) in truncation and by about eps |f| / h in
// rounding, |f| the size of the forces it differences. At the default h = 1e-6 (rad, m,
// or a chart coordinate), measured: a double pendulum's stiffness to 1.7e-13 (the
// truncation, h^2 / 6 of it), a body held by springs 1.6 m off the origin to 7e-11 (the
// rounding). A coordinate joint within h of its range is refused: set_joint clamps into
// the range, and a stop is not smooth at its bound.
//
// The system is returned BIT FOR BIT as it came in -- joints, poses, twists, the
// acceleration twists the assembly zeroes; the clock is not touched -- also when the
// analysis throws. Call it between steps, not from a law inside one. Loop closures are
// not seen: closed_loop_system2dp holds its spanning tree as a dynamic_system2dp
// (system()), and handed that tree, these functions return the TREE's matrices and
// modes, the closures ignored.
/////////////////////////////////////////////////////////////////////////////////////////

// The central-difference steps of linearize(): `h` on every dof coordinate and on its
// rate, in the coordinate's own units; `h_coord`, when not empty, one step per dof
// coordinate (dof_coords() order) in its place; linearize() and modal_analysis() default
// them.
struct linearize_options2dp {
    value_t h{1.0e-6};
    std::vector<value_t> h_coord{};
};

// The linearized equation of motion M dq'' + (D + G) dq' + (K + N) dq = 0 about a state:
// n dof coordinates, the matrices n x n row-major, q_dd0 the accelerations at the state
// (zero at an equilibrium).
struct linearization2dp {
    size_t n{0};
    std::vector<value_t> q_dd0;
    std::vector<value_t> M, D, G, K, N;
};

// The normal modes about an equilibrium: omega_sq ascending and signed, `shapes` n x n
// row-major with column k the shape of omega_sq[k] in joint coordinates, M-orthonormal
// (shapes^T M shapes = Id); M and K the matrices solved, q_dd0 the accelerations at the
// state, asymmetry = |N|_F / |K|_F (Frobenius norms).
struct modes2dp {
    size_t n{0};
    std::vector<value_t> omega_sq;
    std::vector<value_t> shapes;
    std::vector<value_t> M, K;
    std::vector<value_t> q_dd0;
    value_t asymmetry{0.0};
};

inline linearization2dp linearize(dynamic_system2dp& sys,
                                  linearize_options2dp const& options = {})
{
    auto const rc = sys.dof_coords();
    size_t const n = rc.size();
    std::vector<value_t> h(n, options.h);
    if (!options.h_coord.empty()) {
        if (options.h_coord.size() != n)
            throw std::invalid_argument(
                "linearize: options.h_coord needs one step per dof coordinate (" +
                std::to_string(n) + "), got " + std::to_string(options.h_coord.size()));
        h = options.h_coord;
    }
    for (value_t const hk : h)
        if (!(hk > value_t(0)) || !std::isfinite(hk))
            throw std::invalid_argument(
                "linearize: every step must be positive and finite");
    for (size_t c = 0; c < n; ++c) {
        size_t const f = rc[c].frame;
        auto const& js = sys.joint_props(f);
        if (!js.screws.empty()) continue;
        if (js.phi - h[c] < js.range.lo || js.phi + h[c] > js.range.hi)
            throw std::invalid_argument("linearize: joint '" + sys.frame(f).get_name() +
                                        "' stands within the step h of its range; "
                                        "set_joint would clamp the perturbation");
    }

    // the state the analysis starts from: restored bit for bit at the end
    size_t const nf = sys.size();
    std::vector<pose2dp> pose(nf);
    std::vector<twist2dp> vel(nf), acc(nf);
    for (size_t f = 0; f < nf; ++f) {
        pose[f] = sys.frame(f).get_pose();
        vel[f] = sys.relative_twist(f);
        acc[f] = sys.relative_accel_twist(f);
    }
    struct joint_start {
        value_t phi{0.0}, omega{0.0};
        mvec2dp_u M;
        std::vector<value_t> rate;
    };
    std::vector<joint_start> js0(nf);
    for (size_t const f : sys.dof_joints()) {
        auto const& js = sys.joint_props(f);
        js0[f] = joint_start{js.phi, js.omega, js.M, js.rate};
    }
    auto reset_joint = [&](size_t f) {
        if (sys.joint_props(f).screws.empty()) {
            sys.set_joint(f, js0[f].phi);
            sys.set_joint_rate(f, js0[f].omega);
        }
        else {
            sys.set_joint_motor(f, js0[f].M);
            sys.set_joint_rates(f, js0[f].rate);
        }
    };
    auto restore = [&]() {
        for (size_t const f : sys.dof_joints())
            reset_joint(f);
        for (size_t f = 0; f < nf; ++f) {
            sys.set_pose(f, pose[f]);
            sys.set_twist(f, vel[f]);
            sys.set_accel_twist(f, acc[f]);
        }
    };

    linearization2dp lin;
    lin.n = n;
    try {
        lin.q_dd0 = sys.joint_accelerations();
        lin.M = sys.mass_bias().first;
        auto residual = [&]() {
            auto r = sys.inverse_dynamics(lin.q_dd0);
            auto const tau = sys.joint_torques();
            for (size_t i = 0; i < n; ++i)
                r[i] -= tau[i];
            return r;
        };
        // move coordinate c by s: its position (rate == false) or its rate
        auto perturb = [&](size_t c, value_t s, bool rate) {
            size_t const f = rc[c].frame;
            auto const& js = sys.joint_props(f);
            if (js.screws.empty()) {
                if (rate) sys.set_joint_rate(f, js0[f].omega + s);
                else sys.set_joint(f, js0[f].phi + s);
                return;
            }
            if (rate) {
                auto rates = js0[f].rate;
                rates[rc[c].k] += s;
                sys.set_joint_rates(f, rates);
            }
            else {
                sys.set_joint_motor(
                    f, rgpr(js0[f].M, rexp(value_t(0.5) * s * js.screws[rc[c].k])));
            }
        };
        std::vector<value_t> KN(n * n), DG(n * n);
        for (size_t c = 0; c < n; ++c) {
            for (bool const rate : {false, true}) {
                perturb(c, h[c], rate);
                auto const rp = residual();
                perturb(c, -h[c], rate);
                auto const rm = residual();
                reset_joint(rc[c].frame);
                auto& out = rate ? DG : KN;
                for (size_t i = 0; i < n; ++i)
                    out[i * n + c] = (rp[i] - rm[i]) / (value_t(2) * h[c]);
            }
        }
        lin.K.assign(n * n, value_t(0));
        lin.N.assign(n * n, value_t(0));
        lin.D.assign(n * n, value_t(0));
        lin.G.assign(n * n, value_t(0));
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                lin.K[i * n + j] = value_t(0.5) * (KN[i * n + j] + KN[j * n + i]);
                lin.N[i * n + j] = value_t(0.5) * (KN[i * n + j] - KN[j * n + i]);
                lin.D[i * n + j] = value_t(0.5) * (DG[i * n + j] + DG[j * n + i]);
                lin.G[i * n + j] = value_t(0.5) * (DG[i * n + j] - DG[j * n + i]);
            }
        }
    }
    catch (...) {
        restore();
        throw;
    }
    restore();
    return lin;
}

// THE NORMAL MODES about an EQUILIBRIUM: K phi = omega^2 M phi with the M and K of
// linearize(), by generalized_sym_eigen. The dof coordinates must be at rest (every rate
// zero; refused otherwise); a driven joint may move -- it is the base, and its
// centrifugal stiffness is part of K. omega_sq comes ascending and SIGNED: negative, an
// unstable mode (it grows as cosh); about zero, a rigid-body mode that no force resists.
// The modes are undamped: D belongs to linearize().
//
// GYROSCOPIC COUPLING IS REFUSED, |G|_F above 1e-6 of sqrt(|K|_F |M|_F). With it the
// motion is that of M q_dd + G q_d + K q = 0, whose frequencies are not those of K and M
// alone: a gimbal around a driven rotor has 12.3 and 71.7 rad/s where K and M give 29.7
// twice, and a bead on a spun rod stays at the axis where they give omega^2 < 0. G is
// exactly zero without a driven joint and without a force law that reads the rates.
// linearize() returns the matrices; generalized_sym_eigen(K, M, n) gives the modes of K
// and M alone where they are wanted.
//
// A state that is not an equilibrium has no modes in this sense. Its dr/dq picks up
// dM/dq q_dd0, and on a motor joint the generalized forces through the chart's bracket,
// both asymmetric -- so it is refused when |N|_F exceeds 1e-6 |K|_F (as is a circulatory
// force at an equilibrium, a follower load, whose N is not zero either), and q_dd0 is
// reported always. With ONE degree of freedom N vanishes identically and the refusal
// cannot fire: there the reported q_dd0 is the check (a pendulum held off its rest
// returns the slope of its restoring force as a "mode").
inline modes2dp modal_analysis(dynamic_system2dp& sys,
                               linearize_options2dp const& options = {})
{
    for (auto const& c : sys.dof_coords()) {
        auto const& js = sys.joint_props(c.frame);
        value_t const rate = js.screws.empty() ? js.omega : js.rate[c.k];
        if (rate != value_t(0))
            throw std::invalid_argument(
                "modal_analysis: joint '" + sys.frame(c.frame).get_name() +
                "' moves; the modes are those of a state at rest (linearize() gives "
                "the matrices about a moving one)");
    }
    auto lin = linearize(sys, options);
    size_t const n = lin.n;
    value_t k_sq = 0.0;
    value_t n_sq = 0.0;
    value_t g_sq = 0.0;
    value_t m_sq = 0.0;
    for (size_t i = 0; i < n * n; ++i) {
        k_sq += lin.K[i] * lin.K[i];
        n_sq += lin.N[i] * lin.N[i];
        g_sq += lin.G[i] * lin.G[i];
        m_sq += lin.M[i] * lin.M[i];
    }
    if (n_sq > value_t(1.0e-12) * k_sq)
        throw std::invalid_argument(
            "modal_analysis: not an equilibrium -- the stiffness has a skew part N "
            "above 1e-6 of K (linearize() gives the matrices and q_dd0 there)");
    if (g_sq > value_t(1.0e-12) * std::sqrt(k_sq * m_sq))
        throw std::invalid_argument(
            "modal_analysis: gyroscopic coupling -- G is above 1e-6 of sqrt(|K| |M|), "
            "and "
            "the motion's frequencies are not those of K and M alone (linearize() gives "
            "the matrices)");
    auto [omega_sq, shapes] = generalized_sym_eigen(lin.K, lin.M, n);
    modes2dp md;
    md.n = n;
    md.omega_sq = std::move(omega_sq);
    md.shapes = std::move(shapes);
    md.asymmetry = (k_sq > value_t(0)) ? std::sqrt(n_sq / k_sq) : value_t(0);
    md.M = std::move(lin.M);
    md.K = std::move(lin.K);
    md.q_dd0 = std::move(lin.q_dd0);
    return md;
}

} // namespace hd::ga::pga

// value_t convenience aliases (inertia2dp, ...) live in ga_usr_types_mechanics.hpp, next
// to the other mechanics convenience types.
