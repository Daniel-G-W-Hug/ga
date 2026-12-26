#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "../detail/ga_solver.hpp" // hd::ga::lu_decomp / lu_backsubs / det
#include "../ega/ga_ega3d_ops.hpp" // ega::wdg (the volume of a tetrahedron)
#include "../ga_usr_types.hpp"     // value_t type aliases
#include "../ga_usr_utilities.hpp" // hd::ga::rk4_step (shared RK4 integrator)
#include "../ga_value_t.hpp"       // for value_t used in convenience type alias
#include "fmt/format.h"            // fmt::format (the refusals' messages)
#include "ga_pga3dp_ops.hpp"

#include <algorithm> // std::find, std::reverse
#include <array>
#include <cmath>      // std::abs
#include <cstddef>    // std::ptrdiff_t
#include <cstdint>    // uint32_t, uint64_t (mesh indices, edge keys)
#include <functional> // std::function (time-varying applied wrench)
#include <limits>     // std::numeric_limits
#include <mdspan>
#include <optional> // std::optional (multistep integrator state)
#include <span>     // std::span (per-frame coordinate lists)
#include <stdexcept>
#include <string>
#include <unordered_map> // std::unordered_map (frame name -> index)
#include <utility>       // std::pair, std::move (assemble_mass_bias return)
#include <vector>

/////////////////////////////////////////////////////////////////////////////////////////
// provides pga3dp rigid-body mechanics, built on the pga3dp ops:
//
// The classes form ONE inheritance chain, each layer adding state to the one below;
// pick the lowest that answers the question.
//
// - static_frame3dp     -> one frame posed vs. its parent (name + pose3dp)
// - static_system3dp    -> a tree of them: add_frame(), index_of(), frame(), parent(),
//                          get_pos_trafo() between any two frames
// - kinematic_system3dp -> + a relative twist per frame: set_state()/set_twist(),
//                          point_velocity(), point_acceleration(), twist_world()
// - dynamic_system3dp   -> + mass and forces: add_body(), add_revolute_body(),
//                          add_prismatic_body(), step(), and the read-offs below
//
// Value types the chain is built from:
//
// - Inertia3dp<T>       -> the body inertia map (6x6); get_point_inertia(),
//                          get_cuboid_inertia(), get_disc_inertia(),
//                          get_inertia_inverse(); move_inertia() (the map of the
//                          body moved by a motor)
// - mesh_mass_properties3dp -> volume, mass, centre and inertia map of a closed
//                          triangle mesh; get_mesh_inertia()
// - principal_axes3dp   -> the principal frame (a motor) and moments of an inertia
//                          map; principal_axes()
// - pose3dp             -> a frame's pose vs. its parent
// - kin_state3dp        -> its momentary velocity / acceleration
// - body3dp             -> a body's inertial record; make_cuboid_body(),
//                          make_disc_body(), make_point_body3dp(),
//                          make_body_from_inertia(), make_body_from_mesh()
// - joint3dp / joint_state3dp -> the reduced-coordinate joint of a body vs. its parent
// - joint_range3dp      -> where a 1-dof joint MAY GO (an interval on q plus the
//                          one-sided STOP that realizes it; neutral value
//                          (-inf, +inf) with no stop, i.e. the unrestricted joint).
//                          is_unrestricted() asks whether it says anything at all
// - joint_drive3dp      -> what its actuator CAN DELIVER (force / rate / rate-change
//                          bounds, reflected inertia; neutral value an ideal drive)
// - grounded_spring3dp  -> the body-point-to-ground spring/damper element
// - screw_axis3dp       -> Chasles' axis of a motor or a twist; screw_axis()
// - screw_system3dp     -> span and Lie closure of a set of joint screws; screw_system()
//
// Free functions:
//
// - motor_from_pose3dp() / pose3dp_from_motor() -> the pose <-> motor converters
// - moment_about(R, F)  -> the torque of a force line about a point
// - couple(M)           -> the wrench of a torque alone (ga_pga3dp_ops.hpp)
// - compute_omega_dot() -> the angular acceleration of a moving frame
// - linearize(sys, opt) -> M dq'' + (D + G) dq' + (K + N) dq = 0 about the state
//                          (linearize_options3dp in, linearization3dp out)
// - modal_analysis(sys) -> the normal modes K phi = omega^2 M phi about an equilibrium
//                          (modes3dp)
//
// Read-offs on dynamic_system3dp (the ones an external law consumes):
//
// - total_mass(), centre_of_mass(), centre_of_mass_velocity(),
//   centre_of_mass_acceleration()
// - gravity_wrench()    -> gravity as ONE wrench
// - kinetic_energy(), potential_energy(), total_energy(), momentum_world()
// - total_momentum()    -> the whole mechanism's momentum as ONE bivector
// - jacobian_columns() / jacobian() -> a frame's space or body Jacobian
// - mass_matrix(), mass_bias()      -> the joint-space equation of motion
// - mass_bias_direct()             -> the same, by the O(n^3) reference sum
// - joint_accelerations()          -> forward dynamics, articulated-body algorithm
// - inverse_dynamics(qdd)          -> the joint forces for qdd, recursive Newton-Euler
// - coriolis_matrix()              -> C(q, qdot), Mdot - 2C skew
// - joint_torques()                -> the registered actuator torques, per coordinate
//
// The joint's own specification: set_joint_range(), set_joint_drive() -- both
// validate, and set_joint() clamps into the range.
//
// Force elements: set_joint_spring_damper(), set_applied_wrench(), set_joint_torque(),
// add_grounded_spring(), set_driven_rate(), and the protected extra_wrenches() seam a
// subclass overrides to fold in application-specific wrenches.
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::pga {

// Forward declaration of the (optional) closed-loop layer in
// ga_pga3dp_ops_constraints.hpp. dynamic_system3dp grants it friendship so the
// constrained KKT / assembly solver can reuse the tree's private assembly seam
// (assemble_mass_bias, the joint screws, dof_joints/is_ancestor, apply_joint_state)
// WITHOUT widening the open-loop public API. Open-loop users never include the
// constraints header.
class closed_loop_system3dp;

////////////////////////////////////////////////////////////////////////////////
// Moment of a force line about a point.
//
// A force f applied at the point P is the line F = wdg(P, f) (ga_docu, "Modeling
// force and torque"): its weight carries f, its bulk the moment about the origin. The
// moment about an arbitrary point R is
//
//     tau_F(R) = bulk[(Q - R) ^ f]      Q any point on F (eq. action_line_moment_simple)
//              = bulk(F) - r ^ att(F)   r = the direction O -> R
//
// since bulk(F) = q ^ f and the wedge is linear -- so no point on the line has to be
// found. The result is a FREE bivector (weight zero): the torque of F at R. Force lines
// add, so moment_about(R, sum of force lines) is the resultant torque about R, and a
// body pivoted at R is in static equilibrium when it vanishes. In the plane the same
// expression reduces to the pseudoscalar R ^ F carried in the e12 component (eq.
// action_line_moment_planar); the form here is the one that is dimension-independent.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec3dp<T> moment_about(Vec3dp<T> const& R, BiVec3dp<T> const& F)
{
    Vec3dp<T> const Ru = unitize(R);
    Vec3dp<T> const r{Ru.x, Ru.y, Ru.z, T(0.0)};
    return bulk(F) - wdg(r, att(F));
}

////////////////////////////////////////////////////////////////////////////////
// Inertia3dp: Inertia matrix for 3D projective GA (6x6 matrix)
//
// Used for rigid body dynamics in PGA3DP. The inertia map I[Omega] maps the
// rate of change Omega (a BiVec3dp) to momentum (also a BiVec3dp).
//
// From ga_docu.pdf, "Modeling linear and angular momentum" (the component form):
// I_3D = m * [  0              Xz*Xw       -Xy*Xw        Xw^2     0        0       ]
//            [ -Xz*Xw          0            Xx*Xw        0        Xw^2     0       ]
//            [  Xy*Xw         -Xx*Xw        0            0        0        Xw^2    ]
//            [  Xy^2+Xz^2     -Xx*Xy       -Xx*Xz        0       -Xz*Xw    Xy*Xw   ]
//            [ -Xx*Xy          Xx^2+Xz^2   -Xy*Xz        Xz*Xw    0       -Xx*Xw   ]
//            [ -Xx*Xz         -Xy*Xz        Xx^2+Xy^2   -Xy*Xw    Xx*Xw    0       ]
//
// where X = (Xx, Xy, Xz, Xw) is the position vector with Xw as homogeneous coord.
//
// BiVec3dp components: (vx=e41, vy=e42, vz=e43, mx=e23, my=e31, mz=e12)
// The matrix maps: [Omega.vx, Omega.vy, Omega.vz, Omega.mx, Omega.my, Omega.mz]
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
struct Inertia3dp {
    std::array<T, 36> data{}; // row-major storage (6x6 matrix)

    // Default constructor (zero matrix)
    constexpr Inertia3dp() = default;

    // element-wise equality (lets a record holding an inertia map default its own)
    constexpr bool operator==(Inertia3dp const&) const = default;

    // Accumulate inertia from another point mass
    constexpr Inertia3dp& operator+=(Inertia3dp const& other)
    {
        for (size_t i = 0; i < 36; ++i) {
            data[i] += other.data[i];
        }
        return *this;
    }

    // Subtract inertia contribution
    constexpr Inertia3dp& operator-=(Inertia3dp const& other)
    {
        for (size_t i = 0; i < 36; ++i) {
            data[i] -= other.data[i];
        }
        return *this;
    }

    // mdspan accessor for 2D indexing (mutable)
    auto view() { return std::mdspan<T, std::extents<size_t, 6, 6>>{data.data()}; }

    // mdspan accessor for 2D indexing (const)
    auto view() const
    {
        return std::mdspan<T const, std::extents<size_t, 6, 6>>{data.data()};
    }

    // Apply inertia map: I[Omega]
    // (map rate of change bivector Omega to momentum bivector in 3D)
    // or
    // Apply inverse inertia map: I_inv[arg]
    // (map momentum bivector arg to bivector Omega in 3D)
    //
    // BiVec3dp components: vx=e41, vy=e42, vz=e43, mx=e23, my=e31, mz=e12
    BiVec3dp<T> operator()(BiVec3dp<T> const& Omega) const
    {
        auto I = view();
        return BiVec3dp<T>{
            I[0, 0] * Omega.vx + I[0, 1] * Omega.vy + I[0, 2] * Omega.vz +
                I[0, 3] * Omega.mx + I[0, 4] * Omega.my + I[0, 5] * Omega.mz,
            I[1, 0] * Omega.vx + I[1, 1] * Omega.vy + I[1, 2] * Omega.vz +
                I[1, 3] * Omega.mx + I[1, 4] * Omega.my + I[1, 5] * Omega.mz,
            I[2, 0] * Omega.vx + I[2, 1] * Omega.vy + I[2, 2] * Omega.vz +
                I[2, 3] * Omega.mx + I[2, 4] * Omega.my + I[2, 5] * Omega.mz,
            I[3, 0] * Omega.vx + I[3, 1] * Omega.vy + I[3, 2] * Omega.vz +
                I[3, 3] * Omega.mx + I[3, 4] * Omega.my + I[3, 5] * Omega.mz,
            I[4, 0] * Omega.vx + I[4, 1] * Omega.vy + I[4, 2] * Omega.vz +
                I[4, 3] * Omega.mx + I[4, 4] * Omega.my + I[4, 5] * Omega.mz,
            I[5, 0] * Omega.vx + I[5, 1] * Omega.vy + I[5, 2] * Omega.vz +
                I[5, 3] * Omega.mx + I[5, 4] * Omega.my + I[5, 5] * Omega.mz};
    }
};


// Create inertia matrix for a point mass at position X with mass m
// Pre: X should be unitized (X.w = 1 for finite points)
template <typename T>
    requires(std::floating_point<T>)
Inertia3dp<T> get_point_inertia(T m, Vec3dp<T> const& X)
{
    // X components: x=Xx, y=Xy, z=Xz, w=Xw (homogeneous)
    T const Xx = X.x;
    T const Xy = X.y;
    T const Xz = X.z;
    T const Xw = X.w;

    Inertia3dp<T> I;
    auto v = I.view();

    // Row 0: [0, Xz*Xw, -Xy*Xw, Xw^2, 0, 0]
    v[0, 0] = T{0};
    v[0, 1] = m * Xz * Xw;
    v[0, 2] = -m * Xy * Xw;
    v[0, 3] = m * Xw * Xw;
    v[0, 4] = T{0};
    v[0, 5] = T{0};

    // Row 1: [-Xz*Xw, 0, Xx*Xw, 0, Xw^2, 0]
    v[1, 0] = -m * Xz * Xw;
    v[1, 1] = T{0};
    v[1, 2] = m * Xx * Xw;
    v[1, 3] = T{0};
    v[1, 4] = m * Xw * Xw;
    v[1, 5] = T{0};

    // Row 2: [Xy*Xw, -Xx*Xw, 0, 0, 0, Xw^2]
    v[2, 0] = m * Xy * Xw;
    v[2, 1] = -m * Xx * Xw;
    v[2, 2] = T{0};
    v[2, 3] = T{0};
    v[2, 4] = T{0};
    v[2, 5] = m * Xw * Xw;

    // Row 3: [Xy^2+Xz^2, -Xx*Xy, -Xx*Xz, 0, -Xz*Xw, Xy*Xw]
    v[3, 0] = m * (Xy * Xy + Xz * Xz);
    v[3, 1] = -m * Xx * Xy;
    v[3, 2] = -m * Xx * Xz;
    v[3, 3] = T{0};
    v[3, 4] = -m * Xz * Xw;
    v[3, 5] = m * Xy * Xw;

    // Row 4: [-Xx*Xy, Xx^2+Xz^2, -Xy*Xz, Xz*Xw, 0, -Xx*Xw]
    v[4, 0] = -m * Xx * Xy;
    v[4, 1] = m * (Xx * Xx + Xz * Xz);
    v[4, 2] = -m * Xy * Xz;
    v[4, 3] = m * Xz * Xw;
    v[4, 4] = T{0};
    v[4, 5] = -m * Xx * Xw;

    // Row 5: [-Xx*Xz, -Xy*Xz, Xx^2+Xy^2, -Xy*Xw, Xx*Xw, 0]
    v[5, 0] = -m * Xx * Xz;
    v[5, 1] = -m * Xy * Xz;
    v[5, 2] = m * (Xx * Xx + Xy * Xy);
    v[5, 3] = -m * Xy * Xw;
    v[5, 4] = m * Xx * Xw;
    v[5, 5] = T{0};

    return I;
}


// Create inertia matrix for a uniform rectangular cuboid centered at the origin.
//
// The cuboid has width w along e1, height h along e2, depth d along e3.
// It is assumed to be centered at the origin in the body frame (Xw = 1).
//
// This is the exact continuous limit of accumulating point masses over the volume.
// Derivation: integrate get_point_inertia over volume element dV = dx dy dz,
// using mean(x^2) = w^2/12, mean(y^2) = h^2/12, mean(z^2) = d^2/12,
// and mean(x) = mean(y) = mean(z) = 0, mean(x*y) = mean(x*z) = mean(y*z) = 0
// (centered, independent variables).
//
// Base result about cm / body origin O_b = (0,0,0,1):
//
//   I_cm = m * [  0              0              0             1    0    0  ]
//              [  0              0              0             0    1    0  ]
//              [  0              0              0             0    0    1  ]
//              [ (h^2+d^2)/12    0              0             0    0    0  ]
//              [  0             (w^2+d^2)/12    0             0    0    0  ]
//              [  0              0             (w^2+h^2)/12   0    0    0  ]
//
// BiVec3dp index layout: (vx=e41, vy=e42, vz=e43, mx=e23, my=e31, mz=e12). The weight
// (vx,vy,vz) and bulk (mx,my,mz) play OPPOSITE physical roles in the input twist vs. the
// output momentum:
//
//   input twist Omega:  weight (vx,vy,vz) = ANGULAR velocity omega  (rotation lives in
//   the
//                       weight: rexp() uses weight_nrm_sq over (vx,vy,vz) as the rotation
//                       angle), bulk (mx,my,mz) = LINEAR velocity v (a translation has
//                       zero weight, only bulk).
//   output I(Omega):    (vx,vy,vz) = LINEAR momentum p = m v,
//                       (mx,my,mz) = ANGULAR momentum L = J_rot omega.
//
// Block structure of the base matrix:
//
//   Upper-left  [0:3, 0:3] = 0:          no linear-velocity -> linear-momentum coupling
//   Upper-right [0:3, 3:6] = m*Identity: linear velocity (bulk) -> linear momentum
//                                        (vx,vy,vz), i.e. Newton p = m v
//   Lower-left  [3:6, 0:3] = J_rot:      angular velocity (vx,vy,vz) -> angular momentum
//                                        (mx,my,mz), i.e. L = J_rot omega
//   Lower-right [3:6, 3:6] = 0:          no angular-velocity -> angular-momentum (cm)
//   cross
//
// Where J_rot is diagonal with the classical rectangle-rule moments of inertia (acting on
// the angular velocity (vx,vy,vz)):
//
//   I[3,0] = m*(h^2+d^2)/12  (moment about e1-axis, depends on e2 and e3 extents)
//   I[4,1] = m*(w^2+d^2)/12  (moment about e2-axis, depends on e1 and e3 extents)
//   I[5,2] = m*(w^2+h^2)/12  (moment about e3-axis, depends on e1 and e2 extents)
//
// Why the inertia map is "crossed" (weight-input lands in the bulk output and vice
// versa):
//
//   the energy pairing <Omega, I(Omega)> = 2*KE is the regressive product
//   rwdg(Omega, I(Omega)), which pairs the WEIGHT of one bivector with the BULK of the
//   other (see rwdg(BiVec3dp, BiVec3dp)). So the map necessarily sends the angular
//   velocity (weight, vx,vy,vz) into the angular-momentum (bulk, mx,my,mz) slots and the
//   linear velocity (bulk) into the linear-momentum (weight) slots. This is the exact 3D
//   analogue of the 2D case where mass sits off-diagonal.
//
// Optional L_pivot parameter (default = zero bivector = no correction):
// When L_pivot represents a line offset from the body origin, the scalar
// parallel-axis (Steiner) corrections are applied to the lower-left block only:
//
//   I[3,0] += m*(Py²+Pz²)   (moment about the e1-parallel axis through P_foot)
//   I[4,1] += m*(Px²+Pz²)   (moment about the e2-parallel axis through P_foot)
//   I[5,2] += m*(Px²+Py²)   (moment about the e3-parallel axis through P_foot)
//
// where P_foot is the foot of the perpendicular from the body origin O_b to L_pivot:
//
//   n   = (L_pivot.vx, L_pivot.vy, L_pivot.vz)   (line direction = the weight)
//   mom = (L_pivot.mx, L_pivot.my, L_pivot.mz)   (Plücker moment = p × n = the bulk)
//   P_foot = (n × mom) / |n|²                    (closest point on L_pivot to O_b)
//
// EXACT ONLY FOR A PIVOT LINE PARALLEL TO A BODY AXIS (e1, e2 or e3), as in the tests:
// then the moment about the line is the one diagonal entry updated above. For an
// oblique line the products of inertia of the Steiner term, -m*Pi*Pj, are missing and
// the moment about the line comes out too LOW: for a cuboid 1 x 0.6 x 0.3 of mass 1
// and a line along (1, 1, 0)/sqrt(2) through (0.4, -0.4, 0), the corrected diagonal D
// gives n^T D n / |n|² = 0.224, while the moment about the line is
// n^T J_cm n / |n|² + m |P_foot|² = 0.384. The full parallel-axis tensor is not
// implemented.
//
// Off-diagonal coupling terms (products of inertia, cross-blocks) must NOT be
// added here. Adding them via get_point_inertia(m, P_foot) would cancel the
// Steiner correction in I_inv (same mechanism as in the 2D case), causing
// alpha = τ/J_cm instead of τ/I_pivot (wrong by factor ~4 for a square plate).
//
// The correction is applied only when L_pivot has a non-zero WEIGHT (a direction): the
// default zero bivector, and a line at infinity (weight 0, only bulk), apply none. A
// line through the body origin has zero MOMENT (bulk), so P_foot = 0 and its
// correction vanishes by itself.
template <typename T>
    requires(std::floating_point<T>)
Inertia3dp<T> get_cuboid_inertia(T m, T w, T h, T d,
                                 BiVec3dp<T> const& L_pivot = BiVec3dp<T>{})
{
    Inertia3dp<T> I;
    auto v = I.view();

    // Upper-right block [0:3, 3:6]: linear velocity (bulk) -> linear momentum (mass m)
    v[0, 3] = m; // mx -> vx: linear vel (e23) -> linear momentum e41, Newton p = m v
    v[1, 4] = m; // my -> vy: linear vel (e31) -> linear momentum e42
    v[2, 5] = m; // mz -> vz: linear vel (e12) -> linear momentum e43

    // Lower-left block [3:6, 0:3]: angular velocity (weight) -> angular momentum
    // (moments)
    v[3, 0] = m * (h * h + d * d) / T{12}; // vx -> mx: I_xx = m*(h^2+d^2)/12, L = J omega
    v[4, 1] = m * (w * w + d * d) / T{12}; // vy -> my: I_yy = m*(w^2+d^2)/12
    v[5, 2] = m * (w * w + h * h) / T{12}; // vz -> mz: I_zz = m*(w^2+h^2)/12

    // Apply scalar parallel-axis (Steiner) corrections if the pivot line has a
    // direction (non-zero weight). A line through the origin has zero moment (bulk), so
    // P_foot = 0 below and nothing is added.
    T const v_sq =
        L_pivot.vx * L_pivot.vx + L_pivot.vy * L_pivot.vy + L_pivot.vz * L_pivot.vz;
    if (v_sq != T{0}) {
        // Foot of perpendicular from O_b to L_pivot: P_foot = (n × m_moment) / |n|²
        // where n = (vx,vy,vz) is the line direction
        // and m_moment = (mx,my,mz) is the Plücker moment
        T const inv_v_sq = T{1} / v_sq;
        T const Px = (L_pivot.vy * L_pivot.mz - L_pivot.vz * L_pivot.my) * inv_v_sq;
        T const Py = (L_pivot.vz * L_pivot.mx - L_pivot.vx * L_pivot.mz) * inv_v_sq;
        T const Pz = (L_pivot.vx * L_pivot.my - L_pivot.vy * L_pivot.mx) * inv_v_sq;
        // Update only the diagonal lower-left block (scalar moments of inertia).
        // Do NOT add off-diagonal coupling terms — they would cancel the Steiner
        // correction in I_inv, giving alpha = τ/J_cm instead of τ/I_pivot.
        v[3, 0] += m * (Py * Py + Pz * Pz); // I_xx += m*(Py²+Pz²)
        v[4, 1] += m * (Px * Px + Pz * Pz); // I_yy += m*(Px²+Pz²)
        v[5, 2] += m * (Px * Px + Py * Py); // I_zz += m*(Px²+Py²) = m*r²
    }

    return I;
}


// Inertia map of a uniform solid DISC / CYLINDER of radius r and thickness / height t,
// total mass m, with the SYMMETRY (spin) axis along e3 -- the disc lies in the e1-e2
// plane, thickness t along e3 -- and the body origin at the centre. Principal moments
// about the centroid:
//
//   axial  I_zz = m r^2 / 2           (about e3, the symmetry axis) transverse
//   I_xx = I_yy = m (r^2/4 + t^2/12)  (about e1 and e2)
//
// Same crossed layout (linear mass in the upper-right block, moments in the lower-left)
// and optional parallel-axis (Steiner) convention as get_cuboid_inertia -- only the
// lower-left diagonal block differs. The same limitation, too: the correction is exact
// only for a pivot line parallel to e1, e2 or e3 (see get_cuboid_inertia).
template <typename T>
    requires(std::floating_point<T>)
Inertia3dp<T> get_disc_inertia(T m, T r, T t, BiVec3dp<T> const& L_pivot = BiVec3dp<T>{})
{
    Inertia3dp<T> I;
    auto v = I.view();

    // Upper-right block: linear velocity (bulk) -> linear momentum (mass m)
    v[0, 3] = m;
    v[1, 4] = m;
    v[2, 5] = m;

    // Lower-left block: angular velocity (weight) -> angular momentum (moments). Symmetry
    // axis e3: e1, e2 are transverse, e3 is axial.
    T const I_trans = m * (r * r / T{4} + t * t / T{12});
    v[3, 0] = I_trans;          // I_xx (about e1, transverse)
    v[4, 1] = I_trans;          // I_yy (about e2, transverse)
    v[5, 2] = m * r * r / T{2}; // I_zz (about e3, axial)

    // Scalar parallel-axis (Steiner) corrections on the diagonal moments only (identical
    // to get_cuboid_inertia; off-diagonal coupling terms must NOT be added -- see there).
    T const v_sq =
        L_pivot.vx * L_pivot.vx + L_pivot.vy * L_pivot.vy + L_pivot.vz * L_pivot.vz;
    if (v_sq != T{0}) {
        T const inv_v_sq = T{1} / v_sq;
        T const Px = (L_pivot.vy * L_pivot.mz - L_pivot.vz * L_pivot.my) * inv_v_sq;
        T const Py = (L_pivot.vz * L_pivot.mx - L_pivot.vx * L_pivot.mz) * inv_v_sq;
        T const Pz = (L_pivot.vx * L_pivot.my - L_pivot.vy * L_pivot.mx) * inv_v_sq;
        v[3, 0] += m * (Py * Py + Pz * Pz);
        v[4, 1] += m * (Px * Px + Pz * Pz);
        v[5, 2] += m * (Px * Px + Py * Py);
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
// substitutes a tiny pivot, so a singular map (one point mass) returns ~1e-75, not 0.
template <typename T>
    requires(std::floating_point<T>)
Inertia3dp<T> get_inertia_inverse(Inertia3dp<T> const& I)
{
    auto const v = I.view();
    T const d = hd::ga::det(v);
    T hadamard = T(1);
    for (size_t i = 0; i < 6; ++i) {
        T row_sq = T(0);
        for (size_t j = 0; j < 6; ++j)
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
    std::array<double, 36> A_data;
    for (size_t i = 0; i < 36; ++i) {
        A_data[i] = static_cast<double>(I.data[i]);
    }
    std::array<int, 6> perm;

    auto A = std::mdspan<double, std::dextents<size_t, 2>>{A_data.data(), 6, 6};
    auto perm_view = std::mdspan<int, std::dextents<size_t, 1>>{perm.data(), 6};

    hd::ga::lu_decomp(A, perm_view);

    // Solve for each column of identity matrix to get inverse
    Inertia3dp<T> I_inv;
    auto A_const =
        std::mdspan<double const, std::dextents<size_t, 2>>{A_data.data(), 6, 6};
    auto perm_const = std::mdspan<int const, std::dextents<size_t, 1>>{perm.data(), 6};

    for (size_t col = 0; col < 6; ++col) {
        std::array<double, 6> e = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        e[col] = 1.0;
        auto e_view = std::mdspan<double, std::dextents<size_t, 1>>{e.data(), 6};
        hd::ga::lu_backsubs(A_const, perm_const, e_view);

        // Store column in row-major format
        for (size_t row = 0; row < 6; ++row) {
            I_inv.data[row * 6 + col] = static_cast<T>(e[row]);
        }
    }
    return I_inv;
}

// The inertia map of a body moved by the unit motor M, in the frame the map was given in.
// The map takes a twist to a momentum, and both are lines, which the motion moves by the
// same sandwich: a twist of the moved body is the moved twist of the body as given, and
// so is its momentum,
//
//     I'(Omega) = move3dp( I( move3dp(Omega, rrev(M)) ), M ) ,
//
// i.e. L I L^-1 with L the 6 x 6 line matrix of M. For a point mass it is the point mass
// moved, get_point_inertia(m, move3dp(X, M)); a translation by d is the whole
// parallel-axis shift, the coupling of the linear and the angular block included -- what
// adding get_point_inertia(m, d) and subtracting get_point_inertia(m, O_3dp) does by hand
// for a map about its centre. Maps moved into one frame add (+=).
template <typename T>
    requires(std::floating_point<T>)
Inertia3dp<T> move_inertia(Inertia3dp<T> const& I, MVec3dp_E<T> const& M)
{
    MVec3dp_E<T> const Mr = rrev(M);
    Inertia3dp<T> R;
    auto v = R.view();
    for (size_t k = 0; k < 6; ++k) {
        std::array<T, 6> e{};
        e[k] = T(1);
        BiVec3dp<T> const out =
            move3dp(I(move3dp(BiVec3dp<T>{e[0], e[1], e[2], e[3], e[4], e[5]}, Mr)), M);
        v[0, k] = out.vx;
        v[1, k] = out.vy;
        v[2, k] = out.vz;
        v[3, k] = out.mx;
        v[4, k] = out.my;
        v[5, k] = out.mz;
    }
    return R;
}


////////////////////////////////////////////////////////////////////////////////
// ODE right-hand side helpers for 3D rigid body dynamics
//
//   Omega_dot = I_inv[ F - rcmt(Omega, I[Omega]) ]
////////////////////////////////////////////////////////////////////////////////

// Compute Omega_dot = I_inv[ F - rcmt(Omega, I[Omega]) ]
// where F is the applied force/torque (as BiVec3dp), Omega is the current rate
// of change, I is the inertia matrix, and I_inv is its inverse
template <typename T>
    requires(std::floating_point<T>)
BiVec3dp<T> compute_omega_dot(Inertia3dp<T> const& I_inv, BiVec3dp<T> const& F,
                              BiVec3dp<T> const& Omega, Inertia3dp<T> const& I)
{
    // Omega_dot = I_inv[ F - rcmt(Omega, I[Omega]) ]
    BiVec3dp<T> I_Omega = I(Omega);
    BiVec3dp<T> rhs = F - rcmt(Omega, I_Omega);
    return I_inv(rhs);
}


/////////////////////////////////////////////////////////////////////////////////////////
// pose3dp: a rigid pose RELATIVE to a parent frame, the 3D twin of pose2dp{origin, phi}.
// In 2D the orientation is a scalar angle phi; in 3D it is a rotation VECTOR rot = axis *
// angle (both origin and rot are vec3dp -- origin a finite point with w = 1, rot a
// direction with w = 0). The pose is encoded into / decoded from the body->parent motor
// by the two converters below (the 3D analog of 2D's rexp(vec2dp(0,0,phi)) build + atan2
// decode).
/////////////////////////////////////////////////////////////////////////////////////////

struct pose3dp {
    vec3dp origin{0.0, 0.0, 0.0, 1.0}; // origin of frame in parent coordinates (w = 1)
    vec3dp rot{};                      // orientation vs. parent: axis * angle (w = 0)
};

////////////////////////////////////////////////////////////////////////////////
// The screw axis of a motion (Chasles): every rigid displacement is a rotation by
// `angle` about a line `axis` combined with a translation `dist` along it (Lynch & Park
// ch. 3, ScrewToAxis / AxisAng; Lengyel, PGA Illuminated 3.93). The generator of a motor
// is that screw scaled by its parameters,
//
//     B = angle * l - dist * r_weight_dual(l)         M = rexp(1/2 B)
//
// with l the unit axis line (weight = direction, bulk = moment) and r_weight_dual(l)
// the line at infinity of its direction (a translation generator: -dist *
// r_weight_dual(l) moves a point by +dist along l; att(l) would be a VECTOR, not a
// generator), and rexp/rlog work on the HALF generator (the sandwich is quadratic in M).
// screw_axis() undoes both: from a motor it returns the full angle and distance of the
// shortest representative (angle
// <= pi) -- what get_motor(l, angle, dist) takes, so the MOTION round-trips (an angle
// past pi comes back as its complement about the reversed axis); from a twist (a
// generator, e.g. a joint screw or a velocity) it returns the axis, the angular rate as
// `angle` and the linear rate along the axis as `dist`. pitch() = dist / angle is the
// screw pitch (a pure rotation has 0, a pure translation has no finite pitch: angle == 0,
// axis = the direction at infinity).
////////////////////////////////////////////////////////////////////////////////

struct screw_axis3dp {
    bivec3dp axis;      // unit line (weight normalised); for a translation the ideal
                        // line carrying the direction (weight zero)
    value_t angle{0.0}; // rotation angle (motor) or angular rate (twist), rad
    value_t dist{0.0};  // translation along the axis (motor) or linear rate (twist)

    value_t pitch() const { return dist / angle; } // inf / nan for a pure translation
};

// screw axis of a generator B (a twist): B = angle * l - dist * r_weight_dual(l)
//
// A rotation (rate) below eps, 1.1e-15 in double and 6e-7 in float, is read as none and B
// as a translation, and a bulk below it too as rest. A motor needs this: one whose
// rotations cancel carries their rounding, and an axis read from it would point anywhere
// (in float a pure translation of 1 m came out up to 1 m wrong without it). A slower
// twist is read by scaling it first: k B has the axis of B and k times its rates.
inline screw_axis3dp screw_axis(bivec3dp const& B)
{
    value_t const w = std::sqrt(B.vx * B.vx + B.vy * B.vy + B.vz * B.vz);
    if (w < eps) {
        // pure translation: no finite axis; carry the direction (bulk) as an ideal line
        value_t const d = std::sqrt(B.mx * B.mx + B.my * B.my + B.mz * B.mz);
        if (d < eps) return screw_axis3dp{bivec3dp{}, 0.0, 0.0};
        return screw_axis3dp{bivec3dp{0.0, 0.0, 0.0, B.mx / d, B.my / d, B.mz / d}, 0.0,
                             d};
    }
    // unit direction l = weight / w; dist is the bulk's component along l; the axis
    // moment is the remaining bulk, per unit angle
    value_t const lx = B.vx / w, ly = B.vy / w, lz = B.vz / w;
    value_t const dist = B.mx * lx + B.my * ly + B.mz * lz;
    return screw_axis3dp{bivec3dp{lx, ly, lz, (B.mx - dist * lx) / w,
                                  (B.my - dist * ly) / w, (B.mz - dist * lz) / w},
                         w, dist};
}

// screw axis of a motor: the full angle and distance of the motion's SHORTEST
// representative, 2 * rlog_shortest(M) -- an angle in [0, pi] about an axis whose
// direction carries the sense. M and -M are one motion and give the same answer; rlog()
// would read them a full turn apart, 90 and 270 degrees about opposite axes (until
// 2026-10-28). get_motor(axis, angle, dist) reproduces the motion either way.
inline screw_axis3dp screw_axis(mvec3dp_e const& M)
{
    return screw_axis(2.0 * rlog_shortest(M));
}

////////////////////////////////////////////////////////////////////////////////
// Screw systems and mobility (Selig ch. 8, Featherstone 8.10). A set of joint screws
// spans a subspace of the bivectors, the screw system Delta_1; its dimension is the
// instantaneous mobility the joints provide. Closing it under the Lie bracket -- here
// rcmt, the regressive commutator that IS the se(3) bracket -- gives Delta_2 = Delta_1
// + [Delta_1, Delta_1] and so on to Delta_inf. Where the system is a subalgebra
// (Delta_inf = Delta_1) the motions it generates form a subgroup of that dimension,
// which compositions never leave; for ONE closed loop that is SUFFICIENT for the loop
// to keep its instantaneous mobility through finite motion, but not necessary. A closed
// loop in space must satisfy six constraint equations, so a loop of four revolute joints
// is rigid by counting (4 - 6 = -2); Bennett's linkage (G. T. Bennett, "The skew isogram
// mechanism", Proc. London Math. Soc. (2) 13, 1914) -- opposite links equal, link
// lengths and twist angles with a / sin(alpha) = b / sin(beta) -- is the exception: it
// moves with one degree of freedom while its screws span 3 and close to 6. And for a
// serial chain the closure says nothing about the mobility (a planar
// two-link arm spans 2, closes to 3 and moves with two degrees of freedom, the rank of
// its Jacobian). For a closed chain the mobility at a configuration is n - rank G
// (closed_loop_system3dp::constraint_rank()). Two parallel revolute axes span 2 and
// close to the 3-dimensional planar subalgebra; two generic screws close to all of
// se(3) (6); a single screw is its own subalgebra. Rank by the pivoted QR on the 6 x k
// matrix of bivector components.
////////////////////////////////////////////////////////////////////////////////

struct screw_system3dp {
    size_t span;    // dim Delta_1
    size_t closure; // dim Delta_inf
};

inline screw_system3dp screw_system(std::vector<bivec3dp> const& screws,
                                    double rtol = 1.0e-10)
{
    auto rank_of = [&](std::vector<bivec3dp> const& S) {
        std::vector<value_t> A(6 * S.size());
        for (size_t k = 0; k < S.size(); ++k) {
            A[0 * S.size() + k] = S[k].vx;
            A[1 * S.size() + k] = S[k].vy;
            A[2 * S.size() + k] = S[k].vz;
            A[3 * S.size() + k] = S[k].mx;
            A[4 * S.size() + k] = S[k].my;
            A[5 * S.size() + k] = S[k].mz;
        }
        return S.empty() ? size_t(0) : hd::ga::matrix_rank(A, 6, S.size(), rtol);
    };
    std::vector<bivec3dp> S = screws;
    size_t const span = rank_of(S);
    size_t dim = span;
    for (;;) {
        std::vector<bivec3dp> next = S;
        for (size_t i = 0; i < S.size(); ++i)
            for (size_t j = i + 1; j < S.size(); ++j)
                next.push_back(rcmt(S[i], S[j]));
        size_t const d = rank_of(next);
        if (d == dim || d >= 6) {
            dim = d;
            break;
        }
        dim = d;
        S = next;
    }
    return screw_system3dp{span, dim};
}


// Build the body->parent motor M = translate(origin) (x) rotate(rot) from a pose. The
// rotation about the parent origin is rexp(0.5 * {rot.x,rot.y,rot.z, 0,0,0}) (the weight
// / (vx,vy,vz) slots carry the rotation axis*angle); the translation is get_motor(origin
// as a direction). Inverse of pose3dp_from_motor (below).
inline mvec3dp_e motor_from_pose3dp(pose3dp const& p)
{
    auto const M_rot = rexp(0.5 * bivec3dp{p.rot.x, p.rot.y, p.rot.z, 0.0, 0.0, 0.0});
    auto const M_tra = get_motor(vec3dp{p.origin.x, p.origin.y, p.origin.z, 0.0});
    return rgpr(M_tra,
                M_rot); // rotate about origin first, then translate -> body->parent
}

// Decode a body->parent motor M into a pose (origin, rot). The origin is where the body
// origin lands: unitize(move3dp(O, M)). The orientation is recovered by stripping the
// translation (M_rot = T(-origin) (x) M, a pure rotation about the origin) and reading
// the axis*angle off the rotor: the bivector weight (vx,vy,vz) is sin(angle/2)*axis and
// the pseudoscalar is cos(angle/2). A constrained motor log (no general screw log needed
// since the translation is split off via the origin). Inverse of motor_from_pose3dp.
inline pose3dp pose3dp_from_motor(mvec3dp_e const& M)
{
    auto const o = unitize(move3dp(O_3dp, M)); // body origin in parent (w = 1)

    // strip the translation: M_rot = T(-origin) (x) M is a pure rotation about the origin
    auto const T_inv = get_motor(vec3dp{-o.x, -o.y, -o.z, 0.0});
    auto const M_rot = rgpr(T_inv, M);

    auto const w = gr2(M_rot); // rotor bivector part
    value_t const wn = std::sqrt(w.vx * w.vx + w.vy * w.vy + w.vz * w.vz); // sin(angle/2)
    value_t const c = value_t(gr4(M_rot)); // cos(angle/2) (pseudoscalar)

    vec3dp rot{};
    if (wn > eps) {
        value_t const angle = 2.0 * std::atan2(wn, c);
        value_t const s = angle / wn; // angle / sin(angle/2): scales weight -> axis*angle
        rot = vec3dp{s * w.vx, s * w.vy, s * w.vz, 0.0};
    }
    else if (wn > value_t(hd::ga::detail::rotation_floor)) {
        // Only in float, where eps is 6.0e-7; in double the two coincide. A small
        // rotation: angle / wn = 2 atan(x) / (x c) with x = wn / c, and the series
        // atan(x) / x = 1 - x^2/3 + ... cut after its constant gives 2 / c; the first
        // omitted term, x^2/3, stays below a quarter unit of the last place while
        // x^2 < 3 eps_m / 4 (eps_m the machine epsilon) -- for a unit motor, where c ~ 1,
        // everywhere below eps. Elsewhere -- the far sheet, c < 0, or a motor of tiny
        // norm whose angle is not small -- the closed form above serves, as it does in
        // double for the same wn. At or below detail::rotation_floor (1.1e-15 rad in
        // every precision) a rotation reads as none; until 2026-12-23 every one up to eps
        // did, which lost a rotation below 6.0e-7 rad in float.
        value_t const s =
            (c > 0.0 && wn * wn <= 0.75 * std::numeric_limits<value_t>::epsilon() * c * c)
                ? 2.0 / c
                : 2.0 * std::atan2(wn, c) / wn;
        rot = vec3dp{s * w.vx, s * w.vy, s * w.vz, 0.0};
    }
    return pose3dp{vec3dp{o.x, o.y, o.z, 1.0}, rot};
}


/////////////////////////////////////////////////////////////////////////////////////////
// static_frame3dp / static_system3dp: a tree of right-handed coordinate frames, each
// posed RELATIVE to its parent. The 3D twin of static_frame2dp/static_system2dp --
// algorithm identical (motor composition + LCA tree walk). The per-frame pose is a
// pose3dp{origin, rot} (the full 2D mirror of pose2dp{origin, phi}); step_pos_trafo
// BUILDS the relative motor from it (just like 2D builds it from origin + phi), and the
// dynamics round-trips through pose3dp via the constrained motor log above.
/////////////////////////////////////////////////////////////////////////////////////////

class static_frame3dp {

    // Static basis frame (a coordinate system without change over time). The parent frame
    // is assumed right-handed (e1,e2,e3) with e4 the homogeneous/origin direction.

    std::string name; // display name (default: 'I' = inertial frame)
    pose3dp pose;     // pose vs. parent coordinate system (ALWAYS relative to parent!)

  public:

    static_frame3dp(std::string frame_name = "I", vec3dp const& origin_in_parent = O_3dp,
                    vec3dp const& rot_vs_parent = vec3dp{}) :
        name(frame_name), pose(origin_in_parent, rot_vs_parent)
    {
        if (pose.origin.w != 1.0) {
            throw std::runtime_error(
                std::string("static_frame3dp: Unitized projective point expected. "
                            "Provided origin.w == ") +
                std::to_string(pose.origin.w));
        }
    }

    std::string const& get_name() const { return name; }
    pose3dp get_pose() const { return pose; }

    // reposition the frame relative to its parent (origin expected unitized, w = 1)
    void set_pose(pose3dp const& new_pose) { pose = new_pose; }
};


class static_system3dp {

    std::vector<static_frame3dp> vfr; // reference frames (index 0 == root)
    std::vector<size_t> parent_of;    // parent frame index per frame (root: itself)
    std::unordered_map<std::string, size_t> name_to_idx; // frame name -> index

  public:

    static_system3dp() = default; // create an empty system

    // sentinel for add_frame: select the default parent (the previously added frame)
    static size_t constexpr prev_frame = std::numeric_limits<size_t>::max();

    // Add a frame to the system. By default its parent is the previously added frame, so
    // a plain sequence of add_frame() calls builds a linear chain rf[0] -> rf[1] -> ...;
    // pass an explicit parent_idx to branch the tree off an earlier frame. A frame's pose
    // is always interpreted RELATIVE to its parent. The first frame added is the root;
    // its parent is itself (a self-loop terminating the upward walk in get_pos_trafo).
    void add_frame(static_frame3dp const& rf, size_t parent_idx = prev_frame)
    {
        size_t const new_idx = vfr.size();
        if (parent_idx == prev_frame) {
            parent_idx =
                (new_idx == 0) ? 0 : new_idx - 1; // default: previous (root: self)
        }
        else if (parent_idx >= new_idx) {
            throw std::runtime_error(
                std::string("static_system3dp: parent_idx must refer to an already added "
                            "frame in [0,") +
                std::to_string(new_idx) + std::string("), but provided parent_idx == ") +
                std::to_string(parent_idx));
        }
        if (name_to_idx.contains(rf.get_name())) {
            throw std::runtime_error(
                std::string("static_system3dp: frame name must be unique, but '") +
                rf.get_name() + std::string("' was already added"));
        }
        name_to_idx.emplace(rf.get_name(), new_idx);
        vfr.push_back(rf);
        parent_of.push_back(parent_idx);
    }

    // Look up a frame index by its name (throws if no such frame exists).
    size_t index_of(std::string const& frame_name) const
    {
        auto const it = name_to_idx.find(frame_name);
        if (it == name_to_idx.end()) {
            throw std::runtime_error(std::string("static_system3dp: no frame named '") +
                                     frame_name + std::string("'"));
        }
        return it->second;
    }

    // Point transformation M for a point p_from (or vector/bivector) in system from_idx
    // to system to_idx, by walking the frame tree: up from `from` to the lowest common
    // ancestor (LCA), then down to `to`. Identical algorithm to static_system2dp (motor
    // composition via rgpr; child->parent step is rrev(step_pos_trafo(child))).
    //
    //   To be used as "p_to = move3dp(p_from, M);".
    mvec3dp_e get_pos_trafo(size_t from_idx, size_t to_idx) const
    {
        if (vfr.empty() || from_idx >= vfr.size() || to_idx >= vfr.size()) {
            throw std::runtime_error(
                std::string("static_system3dp: Index range of static_frame3dp must be "
                            "within permissible limits [0,") +
                std::to_string(vfr.size()) + std::string("), but provided from_idx == ") +
                std::to_string(from_idx) + std::string(", to_idx == ") +
                std::to_string(to_idx));
        }

        // identity transformation (M is the pseudoscalar, the neutral element of rgpr())
        if (from_idx == to_idx) return I_3dp_mv_e;

        // `to` a ROOT -- the commonest call, a frame's pose in the world: from's chain
        // reaches it, so walk straight up; the same steps in the same order as below,
        // without building the ancestor chain (an allocation on every call)
        if (parent_of[to_idx] == to_idx) {
            mvec3dp_e M_up = I_3dp_mv_e;
            size_t node = from_idx;
            while (node != to_idx && parent_of[node] != node) {
                M_up = rgpr(rrev(step_pos_trafo(node)), M_up);
                node = parent_of[node];
            }
            if (node == to_idx) return rgpr(mvec3dp_e(I_3dp_mv_e), M_up);
        }

        auto const to_chain = ancestor_chain(to_idx); // [to, parent(to), ..., root]

        // M_up: from -> LCA. Each child -> parent step is rrev(step_pos_trafo(child)); a
        // further-up step is multiplied on the LEFT.
        mvec3dp_e M_up = I_3dp_mv_e;
        size_t node = from_idx;
        while (std::find(to_chain.begin(), to_chain.end(), node) == to_chain.end()) {
            M_up = rgpr(rrev(step_pos_trafo(node)), M_up);
            node = parent_of[node];
        }
        size_t const lca = node;

        // M_down: LCA -> to. Each parent -> child step is step_pos_trafo(child); the
        // deepest child (to) ends up on the far LEFT.
        mvec3dp_e M_down = I_3dp_mv_e;
        for (size_t j = 0; to_chain[j] != lca; ++j) {
            M_down = rgpr(M_down, step_pos_trafo(to_chain[j]));
        }

        return rgpr(M_down, M_up); // apply the up-segment first, then the down-segment
    }

    mvec3dp_e get_pos_trafo(std::string const& from_name,
                            std::string const& to_name) const
    {
        return get_pos_trafo(index_of(from_name), index_of(to_name));
    }

    // Single-step parent(child_idx) -> child_idx point transform, BUILT from child_idx's
    // pose3dp (stored relative to its parent). motor_from_pose3dp gives the body->parent
    // motor; its regressive reverse is the parent->child transform. Mirrors 2D's
    // step_pos_trafo (which builds rgpr(M_rot, M_tra) from origin + phi).
    mvec3dp_e step_pos_trafo(size_t child_idx) const
    {
        return rrev(motor_from_pose3dp(vfr[child_idx].get_pose())); // parent -> child
    }

    bool is_linear_chain() const
    {
        for (size_t i = 1; i < parent_of.size(); ++i) {
            if (parent_of[i] != i - 1) return false;
        }
        return true;
    }

    bool is_valid_for_transformations() const { return vfr.size() >= 2; }

    size_t size() const { return vfr.size(); }
    bool empty() const { return vfr.empty(); }
    static_frame3dp const& frame(size_t idx) const { return vfr[idx]; }
    size_t parent(size_t idx) const { return parent_of[idx]; }

    // reposition frame idx relative to its parent (origin expected unitized, w = 1)
    void set_pose(size_t idx, pose3dp const& p) { vfr[idx].set_pose(p); }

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
// kinematic_system3dp: a static_system3dp augmented with momentary RELATIVE velocity and
// acceleration twists per frame. The 3D twin of kinematic_system2dp. The physical input
// is a (linear velocity, angular velocity) pair (kin_state3dp); the dimension-specific
// to_twist() packs it into the abstract se(3) motor generator (a genuine BiVec3dp, grade
// 2
// -- where 2D used a grade-1 vec2dp with a scalar omega). world_VA propagates the twists
// root -> frame by the Newton-Euler adjoint + commutator (bracket) relations.
/////////////////////////////////////////////////////////////////////////////////////////

// A 3dp twist (instantaneous screw), the se(3) motor generator. rexp(0.5 * twist) is the
// motor and move3dp(twist, M) is its adjoint. In the BiVec3dp{vx,vy,vz,mx,my,mz} encoding
// the (vx,vy,vz)=e41,e42,e43 (weight) slots carry the ANGULAR velocity (the rotation
// axis*rate, as in rexp()'s weight_nrm_sq angle) and (mx,my,mz)=e23,e31,e12 (bulk) slots
// the LINEAR velocity -- decode as omega = (vx,vy,vz), v = (mx,my,mz). The alias
// documents intent at every signature and adds no overloads (it IS bivec3dp); 2D's
// twist2dp was a vec2dp -- see the 2D->3D notes.
using twist3dp = bivec3dp;


// Momentary kinematic state of a frame RELATIVE to its parent (physical inputs): the
// components of its BODY twist, packed by to_twist(). All four are directions (w = 0)
// in the frame's OWN axes, not the parent's, and acc / alpha are the rates of change
// of those body components, not the acceleration of the origin (see kin_state2dp: a
// frame turning with constant vel and omega has acc = 0 while its origin accelerates).
// Carries NO pose -- the pose is held by the frame's static_frame3dp. (2D used a scalar
// omega; in 3D the angular velocity is a vector -- the natural lift.)
struct kin_state3dp {
    vec3dp vel{};   // velocity of the frame origin vs. parent, own axes
    vec3dp acc{};   // d/dt of vel's components (the body twist's rate)
    vec3dp omega{}; // angular velocity vs. parent (axis * rate), own axes
    vec3dp alpha{}; // d/dt of omega's components
};


class kinematic_system3dp : public static_system3dp {

    // Relative velocity / acceleration twists per frame (the body-frame twists), kept in
    // sync with the base frame list via the add_frame overrides below.
    std::vector<twist3dp> rel_vtwist;
    std::vector<twist3dp> rel_atwist;

  public:

    // pack a (linear velocity, angular velocity) pair into a relative twist -- the only
    // dimension-specific builder (readiness rule #3). Angular velocity -> weight slots
    // (e41,e42,e43); linear velocity -> bulk slots (e23,e31,e12).
    static twist3dp to_twist(vec3dp const& v, vec3dp const& omega)
    {
        return twist3dp{omega.x, omega.y, omega.z, v.x, v.y, v.z};
    }

    // add a frame together with its momentary kinematic state (relative to the parent);
    // the frame's static_frame3dp still provides the initial pose
    void add_frame(static_frame3dp const& f, kin_state3dp const& k,
                   size_t parent_idx = prev_frame)
    {
        static_system3dp::add_frame(f, parent_idx);
        rel_vtwist.push_back(to_twist(k.vel, k.omega));
        rel_atwist.push_back(to_twist(k.acc, k.alpha));
    }

    // add a frame at rest (zero kinematic state) -- hides the base add_frame so
    // rel_vtwist/rel_atwist always stay in sync
    void add_frame(static_frame3dp const& f, size_t parent_idx = prev_frame)
    {
        add_frame(f, kin_state3dp{}, parent_idx);
    }

    // set / replace the momentary kinematic state (relative to the parent) of an
    // already-added frame -- e.g. build a static tree first, then drive a frame
    void set_state(size_t idx, kin_state3dp const& k)
    {
        rel_vtwist[idx] = to_twist(k.vel, k.omega);
        rel_atwist[idx] = to_twist(k.acc, k.alpha);
    }

    void set_state(std::string const& frame_name, kin_state3dp const& k)
    {
        set_state(index_of(frame_name), k);
    }

    // set the relative velocity twist directly (the Lie-algebra-native setter; the
    // physical alternative is set_state(...))
    void set_twist(size_t idx, twist3dp const& B) { rel_vtwist[idx] = B; }

    void set_twist(std::string const& frame_name, twist3dp const& B)
    {
        rel_vtwist[index_of(frame_name)] = B;
    }

    // read-only access to the stored relative twist of a frame (the body-frame twist;
    // decode as omega = (vx,vy,vz), v = (mx,my,mz))
    twist3dp relative_twist(size_t idx) const { return rel_vtwist[idx]; }

    twist3dp relative_twist(std::string const& frame_name) const
    {
        return relative_twist(index_of(frame_name));
    }

    // World-frame velocity twist of frame idx: the sum along the root -> idx path of each
    // relative twist transported into the world frame by that frame's world motor (the
    // adjoint move3dp). Spatial twists add (Lie algebra): V_i = V_parent + Ad(xi_i).
    twist3dp twist_world(size_t idx) const
    {
        twist3dp V{};
        for (size_t n = idx; parent(n) != n; n = parent(n)) {
            V = V + move3dp(rel_vtwist[n], get_pos_trafo(n, 0)); // Ad_{M_n}(xi_n)
        }
        return V;
    }

    twist3dp twist_world(std::string const& frame_name) const
    {
        return twist_world(index_of(frame_name));
    }

    // set the relative ACCELERATION twist directly (Lie-algebra-native; parallel to
    // set_twist). Used by the dynamics tier to set q-ddot per frame and to zero it for
    // the velocity-product (bias) pass of forward_dynamics.
    void set_accel_twist(size_t idx, twist3dp const& B) { rel_atwist[idx] = B; }

    twist3dp relative_accel_twist(size_t idx) const { return rel_atwist[idx]; }

    twist3dp relative_accel_twist(std::string const& frame_name) const
    {
        return relative_accel_twist(index_of(frame_name));
    }

    // Velocity field of a twist V at point X -- the PGA rate of change of a point
    // (ga_docu.pdf, "Motion in PGA"):
    //
    //   Xdot = rcmt(V, X)
    //
    // In 3D the twist is a bivector (twist3dp) and rcmt(bivec, vec) -> vec; argument
    // ORDER matters: rcmt(V, X) == -rcmt(X, V).
    static vec3dp velocity_field(twist3dp const& V, vec3dp const& X)
    {
        return rcmt(V, X);
    }

    // Acceleration field at point X of a rigid body with velocity twist V and
    // acceleration twist A (ga_docu.pdf, "Moving coordinate systems"):
    //
    //   a(X) = rcmt(A, X)            [frame/Euler (alpha x r) + origin acceleration]
    //        + rcmt(V, rcmt(V, X))   [centripetal]
    static vec3dp accel_field(twist3dp const& V, twist3dp const& A, vec3dp const& X)
    {
        return rcmt(A, X) + rcmt(V, rcmt(V, X));
    }

    // Velocity of a world-space point X rigidly attached to frame idx.
    vec3dp point_velocity(vec3dp const& X_world, size_t idx) const
    {
        return velocity_field(twist_world(idx), X_world);
    }

    vec3dp point_velocity(vec3dp const& X_world, std::string const& frame_name) const
    {
        return point_velocity(X_world, index_of(frame_name));
    }

    // World-frame acceleration twist A = dV/dt of frame idx.
    twist3dp accel_twist_world(size_t idx) const { return world_VA(idx).A; }

    twist3dp accel_twist_world(std::string const& frame_name) const
    {
        return accel_twist_world(index_of(frame_name));
    }

    // Acceleration of a world-space point X rigidly attached to frame idx (the rigid-body
    // acceleration field of its world velocity + acceleration twists).
    vec3dp point_acceleration(vec3dp const& X_world, size_t idx) const
    {
        auto const va = world_VA(idx);
        return accel_field(va.V, va.A, X_world);
    }

    vec3dp point_acceleration(vec3dp const& X_world, std::string const& frame_name) const
    {
        return point_acceleration(X_world, index_of(frame_name));
    }

  private:

    // World velocity & acceleration twists of frame idx, propagated root -> idx by the
    // recursive Newton-Euler relations (twists transported to world by the adjoint
    // move3dp):
    //
    //   V_i = V_parent + Ad(xi_i)
    //   A_i = A_parent + Ad(xidot_i) + [V_i, Ad(xi_i)]   (Coriolis / centrifugal
    //   coupling)
    // The se(3) twist Lie bracket [.,.] is the regressive commutator
    // rcmt(BiVec3dp,BiVec3dp) (the 3D twin of the se(2) bracket, which is exactly rcmt of
    // the vec2dp twists).
    struct world_va3dp {
        twist3dp V; // velocity twist
        twist3dp A; // acceleration twist
    };

    world_va3dp world_VA(size_t idx) const
    {
        // root -> idx by recursion on the parent: the operations of a walk along the
        // path in the same order, without building the path (an allocation per call)
        if (parent(idx) == idx)
            return {twist3dp{}, twist3dp{}}; // the root contributes nothing
        world_va3dp va = world_VA(parent(idx));
        auto const M = get_pos_trafo(idx, 0);
        auto const zeta = move3dp(rel_vtwist[idx], M);    // Ad(xi_n)     world rel. vel
        auto const zetadot = move3dp(rel_atwist[idx], M); // Ad(xidot_n)  world rel. acc
        va.V = va.V + zeta;
        va.A = va.A + zetadot + rcmt(va.V, zeta); // rcmt: the twist Lie bracket [V, zeta]
        return va;
    }
};


/////////////////////////////////////////////////////////////////////////////////////////
// dynamic_system3dp: the forces/inertia tier on top of kinematic_system3dp. The 3D twin
// of dynamic_system2dp. A free body's relative acceleration twist is COMPUTED from the
// applied wrench via the se(3) Euler equation
//
//   Omega_dot = I^-1[ W - rcmt(Omega, I(Omega)) ]            (= compute_omega_dot)
//
// -- LITERALLY the same line as 2D (vec) with BiVec3dp instead. The pose is evolved on
// the motor manifold M(t) = M0 (x) rexp(1/2 B) with RK4 on the Lie-algebra pair (B,
// Omega). Bodies may also be connected by 1-DOF JOINTS into articulated chains (coupled
// forward dynamics) with force elements (spring/damper, applied wrench, grounded spring,
// and subclass-provided elements via extra_wrenches()) feeding the generalised force.
/////////////////////////////////////////////////////////////////////////////////////////

// Rigid-body inertial properties of a frame (body frame, about the body origin = cm).
struct body3dp {
    Inertia3dp<value_t> I;     // inertia map: body twist -> body momentum
    Inertia3dp<value_t> I_inv; // its inverse (cached)
    value_t mass{0.0};         // total mass (gravity + energy)
};

// Build a body3dp for a uniform cuboid (extents w,h,d along e1,e2,e3) of total mass m,
// with the body origin at the centre of mass.
//
// m = 0 builds a MASSLESS body: a carrier link that can hold a joint (a fictitious link
// composing multi-dof joints, a massless coupler) without contributing inertia. Its
// inverse inertia is left zero -- the inverse serves only the free-body integrator,
// which never runs for a massless body -- rather than refused. A dof joint that moves
// no inertia at all is still refused, at forward_dynamics, since its mass-matrix row is
// zero.
inline body3dp make_cuboid_body(value_t m, value_t w, value_t h, value_t d)
{
    auto const I =
        get_cuboid_inertia(m, w, h, d); // about cm (default pivot = body origin)
    return body3dp{I, (m > 0.0) ? get_inertia_inverse(I) : Inertia3dp<value_t>{}, m};
}

// Build a body3dp for a uniform disc/cylinder of radius r and thickness/height t
// (symmetry/spin axis along e3) of total mass m, body origin at the centre. m = 0
// builds a massless carrier, as for make_cuboid_body.
inline body3dp make_disc_body(value_t m, value_t r, value_t t)
{
    auto const I = get_disc_inertia(m, r, t); // about cm (default pivot = body origin)
    return body3dp{I, (m > 0.0) ? get_inertia_inverse(I) : Inertia3dp<value_t>{}, m};
}

// Build a body3dp from its mass and inertia TENSOR about the centre of mass, in the
// body axes: the moments I_xx, I_yy, I_zz and the PRODUCTS of inertia I_xy = int x y dm,
// I_xz, I_yz (positive integrals), in that order, with the tensor
//
//     J = [  I_xx  -I_xy  -I_xz ]
//         [ -I_xy   I_yy  -I_yz ]        L = J omega
//         [ -I_xz  -I_yz   I_zz ]
//
// filling the angular block of the inertia map (the shape builders above are special
// cases with a diagonal J). Body origin at the cm. Non-diagonal products are allowed
// and mean the body axes are not principal. A robot description such as URDF lists the
// tensor's ENTRIES instead (ixx, ixy, ixz, iyy, iyz, izz), whose off-diagonal ones are
// the NEGATED products, in another order: pass (ixx, iyy, izz, -ixy, -ixz, -iyz).
inline body3dp make_body_from_inertia(value_t m, value_t Ixx, value_t Iyy, value_t Izz,
                                      value_t Ixy = 0.0, value_t Ixz = 0.0,
                                      value_t Iyz = 0.0)
{
    Inertia3dp<value_t> I;
    auto v = I.view();
    v[0, 3] = m; // linear velocity -> linear momentum
    v[1, 4] = m;
    v[2, 5] = m;
    v[3, 0] = Ixx; // angular velocity -> angular momentum, L = J omega
    v[3, 1] = -Ixy;
    v[3, 2] = -Ixz;
    v[4, 0] = -Ixy;
    v[4, 1] = Iyy;
    v[4, 2] = -Iyz;
    v[5, 0] = -Ixz;
    v[5, 1] = -Iyz;
    v[5, 2] = Izz;
    return body3dp{I, (m > 0.0) ? get_inertia_inverse(I) : Inertia3dp<value_t>{}, m};
}

// Build a body3dp for a POINT mass m at the body origin. The point mass itself was
// always available -- get_point_inertia(m, X) is the inertia MAP of a point mass at X,
// and the shape builders' tests sum it over a grid -- what was missing is the BODY: a
// point at its own frame origin has linear inertia only, no rotational inertia (a
// rotation about its own centre carries no energy), so its inertia map is singular and
// the eager inverse the builders used to take threw. The inverse serves only the
// free-body integrator, which a point body never enters: it has no orientation to
// integrate, so it cannot be a free body. It may sit in a chain -- a hip mass, a foot
// mass, a payload, the three masses of a compass-gait walker -- where the joint moving
// it supplies the lever arm and the mass matrix stays regular. Its inverse inertia is
// left zero. Named by dimension because the 2D and 3D builders would otherwise share
// one signature (the shape builders differ by arity). Compose extended bodies from
// several point masses through the frame tree, or use make_body_from_inertia for a
// measured tensor.
inline body3dp make_point_body3dp(value_t m)
{
    return body3dp{get_point_inertia(m, O_3dp), Inertia3dp<value_t>{}, m};
}

// The mass properties of a solid given by its surface, a closed triangle mesh: the
// volume, the mass, the centre of mass as a point, and the inertia map ABOUT THAT CENTRE,
// in the mesh's axes -- the map make_body_from_inertia builds from a tensor, so a body3dp
// takes it as it is. The mesh's axes are in general not the body's principal ones: the
// products of inertia are part of the map.
struct mesh_mass_properties3dp {
    value_t volume{0.0};
    value_t mass{0.0};
    vec3dp center{O_3dp};          // the centre of mass, a point (w = 1)
    Inertia3dp<value_t> inertia{}; // about the centre, in the mesh's axes
};

} // namespace hd::ga::pga

// in hd::ga::detail, not in a nested pga::detail: that would hide hd::ga::detail from the
// unqualified detail:: calls of the pga code that follows
namespace hd::ga::detail {

// is every directed edge (i, j) of a triangle matched by exactly one (j, i) in another?
// The edges are bucketed by their lower vertex (a counting pass, linear), those running
// from the lower to the higher index at the bucket's front, the others at its back. In a
// closed mesh the two halves are the same set of higher vertices, none of them repeated,
// and a vertex has only a few. It decides, it does not say which edge is at fault.
inline bool is_closed_mesh(std::span<std::array<uint32_t, 3> const> triangles,
                           size_t n_vertices)
{
    size_t const n_edges = 3 * triangles.size();
    if (n_edges % 2 != 0 || n_edges > std::numeric_limits<uint32_t>::max()) return false;
    std::vector<uint32_t> start(n_vertices + 1, 0);
    for (auto const& [a, b, c] : triangles) {
        if (a >= n_vertices || b >= n_vertices || c >= n_vertices) return false;
        if (a == b || b == c || c == a) return false;
        ++start[std::min(a, b) + 1];
        ++start[std::min(b, c) + 1];
        ++start[std::min(c, a) + 1];
    }
    for (size_t v = 0; v < n_vertices; ++v)
        start[v + 1] += start[v];
    std::vector<uint32_t> front(start.begin(), start.end() - 1);
    std::vector<uint32_t> back(start.begin() + 1, start.end());
    std::vector<uint32_t> higher(n_edges);
    auto const put = [&](uint32_t i, uint32_t j) {
        if (i < j) higher[front[i]++] = j;
        else higher[--back[j]] = i;
    };
    for (auto const& [a, b, c] : triangles) {
        put(a, b);
        put(b, c);
        put(c, a);
    }
    for (size_t v = 0; v < n_vertices; ++v) {
        size_t const n = front[v] - start[v];
        if (start[v + 1] - front[v] != n) return false; // not as many each way
        uint32_t* const up = higher.data() + start[v];
        uint32_t* const down = up + n;
        if (n > 16) { // a fan about one vertex
            std::sort(up, down);
            std::sort(down, down + n);
            if (!std::equal(up, down, down) || std::adjacent_find(up, down) != down)
                return false;
            continue;
        }
        bool matched = true;
        for (size_t k = 0; k < n; ++k) {
            int partners = 0, repeats = 0;
            for (size_t m = 0; m < n; ++m) {
                partners += int(down[m] == up[k]);
                repeats += int(up[m] == up[k]);
            }
            matched = matched && partners == 1 && repeats == 1;
        }
        if (!matched) return false;
    }
    return true;
}

// refuses a mesh that is not closed and consistently oriented (is_closed_mesh), with the
// reason and the edge. A flipped triangle uses its neighbours' edges in their own
// direction, a hole leaves edges without a partner; both would change the result without
// a signal (a flipped face of a tetrahedron: 50 %). The closed mesh is decided first, at
// about the cost of the sums themselves; only a refused one is searched for its fault:
// the same buckets, each sorted by the higher vertex and the direction, and every pair
// required exactly twice, once each way. A general sort of all edges, or a binary search
// for each edge's partner, made the check cost up to 20 times the sum.
inline void check_closed_mesh(std::span<std::array<uint32_t, 3> const> triangles,
                              size_t n_vertices)
{
    if (is_closed_mesh(triangles, n_vertices)) return;
    for (auto const& t : triangles) {
        for (uint32_t const i : t) {
            if (i >= n_vertices) {
                throw std::invalid_argument("get_mesh_inertia: the triangle index " +
                                            std::to_string(i) +
                                            " refers to no vertex of the mesh");
            }
        }
        if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) {
            throw std::invalid_argument("get_mesh_inertia: a triangle repeats a vertex");
        }
    }
    // bucket k holds the edges whose lower vertex is k, as (higher << 1 | 1 if the
    // triangle runs from the lower to the higher index)
    std::vector<size_t> start(n_vertices + 1, 0);
    for (auto const& t : triangles)
        for (size_t k = 0; k < 3; ++k)
            ++start[std::min(t[k], t[(k + 1) % 3]) + 1];
    for (size_t v = 0; v < n_vertices; ++v)
        start[v + 1] += start[v];
    std::vector<size_t> fill(start.begin(), start.end() - 1);
    std::vector<uint64_t> slot(3 * triangles.size());
    for (auto const& t : triangles)
        for (size_t k = 0; k < 3; ++k) {
            uint32_t const i = t[k], j = t[(k + 1) % 3];
            slot[fill[std::min(i, j)]++] =
                (uint64_t(std::max(i, j)) << 1) | (i < j ? 1u : 0u);
        }
    for (size_t lo = 0; lo < n_vertices; ++lo) {
        auto const b = slot.begin() + std::ptrdiff_t(start[lo]);
        auto const e = slot.begin() + std::ptrdiff_t(start[lo + 1]);
        std::sort(b, e);
        for (auto k = b; k != e;) {
            auto m = k + 1;
            while (m != e && (*m >> 1) == (*k >> 1))
                ++m;
            if (m - k == 2 && *k != *(k + 1)) {
                k = m;
                continue;
            }
            uint64_t const hi = *k >> 1;
            if (m - k == 1) {
                bool const up = (*k & 1u) != 0;
                uint64_t const i = up ? lo : hi, j = up ? hi : lo;
                throw std::invalid_argument(
                    "get_mesh_inertia: the edge (" + std::to_string(i) + ", " +
                    std::to_string(j) + ") has no partner (" + std::to_string(j) + ", " +
                    std::to_string(i) +
                    "): the mesh is not closed (or its triangles do not share their "
                    "vertices)");
            }
            // two or more of one pair, some direction among them twice (sorted: adjacent)
            auto r = k;
            while (r + 1 != m && *r != *(r + 1))
                ++r;
            bool const up = (*r & 1u) != 0;
            uint64_t const i = up ? lo : hi, j = up ? hi : lo;
            throw std::invalid_argument(
                "get_mesh_inertia: the edge (" + std::to_string(i) + ", " +
                std::to_string(j) +
                ") is used twice in one direction: a triangle is oriented the other way, "
                "or more than two triangles meet at the edge");
        }
    }
}

} // namespace hd::ga::detail

namespace hd::ga::pga {

// The mass properties of a closed triangle mesh of uniform density: the vertices as
// positions, the triangles as index triples, counter-clockwise seen from outside.
//
// Every triangle spans a tetrahedron with a reference point O. Its volume is a wedge of
// the edge vectors a, b, c from O, and its second moment about O has a closed form
// (NFCM, Ex. 7-2.18), with s = a + b + c:
//
//     V = (a ^ b ^ c) / 6 ,     C = V/20 (a a^T + b b^T + c c^T + s s^T)
//
// The tetrahedra of triangles that face away from O have negative volume and cancel what
// the others cover beyond the surface, so the sums are the solid's, wherever O lies; a
// cavity, an inner surface facing inward, is subtracted. O is the vertex centroid: about
// the origin a mesh far from it loses its digits in the cancellation (1e6 away the sum is
// noise), about its own centroid only the rounding of the vertices' coordinates is left.
//
// Refused: a mesh that is not closed and consistently oriented
// (detail::check_closed_mesh), a total volume that is not positive (the triangles
// clockwise seen from outside, or none), and a density that is not positive.
inline mesh_mass_properties3dp
get_mesh_inertia(std::span<vec3d const> vertices,
                 std::span<std::array<uint32_t, 3> const> triangles,
                 value_t density = 1.0)
{
    if (!(density > value_t(0.0))) {
        throw std::invalid_argument("get_mesh_inertia: the density must be positive");
    }
    hd::ga::detail::check_closed_mesh(triangles, vertices.size());

    vec3d sum{};
    for (auto const& v : vertices) {
        sum += v;
    }
    vec3d const O =
        (value_t(1.0) / value_t(vertices.size())) * sum; // the vertex centroid

    value_t V{};                // the volume
    vec3d F{};                  // its first moment about O
    std::array<value_t, 6> S{}; // its second moment about O: xx yy zz xy xz yz
    for (auto const& t : triangles) {
        vec3d const a = vertices[t[0]] - O;
        vec3d const b = vertices[t[1]] - O;
        vec3d const c = vertices[t[2]] - O;
        value_t const vt = value_t(ega::wdg(ega::wdg(a, b), c)) / value_t(6.0);
        vec3d const s = a + b + c;
        V += vt;
        F += (value_t(0.25) * vt) * s;
        value_t const k = vt / value_t(20.0);
        S[0] += k * (a.x * a.x + b.x * b.x + c.x * c.x + s.x * s.x);
        S[1] += k * (a.y * a.y + b.y * b.y + c.y * c.y + s.y * s.y);
        S[2] += k * (a.z * a.z + b.z * b.z + c.z * c.z + s.z * s.z);
        S[3] += k * (a.x * a.y + b.x * b.y + c.x * c.y + s.x * s.y);
        S[4] += k * (a.x * a.z + b.x * b.z + c.x * c.z + s.x * s.z);
        S[5] += k * (a.y * a.z + b.y * b.z + c.y * c.z + s.y * s.z);
    }
    if (!(V > value_t(0.0))) {
        throw std::invalid_argument(
            "get_mesh_inertia: the volume is not positive: the triangles turn clockwise "
            "seen from outside, or there are none");
    }

    // the centre, and the second moment moved there: S_c = S - V d d^T
    vec3d const d = (value_t(1.0) / V) * F;
    value_t const sxx = S[0] - V * d.x * d.x;
    value_t const syy = S[1] - V * d.y * d.y;
    value_t const szz = S[2] - V * d.z * d.z;
    value_t const sxy = S[3] - V * d.x * d.y;
    value_t const sxz = S[4] - V * d.x * d.z;
    value_t const syz = S[5] - V * d.y * d.z;

    mesh_mass_properties3dp r;
    r.volume = V;
    r.mass = density * V;
    r.center = vec3dp(O + d, value_t(1.0));
    // the tensor J = tr(S_c) Id - S_c, L = J omega, in the inertia map's angular block,
    // as make_body_from_inertia fills it
    auto v = r.inertia.view();
    v[0, 3] = r.mass; // linear velocity -> linear momentum
    v[1, 4] = r.mass;
    v[2, 5] = r.mass;
    v[3, 0] = density * (syy + szz);
    v[4, 1] = density * (sxx + szz);
    v[5, 2] = density * (sxx + syy);
    v[3, 1] = v[4, 0] = -density * sxy;
    v[3, 2] = v[5, 0] = -density * sxz;
    v[4, 2] = v[5, 1] = -density * syz;
    return r;
}

// A body3dp from a closed triangle mesh (get_mesh_inertia): its origin at the centre of
// mass, its axes the mesh's. The frame tree places it by the translation from the mesh's
// frame to the centre; properties_out, when given, receives the volume, the mass and that
// centre.
inline body3dp make_body_from_mesh(std::span<vec3d const> vertices,
                                   std::span<std::array<uint32_t, 3> const> triangles,
                                   value_t density = 1.0,
                                   mesh_mass_properties3dp* properties_out = nullptr)
{
    auto const p = get_mesh_inertia(vertices, triangles, density);
    if (properties_out) *properties_out = p;
    return body3dp{p.inertia, get_inertia_inverse(p.inertia), p.mass};
}

// The principal axes of an inertia map: the frame in which its tensor (the angular block,
// about the map's origin -- the centre of mass for a body3dp and for get_mesh_inertia) is
// diagonal, and the three moments about its axes.
struct principal_axes3dp {
    // the motor that turns the map's axes e1, e2, e3 into the principal axes, about the
    // map's origin: move3dp(vec3dp(e_k, 0), motor) is the axis of moments[k]
    mvec3dp_e motor{BiVec3dp<value_t>{}, PScalar3dp<value_t>(1.0)};
    std::array<value_t, 3> moments{};
};

// The tensor's eigenvectors (detail::sym_eigen, cyclic Jacobi) arranged into the frame
// that turns the map's own axes the LEAST: of their 48 orderings and signs, the one whose
// matrix has the largest trace, 1 + 2 cos of its angle for a rotation. It is always
// right-handed: a left-handed frame, a rotation times a reflection, has a trace of
// -1 + 2 cos of an angle, at most 1, while the best of the 24 right-handed ones turns by
// at most 62.8 degrees (the largest misorientation of cubic symmetry), a trace above 1.9.
// A map that is already principal returns the identity motor. Where two moments are
// equal, any pair of axes in their plane is principal, and this one is the solver's. Then
// move_inertia(I, rrev(motor)) is the map in the principal frame, its tensor
// diag(moments).
inline principal_axes3dp principal_axes(Inertia3dp<value_t> const& I)
{
    auto const v = I.view();
    std::vector<value_t> J(9);
    for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 3; ++j)
            J[3 * i + j] = v[3 + i, j];
    auto const e =
        hd::ga::detail::sym_eigen(J, 3); // column j the eigenvector of values[j]
    std::array<vec3d, 3> const col{vec3d{e.vectors[0], e.vectors[3], e.vectors[6]},
                                   vec3d{e.vectors[1], e.vectors[4], e.vectors[7]},
                                   vec3d{e.vectors[2], e.vectors[5], e.vectors[8]}};

    constexpr size_t perms[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2},
                                    {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    std::array<vec3d, 3> f{};
    size_t const* chosen = perms[0];
    value_t best = -std::numeric_limits<value_t>::infinity();
    for (auto const& pm : perms) {
        for (unsigned signs = 0; signs < 8; ++signs) {
            std::array<vec3d, 3> g{};
            for (size_t k = 0; k < 3; ++k)
                g[k] = ((signs >> k) & 1u) ? -col[pm[k]] : col[pm[k]];
            value_t const trace = g[0].x + g[1].y + g[2].z;
            if (trace > best) {
                best = trace;
                f = g;
                chosen = pm;
            }
        }
    }
    principal_axes3dp r;
    for (size_t k = 0; k < 3; ++k)
        r.moments[k] = e.values[chosen[k]];
    // the rotor of the frame, as a motor about the origin: the conversion
    // get_motor_from_frame makes (hd::ga::detail::motor_of_rotor, ga_usr_frames.hpp)
    auto const R = ega::get_rotor_from_frame(f[0], f[1], f[2]);
    r.motor = mvec3dp_e(
        BiVec3dp<value_t>(-R.c1, -R.c2, -R.c3, value_t(0.0), value_t(0.0), value_t(0.0)),
        PScalar3dp<value_t>(R.c0));
    return r;
}

// Joint type connecting a body to its parent (the reduced-coordinate degrees of freedom).
// A joint is a SUBSPACE of the bivectors -- its motion subspace S (Featherstone's S, the
// column of Table 4.1) -- spanned by k body-frame screws; the joint's configuration is a
// motor built from that subspace. Two families, one integrator:
//
//   1-dof COORDINATE joints -- a scalar q is the coordinate, and the motor is exact,
//   M(q) = rest (x) rexp(1/2 q * screw):
//
//   revolute    : hinge; screw = a LINE (the rotation axis); q rotates about it.
//
//   prismatic   : slider; screw = an IDEAL line (translation direction); q translates.
//
//   helical     : screw joint; screw = the axis line PLUS pitch * its direction in the
//                 translation slots, so one q rotates AND advances (the PGA unification
//                 of R, P and H: one exponential, three generators).
//
//   multi-dof MOTOR joints -- their screw sets are Lie subalgebras. Where the
//   subalgebra contains the rotations about a point (spherical, free), no three scalar
//   coordinates describe the orientation without singularities (Euler angles have their
//   gimbal lock); the cylindrical joint, whose two screws commute, and the planar joint,
//   whose screws do not, do have global coordinates, (theta, d) and (x, y, phi), and are
//   integrated the same way. The configuration IS the relative motor M and the state k
//   rates on the screws; integration is the retraction of the free-body integrator,
//   M <- M (x) rexp(1/2 B) with dB/dt = dexp^-1(B) Omega, which stays inside the
//   subspace exactly because it is a subalgebra:
//
//   cylindrical : rotation about and translation along one axis (2; commuting).
//
//   spherical   : the three rotations about a pivot point (3; so(3)).
//
//   planar      : two translations in a plane and the rotation about its normal (3;
//                 se(2)).
//
//   free        : all six (se(3)) -- the FLOATING BASE, a body coupled to the tree
//                 through a joint that constrains nothing (Featherstone 9.3). add_body()
//                 with a mass makes one; a free frame WITHOUT mass (add_frame) is a
//                 rigid attachment and contributes no coordinates.
//
//   A universal joint is not a type: its two axes do not span a subalgebra (the second
//   turns with the first), so no exponential retraction stays on it. Compose it from two
//   revolute joints with a massless carrier link between them (make_*_body with m = 0).
enum class joint3dp {
    free,
    revolute,
    prismatic,
    helical,
    cylindrical,
    spherical,
    planar
};

// The joint's RESTRICTION: WHERE IT MAY GO -- a closed interval on the generalised
// coordinate q of a 1-dof joint (revolute, prismatic, helical), in the units q carries
// (rad for a hinge, m for a slider).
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
// A scalar interval is what a hinge's or a slider's limit IS, and a bivector adds
// nothing to it. The NAMES are this library's rather than a description format's --
// `lower` / `upper` there, `lo` / `hi` here beside `phi`, `omega` and `q_rest` -- on
// the principle that a format's spelling is the importer's problem and should be
// resolved in exactly one place instead of travelling through the model. A joint whose
// configuration is a MOTOR rather than a
// scalar (spherical, planar, free) needs a region of its screw subspace instead -- a
// cone, a box -- which is its own type, not a wider interval.
//
// FIELDS ONLY, and that is a constraint rather than a preference: the binding
// generator's "pure data struct" test rejects a struct carrying any member function,
// and a field whose type it cannot resolve makes it drop the ENCLOSING struct with no
// message at all. Hence the free operator== below, which joint_state3dp's generated
// equality needs and which a member would have cost the binding.
struct joint_range3dp {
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

inline bool operator==(joint_range3dp const& a, joint_range3dp const& b)
{
    return a.lo == b.lo && a.hi == b.hi && a.k_stop == b.k_stop && a.c_stop == b.c_stop;
}

// Does this restriction say anything at all? The neutral value -- an unbounded interval
// with no stop -- is the unrestricted joint, and a joint holding it behaves exactly as a
// joint that was never given one. Used where a restriction's MEANING matters rather than
// its presence: a motor joint may hold the neutral value harmlessly (it says nothing) but
// cannot be given a scalar interval, since its configuration is a motor over a subspace
// and not a coordinate (see set_joint_range).
inline bool is_unrestricted(joint_range3dp const& r)
{
    return r.lo == -std::numeric_limits<value_t>::infinity() &&
           r.hi == std::numeric_limits<value_t>::infinity();
}

// The joint's ACTUATOR CAPABILITY: WHAT ITS PHYSICAL REALIZATION CAN DELIVER on the way
// to wherever the restriction lets it go. Three tiers, kept apart on purpose -- the
// geometry says where a joint IS, joint_range3dp where it MAY GO, and this what it CAN
// DO. A model stating the first two and not the third describes a mechanism nobody can
// build.
//
// The neutral value is an IDEAL actuator (unbounded force, unbounded speed, unbounded
// acceleration, no reflected inertia), the same kind of neutral value joint_range3dp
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
struct joint_drive3dp {
    value_t tau_max{std::numeric_limits<value_t>::infinity()}; // largest generalised
                                                               // force it may be asked
                                                               // for [N m] / [N]
    value_t qd_max{std::numeric_limits<value_t>::infinity()};  // largest rate [1/s]
    value_t qdd_max{std::numeric_limits<value_t>::infinity()}; // largest rate change
    value_t armature{0.0}; // reflected rotor inertia N^2 I_rotor (mass-matrix diagonal)
    bool actuated{true};   // false: passive, no actuator at all
};

inline bool operator==(joint_drive3dp const& a, joint_drive3dp const& b)
{
    return a.tau_max == b.tau_max && a.qd_max == b.qd_max && a.qdd_max == b.qdd_max &&
           a.armature == b.armature && a.actuated == b.actuated;
}

// Per-frame joint state (parallel to the body[] list). One source of truth per family:
// phi / omega for a 1-dof joint (springs, drives and joint_phi read them), the motor M
// and the rates for a motor joint; apply_joint_state() writes whichever applies into the
// base pose + relative twist.
struct joint_state3dp {
    joint3dp type{joint3dp::free};
    // joint screw generator of a 1-dof joint (a twist3dp = BiVec3dp), in the body frame:
    // a unit rotation-axis LINE for a revolute hinge, an ideal line (translation
    // generator) for a prismatic slider, a line with pitch for a helical joint. The same
    // field drives all three via the same exponential -- see joint3dp above.
    twist3dp screw_b{};
    mvec3dp_e rest;     // body->parent motor at q = 0 (the reference pose)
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
    // exactly as it did. Two objects rather than one: see joint_range3dp /
    // joint_drive3dp for what each means and why they are kept apart.
    joint_range3dp range{};
    joint_drive3dp drive{};

    // motor joints (cylindrical, spherical, planar, free): the k body-frame screws
    // spanning the motion subspace, the k generalised rates on them, and the body->parent
    // motor M that IS the configuration (the truth; there is no q). Empty for a 1-dof
    // joint and for a rigid frame.
    std::vector<twist3dp> screws;
    std::vector<value_t> rate;
    mvec3dp_e M;
};

// A GROUNDED spatial spring + damper: a linear spring/damper connecting a body-fixed
// attachment point P (anchor_b, in the body frame) to a fixed anchor P0 (p0_world) in the
// inertial frame -- an aerostatic bearing / bushing. Unlike joint_state3dp's
// spring-on-a-coordinate, this is a CONFIGURATION-dependent force element: at every
// sub-step it reads the live world position/velocity of P and produces the restoring
// force (world axes, anisotropic stiffness)
//
//     F = -[k.x dx, k.y dy, k.z dz] - c v_P ,   d = P_world - P0 ,   v_P = point velocity
//
// applied as the force line (wrench) wdg(P_world, F). Because the wrench acts at the
// physical attachment point, BOTH the translational stiffness AND the tilt stiffness
// (lever arm of P about the body origin) emerge geometrically from one element -- e.g.
// two radial springs at axial stations +-l give a tilt stiffness ~ k l^2 without
// any separate torsional spring. The spring also contributes its potential
// 1/2 (k.x dx^2 + k.y dy^2 + k.z dz^2) to potential_energy(); the damper is dissipative.
struct grounded_spring3dp {
    vec3dp anchor_b{O_3dp}; // body-fixed attachment point (w = 1, body frame)
    vec3dp p0_world{O_3dp}; // inertial anchor / rest position (w = 1, world frame)
    vec3dp k{};             // anisotropic stiffness along world e1/e2/e3
    value_t c{0.0};         // linear (isotropic) damping on the point velocity
};

// Time-integration scheme selectable on dynamic_system3dp (see set_integrator):
//   rk4  -- canonical 4th-order Runge-Kutta (default), 4 rhs evals/step
//   abm2 -- Adams-Bashforth-Moulton 2nd-order predictor-corrector, 2 rhs evals/step
// (both from ga/ga_usr_utilities.hpp). RK4 is the robust default; ABM2 trades order for
// fewer evaluations. Both are EXPLICIT -- neither is an implicit/stiff solver, so on a
// genuinely stiff system the step is bounded by stability, not accuracy.
enum class integrator_kind { rk4, abm2 };

class dynamic_system3dp : public kinematic_system3dp {

  public:

    // Virtual so an application subclass (e.g. a contact/penalty force model)
    // can be owned and deleted polymorphically.
    virtual ~dynamic_system3dp() = default;

    // THE FORCE FUNCTIONS a caller registers (set_applied_wrench, set_joint_torque) come
    // in two forms. A FUNCTION OF TIME (`*_fn`, fn(t)) gets the clock only. A LAW
    // (`*_law`, law(s, t), since 2026-10-27) also gets `s`, the system it acts on:
    //
    //     sys.set_joint_torque(j, [j, k, c, q0](dynamic_system3dp const& s, value_t) {
    //         return -k * (s.joint_phi(j) - q0) - c * s.joint_omega(j);
    //     });
    //
    // `s` is the system being stepped: the RK4 stage, the trial of a contact layer's
    // event search (ground_contact3dp steps the system itself and restores it), and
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
    using wrench_fn = std::function<bivec3dp(value_t)>;
    using wrench_law = std::function<bivec3dp(dynamic_system3dp const&, value_t)>;
    using torque_fn = std::function<value_t(value_t)>;
    using torque_law = std::function<value_t(dynamic_system3dp const&, value_t)>;
    using torque_vec_fn = std::function<std::vector<value_t>(value_t)>;
    using torque_vec_law =
        std::function<std::vector<value_t>(dynamic_system3dp const&, value_t)>;

  protected:

    // Extension point for a subclass: inject configuration-dependent world
    // wrenches into the force assembly, evaluated at each RK4 sub-step. Each
    // returned (frame_idx, wrench) pair is folded onto that frame's supporting
    // joints exactly like an applied wrench (same spatial_dot(S_j, W) pairing).
    // The generic base contributes none; a subclass overrides this to add its
    // own force elements without the base knowing anything about them.
    virtual std::vector<std::pair<size_t, bivec3dp>> extra_wrenches() { return {}; }

  private:


    // The optional closed-loop layer (ga_pga3dp_ops_constraints.hpp) composes a
    // dynamic_system3dp as its spanning tree and reuses this class's private assembly
    // seam (assemble_mass_bias, the joint screws, dof_joints/is_ancestor,
    // apply_joint_state) to build the loop-closure constraint Jacobian and the
    // constrained dynamics on top -- without those internals becoming public API.
    friend class closed_loop_system3dp;

    std::vector<body3dp> body;         // per-frame inertial properties (index = frame)
    std::vector<joint_state3dp> joint; // per-frame joint state (index = frame)
    // uniform gravity field [world frame, a direction with w = 0]
    vec3dp grav{0.0, -9.81, 0.0, 0.0};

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
    // function of time for a coordinate joint (revolute / prismatic / helical), a vector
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
    std::unordered_map<size_t, mvec3dp_e> stage_M_;

    // A spring + damper on a MOTOR joint (set_joint_spring_damper), the twin of the
    // coordinate joint's stiffness / damping / q_rest: its constants and its REST, the
    // joint's motor when the spring was attached. Kept beside the joint record rather
    // than in it, so the bound joint_state3dp keeps its fields. A cylindrical joint's
    // spring also carries its WINDING, the twist from the rest at the last committed
    // step: the motor holds the pose, not the turns, so the winding is state, continued
    // from this value (rlog_continued) at every evaluation and updated by commit_state.
    struct motor_spring {
        value_t k{0.0};
        value_t c{0.0};
        mvec3dp_e rest;
        twist3dp wind{};
    };
    std::unordered_map<size_t, motor_spring> motor_springs_;
    value_t time_{0.0}; // simulation clock [s], advanced by step()

    // a PASSIVE joint (joint_drive3dp::actuated == false) has no actuator, so a torque
    // registered on it would be a force nothing in the model can exert: refused, loudly,
    // rather than ignored
    void refuse_if_passive(size_t idx) const
    {
        if (!joint[idx].drive.actuated)
            throw std::runtime_error("dynamic_system3dp: joint " + std::to_string(idx) +
                                     " is passive (joint_drive3dp::actuated == "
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

    // Optional GROUNDED spatial springs/dampers per frame (a frame may carry several --
    // e.g. two radial springs + an axial spring). Configuration-dependent: their
    // restoring wrench is recomputed from the live pose/velocity at each RK4 sub-step, so
    // it is folded into assemble_mass_bias (the q-ddot-dependent path) like an applied
    // wrench, NOT prescribed as a function of time. See grounded_spring3dp.
    std::unordered_map<size_t, std::vector<grounded_spring3dp>> springs_;

    // Selectable time integrator for the coupled joint chain (coupled_step). RK4
    // (default, the canonical mdspan rk4_step) or ABM2 (Adams-Bashforth-Moulton 2nd-order
    // multistep). ABM2 is a MULTISTEP method, so its history (the previous derivative)
    // persists across step() calls in `abm_`, lazily sized to the dof count and reset on
    // a switch / dof change. Both share one rhs evaluation (forward dynamics), so RK4
    // stays byte-identical to the hand-rolled loop and ABM2 is a drop-in alternative. See
    // set_integrator.
    integrator_kind integ_{integrator_kind::rk4};
    std::optional<abm2_integrator> abm_;

  public:

    dynamic_system3dp() = default;

    // add a frame WITHOUT inertia (e.g. the inertial root); keeps body[]/joint[] in sync
    // with the base frame list. Mirrors the two base add_frame overloads.
    void add_frame(static_frame3dp const& f, kin_state3dp const& k,
                   size_t parent_idx = prev_frame)
    {
        kinematic_system3dp::add_frame(f, k, parent_idx);
        body.push_back(body3dp{});
        joint.push_back(joint_state3dp{});
    }

    void add_frame(static_frame3dp const& f, size_t parent_idx = prev_frame)
    {
        kinematic_system3dp::add_frame(f, parent_idx);
        body.push_back(body3dp{});
        joint.push_back(joint_state3dp{});
    }

    // add a free (6-DOF) dynamic rigid body: rest pose + inertial properties + initial
    // kinematic state (linear & angular velocity). It is a FREE JOINT to its parent -- a
    // floating base if the parent is the world, a floating body inside an assembly
    // otherwise -- and takes part in the coupled solve like every other joint, so it may
    // carry jointed children (a space station, a torso with legs). Its six screws are
    // the basis bivectors of the body frame, so its rates are the body twist's
    // components. A body of zero mass is a rigid attachment, not a joint.
    void add_body(static_frame3dp const& f, body3dp const& b,
                  kin_state3dp const& k = kin_state3dp{}, size_t parent_idx = prev_frame)
    {
        add_frame(f, k, parent_idx);
        size_t const idx = size() - 1;
        body[idx] = b;
        if (b.mass > 0.0) {
            joint_state3dp js;
            js.type = joint3dp::free;
            js.screws = {twist3dp{1.0, 0.0, 0.0, 0.0, 0.0, 0.0},
                         twist3dp{0.0, 1.0, 0.0, 0.0, 0.0, 0.0},
                         twist3dp{0.0, 0.0, 1.0, 0.0, 0.0, 0.0},
                         twist3dp{0.0, 0.0, 0.0, 1.0, 0.0, 0.0},
                         twist3dp{0.0, 0.0, 0.0, 0.0, 1.0, 0.0},
                         twist3dp{0.0, 0.0, 0.0, 0.0, 0.0, 1.0}};
            twist3dp const V = relative_twist(idx);
            js.rate = {V.vx, V.vy, V.vz, V.mx, V.my, V.mz};
            js.M = rrev(step_pos_trafo(idx));
            joint[idx] = js;
        }
    }

    // The joint builders below take a pivot as a unitized point (w = 1) and an axis,
    // direction or normal as a unit direction (w = 0), in the body's coordinates, and
    // refuse anything else (std::invalid_argument) before they add the frame, so that a
    // refused call leaves the system as it was. A joint's screw is linear in both: a
    // pivot of weight -1 is the same point and an axis of length 2 the same direction,
    // but the first would reverse the joint, the second double every angle, and pivot
    // and axis exchanged reverse it as well.

    // add a HELICAL-jointed body: one coordinate q rotates about the body-fixed axis
    // line through `pivot_b` along `axis_b` AND advances along it by pitch * q. The screw
    // is the line plus pitch times its direction in the translation slots; the same
    // exponential as the revolute and prismatic joints.
    void add_helical_body(static_frame3dp const& f, body3dp const& b,
                          vec3dp const& pivot_b, vec3dp const& axis_b, value_t pitch,
                          value_t q0 = 0.0, value_t qdot0 = 0.0,
                          size_t parent_idx = prev_frame)
    {
        require_pivot("add_helical_body", f, pivot_b);
        require_unit_direction("add_helical_body", f, "axis", axis_b);
        add_screw_joint(f, b, joint3dp::helical,
                        wdg(pivot_b, axis_b) + twist3dp{0.0, 0.0, 0.0, pitch * axis_b.x,
                                                        pitch * axis_b.y,
                                                        pitch * axis_b.z},
                        q0, qdot0, parent_idx);
    }

    // add a CYLINDRICAL-jointed body: rotation about and translation along the
    // body-fixed axis line through `pivot_b` along `axis_b` (2 dof, commuting screws).
    void add_cylindrical_body(static_frame3dp const& f, body3dp const& b,
                              vec3dp const& pivot_b, vec3dp const& axis_b,
                              size_t parent_idx = prev_frame)
    {
        require_pivot("add_cylindrical_body", f, pivot_b);
        require_unit_direction("add_cylindrical_body", f, "axis", axis_b);
        add_motor_joint(
            f, b, joint3dp::cylindrical,
            {wdg(pivot_b, axis_b), twist3dp{0.0, 0.0, 0.0, axis_b.x, axis_b.y, axis_b.z}},
            parent_idx);
    }

    // add a SPHERICAL-jointed body (a ball joint): the three rotations about the
    // body-fixed pivot point `pivot_b` (3 dof, so(3)); the screws are the three lines
    // through the pivot along the body axes.
    void add_spherical_body(static_frame3dp const& f, body3dp const& b,
                            vec3dp const& pivot_b, size_t parent_idx = prev_frame)
    {
        require_pivot("add_spherical_body", f, pivot_b);
        add_motor_joint(f, b, joint3dp::spherical,
                        {wdg(pivot_b, vec3dp{1.0, 0.0, 0.0, 0.0}),
                         wdg(pivot_b, vec3dp{0.0, 1.0, 0.0, 0.0}),
                         wdg(pivot_b, vec3dp{0.0, 0.0, 1.0, 0.0})},
                        parent_idx);
    }

    // add a PLANAR-jointed body: the two translations in the body-fixed plane through
    // `pivot_b` with unit normal `normal_b`, and the rotation about that normal line
    // (3 dof, se(2)). The in-plane directions are any orthonormal pair perpendicular to
    // the normal; the coordinates are rates on them, so the choice is invisible.
    void add_planar_body(static_frame3dp const& f, body3dp const& b,
                         vec3dp const& pivot_b, vec3dp const& normal_b,
                         size_t parent_idx = prev_frame)
    {
        require_pivot("add_planar_body", f, pivot_b);
        require_unit_direction("add_planar_body", f, "normal", normal_b);
        // an orthonormal pair perpendicular to n: cross with the least-aligned axis
        vec3dp const n = normal_b;
        vec3dp const a = (std::abs(n.x) < 0.9) ? vec3dp{1.0, 0.0, 0.0, 0.0}
                                               : vec3dp{0.0, 1.0, 0.0, 0.0};
        vec3dp t1{n.y * a.z - n.z * a.y, n.z * a.x - n.x * a.z, n.x * a.y - n.y * a.x,
                  0.0};
        value_t const l1 = std::sqrt(t1.x * t1.x + t1.y * t1.y + t1.z * t1.z);
        t1 = vec3dp{t1.x / l1, t1.y / l1, t1.z / l1, 0.0};
        vec3dp const t2{n.y * t1.z - n.z * t1.y, n.z * t1.x - n.x * t1.z,
                        n.x * t1.y - n.y * t1.x, 0.0};
        add_motor_joint(f, b, joint3dp::planar,
                        {twist3dp{0.0, 0.0, 0.0, t1.x, t1.y, t1.z},
                         twist3dp{0.0, 0.0, 0.0, t2.x, t2.y, t2.z}, wdg(pivot_b, n)},
                        parent_idx);
    }

    // add a revolute-jointed body: a 1-DOF hinge about the body-fixed axis line through
    // `pivot_b` (a finite point, w = 1) along the unit direction `axis_b` (w = 0). The
    // joint screw is that line, screw = wdg(pivot_b, axis_b); rexp(1/2 q screw) is a
    // rotation about it. The effective hinge inertia (Steiner) emerges from the spatial
    // Jacobian in the forward dynamics; nothing extra to precompute.
    void add_revolute_body(static_frame3dp const& f, body3dp const& b,
                           vec3dp const& pivot_b, vec3dp const& axis_b,
                           value_t phi0 = 0.0, value_t omega0 = 0.0,
                           size_t parent_idx = prev_frame)
    {
        require_pivot("add_revolute_body", f, pivot_b);
        require_unit_direction("add_revolute_body", f, "axis", axis_b);
        add_screw_joint(f, b, joint3dp::revolute, wdg(pivot_b, axis_b), phi0, omega0,
                        parent_idx);
    }

    // add a prismatic-jointed body: a 1-DOF slider along the body-fixed unit direction
    // `dir`. The joint screw is the translation generator (an ideal line, zero weight):
    // rexp(1/2 s screw) is a pure translation by s along dir. The machinery is IDENTICAL
    // to the revolute joint -- only the generator differs (the PGA unification).
    void add_prismatic_body(static_frame3dp const& f, body3dp const& b, vec3dp const& dir,
                            value_t s0 = 0.0, value_t v0 = 0.0,
                            size_t parent_idx = prev_frame)
    {
        require_unit_direction("add_prismatic_body", f, "direction", dir);
        // translation generator along dir: the ideal line (bulk = linear) {0,0,0, dir}
        add_screw_joint(f, b, joint3dp::prismatic,
                        twist3dp{0.0, 0.0, 0.0, dir.x, dir.y, dir.z}, s0, v0, parent_idx);
    }

    void set_gravity(vec3dp const& g) { grav = g; } // g is a direction (w = 0)
    vec3dp gravity() const { return grav; }

    // Attach an applied wrench (world frame) to frame `idx`, folded into tau as an
    // external generalised force projected onto each supporting joint screw. The wrench
    // is a bivec3dp (force/torque line); for a pure force F through a point P use
    // wdg(P, F). Two forms (see wrench_law): a function of time, or a law handed the
    // system it acts on -- the form for a wrench that depends on the state, a force line
    // through a body's live position. Pass an empty function to clear.
    void set_applied_wrench(size_t idx, wrench_fn fn)
    {
        if (fn)
            wrench_[idx] = [f = std::move(fn)](dynamic_system3dp const&, value_t t) {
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
    // function to clear. Refused on a passive joint (joint_drive3dp::actuated == false).
    void set_joint_torque(size_t idx, torque_fn fn)
    {
        if (fn) {
            refuse_if_passive(idx);
            torque_[idx] = [f = std::move(fn)](dynamic_system3dp const&, value_t t) {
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
            torque_v_[idx] = [f = std::move(fn)](dynamic_system3dp const&, value_t t) {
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

    // read-only access to a body's inertial properties
    body3dp const& body_props(size_t idx) const { return body[idx]; }

    value_t joint_phi(size_t idx) const { return joint[idx].phi; }     // joint coordinate
    value_t joint_omega(size_t idx) const { return joint[idx].omega; } // joint rate
    joint_state3dp const& joint_props(size_t idx) const { return joint[idx]; }

    // A generalised coordinate: the joint frame it belongs to and which of that joint's
    // screws it drives (k = 0 for a 1-dof joint). The coupled solve, the mass matrix, the
    // Jacobians and the constraint layer all index by these; a 1-dof-only system has one
    // per joint, in frame order, so nothing about it moves.
    struct coord {
        size_t frame;
        size_t k;
    };

    // number of generalised coordinates a joint contributes (0: driven, or a rigid
    // frame)
    size_t joint_dof(size_t idx) const
    {
        if (driven_.count(idx) != 0) return 0;
        switch (joint[idx].type) {
            case joint3dp::revolute:
            case joint3dp::prismatic:
            case joint3dp::helical:
                return 1;
            default:
                return joint[idx].screws.size(); // motor joints; a rigid frame has none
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
    mvec3dp_e const& joint_motor(size_t idx) const
    {
        auto const it = stage_M_.find(idx);
        return it != stage_M_.end() ? it->second : joint[idx].M;
    }
    void set_joint_motor(size_t idx, mvec3dp_e const& M)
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

    // Attach a linear spring + damper to a joint. On a 1-DOF joint (revolute, prismatic,
    // helical) it acts on the coordinate q: tau += -k*(q - q0) - c*q-dot. On a MOTOR
    // joint it acts on the joint's own coordinates theta_k of the motion from its rest,
    // the motor M_0 it holds when the spring is attached (q0 does not apply and must be
    // 0):
    //
    //     2 rlog(rrev(M_0) (x) M) = sum_k theta_k S_k,   tau_k += -k theta_k - c rate_k
    //
    // with S_k the joint's screws. Its potential, 1/2 k (q - q0)^2 or 1/2 k |theta|^2,
    // is counted in potential_energy(); the damper dissipates. Additive to the
    // gravity/bias generalised forces and stored physics, not a law: allowed on a
    // passive joint, carried along by a copy. k = c = 0 removes a motor joint's spring.
    //
    // A SPHERICAL or CYLINDRICAL joint takes one: there -k theta is the force of the
    // potential (the rotation vector is fixed by the exponential's Jacobian; the
    // cylindrical screws commute), and the energy is conserved to the integrator's order.
    //
    // Past a full turn the two differ. A CYLINDRICAL joint's rotation can wind any
    // number of turns, and its spring is a torsion spring: theta is continued from the
    // last committed step (rlog_continued), so the torque keeps growing with the
    // winding -- read off the motor alone it would reverse at one turn, the energy still
    // conserved, as if the rest lay at two turns. The winding holds while a step turns
    // the joint by less than half a turn. A SPHERICAL joint's potential is a function of
    // the motor itself, which has no winding to continue: 1/2 k |theta|^2 with theta in
    // the ball of radius 2 pi, the same value over its whole boundary (the motor -1, a
    // full turn about any axis), which is the potential's MAXIMUM. Wound past it about a
    // fixed axis the joint unwinds towards two full turns, which the motor cannot tell
    // from none. A ball joint needing a multi-turn torsion spring is a revolute chain.
    // A PLANAR or FREE joint does not: its rotation and translation do not commute, and
    // the same spring drifts in energy by an amount that does not shrink with the step
    // (measured 2026-10-27: 9.5e-3 / 2.4e-4 relative over 2 s at every dt) -- refused.
    void set_joint_spring_damper(size_t idx, value_t k, value_t c, value_t q0 = 0.0)
    {
        if (joint[idx].screws.empty()) {
            joint[idx].stiffness = k;
            joint[idx].damping = c;
            joint[idx].q_rest = q0;
            return;
        }
        if (q0 != 0.0)
            throw std::runtime_error("dynamic_system3dp: a motor joint's spring rests at "
                                     "the joint's motor when "
                                     "it is attached; q0 does not apply.");
        if (k == 0.0 && c == 0.0) {
            motor_springs_.erase(idx);
            return;
        }
        if (joint[idx].type != joint3dp::spherical &&
            joint[idx].type != joint3dp::cylindrical)
            throw std::runtime_error(
                "dynamic_system3dp: a spring is provided on a spherical or cylindrical "
                "motor joint only (on a planar or free joint, rotation and translation "
                "do not commute and the spring is not conservative).");
        motor_springs_[idx] = motor_spring{k, c, joint_motor(idx)};
    }

    // a motor joint's spring twist: the joint's motion from its rest, 2 rlog of the
    // relative motor -- on a cylindrical joint continued from the committed winding, so
    // it follows any number of turns while a step turns the joint by less than half a
    // turn
    twist3dp motor_spring_twist(size_t idx) const
    {
        auto const& ms = motor_springs_.at(idx);
        mvec3dp_e const rel = rgpr(rrev(ms.rest), joint_motor(idx));
        if (joint[idx].type == joint3dp::cylindrical)
            return 2.0 * rlog_continued(rel, value_t(0.5) * ms.wind);
        return 2.0 * rlog(rel);
    }

    // a motor joint's spring coordinates theta_k (see set_joint_spring_damper): the
    // joint's motion from its rest as a twist, resolved onto its screws
    std::vector<value_t> motor_spring_coords(size_t idx) const
    {
        auto const& js = joint[idx];
        twist3dp const B = motor_spring_twist(idx);
        size_t const k = js.screws.size();
        std::vector<value_t> A(6 * k), b{B.vx, B.vy, B.vz, B.mx, B.my, B.mz};
        for (size_t s = 0; s < k; ++s) {
            twist3dp const& S = js.screws[s];
            value_t const col[6] = {S.vx, S.vy, S.vz, S.mx, S.my, S.mz};
            for (size_t r = 0; r < 6; ++r)
                A[r * k + s] = col[r];
        }
        return minnorm_solve(A, b, k);
    }

    // Attach the joint's own SPECIFICATION: its RESTRICTION (where the coordinate may
    // go, joint_range3dp) and its actuator CAPABILITY (what the drive can deliver,
    // joint_drive3dp). Both hold their NEUTRAL values -- unrestricted, ideal -- until
    // one is set, so a joint that is never given either behaves exactly as it did.
    // Read back through joint_props(idx). Stating them is a change of SPECIFICATION and
    // never a change of joint kind, which is why they are setters on an existing joint
    // rather than arguments of the add_*_body calls.
    void set_joint_range(size_t idx, joint_range3dp const& r)
    {
        if (!(r.lo <= r.hi))
            throw std::runtime_error(
                "dynamic_system3dp: a joint range must have lo <= hi.");
        if (r.k_stop < 0.0 || r.c_stop < 0.0)
            throw std::runtime_error("dynamic_system3dp: a joint stop's stiffness and "
                                     "damping must not be negative.");
        // A MOTOR joint has no scalar coordinate to bound -- its configuration is a
        // motor over a subspace, and its restriction is a region of that subspace (a
        // cone, a box), which is a different object. Holding the NEUTRAL value is
        // harmless there, because it says nothing; being given an interval is not, and
        // refusing it here is the difference between a modelling error that is reported
        // and one that looks exactly like a stated restriction while doing nothing.
        if (!joint[idx].screws.empty() && !is_unrestricted(r))
            throw std::runtime_error(
                "dynamic_system3dp: a scalar joint range cannot restrict a motor "
                "joint (cylindrical / spherical / planar / free) -- its restriction is a "
                "region of its screw subspace, which this type does not express.");
        // and the model refuses to be BUILT outside its own restriction: a joint already
        // standing where the new bound forbids is a specification error, not a state to
        // be silently corrected
        if (joint[idx].screws.empty() && (joint[idx].phi < r.lo || joint[idx].phi > r.hi))
            throw std::runtime_error(std::string("dynamic_system3dp: joint coordinate ") +
                                     std::to_string(joint[idx].phi) +
                                     " lies outside the range [" + std::to_string(r.lo) +
                                     ", " + std::to_string(r.hi) +
                                     "] it is being given.");
        joint[idx].range = r;
    }

    void set_joint_drive(size_t idx, joint_drive3dp const& dr)
    {
        if (dr.tau_max < 0.0 || dr.qd_max < 0.0 || dr.qdd_max < 0.0 || dr.armature < 0.0)
            throw std::runtime_error(
                "dynamic_system3dp: an actuator capability must not be negative (the "
                "neutral value is an ideal drive: infinite bounds, zero armature).");
        // a PASSIVE joint takes no actuator torque, whichever is stated first: a torque
        // already registered on it is refused here, a later one by set_joint_torque
        if (!dr.actuated && (torque_.contains(idx) || torque_v_.contains(idx)))
            throw std::runtime_error("dynamic_system3dp: joint " + std::to_string(idx) +
                                     " carries an actuator torque and cannot be made "
                                     "passive (actuated = false); clear the torque "
                                     "first.");
        joint[idx].drive = dr;
    }

    // Attach a GROUNDED spatial spring + damper to frame `idx`: a body-fixed point
    // `anchor_b` (body frame, w = 1) tied to the inertial anchor `p0_world` by
    // anisotropic stiffness `k` (world axes) and isotropic damping `c`. If `p0_world` is
    // omitted the current world position of the attachment point (the present
    // configuration) is taken as the rest position. A frame may carry several (returns
    // nothing; call repeatedly). See grounded_spring3dp for the force law and why tilt
    // stiffness emerges.
    void add_grounded_spring(size_t idx, vec3dp const& anchor_b, vec3dp const& k,
                             value_t c = 0.0)
    {
        vec3dp const p0 = unitize(move3dp(anchor_b, get_pos_trafo(idx, 0)));
        springs_[idx].push_back(grounded_spring3dp{anchor_b, p0, k, c});
    }

    void add_grounded_spring(size_t idx, vec3dp const& anchor_b, vec3dp const& p0_world,
                             vec3dp const& k, value_t c)
    {
        springs_[idx].push_back(grounded_spring3dp{anchor_b, p0_world, k, c});
    }

    // Select the time integrator for the coupled joint chain. RK4 (default) or ABM2
    // (Adams-Bashforth-Moulton 2nd-order). Switching resets the ABM2 multistep history so
    // the next step() self-starts cleanly. RK4 is byte-identical to the previous
    // hand-rolled loop; ABM2 is a drop-in alternative sharing the same forward-dynamics
    // rhs.
    void set_integrator(integrator_kind k)
    {
        integ_ = k;
        abm_.reset(); // restart the multistep history on any switch
    }
    integrator_kind get_integrator() const { return integ_; }

    void clear_grounded_springs(size_t idx) { springs_.erase(idx); }

    // Current acceleration of joint `idx`, from the COUPLED joint-space forward dynamics
    // at the present state (no integration).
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
    // velocity-product bias left after step()).
    void sync_accelerations()
    {
        auto const rc = dof_coords();
        auto const qdd = forward_dynamics(rc); // zeroes rel_atwist internally
        for (size_t c = 0; c < rc.size(); ++c) {
            twist3dp const a = qdd[c] * screw_of(rc[c]);
            set_accel_twist(rc[c].frame,
                            (rc[c].k == 0) ? a : relative_accel_twist(rc[c].frame) + a);
        }
    }

    // Advance the system by dt: every dynamic joint -- 1-dof and motor joints, a floating
    // base included -- is integrated together in the coupled joint-space forward
    // dynamics. RK4 (or ABM2) throughout.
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

    vec3dp centre_of_mass() const
    {
        vec3dp acc{}; // sum of m_i C_i: a point of weight sum m_i
        for (size_t i = 0; i < size(); ++i)
            if (body[i].mass > 0.0)
                acc = acc + body[i].mass * unitize(move3dp(O_3dp, get_pos_trafo(i, 0)));
        return (total_mass() > 0.0) ? unitize(acc) : O_3dp;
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
    vec3dp centre_of_mass_velocity() const
    {
        vec3dp v{};
        value_t const M = total_mass();
        if (M <= 0.0) return v;
        // one forward pass for every frame's world motor and twists -- a point_velocity
        // per body walked each body to the root again
        auto const w = world_forward_pass();
        for (size_t i = 0; i < size(); ++i) {
            if (body[i].mass <= 0.0) continue;
            vec3dp const C = unitize(move3dp(O_3dp, w.M[i]));
            v = v + body[i].mass * velocity_field(w.V[i], C);
        }
        return v / M;
    }

    vec3dp centre_of_mass_acceleration() const
    {
        vec3dp a{};
        value_t const M = total_mass();
        if (M <= 0.0) return a;
        // one forward pass for every frame's world motor and twists -- a
        // point_acceleration per body walked each body to the root again
        auto const w = world_forward_pass();
        for (size_t i = 0; i < size(); ++i) {
            if (body[i].mass <= 0.0) continue;
            vec3dp const C = unitize(move3dp(O_3dp, w.M[i]));
            a = a + body[i].mass * accel_field(w.V[i], w.A[i], C);
        }
        return a / M;
    }

    bivec3dp gravity_wrench() const
    {
        bivec3dp W{};
        for (size_t i = 0; i < size(); ++i) {
            if (body[i].mass <= 0.0) continue;
            vec3dp const c = unitize(move3dp(O_3dp, get_pos_trafo(i, 0)));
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
    bivec3dp total_momentum() const
    {
        bivec3dp P{};
        for (size_t i = 1; i < size(); ++i)
            if (body[i].mass > 0.0) P = P + momentum_world(i);
        return P;
    }

    // --- energy diagnostics (inertial / world frame) ---------------------------------

    // total kinetic energy: sum over bodies of 1/2 <V_body, I(V_body)>, the spatial
    // inertia-map quadratic form (= 1/2 m|v_cm|^2 + 1/2 omega.I.omega). V_body is the
    // world twist pulled into the body frame where the inertia map lives -- the 2D code
    // with the 3D inertia map.
    value_t kinetic_energy() const
    {
        value_t ke = 0.0;
        for (size_t i = 1; i < size(); ++i) {
            auto const Minv = rrev(get_pos_trafo(i, 0));       // world -> body i
            twist3dp const Vb = move3dp(twist_world(i), Minv); // body twist of body i
            ke += 0.5 * spatial_dot(Vb, body[i].I(Vb));
        }
        return ke;
    }

    // total gravitational potential energy: sum over bodies of -m (g . r_cm)
    value_t potential_energy() const
    {
        value_t pe = 0.0;
        for (size_t i = 1; i < size(); ++i) {
            vec3dp const cm_w = move3dp(O_3dp, get_pos_trafo(i, 0));
            pe += -body[i].mass * (grav.x * cm_w.x + grav.y * cm_w.y + grav.z * cm_w.z);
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
        // grounded-spring potential 1/2 (k.x dx^2 + k.y dy^2 + k.z dz^2)
        for (auto const& [fi, sps] : springs_) {
            auto const M = get_pos_trafo(fi, 0);
            for (auto const& sp : sps) {
                vec3dp const P = unitize(move3dp(sp.anchor_b, M));
                vec3dp const d = P - sp.p0_world;
                pe +=
                    0.5 * (sp.k.x * d.x * d.x + sp.k.y * d.y * d.y + sp.k.z * d.z * d.z);
            }
        }
        // motor-joint springs: 1/2 k |theta|^2
        for (auto const& [fi, ms] : motor_springs_) {
            value_t th2 = 0.0;
            for (value_t const th : motor_spring_coords(fi))
                th2 += th * th;
            pe += 0.5 * ms.k * th2;
        }
        return pe;
    }

    value_t total_energy() const { return kinetic_energy() + potential_energy(); }

    // World-frame momentum bivector of body idx: the body momentum I(V_body) transported
    // to the world frame by the adjoint. For a torque-free free body this is CONSERVED --
    // the classic Poinsot / Euler check that complements energy conservation.
    bivec3dp momentum_world(size_t idx) const
    {
        auto const M = get_pos_trafo(idx, 0);                   // body -> world
        twist3dp const Vb = move3dp(twist_world(idx), rrev(M)); // body twist
        return move3dp(body[idx].I(Vb), M);                     // momentum back to world
    }

    // --- the Jacobian ---------------------------------------------------------------
    //
    // The columns of the (space) Jacobian of a frame f are the world joint screws of its
    // ancestor dof joints, S_j = move3dp(screw_b, M_j) -- the twist the frame acquires
    // per unit rate of joint j (Lynch & Park def. 5.1: J_s(theta)_i = Ad(...)(S_i)). They
    // are the same columns assemble_mass_bias() and mass_matrix() build. The BODY
    // Jacobian pulls every column into frame f, J_b = Ad(rrev(M_f)) J_s (def. 5.4).
    // Columns of joints that are not ancestors of f are zero; the order is dof_coords()
    // order (frame order, then screw order within a motor joint).
    //
    // jacobian_columns() returns the columns as twists (the GA-native reading);
    // jacobian() the flat 6 x n row-major matrix (rows = the six bivector components in
    // declaration order vx,vy,vz,mx,my,mz, i.e. angular then linear) that lu_solve /
    // lstsq_solve / nullspace_project consume, and jacobian(f, cols) the column subset a
    // task-space solve slices out. The relation V = J q-dot holds with twist_world(f)
    // for the space form and with the frame's body twist for the body form.
    std::vector<twist3dp> jacobian_columns(size_t f, bool body_form = false)
    {
        auto const rc = dof_coords();
        std::vector<twist3dp> J(rc.size());
        mvec3dp_e const Mf_inv = body_form ? rrev(get_pos_trafo(f, 0)) : mvec3dp_e{};
        for (size_t c = 0; c < rc.size(); ++c) {
            if (!is_ancestor(rc[c].frame, f)) continue;
            twist3dp const S = world_screw(rc[c]);
            J[c] = body_form ? move3dp(S, Mf_inv) : S;
        }
        return J;
    }

    // flat 6 x n row-major Jacobian of frame f (see jacobian_columns)
    std::vector<value_t> jacobian(size_t f, bool body_form = false)
    {
        auto const cols = jacobian_columns(f, body_form);
        size_t const n = cols.size();
        std::vector<value_t> J(6 * n, 0.0);
        for (size_t j = 0; j < n; ++j) {
            J[0 * n + j] = cols[j].vx;
            J[1 * n + j] = cols[j].vy;
            J[2 * n + j] = cols[j].vz;
            J[3 * n + j] = cols[j].mx;
            J[4 * n + j] = cols[j].my;
            J[5 * n + j] = cols[j].mz;
        }
        return J;
    }

    // flat 6 x k row-major Jacobian restricted to the joints `joints` (frame indices, in
    // the given order) -- the column subset a redundant task-space solve slices out.
    // Every screw of a listed joint is a column, so a motor joint takes several and k is
    // the number of screws; a frame without a dof joint gives one zero column.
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
        std::vector<value_t> J(6 * k, 0.0);
        for (size_t c = 0; c < k; ++c) {
            if (sel[c] == none) continue;
            auto const& col = cols[sel[c]];
            J[0 * k + c] = col.vx;
            J[1 * k + c] = col.vy;
            J[2 * k + c] = col.vz;
            J[3 * k + c] = col.mx;
            J[4 * k + c] = col.my;
            J[5 * k + c] = col.mz;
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
        std::vector<twist3dp> S(n);
        for (size_t c = 0; c < n; ++c)
            S[c] = move3dp(screw_of(rc[c]), w.M[rc[c].frame]);
        std::vector<Inertia3dp<value_t>> Ic(nf);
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
            bivec3dp const F = Ic[fk](S[k]);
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
    // RHS carries gravity, the velocity-product (Coriolis/centripetal/gyroscopic)
    // bias, the joint springs/dampers, the applied wrenches and the grounded
    // springs -- i.e. the whole passive right-hand side; classical robotics' bias
    // h(q, q-dot) is -RHS plus the actuator-independent forces, sign per the
    // equation above. The actuator torques registered via set_joint_torque are
    // EXCLUDED by design: a feedback law that computes tau from this accessor
    // (computed torque, gravity compensation) must not see its own output in the
    // bias. Unlike mass_matrix(), M here includes the inertia of kinematically
    // DRIVEN joints (the moving-base contribution) -- it is exactly the matrix
    // forward dynamics solves. Same bias-pass side effect as the assembly
    // (rel_atwist zeroed).
    std::pair<std::vector<value_t>, std::vector<value_t>> mass_bias()
    {
        return assemble_mass_bias(dof_coords(), /*with_joint_torques=*/false);
    }
    // the same {M, RHS} by the DIRECT assembly -- the virtual-work sum over every body
    // and every pair of coordinates, O(n^3) -- kept as the reference the recursive
    // assembly behind mass_bias() is gated against (equal to rounding); nothing in the
    // dynamics calls it. On a serial chain of 96 revolutes 31 ms against 40 us (-O2).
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
    // the registered actuator torques EXCLUDED, as there, so tau is what a drive must
    // add to the passive forces. Forward, every frame's world acceleration A_f =
    // A_parent + c_f + S_f q-ddot_f; each body needs f = I_w A + its velocity-product
    // wrench - gravity, the frame wrenches are subtracted, the sums run from the leaves
    // up, and
    //
    //     tau_j = <S_j, F(frame j)> + armature_j q-ddot_j - Q_j     (Q: springs, stops)
    //
    // Same bias-pass side effect as the assembly.
    std::vector<value_t> inverse_dynamics(std::vector<value_t> const& qdd)
    {
        auto const rc = dof_coords();
        size_t const n = rc.size();
        if (qdd.size() != n)
            throw std::invalid_argument(
                "dynamic_system3dp::inverse_dynamics: qdd needs one entry per dof "
                "coordinate (" +
                std::to_string(n) + "), got " + std::to_string(qdd.size()));
        for (size_t c = 0; c < n; ++c)
            set_accel_twist(rc[c].frame, twist3dp{});
        auto const w = world_forward_pass();
        size_t const nf = size();
        std::vector<twist3dp> S(n);
        for (size_t c = 0; c < n; ++c)
            S[c] = move3dp(screw_of(rc[c]), w.M[rc[c].frame]);
        std::vector<twist3dp> Aq(nf, twist3dp{}); // each frame's own S q-ddot
        for (size_t c = 0; c < n; ++c)
            Aq[rc[c].frame] += qdd[c] * S[c];
        std::vector<twist3dp> A(nf, twist3dp{});
        for (size_t f = 0; f < nf; ++f) {
            size_t const p = parent(f);
            A[f] = ((p == f) ? twist3dp{} : A[p]) + w.c[f] + Aq[f];
        }
        std::vector<bivec3dp> F(nf, bivec3dp{});
        for (size_t fb : inertia_bodies()) {
            auto const M = w.M[fb];
            F[fb] +=
                move3dp(body[fb].I(move3dp(A[fb], rrev(M))), M) + body_bias_wrench(fb, w);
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
    // Christoffel-consistent factorization of the velocity-product forces, the one for
    // which Mdot - 2C is skew-symmetric (the passivity property a controller's stability
    // argument rests on). Per body, in the world,
    //
    //     C = sum_i J_i^T ( I_i Jdot_i + B_i(v_i) J_i )
    //     B(v) x = 1/2 ( [v, I x] - I [v, x] + [x, I v] )        ([a, b] = rcmt(a, b))
    //
    // with J_i's columns the world screws S_k of body i's ancestor coordinates and
    // Jdot_i's their rates [V_k, S_k] (a screw is fixed in its child frame). B + B^T is
    // Idot and B(v) v = [v, I v], the gyroscopic wrench, so C + C^T = Mdot and C q-dot
    // is the velocity-product part of the bias -- where nothing moves but the
    // coordinates: a DRIVEN joint or a prescribed frame adds a moving-base term to the
    // bias that C q-dot does not carry, while Mdot - 2C stays skew. Summed per subtree
    // as the recursive assembly sums M, O(n^2). Inertia3dp serves as the 6 x 6 map B.
    std::vector<value_t> coriolis_matrix()
    {
        auto const rc = dof_coords();
        size_t const n = rc.size();
        auto const w = world_forward_pass();
        size_t const nf = size();
        std::vector<twist3dp> S(n), Sd(n);
        for (size_t c = 0; c < n; ++c) {
            S[c] = move3dp(screw_of(rc[c]), w.M[rc[c].frame]);
            Sd[c] = rcmt(w.V[rc[c].frame], S[c]);
        }
        static twist3dp const basis[6] = {twist3dp{1.0, 0.0, 0.0, 0.0, 0.0, 0.0},
                                          twist3dp{0.0, 1.0, 0.0, 0.0, 0.0, 0.0},
                                          twist3dp{0.0, 0.0, 1.0, 0.0, 0.0, 0.0},
                                          twist3dp{0.0, 0.0, 0.0, 1.0, 0.0, 0.0},
                                          twist3dp{0.0, 0.0, 0.0, 0.0, 1.0, 0.0},
                                          twist3dp{0.0, 0.0, 0.0, 0.0, 0.0, 1.0}};
        std::vector<Inertia3dp<value_t>> Ic(nf), Bc(nf);
        for (size_t fb : inertia_bodies()) {
            Inertia3dp<value_t> Ib;
            add_world_inertia(Ib, fb, w.M[fb]);
            twist3dp const v = w.V[fb];
            bivec3dp const h = Ib(v);
            auto bv = Bc[fb].view();
            for (size_t cc = 0; cc < 6; ++cc) {
                twist3dp const& x = basis[cc];
                bivec3dp const b = 0.5 * (rcmt(v, Ib(x)) - Ib(rcmt(v, x)) + rcmt(x, h));
                bv[0, cc] += b.vx;
                bv[1, cc] += b.vy;
                bv[2, cc] += b.vz;
                bv[3, cc] += b.mx;
                bv[4, cc] += b.my;
                bv[5, cc] += b.mz;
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
        // the bodies in both j's and k's subtree are the deeper frame's: walk up from
        // each coordinate k, the deeper one is always k's own frame
        std::vector<value_t> C(n * n, 0.0);
        for (size_t k = 0; k < n; ++k) {
            size_t const fk = rc[k].frame;
            bivec3dp const Fk = Ic[fk](Sd[k]) + Bc[fk](S[k]);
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

  private:

    // Spatial (reciprocal / Klein) pairing of a velocity twist with a momentum / wrench
    // bivector -> scalar: the dimension-agnostic inertia-map quadratic form, with
    // <xi, I(xi)> == 2x the kinetic energy of a body moving with body twist xi. In PGA3DP
    // the pairing is the regressive product -rwdg(xi, mom) -- IDENTICAL in form to the 2D
    // dynamic_system2dp::spatial_dot (only the rwdg overload differs: BiVec3dp here,
    // Vec2dp/BiVec2dp there). This is the form that makes the mass matrix lift unchanged.
    static value_t spatial_dot(twist3dp const& xi, bivec3dp const& mom)
    {
        return -value_t(rwdg(xi, mom));
    }
    // ... and the scale the rounding of spatial_dot(S, I(S)) carries -- see the 2D twin:
    // |S|_1^2 times the sum of the inertia map's entries in absolute value
    static value_t inertia_form_gauge(twist3dp const& S, Inertia3dp<value_t> const& I)
    {
        value_t g = 0.0;
        for (size_t c = 0; c < 6; ++c) {
            twist3dp e{};
            if (c == 0) e.vx = 1.0;
            else if (c == 1) e.vy = 1.0;
            else if (c == 2) e.vz = 1.0;
            else if (c == 3) e.mx = 1.0;
            else if (c == 4) e.my = 1.0;
            else e.mz = 1.0;
            bivec3dp const w = I(e);
            g += std::abs(w.vx) + std::abs(w.vy) + std::abs(w.vz) + std::abs(w.mx) +
                 std::abs(w.my) + std::abs(w.mz);
        }
        value_t const s = std::abs(S.vx) + std::abs(S.vy) + std::abs(S.vz) +
                          std::abs(S.mx) + std::abs(S.my) + std::abs(S.mz);
        return s * s * g;
    }

    // the joint builders' preconditions (stated above add_helical_body), to a computed
    // point's or direction's rounding; what passes is used as given
    static void require_pivot(char const* builder, static_frame3dp const& f,
                              vec3dp const& pivot)
    {
        if (std::abs(pivot.w - value_t(1.0)) <= eps_congruent) return;
        throw std::invalid_argument(fmt::format(
            "dynamic_system3dp::{}: frame '{}': the pivot must be a unitized point "
            "(w = 1), got w = {}{}",
            builder, f.get_name(), pivot.w,
            std::abs(pivot.w) <= eps_congruent
                ? " (a direction: are pivot and axis exchanged?)"
                : ""));
    }
    static void require_unit_direction(char const* builder, static_frame3dp const& f,
                                       char const* what, vec3dp const& d)
    {
        if (!(std::abs(d.w) <= eps_congruent))
            throw std::invalid_argument(
                fmt::format("dynamic_system3dp::{}: frame '{}': the {} must have "
                            "w = 0 (a direction), got w = {}",
                            builder, f.get_name(), what, d.w));
        value_t const length = value_t(bulk_nrm(d));
        if (!(std::abs(length - value_t(1.0)) <= eps_congruent))
            throw std::invalid_argument(
                fmt::format("dynamic_system3dp::{}: frame '{}': the {} must have "
                            "unit length, got {}",
                            builder, f.get_name(), what, length));
    }

    // shared constructor for the 1-DOF screw joints (revolute / prismatic / helical): the
    // ONLY difference between them is the screw generator passed in.
    void add_screw_joint(static_frame3dp const& f, body3dp const& b, joint3dp type,
                         twist3dp const& screw_b, value_t q0, value_t qdot0,
                         size_t parent_idx)
    {
        add_frame(f, parent_idx);
        size_t const idx = size() - 1;
        body[idx] = b;
        joint_state3dp js;
        js.type = type;
        js.screw_b = screw_b;
        js.rest = rrev(step_pos_trafo(idx)); // body->parent motor at the rest pose
        js.phi = q0;
        js.omega = qdot0;
        joint[idx] = js;
        apply_joint_state(idx); // write q0/qdot0 into the base pose + twist
    }

    // shared constructor for the motor joints (cylindrical / spherical / planar): the
    // subspace is the list of body-frame screws; the configuration starts at the frame's
    // rest pose with zero rates (set_joint_rates / set_joint_motor to change either).
    void add_motor_joint(static_frame3dp const& f, body3dp const& b, joint3dp type,
                         std::vector<twist3dp> screws, size_t parent_idx)
    {
        add_frame(f, parent_idx);
        size_t const idx = size() - 1;
        body[idx] = b;
        joint_state3dp js;
        js.type = type;
        js.screws = std::move(screws);
        js.rate.assign(js.screws.size(), 0.0);
        js.M = rrev(step_pos_trafo(idx)); // body->parent motor at the rest pose
        joint[idx] = js;
        apply_joint_state(idx);
    }

    // body->parent motor at generalised coordinate q: M(q) = rest (x) rexp(1/2 q *
    // screw). The SAME exponential builds a rotation (revolute, screw = a line) or a
    // translation (prismatic, screw = an ideal line); the operators do not change.
    mvec3dp_e joint_motor(size_t idx, value_t q) const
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
            set_pose(idx, pose3dp_from_motor(js.M));
            twist3dp V{};
            for (size_t k = 0; k < js.screws.size(); ++k)
                V = V + js.rate[k] * js.screws[k];
            set_twist(idx, V);
            return;
        }
        if (js.type == joint3dp::free) return;   // a rigid frame (no mass): nothing to do
        auto const M = joint_motor(idx, js.phi); // body->parent motor at q
        set_pose(idx, pose3dp_from_motor(M));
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


    // --- generalised coordinates: the seam every solver walks -------------------------
    //
    // A coordinate is (frame, k): the k-th screw of that joint. For a 1-dof joint the
    // screw is screw_b and the rate omega; for a motor joint screws[k] and rate[k]. The
    // helpers below are the ONLY place the two families are told apart, so the assembly,
    // the Jacobians and the integrator are written once over coordinates.

    // body-frame screw of a coordinate
    twist3dp const& screw_of(coord c) const
    {
        auto const& js = joint[c.frame];
        return js.screws.empty() ? js.screw_b : js.screws[c.k];
    }
    // the same screw in the world (its column of the spatial Jacobian)
    twist3dp world_screw(coord c)
    {
        return move3dp(screw_of(c), get_pos_trafo(c.frame, 0));
    }

    value_t coord_rate(coord c) const
    {
        auto const& js = joint[c.frame];
        return js.screws.empty() ? js.omega : js.rate[c.k];
    }
    // set one coordinate's rate WITHOUT refreshing the kinematic state (callers refresh
    // the joint once all its coordinates are written)
    void set_coord_rate(coord c, value_t v)
    {
        auto& js = joint[c.frame];
        if (js.screws.empty()) js.omega = v;
        else js.rate[c.k] = v;
    }

    // coordinates of a body-frame twist in a motor joint's screw basis: the least-squares
    // solve of the 6 x k system S c = B (exact when B lies in the subspace, which every
    // twist the integrator produces does, the subspace being a subalgebra)
    std::vector<value_t> coords_in_screws(size_t idx, twist3dp const& B) const
    {
        auto const& S = joint[idx].screws;
        size_t const k = S.size();
        std::vector<value_t> A(6 * k), b{B.vx, B.vy, B.vz, B.mx, B.my, B.mz};
        for (size_t j = 0; j < k; ++j) {
            A[0 * k + j] = S[j].vx;
            A[1 * k + j] = S[j].vy;
            A[2 * k + j] = S[j].vz;
            A[3 * k + j] = S[j].mx;
            A[4 * k + j] = S[j].my;
            A[5 * k + j] = S[j].mz;
        }
        return hd::ga::minnorm_solve(A, b, k);
    }

    // The integrator state of the coordinates `rc`: u = [positions..., rates...] with
    // the positions of a 1-dof joint its q and of a motor joint the coordinates of the
    // generator B accumulated since the joint's motor M was last committed (they start
    // at 0 each step: M(t) = M (x) rexp(1/2 B)). read_state fills u from the joints,
    // write_state writes u back (poses + twists refreshed), state_rates gives du/dt for
    // given accelerations -- dq/dt = q-dot for a 1-dof joint, dB/dt = dexp^-1(B) Omega
    // (the free-body integrator's retraction, D0) for a motor joint -- and commit_state
    // folds the accumulated generator into M so the next step starts from B = 0. A
    // 1-dof-only system sees exactly the old [phi..., omega...] layout.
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
            if (rc[c].k + 1 == js.screws.size()) { // last coordinate of this joint
                twist3dp B{};
                for (size_t k = 0; k < js.screws.size(); ++k)
                    B = B + u[c - (js.screws.size() - 1) + k] * js.screws[k];
                auto const& Ms = stage_M_[rc[c].frame] = rgpr(js.M, rexp(0.5 * B));
                set_pose(rc[c].frame, pose3dp_from_motor(Ms));
                twist3dp V{};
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
            if (rc[c].k == 0) { // once per motor joint: the dexp^-1 correction
                size_t const K = js.screws.size();
                twist3dp B{}, Om{};
                for (size_t k = 0; k < K; ++k) {
                    B = B + u[c + k] * js.screws[k];
                    Om = Om + u[n + c + k] * js.screws[k];
                }
                twist3dp const c1 = rcmt(B, Om);
                twist3dp const Bdot = Om + 0.5 * c1 + (1.0 / 12.0) * rcmt(B, c1);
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
                twist3dp B{};
                for (size_t k = 0; k < js.screws.size(); ++k)
                    B = B + u[c - (js.screws.size() - 1) + k] * js.screws[k];
                js.M = rgpr(js.M, rexp(0.5 * B)); // re-anchor: B restarts at 0
                apply_joint_state(rc[c].frame);
            }
        }
        stage_M_.clear(); // the step is committed: joint_motor() is M again
        // a cylindrical spring's winding follows the committed motor
        for (auto& [fi, ms] : motor_springs_)
            if (joint[fi].type == joint3dp::cylindrical) ms.wind = motor_spring_twist(fi);
    }

    // the coordinates of the given joint frames, in dof_coords() order (a driven or rigid
    // frame contributes none)
    std::vector<coord> coords_of(std::vector<size_t> const& frames) const
    {
        std::vector<coord> out;
        for (auto const& c : dof_coords())
            if (std::find(frames.begin(), frames.end(), c.frame) != frames.end())
                out.push_back(c);
        return out;
    }

    // Move the coordinates `rc` by `delta` (a Newton / projection step): q += delta for a
    // 1-dof joint, M <- M (x) rexp(1/2 sum delta_k S_k) for a motor joint (the
    // retraction), poses refreshed.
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
                twist3dp B{};
                for (size_t k = 0; k < js.screws.size(); ++k)
                    B = B + delta[c - (js.screws.size() - 1) + k] * js.screws[k];
                js.M = rgpr(js.M, rexp(0.5 * B));
                apply_joint_state(rc[c].frame);
            }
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
    // `rc`, by virtual work over the bodies in the dimension-agnostic SPATIAL (screw)
    // form:
    //
    //   M[j][k] = sum_i  spatial_dot( S_j^body_i , I_i( S_k^body_i ) )      (mass matrix)
    //   RHS[j]  = sum_i [ m_i vcm_i(S_j).g  -  spatial_dot( S_j^body_i, F_bias_i ) ]
    //
    // over bodies i with joint j (and k) as ancestor. S_j = move3dp(screw_j,
    // M_{j->world}) is the world joint screw; S_j^body_i = move3dp(S_j, rrev(M_i))
    // transports it into body i's frame (where its inertia map I_i lives). The gravity
    // term is a pure cm force (m_i vcm_j.g, no torque about the cm). The body-frame BIAS
    // WRENCH at q-ddot = 0 is the full spatial Newton-Euler bias:
    //
    //   F_bias_i = I_i(A_bias_body_i) + rcmt(V_body_i, I_i(V_body_i))
    //
    // where V_body_i / A_bias_body_i are the world velocity / bias-acceleration twists
    // pulled into body i, and the second term is the se(3) gyroscopic (velocity-product)
    // wrench. This is the GENERAL form: for a single joint both the angular bias and the
    // gyroscopic projection onto its own screw vanish (ad-invariance: <X,[X,Y]> == 0), so
    // it reduces to the 2D translational result; for coupled NON-PARALLEL axes the
    // angular bias + gyroscopic terms are non-zero and required. Pre: the joint state
    // (phi, omega) is already applied.
    //
    // SIDE EFFECT: as the recursive assembly's, the bias pass zeroes the chain's relative
    // accel twists (rel_atwist).
    std::pair<std::vector<value_t>, std::vector<value_t>>
    assemble_mass_bias_direct(std::vector<coord> const& rc,
                              bool with_joint_torques = true)
    {
        size_t const n = rc.size();

        // velocity-product (bias) pass: zero the relative accel twists so the world accel
        // queries return only the q-ddot-independent (Coriolis/gyroscopic) bias part.
        for (size_t c = 0; c < n; ++c)
            set_accel_twist(rc[c].frame, twist3dp{});

        // World screws of the dof coordinates (the n unknowns).
        std::vector<twist3dp> S(n);
        for (size_t c = 0; c < n; ++c)
            S[c] = world_screw(rc[c]);

        // Inertia-bearing bodies of the articulated chain: the dof joints AND the
        // kinematically DRIVEN joints. A driven joint is a MOVING BASE -- its body
        // inertia still loads its ancestor dof joints (mass matrix) and its prescribed
        // velocity feeds their Newton-Euler bias, so a spinning driven rotor produces the
        // gyroscopic / clamped dynamics (Omega-ddot = 0). Omitting driven bodies here
        // would silently drop their inertia (and, if a driven joint carries the only
        // inertia below a dof joint, make the mass matrix singular). Its relative
        // acceleration is zero (constant rate, apply_driven_joints), so the bias is pure
        // velocity-product.
        std::vector<size_t> bl = dof_joints(); // each dynamic joint's body once
        for (auto const& [idx, d] : driven_)
            bl.push_back(idx);
        size_t const nb = bl.size();

        std::vector<vec3dp> cm(nb);      // body cm in world
        std::vector<mvec3dp_e> Minv(nb); // world -> body i motor
        std::vector<twist3dp> Fbias(nb); // body-frame spatial bias wrench
        std::vector<value_t> mass(nb);
        for (size_t i = 0; i < nb; ++i) {
            size_t const fb = bl[i];
            auto const M = get_pos_trafo(fb, 0);
            cm[i] = move3dp(O_3dp, M);
            Minv[i] = rrev(M);
            mass[i] = body[fb].mass;
            // body-frame velocity / bias-acceleration twists + the spatial bias wrench
            twist3dp const Vb = move3dp(twist_world(fb), Minv[i]);
            twist3dp const Ab = move3dp(accel_twist_world(fb), Minv[i]); // rel_atwist = 0
            auto const& I = body[fb].I;
            Fbias[i] = I(Ab) + rcmt(Vb, I(Vb)); // I*A_bias + gyroscopic V x* (I V)
        }

        std::vector<value_t> Mmat(n * n, 0.0), RHS(n, 0.0);
        for (size_t j = 0; j < n; ++j) {
            for (size_t i = 0; i < nb; ++i) { // contribution of body i to coordinate j
                if (!is_ancestor(rc[j].frame, bl[i])) continue;
                vec3dp const vj = velocity_field(S[j], cm[i]); // cm velocity, unit rate j
                twist3dp const xj = move3dp(S[j], Minv[i]);    // joint-j screw in body i
                RHS[j] += mass[i] * (vj.x * grav.x + vj.y * grav.y + vj.z * grav.z) -
                          spatial_dot(xj, Fbias[i]);
                auto const& I = body[bl[i]].I; // inertia about body i's cm (body frame)
                for (size_t k = 0; k < n; ++k) {
                    if (!is_ancestor(rc[k].frame, bl[i])) continue;
                    twist3dp const xk = move3dp(S[k], Minv[i]);
                    Mmat[j * n + k] += spatial_dot(xj, I(xk));
                }
            }
        }

        add_generalized_forces(rc, S, Mmat, RHS, with_joint_torques);
        return {std::move(Mmat), std::move(RHS)};
    }

    // The terms BOTH assemblies add after the inertial ones -- the reflected inertia on
    // the diagonal, the joints' springs, dampers and stops, the actuator torques, and
    // every external wrench (applied, grounded springs, extra_wrenches) projected onto
    // the world screws S of the coordinates `rc` -- shared so the direct and the
    // recursive assembly cannot drift apart in anything but the inertial sums.
    void add_generalized_forces(std::vector<coord> const& rc,
                                std::vector<twist3dp> const& S,
                                std::vector<value_t>& Mmat, std::vector<value_t>& RHS,
                                bool with_joint_torques)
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
        std::vector<value_t> theta; // a motor joint's spring coordinates, ...
        size_t theta_of = size();   // ... and the frame they were computed for
        // linear spring/damper generalised forces on each joint coordinate (additive,
        // diagonal in joint space): tau_j += -k_j (q_j - q0_j) - c_j q-dot_j. Zero unless
        // a spring/damper was attached via set_joint_spring_damper.
        for (size_t j = 0; j < n; ++j) {
            auto const& js = joint[rc[j].frame];
            if (!js.screws.empty()) {
                // a motor joint's spring acts on its coordinates theta (computed once
                // per joint)
                auto const it = motor_springs_.find(rc[j].frame);
                if (it == motor_springs_.end()) continue;
                if (theta_of != rc[j].frame) {
                    theta = motor_spring_coords(rc[j].frame);
                    theta_of = rc[j].frame;
                }
                RHS[j] +=
                    -it->second.k * theta[rc[j].k] - it->second.c * js.rate[rc[j].k];
                continue;
            }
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
    std::vector<std::pair<size_t, bivec3dp>> frame_wrenches()
    {
        std::vector<std::pair<size_t, bivec3dp>> out;
        for (auto const& [fi, fn] : wrench_)
            if (fn) out.emplace_back(fi, fn(*this, time_));
        // grounded spatial springs/dampers: for each spring on frame fi, the live world
        // attachment point P and its velocity v_P give the restoring force F (world-axis
        // anisotropic stiffness + isotropic damping); the force line wdg(P, F) is the
        // wrench
        for (auto const& [fi, sps] : springs_) {
            auto const M = get_pos_trafo(fi, 0);
            twist3dp const Vw = twist_world(fi); // world velocity twist of frame fi
            for (auto const& sp : sps) {
                vec3dp const P = unitize(move3dp(sp.anchor_b, M)); // world point (w = 1)
                vec3dp const v = velocity_field(Vw, P);            // world point velocity
                vec3dp const F{-sp.k.x * (P.x - sp.p0_world.x) - sp.c * v.x,
                               -sp.k.y * (P.y - sp.p0_world.y) - sp.c * v.y,
                               -sp.k.z * (P.z - sp.p0_world.z) - sp.c * v.z, 0.0};
                out.emplace_back(fi, wdg(P, F));
            }
        }
        // application-specific external wrenches contributed by a subclass (e.g. a
        // contact/penalty force model). Empty in the generic base.
        for (auto const& fw : extra_wrenches())
            out.push_back(fw);
        return out;
    }

    // THE RECURSIVE ASSEMBLY (O(n) bias, O(n^2) mass matrix; Featherstone's composite
    // rigid body algorithm and the backward pass of the recursive Newton-Euler
    // algorithm), the same {M, RHS} as assemble_mass_bias_direct to rounding. The
    // observation both rest on: body i contributes to coordinate j exactly when j's frame
    // is on i's path to the root, i.e. when i lies in the SUBTREE of j's frame. So per
    // frame
    //
    //     I_c(f) = sum of the world inertia maps of the bodies in f's subtree
    //     F_c(f) = sum of their world wrenches: gravity wdg(c_i, m_i g) minus the
    //              velocity-product (bias) wrench carried to the world
    //
    // accumulated once from the leaves up (a frame's parent always has the smaller
    // index), and then
    //
    //     M[j][k] = <S_j, I_c(f) S_k>      f the DEEPER of j's and k's frames, when one
    //                                      is an ancestor of the other; 0 otherwise
    //     RHS[j]  = <S_j, F_c(frame j)>
    //
    // with <.,.> the reciprocal pairing spatial_dot, which a common motion of both
    // arguments leaves unchanged -- that invariance is what lets every sum be taken in
    // the world instead of each body's frame. A body's world inertia map is materialised
    // as its 6x6 on the bivector basis: column c = move(I(move(e_c, M^-1)), M). The
    // inertia-bearing bodies are the same as the direct assembly's (dof and driven
    // joints: the moving base); the terms after the inertial sums are shared
    // (add_generalized_forces).
    //
    // SIDE EFFECT: this runs the bias pass, zeroing the chain's relative accel twists
    // (rel_atwist) so the world accel queries return only the q-ddot-independent part.
    //
    // Split out of forward_dynamics() as the reuse seam for the closed-loop layer
    // (ga_pga3dp_ops_constraints.hpp): the constrained KKT solver assembles on top of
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
            set_accel_twist(rc[c].frame, twist3dp{});

        size_t const nf = size();
        auto const wp = world_forward_pass();
        auto const& Mw = wp.M;
        auto const& Vw = wp.V;
        auto const& Aw = wp.A;
        std::vector<twist3dp> S(n);
        for (size_t c = 0; c < n; ++c)
            S[c] = move3dp(screw_of(rc[c]), Mw[rc[c].frame]);

        std::vector<Inertia3dp<value_t>> Ic(nf);
        std::vector<bivec3dp> Fc(nf, bivec3dp{});
        for (size_t fb : inertia_bodies()) {
            auto const M = Mw[fb];
            auto const Minv = rrev(M);
            auto const& I = body[fb].I;
            add_world_inertia(Ic[fb], fb, M);
            // gravity at the centre of mass, and the bias wrench carried to the world
            twist3dp const Vb = move3dp(Vw[fb], Minv);
            twist3dp const Ab = move3dp(Aw[fb], Minv);
            bivec3dp const Fbias = I(Ab) + rcmt(Vb, I(Vb));
            vec3dp const cm = move3dp(O_3dp, M);
            value_t const m = body[fb].mass;
            Fc[fb] += wdg(cm, vec3dp{m * grav.x, m * grav.y, m * grav.z, 0.0}) -
                      move3dp(Fbias, M);
        }
        // leaves up: a frame's parent always carries the smaller index
        for (size_t f = nf; f-- > 1;) {
            size_t const p = parent(f);
            if (p == f) continue;
            Ic[p] += Ic[f];
            Fc[p] += Fc[f];
        }

        // the mass matrix by the composite rigid body algorithm: for each coordinate k,
        // F = I_c(frame k) S_k once, then up k's ancestors -- the coordinates on a
        // frame above give both symmetric entries, those on k's own frame one each
        auto const fc = group_by_frame(rc, nf);
        std::vector<value_t> Mmat(n * n, 0.0), RHS(n, 0.0);
        for (size_t k = 0; k < n; ++k) {
            size_t const fk = rc[k].frame;
            bivec3dp const F = Ic[fk](S[k]);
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

    // ONE FORWARD PASS, parents first: every frame's world motor M, velocity V and
    // acceleration A by world_VA's own update -- which, called per body, walks to the
    // root and back each time (O(depth^2) per body) -- plus c, the part of A a frame adds
    // over its parent's that its own coordinates' accelerations do not carry (with the
    // dof frames' relative accel twists zeroed, as the assemblies do, A is the bias):
    //
    //     A_f = A_parent + zetadot_f + [V_f, zeta_f] (+ S_f q-ddot_f)
    //
    // Roots contribute nothing (V = A = c = 0).
    struct world_pass {
        std::vector<mvec3dp_e> M;
        std::vector<twist3dp> V, A, c;
    };
    world_pass world_forward_pass() const
    {
        size_t const nf = size();
        world_pass w{std::vector<mvec3dp_e>(nf), std::vector<twist3dp>(nf, twist3dp{}),
                     std::vector<twist3dp>(nf, twist3dp{}),
                     std::vector<twist3dp>(nf, twist3dp{})};
        for (size_t f = 0; f < nf; ++f) {
            size_t const p = parent(f);
            if (p == f) { // a root contributes nothing
                w.M[f] = get_pos_trafo(f, 0);
                continue;
            }
            w.M[f] = rgpr(w.M[p], rrev(step_pos_trafo(f)));
            twist3dp const zeta = move3dp(relative_twist(f), w.M[f]);
            twist3dp const zetadot = move3dp(relative_accel_twist(f), w.M[f]);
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

    // the inertia-bearing bodies: the dof joints' frames AND the driven joints' (a
    // driven joint is a moving base -- see the direct assembly's comment)
    std::vector<size_t> inertia_bodies() const
    {
        std::vector<size_t> bl = dof_joints();
        for (auto const& [idx, d] : driven_)
            bl.push_back(idx);
        return bl;
    }

    // add body fb's inertia map, carried to the world by its motor M, onto Iw: the 6x6
    // on the bivector basis, column c = move(I(move(e_c, M^-1)), M)
    void add_world_inertia(Inertia3dp<value_t>& Iw, size_t fb, mvec3dp_e const& M) const
    {
        static twist3dp const basis[6] = {twist3dp{1.0, 0.0, 0.0, 0.0, 0.0, 0.0},
                                          twist3dp{0.0, 1.0, 0.0, 0.0, 0.0, 0.0},
                                          twist3dp{0.0, 0.0, 1.0, 0.0, 0.0, 0.0},
                                          twist3dp{0.0, 0.0, 0.0, 1.0, 0.0, 0.0},
                                          twist3dp{0.0, 0.0, 0.0, 0.0, 1.0, 0.0},
                                          twist3dp{0.0, 0.0, 0.0, 0.0, 0.0, 1.0}};
        auto const Minv = rrev(M);
        auto const& I = body[fb].I;
        auto v = Iw.view();
        for (size_t c = 0; c < 6; ++c) {
            bivec3dp const w = move3dp(I(move3dp(basis[c], Minv)), M);
            v[0, c] += w.vx;
            v[1, c] += w.vy;
            v[2, c] += w.vz;
            v[3, c] += w.mx;
            v[4, c] += w.my;
            v[5, c] += w.mz;
        }
    }

    // body fb's wrench equation in the world is f = I_w A + p: p is the velocity-product
    // (gyroscopic) wrench [V_b, I V_b] carried to the world minus gravity at the centre
    // of mass
    bivec3dp body_bias_wrench(size_t fb, world_pass const& w) const
    {
        auto const M = w.M[fb];
        auto const& I = body[fb].I;
        twist3dp const Vb = move3dp(w.V[fb], rrev(M));
        vec3dp const cm = move3dp(O_3dp, M);
        value_t const m = body[fb].mass;
        return move3dp(rcmt(Vb, I(Vb)), M) -
               wdg(cm, vec3dp{m * grav.x, m * grav.y, m * grav.z, 0.0});
    }

    // JOINT-SPACE FORWARD DYNAMICS by THE ARTICULATED-BODY ALGORITHM (Featherstone,
    // O(n)): the joint accelerations of the dof coordinates rc solving
    // M q-ddot = RHS + tau, without forming M -- behind the RK4 / ABM2 step,
    // joint_accelerations() and sync_accelerations() (until 2026-10-01 it solved the
    // assembled M by LU, which the gate still uses as the reference; level at 6
    // coordinates, 24x slower at 192, and the larger residual at every size). From the
    // leaves up, each frame's ARTICULATED inertia I^A and bias wrench p^A (the wrench its
    // subtree needs at zero acceleration of the frame), with U = I^A S over the frame's
    // own coordinates and Q their springs, stops and torques,
    //
    //     D   = S^T U + armature,          u   = Q - S^T p^A
    //     I^a = I^A - U D^-1 U^T,          p^a = p^A + I^a c + U D^-1 u
    //
    // handed to the parent (a frame without coordinates hands on I^A and p^A + I^A c);
    // then from the root down
    //
    //     q-ddot_f = D^-1 (u - U^T (A_parent + c_f)),   A_f = A_parent + c_f + S q-ddot
    //
    // S^T X is the reciprocal pairing spatial_dot, D is k x k for a frame with k
    // coordinates (a motor joint's screws together). Each body starts with I^A = its
    // world inertia and p^A = body_bias_wrench minus the frame wrenches, so the result is
    // the assembly's M^-1 (RHS + tau) to rounding. Same bias-pass side effect. A
    // coordinate whose D vanishes moves no inertia and the open chain is singular:
    // refused with the cause rather than answered with a meaningless acceleration
    // (closed loops do not pass through here -- their constraint rows may make such a
    // joint determinate).
    std::vector<value_t> forward_dynamics(std::vector<coord> const& rc)
    {
        size_t const n = rc.size();
        for (size_t c = 0; c < n; ++c)
            set_accel_twist(rc[c].frame, twist3dp{});
        auto const w = world_forward_pass();
        size_t const nf = size();
        auto const fc = group_by_frame(rc, nf);
        std::vector<twist3dp> S(n);
        for (size_t c = 0; c < n; ++c)
            S[c] = move3dp(screw_of(rc[c]), w.M[rc[c].frame]);
        std::vector<value_t> Q(n, 0.0);
        add_joint_forces(rc, Q, /*with_joint_torques=*/true);

        std::vector<Inertia3dp<value_t>> IA(nf);
        std::vector<bivec3dp> pA(nf, bivec3dp{});
        for (size_t fb : inertia_bodies()) {
            add_world_inertia(IA[fb], fb, w.M[fb]);
            pA[fb] += body_bias_wrench(fb, w);
        }
        for (auto const& [fi, W] : frame_wrenches())
            pA[fi] -= W;

        static twist3dp const basis[6] = {twist3dp{1.0, 0.0, 0.0, 0.0, 0.0, 0.0},
                                          twist3dp{0.0, 1.0, 0.0, 0.0, 0.0, 0.0},
                                          twist3dp{0.0, 0.0, 1.0, 0.0, 0.0, 0.0},
                                          twist3dp{0.0, 0.0, 0.0, 1.0, 0.0, 0.0},
                                          twist3dp{0.0, 0.0, 0.0, 0.0, 1.0, 0.0},
                                          twist3dp{0.0, 0.0, 0.0, 0.0, 0.0, 1.0}};
        // per frame: its coordinates' U = I^A S, W_a = sum_b D^-1_ab U_b, D^-1 and u, in
        // fixed storage (k <= 6) -- the recursion allocates nothing for a frame whose
        // joint has one coordinate, and inverts its D by one division
        struct art {
            std::array<bivec3dp, 6> U{};
            std::array<bivec3dp, 6> W{};
            std::array<value_t, 36> Dinv{};
            std::array<value_t, 6> u{};
        };
        std::vector<art> ar(nf);
        for (size_t f = nf; f-- > 0;) {
            size_t const p = parent(f);
            auto const cs = fc.of(f);
            size_t const k = cs.size();
            Inertia3dp<value_t> Ia = IA[f];
            bivec3dp pa = pA[f];
            if (k > 0) {
                auto& ra = ar[f];
                std::array<value_t, 36> D{};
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
                            std::string("dynamic_system3dp: joint '") +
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
                    bivec3dp Wa = bivec3dp{};
                    for (size_t b = 0; b < k; ++b)
                        Wa += ra.Dinv[a * k + b] * ra.U[b];
                    ra.W[a] = Wa;
                }
                // I^a = I^A - sum_a U_a <., W_a>, column by column on the twist basis
                auto v = Ia.view();
                for (size_t cc = 0; cc < 6; ++cc) {
                    bivec3dp d = bivec3dp{};
                    for (size_t a = 0; a < k; ++a)
                        d += spatial_dot(basis[cc], ra.W[a]) * ra.U[a];
                    v[0, cc] -= d.vx;
                    v[1, cc] -= d.vy;
                    v[2, cc] -= d.vz;
                    v[3, cc] -= d.mx;
                    v[4, cc] -= d.my;
                    v[5, cc] -= d.mz;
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

        std::vector<twist3dp> A(nf, twist3dp{});
        std::vector<value_t> qdd(n, 0.0);
        for (size_t f = 0; f < nf; ++f) {
            size_t const p = parent(f);
            twist3dp a = ((p == f) ? twist3dp{} : A[p]) + w.c[f];
            auto const cs = fc.of(f);
            size_t const k = cs.size();
            if (k > 0) {
                auto const& ra = ar[f];
                std::array<value_t, 6> rr{};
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

    // Integrate the coupled coordinates `rc` over dt via the shared rk4_step (or ABM2).
    // The state is u = [positions..., rates...] (read_state): for a 1-dof joint (q,
    // q-dot), for a motor joint (the generator coordinates since the last commit, the
    // rates); the derivative is (q-dot, q-ddot) resp. (dexp^-1(B) Omega, q-ddot)
    // (state_rates), recomputed each sub-step by writing u into the joints, refreshing
    // the poses + twists, and solving the coupled forward dynamics. After the step the
    // motor joints' generators are folded into their motors (commit_state), so a
    // floating base is integrated exactly as the standalone free-body integrator did --
    // fourth order on the group -- while sharing the mass matrix with the joints it
    // carries. (ABM2's derivative history spans the re-anchoring; for motor joints that
    // costs it its second order only in the dexp^-1 terms, which are O(dt).)
    void coupled_step(std::vector<coord> const& rc, value_t dt)
    {
        size_t const n = rc.size();
        size_t const dim = 2 * n; // state = [positions..., rates...]
        std::vector<value_t> u_mem;
        read_state(rc, u_mem);
        stage_M_.clear(); // (a step that threw may have left a stage behind)

        // shared derivative f(t, u) -> du for both integrators: prescribe the moving base
        // and write u into the joints at the (sub-)step time, then solve the coupled
        // forward dynamics. Setting time_ here threads the sub-step time into any
        // time-varying applied wrench / driven joint; coupled_step restores time_ to t0
        // on exit, and step() advances it by dt.
        auto f = [&](value_t t, std::vector<value_t> const& u, std::vector<value_t>& du) {
            time_ = t;
            apply_driven_joints();
            write_state(rc, u);
            auto const qdd = forward_dynamics(rc);
            state_rates(rc, u, qdd, du);
        };

        value_t const t0 = time_;
        if (integ_ == integrator_kind::abm2) {
            if (!abm_ || abm_->dim() != dim) abm_.emplace(dim); // (re)size the history
            abm_->step(f, u_mem, t0, dt);
        }
        else {
            rk4_integrator(dim).step(f, u_mem, t0, dt); // wraps the canonical rk4_step
        }

        time_ = t0;              // restore the clock (step() advances it by dt)
        commit_state(rc, u_mem); // integrated state -> joints + kinematic layers
    }
};

/////////////////////////////////////////////////////////////////////////////////////////
// SMALL OSCILLATIONS about a state of a dynamic_system3dp: the linearized equation of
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
// coordinate joint is perturbed by set_joint, a MOTOR joint in the integrator's own
// chart, M0 (x) rexp(1/2 h S_k) with S_k its k-th body-frame screw: its coordinates are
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
// not seen: closed_loop_system3dp holds its spanning tree as a dynamic_system3dp
// (system()), and handed that tree, these functions return the TREE's matrices and
// modes, the closures ignored.
/////////////////////////////////////////////////////////////////////////////////////////

// The central-difference steps of linearize(): `h` on every dof coordinate and on its
// rate, in the coordinate's own units; `h_coord`, when not empty, one step per dof
// coordinate (dof_coords() order) in its place; linearize() and modal_analysis() default
// them.
struct linearize_options3dp {
    value_t h{1.0e-6};
    std::vector<value_t> h_coord{};
};

// The linearized equation of motion M dq'' + (D + G) dq' + (K + N) dq = 0 about a state:
// n dof coordinates, the matrices n x n row-major, q_dd0 the accelerations at the state
// (zero at an equilibrium).
struct linearization3dp {
    size_t n{0};
    std::vector<value_t> q_dd0;
    std::vector<value_t> M, D, G, K, N;
};

// The normal modes about an equilibrium: omega_sq ascending and signed, `shapes` n x n
// row-major with column k the shape of omega_sq[k] in joint coordinates, M-orthonormal
// (shapes^T M shapes = Id); M and K the matrices solved, q_dd0 the accelerations at the
// state, asymmetry = |N|_F / |K|_F (Frobenius norms).
struct modes3dp {
    size_t n{0};
    std::vector<value_t> omega_sq;
    std::vector<value_t> shapes;
    std::vector<value_t> M, K;
    std::vector<value_t> q_dd0;
    value_t asymmetry{0.0};
};

inline linearization3dp linearize(dynamic_system3dp& sys,
                                  linearize_options3dp const& options = {})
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
    std::vector<pose3dp> pose(nf);
    std::vector<twist3dp> vel(nf), acc(nf);
    for (size_t f = 0; f < nf; ++f) {
        pose[f] = sys.frame(f).get_pose();
        vel[f] = sys.relative_twist(f);
        acc[f] = sys.relative_accel_twist(f);
    }
    struct joint_start {
        value_t phi{0.0}, omega{0.0};
        mvec3dp_e M;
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

    linearization3dp lin;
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
inline modes3dp modal_analysis(dynamic_system3dp& sys,
                               linearize_options3dp const& options = {})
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
    modes3dp md;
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

// value_t convenience aliases (inertia3dp, ...) live in ga_usr_types_mechanics.hpp, next
// to the other mechanics convenience types.
