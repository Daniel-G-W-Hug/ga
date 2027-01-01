#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// this is a convenience header to include all required headers consistently

/////////////////////////////////////////////////////////////////////////////////////////
// provide data types for representing PGA in 2D and 3D
// e.g. scalar, vector, bivector, etc.
// and corresponding operations
/////////////////////////////////////////////////////////////////////////////////////////

// types used for PGA (provided as templated types):
//
// Scalar2dp<T>, Vec2dp<T>, BiVec2dp<T>, PScalar2dp<T>, MVec2dp_E<T>, MVec2dp_U<T>,
// MVec2dp<T> Scalar3dp<T>, Vec3dp<T>, BiVec3dp<T>, TriVec3dp<T>, PScalar3dp<T>,
// MVec3dp_E<T>, MVec3dp_U<T>, MVec3dp<T> DualNum2dp<T>, DualNum3dp<T>

// types used for PGA (provided as user types based on value_t for convenience):
//
// scalar2dp, vec2dp, bivec2dp, pscalar2dp, mvec2dp_e, mvec2dp
// scalar3dp, vec3dp, bivec3dp, trivec3dp, pscalar3dp, mvec3dp_e, mvec3dp_u, mvec3dp

// commonly used GA stuff is in namespace hd::ga
#include "ga_value_t.hpp" // default type for scalar, vector & bivector components
                          // switch value_t between float/double here, if needed!

// for user convenience
#include "ga_usr_consts.hpp"    // user constants
#include "ga_usr_types.hpp"     // consistent user types
#include "ga_usr_utilities.hpp" // helper functions

// PGA-specific operations are in namespace hd::ga::pga
#include "pga/ga_pga2dp_ops.hpp" // include all pga operations for 2dp
#include "pga/ga_pga3dp_ops.hpp" // include all pga operations for 3dp

// PGA mechanics operations (inertia, rigid body dynamics)
#include "pga/ga_pga2dp_ops_mechanics.hpp" // mechanics operations for 2dp
#include "pga/ga_pga3dp_ops_mechanics.hpp" // mechanics operations for 3dp

// PGA closed-loop / parallel-mechanism operations (loop-closure constraints), an additive
// layer composed on top of the open-chain mechanics tier (open-loop users need not
// include it)
#include "pga/ga_pga2dp_ops_constraints.hpp" // closed-loop operations for 2dp
#include "pga/ga_pga3dp_ops_constraints.hpp" // closed-loop operations for 3dp

#include "pga/ga_pga2dp_ops_contact.hpp" // unilateral ground contact for 2dp (events on the loop layer)
#include "pga/ga_pga3dp_ops_contact.hpp" // unilateral ground contact for 3dp

// mechanics convenience aliases (after the mechanics ops headers they depend on)
#include "ga_usr_types_mechanics.hpp" // inertia2dp / inertia3dp (value_t-based)

// geodetic coordinates on a reference ellipsoid (after the pga3dp ops it builds on)
#include "ga_usr_geodesics.hpp" // ellipsoid, geo_pos, ECEF <-> ENU

// magnetostatics in 2D and 3D: fields in ega, wrenches in pga (after both)
#include "ga_usr_magnetostatics.hpp" // line currents, segments, dipoles, stress, wrench

// frames and fits: the motor of a frame, the motor fitted to point pairs (after both)
#include "ga_usr_frames.hpp" // get_motor_from_frame, fit_motor

// smooth motions through given poses, in the plane and in space
#include "ga_usr_motion_curves.hpp" // motion_curve2dp, motion_curve3dp
#include "ga_usr_motion_laws.hpp"   // time_law, turning, shifting, compose, motion_path

// linear maps carried to every grade: projective maps, homographies, their inverses
#include "ga_usr_linear_maps.hpp"

// satellite orbits: elements, the earth's rotation, ground tracks, the KS propagator
#include "ga_usr_orbits.hpp"

// fmt-support is defined outside of other namespaces
#include "detail/ga_fmt_support.hpp" // printing support (fmt library)
