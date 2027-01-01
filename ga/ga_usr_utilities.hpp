#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm> // std::clamp, std::max, std::min (adaptive step controller)
#include <array>     // std::array (rk4_step vector overload)
#include <cmath>     // std::cos, std::sin
#include <limits>    // std::numeric_limits (detail::min_step_divisor)
#include <mdspan>    // std::mdspan, std::dextents (used by rk4_step)
#include <numbers>   // math constants like pi
#include <stdexcept> // std::invalid_argument
#include <utility>   // std::pair, std::move (rk4_step vector overload)
#include <vector>    // std::vector (rk4_step vector overload)

#include "detail/ga_dop853_tableau.hpp"
#include "detail/type_t/ga_scalar_t.hpp"
#include "ga_value_t.hpp"

// Bring std::mdspan / std::dextents into the global namespace so that
// existing call sites (`mdspan<...> u(...)`) keep compiling unchanged
// after the Kokkos-fallback shim was removed.
using std::dextents;
using std::mdspan;

namespace hd::ga {

using std::numbers::pi; // make pi available for users

// conversion between degrees and radians [360° = 2*pi rad]
constexpr value_t deg2rad(value_t value) { return value / 180.0 * pi; }
constexpr value_t rad2deg(value_t value) { return value * 180.0 / pi; }

// conversion between revolutions per minute [rpm] and radians per second [rad/s = radps]
constexpr value_t rpm2radps(value_t value) { return value * 2.0 * pi / 60.0; };
constexpr value_t radps2rpm(value_t value) { return value * 60.0 / (2.0 * pi); };

// conversion between revolutions per second (rps) = Hertz [1 rps = 1 Hz = 1 1/s^(-1)] and
// radians per second [rad/s = radps]
constexpr value_t Hz2radps(value_t value) { return value * 2.0 * pi; };
constexpr value_t radps2Hz(value_t value) { return value / (2.0 * pi); };

namespace detail {

// the smallest step the bounds below divide by, so that dt == 0 cannot divide by zero:
// 1e-300 in double; in float, where 1e-300 underflows to zero and the guard would be
// void, the smallest normal float instead
inline constexpr value_t min_step_divisor =
    std::max(value_t(1.0e-300), std::numeric_limits<value_t>::min());

} // namespace detail

// WHICH INERTIA `I` IS, when the spring sits on a joint (it is not obvious, and it is
// not a norm of anything). The pga physics carries a body's inertia as the MAP
// Inertia{2,3}dp -- 3x3 in the plane, 6x6 in space -- taking a body twist to a body
// momentum. The scalar wanted here is the GENERALISED inertia of the one coordinate the
// spring acts on, which is that map's quadratic form evaluated on the joint's own unit
// screw and summed over every body the joint carries:
//
//     I_j = sum_bodies <S_j, I_body(S_j)>  =  mass_matrix()[j*n + j]
//
// -- the diagonal entry of the joint-space mass matrix, and equivalently TWICE the
// kinetic energy of everything below the joint when that coordinate moves at unit rate.
// Three consequences worth knowing, each measured rather than argued:
//
//   - it is NOT a norm of the inertia map, and the two differ by the PARALLEL-AXIS
//     term the joint's own screw brings in. Measured on a 2 kg plate pivoted at one
//     end, I_j = 0.2406: in 3D the map's trace is identically 0 (its blocks are
//     off-diagonal) and its Frobenius norm 3.465; in 3x3 the trace is 0.0606, the
//     body's polar moment about its OWN origin, short by exactly the m d^2 = 0.18 the
//     offset pivot adds. A map is a property of the BODY; I_j is a property of the
//     body seen THROUGH a particular joint.
//   - ITS UNITS FOLLOW THE COORDINATE, because the screws differ: kg m^2 for a revolute
//     joint, whose q is an angle (a point mass m at distance d gives m d^2), and plain
//     kg for a prismatic one, whose q is a distance (a point mass m gives m).
//   - it is CONFIGURATION-DEPENDENT -- the screws move with the pose -- so it is a
//     snapshot, not a constant of the model. Sizing a damper once, at the pose the
//     mechanism is built in, is the usual and adequate thing; where the inertia varies
//     a lot over the joint's travel, size it at the pose where it is SMALLEST, since
//     that is where c dt / I is largest.
//
// Critical damping of a 1-dof spring-inertia pair: the c at which k and I return
// without overshoot and without crawling, c = 2 sqrt(k I). Written out because this
// project has paid three times for a damper sized on the wrong inertia -- a joint's
// damper belongs to the LINK IT STOPS, not to the chain hanging below it, and scaling
// one joint's damper by the mass below gave a small link six times critical, whose rate
// then grew 2.45x per millisecond until the solve went singular. Under-damping is the
// safe side of this number; over-damping is not, because an explicit integrator's
// stability bound is c dt / I (~2.8 for RK4), which a large c reaches long before the
// physics complains.
inline value_t critical_damping(value_t k, value_t I)
{
    return 2.0 * std::sqrt(std::max(value_t(0.0), k) * std::max(value_t(0.0), I));
}

// The largest stiffness an EXPLICIT integrator can carry for an inertia I at step dt,
// when the damper that goes with it is critical. Rearranging c = 2 sqrt(k I) gives
//
//     c dt / I = 2 dt sqrt(k / I)      ==>      k = I (ratio / (2 dt))^2
//
// so the admissible k falls with the inertia and with the SQUARE of the step. `ratio` is
// the stability margin to spend, well under the scheme's own bound (~2.8 for RK4);
// leaving it at 1 keeps a factor of ~3 in hand.
//
// The number this makes visible is the one that keeps being missed: a light link admits
// a far softer spring than a heavy one at the same step, and the admissible stiffness
// falls in PROPORTION to the inertia. So a chain whose links differ by one or two orders
// of magnitude in inertia cannot carry a single stiffness across all of them -- chosen
// for the heaviest, the lightest link's damper passes the integrator's limit while the
// physics it is modelling still looks perfectly reasonable.
inline value_t max_explicit_stiffness(value_t I, value_t dt, value_t ratio = 1.0)
{
    value_t const r = ratio / (2.0 * std::max(dt, detail::min_step_divisor));
    return std::max(value_t(0.0), I) * r * r;
}

// THE VIABILITY (braking) BOUND: the largest acceleration a coordinate may be
// COMMANDED over a step dt and still be able to stop before a wall `distance` ahead,
// given that it can decelerate at a_max. With the rate it would then carry limited to
// what that distance can still absorb,
//
//     v_allow = sqrt(2 a_max * distance)        and       a_bound = (v_allow - rate)/dt
//
// so a coordinate far from its wall is unconstrained, one approaching fast is held
// back, and one already past it (distance <= 0) may only decelerate. The bound is
// SIGNED and one-sided: it caps the acceleration TOWARDS the wall, and the opposite
// direction is free.
//
// This is the viability condition, not the one-step form `(limit - q)/dt` that some
// controllers use: the one-step form only asks whether the NEXT step overshoots, so it
// permits a rate the coordinate can no longer shed and the wall is passed a few steps
// later regardless. The square root is what makes the difference, and it is the whole
// content of the bound.
//
// It says nothing about whether the acceleration is ACHIEVABLE -- that is the actuator's
// question, and belongs to whatever bounds the actuation.
inline value_t stopping_accel_bound(value_t distance, value_t rate, value_t a_max,
                                    value_t dt)
{
    value_t const d = std::max(value_t(0), distance);
    value_t const v_allow = std::sqrt(2.0 * std::max(value_t(0), a_max) * d);
    return (v_allow - rate) / std::max(dt, detail::min_step_divisor);
}

// step functions mapping x to the range [0.0, 1.0] (e.g. for blending/easing):
// each normalizes x over [low_x, high_x], clamps to [0.0, 1.0] and applies its shape
//
// With low_x == high_x all three are a jump: 0 below, 1 from there on.
//
namespace detail {

// x normalized and clamped; at equal ends the quotient would be 0/0 on the jump itself
constexpr value_t step_ramp(value_t low_x, value_t high_x, value_t x)
{
    if (low_x == high_x) return (x < low_x) ? value_t(0.0) : value_t(1.0);
    return std::clamp((x - low_x) / (high_x - low_x), value_t(0.0), value_t(1.0));
}

} // namespace detail

//                  0.                               for x < low_x
// linear_step(x) = (x - low_x)/(high_x - low_x)     for low_x <= x <= high_x
//                  1.                               for x > high_x
//
constexpr value_t linear_step(value_t low_x, value_t high_x, value_t x)
{
    return detail::step_ramp(low_x, high_x, x);
}

//                  0.                for x < low_x
// smooth_step(x) = 3*x^2 - 2*x^3     for low_x <= x <= high_x
//                  1.                for x > high_x
//
// origin: 3rd order polynomial with df/dx = 0 at low_x and high_x
//
constexpr value_t smooth_step(value_t low_x, value_t high_x, value_t x)
{
    value_t const t = detail::step_ramp(low_x, high_x, x);
    return t * t * (3.0 - 2.0 * t);
}

//                    0.                          for x < low_x
// smoother_step(x) = 6*x^5 - 15*x^4 + 10*x^3     for low_x <= x <= high_x
//                    1.                          for x > high_x
//
// origin: 5th order polynomial with df/dx = 0 and d²f/dx² = 0 at low_x and high_x
//
constexpr value_t smoother_step(value_t low_x, value_t high_x, value_t x)
{
    value_t const t = detail::step_ramp(low_x, high_x, x);
    return t * t * t * (t * (t * 6.0 - 15.0) + 10.0);
}

// sign function for floating point types
// returns +1.0 for value >= 0.0 and -1.0 for value < 0.0
// HINT: this is intentionally NOT the typical signum function
//       which returns 0.0 for value == 0.0 (that one is signum() below);
//       use sign() where a sign factor must never vanish
template <typename T>
    requires(numeric_type<T>)
constexpr T sign(T value)
{
    if (value >= 0.0) {
        return 1.0;
    }
    return -1.0;
}

// sign function overload for Scalar_t types
template <typename T, typename Tag>
    requires(numeric_type<T>)
constexpr T sign(Scalar_t<T, Tag> s)
{
    return sign(T(s));
}

// signum function for floating point types (the classical three-valued one)
// returns +1.0 for value > 0.0, 0.0 for value == 0.0 and -1.0 for value < 0.0
// HINT: use this where zero is a case of its own, e.g. to classify a signed
//       squared quantity as positive, zero or negative; use sign() above when a
//       sign factor is required that never becomes zero
template <typename T>
    requires(numeric_type<T>)
constexpr T signum(T value)
{
    if (value > 0.0) {
        return 1.0;
    }
    if (value < 0.0) {
        return -1.0;
    }
    return 0.0;
}

// signum function overload for Scalar_t types
template <typename T, typename Tag>
    requires(numeric_type<T>)
constexpr T signum(Scalar_t<T, Tag> s)
{
    return signum(T(s));
}

// Templates for is_even and is_odd work with any integer type
template <typename T>
    requires(std::is_integral_v<T>) // is_even: argument must be an integral type
bool is_even(T arg)
{
    return arg % 2 == 0;
}

template <typename T>
    requires(std::is_integral_v<T>) // is_odd: argument must be an integral type
bool is_odd(T arg)
{
    return arg % 2 != 0;
}

template <typename T>
    requires(numeric_type<T>)
class CosSin {

  public:

    // ctor
    CosSin() = delete; // always require an argument for initialization
    CosSin(T const& x) : m_c(std::cos(x)), m_s(std::sin(x)) {}

    // simple getter (no setter, this must be done via the ctor)
    T const& c() const { return m_c; }
    T const& s() const { return m_s; }

  private:

    T m_c;
    T m_s;
};

class discrete_range {
  public:

    discrete_range(double min, double max, size_t steps) :
        m_min(min), m_max(max), m_steps(steps), m_delta((m_max - m_min) / m_steps)
    {
        if (max < min)
            throw std::invalid_argument("discrete_range: requires min <= max.");
    }

    double min() const { return m_min; }
    double max() const { return m_max; }
    double delta() const { return m_delta; }
    size_t steps() const { return m_steps; }

  private:

    // user input in ctor
    double m_min;
    double m_max;
    size_t m_steps;

    // computed value
    double m_delta;
};

////////////////////////////////////////////////////////////////////////////////
// RK4 Integration (Runge-Kutta 4-step method of 4th order)
//
// Solves: du/dt = rhs(t, u(t)), u(t0) = u0
//
// with:
//  k1 = rhs(t_i       , u_i)             for Pred. 1: Euler forward to t+0.5*dt
//  k2 = rhs(t_i + dt/2, u_i + dt/2*k1)   for Corr. 1: Euler backward to t+0.5*dt
//  k3 = rhs(t_i + dt/2, u_i + dt/2*k2)   for Pred. 2: Midpoint rule to t+dt
//  k4 = rhs(t_i + dt  , u_i + dt*k3)     for Corr. 2: Simpson rule to t+dt
//
// u_i+1 = u_i + dt/6*(k1 + 2*k2 + 2*k3 + k4)
//
// The template parameter VecType supports any GA vector type (vec2d, vec2dp,
// vec3d, vec3dp, etc.) allowing physics simulations in different algebras.
//
// Both functions count the stages from 1 to 4, as k1 ... k4 above:
//
//     for (size_t s = 1; s <= 4; ++s) {
//         // ... set rhs from rk4_get_time(t, dt, s) and the current u
//         rk4_step(u, uh, rhs, dt, s);
//     }
//
// and throw for any other number: a loop from 0 to 3 would leave out the last stage and
// integrate with 2nd order, which the result does not show.
////////////////////////////////////////////////////////////////////////////////

// The time at which the right-hand side of stage rk_step is taken
// rk_step: 1 -> t_i, 2 or 3 -> t_i + dt/2, 4 -> t_i + dt
inline value_t rk4_get_time(value_t ti, value_t dt, size_t rk_step)
{
    switch (rk_step) {
        case 1:
            return ti;
        case 2:
            [[fallthrough]];
        case 3:
            return ti + dt / 2.0;
        case 4:
            return ti + dt;
        default:
            throw std::invalid_argument(
                "hd::ga::rk4_get_time: rk_step out of range (1 <= rk_step <= 4).");
    }
}

// RK4 integration step - templatized to support any GA vector type
// Parameters:
//   u   - state vector (modified in place)
//   uh  - helper storage (2 x n array for intermediate values)
//   rhs - right-hand side values (computed externally based on current state)
//   dt  - time step size
//   rk_step - RK sub-step (1, 2, 3, or 4)
template <typename VecType>
void rk4_step(std::mdspan<VecType, std::dextents<size_t, 1>> u,
              std::mdspan<VecType, std::dextents<size_t, 2>> uh,
              std::mdspan<VecType const, std::dextents<size_t, 1>> rhs, value_t const dt,
              size_t rk_step)
{

    if (rk_step < 1 || rk_step > 4)
        throw std::invalid_argument("rk4_step requires argument: 1 <= rk_step <= 4.");
    if (uh.extent(0) < 2 || uh.extent(1) != u.extent(0) || rhs.extent(0) != u.extent(0))
        throw std::invalid_argument("rk4_step: requires u[n], uh[2, n] and rhs[n].");

    value_t const rk1 = 1.0 / 6.0 * dt;
    value_t const rk2 = 1.0 / 3.0 * dt;
    value_t const rk3 = 1.0 / 2.0 * dt;
    value_t const rk4 = dt;

    size_t const n = u.extent(0);

    switch (rk_step) {
        case 1: // predictor 1: Euler forward to t + 0.5*dt
            for (size_t i = 0; i < n; ++i) {
                uh[0, i] = u[i];
            }
            for (size_t i = 0; i < n; ++i) {
                u[i] = uh[0, i] + rk3 * rhs[i];
                uh[1, i] = rk1 * rhs[i];
            }
            break;

        case 2: // corrector 1: Euler backward to t + 0.5*dt
            for (size_t i = 0; i < n; ++i) {
                u[i] = uh[0, i] + rk3 * rhs[i];
                uh[1, i] += rk2 * rhs[i];
            }
            break;

        case 3: // predictor 2: midpoint rule to t + dt
            for (size_t i = 0; i < n; ++i) {
                u[i] = uh[0, i] + rk4 * rhs[i];
                uh[1, i] += rk2 * rhs[i];
            }
            break;

        case 4: // corrector 2: Simpson rule to t + dt
            for (size_t i = 0; i < n; ++i) {
                u[i] = uh[0, i] + uh[1, i] + rk1 * rhs[i];
            }
            break;
    }
}


////////////////////////////////////////////////////////////////////////////////
// rk4_step — std::vector overload (Python-bindable companion to the mdspan
// version above).
//
// Same algorithm and identical numerical results as the mdspan version;
// the differences are purely API ergonomics:
//
//   - Inputs (u, uh) are taken by value and the updated state is returned
//     as `std::pair<u, uh>`. In C++ this is essentially zero-cost via move
//     semantics + NRVO; from Python it matches the natural pattern
//     `u, uh = rk4_step(u, uh, rhs, dt, rk_step)` (nanobind has no caster
//     for std::mdspan, so the original signature is unreachable from
//     Python — see ga_py/README.md).
//
//   - `uh` is shaped as `std::array<std::vector<VecType>, 2>` mirroring the
//     `[2 x n]` layout of the mdspan version. From Python this surfaces as
//     a 2-tuple of lists.
//
// Use the mdspan overload for in-place hot loops in C++; use this overload
// when calling from Python or when a value-style API reads cleaner.
////////////////////////////////////////////////////////////////////////////////

template <typename VecType>
std::pair<std::vector<VecType>, std::array<std::vector<VecType>, 2>>
rk4_step(std::vector<VecType> u, std::array<std::vector<VecType>, 2> uh,
         std::vector<VecType> const& rhs, value_t const dt, size_t rk_step)
{
    if (rk_step < 1 || rk_step > 4) {
        throw std::invalid_argument("rk4_step requires argument: 1 <= rk_step <= 4.");
    }
    size_t const n = u.size();
    if (uh[0].size() != n || uh[1].size() != n || rhs.size() != n) {
        throw std::invalid_argument(
            "rk4_step: u, uh[0], uh[1] and rhs must all have the same length.");
    }

    value_t const rk1 = 1.0 / 6.0 * dt;
    value_t const rk2 = 1.0 / 3.0 * dt;
    value_t const rk3 = 1.0 / 2.0 * dt;
    value_t const rk4 = dt;

    switch (rk_step) {
        case 1: // predictor 1: Euler forward to t + 0.5*dt
            for (size_t i = 0; i < n; ++i) {
                uh[0][i] = u[i];
            }
            for (size_t i = 0; i < n; ++i) {
                u[i] = uh[0][i] + rk3 * rhs[i];
                uh[1][i] = rk1 * rhs[i];
            }
            break;

        case 2: // corrector 1: Euler backward to t + 0.5*dt
            for (size_t i = 0; i < n; ++i) {
                u[i] = uh[0][i] + rk3 * rhs[i];
                uh[1][i] += rk2 * rhs[i];
            }
            break;

        case 3: // predictor 2: midpoint rule to t + dt
            for (size_t i = 0; i < n; ++i) {
                u[i] = uh[0][i] + rk4 * rhs[i];
                uh[1][i] += rk2 * rhs[i];
            }
            break;

        case 4: // corrector 2: Simpson rule to t + dt
            for (size_t i = 0; i < n; ++i) {
                u[i] = uh[0][i] + uh[1][i] + rk1 * rhs[i];
            }
            break;
    }

    return {std::move(u), std::move(uh)};
}

////////////////////////////////////////////////////////////////////////////////
// Uniform ODE integrators with a callable right-hand side
//
// Both classes integrate  du/dt = f(t, u)  for a flat state std::vector<value_t> via a
// single  step(f, u, t, dt) -> t + dt  call that advances `u` in place. `f` is any
// callable
//
//     void f(value_t t, std::vector<value_t> const& u, std::vector<value_t>& dudt)
//
// writing the derivative into the provided buffer (no allocation in the hot loop). The
// uniform interface lets a caller swap integrators and benchmark them head to head; it is
// also the seam dynamic_system uses to select RK4 vs the multistep method.
//
// rk4_integrator wraps the canonical substage-based rk4_step (above) -- it is NOT a
// second RK4 implementation -- so the classic 4th-order, 4-evaluations-per-step method
// stays the single source of truth.
////////////////////////////////////////////////////////////////////////////////
class rk4_integrator {

  public:

    explicit rk4_integrator(size_t n) : uh_(2 * n), rhs_(n) {}

    // advance u from t to t + dt in place (4 rhs evaluations); returns t + dt.
    template <typename RHS>
    value_t step(RHS&& f, std::vector<value_t>& u, value_t t, value_t dt)
    {
        size_t const n = u.size();
        auto us = std::mdspan<value_t, std::dextents<size_t, 1>>(u.data(), n);
        auto uhs = std::mdspan<value_t, std::dextents<size_t, 2>>(uh_.data(), 2, n);
        auto rs = std::mdspan<value_t const, std::dextents<size_t, 1>>(rhs_.data(), n);
        for (size_t s = 1; s <= 4; ++s) {
            // rhs at the current substage state, evaluated at the substage time
            f(rk4_get_time(t, dt, s), u, rhs_);
            rk4_step(us, uhs, rs, dt, s);
        }
        return t + dt;
    }

  private:

    std::vector<value_t> uh_;  // [2 x n] RK4 scratch (flattened)
    std::vector<value_t> rhs_; // per-substage derivative buffer
};

////////////////////////////////////////////////////////////////////////////////
// Adams-Bashforth-Moulton 2nd-order predictor-corrector, fixed step (PECE)
//
//   Predict  (Adams-Bashforth 2):  u_p     = u_n + dt (3/2 f_n - 1/2 f_{n-1})
//   Evaluate                       f_p     = f(t_{n+1}, u_p)
//   Correct  (Adams-Moulton 2):    u_{n+1} = u_n + dt (1/2 f_p + 1/2 f_n)
//   Evaluate                       f_{n+1} = f(t_{n+1}, u_{n+1})   [reused as f_n next
//   step]
//
// A linear MULTISTEP method: 2 rhs evaluations per step (vs RK4's 4) but 2nd order (vs
// RK4's 4th), keeping one past derivative f_{n-1}. The first step self-starts with one
// RK4 step (reusing rk4_integrator). This is the fixed-dt baseline; an adaptive-dt
// variant layers the predictor-corrector difference as a local error estimate on top of
// the same formulas.
////////////////////////////////////////////////////////////////////////////////
class abm2_integrator {

  public:

    explicit abm2_integrator(size_t n) : rk4_(n), f_n_(n), f_nm1_(n), u_p_(n), f_p_(n) {}

    // advance u from t to t + dt in place (2 rhs evaluations after self-start); returns
    // t + dt. The first call self-starts with a single RK4 step.
    template <typename RHS>
    value_t step(RHS&& f, std::vector<value_t>& u, value_t t, value_t dt)
    {
        size_t const n = u.size();
        if (!started_) {
            f(t, u, f_nm1_);        // f_0, kept as f_{n-1} for the next step
            rk4_.step(f, u, t, dt); // self-start: u_0 -> u_1 via the canonical RK4
            f(t + dt, u, f_n_);     // f_1
            started_ = true;
            return t + dt;
        }
        for (size_t i = 0; i < n; ++i) // P: Adams-Bashforth 2 predictor
            u_p_[i] = u[i] + dt * (1.5 * f_n_[i] - 0.5 * f_nm1_[i]);
        f(t + dt, u_p_, f_p_);         // E
        for (size_t i = 0; i < n; ++i) // C: Adams-Moulton 2 (trapezoidal) corrector
            u[i] += dt * (0.5 * f_p_[i] + 0.5 * f_n_[i]);
        f_nm1_.swap(f_n_);  // f_{n-1} <- f_n
        f(t + dt, u, f_n_); // E: f_{n+1}, reused as f_n on the next step
        return t + dt;
    }

    void reset() { started_ = false; } // restart the multistep history
    size_t dim() const { return f_n_.size(); }

  private:

    rk4_integrator rk4_; // self-start for the first step
    bool started_{false};
    std::vector<value_t> f_n_, f_nm1_; // f(t_n, u_n), f(t_{n-1}, u_{n-1})
    std::vector<value_t> u_p_, f_p_;   // predictor state + its derivative
};

////////////////////////////////////////////////////////////////////////////////
// Adams-Bashforth-Moulton 2nd-order with ADAPTIVE (variable) step size
//
// Same predictor-corrector as abm2_integrator, but the step is chosen automatically from
// a LOCAL ERROR ESTIMATE -- the Milne device: the difference between the (explicit)
// predictor and the (implicit) corrector estimates the local truncation error,
//
//     err ~ (1/6) |u_corrector - u_predictor|.
//
// Because the steps are non-uniform, the predictor uses the VARIABLE-step
// Adams-Bashforth-2 coefficients with r = h_n / h_{n-1}:
//
//     u_p = u_n + h_n [ (1 + r/2) f_n - (r/2) f_{n-1} ]    (-> 3/2, -1/2 when r = 1),
//
// while the trapezoidal corrector  u_{n+1} = u_n + (h_n/2)(f_p + f_n)  is step-ratio
// invariant. The scaled error (per-component  atol + rtol*|u|, infinity norm) drives a
// standard step controller  h_new = h * clamp(0.9 * err^(-1/3), ...); a step with err > 1
// is rejected and retried smaller. First step self-starts with RK4.
//
// NOTE: this is an EXPLICIT method -- adaptivity gives error control + efficiency on
// problems with VARYING dynamics, it is NOT a stiff-system remedy (a stiff problem forces
// the step to the stability limit regardless). For stiffness use an implicit method.
////////////////////////////////////////////////////////////////////////////////
class abm2_adaptive_integrator {

  public:

    explicit abm2_adaptive_integrator(size_t n, value_t dt_min = 1.0e-12,
                                      value_t dt_max = 1.0e30) :
        rk4_(n), f_n_(n), f_nm1_(n), u_p_(n), u_c_(n), f_tmp_(n), dt_min_(dt_min),
        dt_max_(dt_max)
    {
    }

    // Take one ACCEPTED adaptive step from t; u is updated in place. `dt` is in/out: the
    // step to attempt on entry, the suggested next step on exit. atol/rtol set the
    // per-component tolerance. Internally rejects + retries with a smaller step until err
    // <= 1 (or dt_min). Returns t + (accepted step).
    template <typename RHS>
    value_t step(RHS&& f, std::vector<value_t>& u, value_t t, value_t& dt, value_t atol,
                 value_t rtol)
    {
        size_t const n = u.size();
        if (!started_) {
            f(t, u, f_nm1_);        // f_0
            rk4_.step(f, u, t, dt); // self-start u_0 -> u_1 (fixed dt)
            f(t + dt, u, f_n_);     // f_1
            h_prev_ = dt;
            last_dt_ = dt;
            started_ = true;
            ++accepted_;
            return t + dt;
        }
        for (;;) {
            value_t const r = dt / h_prev_;
            for (size_t i = 0; i < n; ++i) // variable-step AB2 predictor
                u_p_[i] = u[i] + dt * ((1.0 + 0.5 * r) * f_n_[i] - 0.5 * r * f_nm1_[i]);
            f(t + dt, u_p_, f_tmp_);       // E (f at predictor)
            for (size_t i = 0; i < n; ++i) // trapezoidal corrector (ratio-invariant)
                u_c_[i] = u[i] + 0.5 * dt * (f_tmp_[i] + f_n_[i]);

            value_t err = 0.0; // scaled local error estimate (Milne 1/6), infinity norm
            for (size_t i = 0; i < n; ++i) {
                value_t const sc =
                    atol + rtol * std::max(std::abs(u[i]), std::abs(u_c_[i]));
                err = std::max(err, std::abs(u_c_[i] - u_p_[i]) / (value_t(6.0) * sc));
            }

            if (err <= 1.0 || dt <= dt_min_ * (1.0 + 1.0e-9)) { // accept
                for (size_t i = 0; i < n; ++i)
                    u[i] = u_c_[i];
                f(t + dt, u, f_tmp_); // f_{n+1}, reused as f_n next step
                f_nm1_.swap(f_n_);
                f_n_.swap(f_tmp_);
                h_prev_ = dt;
                last_dt_ = dt;
                value_t const t_new = t + dt;
                value_t const fac =
                    (err > 0.0) ? 0.9 * std::pow(1.0 / err, 1.0 / 3.0) : 5.0;
                dt = std::clamp(dt * std::clamp(fac, value_t(0.2), value_t(5.0)), dt_min_,
                                dt_max_);
                ++accepted_;
                return t_new;
            }
            ++rejected_; // reject: shrink and retry
            value_t const fac = 0.9 * std::pow(1.0 / err, 1.0 / 3.0);
            dt = std::max(dt * std::clamp(fac, value_t(0.1), value_t(1.0)), dt_min_);
        }
    }

    // Integrate from t0 to t_end starting with dt0; the final step is clamped to land
    // exactly on t_end. Returns t_end. accepted()/rejected()/last_dt() report the run.
    template <typename RHS>
    value_t integrate(RHS&& f, std::vector<value_t>& u, value_t t0, value_t t_end,
                      value_t dt0, value_t atol, value_t rtol)
    {
        value_t t = t0, dt = dt0;
        while (t < t_end - 1.0e-12 * std::max(value_t(1.0), std::abs(t_end))) {
            value_t dt_io = std::min(dt, t_end - t); // clamp to land on t_end
            t = step(f, u, t, dt_io, atol, rtol);
            dt = dt_io;
        }
        return t;
    }

    void reset()
    {
        started_ = false;
        accepted_ = rejected_ = 0;
    }
    size_t accepted() const { return accepted_; }
    size_t rejected() const { return rejected_; }
    value_t last_dt() const { return last_dt_; }

  private:

    rk4_integrator rk4_; // self-start for the first step
    bool started_{false};
    std::vector<value_t> f_n_, f_nm1_;       // f(t_n, u_n), f(t_{n-1}, u_{n-1})
    std::vector<value_t> u_p_, u_c_, f_tmp_; // predictor / corrector / scratch derivative
    value_t h_prev_{0.0};                    // last accepted step (for the step ratio r)
    value_t last_dt_{0.0};                   // last accepted step (diagnostic)
    value_t dt_min_, dt_max_;
    size_t accepted_{0}, rejected_{0};
};

////////////////////////////////////////////////////////////////////////////////
// Dormand-Prince 8(5,3) with step control (DOP853)
//
// The explicit Runge-Kutta method of order 8 of Dormand and Prince with Hairer's step
// control (Hairer, Norsett, Wanner, "Solving Ordinary Differential Equations I", sec.
// II.10, and Hairer's dop853.f; the tableau in detail/ga_dop853_tableau.hpp), with the
// interface of abm2_adaptive_integrator: step(f, u, t, dt, atol, rtol) takes one
// ACCEPTED step, advances u in place and returns the new time; dt is in/out, the step to
// attempt on entry and the suggested next one on exit. 12 stages per step; the last
// evaluation of an accepted step is the first stage of the next (FSAL), so an accepted
// step costs 12 evaluations and a rejected one 11.
//
// The error estimate is dop853.f's combination of a 5th- and a 3rd-order estimate,
//
//     err = |h| s5 / sqrt(n (s5 + 0.01 s3)),   s_k = sum_i (e_k,i / sc_i)^2,
//
//     sc_i = atol_i + rtol max(|u_i|, |u_new_i|),
//
// which falls like h^8; a step is accepted when err <= 1. The step control is dop853.f's
// default: h_new = h / clamp(err^(1/8) / 0.9, 1/6, 1/0.333), and no increase right after
// a rejection. atol is a scalar or one value per component: the components of a state
// can differ by orders of magnitude (an orbit's time against its position).
//
// Beyond dop853.f:
//
// - COMPENSATED SUMMATION: the update u + h sum_j b_j k_j of every component, and the
//   time t + h, are summed with Kahan's compensation. A long run adds small increments to
//   large values, and an increment that repeats rounds the same way every step: summed
//   plainly the rounding grows linearly with the number of steps, compensated it stays at
//   the last digit (test case "dop853_integrator: the compensated update"). A build with
//   -ffast-math may remove the compensation, which is algebraically zero.
// - The first stage is reused only while the state is the one the last step left: when
//   the caller changed u or t in between (a manoeuvre, a reset), it is evaluated anew and
//   the compensation cleared, instead of reusing a stale derivative.
//
// With dt <= 0 on entry the first step is estimated from the problem (dop853.f's HINIT,
// one extra evaluation). A step that shrinks below the resolution of t (0.1 |h| <=
// machine epsilon |t|, dop853.f's test) throws std::runtime_error: the problem is
// singular there, or the right-hand side returned a non-finite value. Forward in t only.
//
// step_fixed(f, u, t, dt) takes one step of exactly dt without control (12 evaluations),
// for landing on a prescribed time; its overload with atol, rtol and err_out also reports
// the error norm the step would have had (computed only when asked).
////////////////////////////////////////////////////////////////////////////////
class dop853_integrator {

  public:

    explicit dop853_integrator(size_t n,
                               value_t dt_max = std::numeric_limits<value_t>::max()) :
        n_(n), bk_(n), yt_(n), yn_(n), c_(n), u_last_(n), dt_max_(dt_max)
    {
        for (auto& k : k_)
            k.resize(n);
        if (!(dt_max > value_t(0.0)))
            throw std::invalid_argument("dop853_integrator: dt_max must be positive");
    }

    // one ACCEPTED step from t (see above); returns the new time
    template <typename RHS>
    value_t step(RHS&& f, std::vector<value_t>& u, value_t t, value_t& dt, value_t atol,
                 value_t rtol)
    {
        check_tolerances(atol, rtol);
        return step_impl(f, u, t, dt, [atol](size_t) { return atol; }, rtol);
    }

    // the same with one absolute tolerance per component
    template <typename RHS>
    value_t step(RHS&& f, std::vector<value_t>& u, value_t t, value_t& dt,
                 std::vector<value_t> const& atol, value_t rtol)
    {
        check_tolerances(atol, rtol);
        return step_impl(f, u, t, dt, [&atol](size_t i) { return atol[i]; }, rtol);
    }

    // one step of exactly dt, no error control; returns t + dt
    template <typename RHS>
    value_t step_fixed(RHS&& f, std::vector<value_t>& u, value_t t, value_t dt)
    {
        if (!(dt > value_t(0.0)))
            throw std::invalid_argument("dop853_integrator: step_fixed needs dt > 0");
        first_stage(f, u, t);
        stages(f, u, t, dt);
        return accept(f, u, t, dt);
    }

    // the same, reporting the error norm the step would have had in *err_out
    template <typename RHS>
    value_t step_fixed(RHS&& f, std::vector<value_t>& u, value_t t, value_t dt,
                       value_t atol, value_t rtol, value_t* err_out = nullptr)
    {
        if (!(dt > value_t(0.0)))
            throw std::invalid_argument("dop853_integrator: step_fixed needs dt > 0");
        check_tolerances(atol, rtol);
        first_stage(f, u, t);
        stages(f, u, t, dt);
        if (err_out) *err_out = error(u, dt, [atol](size_t) { return atol; }, rtol);
        return accept(f, u, t, dt);
    }

    // Integrate from t0 to t_end starting with dt0 (<= 0: estimated); the last step is
    // shortened to land exactly on t_end. Returns t_end.
    template <typename RHS>
    value_t integrate(RHS&& f, std::vector<value_t>& u, value_t t0, value_t t_end,
                      value_t dt0, value_t atol, value_t rtol)
    {
        check_tolerances(atol, rtol);
        return integrate_impl(
            f, u, t0, t_end, dt0, [atol](size_t) { return atol; }, rtol);
    }

    template <typename RHS>
    value_t integrate(RHS&& f, std::vector<value_t>& u, value_t t0, value_t t_end,
                      value_t dt0, std::vector<value_t> const& atol, value_t rtol)
    {
        check_tolerances(atol, rtol);
        return integrate_impl(
            f, u, t0, t_end, dt0, [&atol](size_t i) { return atol[i]; }, rtol);
    }

    // forget the first stage, the compensation and the counters. Needed when f itself
    // changes at the same u and t (a force switched on): step() cannot notice that and
    // would start with the old f's derivative
    void reset()
    {
        fsal_ = false;
        std::fill(c_.begin(), c_.end(), value_t(0.0));
        t_lo_ = value_t(0.0);
        accepted_ = rejected_ = evaluations_ = 0;
    }

    size_t accepted() const { return accepted_; }
    size_t rejected() const { return rejected_; }
    size_t evaluations() const { return evaluations_; }
    value_t last_dt() const { return last_dt_; }

  private:

    // the tableau in value_t (a float build converts the 30-digit literals once, here)
    static constexpr value_t A(int i, int j)
    {
        return value_t(detail::dop853::dp8_a[i][j]);
    }
    static constexpr value_t B(int i) { return value_t(detail::dop853::dp8_b[i]); }
    static constexpr value_t C(int i) { return value_t(detail::dop853::dp8_c[i]); }
    static constexpr value_t ER(int i) { return value_t(detail::dop853::dp8_er[i]); }

    void check_tolerances(value_t atol, value_t rtol) const
    {
        if (!(rtol >= value_t(0.0)) || !(atol >= value_t(0.0)))
            throw std::invalid_argument(
                "dop853_integrator: atol and rtol must not be negative");
        if (!(rtol > value_t(0.0)) && !(atol > value_t(0.0)))
            throw std::invalid_argument(
                "dop853_integrator: atol and rtol must not both be zero");
    }

    void check_tolerances(std::vector<value_t> const& atol, value_t rtol) const
    {
        if (atol.size() != n_)
            throw std::invalid_argument("dop853_integrator: atol must have one value "
                                        "per component of the state");
        if (!(rtol >= value_t(0.0)))
            throw std::invalid_argument("dop853_integrator: rtol must not be negative");
        for (value_t const a : atol)
            if (!(a >= value_t(0.0)) || (!(a > value_t(0.0)) && !(rtol > value_t(0.0))))
                throw std::invalid_argument("dop853_integrator: each atol must be "
                                            "positive, or not negative with rtol > 0");
    }

    template <typename RHS>
    void eval(RHS& f, value_t t, std::vector<value_t> const& y, std::vector<value_t>& k)
    {
        f(t, y, k);
        ++evaluations_;
    }

    // the first stage f(t, u): reused from the last accepted step while u and t are the
    // ones it left, evaluated anew (and the compensation cleared) otherwise
    template <typename RHS>
    void first_stage(RHS& f, std::vector<value_t> const& u, value_t t)
    {
        if (u.size() != n_)
            throw std::invalid_argument(
                "dop853_integrator: the state's size is not the one it was built for");
        if (fsal_ && t == t_last_ && u == u_last_) return;
        eval(f, t, u, k_[0]);
        std::fill(c_.begin(), c_.end(), value_t(0.0));
        t_lo_ = value_t(0.0);
        u_last_ = u;
        t_last_ = t;
        fsal_ = true;
    }

    // the stages 1..11 and the 8th-order solution yn_ (bk_ = sum_j b_j k_j); the sums are
    // written out over the nonzero coefficients only, as in dop853.f
    template <typename RHS>
    void stages(RHS& f, std::vector<value_t> const& u, value_t t, value_t h)
    {
        auto const& k = k_;
        for (size_t i = 0; i < n_; ++i)
            yt_[i] = u[i] + h * (A(1, 0) * k[0][i]);
        eval(f, t + C(1) * h, yt_, k_[1]);
        for (size_t i = 0; i < n_; ++i)
            yt_[i] = u[i] + h * (A(2, 0) * k[0][i] + A(2, 1) * k[1][i]);
        eval(f, t + C(2) * h, yt_, k_[2]);
        for (size_t i = 0; i < n_; ++i)
            yt_[i] = u[i] + h * (A(3, 0) * k[0][i] + A(3, 2) * k[2][i]);
        eval(f, t + C(3) * h, yt_, k_[3]);
        for (size_t i = 0; i < n_; ++i)
            yt_[i] =
                u[i] + h * (A(4, 0) * k[0][i] + A(4, 2) * k[2][i] + A(4, 3) * k[3][i]);
        eval(f, t + C(4) * h, yt_, k_[4]);
        for (size_t i = 0; i < n_; ++i)
            yt_[i] =
                u[i] + h * (A(5, 0) * k[0][i] + A(5, 3) * k[3][i] + A(5, 4) * k[4][i]);
        eval(f, t + C(5) * h, yt_, k_[5]);
        for (size_t i = 0; i < n_; ++i)
            yt_[i] = u[i] + h * (A(6, 0) * k[0][i] + A(6, 3) * k[3][i] +
                                 A(6, 4) * k[4][i] + A(6, 5) * k[5][i]);
        eval(f, t + C(6) * h, yt_, k_[6]);
        for (size_t i = 0; i < n_; ++i)
            yt_[i] =
                u[i] + h * (A(7, 0) * k[0][i] + A(7, 3) * k[3][i] + A(7, 4) * k[4][i] +
                            A(7, 5) * k[5][i] + A(7, 6) * k[6][i]);
        eval(f, t + C(7) * h, yt_, k_[7]);
        for (size_t i = 0; i < n_; ++i)
            yt_[i] =
                u[i] + h * (A(8, 0) * k[0][i] + A(8, 3) * k[3][i] + A(8, 4) * k[4][i] +
                            A(8, 5) * k[5][i] + A(8, 6) * k[6][i] + A(8, 7) * k[7][i]);
        eval(f, t + C(8) * h, yt_, k_[8]);
        for (size_t i = 0; i < n_; ++i)
            yt_[i] =
                u[i] + h * (A(9, 0) * k[0][i] + A(9, 3) * k[3][i] + A(9, 4) * k[4][i] +
                            A(9, 5) * k[5][i] + A(9, 6) * k[6][i] + A(9, 7) * k[7][i] +
                            A(9, 8) * k[8][i]);
        eval(f, t + C(9) * h, yt_, k_[9]);
        for (size_t i = 0; i < n_; ++i)
            yt_[i] =
                u[i] + h * (A(10, 0) * k[0][i] + A(10, 3) * k[3][i] + A(10, 4) * k[4][i] +
                            A(10, 5) * k[5][i] + A(10, 6) * k[6][i] + A(10, 7) * k[7][i] +
                            A(10, 8) * k[8][i] + A(10, 9) * k[9][i]);
        eval(f, t + C(10) * h, yt_, k_[10]);
        for (size_t i = 0; i < n_; ++i)
            yt_[i] = u[i] +
                     h * (A(11, 0) * k[0][i] + A(11, 3) * k[3][i] + A(11, 4) * k[4][i] +
                          A(11, 5) * k[5][i] + A(11, 6) * k[6][i] + A(11, 7) * k[7][i] +
                          A(11, 8) * k[8][i] + A(11, 9) * k[9][i] + A(11, 10) * k[10][i]);
        eval(f, t + C(11) * h, yt_, k_[11]);
        for (size_t i = 0; i < n_; ++i) {
            bk_[i] = B(0) * k[0][i] + B(5) * k[5][i] + B(6) * k[6][i] + B(7) * k[7][i] +
                     B(8) * k[8][i] + B(9) * k[9][i] + B(10) * k[10][i] +
                     B(11) * k[11][i];
            yn_[i] = u[i] + h * bk_[i];
        }
    }

    // dop853.f's error norm of the step just staged
    template <typename AT>
    value_t error(std::vector<value_t> const& u, value_t h, AT const& atol,
                  value_t rtol) const
    {
        auto const& k = k_;
        value_t const bhh1 = value_t(detail::dop853::bhh1);
        value_t const bhh2 = value_t(detail::dop853::bhh2);
        value_t const bhh3 = value_t(detail::dop853::bhh3);
        value_t s5 = 0.0, s3 = 0.0;
        for (size_t i = 0; i < n_; ++i) {
            value_t const sc =
                atol(i) + rtol * std::max(std::abs(u[i]), std::abs(yn_[i]));
            value_t const e3 = bk_[i] - bhh1 * k[0][i] - bhh2 * k[8][i] - bhh3 * k[11][i];
            value_t const e5 = ER(0) * k[0][i] + ER(5) * k[5][i] + ER(6) * k[6][i] +
                               ER(7) * k[7][i] + ER(8) * k[8][i] + ER(9) * k[9][i] +
                               ER(10) * k[10][i] + ER(11) * k[11][i];
            if (sc > value_t(0.0)) {
                s3 += (e3 / sc) * (e3 / sc);
                s5 += (e5 / sc) * (e5 / sc);
            }
            else if (e3 != value_t(0.0) || e5 != value_t(0.0)) {
                return std::numeric_limits<value_t>::infinity(); // no scale, an error
            }
        }
        value_t deno = s5 + value_t(0.01) * s3;
        if (deno <= value_t(0.0)) deno = value_t(1.0);
        return std::abs(h) * s5 * std::sqrt(value_t(1.0) / (value_t(n_) * deno));
    }

    // the accepted step's update, compensated, and the next step's first stage
    template <typename RHS>
    value_t accept(RHS& f, std::vector<value_t>& u, value_t t, value_t h)
    {
        for (size_t i = 0; i < n_; ++i) {
            value_t const yk = h * bk_[i] - c_[i];
            value_t const tn = u[i] + yk;
            c_[i] = (tn - u[i]) - yk;
            u[i] = tn;
        }
        value_t const hk = h - t_lo_;
        value_t const t_new = t + hk;
        t_lo_ = (t_new - t) - hk;
        eval(f, t_new, u, k_[0]);
        u_last_ = u;
        t_last_ = t_new;
        fsal_ = true;
        return t_new;
    }

    // dop853.f's HINIT: the first step from the size of f and of its change
    template <typename RHS, typename AT>
    value_t initial_step(RHS& f, std::vector<value_t> const& u, value_t t, AT const& atol,
                         value_t rtol)
    {
        value_t dnf = 0.0, dny = 0.0;
        for (size_t i = 0; i < n_; ++i) {
            value_t const sk = atol(i) + rtol * std::abs(u[i]);
            if (sk > value_t(0.0)) {
                dnf += (k_[0][i] / sk) * (k_[0][i] / sk);
                dny += (u[i] / sk) * (u[i] / sk);
            }
        }
        value_t h = (dnf <= value_t(1.0e-10) || dny <= value_t(1.0e-10))
                        ? value_t(1.0e-6)
                        : std::sqrt(dny / dnf) * value_t(0.01);
        h = std::min(h, dt_max_);
        for (size_t i = 0; i < n_; ++i)
            yt_[i] = u[i] + h * k_[0][i];
        eval(f, t + h, yt_, k_[1]);
        value_t der2 = 0.0;
        for (size_t i = 0; i < n_; ++i) {
            value_t const sk = atol(i) + rtol * std::abs(u[i]);
            if (sk > value_t(0.0))
                der2 += ((k_[1][i] - k_[0][i]) / sk) * ((k_[1][i] - k_[0][i]) / sk);
        }
        der2 = std::sqrt(der2) / h;
        value_t const der12 = std::max(std::abs(der2), std::sqrt(dnf));
        value_t const h1 = (der12 <= value_t(1.0e-15))
                               ? std::max(value_t(1.0e-6), h * value_t(1.0e-3))
                               : std::pow(value_t(0.01) / der12, value_t(0.125));
        return std::min({value_t(100.0) * h, h1, dt_max_});
    }

    template <typename RHS, typename AT>
    value_t step_impl(RHS& f, std::vector<value_t>& u, value_t t, value_t& dt,
                      AT const& atol, value_t rtol)
    {
        constexpr value_t safe = value_t(0.9), facc1 = value_t(1.0) / value_t(0.333),
                          facc2 = value_t(1.0) / value_t(6.0);
        first_stage(f, u, t);
        value_t h = (dt > value_t(0.0)) ? dt : initial_step(f, u, t, atol, rtol);
        h = std::min(h, dt_max_);
        bool rejected = false;
        for (;;) {
            if (!(value_t(0.1) * h >
                  std::abs(t) * std::numeric_limits<value_t>::epsilon()))
                throw std::runtime_error(
                    "dop853_integrator: the step fell below the resolution of t (a "
                    "singularity, or a non-finite right-hand side)");
            stages(f, u, t, h);
            value_t const err = error(u, h, atol, rtol);
            if (err <= value_t(1.0)) {
                value_t const fac =
                    std::clamp(std::pow(err, value_t(0.125)) / safe, facc2, facc1);
                value_t h_next = h / fac;
                if (rejected) h_next = std::min(h_next, h);
                dt = std::min(h_next, dt_max_);
                last_dt_ = h;
                ++accepted_;
                return accept(f, u, t, h);
            }
            ++rejected_;
            rejected = true;
            // a non-finite err (a non-finite stage) shrinks the step by the largest
            // factor
            value_t const fac11 =
                std::isfinite(err) ? std::pow(err, value_t(0.125)) : safe * facc1;
            h /= std::min(facc1, fac11 / safe);
        }
    }

    template <typename RHS, typename AT>
    value_t integrate_impl(RHS& f, std::vector<value_t>& u, value_t t0, value_t t_end,
                           value_t dt0, AT const& atol, value_t rtol)
    {
        if (!(t_end >= t0))
            throw std::invalid_argument("dop853_integrator: integrate needs t_end >= t0");
        value_t t = t0, dt = dt0;
        value_t const tiny = value_t(4.0) * std::numeric_limits<value_t>::epsilon() *
                             std::max(std::abs(t0), std::abs(t_end));
        while (t_end - t > tiny) {
            value_t const rem = t_end - t;
            bool const clamped = (dt > value_t(0.0)) && !(dt < rem);
            value_t dt_io = clamped ? rem : dt;
            t = step_impl(f, u, t, dt_io, atol, rtol);
            if (clamped && last_dt_ == rem) { // landed: exactly on t_end
                t = t_end;
                t_last_ = t_end;
                t_lo_ = value_t(0.0);
                break;
            }
            dt = dt_io;
        }
        return t_end;
    }

    size_t n_;
    std::array<std::vector<value_t>, 12> k_; // the stages; k_[0] = f(t, u)
    std::vector<value_t> bk_, yt_, yn_;      // sum b k, a stage's state, 8th order
    std::vector<value_t> c_;                 // the update's Kahan compensation
    std::vector<value_t> u_last_;            // the state the last step left
    value_t t_last_{0.0}, t_lo_{0.0};        // its time, and the time's compensation
    value_t dt_max_;
    value_t last_dt_{0.0};
    bool fsal_{false};
    size_t accepted_{0}, rejected_{0}, evaluations_{0};
};

} // namespace hd::ga