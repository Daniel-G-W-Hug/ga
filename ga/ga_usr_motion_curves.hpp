#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm> // std::max, std::clamp, std::upper_bound
#include <array>     // std::array
#include <cmath>     // std::sqrt, std::cbrt, std::floor, std::fmod, std::isfinite
#include <cstddef>   // std::size_t
#include <limits>    // std::numeric_limits
#include <mdspan>    // std::mdspan (the blocks of the linear system)
#include <numbers>   // std::numbers::pi
#include <stdexcept> // std::invalid_argument, std::runtime_error
#include <string>    // std::to_string
#include <utility>   // std::move
#include <vector>    // std::vector

#include "detail/ga_solver.hpp"  // lu_decomp, lu_backsubs
#include "ga_usr_types.hpp"      // mvec2dp_u, mvec3dp_e, vec2dp, bivec3dp
#include "ga_value_t.hpp"        // value_t
#include "pga/ga_pga2dp_ops.hpp" // rexp, rlog, rgpr, rcmt, move2dp
#include "pga/ga_pga3dp_ops.hpp" // rexp, rlog, rgpr, rcmt, move3dp

/////////////////////////////////////////////////////////////////////////////////////////
// A SMOOTH MOTION THROUGH GIVEN POSES, in the plane and in space.
//
// A motion from one pose to the next along the logarithm of the relative motor (rexp of a
// part of rlog_shortest) is a screw motion at a constant rate: strung together, such
// motions stop turning one way and start turning another at every pose, the velocity
// jumps. A motion_curve passes through every pose at its time with a continuous velocity
// and a continuous acceleration:
//
//     std::vector<value_t> times{0.0, 1.0, 2.5};
//     std::vector<mvec3dp_e> poses{M0, M1, M2};
//     motion_curve3dp const curve(times, poses, curve_ends::at_rest);
//
//     auto const s = curve.at(t);
//     s.pose     // the motor: move3dp(X, s.pose) is where the body's X is at time t
//     s.twist    // the velocity twist Omega_b in the body frame, 2 rrev(M) Mdot
//     s.accel    // its rate, d/dt of Omega_b's components
//
// twist and accel are the exact derivatives of the pose, not differences. In the world
// frame the twist is move3dp(s.twist, s.pose), and a body point X at P = move3dp(X,
// s.pose) has the velocity rcmt(move3dp(s.twist, s.pose), P).
//
// THE SEGMENT. Between two poses, h apart in time, s = (t - t_k) / h running from 0 to 1,
//
//     M(s) = M_k (x) rexp(b_1 w_1) (x) rexp(b_2 w_2) (x) rexp(b_3 w_3) (x) rexp(b_4 w_4)
//
//     b_1 = 1 - (1 - s)^3,     b_2 = 3 s^2 - 2 s^3,     b_3 = s^3,
//     b_4 = s^2 (1 - s)^2 (3/2 - s (1 - s))
//
// with (x) the regressive product. The first three factors are the cubic Hermite (Bezier)
// curve in its cumulative form, known for unit quaternions (Kim, Kim and Shin, SIGGRAPH
// 1995), here for motors, that is for rotation and translation at once. The outer
// generators are the twists at the two poses, w_1 = h/6 Omega_k and w_3 = h/6
// Omega_(k+1); the middle one closes the segment, rexp(w_2) = rexp(-w_1) (x) rrev(M_k)
// M_(k+1) (x) rexp(-w_3). Every factor is the exponential of a fixed generator, so its
// derivative is b_i' w_i, without a series.
//
// The fourth factor, w_4 = rcmt(w_1, w_3), is what the three leave out where the axis
// turns. For a smooth motion the half twist over a segment is a + c s to second order, a
// of the size of h and c of h^2. The logarithm of the motion then holds the Magnus term
// s^3/12 (a c - c a), and the product of the three factors, by the Baker-Campbell-
// Hausdorff formula, another polynomial in s times the same commutator, which is of third
// order. Their difference is b_4 w_4. With it the curve through the poses of a smooth
// motion, and its twists, is off by the fourth power of h, as a cubic spline is, without
// it by the third. b_4 and b_4' vanish at both ends, so poses and twists stay; where the
// axis does not turn, and for translations, w_4 is zero.
//
// THE TWISTS AT THE POSES are the free choice. Three ways:
//
//     curve_ends::free         the twists for which the acceleration is continuous, and
//                              zero at the first and the last pose
//     curve_ends::at_rest      the same, the body at rest at the first and the last pose
//     curve_ends::closed       the same, the last pose being the first one again: the
//                              motion runs on through it, lap after lap
//     two twists               the same, with these body twists there
//     a twist for every pose   as given. The velocity is continuous, the acceleration is
//                              not; a pose changed then moves its two segments only
//
// For translations alone the first is the natural cubic spline of the positions. With
// rotations the equations for the twists are not linear. They are solved by Newton's
// method, one block of 6 x 6 (in the plane 3 x 3) numbers per pose, at a cost
// proportional to the number of poses.
//
// WHAT THE CURVE DOES NOT DEPEND ON. Neither on the world frame -- the curve through the
// poses G (x) M_k is G (x) M(t) -- nor on the point of the body its frame sits at:
// through M_k (x) G it is M(t) (x) G. Two curves, one for the position of a point and one
// for the orientation, have the first property and not the second: they move the body
// differently for every choice of the point. The price is that a point of a turning body
// does not run along a straight line between poses on a line.
//
// A CLOSED CURVE is defined at every time; a lap takes t_end() - t_begin(). Over the laps
// its motors stay continuous, so after a lap in which the body has turned once the motor
// is the negative of the one before, the same pose.
//
// HOW FAR A SEGMENT TURNS. From each pose to the next the shorter way, at most half a
// turn; for more, give a pose in between. A motor and its negative are the same pose, so
// the sign of a given motor does not matter. The motors of the curve are continuous in
// time, and at a pose they may be the negative of the one given.
//
// provides:
//
// - motion_curve2dp, motion_curve3dp   the curve: a class, built once, evaluated by at(t)
//       .at(t)                         pose, twist and its rate at a time
//       .twists()                      the body twists at the poses
//       .times(), .t_begin(), .t_end() the times of the poses, the first and the last
//       .is_closed()                   whether the motion runs on through its end
// - motion_state2dp, motion_state3dp   what at() returns
// - curve_ends                         free, at_rest, closed
//
// Refused with std::invalid_argument: fewer than two poses, lists of different length,
// times that do not increase, a motor without weight, a time outside the curve (unless it
// is closed), a closed curve whose last pose is not the first or that has no pose between
// them. Poses for which no such twists are found end in std::runtime_error. In some
// thousand random curves that did not happen for turns up to 120 degrees from pose to
// pose when no segment had more than five times the time of another, nor up to 175
// degrees and twice the time; a body that turns far in a short segment and has long for
// the next would have to spin on and back.
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga {

enum class curve_ends {
    free,    // no acceleration at the first and the last pose
    at_rest, // no velocity there
    closed   // the last pose is the first, and the motion runs on
};

namespace detail {

// what a motion curve needs to know about pga2dp and pga3dp: the types, and the
// coefficients of a twist with the turning ones first
template <int D> struct motion_algebra;

template <> struct motion_algebra<2> {
    template <typename T> using motor = MVec2dp_U<T>;
    template <typename T> using twist = Vec2dp<T>;
    static constexpr std::size_t n = 3;      // coefficients of a twist
    static constexpr std::size_t n_turn = 1; // of them for the rotation
    template <typename T> static std::array<T, n> coefficients(twist<T> const& w)
    {
        return {w.z, w.x, w.y};
    }
    template <typename T> static twist<T> from(std::array<T, n> const& c)
    {
        return {c[1], c[2], c[0]};
    }
    template <typename T> static T sheet(motor<T> const& M) { return M.c3; }
    template <typename T> static twist<T> moved(twist<T> const& w, motor<T> const& M)
    {
        return pga::move2dp(w, M);
    }
    // a point of the body or a direction, carried by the motor
    using point = vec2dp;
    static point origin() { return {0.0, 0.0, 1.0}; }
    static point moved_point(point const& X, mvec2dp_u const& M)
    {
        return pga::move2dp(X, M);
    }
    static value_t scalar(point const& a, point const& b)
    {
        return a.x * b.x + a.y * b.y;
    }
    static value_t size(point const& a) { return std::hypot(a.x, a.y); }
};

template <> struct motion_algebra<3> {
    template <typename T> using motor = MVec3dp_E<T>;
    template <typename T> using twist = BiVec3dp<T>;
    static constexpr std::size_t n = 6;
    static constexpr std::size_t n_turn = 3;
    template <typename T> static std::array<T, n> coefficients(twist<T> const& w)
    {
        return {w.vx, w.vy, w.vz, w.mx, w.my, w.mz};
    }
    template <typename T> static twist<T> from(std::array<T, n> const& c)
    {
        return {c[0], c[1], c[2], c[3], c[4], c[5]};
    }
    template <typename T> static T sheet(motor<T> const& M) { return M.c7; }
    template <typename T> static twist<T> moved(twist<T> const& w, motor<T> const& M)
    {
        return pga::move3dp(w, M);
    }
    using point = vec3dp;
    static point origin() { return {0.0, 0.0, 0.0, 1.0}; }
    static point moved_point(point const& X, mvec3dp_e const& M)
    {
        return pga::move3dp(X, M);
    }
    static value_t scalar(point const& a, point const& b)
    {
        return a.x * b.x + a.y * b.y + a.z * b.z;
    }
    static value_t size(point const& a) { return std::hypot(a.x, a.y, a.z); }
};

// The twists at the poses that make the acceleration continuous, as half generators per
// unit of time (half a body twist). Always in double: with value_t = float the poses are
// float's, the solution is not.
//
// With w_1 = h/3 D_k and w_3 = h/3 D_(k+1), the acceleration of a segment is 12 / h^2
// times
//
//     g_0 = w_2 - w_1 + w_4/2                       at its first pose,
//     g_1 = w_3 - rexp(-w_3) w_2 rexp(w_3) + w_4/2  at its last one,
//
// so the equation of an inner pose is g_0 / h^2 of the segment behind it minus g_1 / h^2
// of the one before. A free end has the half of it that exists, a given end D = given. In
// a closed curve the last twist is the first, and so is its equation.
template <int D> class curve_twists {

    using algebra = motion_algebra<D>;
    using motor = typename algebra::template motor<double>;
    using twist = typename algebra::template twist<double>;
    static constexpr std::size_t n = algebra::n;
    using column = std::array<double, n>;
    using block = std::array<double, n * n>; // by rows

  public:

    enum class end { free, given, closed };

    // rel[k] carries pose k to pose k + 1 in h[k]; first and last are the half twists at
    // the ends where they are given
    static std::vector<twist> solve(std::vector<motor> const& rel,
                                    std::vector<double> const& h, end const kind,
                                    twist const& first, twist const& last)
    {
        std::size_t const N = rel.size() + 1;
        // the unit of length: the coefficients of a twist have two units, and a residual
        // or a step has to weigh one against the other
        double length = 0.0;
        for (std::size_t k = 0; k + 1 < N; ++k) {
            length = std::max(length, travel(pga::rlog(rel[k])));
            length = std::max(length, h[k] * std::max(travel(first), travel(last)));
        }
        if (!(length > 0.0)) length = 1.0; // turns about the origin alone

        std::vector<column> x(N, column{}); // the unknowns D_k, lengths in that unit
        if (kind == end::given) {
            x.front() = scaled(first, 1.0 / length);
            x.back() = scaled(last, 1.0 / length);
        }

        double before = std::numeric_limits<double>::infinity();
        for (int step = 0; step < 40; ++step) {
            system s(N);
            // the largest generator of a segment over h^2, what the residual is measured
            // by (not the largest acceleration: that may be zero everywhere)
            double largest = 0.0;
            for (std::size_t k = 0; k + 1 < N; ++k)
                add_segment(s, k, rel[k], h[k], length, x, largest);
            if (kind == end::given) {
                s.fix(0);
                s.fix(N - 1);
            }
            if (kind == end::closed) s.close();
            double residual = 0.0;
            for (auto const& r : s.r)
                residual = std::max(residual, size(r));
            // solved: to rounding, or as far as rounding lets it fall
            if (residual <= 1.0e-14 * largest ||
                (residual <= 1.0e-10 * largest && residual > 0.25 * before)) {
                std::vector<twist> out;
                for (auto const& c : x)
                    out.push_back(unscaled(c, length));
                return out;
            }
            before = residual;
            try {
                if (kind == end::closed) s.solve_closed();
                else s.eliminate(0, N);
            }
            catch (Solver_error const&) {
                break;
            }
            for (std::size_t k = 0; k < N; ++k)
                for (std::size_t i = 0; i < n; ++i)
                    x[k][i] -= s.r[k][i];
            if (!in_range(x, h)) break;
        }
        throw std::runtime_error(
            "motion_curve: no twists found for which the acceleration is continuous. The "
            "poses turn too far from one to the next, or fast between two and then have "
            "long for the next: give poses in between, or the twists");
    }

  private:

    // whether the generators w_1 and w_3 stay below a full turn. Beyond it the motion
    // from pose to pose is no longer the short one the equations are written for
    static bool in_range(std::vector<column> const& x, std::vector<double> const& h)
    {
        for (std::size_t k = 0; k < x.size(); ++k) {
            double turn = 0.0;
            for (std::size_t i = 0; i < algebra::n_turn; ++i)
                turn += x[k][i] * x[k][i];
            double const longest =
                std::max(k > 0 ? h[k - 1] : 0.0, k + 1 < x.size() ? h[k] : 0.0);
            if (!(std::sqrt(turn) * longest / 3.0 < std::numbers::pi) ||
                !std::isfinite(size(x[k]))) {
                return false;
            }
        }
        return true;
    }

    static double travel(twist const& w)
    {
        auto const c = algebra::coefficients(w);
        double sum = 0.0;
        for (std::size_t i = algebra::n_turn; i < n; ++i)
            sum += c[i] * c[i];
        return std::sqrt(sum);
    }
    static double size(column const& c)
    {
        double sum = 0.0;
        for (double const v : c)
            sum += v * v;
        return std::sqrt(sum);
    }
    static column scaled(twist const& w, double f)
    {
        column c = algebra::coefficients(w);
        for (std::size_t i = algebra::n_turn; i < n; ++i)
            c[i] *= f;
        return c;
    }
    static twist unscaled(column c, double length)
    {
        for (std::size_t i = algebra::n_turn; i < n; ++i)
            c[i] *= length;
        return algebra::from(c);
    }

    // g_0 and g_1 of a segment, over h^2, and the same of its middle generator
    static std::array<column, 3> ends(motor const& rel, double h, double length,
                                      column const& a, column const& b)
    {
        twist const w1 = (h / 3.0) * unscaled(a, length);
        twist const w3 = (h / 3.0) * unscaled(b, length);
        motor const back = pga::rexp(twist(-w3));
        twist const w2 =
            pga::rlog(pga::rgpr(pga::rgpr(pga::rexp(twist(-w1)), rel), back));
        twist const half_w4 = 0.5 * twist(pga::rcmt(w1, w3));
        double const f = 1.0 / (h * h);
        return {
            scaled(twist(f * (w2 - w1 + half_w4)), 1.0 / length),
            scaled(twist(f * (w3 - algebra::moved(w2, back) + half_w4)), 1.0 / length),
            scaled(twist(f * w2), 1.0 / length)};
    }

    // a block tridiagonal system: row k couples the unknowns k - 1, k, k + 1
    struct system {
        std::vector<block> lower, diagonal, upper;
        std::vector<column> r;
        block
            wrapped{}; // of a closed curve: row 0's coupling to the last but one unknown

        explicit system(std::size_t N) :
            lower(N, block{}), diagonal(N, block{}), upper(N, block{}), r(N, column{})
        {
        }
        // row k says that its unknown stays as it is
        void fix(std::size_t k)
        {
            lower[k] = upper[k] = diagonal[k] = block{};
            for (std::size_t i = 0; i < n; ++i)
                diagonal[k][i * n + i] = 1.0;
            r[k] = column{};
        }

        // c -= L b, for a column and for a block
        static void subtract(column& c, block const& L, column const& b)
        {
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t m = 0; m < n; ++m)
                    c[i] -= L[i * n + m] * b[m];
        }
        static void subtract(block& c, block const& L, block const& b)
        {
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t m = 0; m < n; ++m)
                    for (std::size_t j = 0; j < n; ++j)
                        c[i * n + j] -= L[i * n + m] * b[m * n + j];
        }

        // solves the rows from .. to - 1, the solution in r; for a right-hand side of
        // blocks too, if there is one
        void eliminate(std::size_t from, std::size_t to,
                       std::vector<block>* border = nullptr)
        {
            for (std::size_t k = from; k < to; ++k) {
                if (k > from) { // minus lower[k] times row k - 1, already solved for
                    subtract(diagonal[k], lower[k], upper[k - 1]);
                    subtract(r[k], lower[k], r[k - 1]);
                    if (border) subtract((*border)[k], lower[k], (*border)[k - 1]);
                }
                std::array<int, n> order{};
                std::mdspan<double, std::dextents<std::size_t, 2>> const A(
                    diagonal[k].data(), n, n);
                std::mdspan<int, std::dextents<std::size_t, 1>> const P(order.data(), n);
                lu_decomp(A, P);
                auto const solve_column = [&](column& c) {
                    lu_backsubs(
                        A, P,
                        std::mdspan<double, std::dextents<std::size_t, 1>>(c.data(), n));
                };
                auto const solve_block = [&](block& b) {
                    for (std::size_t j = 0; j < n; ++j) {
                        column c;
                        for (std::size_t i = 0; i < n; ++i)
                            c[i] = b[i * n + j];
                        solve_column(c);
                        for (std::size_t i = 0; i < n; ++i)
                            b[i * n + j] = c[i];
                    }
                };
                solve_column(r[k]);
                if (k + 1 < to) solve_block(upper[k]);
                if (border) solve_block((*border)[k]);
            }
            for (std::size_t k = to - 1; k-- > from;) {
                subtract(r[k], upper[k], r[k + 1]);
                if (border) subtract((*border)[k], upper[k], (*border)[k + 1]);
            }
        }

        // the last unknown is the first: the last row joins the first
        void close()
        {
            std::size_t const last = r.size() - 1;
            for (std::size_t i = 0; i < n * n; ++i)
                diagonal[0][i] += diagonal[last][i];
            for (std::size_t i = 0; i < n; ++i)
                r[0][i] += r[last][i];
            r[last] = column{};
            wrapped = lower[last];
        }
        // solves the closed system: the others by the first unknown, x_k = y_k - Z_k x_0,
        // then row 0 for the first
        void solve_closed()
        {
            std::size_t const last = r.size() - 1;
            std::vector<block> Z(r.size(), block{});
            for (std::size_t i = 0; i < n * n; ++i) {
                Z[1][i] += lower[1][i];
                Z[last - 1][i] += upper[last - 1][i];
            }
            eliminate(1, last, &Z);
            subtract(diagonal[0], upper[0], Z[1]);
            subtract(diagonal[0], wrapped, Z[last - 1]);
            subtract(r[0], upper[0], r[1]);
            subtract(r[0], wrapped, r[last - 1]);
            eliminate(0, 1);
            for (std::size_t k = 1; k < last; ++k)
                subtract(r[k], Z[k], r[0]);
            r[last] = r[0];
        }
    };

    // the segment's two accelerations and their derivatives by the twists at its poses,
    // from central differences. Lengths enter linearly (the bulk of a motor is the dual
    // part of a dual number), so there any step is exact and a large one loses nothing
    static void add_segment(system& s, std::size_t k, motor const& rel, double h,
                            double length, std::vector<column> const& x, double& largest)
    {
        auto const [g0, g1, w2] = ends(rel, h, length, x[k], x[k + 1]);
        largest = std::max({largest, size(g0), size(g1), size(w2)});
        for (std::size_t i = 0; i < n; ++i) {
            s.r[k][i] += g0[i];
            s.r[k + 1][i] -= g1[i];
        }
        double const turn_step = std::cbrt(std::numeric_limits<double>::epsilon());
        for (std::size_t j = 0; j < n; ++j) {
            // of the generators w = h/3 D
            double const d = ((j < algebra::n_turn) ? turn_step : 1.0) * 3.0 / h;
            for (bool const at_first : {true, false}) {
                column a = x[k], b = x[k + 1];
                double& moved = at_first ? a[j] : b[j];
                double const center = moved;
                moved = center + d;
                auto const plus = ends(rel, h, length, a, b);
                moved = center - d;
                auto const minus = ends(rel, h, length, a, b);
                block& first_row = at_first ? s.diagonal[k] : s.upper[k];
                block& last_row = at_first ? s.lower[k + 1] : s.diagonal[k + 1];
                for (std::size_t i = 0; i < n; ++i) {
                    first_row[i * n + j] += (plus[0][i] - minus[0][i]) / (2.0 * d);
                    last_row[i * n + j] -= (plus[1][i] - minus[1][i]) / (2.0 * d);
                }
            }
        }
    }
};

} // namespace detail

// the pose of a motion at one time, with its first and second derivative
template <int D> struct motion_state {
    typename detail::motion_algebra<D>::template motor<value_t> pose{};
    typename detail::motion_algebra<D>::template twist<value_t> twist{}; // body frame
    typename detail::motion_algebra<D>::template twist<value_t> accel{}; // rate of twist
};
using motion_state2dp = motion_state<2>;
using motion_state3dp = motion_state<3>;

// See the top of this header.
template <int D> class motion_curve {

    using algebra = detail::motion_algebra<D>;

  public:

    using motor_type = typename algebra::template motor<value_t>;
    using twist_type = typename algebra::template twist<value_t>;

    // through the poses at the times, the acceleration continuous
    motion_curve(std::vector<value_t> times, std::vector<motor_type> const& poses,
                 curve_ends ends) : times_{std::move(times)}
    {
        using end = typename detail::curve_twists<D>::end;
        set_poses(poses);
        if (ends == curve_ends::closed) close();
        solve(ends == curve_ends::free      ? end::free
              : ends == curve_ends::at_rest ? end::given
                                            : end::closed,
              twist_type{}, twist_type{});
    }

    // the same with the body twists at the first and the last pose given
    motion_curve(std::vector<value_t> times, std::vector<motor_type> const& poses,
                 twist_type const& first, twist_type const& last) :
        times_{std::move(times)}
    {
        set_poses(poses);
        solve(detail::curve_twists<D>::end::given, first, last);
    }

    // with the body twist at every pose given: the velocity continuous
    motion_curve(std::vector<value_t> times, std::vector<motor_type> const& poses,
                 std::vector<twist_type> twists) :
        times_{std::move(times)}, twists_{std::move(twists)}
    {
        set_poses(poses);
        if (twists_.size() != poses_.size()) {
            throw std::invalid_argument(
                "motion_curve: " + std::to_string(twists_.size()) + " twists for " +
                std::to_string(poses_.size()) + " poses");
        }
        set_segments();
    }

    value_t t_begin() const { return times_.front(); }
    value_t t_end() const { return times_.back(); }
    std::vector<value_t> const& times() const { return times_; }
    bool is_closed() const { return closed_; }
    std::vector<twist_type> const& twists() const { return twists_; }

    // The motion at a time of the curve. A time that rounding has put just outside, by
    // less than 1e-8 (in float 3e-4) of the curve's duration, is taken as the end. Of a
    // closed curve at any time.
    motion_state<D> at(value_t t) const
    {
        bool other_sheet = false; // after an odd number of laps that each turn the body
        if (closed_) {
            value_t const period = t_end() - t_begin();
            value_t const laps = std::floor((t - t_begin()) / period);
            t -= laps * period;
            other_sheet = turns_ && std::fmod(std::abs(laps), value_t(2.0)) == 1.0;
        }
        value_t const slack =
            std::sqrt(std::numeric_limits<value_t>::epsilon()) * (t_end() - t_begin());
        if (!(t >= t_begin() - slack && t <= t_end() + slack)) {
            throw std::invalid_argument("motion_curve: the time " + std::to_string(t) +
                                        " is outside the curve, " +
                                        std::to_string(t_begin()) + " to " +
                                        std::to_string(t_end()));
        }
        // the segment that begins at or before t, the last one at the end
        std::size_t const after = std::size_t(
            std::upper_bound(times_.begin(), times_.end(), t) - times_.begin());
        std::size_t const k =
            std::clamp(after, std::size_t(1), times_.size() - 1) - std::size_t(1);
        value_t const h = times_[k + 1] - times_[k];
        value_t const s = std::clamp((t - times_[k]) / h, value_t(0.0), value_t(1.0));
        value_t const r = value_t(1.0) - s;

        // b_i and its derivatives by s
        value_t const q = s * r; // and q' = r - s, q'' = -2
        value_t const q1 = r - s;
        std::array<value_t, 4> const b{value_t(1.0) - r * r * r,
                                       s * s * (value_t(3.0) - value_t(2.0) * s),
                                       s * s * s, q * q * (value_t(1.5) - q)};
        std::array<value_t, 4> const b1{value_t(3.0) * r * r, value_t(6.0) * q,
                                        value_t(3.0) * s * s,
                                        value_t(3.0) * q * (value_t(1.0) - q) * q1};
        std::array<value_t, 4> const b2{
            value_t(-6.0) * r, value_t(6.0) * q1, value_t(6.0) * s,
            value_t(3.0) * (value_t(1.0) - value_t(2.0) * q) * q1 * q1 -
                value_t(6.0) * q * (value_t(1.0) - q)};

        // One factor after the other: behind E = rexp(b w) the half twist v of the motion
        // so far reads rrev(E) v E, and b' w joins it; that the frame turns while it is
        // read adds b' (v w - w v) = 2 b' rcmt(v, w) to the rate.
        motor_type M = other_sheet ? motor_type(-poses_[k]) : poses_[k];
        twist_type v{}, a{};
        for (std::size_t i = 0; i < 4; ++i) {
            twist_type const& w = segments_[k][i];
            motor_type const E = pga::rexp(twist_type(b[i] * w));
            motor_type const back = rrev(E);
            v = algebra::moved(v, back);
            a = algebra::moved(a, back);
            a = a + value_t(2.0) * b1[i] * pga::rcmt(v, w) + b2[i] * w;
            v = v + b1[i] * w;
            M = pga::rgpr(M, E);
        }
        value_t const per_time = value_t(2.0) / h; // half a twist per s to a twist
        return {M, twist_type(per_time * v), twist_type((per_time / h) * a)};
    }

  private:

    static motor_type rrev(motor_type const& M) { return pga::rrev(M); }

    // checks the times and the poses, and puts neighbors on one sheet
    void set_poses(std::vector<motor_type> const& poses)
    {
        if (times_.size() != poses.size()) {
            throw std::invalid_argument("motion_curve: " + std::to_string(times_.size()) +
                                        " times for " + std::to_string(poses.size()) +
                                        " poses");
        }
        if (poses.size() < 2)
            throw std::invalid_argument("motion_curve: needs at least two poses");
        for (std::size_t k = 0; k < times_.size(); ++k) {
            if (!std::isfinite(times_[k]) || (k > 0 && !(times_[k] > times_[k - 1]))) {
                throw std::invalid_argument(
                    "motion_curve: the times must increase, time " + std::to_string(k) +
                    " does not");
            }
        }
        for (std::size_t k = 0; k < poses.size(); ++k) {
            if (!detail::has_weight(pga::weight_nrm_sq(poses[k]))) {
                throw std::invalid_argument("motion_curve: pose " + std::to_string(k) +
                                            " is a motor without weight, no pose");
            }
            motor_type M = pga::unitize(poses[k]);
            if (!poses_.empty() &&
                algebra::sheet(pga::rgpr(rrev(poses_.back()), M)) < value_t(0.0)) {
                M = motor_type(-M);
            }
            poses_.push_back(M);
        }
    }

    // the last pose is the first one, with the sign it has come to
    void close()
    {
        if (poses_.size() < 3) {
            throw std::invalid_argument("motion_curve: a closed curve needs a pose "
                                        "between the first and the last");
        }
        value_t const tol = std::sqrt(std::numeric_limits<value_t>::epsilon());
        if (!pga::is_same_motion(poses_.front(), poses_.back(), tol)) {
            throw std::invalid_argument(
                "motion_curve: the last pose of a closed curve must be the first");
        }
        closed_ = true;
        turns_ =
            algebra::sheet(pga::rgpr(rrev(poses_.front()), poses_.back())) < value_t(0.0);
        poses_.back() = turns_ ? motor_type(-poses_.front()) : poses_.front();
    }

    void solve(typename detail::curve_twists<D>::end kind, twist_type const& first,
               twist_type const& last)
    {
        using motor_d = typename algebra::template motor<double>;
        using twist_d = typename algebra::template twist<double>;
        std::vector<motor_d> rel;
        std::vector<double> h;
        for (std::size_t k = 0; k + 1 < poses_.size(); ++k) {
            rel.push_back(pga::unitize(
                pga::rgpr(pga::rrev(motor_d(poses_[k])), motor_d(poses_[k + 1]))));
            h.push_back(double(times_[k + 1]) - double(times_[k]));
        }
        auto const half = detail::curve_twists<D>::solve(
            rel, h, kind, twist_d(0.5 * twist_d(first)), twist_d(0.5 * twist_d(last)));
        twists_.clear();
        for (auto const& w : half)
            twists_.push_back(twist_type(twist_d(2.0 * w)));
        set_segments();
    }

    // w_1 to w_4 of every segment from the poses and the twists there
    void set_segments()
    {
        segments_.clear();
        for (std::size_t k = 0; k + 1 < poses_.size(); ++k) {
            value_t const sixth = (times_[k + 1] - times_[k]) / value_t(6.0);
            twist_type const w1(sixth * twists_[k]);
            twist_type const w3(sixth * twists_[k + 1]);
            motor_type const rel = pga::rgpr(rrev(poses_[k]), poses_[k + 1]);
            twist_type const w2 = pga::rlog(pga::rgpr(
                pga::rgpr(pga::rexp(twist_type(-w1)), rel), pga::rexp(twist_type(-w3))));
            segments_.push_back({w1, w2, w3, twist_type(pga::rcmt(w1, w3))});
        }
    }

    std::vector<value_t> times_;
    std::vector<motor_type> poses_;  // unit, each on the sheet of the one before it
    std::vector<twist_type> twists_; // body twists at the poses
    std::vector<std::array<twist_type, 4>> segments_; // w_1, w_2, w_3, w_4
    bool closed_{false};
    bool turns_{false}; // closed, and a lap ends on the other sheet
};
using motion_curve2dp = motion_curve<2>;
using motion_curve3dp = motion_curve<3>;

} // namespace hd::ga
