#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm> // std::min, std::max, std::upper_bound
#include <array>     // std::array
#include <cmath>     // std::abs, std::floor, std::isfinite, std::sqrt
#include <cstddef>   // std::size_t
#include <limits>    // std::numeric_limits
#include <stdexcept> // std::invalid_argument, std::runtime_error
#include <string>    // std::to_string
#include <utility>   // std::move
#include <vector>    // std::vector

#include "detail/ga_quadrature.hpp" // gauss_legendre12
#include "ga_usr_motion_curves.hpp" // motion_state, motion_curve

/////////////////////////////////////////////////////////////////////////////////////////
// MOTIONS BUILT FROM PARTS, EACH WITH ITS OWN LAW OF TIME, and a motion's way apart from
// its timing. Everything here works on motion_state (ga_usr_motion_curves.hpp), the pose
// of a body with its twist and the twist's rate, and keeps all three exact.
//
// A LAW says how a number runs in time: an angle, a distance. Its value at one time, with
// rate and acceleration, is a law_state; time_law makes the two usual ones, both from
// standstill to standstill and both with a continuous acceleration:
//
//     time_law::in_time(distance, duration)        the minimum-jerk step
//     time_law::at_speed(distance, speed, ramp)    at a constant speed, which is reached
//                                                  and left within `ramp`
//
// PARTS. Turning about a line (in the plane: a point) and shifting along a direction, by
// a law. The angle is a number, so it counts turns, which a motor does not:
//
//     auto const angle = time_law::at_speed(3 * 2 * pi, 4.0, 0.5);      // three turns
//     auto const way = time_law::in_time(0.8, angle.duration());
//     auto const s = compose(shifting(x_dir_3dp, way.at(t)),
//                            turning(axis, angle.at(t)));
//
// is a body that turns three times while its origin runs along a straight line.
// compose(A, B) is the motion B seen in the frame that A carries: the pose A.pose (x)
// B.pose, first B, then A. Any motion_state is a part: a curve, a resting() pose, a
// position that follows a formula (located()), another composition.
//
// THE WAY APART FROM ITS TIMING. A motion_curve passes its poses at given times. timed(s,
// u) runs a motion by a law instead: with u the law's state and s the motion at u.value,
//
//     auto const u = law.at(t);
//     auto const s = timed(curve.at(u.value), u);
//
// Where the law shall state a speed, the curve has to be known by the distance travelled.
// That is a motion_path, the same curve by the distance of one point of the body (its
// origin if none is given):
//
//     motion_path3dp const path(motion_curve3dp(times, poses, curve_ends::free));
//     auto const law = time_law::at_speed(path.length(), 0.5, 0.3);
//     auto const s = path.at(law.at(t));      // at 0.5 along the way, from rest to rest
//
// The times given to the curve then shape the way alone (distances between the poses are
// a good choice). The ends of the curve have to be free: a point that stands still has no
// way to be measured by, the law brings it to rest. Of a closed curve the distance runs
// on, so path.length() * 3 are three laps without a stop.
//
// provides:
//
// - law_state                        a number in time: value, rate, accel
// - time_law                         in_time, at_speed; .at(t), .duration(). Before its
//                                    begin and after its end it holds the value there
// - turning(line | point, angle)     motion_state: the turn about a fixed line (pga3dp)
// or
//                                    point (pga2dp)
// - shifting(direction, distance)    motion_state: the translation along a direction
// - located(p[, v[, a]])             motion_state: the translation that puts the origin
// to
//                                    p, with the velocity v and the acceleration a
// - resting(M)                       motion_state: a pose that stays
// - compose(A, B)                    the motion B in the frame carried by A
// - timed(s, u)                      the motion s run by the law state u
// - velocity_at(s, X), acceleration_at(s, X)  of the body's point X, in the world frame
// - motion_path2dp, motion_path3dp   a motion_curve by the distance a point travels:
//                                    .length(), .at(distance), .at(law_state), .time_at()
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga {

// a number that changes in time, at one time
struct law_state {
    value_t value{0.0};
    value_t rate{0.0};  // its first derivative
    value_t accel{0.0}; // its second derivative

    // the same from another start
    law_state offset_by(value_t start) const { return {value + start, rate, accel}; }
};

// See the top of this header.
class time_law {

  public:

    // over the distance in the duration, as smooth as it gets: value, rate and
    // acceleration of smoother_step, the largest rate 15/8 of the mean one
    static time_law in_time(value_t distance, value_t duration)
    {
        if (!std::isfinite(distance) || !(duration > 0.0) || !std::isfinite(duration)) {
            throw std::invalid_argument(
                "time_law::in_time: needs a finite distance and a duration above zero");
        }
        time_law law;
        law.distance_ = distance;
        law.duration_ = duration;
        return law;
    }

    // over the distance at the speed, which is reached and left within `ramp` each; the
    // rate rises as smoother_step does, with at most 15/8 speed / ramp. Without a ramp
    // (zero) it jumps. A distance too short for two ramps is travelled in two ramps at
    // the speed that takes. The sign of the distance is the direction
    static time_law at_speed(value_t distance, value_t speed, value_t ramp)
    {
        if (!std::isfinite(distance) || !(speed > 0.0) || !std::isfinite(speed) ||
            !(ramp >= 0.0) || !std::isfinite(ramp)) {
            throw std::invalid_argument("time_law::at_speed: needs a finite distance, a "
                                        "speed above zero and a ramp not below it");
        }
        time_law law;
        value_t const way = std::abs(distance);
        if (way < speed * ramp) speed = way / ramp; // each ramp covers speed ramp / 2
        law.distance_ = distance;
        law.ramp_ = ramp;
        law.speed_ = (distance < 0.0) ? -speed : speed;
        law.duration_ = (speed > 0.0) ? way / speed + ramp : value_t(0.0);
        law.at_speed_ = true;
        return law;
    }

    value_t duration() const { return duration_; }
    value_t distance() const { return distance_; }

    law_state at(value_t t) const
    {
        if (t <= 0.0) return {};
        if (t >= duration_) return {distance_, 0.0, 0.0};
        if (!at_speed_) {
            value_t const x = t / duration_;
            return {distance_ * step(x), distance_ / duration_ * step_1(x),
                    distance_ / (duration_ * duration_) * step_2(x)};
        }
        if (t < ramp_) {
            value_t const x = t / ramp_;
            return {speed_ * ramp_ * step_integral(x), speed_ * step(x),
                    speed_ / ramp_ * step_1(x)};
        }
        value_t const left = duration_ - t;
        if (left < ramp_) {
            value_t const x = left / ramp_;
            return {distance_ - speed_ * ramp_ * step_integral(x), speed_ * step(x),
                    -speed_ / ramp_ * step_1(x)};
        }
        return {speed_ * (t - value_t(0.5) * ramp_), speed_, 0.0};
    }

  private:

    time_law() = default;

    // smoother_step on [0, 1], its derivatives and its integral from 0
    static value_t step(value_t x) { return x * x * x * (x * (x * 6 - 15) + 10); }
    static value_t step_1(value_t x) { return 30 * x * x * (1 - x) * (1 - x); }
    static value_t step_2(value_t x) { return 60 * x * (1 - x) * (1 - 2 * x); }
    static value_t step_integral(value_t x)
    {
        return x * x * x * x * (x * (x - 3) + value_t(2.5));
    }

    value_t distance_{0.0};
    value_t duration_{0.0};
    value_t speed_{0.0}; // with the sign of the distance
    value_t ramp_{0.0};
    bool at_speed_{false};
};

/////////////////////////////////////////////////////////////////////////////////////////
// parts of a motion
/////////////////////////////////////////////////////////////////////////////////////////

namespace detail {

// M(t) = rexp(value/2 B) for a fixed generator B: it is its own twist per unit of value,
// in the body frame as in the world's, since it commutes with its exponential
template <int D>
motion_state<D>
along_generator(typename motion_algebra<D>::template twist<value_t> const& B,
                law_state const& u)
{
    return {pga::rexp(value_t(0.5) * u.value * B), u.rate * B, u.accel * B};
}

// the generator of a translation: M = rexp(1/2 B) shifts by the vector
inline bivec3dp shift_generator(vec3dp const& d)
{
    return value_t(2.0) * pga::rlog(pga::get_motor(vec3dp(d.x, d.y, d.z, 0.0)));
}
inline vec2dp shift_generator(vec2dp const& d)
{
    return value_t(2.0) * pga::rlog(pga::get_motor(vec2dp(d.x, d.y, 0.0)));
}

} // namespace detail

// the turn about a line, in the sense of get_motor(line, angle); any number of turns
inline motion_state3dp turning(bivec3dp const& line, law_state const& angle)
{
    if (!detail::has_weight(pga::weight_nrm_sq(line)))
        throw std::invalid_argument("turning: a line at infinity is no axis");
    return detail::along_generator<3>(pga::unitize(line), angle);
}
// the turn about a point, in the sense of get_motor(point, angle)
inline motion_state2dp turning(vec2dp const& point, law_state const& angle)
{
    if (!detail::has_weight(pga::weight_nrm_sq(point)))
        throw std::invalid_argument("turning: a direction is no point to turn about");
    return detail::along_generator<2>(pga::unitize(point), angle);
}

// the translation along a direction (x_dir_3dp, ...), whose length does not matter
inline motion_state3dp shifting(vec3dp const& direction, law_state const& distance)
{
    value_t const length = std::hypot(direction.x, direction.y, direction.z);
    if (!(length > 0.0) || !std::isfinite(length))
        throw std::invalid_argument("shifting: needs a direction");
    return detail::along_generator<3>(
        detail::shift_generator(vec3dp((1.0 / length) * direction)), distance);
}
inline motion_state2dp shifting(vec2dp const& direction, law_state const& distance)
{
    value_t const length = std::hypot(direction.x, direction.y);
    if (!(length > 0.0) || !std::isfinite(length))
        throw std::invalid_argument("shifting: needs a direction");
    return detail::along_generator<2>(
        detail::shift_generator(vec2dp((1.0 / length) * direction)), distance);
}

// the translation that puts the origin to p, for a position that follows any formula
inline motion_state3dp located(vec3d const& p, vec3d const& v = {}, vec3d const& a = {})
{
    return {pga::get_motor(vec3dp(p, 0.0)), detail::shift_generator(vec3dp(v, 0.0)),
            detail::shift_generator(vec3dp(a, 0.0))};
}
inline motion_state2dp located(vec2d const& p, vec2d const& v = {}, vec2d const& a = {})
{
    return {pga::get_motor(vec2dp(p, 0.0)), detail::shift_generator(vec2dp(v, 0.0)),
            detail::shift_generator(vec2dp(a, 0.0))};
}

// a pose that stays
inline motion_state3dp resting(mvec3dp_e const& M) { return {pga::unitize(M), {}, {}}; }
inline motion_state2dp resting(mvec2dp_u const& M) { return {pga::unitize(M), {}, {}}; }

/////////////////////////////////////////////////////////////////////////////////////////
// motions put together, and run by a law
/////////////////////////////////////////////////////////////////////////////////////////

// The motion B in the frame that A carries: the pose A.pose (x) B.pose. A's twist is read
// in B's frame, Omega_A' = rrev(B) Omega_A B, and B's joins it. That the frame it is read
// in turns with B adds rcmt(Omega_A', Omega_B) to its rate.
template <int D>
motion_state<D> compose(motion_state<D> const& A, motion_state<D> const& B)
{
    using algebra = detail::motion_algebra<D>;
    auto const back = pga::rrev(B.pose);
    auto const twist = algebra::moved(A.twist, back);
    return {pga::rgpr(A.pose, B.pose), twist + B.twist,
            algebra::moved(A.accel, back) + B.accel + pga::rcmt(twist, B.twist)};
}

// The motion s, known by a number of its own (the time of a curve, a distance), run by a
// law for that number; s is the motion at u.value.
template <int D> motion_state<D> timed(motion_state<D> const& s, law_state const& u)
{
    return {s.pose, u.rate * s.twist, (u.rate * u.rate) * s.accel + u.accel * s.twist};
}

// the velocity of the body's point X (given in the body frame, unitized), a direction in
// the world frame
template <int D, typename Point>
Point velocity_at(motion_state<D> const& s, Point const& X)
{
    return detail::motion_algebra<D>::moved_point(pga::rcmt(s.twist, X), s.pose);
}
// its acceleration
template <int D, typename Point>
Point acceleration_at(motion_state<D> const& s, Point const& X)
{
    return detail::motion_algebra<D>::moved_point(
        pga::rcmt(s.accel, X) + pga::rcmt(s.twist, pga::rcmt(s.twist, X)), s.pose);
}

/////////////////////////////////////////////////////////////////////////////////////////
// a curve by the distance travelled
/////////////////////////////////////////////////////////////////////////////////////////

// See the top of this header. The distance s is the integral of the point's speed g over
// the curve's time u. What is needed is the other way, u(s), with its derivatives 1 / g
// and -g' / g^3. They are taken from the curve itself; u(s) comes from a table, in which
// each panel holds the quintic through u and both derivatives at its ends. The panels are
// halved until the quintic gives the distance back to about 1e-12 of the length, in float
// to 16 roundings, 2e-6 of it (or to what the curve's own rounding leaves, if that is
// more), so at() costs one evaluation of the curve and no integration.
template <int D> class motion_path {

    using algebra = detail::motion_algebra<D>;

  public:

    using point_type = typename algebra::point;

    // by the distance of the body's point X, in the body frame
    explicit motion_path(motion_curve<D> curve, point_type const& X = algebra::origin()) :
        curve_{std::move(curve)}, point_{pga::unitize(X)}
    {
        auto const& t = curve_.times();
        value_t rough = 0.0; // the length, good enough to measure tolerances by
        for (std::size_t k = 0; k + 1 < t.size(); ++k)
            rough += length(t[k], t[k + 1]);
        mean_speed_ = rough / (curve_.t_end() - curve_.t_begin());
        knots_.push_back(knot_at(0.0, t.front()));
        // the third derivative of the curve jumps at the poses: no panel across one
        for (std::size_t k = 0; k + 1 < t.size(); ++k)
            add_panels(t[k + 1], rough, 0);
    }

    // of the whole curve, of one lap if it is closed
    value_t length() const { return knots_.back().s; }
    motion_curve<D> const& curve() const { return curve_; }
    point_type const& point() const { return point_; }

    // the curve's time where the point has travelled the distance s
    value_t time_at(value_t s) const
    {
        value_t laps = 0.0;
        if (curve_.is_closed()) {
            laps = std::floor(s / length());
            s -= laps * length();
        }
        value_t const slack =
            std::sqrt(std::numeric_limits<value_t>::epsilon()) * length();
        if (!(s >= -slack && s <= length() + slack)) {
            throw std::invalid_argument("motion_path: the distance " + std::to_string(s) +
                                        " is outside the path, 0 to " +
                                        std::to_string(length()));
        }
        s = std::clamp(s, value_t(0.0), length());
        auto const after =
            std::upper_bound(knots_.begin(), knots_.end(), s,
                             [](value_t v, knot const& k) { return v < k.s; });
        std::size_t const k = std::clamp(std::size_t(after - knots_.begin()),
                                         std::size_t(1), knots_.size() - 1) -
                              std::size_t(1);
        return laps * (curve_.t_end() - curve_.t_begin()) +
               quintic(knots_[k], knots_[k + 1], s);
    }

    // the motion where the point has travelled the distance s, its derivatives by the
    // distance: the point moves at the speed one
    motion_state<D> at(value_t s) const { return at(law_state{s, 1.0, 0.0}); }

    // the motion run by a law for the distance
    motion_state<D> at(law_state const& way) const
    {
        value_t const u = time_at(way.value);
        motion_state<D> const s = curve_.at(u);
        auto const [g, g_u] = speed(s);
        return timed(s,
                     law_state{u, way.rate / g,
                               way.accel / g - way.rate * way.rate * g_u / (g * g * g)});
    }

  private:

    struct knot {
        value_t s, u, u_s, u_ss;
    };

    // the point's speed by the curve's time, and its derivative
    std::array<value_t, 2> speed(motion_state<D> const& s) const
    {
        auto const v = pga::rcmt(s.twist, point_);
        auto const a = pga::rcmt(s.accel, point_) + pga::rcmt(s.twist, v);
        value_t const g = algebra::size(v);
        return {g, (g > 0.0) ? algebra::scalar(v, a) / g : value_t(0.0)};
    }

    knot knot_at(value_t s, value_t u) const
    {
        auto const [g, g_u] = speed(curve_.at(u));
        if (!(g > value_t(1.0e-5) * mean_speed_)) {
            throw std::invalid_argument(
                "motion_path: the point stands still at the curve's time " +
                std::to_string(u) +
                ", there is no distance to go by; take a curve with curve_ends::free, or "
                "another point of the body");
        }
        return {s, u, value_t(1.0) / g, -g_u / (g * g * g)};
    }

    // the distance between two times of one segment
    value_t length(value_t from, value_t to) const
    {
        auto const& rule = detail::gauss_legendre12();
        value_t const half = value_t(0.5) * (to - from);
        value_t sum = 0.0;
        for (std::size_t i = 0; i < rule.x.size(); ++i) {
            value_t const u = from + half * (rule.x[i] + value_t(1.0));
            sum += rule.w[i] * speed(curve_.at(u))[0];
        }
        return half * sum;
    }

    // u at the distance s between two knots. Where the point nearly stops, a panel can be
    // shorter than the distance is known: its ends may have the same s, and its time is
    // kept between theirs.
    static value_t quintic(knot const& a, knot const& b, value_t s)
    {
        value_t const L = b.s - a.s;
        if (!(L > 0.0)) return b.u;
        value_t const x = (s - a.s) / L, y = value_t(1.0) - x;
        value_t const x3 = x * x * x, y3 = y * y * y;
        // the quintic Hermite basis, for the left end and, mirrored, for the right one
        value_t const value_a = y3 * (1 + 3 * x + 6 * x * x);
        value_t const slope_a = y3 * x * (1 + 3 * x);
        value_t const bend_a = value_t(0.5) * y3 * x * x;
        value_t const value_b = x3 * (1 + 3 * y + 6 * y * y);
        value_t const slope_b = -x3 * y * (1 + 3 * y);
        value_t const bend_b = value_t(0.5) * x3 * y * y;
        value_t const u = value_a * a.u + value_b * b.u +
                          L * (slope_a * a.u_s + slope_b * b.u_s) +
                          L * L * (bend_a * a.u_ss + bend_b * b.u_ss);
        return std::clamp(u, a.u, b.u);
    }

    // What the rounding of the curve makes of a distance near the time u, over a time
    // `span`: u itself is rounded, which counts where the times are far from zero, and
    // the point's velocity is a sum whose parts can cancel, the turning times the point's
    // distance from the body's origin and the velocity there.
    value_t rounding_near(value_t u, value_t span) const
    {
        motion_state<D> const s = curve_.at(u);
        value_t const parts =
            value_t(pga::weight_nrm(s.twist)) * value_t(pga::bulk_nrm(point_)) +
            value_t(pga::bulk_nrm(s.twist));
        return std::numeric_limits<value_t>::epsilon() *
               (std::abs(u) * speed(s)[0] + span * parts);
    }

    // the panels from the last knot to the time `to`, by halves until they are good
    void add_panels(value_t to, value_t whole, int depth)
    {
        knot const from = knots_.back();
        value_t const L = length(from.u, to);
        knot const next = knot_at(from.s + L, to);
        // no halving gets below the curve's own rounding
        value_t const tol = std::max(
            whole * std::max(value_t(4.0e3 * std::numeric_limits<double>::epsilon()),
                             value_t(16.0) * std::numeric_limits<value_t>::epsilon()),
            value_t(4.0) * std::max(rounding_near(from.u, to - from.u),
                                    rounding_near(to, to - from.u)));
        bool good = true;
        for (value_t const x : {value_t(0.25), value_t(0.5), value_t(0.75)}) {
            if (L <= tol) break; // no error in it can be larger
            value_t const u = quintic(from, next, from.s + x * L);
            good = good && u > from.u && u < to &&
                   std::abs(length(from.u, u) - x * L) <= tol;
        }
        if (good) {
            knots_.push_back(next);
            return;
        }
        if (depth > 30) {
            throw std::runtime_error(
                "motion_path: the point all but stops near the curve's "
                "time " +
                std::to_string(from.u) + ", its way has no usable length there");
        }
        value_t const middle = value_t(0.5) * (from.u + to);
        add_panels(middle, whole, depth + 1);
        add_panels(to, whole, depth + 1);
    }

    motion_curve<D> curve_;
    point_type point_;
    value_t mean_speed_{0.0};
    std::vector<knot> knots_;
};
using motion_path2dp = motion_path<2>;
using motion_path3dp = motion_path<3>;

} // namespace hd::ga
