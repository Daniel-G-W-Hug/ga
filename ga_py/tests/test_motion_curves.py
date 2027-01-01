"""Smooth motions through given poses and motions built from parts, through the bindings
(ga_py/src/bindings_motion.cpp; ga/ga_usr_motion_curves.hpp, ga/ga_usr_motion_laws.hpp).

The C++ suite gates the mathematics (ga_pga_test, "PGA motion curves" and the motion
laws). Here every class and function is called from Python and checked against what it has
to satisfy: a pose met, a derivative taken by differences, a closed form.
"""

import math

import numpy as np
import pytest

import ga_py
from ga_py import ega, pga

ends = ga_py.curve_ends
TIMES = [0.0, 1.0, 2.5, 3.0]


def numbers(x):
    """the components of a ga_py value as an array"""
    return np.array(x, dtype=float)


def about(direction, angle):
    axis = pga.wdg(pga.O_3dp, pga.vec3dp(*direction, 0.0))
    return pga.get_motor(pga.unitize(axis), angle)


def pose3(x, y, z, angle, direction=(0.0, 0.0, 1.0)):
    return pga.rgpr(pga.get_motor(pga.vec3dp(x, y, z, 0.0)), about(direction, angle))


def pose2(x, y, angle):
    return pga.rgpr(pga.get_motor(pga.vec2dp(x, y, 0.0)), pga.get_motor(pga.O_2dp, angle))


# built anew for every test: values of ga_py kept in the module would outlive the
# extension at the end of the run, which nanobind reports as leaked
def poses3():
    return [pose3(0, 0, 0, 0.0), pose3(1, 0.3, 0.2, 0.7), pose3(2, 1, 0.1, 1.5, (1, 1, 2)),
            pose3(1.5, 2, 0.4, 2.0, (0, 1, 1))]


def poses2():
    return [pose2(0, 0, 0.0), pose2(1, 0.3, 0.7), pose2(2, 1, 1.5), pose2(1.5, 2, 2.0)]


@pytest.fixture(params=["2dp", "3dp"])
def case(request):
    """the curve and the path class, poses, the motion of a point, and a body point"""
    if request.param == "2dp":
        return (pga.motion_curve2dp, pga.motion_path2dp, poses2(), pga.move2dp,
                pga.vec2dp(0.3, -0.2, 1.0))
    return (pga.motion_curve3dp, pga.motion_path3dp, poses3(), pga.move3dp,
            pga.vec3dp(0.3, -0.2, 0.5, 1.0))


def test_curve_meets_poses_and_is_smooth(case):
    curve_type, path_type, poses, move, X = case
    c = curve_type(TIMES, poses, ends.free)
    assert (c.t_begin(), c.t_end(), c.times()) == (0.0, 3.0, TIMES)
    assert not c.is_closed()
    assert len(c.twists()) == len(poses)
    for t, M in zip(TIMES, poses):
        assert numbers(move(X, c.at(t).pose)) == pytest.approx(numbers(move(X, M)),
                                                               abs=1e-13)
    # twist and accel continuous across an inner pose, the accel zero at free ends
    eps = 1e-9
    for t in TIMES[1:-1]:
        a, b = c.at(t - eps), c.at(t + eps)
        assert numbers(a.twist) == pytest.approx(numbers(b.twist), abs=1e-7)
        assert numbers(a.accel) == pytest.approx(numbers(b.accel), abs=1e-6)
    assert numbers(c.at(0.0).accel) == pytest.approx(0.0, abs=1e-11)


def test_velocity_and_acceleration_are_derivatives(case):
    curve_type, path_type, poses, move, X = case
    c = curve_type(TIMES, poses, ends.free)
    h = 1e-4
    for t in (0.4, 1.7, 2.8):
        before, at, after = (numbers(move(X, c.at(u).pose)) for u in (t - h, t, t + h))
        assert numbers(pga.velocity_at(c.at(t), X)) == pytest.approx(
            (after - before) / (2 * h), abs=1e-6)
        assert numbers(pga.acceleration_at(c.at(t), X)) == pytest.approx(
            (after - 2 * at + before) / h**2, abs=1e-5)


def test_ends_at_rest_given_and_closed(case):
    curve_type, path_type, poses, move, X = case
    rest = curve_type(TIMES, poses, ends.at_rest)
    assert numbers(rest.at(0.0).twist) == pytest.approx(0.0, abs=1e-15)
    assert numbers(rest.at(3.0).twist) == pytest.approx(0.0, abs=1e-15)

    first, last = rest.at(1.0).twist, rest.at(2.5).twist
    given = curve_type(TIMES, poses, first, last)
    assert numbers(given.at(0.0).twist) == pytest.approx(numbers(first), abs=1e-14)
    assert numbers(given.at(3.0).twist) == pytest.approx(numbers(last), abs=1e-14)

    # the twists a curve has found, given back to it, make the same curve
    again = curve_type(times=TIMES, poses=poses, twists=rest.twists())
    assert numbers(again.at(1.9).pose) == pytest.approx(numbers(rest.at(1.9).pose),
                                                        abs=1e-14)

    closed = curve_type(TIMES, poses[:3] + poses[:1], ends=ends.closed)
    assert closed.is_closed()
    assert numbers(move(X, closed.at(0.6).pose)) == pytest.approx(
        numbers(move(X, closed.at(6.6).pose)), abs=1e-12)  # two laps later


def test_path_runs_at_the_speed_asked_for(case):
    curve_type, path_type, poses, move, X = case
    path = path_type(curve_type(TIMES, poses, ends.free), X)
    law = ga_py.time_law.at_speed(path.length(), 0.5, 0.3)
    assert law.distance() == path.length()
    speeds = [np.linalg.norm(numbers(pga.velocity_at(path.at(law.at(t)), X)))
              for t in np.linspace(0.31, law.duration() - 0.31, 9)]
    assert speeds == pytest.approx([0.5] * 9, rel=1e-10)
    assert path.time_at(0.0) == 0.0
    assert path.time_at(path.length()) == pytest.approx(3.0, abs=1e-12)
    # by the distance itself: the point moves at unit speed
    assert np.linalg.norm(numbers(pga.velocity_at(path.at(0.7), X))) == pytest.approx(1.0)
    assert path.curve().times() == TIMES
    assert numbers(path.point()) == pytest.approx(numbers(X))
    # without a point, that of the body's origin: another length
    assert path_type(path.curve()).length() != pytest.approx(path.length(), rel=1e-3)


def test_time_laws():
    jerk = ga_py.time_law.in_time(2.0, 4.0)
    u = jerk.at(2.0)
    assert (u.value, u.rate, u.accel) == pytest.approx((1.0, 15 / 8 * 2.0 / 4.0, 0.0))
    assert (jerk.at(-1.0).value, jerk.at(9.0).value) == (0.0, 2.0)
    speed = ga_py.time_law.at_speed(-3.0, 1.5, 0.5)
    assert speed.at(1.0).rate == pytest.approx(-1.5)
    assert speed.duration() == pytest.approx(3.0 / 1.5 + 0.5)
    v = ga_py.law_state(value=1.0, rate=2.0).offset_by(0.5)
    assert (v.value, v.rate, v.accel) == (1.5, 2.0, 0.0)
    v.accel = 3.0
    assert repr(v) == "law_state(value=1.5, rate=2, accel=3)"
    with pytest.raises(ValueError, match="duration above zero"):
        ga_py.time_law.in_time(1.0, 0.0)


def test_parts_three_turns_along_a_straight_line():
    angle = ga_py.time_law.at_speed(3 * 2 * math.pi, 4.0, 0.5)
    way = ga_py.time_law.in_time(0.8, angle.duration())
    axis = pga.wdg(pga.O_3dp, pga.vec3dp(0.0, 0.0, 1.0, 0.0))

    def motion(t):
        return pga.compose(pga.shifting(pga.vec3dp(1.0, 0.0, 0.0, 0.0), way.at(t)),
                           pga.turning(axis, angle.at(t)))

    for t in (0.3, 1.9, 4.0):
        origin = pga.move3dp(pga.O_3dp, motion(t).pose)
        assert numbers(origin) == pytest.approx([way.at(t).value, 0, 0, 1], abs=1e-14)
        v = pga.velocity_at(motion(t), pga.O_3dp)
        assert numbers(v) == pytest.approx([way.at(t).rate, 0, 0, 0], abs=1e-13)
        tip = pga.velocity_at(motion(t), pga.vec3dp(1.0, 0.0, 0.0, 1.0))
        assert np.hypot(tip.x - v.x, tip.y) == pytest.approx(angle.at(t).rate)


def test_parts_in_the_plane_and_the_rest():
    u = ga_py.law_state(math.pi / 2, 2.0, 0.0)
    turn = pga.turning(pga.vec2dp(1.0, 0.0, 1.0), u)
    assert numbers(pga.move2dp(pga.O_2dp, turn.pose)) == pytest.approx([1, -1, 1])
    shift = pga.shifting(pga.vec2dp(0.0, 2.0, 0.0), ga_py.law_state(1.0, 3.0))
    still = pga.resting(pose2(1.0, 2.0, 0.3))
    assert numbers(still.twist) == pytest.approx(0.0)
    assert numbers(pga.compose(shift, still).pose) == pytest.approx(
        numbers(pga.rgpr(shift.pose, still.pose)))

    p = pga.located(ega.vec3d(1, 2, 3), v=ega.vec3d(4, 5, 6))
    assert numbers(pga.velocity_at(p, pga.O_3dp)) == pytest.approx([4, 5, 6, 0])
    assert numbers(pga.velocity_at(pga.located(ega.vec2d(1, 2), ega.vec2d(3, 4)),
                                   pga.O_2dp)) == pytest.approx([3, 4, 0])

    # run by a law: the twist times the rate
    fast = pga.timed(p, ga_py.law_state(0.0, 2.0))
    assert numbers(fast.twist) == pytest.approx(2 * numbers(p.twist))


def test_printing():
    """f-strings as for every class: the specification goes to each number"""
    c = pga.motion_curve3dp(TIMES, poses3(), ends.free)
    assert str(c) == "motion_curve3dp(4 poses, t = 0 .. 3)"
    assert f"{c:.1f}" == "motion_curve3dp(4 poses, t = 0.0 .. 3.0)"
    loop = pga.motion_curve2dp(TIMES, poses2()[:3] + poses2()[:1], ends.closed)
    assert repr(loop) == "motion_curve2dp(4 poses, t = 0 .. 3, closed)"
    path = pga.motion_path3dp(c)
    assert f"{path:.3f}" == f"motion_path3dp(4 poses, length {path.length():.3f})"
    s = pga.motion_state2dp(pga.mvec2dp_u(0, 0, 0, 1), pga.vec2dp(1, 2, 3))
    assert f"{s:.1f}" == ("motion_state2dp(pose=MVec2dp_U(0.0,0.0,0.0,1.0), "
                          "twist=Vec2dp(1.0,2.0,3.0), accel=Vec2dp(0.0,0.0,0.0))")
    assert f"{ga_py.time_law.in_time(2, 4):.1f}" == "time_law(distance=2.0, duration=4.0)"
    assert f"{ga_py.law_state(1.0):.2f}" == "law_state(value=1.00, rate=0.00, accel=0.00)"
    with pytest.raises(ValueError):
        f"{c:nonsense}"


def test_states_are_values_and_wrong_input_is_refused():
    s = pga.motion_state3dp(poses3()[1])
    assert numbers(s.twist) == pytest.approx(0.0)
    s.twist = pga.bivec3dp(0, 0, 1, 0, 0, 0)
    assert s.twist.vz == 1.0
    assert repr(s).startswith("motion_state3dp(pose=MVec3dp_E(")
    with pytest.raises(ValueError):
        pga.motion_curve3dp([0.0], poses3()[:1], ends.free)
    with pytest.raises(ValueError):
        pga.motion_curve3dp([0.0, 1.0, 1.0, 2.0], poses3(), ends.free)
    with pytest.raises(TypeError):
        pga.motion_curve3dp(TIMES, poses2(), ends.free)  # the motors of the plane
