"""A plane (PGA3DP) or a line (PGA2DP) from its normal and a point, and the normal back."""
from __future__ import annotations

import math

import pytest

from ga_py import ega, pga


def test_plane_known_answer():
    # the plane z = 2; the point defaults to the origin
    e3 = pga.vec3dp(0, 0, 1, 0)
    plane = pga.plane_from_normal(e3, pga.vec3dp(0, 0, 2, 1))
    assert plane == pga.trivec3dp(0, 0, 1, -2)
    assert pga.plane_from_normal(e3) == pga.trivec3dp(0, 0, 1, 0)
    assert pga.normal_from_plane(plane) == e3
    assert pga.sup(plane) == pga.vec3dp(0, 0, 2, 1)


def test_line_known_answer():
    # the line y = 2; its normal lies to the right of its direction
    e2 = pga.vec2dp(0, 1, 0)
    line = pga.line_from_normal(e2, pga.vec2dp(0, 2, 1))
    assert line == pga.bivec2dp(-1, 0, 2)
    assert pga.line_from_normal(e2) == pga.bivec2dp(-1, 0, 0)
    assert pga.normal_from_line(line) == e2
    assert pga.sup(line) == pga.vec2dp(0, 2, 1)


def test_length_and_weight_move_nothing():
    n = pga.vec3dp(2, -1, 2, 0)
    plane = pga.plane_from_normal(n, pga.vec3dp(1, -1, 1.2, 2))
    unit = pga.normal_from_plane(3.0 * plane)
    assert (unit.x, unit.y, unit.z) == pytest.approx((2 / 3, -1 / 3, 2 / 3))
    assert plane.w == pytest.approx(-(2 * 0.5 + 0.5 + 2 * 0.6) / 3)
    assert pga.is_close(pga.plane_from_normal(unit, pga.sup(plane)), plane)

    line = pga.line_from_normal(pga.vec2dp(3, 4, 0), pga.vec2dp(1, 2, 1))
    assert (line.x, line.y, line.z) == pytest.approx((-0.8, 0.6, 11 / 5))
    assert math.hypot(line.x, line.y) == pytest.approx(1.0)


def test_euclidean_arguments():
    # coordinates only: the first argument is a direction, the second one a point, alone
    # and beside a projective one; vector3d and point3d are vec3d as well
    n, P = pga.vec3dp(2, -1, 2, 0), pga.vec3dp(0.5, 1.5, -0.7, 1)
    plane = pga.plane_from_normal(n, P)
    for normal in (n, ega.vec3d(2, -1, 2), pga.vector3d(2, -1, 2)):
        for point in (P, ega.vec3d(0.5, 1.5, -0.7), pga.point3d(0.5, 1.5, -0.7)):
            assert pga.plane_from_normal(normal, point) == plane
        assert pga.plane_from_normal(normal) == pga.plane_from_normal(n)

    n, P = pga.vec2dp(3, 4, 0), pga.vec2dp(1, 2, 1)
    line = pga.line_from_normal(n, P)
    for normal in (n, ega.vec2d(3, 4), pga.vector2d(3, 4)):
        for point in (P, ega.vec2d(1, 2), pga.point2d(1, 2)):
            assert pga.line_from_normal(normal, point) == line
        assert pga.line_from_normal(normal) == pga.line_from_normal(n)


def test_refused_inputs():
    point, e3 = pga.vec3dp(0, 0, 2, 1), pga.vec3dp(0, 0, 1, 0)
    with pytest.raises(ValueError, match="the normal carries weight"):
        pga.plane_from_normal(point, e3)  # the arguments exchanged
    with pytest.raises(ValueError, match="the normal carries weight"):
        pga.line_from_normal(pga.vec2dp(0, 2, 1), pga.vec2dp(0, 1, 0))
    with pytest.raises(RuntimeError):
        pga.plane_from_normal(pga.vec3dp(0, 0, 0, 0), point)
    with pytest.raises(RuntimeError):
        pga.normal_from_plane(pga.trivec3dp(0, 0, 0, 1))  # the plane at infinity
