"""Rotation and motion matrices handed over as NumPy arrays.

``get_rotor_from_matrix``, ``get_motor_from_matrix`` and ``polar_decomposition`` read a
matrix entry by entry, so its layout in memory does not matter: a list of rows, an array
stored by rows or by columns, a transposed one and a block of a larger one give the same
result, to the last bit.
"""
from __future__ import annotations

import numpy as np
import pytest

import ga_py
from ga_py import ega, pga

ROTOR = ega.get_rotor(ega.bivec3d(0.2, 0.5, -0.7), 0.8)
MOTOR = pga.rgpr(
    pga.get_motor(pga.vec3dp(0.4, -0.3, 2.0, 0.0)),
    pga.get_motor(
        pga.wdg(pga.vec3dp(1.0, -2.0, 0.5, 1.0), pga.vec3dp(0.3, 0.9, 0.4, 0.0)), 0.7
    ),
)


def layouts(rows):
    """The matrix ``rows`` as a list and as arrays of five layouts."""
    c = np.array(rows, dtype=np.float64)
    n = c.shape[0]
    larger = np.full((n + 2, n + 2), np.nan)
    larger[1 : n + 1, 1 : n + 1] = c
    return {
        "list": rows,
        "by rows": c,
        "by columns": np.asfortranarray(c),
        "transposed": np.array(c.T).T,
        "block by rows": larger[1 : n + 1, 1 : n + 1],
        "block by columns": np.asfortranarray(larger)[1 : n + 1, 1 : n + 1],
    }


def coefficients(x):
    return np.asarray(x).tolist()


LAYOUTS = list(layouts([[1.0, 0.0], [0.0, 1.0]]))


@pytest.mark.parametrize("layout", LAYOUTS)
def test_rotor_from_matrix(layout):
    for rotor in (ROTOR, ega.get_rotor(ega.I_2d, 0.8)):
        rows = ega.rotation_matrix(rotor)
        want = ega.get_rotor_from_matrix(rows)
        got = ega.get_rotor_from_matrix(layouts(rows)[layout])
        assert type(got) is type(rotor)
        assert coefficients(got) == coefficients(want)


@pytest.mark.parametrize("layout", LAYOUTS)
def test_motor_from_matrix(layout):
    for motor in (MOTOR, pga.get_motor(pga.vec2dp(1.5, -0.5, 1.0), 0.7)):
        rows = pga.motion_matrix(motor)
        want = pga.get_motor_from_matrix(rows)
        got = pga.get_motor_from_matrix(layouts(rows)[layout])
        assert type(got) is type(motor)
        assert coefficients(got) == coefficients(want)


@pytest.mark.parametrize("layout", LAYOUTS)
def test_polar_decomposition(layout):
    for rows in (
        [[2.0, 0.3], [-0.4, 1.5]],
        [[2.0, 0.3, -0.1], [-0.4, 1.5, 0.6], [0.2, -0.3, 0.8]],
    ):
        turn, stretch = ega.polar_decomposition(rows)
        got_turn, got_stretch = ega.polar_decomposition(layouts(rows)[layout])
        assert coefficients(got_turn) == coefficients(turn)
        assert got_stretch == stretch


def test_the_transposed_matrix_is_the_opposite_turn():
    rows = np.array(ega.rotation_matrix(ROTOR))
    opposite = ega.get_rotor_from_matrix(rows.T)
    assert np.allclose(np.asarray(opposite), np.asarray(ega.rev(ROTOR)), atol=1e-14)


def test_single_precision_needs_its_own_tolerance():
    single = np.array(ega.rotation_matrix(ROTOR), dtype=np.float32)
    with pytest.raises(ValueError, match="not orthonormal"):
        ega.get_rotor_from_matrix(single)
    got = ega.get_rotor_from_matrix(single, tol=1e-6)
    assert np.allclose(np.asarray(got), np.asarray(ROTOR), atol=1e-6)


def test_a_matrix_of_another_size_is_refused():
    for shape in ((3, 4), (4, 4), (9,)):
        with pytest.raises(TypeError):
            ega.get_rotor_from_matrix(np.zeros(shape))
