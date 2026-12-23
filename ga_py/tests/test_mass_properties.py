"""The mass properties of a closed triangle mesh, through the bindings.

The C++ test suite gates the mathematics (ga_appl3dp_test, suite "PGA3DP: mass properties
of a closed mesh"); this file checks that the Python surface reaches it: the hand-bound
get_mesh_inertia and make_body_from_mesh with their NumPy inputs, the generated records
mesh_mass_properties3dp and principal_axes3dp, and the generated move_inertia and
principal_axes. References are closed forms and numpy, not values copied from the C++
output.
"""

import numpy as np
import pytest

from ga_py import pga

# the L-shaped bracket: the L with the corners (0,0), (3,0), (3,1), (1,1), (1,3), (0,3)
# extruded over 0 <= z <= 1 -- the boxes 3 x 1 x 1 and 1 x 2 x 1 joined, 20 triangles
_L = [(0, 0), (3, 0), (3, 1), (1, 1), (1, 3), (0, 3)]
BRACKET_V = np.array([[x, y, z] for z in (0.0, 1.0) for (x, y) in _L], dtype=float)
_fan = [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5)]
BRACKET_T = np.array(
    [t for a, b, c in _fan for t in ((a, c, b), (6 + a, 6 + b, 6 + c))]
    + [t for i in range(6) for t in ((i, (i + 1) % 6, 6 + (i + 1) % 6),
                                     (i, 6 + (i + 1) % 6, 6 + i))],
    dtype=np.int64)

# its exact properties by its two boxes, density 1
BRACKET_J = np.array([[121 / 30, 9 / 5, 0], [9 / 5, 121 / 30, 0], [0, 0, 217 / 30]])


def tensor(I):
    """the tensor J of an inertia map (its angular block, L = J omega)"""
    return np.array([[I[(3 + i, j)] for j in range(3)] for i in range(3)])


def test_the_bracket_against_its_closed_form():
    p = pga.get_mesh_inertia(BRACKET_V, BRACKET_T)
    assert p.volume == pytest.approx(5.0, rel=1e-14)
    assert p.mass == pytest.approx(5.0, rel=1e-14)
    c = p.center
    assert np.allclose([c.x, c.y, c.z, c.w], [1.1, 1.1, 0.5, 1.0], rtol=0, atol=1e-14)
    assert np.allclose(tensor(p.inertia), BRACKET_J, rtol=0, atol=1e-13)
    # the mass block of the map
    assert p.inertia[(0, 3)] == pytest.approx(5.0, rel=1e-14)
    # the record prints and compares
    assert "mesh_mass_properties3dp(" in repr(p)
    assert p == pga.get_mesh_inertia(BRACKET_V, BRACKET_T)


def test_density_and_the_volume_against_numpy():
    # a tetrahedron in general position; the volume as numpy's determinant
    v = np.array([[0.3, -0.2, 0.1], [1.4, 0.3, -0.2], [0.2, 1.1, 0.4], [0.5, 0.4, 1.6]])
    t = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]], dtype=np.int64)
    g = v.mean(axis=0)
    for f in t:  # orient outward
        if np.linalg.det(np.array([v[f[0]] - g, v[f[1]] - g, v[f[2]] - g])) < 0:
            f[1], f[2] = f[2], f[1]
    volume = abs(np.linalg.det(np.array([v[1] - v[0], v[2] - v[0], v[3] - v[0]]))) / 6
    p = pga.get_mesh_inertia(v, t, 2.5)
    assert p.volume == pytest.approx(volume, rel=1e-14)
    assert p.mass == pytest.approx(2.5 * volume, rel=1e-14)
    assert np.allclose([p.center.x, p.center.y, p.center.z], g, rtol=0, atol=1e-14)
    # about the centroid C = V/20 sum (x_i - g)(x_i - g)^T (NFCM Ex. 7-2.18), J = tr(C) - C
    r = v - g
    C = 2.5 * volume / 20 * r.T @ r
    assert np.allclose(tensor(p.inertia), np.trace(C) * np.eye(3) - C, rtol=0, atol=1e-14)


def test_other_index_and_float_dtypes_are_converted():
    p = pga.get_mesh_inertia(BRACKET_V.astype(np.float32), BRACKET_T.astype(np.int32))
    assert p.volume == pytest.approx(5.0, rel=1e-6)


def test_a_body_from_the_mesh():
    b = pga.make_body_from_mesh(BRACKET_V, BRACKET_T, 2.0)
    p = pga.get_mesh_inertia(BRACKET_V, BRACKET_T, 2.0)
    assert b.mass == pytest.approx(10.0, rel=1e-14)
    assert np.allclose(tensor(b.I), tensor(p.inertia), rtol=0, atol=1e-13)


def test_principal_axes_of_the_bracket():
    p = pga.get_mesh_inertia(BRACKET_V, BRACKET_T)
    a = pga.principal_axes(p.inertia)
    assert sorted(a.moments) == pytest.approx(sorted(np.linalg.eigvalsh(BRACKET_J)),
                                              rel=1e-14)
    # the map turned into the principal frame is diagonal, the moments on its diagonal
    Ip = pga.move_inertia(p.inertia, pga.rrev(a.motor))
    J = tensor(Ip)
    assert np.allclose(J, np.diag(a.moments), rtol=0, atol=1e-13)
    # falsifier: in the mesh's axes it is not
    assert abs(tensor(p.inertia)[0, 1]) == pytest.approx(9 / 5, rel=1e-14)
    assert "principal_axes3dp(" in repr(a)


def test_move_inertia_moves_a_point_mass():
    M = pga.rexp(pga.bivec3dp(0.3, -0.5, 0.2, 0.7, -0.1, 0.4))
    X = pga.vec3dp(0.4, -1.2, 0.7, 1.0)
    moved = pga.move_inertia(pga.get_point_inertia(2.3, X), M)
    expected = pga.get_point_inertia(2.3, pga.move3dp(X, M))
    a = np.array([[moved[(i, j)] for j in range(6)] for i in range(6)])
    b = np.array([[expected[(i, j)] for j in range(6)] for i in range(6)])
    assert np.allclose(a, b, rtol=0, atol=1e-13)


def test_the_refusals():
    flipped = BRACKET_T.copy()
    flipped[0, 1], flipped[0, 2] = flipped[0, 2], flipped[0, 1]
    with pytest.raises(ValueError, match="used twice in one direction"):
        pga.get_mesh_inertia(BRACKET_V, flipped)
    with pytest.raises(ValueError, match="the mesh is not closed"):
        pga.get_mesh_inertia(BRACKET_V, BRACKET_T[:-1])
    with pytest.raises(ValueError, match="the volume is not positive"):
        pga.get_mesh_inertia(BRACKET_V, BRACKET_T[:, ::-1].copy())
    negative = BRACKET_T.copy()
    negative[0, 0] = -1
    with pytest.raises(ValueError, match="the triangle index -1 refers to no vertex"):
        pga.get_mesh_inertia(BRACKET_V, negative)
    with pytest.raises(ValueError, match="the density must be positive"):
        pga.get_mesh_inertia(BRACKET_V, BRACKET_T, 0.0)
    # the wrong shape is refused by the binding's signature
    with pytest.raises(TypeError):
        pga.get_mesh_inertia(BRACKET_V[:, :2].copy(), BRACKET_T)
