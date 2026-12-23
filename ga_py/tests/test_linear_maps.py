"""The linear maps and the pinhole camera of ga_usr_linear_maps.hpp, through the bindings.

The C++ test suite gates the mathematics (ga_pga_test, suite "linear maps"); this file
checks that the Python surface reaches it: the hand-bound classes linear_map3dp,
linear_map2dp (ga_py.pga), linear_map3d (ga_py.ega) and camera3dp (ga_py.pga), their
constructors and accessors, the generated free functions that take them (apply, compose,
transpose, adjugate, inverse, project, center, back_project, line_matrix, plane_matrix)
and the hand-bound grade_matrix(f, k). References are numpy's matrix algebra and closed
forms, not values copied from the C++ output.
"""

import numpy as np
import pytest

from ga_py import ega, pga

MATRIX4 = [[2.0, 1.0, 0.0, 3.0], [0.0, 1.0, 4.0, 1.0], [1.0, 0.0, 1.0, 2.0],
           [0.5, 0.0, 0.0, 1.0]]
MATRIX3 = [[2.0, 1.0, 0.0], [0.0, 1.0, 4.0], [1.0, 0.0, 1.0]]


def vec(v):
    return np.array([v.x, v.y, v.z, v.w]) if hasattr(v, "w") else np.array([v.x, v.y, v.z])


def bivec3dp(B):
    return np.array([B.vx, B.vy, B.vz, B.mx, B.my, B.mz])


def trivec3dp(t):
    return np.array([t.x, t.y, t.z, t.w])


def test_linear_map3dp_points_det_and_grade_matrices():
    f = pga.linear_map3dp(MATRIX4)
    m = np.array(MATRIX4)
    assert f.det() == pytest.approx(np.linalg.det(m), rel=1e-14)
    X = pga.vec3dp(0.3, -0.2, 0.7, 1.0)
    assert np.allclose(vec(pga.apply(f, X)), m @ vec(X), rtol=0, atol=1e-14)
    assert np.array_equal(np.array(pga.grade_matrix(f, 1)), m)
    assert np.array(pga.grade_matrix(f, 2)).shape == (6, 6)
    assert np.array(pga.grade_matrix(f, 3)).shape == (4, 4)
    with pytest.raises(IndexError):
        pga.grade_matrix(f, 4)
    with pytest.raises(IndexError):
        f.vec_image(4)
    assert repr(f).startswith("LinearMap3dp([[2, 1, 0, 3]")
    assert f"{f:.1f}".startswith("LinearMap3dp([[2.0, 1.0")


def test_linear_map3dp_exomorphism_inverse_adjugate():
    f = pga.linear_map3dp(MATRIX4)
    a, b, c = pga.vec3dp(1.0, 2.0, 0.5, 1.0), pga.vec3dp(-1.0, 0.3, 2.0, 0.5), \
        pga.vec3dp(0.2, -0.7, 1.1, 2.0)
    # the exomorphism keeps the wedge: lines and planes
    L = pga.wdg(a, b)
    assert np.allclose(bivec3dp(pga.apply(f, L)),
                       bivec3dp(pga.wdg(pga.apply(f, a), pga.apply(f, b))), atol=1e-13)
    P = pga.wdg(L, c)
    assert np.allclose(trivec3dp(pga.apply(f, P)),
                       trivec3dp(pga.wdg(pga.wdg(pga.apply(f, a), pga.apply(f, b)),
                                         pga.apply(f, c))), atol=1e-13)
    # the inverse undoes the map at every grade; f after its adjugate is det(f) Id
    fi = pga.inverse(f)
    assert np.allclose(vec(pga.apply(fi, pga.apply(f, a))), vec(a), atol=1e-13)
    assert np.allclose(bivec3dp(pga.apply(fi, pga.apply(f, L))), bivec3dp(L), atol=1e-13)
    assert np.allclose(trivec3dp(pga.apply(fi, pga.apply(f, P))), trivec3dp(P), atol=1e-13)
    fa = np.array(pga.grade_matrix(pga.compose(f, pga.adjugate(f)), 1))
    assert np.allclose(fa, f.det() * np.eye(4), atol=1e-13)
    # the transpose is the transposed matrix
    assert np.array_equal(np.array(pga.grade_matrix(pga.transpose(f), 1)),
                          np.array(MATRIX4).T)


def test_linear_map3dp_singular_refused():
    m = [[2.0, 1.0, 0.0, 3.0], [0.0, 1.0, 4.0, 1.0], [1.0, 0.0, 1.0, 1.0],
         [0.5, 0.0, 0.0, 0.5]]  # column 4 = column 1 + column 2
    s = pga.linear_map3dp(m)
    assert s.det() == 0.0
    with pytest.raises(RuntimeError, match="linear map is degenerate"):
        pga.inverse(s)
    pga.adjugate(s)  # exists for a singular map


def test_motor_map_moves_every_grade():
    M = pga.rexp(pga.bivec3dp(0.2, -0.1, 0.3, 0.5, 0.4, -0.7))
    f = pga.linear_map3dp(M)
    assert f.det() == pytest.approx(1.0, abs=1e-14)
    a, b, c = pga.vec3dp(1.0, 2.0, 0.5, 1.0), pga.vec3dp(-1.0, 0.3, 2.0, 1.0), \
        pga.vec3dp(0.2, -0.7, 1.1, 1.0)
    L, P = pga.wdg(a, b), pga.wdg(pga.wdg(a, b), c)
    assert np.allclose(vec(pga.apply(f, a)), vec(pga.move3dp(a, M)), atol=1e-14)
    assert np.allclose(bivec3dp(pga.apply(f, L)), bivec3dp(pga.move3dp(L, M)), atol=1e-14)
    assert np.allclose(trivec3dp(pga.apply(f, P)), trivec3dp(pga.move3dp(P, M)), atol=1e-14)
    # the line and plane matrices of the motor
    lm = np.array(pga.line_matrix(M))
    assert np.allclose(lm @ bivec3dp(L), bivec3dp(pga.move3dp(L, M)), atol=1e-14)
    pm = np.array(pga.plane_matrix(M))
    T = np.array(pga.motion_matrix(M))
    assert np.allclose(pm, np.linalg.inv(T).T, atol=1e-14)  # T^-T, det(T) = 1


def test_linear_map2dp_and_linear_map3d():
    g = pga.linear_map2dp(MATRIX3)
    assert g.det() == pytest.approx(np.linalg.det(np.array(MATRIX3)), rel=1e-14)
    p, q = pga.vec2dp(1.0, 2.0, 1.0), pga.vec2dp(-0.5, 0.3, 2.0)
    gi = pga.inverse(g)
    l = pga.wdg(p, q)
    back = pga.apply(gi, pga.apply(g, l))
    assert np.allclose([back.x, back.y, back.z], [l.x, l.y, l.z], atol=1e-14)
    M2 = pga.rexp(pga.vec2dp(0.4, -0.2, 0.3))
    assert np.allclose(vec(pga.apply(pga.linear_map2dp(M2), p)),
                       vec(pga.move2dp(p, M2)), atol=1e-14)

    R = ega.exp(ega.bivec3d(0.1, 0.2, 0.3))
    h = ega.linear_map3d(R)
    v = ega.vec3d(1.0, -2.0, 0.5)
    assert np.allclose(vec(ega.apply(h, v)), vec(ega.rotate(v, R)), atol=1e-14)
    k = ega.linear_map3d(MATRIX3)
    assert np.allclose(vec(ega.apply(ega.inverse(k), ega.apply(k, v))), vec(v), atol=1e-14)
    assert np.array(ega.grade_matrix(k, 2)).shape == (3, 3)


def test_camera_projects_and_back_projects():
    M = pga.rexp(pga.bivec3dp(0.2, -0.1, 0.3, 0.5, 0.4, -0.7))
    fx, fy, cx, cy, sk = 800.0, 790.0, 320.0, 240.0, 0.1
    cam = pga.camera3dp(M, fx, fy, cx, cy, sk)
    Xc = pga.vec3dp(0.1, -0.2, 2.5, 1.0)  # in the camera frame, in front
    X = pga.move3dp(Xc, M)
    x = pga.project(cam, X)
    assert x.z > 0.0  # in front: a positive image weight
    u = fx * Xc.x / Xc.z + sk * Xc.y / Xc.z + cx
    w = fy * Xc.y / Xc.z + cy
    assert x.x / x.z == pytest.approx(u, abs=1e-10)
    assert x.y / x.z == pytest.approx(w, abs=1e-10)
    # the center is the camera's position, with a positive weight
    C = pga.center(cam)
    assert C.w > 0.0
    pos = pga.unitize(pga.move3dp(pga.vec3dp(0.0, 0.0, 0.0, 1.0), M))
    assert np.allclose(vec(C) / C.w, vec(pos), atol=1e-13)
    # the ray of the pixel contains the center and X
    ray = pga.back_project(cam, x)
    scale = np.linalg.norm(bivec3dp(ray))
    for Q in (C, X):
        t = pga.wdg(Q, ray)
        assert np.linalg.norm(trivec3dp(t)) / (scale * np.linalg.norm(vec(Q))) < 1e-14
    # the plane of an image line contains the center
    X2 = pga.move3dp(pga.vec3dp(-0.3, 0.1, 1.5, 1.0), M)
    plane = pga.back_project(cam, pga.wdg(x, pga.project(cam, X2)))
    for Q in (C, X, X2):
        assert abs(float(pga.wdg(Q, plane))) / (np.linalg.norm(trivec3dp(plane)) *
                                                 np.linalg.norm(vec(Q))) < 1e-14
    # a negated camera matrix is the same camera
    neg = pga.camera3dp([[-e for e in row] for row in cam.matrix()])
    assert vec(pga.project(neg, X)) == pytest.approx(vec(x))
    assert repr(cam).startswith("Camera3dp([[") and str(cam) == repr(cam)


def test_camera_preconditions():
    M = pga.rexp(pga.bivec3dp(0.1, 0.2, 0.3, 0.5, -0.5, 1.0))
    with pytest.raises(ValueError, match="focal lengths"):
        pga.camera3dp(M, 0.0, 800.0, 320.0, 240.0)
    with pytest.raises(IndexError):
        pga.camera3dp(M, 800.0, 800.0, 320.0, 240.0).ray_image(3)
