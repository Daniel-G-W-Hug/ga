"""The projection / rejection overloads completed by the 2026-09 audit.

The four pairs added there -- ega3d bivector onto bivector, sta4ds vector and
bivector onto a hyperplane (trivector), pga3dp line rejected from a plane --
are checked here through the Python bindings, on the same properties the C++
suite pins (`ga_test/src/ga_{ega3d,sta4ds,pga3dp}_test.hpp`, the
"projection contract" cases) but with randomized inputs:

  * idempotence -- a blade lying in the target comes back unchanged. This is
    the property that catches a reversion sign, which containment and both
    scaling contracts do not see.
  * the target's scale must not reach the result.
  * a projection is an outermorphism: P(a ^ b) == P(a) ^ P(b). This ties the
    grade-1 and grade-2 overloads together; note it is blind to a sign error
    in the grade-1 one, where the flip cancels.
  * the rejection stays a BLADE -- in 4d a bivector is a 2-plane / line only
    if wdg(B, B) == 0. It holds because every target here is a hyperplane; for
    a bivector target in 4d the same subtraction leaves a non-simple bivector,
    which is why no such overload exists.
"""

from __future__ import annotations

import pytest
from hypothesis import HealthCheck, assume, given, settings, strategies as st

import ga_py
from conftest import EPS_LOOSE

ega = ga_py.ega
pga = ga_py.pga
sta = ga_py.sta

_settings = settings(max_examples=200, deadline=None,
                     suppress_health_check=[HealthCheck.filter_too_much])

_f = st.floats(min_value=-20.0, max_value=20.0, allow_nan=False,
               allow_infinity=False)


# Component fields per type. The comparisons below gauge magnitude by the SUM OF
# SQUARED COMPONENTS, not by nrm_sq: in a Minkowski metric nrm_sq vanishes for a null
# vector (hypothesis finds (1,0,0,1) immediately), and a relative bound built on it then
# collapses to zero. The component sum is metric-free and never does that.
_VEC4 = ("x", "y", "z", "w")
_BIVEC4 = ("vx", "vy", "vz", "mx", "my", "mz")
_BIVEC3 = ("x", "y", "z")
_VEC3 = ("x", "y", "z")


def _mag_sq(x, fields):
    return sum(getattr(x, f) ** 2 for f in fields)


def _close(a, b, fields, floor=1.0):
    """relative comparison, gauged on the components rather than on the metric"""
    return _mag_sq(a - b, fields) <= (EPS_LOOSE ** 2) * max(
        _mag_sq(a, fields), _mag_sq(b, fields), floor)


@st.composite
def _bivec3d(draw):
    return ega.bivec3d(draw(_f), draw(_f), draw(_f))


@st.composite
def _vec4ds(draw):
    return sta.vec4ds(draw(_f), draw(_f), draw(_f), draw(_f))


@st.composite
def _trivec4ds(draw):
    return sta.trivec4ds(draw(_f), draw(_f), draw(_f), draw(_f))


# --------------------------------------------------------------------------- #
# ega3d: bivector onto bivector
# --------------------------------------------------------------------------- #

@_settings
@given(_bivec3d(), _bivec3d())
def test_ega3d_bivec_projection(A, B):
    assume(ega.nrm_sq(B) > 1.0)
    par = ega.project_onto(A, B)
    rej = ega.reject_from(A, B)
    # the split is complete and orthogonal
    assert _close(par + rej, A, _BIVEC3)
    # the bound needs a floor: hypothesis happily draws a subnormal A (1e-217),
    # where nrm(A) underflows to zero and a purely relative bound is unsatisfiable
    assert abs(float(ega.dot(rej, B))) <= EPS_LOOSE * max(ega.nrm(A) * ega.nrm(B),
                                                          1.0)
    # idempotence -- the sign gate
    assert _close(ega.project_onto(par, B), par, _BIVEC3)
    assert _close(ega.project_onto(B, B), B, _BIVEC3)
    # the target's scale stays out
    assert _close(ega.project_onto(A, 3.0 * B), par, _BIVEC3)


# --------------------------------------------------------------------------- #
# sta4ds: onto a hyperplane, both source grades
# --------------------------------------------------------------------------- #

@_settings
@given(_vec4ds(), _vec4ds(), _trivec4ds())
def test_sta4ds_hyperplane_projection(a, b, t):
    assume(abs(sta.nrm_sq(t)) > 1.0)
    pa = sta.project_onto(a, t)
    ra = sta.reject_from(a, t)
    assert _close(pa + ra, a, _VEC4)
    # idempotence, and the target's scale stays out
    assert _close(sta.project_onto(pa, t), pa, _VEC4)
    assert _close(sta.project_onto(a, 3.0 * t), pa, _VEC4)
    # the grades agree: a projection distributes over the wedge
    B = sta.wdg(a, b)
    lhs = sta.wdg(pa, sta.project_onto(b, t))
    rhs = sta.project_onto(B, t)
    assert _close(lhs, rhs, _BIVEC4)
    # the rejection of the bivector is still a 2-plane (the target is a
    # hyperplane, so the leftover is simple)
    rB = sta.reject_from(B, t)
    scale = abs(sta.nrm_sq(rB)) + 1.0
    assert abs(float(sta.wdg(rB, rB))) <= EPS_LOOSE * scale


# --------------------------------------------------------------------------- #
# pga3dp: a line rejected from a plane
# --------------------------------------------------------------------------- #

def test_pga3dp_line_rejected_from_plane():
    """the rejection is the perpendicular through the piercing point"""
    T = pga.wdg(pga.wdg(pga.vec3dp(-1, -1, 0, 1), pga.vec3dp(1, -1, 1, 1)),
                pga.vec3dp(-1, 1, 1, 1))
    L = pga.wdg(pga.vec3dp(-1, 0.5, -1.5, 1), pga.vec3dp(1, 0.5, 2.5, 1))
    par = pga.project_onto(L, T)
    rej = pga.reject_from(L, T)
    assert par + rej == L
    # a line again: simple, and with a weight
    assert abs(float(pga.wdg(rej, rej))) < 1e-12
    assert pga.weight_nrm(rej) > 0.1
    # through the point where L pierces T, and perpendicular to T
    X = pga.unitize(pga.rwdg(L, T))
    # the bound is_congruent takes its tolerance explicitly (no default through the
    # binding): eps_congruent, the same 4.5e3 machine epsilons the C++ default uses
    tol = 4.5e3 * 2.220446049250313e-16
    assert pga.is_congruent(rej, pga.r_weight_expand3dp(X, T), tol)
    assert pga.is_congruent(pga.rwdg(rej, T), pga.rwdg(L, T), tol)
    # the target's scale stays out, the source's does not
    assert pga.is_close(pga.reject_from(L, 3.0 * T), rej, tol)
    assert pga.is_close(pga.reject_from(2.0 * L, T), 2.0 * rej, tol)


# --------------------------------------------------------------------------- #
# project_onto delegates to ortho_proj*, and both are the C++ function
# --------------------------------------------------------------------------- #

def test_project_onto_delegates_to_ortho_proj():
    """Both names reach the same C++ code, so they agree by construction.

    This used to be the gate on a Python REIMPLEMENTATION of ortho_proj*, which
    drifted twice (see test_ideal_target_is_left_undivided and
    test_non_blade_target_throws below for what the drift was). Both are bound
    in C++ now, so what is left to assert is the library's own delegation:
    project_onto calls ortho_proj* wherever the grades differ.
    """
    T = pga.wdg(pga.wdg(pga.vec3dp(-1, -1, 0, 1), pga.vec3dp(1, -1, 1, 1)),
                pga.vec3dp(-1, 1, 1, 1))
    P = pga.vec3dp(2, 1, 3, 1)
    L = pga.wdg(pga.vec3dp(-1, 0.5, -1.5, 1), pga.vec3dp(1, 0.5, 2.5, 1))
    assert pga.ortho_proj3dp(P, T) == pga.project_onto(P, T)
    assert pga.ortho_proj3dp(L, T) == pga.project_onto(L, T)

    l2 = pga.wdg(pga.vec2dp(0.3, -0.7, 1), pga.vec2dp(1.5, 0.9, 1))
    p2 = pga.vec2dp(2.0, 1.0, 1.0)
    assert pga.ortho_proj2dp(p2, l2) == pga.project_onto(p2, l2)

    v, B = ega.vec3d(1, 2, 3), ega.bivec3d(0.5, -1.0, 2.0)
    assert ega.ortho_proj3d(v, B) == ega.project_onto(v, B)

    w, t = sta.vec4ds(1, 2, 3, 4), sta.trivec4ds(1, 2, 0, 3)
    W = sta.bivec4ds(1, 0, 2, 0, 3, 1)
    assert sta.ortho_proj4ds(w, t) == sta.project_onto(w, t)
    assert sta.ortho_proj4ds(W, t) == sta.project_onto(W, t)

    # the target's scale must not reach the result, and the source's must survive
    assert pga.ortho_proj3dp(P, 3.0 * T) == pga.ortho_proj3dp(P, T)
    assert ega.ortho_proj3d(v, 3.0 * B) == ega.ortho_proj3d(v, B)
    assert sta.ortho_proj4ds(w, 3.0 * t) == sta.ortho_proj4ds(w, t)


def test_ideal_target_is_left_undivided():
    """An IDEAL target has no scale to remove, and the library leaves it alone.

    detail::by_weight_sq divides only when weight_nrm_sq > safe_epsilon^2, so a
    target whose weight squared is 1e-32 keeps its weight in the result. The
    Python reimplementation this replaced divided whenever the weight was not
    exactly zero, which put the two 1e32 apart -- invisible to every other
    assertion here, since they all use unit-weight targets.
    """
    T = pga.trivec3dp(0.0, 0.0, 1.0e-16, 3.0)      # weight_nrm_sq = 1e-32
    assert float(pga.weight_nrm_sq(T)) < 1.0e-30
    P = pga.vec3dp(1.0, 2.0, 3.0, 1.0)
    assert pga.ortho_proj3dp(P, T) == pga.project_onto(P, T)
    # and the weight is still in there: an undivided result is ~1e-32 in scale
    assert abs(pga.ortho_proj3dp(P, T).w) < 1.0e-30


def test_non_blade_target_throws():
    """A target that is not a blade represents no subspace, so there is nothing
    to project onto -- the library says so instead of returning a plausible
    wrong answer. In 4d a bivector can fail this; `l1 + l2` is the short example
    (the sum of two lines is not a line). Bound from C++, Python inherits the
    guard; the Python reimplementation did not have it.
    """
    O = pga.vec3dp(0.0, 0.0, 0.0, 1.0)
    NB = (pga.wdg(O, pga.vec3dp(1.0, 0.0, 0.0, 1.0))
          + pga.wdg(pga.vec3dp(0.0, 1.0, 0.0, 1.0), pga.vec3dp(0.0, 0.0, 1.0, 1.0)))
    assert not pga.is_simple(NB)
    P = pga.vec3dp(2.0, 3.0, 5.0, 1.0)
    for f in (pga.ortho_proj3dp, pga.central_proj3dp, pga.project_onto):
        with pytest.raises(RuntimeError, match="not a blade"):
            f(P, NB)


def test_try_unitize_returns_the_flag():
    """try_unitize reports through a trailing `bool*` in C++, which has no
    nanobind mapping -- it was unbound entirely, although the projection
    documentation tells the reader to call it on a result. In Python it returns
    (object, unitized), and the derived primitives keep their own type.
    """
    v, flag = pga.try_unitize(pga.vec3dp(2.0, 4.0, 6.0, 2.0))
    assert flag and v == pga.vec3dp(1.0, 2.0, 3.0, 1.0)

    ideal, flag = pga.try_unitize(pga.vec3dp(2.0, 4.0, 6.0, 0.0))
    assert not flag and ideal == pga.vec3dp(2.0, 4.0, 6.0, 0.0)

    pt, flag = pga.try_unitize(pga.point3dp(2.0, 4.0, 6.0, 2.0))
    assert flag and type(pt) is pga.point3dp

    pl, flag = pga.try_unitize(pga.plane3d(0.0, 0.0, 2.0, 4.0))
    assert flag and type(pl) is pga.plane3d


def test_is_simple_tolerance_defaults():
    """Both arities, in both algebras that have the predicate: the tolerance
    defaults to eps_congruent as in C++ (until 2026-12-24 by a hand-written
    overload, since the generator dropped default arguments).
    """
    L = pga.wdg(pga.vec3dp(0.0, 0.0, 0.0, 1.0), pga.vec3dp(1.0, 2.0, 3.0, 1.0))
    assert pga.is_simple(L)
    assert pga.is_simple(L, 1.0e-12)
    assert not sta.is_simple(sta.bivec4ds(1.0, 0.5, 2.0, 0.25, 3.0, 1.0))
    assert sta.is_simple(sta.bivec4ds(1.0, 0.0, 0.0, 0.0, 0.0, 0.0))


def test_the_four_way_family_is_reachable():
    """central_antiproj*dp had no Python wrapper at all -- the four-way family
    (orthogonal / central x projection / antiprojection) was three quarters
    bound. All four are present in both PGA algebras now.
    """
    P = pga.vec3dp(1.0, 2.0, 3.0, 1.0)
    L = pga.wdg(pga.vec3dp(-1.0, 0.5, -1.5, 1.0), pga.vec3dp(1.0, 0.5, 2.5, 1.0))
    T = pga.wdg(L, pga.vec3dp(0.0, 3.0, 0.0, 1.0))
    for f in (pga.ortho_proj3dp, pga.central_proj3dp):
        assert f(P, T) is not None
    for f in (pga.ortho_antiproj3dp, pga.central_antiproj3dp):
        assert f(T, P) is not None

    p2 = pga.vec2dp(2.0, 1.0, 1.0)
    l2 = pga.wdg(pga.vec2dp(0.3, -0.7, 1.0), pga.vec2dp(1.5, 0.9, 1.0))
    assert pga.ortho_proj2dp(p2, l2) is not None
    assert pga.central_proj2dp(p2, l2) is not None
    assert pga.ortho_antiproj2dp(l2, p2) is not None
    assert pga.central_antiproj2dp(l2, p2) is not None
