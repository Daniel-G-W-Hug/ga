"""The orbit surface of ga_usr_orbits.hpp, through the bindings.

The C++ test suite gates the mathematics (ga_appl3dp_test, "PGA3DP: satellite orbits");
this file checks that the Python surface reaches it and returns the same numbers: the
earth's constants, the Kepler elements both ways with their fall-backs, the spinor and
back, the earth's rotation, a station's look angles and the J2 acceleration. References
are closed forms, not values copied from the C++ output. ks_propagator, a stateful
class, is not bound (as the dynamic systems are not): a Python caller integrates the
bound spinor or Newton's equations with an integrator of its own.

gm, theta0 and the ellipsoid are passed explicitly here; their defaults are the subject of
test_default_arguments.py.
"""

import math

import pytest

import ga_py
from ga_py import ega

DEG = math.pi / 180.0
GM = ga_py.earth_gm


def angle_diff(a, b):
    return abs(math.remainder(a - b, 2.0 * math.pi))


def test_constants():
    assert ga_py.earth_gm == 3.986004418e14
    assert ga_py.earth_omega == 7.292115e-5
    assert ga_py.earth_j2 == 1.08263e-3


# plain tuples, built into objects inside the test: a nanobind object held by the
# parametrize list outlives the module's teardown and is reported as leaked
@pytest.mark.parametrize("args", [
    (8.0e6, 0.3, 40 * DEG, 100 * DEG, 70 * DEG, 200 * DEG),
    (8.0e6, 0.0, 40 * DEG, 100 * DEG, 0.0, 200 * DEG),  # circular
    (8.0e6, 0.3, 0.0, 0.0, 70 * DEG, 200 * DEG),  # equatorial
    (8.0e6, 0.95, 120 * DEG, 300 * DEG, 10 * DEG, 30 * DEG),
])
def test_elements_both_ways(args):
    el = ega.kepler_elements(*args)
    s = ga_py.state_from_elements(el, GM, 0.0)
    b = ga_py.elements_from_state(s, GM)
    assert b.a == pytest.approx(el.a, rel=1e-13)
    assert abs(b.e - el.e) < 1e-14
    for got, want in ((b.i, el.i), (b.raan, el.raan), (b.argp, el.argp), (b.nu, el.nu)):
        assert angle_diff(got, want) < 1e-13
    # the vis-viva equation, an independent check of the state
    r = ega.nrm(s.x)
    assert ega.nrm_sq(s.v) == pytest.approx(GM * (2.0 / r - 1.0 / el.a), rel=1e-13)
    assert "kepler_elements(" in repr(b)


@pytest.mark.parametrize("xyz", [(7.1e6, 1.2e6, -0.9e6),
                                 (-7.0e6, 0.0, 0.0)])  # x_hat = -e1: the split start
def test_spinor_and_back(xyz):
    x = ega.vec3d(*xyz)
    s = ega.orbit_state(x, ega.vec3d(1.0e3, 6.5e3, 2.0e3), 1234.5)
    k = ga_py.ks_from_state(s, GM)
    b = ga_py.ks_to_state(k)
    assert ega.nrm(b.x - s.x) / ega.nrm(s.x) < 1e-15
    assert ega.nrm(b.v - s.v) / ega.nrm(s.v) < 1e-15
    assert b.t == s.t
    # r = U U~, and the Kepler energy
    assert ega.nrm_sq(k.U) == pytest.approx(ega.nrm(s.x), rel=1e-15)
    assert k.E == pytest.approx(0.5 * ega.nrm_sq(s.v) - GM / ega.nrm(s.x), rel=1e-15)


def test_earth_rotation():
    # a point on e1 after a quarter sidereal day lies at longitude -90 deg
    tq = 0.5 * math.pi / ga_py.earth_omega
    s = ega.orbit_state(ega.vec3d(ga_py.wgs84.r_equator + 1000.0, 0.0, 0.0),
                        ega.vec3d(0.0, 0.0, 0.0), tq)
    g = ga_py.subsatellite_point(s, 0.0, ga_py.wgs84)
    assert abs(g.lon + 0.5 * math.pi) < 1e-12 and abs(g.height - 1000.0) < 1e-6
    # IERS 2010: 2 pi 0.7790572732640 at J2000.0
    assert ga_py.earth_rotation_angle(2451545.0) == pytest.approx(2 * math.pi * 0.7790572732640,
                                                                  rel=1e-14)
    # the ECEF velocity of a point at rest in ECI is -omega x x
    v = ga_py.to_ecef(ega.orbit_state(ega.vec3d(7.0e6, 0.0, 0.0), ega.vec3d(0.0, 0.0, 0.0), 0.0),
                      0.0).v
    assert v.y == pytest.approx(-ga_py.earth_omega * 7.0e6, rel=1e-14)


def test_geostationary_look_angles():
    a_geo = (GM / ga_py.earth_omega ** 2) ** (1.0 / 3.0)
    lam = 10 * DEG
    geo = ga_py.state_from_elements(ega.kepler_elements(a_geo, 0.0, 0.0, 0.0, 0.0, lam), GM, 0.0)
    w = ga_py.wgs84
    below = ga_py.look_angles(geo, ega.geo_pos(0.0, lam, 0.0), 0.0, w)
    assert abs(below.elevation - 0.5 * math.pi) < 1e-9
    assert abs(below.range - (a_geo - w.r_equator)) < 1e-3
    # 52.5 deg N on the satellite's meridian: the meridian plane, no ENU frame
    phi = 52.5 * DEG
    rho, z = w.N(phi) * math.cos(phi), w.N(phi) * (1.0 - w.e_sq()) * math.sin(phi)
    dx, dz = a_geo - rho, -z
    el = math.asin((dx * math.cos(phi) + dz * math.sin(phi)) / math.hypot(dx, dz))
    la = ga_py.look_angles(geo, ega.geo_pos(phi, lam, 0.0), 0.0, w)
    assert abs(la.azimuth - math.pi) < 1e-12  # due south
    assert abs(la.elevation - el) < 1e-11
    assert "look_angle(" in repr(la)


def test_j2_acceleration():
    re, j2 = ga_py.wgs84.r_equator, ga_py.earth_j2
    r = 7.0e6
    k = 1.5 * GM * j2 * re * re / r ** 4
    # on the equator inward, -(3/2) GM J2 re^2 / r^4; over the pole outward, twice that
    eq = ga_py.j2_acceleration(ega.vec3d(r, 0.0, 0.0), GM, re, j2)
    pole = ga_py.j2_acceleration(ega.vec3d(0.0, 0.0, r), GM, re, j2)
    assert eq.x == pytest.approx(-k, rel=1e-14) and eq.y == 0.0 and eq.z == 0.0
    assert pole.z == pytest.approx(2.0 * k, rel=1e-14) and pole.x == 0.0


def test_the_propagator_is_not_bound():
    assert not hasattr(ga_py, "ks_propagator")
