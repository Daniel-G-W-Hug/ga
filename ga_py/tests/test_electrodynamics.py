"""The electrodynamics of ga_usr_electrodynamics.hpp, through the bindings.

The C++ suite gates the mathematics (ga_sta_test: "the Faraday bivector -- E/B convention
pinned by the force law", "the rotor equation of motion", "electrodynamics in SI units");
this file checks that the Python surface reaches the functions and returns the same
physics. References are written out classically here. The generated bindings carry no
C++ default arguments, so the speed of light is passed explicitly: ga_py.speed_of_light
for SI, 1.0 for natural units.
"""

import math

import pytest

import ga_py
from ga_py import ega, sta

C = 299792458.0  # [m/s], the reference value; ga_py.speed_of_light is checked against it


def test_speed_of_light():
    assert ga_py.speed_of_light == C


def test_faraday_bivector_is_the_convention():
    # E / c on g14, g24, g34 with a plus; b on g23, g31, g12 with a minus
    E, b = (3.0e7, -1.2e8, 8.0e7), (1.1, 0.4, -0.6)
    F = ga_py.faraday_bivector(ega.vec3d(*E), ega.vec3d(*b), C)
    got = (F.vx, F.vy, F.vz, F.mx, F.my, F.mz)
    want = (E[0] / C, E[1] / C, E[2] / C, -b[0], -b[1], -b[2])
    assert max(abs(g - w) for g, w in zip(got, want)) < 1e-15



def test_electric_and_magnetic_field_invert_the_bivector():
    # electric_field / magnetic_field read F back on the same basis bivectors, so a
    # round trip returns E and b; and a hand-built F with the convention reads right
    E, b = (3.0e7, -1.2e8, 8.0e7), (1.1, 0.4, -0.6)
    for c in (C, 1.0, 2.0):
        F = ga_py.faraday_bivector(ega.vec3d(*E), ega.vec3d(*b), c)
        Eb, bb = ga_py.electric_field(F, c), ga_py.magnetic_field(F)
        assert max(abs(g - w) for g, w in zip((Eb.x, Eb.y, Eb.z), E)) <= 1e-15 * 1.2e8
        assert max(abs(g - w) for g, w in zip((bb.x, bb.y, bb.z), b)) <= 1e-15
    F = sta.bivec4ds(0.5, 0.0, 0.0, 0.0, 0.0, -2.0)  # E_x / c = 0.5, b_z = 2
    assert ga_py.electric_field(F, 4.0).x == 2.0
    assert ga_py.magnetic_field(F).z == 2.0

def test_four_velocity_and_its_refusal():
    v = (0.2 * C, -0.35 * C, 0.1 * C)
    u = ga_py.four_velocity(ega.vec3d(*v), C)
    gamma = 1.0 / math.sqrt(1.0 - sum(x * x for x in v) / (C * C))
    want = (gamma * v[0], gamma * v[1], gamma * v[2], gamma * C)
    for got, w in zip((u.x, u.y, u.z, u.w), want):
        assert abs(got - w) <= 1e-15 * gamma * C
    # u . u = c^2 in the metric (-, -, -, +)
    assert abs(u.w * u.w - (u.x * u.x + u.y * u.y + u.z * u.z) - C * C) <= 1e-12 * C * C
    with pytest.raises(ValueError):
        ga_py.four_velocity(ega.vec3d(C, 0.0, 0.0), C)


def test_lorentz_force_is_the_classical_one_in_si():
    E, b = (3.0e7, -1.2e8, 8.0e7), (1.1, 0.4, -0.6)
    v = (0.2 * C, -0.35 * C, 0.1 * C)
    q = 2.0e-6
    F = ga_py.faraday_bivector(ega.vec3d(*E), ega.vec3d(*b), C)
    u = ga_py.four_velocity(ega.vec3d(*v), C)
    K = ga_py.lorentz_force(F, u, q)
    gamma = 1.0 / math.sqrt(1.0 - sum(x * x for x in v) / (C * C))
    vxb = (v[1] * b[2] - v[2] * b[1], v[2] * b[0] - v[0] * b[2], v[0] * b[1] - v[1] * b[0])
    want = [gamma * q * (E[k] + vxb[k]) for k in range(3)]
    want.append(gamma * q * sum(E[k] * v[k] for k in range(3)) / C)
    scale = max(abs(w) for w in want)
    for got, w in zip((K.x, K.y, K.z, K.w), want):
        assert abs(got - w) <= 1e-12 * scale


def test_lorentz_rotor_rate_is_half_q_over_m_F_R():
    F = ga_py.faraday_bivector(ega.vec3d(0.3, -1.2, 0.8), ega.vec3d(1.1, 0.4, -0.6), 1.0)
    R = sta.mvec4ds_e(0.9, 0.1, -0.2, 0.3, 0.05, -0.15, 0.2, 0.01)
    q, m = 2.0, 3.0
    got = ga_py.lorentz_rotor_rate(F, R, q, m)
    FR = F * R
    for k in range(8):
        a = getattr(got, f"c{k}")
        b = 0.5 * q / m * getattr(FR, f"c{k}")
        assert abs(a - b) < 1e-15
