"""The C++ default arguments of the generated free functions, in Python.

The generator records a parameter's name and its default as C++ source text
(`param_names` / `param_defaults` in the manifest) and emits them as
`nb::arg("tol") = ...`, so the value Python sees is evaluated by the C++ compiler.
Until 2026-12-24 it dropped both: `is_close(a, b)` raised TypeError and the
tolerance had to be spelled out, by position.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

import ga_py
from ga_py import cga, ega, pga, sta

MODULES = {"hd::ga": ga_py, "hd::ga::ega": ega, "hd::ga::pga": pga, "hd::ga::cga": cga,
           "hd::ga::sta": sta}

# Bound by hand (ga_py/src/bindings_*.cpp), where the default is an output pointer that
# Python gets as part of the result, or a mesh argument no generator maps
HAND_BOUND = {"try_unitize", "unproject", "convex_distance", "get_mesh_inertia",
              "make_body_from_mesh", "minnorm_solve", "pseudo_inverse", "nullspace_basis",
              "bvls_solve", "qp_ls_solve", "kkt_solve"}


def _manifest() -> dict:
    path = Path(__file__).resolve().parents[2] / "ga_bindgen" / "manifest.json"
    return json.loads(path.read_text(encoding="utf-8"))


def _defaults(fn) -> list[tuple]:
    """The default values of each overload of a nanobind function."""
    return [sig[2] or () for sig in fn.__nb_signature__]


def test_no_default_is_lost():
    """A function whose every C++ overload has defaults has them in every Python one, as
    many as one of the C++ overloads: a type the emitter resolves and a default it does
    not would show here, not as a TypeError at some user's call."""
    audited = 0
    for group in _manifest()["functions"]:
        module, name = MODULES.get(group["namespace"]), group["name"]
        fn = getattr(module, name, None)
        if fn is None or name in HAND_BOUND or not hasattr(fn, "__nb_signature__"):
            continue
        counts = [sum(d is not None for d in o.get("param_defaults", []))
                  for o in group["overloads"]]
        if 0 in counts:
            continue
        for values in _defaults(fn):
            assert len(values) in counts, f"{group['namespace']}::{name}"
        audited += 1
    assert audited >= 70, audited  # 76 on 2026-12-24


@pytest.mark.parametrize("fn, value", [
    (pga.is_close, ga_py.eps_congruent),
    (cga.is_close, ga_py.eps_congruent),
    (sta.is_timelike, ga_py.eps_congruent),
    (ega.polar_decomposition, ga_py.eps_congruent),
    (ga_py.four_velocity, ga_py.speed_of_light),
    (ga_py.deg2dms, 1),
    (pga.limit_outline, 360),
    (ga_py.utm_zone, True),
    (ega.fit_rotor, []),
])
def test_the_value_is_the_cpp_one(fn, value):
    for values in _defaults(fn):
        assert values == (value,)
        assert type(values[0]) is type(value)


def test_flat_or_round_by_a_length():
    """is_flat, is_round and is_degenerate take a length: a radius of 1e8 or more is flat,
    a point 1 / (32 eps) away is the point at infinity. A relative tolerance, their
    argument until 2027-01-02, is refused."""
    far_point = 1.0 / (32.0 * 2.0**-52)
    for fn in (cga.is_flat, cga.is_round, cga.is_degenerate):
        assert sorted(set(_defaults(fn))) == [(1.0e8,), (far_point,)]
    earth = cga.sphere3dc(0.0, 0.0, 0.0, 6.371e6)
    assert cga.is_round(earth) and not cga.is_degenerate(earth)
    assert cga.position(cga.sphere3dc(6.371e6, 0.0, 0.0, 1.0)).x == 6.371e6
    assert cga.is_flat(earth, radius=1.0e6)
    assert cga.is_flat(cga.sphere3dc(0.0, 0.0, 0.0, 2.0e8))
    with pytest.raises(ValueError, match="is a length"):
        cga.is_flat(earth, 1.0e-9)


def test_a_predicate_without_its_tolerance():
    """The default decides: 3e-13 apart is close at eps_congruent (1e-12), not at 1e-15;
    by keyword, by position and left out."""
    a, b = ega.vec3d(1.0, 2.0, 3.0), ega.vec3d(1.0 + 3.0e-13, 2.0, 3.0)
    assert ega.is_close(a, b)
    assert ega.is_close(a, b, ga_py.eps_congruent)
    assert not ega.is_close(a, b, rel_tol=1.0e-15)
    assert not ega.is_close(a, b, 1.0e-15)
    assert not ega.is_close(a, ega.vec3d(1.0 + 3.0e-12, 2.0, 3.0))
    # the scalar overloads of is_congruent default to eps: any two non-zero ones are
    # congruent, and only zero is told apart
    assert ega.is_congruent(ega.scalar3d(1.0), ega.scalar3d(5.0))
    assert not ega.is_congruent(ega.scalar3d(1.0), ega.scalar3d(0.0))


def test_an_object_as_default():
    """wgs84 where no ellipsoid is given: GRS80's flattening differs in the 7th digit,
    0.1 mm on the ground, so the wrong default would show."""
    p = ega.geo_pos(0.9, 0.2, 100.0)
    x = pga.geo_to_ecef(p)
    assert x == pga.geo_to_ecef(p, ga_py.wgs84) == pga.geo_to_ecef(p, el=ga_py.wgs84)
    y = pga.geo_to_ecef(p, ga_py.grs80)
    assert 1.0e-6 < abs(x.z - y.z) < 1.0e-3
    # a point as the default: the plate's inertia about its own center
    I = pga.get_plate_inertia(2.0, 1.0, 3.0)
    J = pga.get_plate_inertia(2.0, 1.0, 3.0, pga.vec2dp(0.0, 0.0, 1.0))
    assert str(I) == str(J)
    assert str(I) != str(pga.get_plate_inertia(2.0, 1.0, 3.0, pga.vec2dp(1.0, 0.0, 1.0)))


def test_one_of_several_defaults_by_name():
    """A later default is reached by its keyword, the ones before it left at theirs."""
    r = ega.vec3d(7.0e6, 0.0, 1.0e6)
    assert ega.nrm(ga_py.j2_acceleration(r, j2=0.0)) == 0.0
    full = ga_py.j2_acceleration(r)
    assert full == ga_py.j2_acceleration(r, ga_py.earth_gm, ga_py.wgs84.r_equator,
                                         ga_py.earth_j2)
    assert ega.nrm(full) > 1.0e-3
    with pytest.raises(TypeError):
        ga_py.j2_acceleration(r, j3=0.0)


def test_a_list_default_is_not_shared():
    """fit_rotor's weights default to an empty list, the same Python object on every
    call: the call converts it, so nothing a call does can reach the next one."""
    a = [ega.vec3d(1.0, 0.0, 0.0), ega.vec3d(0.0, 1.0, 0.0)]
    b = [ega.vec3d(0.0, 1.0, 0.0), ega.vec3d(-1.0, 0.0, 0.0)]
    first = ega.fit_rotor(a, b)
    weighted = ega.fit_rotor(a, b, [1.0, 2.0])
    assert ega.is_same_rotation(first, weighted)
    assert ega.fit_rotor(a, b) == first
    assert _defaults(ega.fit_rotor) == [([],)]
