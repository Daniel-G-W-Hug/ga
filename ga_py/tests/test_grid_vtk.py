"""The files for ParaView, written from NumPy arrays (ga_py/src/bindings_grid_vtk.cpp;
ga/ga_usr_grid_vtk.hpp).

The C++ suite gates the format (ga_stencil_test, "grid fields in files"). Here the files
are read back with a few lines of Python and compared with the arrays: every number at its
node, under its name, and the grid as given.
"""

import xml.etree.ElementTree as ET

import numpy as np
import pytest

import ga_py
from ga_py import ega

TYPES = {"Float64": "<f8", "Int64": "<i8", "Int32": "<i4", "UInt8": "u1"}


def read(path):
    """the XML element of the grid or the polygons, and every array by its name"""
    raw = path.read_bytes()
    begin = raw.index(b'<AppendedData encoding="raw">')
    data = raw[raw.index(b"_", begin) + 1:]
    root = ET.fromstring(raw[:begin] + b"</VTKFile>")
    arrays = {}
    for a in root.iter("DataArray"):
        at = int(a.get("offset"))
        size = int(np.frombuffer(data, "<u8", 1, at)[0])
        dtype = np.dtype(TYPES[a.get("type")])
        v = np.frombuffer(data, dtype, size // dtype.itemsize, at + 8)
        width = int(a.get("NumberOfComponents"))
        arrays[a.get("Name")] = v.reshape(-1, width) if width > 1 else v
    return root[0], arrays


def on_grid(array, shape):
    """an array of the file, axis 0 fastest there, indexed [i, j, k] again"""
    tail = array.shape[1:]
    return np.moveaxis(array.reshape(shape[::-1] + tail), range(len(shape)),
                       range(len(shape))[::-1])


N = (4, 3, 2)
RNG = np.random.default_rng(1)
E = RNG.normal(size=N + (3,))
B = RNG.normal(size=N + (3,))
RHO = RNG.normal(size=N)


def test_write_vti_every_number_at_its_node(tmp_path):
    f = tmp_path / "field.vti"
    ga_py.write_vti(f, {"E": E, "B": (B, ega.bivec3d), "rho": RHO}, (0.5, 0.25, 2.0),
                    origin=(1.0, 0.0, -3.0))
    grid, arrays = read(f)
    assert grid.get("WholeExtent") == "0 3 0 2 0 1"
    assert [float(x) for x in grid.get("Spacing").split()] == [0.5, 0.25, 2.0]
    assert [float(x) for x in grid.get("Origin").split()] == [1.0, 0.0, -3.0]
    assert list(arrays) == ["E", "B", "rho"]
    assert np.array_equal(on_grid(arrays["E"], N), E)
    assert np.array_equal(on_grid(arrays["B"], N), B)
    assert np.array_equal(on_grid(arrays["rho"], N), RHO)
    names = {a.get("Name"): [a.get(f"ComponentName{c}") for c in range(3)]
             for a in grid.iter("DataArray")}
    assert names["E"] == ["e1", "e2", "e3"]
    assert names["B"] == ["e23", "e31", "e12"]


def test_write_vti_multivectors_grade_by_grade(tmp_path):
    f = tmp_path / "m.vti"
    M = RNG.normal(size=N + (8,))
    R = RNG.normal(size=N + (4,))
    ga_py.write_vti(f, {"M": (M, ega.mvec3d), "R": (R, ega.mvec3d_e)}, [1, 1, 1])
    _, a = read(f)
    assert list(a) == ["M_scalar", "M_vector", "M_bivector", "M_pseudoscalar", "R_scalar",
                       "R_bivector"]
    parts = np.concatenate([on_grid(a["M_scalar"], N)[..., None], on_grid(a["M_vector"], N),
                            on_grid(a["M_bivector"], N),
                            on_grid(a["M_pseudoscalar"], N)[..., None]], axis=-1)
    assert np.array_equal(parts, M)
    assert np.array_equal(on_grid(a["R_bivector"], N), R[..., 1:])
    # the order of the components is the one NumPy reads from a value
    assert np.array(ega.mvec3d(*range(8))).tolist() == list(range(8))


@pytest.mark.parametrize("value_type, count", [
    (float, 1), (ega.scalar2d, 1), (ega.vec2d, 2), (ega.pscalar2d, 1), (ega.mvec2d, 4),
    (ega.mvec2d_e, 2), (ega.scalar3d, 1), (ega.vec3d, 3), (ega.bivec3d, 3),
    (ega.pscalar3d, 1), (ega.mvec3d, 8), (ega.mvec3d_e, 4), (ega.mvec3d_u, 4)])
def test_write_vti_every_type(tmp_path, value_type, count):
    f = tmp_path / "t.vti"
    values = RNG.normal(size=(5, 3, count))
    ga_py.write_vti(f, {"v": (values, value_type)}, (1.0, 1.0))
    _, a = read(f)
    found = np.concatenate([on_grid(x, (5, 3, 1)).reshape(5, 3, -1) for x in a.values()],
                           axis=-1)
    # a vector of the plane has a third component in the file, zero
    kept = [c for c in range(found.shape[-1]) if found[..., c].any()]
    assert np.array_equal(found[..., kept], values)
    if count == 1:  # the axis for a single component may be left out
        ga_py.write_vti(f, {"v": (values[..., 0], value_type)}, (1.0, 1.0))
        assert np.array_equal(read(f)[1]["v"], a["v"])


def test_write_vti_plane_line_period_and_other_arrays(tmp_path):
    f = tmp_path / "p.vti"
    u = np.arange(12).reshape(4, 3)  # integers
    ga_py.write_vti(str(f), {"u": u, "w": np.stack([u, -u], axis=-1)}, (1.0, 2.0),
                    periodic=(True, False))
    grid, a = read(f)
    assert grid.get("WholeExtent") == "0 4 0 2 0 0"  # the closing node of axis 0
    closed = on_grid(a["u"], (5, 3, 1))[..., 0]
    assert np.array_equal(closed[:4], u)
    assert np.array_equal(closed[4], u[0])
    assert np.array_equal(a["w"][:, 2], np.zeros(15))

    ga_py.write_vti(f, {"s": [1.0, 2.0, 4.0]}, [0.1], periodic=True)  # a list, a line
    assert read(f)[1]["s"].tolist() == [1.0, 2.0, 4.0, 1.0]

    # a view that is not contiguous, and single precision
    ga_py.write_vti(f, {"E": E[::2, :, ::-1].astype(np.float32)}, (1, 1, 1))
    assert np.array_equal(on_grid(read(f)[1]["E"], (2, 3, 2)),
                          E[::2, :, ::-1].astype(np.float32))


@pytest.mark.parametrize("fields, spacing, message", [
    ({"E": E}, (1, 1), "has 4 axes"),
    ({"E": RNG.normal(size=N + (8,))}, (1, 1, 1), "needs its type"),
    ({"E": (E, ega.vec2d)}, (1, 1, 1), "2 numbers, the array has 3"),
    ({"E": (E, int)}, (1, 1, 1), "the type of a value"),
    ({"E": (E,)}, (1, 1, 1), "a pair"),
    ({"E": E * 1j}, (1, 1, 1), "real numbers"),
    ({"E": E, "u": RHO[1:]}, (1, 1, 1), "another grid"),
    ({"": E}, (1, 1, 1), "without a name"),
    ({"E": E}, (1, 0, 1), "spacing of axis 1"),
    ({}, (1, 1, 1), "no field"),
    ({"E": E}, (), "spacing needs"),
])
def test_write_vti_refusals(tmp_path, fields, spacing, message):
    f = tmp_path / "x.vti"
    with pytest.raises(ValueError, match=message):
        ga_py.write_vti(f, fields, spacing)
    assert not f.exists()


def test_write_vti_origin_and_folder(tmp_path):
    with pytest.raises(ValueError, match="one value per axis"):
        ga_py.write_vti(tmp_path / "x.vti", {"E": E}, (1, 1, 1), origin=(0, 0))
    with pytest.raises(RuntimeError, match="cannot open"):
        ga_py.write_vti(tmp_path / "missing" / "x.vti", {"E": E}, (1, 1, 1))


def tiles(path):
    """center, area and normal of the front side of every tile"""
    _, a = read(path)
    corners = np.split(a["connectivity"], a["offsets"][:-1])
    found = []
    for side, at in zip(a["side"], corners):
        if side == 1:
            p = a["Points"][at]
            normal = np.cross(p[1] - p[0], p[3] - p[0])
            area = np.linalg.norm(normal)
            found.append((p.mean(axis=0), area, normal / area))
    return found


def test_write_tiles_single_bivectors(tmp_path):
    f = tmp_path / "t.vtp"
    points = np.array([[0.0, 0.0, 0.0], [3.0, 1.0, 0.0]])
    Bs = np.array([[0.0, 0.0, 4.0], [1.0, 0.0, 0.0]])
    assert ga_py.write_tiles(f, points, Bs, area=0.5) == 0.5
    for (center, area, normal), P, b in zip(tiles(f), points, Bs):
        mag = np.linalg.norm(b)
        assert area == pytest.approx(0.5 * mag)
        assert normal == pytest.approx(b / mag, abs=1e-12)  # of the dual vector
        assert center == pytest.approx(P, abs=0.02)
    # the same from values of the library
    g = tmp_path / "g.vtp"
    ga_py.write_tiles(g, [ega.vec3d(*p) for p in points], [ega.bivec3d(*b) for b in Bs],
                      area=0.5)
    assert g.read_bytes() == f.read_bytes()
    with pytest.raises(ValueError, match="2 points for 1 bivectors"):
        ga_py.write_tiles(f, points, Bs[:1])


def test_write_tiles_of_a_field(tmp_path):
    f = tmp_path / "t.vtp"
    scale = ga_py.write_tiles(f, B, (1.0, 1.0, 1.0), origin=(10.0, 0.0, 0.0))
    top = np.linalg.norm(B, axis=-1).max()
    assert scale == pytest.approx(1.0 / top)  # the largest tile as wide as the spacing
    found = tiles(f)
    assert len(found) == np.prod(N)
    assert min(c[0] for c, _, _ in found) == pytest.approx(10.0, abs=0.02)
    # axis 0 fastest: the second tile is the one at [1, 0, 0]
    assert found[1][1] == pytest.approx(scale * np.linalg.norm(B[1, 0, 0]))

    ga_py.write_tiles(f, B, (1.0, 1.0, 1.0), every=(2, 3, 1), largest_edge=0.5)
    assert len(tiles(f)) == 2 * 1 * 2
    assert max(a for _, a, _ in tiles(f)) == pytest.approx(0.25)
    ga_py.write_tiles(f, B, (1.0, 1.0, 1.0), every=2)
    assert len(tiles(f)) == 2 * 2 * 1

    # the plane: one number per node, the tiles in it
    ga_py.write_tiles(f, np.array([[1.0, -2.0], [3.0, 4.0]]), (1.0, 1.0))
    assert [n[2] for _, _, n in tiles(f)] == pytest.approx([1.0, 1.0, -1.0, 1.0])

    # the bivectors of multivectors; a vector field has none
    M = np.zeros(N + (8,))
    M[..., 4:7] = B
    assert ga_py.write_tiles(f, (M, ega.mvec3d), (1, 1, 1)) == pytest.approx(scale)
    with pytest.raises(ValueError, match="no bivectors"):
        ga_py.write_tiles(f, (E, ega.vec3d), (1, 1, 1))
    with pytest.raises(ValueError, match="three numbers"):
        ga_py.write_tiles(f, RHO, (1, 1, 1))


def test_write_pvd_lists_the_files_from_its_folder(tmp_path):
    steps = []
    for k in range(3):
        steps.append((0.5 * k, tmp_path / "steps" / f"s_{k}.vti"))
    ga_py.write_pvd(tmp_path / "all.pvd", steps)
    sets = ET.parse(tmp_path / "all.pvd").getroot().iter("DataSet")
    assert [(float(s.get("timestep")), s.get("file")) for s in sets] == [
        (0.0, "steps/s_0.vti"), (0.5, "steps/s_1.vti"), (1.0, "steps/s_2.vti")]
