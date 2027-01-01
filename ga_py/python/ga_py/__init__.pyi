"""
Python bindings for the hd::ga geometric algebra library.
Generated from C++ headers by ga_bindgen.
"""

from collections.abc import Sequence
import enum
from typing import Annotated, overload

import numpy
from numpy.typing import NDArray

from . import cga as cga, ega as ega, pga as pga, sta as sta


class curve_ends(enum.Enum):
    free = 0

    at_rest = 1

    closed = 2

class fd_kind(enum.Enum):
    explicit_fd = 0

    compact_fd = 1

class geo_angle(enum.Enum):
    latitude = 0

    longitude = 1

class grid_boundary(enum.Enum):
    periodic = 0

    bounded = 1

    conducting = 2

    dirichlet = 3

    neumann = 4

class grid_placement(enum.Enum):
    nodes = 0

    staggered = 1

class grid_side(enum.Enum):
    lo = 0

    hi = 1

class stencil_lhs(enum.Enum):
    f0 = 0

    f1 = 1

    f2 = 2

def A_line_current(arg0: ega.vec2d, arg1: ega.line_current, /) -> ega.pscalar2d: ...

def A_segment(arg0: ega.vec3d, arg1: ega.current_segment, /) -> ega.vec3d: ...

def Hz2radps(arg: float, /) -> float: ...

def aeqd_at(arg: ega.geo_pos, /) -> ega.azimuthal_equidistant: ...

def aeqd_forward(p: ega.geo_pos, m: ega.azimuthal_equidistant, el: ega.ellipsoid = ...) -> ega.vec2d: ...

def aeqd_inverse(xy: ega.vec2d, m: ega.azimuthal_equidistant, el: ega.ellipsoid = ...) -> ega.geo_pos: ...

def b_box(arg0: ega.vec3d, arg1: ega.magnetised_box, /) -> ega.vec3d: ...

@overload
def b_dipole(arg0: ega.vec3d, arg1: ega.vec3d, /) -> ega.vec3d: ...

@overload
def b_dipole(arg0: ega.vec3d, arg1: ega.bivec3d, /) -> ega.bivec3d: ...

def b_line_current(arg0: ega.vec2d, arg1: ega.line_current, /) -> ega.vec2d: ...

def b_segment(arg0: ega.vec3d, arg1: ega.current_segment, /) -> ega.vec3d: ...

def circle_contour(arg0: ega.vec2d, arg1: float, arg2: int, /) -> list[ega.contour_point]: ...

def circle_loop(arg0: ega.vec3d, arg1: ega.vec3d, arg2: float, arg3: int, arg4: float, /) -> list[ega.current_segment]: ...

def critical_damping(arg0: float, arg1: float, /) -> float: ...

def deg2dms(deg: float, which: geo_angle, sec_decimals: int = 1) -> str: ...

def deg2rad(arg: float, /) -> float: ...

def densify(arg0: ega.geo_pos, arg1: ega.geo_pos, arg2: float, /) -> list[ega.geo_pos]: ...

def dipole_coupling(arg0: ega.vec3d, arg1: ega.bivec3d, arg2: ega.bivec3d, /) -> float: ...

@overload
def dipole_force(arg0: ega.vec3d, arg1: ega.vec3d, arg2: ega.vec3d, /) -> ega.vec3d: ...

@overload
def dipole_force(arg0: ega.vec3d, arg1: ega.bivec3d, arg2: ega.bivec3d, /) -> ega.vec3d: ...

@overload
def dipole_wrench(arg0: ega.vec3d, arg1: ega.bivec3d, arg2: ega.vec3d, arg3: ega.bivec3d, /) -> pga.bivec3dp: ...

@overload
def dipole_wrench(arg0: ega.vec3d, arg1: ega.vec3d, arg2: ega.vec3d, arg3: ega.vec3d, /) -> pga.bivec3dp: ...

@overload
def distance_from_geocenter(p: ega.geo_pos, el: ega.ellipsoid = ...) -> float: ...

@overload
def distance_from_geocenter(p: pga.geo_pos2dp, el: ega.ellipsoid = ...) -> float: ...

def dms2deg(arg0: str, arg1: geo_angle, /) -> float: ...

def dms2rad(arg0: str, arg1: geo_angle, /) -> float: ...

def earth_rotation_angle(arg: float, /) -> float: ...

def ecef_rotor(t: float, theta0: float = 0.0) -> ega.mvec3d_e: ...

def electric_field(F: sta.bivec4ds, c: float = 299792458.0) -> ega.vec3d: ...

def elements_from_state(s: ega.orbit_state, gm: float = 398600441800000.0) -> ega.kepler_elements: ...

def etrs89_laea() -> ega.lambert_azimuthal: ...

def fact(arg: int, /) -> float: ...

def faraday_bivector(E: ega.vec3d, b: ega.vec3d, c: float = 299792458.0) -> sta.bivec4ds: ...

def fd_derivative(x: Sequence[float], f: Sequence[float], deriv: int, kind: fd_kind = fd_kind.explicit_fd, order: int = 2) -> list[float]: ...

def four_velocity(v: ega.vec3d, c: float = 299792458.0) -> sta.vec4ds: ...

def geodesic_direct(a: ega.geo_pos, azi1: float, s12: float, el: ega.ellipsoid = ...) -> ega.geodesic_destination: ...

def geodesic_inverse(a: ega.geo_pos, b: ega.geo_pos, el: ega.ellipsoid = ...) -> ega.geodesic_solution: ...

def geodesic_path(a: ega.geo_pos, b: ega.geo_pos, max_step: float, el: ega.ellipsoid = ...) -> list[ega.geo_pos]: ...

@overload
def gr(arg: ega.scalar2d, /) -> int: ...

@overload
def gr(arg: ega.vec2d, /) -> int: ...

@overload
def gr(arg: ega.pscalar2d, /) -> int: ...

@overload
def gr(arg: ega.scalar3d, /) -> int: ...

@overload
def gr(arg: ega.vec3d, /) -> int: ...

@overload
def gr(arg: ega.bivec3d, /) -> int: ...

@overload
def gr(arg: ega.pscalar3d, /) -> int: ...

@overload
def gr(arg: pga.scalar2dp, /) -> int: ...

@overload
def gr(arg: pga.vec2dp, /) -> int: ...

@overload
def gr(arg: pga.bivec2dp, /) -> int: ...

@overload
def gr(arg: pga.pscalar2dp, /) -> int: ...

@overload
def gr(arg: pga.scalar3dp, /) -> int: ...

@overload
def gr(arg: pga.vec3dp, /) -> int: ...

@overload
def gr(arg: pga.bivec3dp, /) -> int: ...

@overload
def gr(arg: pga.trivec3dp, /) -> int: ...

@overload
def gr(arg: pga.pscalar3dp, /) -> int: ...

@overload
def gr(arg: sta.scalar4ds, /) -> int: ...

@overload
def gr(arg: sta.vec4ds, /) -> int: ...

@overload
def gr(arg: sta.bivec4ds, /) -> int: ...

@overload
def gr(arg: sta.trivec4ds, /) -> int: ...

@overload
def gr(arg: sta.pscalar4ds, /) -> int: ...

@overload
def gr(arg: cga.scalar2dc, /) -> int: ...

@overload
def gr(arg: cga.vec2dc, /) -> int: ...

@overload
def gr(arg: cga.bivec2dc, /) -> int: ...

@overload
def gr(arg: cga.trivec2dc, /) -> int: ...

@overload
def gr(arg: cga.pscalar2dc, /) -> int: ...

@overload
def gr(arg: cga.scalar3dc, /) -> int: ...

@overload
def gr(arg: cga.vec3dc, /) -> int: ...

@overload
def gr(arg: cga.bivec3dc, /) -> int: ...

@overload
def gr(arg: cga.trivec3dc, /) -> int: ...

@overload
def gr(arg: cga.quadvec3dc, /) -> int: ...

@overload
def gr(arg: cga.pscalar3dc, /) -> int: ...

def j2_acceleration(x: ega.vec3d, gm: float = 398600441800000.0, re: float = 6378137.0, j2: float = 0.00108263) -> ega.vec3d: ...

def ks_from_state(s: ega.orbit_state, gm: float = 398600441800000.0) -> ega.ks_state: ...

def ks_to_state(arg: ega.ks_state, /) -> ega.orbit_state: ...

def laea_at(arg: ega.geo_pos, /) -> ega.lambert_azimuthal: ...

def laea_forward(p: ega.geo_pos, m: ega.lambert_azimuthal, el: ega.ellipsoid = ...) -> ega.vec2d: ...

def laea_inverse(xy: ega.vec2d, m: ega.lambert_azimuthal, el: ega.ellipsoid = ...) -> ega.geo_pos: ...

def linear_step(arg0: float, arg1: float, arg2: float, /) -> float: ...

def look_angles(s: ega.orbit_state, station: ega.geo_pos, theta0: float = 0.0, el: ega.ellipsoid = ...) -> ega.look_angle: ...

@overload
def lorentz_force(arg0: ega.vec2d, arg1: ega.pscalar2d, /) -> ega.vec2d: ...

@overload
def lorentz_force(arg0: ega.vec3d, arg1: ega.vec3d, /) -> ega.vec3d: ...

@overload
def lorentz_force(arg0: sta.bivec4ds, arg1: sta.vec4ds, arg2: float, /) -> sta.vec4ds: ...

def lorentz_rotor_rate(arg0: sta.bivec4ds, arg1: sta.mvec4ds_e, arg2: float, arg3: float, /) -> sta.mvec4ds_e: ...

def magnetic_field(arg: sta.bivec4ds, /) -> ega.vec3d: ...

def magnetised_disc_currents(arg0: ega.vec2d, arg1: float, arg2: ega.vec2d, arg3: int, /) -> list[ega.line_current]: ...

def magnetised_sphere_currents(arg0: ega.vec3d, arg1: float, arg2: ega.vec3d, arg3: int, arg4: int, /) -> list[ega.current_segment]: ...

def make_quadrature(a: float, b: float, nodes: Sequence[float], d_nodes: Sequence[float] = []) -> ega.quadrature_rule: ...

def max_explicit_stiffness(I: float, dt: float, ratio: float = 1.0) -> float: ...

def rad2deg(arg: float, /) -> float: ...

def rad2dms(rad: float, which: geo_angle, sec_decimals: int = 1) -> str: ...

def radps2Hz(arg: float, /) -> float: ...

def radps2rpm(arg: float, /) -> float: ...

@overload
def rgr(arg: pga.scalar2dp, /) -> int: ...

@overload
def rgr(arg: pga.vec2dp, /) -> int: ...

@overload
def rgr(arg: pga.bivec2dp, /) -> int: ...

@overload
def rgr(arg: pga.pscalar2dp, /) -> int: ...

@overload
def rgr(arg: pga.scalar3dp, /) -> int: ...

@overload
def rgr(arg: pga.vec3dp, /) -> int: ...

@overload
def rgr(arg: pga.bivec3dp, /) -> int: ...

@overload
def rgr(arg: pga.trivec3dp, /) -> int: ...

@overload
def rgr(arg: pga.pscalar3dp, /) -> int: ...

@overload
def rgr(arg: cga.scalar2dc, /) -> int: ...

@overload
def rgr(arg: cga.vec2dc, /) -> int: ...

@overload
def rgr(arg: cga.bivec2dc, /) -> int: ...

@overload
def rgr(arg: cga.trivec2dc, /) -> int: ...

@overload
def rgr(arg: cga.pscalar2dc, /) -> int: ...

@overload
def rgr(arg: cga.scalar3dc, /) -> int: ...

@overload
def rgr(arg: cga.vec3dc, /) -> int: ...

@overload
def rgr(arg: cga.bivec3dc, /) -> int: ...

@overload
def rgr(arg: cga.trivec3dc, /) -> int: ...

@overload
def rgr(arg: cga.quadvec3dc, /) -> int: ...

@overload
def rgr(arg: cga.pscalar3dc, /) -> int: ...

def rk4_get_time(arg0: float, arg1: float, arg2: int, /) -> float: ...

def rpm2radps(arg: float, /) -> float: ...

def sign(arg: float, /) -> float: ...

def signum(arg: float, /) -> float: ...

def smooth_step(arg0: float, arg1: float, arg2: float, /) -> float: ...

def smoother_step(arg0: float, arg1: float, arg2: float, /) -> float: ...

def sphere_surface(arg0: ega.vec3d, arg1: float, arg2: int, arg3: int, /) -> list[ega.surface_point]: ...

def state_from_elements(el: ega.kepler_elements, gm: float = 398600441800000.0, t: float = 0.0) -> ega.orbit_state: ...

def stopping_accel_bound(arg0: float, arg1: float, arg2: float, arg3: float, /) -> float: ...

def subsatellite_point(s: ega.orbit_state, theta0: float = 0.0, el: ega.ellipsoid = ...) -> ega.geo_pos: ...

@overload
def surface_current(arg0: ega.vec2d, arg1: ega.vec2d, /) -> ega.pscalar2d: ...

@overload
def surface_current(arg0: ega.vec3d, arg1: ega.vec3d, /) -> ega.vec3d: ...

def tm_forward(p: ega.geo_pos, tm: ega.transverse_mercator, el: ega.ellipsoid = ...) -> ega.vec2d: ...

def tm_inverse(en: ega.vec2d, tm: ega.transverse_mercator, el: ega.ellipsoid = ...) -> ega.geo_pos: ...

def to_ecef(s: ega.orbit_state, theta0: float = 0.0) -> ega.orbit_state: ...

@overload
def to_geo_pos(p: ega.geo_pos_dms, geoid_undulation: float = 0.0) -> ega.geo_pos: ...

@overload
def to_geo_pos(p: pga.geo_pos_dms2dp, geoid_undulation: float = 0.0) -> pga.geo_pos2dp: ...

@overload
def traction(arg0: ega.vec2d, arg1: ega.vec2d, /) -> ega.vec2d: ...

@overload
def traction(arg0: ega.vec3d, arg1: ega.vec3d, /) -> ega.vec3d: ...

def tridiag_solve(arg0: Sequence[float], arg1: Sequence[float], arg2: Sequence[float], arg3: Sequence[float], /) -> list[float]: ...

def utm_zone(zone: int, north: bool = True) -> ega.transverse_mercator: ...

earth_gm: float = 398600441800000.0

earth_j2: float = 0.00108263

earth_omega: float = 7.292115e-05

eps: float = 1.1102230246251565e-15

eps_congruent: float = 9.992007221626409e-13

grs80: ega.ellipsoid = ...

mu0: float = 1.2566370614359173e-06

speed_of_light: float = 299792458.0

wgs84: ega.ellipsoid = ...

@overload
def rk4_step(u: Sequence[ega.vec2d], uh: Sequence[Sequence[ega.vec2d]], rhs: Sequence[ega.vec2d], dt: float, rk_step: int) -> tuple[list[ega.vec2d], list[list[ega.vec2d]]]: ...

@overload
def rk4_step(u: Sequence[ega.vec3d], uh: Sequence[Sequence[ega.vec3d]], rhs: Sequence[ega.vec3d], dt: float, rk_step: int) -> tuple[list[ega.vec3d], list[list[ega.vec3d]]]: ...

@overload
def rk4_step(u: Sequence[pga.vec2dp], uh: Sequence[Sequence[pga.vec2dp]], rhs: Sequence[pga.vec2dp], dt: float, rk_step: int) -> tuple[list[pga.vec2dp], list[list[pga.vec2dp]]]: ...

@overload
def rk4_step(u: Sequence[pga.vec3dp], uh: Sequence[Sequence[pga.vec3dp]], rhs: Sequence[pga.vec3dp], dt: float, rk_step: int) -> tuple[list[pga.vec3dp], list[list[pga.vec3dp]]]:
    """
    Runge-Kutta 4 sub-step (vector overload). Returns (u_new, (uh0_new, uh1_new)). VecType is dispatched on the element type of `u`.
    """

@overload
def minnorm_solve(A: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)], b: Sequence[float], rtol: float = 1e-12, max_rank: int | None = None) -> tuple[Annotated[NDArray[numpy.float64], dict(shape=(None,))], int]: ...

@overload
def minnorm_solve(A: Sequence[float], b: Sequence[float], ncols: int, rtol: float = 1e-12, max_rank: int | None = None) -> tuple[list[float], int]:
    """
    The Moore-Penrose solution A^+ b at any shape and rank: least squares where A has more rows than columns, minimum norm where it has fewer, both where its rank drops. Returns (x, rank); a pivot below rtol of the largest counts as zero.
    """

@overload
def pseudo_inverse(A: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)], rtol: float = 1e-12) -> tuple[Annotated[NDArray[numpy.float64], dict(shape=(None, None))], int]: ...

@overload
def pseudo_inverse(A: Sequence[float], rows: int, ncols: int, rtol: float = 1e-12) -> tuple[list[float], int]:
    """
    The Moore-Penrose inverse A^+ as an ncols x rows matrix. Returns (A^+, rank). For one right-hand side minnorm_solve gives the same answer without forming it.
    """

@overload
def nullspace_basis(A: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)], rtol: float = 1e-12, max_rank: int | None = None) -> tuple[Annotated[NDArray[numpy.float64], dict(shape=(None, None))], int]: ...

@overload
def nullspace_basis(A: Sequence[float], rows: int, ncols: int, rtol: float = 1e-12, max_rank: int | None = None) -> tuple[list[float], int]:
    """
    An orthonormal basis of the null space of A, one vector per COLUMN of an ncols x (ncols - rank) matrix. Returns (N, rank).
    """

@overload
def bvls_solve(A: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)], b: Sequence[float], lo: Sequence[float], hi: Sequence[float], max_iter: int = 0) -> tuple[Annotated[NDArray[numpy.float64], dict(shape=(None,))], int]: ...

@overload
def bvls_solve(A: Sequence[float], b: Sequence[float], ncols: int, lo: Sequence[float], hi: Sequence[float], max_iter: int = 0) -> tuple[list[float], int]:
    """
    The minimizer of |A x - b| within the box lo <= x <= hi (math.inf where a variable is unbounded). Returns (x, iterations); max_iter = 0 is the C++ default. Raises RuntimeError where it does not converge.
    """

@overload
def qp_ls_solve(A: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)], b: Sequence[float], E: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)] | None, e: Sequence[float] | None, C: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)] | None, d: Sequence[float] | None, lo: Sequence[float], hi: Sequence[float], x: Sequence[float], max_iter: int = 0, tol: float = 1e-10) -> tuple[Annotated[NDArray[numpy.float64], dict(shape=(None,))], int, bool]: ...

@overload
def qp_ls_solve(A: Sequence[float], b: Sequence[float], ncols: int, E: Sequence[float], e: Sequence[float], C: Sequence[float], d: Sequence[float], lo: Sequence[float], hi: Sequence[float], x: Sequence[float], max_iter: int = 0, tol: float = 1e-10) -> tuple[list[float], int, bool]:
    """
    The minimizer of |A x - b| with E x = e, C x >= d and lo <= x <= hi (empty lists for no rows). x is a FEASIBLE starting point and is not changed. Returns (x, iterations, certified); certified is False where the solver stopped at a point it could not prove to be the optimum. Raises RuntimeError for a start that is not feasible and where it does not converge.
    """

@overload
def kkt_solve(M: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)], G: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)], f: Sequence[float], g: Sequence[float], rank: int | None = None) -> tuple[Annotated[NDArray[numpy.float64], dict(shape=(None,))], Annotated[NDArray[numpy.float64], dict(shape=(None,))], int]: ...

@overload
def kkt_solve(M: Sequence[float], G: Sequence[float], f: Sequence[float], g: Sequence[float], n: int, m: int, rank: int | None = None) -> tuple[list[float], list[float], int]:
    """
    The constrained system M x + G^T l = f, G x = g, with M (n x n) symmetric and G (m x n) of any rank: the accelerations x and the multipliers l of a mechanism with constraints. Returns (x, l, rank of G); where rows of G depend on each other, l is the multiplier of minimum norm.
    """

@overload
def lu_solve(A: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)], b: Sequence[float]) -> Annotated[NDArray[numpy.float64], dict(shape=(None,))]: ...

@overload
def lu_solve(A: Sequence[float], b: Sequence[float], n: int) -> list[float]:
    """
    The solution of the square system A x = b. A singular A is not refused: minnorm_solve is the function for a system that may lose rank.
    """

@overload
def lstsq_solve(A: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)], b: Sequence[float], damping: float = 0.0) -> Annotated[NDArray[numpy.float64], dict(shape=(None,))]: ...

@overload
def lstsq_solve(A: Sequence[float], b: Sequence[float], ncols: int, damping: float = 0.0) -> list[float]:
    """
    minnorm_solve without the rank; with damping > 0 the damped least-squares (Tikhonov) solution instead.
    """

@overload
def matrix_rank(A: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)], rtol: float = 1e-12) -> int: ...

@overload
def matrix_rank(A: Sequence[float], rows: int, ncols: int, rtol: float = 1e-12) -> int:
    """The number of pivots above rtol of the largest."""

@overload
def nullspace_project(A: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)], v: Sequence[float], damping: float = 0.0) -> Annotated[NDArray[numpy.float64], dict(shape=(None,))]: ...

@overload
def nullspace_project(A: Sequence[float], v: Sequence[float], rows: int, ncols: int, damping: float = 0.0) -> list[float]:
    """The part of v that A does not see: v - A^+ A v."""

@overload
def generalized_sym_eigen(K: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)], M: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C', device='cpu', writable=False)], max_sweeps: int = 50) -> tuple[Annotated[NDArray[numpy.float64], dict(shape=(None,))], Annotated[NDArray[numpy.float64], dict(shape=(None, None))]]: ...

@overload
def generalized_sym_eigen(K: Sequence[float], M: Sequence[float], n: int, max_sweeps: int = 50) -> tuple[list[float], list[float]]:
    """
    K v = lambda M v for symmetric K and M, M positive definite: (lambda, V), the eigenvalues ascending, the eigenvectors the columns of V with V^T M V = 1.
    """
