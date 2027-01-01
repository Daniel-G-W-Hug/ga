"""The dense solvers in Python (ga_py/src/bindings_solver.cpp).

Two forms of each function: two-dimensional NumPy arrays, and the flat row-major lists of
C++ with the sizes as arguments. The results are compared with NumPy where it has the
function; where it has none -- the box, the quadratic program -- with the best of all
combinations of active constraints, enumerated.
"""
from __future__ import annotations

import gc
import itertools
import math

import numpy as np
import pytest

import ga_py

INF = math.inf
RNG = np.random.default_rng(20270101)
SHAPES = [(3, 3), (5, 3), (3, 5), (1, 4), (4, 1)]


def low_rank(m: int, n: int, r: int) -> np.ndarray:
    return RNG.normal(size=(m, r)) @ RNG.normal(size=(r, n))


# ---------------------------------------------------------------------------
# any shape, any rank
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("m, n", SHAPES)
def test_minnorm_and_pseudo_inverse_against_numpy(m, n):
    for A, r in ((RNG.normal(size=(m, n)), min(m, n)), (low_rank(m, n, 1), 1)):
        b = RNG.normal(size=m)
        pinv = np.linalg.pinv(A, rcond=1e-10)
        x, rank = ga_py.minnorm_solve(A, b)
        assert rank == r == ga_py.matrix_rank(A)
        np.testing.assert_allclose(x, pinv @ b, rtol=0, atol=1e-11 * np.linalg.norm(pinv))
        P, rank = ga_py.pseudo_inverse(A)
        assert rank == r and P.shape == (n, m)
        np.testing.assert_allclose(P, pinv, rtol=0, atol=1e-11 * np.linalg.norm(pinv))
        np.testing.assert_array_equal(ga_py.lstsq_solve(A, b), x)


@pytest.mark.parametrize("m, n", SHAPES)
def test_nullspace_basis(m, n):
    for A, r in ((RNG.normal(size=(m, n)), min(m, n)), (low_rank(m, n, 1), 1)):
        N, rank = ga_py.nullspace_basis(A)
        assert rank == r and N.shape == (n, n - r)  # (n, 0) where there is none
        np.testing.assert_allclose(A @ N, 0.0, atol=1e-13)
        np.testing.assert_allclose(N.T @ N, np.eye(n - r), atol=1e-14)
        v = RNG.normal(size=n)
        np.testing.assert_allclose(ga_py.nullspace_project(A, v), N @ (N.T @ v),
                                   atol=1e-12)


def test_the_rank_is_the_caller_s_decision():
    """A second row that repeats the first to 1e-9: rank two at the default, one at a
    coarser rtol or where the caller says so, and the answers are far apart."""
    A, b = np.array([[1.0, 1.0], [1.0, 1.0 + 1e-9]]), [1.0, 2.0]
    x, rank = ga_py.minnorm_solve(A, b)
    assert rank == 2 and np.max(np.abs(x)) > 1e8
    for y, r in (ga_py.minnorm_solve(A, b, rtol=1e-6), ga_py.minnorm_solve(A, b, max_rank=1)):
        assert r == 1
        np.testing.assert_allclose(y, [0.75, 0.75], atol=1e-8)
    assert ga_py.nullspace_basis(A)[1] == 2
    assert ga_py.nullspace_basis(A, max_rank=1)[0].shape == (2, 1)
    assert ga_py.pseudo_inverse(A, rtol=1e-6)[1] == 1


def test_square_damped_and_modes_against_numpy():
    A, b = RNG.normal(size=(4, 4)), RNG.normal(size=4)
    np.testing.assert_allclose(ga_py.lu_solve(A, b), np.linalg.solve(A, b), rtol=1e-11)
    # lambda^2 = damping * trace(A^T A) / n
    lam2 = 1e-2 * np.trace(A.T @ A) / 4
    np.testing.assert_allclose(ga_py.lstsq_solve(A, b, damping=1e-2),
                               np.linalg.solve(A.T @ A + lam2 * np.eye(4), A.T @ b),
                               rtol=1e-11)
    K, M = A @ A.T, np.diag([1.0, 2.0, 3.0, 4.0])
    lam, V = ga_py.generalized_sym_eigen(K, M)
    np.testing.assert_allclose(K @ V, M @ V @ np.diag(lam), atol=1e-12)
    np.testing.assert_allclose(V.T @ M @ V, np.eye(4), atol=1e-13)
    assert np.all(np.diff(lam) >= 0)
    a, c = [0.0, 1.0, 1.0], [1.0, 1.0, 0.0]  # tridiag_solve: diagonals, lists or arrays
    T = np.diag([4.0] * 3) + np.diag([1.0] * 2, 1) + np.diag([1.0] * 2, -1)
    for conv in (list, np.array):
        x = ga_py.tridiag_solve(conv(a), conv([4.0] * 3), conv(c), conv([1.0, 2.0, 3.0]))
        np.testing.assert_allclose(x, np.linalg.solve(T, [1.0, 2.0, 3.0]), rtol=1e-14)


# ---------------------------------------------------------------------------
# a box, and general constraints: against every combination of active rows
# ---------------------------------------------------------------------------

def best_by_enumeration(A, b, E, e, rows, rhs):
    """min |A x - b| with E x = e and rows x >= rhs: the equality-constrained minimizer
    for every subset of the inequalities held as equalities, the best feasible one."""
    n, best, best_x = A.shape[1], INF, None
    for k in range(n - len(e) + 1):
        for held in itertools.combinations(range(len(rhs)), k):
            H = np.vstack([E, rows[list(held)]]) if held else E
            h = np.concatenate([e, rhs[list(held)]]) if held else e
            m = len(h)
            kkt = np.block([[A.T @ A, H.T], [H, np.zeros((m, m))]])
            x = (np.linalg.pinv(kkt, rcond=1e-11) @ np.concatenate([A.T @ b, h]))[:n]
            if np.any(np.abs(H @ x - h) > 1e-9) or np.any(rows @ x < rhs - 1e-9):
                continue
            f = np.linalg.norm(A @ x - b)
            if f < best:
                best, best_x = f, x
    return best_x


def box_rows(lo, hi):
    n = len(lo)
    return np.vstack([np.eye(n), -np.eye(n)]), np.concatenate([lo, -np.asarray(hi)])


def test_bvls_is_the_optimum_in_the_box():
    clamped_is_worse = 0
    for _ in range(50):
        A, b = RNG.normal(size=(4, 3)), 3.0 * RNG.normal(size=4)
        lo, hi = -RNG.uniform(0.1, 1.0, 3), RNG.uniform(0.1, 1.0, 3)
        x, iters = ga_py.bvls_solve(A, b, lo, hi)
        want = best_by_enumeration(A, b, np.zeros((0, 3)), np.zeros(0), *box_rows(lo, hi))
        np.testing.assert_allclose(x, want, atol=1e-10)
        assert np.all(x >= lo) and np.all(x <= hi) and iters >= 0
        # the unconstrained answer cut to the box is a different point
        cut = np.clip(np.linalg.lstsq(A, b)[0], lo, hi)
        clamped_is_worse += np.linalg.norm(A @ cut - b) > np.linalg.norm(A @ x - b) + 1e-6
    assert clamped_is_worse >= 25, clamped_is_worse
    # an unbounded box is the minimum-norm solution
    A, b = RNG.normal(size=(2, 3)), RNG.normal(size=2)
    np.testing.assert_allclose(ga_py.bvls_solve(A, b, [-INF] * 3, [INF] * 3)[0],
                               np.linalg.pinv(A) @ b, atol=1e-12)


def test_qp_is_the_optimum_under_its_constraints():
    active = 0
    for _ in range(50):
        A, b = RNG.normal(size=(4, 3)), 3.0 * RNG.normal(size=4)
        x0 = RNG.uniform(-0.5, 0.5, 3)  # feasible by construction
        E = RNG.normal(size=(1, 3))
        C = RNG.normal(size=(2, 3))
        e, d = E @ x0, C @ x0 - RNG.uniform(0.0, 0.3, 2)
        lo, hi = np.full(3, -1.0), np.full(3, 1.0)
        start = x0.copy()
        x, iters, certified = ga_py.qp_ls_solve(A, b, E, e, C, d, lo, hi, x0)
        np.testing.assert_array_equal(x0, start)  # the start is not changed
        rows, rhs = box_rows(lo, hi)
        want = best_by_enumeration(A, b, E, e, np.vstack([C, rows]),
                                   np.concatenate([d, rhs]))
        np.testing.assert_allclose(x, want, atol=1e-8)
        np.testing.assert_allclose(E @ x, e, atol=1e-12)
        assert certified is True and iters >= 1
        active += np.any(C @ x < d + 1e-9)
    assert active >= 15, active  # the rows of C do decide some of them


def test_qp_without_rows_is_the_box():
    A, b = RNG.normal(size=(4, 3)), 3.0 * RNG.normal(size=4)
    lo, hi = [-0.3] * 3, [0.3] * 3
    want = ga_py.bvls_solve(A, b, lo, hi)[0]
    none = np.zeros((0, 3))
    for E, e in ((None, None), (none, [])):
        x, _, certified = ga_py.qp_ls_solve(A, b, E, e, None, None, lo, hi, [0.0] * 3)
        np.testing.assert_allclose(x, want, atol=1e-12)
        assert certified


def test_what_the_programs_refuse():
    A = np.eye(2)
    with pytest.raises(RuntimeError, match="starting point"):
        ga_py.qp_ls_solve(A, [0.0, 0.0], None, None, None, None, [0, 0], [1, 1], [2, 0])
    with pytest.raises(RuntimeError, match="equality"):
        ga_py.qp_ls_solve(A, [0, 0], np.array([[1.0, 1.0]]), [1.0], None, None,
                          [-1, -1], [1, 1], [0, 0])
    with pytest.raises(RuntimeError, match="lo <= hi"):
        ga_py.bvls_solve(A, [0.0, 0.0], [1, 1], [0, 0])
    with pytest.raises(RuntimeError, match="max_iter"):
        ga_py.bvls_solve(A, [9.0, 9.0], [-1, -1], [1, 1], max_iter=1)


# ---------------------------------------------------------------------------
# constrained dynamics
# ---------------------------------------------------------------------------

def test_kkt_solves_both_rows():
    B = RNG.normal(size=(5, 5))
    M, G = B @ B.T + np.eye(5), RNG.normal(size=(2, 5))
    f, g = RNG.normal(size=5), RNG.normal(size=2)
    x, lam, rank = ga_py.kkt_solve(M, G, f, g)
    assert rank == 2
    np.testing.assert_allclose(M @ x + G.T @ lam, f, atol=1e-12)
    np.testing.assert_allclose(G @ x, g, atol=1e-12)


def test_kkt_with_a_constraint_twice():
    """A mass of 2 kg on two supports at the same place: it does not move, and the
    support's force, 19.62 N upward, is split evenly. G^T l is the force the constraint
    takes, so l is negative where the ground pushes."""
    M, f = np.diag([2.0, 2.0]), [0.0, -19.62]
    G = np.array([[0.0, 1.0], [0.0, 1.0]])
    x, lam, rank = ga_py.kkt_solve(M, G, f, [0.0, 0.0])
    assert rank == 1
    np.testing.assert_allclose(x, 0.0, atol=1e-14)
    np.testing.assert_allclose(lam, [-9.81, -9.81], rtol=1e-14)
    one = ga_py.kkt_solve(M, G[:1], f, [0.0])
    np.testing.assert_allclose(one[1], [-19.62], rtol=1e-14)
    # the rank where the caller has decided it: almost the same row counts as the same
    G[1, 0] = 1e-9
    assert ga_py.kkt_solve(M, G, f, [0.0, 0.0])[2] == 2
    x, lam, rank = ga_py.kkt_solve(M, G, f, [0.0, 0.0], rank=1)
    assert rank == 1 and np.max(np.abs(x)) < 1e-7
    np.testing.assert_allclose(lam, [-9.81, -9.81], rtol=1e-6)


# ---------------------------------------------------------------------------
# the two forms
# ---------------------------------------------------------------------------

A23 = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.5]])
A33 = np.array([[4.0, 1.0, 0.5], [1.0, 3.0, 0.2], [0.5, 0.2, 2.0]])
M33 = np.diag([1.0, 2.0, 3.0])
LO, HI = [-0.1] * 3, [0.2] * 3

FORMS = {  # name: (the array call's arguments, the list call's)
    "minnorm_solve": ((A23, [1.0, 2.0]), (A23.ravel(), [1.0, 2.0], 3)),
    "pseudo_inverse": ((A23,), (A23.ravel(), 2, 3)),
    "nullspace_basis": ((A23,), (A23.ravel(), 2, 3)),
    "lstsq_solve": ((A23, [1.0, 2.0], 0.1), (A23.ravel(), [1.0, 2.0], 3, 0.1)),
    "matrix_rank": ((A23,), (A23.ravel(), 2, 3)),
    "nullspace_project": ((A23, [1.0, 0.0, 0.0]), (A23.ravel(), [1.0, 0.0, 0.0], 2, 3)),
    "lu_solve": ((A33, [1.0, 2.0, 3.0]), (A33.ravel(), [1.0, 2.0, 3.0], 3)),
    "generalized_sym_eigen": ((A33, M33), (A33.ravel(), M33.ravel(), 3)),
    "bvls_solve": ((A23, [1.0, 2.0], LO, HI), (A23.ravel(), [1.0, 2.0], 3, LO, HI)),
    "qp_ls_solve": ((A23, [1.0, 2.0], A23[:1], [0.0], None, None, LO, HI, [0.0] * 3),
                    (A23.ravel(), [1.0, 2.0], 3, A23[0], [0.0], [], [], LO, HI, [0.0] * 3)),
    "kkt_solve": ((A33, A23, [1.0, 2.0, 3.0], [0.0, 1.0]),
                  (A33.ravel(), A23.ravel(), [1.0, 2.0, 3.0], [0.0, 1.0], 3, 2)),
}


ANY_NUMBER_OF_ROWS = {"pseudo_inverse", "nullspace_basis", "matrix_rank",
                      "nullspace_project"}


def parts(result):
    return result if isinstance(result, tuple) else (result,)


@pytest.mark.parametrize("name", FORMS)
def test_arrays_and_lists_give_the_same(name):
    """Bit for bit; arrays come back for arrays, lists for lists."""
    fn, (arrays, lists) = getattr(ga_py, name), FORMS[name]
    lists = [a.tolist() if isinstance(a, np.ndarray) else a for a in lists]
    a, b = parts(fn(*arrays)), parts(fn(*lists))
    assert len(a) == len(b)
    for x, y in zip(a, b):
        if isinstance(y, list):
            assert isinstance(x, np.ndarray) and x.dtype == np.float64
            assert x.ravel().tolist() == y
        else:
            assert type(x) is type(y) and x == y


@pytest.mark.parametrize("name", FORMS)
def test_a_wrong_size_is_refused(name):
    """Every argument that has a size, one entry short: ValueError, never a read past the
    end of a list."""
    fn, (arrays, lists) = getattr(ga_py, name), FORMS[name]
    lists = [a.tolist() if isinstance(a, np.ndarray) else a for a in lists]
    tried = 0
    for args in (list(arrays), lists):
        for i, a in enumerate(args):
            if isinstance(a, (list, np.ndarray)) and len(a) > 0:
                if isinstance(a, np.ndarray) and name in ANY_NUMBER_OF_ROWS:
                    continue  # a row fewer is another valid matrix
                with pytest.raises(ValueError, match=name):
                    fn(*args[:i], a[:-1], *args[i + 1:])
                tried += 1
    assert tried >= 1


def test_what_passes_for_a_matrix():
    """Integers, Fortran order and a slice with strides are converted; one dimension or
    three are no matrix."""
    want = ga_py.pseudo_inverse(np.array([[1.0, 2.0], [3.0, 5.0], [0.0, 1.0]]))[0]
    A = np.array([[1, 2], [3, 5], [0, 1]])
    big = np.zeros((6, 4))
    big[::2, ::2] = A
    for B in (A, np.asfortranarray(A, dtype=float), big[::2, ::2], A.astype(np.float32)):
        np.testing.assert_array_equal(ga_py.pseudo_inverse(B)[0], want)
    for B in (np.zeros(4), np.zeros((2, 2, 1)), [[1.0, 2.0], [3.0, 4.0]]):
        with pytest.raises(TypeError):
            ga_py.pseudo_inverse(B)


def test_one_column_is_a_matrix():
    """An older NumPy converts each row of an (m, 1) array to a number (2.5 refuses it),
    so the array would pass for a flat list there, and an integer damping for its number
    of columns. The array form is tried first: damping 1 halves the answer."""
    A = np.array([[1.0], [2.0], [2.0]])
    for damping in (1, 1.0):
        x = ga_py.lstsq_solve(A, [1.0, 2.0, 2.0], damping)
        assert isinstance(x, np.ndarray)
        np.testing.assert_allclose(x, [0.5], rtol=1e-15)


def test_by_keyword_and_the_result_owns_its_numbers():
    x = ga_py.lu_solve(b=[2.0, 4.0], A=np.diag([2.0, 4.0]))
    y = ga_py.lu_solve(A=[2.0, 0.0, 0.0, 4.0], b=[2.0, 4.0], n=2)
    gc.collect()
    junk = [ga_py.lu_solve(np.diag([1.0, 1.0]), [7.0, 7.0]) for _ in range(100)]
    assert x.tolist() == y == [1.0, 1.0] and len(junk) == 100
    x[0] = 3.0  # writable
    assert x.tolist() == [3.0, 1.0]
