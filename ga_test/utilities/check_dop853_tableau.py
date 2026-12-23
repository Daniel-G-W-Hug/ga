#!/usr/bin/env python3
"""The DOP853 tableau of the library against the Runge-Kutta order conditions, exactly.

    python3 check_dop853_tableau.py [path/to/ga_dop853_tableau.hpp]

Reads the literals of ga/detail/ga_dop853_tableau.hpp AS TEXT, turns each into an exact
rational (a Fraction of the decimal string, so a 30-digit literal stays 30 digits), and
evaluates every order condition of a Runge-Kutta method up to order 8 -- one per rooted
tree, 200 of them (Butcher; Hairer, Norsett, Wanner, "Solving ODEs I", sec. II.2):

    sum_i b_i Phi_i(t) = 1 / gamma(t),   Phi_i(t) = prod over the subtrees u of t of
                                                    sum_j a_ij Phi_j(u),  Phi_i(leaf) = 1

and the same for the embedded estimators, which must have the conditions of their order
with zero right-hand side: er (y8 - y5) and b - bhh (y8 - y3). The row sums
c_i = sum_j a_ij are checked first. A literal changed in any of its first 26
significant digits fails (measured on one weight: the 26th digit gives a residual of
9e-25, the 27th 9e-26, below the tolerance); a double reads 17 digits, so every change
that reaches a computation is caught. The falsification at the end perturbs one
coefficient in its 10th digit and must fail.

Exit status 0 when every condition holds below 1e-25 and the falsification fails; 1
otherwise. Plain Python, no third-party modules; about a second.
"""
import re
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

TOL = 1e-25  # the literals carry 30 digits; a mistyped digit shows far above this


def read_tab(path):
    src = Path(path).read_text()

    def arr(name):
        m = re.search(r"\b" + name + r"\[12\]\s*=\s*\{(.*?)\};", src, re.S)
        return [Fraction(x.strip()) for x in m.group(1).split(",") if x.strip()]

    m = re.search(r"\bdp8_a\[12\]\[12\]\s*=\s*\{(.*?)\};", src, re.S)
    rows = re.findall(r"\{([^{}]*)\}", m.group(1))
    a = [[Fraction(x.strip()) for x in r.split(",") if x.strip()] for r in rows]
    bhh = {k: Fraction(re.search(r"\b" + k + r"\s*=\s*([^;]+);", src).group(1).strip())
           for k in ("bhh1", "bhh2", "bhh3")}
    c, b, er = arr("dp8_c"), arr("dp8_b"), arr("dp8_er")
    assert len(a) == 12 and all(len(r) == 12 for r in a) and len(c) == len(b) == 12
    return a, b, c, er, bhh


# rooted trees as sorted tuples of subtrees; the leaf is ()
@lru_cache(maxsize=None)
def trees(n):
    """All rooted trees with n vertices."""
    if n == 1:
        return [()]
    out = set()
    for forest in forests(n - 1, n - 1):
        out.add(tuple(sorted(forest)))
    return sorted(out)


@lru_cache(maxsize=None)
def forests(n, maxsize):
    """Multisets of trees with n vertices in all, each tree of at most maxsize vertices,
    as sorted tuples (non-increasing in (size, tree))."""
    if n == 0:
        return [()]
    res = []
    for s in range(min(n, maxsize), 0, -1):
        for t in trees(s):
            for rest in forests(n - s, s):
                # keep the multiset canonical: rest's first tree must not exceed (s, t)
                if rest and (size(rest[0]), rest[0]) > (s, t):
                    continue
                res.append(((t,) + rest))
    return res


def size(t):
    return 1 + sum(size(u) for u in t)


def gamma(t):
    g = size(t)
    for u in t:
        g *= gamma(u)
    return g


def phi(t, a, memo):
    if t in memo:
        return memo[t]
    s = len(a)
    v = [Fraction(1)] * s
    for u in t:
        pu = phi(u, a, memo)
        au = [sum((a[i][j] * pu[j] for j in range(s)), Fraction(0)) for i in range(s)]
        v = [v[i] * au[i] for i in range(s)]
    memo[t] = v
    return v


def residuals(w, a, order, rhs=True):
    """max |sum w_i Phi_i(t) - 1/gamma(t)| (or - 0) per order, and the tree count"""
    memo = {}
    out = {}
    for n in range(1, order + 1):
        worst = Fraction(0)
        for t in trees(n):
            v = sum((wi * p for wi, p in zip(w, phi(t, a, memo))), Fraction(0))
            target = Fraction(1, gamma(t)) if rhs else Fraction(0)
            worst = max(worst, abs(v - target))
        out[n] = (float(worst), len(trees(n)))
    return out


def report(tag, res):
    for n, (r, nt) in res.items():
        print(f"DOP853_TABLEAU {tag:28s} order {n}: {nt:3d} trees, max residual {r:.1e}")


def main():
    default = Path(__file__).resolve().parents[2] / "ga" / "detail" / "ga_dop853_tableau.hpp"
    path = sys.argv[1] if len(sys.argv) > 1 else str(default)
    a, b, c, er, bhh = read_tab(path)
    ok = True
    counts = [len(trees(n)) for n in range(1, 9)]
    print(f"DOP853_TABLEAU trees per order 1..8: {counts} (200 in all)")
    ok &= counts == [1, 1, 2, 4, 9, 20, 48, 115]
    rs = max(abs(sum(a[i]) - c[i]) for i in range(12))
    print(f"DOP853_TABLEAU row sums: max |sum_j a_ij - c_i| = {float(rs):.1e}")
    ok &= float(rs) < TOL
    rb = residuals(b, a, 9)
    report("b (8th order)", rb)
    ok &= all(r < TOL for n, (r, _) in rb.items() if n <= 8)
    ok &= rb[9][0] > 1e-10  # the method is not of order 9
    re5 = residuals(er, a, 6, rhs=False)
    report("er (y8 - y5, zero to 5)", re5)
    ok &= all(r < TOL for n, (r, _) in re5.items() if n <= 5) and re5[6][0] > 1e-10
    e3 = list(b)
    e3[0] -= bhh["bhh1"]
    e3[8] -= bhh["bhh2"]
    e3[11] -= bhh["bhh3"]
    re3 = residuals(e3, a, 4, rhs=False)
    report("b - bhh (y8 - y3, zero to 3)", re3)
    ok &= all(r < TOL for n, (r, _) in re3.items() if n <= 3) and re3[4][0] > 1e-10
    # falsification: one coefficient off in its 10th significant digit
    a2 = [r[:] for r in a]
    a2[7][5] *= Fraction(10**10 + 1, 10**10)
    res = residuals(b, a2, 8)
    bad = [n for n, (r, _) in res.items() if r > 1e-20]
    print(f"DOP853_TABLEAU falsification a[7][5] * (1 + 1e-10): orders failing {bad}, "
          f"worst residual {max(r for r, _ in res.values()):.1e}")
    ok &= bool(bad)
    print(f"DOP853_TABLEAU {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
