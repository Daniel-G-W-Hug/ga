"""The example of ga_docu/ga_tutorial.pdf in Python: one triangle in the plane and in space.

Run from the project root (see ga_py/README.md §3.4):

    PYTHONPATH="$PWD/build/ga_py:$PWD/ga_py/python" \\
        ga_py/.venv/bin/python ga_py/demo/ga_tutorial.py

It prints the same lines as the C++ program in the tutorial (ga_docu/ga_tutorial.cpp).
"""
from ga_py import deg2rad, ega, pga


# the edges: vectors of the plane (EGA2D)
a, b = ega.vec2d(2, 1), ega.vec2d(2, 4)
R = ega.get_rotor(ega.e12_2d, deg2rad(90))
print(f"wdg(a, b)    {ega.wdg(a, b)}")  # twice the area
print(f"a * b        {a * b}")
print(f"b onto a     {ega.project_onto(b, a):.4g}")
print(f"a turned     {ega.rotate(a, R):.4g}")

# the corners: points of the plane (PGA2DP)
A, B, C = pga.point2dp(1, 1, 1), pga.point2dp(3, 2, 1), pga.point2dp(3, 5, 1)
L = pga.join(A, B)
G = pga.meet(pga.join(A, B + C), pga.join(B, C + A))  # the medians
print(f"line AB      {L}")
print(f"centroid     {pga.unitize(G):.4g}")
print(f"C from AB    {pga.wdg(C, pga.unitize(L)):.4g}")
print(f"foot of C    {pga.project_onto(C, L):.4g}")

# turned by 90 degrees about B, then shifted by (2, 0)
M = pga.rgpr(pga.get_motor(pga.vec2dp(2, 0, 0)), pga.get_motor(B, deg2rad(90)))
print(f"C moved      {pga.move2dp(C, M):.4g}")
print(f"center       {pga.unitize(M.gr1()):.4g}")

# tilted in space (PGA3DP), and a line through it
As, Bs, Cs = pga.point3dp(1, 1, 0, 1), pga.point3dp(3, 2, 0, 1), pga.point3dp(3, 5, 3, 1)
P, Q = pga.point3dp(3, 1, 1, 1), pga.point3dp(-1, 5, -1, 1)
E = pga.join(pga.join(As, Bs), Cs)
print(f"plane        {E}")
print(f"line meets   {pga.unitize(pga.meet(pga.join(P, Q), E)):.4g}")
