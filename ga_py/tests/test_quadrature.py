"""The quadrature rules of ga_usr_fd.hpp (make_quadrature), through the bindings.

The C++ suite gates the mathematics (ga_stencil_test, "make_quadrature: the classical
rules, their exactness and their orders"); this file checks that the Python surface
reaches the function and the rule it returns. References are the textbook weights.
The generated bindings carry no C++ default arguments, so d_nodes is passed explicitly.
"""

import math

import ga_py


def test_simpson():
    r = ga_py.make_quadrature(0.0, 1.0, [0.0, 0.5, 1.0], [])
    assert r.order == 4
    for got, want in zip(r.weights, (1.0 / 6.0, 4.0 / 6.0, 1.0 / 6.0)):
        assert abs(got - want) < 1e-14
    assert "quadrature_rule(order = 4" in repr(r)


def test_euler_maclaurin_hermite_terms_enter_with_a_minus():
    # integral = h/2 (f(a) + f(b)) - h^2/12 (f'(b) - f'(a)), here on [0.3, 1.7]
    a, b = 0.3, 1.7
    h = b - a
    r = ga_py.make_quadrature(a, b, [a, b], [a, b])
    assert r.order == 4
    assert abs(r.d_weights[0] - h * h / 12.0) < 1e-14
    assert abs(r.d_weights[1] + h * h / 12.0) < 1e-14
    # exact for x^3
    got = sum(w * x**3 for w, x in zip(r.weights, r.nodes))
    got += sum(w * 3.0 * x**2 for w, x in zip(r.d_weights, r.d_nodes))
    assert math.isclose(got, (b**4 - a**4) / 4.0, rel_tol=1e-13)
