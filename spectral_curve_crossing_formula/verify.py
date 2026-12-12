"""Check the length-one formulas using exact algebra and the saved genus-four data."""

import json
from pathlib import Path

import sympy as sp


k, z, canonical, u, w, s, d = sp.symbols("k z K u w s d")
one = sp.Integer(1)
P = 1 + z + z**2
U = k / (1 + k)
triple = 7 * U / 12


def equal(left, right):
    difference = sp.factor(left - right)
    if difference != 0:
        raise AssertionError(difference)


def exponential_jet(expr, variable, order, scale=one):
    """Taylor coefficients of expr(exp(scale*d)) at d=0."""
    derivative = sp.cancel(expr)
    coefficients = []
    for n in range(order + 1):
        coefficients.append(sp.factor(derivative.subs(variable, 1) / sp.factorial(n)))
        derivative = scale * variable * derivative.diff(variable)
    return coefficients


def root_weight(m):
    # u=exp(d/2), so local functions on the root have weights u^(-2j).
    root_character = -(u**-m)
    root_algebra = sum(u ** (-2 * j) for j in range(m))
    density = k * P * (canonical / z**2 - z) / (1 - k * z**3)
    return root_algebra * density.subs({z: root_character, canonical: u**-2})


def check():
    density = k * P * (canonical / z**2 - z) / (1 - k * z**3)
    raw = (1 - k * canonical) * P * (1 - k * z) / (1 - k * z**3)
    hodge = P - k * canonical * P.subs(z, 1 / z)
    equal(raw - hodge, (1 - z**2) * density)

    simple = k * (u**3 + 1) / (u**3 + k)  # simple-root extension at u=exp(s)
    equal(root_weight(1), simple)
    for m in (2, 3):
        difference = root_weight(m) - m * simple.subs(u, u**m)
        if m == 2:
            jet = [0, 0, 2 * U]
        else:
            jet = [0, 0, 6 * U + 6 * triple]
        for value, expected in zip(exponential_jet(difference, u, 2, one / 2), jet):
            equal(value, expected)

    # Check the identity before integration on C times the net, where d^2=0.
    integrand = ((1 + d / 2) * (raw - hodge)).subs({z: -1 / u, canonical: 1 - d})
    f = sum(a * s**i for i, a in enumerate(exponential_jet(simple, u, 2)))
    assembly = 2 * s * f + 2 * s * (2 * s - d) * U * d
    assembly += 2 * s * (2 * s - d) * (2 * s - 2 * d) * triple
    for power_d in (0, 1):
        coefficient = integrand.diff(d, power_d).subs(d, 0)
        for power_s, result in enumerate(exponential_jet(coefficient, u, 3 - power_d)):
            equal(result, assembly.expand().coeff(d, power_d).coeff(s, power_s))

    # Independently integrate the finite cubic itself by Riemann--Roch on C.
    # Here w=t^(-1), and deg L=3, deg K=6.
    h = (P * (1 - k * z) / (1 - k * z**3)).subs(z, w)
    curve_index = -3 * ((1 + k) * h + (1 - k) * w * h.diff(w))
    hodge_index = 1 + k - sum(n * (w**j + k / w**j) for j, n in enumerate([4, 6, 9]))
    delta = sp.cancel(curve_index - hodge_index)
    # w=-sqrt(1-x).
    net = [
        delta.subs(w, -1),
        delta.diff(w).subs(w, -1) / 2,
        (delta.diff(w) + delta.diff(w, 2)).subs(w, -1) / 8,
    ]
    expected_net = [
        12 * U,
        18 * k * (k - 1) / (1 + k)**2,
        3 * k * (59 * k**2 - 14 * k + 35) / (4 * (1 + k)**3),
    ]
    for actual, expected in zip(net, expected_net):
        equal(actual, expected)

    path = Path(__file__).resolve().parent / "reference-values.json"
    frozen = json.loads(path.read_text())
    for key, array in frozen.items():
        value = sp.Rational(key)
        for actual, predicted in zip(expected_net, array["prediction_x"][1]):
            equal(actual.subs(k, value), sp.Rational(predicted))
        equal(triple.subs(k, value), sp.Rational(array["triple_contact_in_log"][1]))
        equal((net[2] - 36 * triple).subs(k, value), sp.Rational(array["omit_triple_x"][1][2]))
        print(f"kappa={key}: x^2 coefficient {expected_net[2].subs(k, value)}, "
              f"per triple root {triple.subs(k, value)}")
    print("Root-divisor identity, local multiplicities, jet classes and independent curve integral agree.")


if __name__ == "__main__":
    check()
