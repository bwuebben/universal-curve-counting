"""Exact length-two diagonal, root weights and genus-four character."""

import json
from pathlib import Path

import sympy as sp


k, X, z = sp.symbols("k X z")


def equal(left, right):
    difference = sp.factor(left - right)
    if difference != 0:
        raise AssertionError(difference)


def exterior(weight):
    return (1 - k * weight) / (1 - weight)


def spectral_algebra(weight):
    return 1 + weight + weight**2


def diagonal():
    single = exterior(X) * exterior(z) / exterior(z**3)
    horizontal = single * exterior(X**2) * exterior(z/X) / exterior(z**3/X)
    vertical = single * exterior(X/z)
    smooth = (spectral_algebra(z**2) - k**2*X**2*spectral_algebra(z**-2)) / (2*(1+X))
    raw_diagonal = (1-X) * (horizontal + vertical - single**2/2)
    return sp.factor(raw_diagonal - smooth)


def logarithmic_derivative(expr, var, power):
    for _ in range(power):
        expr = -var * expr.diff(var)
    return expr


def marked_weights(gamma):
    # Taylor coefficients in d,s of Gamma(exp(-d),-exp(-s)).
    taylor = {}
    for i in range(3):
        for j in range(3-i):
            expr = logarithmic_derivative(logarithmic_derivative(gamma, X, i), z, j)
            taylor[i,j] = sp.factor(expr.subs({X: 1, z: -1}) /
                                    (sp.factorial(i) * sp.factorial(j)))

    def jet(m):
        result = []
        for n in range(3):
            value = 0
            for (i,j), coefficient in taylor.items():
                degree = n-i-j
                if degree >= 0:
                    fibre = sum((-h)**degree for h in range(m)) / sp.factorial(degree)
                    value += coefficient * sp.Rational(m,2)**j * fibre
            result.append(sp.factor(value))
        return result

    simple = [2**i * a for i,a in enumerate(jet(1))]
    difference = [sp.factor(a-2*b) for a,b in zip(jet(2), simple)]
    equal(difference[0], 0)
    u0, u1 = difference[1]/2, difference[2]/2
    triple_difference = [
        sp.factor(a - 3*b*sp.Rational(3,2)**i - correction)
        for i,(a,b,correction) in enumerate(zip(jet(3), simple, (0,6*u0,6*u1)))
    ]
    equal(triple_difference[0], 0)
    equal(triple_difference[1], 0)
    return simple, u0, u1, triple_difference[2]/6


def integrate_directly(R):
    # Integral of Td(C) R(K,t^(-1)L^(-1)); degrees of T_C and L are -6 and 3.
    r = sp.factor(R.subs(X, 1))
    normal = sp.factor(R.diff(X).subs(X, 1))
    index = -3*r - 3*z*r.diff(z) + 6*normal
    # z in this scalar expression is t^(-1) = -sqrt(1-x).
    return [sp.factor(v.subs(z,-1)) for v in
            (index, index.diff(z)/2, (index.diff(z)+index.diff(z,2))/8)]


def check():
    R = diagonal()
    gamma = sp.factor(R / (1-z**2))
    den = 2*z**4*(1+X)*(X-k*z**3)*(1-k*z**3)**2
    assert sp.cancel(den*gamma).is_polynomial(X,z,k)
    equal(R.subs(z,1), 0)
    equal(R.subs(z,-1), 0)
    f, u0, u1, v0 = marked_weights(gamma)
    equal(u0, k*(k-1)*(2*k**2+3*k+2)/(1+k)**3)
    equal(u1, k*(5*k**4+6*k**2+5)/(1+k)**4)
    equal(v0, k*(37*k**4+9*k**3+52*k**2+9*k+37)/(12*(1+k)**4))

    in_H = [6*f[0], 6*f[1]+18*u0, 9*f[2]/2-6*u1+36*v0]
    from_roots = [in_H[0], in_H[1], in_H[2]+in_H[1]/2]
    for a,b in zip(from_roots, integrate_directly(R)):
        equal(a,b)
    first = [12*k/(1+k), 18*k*(k-1)/(1+k)**2, 3*k*(59*k**2-14*k+35)/(4*(1+k)**3)]
    ratio = [sp.factor(a + sum(first[j]*first[i-j] for j in range(i+1))/2)
             for i,a in enumerate(from_roots)]
    expected = [12*k*(k**2+7*k+1)/(1+k)**2,
                54*k*(k-1)*(k**2+5*k+1)/(1+k)**3,
                3*k*(171*k**4+915*k**3-332*k**2+555*k+99)/(4*(1+k)**4)]
    for a,b in zip(ratio,expected):
        equal(a,b)
    frozen = Path(__file__).resolve().parent / "reference-values.json"
    for key, data in json.loads(frozen.read_text()).items():
        volume = sp.Rational(key)
        for a,b in zip(ratio,data["prediction_x"][2]):
            equal(a.subs(k,volume),sp.Rational(b))
        equal(v0.subs(k,volume),sp.Rational(data["triple_contact_in_log"][2]))
        # Omitting triple contacts affects the exponential through length one as well.
        v_first = 7*k/(12*(1+k))
        omitted = (ratio[2] - 36*v0 - 36*v_first*first[0]).subs(k,volume)
        equal(omitted,sp.Rational(data["omit_triple_x"][2][2]))
        print(f"kappa={key}: quadratic coefficient {ratio[2].subs(k,volume)}, "
              f"logarithmic triple-root weight {v0.subs(k,volume)}")
    print("The supported formula, direct Riemann–Roch computation, and genus-four coefficients agree.")


if __name__ == "__main__":
    check()
