"""Exact small-diagonal, root and genus-four calculations (sage -python)."""

import json
from pathlib import Path

from sage.all import QQ, PolynomialRing, factorial


CHAR = PolynomialRing(QQ, names=("X", "z", "k")).fraction_field()
X, z, k = CHAR.gens()
VOLUME = PolynomialRing(QQ, "K").fraction_field()
K = VOLUME.gen()


def exterior(w):
    return (1-k*w)/(1-w)


def cover(w):
    return 1+w+w**2


def diagram(rows):
    value = CHAR.one()
    for j, width in enumerate(rows):
        for i in range(width):
            arm = width-i-1
            leg = sum(lower > i for lower in rows[j+1:])
            value *= exterior(X**(arm+1)*z**(-leg))
            value *= exterior(X**(-arm)*z**(leg+1))
            value /= exterior(z**(3-j)*X**(-i))
    return value


def substitute(r, xval, zval, kval):
    return r.numerator()(xval,zval,kval)/r.denominator()(xval,zval,kval)


def log_derivative(r, var, n):
    for _ in range(n):
        r = -var*r.derivative(var)
    return r


def third_density():
    one = diagram([1])
    two = diagram([2])+diagram([1,1])
    three = diagram([3])+diagram([2,1])+diagram([1,1,1])
    ratio_at_diagonal = (exterior(X**2/z)*exterior(z**2/X)*exterior(z**3) /
                         (exterior(X/z)*exterior(z**2)*exterior(z**3/X)))
    assert diagram([2,1]) == diagram([1,1])*one*ratio_at_diagonal
    assert diagram([1,1,1]) == exterior(X)*exterior(X/z)*exterior(X/z**2)
    assert diagram([3]) == diagram([2])*exterior(X**3)*exterior(z/X**2)/exterior(z**3/X**2)
    raw = (1-X)*(three-one*two+one**3/3)
    smooth = (cover(z**3)-k**3*X**3*cover(z**-3))/(3*(1+X+X**2))
    return raw-smooth


def root_jets(gamma):
    # d = -log(X) and s = -log(-z) are independent formal variables.
    taylor = {}
    for i in range(3):
        for j in range(3-i):
            derivative = log_derivative(log_derivative(gamma,X,i),z,j)
            taylor[i,j] = substitute(derivative,1,-1,K)/(factorial(i)*factorial(j))

    def root(m):
        coefficients = []
        for n in range(3):
            value = VOLUME.zero()
            for (i,j),r in taylor.items():
                degree = n-i-j
                if degree >= 0:
                    fibre = QQ(sum((-h)**degree for h in range(m)))/factorial(degree)
                    value += r*(QQ(m)/2)**j*fibre
            coefficients.append(value)
        return coefficients

    simple = [2**j*a for j,a in enumerate(root(1))]
    double = [(a-2*b)/2 for a,b in zip(root(2),simple)]
    assert double[0] == 0
    u0,u1 = double[1:]
    triple = [(a-3*(QQ(3)/2)**j*b-c)/6
              for j,(a,b,c) in enumerate(zip(root(3),simple,(0,6*u0,6*u1)))]
    assert triple[:2] == [0,0]
    return simple,u0,u1,triple[2]


def lower_logs():
    first = [12*K/(1+K), 18*K*(K-1)/(1+K)**2,
             3*K*(59*K**2-14*K+35)/(4*(1+K)**3)]
    second = [12*K*(K**2+K+1)/(K+1)**2, 54*K*(K-1)*(K**2+K+1)/(K+1)**3,
              3*K*(171*K**4-9*K**3+268*K**2-81*K+99)/(4*(K+1)**4)]
    return first,second


def multiply(a,b):
    return [sum(a[j]*b[n-j] for j in range(n+1)) for n in range(3)]


def genus_four():
    R = third_density()
    gamma = R/(1-z**2)
    expected_den = z**6*(1+X+X**2)*(1-k*z**2)*(X**2-k*z**3)*(X-k*z**3)*(1-k*z**3)**3
    assert (gamma*expected_den).denominator().is_constant()
    assert substitute(R,X,1,k) == substitute(R,X,-1,k) == 0
    simple,u0,u1,v = root_jets(gamma)
    H = [6*simple[0], 6*simple[1]+18*u0, 9*simple[2]/2-6*u1+36*v]
    log = [H[0],H[1],H[2]+H[1]/2]
    # Integrate the unexpanded diagonal density by RR before taking the net jet.
    integrated = substitute(-3*R-3*z*R.derivative(z)+6*R.derivative(X),1,z,k)
    slope = integrated.derivative(z)
    direct = [substitute(a,1,-1,K)
              for a in (integrated, slope/2, (slope+slope.derivative(z))/8)]
    assert log == direct
    first,second = lower_logs()
    product = multiply(first,second)
    cube = multiply(multiply(first,first),first)
    return [a+b+c/6 for a,b,c in zip(log,product,cube)], v


def expected_character():
    coeff0 = 4*K*(3*K**4+39*K**3+112*K**2+39*K+3)/(1+K)**3
    coeff1 = 18*K*(5*K**6+45*K**5+31*K**4-146*K**3+31*K**2+45*K+5)/((K-1)*(K+1)**4)
    poly = (363*K**8+3259*K**7-498*K**6-11603*K**5+15222*K**4
            -7019*K**3-1122*K**2+2179*K+243)
    coeff2 = 3*K*poly/(4*(K-1)**2*(K+1)**5)
    return [coeff0,coeff1,coeff2]


def check():
    values,v = genus_four()
    assert values == expected_character()
    assert ((K-1)**2*values[2])(1) == 24
    assert ((K-1)*values[1])(1) == 18
    assert ((K-1)**2*v)(1) == 1
    frozen = Path(__file__).resolve().parent / "reference-values.json"
    for key,data in json.loads(frozen.read_text()).items():
        kval = QQ(key)
        assert [a(kval) for a in values] == [QQ(a) for a in data["prediction_x"][3]]
        assert v(kval) == QQ(data["triple_contact_in_log"][3])
        print(f"kappa={kval}: x^2 q^3 = {values[2](kval)}, logarithmic triple weight = {v(kval)}")
    print("The ordered calculation, root transfer and direct curve integral agree.")


if __name__ == "__main__":
    check()
