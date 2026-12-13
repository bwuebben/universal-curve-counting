"""sage -python check_rectangle.py. Compare the printed hook factors and
the four Hilbert bundles over Q(q,t,u) before evaluating the finite sum.
"""
from sage.all import QQ, PolynomialRing, Partitions, prod

K = PolynomialRing(QQ, names="q,t,u").fraction_field()
q, t, u = K.gens()


def reduced(f):
    p, d = f.numerator(), f.denominator()
    g = p.gcd(d)
    return K(p//g)/K(d//g)


def raw(N, M, lam):
    if len(lam) > N or max(lam, default=0) > M:
        return K(0)
    result = K(1)
    for j, width in enumerate(lam):
        for i in range(width):
            arm = width-i-1
            leg = sum(z > i for z in lam[j+1:])
            result *= (1-q**i*t**(N-j))*(1-q**(M-i)*t**j)
            result /= (1-u*q**(i+1)*t**(N-j-1))*(1-u*q**(M-i)*t**j)
            result *= (1-u*q**(arm+1)*t**leg)*(1-q**arm*t**(leg+1)/u)
            result /= (1-q**(arm+1)*t**leg)*(1-q**arm*t**(leg+1))
    return reduced(result)


def bundles(N, M, lam, omit=None):
    a, b = 1/t, q
    v = [b**i*a**j for j, width in enumerate(lam) for i in range(width)]
    # Derive the cotangent weights by cancellation in V*+abV−(1−a)(1−b)VV*.
    from collections import Counter
    cot = Counter()
    for w in v:
        cot[1/w] += 1
        cot[a*b*w] += 1
        for z in v:
            for h, coeff in [(1,-1), (a,1), (b,1), (a*b,-1)]:
                cot[h*w/z] += coeff
    assert all(n >= 0 for n in cot.values()) and sum(cot.values()) == 2*len(v)
    result = K(1)/u**len(v)
    for w in v:
        if omit != 'height':
            result *= -w/a**N*(1-a**N/w)
        if omit != 'width':
            result *= (1-b**M/w)
        result /= (1-u*b**M/w)*(1-u*a*b*w/a**N)
    for w in cot.elements():
        result *= (1-u*w)/(1-w)
    return reduced(result)


def check():
    tests = 0
    for N, M in [(1, 3), (2, 2), (2, 3), (3, 2), (3, 3)]:
        prefactor = prod(1-u*q**j*t**i for i in range(N) for j in range(1,M+1))
        total = 0
        for d in range(N*M+1):
            value = K(0)
            for lam in Partitions(d):
                target = raw(N, M, lam)
                assert bundles(N, M, lam) == target
                value = reduced(value+target)
                tests += 1
            answer = reduced(prefactor*value)
            den = answer.denominator()
            assert len(den.coefficients()) == 1 and den.degree(q.numerator()) == den.degree(t.numerator()) == 0
            assert all((v/den.coefficients()[0]).denominator() == 1 for v in answer.numerator().coefficients())
            total += len(answer.numerator().coefficients())
        print("rectangle", N, M, "monomials", total)
    # Earlier version's stronger positivity test. Put q=z^2, t=w^(-2), u=-z/w.
    Z = reduced(prod(1-u*q**j*t**i for i in range(2) for j in range(1,4)) *
                (raw(2,3,[2])+raw(2,3,[1,1])))
    shift = Z.denominator().degree(u.numerator())
    value = sum((-1)**k*v for (i,j,k),v in Z.numerator().dict().items()
                if (2*i+k-shift, -2*j-k+shift) == (4,-8))/Z.denominator().coefficients()[0]
    assert value == -1
    print("Earlier positivity control, T^2 z^4 w^(-8) coefficient:", value)
    for choice in ('height', 'width'):
        # The omitted section leaves a nontrivial plane-weight pole.
        bad = bundles(2, 3, [1], omit=choice)
        coeff = reduced((u*bad)(q,t,0))
        assert len(coeff.denominator().coefficients()) > 1
    print("PASS", tests, "partition terms, all coefficients integral, both one-equation controls fail.")


if __name__ == "__main__":
    check()
