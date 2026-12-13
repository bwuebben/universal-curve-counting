"""Run sage -python check_incidence.py for the plane calculation.
Checks exact rational characters, with no numerical specialization.
"""
from sage.all import Partitions, PolynomialRing, QQ, prod, divisors, moebius

F = PolynomialRing(QQ, names="a,b,e").fraction_field()
a, b, e = F.gens()
length, weight = 5, 5
zero = F.zero()
one = F.one()


def linprod(upper, lower):
    # Truncate in the exterior degree before simplification.
    f = [one]+[zero]*weight
    for w in upper:
        for i in range(weight, 0, -1):
            f[i] -= w*f[i-1]
    for w in lower:
        for i in range(1, weight+1):
            f[i] += w*f[i-1]
    return f


def partitions(n):
    total = [zero]*(weight+1)
    for rows in Partitions(n):
        cotangent, conormal = [], []
        for j, width in enumerate(rows):
            for i in range(width):
                arm = width-i-1
                leg = sum(k > i for k in rows[j+1:])
                cotangent.extend((a**(arm+1)/b**leg, b**(leg+1)/a**arm))
                conormal.append(e/a**i/b**j)
        factor = prod(1-u for u in conormal)/prod(1-u for u in cotangent)
        for r, c in enumerate(linprod(cotangent, conormal)):
            total[r] = reduced(total[r] + factor*c)
    return total


def reduced(q):
    num, den = q.numerator(), q.denominator()
    g = num.gcd(den)
    return F(num//g)/F(den//g)


def integral_laurent(q):
    den = q.denominator()
    assert len(den.coefficients()) == 1, den
    scale = den.coefficients()[0]
    return all((x/scale).denominator() == 1 for x in q.numerator().coefficients())


def main():
    z = [partitions(n) for n in range(length+1)]
    data = {}
    log = [[zero]*(weight+1)]
    jac = (1-e)*(1-e/a)*(1-e/b)
    pair = [zero]+linprod([a,b], [e/a,e/b,e])[:-1]
    for r in range(3, weight+1):
        pair[r] += e**2*pair[r-2]
    for r in range(weight, 3, -1):
        pair[r] -= e**2*pair[r-3]
    for n in range(1, length+1):
        log.append([reduced(z[n][r]-sum(i*log[i][j]*z[n-i][r-j]
                     for i in range(1,n) for j in range(r+1))/n)
                     for r in range(weight+1)])
        result = []
        for r in range(weight+1):
            primitive = sum(moebius(d)*log[n//d][r//d](a**d,b**d,e**d)/d
                            for d in divisors(n) if r % d == 0)
            smooth = (1-e)*{0:one, 1:-a*b/e}.get(r, zero) if n == 1 else zero
            q = reduced(((1-a)*(1-b)*primitive - smooth)/jac)
            assert integral_laurent(q)
            assert q == q(b, a, e)
            if r == 1:
                assert q == (a*b/e)**(2-n)
            if n == 2:
                assert q == pair[r]
            if r == 0:
                assert q == 0
            data[n,r] = q
            result.append(len(q.numerator().coefficients()))
        print("n =", n, "Laurent monomial counts at weights 0..5", result)
    pairs = 0
    for n in range(1, length+1):
        for r in range(n+1, weight+1):
            assert data[n,r] == (a*b)**(r-n)*data[r,n]
            assert data[n,r] != data[r,n]
            pairs += 1
    print("PASS determinant-corrected exchange in", pairs, "off-diagonal pairs. Untwisted fails throughout.")
    # Omit the degree-two Adams term. The result has a pole away from e=0.
    wrong = reduced((1-a)*(1-b)*log[2][2]/jac)
    assert wrong != pair[2] and len(wrong.denominator().coefficients()) > 1
    print("PASS 30 symmetric integral Laurent tests, all first weights and the pair formula.")
    print("Omitting the graded repeated-copy correction introduced a nonmonomial denominator.")


if __name__ == "__main__":
    main()
