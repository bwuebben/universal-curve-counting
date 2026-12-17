"""Euler numbers on branched double covers, using the Python standard library."""
from fractions import Fraction as F
from math import comb, factorial


def choose(a, i):
    """Coefficient of z^i in (1+z)^a, with signed integer a."""
    if i < 0:
        return 0
    return comb(a, i) if a >= 0 else (-1)**i*comb(i-a-1, i)


def closed(g, r, a):
    assert r >= g
    # Direct series: (1-z)^(r-g-a) (1+z)^(r-g+a).
    k = sum((-1)**i*choose(r-g-a, i)*choose(r-g+a, 2*r-i)
            for i in range(2*r+1))
    return (-1)**(a+r)*F(k, 4**(r-g))


def picard(g, r, a):
    m = 2*r
    val = F(0)
    for j in range(g+1):
        # First push h^(m-j) to the Jacobian, including the factorials.
        push = F(4**(g-j)*factorial(g), factorial(g-j))
        scale = F(2**j, factorial(j)*2**(m-j))
        k = r-j
        coeff = sum((-1)**i*choose(k-a, i)*choose(k+a, 2*k-i)
                    for i in range(2*k+1))
        val += push*scale*coeff
    return (-1)**(r+a)*val


def product_newton(g, r, a, conjugate):
    """Independent Chern recursion from ch, variables x and Theta on the ordered product.

    Entry j in row k is the coefficient of x^(k-j)*Theta^j in c_k.
    Each power sum i! ch_i has at most one Theta factor.
    """
    rows = [[F(1)]+[F(0)]*g]
    for k in range(1, 2*r+1):
        row = [F(0)]*(g+1)
        for i in range(1, k+1):
            conj = (-1)**i if conjugate else 1
            a0 = F((-1)**i*((r-a)+conj*(r+a)), 2**i)
            a1 = F(i*(-1)**(i-1)*(1+conj), 4*2**(i-1))
            for j in range(min(g, k-i)+1):
                p = (-1)**(i-1)*rows[k-i][j]/k
                row[j] += p*a0
                if j < g:
                    row[j+1] += p*a1
        rows.append(row)
    integral = sum(val*factorial(j)*comb(g, j)
                   for j, val in enumerate(rows[-1]))*4**g
    return integral*((-1)**(a+r) if conjugate else 1)


def main():
    cases = 0
    for g in range(2, 19):
        for a in range(13):
            for r in range(g, g+14):
                val = closed(g, r, a)
                assert val == picard(g, r, a)
                assert val.denominator == 1
                if r == g:
                    assert (val != 0) == (a > 0)
                if a and r == g+a-1:
                    assert val == 2*(-1)**(g-1)
                if r >= g+a:
                    assert val == 0
                cases += 1
    print(f"{cases} exact projective-bundle and series comparisons.")
    count = 0
    for g in range(2, 7):
        for r in range(g, g+5):
            assert product_newton(g, r, 0, False) == 0
            for a in range(6):
                assert product_newton(g, r, a, True) == closed(g, r, a)
                count += 1
    print(f"{count} ordered-product Newton checks and 25 complex endpoint zeros.")
    data = [[int(closed(3, r, a)) for r in range(3, 8)] for a in range(5)]
    assert data[2] == [-24, 2, 0, 0, 0]
    for a, row in enumerate(data):
        print(f"genus 3, a={a}, r=3..7:", row)


if __name__ == "__main__":
    main()
