"""Small exact checks for the mixed one-mark comparison. Run with python3."""
from itertools import product
from math import comb


def rank(columns, modulus):
    # Row reduction over the prime field.
    pivots = {}
    for v in columns:
        v = [x % modulus for x in v]
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in pivots:
                pivots[i] = [x * pow(v[i], -1, modulus) % modulus for x in v]
                break
            v = [(x - v[i] * y) % modulus for x, y in zip(v, pivots[i])]
    return len(pivots)


def ideals():
    # Direct span of all multiples in F_5[s,x]/(s^12,x^3).
    n, prime = 12, 5
    def colength(gens):
        vectors = []
        for i, j, gen in product(range(n), range(3), gens):
            v = [0] * (3 * n)
            for d, e, coeff in gen:
                if i + d < n and j + e < 3:
                    v[3 * (i + d) + j + e] += coeff
            vectors.append(v)
        return 3 * n - rank(vectors, prime)
    for m in range(1, 10):
        # vertical and finite enlargements of an old root of multiplicity m
        assert colength([[(0, 1, 1)], [(m + 1, 0, 1)]]) == m + 1
        for c in range(prime):
            assert colength([[(0, 2, 1)], [(1, 1, 1)],
                              [(m, 0, 1), (0, 1, -c)]]) == m + 1
            # second chart of the pencil (including infinity)
            assert colength([[(0, 2, 1)], [(1, 1, 1)], [(3, 0, 1)],
                              [(2, 0, c), (0, 1, 1)]]) == 3
    print("both charts over F5, multiplicities 1..9")


def residue():
    # u'(s)=s^m+delta. v=-s^(m-1) is the pole direction for n_p=1/s.
    # Sum of residues is the top coefficient after monic reduction.
    for m, delta, R in product(range(2, 13), range(-4, 5), range(-4, 5)):
        def trace(e):
            q, r = divmod(e, m)
            return (-delta)**q if r == m - 1 else 0
        assert all(trace(m + i) == 0 for i in range(m - 1))
        assert sum(b * trace(2*m - 1 + i)
                   for i, b in enumerate([R, 13, -3, 12][:m])) == -delta * R
    print("residue at collisions, 891 exact cases")


def scalar_tests():
    # Sign conventions for the smooth pieces of z^2 delta R.
    for k in range(2, 41):
        def nearby(r):
            return 1 - (-1)**r
        assert nearby(2*k) == 0 and nearby(2*k-1) == 2
        at_origin = 1 - nearby(2*k)  # second family outside crossing is free
        at_unit = at_origin - (nearby(2*k)-nearby(2*k-1))
        assert (at_origin, at_unit) == (1, 3)
    # Expand the four kernel summands and the first two derivatives
    # of the numerator of the polar part independently.
    n = 0
    for a,b,da,db,c,d in product(range(-2, 3), repeat=6):
        finite = sum(comb(3, j)*b**(3-j)*(-a)**j*a**(3-j)*b**j*term
                     for j,term in enumerate((d,c,-c,-d)))
        assert finite == 2*(a*b)**3*(d-3*c)
        def numerator(z):
            return sum(comb(3, j)*(b*(a+da*z))**(3-j)*(-a*(b+db*z))**j
                       for j in range(4))
        assert numerator(0) == numerator(1)+numerator(-1) == 0
        assert numerator(2) == 8*numerator(1)
        n += 1
    print("ranks 4..80 and adjacent odd ranks")
    print("kernel coefficients and triple cancellation,", n, "tests")


def residual():
    n = 0
    for a,b,c,v in product(range(-5, 6), repeat=4):
        # x^3+a x^2+b x+c divided by x^2-v x-w. Set linear remainder zero.
        w = -b - (a+v)*v
        x = -a-v
        assert x**3 + a*x**2 + b*x + c == c + (a+v)*w
        n += 1
    print("residual root after division,", n, "tests")


def transverse_kernel():
    # R=v x^2-u y, S=xy, T=y^2 generate the kernel in O/I^3.
    # xR=-u S, yR=-u T.  F has basis 1,x,e with x^2=u e, y=v e.
    # Solve for linear maps to IF with power series of degree < n.
    # Keep enough target jets to avoid spurious solutions of u*s=0.
    for n, m in product(range(1, 9), range(9)):
        size = n+m+1
        u = [0]*size
        u[m] = u[m+1] = 1
        def times_u(i):
            return [0]*i+u[:size-i]
        # Multiplication by x on the ideal and IF, in column convention.
        act = [[None, None, None], [-1, None, None], [None, None, None]]
        def image(gen, coord, i):
            result = [0]*(2*3*2*size)
            for op in range(2):
                for g in range(3):
                    for j in range(2):
                        base = ((op*3+g)*2+j)*size
                        a = (int(g == gen and coord == 0 and j == 1 and op == 0))
                        entry = act[gen][g] if op == 0 else (-1 if gen == 2 and g == 0 else None)
                        if j == coord and entry is not None:
                            a -= entry
                        if a:
                            result[base:base+size] = [a*x for x in times_u(i)]
            return result
        cols = [image(g,j,i) for g,j,i in product(range(3),range(2),range(n))]
        assert rank(cols, 7) == 4*n
        for i in range(n):
            # alpha maps (R,S,T) to (x,-e,0), beta to (e,0,0).
            assert cols[i] == cols[3*n+i] and not any(cols[n+i])

    print("jet kernels over F7, eight truncations, u of orders 0..8")


def pencil():
    # Plane equation w^2 t^2(t+w^e)=1.
    # Check the change of variables y=t/w^e at each field point.
    # Also check the two test functions have the same reduced contact at w != 0.
    prime = 31
    for exponent in range(1, 11):
        for w in range(1, prime):
            h = pow(w, exponent, prime)
            for y in range(prime):
                t = (y*h) % prime
                level = (w*w*t*t*(t+h)) % prime
                assert level == pow(w, 2+3*exponent, prime)*y*y*(y+1) % prime
                for separation in (0,h):
                    at_zero = t*t*(t+separation) % prime == 0
                    critical = (3*t*t+2*separation*t) % prime == 0
                    assert (at_zero and critical) == (t == 0)
                    if not t:
                        assert bool((6*t+2*separation) % prime) == bool(separation)
    print("9300 plane substitutions over F31, triple and split double")


def coinvariants():
    # Compute the integral index of the images of transport minus one
    # and the diagonal inside Z^3. The first two invariant factors
    # are one if there is a unit two-by-two minor.
    from itertools import combinations
    from math import gcd
    for step in (-2, 2):
        cols = [[int(i == (j+step) % 3) - int(i == j) for i in range(3)]
                for j in range(3)] + [[1, 1, 1]]
        order = 0
        for a,b,c in combinations(cols, 3):
            det = sum(c[i]*(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3])
                      for i in range(3))
            order = gcd(order, det)
        assert order == 3
        assert abs(cols[0][0]*cols[1][1]-cols[0][1]*cols[1][0]) == 1
        assert rank(cols, 3) == 2 and rank(cols, 2) == 3
    print("both meridian conventions give integral factors 1,1,3")


if __name__ == "__main__":
    ideals()
    residue()
    scalar_tests()
    residual()
    pencil()
    transverse_kernel()
    coinvariants()
