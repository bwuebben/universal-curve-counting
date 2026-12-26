"""Exact finite algebra for the balanced trace end. Standard library only."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product


# Two even letters b,c and four odd letters theta_i. Single-particle maps
# M_i b = theta_i, M_i theta_j = J_{ji} c, M_i c = 0.
B, C = 0, 1
THETA = tuple(range(2, 6))
J = ((0,-1,0,0), (1,0,0,0), (0,0,0,-1), (0,0,1,0))


def odd(a):
    return int(a >= 2)


def elementary(i, a):
    if a == B:
        return THETA[i], 1
    if a == C:
        return C, 0
    return C, J[a-2][i]


def basis(symmetry):
    return [(a,b) for a,b in product(range(6), repeat=2)
            if a < b or (a == b and (-1)**odd(a) == symmetry)]


def apply(i, vec, symmetry):
    out = Counter()
    for (a,b), weight in vec.items():
        aa, sa = elementary(i, a)
        bb, sb = elementary(i, b)
        for x, y, coef in ((aa,b,sa), (a,bb,(-1)**odd(a)*sb)):
            if x == y and (-1)**odd(x) != symmetry:
                continue
            if x > y:
                coef *= symmetry*(-1)**(odd(x)*odd(y))
                x,y = y,x
            out[x,y] += coef*weight
    return {k:v for k,v in out.items() if v}


def rank(rows):
    pivots = {}
    for row in rows:
        r = {k:Fraction(v) for k,v in row.items() if v}
        while r:
            key = min(r)
            if key not in pivots:
                pivots[key] = {k:v/r[key] for k,v in r.items()}
                break
            x = r[key]
            for k,v in pivots[key].items():
                r[k] = r.get(k,0)-x*v
            r = {k:v for k,v in r.items() if v}
    return len(pivots)


def check_internal():
    for s in (1,-1):
        letters = basis(s)
        assert len(letters) == (17 if s == 1 else 19)
        for l in letters:
            for i,j in product(range(4),repeat=2):
                a = apply(i,apply(j,{l:1},s),s)
                b = apply(j,apply(i,{l:1},s),s)
                assert a == {k:-v for k,v in b.items()}
        dims = Counter(sum((a == C)-(a == B) for a in l) for l in letters)
        assert sorted(dims.items()) == (list(zip(range(-2,3), [1,4,7,4,1]))
                                         if s == 1 else list(zip(range(-1,2),[4,11,4])))
        # At z=e_1 the active pair is theta_1,theta_2. Both inactive
        # letters are fermionic, so the pointwise nullities are 1 and 3.
        assert len(letters)-2*rank([apply(0,{l:1},s) for l in letters]) == (1 if s == 1 else 3)
        print("Color", "triplet" if s == 1 else "singlet",
              "dimensions", [dims[c] for c in sorted(dims)])
    rows = []
    for k in range(5):
        for subset in combinations(range(4),k):
            v = {(B,B):1}
            for i in subset:
                v = apply(i,v,1)
            rows.append(v)
    assert rank(rows) == 16
    print("Top Koszul vector", rows[-1])
    omega = {(B,C):1, (2,3):1, (4,5):1}
    assert all(not apply(i,omega,1) for i in range(4))
    assert rank(rows+[omega]) == 17
    print("16 independent exterior products plus the closed constant line verified.")


def gauge_charges():
    # Cartan convention where a rotation plane of weight a>0 has
    # minimum spin -a/2 and maximum +a/2.
    for sign in (1,-1):
        # A quaternionic color has two real weight-one planes.
        fundamental = -sign
        handles = sign*2
        one_flip = -sign
        assert fundamental+handles+one_flip == 0
    # Off-diagonal fields have 4 real root planes per quaternion.
    root = {"psi":-2, "gamma":-4, "lambda":2, "eta":4}
    assert sum(root.values()) == 0
    print("Two diagonal charges and the off-diagonal spin balance", root)


if __name__ == "__main__":
    check_internal()
    gauge_charges()
