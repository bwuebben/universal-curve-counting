"""Exact examples for the prescribed cycle formulas. Python 3.10+, standard library."""
from fractions import Fraction as F
from functools import cache
from itertools import product, permutations
from math import prod, comb


@cache
def partitions(n, cap=100):
    if n == 0:
        return [()]
    return [(j,) + t for j in range(1, min(n, cap) + 1)
            for t in partitions(n - j, j)]


def hooks(a):
    for i, length in enumerate(a):
        for j in range(length):
            yield length - j + sum(r > j for r in a[i+1:])


def transpose(a):
    return tuple(sum(k > j for k in a) for j in range(max(a, default=0)))


@cache
def schur(a, b, u):
    """s_a(u^(-b-rho)) up to the common factor u^(|a|/2).
    First form complete functions by replacing finitely many letters
    in the principal specialization, then take Jacobi-Trudi."""
    if not a:
        return F(1)
    n = sum(a)
    h = [F(1)]
    for k in range(1, n + 1):
        h.append(h[-1] / (1 - u**k))
    for i, r in enumerate(b):
        for j in range(n, 0, -1):
            h[j] -= u**i * h[j-1]
        for j in range(1, n+1):
            h[j] += u**(i-r) * h[j-1]
    out = F(0)
    for p in permutations(range(len(a))):
        inv = sum(j < i and p[j] > p[i] for i in p for j in p)
        idx = [a[i]-i+p[i] for i in range(len(a))]
        if min(idx) >= 0:
            out += (-1)**inv * prod(h[j] for j in idx)
    return out


@cache
def node(a, b, y):
    return schur(a, b, 1/y) / schur(a, (), 1/y)


def X(y):
    return 2 - y - 1/y


def local(a, g, d, y):
    weight = prod(X(y**h)**(g-1) for h in hooks(a))
    content = sum(j-i for i, r in enumerate(a) for j in range(r))
    return (-1 if d*sum(a) % 2 else 1) * y**(d*content) * weight


def coeff(m, vertices, edges, y):
    return sum(prod(local(a, *v, y) for a, v in zip(shape, vertices)) *
               prod(node(shape[i], shape[j], y) for i, j in edges)
               for shape in product(*(partitions(t) for t in m)))


def logcoeff(m, vertices, edges, y):
    # |m|Z_m = sum |k| (log Z)_k Z_(m-k)
    z, f = {}, {}
    for a in sorted(product(*(range(i+1) for i in m)), key=sum):
        if not any(a):
            continue
        z[a] = coeff(a, vertices, edges, y)
        f[a] = z[a] - sum(F(sum(b), sum(a))*f[b]*z[tuple(i-j for i, j in zip(a, b))]
                          for b in f if all(i >= j for i, j in zip(a, b)))
    return f[m]


def polynomial(values):
    """Interpolate in X at integral y, with an unused test point."""
    p = [F(0)]
    factor = [F(1)]
    def ev(c, x):
        return sum(t*x**i for i,t in enumerate(c))
    for i, v in enumerate(values[:-1]):
        x = X(F(i+2))
        slope = (v-ev(p,x))/ev(factor,x)
        p = [v + slope*w for v,w in zip(p+[0],factor)]
        factor = [b-x*a for a,b in zip(factor+[0],[0]+factor)]
    assert ev(p, X(F(len(values)+1))) == values[-1]
    while p and p[-1] == 0:
        p.pop()
    return p


def test():
    shapes = sum([partitions(n) for n in range(5)], [])
    for a,b in product(shapes,repeat=2):
        for y in map(F,[2,3,5]):
            assert node(a,b,y) == node(b,a,y) == node(transpose(a),transpose(b),1/y)
            assert node(a,(1,),y) == 1-X(y)*sum(
                y**(j-i) for i,r in enumerate(a) for j in range(r))
    print(len(shapes)**2, "ordered shapes at three values, symmetry, transpose and one box")
    E = (1,0)
    cases = [
      ((2,1), [E,E], [(0,1)], 1,-3),
      ((2,1), [E,E], [(0,1)]*2, 1,-6),
      ((2,2), [E,E], [(0,1)], 1,-9),
      ((1,2,1), [E]*3, [(0,1),(1,2)], 2,6),
      ((1,2,1), [E]*3, [(0,1),(1,2),(2,0)], 2,12),
      ((2,1,1), [(2,0),E,E], [(0,0),(0,1),(1,2),(2,0)], 4,60),
      ((2,1,1), [(2,0),(1,1),E], [(0,1),(1,2),(2,0)], 4,-60),
      ((1,1,1,1), [E]*4, [(i,j) for i in range(4) for j in range(i)], 3,-16),
      ((2,2,2), [E]*3, [(0,1),(1,2),(2,0)], 2,162),
      ((2,1,1), [E]*3, [(1,2)], None,None),
    ]
    for m,vs,es,deg,num in cases:
        p=polynomial([logcoeff(m,vs,es,F(i)) for i in range(2,24)])
        if num is None:
            assert not p
        else:
            assert p[:deg+1] == [0]*deg + [num], (m,p)
    print(len(cases), "logarithmic examples including multiple edges, loops, K4 and disconnected support")
    for m,vs,es,expected in [
        ((2,),[(2,1)],[],[1,2,0]),
        ((2,2),[E,E],[(0,1)],[1,1,2])]:
        p=polynomial([coeff(m,vs,es,F(i)) for i in range(2,10)])
        assert len(p)==5
        assert [sum(c*comb(2*j,k+j) for j,c in enumerate(p) if k+j>=0)
                for k in [-4,-3,-2]] == expected
        print("X coefficients", list(map(int,p)), "first three",expected)
    for y in map(F,range(2,14)):
        x=X(y)
        for m,expected in [(1,19-2*x),(2,2*x**4-31*x**3+132*x**2-160*x+40)]:
            sm=coeff((m,),[(2,1)],[],y)
            loop=coeff((m,),[E],[(0,0)],y)
            red=coeff((m,m),[E,E],[(0,1)],y)
            assert -17*sm+18*loop+red == expected
            if m==2:
                assert red-loop == 2*(x*x-4*x+1)
    print("Pencil, multiplicities one and two and the off-diagonal difference")
    hilb = comb(13,2)+2*13
    exceptional = (2-1) + 2*2 + 1
    assert exceptional == 2+2+2
    all_pairs = 3*hilb + exceptional + 2+2
    logthird = all_pairs - 2*3 - 2**2//2
    h5 = 5
    h4 = -52 - 8*h5 - 4
    h3 = logthird - comb(8,2)*h5 - 6*(h4+4) + 15
    assert (all_pairs,logthird,h5,h4,h3)==(322,314,5,-96,741)
    print("class, logarithm, conditional exponents",all_pairs, logthird,h5,h4,h3)


if __name__=="__main__":
    test()
