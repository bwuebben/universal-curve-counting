"""Exact first interacting weight. Standard Python 3, no external dependencies.

Compare the jet and residue formulas in first.tex and the raw two-chart calculation in plane.tex before taking
alternating classes. Test the Laurent homotopy separately on monomials.
"""
from collections import Counter
from itertools import product
from math import comb


def spatial():
    # The fields in G are F^{-m} K^a. Tensors are encoded by
    # (volume exponent, shift, power of K on L, other K power or None).
    out = Counter()
    for m, layers in enumerate([[[0], [1]], [[0], [1, 0], [1]]]):
        for p, powers in enumerate(layers):
            for a in powers:
                for row in (True, False):
                    w, shift, z = ((1-p, p-3, 1-a) if row else
                                   (p-1-m, -p, a-m))
                    for h in range(2-m):
                        wt = w-h
                        deg = shift+h+2*(wt+3)
                        key = (wt, deg, z, None) if m else (wt, deg, 0, z)
                        out[key] += 1
    return out


def rotated():
    out = Counter()
    low = Counter()
    for row in (True, False):
        # point lines ell and Q as (q exponent,kappa exponent).
        l, w = (1, 0) if row else (-1, -1)
        r, s = -l, -1-w
        for a, b, f, g, h, eps in product(range(5), range(5), range(3),
                                          range(2), range(2), range(2)):
            # Laurent chart from support, including the line Delta*ell.
            z, wt = l, w-1
            if row:
                z += (1+a)*l + b*(l-r)
                wt += (1+a)*w + b*(w-s)
            else:
                z += (1+a)*(r-l) - b*l
                wt += (1+a)*(s-w) - b*w
            # Exterior powers of duals of V ell^2, HQ, R Q/ell, Delta.
            z -= 2*f*l + g*r + h*(r-l)
            wt -= 2*f*w + g*s + h*(s-w) - eps
            power, det = g-h, 1-h-int(f == 2)
            exterior = f+g+h+eps
            if z > -1:
                continue
            assert z in (-2, -1) and not det and f != 1
            assert a < 4 and b < 4
            low[z, wt, exterior, power] += comb(2, f)
            for i in range(-z):
                key = wt+i, exterior+1+i, power, i if z == -2 else None
                out[key] += comb(2, f)
    return out, low


def check_homotopy():
    # Primed odd basis alpha,beta,gamma,delta. d=(-vs,2vx,-vr,0).
    # Powers of r are retained as labels. Coefficients are integers.
    count = 0
    nonzero = 0
    for x, s, v, mask in product(range(4), range(4), range(-4, 5), range(16)):
        target = int((x, s, v, mask) == (0, 0, -1, 5))
        got = Counter()
        for j, (dx, ds, dr, mult) in enumerate([(0, 1, 0, -1), (1, 0, 0, 2),
                                                 (0, 0, 1, -1)]):
            if mask & (1 << j):
                order = (mask % (1 << j)).bit_count()
                if (x+dx, s+ds, v+1, mask ^ (1 << j)) == (0, 1, 0, 4):
                    got[dr] -= mult*(-1)**order
        assert got[0] == target and not got[1]
        count += 1
        nonzero += target
    assert nonzero == 1
    print("Laurent homotopy on", count, "monomials, nonzero targets", nonzero)


def check_push(terms):
    rank, theta = Counter(), Counter()
    for jump in (0, 1):
        dims = Counter()
        for (w, shift, power, other), n in terms.items():
            x = {0: (jump, jump), -1: (0, 2), 1: (2, 0)}[power]
            y = {0: (1, 2), 1: (2, 1), None: (1, 0)}[other]
            for i, m in enumerate(x):
                for j, p in enumerate(y):
                    dims[w, i+j-shift] += n*m*p
            if not jump:
                rank[w] += n*(-1)**shift*(x[0]-x[1])*(y[0]-y[1])
                theta[w] -= n*(-1)**shift*(y[0]-y[1])
        print("At theta" if jump else "Away from theta",
              "total dimension", sum(dims.values()))
        print("  (weight, cochain degree, dimension)",
              sorted((*a,b) for a,b in dims.items() if b))
    print("Normalized (kappa power, rank, theta coefficient)",
          sorted((w, rank[w], theta[w]) for w in rank))
    # Saved unnormalized I at q^-2, coefficient of t, multiplied by kappa.
    assert dict(rank) == {-2: -2, -1: 2, 0: 2, 1: -2}
    assert dict(theta) == {-2: -2, -1: 2, 0: -2, 1: 2}
    assert -sum(w*v for w,v in theta.items()) == -4


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    first = spatial()
    second, table = rotated()
    assert first == second and sum(first.values()) == 16
    assert sum(table.values()) == 12
    print("Both charts give 12 centred pieces and 16 final terms with shifts.")
    assert Counter({(w, s-2*w, t, u): n for (w,s,t,u),n in first.items()}) != second
    print("Removing the volume contribution to the shift changes the answer.")
    check_homotopy()
    check_push(first)
    print("Finite tests assume the bundle descriptions and the gluing theorems.")
