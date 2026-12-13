"""Run sage -python check_geometry.py. Exact tests, no reference tables."""
from itertools import product, combinations
from math import comb
from sage.all import PolynomialRing, QQ, matrix


def thresholds():
    R = PolynomialRing(QQ, names="x,y,u,v", order="degrevlex")
    x, y, u, v = R.gens()
    for m in list(range(3, 15)) + [25]:
        f = y**3 + x**m*y
        G = f(x+u, y+v, u, v)
        ideal = R.ideal([f.derivative(x), f.derivative(y)] +
                        [u**i*v**(5-i) for i in range(6)])
        H = 9*x**(m-2)*y**2 - 3*x**(m-2)*y*v + x**(m-2)*v**2 - m*x**(2*m-3)*u
        if m == 3:
            old = H + QQ(2)/3*x**2*u**2
            assert ideal.reduce(G*old + 9*x**4*u**3*v) == 0
            assert ideal.reduce(G*old) != 0
            H += QQ(11)/3*x**2*u**2
        assert ideal.reduce(H(x, y, 0, 0)) != 0
        assert ideal.reduce(G*H) == 0
    print("PASS direct multiplier reduction m=3..14,25. Old m=3 coefficient fails.")


def signs():
    for i, j, r, s in product(range(-3, 4), repeat=4):
        # Compatibility of the shifted tensorator (-1)^(is) with d on both slots.
        assert (i*s+r+s - (r+(i+1)*s)) % 2 == 0
        assert (i*s+r+s+i - (i-r+s+i*s)) % 2 == 0
        assert (i*s+i*j+r*s - ((i-r)*(j-s)+j*r)) % 2 == 0
        for t in range(4):
            assert i*s+(i+j)*t == j*t+i*(s+t)
    assert (-1)**(1*(-1)) != 1   # shift of two divided-power generators
    print("PASS two differentials, flip and associator on the finite sign range.")


def overlap():
    F = PolynomialRing(QQ, names="x,y,s").fraction_field()
    x, y, s = F.gens()
    jac = lambda a, b: matrix(F, [[p.derivative(q) for q in (x, y)] for p in (a, b)])
    for d in (2, 3, 5):
        a = (x-1)**3 - s
        f = y*(y*y+a)
        u, v = 1/x, x**(-d)*y
        fp = v*(v**2 + u**(2*d)*((1/u-1)**3-s))
        c = x**(-3*d)
        assert fp == c*f and jac(u, v).det()/c == -x**(2*d-2)
        assert jac(fp, 0*x) - c*jac(f, 0*x) == f*jac(c, 0*x)
        # Add a nonlinear coordinate and an equation unit nonconstant at x=1.
        w, z, b = u+v*v+s, v, 1+u
        assert jac(w,z).det()/(b*c) == -x**(2*d-2)/b
        for q in (x, y):
            assert (b*fp).derivative(q) - b*c*f.derivative(q) == f*(b*c).derivative(q)
        assert jac(u, v).det() != -x**(2*d-2)
    print("PASS cubic overlap, moving nonlinear change and nonconstant frame. Missing frame fails.")


def pair_image(m):
    # Compute the image of the bottom differential of Sym^2(partial)
    # reduced mod s. Enumerate it directly inside U_source tensor R0.
    # e*x^i and e*x^i*y on the left, x^i and x^i*y on the right.
    basis = [(i, 0) for i in range(2*m-1)] + [(i, 1) for i in range(m-1)]
    indices = {b: i for i, b in enumerate(basis)}
    size = len(basis)

    def times_y(term):
        i, j = term
        if j:
            return (i+m, 0), -QQ(1)/3
        if i < m-1:
            return (i, 1), QQ(1)
        return None, 0

    def tensor(i, j):
        return indices[i]*size+indices[j]

    a = matrix(QQ, size**2, size**2, sparse=True)
    for i, j in product(basis, repeat=2):
        for h in range(2):
            out = [i, j]
            p, q = out[h]
            out[h] = p+1, q
            if out[h] in indices:
                a[tensor(*out), tensor(i,j)] += 1
    results = []
    for sign in (1, -1):
        words = [(i, j) for i, j in combinations(basis, 2) if (-1)**(i[1]+j[1]) == sign]
        d = matrix(QQ, size**2, len(words), sparse=True)
        for col, (i, j) in enumerate(words):
            for l, r, epsilon in ((i, j, 1), (j, i, -1)):
                yr, factor = times_y(r)
                if yr is not None:
                    d[tensor(l, yr), col] += epsilon*factor
        rank = d.rank()
        if m == 2:
            assert rank == (2 if sign == 1 else 3)
        nil = 0
        while not d.is_zero():
            d = a*d
            nil += 1
            assert nil <= 4*m
        results.append((rank, nil))
    assert results[0][1] == 3*m-4 and results[1][1] == 3*m-3
    assert sum(rank for rank, nil in results) == comb(3*m-2, 2)-comb(m, 2)
    assert results[1][1] > 2*m-2  # a split extension would violate this.
    print("m =", m, "even and odd (rank, nilpotency index)", results)


if __name__ == "__main__":
    thresholds()
    signs()
    overlap()
    for m in range(2, 9):
        pair_image(m)
    print("PASS direct bottom differential and moment action for 7 mergers.")
