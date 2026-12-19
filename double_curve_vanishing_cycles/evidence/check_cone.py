"""Test the generic exceptional multiplicity for the proposed sheaf chart.

Use the generic point [1:u:v] of the exceptional projective plane.
Saturate before imposing xy=0. The smooth fourfold factor is suppressed.
Run from the article directory with uv run --with sympy==1.14.0 python evidence/check_cone.py.
"""
from itertools import product

import sympy as sp

t, x, y, w, u, v = sp.symbols("t x y w u v")
K = sp.QQ.frac_field(u, v)


def cone_length(p, q):
    graph = [t*y+x**(p-1)-u*x*y, t*x+y**(q-1)-v*x*y]
    elimination = sp.groebner(graph+[1-w*x*y], w, t, x, y, order="lex", domain=K)
    saturated = [g.as_expr() for g in elimination.polys if not g.as_expr().has(w)]
    exceptional = sp.groebner(saturated+[x*y], t, x, y, order="grevlex", domain=K)
    assert exceptional.is_zero_dimensional
    leading = [g.LM(order=exceptional.order).exponents for g in exceptional.polys]
    bounds = [min(m[i] for m in leading if m[i] == sum(m)) for i in range(3)]
    basis = [e for e in product(*map(range, bounds))
             if not any(all(r >= s for r, s in zip(e, m)) for m in leading)]
    # The entire length sits at the origin.
    for var in (t, x, y):
        assert exceptional.reduce(var**len(basis))[1] == 0
    return len(basis)


if __name__ == "__main__":
    for a, b in product((1, 2), repeat=2):
        p, q = 2*a+2, 2*b+2
        multiplicity = cone_length(p, q)
        assert multiplicity == p+q
        # The component dominating the reduced axis has signed multiplicity -1.
        print(f"lengths {a},{b} | exceptional {multiplicity} | Behrend {multiplicity-1}")
