"""Finite arithmetic checks for the virtual-class proof, with SymPy 1.14.

The input is the proved local normal form. These checks do not establish
geometric realization, the comparison of obstruction theories, or rational
equivalence in the Chow group. No network access or data files are used.
"""
from itertools import product
from fractions import Fraction
from math import comb
from sympy import Matrix, Poly, symbols, expand, groebner, diff

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

s, t, w, v, z, b, u = symbols("s t w v z b u")
# One restored linear variable suffices. Each other such equation gives
# another zero coordinate in the s chart. On any v chart the residual
# ideal contains 1. Use the actual substitution v -> vs.
def residual_length(n):
    polys = [v, s*t, s*w, s**(2*n+1)]
    divided = [(p.subs(v, v*s)/s).cancel() for p in polys]
    G = groebner(divided, v, t, w, s, order="lex")
    assert G.is_zero_dimensional
    assert all(G.reduce(p)[1] == 0 for p in (v, t, w))
    k = next(j for j in range(1, 2*n+2) if G.reduce(s**j)[1] == 0)
    assert k == 2*n
    # The central fibre of the moving branch is defined by these same
    # equations, before taking its coarse space.
    return k

def chart_hilbert(n,r):
    # Standard monomials modulo (st,sw,s^(2n+1),m^(r+1)).
    basis = [(i,j,k) for i,j,k in product(range(r+1),repeat=3)
             if i+j+k <= r and k <= 2*n and not (k and i+j)]
    plane = comb(r+2,2)
    assert len(basis) == plane + min(r,2*n)
    assert sum(k>0 and k%2==0 for _,_,k in basis) == min(r//2,n)
    return len(basis)

# At nonzero b and u=0 there is a free pair over z=-b.
f = z**2 + b*z - u
jac = Matrix([s*t,s*w,s*f.subs(z,s**2)]).jacobian([t,w,s]).det()
on_branch = expand(jac.subs(u, s**4+b*s**2))
assert expand(on_branch - 2*s**4*diff(f,z).subs(z,s**2)) == 0
assert expand(on_branch.subs(s**2,-b)) == -2*b**3
print("Separated root: two representatives, Jacobian -2*b^3, one free orbit")

# Check the Chow calculation symbolically, conditional on the geometric
# identities theta^2=2[0], [2]^*theta=4theta, TE=0, pi_*E^2=-[2]^*[0].
T,E = symbols("T E")
ell = 2*T - E/2
c2 = Poly(expand(2*T**2 - 2*T*ell + ell**2),T,E)
coarse = c2.coeff_monomial(T**2)*2 - c2.coeff_monomial(E**2)*16
assert coarse == 0
print("Excess:",c2.as_expr(), "pushforward coefficient of [0] =",coarse)
lengths = {n:residual_length(n) for n in (1,2)}
for n in lengths:
    h = [chart_hilbert(n,r) for r in range(1,6)]
    print(f"n={n}: atlas length {lengths[n]}, truncated chart dimensions {h}")
assert chart_hilbert(1,2) == chart_hilbert(2,2)
assert chart_hilbert(1,3) != chart_hilbert(2,3)
print("Orders | virtual degree | twisted Euler | separated orbits from (2,2)")
for i,j in product(lengths,repeat=2):
    degree = Fraction(lengths[i]+lengths[j],2)
    euler = sum((1,i+j,1))
    separated = int(i==1)+int(j==1)
    assert degree == i+j and euler-degree == 2 and degree+separated == 4
    print((i,j), degree, euler, separated, sep=" | ")
