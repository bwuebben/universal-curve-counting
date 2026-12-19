"""Exact finite checks for the manuscript. Run on Python 3 with sympy 1.14.0."""
from itertools import product, combinations
from math import comb
import sympy as sp

if not __debug__:
    raise RuntimeError("Assertions required")


def invariant_complex(n, weight):
    # t1,t2 have weight 2n; s has weight 1; all wedge generators have
    # weight 2n+1 and are odd. Build the actual invariant differentials.
    degree = 2*n+1
    exponents = [(1,0,1),(0,1,1),(0,0,degree)]
    bases, ranks = [], [0]
    for j in range(4):
        d = weight - j*degree
        terms = []
        for a in range(d//(2*n)+1):
            for b in range((d-2*n*a)//(2*n)+1):
                c = d-2*n*(a+b)
                if (c+j) % 2 == 0:
                    terms.extend(((a,b,c),I) for I in combinations(range(3),j))
        bases.append(terms)
        if j == 0:
            continue
        lower = {term:k for k,term in enumerate(bases[j-1])}
        differential = sp.zeros(len(lower),len(terms))
        for col,(mon,I) in enumerate(terms):
            for k,i in enumerate(I):
                target = tuple(x+y for x,y in zip(mon, exponents[i])), I[:k]+I[k+1:]
                differential[lower[target],col] = (-1)**k
        if j > 1:
            assert (previous*differential).is_zero_matrix
        ranks.append(differential.rank())
        previous = differential
    ranks.append(0)
    h = [len(bases[i])-ranks[i]-ranks[i+1] for i in range(4)]
    plane = lambda d: d//(2*n)+1 if d >= 0 and d % (2*n) == 0 else 0
    expected = [plane(weight)+int(0 < weight <= 2*n and weight % 2 == 0),
                0, plane(weight-(2*degree+2*n)), 0]
    assert h == expected, (n,weight,h,expected)


def residue(n):
    # Compare an atlas sum with a single-variable residue by rational functions.
    t,u,s = sp.symbols('t u s')
    roots = sp.symbols('a:'+str(n))
    f = sp.prod(s**2-a for a in roots)
    D = sp.Matrix([s*t,s*u,s*f]).jacobian((t,u,s)).det()
    for a in roots:
        slope = sp.prod(a-b for b in roots if a != b)
        assert sp.simplify(D.subs({t:0,u:0,s:sp.sqrt(a)}) - 2*a**2*slope) == 0
    # Partial fraction identity, including the central limit.
    for k in range(2*n-1):
        integral = sum(a**k/sp.prod(a-b for b in roots if b != a) for a in roots)
        coeff = sp.rem(t**k, sp.prod(t-a for a in roots), t).expand().coeff(t,n-1)
        assert sp.cancel(integral-coeff) == 0
        assert coeff.subs(dict.fromkeys(roots,0)) == int(k == n-1)


def branch_module(a,b,mode):
    # Basis vectors indexed by branch, exponent. Identify the constants only
    # in the global algebra. The two outer classes have no outgoing edges.
    labels = [(i,k) for i,n in enumerate((a,b)) for k in range(1,n+1)]
    if mode == 'local':
        labels += [(0,0),(1,0)]
    if mode == 'global':
        labels += [('unit',0)]
    if mode == 'twist':
        labels += [('outer',-2),('outer',2)]
    size = len(labels)
    x,y = sp.zeros(size),sp.zeros(size)
    for i,op in enumerate((x,y)):
        for j,(branch,k) in enumerate(labels):
            if branch in (i,'unit') and (i,k+1) in labels:
                op[labels.index((i,k+1)),j] = 1
    assert (x*y).is_zero_matrix and (y*x).is_zero_matrix
    assert (x**(a+1)).is_zero_matrix and (y**(b+1)).is_zero_matrix
    for op,n in ((x,a),(y,b)):
        for j in range(1,n+1):
            assert (op**j).rank() == n-j+int(mode in ('local','global'))
    X,Y = x**a,y**b
    assert sp.Matrix.hstack(X,Y).rank() == (2 if mode in ('local','global') else 0)
    joint = sp.Matrix.vstack(X,Y).rank()
    assert joint == {'local':2,'global':1,'support':0,'twist':0}[mode]
    return size, joint


for n in range(1,5):
    for w in range(16*n+5):
        invariant_complex(n,w)
    if n <= 3:
        residue(n)
    print(f"length {n}: invariant Koszul weights 0..{16*n+4} OK")
print("3-by-3 moving Jacobian and residue limits for degrees 1..3 OK")
vectors = list(product([0,1],repeat=4))
theta = {v for v in vectors if (v[0]*v[2]+v[1]*v[3]) % 2}
translates = {frozenset(tuple(i^j for i,j in zip(v,w)) for v in theta) for w in vectors}
assert len(theta) == 6 and len(translates) == 16
assert all(sum(v in line for line in translates) == 6 for v in vectors)
assert all(len(a & b) == 2 for a,b in combinations(translates,2))
print("F2^4 model of the 16 theta translates: (16,6,2) incidence OK")
# Intersection coordinates (coefficient of theta, coefficient of the sum E).
def cup(a,b):
    return 2*a[0]*b[0]-16*a[1]*b[1]
def chi(d):
    return (cup(d,d)-cup(d,(0,1)))//2
assert [chi(d) for d in [(2,-1),(-1,1),(1,0)]] == [-12,1,1]
betti = [comb(4,k)+16*int(k==2) for k in range(5)]
assert betti == [1,4,22,4,1]
print("Riemann-Roch for L, S_B, L*S_B: -12, 1, 1. Blowup Betti:",betti)
print("lengths | (dimension, codimension of common kernel of highest powers)")
print("        | local  global support twist")
for a,b in product((1,2),repeat=2):
    outcomes = [branch_module(a,b,mode) for mode in ('local','global','support','twist')]
    assert [d for d,r in outcomes] == [a+b+2,a+b+1,a+b,a+b+2]
    print((a,b), *outcomes)
# Two faithful operators of rank two on a fibre with lengths 1,1.
I = sp.eye(2)
J = sp.zeros(4)
J[:2,2:] = J[2:,:2] = I
X,Y = sp.zeros(4),sp.zeros(4)
X[:2,2:],Y[:2,2:] = I,sp.diag(1,2)
assert all(U.T*J == J*U and U.rank()==2 for U in (X,Y))
assert all((U*V).is_zero_matrix for U,V in product((X,Y),repeat=2))
assert sp.Matrix.hstack(*[U.reshape(16,1) for U in (sp.eye(4),X,Y)]).rank()==3
print("Faithful fibre with ranks 2,2 and perfect split form OK")
