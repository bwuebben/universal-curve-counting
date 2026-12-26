"""Integer and rational checks for the two-branch vanishing argument."""
from math import comb
from itertools import product
import sympy as s

eye = s.eye
tensor = s.kronecker_product
q = [eye(2), s.diag(s.I,-s.I), s.Matrix([[0,1],[-1,0]]), s.Matrix([[0,s.I],[s.I,0]])]
assert q[1]*q[2] == q[3]

def coords(M):
    return [(v.H*M).trace().expand()/2 for v in q]


def cliff(M):
    # Quaternionic conjugation extends by COMPLEX LINEARITY.
    return s.zeros(2).row_join(M).col_join(M.adjugate().row_join(s.zeros(2)))


def wedge(i):
    A = s.zeros(4)
    for j in range(4):
        mask = 1 << i
        if not j & mask:
            A[mask+j,j] = (-1)**((mask-1) & j).bit_count()
    return A


P = s.diag(1,-1,-1,1)
e,f = wedge(0),wedge(1)
G = [e+e.T,s.I*(e-e.T),f+f.T,s.I*(f-f.T)]
GX = [G[0],G[1],-G[2],G[3]]
for m in (G,GX):
    for i,j in product(range(4),repeat=2):
        assert m[i]*m[j]+m[j]*m[i] == 2*int(i==j)*eye(4)
        assert m[i]*P+P*m[i] == s.zeros(4)


def gamma(system,M):
    return sum((a*m for a,m in zip(coords(M),system)),s.zeros(4))


# Test b=1-iI, both complex derivative conventions and the mass block.
B = q[0]-s.I*q[1]
for system,dirs in [(GX,[v*B for v in q]),(G,[B*v for v in q])]:
    target = [2*e,2*s.I*e,(-2 if system is GX else 2)*f,2*s.I*f]
    assert [gamma(system,v) for v in dirs] == target
x = s.symbols('x:4',real=True)
y = s.symbols('y:4',real=True)
X = sum((a*b for a,b in zip(x,q)),s.zeros(2))
Y = sum((a*b for a,b in zip(y,q)),s.zeros(2))
z,w = X[:,0],Y[0,:].T
M = cliff(z*w.T)
assert (cliff(X*B*Y)-2*M).expand() == s.zeros(4)
assert (M*M).expand() == s.zeros(4)
print("Dolbeault symbols, quaternionic mass blocks and nilpotence OK")

# The four commuting involutions in the fast sixteen-dimensional factor.
def K(n,sign):
    return [-sign*s.I*tensor(G[i]*P,cliff(n*v)) for i,v in enumerate(q)]


def ground(n,sign):
    Ks = K(n,sign)
    proj = eye(16)
    for A in Ks:
        assert (A.H-A).expand() == s.zeros(16) and (A*A).expand() == eye(16)
        for C in Ks:
            assert (A*C-C*A).expand() == s.zeros(16)
        proj = (proj*(eye(16)-A)/2).expand()
    assert proj.trace() == 1 and (proj*proj).expand() == proj
    for i in range(4):
        for j in range(i):
            assert (proj*tensor(G[i]*G[j],eye(4))).trace() == 0
    return proj


for sign in (-1,1):
    p = ground(q[0],sign)
    for n in q + [sum(q,s.zeros(2))/2]:
        transformed = ground(n,sign)
        for v in q:
            J = -s.I*tensor(gamma(G,n.H*v)*P,cliff(v))
            assert (J*transformed).expand() == -sign*transformed
print("Unique transverse line, rotation transport and vanishing connection, both coupling signs OK")


# Independently calculate the graded kernels, images and restrictions.
def monomials(n):
    return [m for m in product(range(n+1),repeat=4) if sum(m)==n]


def polynomial_test(n):
    inds = monomials(n)
    rows = {m:i for i,m in enumerate(monomials(n+2))}
    A = s.MutableSparseMatrix(4*len(rows),4*len(inds),{})
    axes = []
    # Independent variables z1,z2,w1,w2
    t = s.symbols('t:4')
    mat = cliff(s.Matrix(t[:2])*s.Matrix(t[2:]).T)
    for c,m in enumerate(inds):
        if sum(m[:2])==0 or sum(m[2:])==0:
            axes.extend(4*c+i for i in range(4))
        for i,j in product(range(4),repeat=2):
            if mat[i,j]:
                (d,coef), = s.Poly(mat[i,j], *t).terms()
                h = tuple(a+b for a,b in zip(m,d))
                A[4*rows[h]+i,4*c+j] = coef
    # Joint kernel with both restrictions is the kernel on mixed columns.
    mixed = sorted(set(range(A.cols))-set(axes))
    return A.rank(), len(mixed)-A[:,mixed].rank() if mixed else 0


ranks = {-2:0,-1:0}
for n in range(7):
    ranks[n],invisible = polynomial_test(n)
    closed = 4*comb(n+3,3)-ranks[n]
    assert closed == 2*comb(n+2,3)
    assert invisible == ranks[n-2]
    assert closed-invisible == 2*n
    print(f"Degree {n}: kernel {closed}, invisible {invisible}, image {ranks[n-2]}, quotient {2*n}")
