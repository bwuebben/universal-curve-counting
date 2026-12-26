"""Finite checks on the original oscillator symbols and the bin phase.
Run with Python and sympy. No sampling of the proposed wall energy density.
"""
import itertools
import sympy as s

def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return s.Matrix([a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
                     a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e])
def bar(x):
    return s.Matrix([x[0],-x[1],-x[2],-x[3]])

def root(b,y,w):
    a=w[:4,:]
    h=[w[4:8,:],w[8:,:]]
    q=mul(a,bar(b))
    for j in range(2):
        q+=mul(y[j],bar(h[j]))
    return q.col_join(mul(bar(a),y[0])-mul(bar(b),h[0])).col_join(
                      mul(bar(a),y[1])-mul(bar(b),h[1]))

for values in ((1,2,0,0, 0,0,0,0, 0,0,0,0),
               (0,1,2,1, 1,0,2,-1, 2,3,-2,1),
               (2,0,-1,4, -3,4,5,0, 0,0,1,1)):
    v=s.Matrix(values)
    b,y=v[:4,:],[v[4:8,:],v[8:,:]]
    ell=s.eye(12)
    L=s.Matrix.hstack(*(root(b,y,ell[:,j]) for j in range(12)))
    assert L.T[:,0]==v and L*v==v.dot(v)*ell[:,0]
    gram=L.T*L
    assert (gram-b.dot(b)*ell)*(gram-v.dot(v)*ell)==s.zeros(12)
    assert gram.det()==v.dot(v)**8*b.dot(b)**4
    for scalar in (-2,0,3):
        # One real singular pair and the two root rows
        u=s.symbols("u", positive=True)
        J=s.Matrix([[0,-1],[1,0]])
        a=(scalar*J).row_join(s.eye(2)).col_join((u*J).row_join(s.zeros(2)))
        assert a.det()==u**2
        w=s.symbols("w")
        jj=s.zeros(2).row_join(s.eye(2)).col_join((-s.eye(2)).row_join(s.zeros(2)))
        assert s.expand((w*s.eye(4)-s.I*jj*a.T*a).det()-
                        ((w**2-u**2)**2-4*scalar**2*w**2))==0
print("Root map, Gram determinant and circular oscillator frequencies agree.")

for sign in (-1,1):
    charges=[]
    for levels in itertools.product(range(4), repeat=4):
        n=sum(levels)
        for flips in range(9):
            if sign*(-n-2+4-flips)!=0:
                continue
            assert n+flips==2
            moment=sign*(levels[0]+levels[1]-levels[2]-levels[3])
            if abs(moment)==2:
                assert flips==0 and n==2
                charges.append(moment)
    assert sorted(charges)==[-2,-2,-2,2,2,2]
print("Both Landau polarizations require two bosonic excitations at extreme moment.")

# Rational triangle. A reducible mixture of spins 1/2 and 3/2 with
# fixed magnetic weight, testing that the phase survives spin mixing.
def ket(z):
    return s.Matrix([1,z])/s.sqrt(1+z*s.conjugate(z))
def pair(x,y):
    return s.simplify((x.adjoint()*y)[0])
def spin32(a):
    b=s.Matrix([-s.conjugate(a[1]),s.conjugate(a[0])])
    return sum((s.kronecker_product(*row) for row in
        [(b,a,a),(a,b,a),(a,a,b)]),s.zeros(8,1))/s.sqrt(3)
def cycle(v):
    return s.simplify(pair(v[0],v[2])*pair(v[2],v[1])*pair(v[1],v[0]))
for m in (1,-1):
    ray=[ket(z) for z in [0,s.Rational(1,5),s.I/4]]
    if m<0:
        ray=[s.Matrix([-s.conjugate(x[1]),s.conjugate(x[0])]) for x in ray]
    for w in [0,1,2,7]:
        v=[a.col_join(w*spin32(a))/s.sqrt(1+w*w) for a in ray]
        assert s.simplify(cycle(v)/(20-m*s.I)).is_positive
print("Ordered interference product gives opposite phases for both signs and four mixtures.")

# Real charge labels 1,I,J,K and their left translates by I.
pauli_x = s.Matrix([[0, 1], [1, 0]])
pauli_y = s.Matrix([[0, -s.I], [s.I, 0]])
pauli_z = s.diag(1, -1)
one = s.eye(4)
cliff = [s.kronecker_product(g, s.eye(2)) for g in (pauli_x, pauli_y)]
cliff += [s.kronecker_product(pauli_z, g) for g in (pauli_x, pauli_y)]
rotated = [cliff[1], -cliff[0], cliff[3], -cliff[2]]
weight = -s.I * (cliff[0]*cliff[1] + cliff[2]*cliff[3]) / 2
for g, h in zip(cliff, rotated):
    assert weight*g - g*weight == s.I*h
for m in (1, -1):
    for generators in (cliff, rotated):
        pairs = [(generators[j] + m*s.I*generators[j+1])/2 for j in (0, 2)]
        assert sum((d.H*d for d in pairs), s.zeros(4)) == one - m*weight
print("Both circular intensities recover the spin deficit with either quaternionic frame.")
