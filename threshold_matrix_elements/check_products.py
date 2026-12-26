"""Exact algebra and integrals for the membrane-source tests. No spectral numerics."""
from itertools import product
import sympy as s

R, c = s.symbols("R c", real=True)
X, Y = -(R-1)/(3*R), (R-1)**2/(24*R**2)
term = (1+2*c*X)*c*Y.diff(R) + c**2*(X+4*Y)*X.diff(R)/2
boundary = (1+2*c*X)*c*Y + c**2*X**2/4
assert s.cancel(boundary.diff(R)-term) == 0
assert s.limit(boundary,R,s.oo)-boundary.subs(R,1) == c/24
assert s.integrate(s.expand(term), (R,1,s.oo)) == c/24
print("Cap boundary with angular average", c/72, "and harmonic normalization", s.sqrt(2)/8)

a,b = 1/R,-1/R**3
assert 2/R*a.diff(R) == 2*b and s.cancel(a/R+R*b)==0
norm = s.integrate(((a/R)**2 + (b*R)**2)*R/2,(R,1,s.oo))
period = s.integrate(-b*R/2,(R,1,s.oo))
assert norm==period==s.Rational(1,2)
print("Neutral norm squared and radial integral", norm, period)

# On four generators l1,p1,l2,p2, exterior multiplication and its transpose.
def wedge(i):
    A=s.zeros(16)
    for j in range(16):
        if (j>>i)&1 == 0:
            A[j | (1<<i), j]=(-1)**bin(j & ((1<<i)-1)).count("1")
    return A

l,p,l2,p2 = (wedge(i) for i in range(4))
u,v,w,t=s.symbols("u v w t")
I=u*p.T-v*l.T
E=w*l+t*p
assert I*E + E*I == (u*t-v*w)*s.eye(16)
vac=s.eye(16)[:,0]
assert I*l*p*vac == -(u*l+v*p)*vac
for i,j in product([l,p],repeat=2):
    def twin(a):
        return l2 if a==l else p2
    def pair(a):
        return -v if a==l else u
    psi=(i*twin(j)+j*twin(i))*vac/2
    k=(pair(i)*twin(j)+pair(j)*twin(i))*vac/2
    assert I*psi==k and (u*l+v*p)*psi==l*p*k
print("Clifford bracket and both neutral paths in the 16-dimensional fibre")

# Independent spherical averages using h=1+|z|^2.
svar=s.symbols("svar",nonnegative=True)
D=[s.integrate(svar**k/(1+svar)**4,(svar,0,s.oo)) for k in range(3)]
def d(i,j):
    return D[i] if i==j and i in range(3) else s.Integer(0)
nonzero=0
for i,j,k,h in product(range(3),repeat=4):
    # polynomials 1,z,z^2. The two Lie brackets are holomorphic and conjugate.
    direct=(j-i)*(h-k)*d(i+j-1,k+h-1)/24
    projected=norm*(d(i,k)*d(j,h)-d(j,k)*d(i,h))
    assert projected==2*direct
    if direct:
        nonzero+=1
    if (i,j,k,h)==(0,1,0,1):
        assert direct==s.Rational(1,72) and projected==s.Rational(1,36)
        print("Direct, projected and complementary",direct,projected,direct-projected)
print("81 polarized entries checked,",nonzero,"nonzero")

