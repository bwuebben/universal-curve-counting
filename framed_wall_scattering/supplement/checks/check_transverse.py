"""Exact oscillator metric, angular derivative, index and Jacobi controls."""
import sys
from itertools import combinations, combinations_with_replacement
import sympy as s
I=s.I
J=s.diag(s.Matrix([[0,-1],[1,0]]),s.Matrix([[0,-1],[1,0]]))
# Realize graded symmetric polynomials as invariant tensors with product metric.
A=s.zeros(36,17)
pairs=[(i,j) for i,j in combinations_with_replacement(range(6),2) if i!=j or i<2]
for k,(i,j) in enumerate(pairs):
    A[6*i+j,k]=1
    if i!=j: A[6*j+i,k]=(-1 if i>=2 else 1)
G=A.T*A
parity=s.diag(1,1,-1,-1,-1,-1)
def M(z):
    m=s.zeros(6)
    m[2:,0]=z
    m[1,2:]=(J*z).T
    raw=(s.kronecker_product(m,s.eye(6))+s.kronecker_product(parity,m))*A
    mat=G.inv()*A.T*raw
    assert A*mat==raw
    return mat
def wedge(z,v):
    w=s.zeros(17,1)
    for i,j in combinations(range(4),2):
        w[pairs.index((2+i,2+j))]=z[i]*v[j]-z[j]*v[i]
    return w
unit=s.eye(4)
omega=wedge(unit[:,0],unit[:,1])+wedge(unit[:,2],unit[:,3])
def section(z):
    return omega-wedge(z,J*z.conjugate())/(z.H*z)[0]
def check():
    print(sys.version.split()[0],"sympy",s.__version__)
    for z in (unit[:,0],s.Matrix([1,I,2+I,3-I]),s.Matrix([I,2,0,1+I])):
        m=M(z)
        md=G.inv()*m.H*G
        e=section(z).expand()
        assert (e.H*G*e).expand()==s.Matrix([[2]])
        assert (m*e).expand().is_zero_matrix and (md*e).expand().is_zero_matrix
        r2=(z.H*z)[0].expand()
        assert (m*md+md*m).expand().eigenvals()=={0:1,r2:8,2*r2:8}
        t=s.Symbol("t",real=True)
        angular=[]
        for j in range(4):
            for phase in (1,I):
                de=section(z+t*phase*unit[:,j]).diff(t).subs(t,0).expand()
                assert (e.H*G*de).expand().is_zero_matrix
                angular.append((de.H*G*de)[0].expand())
        assert sum(angular)*r2==16
    print("three triplet fibres, eigenvalue multiplicities 1,8,8, Berry zero, unit-section gradient squared 8/r^2")
    a,b=s.symbols('a b')
    F=(a,1/a,b,1/b)
    alt=3-2*sum(F)+sum(x*y for x,y in combinations(F,2))
    assert s.expand(alt-1-s.prod(1-x for x in F))==0
    print("transverse orbital identity passed")
    Q=s.Matrix([[1,-1,0],[1,1,-2]])
    Q=s.diag(1/s.sqrt(2),1/s.sqrt(6))*Q
    C=s.Matrix([[0,1,0],[0,0,1],[1,0,0]])
    assert (Q*C*Q.T)**3==s.eye(2)
    assert Q*s.Matrix([[0,1,0],[0,0,1],[1,0,0]])*Q.T==s.Matrix([[-1,s.sqrt(3)],[-s.sqrt(3),-1]])/2
    print("cyclic Jacobi matrix cubed is identity")
    # Real two-plane in the fundamental. Unit Clifford normalization.
    X=s.Matrix([[0,1],[1,0]])
    Y=s.Matrix([[0,-I],[I,0]])
    Z=s.diag(1,-1)
    a,b,c,d=[s.kronecker_product(A,B) for A,B in
             ((X,s.eye(2)),(Y,s.eye(2)),(Z,X),(Z,Y))]
    one=s.eye(4)
    W=a*b*c*d
    H=(one+W)/2
    u,v=s.symbols('s b',real=True)
    C=-I*u*a*b-I*v*(a*c+b*d)/2
    assert W.H==W and W*W==one
    assert s.expand(C*H-H*C).is_zero_matrix
    assert s.expand(C*C-(u*u*one+v*v*H)).is_zero_matrix
    # r=1, u=cos(angle), v=sin(angle), regular all the way to v=0.
    t=s.symbols('t',real=True)
    P=H*(one-C.subs({u:s.cos(t),v:s.sin(t)}))/2
    assert s.trigsimp(P*P-P).is_zero_matrix and s.trace(P)==1
    assert s.trigsimp(s.trace(P.diff(t).H*P.diff(t)))==s.Rational(1,2)
    print("fast spin line: two chiral blocks, rank 1, angular derivative norm squared 1/2")

if __name__=='__main__':
    check()
