"""Small exact checks for the trace rays. No use of a kernel count."""
from itertools import combinations_with_replacement
import sympy as s

I=s.I
one=s.eye(2)
X=s.Matrix([[0,1],[1,0]])
Y=s.Matrix([[0,-I],[I,0]])
Z=s.diag(1,-1)
lam=[s.kronecker_product(A,B)/s.sqrt(2) for A,B in
     ((X,one),(Y,one),(Z,X),(Z,Y))]
A,B,C,D=lam
E=s.eye(4)
H=-I*(A*B+C*D)
K=I*(A*B-C*D)
assert H*K==s.zeros(4) and H**2+K**2==E
r,t=s.symbols('r t',real=True)
for a,b in [(A,B),(B,-A),(C,D),(D,-C)]:
    Q=r*a/s.sqrt(2)+s.sqrt(2)*t*b
    assert s.expand(Q*Q-(r*r/4+t*t)*E).is_zero_matrix
# At xi>0, the first positive ray has derivative -2 xi and p=2 i xi.
for direction in (1,-1):
    matrices=[direction*I*a+b for a,b in [(A,B),(B,-A),(C,D),(D,-C)]]
    common=s.Matrix.vstack(*matrices).nullspace()
    assert len(common)==1 and H*common[0]==-direction*common[0]
    assert K*common[0]==s.zeros(4,1)
print("four trace squares p^2/4+xi^2, decaying joint line H=-sign(s xi), C=0 on each ray")

z=s.symbols('z:4',real=True)
q=s.Matrix(z)
L=s.Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
M=s.Matrix([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]])
R=s.Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,1],[0,0,-1,0]])
for j in (L,M,L*M):
    mu=(j*q).dot(R*q)/(2*s.sqrt(2))
    grad=s.Matrix([mu.diff(x) for x in q])
    assert grad==-j*R*q/s.sqrt(2)
    targets=[s.eye(4),L,M,L*M]
    assert all(any(l.T*j in (f,-f) for l in targets) for f in targets)
assert sum((l*L*l.T for l in targets),s.zeros(4))==s.zeros(4)
print("central moment gradients generate all four mixed spin labels, twisted orbital average zero")

u,v=s.symbols('u v',positive=True)
f=u*v**s.Rational(3,2)/(u*u+v*v)**s.Rational(5,2)
g=-v**s.Rational(5,2)/(u*u+v*v)**s.Rational(5,2)
assert s.simplify(f.diff(u)-g.diff(v)-3*g/(2*v))==0
assert s.simplify(g.diff(u)+f.diff(v)-3*f/(2*v))==0
for k in f,g:
    assert s.simplify(u*k.diff(u)+v*k.diff(v)+s.Rational(5,2)*k)==0
assert f.subs(u,-u)==-f and g.subs(u,-u)==g
print("reflected tail passes both equations, shell amplitude exponent -3/2")

J=s.diag(s.Matrix([[0,-1],[1,0]]),s.Matrix([[0,-1],[1,0]]))
parity=s.diag(1,1,-1,-1,-1,-1)
def letter(z):
    m=s.zeros(6)
    m[2:,0]=z
    m[1,2:]=(J*z).T
    return m
a=s.Matrix([1+I,2,3-I,-I])
b=s.Matrix([-I,3,1-I,-2])
for x in (a,b):
    m=letter(x)
    assert s.expand(m*m).is_zero_matrix
    F=m+m.H
    G=letter(x.conjugate())
    G=G+G.H
    U=s.diag(s.Matrix([[0,-1],[1,0]]),J)
    assert s.expand(U*F*U.T-G).is_zero_matrix
    for y in (I*x,J*x.conjugate(),I*J*x.conjugate()):
        R=letter(y)
        R=R+R.H
        assert s.expand(F*F-R*R).is_zero_matrix
pairs=[(i,j) for i,j in combinations_with_replacement(range(6),2) if i!=j or i<2]
A=s.zeros(36,len(pairs))
for k,(i,j) in enumerate(pairs):
    A[6*i+j,k]=1
    if i!=j: A[6*j+i,k]=(-1 if i>=2 else 1)
assert A.cols==17
print("charged letter dim 6*17, neutral 6*6, conjugate polarization unitary, squares unchanged")
def two(z):
    m=letter(z)
    prod=(s.kronecker_product(m,s.eye(6))+s.kronecker_product(parity,m))*A
    middle=(A.T*A).inv()*A.T*prod
    assert A*middle==prod
    return middle
N=s.kronecker_product(s.diag(-1,1,0,0,0,0),s.eye(A.cols))
root=s.kronecker_product(letter(a),s.eye(A.cols))
G=s.kronecker_product(s.eye(6),A.T*A)
for w in (a+b,b-a):
    F=s.kronecker_product(parity,two(w))
    q=root+F
    assert s.expand(q*q).is_zero_matrix
    diff=q-G.inv()*q.H*G
    assert s.expand(N*diff-diff*N-root-G.inv()*root.H*G).is_zero_matrix
    # Forgetting the grading in the second summand destroys the complex.
    wrong=root+s.kronecker_product(s.eye(6),two(w))
    assert s.expand(wrong*wrong).is_zero_matrix is False
print("both shears give complexes and the column grading recovers the root potential, wrong sign fails")

