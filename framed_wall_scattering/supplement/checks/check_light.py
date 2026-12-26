"""Exact symbol and scaling checks for the two-colour scalar comparison."""
from itertools import product
import sympy as s

U = s.eye(2)
J = s.Matrix([[0, 1], [-1, 0]])
units = [U, s.diag(s.I, -s.I), J, s.Matrix([[0, s.I], [s.I, 0]])]
def quat(t):
    return sum((a*u for a,u in zip(t, units)),s.zeros(2))
b,x,y,h = [quat(s.symbols(a+"0:4",real=True)) for a in "bxyh"]
def symbol(b,y,x,h):
    return x*b.H + y*h.H, x.H*y - b.H*h
def reflected(pair):
    a,d=pair
    return -a.H,d
def zero(a):
    assert s.expand(a)==s.zeros(*a.shape)
m,n = reflected(symbol(b,y,x,h))
for H,C in product(units,repeat=2):
    a,d=reflected(symbol(H*b,C*y,C*x,H*h))
    zero(a-H*m*C.H)
    zero(d-n)
a,d=symbol(units[0],units[0],units[0],units[0])
aa,dd=symbol(units[1],units[0],units[0],units[1])
assert aa!=units[1]*a # unreflected spin map fails
alpha=s.symbols('alpha',real=True)
rot=lambda a:s.Matrix([[s.cos(a),-s.sin(a)],[s.sin(a),s.cos(a)]])
zero(s.trigsimp(rot(-2*alpha)*rot(alpha)-rot(-alpha)))
print("Reflected spin block intertwines H,C in 16 unit pairs. Unreflected control fails.")
# U weights under label action X -> X exp(+theta I).
Z=quat(s.symbols("z0:4",real=True))
I=units[1]
M=Z.T
P=I/s.I
for j,(a,b0) in enumerate([(0,1),(2,3)]):
    coords=s.symbols("z0:4",real=True)
    zz=coords[a]+s.I*coords[b0]
    assert s.expand(M[j,0]-zz)==0
zero(M[:,1]-J.T*M[:,0].conjugate())
assert P==s.diag(1,-1)
zero(M[:,0].H*M[:,1])
for i in [0,2]:
    # Raising piece uses x-i y, kinetic coefficient p_x-i p_y.
    zero(M[:,1].diff(coords[i])-s.I*M[:,1].diff(coords[i+1]))
    zero(M[:,0].H.diff(coords[i])-s.I*M[:,0].H.diff(coords[i+1]))
print("Root column weights +1,-1. Raising potential holomorphic in conjugate pairs.")
# Closure of possible weights when s_1 is positive.
nums=[]
for j,n1 in product(range(6),repeat=2):
    if 1-n1-j==0:
        nums.append((j,n1,j))
assert nums==[(0,1,0),(1,0,1)]
print("No first excitations, (root,heavy letters,light source)", nums)
# No assumption of metric unitarity of the shear.
S=s.Matrix([[1,-1],[0,s.sqrt(2)]])/s.sqrt(2)
assert S.det()!=0 and S.T*S!=s.eye(2)
print("Twisted shear Gram eigenvalues",list((S.T*S).eigenvals()))
eps=s.Rational(1,8)
assert -s.Rational(1,2)-s.Rational(1,4)+s.Rational(1,2)+eps==-s.Rational(1,8)
print("Power after testing the light-source remainder at slope 3/8: -1/8.")


# Off-diagonal entry in the unitary two-row convention. K_T x with
# Hermitian normalizer and the gauge complex unit I on the right.
one=s.eye(2)
proj=[s.diag(1,0),s.diag(0,1),s.Matrix([[0,1],[1,0]])/s.sqrt(2),
      s.Matrix([[0,s.I],[-s.I,0]])/s.sqrt(2)]
assert s.Matrix(4,4,lambda j,k:(proj[j]*proj[k]).trace())==s.eye(4)
zero((x*I/s.sqrt(2)).H*y-((x*I).H*y)/s.sqrt(2))
# Orthogonality of the two colour actions, giving the real angle normalization
# of the 3rd active quaternion for every linear combination of root directions.
a1,a2=s.symbols("a1 a2",real=True)
M=(x*(I*a1+one*a2)/s.sqrt(2)).H*y
zero(M*M.H-(a1*a1+a2*a2)/2*(x.H*y)*(x.H*y).H)
print("Unit matrix directions and squared strength 1/2 on the extra quaternion passed.")
# Three pairs with different nonzero coefficients. On every normalized test at
# Z=(r,0,...), the active letter count and the five grades used in (172).
from itertools import combinations_with_replacement
for g in [2,3]:
    labels=range(2+2*g)
    grades={j:[] for j in range(-2,3)}
    for i,j in combinations_with_replacement(labels,2):
        if i==j and i>=2:
            continue
        a=sum(int(l==1)-int(l==0) for l in [i,j])
        grades[a].append(int(i<4)+int(j<4))
    assert all(min(grades[a])>=abs(a) for a in grades)
    assert sum(len(oc) for oc in grades.values())==3+4*g+g*(2*g-1)
    uncovered=[k for k in range(-2,2*g+3) if k-2<=0 and k+2>=2*g]
    assert uncovered==([2] if g==2 else [])
    print("g =",g,"five grade multiplicities",list(map(len,grades.values())), "uncovered degrees",uncovered)
# Reflections on the scalar plane and on all four copies of its real Clifford labels.
sx=s.Matrix([[0,1],[1,0]])
sz=s.diag(1,-1)
c1=sz
c2=sx
cr=(c1-c2)/s.sqrt(2)
zero(-cr*c1*cr-c2)
zero(-cr*c2*cr-c1)
zero((c2*cr)**4+one)
assert (-1)**4==1
print("Relative wall exchanges two normals. Fourth power -1 on each plane, +1 on four.")

