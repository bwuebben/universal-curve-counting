"""Two-handle small-scalar test. Polynomial and finite-dimensional identities only."""
from collections import defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path
import sympy as sp

root = Path(__file__).resolve().parent
w = run_path(str(root/"check_ward.py"))
N = w["N"]
mul, bar, add, op = (w[k] for k in ("mul", "bar", "add", "operator"))
B = range(4)
s, b, y = 3, 12, 44
la, ps, ga, et = 12, 24, 56, 88
slow = {s, *range(b,b+4), *range(y,y+8)}
fast = {1,2,*range(4,12),*(28+4*i+k for i in (0,1) for k in (1,2,3))}
L = 36
assert len(slow)==13 and len(fast)==16

def put(A,row,quat,coeff,*variables):
    i,sign = mul(*quat)
    add(A,row+i,sign*coeff,*variables)

def inner(l):
    A = op()
    add(A,la+l,1,N+s)
    for j in B:
        put(A,ps,(l,j),bar(l),N+b+j)
        for i,t in [(0,-1),(1,1)]:
            put(A,ga+4*i,(l,j),1,N+y+4*i+j)
            put(A,ga+4*i,(l,j),t,s,y+4*(1-i)+j)
            for k in B:
                put(A,et+4*i,(k,l,j),-t*bar(k),b+k,y+4*(1-i)+j)
        for k in (1,2,3):
            h,sign = mul(k,j)
            put(A,la,(l,k),-sign,y+j,y+4+h)
    return A

def heavy(l):
    A = op()
    for i,t in [(0,-1),(1,1)]:
        j = 1-i
        add(A,4+4*i+l,1,N+1+i)
        put(A,40+4*i,(l,),-t,1+j)
        for k in B:
            put(A,16+4*i,(l,k),bar(l),N+4+4*i+k)
            put(A,68+4*i,(k,l),t*bar(k),4+4*j+k)
            if k:
                put(A,40+4*i,(l,k),1,N+28+4*i+k)
                put(A,4+4*i,(l,k),-t,28+4*j+k)
    return A

def read(l,normal):
    A = op()
    for row,terms in enumerate(w["supercharge"](l)):
        for key,coeff in terms.items():
            if not coeff:
                continue
            if len(key)==1 and key[0]-N in (fast if normal else slow):
                assert coeff%2==0
                add(A,row,coeff//2,*key)
            if len(key)!=2:
                continue
            if normal:
                if L not in key or sum(key)-L not in fast:
                    continue
                key=(sum(key)-L,)
            elif not set(key)<=slow:
                continue
            assert coeff%4==0
            add(A,row,coeff//4,*key)
    return [w["nonzero"](d) for d in A]

def symbols():
    for l in B:
        assert inner(l)==read(l,False)
        A=read(l,True)
        assert A==heavy(l)
        for v in (fast, {a+N for a in fast}):
            assert sorted(key[0] for row in A for key in row if key[0] in v)==sorted(v)
        assert sum(bool(row) for row in A)==32
        assert all(len(row)<=1 for row in A)
    print("Original 2Q, bracket 2 -> Q, bracket 1. All four 13-variable and 16-variable symbols agree.")
    for maker in (inner,heavy):
        common=None
        for a,c in combinations_with_replacement(B,2):
            d=defaultdict(int)
            w["anticommutator"](d,maker(a),maker(c))
            data=w["nonzero"](d)
            if common is None:
                common=data
            assert data==(common if a==c else {})
        print(maker.__name__,len(common),"terms in twice the common square. Six mixed symbols vanish.")

def rotations():
    for second,k in product((False,True),(1,2,3)):
        d=defaultdict(int)
        for l in B:
            S=op()                   # 8 times each averaged multiplier
            put(S,la,(l,k) if second else (k,l),-4 if second else 4,s)
            for j in B:
                put(S,ps,(k,l,j) if second else (l,k,j),bar(l)*(1 if second else 2),b+j)
                for i in (0,1):
                    put(S,ga+4*i,(l,k,j) if second else (k,l,j),2 if second else 1,y+4*i+j)
            w["anticommutator"](d,inner(l),S)
        expected={}
        for j in (range(y,y+8) if second else range(b,b+4)):
            ix,sign=w["left"](j,k)
            expected[(),(j,N+ix)]=8*sign
        for j in [*range(la,la+4),*(range(ps,ps+4) if second else range(ga,ga+8))]:
            if second and j<ps:
                ix,sign=mul(j%4,k)
                ix,sign=la+ix,-sign
            else:
                ix,sign=w["left"](j,k)
            if ix<j:
                expected[(ix,j),()]=-8*sign
        assert w["nonzero"](d)==expected
    print("All six H,C generators from the two averaged anticommutators, before circle restriction.")

def controls():
    # Reverse the moment alone. Mixed symbols no longer vanish.
    wrong=[inner(l) for l in B]
    for q in wrong:
        for row in q[la:la+4]:
            for key in row:
                if len(key)==2:
                    row[key]*=-1
    d=defaultdict(int)
    w["anticommutator"](d,wrong[0],wrong[1])
    assert w["nonzero"](d)
    print("Wrong Cartan moment sign produces",len(w["nonzero"](d)),"spurious mixed coefficients.")
    t,u,tau=sp.symbols("t u tau",positive=True)
    def heat(x):
        return sp.exp(-x*x/(2*tau))/sp.sqrt(2*sp.pi*tau)
    direct,image=heat(t-u),heat(t+u)
    assert sp.simplify(sp.diff(direct+image,t).subs(t,0))==0
    assert (direct-image).subs(t,0)==0
    assert sp.integrate(heat(2*t),(t,0,sp.oo))==sp.Rational(1,4)
    assert sp.simplify(sp.diff(image,tau)-sp.diff(image,t,2)/2)==0
    print("Both heat conditions, diffusion coefficient 1/2, reflected diagonal integral 1/4.")

def chart():
    # One row of the active system. L fixed positive. The other row enters via J.
    identity=sp.eye(4)
    a,t=sp.symbols("L s",positive=True)
    b=sp.Matrix(sp.symbols("b:4",real=True))
    # Active scalar-slice coordinates are x-bu/s and h-Lu/s.
    P=sp.zeros(8)
    P[:4,1:5]=identity
    P[5:,5:]=sp.eye(3)
    P[:4,0]=-b/t
    P[4,0]=-a/t
    assert P.det()==-a/t
    PinvT=sp.simplify(P.inv().T)
    assert PinvT[4,:]==-sp.Matrix([[t,*b,0,0,0]])/a
    assert sp.simplify(-sp.Matrix([[*b,a,0,0,0]])*PinvT/t)==sp.eye(8)[0,:]
    def qm(x,y):
        z=sp.zeros(4,1)
        for i,j in product(B,B):
            k,sign=mul(i,j)
            z[k]+=sign*x[i]*y[j]
        return z
    conj=sp.diag(1,-1,-1,-1)
    f=sp.Matrix(sp.symbols("f:8"))
    u=f[0]
    x,h=f[1:5,:],sp.Matrix([0,*f[5:,:]])
    X,H=(P*f)[:4,:],(P*f)[4:,:]
    assert sp.expand(t*X-(t*x-b*u)).is_zero_matrix
    assert sp.expand(t*H-(t*h-a*u*identity[:,0])).is_zero_matrix
    assert sp.expand((qm(X,conj*b)+a*conj*H-qm(x,conj*b)+a*h)[1:,:]).is_zero_matrix
    assert sp.expand(a*conj*X-qm(conj*b,H)-a*conj*x+qm(conj*b,h)).is_zero_matrix
    wrong=PinvT.as_mutable()
    wrong[4,1:5]=-wrong[4,1:5]
    assert not sp.simplify(-sp.Matrix([[*b,a,0,0,0]])*wrong/t-sp.eye(8)[0,:]).is_zero_matrix
    print("Active oscillator frame, moment, Fermi and density changes. Reversing the b tilt fails.")

def current():
    # c_s carries either lambda chirality to the other. K is a test Hermitian
    # tangential sign. Check both trace exclusions with exact rational matrices.
    I=sp.eye(4)
    zero=sp.zeros(4)
    c=sp.Matrix.vstack(sp.Matrix.hstack(zero,I),sp.Matrix.hstack(I,zero))/sp.sqrt(2)
    grading=sp.diag(I,-I)
    K=sp.I*grading*c*sp.sqrt(2)
    assert c*c==sp.eye(8)/2 and K.H==K and K*K==sp.eye(8)
    assert K*grading==-grading*K and K*c==-c*K
    plus=(sp.eye(8)+K)/2
    for A in (sp.eye(8)[:,:4],sp.eye(8)[:,4:]):
        assert A.H*c*A==zero and A.H*plus*A==I/2
        assert sp.Matrix.hstack(A,plus).rank()==8
    assert plus*c*plus==sp.zeros(8) and plus.rank()==4
    print("Both 4-plane traces have zero intersection with a decaying test sign.")
    print("Control: its own positive spectral plane is isotropic and retains four modes.")

if __name__=="__main__":
    symbols()
    rotations()
    controls()
    chart()
    current()
