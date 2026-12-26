"""Exact tests of the scalar-axis compression. No analytic conclusions from ranks."""
import runpy
import sys
from pathlib import Path
from itertools import product
import sympy as s
root = Path(__file__).resolve().parent
w = runpy.run_path(str(root / "check_ward.py"))
op = w["supercharge"](0)                  # 2 Q_1, bracket 2 epsilon
adj = (4,28,44)
fer = (4,68,88)
def read_symbol(i,j,n,slow):
    # Colour 3 is slow. i=1,2 indexes the output and j the other fast input.
    ans = s.zeros(n)
    for a,b,k in product(range(n),repeat=3):
        row=fer[a//4]+4*(i-1)+a%4
        f=adj[b//4]+4*(j-1)+b%4
        l=adj[k//4]+8+k%4
        ans[a,b]+=op[row].get(tuple(sorted((f,l))),0)*slow[k]/s.Integer(4)
    return ans
I=s.I
quats=[s.eye(2),s.diag(I,-I),s.Matrix([[0,1],[-1,0]]),s.Matrix([[0,I],[I,0]])]
def q(x):
    return sum((a*b for a,b in zip(x,quats)),s.zeros(2))
def flatten(blocks):
    return s.Matrix.vstack(*[m.reshape(4,1) for m in blocks])
def matrix(n):
    g=n//4-1
    t=s.symbols("t:"+str(n),real=True)
    R=read_symbol(2,1,n,t)
    assert R==-read_symbol(1,2,n,t)
    assert R[0,:].is_zero_matrix
    wrong=R.copy()
    R[0,:]=s.Matrix([t])
    b=q(t[:4])
    y=[q(t[4*j:4*j+4]) for j in range(1,g+1)]
    ymat=s.Matrix.hstack(*y)
    # Complexify H via M_2(C). Transform independently on domain and range.
    cols1=[];cols2=[];expect=[]
    for j in range(n):
        v=s.eye(n)[:,j]
        X=q(v[:4]).H
        h=[q(v[4*k:4*k+4]) for k in range(1,g+1)]
        cols1.append(flatten([X]+h))
        cols2.append(flatten([X]+[-u for u in h]))
        expect.append(flatten([b*X+sum((a*u.H for a,u in zip(h,y)),s.zeros(2))]+
                              [b.H*a-X*u for a,u in zip(h,y)]))
    U=s.Matrix.hstack(*cols1)
    V=s.Matrix.hstack(*cols2)
    assert U.H*U==2*s.eye(n) and V.H*V==2*s.eye(n)
    assert s.expand(V*R-s.Matrix.hstack(*expect)).is_zero_matrix
    # The slow matrix on all letter polarizations.
    A=s.zeros(2*n)
    A[n:,:n]=R
    A[:n,n:]=R.T
    F=[A.diff(v) for v in t]
    for i,j in product(range(4),range(n)):
        assert F[i]*F[j]+F[j]*F[i]==(2 if i==j else 0)*s.eye(2*n)
    assert wrong.diff(t[0]).rank()<n
    assert s.expand(ymat*ymat.H-s.eye(2)*sum(v*v for v in t[4:])).is_zero_matrix
    print("g =",g,"both colours, slow symbol, metric, Bott anticommutators:",
          4*n,"pairs. Removing angular term fails at real b.")
    if g==2:
        for v in ((0,0,0,0,1,2,3,4,5,6,7,8), (1,1,1,1,0,0,0,0,0,0,0,0)):
            A0=A.subs(dict(zip(t,v)))
            D=A0*A0
            assert D.eigenvals()==({0:8,204:16} if not v[0] else {4:24})
        print("squared letter spectra at b=0 and y=0 passed")
def degree_one():
    # Gram numerator for E[sum <A v,J_i v>^2] / E[|A v|^2] on S^7.
    def left(k):
        m=s.zeros(4)
        for j in range(4):
            i,v=w["mul"](k,j)
            m[i,j]=v
        return s.diag(m,m)
    D=s.zeros(64)
    for k in range(4):
        J=left(k)
        # Rows and columns index the output and input of a real linear map.
        a=J.reshape(64,1)
        D+=a*a.T+s.eye(64)
        for i,j in product(range(8),repeat=2):
            for r,t in product(range(8),repeat=2):
                D[8*i+j,8*r+t]+=J[i,t]*J[r,j]
    vals=D.eigenvals()
    print("degree-one loss numerator (denominator 10)",vals)
    assert min(vals)>=2
def verify_yukawa():
    a=runpy.run_path(str(root/"check_screening.py"))
    H=a["hamiltonian"](0,False)
    root_kinetic=set()
    for first in (16,40,56):
        root_kinetic.update(range(first,first+8))
    count=0
    for (spins,monomial),value in H.items():
        if spins and monomial[0] in [j+8+k for j in adj for k in range(4)]:
            assert len(spins)==2 and len(set(spins)&root_kinetic)==1
            count+=1
    assert count>0
    print("slow Yukawa coefficients annihilated after fast compression",count)

def fibre_bounds():
    # SU(2) spinor weights, in units with highest weight 1 on the doublet.
    from collections import Counter
    from functools import reduce
    def spin(i,j):
        wts=Counter({(0,0,0):1})
        for b in [1,-1]:
            v=tuple(int(k==i)+b*int(k==j) for k in range(3))
            wts=times(wts,Counter([v,tuple(-q for q in v)]))
        return wts
    def times(a,b):
        out=Counter()
        for x,r in a.items():
            for y,t in b.items():
                out[tuple(i+j for i,j in zip(x,y))]+=r*t
        return out
    def irreps(a):
        assert all(coord%2==0 for k in a for coord in k)
        ans={}
        for k in a:
            if min(k)<0: continue
            n=sum((-1)**sum(b)*a[tuple(i+4*j for i,j in zip(k,b))]
                  for b in product((0,1),repeat=3))
            assert n>=0
            if n and k[0]==4: ans[tuple(i//2 for i in k[1:])]=n
        return ans
    # vacuum: k=H=x, a=C=first handle, d=second handle
    vacuum=reduce(times,[spin(0,1),spin(1,0),spin(0,1),spin(0,2),spin(0,1),spin(0,2)])
    # letter: x, a=H=C=first handle, d=second handle
    e=Counter({(0,0,2):1,(0,0,-2):1})
    letter=reduce(times,[spin(1,1),spin(1,1),spin(1,2),spin(0,1),spin(0,2),e])
    for name,a in [('vacuum',vacuum),('letter',letter)]:
        table=irreps(a)
        print(name,"spatial triplet fibre, twice stabilizer spins",sorted(table.items()))
        assert max(sum(k) for k in table)==4
        if name=="vacuum":
            assert [table[j,0] for j in [0,2,4]]==[38,27,1]
    # Separate H and C on the frozen perpendicular handle, with x triplet
    # supplied by eta. Weights now H,a,d. Extract H scalar by differences.
    fixed=reduce(times,[spin(0,1),spin(0,1),spin(0,2),e])
    ans={}
    for j,l in product(range(5),repeat=2):
        v=(0,2*j,2*l)
        n=sum((-1)**sum(b)*fixed[tuple(i+4*k for i,k in zip(v,b))]
              for b in product((0,1),repeat=3))
        assert n>=0
        if n:
            ans[j,l]=n
    assert ans=={(0,0):2,(0,2):2,(1,1):2,(2,0):1,(2,2):1}
    print("separate H,C singlet test on charged fibre, twice stabilizer spins",ans)

def spin_symbol():
    # Compare the bivectors of the new fast operator to the Cartesian
    # square before reduction. Use s=1 for the constant sigma coefficient.
    H=runpy.run_path(str(root/"check_screening.py"))["hamiltonian"](0,False)
    kin=(16,40,56)
    def labels(starts):
        return [p+4*c+k for c in (0,1) for p in starts for k in range(4)]
    spin=labels(kin)+labels(fer)
    assert len(set(spin))==48
    def test(t,sign):
        C=s.eye(24)
        D=s.kronecker_product(s.Matrix([[0,-1],[1,0]]),C[:12,:12])
        F=s.diag(-sign*s.Matrix(t).T,-sign*s.Matrix(t).T)
        bottom=s.zeros(24)
        bottom[0,:]=F[0,:]
        bottom[12,:]=F[1,:]
        C=C.col_join(bottom)
        n=read_symbol(2,1,12,t)
        D=D.col_join(s.kronecker_product(s.Matrix([[0,-1],[1,0]]),n))
        return C*D.T-D*C.T
    def original(idx):
        return s.Matrix(48,48,lambda i,j:
                (1 if spin[i]<spin[j] else -1)*
                s.Rational(H.get((tuple(sorted([spin[i],spin[j]])),(idx,)),0),16))
    base=test([0]*12,1)
    assert base==original(3)
    coeffs=0
    for j in range(12):
        e=[int(i==j) for i in range(12)]
        ans=original(adj[j//4]+8+j%4)
        assert test(e,1)-base==ans and test(e,-1)-base!=ans
        coeffs+=len(ans.todok())//2
    print("Cartesian vs sliced square: sigma and all 12 Cartan columns,",
          coeffs,"matter coefficients. Opposite angular sign rejected.")

def frequencies():
    # Rational parametrization of s>0, ell>=0, including the threshold.
    t=s.symbols('t',nonnegative=True)
    sig,ell,r=1-t*t,2*t,1+t*t
    rot=s.Matrix([[1,-t],[t,1]])/s.sqrt(r)
    assert s.simplify(rot.T*s.Matrix([[2*sig,ell],[ell,0]])*rot-
                      s.diag(sig+r,sig-r)).is_zero_matrix
    assert s.simplify(2*r*rot[1,0]**2-ell**2/(r+sig))==0
    print("exact oscillator frequencies and one-letter amplitude passed")

def moving():
    # Inactive boson moments. Use s=1, Gaussian probabilities of variance 1/2.
    # Indices i,j for the unit wave (f1-i f2). Contraction against I_k.
    def imag(k):
        a=s.zeros(4)
        for j in range(4):
            t,c=w["mul"](k,j)
            a[t,j]=c
        return a
    for k in (1,2,3):
        L=imag(k)
        # Two cross terms: ii and jj from opposite root colours.
        mom=(-I*L.T+I*L)/4
        assert mom.trace()==0 and mom.H==mom
        # In M_2(C) coordinates left multiplication is traceless on every row factor.
        C=s.Matrix.hstack(*(x.reshape(4,1) for x in quats))
        assert C*L==s.kronecker_product(quats[k],s.eye(2))*C
        assert quats[k].trace()==0
    # Connection curvature on the two-dimensional column at the first axis.
    # Tangents in the other quaternionic coordinate 1,i.
    def dp(u):
        return -s.Matrix.vstack(s.Matrix.hstack(s.zeros(2),u),
                                s.Matrix.hstack(u.H,s.zeros(2)))
    curvature=(dp(quats[0])*dp(quats[1])-dp(quats[1])*dp(quats[0]))[2:,2:]
    assert curvature==2*quats[1]
    # Paired half-line boundary form and the normalized decaying solution.
    t,lam=s.symbols("t lam",positive=True)
    U=s.Matrix([[0,1],[1,0]])
    K=s.diag(lam,-lam)
    f=s.Matrix([s.sqrt(2*lam)*s.exp(-lam*t),0])
    assert U*K+K*U==s.zeros(2)
    assert f.diff(t)+K*f==s.zeros(2,1)
    assert s.integrate((f.H*f)[0],(t,0,s.oo))==1
    print("inactive row contractions, nonzero curvature, normalized boundary mode passed")

if __name__=="__main__":
    print(sys.version.split()[0],"sympy",s.__version__)
    matrix(8)
    matrix(12)
    degree_one()
    verify_yukawa()
    spin_symbol()
    frequencies()
    fibre_bounds()
    moving()
