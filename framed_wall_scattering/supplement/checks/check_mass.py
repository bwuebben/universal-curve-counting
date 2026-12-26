"""Ordinary orbit of the diagonal rotation deformation. Bracket-one normalization."""
from check_cone import sp, rows, cart, linear
from check_corner import mul

def left():
    A=sp.zeros(4)
    for j in range(4):
        i,h=mul(1,j)
        A[i,j]=h
    return A

def matrices():
    I=left()
    C=sp.Matrix([[0,-1,0],[1,0,0],[0,0,0]])
    T=sp.kronecker_product(C,sp.eye(4))
    A=sp.diag(I,I,I)
    lam=sp.zeros(4)
    lam[3,2]=2
    lam[2,3]=-2
    B=sp.diag(lam,lam,lam)
    L=sp.diag(C,T+A,T+A,T+A)
    Ls=sp.diag(T+B,T+A,T+A,T+A,T,T)
    base={3:1,4:1,9:1}
    p,D=linear(base)
    shift=sp.zeros(12,3)
    for j in range(3):
        shift[4*j+1,j]=-1
    S=sp.diag(shift,A,A,A,sp.zeros(24,0))
    z=sp.Matrix([base.get(h,0) for h in cart])
    assert (D/2+S)*z==sp.zeros(72,1)
    assert S.T*S==sp.eye(39) and p.T*S==sp.diag(sp.zeros(3),A,A,A)
    M=D+S
    assert Ls*p==p*L and Ls*M==M*L
    tangent=sp.Matrix.hstack(*M.nullspace())
    P=sp.eye(39)-tangent*(tangent.T*tangent).inv()*tangent.T
    assert P*L==L*P and P*p.T*M*P==L*P
    assert sp.trace(P)==34
    spin=M*P*p.T-p*P*M.T-Ls
    assert spin.T==-spin and spin*Ls==Ls*spin
    return p,M,L,Ls,P,spin

if __name__=="__main__":
    p,M,L,Ls,P,spin=matrices()
    print("Squared oscillator frequencies", (M.T*M).eigenvals())
    print("Spin skew matrix frequencies squared", (-spin**2).eigenvals())
    print("Rank of normal symbol",sp.Matrix.hstack(p*P,M).rank())
    print("L stabilizer on normal", (P*L).eigenvals())
    print("L stabilizer on spin", (Ls).eigenvals())

def rotation(s):
    # Spatial right inverse action and stabilizer X - G3
    T=s[-12:,-12:]
    A=sp.diag(*([left()]*3))
    I=sp.zeros(4)
    for j in range(4):
        k,h=mul(j,1)
        I[k,j]=-h
    R=sp.diag(I,I,I)
    return (sp.diag(-T,R-T,-T,-T,A-T,A-T),
            sp.diag(-sp.Matrix([[0,-1,0],[1,0,0],[0,0,0]]),
                    R-T,-T,-T))

def vacuum():
    p,M,L,Ls,P,K=matrices()
    X,x=rotation(Ls)
    assert X*K==K*X and X*M==M*x and X*p==p*x
    z=sp.Matrix([int(k in (3,4,9)) for k in cart])
    assert x*z==L*z==sp.zeros(39,1)
    blocks=[(list(range(15)),list(range(24))),
            (list(range(15,27)),[*range(24,36),*range(48,60)]),
            (list(range(27,39)),[*range(36,48),*range(60,72)])]
    energy,charge,weight=0,0,0
    for i,(ci,si) in enumerate(blocks):
        A=M[:,ci].T*M[:,ci]
        B=K[si,si]
        G=Ls[si,si]
        U=X[si,si]
        for j,(cj,sj) in enumerate(blocks):
            if i!=j:
                assert M[si,cj]==sp.zeros(24,len(cj))
                assert K[si,sj]==sp.zeros(24)
        af=A.eigenvals()
        bf=(-B**2).eigenvals()
        ea=sum(n*sp.sqrt(k)/2 for k,n in af.items())
        eb=sum(n*sp.sqrt(k)/4 for k,n in bf.items())
        e=sp.simplify(ea-eb)
        assert e==(-1 if i==0 else 1)
        J=sp.zeros(24)
        print("Block",i,"coordinate squared frequencies",sorted(af.items()),
              "spin squared frequencies (real dimensions)",sorted(bf.items()))
        for k in sorted(bf):
            if k==0: continue
            R=sp.eye(24)
            for f in bf:
                if f!=k: R=R*(-B**2-f*sp.eye(24))/(k-f)
            assert R**2==R and sp.trace(R)==bf[k]
            J+=R*B/sp.sqrt(k)
        q=sp.simplify(sp.trace(J*G)/4)
        m=sp.simplify(sp.trace(J*U)/4)
        assert (q,m)==((1,0) if i==0 else (-1,-1))
        print("   gap before auxiliary, vacuum L and X-G3:", e,q,m)
        Q0=sp.simplify(sp.eye(24)+J**2)
        assert Q0*G==sp.zeros(24)
        assert Q0*B==sp.zeros(24)
        if i==0:
            assert (Q0*U).eigenvals()=={0:22,2*sp.I:1,-2*sp.I:1}
            print("   remaining spin plane has vector weights +/-2 under X-G3")
        else:
            assert Q0==sp.zeros(24)
        energy+=e
        charge+=q
        weight+=m
    assert (energy,charge,weight)==(1,-1,-2)
    allowed=[q for q in (-1,0,1) if energy-q<=0]
    assert allowed==[1] and charge+1==0
    weights=[int(weight),int(weight)-2]
    assert weights==[-2,-4]
    # Opposite charge compensation would violate the stabilizer constraint.
    assert charge-1!=0
    for j in range(30):
        multiplicities=[int(abs(m)<=j and (j-m)%2==0) for m in weights]
        assert multiplicities[0]-multiplicities[1]==int(j==2)
    print("Only auxiliary +1. Total spin weights",weights,"give one triplet up to parity.")
    # Two y-complex directions per quaternion. At fixed total J, one scalar
    # lambda pair has 2 i lambda_0 lambda_1 = eta. The other gives J = j.
    for j in (-1,1):
        H=[eta for eta in (-1,1) if (-eta+j)//2==j]
        C=[eta for eta in (-1,1) if (eta+j)//2==j]
        assert H==[-j] and C==[j]
    print("Positive diagonal weight and decaying Gaussian require H, not C.")

if __name__=="__main__":
    vacuum()
