"""Finite checks of the proposed restricted complex. No proof of the analytic chart."""
from itertools import product
import sympy as S

v = S.Symbol('v')
J = (1+v)**4

def verify_gysin(a,b,h,k):
    # h,k flag the two loci of nilpotent fields. Construct log residues and rotations.
    m,n = a+1,b+1
    sizes = (m if h else 2*m, n if k else 2*n)
    def cycle(d):
        return S.Matrix(d,d,lambda i,j:int((i-j)%d==1))
    p,q = sizes
    P = S.diag(cycle(p),cycle(q))
    A = S.diag(S.ones(p,1),S.ones(q,1))
    assert P*A==A and A.rank()==2
    free = [i for i,flag in enumerate([h,k]) if flag]
    totals = [sizes[i] for i in free]
    if free:
        B = S.Matrix.vstack(*[(-1)**i*S.ones(sizes[i],1) for i in free])
        Q = S.diag(*[cycle(j) for j in totals])
        assert Q*B==B and B.rank()==1
    # Compare traces of all powers on both graded pieces with the Fourier prescription.
    for j in range(int(S.ilcm(2*m,2*n))):
        tr2=(P**j).trace()-2+int(not free)
        tr3=(Q**j).trace()-1 if free else 0
        pred2=1-int(bool(free))
        pred3=int(h and k)
        for e,flag in [(m,h),(n,k)]:
            # All even exponents excluding 0. Odd exponents only away from their own boundary.
            even=e*int(j%e==0)-1
            odd=2*e*int(j%(2*e)==0)-e*int(j%e==0)
            pred2+=even+(1-flag)*odd
            pred3+=flag*even
        assert (tr2,tr3)==(pred2,pred3)
        if j==0:
            assert tr2-tr3==-1+2*m*(1-h)+2*n*(1-k)
            dims=(tr2,tr3)
    return dims

def fixed_determinant():
    # A model of the six effective odd theta characteristics on F_2^4.
    labels=list(product((0,1),repeat=4))
    parity=lambda z:(z[0]*z[2]+z[1]*z[3])%2
    lines=S.Matrix(16,16,lambda i,j:parity([x^y for x,y in zip(labels[i],labels[j])]))
    assert lines*S.ones(16,1)==6*S.ones(16,1)
    assert lines*lines.T==4*S.eye(16)+2*S.ones(16)
    assert sum(lines)==96
    # Character expansion, using Gysin on the punctured abelian surface.
    polys=[]
    for c in labels:
        chi=[(-1)**sum(x*y for x,y in zip(c,g)) for g in labels]
        eigtriv=sum(chi)//16
        assert eigtriv==int(not any(c))
        regular=sum(s*int(not any(g)) for s,g in zip(chi,labels))
        aug=regular-eigtriv
        invariant=(1+6*v**2)*eigtriv+aug*v**3
        anti=(4*v+4*v**3)*eigtriv
        # Kernel in each degree and cokernel raised by one of S -> E_H + E_M.
        source=(eigtriv,regular+6*eigtriv,eigtriv)
        target=(2*regular,2*regular,0)
        rank=(eigtriv,1+eigtriv,0)
        unit=sum((source[i]-rank[i]+v*(target[i]-rank[i]))*v**(2*i) for i in range(3))
        expected=v+5*v**2+v**4 if eigtriv else 2*v+v**3
        assert S.expand(unit-expected)==0
        polys.append((unit,invariant,anti))
    assert len(set(polys[1:]))==1
    print("16 characters, 96 incidences, unit and puncture terms OK")
    return polys[:2]

def global_check(a,b,polys):
    # Sum separately per exponent.
    for twist,(unit,even,odd) in enumerate(polys):
        items=[odd if k%2 else even for length in (a,b) for k in range(1,2*length+2)]
        P=S.Poly(J*(unit+sum(items)),v)
        e=a+b+2
        direct=J*(2*v+(e-1)*v**3 if twist else
                  v+5*v**2+v**4+(e-2)*(1+6*v**2)+e*(4*v+4*v**3))
        assert S.expand(P.as_expr()-direct)==0 and P.eval(-1)==0
        if (a,b)==(2,2):
            assert P.eval(1)==[1328,112][twist]
            assert 6*(J*odd).subs(v,1)==[768,0][twist]
        print("  twist",twist,"total",P.eval(1),"graded",list(reversed(P.all_coeffs())))

def check_euler_and_degree(a,b):
    # Euler integration over a fixed determinant, before restoring the Jacobian.
    m,n=a+1,b+1
    chi=[56,-64,-64,96]
    nu=[2*m+2*n-1,2*n-1,2*m-1,-1]
    integrated=sum(c*w for c,w in zip(chi,nu))
    untwisted=5+7*(m+n-2)-8*(m+n)
    twisted=-2-(m+n-1)
    assert integrated==untwisted+15*twisted
    print("  fixed determinant Euler",integrated)
    if m==n:
        # The deck-odd part on each punctured Picard variety comes from
        # its full exterior algebra with 4 fixed and 4 negated generators.
        odd=[0]*9
        for subset in product((0,1),repeat=8):
            if sum(subset[4:])%2:
                odd[sum(subset)]+=2*m
        assert not odd[0] and not odd[-1] and odd==odd[::-1]
        assert sum(odd)==256*m
        assert S.expand(sum(d*v**i for i,d in enumerate(odd))-2*m*J*(4*v+4*v**3))==0
        print("  compact odd sector degrees -3 to 3",odd[1:-1],"total",sum(odd))


if __name__=='__main__':
    polys=fixed_determinant()
    for a,b in product((1,2),repeat=2):
        dims=[verify_gysin(a,b,h,k) for h,k in ((0,0),(1,0),(0,1),(1,1))]
        print("lengths",a,b,"stalk ranks on U,H,M,crossing",dims)
        global_check(a,b,polys)
        check_euler_and_degree(a,b)
