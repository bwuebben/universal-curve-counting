"""Second construction from Euclidean quaternions. No imports from the Ward checks."""
from itertools import product
import sympy as sp

def qproduct(a,b):
    v,w=a[1:,:],b[1:,:]
    return sp.Matrix([a[0]*b[0]-v.dot(w),*(a[0]*w+b[0]*v+v.cross(w))])

def bar(a):
    return sp.diag(1,-1,-1,-1)*a

eye3,eye4=sp.eye(3),sp.eye(4)
e=eye4[:,1]
zero4=sp.zeros(4,1)
directions=[eye4[:,j] for j in (1,2,3)]

def vec(xs):
    return sp.Matrix.vstack(*xs)

def moment(B):
    mu=[]
    for i in range(3):
        a,b=B[(i+1)%3],B[(i+2)%3]
        mu.append(-sum((qproduct(l,a).dot(b)*l for l in directions),zero4))
    return mu

def cross(s,B):
    return [s[(i+1)%3]*B[(i+2)%3]-s[(i+2)%3]*B[(i+1)%3] for i in range(3)]

def matter(z):
    return [[z[i+4*j:i+4*j+4,:] for j in range(3)] for i in (3,15,27)]

def coeff(z,sign,order):
    s=z[:3,:]
    B,Y,W=matter(z)
    out=[zero4]*18
    if order==0:
        return vec([eye4[:,0]*a for a in s]+B+Y+W+[zero4]*6)
    if order==1:
        return vec([sign*e*a for a in s]+[qproduct(e,b) for b in B+Y+W]+[zero4]*6)
    mu,nu,nw=map(moment,(B,Y,W))
    out[:3]=[-a+b+c for a,b,c in zip(mu,nu,nw)]
    out[3:12]=cross(s,B)+cross(s,Y)+cross(s,W)
    for j,F in enumerate((Y,W)):
        for a in range(3):
            for i,c in enumerate(cross(eye3[:,a],B)):
                out[12+3*j+i]+=qproduct(bar(c),F[a])
    return vec(out)

def skews():
    h=sp.Matrix.hstack(*[qproduct(e,eye4[:,i]) for i in range(4)])
    x=sp.Matrix.hstack(*[-qproduct(eye4[:,i],e) for i in range(4)])
    C=sp.Matrix.hstack(*[eye3[:,2].cross(eye3[:,i]) for i in range(3)])
    L,R=map(lambda a:sp.diag(a,a,a),(h,x))
    T=sp.kronecker_product(C,eye4)
    Z=sp.zeros(12)
    js=sp.diag(L+R,L,L,L,Z,Z)
    gs=sp.diag(*[T]*6)
    xs=sp.diag(Z,R,Z,Z,L,L)
    ws=sp.diag(Z,Z,R,Z,R,Z)
    ds=sp.diag(Z,Z,Z,R,Z,R)
    j=sp.diag(sp.zeros(3),L,L,L)
    g=sp.diag(C,T,T,T)
    xr=sp.diag(sp.zeros(3),R,Z,Z)
    wr=sp.diag(sp.zeros(3),Z,R,Z)
    dr=sp.diag(sp.zeros(3),Z,Z,R)
    return (js,gs,xs,ws,ds),(j,g,xr,wr,dr)

def data(sign):
    E=sp.eye(39)
    z=E[:,2]+(E[:,3]+E[:,8] if sign<0 else E[:,15]+E[:,20])
    assert coeff(z,sign,1)+coeff(z,sign,2)==sp.zeros(72,1)
    # Symmetric finite differences of a quadratic polynomial are exact.
    columns=[E[:,i] for i in range(39)]
    deriv=sp.Matrix.hstack(*[(coeff(z+v,sign,2)-coeff(z-v,sign,2))/2 for v in columns])
    p=sp.Matrix.hstack(*[coeff(v,sign,0) for v in columns])
    S=sp.Matrix.hstack(*[coeff(v,sign,1) for v in columns])
    M=deriv+S
    ns=sp.Matrix.hstack(*M.nullspace())
    P=E-ns*(ns.T*ns).inv()*ns.T
    (js,gs,xs,ws,ds),(j,g,xr,wr,dr)=skews()
    assert ns.cols==(5 if sign<0 else 9)
    assert p.T*p==E and S.T*S==E and p.T*S==j
    if sign<0:
        matrices=(js+gs,xs-gs,ws,ds)
        coords=(j+g,xr-g,wr,dr)
    else:
        matrices=(js+gs,ws-gs,xs,ds)
        coords=(j+g,wr-g,xr,dr)
    for D,G in zip(matrices,coords):
        assert (G*z).is_zero_matrix and D*p==p*G and D*M==M*G
    assert P*p.T*M*P==coords[0]*P
    K=M*p.T-p*M.T-matrices[0]
    for D in matrices:
        assert D*K==K*D
    return p,M,P,K,matrices

def analyse(sign):
    p,M,P,K,matrices=data(sign)
    eg=(M.T*M).eigenvals()
    ef=(-K*K).eigenvals()
    print("Sign",sign,"bosonic and real spin squared frequencies",eg,ef)
    ground0=sp.simplify(sum(n*sp.sqrt(k)/2 for k,n in eg.items())-
                        sum(n*sp.sqrt(k)/4 for k,n in ef.items()))
    J=sp.zeros(72)
    for k in ef:
        if not k: continue
        Q=sp.eye(72)
        for f in ef:
            if k!=f: Q=Q*(-K*K-f*sp.eye(72))/(k-f)
        J+=K*Q/sp.sqrt(k)
    V=sp.simplify(J*J+sp.eye(72))
    assert (V*K).is_zero_matrix and sp.trace(V)==ef.get(0,0)
    weights=[sp.simplify(sp.trace(J*D)/4) for D in matrices]
    print("Minimum before auxiliary",ground0,"vacuum weights",weights)
    assert (ground0,weights)==(1,[-1,-2,0,0])
    if sign==1:
        assert eg=={4:13,0:9,1:5,2:4,3:6,6:2}
        assert ef=={1:20,4:16,9:2,3:12,6:4,2:8,0:10}
    else:
        assert eg=={4:13,0:5,1:1,6:2,3:10,2:8}
        assert ef=={1:12,4:16,9:2,3:20,6:4,2:16,0:2}
    for h in ((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(1,10,100,1000)):
        A=sum((m*D for m,D in zip(h,matrices)),sp.zeros(72))
        angular=(V*A).eigenvals()
        from collections import Counter
        l,a,x,d=h
        speeds=[2*a]
        if sign==1: speeds.extend([a-d,a+d,x-d,x+d])
        expected=Counter(b*r*sp.I for r in speeds for b in (-1,1))
        expected[0]+=72-2*len(speeds)
        assert angular==dict(expected)
        print("Remaining skew eigenvalues", h, angular)
    return ground0,weights,V
if __name__=="__main__":
    for sign in (-1,1):
        analyse(sign)
