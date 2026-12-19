"""Fixed-point products. Formal series modulo a rectangular monomial ideal."""
from collections import Counter
from itertools import product

P = 1000000007

def pw(a, i):
    return pow(a, i, P)

def parts(m, cap=None):
    if not m:
        yield ()
    else:
        for i in range(min(cap or m, m), 0, -1):
            for tail in parts(m-i, i):
                yield (i,) + tail

def tuples(r, m):
    if not r:
        if not m:
            yield ()
    else:
        for n in range(m+1):
            for shape, tail in product(parts(n), tuples(r-1,m-n)):
                yield (shape,) + tail

def core(shapes):
    # Maya positions of the down steps, vacuum at 0,-1,-2,...
    r = len(shapes)
    d = sorted((r*((row[j] if j<len(row) else 0)-j)+a
                for a,row in enumerate(shapes) for j in range(sum(map(sum,shapes))+2)),reverse=True)
    return tuple(t+j-r+1 for j,t in enumerate(d) if t+j-r+1>0)

def boxes(shapes):
    return [(a,i,j) for a,row in enumerate(shapes) for j,w in enumerate(row) for i in range(w)]

def rpps(coords, colors, limits):
    d={}
    def rec(k,deg):
        if k==len(coords):
            yield tuple(deg), tuple(d.values())
            return
        a,i,j = coords[k]
        f=colors[k]
        for h in range(max(d.get((a,i-1,j),0),d.get((a,i,j-1),0)),limits[f]-deg[f]+1):
            d[a,i,j]=h
            deg[f]+=h
            yield from rec(k+1,deg)
            deg[f]-=h
        d.pop((a,i,j),None)
    yield from rec(0,[0]*len(limits))

def mul(left,right,lim):
    ans=Counter()
    for a,w in left.items():
        for b,v in right.items():
            k=tuple(i+j for i,j in zip(a,b))
            if all(i<=l for i,l in zip(k,lim)):
                ans[k]=(ans[k]+w*v)%P
    return ans

def power_series(lim, step, coeff):
    m=min(l//k for k,l in zip(step,lim) if k)
    return {tuple(i*k for k in step):coeff(i) for i in range(m+1)}

def F(lim,step,w,c,p):
    coef=[1]
    def term(i):
        if i:
            coef.append(coef[-1]*w*(1-c*pw(p,i-1))*pw(1-pw(p,i),-1)%P)
        return coef[i]
    return power_series(lim,step,term)

def product_R(lim,terms,s,c):
    p=s*c%P
    ans={(0,)*len(lim):1}
    for (step,e,k),mult in terms.items():
        if not mult:
            continue
        w=pw(s,e)*pw(p,k)%P
        a=c
        if mult<0:
            a,w=pw(c,-1),w*c%P
        if any(step):
            if min(step)<0:
                assert max(step)<=0
                step=tuple(-i for i in step)
                factor=power_series(lim,step,lambda j: a if j==0 else (a-1)*pw(w,-j)%P)
            else:
                factor=power_series(lim,step,lambda j: 1 if j==0 else (1-a)*pw(w,j)%P)
            for _ in range(abs(mult)):
                ans=mul(ans,factor,lim)
        else:
            assert w!=1 and w*a%P!=1,(step,e,k,mult)
            z=pw((1-a*w)*pw(1-w,-1),abs(mult))
            ans={j:v*z%P for j,v in ans.items()}
    return ans

def fixed(shapes, s,c, vlim,elim, *, cyclic=False, offsets=None, shift=None, drop=False):
    """A plane ADHM vertex, or the invariant part (cyclic=True) for one framing.
    vlim bounds vortex degrees, elim bounds positive chamber roots.
    """
    r=len(shapes)
    n=len(vlim)
    assert r==len(elim) and (r==1 or n==1)
    p=s*c%P
    offsets=offsets or [0]*r
    shift=shift if shift is not None else [r]*n
    def mon(a,h,b):
        # Y^h A_a/A_b, Y=prod y_i, A_a=prod_{i<a}y_i
        if cyclic:
            return (h//n,) if h%n==0 else None
        return tuple(h+int(i<a)-int(i<b) for i in range(r))
    coords=boxes(shapes)
    colors=[(i-j-1)%n for a,i,j in coords]
    vac={(0,)*len(elim):1}
    for a,i,j in coords:
        for b,nu in enumerate(shapes):
            if drop and a!=b:
                continue
            leg=sum(w>i for w in nu)-j-1
            arm=shapes[a][j]-1-i
            h=arm+1+leg
            # first tangent letter and its symplectic mate
            for step,k in ((mon(a,h,b),-leg+offsets[a]-offsets[b]),
                           (mon(b,-h,a),1+leg-offsets[a]+offsets[b])):
                if step and max(step)>0:
                    assert min(step)>=0
                    vac=mul(vac,F(elim,step,pw(s,k),c,p),elim)
    ans=Counter()
    for deg,d in rpps(coords,colors,vlim):
        U=Counter()
        def add(a,h,b,e,k,z):
            step=mon(a,h,b)
            if step is None or (drop and a!=b):
                return
            for m in range(min(0,k),max(0,k)):
                U[step,e+offsets[a]-offsets[b],m]+= z if k<0 else -z
        for (a,i,j),height in zip(coords,d):
            for b in range(r):
                add(b,j-i,a,-j,-height,1)
            for (b,u,v),other in zip(coords,d):
                for h,z in [(0,-1),(1,1)]:
                    add(b,j-i+u-v+h,a,v-j,other-height,z)
        euler=product_R(elim,U,s,c)
        wt=pw(c,-sum(i*j for i,j in zip(deg,shift)))
        for k,z in mul(vac,euler,elim).items():
            ans[deg+k]=(ans[deg+k]+z*wt)%P
    return ans

def pair(shapes,s,c,lim,**opts):
    r=len(shapes)
    mu=core(shapes)
    assert sum(mu)==r*sum(map(sum,shapes)),(shapes,mu)
    f=fixed(shapes,s,c,lim[:1],lim[1:],**opts)
    g=fixed((mu,),c,s,lim[1:],lim[:1],cyclic=True,shift=[0]*(r-1)+[1])
    return f,Counter({(k[-1],)+k[:-1]:v for k,v in g.items()})

def diffs(f,g):
    return sorted((k,f[k],g[k], f[k]*pw(g[k],-1)%P if g[k] else None)
                  for k in f.keys()|g.keys() if f[k]!=g[k])
