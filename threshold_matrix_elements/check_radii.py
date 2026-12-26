"""Independent numerical checks of detector variation in direct units."""
from scipy.special import j1, jv, roots_legendre, roots_chebyu
import numpy as np

def gauss(n,r):
    x,w=roots_legendre(n)
    return (1+x)*r/2, w*r/2

def transforms(k,radius):
    r,w=gauss(210,radius)
    return tuple(k*(jv(j,np.outer(k,r))@w) for j in [1,3])

def ball(x):
    return 1-2*j1(x)/x

for radius in (1.,1.5,5.,12.):
    for q in (.35,2.,5.,9.):
        k,w=gauss(205,q)
        a,b=transforms(k,1)
        c,d=transforms(k,radius)
        integral=(w/k)@(a*c-b*d)
        pred=ball(q)*ball(q*radius)
        assert abs(integral-pred)<1.e-10
    print("integrated partial waves vs product at radius",radius,"passed")

def g(x):
    return -np.expm1(-x)/x

z,p=roots_chebyu(256)
u,w=gauss(600,8)
t=np.geomspace(.01,100,101)
a=.25/t
k=u[None,:]/np.sqrt(t[:,None])
for s in (1,2,4,np.inf):
    factor=1. if np.isinf(s) else ball(s*k)
    freq=2-(ball(k)*factor)@(2*u*np.exp(-u*u)*w)
    if np.isinf(s):
        time=1+g(a)
    else:
        angle=(g(a[:,None]*(1+s*s-2*s*z)))@(2*p/np.pi)
        time=1+g(a)+g(a*s*s)-angle
    err=np.max(np.abs(freq-time))
    print("radius",s,"absolute difference",err)
    assert err<1.e-10 and np.all(np.diff(time)>0)
for s in (1.,3.):
    tau=1.e5
    assert abs((ball(1/np.sqrt(tau))*ball(s/np.sqrt(tau))*tau**2)*64/s**2-1)<1.e-5
    assert abs(ball(1/np.sqrt(tau))*8*tau-1)<1.e-5

# Test the signed error in the limiting curves, including the transition
# s = 2 sqrt(tau). Use the spectral integral itself for the deficit.
weight = 2*u*np.exp(-u*u)*w
for tau in (1., 4., 25., 100., 1000.):
    q = u/np.sqrt(tau)
    for s in (1., tau**.25, 2*np.sqrt(tau), 10*np.sqrt(tau), np.inf):
        factor = 1. if np.isinf(s) else ball(s*q)
        deficit = (ball(q)*factor)@weight
        lam = s*s/(4*tau)
        leading = -np.expm1(-lam)/(8*tau)
        error = 8*tau*(leading-deficit)/leading
        assert 0 < error < 1, (tau, s, error)
        if tau == 1000.:
            if s == 1.:
                assert abs(error-1) < .001
            if s == 2*np.sqrt(tau):
                assert abs(8*tau*deficit-(1-np.exp(-1))) < .0001
            if np.isinf(s):
                assert abs(error-2/3) < .001
print("two-ball crossover and signed relative error passed")
