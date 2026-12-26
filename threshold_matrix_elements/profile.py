"""Reproduce the signed continuum and heat curves. No measured data."""
import numpy as np
from scipy.special import j1,roots_legendre,roots_chebyu
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
from pathlib import Path

def detector(n):
    x,w=roots_legendre(n)
    mu=w*np.exp(-1/(1-x*x))
    return 1.5+.35*x,mu/mu.sum()

def B(q,s,p):
    z=np.asarray(q)[...,None]*s
    return (1-np.divide(2*j1(z),z,out=np.ones_like(z),where=z!=0))@p

def g(v):
    return -np.expm1(-v)/v

def time_curve(t,n):
    # z is the cosine of the relative angle between independent directions on S^3.
    s,p=detector(n)
    z,w=roots_chebyu(n)
    ss=s[:,None,None]
    tt=s[None,:,None]
    d2=ss**2+tt**2-2*ss*tt*z
    pw=p[:,None,None]*p[None,:,None]*(2/np.pi)*w
    return np.array([1+2*g(s*s/(4*u))@p-np.sum(pw*g(d2/(4*u))) for u in t])

def check():
    s,p=detector(120)
    for t in [.003,.01,.1,1.,10.]:
        val=2-quad(lambda v:2*v*np.exp(-v*v)*float(B(v/np.sqrt(t),s,p))**2,
                   0,8,epsabs=1e-11,epsrel=1e-11,limit=500)[0]
        independent=time_curve([t],84)[0]
        print('tau, heat from spectrum, angular difference',t,val,independent-val)
        assert abs(val-independent)<3e-9
    assert abs(1e6*(2-time_curve([1000],40)[0])-(s*s@p)**2/32)<.0002

if __name__=='__main__':
    check()
    q=np.linspace(0,12,801)
    tau=np.geomspace(.003,10,182)
    curve=time_curve(tau,56)
    a=-B(q,*detector(90))**2
    assert np.max(np.abs(curve-time_curve(tau,40)))<.00001 and np.min(np.diff(curve))>0
    assert np.max(np.abs(a+B(q,*detector(48))**2))<1e-7 and a.min()<-1.2
    print('Minimum sampled cumulative',a.min(),'at',q[np.argmin(a)])
    plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':11,
                         'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    f,(l,r)=plt.subplots(1,2,figsize=(6.35,2.57))
    f.subplots_adjust(left=.09,right=.975,bottom=.22,top=.825,wspace=.31)
    l.plot(q,a,color='#134c77',lw=1.8)
    l.axhline(-1,color='.35',lw=.85,ls='--')
    l.set(xlim=(0,12),ylim=(-1.32,.05),xticks=[0,3,6,9,12],yticks=[0,-.5,-1],
          xlabel=r'$q=2L\sqrt{E}$')
    l.set_title(r'Continuum below $E$',fontsize=11)
    r.semilogx(tau,curve,color='#87360f',lw=1.8)
    for y in [1,2]:
        r.axhline(y,color='.35',lw=.85,ls='--')
    r.set(xlim=(.003,10),ylim=(.95,2.05),yticks=[1,1.5,2],xlabel=r'$\tau=t/(4L^2)$')
    r.set_title(r'Full amplitude at time $t$',fontsize=11)
    for ax in (l,r):
        ax.tick_params(labelsize=10)
    f.savefig(Path(__file__).with_name('profile.pdf'),metadata={'CreationDate':None,'ModDate':None})
