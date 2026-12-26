"""Return probabilities for the limiting measure, via the rotated integral."""
import numpy as np
from scipy.integrate import quad_vec
from matplotlib import pyplot as plt
from matplotlib.ticker import LogLocator
from pathlib import Path

def amplitude(t, xi):
    atom = 4*xi/(1+xi)**2 if xi>0 else 0
    def density(y):
        y2 = -1j*y*y
        ratio = 1 if xi == 0 else y2/(y2+xi*xi)
        return ratio*np.exp(-t*y*y)/(1+y2)**2
    val, err = quad_vec(density, 0, np.inf, epsabs=1e-13, epsrel=2e-13)
    assert err < 2e-11
    return atom + 4*(1-xi)**2/np.pi*np.exp(-1j*(np.pi/4+t*xi**2))*val

if __name__ == '__main__':
    plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':10,
                         'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    t=np.geomspace(.01,200,520)
    fig,ax=plt.subplots(figsize=(6.05,2.83),layout='constrained')
    for xi,clr,ls in [(0.5,'#923A18','-'),(0,'#18314C','--'),(-.5,'#006860','-.')]:
        y=np.abs(amplitude(np.r_[0,t,1e6],xi))**2
        assert abs(y[0]-1)<1e-12 and np.max(y)<=1+1e-12
        pref,power={.5:(64/81,0),0:(4/np.pi,1),-.5:(81/np.pi,3)}[xi]
        assert abs(y[-1]*1e6**power/pref-1)<1e-5
        ax.loglog(t,y[1:-1],lw=1.5,color=clr,ls=ls)
        print(xi, 't=0',y[0],'large-time ratio',y[-1]*1e6**power/pref)
    for y,clr,label in [(.29,'#923A18',r'$\xi=1/2$'),(.045,'#18314C',r'$\xi=0$'),(.0015,'#006860',r'$\xi=-1/2$')]:
        ax.text(93,y,label,ha='center',color=clr,fontsize=11)
    ax.set(xlim=(.01,200),ylim=(1e-6,1.65),xlabel=r'Scaled time $t$',ylabel=r'Return probability $|L_\xi(t)|^2$')
    ax.yaxis.set_major_locator(LogLocator(base=10,numticks=8))
    ax.grid(True,which='major',axis='y',color='#dde1e3',lw=.5)
    ax.tick_params(which='both',direction='out',color='.4')
    ax.set_axisbelow(True)
    fig.savefig(Path(__file__).with_name('return.pdf'),metadata={'CreationDate':None})
