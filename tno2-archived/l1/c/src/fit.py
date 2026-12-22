# per-sector refinement of the main candidate + sanity checks
import numpy as np, numba as nb, json
from common import *
from search import PSF, shape
from scipy.optimize import minimize
from astropy.time import Time
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
@nb.njit(fastmath=True)
def nw(R,iv,x,y,a,b,f,h=4):
    n=len(x);N=np.zeros(n);W=np.zeros(n)
    for i in range(n):
        xi=int(round(x[i]));yi=int(round(y[i]))
        for r in range(max(0,yi-h),min(195,yi+h+1)):
            for c in range(max(0,xi-h),min(195,xi+h+1)):
                q=(c-x[i])**2+(r-y[i])**2; p=(1-f)*np.exp(-q/2/a**2)/(2*np.pi*a*a)+f*np.exp(-q/2/b**2)/(2*np.pi*b*b)
                N[i]+=p*R[i,r,c]*iv[i,r,c];W[i]+=p*p*iv[i,r,c]
    return N,W
def data(s,name='slow',seed=0):
    z=np.load(f'work/v2_{s}_{seed}_{name}.npz'); var=(z['fs'][:,None,None]*z['rel']*np.maximum(z['red'],1))**2
    iv=np.where(z['bad'],0,1/var); iv[:,z['M']>4000]=0
    return z['R'].astype(np.float64),iv,z['t'],z['xyz'],z['M']
ZP={'s0019':20.578,'s0059':20.555,'s0073':20.543}
SEED={'s0019':(109.5,157.5,-2.62,-.03),'s0059':(114.5,147.,-2.69,-.03),'s0073':(70.,80.5,-2.69,-.1)}
if __name__=='__main__':
    fig,ax=plt.subplots(3,4,figsize=(18,13))
    for k,s in enumerate(SECT):
        R,iv,t,xb,M=data(s); g=Geo(s); t0=round((t[0]+t[-1])/2,2); tt=t-t0; best=None
        for d in (57,):
            x,y=shape(g,t,xb,d,t0); a=(tt@x)/(tt@tt);b=(tt@y)/(tt@tt); dx=x-a*tt;dy=y-b*tt
            def f(p,full=False):
                N,W=nw(R,iv,p[0]+p[2]*tt+dx,p[1]+p[3]*tt+dy,*PSF[s]); return (N,W) if full else -N.sum()/np.sqrt(W.sum())
            r=minimize(f,SEED[s],method='Nelder-Mead',options=dict(initial_simplex=np.array(SEED[s])+np.vstack([np.zeros(4),np.diag([.5,.5,.07,.07])]),xatol=.002,fatol=1e-4))
            print(s,'d',d,'raw S %.2f'%-r.fun,r.x.round(3),'v_par',round(a,3),round(b,3))
            if best is None or r.fun<best[0].fun: best=(r,d,f,dx,dy)
        r,d,f,dx,dy=best; N,W=f(r.x,True); F=N.sum()/W.sum(); print('  flux %.3f +- %.3f  T=%.2f  ra,dec@t0'%(F,W.sum()**-.5,ZP[s]-2.5*np.log10(F)),g.pix2sky(r.x[0],r.x[1]),'t0',t0)
        q=np.array_split(np.arange(len(t)),6); q=[i[W[i]>0] for i in q]; fl=[N[i].sum()/W[i].sum() for i in q]; er=[W[i].sum()**-.5 for i in q]; print('  six time chunks S/N',(np.array(fl)/er).round(1),'flux',np.round(fl,2))
        ps=r.x; xx=ps[0]+ps[2]*tt+dx; yy=ps[1]+ps[3]*tt+dy
        for j,(ii,ti) in enumerate(((slice(None),'all'),(tt<0,'first half'),(tt>=0,'second half'))):
            st=np.zeros((25,25))
            for a in range(25):
                for b in range(25):
                    N2,W2=nw(R[ii],iv[ii],xx[ii]+(b-12)*.6,yy[ii]+(a-12)*.6,*PSF[s],3); st[a,b]=N2.sum()/np.sqrt(W2.sum())
            ax[k,j].imshow(st,origin='lower',extent=[-7.5,7.5]*2,vmin=-4,vmax=11); ax[k,j].set_title(f'{s} {ti} max {st.max():.1f}')
        ax[k,3].errorbar([tt[i].mean() for i in q],fl,er,fmt='o'); ax[k,3].axhline(F); ax[k,3].axhline(0,c='k')
    plt.savefig('work/fit.png',dpi=50)
