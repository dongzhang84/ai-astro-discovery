# fit PSF width + zero point + astrometric offset with Gaia stars, faint-pixel model
import numpy as np
from common import *
from astropy.table import Table
from scipy.optimize import minimize
import numba as nb
from scipy.special import erf
@nb.njit(fastmath=True)
def render(x,y,f,s1,s2,fr,n=195):
    I=np.zeros((n,n))
    for k in range(len(x)):
        r=7 if f[k]>100 else 4
        xi=int(round(x[k]));yi=int(round(y[k]))
        for i in range(max(0,yi-r),min(n,yi+r+1)):
            for j in range(max(0,xi-r),min(n,xi+r+1)):
                r2=(i-y[k])**2+(j-x[k])**2
                I[i,j]+=f[k]*((1-fr)*np.exp(-r2/2/s1**2)/(2*np.pi*s1**2)+fr*np.exp(-r2/2/s2**2)/(2*np.pi*s2**2))
    return I
for s in SECT:
    M=np.median(np.load(f'data/{s}.npz')['flux'],0).astype(float); g=Geo(s); T=Table.read(f'data/{s}_gaia.fits')
    G=np.array(T['phot_g_mean_mag']); c=(T['phot_bp_mean_mag']-T['phot_rp_mean_mag']).filled(np.nan); c=np.where(np.isfinite(c),c,1.2)
    Tm=G-0.00522555*c**3+0.0891337*c**2-0.633923*c+0.0324473
    yr={'s0019':3.9,'s0059':6.9,'s0073':7.95}[s]
    ra=np.array(T['ra'])+T['pmra'].filled(0)/3.6e6*yr/np.cos(np.radians(T['dec']));de=np.array(T['dec'])+T['pmdec'].filled(0)/3.6e6*yr
    x,y=g.sky2pix(ra,de); k=(x>-6)&(x<201)&(y>-6)&(y<201)&np.isfinite(Tm)&(Tm>9.5); x,y,Tm=x[k],y[k],Tm[k]
    f=10**(-.4*(Tm-20.44)); m=(M<1500); m[:6]=0;m[-6:]=0;m[:,:6]=0;m[:,-6:]=0
    if s=='s0019': m[70:110,:35]=0
    def cost(p,full=False):
        I=render(x+p[0],y+p[1],f,p[2],p[3],p[4]); A=np.stack([I[m],np.ones(m.sum())],1); w=1/np.maximum(M[m],200)**1.0
        co=np.linalg.lstsq(A*w[:,None],M[m]*w,rcond=None)[0]; r=(M[m]-A@co)*w; v=np.mean(np.minimum(np.abs(r),.2)); return (v,co) if full else v
    r=minimize(cost,[0,0,.8,1.8,.2],method='Nelder-Mead',options=dict(maxiter=250,xatol=.005,fatol=1e-6))
    v,co=cost(r.x,True); print(s,'dx dy s1 s2 frac',r.x.round(3),'resid',v,'scale,bg',co,'ZP',20.44+2.5*np.log10(co[0]),flush=True)
