import os
for _k in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS'):os.environ.setdefault(_k,'1')
import warnings;warnings.filterwarnings('ignore')
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
import os
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SECT=['s0019','s0059','s0073']; N=195
GM=0.01720209895**2; EPS=np.radians(23.4392911)
def unit(ra,dec):
    ra,dec=np.radians(ra),np.radians(dec)
    return np.stack([np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)],-1)
def radec(u):
    u=u/np.linalg.norm(u,axis=-1,keepdims=True)
    return np.degrees(np.arctan2(u[...,1],u[...,0]))%360,np.degrees(np.arcsin(u[...,2]))
def poly(x,y):
    return np.stack([np.ones_like(x),x,y,x*x,x*y,y*y,x**3,x*x*y,x*y*y,y**3],-1)
class Geo:
    """拼接图坐标 <-> 天球：由四个小块线性 WCS 拟合三次多项式"""
    def __init__(s,sec):
        X=[];Y=[];R=[];D=[]
        with fits.open(f'{ROOT}/data/{sec}_wcs.fits') as h:
            for k in range(1,5):
                w=WCS(h[k].header,naxis=2);x0,y0=h[k].header['X0'],h[k].header['Y0']
                gx,gy=np.meshgrid(np.arange(8,92,6.),np.arange(8,92,6.))
                r,d=w.all_pix2world(gx.ravel(),gy.ravel(),0)
                X.append(gx.ravel()+x0);Y.append(gy.ravel()+y0);R.append(r);D.append(d)
        X,Y,R,D=map(np.concatenate,(X,Y,R,D))
        s.u0=unit(R,D).mean(0);s.u0/=np.linalg.norm(s.u0)
        s.e=np.cross([0,0,1],s.u0);s.e/=np.linalg.norm(s.e);s.n=np.cross(s.u0,s.e)
        a,b=s.tan(unit(R,D));u,v=(X-97)/100,(Y-97)/100
        P=poly(u,v);s.cf=np.linalg.lstsq(P,np.c_[a,b],rcond=None)[0]
        s.sc=0.01
        P2=poly(a/s.sc,b/s.sc);s.ci=np.linalg.lstsq(P2,np.c_[X,Y],rcond=None)[0]
        x,y=s.toxy(unit(R,D));s.rms=(np.std(x-X),np.std(y-Y),np.abs(x-X).max(),np.abs(y-Y).max())
        # refine inverse on a wide consistent grid from forward poly
        gx,gy=np.meshgrid(np.arange(-80,276,8.),np.arange(-80,276,8.));gx,gy=gx.ravel(),gy.ravel()
        t=poly((gx-97)/100,(gy-97)/100)@s.cf
        s.ci=np.linalg.lstsq(poly(t[:,0]/s.sc,t[:,1]/s.sc),np.c_[gx,gy],rcond=None)[0]
    def tan(s,u):
        w=u@s.u0;return u@s.e/w,u@s.n/w
    def toxy(s,u):
        a,b=s.tan(u);r=poly(a/s.sc,b/s.sc)@s.ci;return r[...,0],r[...,1]
    def tou(s,x,y):
        x,y=np.asarray(x,float),np.asarray(y,float)
        t=poly((x-97)/100,(y-97)/100)@s.cf
        u=s.u0+t[...,:1]*s.e+t[...,1:]*s.n;return u/np.linalg.norm(u,axis=-1,keepdims=True)
def load(sec):
    d=np.load(f'{ROOT}/data/{sec}.npz');return {k:d[k] for k in d.files}
def stars(sec,geo,tyr):
    g=Table.read(f'{ROOT}/data/{sec}_gaia.fits')
    f=lambda k:np.ma.filled(np.ma.masked_invalid(np.ma.asarray(g[k]).astype(float)),np.nan)
    G,B,R=f('phot_g_mean_mag'),f('phot_bp_mean_mag'),f('phot_rp_mean_mag');c=B-R
    T=G-0.00522555*c**3+0.0891337*c**2-0.633923*c+0.0324473
    T=np.where(np.isfinite(T)&(c>-1)&(c<6),T,G-0.43)
    dt=tyr-2016.0;dec=f('dec');pr,pd=np.nan_to_num(f('pmra')),np.nan_to_num(f('pmdec'))
    ra=f('ra')+pr*dt/3.6e6/np.cos(np.radians(dec));dec=dec+pd*dt/3.6e6
    x,y=geo.toxy(unit(ra,dec));k=np.isfinite(T)&(x>-9)&(x<N+9)&(y>-9)&(y<N+9)
    return x[k],y[k],T[k]
