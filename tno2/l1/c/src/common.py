import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import warnings; warnings.filterwarnings('ignore')
SECT=['s0019','s0059','s0073']
def polyterms(u,v,n=3): return np.stack([u**i*v**j for i in range(n+1) for j in range(n+1-i)],-1)
class Geo:
    """global smooth mapping mosaic x,y <-> tangent plane (deg) about field centre"""
    def __init__(s,sec):
        h=fits.open(f'data/{sec}_wcs.fits'); X=[];Y=[];S=[]
        g=np.arange(0,97,8.)
        for e in h[1:]:
            w=WCS(e.header); a,b=np.meshgrid(g,g); ra,de=w.all_pix2world(a.ravel(),b.ravel(),0)
            X+=list(a.ravel()+e.header['X0']);Y+=list(b.ravel()+e.header['Y0']);S+=list(zip(ra,de))
        X=np.array(X);Y=np.array(Y);S=np.array(S)
        s.ra0,s.de0=S.mean(0); xi,et=s.tan(S[:,0],S[:,1])
        A=polyterms(X/100-1,Y/100-1); s.cf=np.linalg.lstsq(A,np.stack([xi,et],1),rcond=None)[0]
        B=polyterms(xi,et); s.ci=np.linalg.lstsq(B,np.stack([X,Y],1),rcond=None)[0]
        s.rms=np.sqrt(np.mean((B@s.ci-np.stack([X,Y],1))**2,0))
    def tan(s,ra,de):
        r=np.radians(np.asarray(ra)-s.ra0);d=np.radians(de);d0=np.radians(s.de0)
        c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(r)
        return np.degrees(np.cos(d)*np.sin(r)/c),np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(r))/c)
    def sky2pix(s,ra,de):
        xi,et=s.tan(ra,de); p=polyterms(xi,et)@s.ci; return p[...,0],p[...,1]
    def pix2sky(s,x,y):
        q=polyterms(np.asarray(x)/100-1,np.asarray(y)/100-1)@s.cf; xi=np.radians(q[...,0]);et=np.radians(q[...,1]);d0=np.radians(s.de0)
        den=np.cos(d0)-et*np.sin(d0)
        ra=s.ra0+np.degrees(np.arctan2(xi,den)); de=np.degrees(np.arctan2(np.sin(d0)+et*np.cos(d0),np.hypot(xi,den))); return ra,de
    def vec2pix(s,v):
        v=np.asarray(v); return s.sky2pix(np.degrees(np.arctan2(v[...,1],v[...,0]))%360,np.degrees(np.arctan2(v[...,2],np.hypot(v[...,0],v[...,1]))))
def unit(ra,de):
    r=np.radians(ra);d=np.radians(de); return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],-1)
