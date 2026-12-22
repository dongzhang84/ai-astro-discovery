import sys,os; os.environ.setdefault('OPENBLAS_NUM_THREADS','2'); os.environ.setdefault('VECLIB_MAXIMUM_THREADS','2')
sys.path.insert(0,'src'); import numpy as np
from orbit import *
from astropy.coordinates import EarthLocation,get_body_barycentric,ICRS
from astropy.time import Time
from astropy.utils import iers; iers.conf.auto_download=False
import astropy.units as U
LOC=EarthLocation.from_geodetic(-156.2559*U.deg,20.7075*U.deg,3067*U.m)  # F51
def obs(mjd_utc):
    t=Time(np.atleast_1d(mjd_utc),format='mjd',scale='utc',location=LOC)
    e=get_body_barycentric('earth',t).xyz.to_value('au').T; g=LOC.get_gcrs_posvel(t)[0].xyz.to_value('au').T
    return t.tdb.jd,e+g
def rd(X): return np.degrees(np.arctan2(X[...,1],X[...,0]))%360,np.degrees(np.arctan2(X[...,2],np.hypot(X[...,0],X[...,1])))
def pred(ps,mjd):
    t,xb=obs(mjd); return np.array([rd(topo(p,t,xb)) for p in ps])  # n,2,nt
if __name__=='__main__':
    ch=np.load('work/chain_v2.npy'); print(ch.shape); print(ch.mean(0),ch.std(0))
    ps=ch[::max(1,len(ch)//400),:6]
    m=np.arange(54900,57250,90.); P=pred(ps,m)
    for k,x in enumerate(m):
        a,d=P[:,0,k],P[:,1,k]; X=np.stack([(a-a.mean())*np.cos(np.radians(d.mean())),d-d.mean()])*3600; w,V=np.linalg.eigh(np.cov(X))
        print(x,Time(x,format='mjd').iso[:10],'%.4f %.4f'%(a.mean(),d.mean()),'sig" %.1f x %.1f PA %.0f'%(w[1]**.5,w[0]**.5,np.degrees(np.arctan2(V[0,1],V[1,1]))%180))
