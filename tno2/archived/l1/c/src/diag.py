import numpy as np
from common import *; from orbit import *; import inject, joint
from fit import nw,data,PSF,ZP
s='s0073'; R0,iv0,t0,xb,M=data(s); R1,iv1,t1,_,_=data(s+'i1'); g=Geo(s); dR=R1-R0
d=np.load(f'data/{s}.npz'); tr=np.load(f'work/inj_{s}_1.npy'); tf=d['jd_tdb']
# rebuild the truth tracks by replaying the RNG of inject.add
Q=[]; op=inject.prop
def cap(r,v,dt): X=op(r,v,dt); Q.append(X); return X
inject.prop=cap; F0=d['flux'].astype(np.float32); F1=inject.add(s,d,1); good=np.load(f'work/{s}_fast.npz')['good']
dF=(F1-F0)[good].astype(float)
print('T dist | input flux, S/N at truth in R1, flux in R1, flux in dR, flux in raw dF')
for k in range(0,40):
    if tr[k,1]>21.6: continue
    x,y=g.vec2pix(Q[k]-d['tess_xyz_au']); x=x[good];y=y[good]; o=[]
    for A in (R1,dR,dF): N,W=nw(A,iv1,np.clip(x,-50,250),np.clip(y,-50,250),*PSF[s],3); o.append((N.sum()/W.sum(),N.sum()/W.sum()**.5))
    print('%.2f %6.1f | %.3f S %.1f %.3f %.3f %.3f'%(tr[k,1],tr[k,0],10**(-.4*(tr[k,1]-ZP[s])),o[0][1],o[0][0],o[1][0],o[2][0]),'v',tr[k,4:6].round(2))
p=np.load('work/joint_best.npz')['p0']; x,y=g.vec2pix(topo(p,t0,xb))
for nm,A,iv in (('orig',R0,iv0),('inj run',R1,iv1)): N,W=nw(A,iv,x,y,*PSF[s],3); print('main cand',nm,N.sum()/W.sum(),N.sum()/W.sum()**.5)
