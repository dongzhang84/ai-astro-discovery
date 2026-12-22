# are the d>200 au peaks stationary variable stars?
import numpy as np; from common import *; from fit import nw,data,PSF; from astropy.table import Table
for s in SECT:
    R,iv,t,xb,M=data(s); g=Geo(s); T=Table.read(f'data/{s}_gaia.fits'); gx,gy=g.sky2pix(np.array(T['ra']),np.array(T['dec'])); G=np.array(T['phot_g_mean_mag']); c=np.load(f'work/cand2_{s}_real_0.npy'); c=c[(c[:,0]==6)&(c[:,1]>5.5)]
    for r in c:
        tt=t-r[6]; o=[]
        for v in (0,-.17,-.35,-.6): N,W=nw(R,iv,r[2]+v*tt,r[3]+0*tt,*PSF[s],3); o.append(N.sum()/max(W.sum(),1e-9)**.5)
        x=r[2]+r[4]*tt; N,W=nw(R,iv,x,r[3]+r[5]*tt,*PSF[s],3); q=np.array_split(np.arange(len(t)),6); k=np.hypot(gx-r[2],gy-r[3])<1.6; j=np.where(k)[0][np.argsort(G[k])][:1] if k.any() else []
        a=g.pix2sky(r[2],r[3]); print(s,r[1:6].round(2),'chunks',[round(N[i].sum()/max(W[i].sum(),1e-9)**.5,1) for i in q],'brightest Gaia<1.6px',G[j].round(1),'pixel %.0f'%M[int(np.clip(r[3],0,194)),int(np.clip(r[2],0,194))],'radec %.3f %.3f'%(a[0],a[1]))
