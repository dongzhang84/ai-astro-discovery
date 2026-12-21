# inject bound outer solar system objects into raw pixels; 40 per sector-run
import numpy as np
from common import *; from orbit import *
PSF={'s0019':(.513,1.29,.429),'s0059':(.579,1.343,.427),'s0073':(.529,1.241,.422)}; ZP={'s0019':20.578,'s0059':20.555,'s0073':20.543}
OFF=[(.0,.09),(.0,-.09),(.12,-.17),(-.12,-.17),(.12,.17),(-.12,.17),(0,-.26),(.08,-.35)]
def add(s,d,seed):
    rng=np.random.default_rng(seed*100+int(s[1:])); F=d['flux'].astype(np.float32); t=d['jd_tdb']; xb=d['tess_xyz_au']; g=Geo(s); tm=(t[0]+t[-1])/2; xm=np.array([np.interp(tm,t,xb[:,k]) for k in range(3)]); a,b,f=PSF[s]; rows=[]
    ds=[(24,45),(45,100),(100,300)]
    for k in range(40 if seed<100 else 0):
        lo,hi=ds[k%3]; dist=np.exp(rng.uniform(np.log(lo),np.log(hi))); T=rng.uniform(20.6,22.6) if seed==1 else rng.uniform(19.8,21.9); x0,y0=rng.uniform(8,187,2)
        ra,de=g.pix2sky(x0,y0); r=xm+unit(ra,de)*dist; R=np.linalg.norm(r)
        sp=np.sqrt(GM/R)*rng.uniform(.7,1.2); th=rng.uniform(0,2*np.pi); n=r/R; e=np.cross([0,0,1],n); e/=np.linalg.norm(e); v=sp*(np.cos(th)*e+np.sin(th)*np.cross(n,e))
        X=prop(r,v,t-tm)-xb; x,y=g.vec2pix(X); fl=10**(-.4*(T-ZP[s]))
        for i in range(len(t)):
            xi,yi=int(round(x[i])),int(round(y[i])); y1,y2,x1,x2=max(0,yi-5),min(195,yi+6),max(0,xi-5),min(195,xi+6)
            if y1>=y2 or x1>=x2: continue
            yy,xx=np.mgrid[y1:y2,x1:x2]; q=(xx-x[i])**2+(yy-y[i])**2; F[i,y1:y2,x1:x2]+=fl*((1-f)*np.exp(-q/2/a**2)/(2*np.pi*a*a)+f*np.exp(-q/2/b**2)/(2*np.pi*b*b))
        t0=tm; j=np.abs(t-t0)<13; c=np.polyfit(t-t0,x,1);cy=np.polyfit(t-t0,y,1); rows.append((dist,T,np.interp(t0,t,x),np.interp(t0,t,y),c[0],cy[0],np.mean((x>0)&(x<194)&(y>0)&(y<194))))
    if seed>=100:   # copies of main candidate orbit, shifted on the sky
        p0=np.load('work/joint_best.npz')['p0']
        for (da,dd) in OFF:
            p=p0.copy(); p[0]+=da; p[1]+=dd; X=topo(p,t,xb); x,y=g.vec2pix(X); fl=10**(-.4*(20.3-ZP[s]))
            for i in range(len(t)):
                xi,yi=int(round(x[i])),int(round(y[i])); y1,y2,x1,x2=max(0,yi-5),min(195,yi+6),max(0,xi-5),min(195,xi+6)
                if y1>=y2 or x1>=x2: continue
                yy,xx=np.mgrid[y1:y2,x1:x2]; q=(xx-x[i])**2+(yy-y[i])**2; F[i,y1:y2,x1:x2]+=fl*((1-f)*np.exp(-q/2/a**2)/(2*np.pi*a*a)+f*np.exp(-q/2/b**2)/(2*np.pi*b*b))
        return F
    np.save(f'work/inj_{s}_{seed}.npy',np.array(rows)); return F
