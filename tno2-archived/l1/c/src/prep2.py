# revised prep: background once; variants of nuisance basis. prep2.py sector seed(0=none) test | save knot npc
import sys,numpy as np,time
from scipy.ndimage import median_filter,map_coordinates
from scipy.interpolate import BSpline
from common import *
def bgsub(s,seed):
    d=np.load(f'data/{s}.npz'); t=d['jd_tdb']
    if seed: from inject import add; F=add(s,d,seed)
    else: F=d['flux'].astype(np.float32)
    M=np.median(F,0); D=F-M; bright=M>np.percentile(M,75); box=13;n=15; q=(np.arange(195)-6)/box; co=np.meshgrid(q,q,indexing='ij'); bg=np.zeros(len(t))
    C=np.where(bright,np.nan,D).reshape(len(t),n,box,n,box).transpose(0,1,3,2,4).reshape(len(t),n,n,-1); C=np.nanmedian(C,-1)
    for i in range(len(t)):
        c=.5*median_filter(C[i],3)+.5*C[i]; b=map_coordinates(c,co,order=1,mode='nearest'); bg[i]=np.median(b); D[i]-=b
    fa=M<np.percentile(M,60); good=bg<np.percentile(bg,20)+60
    # frame noise from cadence-to-cadence differences (not contaminated by slow star residuals)
    dd=D[:,fa]; fs=1.4826*np.median(np.abs(dd[1:]-dd[:-1]),1)/2**.5; fs=np.maximum(np.r_[fs,fs[-1]],np.r_[fs[0],fs])
    return D[good],t[good],fs[good],bg[good],M,good,d['tess_xyz_au'][good]
def basis(D,t,bg,M,knot):
    nT=len(t); gy,gx=np.gradient(M); m=(M<5000)&(M>np.percentile(M,60)); w=1/np.sqrt(M[m]); yy,xx=np.mgrid[:195,:195]/97.-1
    A=np.stack([gx[m],gy[m],gx[m]*xx[m],gx[m]*yy[m],gy[m]*xx[m],gy[m]*yy[m],M[m],M[m]*0+1],1); c=np.linalg.lstsq(A*w[:,None],(D[:,m]*w).T,rcond=None)[0].T
    n1=lambda v:(v-v.mean())/v.std(); B=[np.ones(nT)]+[n1(v) for v in c[:,:7].T]+[n1(bg)]+[n1(c[:,a]*c[:,b]) for a,b in ((0,0),(1,1),(0,1))]; orb=np.r_[0,np.cumsum(np.diff(t)>1)]
    for o in range(orb.max()+1):
        k=orb==o
        if k.sum()<30: continue
        if knot:
            a,b=t[k][0],t[k][-1]; n=max(1,int(round((b-a)/knot))); kn=np.r_[[a]*3,np.linspace(a,b,n+1),[b]*3]; Q=np.zeros((nT,n+3)); Q[k]=BSpline.design_matrix(np.clip(t[k],a,b),kn,3).toarray(); B+=list(Q.T)
        elif o: B.append(k*1.)
    return np.array(B).T
def fit(D,B,fs,nit=3):
    P=(D/fs[:,None,None]).reshape(len(fs),-1).astype(np.float32); u,sv,_=np.linalg.svd(B/fs[:,None],full_matrices=False); U=u[:,sv>1e-6*sv[0]].astype(np.float32); Y=P
    for _ in range(nit): mod=U@(U.T@Y); R=P-mod; sd=1.4826*np.median(np.abs(R),0); bad=np.abs(R)>5*sd; Y=np.where(bad,mod,P)
    return R,bad,U
def variant(D,t,fs,bg,M,knot,npc):
    R,bad,U=fit(D,basis(D,t,bg,M,knot),fs)
    if npc:
        Z=np.clip(R[:,M.ravel()>np.percentile(M,70)],-5,5); u=np.linalg.svd(Z/Z.std(0),full_matrices=False)[0]; R,bad,U=fit(D,np.column_stack([basis(D,t,bg,M,knot),u[:,:npc]*np.sqrt(len(t))*fs[:,None]]),fs)
    rel=1.4826*np.median(np.abs(R),0); k=len(t)//4; Zc=np.where(bad,0,R)[:4*k].reshape(k,4,-1).mean(1); red=np.maximum(Zc.std(0)*2/rel,1)
    # daily-scale correlated noise too
    k=len(t)//24; Zd=np.where(bad,0,R)[:24*k].reshape(k,24,-1).mean(1); redd=np.maximum(Zd.std(0)*24**.5/rel,1)
    sh=D.shape; return (R*fs[:,None]).reshape(sh),bad.reshape(sh),rel.reshape(195,195),red.reshape(195,195),redd.reshape(195,195)
if __name__=='__main__':
    s,seed,mode=sys.argv[1],int(sys.argv[2]),sys.argv[3]
    if mode=='test':
        import inject; from orbit import *; from fit import nw,PSF,ZP
        Q=[];op=inject.prop
        def cap(r,v,dt): X=op(r,v,dt);Q.append(X);return X
        inject.prop=cap
    q0=time.time(); D,t,fs,bg,M,good,xb=bgsub(s,seed); print(s,'bg done %.0fs'%(time.time()-q0),len(t),flush=True)
    if mode=='save':
        for nm,knot,npc,pw in (('fast',6,4,1),('slow',0,4,2)):
            R,bad,rel,red,redd=variant(D,t,fs,bg,M,knot,npc); np.savez(f"work/v2_{s}_{seed}_{nm}.npz",R=R.astype(np.float32),bad=bad,t=t,fs=fs,rel=rel,red=redd**pw,M=M,good=good,xyz=xb,bg=bg); print('saved',nm,np.percentile(redd,[5,50,95]).round(2),flush=True)
        sys.exit()
    tr=np.load(f'work/inj_{s}_{seed}.npy'); g=Geo(s); XY=[g.vec2pix(X[good]-xb) for X in Q]; rng=np.random.default_rng(5)
    for knot,npc in ((3,8),(6,4),(0,8),(0,4),(0,0)):
        R,bad,rel,red,redd=variant(D,t,fs,bg,M,knot,npc)
        for wn,extra in (('2h',red),('1d',redd),('1d^2',redd**2)):
            var=(fs[:,None,None]*rel*extra)**2; iv=np.where(bad,0,1/var); iv[:,M>4000]=0; o=[]
            for k,(x,y) in enumerate(XY):
                if tr[k,1]>22 or tr[k,6]<.6: continue
                sc=[]
                for j in range(21):
                    ox,oy=(0,0) if j==0 else rng.uniform(6,45,2)*rng.choice([-1,1],2); N,W=nw(R.astype(float),iv,np.clip(x+ox,-50,250),np.clip(y+oy,-50,250),*PSF[s],3); sc.append((N.sum()/max(W.sum(),1e-9)**.5,N.sum()/max(W.sum(),1e-9)))
                sc=np.array(sc); o.append((tr[k,0],sc[0,0],1.4826*np.median(np.abs(sc[1:,0])),sc[0,1]/10**(-.4*(tr[k,1]-ZP[s])),10**(.4*(tr[k,1]-21))))
            o=np.array(o); nn=np.median(o[:,2]); z=o[:,1]/nn*o[:,4]
            print(s,'knot',knot,'npc',npc,wn,'norm %.2f'%nn,'| S scaled to T=21: 24-45 %.1f, 45-100 %.1f, >100 %.1f'%tuple(np.median(z[k]) for k in (o[:,0]<45,(o[:,0]>45)&(o[:,0]<100),o[:,0]>100)),'| throughput',[round(np.median(o[k,3]),2) for k in (o[:,0]<45,(o[:,0]>45)&(o[:,0]<100),o[:,0]>100)],flush=True)
