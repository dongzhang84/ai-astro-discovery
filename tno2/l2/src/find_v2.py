"""[v2, post-hoc fix for Codex review item 2: positions from the N-body propagator (nbody.predN) instead of the f,g series]
non-stationary PS1 detections in the predicted corridor, then link them along posterior orbits; shifted tracks as control"""
from nbody import *; import glob
from scipy.spatial import cKDTree
def load():
    A=[]
    for f in glob.glob('work2/det/*.csv'):
        if os.path.getsize(f)<300: continue
        A.append(np.genfromtxt(f,delimiter=',',skip_header=1,usecols=(1,2,3,4,5,6,7,8,9,10),dtype=float,invalid_raise=False))
    A=np.concatenate(A); _,i=np.unique(np.round(np.stack([A[:,1]*36e3,A[:,2]*36e3,A[:,5]*1e4],1)),axis=0,return_index=True); return A[i]
# cols: 0 detectID 1 ra 2 dec 3 raErr 4 decErr 5 mjd 6 filt 7 flux 8 ferr 9 qf
MAG={1:(20,22.5),2:(19.5,21.7),3:(19.3,21.5),4:(19.3,21.5),5:(19,21.5)}
def prep():
    A=load(); print('detections',len(A)); cd=np.cos(np.radians(38.5)); xy=np.stack([A[:,1]*cd,A[:,2]],1)*3600; T=cKDTree(xy)
    with np.errstate(all='ignore'): mag=-2.5*np.log10(A[:,7])+8.90
    okm=np.zeros(len(A),bool)
    for f,(a,b) in MAG.items(): okm|=(A[:,6]==f)&(mag>a)&(mag<b)
    # stationary = any detection on another night within 1"
    c=np.where(okm)[0]; st=np.zeros(len(c),bool)
    for s in range(0,len(c),200000):
        nb=T.query_ball_point(xy[c[s:s+200000]],1.0,workers=8)
        for k,l in enumerate(nb): st[s+k]=(np.abs(A[l,5]-A[c[s+k],5])>.5).any()
    B=np.c_[A[c],mag[c]][~st]; print('mag ok',len(c),'non-stationary',len(B)); np.save('work2/ns.npy',B); return B
if __name__=='__main__':
    B=np.load('work2/ns.npy')   # same non-stationary list as the first pass
    ch=np.load('work/chain_v2.npy')[:,:6]; rng=np.random.default_rng(1); p0=ch.mean(0); C=np.cov(ch.T)
    ps=ch[rng.choice(len(ch),400,False)]
    ut,iu=np.unique(np.round(B[:,5],4),return_inverse=True); _ob=obs(ut); P=np.array([predN(q,None,_ob) for q in ps]); cd=np.cos(np.radians(38.5))
    a=P[:,0].mean(0); d=P[:,1].mean(0)
    # linear response of position (arcsec) to orbit parameters: P ~ m + J z, z whitened
    L=np.linalg.cholesky(C); Z=np.linalg.solve(L,(ps-p0).T).T; G=np.c_[np.ones(len(ps)),Z]
    X=np.concatenate([(P[:,0]-a)*cd*3600,(P[:,1]-d)*3600],1); K=np.linalg.lstsq(G,X,rcond=None)[0]; print('linear resid max "',np.abs(G@K-X).max())
    n=len(ut); Jx=K[1:,:n].T; Jy=K[1:,n:].T
    def cand(dx,dy):
        x=(B[:,1]-a[iu])*cd*3600-dx-K[0,:n][iu]; y=(B[:,2]-d[iu])*3600-dy-K[0,n:][iu]; Jxx=Jx[iu];Jyy=Jy[iu]
        cxx=(Jxx**2).sum(1);cyy=(Jyy**2).sum(1);cxy=(Jxx*Jyy).sum(1); th=.5*np.arctan2(2*cxy,cxx-cyy); u=x*np.cos(th)+y*np.sin(th); v=-x*np.sin(th)+y*np.cos(th)
        su=np.sqrt(cxx*np.cos(th)**2+cyy*np.sin(th)**2+2*cxy*np.sin(th)*np.cos(th)); sv=np.sqrt(np.maximum(cxx+cyy-su**2,0))
        k=np.where((abs(u)<4.5*su)&(abs(v)<4.5*sv+3))[0]; return k,x[k],y[k],u[k],v[k],su[k]
    def link(k,x,y,top=False):
        """seed = every detection (and pair); Bayesian linear update of z (prior N(0,I) plus 1" TESS systematic is inside prior), collect matches"""
        best=(0,0,None)
        if len(k)==0: return best
        J=np.stack([Jx[iu[k]],Jy[iu[k]]],1); xy=np.stack([x,y],1); s2=np.maximum(.15,np.hypot(B[k,3],B[k,4])/2**.5)**2; night=np.floor(B[k,5])
        def fit(ix):
            H=np.eye(6);b=np.zeros(6)
            for i in ix: H=H+J[i].T@J[i]/s2[i]; b=b+J[i].T@xy[i]/s2[i]
            z=np.linalg.solve(H,b); return z
        for i in range(len(k)):
            for j in range(i,len(k)):
                if j>i and night[i]==night[j]: continue
                ix=[i,j] if j>i else [i]; z=fit(ix)
                if z@z>25: continue
                for _ in range(4):
                    r=xy-J@z; m=np.where(np.hypot(*r.T)<np.maximum(.5,3*s2**.5))[0]
                    if set(m)==set(ix) or len(m)==0: break
                    ix=list(m); z=fit(ix)
                r=xy-J@z; m=np.where(np.hypot(*r.T)<np.maximum(.5,3*s2**.5))[0]
                if z@z>25: continue
                q=(len(set(night[m])),len(m))
                if q>best[:2]: best=(*q,(k[m],z,r[m]))
        return best
    k,x,y,u,v,su=cand(0,0); print('TRUE track: corridor candidates',len(k)); b=link(k,x,y); print('best: nights %d detections %d'%b[:2])
    if b[2]:
        kk,z,r=b[2]; print('z',z.round(2),'maha2 %.1f'%(z@z))
        for i,rr in zip(kk,r): print('mjd %.5f f%d %.6f %.6f mag %.2f+-%.2f qf %.2f resid %.2f %.2f'%(B[i,5],B[i,6],B[i,1],B[i,2],B[i,10],1.0857*B[i,8]/B[i,7],B[i,9],*rr))
        np.savez('work2/best_v2.npz',rows=B[kk],z=z)
    res=[]
    for dy in (-160,-120,-80,-40,40,80,120,160):
        for dx in np.arange(-180,181,30):

            c=cand(dx,dy); q=link(*c[:3]); res.append((dx,dy,len(c[0]),q[0],q[1]))
    res=np.array(res); print('CONTROL n',len(res),'cands mean %.1f'%res[:,2].mean()); import collections; print('nights hist',sorted(collections.Counter(res[:,3]).items()),'det hist',sorted(collections.Counter(res[:,4]).items())); np.save('work2/control_v2.npy',res)
