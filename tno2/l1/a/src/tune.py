"""用植入源比较清理方案；指标 = (含源 - 不含源) 的路径 S/N"""
import sys,time
from common import *
import prep,inject,search
from scipy.ndimage import map_coordinates
from prep import pca
def snr(D,W,tr,vg,P,sig=.8):
    num,den=search.maps(D,W,sig,2);ng=len(D);off=P.offs(*vg);sc=[];rng=np.random.default_rng(1);p0=rng.uniform(20,175,(3000,2))
    f=lambda M,x,y:sum(map_coordinates(M[g],[y[g]*2,x[g]*2],order=1,cval=0) for g in range(ng))
    for o in off:
        x,y=(p0[:,0]+o[:,:1]),(p0[:,1]+o[:,1:]);a,b=f(num,x,y),f(den,x,y);k=b>0;z=a[k]/np.sqrt(b[k]);sc.append(prep.mad(z[None],1)[0])
    s=np.median(sc);x,y=np.array([q[0] for q in tr]).T,np.array([q[1] for q in tr]).T
    return f(num,x,y)/np.sqrt(np.maximum(f(den,x,y),1e-9))/s,s
if __name__=='__main__':
    sec=sys.argv[1];b=dict(np.load(f'{ROOT}/work/{sec}_base.npz'));c=np.load(f'{ROOT}/work/{sec}_clean.npz');geo=Geo(sec);P=search.Path(geo,b['t'],b['o'])
    rng=np.random.default_rng(5);n=40;orb=[inject.rand_orbit(rng,geo,P.om+0*P.vo) for _ in range(n)]
    tr=[inject.track(r,v,P.tref,b['tf'],b['of'],geo) for r,v,_ in orb];tg=[inject.track(r,v,P.tref,b['t'],b['o'],geo) for r,v,_ in orb]
    R=c['R'].astype(float);m=inject.models(tr,np.full(n,.7),c['E'],b);vg=search.vgrid(P);j=rng.choice(len(vg[0]),25,replace=False);vg=(vg[0][j],vg[1][j])
    for K,hp,sig in [(0,15,.8),(0,9,.8),(5,15,.8),(10,15,.8),(20,15,.8),(35,15,.8),(20,9,.8),(20,15,.65),(20,15,1.0)]:
        t0=time.time();r=[]
        for X in (R,R+m):
            D,W,sp,sg=prep.clean(pca(X,b['t'],K),b['t'],hp=hp);r.append(snr(D,W,tg,vg,P,sig))
        q=r[1][0]-r[0][0];print(sec,'K',K,'hp',hp,'sig',sig,'scale %.2f'%r[0][1],'dSNR med %.2f mean %.2f'%(np.median(q),q.mean()),'%.0fs'%(time.time()-t0),flush=True)
