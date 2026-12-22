"""移动叠加搜索。路径 p(t)=p0+v(t-tref)+C(t)/d，C 为 TESS 位置的非线性部分投影"""
import sys,time
from common import *
from numba import njit,prange,set_num_threads
OS=3;MARG=30;SIG=0.5
from scipy.special import erf
def pix(sig,ph):
    k=np.arange(-3,4);c=lambda z:.5*(1+erf(z/np.sqrt(2)/sig));return c(k+.5-ph)-c(k-.5-ph)
def maps(D,W,sig=SIG,os_=OS):
    """num,den : [g, OS*N, OS*N]，位置 = index/OS 像素"""
    from scipy.ndimage import correlate1d
    ng=len(D);num=np.zeros((ng,os_*N,os_*N),np.float32);den=np.zeros_like(num);wr=D*W
    ks=[pix(sig,j/os_) for j in range(os_)]
    for j in range(os_):
        a=correlate1d(wr,ks[j],axis=1,mode='constant');b=correlate1d(W,ks[j]**2,axis=1,mode='constant')
        for i in range(os_):
            num[:,j::os_,i::os_]=correlate1d(a,ks[i],axis=2,mode='constant')
            den[:,j::os_,i::os_]=correlate1d(b,ks[i]**2,axis=2,mode='constant')
    return num,den
class Path:
    def __init__(s,geo,t,o,x0=97.,y0=97.):
        s.t=t;s.tref=t.mean();s.dt=t-s.tref;P=np.c_[np.ones_like(t),s.dt];c=np.linalg.lstsq(P,o,rcond=None)[0]
        s.om=c[0];s.vo=c[1];s.u=geo.tou(x0,y0);s.geo=geo;h=1e-3
        x,y=geo.toxy(s.u)
        # J: d(px)/d(方向向量)，切向
        s.e=np.cross([0,0,1],s.u);s.e/=np.linalg.norm(s.e);s.n=np.cross(s.u,s.e)
        q=[geo.toxy(s.u+h*w) for w in (s.e,s.n)]
        s.J=np.array([[ (a[0]-x)/h,(a[1]-y)/h] for a in q]).T   # px = J @ (de,dn)
        s.Ji=np.linalg.inv(s.J);B=np.stack([s.e,s.n]);s.B=B
        s.C=-(s.J@B@(o-P@c).T).T            # px*au
        s.ve=B@s.vo                           # 观测者横向速度
        s.par=-(s.J@s.ve);s.O=o
    def dist(s,vx,vy):
        """顺行圆轨道对应的距离"""
        mu=(s.Ji@np.stack([np.ravel(vx),np.ravel(vy)])).T
        dc=np.clip(-(mu@s.ve)/np.maximum((mu**2).sum(1),1e-12),8,1000)
        s.ok=(((dc[:,None]*mu+s.ve)**2).sum(1)*dc)<2.42*GM
        d=np.geomspace(8,1000,1500);vo=d[None,:,None]*mu[:,None,:]+s.ve
        f=(vo**2).sum(-1)*d-GM;out=np.empty(len(mu))
        for i in range(len(mu)):
            k=np.where(f[i]<0)[0]
            out[i]=d[k[0]] if len(k) else dc[i]
        return out
    def offs(s,v,d,C=None):
        C=s.C if C is None else C
        return v[:,None,:]*s.dt[None,:,None]+C[None]/d[:,None,None]
def vgrid(P,sign=1,step=.04,vmin=1,vmax=6,ang=30):
    g=np.arange(-6.4,6.4001,step);a,b=np.meshgrid(g,g);v=np.c_[a.ravel(),b.ravel()];r=np.hypot(*v.T)
    ph=P.par/np.linalg.norm(P.par);k=(r>=vmin)&(r<=vmax)&(v@ph>=r*np.cos(np.radians(ang)))
    v=v[k];d=P.dist(v[:,0],v[:,1]);v,d=v[P.ok],d[P.ok];return v*sign,d
@njit(parallel=True,fastmath=True,cache=True)
def run(num,den,off,M,minden,nthr):
    nv,ng=off.shape[:2];n=num.shape[1];L=n+2*M
    best=np.zeros((nthr,L,L),np.float32);bv=np.zeros((nthr,L,L),np.int32);sc=np.zeros(nv,np.float32)
    for th in prange(nthr):
        S=np.empty((L,L),np.float32);Q=np.empty((L,L),np.float32)
        for iv in range(th,nv,nthr):
            S[:]=0;Q[:]=0
            for g in range(ng):
                ox=off[iv,g,0]-M;oy=off[iv,g,1]-M   # map idx = L idx + o
                x0=max(0,-ox);x1=min(L,n-ox)
                if x1<=x0:continue
                for y in range(max(0,-oy),min(L,n-oy)):
                    a=S[y,x0:x1];b=Q[y,x0:x1];c=num[g,y+oy,x0+ox:x1+ox];e=den[g,y+oy,x0+ox:x1+ox]
                    for i in range(x1-x0):
                        a[i]+=c[i];b[i]+=e[i]
            for y in range(L):
                for x in range(L):
                    S[y,x]=S[y,x]/np.sqrt(Q[y,x]) if Q[y,x]>minden else 0.
            k=0;tmp=np.empty((L//5+1)**2,np.float32)
            for y in range(0,L,5):
                for x in range(0,L,5):
                    if S[y,x]!=0:
                        tmp[k]=S[y,x];k+=1
            if k<200:continue
            m=np.median(tmp[:k]);s=1.4826*np.median(np.abs(tmp[:k]-m));sc[iv]=s
            for y in range(L):
                for x in range(L):
                    if S[y,x]!=0:
                        z=(S[y,x]-m)/s
                        if z>best[th,y,x]:
                            best[th,y,x]=z;bv[th,y,x]=iv
    for th in range(1,nthr):
        for y in range(L):
            for x in range(L):
                if best[th,y,x]>best[0,y,x]:
                    best[0,y,x]=best[th,y,x];bv[0,y,x]=bv[th,y,x]
    return best[0],bv[0],sc
def search(num,den,P,sign=1,nthr=14):
    set_num_threads(nthr);v,d=vgrid(P,sign);off=np.rint(P.offs(v,d)*OS).astype(np.int64)
    md=.4*np.median(den.sum(0)[den.sum(0)>0]);b,bv,sc=run(num,den,off,MARG*OS,md,nthr)
    return b,v[bv],d[bv],sc
def peaks(b,v,d,P,thr=5.0,sep=3.0,nmax=400):
    """按 S/N 贪心取峰；与已取路径的 rms 距离 < sep 像素者并入"""
    k=np.argwhere(b>=thr);s=b[k[:,0],k[:,1]];o=np.argsort(-s);k=k[o];out=[];rec=[]
    tt=np.linspace(P.dt[0],P.dt[-1],9);s=s[o]
    p=k[:,::-1]/OS-MARG;vv=v[k[:,0],k[:,1]];tr=p[:,None]+vv[:,None]*tt[None,:,None];alive=np.ones(len(k),bool)
    for i in range(len(k)):
        if not alive[i]:continue
        out.append((s[i],*p[i],*vv[i],d[k[i,0],k[i,1]]))
        if len(out)>=nmax:break
        q=((tr-tr[i])**2).sum(-1);alive&=~((np.sqrt(q.mean(1))<sep)|(np.sort(q,1)[:,3]<4))
    return np.array(out).reshape(-1,6)
