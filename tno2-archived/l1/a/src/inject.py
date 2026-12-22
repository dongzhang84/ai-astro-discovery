from common import *
import prep
from prep import FAC,PS,OV,epsf_at
def ecl(v):
    c,s=np.cos(EPS),np.sin(EPS);return np.stack([v[...,0],c*v[...,1]+s*v[...,2],-s*v[...,1]+c*v[...,2]],-1)
def elements(r,v,mu=GM):
    r,v=ecl(np.asarray(r)),ecl(np.asarray(v));R=np.linalg.norm(r);h=np.cross(r,v)
    a=1/(2/R-v@v/mu);e=np.linalg.norm(np.cross(v,h)/mu-r/R);return a,e,np.degrees(np.arccos(h[2]/np.linalg.norm(h)))
def rand_orbit(rng,geo,o0,dlo=22,dhi=110,emax=.4,imax=50):
    while True:
        d=np.exp(rng.uniform(np.log(dlo),np.log(dhi)));x,y=rng.uniform(5,N-5,2);u=geo.tou(x,y);r=o0+d*u;R=np.linalg.norm(r)
        a=R/rng.uniform(1-emax,1+emax);s=2/R-1/a
        if s<=0:continue
        sp=np.sqrt(GM*s);rh=r/R;w=rng.normal(size=3);w-=w@rh*rh;w/=np.linalg.norm(w);z=rng.normal(0,.15)
        v=sp*(np.sqrt(max(0,1-z*z))*w+z*rh);A,e,i=elements(r,v)
        if e<emax and i<=imax and A>0:return r,v,dict(d=d,x=x,y=y,a=A,e=e,i=i)
def track(r,v,t0,t,o,geo):
    dt=(t-t0)[:,None];R=np.linalg.norm(r);p=r+v*dt-.5*GM*r/R**3*dt**2-o;return geo.toxy(p/np.linalg.norm(p,axis=1,keepdims=True))
def models(tracks,flux,E,b,sub=1):
    """逐帧位置 -> 3 小时组平均的模型图；tracks 列表 (x,y) 逐帧。返回 (ng,N,N)"""
    ng=len(b['t']);out=np.zeros((ng,N,N));e=E/E.sum(-1,keepdims=True)*FAC**2;h=PS//2;of=np.arange(-h,h+1)
    for (x,y),F in zip(tracks,flux):
        for g in range(ng):
            i=np.arange(b['fi0'][g],b['fi1'][g]+1);X,Y=x[i],y[i]
            if X.max()<-6 or X.min()>N+6 or Y.max()<-6 or Y.min()>N+6:continue
            q=int(Y.mean()>=97)*2+int(X.mean()>=97);cx,cy=int(round(X.mean())),int(round(Y.mean()))
            px=np.arange(max(0,cx-h),min(N,cx+h+1));py=np.arange(max(0,cy-h),min(N,cy+h+1))
            if len(px)==0 or len(py)==0:continue
            GX,GY=np.meshgrid(px,py);m=np.zeros(GX.shape)
            for a,c in zip(X,Y):m+=epsf_at(e[g,q],GX-a,GY-c)
            out[g,py[0]:py[-1]+1,px[0]:px[-1]+1]+=F*m/len(i)
    return out
