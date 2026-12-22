"""候选精化与检验"""
import sys,time,json
from common import *
import search,inject
from search import OS,MARG
from scipy.ndimage import map_coordinates
def samp(M,x,y):
    """M:[g,..]; x,y:[g,k]"""
    g=np.broadcast_to(np.arange(len(M))[:,None],x.shape);X,Y=x*OS,y*OS;n=M.shape[1]
    ix,iy=np.floor(X).astype(int),np.floor(Y).astype(int);fx,fy=X-ix,Y-iy;ok=(ix>=0)&(iy>=0)&(ix<n-1)&(iy<n-1);ix,iy=np.where(ok,ix,0),np.where(ok,iy,0)
    return ok*((1-fy)*((1-fx)*M[g,iy,ix]+fx*M[g,iy,ix+1])+fy*((1-fx)*M[g,iy+1,ix]+fx*M[g,iy+1,ix+1]))
class Tester:
    def __init__(s,D,W,P):
        s.num,s.den=search.maps(D,W);s.P=P;tot=s.den.sum(0);s.full=np.median(tot[tot>0]);t=P.t
        # 6 段：在有效组中按时间等分成约 4 天
        good=s.den.reshape(len(t),-1).max(1)>0;s.good=good
        s.seg=np.clip(((t-t[0])/(t[-1]-t[0]+1e-6)*6).astype(int),0,5);s.rng=np.random.default_rng(3)
    def xy(s,p,v,d):
        o=v*s.P.dt[:,None]+s.P.C/d;return p[0]+o[:,0],p[1]+o[:,1]
    def nd(s,p,v,d):
        x,y=s.xy(p,v,d);return samp(s.num,x[:,None],y[:,None])[:,0],samp(s.den,x[:,None],y[:,None])[:,0]
    def z(s,q,d):
        n,e=s.nd(q[:2],q[2:4],d);return n.sum()/np.sqrt(max(e.sum(),.3*s.full))
    def refine(s,p,v,d,sg):
        q=np.r_[p,v].astype(float);best=s.z(q,d)
        for st in ((.25,.03),(.12,.015),(.06,.007)):
            for _ in range(12):
                imp=False
                for a in range(4):
                    for h in (-1,1):
                        r=q.copy();r[a]+=h*(st[0] if a<2 else st[1]);k=s.z(r,d)
                        if k>best:best=k;q=r;imp=True
                if not imp:break
            d=float(s.P.dist(*(sg*q[2:]))[0]);best=s.z(q,d)
        return q,d
    def scale(s,p,v,d,rad):
        """同速度、随机起点路径的中位数与散布；rad=None 为全场"""
        P=s.P;m=4000 if rad is None else 1500
        if rad is None:q=s.rng.uniform(-15,N+15,(m,2))
        else:
            a=s.rng.uniform(0,2*np.pi,m);r=np.sqrt(s.rng.uniform(16,rad**2,m));q=np.c_[p[0]+r*np.cos(a),p[1]+r*np.sin(a)]
        o=v*P.dt[:,None]+P.C/d;x,y=q[:,0]+o[:,:1],q[:,1]+o[:,1:];n,e=samp(s.num,x,y).sum(0),samp(s.den,x,y).sum(0)
        k=e>.4*s.full
        if k.sum()<150:return np.nan,np.nan
        z=n[k]/np.sqrt(e[k]);md=np.median(z);return md,1.4826*np.median(abs(z-md))
    def orbit(s,v):
        """T4：vr=0，8–400 au 内束缚、i<=60 的距离范围（速度容差 0.05）"""
        P=s.P;d=np.geomspace(8,400,300);res=[]
        for dv in ((0,0),(.05,0),(-.05,0),(0,.05),(0,-.05)):
            mu=P.Ji@(v+np.array(dv));vt=(d[:,None]*mu+P.ve)@P.B;r=P.om+d[:,None]*P.u;R=np.linalg.norm(r,axis=1)
            h=np.cross(inject.ecl(r),inject.ecl(vt));i=np.degrees(np.arccos(h[:,2]/np.linalg.norm(h,axis=1)));k=((vt**2).sum(1)<2*GM/R)&(i<=60);res+=list(d[k])
        return (min(res),max(res)) if res else (np.nan,np.nan)
    def test(s,pk,sg=1):
        zs,x,y,vx,vy,d=pk;q,d=s.refine((x,y),(vx,vy),d,sg);p,v=q[:2],q[2:];n,e=s.nd(p,v,d);nt,et=n.sum(),e.sum();raw=nt/np.sqrt(et)
        mg,sc=s.scale(p,v,d,None);ml,sl=s.scale(p,v,d,50.);f=nt/et;S=sl if np.isfinite(sl) else sc
        fi=[];ei=[];zz=[]
        for k in range(6):
            a=s.seg==k
            if e[a].sum()>.02*et:fi.append(n[a].sum()/e[a].sum());ei.append(S/np.sqrt(e[a].sum()))
            zz.append((nt-n[a].sum())/np.sqrt(max(et-e[a].sum(),1e-9)))
        fi,ei=np.array(fi),np.array(ei);chi=((fi-f)**2/(ei**2+(.3*f)**2)).sum()/max(len(fi)-1,1)
        od=np.arange(len(n))%2==0;fo=[n[a].sum()/max(e[a].sum(),1e-9) for a in (od,~od)];so=[S/np.sqrt(max(e[a].sum(),1e-9)) for a in (od,~od)]
        oe=abs(fo[0]-fo[1])/np.hypot(*so);w=e>0;k=w&(e>np.percentile(e[w],20));keep=n[k].sum()/np.sqrt(e[k].sum())/raw
        dl,dh=s.orbit(sg*v);cx,cy=x*0+p+s.P.C[np.argmin(abs(s.P.dt))]*0/d
        r=dict(x=p[0],y=p[1],vx=v[0],vy=v[1],dist=d,sn=(raw-mg)/sc,lsn=(raw-ml)/sl,flux=f,eflux=S/np.sqrt(et),chi=chi,drop=min(zz)/raw,cov=et/s.full,oe=oe,keep=keep,dlo=dl,dhi=dh,nseg=len(fi),segs=[round(float(a),2) for a in fi])
        r['T1']=chi<2.5;r['T2']=r['drop']>=.6;r['T3']=r['cov']>=.4;r['T4']=np.isfinite(dl);r['T5']=r['lsn']>=5.5;r['T6']=(oe<3)and(keep>=.6)
        r['ok']=all(bool(r[f'T{i}']) for i in range(1,7));return {a:(bool(b) if isinstance(b,np.bool_) else float(b) if isinstance(b,np.floating) else b) for a,b in r.items()}
def full(D,W,t,o,geo,signs=(1,-1),thr=5.0,nmax=150,nthr=14):
    P=search.Path(geo,t,o);T=Tester(D,W,P);out={}
    for sg in signs:
        b,v,d,sc=search.search(T.num,T.den,P,sg,nthr);pk=search.peaks(b,v,d,P,thr,nmax=nmax);out[sg]=[T.test(p,sg) for p in pk];
        for a,p in zip(out[sg],pk):a['sn0']=float(p[0])
    return out,T
def show(L,n=10):
    for r in sorted(L,key=lambda r:-r['sn'])[:n]:
        print(' '.join(f"{k}={r[k]:.2f}" for k in ('sn0','sn','lsn','x','y','vx','vy','dist','flux','chi','drop','cov','oe','keep')),'T:',''.join(str(int(r[f'T{i}'])) for i in range(1,7)),r['segs'])
if __name__=='__main__':
    sec=sys.argv[1];t0=time.time();c=np.load(f'{ROOT}/work/{sec}_clean.npz');geo=Geo(sec);out,T=full(c['D'],c['W'],c['t'],c['o'],geo,nthr=int(os.environ.get('NTH','14')))
    json.dump({'fwd':out[1],'rev':out[-1],'tref':T.P.tref},open(f'{ROOT}/work/{sec}_cand.json','w'))
    for sg,nm in ((1,'FWD'),(-1,'REV')):
        L=out[sg];print(sec,nm,'n',len(L),'sn>=7:',sum(r['sn']>=7 for r in L),'sn>=7&ok:',sum(r['sn']>=7 and r['ok'] for r in L),'sn>=6&ok',sum(r['sn']>=6 and r['ok'] for r in L),'lsn>=5.5&ok',sum(r['ok'] for r in L),f'{time.time()-t0:.0f}s');show(L)
