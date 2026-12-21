"""跨扇区连接：Lambert（短弧打靶）+ 4 个运动分量比较；三扇区联合定轨"""
from cand import *
import csv,itertools
from scipy.optimize import least_squares
MU=GM*1.00134;SV=.05
def prop(r,v,dt,n=8):
    h=np.asarray(dt)/n;h=h[...,None] if np.ndim(h) else h;ac=lambda x:-MU*x/np.linalg.norm(x,axis=-1,keepdims=True)**3
    for _ in range(n):
        k1=ac(r);r2=r+h/2*v;k2=ac(r2);r3=r2+h*h/4*k1;k3=ac(r3);r4=r+h*v+h*h/2*k2;k4=ac(r4)
        r=r+h*v+h*h/6*(k1+k2+k3);v=v+h/6*(k1+2*k2+2*k3+k4)
    return r,v
class S:pass
def setup():
    out={}
    for sec in SECT:
        s=S();c=np.load(f'{ROOT}/work/{sec}_clean.npz');s.geo=Geo(sec);s.P=search.Path(s.geo,c['t'],c['o']);s.t=s.P.tref;out[sec]=s
    return out
def motion(s,r,v,h=10.):
    a=r+v*h-(s.P.om+s.P.vo*h);b=r-v*h-(s.P.om-s.P.vo*h);xa=s.geo.toxy(a/np.linalg.norm(a,axis=-1,keepdims=True));xb=s.geo.toxy(b/np.linalg.norm(b,axis=-1,keepdims=True))
    return np.stack([(xa[0]-xb[0]),(xa[1]-xb[1])],-1)/2/h
def pairs(A,B,sa,sb):
    """A,B: 数组 (n,5): x,y,vx,vy,lsn"""
    dt=sb.t-sa.t;u1=sa.geo.tou(A[:,0],A[:,1]);u2=sb.geo.tou(B[:,0],B[:,1]);I,J=np.meshgrid(range(len(A)),range(len(B)),indexing='ij');I,J=I.ravel(),J.ravel()
    k=(np.maximum(A[I,4],B[J,4])>6.5)&(np.minimum(A[I,4],B[J,4])>=5.5);I,J=I[k],J[k]
    def chi(I,J,d1,d2):
        r1=sa.P.om+d1[...,None]*u1[I];r2=sb.P.om+d2[...,None]*u2[J];v=(r2-r1)/dt
        for _ in range(4):v=v+(r2-prop(r1,v,dt)[0])/dt
        v2=prop(r1,v,dt)[1];q=np.concatenate([motion(sa,r1,v)-A[I,2:4],motion(sb,r2,v2)-B[J,2:4]],-1)/SV;return q,r1,v
    best=np.full(len(I),1e9);bd=np.zeros((len(I),2))
    for d in np.geomspace(15,400,60):
        for w in (-.5,0,.5):
            d1=np.full(len(I),d);d2=d1+w*np.sqrt(2*MU/d)*dt*.5;q=(chi(I,J,d1,d2)[0]**2).sum(-1);m=q<best;best[m]=q[m];bd[m]=np.c_[d1,d2][m]
    res=[]
    for n in np.where(best<150)[0]:
        i,j=I[n:n+1],J[n:n+1];f=least_squares(lambda p:chi(i,j,np.exp(p[:1]),np.exp(p[1:]))[0][0],np.log(bd[n]),x_scale=.02);q,r,v=chi(i,j,np.exp(f.x[:1]),np.exp(f.x[1:]));c=float((q**2).sum())
        if c<4:
            a,e,inc=inject.elements(r[0],v[0],MU)
            if a>0 and e<.9 and a*(1-e)>15 and inc<=60:res.append((int(i[0]),int(j[0]),c,float(np.exp(f.x[0])),float(np.exp(f.x[1])),a,e,inc))
    return res,len(I)
if __name__=='__main__':
    ss=setup();rows=json.load(open(f'{ROOT}/work/cands.json'));L={};rev={}
    for sec in SECT:
        q=[r for r in rows if r['sector']==sec and r['sn_local']>=5.5];L[sec]=(np.array([[r['x_fit'],r['y_fit'],r['vx_pix_day'],r['vy_pix_day'],r['sn_local'],r['sn_full'],float(r['verdict'].startswith('假：减去'))] for r in q]))
        q=[r for r in json.load(open(f'{ROOT}/work/{sec}_cand.json'))['rev'] if r['lsn']>=5.5];rev[sec]=np.array([[r['x'],r['y'],-r['vx'],-r['vy'],r['lsn'],r['sn'],0] for r in q])
    out=[]
    for nm,Q in (('fwd',L),('rev',rev)):
        for a,b in itertools.combinations(SECT,2):
            r,n=pairs(Q[a],Q[b],ss[a],ss[b]);r.sort(key=lambda r:-min(Q[a][r[0],4],Q[b][r[1],4]));print(nm,a,b,'pairs',n,'links',len(r))
            for x in r:
                A,B=Q[a][x[0]],Q[b][x[1]];out.append((nm,a,b,x,A,B))
            for x in r[:6]:print('   lsn %.1f %.1f chi2 %.2f d1 %.1f d2 %.1f a %.1f e %.2f i %.1f'%(Q[a][x[0],4],Q[b][x[1],4],*x[2:]),'xy',Q[a][x[0],:4].round(2),Q[b][x[1],:4].round(2))
    import pickle;pickle.dump(out,open(f'{ROOT}/work/links.pkl','wb'))
