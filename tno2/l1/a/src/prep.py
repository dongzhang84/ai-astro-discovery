"""3 小时分组 -> TGLC 式 ePSF 拟合减星 -> 甜甜圈模板 -> 高通 -> 权重"""
import sys,time
from common import *
from scipy.ndimage import median_filter
from concurrent.futures import ThreadPoolExecutor
NTH=int(os.environ.get('NTH','14'));FAC=2;PS=13;OV=PS*FAC+1
def groups(d,bs=0.125):
    t=d['jd_tdb'];b=np.floor((t-t[0]+0.01)/bs).astype(int);G=[]
    for k in np.unique(b):
        i=np.where(b==k)[0]
        if len(i)>=3:G.append(i)
    return G
def design(x,y,T):
    """稀疏三元组 -> 稠密 A (像素, OV^2+3)，列为 ePSF 节点"""
    F=10**(-0.4*(T-20.44));h=PS//2;A=np.zeros((N*N,OV*OV+3),np.float64)
    off=np.arange(-h,h+1);xr=np.round(x).astype(int);yr=np.round(y).astype(int)
    for oy in off:
        for ox in off:
            px,py=xr+ox,yr+oy;k=(px>=0)&(px<N)&(py>=0)&(py<N)
            cx=(px[k]-x[k])*FAC+OV//2;cy=(py[k]-y[k])*FAC+OV//2
            ix=np.clip(np.floor(cx).astype(int),0,OV-2);iy=np.clip(np.floor(cy).astype(int),0,OV-2)
            fx,fy=cx-ix,cy-iy;p=py[k]*N+px[k]
            for (a,b,w) in ((0,0,(1-fx)*(1-fy)),(1,0,fx*(1-fy)),(0,1,(1-fx)*fy),(1,1,fx*fy)):
                np.add.at(A,(p,ix+a+OV*(iy+b)),F[k]*w)
    yy,xx=np.mgrid[:N,:N];A[:,-1]=1;A[:,-2]=(yy.ravel()-97)/97;A[:,-3]=(xx.ravel()-97)/97
    return A
def epsf_at(e,dx,dy):
    """e: (...,OV^2) ; 在像素-星位偏移 dx,dy 处取值"""
    cx=np.asarray(dx)*FAC+OV//2;cy=np.asarray(dy)*FAC+OV//2
    ok=(cx>=0)&(cx<=OV-1)&(cy>=0)&(cy<=OV-1);cx=np.clip(cx,0,OV-1.001);cy=np.clip(cy,0,OV-1.001)
    ix=cx.astype(int);iy=cy.astype(int);fx=cx-ix;fy=cy-iy;q=lambda a,b:e[...,ix+a+OV*(iy+b)]
    return ok*((1-fx)*(1-fy)*q(0,0)+fx*(1-fy)*q(1,0)+(1-fx)*fy*q(0,1)+fx*fy*q(1,1))
def fitstars(M,A,mask,nt=2,pad=14):
    """每组每个象限拟合 ePSF；返回残差与 ePSF"""
    ng=len(M);res=np.zeros_like(M);E=np.zeros((ng,nt*nt,OV*OV));c=(np.arange(OV)-OV//2)
    X,Y=np.meshgrid(c,c);reg=1e-3*(1-np.exp(-.5*(X**4+Y**4)/PS**4)).ravel()
    yy,xx=np.mgrid[:N,:N];ed=np.linspace(0,N,nt+1).astype(int);tiles=[]
    for j in range(nt):
        for i in range(nt):
            core=((yy>=ed[j])&(yy<ed[j+1])&(xx>=ed[i])&(xx<ed[i+1])).ravel()
            big=((yy>=ed[j]-pad)&(yy<ed[j+1]+pad)&(xx>=ed[i]-pad)&(xx<ed[i+1]+pad)&~mask).ravel()
            tiles.append((core,A[core].astype(np.float32),big,A[big].astype(np.float32)))
    Fs=np.median(A[:,:-3].sum(1))
    def one(g):
        f=M[g].ravel();r=np.zeros(N*N)
        for k,(core,Ac,big,Ab) in enumerate(tiles):
            b=f[big];s=np.clip(b,20,None)**-0.8;As=Ab*s[:,None].astype(np.float32)
            H=(As.T@As).astype(float);H[np.arange(OV*OV),np.arange(OV*OV)]+=(reg*Fs)**2*1e-2+1e-9*np.trace(H)/len(H)
            p=np.linalg.solve(H,(As.T@(b*s).astype(np.float32)).astype(float));r[core]=f[core]-Ac@p;E[g,k]=p[:-3]
        res[g]=r.reshape(N,N)
    with ThreadPoolExecutor(NTH) as ex:list(ex.map(one,range(ng)))
    return res,E
def donut(R,t,a=1.5,b=3.0,minn=10):
    out=np.empty_like(R)
    def one(g):
        dt=abs(t-t[g]);k=(dt>a)&(dt<=b)
        if k.sum()<minn:
            o=np.argsort(np.where(dt>a,dt,1e9))[:16];k=np.zeros(len(t),bool);k[o]=True
        out[g]=R[g]-np.median(R[k],0)
    with ThreadPoolExecutor(NTH) as ex:list(ex.map(one,range(len(t))))
    return out
def mad(a,axis=None):
    m=np.median(a,axis=axis,keepdims=True);return 1.4826*np.median(abs(a-m),axis=axis)
def clean(R,t,clip=5.0,hp=15):
    D=donut(R,t);sp=mad(D,0);bad=sp>4*np.median(sp)
    def one(g):
        r=D[g];s=np.clip(r/sp,-4,4)*0+np.where(bad,0,r)
        r=r-median_filter(s,size=hp,mode='nearest');s=np.where(bad,np.nan,r);return r-np.nanmedian(s,axis=0)[None]
    with ThreadPoolExecutor(NTH) as ex:D=np.array(list(ex.map(one,range(len(t)))))
    sp=mad(D,0);sg=np.ones(len(t))
    for _ in range(3):
        sg=mad((D/sp).reshape(len(t),-1),1);sp=mad(D/sg[:,None,None],0)
    sp=np.maximum(sp,np.percentile(sp,2));med=np.median(sg);good=sg<4*med
    Z=np.clip(D/(sp*sg[:,None,None]),-clip,clip);D=Z*sp*sg[:,None,None]
    W=1/(sp*sg[:,None,None])**2;W[~good]=0
    # 星光极强处(残差散布 >6 倍)弃用
    W[:,sp>8*np.median(sp)]=0
    return D.astype(np.float32),W.astype(np.float32),sp,sg
def pca(R,t,K,sp0=None):
    if K==0:return R
    X=R-np.median(R,0);s=mad(X,0);g=mad((X/s).reshape(len(X),-1),1);Z=np.clip(X/s/g[:,None,None],-4,4).reshape(len(X),-1)
    ok=(s<6*np.median(s)).ravel();U=np.linalg.eigh(Z[:,ok]@Z[:,ok].T)[1][:,::-1][:,:K]
    B=np.c_[1/g/np.linalg.norm(1/g),U];Y=(X/g[:,None,None]).reshape(len(X),-1);c=np.linalg.lstsq(B,np.clip(Y,-4*s.ravel(),4*s.ravel()),rcond=None)[0]
    return ((Y-B@c)*g[:,None]).reshape(X.shape)
KPC=8;HP=7
def process(M,A,mask,t):
    R,E=fitstars(M,A,mask);return (*clean(pca(R,t,KPC),t,hp=HP),R,E)
def base(sec):
    d=load(sec);geo=Geo(sec);G=groups(d);t=np.array([d['jd_tdb'][i].mean() for i in G]);o=np.array([d['tess_xyz_au'][i].mean(0) for i in G])
    M=np.empty((len(G),N,N))
    for g,i in enumerate(G):
        f=d['flux'][i].astype(float);m=np.median(f,0);s=np.median(d['err'][i],0)
        M[g]=np.where(abs(f-m)<6*s+0.02*abs(m),f,m).mean(0)
    nf=np.array([len(i) for i in G]);x,y,T=stars(sec,geo,2000+(t[0]-2451545)/365.25)
    md=np.median(M,0);mask=md>3e4
    from scipy.ndimage import binary_dilation
    mask=binary_dilation(mask,iterations=2)
    err=np.array([np.sqrt((d['err'][i]**2).mean(0)/len(i)) for i in G])
    return dict(M=M,t=t,o=o,nf=nf,x=x,y=y,T=T,mask=mask,err=err,frames=G,tf=d['jd_tdb'],of=d['tess_xyz_au'])
if __name__=='__main__':
    for sec in (sys.argv[1:] or SECT):
        t0=time.time();b=base(sec);A=design(b['x'],b['y'],b['T']);np.save(f'{ROOT}/work/{sec}_A.npy',A.astype(np.float32))
        D,W,sp,sg,R,E=process(b['M'],A,b['mask'],b['t'])
        np.savez(f'{ROOT}/work/{sec}_base.npz',M=b['M'],t=b['t'],o=b['o'],nf=b['nf'],mask=b['mask'],tf=b['tf'],of=b['of'],
            fi0=np.array([i[0] for i in b['frames']]),fi1=np.array([i[-1] for i in b['frames']]))
        np.savez(f'{ROOT}/work/{sec}_clean.npz',D=D,W=W,sp=sp,sg=sg,R=R.astype(np.float32),E=E,t=b['t'],o=b['o'])
        ph=np.median(b['err'],0)
        print(sec,'ng',len(b['t']),'epsf sum',np.round(np.median(E,0).sum(1)/FAC**2,3),'std pix med',np.median(sp),'photon',np.median(ph),
          'ratio pct',np.round(np.percentile(sp/ph,[5,25,50,75,95]),2),'dropped',(W.reshape(len(W),-1).max(1)==0).sum(),'lostpix',(W.max(0)==0).mean(),
          'depth sigma pt',1/np.sqrt(np.median((W).sum(0))/ (4*np.pi*.8**2)),f'{time.time()-t0:.0f}s',flush=True)
