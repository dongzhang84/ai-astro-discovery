# background + per-pixel nuisance regression.  usage: prep.py sector
import sys,numpy as np,time
from scipy.ndimage import median_filter,gaussian_filter,zoom
from scipy.interpolate import BSpline
from common import *
from inject import add; s=sys.argv[1]; d=np.load(f'data/{s}.npz'); F=add(s,d,int(sys.argv[2])); t=d['jd_tdb']; nT=len(t); E=d['err'].astype(np.float32)
g=Geo(s); print(s,'wcs rms',g.rms)
M=np.median(F,0); D=F-M
bright=M>np.percentile(M,75)
def bgmap(im,box=13):   # median in 13px cells of fainter pixels, smooth interp
    n=195//box; a=np.where(bright,np.nan,im)[:n*box,:n*box].reshape(n,box,n,box)
    c=np.nanmedian(a.transpose(0,2,1,3).reshape(n,n,-1),-1); c=median_filter(c,3)*.5+c*.5
    from scipy.ndimage import map_coordinates
    q=(np.arange(195)-(box-1)/2)/box; yy,xx=np.meshgrid(q,q,indexing='ij')
    return map_coordinates(c,[yy,xx],order=1,mode='nearest')
bg=np.zeros(nT); 
for i in range(nT):
    b=bgmap(D[i]); bg[i]=np.median(b); D[i]-=b
faint=M<np.percentile(M,60)
fs=1.4826*np.median(np.abs(D[:,faint]-np.median(D[:,faint],1)[:,None]),1)
good=bg<np.percentile(bg,20)+60
print('good frames',good.sum(),nT)
D=D[good];t=t[good];E=E[good];fs=fs[good];bg=bg[good];nT=len(t)
# shift time series from image gradients (3x3 local via field-linear terms)
gy,gx=np.gradient(M); m=(M<5000)&(M>np.percentile(M,60)); w=1/np.sqrt(M[m])
yy,xx=np.mgrid[:195,:195]/97.-1
A=np.stack([gx[m],gy[m],gx[m]*xx[m],gx[m]*yy[m],gy[m]*xx[m],gy[m]*yy[m],M[m],M[m]*0+1],1)
c=np.linalg.lstsq(A*w[:,None],(D[:,m]*w).T,rcond=None)[0].T
def mk(knot):
    B=[np.ones(nT)]; orb=np.zeros(nT,int); i=np.where(np.diff(t)>1)[0]
    for q in i: orb[q+1:]+=1
    c1=c[:,:7]; B+=[ (v-v.mean())/v.std() for v in c1.T]; B+=[(bg-bg.mean())/bg.std()]
    for a,b in ((0,0),(1,1),(0,1)): v=c[:,a]*c[:,b]; B.append((v-v.mean())/v.std())
    if knot:
        for o in range(orb.max()+1):
            k=orb==o
            if k.sum()<30: continue
            a,b=t[k][0],t[k][-1]; n=max(1,int(round((b-a)/knot))); kn=np.r_[[a]*3,np.linspace(a,b,n+1),[b]*3]
            Q=np.zeros((nT,n+3)); Q[k]=np.nan_to_num(BSpline.design_matrix(np.clip(t[k],a,b),kn,3).toarray()); B+=list(Q.T)
    else:
        for o in range(1,orb.max()+1): B.append((orb==o)*1.)
    return np.array(B).T
def fit(D,B,wt,nit=3):
    P=D.reshape(nT,-1); W=np.sqrt(wt)[:,None]*np.ones_like(P); u,sv,_=np.linalg.svd(B*np.sqrt(wt)[:,None],full_matrices=False); U=u[:,sv>1e-6*sv[0]]/np.sqrt(wt)[:,None]
    Y=P.copy()
    for it in range(nit):
        co=U.T@(Y*wt[:,None]); mod=U@co; R=P-mod
        sd=1.4826*np.median(np.abs(R/fs[:,None]),0)*fs[:,None]
        bad=np.abs(R)>5*sd; Y=np.where(bad,mod,P)   # outliers replaced by model
    return R.reshape(D.shape),bad.reshape(D.shape),U.shape[1]
wt=1/fs**2
for name,knot in (('fast',3.),('slow',0)):
    B=mk(knot); R,bad,n0=fit(D,B,wt)
    # add PCA of bright-ish pixels' residuals as extra systematics
    Z=(R/fs[:,None,None]).reshape(nT,-1); sel=(M.ravel()>np.percentile(M,70)); Z=np.clip(Z[:,sel],-5,5); u,sv,_=np.linalg.svd(Z/Z.std(0),full_matrices=False)
    print(name,'nbasis',n0,'sv',(sv[:12]/sv[50]).round(2))
    npc=int(min(8,(sv/sv[50]>1.35).sum()))
    B2=np.column_stack([B,u[:,:npc]*np.sqrt(nT)*fs[:,None]]); R,bad,n0=fit(D,B2,wt)
    z=R/fs[:,None,None]; rel=1.4826*np.median(np.abs(z),0); 
    nb=max(1,len(t)//20); zb=np.array([z[i*4:(i+1)*4].mean(0) for i in range(nT//4)]); red=zb.std(0)*2/rel
    print(name,'npc',npc,'rel noise pct',np.percentile(rel,[5,50,75,90,95,99]).round(2),'red x2h',np.percentile(red,[5,50,75,90,95]).round(2),'bad',bad.mean())
    np.savez(f'work/{s}i{sys.argv[2]}_{name}.npz',R=R.astype(np.float32),bad=bad,t=t,fs=fs,rel=rel,red=red,M=M,good=good,xyz=d['tess_xyz_au'][good],bg=bg)
