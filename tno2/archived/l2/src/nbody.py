"""orbit with planetary perturbations; TESS posterior as Gaussian prior + PS1 astrometry"""
from pred import *; from scipy.optimize import least_squares
from scipy.interpolate import CubicSpline
K2=0.01720209895**2; IM=dict(sun=1.,mercury=1/6023600,venus=1/408523.7,earth=1/328900.56,mars=1/3098708,jupiter=1/1047.3486,saturn=1/3497.898,uranus=1/22902.98,neptune=1/19412.24)
H=10.; N0=-520; N1=60   # steps rel. EP
gt=EP+np.arange(2*N0,2*N1+1)*H/2
_t=Time(gt,format='jd',scale='tdb'); BP=np.stack([get_body_barycentric(b,_t,ephemeris='builtin').xyz.to_value('au').T for b in IM],1); GMs=K2*np.array(list(IM.values()))
def acc(r,k): d=BP[k]-r; return (GMs[:,None]*d/((d**2).sum(1)**1.5)[:,None]).sum(0)
def traj(p):
    r0,v0=state(p); T=[];R=[]; V=[]
    for sg,n in ((-1,-N0),(1,N1)):
        r,v=r0.copy(),v0.copy(); h=sg*H; k=-2*N0
        for i in range(n):
            if not(sg==1 and i==0) : T.append(EP+sg*i*H);R.append(r);V.append(v)
            a1=acc(r,k); a2=acc(r+h/2*v,k+sg); a3=acc(r+h/2*v+h*h/4*a1,k+sg); a4=acc(r+h*v+h*h/2*a2,k+2*sg)
            r,v=r+h*v+h*h/6*(a1+a2+a3),v+h/6*(a1+2*a2+2*a3+a4); k+=2*sg
        T.append(EP+sg*n*H);R.append(r);V.append(v)
    T=np.array(T);o=np.argsort(T); return CubicSpline(T[o],np.array(R)[o])
def topoN(p,t,xb):
    S=traj(p); X=S(t)-xb
    for _ in range(2): X=S(t-np.sqrt((X**2).sum(-1))/C)-xb
    return X
def predN(p,mjd,ob=None):
    t,xb=ob or obs(mjd); return rd(topoN(p,t,xb))
CH=np.load('work/chain_v2.npy')[:,:6]; P0=CH.mean(0); CV=np.cov(CH.T); LC=np.linalg.cholesky(CV); LI=np.linalg.inv(LC)
def fit(mjd,ra,de,sg,prior=1.,z0=None):
    """prior = scale on the TESS posterior width; returns p, cov, residuals (arcsec)"""
    ob=obs(mjd); cd=np.cos(np.radians(de))
    def r2(z): a,d=predN(P0+LC@z,None,ob); return np.stack([(ra-a)*cd,de-d],1)*3600
    f=lambda z: np.r_[(r2(z)/sg[:,None]).ravel(),z/prior]
    s=least_squares(f,np.zeros(6) if z0 is None else z0,x_scale=np.full(6,.3),diff_step=1e-3); return P0+LC@s.x,LC@np.linalg.inv(s.jac.T@s.jac)@LC.T,r2(s.x),s.x
if __name__=='__main__':
    m=np.array([55200,55843.5,56300,56994.4]); a,d=predN(P0,m); b=pred([P0],m)[0]
    print('N-body minus two-body "',((a-b[0])*np.cos(np.radians(d))*3600).round(3),((d-b[1])*3600).round(3))
    B=np.load('work2/best.npz')['rows']; sg=np.hypot(np.maximum(np.hypot(B[:,3],B[:,4])/2**.5,.02),.05)
    p,cv,r,z=fit(B[:,5],B[:,1],B[:,2],sg); print('chi2 PS1 %.1f / %d pts; TESS z2 %.2f'%(((r/sg[:,None])**2).sum(),r.size,z@z))
    for x,q,s in zip(B,r,sg): print('%.4f f%d %.2f %.2f sig %.2f'%(x[5],x[6],*q,s))
    q=np.random.default_rng(0).multivariate_normal(p,cv,2000); E=np.array([elements(x) for x in q]); print('elements',np.round(elements(p),4),E.std(0).round(4))
    print('p',p,np.diag(cv)**.5); print('TESS sigma',np.diag(CV)**.5,'shift/sig',(p-P0)/np.diag(CV)**.5)
    print('leave one night out:'); nt=np.floor(B[:,5])
    for n in np.unique(nt):
        k=nt!=n; p1=fit(B[k,5],B[k,1],B[k,2],sg[k])[0]; a,d=predN(p1,B[~k,5]); print(int(n),(~k).sum(),'offset " ',((B[~k,1]-a)*np.cos(np.radians(d))*3600).mean().round(2),((B[~k,2]-d)*3600).mean().round(2))
