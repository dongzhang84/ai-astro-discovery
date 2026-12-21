import sys,os,numpy as np
SIGN=float(os.environ.get('SIGN','1'))   # -1: negative-flux control
from multiprocessing import Pool
from scipy.optimize import minimize,least_squares
from common import *; from orbit import *; from fit import nw,data,PSF,ZP
# (x,y,vx,vy,t0) d~60 fits from fit.py
OBS={'s0019':(109.586,157.23,-2.636,-.022,2458828.34),'s0059':(114.802,146.599,-2.706,-.003,2459924.41),'s0073':(70.096,80.568,-2.702,-.076,2460299.22)}
D=None
def init():
    global D; D={}
    for s in SECT:
        R,iv,t,xb,M=data(s,os.environ.get('PROD','slow'),int(os.environ.get('SEED','0'))); D[s]=(SIGN*R,iv,t,xb,Geo(s))
def parts(p):
    out={}
    for s in SECT:
        R,iv,t,xb,g=D[s]; x,y=g.vec2pix(topo(p,t,xb)); N,W=nw(R,iv,np.clip(x,-50,250),np.clip(y,-50,250),*PSF[s],3); out[s]=(N.sum(),W.sum())
    return out
NN={'s0019':.97,'s0059':.97,'s0073':.88}   # empirical score scatter (search norm)
def L(p): return .5*sum(n*n/max(w,1e-9)/NN[s]**2 for s,(n,w) in parts(p).items())
SC=np.array([.003,.003,1.,.02,.02,.002])
def lp(q,p0):
    p=p0+q*SC; r,v=state(p)
    if p[2]<10 or v@v/2>GM/p[2]: return -1e9      # bound, prior uniform in d and velocity
    return L(p)
def chain(a):
    seed,p0,cov,n=a
    if D is None: init()
    rng=np.random.default_rng(seed); ch=np.linalg.cholesky(cov); q=ch@rng.normal(size=6)*.5; l=lp(q,p0)
    while l<-1e8: q=ch@rng.normal(size=6)*.3; l=lp(q,p0)
    out=[];acc=0
    for i in range(n):
        q2=q+ch@rng.normal(size=6)*(.95 if i%5 else .25); l2=lp(q2,p0)
        if np.log(rng.random())<l2-l: q,l=q2,l2;acc+=1
        if i>n//5 and i%5==0: out.append(np.r_[p0+q*SC,l])
    return np.array(out),acc/n
if __name__=='__main__':
    init()
    def res(p,w=1):
        o=[]
        for s,(x,y,vx,vy,t0) in OBS.items():
            t,xb=D[s][2:4]; tt=np.array([-10,0,10.]); X=np.stack([np.interp(t0+tt,t,xb[:,k]) for k in range(3)],1); a,b=D[s][4].vec2pix(topo(p,t0+tt,X))
            o+=[(a[1]-x)/.2,(b[1]-y)/.2,((a[2]-a[0])/20-vx)/.02,((b[2]-b[0])/20-vy)/.02]
        return np.array(o)
    best=None
    for d in (40,60,80):
        for rd in (-.001,.001):
            r=least_squares(res,[82.0,38.87,d,1.5,0,rd],x_scale=SC); print(d,rd,'chi2 %.1f (6 dof)'%(2*r.cost),r.x.round(5))
            if best is None or r.cost<best.cost: best=r
    print('resid (sigma)',best.fun.round(1))
    p0=best.x
    for _ in range(2):
        r=minimize(lambda q:-L(p0+q*SC),np.zeros(6),method='Nelder-Mead',options=dict(maxiter=900,xatol=.01,fatol=.005,initial_simplex=np.vstack([np.zeros(6),np.eye(6)*.7]))); p0=p0+r.x*SC
    print('pixel fit',p0,'L',-r.fun)
    for s,(n,w) in parts(p0).items(): F=n/w; print(s,'raw S %.2f normalised %.2f flux %.3f+-%.3f T(uncorrected) %.2f'%(n/w**.5,n/w**.5/NN[s],F,w**-.5*NN[s],ZP[s]-2.5*np.log10(F)))
    print('elements',np.round(elements(p0),3))
    H=np.zeros((6,6)); h=.3; f=lambda q:-L(p0+q*SC); I=np.eye(6)*h
    for i in range(6):
        for j in range(i+1): H[i,j]=H[j,i]=(f(I[i]+I[j])-f(I[i]-I[j])-f(I[j]-I[i])+f(-I[i]-I[j]))/4/h/h
    w,V=np.linalg.eigh(H); w=np.maximum(w,.02); cov=(V/w)@V.T
    np.savez('work/joint_v2.npz',p0=p0,cov=cov)
    n=int(sys.argv[1])
    with Pool(8) as P: o=P.map(chain,[(k,p0,cov,n) for k in range(8)])
    print('acc',[round(a,2) for _,a in o]); ch=np.concatenate([c for c,_ in o]); m=np.array([c[:,2].mean() for c,_ in o]); print('chain mean d',m.round(2))
    np.save('work/chain_v2.npy',ch); el=np.array([elements(c[:6]) for c in ch]); print('nonbest maxL',ch[:,6].max())
    for k,nm in enumerate(['a','e','i','node','argp','M','q','r_bary']): print(nm,np.percentile(el[:,k],[2.5,16,50,84,97.5]).round(3))
    for k,nm in enumerate(['ra','dec','d','mua','mud','rdot']): print(nm,np.percentile(ch[:,k],[16,50,84]).round(6))
