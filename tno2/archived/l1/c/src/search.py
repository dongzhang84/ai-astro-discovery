# shift-and-stack matched filter. usage: search.py sector mode(real|neg|rev) nthreads
import sys,numpy as np,time,numba as nb
from common import *
PSF={'s0019':(.513,1.29,.429),'s0059':(.579,1.343,.427),'s0073':(.529,1.241,.422)}
def psfk(s,ox,oy,h=3):
    a,b,f=PSF[s]; y,x=np.mgrid[-h:h+1,-h:h+1]; r2=(x-ox)**2+(y-oy)**2
    return (1-f)*np.exp(-r2/2/a**2)/(2*np.pi*a*a)+f*np.exp(-r2/2/b**2)/(2*np.pi*b*b)
SEED=0
def load(s,name,bin_h=1.,inject=None,sign=1):
    z=np.load(f'work/v2_{s}_{SEED}_{name}.npz'); R=z['R'].astype(np.float32)*sign; t=z['t']; var=(z['fs'][:,None,None]*z['rel']*np.maximum(z['red'],1))**2
    iv=np.where(z['bad'],0,1/var).astype(np.float32); iv[:,z['M']>4000]=0
    if inject is not None: R=R+inject(t)
    q=np.floor((t-t[0])*24/bin_h+1e-6).astype(int); uq,ix=np.unique(q,return_inverse=True); nB=len(uq)
    A=np.zeros((nB,195,195),np.float32);B=np.zeros_like(A);tb=np.zeros(nB); xb=np.zeros((nB,3))
    fw=1/z['fs']**2; sw=np.bincount(ix,fw); tb=np.bincount(ix,fw*t)/sw
    for k in range(3): xb[:,k]=np.bincount(ix,fw*z['xyz'][:,k])/sw
    np.add.at(A,ix,R*iv); np.add.at(B,ix,iv); return A,B,tb,xb
def filt(s,A,B):
    from scipy.signal import oaconvolve
    n=A.shape[0]; N=np.zeros((n,390,390),np.float32);W=np.zeros_like(N)
    for i in (0,1):
        for j in (0,1):   # source at pixel p + (0 or .5)
            k=psfk(s,j*.5,i*.5)[None,::-1,::-1].astype(np.float32)
            N[:,i::2,j::2]=oaconvolve(A,k,mode='same',axes=(1,2)); W[:,i::2,j::2]=oaconvolve(B,k**2,mode='same',axes=(1,2))
    return N,np.maximum(W,0)
@nb.njit(parallel=True,fastmath=True)
def stack(N,W,dx,dy,vx,vy,tt,x0,nx,y0,ny,wmin):
    # half-pixel units on output; returns best score,v index per position; per-velocity normalised
    nv=len(vx);nt=len(tt); nth=nb.get_num_threads()
    best=np.full((nth,ny,nx),-99.,np.float32);bi=np.zeros((nth,ny,nx),np.int32); norms=np.zeros(nv)
    for v in nb.prange(nv):
        th=nb.get_thread_id(); S=np.zeros((ny,nx),np.float32);Q=np.zeros((ny,nx),np.float32)
        for i in range(nt):
            ox=int(np.floor(2*(dx[i]+vx[v]*tt[i])+.5))+x0; oy=int(np.floor(2*(dy[i]+vy[v]*tt[i])+.5))+y0
            ja=max(0,-ox);jb=min(nx,390-ox)
            if jb<=ja: continue
            for r in range(max(0,-oy),min(ny,390-oy)):
                a=N[i,r+oy];b=W[i,r+oy];sr=S[r];qr=Q[r]
                for c in range(ja,jb): sr[c]+=a[c+ox];qr[c]+=b[c+ox]
        ss=0.;n=0
        for r in range(ny):
            for c in range(nx):
                if Q[r,c]>wmin: S[r,c]=S[r,c]/np.sqrt(Q[r,c]);
                else: S[r,c]=-99
                if abs(S[r,c])<4: ss+=S[r,c]**2;n+=1
        nn=np.sqrt(ss/max(n,1)); norms[v]=nn
        for r in range(ny):
            for c in range(nx):
                q=S[r,c]/nn
                if q>best[th,r,c]: best[th,r,c]=q;bi[th,r,c]=v
    for k in range(1,nth):
        for r in range(ny):
            for c in range(nx):
                if best[k,r,c]>best[0,r,c]: best[0,r,c]=best[k,r,c];bi[0,r,c]=bi[k,r,c]
    return best[0],bi[0],norms
SL=[(18,24),(24,33),(33,45),(45,65),(65,100),(100,200),(200,1000)]
def shape(g,tb,xb,d,t0):
    """pixel offset of a barycentric-fixed direction at field centre and distance d, relative to t0; linear velocity and residual"""
    u=unit(g.ra0,g.de0); xt=np.array([np.interp(t0,tb,xb[:,k]) for k in range(3)])
    x,y=g.vec2pix(u*d-xb); x0,y0=g.vec2pix(u*d-xt); return x-x0,y-y0
def vgrid(g,tb,xb,d1,d2,t0,step=.07):
    P=[]
    for q in np.linspace(1/d2,1/d1,40):
        x,y=shape(g,tb,xb,1/q,t0); tt=tb-t0; a=(tt@x)/(tt@tt);b=(tt@y)/(tt@tt); mu=np.sqrt(2)*.0172021*q**1.5*206265/20.9; P.append((a,b,mu))
    gx,gy=np.meshgrid(np.arange(-12,12,step),np.arange(-12,12,step)); k=np.zeros(gx.shape,bool)
    for a,b,mu in P: k|=np.hypot(gx-a,gy-b)<=mu+step*.6
    return gx[k],gy[k]
def run(s,mode,sls=range(7),inject=None):
    g=Geo(s); out=[]
    for name in ('fast','slow'):
        ks=[k for k in sls if (k<3)==(name=='fast')]
        if not ks: continue
        A,B,tb,xb=load(s,name,inject=inject,sign=-1 if mode=='neg' else 1); N,W=filt(s,A,B); del A,B
        t0=round((tb[0]+tb[-1])/2,2); tt=tb-t0
        for k in ks:
            d1,d2=SL[k]; vx,vy=vgrid(g,tb,xb,d1,d2,t0); dm=2/(1/d1+1/d2); x,y=shape(g,tb,xb,dm,t0); a=(tt@x)/(tt@tt);b=(tt@y)/(tt@tt); dx=x-a*tt;dy=y-b*tt
            if mode=='rev': vx,vy,dx,dy=-vx,-vy,-dx,-dy
            if mode=='up': vx,vy,dx,dy=vy,-vx,dy,-dx
            if mode=='down': vx,vy,dx,dy=vy,vx,dy,dx
            mg=int(min(130,12.5*np.hypot(vx,vy).max()+3)); n=2*(195+2*mg); wm=.12*np.median(W.sum(0))
            q=time.time(); S,I,nn=stack(N,W,dx,dy,vx,vy,tt,-2*mg,n,-2*mg,n,wm)
            from scipy.ndimage import maximum_filter
            pk=(S==maximum_filter(S,9))&(S>4.8); r,c=np.where(pk); o=np.argsort(-S[r,c])
            for r1,c1 in zip(r[o],c[o]): out.append((k,S[r1,c1],c1/2-mg,r1/2-mg,vx[I[r1,c1]],vy[I[r1,c1]],t0))
            print(s,mode,SL[k],'nv',len(vx),'norm',nn.min().round(2),np.median(nn).round(2),nn.max().round(2),'t %.0fs'%(time.time()-q),'n>5.5,6,6.5',[(S[pk]>h).sum() for h in (5.5,6,6.5)],flush=True)
            for e in [z for z in out if z[0]==k][:8]: print('   ',np.round(e[1:6],2),flush=True)
    return np.array(out)
if __name__=='__main__':
    s,mode=sys.argv[1:3]; nb.set_num_threads(int(sys.argv[3])); SEED=int(sys.argv[4]); sls=[int(q) for q in sys.argv[5]]
    np.save(f'work/cand2_{s}_{mode}_{SEED}.npy',run(s,mode,sls))
