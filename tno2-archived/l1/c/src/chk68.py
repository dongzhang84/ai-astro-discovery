import numpy as np; from common import *; from fit import nw,data,PSF; from search import shape; from scipy.optimize import minimize
s='s0019'; g=Geo(s)
for pr in ('fast','slow'):
    R,iv,t,xb,M=data(s,pr); t0=2458828.34; 
    t0=np.load('work/near_s0019_real.npy')[0,6]; tt=t-t0
    for d in (18,21,25,35):
        x,y=shape(g,t,xb,d,t0); a=(tt@x)/(tt@tt);b=(tt@y)/(tt@tt); dx=x-a*tt;dy=y-b*tt
        def f(p,full=False):
            N,W=nw(R,iv,np.clip(p[0]+p[2]*tt+dx,-50,250),np.clip(p[1]+p[3]*tt+dy,-50,250),*PSF[s],3); return (N,W) if full else -N.sum()/max(W.sum(),1e-9)**.5
        r=minimize(f,[76.5,9.5,-7.66,.6],method='Nelder-Mead',options=dict(initial_simplex=np.array([76.5,9.5,-7.66,.6])+np.vstack([np.zeros(4),np.diag([.4,.4,.05,.05])]),xatol=.003,fatol=1e-3)); N,W=f(r.x,True)
        print(pr,d,'S %.2f'%-r.fun,r.x.round(2),'flux %.2f'%(N.sum()/W.sum()),end=' ')
        ps=N/np.sqrt(W.sum()); q=[i for i in np.array_split(np.where(W>0)[0],8)]; print('chunk S/N',[round(N[i].sum()/W[i].sum()**.5,1) for i in q],'t',[round(tt[i].mean(),1) for i in q],'top 5%% frames contribute %.0f%%'%(100*np.sort(ps)[-(len(ps)//20):].sum()/ps.sum(),))
