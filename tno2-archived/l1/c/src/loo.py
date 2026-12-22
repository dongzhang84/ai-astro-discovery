# leave-one-sector-out: pixel-level fit with two sectors, predict third
import numpy as np, joint; from common import *; from orbit import *; from joint import SC; from scipy.optimize import minimize; from multiprocessing import Pool
z=np.load('work/joint_v2.npz')['p0']
def one(out):
    if joint.D is None: joint.init()
    def f(q):
        p=z+q*SC; r,v=state(p)
        if p[2]<10 or v@v/2>GM/p[2]: return 1e9
        o=joint.parts(p); return -.5*sum(n*n/max(w,1e-9)/joint.NN[s]**2 for s,(n,w) in o.items() if s!=out)
    p=np.zeros(6); 
    for k in range(3): r=minimize(f,p,method='Nelder-Mead',options=dict(maxiter=900,xatol=.01,fatol=.005,initial_simplex=p+np.vstack([np.zeros(6),np.eye(6)*(3 if k==0 else 1)]))); p=r.x
    q=z+p*SC; R,iv,t,xb,g=joint.D[out]; x,y=g.vec2pix(topo(q,t,xb)); x2,y2=g.vec2pix(topo(z,t,xb)); m=len(t)//2; o=joint.parts(q)[out]
    return out,'pred-joint px start/mid/end',[(round(x[i]-x2[i],2),round(y[i]-y2[i],2)) for i in (0,m,-1)],'S at pure prediction %.1f'%(o[0]/o[1]**.5/joint.NN[out]),'elements',np.round(elements(q)[:3],2),'d %.2f'%q[2]
if __name__=='__main__':
    with Pool(3) as P:
        for r in P.map(one,SECT): print(*r)
