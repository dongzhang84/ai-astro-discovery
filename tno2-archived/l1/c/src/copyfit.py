# same joint fit applied to injected copies of the candidate orbit -> flux throughput and empirical orbit errors
import os; os.environ['SEED']='100'
import numpy as np, joint; from multiprocessing import Pool; from scipy.optimize import minimize
from orbit import *; from common import *; from inject import OFF; from joint import SC,ZP
pt=np.load('work/joint_best.npz')['p0']
def one(o):
    if joint.D is None: joint.init()
    t=pt.copy(); t[0]+=o[0]; t[1]+=o[1]; b=None
    for sd in (0,1,2):
        p=t+np.random.default_rng(sd).normal(size=6)*SC*.4
        for _ in range(2): r=minimize(lambda q:-joint.lp(q,p),np.zeros(6),method='Nelder-Mead',options=dict(maxiter=800,xatol=.01,fatol=.01,initial_simplex=np.vstack([np.zeros(6),np.eye(6)*.6]))); p=p+r.x*SC
        if b is None or r.fun<b[0]: b=(r.fun,p)
    p=b[1]; P=joint.parts(p); return p-t,elements(p),elements(t),[P[s][0]/P[s][1]/10**(-.4*(20.3-ZP[s])) for s in SECT],[P[s][0]/P[s][1]**.5/joint.NN[s] for s in SECT]
if __name__=='__main__':
    with Pool(8) as P: R=P.map(one,OFF)
    np.set_printoptions(suppress=True,linewidth=200); dp=np.array([r[0] for r in R]); de=np.array([np.array(r[1])-r[2] for r in R]); th=np.array([r[3] for r in R])
    print('dparam/SC\n',(dp/SC).round(2)); print('d elements a,e,i,node,argp,M,q,r\n',de.round(3)); print('rms',np.sqrt((de**2).mean(0)).round(3),'median',np.median(de,0).round(3)); print('throughput\n',th.round(3),'\nmed',np.median(th,0),'sd',th.std(0)); print('S',np.array([r[4] for r in R]).round(1)); np.savez('work/copyfit.npz',dp=dp,de=de,th=th)
