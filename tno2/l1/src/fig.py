"""每扇区最强候选：沿路径叠加的邮票图（总、6 段）与反速度对照"""
from cand import *
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
fig,ax=plt.subplots(3,8,figsize=(16,6.5))
for a,sec in zip(ax,SECT):
    c=np.load(f'{ROOT}/work/{sec}_clean.npz');P=search.Path(Geo(sec),c['t'],c['o']);T=Tester(c['D'],c['W'],P);r=max(json.load(open(f'{ROOT}/work/{sec}_cand.json'))['fwd'],key=lambda r:r['sn'])
    g=np.arange(-8,8.1,.5);gx,gy=np.meshgrid(g,g)
    def st(v,k):
        o=v*P.dt[:,None]+P.C/r['dist'];x=r['x']+gx.ravel()+o[:,:1];y=r['y']+gy.ravel()+o[:,1:];n,e=samp(T.num,x,y)[k].sum(0),samp(T.den,x,y)[k].sum(0);return (n/np.sqrt(np.maximum(e,1e-9))).reshape(gx.shape)
    v=np.array([r['vx'],r['vy']]);al=np.ones(len(P.t),bool);im=[('all',st(v,al)),('reversed v',st(-v,al))]+[(f'seg {i+1}',st(v,T.seg==i)) for i in range(6)]
    for q,(nm,z) in zip(a,im):q.imshow(z,origin='lower',extent=(-8,8,-8,8),vmin=-5,vmax=18 if nm in('all','reversed v') else 8,cmap='gray');q.set_title(f'{sec} {nm}',fontsize=8)
plt.tight_layout();plt.savefig(f'{ROOT}/results/figs/main_candidate_stamps.png',dpi=80)
