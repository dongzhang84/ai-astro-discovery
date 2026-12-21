"""减去最强候选（从原始组图里减），再做完整正反搜索；同时用线性响应定标流量"""
from cand import *
import prep
sec=sys.argv[1];NT=int(os.environ.get('NTH','4'));b=dict(np.load(f'{ROOT}/work/{sec}_base.npz'));E=np.load(f'{ROOT}/work/{sec}_clean.npz')['E'];A=np.load(f'{ROOT}/work/{sec}_A.npy');geo=Geo(sec);t0=time.time()
c=max(json.load(open(f'{ROOT}/work/{sec}_cand.json'))['fwd'],key=lambda r:r['sn']);P=search.Path(geo,b['t'],b['o']);p=np.array([c['x'],c['y']]);v=np.array([c['vx'],c['vy']])
C=np.stack([np.interp(b['tf'],b['t'],P.C[:,k]) for k in (0,1)],1);xy=p+v*(b['tf']-P.tref)[:,None]+C/c['dist']
m=inject.models([(xy[:,0],xy[:,1])],[1.],E,b)[...]
def run(F):
    D,W,*_=prep.process(b['M']-F*m,A,b['mask'],b['t']);return D,W
def meas(D,W):
    n,e=Tester(D,W,P).nd(p,v,c['dist']);return n.sum()/e.sum()
F0=.9;D,W=run(F0);f1=meas(D,W);F=F0*c['flux']/(c['flux']-f1);D,W=run(F);print(sec,'filter flux',c['flux'],'-> true flux %.3f e/s'%F,'T=%.2f'%(20.44-2.5*np.log10(F)),'resid',meas(D,W),flush=True)
out,T=full(D,W,b['t'],b['o'],geo,nthr=NT);json.dump({'F':F,'fwd':out[1],'rev':out[-1],'tref':P.tref},open(f'{ROOT}/work/{sec}_sub.json','w'))
for sg,nm in ((1,'FWD'),(-1,'REV')):
    L=out[sg];print(sec,nm,'sn>=7',sum(r['sn']>=7 for r in L),'sn>=7&ok',sum(r['sn']>=7 and r['ok'] for r in L),'>=6&ok',sum(r['sn']>=6 and r['ok'] for r in L),'lsn>=5.5&ok',sum(r['ok'] for r in L),f'{time.time()-t0:.0f}s');show(L,6)
