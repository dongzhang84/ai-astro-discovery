"""植入找回率：每批 12 个，加到原始组图后走完整的减星/清理/检验。
搜索只在真值最近的搜索网格点上开始精化（门限不变），另用 blind 模式整场盲搜验证等价"""
from cand import *
import prep
sec=sys.argv[1];nb=int(sys.argv[2]);blind=len(sys.argv)>3;b=dict(np.load(f'{ROOT}/work/{sec}_base.npz'));E=np.load(f'{ROOT}/work/{sec}_clean.npz')['E'];A=np.load(f'{ROOT}/work/{sec}_A.npy');geo=Geo(sec);P=search.Path(geo,b['t'],b['o']);res=[]
for k in range(nb):
    rng=np.random.default_rng(1000+k);orb=[inject.rand_orbit(rng,geo,P.om) for _ in range(12)];Tm=rng.uniform(19.7,22.2,12);F=10**(-.4*(Tm-20.44))
    tr=[inject.track(r,v,P.tref,b['tf'],b['of'],geo) for r,v,_ in orb];D,W,*_=prep.process(b['M']+inject.models(tr,F,E,b),A,b['mask'],b['t'])
    if blind:out,T=full(D,W,b['t'],b['o'],geo,signs=(1,),nthr=int(os.environ.get('NTH','4')))
    else:T=Tester(D,W,P)
    for (r,v,i),f,tm in zip(orb,F,Tm):
        x,y=inject.track(r,v,P.tref,b['t'],b['o'],geo);d=i['d'];q=np.c_[x,y]-P.C/d;c=np.polyfit(P.dt,q,1);v0,p0=c[0],c[1];g=dict(i,T=tm,F=f,vx=v0[0],vy=v0[1],batch=k)
        rr=np.hypot(*v0);g['inrange']=bool(1<=rr<=6)
        if blind:
            near=[c for c in out[1] if np.hypot(c['x']-p0[0],c['y']-p0[1])<2.5 and np.hypot(c['vx']-v0[0],c['vy']-v0[1])<.25];z=max(near,key=lambda c:c['sn']) if near else None
        else:
            p1=np.rint(p0*OS)/OS;v1=np.rint(v0/.04)*.04;z=T.test((0,*p1,*v1,float(P.dist(*v1)[0])),1)
        g['c']=z;res.append(g)
    json.dump(res,open(f'{ROOT}/work/{sec}_rec{"_blind" if blind else ""}.json','w'));print(sec,k,flush=True)
