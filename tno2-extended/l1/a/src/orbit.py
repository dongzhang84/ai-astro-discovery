from link import *
rows=json.load(open(f'{ROOT}/work/cands.json'));ss=setup();mm={sec:max((r for r in rows if r['sector']==sec),key=lambda r:r['sn_full']) for sec in SECT}
# 误差：植入源 S/N>10 的实测散布，加 WCS 系统差
for sec in SECT:
    g=[r for r in json.load(open(f'{ROOT}/work/{sec}_rec.json')) if r['inrange'] and r['c']['sn']>10];q=lambda a:1.4826*np.median(abs(np.array([r['c'][a]-r[a] for r in g])));print(sec,'植入误差 x %.3f y %.3f vx %.4f vy %.4f'%tuple(q(a) for a in('x','y','vx','vy')),'偏差',[round(float(np.median([r['c'][a]-r[a] for r in g])),3) for a in ('x','y','vx','vy')])
SP,SVV=.12,.012
D={s:np.array([mm[s]['x_fit'],mm[s]['y_fit'],mm[s]['vx_pix_day'],mm[s]['vy_pix_day']]) for s in SECT};sg=np.array([SP,SP,SVV,SVV]);t0=ss['s0059'].t;U=ss['s0059'].P.om
def pred(p,sec):
    s=ss[sec];r,v=prop(p[:3],p[3:]*1e-3,s.t-t0);w=r-s.P.om;x,y=s.geo.toxy(w/np.linalg.norm(w));return np.r_[x,y,motion(s,r,v)]
def fit(use,D,p0=None):
    if p0 is None:
        u=ss['s0059'].geo.tou(*D['s0059'][:2]);r=U+56*u;v=np.cross(EC,r);v=v/np.linalg.norm(v)*np.sqrt(MU/57);p0=np.r_[r,v*1e3]
    return least_squares(lambda p:np.concatenate([(pred(p,s)-D[s])/sg for s in use]),p0,x_scale=[1,1,1,.3,.3,.3],xtol=1e-12,ftol=1e-12)
EC=np.array([0,-np.sin(EPS),np.cos(EPS)]);rng=np.random.default_rng(2);res={}
for use in (SECT,SECT[:2],[SECT[0],SECT[2]],SECT[1:]):
    f=fit(use,D);nd=4*len(use);out=[];miss=[s for s in SECT if s not in use];pm=[]
    for k in range(300):
        q=fit(use,{s:pred(f.x,s)+rng.normal(size=4)*sg for s in use},f.x).x;r,v=q[:3],q[3:]*1e-3;out.append((np.linalg.norm(r-U),np.linalg.norm(r),*inject.elements(r,v,MU)));pm+= [pred(q,s) for s in miss]
    out=np.array(out);r,v=f.x[:3],f.x[3:]*1e-3;b=np.array([np.linalg.norm(r-U),np.linalg.norm(r),*inject.elements(r,v,MU)]);qq=np.percentile(out,[16,84],axis=0);ok=out[:,2]>0
    print(use,'chi2 %.1f / dof %d'%(2*f.cost,nd-6),'束缚比例',ok.mean());
    for n,bb,l,h in zip(('观测距离','日心(质心)距','a','e','i'),b,*qq):print('   %s %.2f [%.2f, %.2f]'%(n,bb,l,h),end='')
    Qp=out[:,2]*(1-out[:,3]);print('   q %.2f'%(b[2]*(1-b[3])),np.percentile(Qp,[16,84]).round(2))
    for s in miss:print('   预测',s,pred(f.x,s).round(2),'±',np.std(pm,axis=0).round(2),'实测',D[s].round(2))
    if len(use)==3:
        h=np.cross(inject.ecl(r),inject.ecl(v));O=np.degrees(np.arctan2(h[0],-h[1]))%360;print('   Omega %.2f'%O,'残差/σ',f.fun.round(1));res=dict(chi2=2*f.cost,best=list(b),lo=list(qq[0]),hi=list(qq[1]),q=float(b[2]*(1-b[3])),qlo=float(np.percentile(Qp,16)),qhi=float(np.percentile(Qp,84)),Omega=float(O),state=list(f.x),epoch=t0)
json.dump(res,open(f'{ROOT}/work/orbit.json','w'))
