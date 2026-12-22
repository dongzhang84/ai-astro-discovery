# link weaker candidates across sectors with bound orbits; mode real / control lists
# pair (A,B) -> 8 observables, 6 params; keep chi2 ok, predict third sector and measure S there.
import sys,numpy as np,itertools
from multiprocessing import Pool
from scipy.optimize import least_squares
from common import *; from orbit import *; import joint; from joint import SC,NN
SG=np.array([.35,.35,.045,.045]); TH=5.0
def prep(mode):
    C={}
    for s in SECT:
        c=np.load(f'work/cand2_{s}_{mode}_0.npy'); c=c[(c[:,1]>TH)&(c[:,0]>=1)]; keep=[]
        c=c[np.abs(c[:,4])>.25]   # slowest grid column = variable stars
        for r in c[np.argsort(-c[:,1])]:
            if not any(np.hypot(r[2]-k[2],r[3]-k[3])<3 and np.hypot(r[4]-k[4],r[5]-k[5])<.3 for k in keep): keep.append(r)
        C[s]=np.array(keep)
    return C
def pred(p,s,t0):
    t,xb=joint.D[s][2:4]; tt=np.array([-10,0,10.]); X=np.stack([np.interp(t0+tt,t,xb[:,k]) for k in range(3)],1); a,b=joint.D[s][4].vec2pix(topo(p,t0+tt,X)); return np.array([a[1],b[1],(a[2]-a[0])/20,(b[2]-b[0])/20])
def one(a):
    s1,r1,s2,r2=a
    if joint.D is None: joint.init()
    g1,g2=joint.D[s1][4],joint.D[s2][4]; p1=np.array(g1.pix2sky(r1[2],r1[3]));p2=np.array(g2.pix2sky(r2[2],r2[3])); T=(r2[6]-r1[6]); c=np.cos(np.radians(38.5)); m=np.array([(p2[0]-p1[0])*c,p2[1]-p1[1]])*3600/T
    # both sectors observed near opposition: quick rejection using distance from velocity
    pm=p1+(p2-p1)*(EP-r1[6])/T; best=None
    def res(p): return np.r_[(pred(p,s1,r1[6])-r1[2:6])/SG,(pred(p,s2,r2[6])-r2[2:6])/SG,p[5]/.004]
    for d in (30.,60.,150.):
        if m@m/206264.8**2*d*d/2>1.3*GM/d: continue
        try: r=least_squares(res,[pm[0],pm[1],d,m[0],m[1],0],x_scale=SC,max_nfev=12,bounds=([-360,-90,15,-60,-60,-.02],[720,90,1500,60,60,.02]))
        except Exception: continue
        if best is None or r.cost<best.cost: best=r
        if r.cost<8: break
    if best is None or 2*best.cost>14: return None
    p=best.x; r,v=state(p)
    if v@v/2>GM/p[2]: return None
    # local pixel-level polish of total L
    from scipy.optimize import minimize
    q=minimize(lambda q:-joint.lp(q,p),np.zeros(6),method='Nelder-Mead',options=dict(maxiter=250,xatol=.02,fatol=.05,initial_simplex=np.vstack([np.zeros(6),np.eye(6)*1.])))
    p=p+q.x*SC; o=joint.parts(p); return np.r_[-q.fun*2,[o[s][0]/max(o[s][1],1e-9)**.5/NN[s] for s in SECT],[o[s][1] for s in SECT],r1[1],r2[1],2*best.cost,p,elements(p)]
if __name__=='__main__':
    mode=sys.argv[1]; C=prep(mode); print(mode,{s:len(C[s]) for s in SECT}); jobs=[]
    for s1,s2 in itertools.combinations(SECT,2):
        g1,g2=Geo(s1),Geo(s2)
        for r1 in C[s1]:
            for r2 in C[s2]:
                if np.hypot(*(r1[4:6]-r2[4:6]))<.9 and max(r1[1],r2[1])<9:
                    a=np.array(g1.pix2sky(r1[2],r1[3]));b=np.array(g2.pix2sky(r2[2],r2[3])); mu=np.hypot((b[0]-a[0])*.78,b[1]-a[1])*3600/(r2[6]-r1[6]); 
                    d=175/max(.3,min(abs(r1[4]),abs(r2[4]))); 
                    if mu<1.42*.0172021*206265/d**1.5*1.6+3: jobs.append((s1,r1,s2,r2))
    print('pairs',len(jobs),flush=True); 
    with Pool(int(sys.argv[2])) as P: o=[x for x in P.imap_unordered(one,jobs,chunksize=8) if x is not None]
    o=np.array(sorted(o,key=lambda x:-x[0])); np.save(f'work/link_{mode}.npy',o); print('linked',len(o))
    np.set_printoptions(linewidth=220,suppress=True)
    for x in o[:12]: print('sumS2 %.1f S'%x[0],x[1:4].round(2),'W',x[4:7].round(0),'chi2 %.1f'%x[9],'d %.1f'%x[12],'a,e,i',x[16:19].round(2))
