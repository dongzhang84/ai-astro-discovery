import numpy as np, sys; sys.path.insert(0,'/Users/dong/Projects/tno2-blind/src')
from cuts2 import passes
import os; W=os.environ.get('TNO_WORK','/Users/dong/Projects/tno2-blind/work/')
F=[];R=[]
for tag in sys.argv[1:]:
    d=np.load(W+f'recovery_{tag}.npy',allow_pickle=True).item(); F.append(d['fakes']); R.append(d['ref'])
f=np.vstack(F); r=np.vstack(R)
corner=(f[:,0]>1500)&(f[:,1]<500)
edge=(f[:,0]<5)|(f[:,0]>2042)|(f[:,1]<5)|(f[:,1]>2042)
pos_ok=np.hypot(r[:,5]-f[:,0],r[:,6]-f[:,1])<2.5
v_ok=np.hypot(r[:,7]-f[:,2],r[:,8]-f[:,3])<0.25
mag=20.20-2.5*np.log10(f[:,4])
out=[]
for thr in [13.0,12.0]:
    rec=passes(r,thr)&pos_ok&v_ok&~corner&~edge   # the real pipeline skipped the glint corner
    print(f'threshold {thr}: all fakes n={len(f)} (corner {corner.sum()} counted as part of the CCD)')
    for lo in np.arange(19.4,23.0,0.4):
        s_=(mag>=lo)&(mag<lo+0.4)
        if s_.sum()==0: continue
        k=rec[s_].sum(); n=s_.sum()
        print(f'  RP {lo:.1f}-{lo+0.4:.1f}: n={n:3d} recovered={k:3d} frac={k/n:.2f}  (excl. corner {rec[s_&~corner].mean():.2f})  median refined SNR {np.median(r[s_,9]):.1f}')
        out.append([thr,lo,lo+0.4,n,k])
    for vlo,vhi in [(-9.5,-6),(-6,-3),(-3,-1)]:
        s_=(mag<20.8)&(f[:,2]>=vlo)&(f[:,2]<vhi)
        print(f'  RP<20.8, vx in [{vlo},{vhi}): n={s_.sum()} frac={rec[s_].mean():.2f}')
np.save(W+'recovery_table.npy',np.array(out))
