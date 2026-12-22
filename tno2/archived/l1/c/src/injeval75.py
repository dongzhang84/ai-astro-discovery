import numpy as np
from common import *
al=[]
for s,sd in [(s,sd) for s in SECT for sd in (1,2,3)]:
    tr=np.load(f'work/inj_{s}_{sd}.npy'); t=np.load(f'data/{s}.npz')['jd_tdb']; tm=(t[0]+t[-1])/2
    try: c=np.load(f'work/cand2_{s}_real_{sd}.npy')
    except Exception as e: print(s,'no result'); continue
    for r in tr:
        x=r[2]+r[4]*(c[:,6]-tm); y=r[3]+r[5]*(c[:,6]-tm); m=(np.hypot(c[:,2]-x,c[:,3]-y)<4)&(np.hypot(c[:,4]-r[4],c[:,5]-r[5])<.4); al.append((int(s[1:]),r[0],r[1],r[6],c[m,1].max() if m.any() else 0))
al=np.array(al); np.save('work/injeval.npy',al); print('T bins: n, frac S>7.5, median S  (in-field fraction>0.8)')
for nm,k in [('all',al[:,0]>0)]+[(s,al[:,0]==int(s[1:])) for s in SECT]+[('24-45au',al[:,1]<45),('45-100',(al[:,1]>45)&(al[:,1]<100)),('100-180',(al[:,1]>100)&(al[:,1]<180)),('180-300',al[:,1]>180)]:
    print(nm,[(a,int(q.sum()),round((al[q,4]>7.5).mean(),2),round(np.median(al[q,4]),1)) for a in (19.8,20.2,20.6,21,21.4,21.8) for q in [k&(al[:,3]>.8)&(al[:,2]>=a)&(al[:,2]<a+.4)] if q.any()])
b=al[(al[:,2]<20.6)&(al[:,4]<6.5)]; print('bright misses\n',b.round(2))
