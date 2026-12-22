"""list real PS1 single exposures covering the track; keep tiles the object could occupy during a real exposure"""
from pred import *; import requests; from concurrent.futures import ThreadPoolExecutor
T=np.load('work2/tiles.npy'); cd=np.cos(np.radians(38.5))
g=np.array([(x,y) for x in np.arange(67.6,77.2,.3) for y in np.arange(38.0,39.05,.2)])
g=g[[np.hypot((T[:,0]-c[0])*cd,T[:,1]-c[1]).min()<.17 for c in g]]; print('positions',len(g))
def f(c):
    for k in range(3):
        r=requests.get('https://ps1images.stsci.edu/cgi-bin/ps1filenames.py?ra=%.3f&dec=%.3f&type=warp'%tuple(c),timeout=120)
        if r.status_code==200: return [(x.split()[4],x.split()[5],x.split()[7],c[0],c[1]) for x in r.text.splitlines()[1:]]
    print('fail',c); return []
with ThreadPoolExecutor(4) as X: L=sum(X.map(f,g),[])
import json; json.dump(L,open('work2/expo.json','w')); mj=np.array([float(x[1]) for x in L]); pos=np.array([(x[3],x[4]) for x in L]); print('rows',len(L),mj.min(),mj.max())
ch=np.load('work/chain_v2.npy')[::60,:6]; um=np.unique(mj); P=pred(ch,um); a=P[:,0].mean(0);d=P[:,1].mean(0);sa=P[:,0].std(0)
near=np.zeros(len(L),bool); need={}
for i in range(len(L)):
    k=np.searchsorted(um,mj[i]); w=4.5*sa[k]
    if abs(pos[i,0]-a[k])<w+.35 and abs(pos[i,1]-d[k])<.3:
        near[i]=1
        x=np.arange(a[k]-w-.06,a[k]+w+.061,.02)
        for v in (-.05,0,.05):
            D=np.hypot((x[:,None]-T[None,:,0])*cd,d[k]+v-T[None,:,1]); 
            for j in D.argmin(1): need[j]=max(need.get(j,0),mj[i])
print('near exposures',len(set(mj[near]))); n,b=np.histogram(sorted(set(mj[near])),np.arange(54900,57300,100)); print(list(zip(b.astype(int),n)))
o=sorted(need,key=lambda j:-need[j]); np.save('work2/need.npy',T[o]); print('tiles needed',len(o),'of',len(T))
