"""every PS1 warp that covers the predicted position: cutout at A, plus same position on another night (same filter)"""
from nbody import *; import requests,json,io,warnings; from astropy.io import fits; from astropy.wcs import WCS
from concurrent.futures import ThreadPoolExecutor
warnings.filterwarnings('ignore'); os.makedirs('work2/cut',exist_ok=True)
B=np.load('work2/best.npz')['rows']; sg=np.hypot(np.maximum(np.hypot(B[:,3],B[:,4])/2**.5,.02),.08)
p,cv,r,z=fit(B[:,5],B[:,1],B[:,2],sg); np.savez('work2/orbit1.npz',p=p,cv=cv)
L=json.load(open('work2/expo.json')); mj=np.array(sorted({float(x[1]) for x in L})); a,d=predN(p,mj); g=np.array([(x[3],x[4]) for x in L]); lm=np.array([float(x[1]) for x in L])
keep=[k for k in range(len(mj)) if (np.hypot((g[lm==mj[k],0]-a[k])*.78,g[lm==mj[k],1]-d[k])<.6).any()]
nights={}
for k in keep: nights.setdefault(int(mj[k]),[]).append(k)
S=requests.Session()
def get(u,**q):
    for i in range(4):
        try:
            r=S.get(u,params=q,timeout=90)
            if r.status_code==200: return r.content
        except Exception as e: pass
        time.sleep(2+3*i)
    return b''
import time
def lst(n):
    k=nights[n][0]; t=get('https://ps1images.stsci.edu/cgi-bin/ps1filenames.py',ra='%.5f'%a[k],dec='%.5f'%d[k],type='warp').decode()
    return n,[x.split() for x in t.splitlines()[1:]]
with ThreadPoolExecutor(4) as X: R=dict(X.map(lst,nights))
jobs=[]
for n,rows in R.items():
    now=[x for x in rows if int(float(x[5]))==n]; seen=set()
    for x in now:
        t=float(x[5]); 
        if (x[4],x[5]) in seen: continue
        seen.add((x[4],x[5])); aa,dd=predN(p,t); 
        ref=sorted([y for y in rows if y[4]==x[4] and abs(float(y[5])-t)>2],key=lambda y:abs(float(y[5])-t))[:1]
        jobs.append((t,x[4],aa[0],dd[0],x[7],'A')); jobs+=[(t,x[4],aa[0],dd[0],y[7],'R') for y in ref]
print('nights',len(nights),'jobs',len(jobs))
def cut(j):
    f='work2/cut/%.5f_%s_%s.fits'%(j[0],j[1],j[5])
    if not os.path.exists(f):
        c=get('https://ps1images.stsci.edu/cgi-bin/fitscut.cgi',red=j[4],ra='%.6f'%j[2],dec='%.6f'%j[3],size='100',format='fits')
        if c[:6]!=b'SIMPLE': return j,None
        open(f,'wb').write(c)
    return j,f
with ThreadPoolExecutor(4) as X: O=list(X.map(cut,jobs))
json.dump(O,open('work2/cuts.json','w')); print('ok',sum(f is not None for _,f in O),'exposures',sum(j[5]=='A' for j,_ in O))
f=[f for _,f in O if f][0]; h=fits.open(f); h.info(); print(repr(h[0].header)[:6000])
