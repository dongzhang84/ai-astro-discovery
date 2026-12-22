"""download all PS1 detections along the predicted track +-0.075 deg (all epochs: needed to flag stationary sources)"""
from pred import *; import requests,time,threading
from concurrent.futures import ThreadPoolExecutor
os.makedirs('work2/det',exist_ok=True)
ch=np.load('work/chain_v2.npy'); ps=ch[::60,:6]
m=np.arange(54980,57200,1.); P=pred(ps,m); a,d=P[:,0].mean(0),P[:,1].mean(0); sa=P[:,0].std(0)
t,xb=obs(m); s=-xb; s/=np.linalg.norm(s,axis=1)[:,None]; el=np.degrees(np.arccos((unit(a,d)*s).sum(1))); ok=el>50
# points to be covered: track x along-track range x cross offsets
pts=[]
for k in np.where(ok)[0]:
    for u in np.arange(-4.5*sa[k]-.06,4.5*sa[k]+.061,.02):
        for v in (-.06,-.03,0,.03,.06): pts.append((a[k]+u,d[k]+v))
pts=np.array(pts); q=np.round(pts/[.01,.01]).astype(int); q=np.unique(q,axis=0)*.01; print('points',len(q),'area deg2 ~',len(q)*1e-4*.78)
R=.08; cd=np.cos(np.radians(38.5)); st=R*.96
cen=[]; j=0
for y in np.arange(q[:,1].min(),q[:,1].max()+st*1.5,st*1.5):
    for x in np.arange(q[:,0].min()-.1,q[:,0].max()+.2,st*3**.5/cd): cen.append((x+(j%2)*st*3**.5/2/cd,y))
    j+=1
cen=np.array(cen); D=np.hypot((q[:,None,0]-cen[None,:,0])*cd,q[:,None,1]-cen[None,:,1]); near=D.argmin(1); print('max gap',D.min(1).max()); use=cen[np.unique(near)]; print('tiles',len(use)); np.save('work2/tiles.npy',use)
C='&columns=[objID,detectID,ra,dec,raErr,decErr,obsTime,filterID,psfFlux,psfFluxErr,psfQfPerfect,infoFlag,infoFlag2,infoFlag3,imageID]'
tot=[0,0]
def get(c):
    f='work2/det/%.4f_%.4f.csv'%tuple(c)
    if os.path.exists(f): return
    for k in range(5):
        try:
            r=requests.get('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv?ra=%.5f&dec=%.5f&radius=%.3f&pagesize=100000'%(c[0],c[1],R)+C,timeout=300)
            if r.status_code==200:
                n=r.text.count('\n'); open(f,'w').write(r.text); tot[0]+=1; tot[1]+=len(r.content)
                if n>49000 or tot[0]%25==0: print(f,n,tot,flush=True)
                return
            print(f,r.status_code,r.text[:100],flush=True)
        except Exception as e: print(f,repr(e)[:150],flush=True)
        time.sleep(5*(k+1))
    print('FAILED',f)
use=np.load('work2/need.npy') if os.path.exists('work2/need.npy') else use
if len(sys.argv)>1:
    with ThreadPoolExecutor(4) as X: list(X.map(get,use))
    print('done',tot)
