"""chance rate: slide the final orbit by known offsets inside the downloaded area and count matches"""
from nbody import *; B=np.load('work2/ns.npy'); b=np.load('work2/best.npz')['rows']; sg=np.hypot(np.maximum(np.hypot(b[:,3],b[:,4])/2**.5,.02),.08)
p,cv,_,_=fit(b[:,5],b[:,1],b[:,2],sg); ut,iu=np.unique(np.round(B[:,5],5),return_inverse=True); a,d=predN(p,ut); cd=np.cos(np.radians(d[iu]))
x=(B[:,1]-a[iu])*cd*3600; y=(B[:,2]-d[iu])*3600; k=(abs(x)<200)&(abs(y)<200); x,y,n=x[k],y[k],np.floor(B[k,5])
c=[]; 
for dx in np.arange(-150,151,3.):
    for dy in np.arange(-150,151,3.):
        if np.hypot(dx,dy)<10: continue
        m=np.hypot(x-dx,y-dy)<.5; c.append((m.sum(),len(set(n[m]))))
c=np.array(c); m=np.hypot(x,y)<.5; print('final orbit <0.5":',m.sum(),'det',len(set(n[m])),'nights'); print('offsets',len(c),'mean det %.3f nights %.3f max nights %d'%(*c.mean(0),c[:,1].max()),np.bincount(c[:,1]))
