"""all catalogue rows within 1.5 arcsec of the refined orbit, no magnitude / stationarity cut"""
from nbody import *; import find; from scipy.spatial import cKDTree
A=find.load(); o=np.load('work2/orbit1.npz'); b=np.load('work2/best.npz')['rows']
ut,iu=np.unique(np.round(A[:,5],5),return_inverse=True); a,d=predN(o['p'],ut); cd=np.cos(np.radians(d[iu])); x=(A[:,1]-a[iu])*cd*3600; y=(A[:,2]-d[iu])*3600
k=np.where(np.hypot(x,y)<1.5)[0]; k=k[np.argsort(A[k,5])]; XY=np.stack([A[:,1]*.78,A[:,2]],1)*3600; T=cKDTree(XY); R=[]
for i in k:
    l=T.query_ball_point(XY[i],1.); n=len({int(t) for t in A[l,5]}-{int(A[i,5])}); m=-2.5*np.log10(A[i,7])+8.9 if A[i,7]>0 else 99
    print('%.5f f%d mag %.2f+-%.2f qf %.2f err %.2f res %.2f %.2f other nights %d %s'%(A[i,5],A[i,6],m,1.0857*A[i,8]/A[i,7],A[i,9],np.hypot(A[i,3],A[i,4])/2**.5,x[i],y[i],n,'USED' if (A[i,0]==b[:,0]).any() else '<-- new')); R.append(np.r_[A[i],m,n])
np.save('work2/extra.npy',np.array(R))
