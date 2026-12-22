import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(5,3,figsize=(22,24))
for k,s in enumerate(['s0019','s0059','s0073']):
    d=np.load(f'data/{s}.npz'); F=d['flux'].astype(float); t=d['jd_tdb']; t=t-t[0]
    M=np.median(F,0); D=F-M
    ax[0,k].imshow(np.log10(M-M.min()+5),origin='lower',cmap='gray'); ax[0,k].set_title(s)
    faint=M<np.percentile(M,50)
    bg=np.median(D[:,faint],1); ax[1,k].plot(t,bg,'.',ms=2); ax[1,k].set_ylim(-20,100)
    gy,gx=np.gradient(M); m=M<5000
    A=np.stack([np.ones(m.sum()),gx[m],gy[m],M[m]],1); w=1/np.sqrt(M[m]); 
    c=np.linalg.lstsq(A*w[:,None],(D[:,m]*w).T,rcond=None)[0]
    ax[2,k].plot(t,-c[1],'.',ms=2);ax[2,k].plot(t,-c[2],'.',ms=2);ax[2,k].set_ylim(-.1,.1)
    ax[3,k].plot(t,c[3],'.',ms=2)
    R=(D[:,m].T-A@c)
    r=np.zeros_like(D); r[:,m]=R.T
    sd=1.4826*np.median(np.abs(np.diff(r,axis=0)),0)/2**.5
    e=np.median(d['err'],0); print(s,'diff noise/err faint',np.median(sd[faint]/e[faint]), 'std/err',np.median(r.std(0)[faint]/e[faint]))
    ax[4,k].plot(t,r[:,faint].std(1),'.',ms=2); ax[4,k].set_ylim(0,4)
plt.tight_layout(); plt.savefig('work/look2.png',dpi=50)
