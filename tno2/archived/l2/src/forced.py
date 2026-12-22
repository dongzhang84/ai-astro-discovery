from nbody import *; import json,warnings; from astropy.io import fits; from astropy.wcs import WCS; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
warnings.filterwarnings('ignore')
O=json.load(open('work2/cuts.json')); b=np.load('work2/best.npz')['rows']; yy,xx=np.mgrid[:100,:100]
h=fits.getheader(O[0][1]); print({k:h[k] for k in h if any(s in k for s in ('EXPTIME','BSOFT','BOFF','ZP','ZERO','SEEING','FWHM','MJD','PSCALE','RADE','EQUI'))})
import numpy as np
def meas(f,ra,de):
    h=fits.getheader(f); im=fits.getdata(f).astype(float)
    if 'BSOFTEN' in h and np.nanmax(abs(im))<60: s=im/1.0857362; im=h['BOFFSET']+h['BSOFTEN']*(np.exp(s)-np.exp(-s))
    h2=fits.Header({k:h[k] for k in ('CTYPE1','CTYPE2','CRVAL1','CRVAL2','CRPIX1','CRPIX2')}); h2['CD1_1']=-h['CDELT1'];h2['CD2_2']=h['CDELT2'];h2['CD1_2']=0.;h2['CD2_1']=0.
    x,y=WCS(h2).all_world2pix(ra,de,0); x,y=float(x),float(y); r=np.hypot(xx-x,yy-y); good=np.isfinite(im); bg=good&(r>15)&(r<45); 
    if bg.sum()<300 or (good&(r<5)).sum()<70: return dict(ok=0,im=im,x=x,y=y)
    m=np.median(im[bg]); s=1.4826*np.median(abs(im[bg]-m)); sg=1.2/.25/2.355
    def F(X,Y):
        q=np.hypot(xx-X,yy-Y); w=np.exp(-q*q/2/sg**2)/(2*np.pi*sg**2); k=good&(q<9); return ((im-m)*w)[k].sum()/(w[k]**2).sum()
    # empirical noise from blank positions (robust)
    th=np.linspace(0,2*np.pi,16,endpoint=False); e=np.array([F(x+R*np.cos(t),y+R*np.sin(t)) for R in (18,28,38) for t in th]); e=1.4826*np.nanmedian(abs(e-np.nanmedian(e)))
    f0=F(x,y); zp=25+2.5*np.log10(h['EXPTIME']); return dict(ok=1,im=im-m,s=s,x=x,y=y,snr=f0/e,mag=zp-2.5*np.log10(max(f0,1e-9)),lim=zp-2.5*np.log10(5*e),zp=h.get('HIERARCH FPA.ZP',h.get('FPA.ZP')))
rows={}
for j,f in O: rows.setdefault((j[0],j[1]),{})[j[5]]=(meas(f,j[2],j[3]),j)
out=[]; K=sorted(rows)
for k in K:
    A=rows[k]['A'][0]; R=rows[k].get('R',(dict(ok=0),))[0]; c=np.abs(b[:,5]-k[0])<.0015; q=b[c]
    print('%.5f %s'%k,('snr %5.1f mag %.2f lim5 %.2f'%(A['snr'],A['mag'],A['lim']) if A['ok'] else 'masked/no data      '),'| ref snr '+('%5.1f'%R['snr'] if R['ok'] else 'none'),'| CAT %.2f'%q[0,10] if len(q) else '')
    out.append((k[0],'grizy'.index(k[1])+1,A.get('snr',np.nan),A.get('mag',np.nan),A.get('lim',np.nan),R.get('snr',np.nan),len(q)))
np.save('work2/forced.npy',np.array(out)); nc=[k for k in K if (abs(b[:,5]-k[0])<.0015).any()]; print('cat matched to images',len(nc))
def mont(ks,fn):
    n=len(ks); fig,ax=plt.subplots((n+5)//6*2,6,figsize=(10,3.5*((n+5)//6))); ax=np.atleast_2d(ax)
    for a in ax.ravel(): a.axis('off')
    for i,k in enumerate(ks):
        for t,T in enumerate('AR'):
            if T not in rows[k]: continue
            M=rows[k][T][0]; a=ax[2*(i//6)+t,i%6]; im=M['im']; s=M.get('s',np.nanstd(im)) or 1; a.imshow(im,vmin=-2*s,vmax=6*s,cmap='gray_r',origin='lower'); a.set_xlim(M['x']-30,M['x']+30); a.set_ylim(M['y']-30,M['y']+30); a.add_patch(plt.Circle((M['x'],M['y']),7,fc='none',ec='r',lw=.6)); a.set_title(('A ' if T=='A' else 'other night ')+'%.2f %s'%k,fontsize=6)
    plt.tight_layout(pad=.3); plt.savefig(fn,dpi=110); plt.close()
mont(nc,'results2/cutouts.png')
