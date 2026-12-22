import numpy as np
from astropy.io import fits
from astropy.table import Table
for s in ['s0019','s0059','s0073']:
    d=np.load(f'data/{s}.npz')
    print('=====',s)
    for k in d.files:
        a=d[k]; print(k,a.shape,a.dtype, a if a.size<4 else (np.nanmin(a),np.nanmedian(a),np.nanmax(a), 'nan',np.isnan(a).sum() if a.dtype.kind=='f' else ''))
    t=d['jd_tdb']; dt=np.diff(t); print('gaps',[(round(t[i]-t[0],2),round(dt[i],3)) for i in np.where(dt>0.05)[0]],'med dt',np.median(dt))
    print('tess',d['tess_xyz_au'][[0,-1]])
    h=fits.open(f'data/{s}_wcs.fits'); h.info()
    print(repr(h[1].header if len(h)>1 else h[0].header))
    for x in h: print(x.name,x.header.get('X0'),x.header.get('Y0'))
    g=Table.read(f'data/{s}_gaia.fits'); print(g.info()); print(g[:3])
