"""L3 data: download every 30-min full-frame image of one TESS CCD from the public MAST bucket on AWS,
keep only the calibrated science pixels (2048 x 2048, float32) in one memory-mapped array, keep each frame's
header (WCS shifted to the cropped array), and delete the downloaded file. Parallel, restartable.
Usage: python l3_fetch.py file_list.txt out_dir"""
import sys, os, io, time, numpy as np, requests, csv
from astropy.io import fits
from concurrent.futures import ThreadPoolExecutor
lst, out = sys.argv[1:3]; os.makedirs(out, exist_ok=True)
keys = sorted(l.split()[0] for l in open(lst) if l.strip()); N = len(keys)
C0, R0 = 44, 0                       # first science column / row (0-based)
F = np.lib.format.open_memmap(f'{out}/flux.npy', mode='r+' if os.path.exists(f'{out}/flux.npy') else 'w+', dtype=np.float32, shape=(N, 2048, 2048))
hdir = f'{out}/headers'; os.makedirs(hdir, exist_ok=True)
def one(i):
    hf = f'{hdir}/{i:04d}.hdr'
    if os.path.exists(hf): return i, 0
    for k in range(5):
        try:
            r = requests.get('https://stpubdata.s3.amazonaws.com/' + keys[i], timeout=120); r.raise_for_status(); break
        except Exception as e:
            if k == 4: raise
            time.sleep(5*(k+1))
    with fits.open(io.BytesIO(r.content)) as h:
        F[i] = h[1].data[R0:R0+2048, C0:C0+2048].astype(np.float32)
        H = h[1].header.copy(); H['HAS_WCS'] = 'CRPIX1' in H
        if H['HAS_WCS']: H['CRPIX1'] -= C0; H['CRPIX2'] -= R0
        H['FILENAME'] = os.path.basename(keys[i]); H['CROP_C0'] = C0; H['CROP_R0'] = R0
        for k in ('TSTART', 'TSTOP', 'DATE-OBS', 'DATE-END'):
            if k in h[0].header and k not in H: H[k] = h[0].header[k]
        H.tofile(hf + '.tmp', overwrite=True); os.replace(hf + '.tmp', hf)
    return i, len(r.content)
t0 = time.time(); done = 0; nb = 0
with ThreadPoolExecutor(8) as ex:
    for i, b in ex.map(one, range(N)):
        done += 1; nb += b
        if done % 50 == 0 or done == N: print(f'{done}/{N}  {nb/1e9:.1f} GB  {time.time()-t0:.0f} s', flush=True)
F.flush()
with open(f'{out}/frames.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['index', 'filename', 'tstart_btjd', 'tstop_btjd', 'quality', 'barycorr_d', 'has_wcs'])
    for i in range(N):
        H = fits.Header.fromfile(f'{hdir}/{i:04d}.hdr'); w.writerow([i, H['FILENAME'], H['TSTART'], H['TSTOP'], H.get('DQUALITY', ''), H.get('BARYCORR', ''), int(H.get('HAS_WCS', True))])
print('done', time.time()-t0, 's')
