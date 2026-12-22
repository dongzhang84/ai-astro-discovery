"""Pass 1: per-orbit per-pixel median template, subtract, bin in time (NBIN frames).
Outputs work/resid_bin.npy (Nb,2048,2048) float32, work/template.npy (2,2048,2048), work/bins.npz"""
import numpy as np, sys, os, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from geom import frames, D
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
NBIN = 6
STRIP = 64

def make_bins():
    f = frames()
    good = ~np.isin(f['quality'], [36, 2084])
    orbit = (np.arange(1155) >= 571).astype(int)
    bins = []
    for o in (0, 1):
        idx = np.where(good & (orbit == o))[0]
        lo, hi = idx.min(), idx.max()
        for s in range(lo, hi + 1, NBIN):
            m = idx[(idx >= s) & (idx < s + NBIN)]
            if len(m) >= 3:
                bins.append(m)
    t = np.array([f['jd_tdb_spacecraft'][m].mean() for m in bins])
    ob = np.array([orbit[m[0]] for m in bins])
    return f, good, orbit, bins, t, ob

def work(y0):
    f, good, orbit, bins, t, ob = make_bins()
    F = np.load(D + 'flux.npy', mmap_mode='r')
    A = np.asarray(F[:, y0:y0 + STRIP, :], dtype=np.float32)
    tmpl = np.zeros((2,) + A.shape[1:], np.float32)
    for o in (0, 1):
        sel = good & (orbit == o)
        tmpl[o] = np.median(A[sel], axis=0)
    R = np.lib.format.open_memmap(W + 'resid_bin.npy', mode='r+')
    for k, m in enumerate(bins):
        R[k, y0:y0 + STRIP] = A[m].mean(0) - tmpl[ob[k]]
    T = np.lib.format.open_memmap(W + 'template.npy', mode='r+')
    T[:, y0:y0 + STRIP] = tmpl
    R.flush(); T.flush()
    return y0

if __name__ == '__main__':
    f, good, orbit, bins, t, ob = make_bins()
    print('nbins', len(bins), flush=True)
    np.savez(W + 'bins.npz', t=t, ob=ob, n=np.array([len(m) for m in bins]),
             members=np.array([np.pad(m, (0, NBIN - len(m)), constant_values=-1) for m in bins]))
    np.lib.format.open_memmap(W + 'resid_bin.npy', mode='w+', dtype=np.float32, shape=(len(bins), 2048, 2048))
    np.lib.format.open_memmap(W + 'template.npy', mode='w+', dtype=np.float32, shape=(2, 2048, 2048))
    t0 = time.time()
    with Pool(8) as p:
        for y0 in p.imap_unordered(work, range(0, 2048, STRIP)):
            print('done', y0, time.time() - t0, flush=True)
