"""Pass 2: spatial background removal per bin, per-pixel robust cubic detrend per orbit,
noise model var = sig_p(x,y)^2 * s_t^2, mask, matched filter -> psi cube.
Outputs: work/res.npy (detrended residual, e-/s), work/sigp.npy, work/st.npy, work/mask.npy,
         work/psi.npy (clipped psi = conv(res/sigp^2,PSF)/s_t^2), work/Phi.npy (conv(1/sigp^2,PSF^2))"""
import numpy as np, time, os
from scipy import ndimage
import numba as nb
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
t0 = time.time()
def log(*a): print(f'[{time.time()-t0:7.1f}]', *a, flush=True)

b = np.load(W + 'bins.npz'); t = b['t']; ob = b['ob']; NB = len(t)
R = np.load(W + 'resid_bin.npy')  # into memory, 3.2GB
log('loaded', R.shape)

# --- A: spatial background per bin: 32x32 block medians, smoothed, bilinear upsample
def bgsub(k):
    im = R[k]
    blk = im.reshape(64, 32, 64, 32).transpose(0, 2, 1, 3).reshape(64, 64, -1)
    med = np.median(blk, axis=2)
    med = ndimage.median_filter(med, 3, mode='nearest')
    full = ndimage.zoom(med, 32, order=1, mode='nearest', grid_mode=True)
    R[k] -= full
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(16) as ex: list(ex.map(bgsub, range(NB)))
log('bg done')

# --- B: per-pixel cubic detrend per orbit, frame weights, 2 iterations winsorizing
@nb.njit(parallel=True, cache=True)
def mad_cols(X, out):
    n, m = X.shape
    for j in nb.prange(m):
        v = np.abs(X[:, j].copy())
        out[j] = 1.4826 * np.median(v)

def frame_scale(Rs):
    # robust per-frame scale: median |R| over a pixel subsample
    sub = Rs[:, ::7, ::7].reshape(len(Rs), -1)
    return 1.4826 * np.median(np.abs(sub - np.median(sub, 1, keepdims=True)), 1)

st = frame_scale(R); st = st / np.median(st)
log('frame scale', np.round(st, 2))
for o in (0, 1):
    sel = np.where(ob == o)[0]
    x = (t[sel] - t[sel].mean()) / (t[sel].ptp() / 2)
    A = np.stack([np.ones_like(x), x, x**2, x**3], 1)
    w = 1 / st[sel]**2
    Aw = A * w[:, None]
    P = np.linalg.solve(A.T @ Aw, Aw.T)  # (4, n)
    for y0 in range(0, 2048, 128):
        Y = R[sel, y0:y0+128].reshape(len(sel), -1)
        C = P @ Y
        res = Y - A @ C
        for it in range(2):
            s = np.empty(Y.shape[1], np.float32)
            mad_cols(np.ascontiguousarray(res / st[sel, None]).astype(np.float32), s)
            bad = np.abs(res) > 3 * s[None] * st[sel, None]
            Yc = np.where(bad, A @ C, Y)
            C = P @ Yc
            res = Y - A @ C
        R[sel, y0:y0+128] = res.reshape(len(sel), 128, 2048)
log('detrend done')
# --- B2: second-stage cleanup per bin: 16-px block-median background, then column and row medians
def clean2(k):
    im = R[k]
    blk = im.reshape(128, 16, 128, 16).transpose(0, 2, 1, 3).reshape(128, 128, -1)
    med = ndimage.median_filter(np.median(blk, axis=2), 3, mode='nearest')
    im -= ndimage.zoom(med, 16, order=1, mode='nearest', grid_mode=True)
    im -= np.median(im, axis=0)[None, :]
    im -= np.median(im, axis=1)[:, None]
with ThreadPoolExecutor(16) as ex: list(ex.map(clean2, range(NB)))
log('clean2 done')
st = frame_scale(R); st = st / np.median(st)
log('frame scale after', np.round(st, 2))
# per-pixel sigma on normalized residuals
sigp = np.empty(2048 * 2048, np.float32)
for y0 in range(0, 2048, 256):
    blkn = (R[:, y0:y0+256] / st[:, None, None]).reshape(NB, -1).astype(np.float32)
    tmp = np.empty(blkn.shape[1], np.float32); mad_cols(blkn, tmp)
    sigp[y0*2048:(y0+256)*2048] = tmp
sigp = sigp.reshape(2048, 2048)
np.save(W + 'st.npy', st); np.save(W + 'sigp.npy', sigp)
np.save(W + 'res.npy', R)
log('saved res; sigp pct', np.percentile(sigp, [1, 10, 50, 90, 99, 99.9]))
