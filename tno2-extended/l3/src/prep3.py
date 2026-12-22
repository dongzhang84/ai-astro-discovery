"""Pass 3: mask, matched filter. psi_t = conv(res_t/sigp^2, K)/st_t^2 (clipped at +-5 sigma per bin),
Phi = conv(mask/sigp^2, K^2); Phis = smoothed Phi (used as search denominator)."""
import os
import numpy as np, time
from scipy import ndimage
from concurrent.futures import ThreadPoolExecutor
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
SIG = 0.75
yy, xx = np.mgrid[-3:4, -3:4]
K = np.exp(-(xx**2 + yy**2) / (2 * SIG**2)); K /= K.sum()
np.save(W + 'kernel.npy', K)
sigp = np.load(W + 'sigp.npy'); st = np.load(W + 'st.npy')
loc = ndimage.median_filter(sigp[::4, ::4], 17)
loc = ndimage.zoom(loc, 4, order=1, grid_mode=True, mode='nearest')
mask = (sigp < 5 * loc)
# (no erosion: inverse-variance weighting handles moderately noisy pixels)
mask[:4, :] = mask[-4:, :] = False; mask[:, :4] = mask[:, -4:] = False
print('masked fraction', 1 - mask.mean())
ivar = np.where(mask, 1 / sigp**2, 0).astype(np.float32)
Phi = ndimage.convolve(ivar, K**2, mode='constant')
Phis = ndimage.zoom(ndimage.median_filter(Phi[::4, ::4], 9), 4, order=1, grid_mode=True, mode='nearest')
np.save(W + 'mask.npy', mask); np.save(W + 'Phi.npy', Phi); np.save(W + 'Phis.npy', Phis.astype(np.float32))
good = np.where(st < 2.5)[0]
print('bins used', len(good), 'of', len(st))
np.save(W + 'goodbins.npy', good)
R = np.load(W + 'res.npy', mmap_mode='r')
P = np.lib.format.open_memmap(W + 'psi.npy', mode='w+', dtype=np.float32, shape=(len(good), 2048, 2048))
sq = np.sqrt(Phi)
def one(j):
    k = good[j]
    p = ndimage.convolve(np.asarray(R[k]) * ivar, K, mode='constant') / st[k]**2
    lim = 5 * sq / st[k]
    P[j] = np.clip(p, -lim, lim)
with ThreadPoolExecutor(16) as ex: list(ex.map(one, range(len(good))))
P.flush(); print('done')
