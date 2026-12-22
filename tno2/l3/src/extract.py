"""Extract peaks from max-SNR maps. usage: extract.py tag thr [neg]"""
import os
import numpy as np, sys
from scipy import ndimage
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')

def peaks(tag, thr, neg=False, merge_r=12, merge_dv=1.0):
    m = np.load(W + f'maps_{tag}.npz'); V = np.load(W + f'vgrid_{tag}.npy')
    B = -m['worst'] if neg else m['best']; I = m['iworst'] if neg else m['ibest']
    B = np.where(np.isfinite(B), B, 0)
    lm = (ndimage.maximum_filter(B, 9) == B) & (B > thr)
    ys, xs = np.nonzero(lm)
    s = B[ys, xs]; o = np.argsort(-s)
    keep = []
    for i in o:
        v = V[I[ys[i], xs[i]]]
        dup = False
        for k in keep:
            if abs(xs[k] - xs[i]) < merge_r and abs(ys[k] - ys[i]) < merge_r and np.hypot(*(V[I[ys[k], xs[k]]] - v)) < merge_dv:
                dup = True; break
        if not dup: keep.append(i)
    keep = np.array(keep, int)
    out = np.array([[xs[i], ys[i], V[I[ys[i], xs[i]]][0], V[I[ys[i], xs[i]]][1], B[ys[i], xs[i]]] for i in keep])
    return out

if __name__ == '__main__':
    tag = sys.argv[1]; thr = float(sys.argv[2]); neg = len(sys.argv) > 3
    P = peaks(tag, thr, neg)
    np.save(W + f'peaks_{tag}{"_neg" if neg else ""}.npy', P)
    print(len(P), 'peaks')
    for r in P[:60]: print(np.round(r, 2))
