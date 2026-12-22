"""Fast vetting of all peaks (no refinement). usage: vet_all.py peaksfile thr sign(+1/-1) out"""
import numpy as np, sys, os
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
C = None
def init(sign):
    global C
    from refine import Cube
    C = Cube(); C.sign = sign

def stats(p):
    x0, y0, vx, vy, s0 = p
    xs, ys = C.track(p[:4])
    C.load_box(xs, ys)
    if C.sign < 0: C.Rb = -C.Rb
    num, den = C.phot(xs, ys, clip=5.0)
    ok = den > 0
    D = den.sum()
    if D <= 0: return [x0, y0, vx, vy, s0] + [0] * 9
    snr = num.sum() / np.sqrt(D); F = num.sum() / D
    q = np.array_split(np.arange(len(xs)), 4)
    fq = []; eq = []; sq = []
    for i in q:
        d = den[i].sum()
        fq.append(num[i].sum() / d if d > 0 else 0); eq.append(1 / np.sqrt(d) if d > 0 else 1e9)
        sq.append(num[i].sum() / np.sqrt(d) if d > 0 else 0)
    fq, eq = np.array(fq), np.array(eq)
    chi2q = float(np.sum(((fq - F) / eq)**2))
    contrib = np.sort(num)[::-1]
    top3 = contrib[:3].sum() / max(num.sum(), 1e-9)
    so = [num[C.ob == o].sum() / np.sqrt(den[C.ob == o].sum()) if den[C.ob == o].sum() > 0 else 0 for o in (0, 1)]
    return [x0, y0, vx, vy, s0, snr, F, chi2q, top3, so[0], so[1], min(sq), ok.mean(), 0]

if __name__ == '__main__':
    P = np.load(W + sys.argv[1]); thr = float(sys.argv[2]); sign = int(sys.argv[3])
    P = P[P[:, 4] > thr]
    print(len(P), 'peaks', flush=True)
    with Pool(12, initializer=init, initargs=(sign,)) as pool:
        out = pool.map(stats, list(P), chunksize=20)
    np.save(W + sys.argv[4], np.array(out))
    print('done')
