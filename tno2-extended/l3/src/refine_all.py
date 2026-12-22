"""Refine (x0,y0,vx,vy; gamma tied to vx) and vet peaks. usage: refine_all.py peaksfile thr sign out [skipcorner]"""
import numpy as np, sys, os
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/')
C = None
def init(sign):
    global C
    from refine import Cube
    C = Cube(); C.sign = sign
    orig = C.load_box
    def lb(*a, **k):
        orig(*a, **k)
        if C.sign < 0: C.Rb = -C.Rb
    C.load_box = lb

def one(p):
    try:
        q, s = C.refine(p[:4])
        if np.hypot(*(q[:2] - p[:2])) > 6 or np.hypot(*(q[2:4] - p[2:4])) > 0.5:
            q = p[:4]
        v = C.vet(q)
        D = 0
        return np.r_[p[:5], q, v['snr'], v['flux'], v['snr_noclip'], v['snr_o0'], v['snr_o1'], v['snr_q'],
                     v['top3frac'], v['chi2r'], v['ncov']]
    except Exception as e:
        return np.r_[p[:5], np.zeros(4 + 12)]

COLS = ['x', 'y', 'vx', 'vy', 'snr_search', 'rx', 'ry', 'rvx', 'rvy', 'snr', 'flux', 'snr_noclip', 'snr_o0', 'snr_o1',
        'q0', 'q1', 'q2', 'q3', 'top3', 'chi2r', 'ncov']
if __name__ == '__main__':
    P = np.load(W + sys.argv[1]); thr = float(sys.argv[2]); sign = int(sys.argv[3])
    P = P[P[:, 4] > thr]
    if len(sys.argv) > 5:
        P = P[~((P[:, 0] > 1500) & (P[:, 1] < 500))]
    P = P[(P[:, 0] > 4) & (P[:, 0] < 2043) & (P[:, 1] > 4) & (P[:, 1] < 2043)]
    print(len(P), 'peaks', flush=True)
    with Pool(14, initializer=init, initargs=(sign,)) as pool:
        out = pool.map(one, list(P), chunksize=4)
    np.save(W + sys.argv[4], np.array(out))
    print('done')
