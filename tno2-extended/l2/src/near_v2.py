"""Codex item 2, second half: with the N-body final orbit, list every PS1 catalogue row within 1" of the track
(no magnitude or stationarity cut), to see whether any detection was missed."""
from nbody import *; import find, csv
A = find.load(); b = np.load('work2/best_v2.npz')['rows']; sg = np.hypot(np.maximum(np.hypot(b[:, 3], b[:, 4])/2**.5, .02), .08)
p = fit(b[:, 5], b[:, 1], b[:, 2], sg)[0]
ut, iu = np.unique(np.round(A[:, 5], 5), return_inverse=True); a, d = predN(p, ut); cd = np.cos(np.radians(d[iu]))
x = (A[:, 1]-a[iu])*cd*3600; y = (A[:, 2]-d[iu])*3600; k = np.where(np.hypot(x, y) < 1.0)[0]; k = k[np.argsort(A[k, 5])]
used = {(round(r[5], 6), round(r[1], 6)) for r in b}
from scipy.spatial import cKDTree; XY = np.stack([A[:, 1]*.78, A[:, 2]], 1)*3600; T = cKDTree(XY)
for i in k:
    l = T.query_ball_point(XY[i], 1.); other = len({int(t) for t in A[l, 5]} - {int(A[i, 5])})
    m = -2.5*np.log10(A[i, 7])+8.9 if A[i, 7] > 0 else 99
    print('%.5f f%d mag %5.2f  offset %5.2f %5.2f  other nights within 1": %d  %s' % (A[i, 5], A[i, 6], m, x[i], y[i], other, 'USED' if (round(A[i, 5], 6), round(A[i, 1], 6)) in used else 'not used'))
