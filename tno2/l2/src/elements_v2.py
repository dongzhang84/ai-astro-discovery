"""Orbital elements of the joint fit with the TESS prior at full weight and almost switched off (x100);
the difference is taken as the systematic error from the TESS astrometry. Writes results_v2/orbit_v2.csv."""
from nbody import *; import csv, sys
b = np.load('work2/best_v2.npz')['rows']; sg = np.hypot(np.maximum(np.hypot(b[:, 3], b[:, 4])/2**.5, .02), .08)
rng = np.random.default_rng(0); R = {}
for pr in (1., 100.):
    p, c, _, _ = fit(b[:, 5], b[:, 1], b[:, 2], sg, pr); q = rng.multivariate_normal(p, c, 2000)
    R[pr] = (np.array(elements(p)), np.array([elements(x) for x in q]).std(0))
names = ['a_au', 'e', 'i_deg', 'node_deg', 'argperi_deg', 'M_deg', 'q_au', 'r_bary_au']
with open(sys.argv[1], 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.writer(f); w.writerow(['parameter', 'joint', 'formal_err', 'PS1_dominated', 'PS1_dominated_err', 'systematic', 'recommended_err', 'note'])
    for i, n in enumerate(names):
        (e1, s1), (e2, s2) = R[1.], R[100.]; sy = abs(e1[i]-e2[i]); tot = np.hypot(s1[i], sy)
        w.writerow([n, '%.5f' % e1[i], '%.5f' % s1[i], '%.5f' % e2[i], '%.5f' % s2[i], '%.5f' % sy, '%.5f' % tot, 'epoch JD 2459900.0 TDB, barycentric osculating, ecliptic J2000'])
        print('%-12s joint %.5f +- %.5f   TESS prior x100 %.5f +- %.5f   recommended +- %.5f' % (n, e1[i], s1[i], e2[i], s2[i], tot))
