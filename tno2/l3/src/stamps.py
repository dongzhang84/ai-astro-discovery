import numpy as np, sys, os, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from refine import Cube
C = Cube()
objs = [('A', [685.79, 710.83, -4.048, -0.138]), ('B', [1175.49, 228.66, -3.707, 0.189]), ('C', [386.33, 1733.91, -2.637, -0.021]),
        ('p1', [1314.95, 1538.44, -4.21, -0.23]), ('p2', [874.41, 1052.12, -2.61, 1.41]), ('p3', [862.02, 1000.74, -0.44, 1.15]),
        ('p4', [762.18, 995.93, -1.09, -1.93])]
fig, ax = plt.subplots(len(objs), 4, figsize=(10, 2.6 * len(objs)))
for i, (n, p) in enumerate(objs):
    p = np.array(p)
    for j, (lab, sel, q) in enumerate([('all', None, p), ('orbit1', C.ob == 0, p), ('orbit2', C.ob == 1, p),
                                        ('static (v=0)', None, np.r_[p[:2], 0.0, 0.0])]):
        im, wacc = C.stamp(q, sel=sel, gamma=(0 if j == 3 else None))
        sn = im * np.sqrt(wacc)
        ax[i, j].imshow(im, origin='lower', cmap='gray', vmin=-3 * np.median(1 / np.sqrt(wacc)), vmax=6 * np.median(1 / np.sqrt(wacc)))
        ax[i, j].set_title(f'{n} {lab}', fontsize=8); ax[i, j].set_xticks([]); ax[i, j].set_yticks([])
plt.tight_layout(); plt.savefig('/Users/dong/Projects/tno2-blind/results/stamps.png', dpi=70)
