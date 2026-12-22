import numpy as np
def passes(V, snr_min=7.0):
    x, y = V[:, 0], V[:, 1]
    snr = V[:, 5]
    ok = (snr >= snr_min) & (V[:, 7] < 12) & (V[:, 8] < 0.3) \
        & (np.minimum(V[:, 9], V[:, 10]) > 0.45 * snr) & (V[:, 11] > 0.2 * snr) & (V[:, 12] > 0.7)
    ok &= ~((x > 1500) & (y < 500)) & (x > 4) & (x < 2043) & (y > 4) & (y < 2043)
    return ok
