"""Final candidate cuts on refined tables (columns as in refine_all.COLS).
v2: chi2r cut loosened from 2+(snr/25)^2 to 25 after injection tests showed the unclipped per-bin chi2 rejects
many genuine (injected) sources that cross a single bad pixel/bin; the loose cut still rejects the
negative-shadow artefacts (chi2r ~ 1e2-1e4)."""
import numpy as np
def passes(A, snr_min=13.0):
    snr = A[:, 9]; Q = A[:, 14:18]
    ok = (snr >= snr_min) & (A[:, 18] < 0.3) & (np.minimum(A[:, 12], A[:, 13]) > 0.45 * snr) \
        & (Q.min(1) > 0.25 * snr) & (A[:, 19] < 25) & (A[:, 20] >= 0.7 * 184)
    return ok
