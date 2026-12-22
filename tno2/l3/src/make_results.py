"""Assemble results/objects.csv and results/candidates.csv."""
import numpy as np, sys, os, csv, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(__file__))
from cuts2 import passes
from geom import refwcs, frames
from fit_orbit import model, obs_pos
W = os.environ.get('TNO_WORK', '/Users/dong/Projects/tno2-blind/work/'); RES = '/Users/dong/Projects/tno2-blind/results/'
FN, MED = 1.55, 0.19
ZP, ZPERR = 20.20, 0.10
V_RP, V_RP_ERR = 0.8, 0.2
w = refwcs(); T0 = float(np.load(W + 'traj.npz')['T0'])
TE = np.load(W + 'track_errors.npy', allow_pickle=True).item()
PF = {**np.load(W + 'pixfit_A.npy', allow_pickle=True).item(), **np.load(W + 'pixfit_BC.npy', allow_pickle=True).item()}
PIX = 21.0  # arcsec/px approx
def radec(x, y): return w.all_pix2world([[x, y]], 0)[0]
def rates(x, y, vx, vy):
    a0, d0 = radec(x, y); a1, d1 = radec(x + vx / 24, y + vy / 24)
    return ((a1 - a0 + 180) % 360 - 180) * np.cos(np.deg2rad(d0)) * 3600, (d1 - d0) * 3600  # arcsec/hr

rows = []
for k in 'ABC':
    e = TE[k]; p = e['p']; pe = e['err']
    ra, dec = radec(p[0], p[1])
    pos_err_arcsec = np.hypot(np.hypot(pe[0], pe[1]) / np.sqrt(2) * PIX, 2.0)  # + 2" WCS systematic
    dra, ddec = rates(*p)
    dra_e = np.hypot(pe[2], pe[3]) / np.sqrt(2) * PIX / 24
    P = PF[k]
    s2 = P[:, 2]**2; lnL = (s2 - s2.max()) / (2 * FN**2)
    ok = lnL > -0.5; okb = (lnL > -1.125) & (P[:, 10] > 0) & (P[:, 9] < 90)  # physical: bound, prograde, within 1.5 sigma
    b = np.argmax(s2)
    bound_rows = P[okb]
    circ = bound_rows[np.argmin(bound_rows[:, 8])]
    # photometry: unclipped flux at best solution (column 5); error from SNR
    Fmeas = P[b, 5]; snr_nc = P[b, 4]
    # detrend self-subtraction correction from end-to-end injections (work_inj3): measured/true flux vs rate
    corr, corr_e = {'A': (0.92, 0.05), 'B': (0.88, 0.06), 'C': (0.75, 0.07)}[k]
    Fnc = Fmeas / corr
    Ferr = Fnc * np.hypot(FN / snr_nc, corr_e / corr)
    RP = ZP - 2.5 * np.log10(Fnc); RPe = np.hypot(2.5 / np.log(10) * Ferr / Fnc, ZPERR)
    V = RP + V_RP; Ve = np.hypot(RPe, V_RP_ERR)
    # geometry at the circular-orbit (bound) solution for H
    rho = circ[1]
    ra_, dec_, X0, Vv = model([circ[11], circ[12], rho, circ[13], circ[14]], np.array([T0]), T0, circ[0])
    O = obs_pos(np.array([T0]))[0]
    Rh = np.linalg.norm(X0); D = np.linalg.norm(X0 - O)
    alpha = np.degrees(np.arccos(np.dot(X0, X0 - O) / (Rh * D)))
    H = V - 5 * np.log10(Rh * D) - 0.14 * alpha
    # distance range over all bound solutions within 1 sigma
    rlo, rhi = bound_rows[:, 1].min(), bound_rows[:, 1].max()
    Hlo = V - 5 * np.log10((rhi + 1) * rhi); Hhi = V - 5 * np.log10((rlo + 1) * rlo)
    rows.append(dict(
        object=k, ref_time_jd_tdb=f'{T0:.5f}', x=f'{p[0]:.2f}', y=f'{p[1]:.2f}', xy_err_px=f'{np.hypot(pe[0], pe[1]) / np.sqrt(2):.2f}',
        ra_deg=f'{ra:.5f}', dec_deg=f'{dec:.5f}', radec_err_arcsec=f'{pos_err_arcsec:.1f}',
        vx_px_per_day=f'{p[2]:.3f}', vy_px_per_day=f'{p[3]:.3f}', v_err_px_per_day=f'{np.hypot(pe[2], pe[3]) / np.sqrt(2):.3f}',
        dRA_cosDec_arcsec_per_hr=f'{dra:.3f}', dDec_arcsec_per_hr=f'{ddec:.3f}', rate_err_arcsec_per_hr=f'{dra_e:.3f}',
        snr_formal=f'{e["snr"]:.1f}', significance_calibrated_sigma=f'{(e["snr"] - MED) / FN:.1f}',
        flux_measured_e_per_s=f'{Fmeas:.2f}', detrend_flux_factor=f'{corr:.2f}', flux_corrected_e_per_s=f'{Fnc:.2f}', flux_err=f'{Ferr:.2f}', RP_mag=f'{RP:.2f}', RP_err=f'{RPe:.2f}',
        V_mag_est=f'{V:.2f}', V_err=f'{Ve:.2f}',
        dist_from_TESS_best_au=f'{P[b, 1]:.1f}', dist_1sigma_range_au=f'{P[ok, 1].min():.0f}-{P[ok, 1].max():.0f}',
        dist_bound_prograde_1p5sigma_au=f'{rlo:.0f}-{rhi:.0f}',
        min_e_solution_dist_au=f'{circ[1]:.1f}', min_e_solution_e=f'{circ[8]:.2f}', min_e_solution_dlnL=f'{lnL[okb][np.argmin(bound_rows[:, 8])]:.2f}', min_e_solution_helio_dist_au=f'{circ[6]:.1f}',
        min_e_solution_incl_deg=f'{circ[9]:.1f}', incl_range_bound_prograde_deg=f'{bound_rows[:, 9].min():.0f}-{bound_rows[:, 9].max():.0f}',
        phase_angle_deg=f'{alpha:.2f}', H_V_est=f'{H:.1f}', H_range=f'{Hlo:.1f}-{Hhi:.1f}',
    ))
with open(RES + 'objects.csv', 'w', newline='') as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
print('objects written'); [print(r) for r in rows]

# ---------------- candidates.csv
A = np.load(W + 'ref_retro.npy')
objs = {k: TE[k]['p'] for k in 'ABC'}
def reason_fail(a):
    snr = a[9]; Q = a[14:18]; r = []
    if a[18] >= 0.3: r.append('signal concentrated in a few bins (top3>0.3)')
    if min(a[12], a[13]) <= 0.45 * snr: r.append('one orbit much weaker than the other')
    if Q.min() <= 0.25 * snr: r.append('one time-quarter missing signal')
    if a[19] >= 25: r.append(f'per-bin chi2r {a[19]:.0f} (artefact)')
    if a[20] < 0.7 * 184: r.append('poor coverage')
    return r
cands = []
ok13 = passes(A, 13.0); ok11 = passes(A, 11.0)
for a in A[np.argsort(-A[:, 9])]:
    x, y, vx, vy, snr, F = a[5], a[6], a[7], a[8], a[9], a[10]
    if snr <= 0: continue
    ra, dec = radec(x, y)
    verdict, why = 'false', ''
    near = [k for k, p in objs.items() if np.hypot(p[0] - x, p[1] - y) < 3 and np.hypot(p[2] - vx, p[3] - vy) < 0.3]
    fails = reason_fail(a)
    if near:
        verdict = 'real'; why = f'object {near[0]}: SNR>=13 & all consistency cuts; point source in both orbits; null tests give 0 such peaks'
    elif not fails and snr >= 11:
        if abs(x - 1314.95) < 2 and abs(y - 1538.44) < 2:
            verdict = 'possible'; why = 'passes cuts, point-like in both orbits, TNO-like rate; but SNR 11.75 is in the band where null tests give ~7 false passes/run'
        else:
            verdict = 'false (unconfirmed)'; why = 'passes cuts but SNR<13: null tests (negative/prograde) give as many such peaks; not distinguishable from noise'
    elif not fails:
        why = 'below threshold (SNR<11): noise-dominated'
    else:
        why = '; '.join(fails)
    # duplicates of real objects (shadows/side lobes)
    for k, p in objs.items():
        if verdict.startswith('false') and np.hypot(p[0] - x, p[1] - y) < 30 and abs(p[2] - vx) < 2:
            why += f'; near object {k} (side lobe)'
    cands.append(dict(ref_time_jd_tdb=f'{T0:.5f}', x=f'{x:.2f}', y=f'{y:.2f}', ra_deg=f'{ra:.5f}', dec_deg=f'{dec:.5f}',
                      vx_px_per_day=f'{vx:.3f}', vy_px_per_day=f'{vy:.3f}', snr_search=f'{a[4]:.2f}', snr_refined=f'{snr:.2f}',
                      significance_calibrated_sigma=f'{(snr - MED) / FN:.2f}', flux_e_per_s=f'{F:.3f}',
                      RP_mag=f'{ZP - 2.5 * np.log10(F):.2f}' if F > 0 else '', snr_orbit1=f'{a[12]:.1f}', snr_orbit2=f'{a[13]:.1f}',
                      snr_quarters=' '.join(f'{q:.1f}' for q in a[14:18]), top3frac=f'{a[18]:.2f}', chi2r=f'{a[19]:.1f}',
                      verdict=verdict, reason=why))
# corner (glint) peaks: not refined
P = np.load(W + 'peaks_retro.npy')
for x, y, vx, vy, s in P[(P[:, 0] > 1500) & (P[:, 1] < 500) & (P[:, 4] > 9)]:
    ra, dec = radec(x, y)
    cands.append(dict(ref_time_jd_tdb=f'{T0:.5f}', x=f'{x:.0f}', y=f'{y:.0f}', ra_deg=f'{ra:.5f}', dec_deg=f'{dec:.5f}',
                      vx_px_per_day=f'{vx:.2f}', vy_px_per_day=f'{vy:.2f}', snr_search=f'{s:.2f}', snr_refined='',
                      significance_calibrated_sigma='', flux_e_per_s='', RP_mag='', snr_orbit1='', snr_orbit2='', snr_quarters='',
                      top3frac='', chi2r='', verdict='false', reason='in scattered-light glint corner (x>1500,y<500), excluded region'))
with open(RES + 'candidates.csv', 'w', newline='') as fh:
    wr = csv.DictWriter(fh, fieldnames=list(cands[0].keys())); wr.writeheader(); wr.writerows(cands)
from collections import Counter
print('candidates', len(cands), Counter(c['verdict'] for c in cands))
