# Process log

Times are elapsed session time (approx).

## 0. Orientation (0:00–0:15)
- Data: 1155 FFIs, 30 min cadence, BTJD 1816.09–1841.13, two orbits (gap after index 570).
  Quality: 4 frames flag 36 (momentum dump / coarse point), 1 frame 2084, 26 frames flag 2048 (stray light) at start of orbit 2.
  Excluded 36 and 2084 frames; kept 2048 frames (they get down-weighted by the noise model anyway).
- Reference WCS from frame 500. Checked WCS of other frames: a fixed sky point moves < 0.25 px over the sector,
  so a single WCS is used for everything.
- Field: RA 76–91°, Dec 29–41°, ecliptic latitude +6° to +17.7°, galactic latitude −7° to +9° (very crowded).
  Ecliptic longitude increases along +x, so objects near opposition (field is ~opposition in mid-December) move to −x.
- Expected motion (computed from the real TESS barycentric positions, src/traj.py): at 40 au ~ −3.7 px/day (circular)
  to −4.3 px/day (static); 10 au ≈ −12..−17; 200 au ≈ −0.8. Non-linear deviation from a straight line (TESS
  orbital parallax + curvature) ≈ 1.0 px in y and 0.5 px in x at 40 au, scaling as 1/d. Not negligible compared with
  the PSF (sigma 0.7 px), so it is included in the trajectory model as gamma*NL(t), gamma = 1/d ≈ |vx|/160.

## 1. Pre-processing
- prep1: per-pixel, per-orbit median template; subtract; average into 3-hour bins (6 frames) -> 192 bins.
- First look: strong time-smooth star residuals (pointing/focus drift; residuals at bright stars of tens of e-/s
  early in each orbit) and scattered light ramps at the end of each orbit (up to x14 noise).
- prep2: per-bin spatial background (32x32 block medians, median-smoothed, bilinear) removed; then per-pixel cubic
  polynomial in time per orbit fitted with frame weights and 2 winsorizing iterations, subtracted.
  Noise model var(x,y,t) = sigp(x,y)^2 * st(t)^2 (robust MAD estimates). Median sigp = 0.21 e-/s per 3-h bin.
  A moving object at >1 px/day spends < 1 of 8 orbit-days on a pixel, so a cubic over ~12 days absorbs little of it.
- PSF from 1454 isolated Gaia stars G=10–12.5 on the template: Gaussian sigma 0.57–0.77 px (median 0.70).
  Matched filter: Gaussian sigma 0.75 (slightly wide to tolerate bin smear).
- Zero point: RP = 20.20 − 2.5 log10(F[e-/s]) (scatter 0.10 mag); G ZP 20.81 (scatter 0.33, colour terms).
- prep3: mask = sigp > 5x local median (6.2% of pixels). First tried 3x plus 1-px growth: 31% masked, far too
  much for a crowded field; inverse-variance weighting already handles moderately noisy pixels, so relaxed.
  psi_t = conv(res_t/sigp^2, K)/st^2, clipped at ±5 sigma per bin (kills asteroid trails, flares, eclipses);
  bins with st > 2.5 (12 of 192, scattered-light peaks) dropped. 180 bins used.

## 2. Search
- src/search.py: numba shift-and-stack of psi along p0 + v (t−T0) + gamma NL(t) (NL per CCD quadrant),
  integer-pixel shifts on the matched-filtered frames. SNR = sum psi / sqrt(Phi_smooth * sum w_t). For every
  pixel the max and min SNR over velocities are stored. ~0.05 s per velocity for the full CCD.
- Retrograde grid: vx −15..−0.2, vy −2..2 px/day, step 0.04 (≤0.5 px error at the ends of the 25-day arc).
  37k velocities.
- Null test: identical prograde grid (vx +0.2..+15). Bound outer-solar-system objects near opposition
  cannot move prograde, so anything found there is a false positive of the method. Also the negative-SNR (min)
  maps of both runs.

### Iteration 2 of pre-processing (after first look at the search maps)
- First full-CCD search (v1, stopped at 65 % of the retrograde grid) gave 21 000 local maxima with SNR > 6; the median of
  the max-SNR map was 5.2, and it showed column stripes, horizontal bands and scattered-light "glint" arcs in the
  bottom-right corner (x > 1550, y < 350). Looking at single bins showed per-bin column offsets of 0.25–1 sigma, small
  global per-bin offsets, and sharp-edged scattered-light patterns the 32-px background could not follow.
- Fixes: (1) after the cubic detrend, a second per-bin cleanup: 16-px block-median background, then column medians,
  then row medians. (2) The search denominator was a smoothed Phi at the reference pixel (approximate). Replaced by
  the exact sum of Phi along the track (stacked like psi). This costs almost nothing extra.
- Mistake caught: after the change the number of usable bins went 180 -> 184 but traj.npz (bin times) was stale;
  numba does not bounds-check, so the search would have silently read wrong shifts. Regenerated, and added an assert.
- Could not kill the running v1 process (sandbox has no process list), so I stopped it by making its checkpoint path
  a directory so the next save failed.

## 3. First results and noise calibration
- Retrograde search finished (38 min). One overwhelming peak: (686, 711) v = (−4.04, −0.16) px/day, SNR 57; forced
  photometry gives consistent flux in both orbits and all four quarters. Second: (386, 1734) v = (−2.64, −0.04), SNR 17.
- Peaks extracted (local max in 9x9, greedy merge within 12 px & 1 px/day). 31 000 peaks > 6.5 (1 800 in the
  glint corner). Negative (min) map gives similar numbers: noise is far from the formal N(0,1).
- Fast vetting of all peaks > 7 (src/vet_all.py): forced photometry along the track: chi2 of 4 quarter fluxes,
  fraction of signal in the top 3 bins, SNR per orbit, min quarter SNR, coverage. Negative peaks pass these cuts at
  almost the same rate as positive peaks, i.e. most noise peaks are not transient artefacts but genuine excess noise.
- Calibration with full single-velocity SNR images (src/snrimg.py): robust std of stacked "SNR" = 1.55 (not 1),
  median +0.19. Per-bin matched-filter noise is only 1.1–1.25x the model; stacking contiguous bins grows the noise
  (4 contiguous 1.36, 46 spread 1.22, all 1.53): the per-pixel residuals have red noise on hour–day timescales
  (crowded field, low-level stellar variability/jitter residuals). So calibrated significance
  z = (SNR − 0.19)/1.55. In these units the bright object is ~36 sigma, the second ~11 sigma.
- Tried to remove the excess: (a) per-bin regression on template gradient images (pointing jitter): std
  1.15 -> 1.10, negligible, dropped. (b) per-pixel running-median high-pass in time (9/13/17/25 bins) tested with
  faint injected fakes (0.35 e-/s, rows 500–1100): no gain for fast movers, large signal loss for slow movers
  (src/hp_inject_test.py). The bright object looked better with filtering only because its signal is clipped and
  robust to the median. Kept the original processing.

## 4. Refinement, vetting and null tests (final criteria)
- Mistake: the first cut set was applied to unrefined search solutions; candidate (1175,229) failed the 4-quarter
  chi2 cut (22) only because the integer-grid track was slightly off; after sub-pixel Nelder–Mead refinement
  (src/refine.py, src/refine_all.py) it has SNR 23.5 and consistent quarters. Changed: all cuts are applied after
  refinement.
- Refinement & vetting run identically on four peak lists (search SNR > 9, glint corner and 4-px edge skipped):
  retrograde-positive (the science list), retrograde-negative, prograde-positive, prograde-negative (three nulls).
- Final cuts (src/cuts2.py): refined SNR >= 13; top-3-bin fraction < 0.3; each orbit SNR > 0.45 SNR; each time
  quarter SNR > 0.25 SNR; per-bin chi2r < 25; >= 70% of bins covered.
  * Criterion change: first version had chi2r < 2 + (SNR/25)^2. Injection tests showed it rejected ~30% of bright
    injected sources (chi2r 3–14 when a track crosses one bad pixel/bin, since the per-bin chi2 is unclipped), so
    it was loosened to 25. That still rejects the artefacts seen in the nulls (chi2r 50–20 000, mostly negative
    "shadows" of object A produced by the per-pixel cubic detrend).
- Null-test pass counts with the final cuts (retro+ / retro− / pro+ / pro−):
  SNR>10: 73/55/59/38; >11: 14/7/11/5; >12: 3/1/0/1; >13: 3/0/0/0.
  => threshold 13 gives an expected false-positive count of ~0 (≤ 1/3 per run); between 11 and 13 the science list
  is consistent with the nulls (noise).
- Stamps (results/stamps.png): A, B, C are compact point sources in each orbit separately and vanish in a
  static stack. Of the four best 11–13 candidates, three are diffuse (artefacts); p1 (1315,1538; −4.21 px/day,
  SNR 11.75) is point-like in both orbits and is listed as "possible", not claimed.

## 5. Distances and orbits
- Chunk astrometry (1-day chunks for A, 2-day for B/C; src/astrometry.py) + straight-line barycentric 3-D motion
  with light time (src/fit_orbit.py; gravity over 25 d at >10 au shifts positions by < 0.1"): A gives
  rho = 34.2 ± 1.9 au, rms 2.5". B and C chunk positions too noisy (rms ~10") — distance unconstrained that way.
- Bug: phot() indexed bins by position in the passed array, so chunk subsets used the wrong bins (chunk SNR 2 instead
  of 17). Fixed with an explicit bin index argument.
- Therefore the distance is fitted directly on the pixels: src/gamma_profile.py (gamma = 1/d in the pixel track
  model) and src/pixfit.py (full 3-D model -> pixels via WCS, profile in rho for rdot = −0.002, 0, +0.002 au/d,
  lnL = SNR^2/(2*1.55^2)). Mistake in the first pixfit run: initial angular rates were the apparent (reflex-
  included) rates; the model then added reflex twice and the fit lost the object (SNR 3.4). Fixed by converting to
  intrinsic rates (apparent + observer velocity / rho).
- Results: A 34.5 au (1-sigma 31–39), B 45 (37–59), C 84 (64–128). For C, bound prograde orbits exist only for
  rho <= 64 au; the near-circular prograde solution (56 au, i = 16°) is 1.3 sigma from the best fit. Reported as
  "54–64 au if bound and prograde".
- Glint corner check: refined/vetted the 86 positive and 107 negative corner peaks with search SNR > 13: 4 positive
  and 1 negative pass the cuts (SNR 13–15, all at y < 100 and |vy| 1.3–2 px/day). Behaves like structured
  artefacts, so the corner stays excluded (listed as false in candidates.csv).

## 6. Completeness
- inj1 (251 fakes, vx −9.5..−1, RP 19.4–23) and inj2 (200 fakes, vx −14..−0.4, RP 19.4–21.7) were added to the psi
  cube (search stage) and on the fly to the residual cube (refine stage), i.e. AFTER detrending. Separate search runs
  with the same code, then the same refinement and final cuts. Recovery = passes cuts, within 2.5 px and 0.25 px/day.
  Plateau 86% (92% for −9.5<vx<−1.5), 50% at RP 20.93.
- Realised this skips the per-pixel cubic detrend, which in the stamps visibly eats some flux (dark band along the
  track on either side of the real objects). Built an end-to-end test (src/inject_raw.py): fakes added to the binned
  cube before prep2, the whole chain rerun in a separate work directory (all modules take TNO_WORK). Results
  (inj3, 200 fakes): flux measured/true = 0.94–0.97 (>9.5 px/d), 0.91 (6–9.5), 0.87–0.88 (3–6), 0.71 (1.5–3),
  0.40 (<1.5); refined SNR ~13% lower than in the stack-level test; recovery correspondingly lower.
  Real-object fluxes are corrected with these factors (A 0.92 – bright, partly protected by winsorizing; B 0.88; C 0.75).
- Tried relaxing the quarter/orbit cuts to recover more end-to-end fakes: gains only a few % while 1–3 null peaks
  then pass at SNR > 13. Kept the original cuts. Ran a second end-to-end set (inj4) for statistics.
- Accidentally re-ran prep3 on the main work directory while syntax-checking (importing the module executes it); it
  is deterministic and reproduced identical outputs (same mask fraction and bin count), so no harm.
- inj4 (200 more end-to-end fakes). Combined end-to-end (400 fakes): recovery 0.90/0.71/0.76/0.26/0.00 in RP bins
  19.4–19.8/19.8–20.2/20.2–20.6/20.6–21.0/>21; logistic plateau 0.77, 50% at RP 20.68 (V ~21.5). By rate (RP<20.6):
  0.82, 0.85, 0.77, 0.71, 0.25 for vx in [−14,−9.5), [−9.5,−6), [−6,−3), [−3,−1.5), [−1.5,−0.4). These end-to-end
  numbers are the ones quoted in the report (src/completeness_final.py, work/completeness_final.txt).

## 7. Final state
- Deliverables: results/objects.csv (A, B, C), results/candidates.csv (1389 rows: 3 real, 1 possible, 10 "false
  (unconfirmed)" in the 11–13 SNR band, the rest false with the failed cut or "below threshold", plus glint-corner
  peaks), results/report.md, results/stamps.png, this log.
- Code: src/ (geom, prep1-3, traj, search, extract, vet_all, refine, refine_all, cuts2, snrimg, inject,
  inject_raw, recovery, recovery_stats, completeness_final, astrometry, fit_orbit, gamma_profile, pixfit, errors,
  stamps, make_results, hp_inject_test). Intermediate files in work/ (main), work_inj3/ and work_inj4/
  (end-to-end injection runs), about 30 GB in total.
- Other small issues during the session: `nohup` is not usable in this sandbox (the first prep1 launch silently did
  nothing), so I switched to background tasks. extract.py's greedy merge is O(N^2) and slow for 30k peaks (a few
  minutes), which is tolerable. The first PSF script crashed (2-D residual passed to least_squares; isolation
  criterion too strict for this crowded field). Fixed.
- Recognition: I did not recognise any of A, B or C as a specific known object. Nothing from memory was used.
- Total wall time is roughly 6.5 hours.
