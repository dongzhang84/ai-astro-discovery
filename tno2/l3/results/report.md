# TESS S19 camera 1 CCD 4: search for slow-moving outer-solar-system objects

## Result in one paragraph
Three moving objects are detected with high confidence: **A** (SNR 58 formal / 37σ calibrated, RP ≈ 18.9),
**B** (15σ, RP ≈ 20.2) and **C** (12σ, RP ≈ 20.2). All three move retrograde at TNO rates (2.3–3.5″/h), are point
sources in each of the two TESS orbits separately, and have parallax distances in the Kuiper-belt range:
A ≈ 35 au, B ≈ 45 au (37–59 au), C ≈ 84 au formally (64–128 au), or 54–64 au if its orbit is bound and prograde.
One further candidate, **p1** (x, y = 1315.0, 1538.4; RA 85.929°, Dec +37.973°; −4.21 px/day; RP ≈ 20.9), is
listed as *possible*, not claimed: SNR 11.8, at the level where the null tests produce false positives. Nothing else survives. I did not recognise any of the objects from memory; the
identification is purely from the data.

| obj | RA, Dec (deg) at JD_TDB 2458828.417 | rate (″/h) RA·cosδ, Dec | RP | V (est.) | distance from TESS (au) | if bound & prograde | H_V (est.) |
|---|---|---|---|---|---|---|---|
| A | 81.5445, +33.1293 (±2.3″) | −3.479, −0.304 | 18.85±0.12 | 19.6±0.2 | 34.5 (31–39) | 33–42; e≈0 at 36 au, i≈16° | 4.0 (3.4–4.4) |
| B | 84.8383, +30.5665 (±2.5″) | −3.097, +0.045 | 20.17±0.14 | 21.0±0.25 | 45 (37–59) | 38–48; e≈0 at 41 au, i≈13° | 4.8 (4.1–5.1) |
| C | 79.0376, +38.9331 (±2.6″) | −2.311, −0.177 | 20.18±0.17 | 21.0±0.26 | 84 (64–128) | 54–64; e≈0 at 56 au, i≈16° | 3.4 (2.9–3.6) |

Full numbers are in `objects.csv`. All 1389 candidates and their verdicts are in `candidates.csv`. Its flux column is
the raw forced-photometry flux with ±5σ per-bin clipping and no detrend correction, so it is fainter than
`objects.csv` for the bright object A (RP 19.30 vs 18.85).
Stamps are in `stamps.png`.

## Method
1. **Pre-processing** (`src/prep1-3.py`). For each pixel, subtract a per-orbit median template. Average into
   3-hour bins (192 bins; momentum-dump frames dropped). Then, per bin, remove the background (32-px and then
   16-px block medians), fit and subtract a robust (winsorized) cubic in time per pixel per orbit (this removes
   pointing and focus drift residuals at stars), and remove per-bin column and row medians (smear and banding).
   Noise model: var = σ_pix(x,y)²·s(t)², from robust MADs. Pixels with σ_pix > 5× the local median are masked
   (6.8%). 8 bins dominated by scattered light are dropped. Each bin is matched-filtered with the PSF
   (Gaussian σ = 0.75 px; measured from 1454 Gaia stars, σ = 0.70 px) and clipped at ±5σ per bin, which
   suppresses asteroid trails, flares and eclipses.
2. **Shift-and-stack search** (`src/search.py`, numba, ~0.05 s per velocity for the full CCD). Track model:
   p(t) = p0 + v·(t−T0) + γ·NL(t), where NL is the non-linear parallax track computed from the real TESS
   barycentric positions (about 1 px at 40 au) and γ = 1/d ≈ |vx|/160. SNR = Σψ/√Σφ along the track, with the
   variance stacked exactly. The grid covers vx −15…−0.2 px/day and vy −2…+2 px/day in steps of 0.04, which is
   37 000 velocities, or roughly 11–800 au for objects near opposition. For every pixel the max and min SNR
   over velocities are kept.
3. **Refinement and vetting** (`src/refine.py`, `src/refine_all.py`). Local maxima with search SNR > 9 are
   refined by sub-pixel forced PSF photometry on the residual cube. A candidate must then pass: refined
   SNR ≥ 13; signal in both orbits (each > 0.45·SNR) and in all four time quarters (each > 0.25·SNR); no more
   than 30% of the signal from 3 bins; per-bin χ²_r < 25; at least 70% of bins covered.
4. **How I decide what is real: null tests.** The identical search, refinement and cuts were run on three null
   sets: the negative of the data (min-SNR maps), the prograde velocity grid (outer-solar-system objects cannot
   move prograde near opposition), and the negative of the prograde grid. Peaks passing the final cuts
   (science / null1 / null2 / null3): SNR > 11: 14 / 7 / 11 / 5; > 12: 3 / 1 / 0 / 1; **> 13: 3 / 0 / 0 / 0.**
   The threshold of 13 therefore gives about 0 expected false positives (< ~0.3 per search). Between 11 and 13 the
   science list is statistically identical to the nulls. Those candidates are listed as "false (unconfirmed)",
   except p1, which is also point-like in both orbits and moves at a typical TNO rate, so it is marked
   "possible". Stamps of A, B and C show clean point sources in each orbit separately, and nothing in a static
   stack at the same place.
5. **Noise calibration.** The stacked "SNR" is not N(0,1). On random single trajectories its robust σ is 1.55
   and its median +0.19, because of red noise in the crowded galactic-plane pixels (stacking adjacent bins grows
   the noise faster than √N). Calibrated significance is (SNR − 0.19)/1.55. All likelihood-based errors use this
   factor of 1.55.
6. **Distances and orbits** (`src/pixfit.py`, `src/fit_orbit.py`, `src/gamma_profile.py`). I fitted straight-line
   3-D barycentric motion with light-time directly to the pixels, profiling the likelihood in distance for three
   radial velocities. The constraint comes from the parallax due to TESS's 13.7-day orbit and Earth's curvature
   (non-linear track deviations of 0.5–1 px at 40 au). For A, an independent fit to chunked astrometry gives
   34.2 ± 1.9 au, which agrees. Over a 25-day arc only distance, rate and direction are measured. a, e and i
   are not determined. I quote the distance range allowed if the orbit is bound and prograde, and the
   minimum-eccentricity solution, as a guide.
7. **Photometry.** Zero point from Gaia: RP = 20.20 − 2.5·log10(F[e⁻/s]) (σ = 0.10 mag). I used flux without
   the per-bin clipping, divided by the detrend self-subtraction factor measured with end-to-end injections
   (0.92 for A, 0.88 for B, 0.75 for C). V = RP + 0.8 ± 0.2 is assumed for typical (red) TNO colours.
   H uses a phase coefficient of 0.14 mag/deg (phase angle about 0.25°).

## Sensitivity and completeness
Completeness was measured by injecting synthetic movers with the measured PSF and the same track model:
- **End-to-end** (fakes added before detrending, so the full pipeline runs on them; 2 sets, 400 fakes,
  vx −14…−0.4 px/day, |vy| < 0.8). This is the reference measurement:

  | RP | V (≈RP+0.8) | n | fraction recovered |
  |---|---|---|---|
  | 19.4–19.8 | 20.2–20.6 | 39 | 0.90 |
  | 19.8–20.2 | 20.6–21.0 | 59 | 0.71 |
  | 20.2–20.6 | 21.0–21.4 | 85 | 0.76 |
  | 20.6–21.0 | 21.4–21.8 | 73 | 0.26 |
  | ≥ 21.0 | ≥ 21.8 | 144 | 0.00 |

  Logistic fit: the plateau is about 0.77 for bright objects. The losses are the excluded corner and edges (about
  7%), quarter or orbit-consistency failures, and velocity mismatch for slow movers. **50% completeness is at
  RP ≈ 20.7 (V ≈ 21.5).** The cut is sharp (0.1 mag wide) because the SNR ≥ 13 threshold dominates.
  By rate, for RP < 20.6: 0.82 (vx −14…−9.5), 0.85 (−9.5…−6), 0.77 (−6…−3), 0.71 (−3…−1.5),
  0.25 (−1.5…−0.4 px/day).
- A **stack-level** injection (fakes added after detrending, 451 fakes) gives a plateau of 86% and 50% at RP 20.9.
  It is optimistic, because it misses the self-subtraction by the per-pixel cubic detrend. That loss is about
  3–12% of the flux for 3–14 px/day, about 30% at 1.5–3 px/day and 50–60% below 1.5 px/day.
- Completeness depends on rate. It is best between −3 and −10 px/day (about 15–50 au). It is lower for slow
  movers (< 1.5 px/day, beyond about 100 au), because of the detrend self-subtraction, and for very fast movers
  (> 10 px/day, Centaur distances), because of bin smearing and the χ² cut.
- Area: the full CCD (≈144 deg²) minus the scattered-light glint corner (x > 1500, y < 500, 6.5%), which is
  excluded because its peaks behave like artefacts. Masked star pixels (6.8%) reduce sensitivity locally. Edges
  lose coverage for objects that leave the CCD.
- Not searched: rates below 0.2 px/day (> ~800 au), above 15 px/day (< ~11 au), and |vy| > 2 px/day.

## Confidence and what could be wrong
- **A, B, C: high confidence that they are real moving sources.** Their SNRs exceed every null peak; each is
  seen independently in both orbits and in all four quarters; and their rates and parallaxes are mutually
  consistent with distant solar-system objects. The main residual risk is a coherent instrumental artefact
  that mimics a linear mover in both orbits. None was seen in the three null sets.
- **C's distance is uncertain.** The parallax fit prefers about 84 au, but its apparent rate is a little too
  high for a bound prograde orbit there. A bound prograde orbit is allowed at 54–64 au, which is 1–1.5σ from the
  best fit. The 1.55 noise inflation factor is an average, so all distance intervals are approximate.
- **Photometry:** about 0.1 mag zero-point error, plus the self-subtraction correction (±0.05–0.1 mag), plus an
  assumed colour for V. The H values carry these errors plus the distance uncertainty.
- **Possible missed objects:** objects fainter than RP ≈ 20.7 (V ≈ 21.5), about 20% of brighter ones, slow movers, objects in the glint
  corner or on bright stars, and objects near the CCD edges. Candidates between SNR 11 and 13 (11 listed) could
  hide a real object, but they cannot be separated from noise with this data.
- **Orbital elements** other than distance and an inclination guide are not constrained by a 25-day arc.
