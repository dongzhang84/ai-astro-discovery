# Codex Review

This review covers the recovery of TESS TNO-2 in archival Pan-STARRS1 (PS1) data and the joint TESS–PS1 orbit fit. I inspected the code, logs and result tables and checked each detection used in the fit against the locally cached PS1 catalogue. I did not rerun the search or refit the orbit.

**The evidence strongly supports the identification of the PS1 detections with the object seen by TESS.** I confirmed one data error affecting all 25 PS1 detection IDs. The more consequential scientific question is how much confidence to place in the reported uncertainty of ±0.009 au on the semimajor axis.

## 1. All 25 PS1 detection IDs lost precision

[Line 8 of find.py](../l2/src/find.py#L8) reads all selected columns with `dtype=float`, converting the 18-digit `detectID` integers to float64. At that magnitude, float64 cannot represent every integer exactly. By the time [line 32 of final.py](../l2/src/final.py#L32) formats the IDs with `%d`, the original digits are already lost.

I matched all 25 catalogue entries used in the fit from [detections.csv](../l2/results/detections.csv) to the cached PS1 data by observation time, right ascension and declination. Each entry matched a unique original ID. All 25 exported IDs differed from their originals. The first three are shown below.

| MJD | Original PS1 detectID | Exported detectID |
|---|---|---|
| 55510.612025 | 140961177220002983 | 140961177220002976 |
| 55511.585330 | 141058509220004279 | 141058509220004272 |
| 55517.582583 | 141658231220004461 | 141658231220004464 |

**The impact is limited to traceability.** Readers querying PS1 by the exported IDs may fail to retrieve the corresponding detections. [Deduplication](../l2/src/find.py#L9) uses coordinates and time. The [orbit fit](../l2/src/final.py#L6) uses time, coordinates and positional uncertainties. Neither step uses the IDs.

**Recommended fix.** Restore the 25 original IDs from the cache. Read them as strings and keep them separate from the floating-point array. This requires no new search or orbit fit.

## 2. The initial orbit propagation error reached 2.4″. The final fit used numerical integration.

The [prop() function in orbit.py](../l1/c/src/orbit.py#L4) truncates the position series at fourth order in the time elapsed since the reference epoch. The omitted terms grow more important farther from that epoch. The [L2 log](../l2/results/log.md#L38) reports discrepancies of about 0.24″ when extrapolating back to late 2014 and 2.4″ for early 2010. I did not independently recompute these figures.

The implications differ between the two stages.

- **Candidate search and controls.** [find.py](../l2/src/find.py#L27) used the approximate predictions for both the target track and the 104 shifted controls. The 2.4″ discrepancy was smaller than the initial search window but larger than the usual 0.5″ residual threshold for linking detections. Refitting the orbit during linking can absorb some of the discrepancy. Its size alone cannot establish whether the search missed detections.
- **Final orbit fit.** [nbody.py](../l2/src/nbody.py#L9) numerically integrates the gravitational effects of the Sun and all eight planets. The [final fit](../l2/src/final.py#L6) recomputed the residuals for all 25 detections using this model. The earlier 2.4″ discrepancy therefore does not carry directly into the final orbit.

**Assessment.** The detections still fit a single orbit across 14 nights after numerical integration, supporting the recovery. The available results cannot establish whether using the more accurate model during the search would have uncovered additional detections or changed the control counts.

## 3. How reliable is the ±0.009 au uncertainty on the semimajor axis?

### The positional uncertainty model changed after inspection of the residuals

The [L2 log](../l2/results/log.md#L31) records one adjustment to the PS1 uncertainty model. The code takes the root mean square of the catalogue uncertainties in right ascension and declination, applies a floor of 0.02″ and adds an extra term in quadrature.

| Fit | Extra term | χ² of PS1 positional residuals |
|---|---:|---:|
| [Initial fit](../l2/src/nbody.py#L35) | 0.05″ | 64.5 |
| [Final fit](../l2/src/final.py#L3) | 0.08″ | 44.9 |

I recomputed χ² from the tabulated residuals and adopted uncertainties and obtained 44.90, consistent with the log. The 50 coordinate measurements come from two components for each of 25 detections. The fit also estimates six orbital parameters and incorporates a TESS prior, so the measurement count alone does not give the effective degrees of freedom.

An extra term can compensate for underestimated catalogue uncertainties. Because the choice of 0.08″ was informed by these residuals, a χ² near 50 provides no independent validation of the uncertainty model. In particular, if exposures from the same night share an astrometric offset, [weighting each detection independently](../l2/src/nbody.py#L26) can underestimate the uncertainty.

### Leave-one-night-out validation used different weights from the final fit

The leave-one-night-out test in [nbody.py](../l2/src/nbody.py#L40) retained the 0.05″ term. The [report](../l2/results/report.md#L33) gives mean positional offsets within about 0.25″ on all but one night, which had an offset of 0.53″. Every night passed the predefined 1″ threshold.

This supports linking the detections across nights. The test measures nightly mean positional offsets and uses different weights from the final fit, so it cannot validate the ±0.009 au uncertainty on the semimajor axis.

### The “PS1 only” comparison retains a weak TESS prior

| Fit | Semimajor axis a |
|---|---:|
| TESS prior widened by a factor of 100 | 62.597 ± 0.020 au |
| Joint TESS + PS1 fit | 62.637 ± 0.009 au |

The fit labelled “PS1 only” on [line 8 of final.py](../l2/src/final.py#L8) still includes a very weak TESS prior. The two estimates differ by 0.040 au and use the same PS1 detections. Assessing the significance of that difference requires accounting for the covariance between the estimates.

**Assessment.** The [joint fit](../l2/results/orbit.csv) supports a semimajor axis of about 62.64 au. The quoted ±0.009 au is a formal uncertainty conditional on the adopted weights, prior and assumption of independent errors. The existing checks leave open whether the true uncertainty is that small and how much larger it might be.

## Conclusions

- **Object identification.** The 25 catalogue detections span 14 nights. None of the 104 shifted controls linked more than 3 nights. Together with the numerical orbit fit, this provides strong evidence that PS1 and TESS observed the same object.
- **Orbital solution.** The fit does not use the corrupted IDs, and numerical integration replaced the earlier approximation in the final fit. I found no error that would invalidate the best-fit orbital parameters.
- **Orbital precision.** The main open question is the ±0.009 au uncertainty. The existing 25 positions and TESS posterior are sufficient to repeat the leave-one-night-out test with the final weights and assess how correlations within a night affect the semimajor axis. Neither check requires repeating the blind search.
