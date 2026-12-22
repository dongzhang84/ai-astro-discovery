# Step 9: corrections after the Codex review

2026-12-21, 16:57–17:04 (7 min, including writing this note).

These are **post-hoc corrections made by Claude Code with the answer known**. They are not part of the blind test and do not change the reported AI times (26 / 77 / 31 min). The first-pass results stay unchanged in [`tno2-archived/`](../../tno2-archived/) and in `l2/results/` here; everything new is in [`l2/results_v2/`](../l2/results_v2/).

Review: [codex_review.md](codex_review.md). Inputs: the same PS1 catalogue cache the blind session downloaded (no new download), the TESS posterior `chain_v2.npy` of the no-method run, and the N-body model `l2/src/nbody.py` written by the blind session.

## Summary

| Review item | What we did | Result |
| --- | --- | --- |
| 1. All 25 detection IDs corrupted | Matched each row to the raw catalogue as text | All 25 recovered; they match the three examples in the review |
| 2. Search used the f,g series (2.4″ off in 2010) | Reran the search and all 104 controls with the N-body propagator; listed every catalogue row near the final orbit | Same 25 detections on the same 14 nights; controls still link at most 3 nights; nothing missed |
| 3. ±0.009 au on a is too optimistic | Leave-one-night-out with final weights, night-correlated errors, jackknife, bootstrap, TESS-prior sensitivity | Formal error is fine for the PS1 data, but the TESS prior adds a systematic ~0.04 au. **a = 62.64 ± 0.04 au** |

**Conclusions unchanged:** the recovered object is TESS TNO-2, and the orbit agrees with the MIT paper. Only the stated precision changes.

## 1. Detection IDs

`l2/src/fix_ids.py` reads the raw catalogue CSVs with `detectID` as text and matches each detection by time (10⁻⁵ d) and position (0.05″). Each row matches exactly one ID, all 25 differ from the first-pass values, and all 25 are distinct. The first three are 140961177220002983, 141058509220004279 and 141658231220004461, as in the review.

Output: [`detections_ids_fixed.csv`](../l2/results_v2/detections_ids_fixed.csv), identical to the first-pass table apart from the ID column.

## 2. Search with the N-body propagator

`l2/src/find_v2.py` is `find.py` with one change: the 400 posterior orbits are propagated with `nbody.predN` (Sun and eight planets) instead of the f,g series. Same detection list, same corridor, same linking rules and the same 104 shifted control tracks. Log: [`find_v2.log`](../l2/results_v2/find_v2.log).

| | First pass (series) | N-body |
| --- | --- | --- |
| Real track | 14 nights, 25 detections | 14 nights, 25 detections (the same 25) |
| Controls, nights linked | 98 × 2, 6 × 3 | 98 × 2, 6 × 3 |
| Controls, detections linked | 78 × 2, 26 × 3 | 80 × 2, 24 × 3 |

`l2/src/near_v2.py` lists every catalogue row within 1″ of the final N-body orbit, with no magnitude or stationarity cut ([`near_v2.log`](../l2/results_v2/near_v2.log)). Besides the 25 used, there are only two, on 2011-12-17 and 2013-12-05. Both coincide with a stationary star seen on 25 and 29 other nights, so they cannot be attributed to the object. The first pass excluded them for the same reason.

So the approximate propagator did not cause any missed detection, and the control result is unchanged.

## 3. Uncertainty of the semi-major axis

`l2/src/errors_v2.py`, log [`errors_v2.log`](../l2/results_v2/errors_v2.log).

| Test | a (au) | error (au) | Comment |
| --- | --- | --- | --- |
| A. First-pass fit, independent errors | 62.6375 | 0.0089 | reproduces the first pass exactly (χ² 44.90 for 50 values) |
| B. Leave one night out, final weights | | | Σχ² = 31.0 for 28 values: the predictions are as good as the stated errors claim. Two nights stand out: 2011-10-09 (χ² 12.4, the low-confidence z detection) and 2014-12-03 (χ² 9.3, 0.23″ in RA) |
| C. Errors shared within a night (σₙ) | 62.638–62.641 | 0.009–0.012 | maximum likelihood at σₙ = 0; even σₙ = 0.2″ only raises the error to 0.012 |
| D. Jackknife over nights | | 0.0047 | no error model needed |
| D. Bootstrap over nights (150) | | 0.0053 | |
| E. TESS prior × 0.5 / 1 / 3 / 10 / 100 | 62.643 / 62.638 / 62.614 / 62.599 / 62.597 | | **a moves by 0.04 au** as the TESS prior is weakened |

**Reading.** The PS1 data themselves support an error of about 0.005–0.012 au on a: the leave-one-night-out test passes, and allowing night-correlated errors changes little. Same-night correlation, the review's main worry, is not the issue.

The real issue is the TESS prior. The joint fit depends on the TESS posterior from the no-method run, and that posterior appears to be offset by a few arcseconds (the PS1-only orbit predicts the 2022 TESS position 3.4″ away). Weakening the prior moves a from 62.637 to 62.597 au, about four times the formal error.

On the review's point about the PS1-only versus joint comparison: in the bootstrap over nights, PS1-only minus joint is −0.046 ± 0.064 au. The 0.040 au difference is therefore not significant by itself, but it measures how much the answer depends on the TESS prior.

**Recommended values** (formal error and prior systematic added in quadrature; [`orbit_v2.csv`](../l2/results_v2/orbit_v2.csv)):

| | First pass | Corrected | MIT paper |
| --- | --- | --- | --- |
| a (au) | 62.637 ± 0.009 | **62.64 ± 0.04** | 62.645 ± 0.020 |
| e | 0.4509 ± 0.0001 | **0.4509 ± 0.0006** | 0.45106 ± 0.00017 |
| i | 16.4004° ± 0.0001° | 16.4004° ± 0.0001° | 16.40040° ± 0.00010° |
| q (au) | 34.392 ± 0.003 | **34.39 ± 0.01** | 34.388 ± 0.006 |

All corrected values agree with the paper within 0.3σ. Compared with TESS alone (a = 62.6 ± 1.0), adding PS1 shrinks the error on a about 25-fold, not 110-fold as the first pass stated. Our epoch (JD 2459900) differs from the paper's (JD 2460000.5) by 100 days; the change in osculating elements over that interval is far below these errors.

## Not done

- The TESS astrometric offset itself was not traced. Fixing it would need a new TESS fit, which belongs to the no-method run and is left untouched.
- The 11 extra nights compared with the paper's Pan-STARRS table are still unexplained.

## Files

Code: `l2/src/fix_ids.py`, `find_v2.py`, `near_v2.py`, `errors_v2.py`, `elements_v2.py`. Run from a folder that links `src` to `l1/c/src`, `work/chain_v2.npy` to the no-method posterior, and `work2/det`, `work2/ns.npy` to the blind session's PS1 cache (local, not in git).
