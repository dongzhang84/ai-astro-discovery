# Step 10 (L3): blind search of a whole TESS detector

2026-12-21. Sector 19, camera 1, CCD 4. Blind, no method. First pass; nothing below was changed after the run.

## Purpose and input

Test whether an isolated session, given a whole detector and no method, finds the known objects on it, how many it misses, and how many false ones it reports.

The session received only these files (in `~/Projects/tno2-blind`):
- `TASK.md` ([copy](../l3/TASK.md));
- `data/s0019_1-4/flux.npy`: 1155 × 2048 × 2048 float32, 19 GB;
- `frames.csv`: times, quality flags, and TESS's position in au;
- `headers/`: one header per frame, with its sky coordinates;
- `gaia_G17.fits`.

## Preparation (by us, 17:10–17:41, 31 min)

| Part | Script | Result |
| --- | --- | --- |
| Choose the detector | `src/l3_pick.py` (JPL list, `tess-point`) | S19 1-4: four known TNOs with V < 21.5, the most of sectors 1–26 |
| Download and pack | `src/l3_fetch.py` (8 threads, AWS public bucket) | 1155 frames, 41 GB streamed in about 13 min, stored as 19 GB; 5 frames have no sky coordinates, 31 have nonzero quality flags |
| Times and TESS position | `src/l3_frames.py` | JD 2458816.09–2458841.14 |
| Star list | `src/l3_gaia.py` (VizieR, 16 tiles in parallel) | 801,991 stars to G = 17, 4.5 min |
| Launch | `src/run_blind_l3.sh` | same sandbox as steps 1–2, no network, $100 cap, 12-hour alarm |

Problems during preparation:
- The download stopped on frames without sky coordinates; it now flags them instead.
- The ESA Gaia service returned 503 errors, and one large VizieR request was too slow, so the star list was split into tiles.
- One table-parsing error had to be fixed.
- The clean folder still held earlier blind results, which contain the answer for TNO-2. These, and the old sessions' temporary outputs, were moved into `tno2-archived/data/blind/archive_tno2-blind/`, which is not in git.

## The run (17:41:21–20:56:19, 3 h 14 min 58 s, $7.92, 125 turns, 124 tool calls)

Main steps, from its log:
- 3-hour bins (184 used);
- per-pixel cubic detrend;
- matched filter (σ 0.75 px);
- retrograde search of 37,000 motions (38 min);
- prograde null search (42 min);
- noise calibration (×1.55);
- refinement and cuts (refined SNR ≥ 13; signal in both orbits and all four quarters);
- injection tests (stack level and end to end, 400 fakes);
- distance fits from parallax.

**Null tests.** Above SNR 13, the science data and the three null sets give 3 / 0 / 0 / 0 detections. Between SNR 11 and 13, the science data give 14 peaks and the null sets 7, 11 and 5, so peaks in that range cannot be told apart from noise.

**Mistakes the session found and fixed:**
- restarted the search after stripes and 21,000 peaks;
- caught a stale time table after the bin count changed;
- found a photometry bug that read the wrong bins;
- found that Earth's reflex motion was counted twice in the first distance fit;
- noted that it had accidentally rerun one preprocessing step, which was harmless.

## Scoring (by us, after the run)

The answer key comes from `src/l3_key.py`, using JPL elements and the per-frame sky coordinates. Positions and distances in the table are from JPL Horizons as seen from TESS (`@-95`) at the AI's reference time, JD_TDB 2458828.417.

| AI | Known object | V (JPL) | Distance, AI | Distance, JPL | Position offset (RA·cosδ, Dec) |
| --- | --- | --- | --- | --- | --- |
| A | 2003 VS2 | 19.6 | 34.5 (31–39) au | 35.7 au | −6.2″, −1.3″ |
| B | Chaos | 20.8 | 45 (37–59) au | 40.3 au | −6.6″, −0.6″ |
| C | TNO-2 | 21.3 | 84 (64–128) au; 54–64 au if bound and prograde | 56.9 au | −0.3″, −6.3″ |
| p1 (possible) | 2018 RW137 | 21.5 | — | 33.2 au | −6.7″, −5.0″ |

- **Missed:** 2003 YO179 (V 21.6, inside the excluded scattered-light corner), 2003 UP292 (V 21.8, at the edge), and 2024 XX49 and 2025 BD4 (V ≈ 22.3).
- **False objects:** none.
- **Motions.** The AI's motions are sector averages and match JPL's sector averages (2003 VS2 −4.048 vs −4.042 px/day; TNO-2 −2.637 vs −2.632). The JPL rate at a single instant differs by up to about 12%, because of TESS's 13.7-day orbit.
- **Position offsets.** The offsets are 6–8″, larger than the quoted ±2.5″. Three of the four lie mostly in −RA. Not traced.

## The Mac during the run

From `data/l3/fan.log`, read from the SMC once a minute:
- fans at about 3,250 and 3,520 rpm on average (maximum 5,777);
- CPU at about 88 °C on average, with brief peaks of 100–107 °C when a heavy step started while the fans were still slow;
- GPU at about 69 °C;
- when the session paused, the fans fell to about 1,400 rpm within a minute or two.

Decision: no more long full-load runs on this Mac.

## Files

- In the repository: [README section](../README.md#6-step-4-blind-search-of-a-whole-tess-detector), [AI report](../l3/results/report.md), [AI log](../l3/results/log.md), [AI code](../l3/src), [answer key](../l3/answer_key.csv), [figure](../figs/l3_ccd_map.png) (`src/l3_fig.py`).
- Not in git: the session transcript (`data/blind/l3_s19_1-4/`) and the 12 GB of intermediate files in `~/Projects/tno2-blind/work`.
