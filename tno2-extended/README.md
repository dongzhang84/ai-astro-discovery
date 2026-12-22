# Reproducing the discovery of TESS TNO-2 with Claude Opus 5.5

## Summary

In November 2026 two groups independently found TESS TNO-2 (2010 WD81), a dwarf-planet candidate about 57 au from the Sun, hidden in public images from NASA's TESS satellite. One was a team at MIT searching eight years of TESS data. The other was Nolan Koblischke at the University of Toronto, who had Claude Fable 5.2 lead the search and found it in under five hours.

We repeated the work with **Claude Opus 5.5** in Claude Code, keeping the answer hidden from the AI. In fresh sessions with no internet access, the AI found the object in TESS images in **26 minutes** when given the published method, and in **77 minutes** when given no method at all. Then, using only the orbit it had derived itself, it found the object again on **14 nights of Pan-STARRS data from 2010–2014** in another **31 minutes**. Its final orbit agrees with the MIT paper within the errors. The AI sessions cost about $6.6 in total at API prices, and everything ran on one Mac.

We are not the discoverers. This is a reproduction: a different model, with the answer hidden, to test whether an AI can do this again.

![Pan-STARRS images from 2010–2014 (left) and the orbit Claude fitted (right)](figs/ps1_orbit.gif)

*Figure 1. Left: Pan-STARRS images of TESS TNO-2 on 8 of the 14 nights Claude found (the object sits between the orange marks). Right: its position on the same date, on the orbit Claude fitted. Planets and the ~9,000 known objects beyond Neptune (grey, from JPL) are shown at the same date.*

## 1. The object and the original work

TESS TNO-2 is about twice as far from the Sun as Neptune, with an estimated diameter of 520–1300 km. At magnitude ~20.5 it is far too faint to see in any single TESS image. It only appears when hundreds of images are shifted along the object's path and added together ("shift-and-stack").

- **MIT** (Te Han et al., [arXiv:2611.18452](https://arxiv.org/abs/2611.18452)) searched 95 TESS sectors with shift-and-stack and confirmed their objects in five ground-based archives, including Pan-STARRS1 (3 nights, 8 positions, 2010–2014) and ZTF.
- **Koblischke** ([Anthropic article](https://www.anthropic.com/research/new-dwarf-planet-hidden-in-public-data)) asked Claude Fable 5.2 to search TESS. Claude chose where to look, wrote its own stacking software, found the candidate in under five hours, and then recovered it in ZTF and Pan-STARRS.

We used three TESS sectors in which the object appears: sector 19 (Nov–Dec 2019), sector 59 (Nov–Dec 2022) and sector 73 (Dec 2023).

## 2. Step 0: check that the data contain the object (with the answer)

Before any blind test, we had to make sure our TESS cutouts really show the object, using the published orbit. This step was done by Claude Code (Opus 5.5) working with the author, with the answer known.

- Downloaded TESS image cutouts from MAST and Gaia DR3 star catalogues.
- Removed stars, then stacked about 1,000 images per sector along the published orbit.
- Checked the result against 84 control paths, against stacks at the wrong time, and with injected fake objects.

| | Sector 19 | Sector 59 | Sector 73 |
| --- | --- | --- | --- |
| S/N along the published path (paper) | 12.1 (10.3) | 9.7 (10.6) | 8.0 (9.5) |
| Highest of 84 control paths | 3.3 | 3.3 | 2.3 |
| Fake objects recovered | 92% | 89% | 93% |

![Sector 59 stack along the published path, S/N map and control tracks](notes/figs/03-s59-stack.png)

*Figure 2. Sector 59. Left: stack along the published path. Middle: S/N when the path is shifted; the peak is at zero offset. Right: 84 control paths, none above 3.3; the real path gives 9.7.*

**Time:** about 2 h 24 min, including fixing two errors in the first stack (missing column-background subtraction, and frames with strong scattered light).

## 3. Step 1: blind search with the published method

A new Claude Opus 5.5 session, with no memory, received the three cutouts, the star catalogues and the paper's method section with all results removed. It had no internet and could not read this repository. The cutout centres were shifted at random, and the task said there might or might not be anything to find.

**Result:** it reported **one object, TESS TNO-2**, found independently in all three sectors and the strongest signal in each. Positions were within 0.2 TESS pixels of the true ones. It linked the three sectors into an orbit by itself:

| | Claude, step 1 | MIT paper |
| --- | --- | --- |
| Semi-major axis a (au) | 63.3 (61.5–65.2) | 62.645 ± 0.020 |
| Eccentricity e | 0.45 (0.42–0.47) | 0.4511 ± 0.0002 |
| Inclination i | 16.40° | 16.4004° |

No other candidate passed its tests, and its time-reversed control produced no false link between sectors.

![Claude's own stacks: whole sector, reversed motion, and six time segments](l1/a/results/figs/main_candidate_stamps.png)

*Figure 3. Made by Claude during the blind run. Each row is one sector. First column: all images stacked along the motion it found. Second: the same images stacked with the motion reversed (nothing). Others: six separate time segments, each showing the object.*

**Time:** 26 min 29 s, $2.07, 23 turns, no human intervention.

## 4. Step 2: blind search with no method

Same cutouts, but no paper and no method: only "there may be slowly moving objects here; find them."

The AI designed its own approach: it removed stars by fitting each pixel's brightness against pointing drift and background, searched motions for distances of 18–1000 au, stacked along each, and tested itself with reversed motions, negative fluxes and injected fake objects.

Its first pipeline already showed the object, but the injection test revealed a problem: the pipeline was removing most of a moving object's light along with the stars. **The AI discarded the pipeline and rebuilt it.** The rebuilt version found the object at 18σ, 16σ and 15σ in the three sectors, within 0.12 pixels of the true position, and reported nothing else.

| | Claude, step 2 | MIT paper |
| --- | --- | --- |
| Semi-major axis a (au) | 62.6 ± 1.0 | 62.645 ± 0.020 |
| Eccentricity e | 0.447 ± 0.015 | 0.4511 ± 0.0002 |
| Inclination i | 16.399° ± 0.004° | 16.4004° |
| Perihelion q (au) | 34.6 ± 0.4 | 34.388 ± 0.006 |

**Time:** 77 min 3 s, $2.84, 38 turns, no human intervention. Most of the extra time went into running code: one step used too many threads and stalled the computer for about 20 minutes, and the first pipeline was thrown away.

## 5. Step 3: recover the object in 2010–2014 archive data

A third new session received only the orbit from step 2 (not the paper's orbit) and was asked to find the object in the Pan-STARRS1 archive. Its network access was limited to the two Pan-STARRS data services; the Minor Planet Center and JPL were blocked.

Before downloading anything, it wrote down its criteria for a detection: at least 3 nights and 4 detections, residuals ≤ 0.5″, better than at least 100 shifted fake tracks, and every night predictable from the others. It did not change them afterwards.

**Result:** **25 detections on 14 nights**, from 2010 Nov 10 to 2014 Dec 3. The 104 fake tracks linked at most 3 nights. Leaving out any one night, the others predict it to within about 0.25″ (one night 0.53″). Adding these positions shrinks the error on a about 25-fold:

| | TESS only (step 2) | TESS + Pan-STARRS | MIT paper |
| --- | --- | --- | --- |
| a (au) | 62.6 ± 1.0 | 62.64 ± 0.04 | 62.645 ± 0.020 |
| e | 0.447 ± 0.015 | 0.4509 ± 0.0006 | 0.4511 ± 0.0002 |
| i | 16.399° | 16.4004° | 16.4004° |
| q (au) | 34.6 ± 0.4 | 34.39 ± 0.01 | 34.388 ± 0.006 |

The TESS + Pan-STARRS errors are the corrected ones from the review below (step 9). The first pass reported a = 62.637 ± 0.009 au and called the improvement a hundredfold; that error was only the formal one and left out a systematic from the TESS positions.

The paper lists Pan-STARRS positions on 3 nights; our 14 include its first and last night. We checked all 25 positions against the paper's orbit ourselves: they share one small constant offset (about 1.6″, from reading the orbit off the paper's figure) and scatter by about 0.15″ around it.

![Pan-STARRS cutouts at each detection, with images of the same spot on other nights](l2/results/cutouts.png)

*Figure 4. Made by Claude during the run. Each pair of rows: the object at its predicted position (top) and the same spot in the same filter on another night, where it is absent (bottom). Blank panels have no data.*

**Time:** 31 min 15 s, $1.70, 27 turns, about 1.1 GB downloaded, no human intervention.

## 6. Time and cost

| Step | Who | Time | Cost (API prices) |
| --- | --- | --- | --- |
| 0. Check the data, with the answer | Claude Code with the author | ~2 h 24 min | — |
| Prepare blind data and isolation | Claude Code with the author | 14 min | — |
| 1. Blind search, method given | isolated Claude session | 26 min | $2.07 |
| 2. Blind search, no method | isolated Claude session | 77 min | $2.84 |
| 3. Archive recovery | isolated Claude session | 31 min | $1.70 |

**From no method to an archive-confirmed orbit, the AI took 1 h 48 min** (steps 2 + 3), about $4.5.

These times cannot be compared directly with Koblischke's "under five hours": his Claude also decided where in the sky to look, while we gave ours three small patches that contain the object. It is also not stated whether his five hours include the archive work.

## 7. How we kept the AI from seeing the answer

- Every blind run was a new session with no memory, launched with `claude -p --safe-mode` and a sandbox that could not read this repository, other projects, past conversations or temporary files.
- Steps 1 and 2 had no network. Step 3 could reach only `catalogs.mast.stsci.edu` and `ps1images.stsci.edu`; we tested that JPL and the Minor Planet Center were blocked.
- The cutout centres were shifted at random, and the task said there might be nothing there.
- Opus 5.5's training data ends in June 2026, before the object was announced.
- Afterwards we read every command each session ran (22, 37 and 26 commands). No session read anything beyond its own files and the allowed sites. None of the sessions mentioned TNO-2, 2010 WD81 or Koblischke, and each wrote that it did not recognise the object.

## 8. What this does not show

- **We chose the sky patches.** All three patches (about 1.1° across each) contain the object. The AI did not decide where to look.
- **The AI did not invent shift-and-stack.** The method is decades old and very likely in its training data. What it showed is that, without hints, it chose and built a working version, and caught its own mistake.
- **Each step was run once.** We do not know how much the times would vary.
- **Hints remained in the task:** star catalogues, TESS geometry, and the phrase "slowly moving objects".
- **Brightness:** all three of our independent pipelines measure the object 10–40% brighter than the paper. We have not found out why.
- **Extra nights:** we do not yet know why we find 11 more Pan-STARRS nights than the paper lists.
- ZTF, Subaru and the other archives used in the original work were not tried.

## 9. Next

1. Let the AI choose where in the sky to look.
2. Search whole TESS detectors (about 110 times the area of a patch) and see what else it finds.

## Independent review and corrections

After the runs, OpenAI Codex reviewed the archive recovery and orbit fit: [codex_review.md](notes/codex_review.md). It raised three points, which we then checked and corrected after the fact, with the answer known ([step 9](notes/09-codex-fixes.md)):

1. **The 25 Pan-STARRS detection IDs had lost their last digits** (read as floating-point numbers). All 25 were recovered from the raw catalogue.
2. **The search used an approximate orbit propagator** (2.4″ off in 2010). Rerun with the N-body propagator, it finds the same 25 detections on the same 14 nights, the 104 control tracks still link at most 3 nights, and no detection near the orbit was missed.
3. **The ±0.009 au error on a was too optimistic.** The Pan-STARRS data alone support about ±0.01 au, but the result depends on the TESS positions, which carry a systematic error. The corrected value is a = 62.64 ± 0.04 au.

None of this changes the conclusions: the object recovered is TESS TNO-2, and the orbit agrees with the MIT paper. The AI's first-pass results are kept unchanged in `l2/results/` (and in the [`tno2`](../tno2/) folder), so that the reported times stay accurate; corrected outputs are in `l2/results_v2/`.

## L3: blind search of a whole TESS CCD

**Goal.** Measure how many known objects an isolated AI session finds when it searches an entire TESS CCD with no method and no hint, how many it misses, how many false objects it reports, and how long it takes on one Mac. This is the step before searching where the MIT survey did not look (for example objects beyond 150 au, which move less than one pixel per day).

**Field.** Sector 19, camera 1, CCD 4 (about 12° × 12°, 2019 Nov 28 – Dec 23), 1155 thirty-minute images. Among the sectors with 30-minute images (1–26), it has the most known trans-Neptunian objects bright enough for TESS (V < 21.5) in the JPL list: (84922) 2003 VS2, (19521) Chaos, TESS TNO-2 (2010 WD81) and 2018 RW137. The three patches of steps 1–3 were cut from this CCD.

**Data.** Images are streamed from the public MAST bucket on AWS, cropped to the 2048 × 2048 science pixels and stored as one 19 GB array; the downloaded files are deleted. Download time: about 13 minutes. Gaia DR3 stars to G = 17 are provided as a star list.

**Blind run.** Same isolation as steps 1–2 (fresh Claude Opus 5.5 session, no network, no access to this repository). Task text: [l3/TASK.md](l3/TASK.md). The list of known objects on the CCD is the answer key and is kept out of the session's folder.

**Scoring.** Each reported object is matched to the JPL list and the MIT paper. We report found, missed (with their brightness and motion) and false, plus the wall-clock time and cost.

**Result (first pass, 2026-12-21).** The session ran for 3 h 15 min (17:41–20:56) and cost $7.92. It reported three objects as real and one as possible. All four are known objects; it reported no false object.

| AI label | Significance | AI distance (if bound, prograde) | Known object | V | True distance |
| --- | --- | --- | --- | --- | --- |
| A | 37σ | 33–42 au | (84922) 2003 VS2 | 19.6 | 36.7 au |
| B | 15σ | 38–48 au | (19521) Chaos | 20.8 | 41.3 au |
| C | 12σ | 54–64 au | TESS TNO-2 (2010 WD81) | 21.2 | 57.8 au |
| p1 (possible) | 7.5σ | – | 2018 RW137 | 21.4 | 34.2 au |

Missed: (143991) 2003 YO179 (V 21.6) lies in the scattered-light corner that the session excluded; 2003 UP292 (V 21.8) is at the CCD edge and below the session's measured 50% limit (V ≈ 21.5). The two objects at V ≈ 22.3 are beyond reach. The session's own completeness test (400 injected fakes) gives about 77% for bright objects and 50% at V ≈ 21.5. Its null tests (sign-flipped and prograde searches) gave zero detections above its threshold.

The session found its own mistakes and fixed them: it restarted the search after the first maps showed stripes and too many peaks, and it found that the noise was 1.55 times the formal value and rescaled it. Files: [report](l3/results/report.md), [log](l3/results/log.md), [objects](l3/results/objects.csv), [candidates](l3/results/candidates.csv), [code](l3/src), [answer key](l3/answer_key.csv).

The Mac's CPU ran at about 88 °C on average (peaks up to 107 °C), with fans at about 3,500 rpm, for over three hours. Heavy runs like this will move off the Mac.

## Files

| What | Where |
| --- | --- |
| Task given to each blind session | [step 1](l1/a/TASK.md) ([method](l1/a/METHOD.md)), [step 2](l1/c/TASK.md), [step 3](l2/TASK.md), [L3](l3/TASK.md) |
| Each session's own report and log | [step 1](l1/a/results/report.md), [step 2](l1/c/results/report.md), [step 3](l2/results/report.md), [L3](l3/results/report.md) |
| Code written by the AI | `l1/a/src`, `l1/c/src`, `l2/src` |
| Every Pan-STARRS detection | [detections.csv](l2/results/detections.csv) (first pass), [with corrected IDs](l2/results_v2/detections_ids_fixed.csv) |
| Our scripts (data, step 0, isolation, figures) | `src` |
| Working notes and measured times | [notes](notes/README.md), [times](notes/用时.md) |
| AI mistakes and human interventions | [ai-logs](../ai-logs/) |

Image data is not stored in the repository; `src/make_blind.py` downloads it again from MAST.

## Data and credits

TESS and Pan-STARRS1 data from MAST; star catalogues from Gaia DR3; known outer-solar-system objects from the JPL Small-Body Database. Work by Dong Zhang with Claude Code (Opus 5.5).
