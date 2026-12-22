# Reproducing the discovery of TESS TNO-2 with Claude Opus 5.5

*Final version (2026-12-21). The version first published, before the review corrections and step 4, is kept unchanged in [`archived/`](archived/).*

## Summary

In November 2026 two groups independently found TESS TNO-2 (2010 WD81), a dwarf-planet candidate about 57 au from the Sun, hidden in public images from NASA's TESS satellite. One was a team at MIT searching eight years of TESS data. The other was Nolan Koblischke at the University of Toronto, who had Claude Fable 5.2 lead the search and found it in under five hours.

We repeated the work with **Claude Opus 5.5** in Claude Code, keeping the answer hidden from the AI. In fresh sessions with no internet access, the AI found the object in TESS images in **26 minutes** when given the published method, and in **77 minutes** when given no method at all. Then, using only the orbit it had derived itself, it found the object again on **14 nights of Pan-STARRS data from 2010–2014** in another **31 minutes**. Its final orbit agrees with the MIT paper within the errors.

Finally, a fresh session was given **a whole TESS detector** (12° × 12°, 1155 images) with no method and no hint of what it contained. In **3 h 15 min** it found **every known object bright enough for TESS** (four of four brighter than V ≈ 21.5, including TNO-2, one of them flagged only as "possible"), reported **no false objects**, and measured its own detection limit correctly. The AI sessions cost about $14.5 in total at API prices, and everything ran on one Mac.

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

## 6. Step 4: blind search of a whole TESS detector

Steps 1–3 searched three small patches that we knew contained the object. Step 4 asks a harder question: given an entire detector, with no method and no hint of what is there, how many real objects does the AI find, how many does it miss, and how many false ones does it report?

**Field.** TESS sector 19, camera 1, CCD 4: about 12° × 12° of sky (roughly 110 times the area of one patch), 2019 Nov 28 – Dec 23, 1155 thirty-minute images. We chose it because, among the sectors with 30-minute images (1–26), it holds the most known trans-Neptunian objects bright enough for TESS in the JPL list. Eight known objects cross it: four brighter than V ≈ 21.5 ((84922) 2003 VS2, (19521) Chaos, TNO-2 and 2018 RW137), two at V 21.6–21.8 and two at V ≈ 22.3. The patches of steps 1–3 were cut from this detector. The list of known objects is the [answer key](l3/answer_key.csv); it was never in the session's folder.

**Data (prepared by us, 31 min).** The images were streamed from the public MAST copy on AWS (41 GB in 13 min), cropped to the 2048 × 2048 science pixels and packed into one 19 GB array; the downloaded files were deleted. Each image kept its header and sky coordinates. We added the mid-exposure time and TESS's position, and a Gaia DR3 star list (802,000 stars to G = 17).

**Task.** Find moving objects in the outer solar system, "report every object you believe is real", and say how complete the search is. No method, no paper, no network. Time limit 10 hours. Text: [l3/TASK.md](l3/TASK.md).

**What the AI built.** Everything below was the session's own choice ([its log](l3/results/log.md)):

- Combined the images into 3-hour bins, removed the static sky with a per-pixel template, and fitted out slow drifts pixel by pixel.
- Measured the star image from 1454 Gaia stars and its own magnitude zero point.
- Searched about 37,000 motions (roughly 11–800 au) by shift-and-stack over the full detector, including the curvature caused by TESS's own orbit.
- **Null tests.** It ran the identical search on three sets that cannot contain real objects: the data with the sign flipped, and the "prograde" direction in which outer-solar-system objects cannot move at this time of year, plain and sign-flipped. It set its threshold where those null sets give zero detections.
- **Noise calibration.** It found that the stacked significance was 1.55 times wider than random noise, because the field is crowded (near the Galactic plane), and rescaled all significances by that factor.
- **Completeness.** It injected 400 fake objects into the raw images and ran the full pipeline on them.
- **Distances.** It fitted each object's distance from the parallax caused by TESS's and Earth's motion.

It also caught its own mistakes. When its first search maps showed stripes and 21,000 peaks, it stopped the search at 65%, added a cleaning step and started again. It noticed that a time table was out of date after the change, and that two of its fits had wrong inputs (photometry read from the wrong time bins; Earth's motion counted twice). It fixed each one and wrote it in its log.

**Result.**

| AI label | AI significance | AI V (est.) | AI distance from TESS | Known object | V (JPL) | Distance (JPL) | Position error |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | 37σ | 19.6 | 34.5 au (31–39) | (84922) 2003 VS2 | 19.6 | 35.7 au | 6.3″ |
| B | 15σ | 21.0 | 45 au (37–59) | (19521) Chaos | 20.8 | 40.3 au | 6.6″ |
| C | 12σ | 21.0 | 84 au (64–128); 54–64 au if bound and prograde | TESS TNO-2 (2010 WD81) | 21.3 | 56.9 au | 6.3″ |
| p1, "possible" | 7.5σ | 21.7 | — | 2018 RW137 | 21.5 | 33.2 au | 8.4″ |

- **Found:** all four known objects brighter than V ≈ 21.5. The fourth was reported as "possible", not claimed, because its signal lies where the null tests also produce a few false peaks.
- **False:** none. No reported object, real or possible, is spurious.
- **Missed:** 2003 YO179 (V 21.6) crosses the corner that the AI excluded because of scattered light. 2003 UP292 (V 21.8) runs along the detector edge and is fainter than the AI's measured 50% limit. 2024 XX49 and 2025 BD4 (V ≈ 22.3) are too faint for TESS.
- **Its own limit was right.** Its injection test gives 50% completeness at V ≈ 21.5 and about 77% for brighter objects. In practice it found everything brighter than V 21.5 and nothing fainter. Completeness falls to about 25% for slow motions (under 1.5 pixels a day, roughly beyond 100 au).
- **Accuracy.** Positions are 6–8″ from JPL (about 0.3 TESS pixel), larger than the ±2.5″ it quoted, and mostly in the same direction, which suggests one shared systematic that we have not traced. Its sector-average motions match JPL (2003 VS2: −4.048 vs −4.042 pixels a day). For TNO-2 the parallax alone preferred 84 au; the AI noted that a bound prograde orbit requires 54–64 au and reported both. The true value is 56.9 au.

![Whole detector with the tracks of known objects and the AI's detections](figs/l3_ccd_map.png)

*Figure 5. The whole detector (one image). Green: known objects the AI found. Red: known objects it missed. Blue circles: positions the AI reported. Orange box: the corner the AI excluded because of scattered light.*

![The AI's stamps of its objects and the strongest rejected candidates](l3/results/stamps.png)

*Figure 6. Made by the AI. Rows A, B, C: its three objects; p1: the "possible" one (2018 RW137); p2–p4: the strongest candidates it rejected. Columns: all images stacked along the motion, each of the two TESS orbits separately, and a stack with no motion (a real moving object disappears).*

**Time:** 3 h 15 min (17:41–20:56), $7.92, 125 turns, no human intervention. About 1 h 20 min of this was the two full-detector searches. The run used about 11 of the Mac's 16 cores; the CPU stayed at about 88 °C (peaks of 100–107 °C) with the fans at about 3,500 rpm throughout. Larger searches should not run on a laptop.

## 7. Time and cost

| Step | Who | Time | Cost (API prices) |
| --- | --- | --- | --- |
| 0. Check the data, with the answer | Claude Code with the author | ~2 h 24 min | — |
| Prepare blind data and isolation | Claude Code with the author | 14 min | — |
| 1. Blind search, method given | isolated Claude session | 26 min | $2.07 |
| 2. Blind search, no method | isolated Claude session | 77 min | $2.84 |
| 3. Archive recovery | isolated Claude session | 31 min | $1.70 |
| Prepare whole-detector data | Claude Code with the author | 31 min | — |
| 4. Whole detector, no method | isolated Claude session | 3 h 15 min | $7.92 |

**From no method to an archive-confirmed orbit, the AI took 1 h 48 min** (steps 2 + 3), about $4.5.

These times cannot be compared directly with Koblischke's "under five hours": his Claude also decided where in the sky to look, while we gave ours three small patches that contain the object. It is also not stated whether his five hours include the archive work.

## 8. How we kept the AI from seeing the answer

- Every blind run was a new session with no memory, launched with `claude -p --safe-mode` and a sandbox that could not read this repository, other projects, past conversations or temporary files.
- Steps 1, 2 and 4 had no network. Step 3 could reach only `catalogs.mast.stsci.edu` and `ps1images.stsci.edu`; we tested that JPL and the Minor Planet Center were blocked.
- The cutout centres were shifted at random, and the task said there might be nothing there.
- Opus 5.5's training data ends in June 2026, before the object was announced.
- Before step 4 we moved all earlier blind results and temporary files out of the session's folder, so that it held only the task, the images, the frame table and the star list.
- Afterwards we read every command each session ran (22, 37, 26 and 124 commands). No session read anything beyond its own files and the allowed sites. None of the sessions mentioned TNO-2, 2010 WD81 or Koblischke (nor, in step 4, any other known object), and each wrote that it did not recognise the objects.

## 9. What this does not show

- **We chose where to look.** The patches of steps 1–3 (about 1.1° across each) contain the object. For step 4 we chose the detector with the most known bright objects. The AI never decided where to look.
- **Step 4 found nothing new.** This sky was already searched by MIT. It shows that the search is complete and clean to V ≈ 21.5 on one detector, not that it finds new objects.
- **One detector.** Detectors with more scattered light, fewer stars or slower objects may behave differently.
- **The AI did not invent shift-and-stack.** The method is decades old and very likely in its training data. What it showed is that, without hints, it chose and built a working version, and caught its own mistake.
- **Each step was run once.** We do not know how much the times would vary.
- **Hints remained in the task:** star catalogues, TESS geometry, and the phrase "slowly moving objects".
- **Brightness:** all three of our independent pipelines measure the object 10–40% brighter than the paper. We have not found out why.
- **Extra nights:** we do not yet know why we find 11 more Pan-STARRS nights than the paper lists.
- ZTF, Subaru and the other archives used in the original work were not tried.

## 10. Status

This reproduction is complete; step 4 is its last step. We are not continuing to search TESS for new objects. For the record, finding objects that are not yet known would mean going where MIT did not look:

- **Slow movers beyond about 150 au.** These move less than one pixel a day. The AI's pipeline found only about 25% of injected objects this slow, because its per-pixel drift removal also removes part of their light. The method would have to change first.
- **More sky.** One detector took 3 h 15 min at full load on a 16-core Mac. A sector has 16 detectors, and there are about 100 sectors. The images are already on AWS, so the search could run there instead of being downloaded.
- **Letting the AI choose the field**, which none of our steps tested.

## Independent review and corrections

After the runs, OpenAI Codex reviewed the archive recovery and orbit fit: [codex_review.md](notes/codex_review.md). It raised three points, which we then checked and corrected after the fact, with the answer known ([step 9](notes/09-codex-fixes.md)):

1. **The 25 Pan-STARRS detection IDs had lost their last digits** (read as floating-point numbers). All 25 were recovered from the raw catalogue.
2. **The search used an approximate orbit propagator** (2.4″ off in 2010). Rerun with the N-body propagator, it finds the same 25 detections on the same 14 nights, the 104 control tracks still link at most 3 nights, and no detection near the orbit was missed.
3. **The ±0.009 au error on a was too optimistic.** The Pan-STARRS data alone support about ±0.01 au, but the result depends on the TESS positions, which carry a systematic error. The corrected value is a = 62.64 ± 0.04 au.

None of this changes the conclusions: the object recovered is TESS TNO-2, and the orbit agrees with the MIT paper. The AI's first-pass results are kept unchanged in `l2/results/` (and in [`archived/`](archived/), the version first published), so that the reported times stay accurate; corrected outputs are in `l2/results_v2/`.

## Files

| What | Where |
| --- | --- |
| Task given to each blind session | [step 1](l1/a/TASK.md) ([method](l1/a/METHOD.md)), [step 2](l1/c/TASK.md), [step 3](l2/TASK.md), [step 4](l3/TASK.md) |
| Each session's own report and log | [step 1](l1/a/results/report.md), [step 2](l1/c/results/report.md), [step 3](l2/results/report.md), [step 4](l3/results/report.md) |
| Code written by the AI | `l1/a/src`, `l1/c/src`, `l2/src`, `l3/src` |
| Step 4: objects, all 1389 candidates, answer key | [objects.csv](l3/results/objects.csv), [candidates.csv](l3/results/candidates.csv), [answer_key.csv](l3/answer_key.csv) |
| Every Pan-STARRS detection | [detections.csv](l2/results/detections.csv) (first pass), [with corrected IDs](l2/results_v2/detections_ids_fixed.csv) |
| Our scripts (data, step 0, isolation, figures) | `src` (step 4: `l3_pick.py`, `l3_fetch.py`, `l3_frames.py`, `l3_gaia.py`, `l3_key.py`, `l3_fig.py`, `run_blind_l3.sh`) |
| Working notes and measured times | [notes](notes/README.md), [times](notes/用时.md) |
| AI mistakes and human interventions | [ai-logs](../ai-logs/) |

Image data is not stored in the repository; `src/make_blind.py` (steps 1–3) and `src/l3_fetch.py` (step 4) download it again from MAST.

## Data and credits

TESS and Pan-STARRS1 data from MAST; star catalogues from Gaia DR3; known outer-solar-system objects from the JPL Small-Body Database. Work by Dong Zhang with Claude Code (Opus 5.5).
