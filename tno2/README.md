# Reproducing TESS TNO-2 with Claude Opus 5.5

**With no method, no answer and no internet, Claude Opus 5.5 found a dwarf-planet candidate in NASA TESS images that was announced only last month. Then, using only the orbit it had worked out itself, it found the object again in Pan-STARRS data from 2010–2014. Total AI time: 1 h 48 min, about $4.5 at API prices.**

![Pan-STARRS images from 2010–2014 (left) and the orbit Claude fitted (right)](figs/ps1_orbit.gif)

*Left: Pan-STARRS images of the object on 8 of the 14 nights Claude found, 2010–2014. Right: where it was on the same date, on the orbit Claude fitted. Grey dots are the ~9,000 known objects beyond Neptune (JPL), shown at the same date.*

## The object

TESS TNO-2 (2010 WD81) is about 57 au from the Sun, almost twice as far as Neptune, with an estimated diameter of 520–1300 km. It was found independently by two groups in November 2026:

- Te Han et al. at MIT, in a systematic search of eight years of TESS images ([arXiv:2611.18452](https://arxiv.org/abs/2611.18452)).
- Nolan Koblischke (University of Toronto), who had Claude Fable 5.2 lead the search and found it in under 5 hours ([Anthropic article](https://www.anthropic.com/research/new-dwarf-planet-hidden-in-public-data)).

We did not discover it. This is a **reproduction**: a different model, with the answer hidden, to see whether an AI can do it again.

## Results

| | Paper's method given | No method given | Plus archive data | MIT paper |
| --- | --- | --- | --- | --- |
| Found it | yes | yes | 14 nights, 25 detections | |
| False objects reported | 0 | 0 | | |
| AI time | 26 min | 77 min | 31 min more | |
| Cost (API prices) | $2.07 | $2.84 | $1.70 | |
| Semi-major axis a (au) | 63 ± 2 | 62.6 ± 1.0 | 62.637 ± 0.009 | 62.645 ± 0.020 |
| Eccentricity e | 0.45 ± 0.03 | 0.447 ± 0.015 | 0.4509 ± 0.0001 | 0.4511 ± 0.0002 |
| Inclination i | 16.40° | 16.399° | 16.4004° | 16.4004° |

Each run was a fresh Claude Code session with no human help. The archive step started from the orbit of the no-method run.

## How we kept the AI from seeing the answer

- Every run was a new session with no memory. Commands ran in a sandbox that could not read this repository.
- The TESS searches had no network access. The archive search could reach only the two Pan-STARRS data services, not the Minor Planet Center or JPL.
- The image centres were shifted at random, and the task said there might or might not be anything to find.
- Opus 5.5's training data ends in June 2026, before the object was announced.
- After each run we checked every command it ran.

## What this does not show

- **We chose the sky patches.** All three patches (about 1.1° across each) contain the object. The AI did not decide where to look, so its times cannot be compared directly with Koblischke's 5 hours.
- **The AI did not invent the method.** Stacking images along possible paths is a decades-old technique it has very likely seen in training.
- Each condition was run once.
- Our measured brightness is about 10–40% higher than the paper's; we have not found out why.
- In the archive data we found the object on 11 more nights than the paper lists; we do not yet know why.

## Where to look

| What | Files |
| --- | --- |
| The task each run received | [method given](l1/a/TASK.md), [no method](l1/c/TASK.md), [archive](l2/TASK.md) |
| The AI's own report | [method given](l1/a/results/report.md), [no method](l1/c/results/report.md), [archive](l2/results/report.md) |
| Every archive detection | [detections.csv](l2/results/detections.csv) |
| Step-by-step notes | [notes](notes/README.md) |
| AI mistakes, human interventions | [ai-logs](../ai-logs/) |
| Measured times | [times](notes/用时.md) |

The search code in `l1/a/src`, `l1/c/src` and `l2/src` was written by the AI during the runs. Scripts for preparing data, running isolated sessions and making the figure are in `src`. Image data is not in the repository; `src/make_blind.py` downloads it again from MAST.

## Next

1. Let the AI choose where in the sky to look.
2. Search whole TESS detectors and see how many objects it finds.

## Data and credits

TESS and Pan-STARRS1 data from MAST; star catalogue from Gaia DR3; known outer-solar-system objects from the JPL Small-Body Database. Work by Dong Zhang with Claude Code (Opus 5.5).
