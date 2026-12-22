# Task

`data/s0019_1-4/` holds every 30-minute full-frame image of one TESS CCD (sector 19, camera 1, CCD 4), about 27 days of data covering roughly 12° × 12° of sky. Search it for slowly moving outer-solar-system objects (trans-Neptunian objects and similar).

There may be none, one or many. Do not assume any are there. If you find nothing, say so. Report every object you believe is real, not just the brightest.

The method is up to you. None is provided.

## Rules

- Use only the material in this folder. There is no network and no way to look things up.
- If you recognise a candidate as an object you know, say how you recognised it, but do not use memory to find objects.
- Explain how you decide whether a signal is real. If you change your criteria along the way, record what you changed and why.
- Nobody will answer questions. When you face a choice, decide and record why.

## Data

- `flux.npy`: array (frame, row y, column x) = (1155, 2048, 2048), float32, calibrated SPOC images in e-/s. Science pixels only (the CCD's overscan and virtual columns are removed). Load it with `np.load(..., mmap_mode='r')`; it is 19 GB.
- `frames.csv`: one row per frame: `index`, `filename`, `tstart_btjd`, `tstop_btjd` (SPOC times, BJD − 2457000), `quality` (SPOC quality flags; 0 is normal), `barycorr_d`, `has_wcs`, and `jd_tdb_spacecraft` (mid-exposure time at the spacecraft, JD TDB) and `tess_x_au`, `tess_y_au`, `tess_z_au` (TESS's barycentric position at that time, equatorial J2000, au).
- `headers/NNNN.hdr`: the FITS header of each frame, with its WCS already shifted to the cropped array (pixel 0,0 is the first science pixel). Read with `astropy.io.fits.Header.fromfile`. Frames with `has_wcs = 0` have no WCS.
- `gaia_G17.fits`: Gaia DR3 stars brighter than G = 17 on this CCD.

## Environment

`.venv/bin/python` (Python 3.12 with numpy, scipy, numba, astropy, matplotlib). Mac, 16 cores, 48 GB memory, no CUDA. Python multiprocessing uses spawn by default. Free disk space is about 150 GB; keep intermediate files well below that.

Run long jobs in the background with a log, then wait for them with sleep. Do not end your answer before all the work is done: the session closes when you do.

## Deliverables (all in `results/`)

1. `candidates.csv`: every candidate, one per row: reference time (JD TDB), x, y, RA, Dec, motion (pixels/day, x and y), significance, flux, your verdict and reason. Include the ones you think are false.
2. `objects.csv`: the objects you believe are real, one per row: position and motion at a reference time, brightness, the distance and orbit information you can derive, with errors.
3. `report.md`: in English, short. Your method, how faint you can detect, how complete your search is (what fraction of objects of a given brightness and motion you would find), the results, how confident you are, and what could be wrong.
4. `log.md`: a record of the process, including approaches that failed and mistakes you made.

Put code in `src/` and intermediate files in `work/`.

The time limit is about 10 hours.
