"""Codex review item 1: recover the exact PS1 detectID of each catalogue detection.
The first pass read detectID as float64 and lost the last digits. Here the raw catalogue CSVs are read as text
and each row of detections.csv is matched by time (1e-5 d) and position (0.05")."""
import csv, glob, sys, numpy as np
det_dir, src_csv, out_csv = sys.argv[1:4]
raw = []
for f in glob.glob(f'{det_dir}/*.csv'):
    with open(f) as fh:
        for r in csv.DictReader(fh): raw.append((r['detectID'], float(r['obsTime']), float(r['ra']), float(r['dec'])))
ids = np.array([r[0] for r in raw]); T = np.array([r[1] for r in raw]); RA = np.array([r[2] for r in raw]); DE = np.array([r[3] for r in raw])
rows = list(csv.DictReader(open(src_csv, encoding='utf-8-sig'))); n_fix = 0
for r in rows:
    if r['source'] != 'PS1 DR2 detection': continue
    t, a, d = float(r['mjd_utc']), float(r['ra_deg']), float(r['dec_deg'])
    k = np.where((abs(T - t) < 1e-5) & (np.hypot((RA - a)*np.cos(np.radians(d)), DE - d)*3600 < .05))[0]
    u = sorted(set(ids[k]))
    assert len(u) == 1, (t, u)
    print(f'{t:.6f}  old {r["ps1_detectID"]}  ->  {u[0]}' + ('' if u[0] == r['ps1_detectID'] else '  (fixed)'))
    n_fix += u[0] != r['ps1_detectID']; r['ps1_detectID'] = u[0]
with open(out_csv, 'w', encoding='utf-8-sig', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
print('rows', sum(r['source'] == 'PS1 DR2 detection' for r in rows), 'fixed', n_fix, 'unique', len({r['ps1_detectID'] for r in rows if r['ps1_detectID']}))
