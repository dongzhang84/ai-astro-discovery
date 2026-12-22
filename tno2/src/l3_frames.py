"""Add spacecraft mid-exposure time (JD TDB) and TESS's barycentric position (JPL Horizons, equatorial au) to frames.csv.
SPOC FFI times are barycentric-corrected BTJD; the spacecraft time is (TSTART+TSTOP)/2 - BARYCORR + 2457000."""
import sys, os, csv, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tno2', 'src'))
os.environ.setdefault('TNO_DATA', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'l3'))
os.makedirs(os.path.join(os.environ['TNO_DATA'], 'orbit'), exist_ok=True)
import ephem
fn = sys.argv[1]; R = list(csv.DictReader(open(fn)))
jd = np.array([(float(r['tstart_btjd'])+float(r['tstop_btjd']))/2 - float(r['barycorr_d'] or 0) + 2457000 for r in R])
X = ephem.tess(jd)
with open(fn, 'w', newline='') as f:
    w = csv.writer(f); w.writerow(list(R[0].keys()) + ['jd_tdb_spacecraft', 'tess_x_au', 'tess_y_au', 'tess_z_au'])
    for r, j, x in zip(R, jd, X): w.writerow(list(r.values()) + ['%.7f' % j, '%.9f' % x[0], '%.9f' % x[1], '%.9f' % x[2]])
print(len(R), 'frames', jd.min(), jd.max())
