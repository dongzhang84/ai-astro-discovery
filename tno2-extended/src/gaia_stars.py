"""下载切图范围内的 Gaia DR3 星表（VizieR 哈佛镜像，表 I/355）。用法: python gaia_stars.py 19
2026-12-20 ESA 档案故障：异步查询只返回 50000 行且不报错，随后报 500，VizieR 主站、ARI、AIP、NOIRLab 的 TAP 也都连不上。
哈佛镜像可用。总数每次与 ESA 的 COUNT(*) 核对。"""
import sys, os, time, numpy as np, requests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ephem
from astropy.io import fits; from astropy.wcs import WCS; from astropy.table import Table
s = int(sys.argv[1]); C = f'{ephem.DATA}/cutouts'; out = f'{ephem.DATA}/gaia_s{s:04d}.fits'
z = np.load(f'{C}/s{s:04d}_mosaic.npz'); n = z['flux'].shape[1]; h = fits.open(ephem.tile(s, 0)); w = WCS(h[2].header)
c0, r0 = int(h[1].header['1CRV5P']), int(h[1].header['2CRV5P'])
ra, de = w.all_pix2world([[(n-1)/2+int(z['col0'])-c0, (n-1)/2+int(z['row0'])-r0]], 0)[0]; rad = (n/2+8)*np.sqrt(2)*21/3600
print(f'中心 {ra:.4f} {de:+.4f}，半径 {rad:.3f} 度')
COL = ['Source', 'RA_ICRS', 'DE_ICRS', 'pmRA', 'pmDE', 'Gmag', 'BPmag', 'RPmag']
def esa():
    """ESA 档案里同一范围的星数，用来核对镜像有没有截断；连不上时返回 None。"""
    q = f"SELECT COUNT(*) FROM gaiadr3.gaia_source WHERE phot_g_mean_mag IS NOT NULL AND 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.8f},{de:.8f},{rad:.8f}))"
    try: return int(requests.post('https://gea.esac.esa.int/tap-server/tap/sync', data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), timeout=120).text.split()[1])
    except Exception as e: print('ESA 计数失败', repr(e)[:100])
t = time.time()
r = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', timeout=900, params={'-source': 'I/355/gaiadr3', '-c': f'{ra:.8f} {de:+.8f}', '-c.rd': f'{rad:.8f}', '-out': ','.join(COL), '-out.max': 'unlimited', '-oc.form': 'dec'})
r.raise_for_status(); L = [x for x in r.text.split('\n') if x and not x.startswith('#')]; assert L[0].split('\t') == COL, L[0]
f = lambda v: float(v) if v.strip() else np.nan
R = [x.split('\t') for x in L[3:]]; T = Table([np.array([int(x[0]) for x in R])]+[np.array([f(x[k]) for x in R]) for k in range(1, 8)], names=COL)
T = T[np.isfinite(T['Gmag'])]; N = esa(); print('取到', len(T), '颗（有 G 星等）；ESA 报', N)
if N: assert abs(len(T)-N) <= 5, '和 ESA 总数不符'
T.rename_columns(['Source', 'RA_ICRS', 'DE_ICRS', 'pmRA', 'pmDE', 'Gmag', 'BPmag', 'RPmag'], ['source_id', 'ra', 'dec', 'pmra', 'pmdec', 'phot_g_mean_mag', 'phot_bp_mean_mag', 'phot_rp_mean_mag'])
T['ref_epoch'] = 2016.0; T.meta.clear(); T.write(out, overwrite=True)
print(f'{time.time()-t:.0f} 秒；下载 {len(r.content)/1e6:.0f} MB；G {T["phot_g_mean_mag"].min():.2f}–{T["phot_g_mean_mag"].max():.2f}；文件 {os.path.getsize(out)/1e6:.0f} MB')
