"""为 L1 盲搜准备切图：每个扇区随机挪开切图中心（整条轨迹仍在切图内，离边至少 15 像素），下载、合并、取星表，导出到干净文件夹。
用法: python make_blind.py 干净文件夹
偏移量存在 tno2/data/blind/offsets.json，不进干净文件夹。"""
import os, sys, json, glob, subprocess, secrets, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REAL = os.path.realpath(f'{HERE}/../data'); B = f'{REAL}/blind'; OUT = os.path.abspath(sys.argv[1])
os.makedirs(f'{B}/cutouts', exist_ok=True); os.makedirs(f'{OUT}/data', exist_ok=True)
if not os.path.exists(f'{B}/orbit'): os.symlink(f'{REAL}/orbit', f'{B}/orbit')
os.environ['TNO_DATA'] = B; sys.path.insert(0, HERE); import ephem
from astropy.io import fits; from astropy.table import Table
from tess_stars2px import tess_stars2px_function_entry as s2p
from download_cutout import MID; from astropy.time import Time
fn = f'{B}/offsets.json'; O = json.load(open(fn)) if os.path.exists(fn) else {}
run = lambda f, s, **e: subprocess.run([f'{HERE}/timed.sh', f, str(s)], check=True, env={**os.environ, **e})
for s in (19, 59, 73):
    if str(s) not in O:                       # 轨迹半长约 36 像素，切图半宽 97
        O[str(s)] = [secrets.randbelow(2*46+1)-46, secrets.randbelow(2*80+1)-80]; json.dump(O, open(fn, 'w'))
    C = f'{B}/cutouts'
    if not os.path.exists(f'{C}/s{s:04d}_mosaic.npz'): run('download_cutout.py', s, OFFSET=','.join(map(str, O[str(s)])))
    if s != 19 and not os.path.exists(f'{C}/s{s:04d}_tile0_meta.fits'): run('bin_cutout.py', s)
    if not os.path.exists(f'{B}/gaia_s{s:04d}.fits'): run('gaia_stars.py', s)
    Z = np.load(f'{C}/s{s:04d}_mosaic.npz'); T = Z['time']; H = [fits.open(ephem.tile(s, k)) for k in range(4)]; tc = np.array(H[0][1].data['TIMECORR'], float)
    g = np.isfinite(T) & (Z['quality'] == 0); jd = (T-tc+2457000)[g]
    np.savez(f'{OUT}/data/s{s:04d}.npz', flux=Z['flux'][g], err=Z['err'][g], jd_tdb=jd, tess_xyz_au=ephem.tess(jd), col0=Z['col0'], row0=Z['row0'], cam=Z['cam'], ccd=Z['ccd'], nframe=Z['nframe'] if 'nframe' in Z else np.ones(g.sum(), int))
    L = [fits.PrimaryHDU()]
    for k, h in enumerate(H):
        x = fits.ImageHDU(header=h[2].header.copy(), name=f'WCS{k}'); w = x.header
        for q in ('CHECKSUM', 'DATASUM'): w.pop(q, None)
        w['X0'] = (int(h[1].header['1CRV5P'])-int(Z['col0']), 'x of this tile origin in the mosaic'); w['Y0'] = (int(h[1].header['2CRV5P'])-int(Z['row0']), 'y of this tile origin in the mosaic'); L.append(x)
    fits.HDUList(L).writeto(f'{OUT}/data/s{s:04d}_wcs.fits', overwrite=True)
    Table.read(f'{B}/gaia_s{s:04d}.fits').write(f'{OUT}/data/s{s:04d}_gaia.fits', overwrite=True)
    # 核对：整条轨迹在切图里（只打印离边的最小距离）
    ra, de, _ = ephem.radec(jd[::20], ephem.load()); from astropy.wcs import WCS
    P = np.array([np.array(WCS(h[2].header).all_world2pix(np.c_[ra, de], 0))+[int(h[1].header['1CRV5P'])-int(Z['col0']), int(h[1].header['2CRV5P'])-int(Z['row0'])] for h in H]).mean(0); n = Z['flux'].shape[1]
    m = min(P.min(), (n-1-P).min()); assert m > 10, m; print(f'S{s}: 导出 {g.sum()} 帧，切图 {n}x{n}，轨迹离边最近 {m:.0f} 像素', flush=True)
    for f in glob.glob(f'{C}/s{s:04d}_raw.npz')+[f'{C}/s{s:04d}_tile{k}.fits' for k in range(4) if s != 19]:
        if os.path.exists(f): os.remove(f)
