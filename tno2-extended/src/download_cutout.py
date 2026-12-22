"""以 TNO-2 扇区中点为中心下载 SPOC 切图，并按 CCD 像素坐标拼接。
TESScut 单个切图上限 <10,000 像素，所以用 2x2 块 99x99（中心偏移 ±48 像素，重叠 3 像素），拼成约 195x195。
用法: python download_cutout.py 19"""
import sys, os, time, zipfile, io, numpy as np, requests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ephem
from concurrent.futures import ThreadPoolExecutor
from astropy.time import Time; from astropy.io import fits
from tess_stars2px import tess_stars2px_function_entry as s2p, tess_stars2px_reverse_function_entry as p2s
MID = {19: '2019-12-10', 59: '2022-12-10', 73: '2023-12-20'}
URL = 'https://mast.stsci.edu/tesscut/api/v0.1/astrocut'
def one(a):
    s, k, ra, de, out = a; fn = f'{out}/s{s:04d}_tile{k}.fits'; t = time.time()
    if not os.path.exists(fn):
        for trial in range(4):
            r = requests.get(URL, params=dict(ra=ra, dec=de, x=99, y=99, units='px', sector=s), timeout=3600)
            if r.ok and r.content[:2] == b'PK': break
            print(f'  块 {k} 第 {trial+1} 次失败: {r.status_code} {r.content[:120]}', flush=True); time.sleep(10)
        z = zipfile.ZipFile(io.BytesIO(r.content)); names = [n for n in z.namelist() if n.endswith('.fits')]
        assert len(names) == 1, names
        open(fn, 'wb').write(z.read(names[0]))
    return fn, time.time()-t, os.path.getsize(fn)/1e6
if __name__ == '__main__':
    s = int(sys.argv[1]); out = f'{ephem.DATA}/cutouts'; os.makedirs(out, exist_ok=True)
    ra, de, _ = ephem.radec(Time(MID[s]).jd, ephem.load()); z = s2p(1, ra[0], de[0], trySector=s)
    cam, ccd, col, row = int(z[4][0]), int(z[5][0]), z[6][0], z[7][0]; print(f'S{s} 相机-CCD {cam}-{ccd}，目标中点像素 {col:.1f}, {row:.1f}')
    if 'OFFSET' in os.environ: dx, dy = map(int, os.environ['OFFSET'].split(',')); col, row = col+dx, row+dy   # L1：随机挪开，不让切图中心泄露位置
    jobs = []
    for k, (dx, dy) in enumerate(((-48, -48), (48, -48), (-48, 48), (48, 48))):
        a, d, _ = p2s(s, cam, ccd, col+dx, row+dy); jobs.append((s, k, float(a), float(d), out))
    t = time.time()
    with ThreadPoolExecutor(2) as ex: R = list(ex.map(one, jobs))
    for fn, dt, mb in R: print(f'  {os.path.basename(fn)}  {mb:.0f} MB  {dt:.0f} 秒')
    print(f'4 块合计 {sum(r[2] for r in R):.0f} MB，墙钟 {time.time()-t:.0f} 秒')
    H = [fits.open(r[0]) for r in R]; hd = [h[1].header for h in H]
    # 1CRV5P / 2CRV5P: 切图左下角像素在整幅 FFI 里的列、行
    c0 = [int(h['1CRV5P']) for h in hd]; r0 = [int(h['2CRV5P']) for h in hd]; print('  左下角像素 (列, 行):', list(zip(c0, r0)))
    T = H[0][1].data['TIME']; nt, ny, nx = H[0][1].data['FLUX'].shape
    assert all(np.array_equal(h[1].data['TIME'], T, equal_nan=True) for h in H), '四块的时间列不一致'
    X, Y = min(c0), min(r0); M = np.full((nt, max(r0)+ny-Y, max(c0)+nx-X), np.nan, np.float32); Q = M.copy(); worst = 0
    for h, c, r in zip(H, c0, r0):
        sl = (slice(None), slice(r-Y, r-Y+ny), slice(c-X, c-X+nx)); new = h[1].data['FLUX']; old = M[sl]; b = np.isfinite(old) & np.isfinite(new)
        if b.any(): worst = max(worst, float(np.abs(old[b]-new[b]).max()))
        M[sl] = np.where(np.isfinite(new), new, old); Q[sl] = h[1].data['FLUX_ERR']
    d = H[0][1].data
    np.savez(f'{out}/s{s:04d}_mosaic.npz', flux=M, err=Q, time=T, quality=d['QUALITY'], col0=X, row0=Y, sector=s, cam=cam, ccd=ccd)
    print(f'拼接后 {M.shape}，重叠处最大差 {worst}，空像素 {np.isnan(M).all(0).sum()}')
    print(f"帧数 {nt}，QUALITY=0 的 {(d['QUALITY'] == 0).sum()}，间隔 {np.nanmedian(np.diff(T))*1440:.2f} 分钟，BTJD {np.nanmin(T):.2f}–{np.nanmax(T):.2f}；中位流量 {np.nanmedian(M):.0f} e-/s")
