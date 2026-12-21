"""TGLC 减星：对每帧用 Gaia DR3 星表 + 拟合的 ePSF + 平面背景建模并减去。
照 Han 2026a 第 2 节：路径周围 140x140 像素。用法: python starsub.py 19 [--inject]
--inject: 在原始图像里沿平移后的路径加入 16 个 0.8 e-/s 的假天体，再从头减星，只存残差。"""
import os; os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
import sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ephem
from types import SimpleNamespace; from multiprocessing import Pool
from astropy.table import Table; from astropy.io import fits; from astropy.wcs import WCS
from tglc.effective_psf import get_psf, fit_psf
from tglc.astrometry import propagate_catalog_positions
SIZE, PSF, FACTOR, POWER = 140, 11, 2, 1.4      # 1.4 是 TGLC 流程的默认权重
s = int(sys.argv[1]) if len(sys.argv) > 1 else 19
C = f'{ephem.DATA}/cutouts'; Z = np.load(f'{C}/s{s:04d}_mosaic.npz'); C0, R0 = int(Z['col0']), int(Z['row0'])
class MosaicWCS:
    """四块切图各有自己的线性 WCS；每个源用中心离它最近的那块。返回拼接图像素坐标（从 0 起）。"""
    def __init__(self):
        self.t = []
        for k in range(4):
            h = fits.open(f'{C}/s{s:04d}_tile{k}.fits'); self.t.append((WCS(h[2].header), int(h[1].header['1CRV5P'])-C0, int(h[1].header['2CRV5P'])-R0))
    def __call__(self, ra, dec, spread=False):
        P = np.array([w.all_world2pix(np.c_[ra, dec], 0)+[a, b] for w, a, b in self.t]); cen = np.array([[a+49, b+49] for _, a, b in self.t])
        d = np.hypot(*(P-cen[:, None]).transpose(2, 0, 1)); k = d.argmin(0); out = P[k, np.arange(P.shape[1])]
        return (out, P) if spread else out
def path(w, jd_tess):
    """TNO-2 在拼接图里的预测像素位置；jd_tess 为航天器处的 TDB 时刻。"""
    ra, de, _ = ephem.radec(jd_tess, ephem.load()); return w(ra, de)
def init(a): global A, SRC, OV; A, SRC, OV = a
def fit(j): return fit_psf(A, SRC, OV, power=POWER, time=j)
if __name__ == '__main__':
    t0 = time.time(); w = MosaicWCS(); T = Z['time']; tc = fits.open(f'{C}/s{s:04d}_tile0.fits')[1].data['TIMECORR']
    good = np.isfinite(T) & (Z['quality'] == 0); tj = T-tc+2457000; p = path(w, tj[good]); full = np.full((len(T), 2), np.nan); full[good] = p
    x0, y0 = (np.round((p.min(0)+p.max(0))/2).astype(int)-SIZE//2); print('区域左下角（拼接图）', x0, y0, ' 路径 x', p[:, 0].min().round(1), p[:, 0].max().round(1), 'y', p[:, 1].min().round(1), p[:, 1].max().round(1))
    g = propagate_catalog_positions(Table.read(f'{ephem.DATA}/gaia_s{s:04d}.fits'), T[good]); xy, P = w(g['ra_epoch'], g['dec_epoch'], True)
    m = (xy[:, 0] > 90) & (xy[:, 0] < 105) & (xy[:, 1] > 90) & (xy[:, 1] < 105); print('四块 WCS 在接缝处的差 (像素):', np.ptp(P[:, m], axis=0).max(0).round(4))
    x, y = xy[:, 0]-x0, xy[:, 1]-y0; k = (x > -6) & (x < SIZE+5) & (y > -6) & (y < SIZE+5); col = lambda c: np.ma.asarray(g[c][k], float).filled(np.nan); G = col('phot_g_mean_mag'); d = col('phot_bp_mean_mag')-col('phot_rp_mean_mag')   # 缺颜色的星是 masked，必须先填 nan
    tm = G-0.00522555*d**3+0.0891337*d**2-0.633923*d+0.0324473; tm = np.where(np.isfinite(tm), tm, G-0.43); assert tm.min() > 2, '星等异常'; print('缺颜色的星', (~np.isfinite(d)).sum()); fl = 10**(-tm/2.5)
    cat = Table({f'sector_{s}_x': x[k], f'sector_{s}_y': y[k], 'tess_flux_ratio': fl/fl.max()})
    F = Z['flux'][good][:, y0:y0+SIZE, x0:x0+SIZE].astype(np.float64)
    INJ = '--inject' in sys.argv
    if INJ:                                    # 用无注入时拟合出的 ePSF 生成假天体
        import l0_stack as L
        for d in L.INJ_DY:
            for j in range(len(F)):
                ix, iy, m = L.psf(j, L.P0[j, 0], L.P0[j, 1]+d); F[j, iy-L.HW:iy+L.HW+1, ix-L.HW:ix+L.HW+1] += L.FINJ*m
    src = SimpleNamespace(size=SIZE, sector=s, gaia=cat, flux=F, mask=np.ma.masked_array(np.ones((SIZE, SIZE)), mask=np.zeros((SIZE, SIZE), bool)))
    print(f'Gaia 星 {k.sum()} 颗，每像素 {k.sum()/(SIZE+11)**2:.1f} 颗；最亮 T={tm.min():.1f}；帧数 {good.sum()}')
    AA, _, OV_, _, _ = get_psf(src, factor=FACTOR, psf_size=PSF); print(f'设计矩阵 {AA.shape}，{time.time()-t0:.0f} 秒')
    with Pool(12, init, ((AA, src, OV_),)) as pool: E = np.array(pool.map(fit, range(len(F)), chunksize=8))
    M = (E @ AA[:SIZE**2].T).reshape(F.shape); R = F-M
    print('拟合失败的帧', np.isnan(E).any(1).sum(), f' 用时 {time.time()-t0:.0f} 秒')
    mad = lambda v: 1.4826*np.nanmedian(np.abs(v-np.nanmedian(v))); a = np.nanmedian([mad(f) for f in F]); b = np.nanmedian([mad(f) for f in R])
    print(f'像素间散布: 原图 {a:.2f}，减星后 {b:.2f} e-/s，剩 {100*b/a:.1f}%（标准差口径 {np.nanmedian([f.std() for f in F]):.1f} -> {np.nanmedian([f.std() for f in R]):.2f}，剩 {100*np.nanmedian([r.std() for r in R])/np.nanmedian([f.std() for f in F]):.1f}%）')
    if INJ: np.save(f'{ephem.DATA}/s{s:04d}_starsub_inj.npy', R.astype(np.float32)); sys.exit()
    np.savez(f'{ephem.DATA}/s{s:04d}_starsub.npz', res=R.astype(np.float32), epsf=E[:, :OV_**2].astype(np.float64), bg=E[:, OV_**2:], time=T[good], jd_tess=tj[good], path=p-[x0, y0], x0=x0, y0=y0, frac=1/fl.max(), med=np.median(F, 0))
