"""把 200 秒一帧的拼接切图按 30 分钟平均成一组，之后的流程和第 19 扇区完全相同。用法: python bin_cutout.py 59
只用 QUALITY=0 的帧；一组不足 5 帧的丢掉。TNO-2 在 30 分钟里约走 0.06 像素。
另存四块切图的 WCS 和 TIMECORR（*_meta.fits，很小），之后可以删掉原始切图。"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ephem
from astropy.io import fits
s = int(sys.argv[1]); C = f'{ephem.DATA}/cutouts'; new, raw = f'{C}/s{s:04d}_mosaic.npz', f'{C}/s{s:04d}_raw.npz'; STEP, NMIN = 30/1440, 5
if not os.path.exists(raw): os.rename(new, raw)
Z = dict(np.load(raw)); T = Z['time']; h0 = fits.open(f'{C}/s{s:04d}_tile0.fits'); tc = np.array(h0[1].data['TIMECORR'])
dt = np.nanmedian(np.diff(T))*1440; assert dt < 5, f'间隔 {dt:.1f} 分钟，不需要合并'
ok = np.isfinite(T) & (Z['quality'] == 0) & np.isfinite(Z['flux'][:, ::10, ::10]).all((1, 2)); b = np.where(ok, np.floor((T-np.nanmin(T))/STEP), -1).astype(int)
G = [np.flatnonzero(b == k) for k in range(b.max()+1)]; ng = np.array([len(g) for g in G]); G = [g for g in G if len(g) >= NMIN]
av = lambda a: np.array([a[g].mean(0, dtype=np.float64) for g in G])
t = av(T); out = {k: Z[k] for k in ('col0', 'row0', 'sector', 'cam', 'ccd')}
out.update(flux=av(Z['flux']).astype(np.float32), err=np.array([np.sqrt((Z['err'][g].astype(float)**2).sum(0))/len(g) for g in G]).astype(np.float32), time=t, quality=np.zeros(len(G), int), nframe=np.array([len(g) for g in G]))
np.savez(new, **out)
for k in range(4):
    with fits.open(f'{C}/s{s:04d}_tile{k}.fits') as h:
        x = fits.BinTableHDU.from_columns([fits.Column('TIMECORR', 'D', array=av(np.array(h[1].data['TIMECORR'], float)))])
        for q in ('1CRV5P', '2CRV5P'): x.header[q] = h[1].header[q]
        fits.HDUList([fits.PrimaryHDU(), x, fits.ImageHDU(h[2].data, h[2].header)]).writeto(f'{C}/s{s:04d}_tile{k}_meta.fits', overwrite=True)
print(f'{len(T)} 帧，间隔 {dt*60:.0f} 秒，可用 {ok.sum()} -> {len(G)} 组（每组 {out["nframe"].min()}–{out["nframe"].max()} 帧，中位 {np.median(out["nframe"]):.0f}；丢掉 {((ng > 0) & (ng < NMIN)).sum()} 个不足 {NMIN} 帧的组）；时间 {t[0]:.2f}–{t[-1]:.2f}，最长空档 {np.diff(t).max():.2f} 天；空像素 {np.isnan(out["flux"]).sum()}')
