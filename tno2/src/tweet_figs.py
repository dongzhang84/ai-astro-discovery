"""公布用的图：TESS 叠加（AI 盲搜自己的程序重算）+ Pan-STARRS 2014-12-03 动图。
用法：python tweet_figs.py stk.npz|- PS1切图目录 输出目录 l2/results/orbit.csv [data/sbdb/tno.json]
背景天体：https://ssd-api.jpl.nasa.gov/sbdb_query.api?fields=full_name,a,e,i,om,w,ma,epoch,H&sb-class=TNO
stk.npz 由 l1 甲 的 fig.py 改出的脚本生成（每扇区 all / rev 两张，±8 TESS 像素，0.25 像素一格）。"""
import sys, glob, numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from PIL import Image

stk, cutdir, out = sys.argv[1:4]
Z = np.load(stk) if stk != '-' else None   # '-'：跳过 TESS 图
SECT = [('s0019', 'TESS 2019'), ('s0059', 'TESS 2022'), ('s0073', 'TESS 2023')]
BG, FG, ACC = '#111111', '#eeeeee', '#e8a33d'

# ---- Pan-STARRS：同一晚 4 张 i 波段，按天空坐标对齐 ----
fr = []
for f in sorted(glob.glob(f'{cutdir}/56994.*_i_A.fits')):
    h = fits.open(f)[0]; fr.append((h.header['MJD-OBS'], h.header['CRPIX1'], h.header['CRPIX2'], h.data.astype(float)))
ref = fits.open(sorted(glob.glob(f'{cutdir}/56994.*_i_R.fits'))[0])[0]
x0, y0 = fr[0][1], fr[0][2]
N, C = 64, 50                       # 显示 64 像素（16 角秒），以第一张中心为准
def crop(d, cx, cy):
    # 切图中心在预测位置；CRPIX 差就是天空上的整数像素平移
    dx, dy = int(round(cx - x0)), int(round(cy - y0))
    a = np.full((N, N), np.nan); s = C - N//2
    for j in range(N):
        for i in range(N):
            yy, xx = s + j + dy, s + i + dx
            if 0 <= yy < d.shape[0] and 0 <= xx < d.shape[1]: a[j, i] = d[yy, xx]
    return a
def sm(a):
    m = np.isfinite(a); b = gaussian_filter(np.where(m, a, 0), 1.0); w = gaussian_filter(m.astype(float), 1.0)
    return np.where(w > .3, b/np.maximum(w, 1e-9), np.nan)
# 目标在各自切图中心 → 在公共坐标里的位置
P = [(t, sm(crop(d, cx, cy)), (N//2 - (cx - x0), N//2 - (cy - y0))) for t, cx, cy, d in fr]
R = sm(crop(ref.data.astype(float), x0, y0))
_all = np.concatenate([a.ravel() for _, a, _ in P]); _m = np.nanmedian(_all); _s = 1.4826*np.nanmedian(np.abs(_all - _m))
v = (_m - 1.5*_s, _m + 9*_s)

def ps1_ax(ax, a, pos, label, mark=True):
    cm = plt.get_cmap('gray').copy(); cm.set_bad(cm(1.5/10.5)); ax.set_facecolor(BG); ax.imshow(a, origin='lower', cmap=cm, vmin=v[0], vmax=v[1], interpolation='bicubic')
    if mark:
        x, y = pos; ax.plot([x-9, x-5], [y, y], color=ACC, lw=2); ax.plot([x+5, x+9], [y, y], color=ACC, lw=2)
    ax.plot([N-6-20, N-6], [5, 5], color=FG, lw=1.5); ax.text(N-16, 7.5, '5″', color=FG, ha='center', fontsize=9)
    ax.text(2, N-4, label, color=FG, fontsize=10, va='top')
    ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]

def tess_ax(ax, a, label):
    ax.imshow(sm(a) if False else a, origin='lower', cmap='gray', vmin=-4, vmax=16, extent=(-8, 8, -8, 8), interpolation='bicubic')
    ax.text(-7.5, 7.3, label, color=FG, fontsize=10, va='top')
    ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]

def hh(t):
    m = (t % 1)*24*60; return f'{int(m//60):02d}:{int(m % 60):02d} UT'

# ---- 方案 B-1：只有 TESS（静态 PNG）----
if Z is not None:
    f, ax = plt.subplots(2, 3, figsize=(9, 6.6), facecolor=BG)
    for k, (s, lab) in enumerate(SECT):
        tess_ax(ax[0, k], Z[s+'_all'], f'{lab}\n{int(Z[s+"_n"])} stacked images')
        tess_ax(ax[1, k], Z[s+'_rev'], 'control:\nstacked the wrong way')
    f.suptitle('Found blind by Claude Opus 5.5 in NASA TESS images', color=FG, fontsize=13, y=.97)
    f.text(.5, .025, 'Each panel ~6′ across. The object is invisible in any single TESS image.', color='#aaaaaa', ha='center', fontsize=9)
    plt.subplots_adjust(left=.02, right=.98, top=.88, bottom=.06, wspace=.04, hspace=.06)
    f.savefig(f'{out}/fig_tess_stacks.png', dpi=150, facecolor=BG); plt.close(f)

# ---- 方案 B-2：只有 Pan-STARRS（动图）----
def gif(name, draw, n, size, dur=600):
    ims = []
    for i in range(n):
        f = plt.figure(figsize=size, facecolor=BG); draw(f, i)
        f.canvas.draw(); ims.append(Image.fromarray(np.asarray(f.canvas.buffer_rgba())).convert('RGB').quantize(256, method=Image.Quantize.MEDIANCUT)); plt.close(f)
    ims[0].save(f'{out}/{name}', save_all=True, append_images=ims[1:], duration=dur, loop=0)

def ps1_frame(f, i, rect):
    ax = f.add_axes(rect); t, a, pos = P[i]
    ps1_ax(ax, a, pos, f'Pan-STARRS  2014 Dec 3  {hh(t)}')
    return ax
gif('fig_ps1_blink.gif', lambda f, i: (ps1_frame(f, i, [.04, .1, .92, .8]),
    f.text(.5, .94, 'Recovered by Claude in 2014 archive data', color=FG, ha='center', fontsize=12),
    f.text(.5, .04, 'using only the orbit it worked out itself', color='#aaaaaa', ha='center', fontsize=9)), len(P), (5, 5.4))

# ---- 方案 A：合起来（动图）----
def combo(f, i):
    for k, (s, lab) in enumerate(SECT):
        tess_ax(f.add_axes([.02 + k*.155, .38, .15, .42]), Z[s+'_all'], lab)
    ps1_frame(f, i, [.50, .18, .48, .62])
    f.text(.25, .84, 'TESS: found blind', color=FG, ha='center', fontsize=11)
    f.text(.74, .84, 'Pan-STARRS 2014: found again', color=FG, ha='center', fontsize=11)
    f.text(.25, .31, 'stacks of 150–200 images each;\ninvisible in any single one', color='#aaaaaa', ha='center', fontsize=8.5, va='top')
    f.text(.5, .93, 'TESS TNO-2, reproduced blind by Claude Opus 5.5', color=FG, ha='center', fontsize=14, weight='bold')
    f.text(.5, .06, '77 min to find it in TESS  ·  31 min more to recover it in 2010–2014 data', color=ACC, ha='center', fontsize=11)
if Z is not None: gif('fig_combined.gif', combo, len(P), (10, 5.2))
print("ok", [round((t-P[0][0])*24*60) for t, _, _ in P])

# ---- 方案 C：左边 Pan-STARRS 两张来回切换（避开探测器缝隙），右边轨道（AI 用 TESS+PS1 定的轨道）----
import csv
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import astropy.units as u
def full(d, cx, cy):
    dx, dy = int(round(cx - x0)), int(round(cy - y0)); a = np.full((100, 100), np.nan)
    for j in range(100):
        for i in range(100):
            if 0 <= j+dy < 100 and 0 <= i+dx < 100: a[j, i] = d[j+dy, i+dx]
    return a
X0, Y0, NC = 34, 32, 66              # 这两张都没有缝隙的最大方块（16.5 角秒）
B = [(fr[k][0], sm(full(fr[k][3], fr[k][1], fr[k][2]))[Y0:Y0+NC, X0:X0+NC], (50 - (fr[k][1]-x0) - X0, 50 - (fr[k][2]-y0) - Y0)) for k in (0, 3)]
assert all(np.isfinite(a).all() for _, a, _ in B)

E2 = {r['parameter']: float(r['TESS_plus_PS1']) for r in csv.DictReader(open(sys.argv[4], encoding='utf-8-sig')) if r['parameter'] in ('a_au', 'e', 'i_deg', 'node_deg', 'argperi_deg', 'M_deg')}
K2 = 0.01720209895**2 * 1.00134      # 质心根数：太阳加行星质量
EPS = np.radians(0)                   # 画在黄道面上，直接用黄道坐标
def kep(a, e, i, O, w, M0, t0, jd):
    i, O, w = np.radians([i, O, w]); M = np.radians(M0) + np.sqrt(K2/a**3)*(np.atleast_1d(jd) - t0)
    E = M.copy()
    for _ in range(50): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    x, y = a*(np.cos(E) - e), a*np.sqrt(1-e*e)*np.sin(E)
    cO, sO, cw, sw, ci = np.cos(O), np.sin(O), np.cos(w), np.sin(w), np.cos(i)
    return np.c_[(cO*cw - sO*sw*ci)*x + (-cO*sw - sO*cw*ci)*y, (sO*cw + cO*sw*ci)*x + (-sO*sw + cO*cw*ci)*y]
def ell(a, e, i, O, w):
    E = np.linspace(0, 2*np.pi, 721); M = np.degrees(E - e*np.sin(E))
    return np.vstack([kep(a, e, i, O, w, m, 0, 0) for m in M])
TNO = (E2['a_au'], E2['e'], E2['i_deg'], E2['node_deg'], E2['argperi_deg'])
PLU = (39.482, 0.2488, 17.14, 110.299, 113.834)          # 冥王星 J2000 根数
now = Time('2026-12-21').tdb.jd
def ecl(b, jd=None):
    v = get_body_barycentric(b, Time(now if jd is None else jd, format='jd', scale='tdb')).xyz.to_value(u.au); e = np.radians(23.4392911)
    return np.array([v[0], np.cos(e)*v[1] + np.sin(e)*v[2]])
import json
KB = None
if len(sys.argv) > 5:
    d = json.load(open(sys.argv[5])); rows = []
    for r in d['data']:
        if 'WD81' in r[0]: continue
        try: rows.append([float(x) for x in r[1:9]])
        except (TypeError, ValueError): continue
    KB = np.array(rows); KB = KB[(KB[:, 1] > 0) & (KB[:, 1] < 1)]
def kb_xy(jd):
    a, e, i, O, w, M0, ep, H = KB.T; i, O, w = np.radians([i, O, w]); M = np.radians(M0) + np.sqrt(K2/a**3)*(jd - ep); E = M.copy()
    for _ in range(60): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    x, y = a*(np.cos(E) - e), a*np.sqrt(1-e*e)*np.sin(E); cO, sO, cw, sw, ci = np.cos(O), np.sin(O), np.cos(w), np.sin(w), np.cos(i)
    X, Y = (cO*cw - sO*sw*ci)*x + (-cO*sw - sO*cw*ci)*y, (sO*cw + cO*sw*ci)*x + (-sO*sw + cO*cw*ci)*y
    k = np.hypot(X, Y) < 120; return X[k], Y[k], np.where(H < 4, 14, np.where(H < 6, 5, 1.5))[k]
def orbit_ax(ax, now_dot=True, jd=None, kb_jd=None):
    jd = now if jd is None else jd
    kb_jd = jd if kb_jd is None else kb_jd
    ax.set_facecolor(BG); ax.set_aspect('equal')
    # 背景：JPL 小天体库里全部已知海王星外天体 2026-12-21 的位置（不含 2010 WD81 本身）
    if KB is not None:
        X, Y, S_ = kb_xy(kb_jd); ax.scatter(X, Y, s=S_, c='#7d8796', alpha=.55, lw=0, zorder=1)
    for r in (50, 100):
        ax.add_patch(plt.Circle((0, 0), r, fill=False, ls=(0, (2, 4)), lw=.6, color='#444444'))
        ax.text(r*np.cos(np.radians(-40)), r*np.sin(np.radians(-40)), f'{r} au', color='#666666', fontsize=7.5, ha='left', va='top')
    for nm, ra, c in (('jupiter', 5.20, '#8a7a66'), ('saturn', 9.58, '#8a7a66'), ('uranus', 19.19, '#6aa0a8')):
        ax.add_patch(plt.Circle((0, 0), ra, fill=False, lw=.6, color=c)); ax.plot(*ecl(nm, jd), 'o', color=c, ms=2.5)
    o = ell(*TNO); ax.plot(o[:, 0], o[:, 1], color=ACC, lw=1.8, zorder=5)
    p = ell(*PLU); ax.plot(p[:, 0], p[:, 1], color='#999999', lw=.9, zorder=4)
    th = np.linspace(0, 2*np.pi, 361); ax.plot(30.07*np.cos(th), 30.07*np.sin(th), color='#5b8fd6', lw=1, zorder=4)
    ax.plot(0, 0, 'o', color='#ffd75e', ms=5); ax.text(2.5, -4, 'Sun', color=FG, fontsize=9)
    n = ecl('neptune', jd); ax.plot(*n, 'o', color='#5b8fd6', ms=6); ax.text(n[0]+2.5, n[1], 'Neptune', color='#9dbcea', fontsize=9, va='center')
    pl = kep(*PLU, 14.53, 2451545.0, jd)[0]; ax.plot(*pl, 'o', color='#aaaaaa', ms=4); ax.text(pl[0]+2.5, pl[1]-2, 'Pluto', color='#bbbbbb', fontsize=9)
    t = kep(*TNO, E2['M_deg'], 2459900.0, now)[0]
    if now_dot: ax.plot(*t, 'o', color=ACC, ms=8, mec='white', mew=.8, zorder=6); ax.text(t[0], t[1]+5, 'TESS TNO-2\nnow, 57 au', color=ACC, fontsize=10, ha='center', va='bottom')
    q = kep(*TNO, 0, 0, 0)[0]; ax.plot(*q, '+', color=ACC, ms=7); ax.text(q[0]-3, q[1], 'closest to Sun\nin 2095', color='#d9b57a', fontsize=8, ha='right', va='center')
    ax.text(.02, .02, f'orbit fitted by Claude:  a = {TNO[0]:.1f} au,  e = {TNO[1]:.2f},  tilt = {TNO[2]:.1f}°\ngrey dots: ~9,000 known objects beyond Neptune (JPL), shown at 2012\nview from above the planets\' plane', transform=ax.transAxes, color='#aaaaaa', fontsize=7.5)
    L = np.abs(np.r_[o.ravel(), p.ravel()]).max()*1.05; ax.set_xlim(-L, L); ax.set_ylim(-L, L)
    ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]

def cframe(f, i):
    t, a, pos = B[i]; ax = f.add_axes([.03, .12, .44, .72]); ax.set_facecolor(BG)
    ax.imshow(a, origin='lower', cmap='gray', vmin=v[0], vmax=v[1], interpolation='bicubic')
    x, y = pos; ax.plot([x-9, x-5], [y, y], color=ACC, lw=2); ax.plot([x+5, x+9], [y, y], color=ACC, lw=2)
    ax.plot([NC-5-20, NC-5], [4, 4], color=FG, lw=1.5); ax.text(NC-15, 6, '5″', color=FG, ha='center', fontsize=9)
    ax.text(2, NC-3, f'Pan-STARRS  2014 Dec 3  {hh(t)}', color=FG, fontsize=10, va='top')
    ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
    orbit_ax(f.add_axes([.52, .06, .46, .82]))
    f.text(.5, .93, 'TESS TNO-2, found again by Claude Opus 5.5', color=FG, ha='center', fontsize=14, weight='bold')
    f.text(.25, .06, 'two exposures 50 min apart: the stars stay, it moves', color='#aaaaaa', ha='center', fontsize=9)
gif('fig_orbit.gif', cframe, 2, (10, 5.2), dur=700)

# ---- 方案 D：左边不同年份的 Pan-STARRS 照片，右边点同步走到那一刻的位置 ----
import re
DET = [r for r in csv.DictReader(open('l2/results/detections.csv', encoding='utf-8-sig')) if r['used_in_orbit'] == 'yes']
def snr(r): m = re.search(r'信噪比([\d.]+)', r['re'] if 're' in r else list(r.values())[-1]); return float(m.group(1)) if m else 0
best = {}
for r in DET:
    n = int(float(r['mjd_utc']))
    if n not in best or snr(r) > snr(best[n]): best[n] = r
SEL = []
for n, r in sorted(best.items()):
    if snr(r) < 5: continue                                  # 只放切图上看得清的晚上（信噪比 ≥ 5）
    t = float(r['mjd_utc']); fs = sorted(glob.glob(f'{cutdir}/{n}.*_{r["band"]}_A.fits'), key=lambda f: abs(fits.getheader(f)['MJD-OBS'] - t))
    d = fits.getdata(fs[0]).astype(float); W = 22; c = d[50-W:50+W, 50-W:50+W]
    if np.isnan(c).mean() > .02: continue
    SEL.append((t, r['band'], sm(c), snr(r)))
print('nights', [(Time(t, format='mjd').iso[:10], b, s) for t, b, _, s in SEL])
o_full = ell(*TNO)
TRAIL = np.vstack([kep(*TNO, E2['M_deg'], 2459900.0, j) for j in np.linspace(SEL[0][0]+2400000.5, SEL[-1][0]+2400000.5, 200)])
KB_JD = Time('2012-12-01').jd          # 背景灰点固定在这一天，不随帧动
FRAMES = []
for i in range(len(SEL)):
    j0 = SEL[i][0] + 2400000.5
    FRAMES += [(i, j0)]*4                 # 停留
    if i + 1 < len(SEL):
        j1 = SEL[i+1][0] + 2400000.5
        FRAMES += [(i, j0 + (j1 - j0)*u_) for u_ in np.linspace(0, 1, 9)[1:-1]]   # 过渡
def dframe(f, n):
    i, jd = FRAMES[n]; t, b, a, s = SEL[i]
    ax = f.add_axes([.03, .12, .44, .72])
    m = np.nanmedian(a); sd = 1.4826*np.nanmedian(np.abs(a - m))
    ax.imshow(a, origin='lower', cmap='gray', vmin=m-1.5*sd, vmax=m+9*sd, interpolation='bicubic')
    x = y = 2*22/2 - .5; ax.plot([x-8, x-4], [y, y], color=ACC, lw=2); ax.plot([x+4, x+8], [y, y], color=ACC, lw=2)
    ax.plot([2*22-3-20, 2*22-3], [2.5, 2.5], color=FG, lw=1.5); ax.text(2*22-13, 3.6, '5″', color=FG, ha='center', fontsize=9)
    ax.text(1.5, 2*22-2, f'Pan-STARRS  {Time(t, format="mjd").iso[:10]}  ({b} band)', color=FG, fontsize=10, va='top')
    ax.set_xticks([]); ax.set_yticks([]); [q.set_visible(False) for q in ax.spines.values()]
    oa = f.add_axes([.52, .06, .46, .82]); orbit_ax(oa, now_dot=False, jd=jd, kb_jd=KB_JD)
    p = kep(*TNO, E2['M_deg'], 2459900.0, jd)[0]
    k = int(round((jd - (SEL[0][0]+2400000.5)) / (SEL[-1][0]-SEL[0][0]) * 199))
    oa.plot(TRAIL[:k+1, 0], TRAIL[:k+1, 1], color='white', lw=3.5, zorder=7, solid_capstyle='round')
    oa.plot(*p, 'o', color=ACC, ms=11, mec='white', mew=1.2, zorder=8)
    oa.text(p[0], p[1]+5, f'TESS TNO-2\n{Time(jd, format="jd").iso[:10]}', color=ACC, fontsize=10, ha='center', va='bottom')
    # 放大框：2010–2014 这一段轨道
    cx, cy = TRAIL.mean(0); h = 2.6
    ins = f.add_axes([.535, .60, .15, .27]); ins.set_facecolor('#1b1b1b'); ins.set_aspect('equal')
    ins.plot(o_full[:, 0], o_full[:, 1], color=ACC, lw=1.5); ins.plot(TRAIL[:k+1, 0], TRAIL[:k+1, 1], color='white', lw=3)
    ins.plot(*p, 'o', color=ACC, ms=9, mec='white', mew=.8)
    for yr in (2010, 2011, 2012, 2013, 2014):
        q = kep(*TNO, E2['M_deg'], 2459900.0, Time(f'{yr}-12-01').jd)[0]; ins.plot(*q, '|', color='#bbbbbb', ms=6)
        ins.text(q[0], q[1]-.55, str(yr), color='#bbbbbb', fontsize=6.5, ha='center', va='top')
    ins.set_xlim(cx-h, cx+h); ins.set_ylim(cy-h*.9, cy+h*.9); ins.set_xticks([]); ins.set_yticks([])
    [q.set_color('#666666') for q in ins.spines.values()]; ins.text(.04, .93, 'zoom', transform=ins.transAxes, color='#999999', fontsize=7, va='top')
    f.text(.5, .93, 'TESS TNO-2, found again by Claude Opus 5.5 in 2010–2014 data', color=FG, ha='center', fontsize=13, weight='bold')
    f.text(.25, .06, f'night {i+1} of {len(SEL)} shown  ·  found on 14 nights in all', color='#aaaaaa', ha='center', fontsize=9)
gif('fig_orbit_years.gif', dframe, len(FRAMES), (10, 5.2), dur=180)
