"""L0：沿已知路径叠图。照 Han 2026a 第 2 节：
0. 丢掉散射光强的帧（整幅中位亮度超过扇区中位的 1.5 倍），每帧每列减中值（strap 条纹；照 Han 2026b 2.1 节）；
1. 每个像素减去前后 1.5–3 天各帧的中值，遮掉路径 3 像素以内的像素；目标、对照、假天体都各用自己的遮罩；
2. 每帧在预测位置拟合 ePSF（强制测光）；
3. 84 条横向偏移 8–49 像素的对照轨道给出每帧方差，再按目标处的像素噪声缩放；反方差加权合并；
4. 合并流量的误差 = 同样加权的对照轨道的散布。
用法: python l0_stack.py 19 图.png"""
import os; os.environ.update(OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
import sys, warnings, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ephem
from multiprocessing import get_context; Pool = get_context("fork").Pool   # 子进程要共享 RD、NOISE
warnings.filterwarnings('ignore', category=RuntimeWarning)
s = int(sys.argv[1]); D = dict(np.load(f'{ephem.DATA}/s{s:04d}_starsub.npz'))
BMAX = 1.5; _Z = np.load(f'{ephem.DATA}/cutouts/s{s:04d}_mosaic.npz'); _g = np.isfinite(_Z['time']) & (_Z['quality'] == 0); _b = np.median(_Z['flux'][_g].reshape(_g.sum(), -1), 1)
KEEP = np.isfinite(_b) & (_b < BMAX*np.median(_b)) if 'starsub' not in sys.argv[0] else np.ones(len(_b), bool)   # 注入时要用全部帧
for _k in ('time', 'path', 'res', 'epsf'): D[_k] = D[_k][KEEP]
T, P0 = D['time'], D['path']; n = len(T); SZ = D['res'].shape[1]
YY, XX = np.mgrid[:SZ, :SZ]; HW, OV, FAC = 5, 23, 2
mad = lambda v, ax=None: 1.4826*np.nanmedian(np.abs(v-np.nanmedian(v, axis=ax, keepdims=True)), axis=ax)
def psf(j, x, y):
    """第 j 帧的 ePSF 在 (x, y) 处的 11x11 像素模型，归一到总流量 1。"""
    ix, iy = int(round(x)), int(round(y)); o = np.arange(-HW, HW+1)
    cx, cy = (o+ix-x)*FAC+OV//2, (o+iy-y)*FAC+OV//2; nx, ny = np.minimum(np.floor(cx).astype(int), OV-2), np.minimum(np.floor(cy).astype(int), OV-2)
    fx, fy = cx-nx, cy-ny; e = EP[j]; g = lambda a, b: e[np.ix_(b, a)]
    m = g(nx, ny)*np.outer(1-fy, 1-fx)+g(nx+1, ny)*np.outer(1-fy, fx)+g(nx, ny+1)*np.outer(fy, 1-fx)+g(nx+1, ny+1)*np.outer(fy, fx)
    return ix, iy, m/NORM[j]
def track(R, path, off=(0, 0), r=3.0):
    """沿 path+off 强制测光；时间中值只在用到的 11x11 像素里算，遮罩跟着 path 走。"""
    f = np.full(n, np.nan); v = f.copy()
    for j in range(n):
        if not np.isfinite(path[j, 0]): continue
        ix, iy, m = psf(j, path[j, 0]+off[0], path[j, 1]+off[1])
        if ix < HW or iy < HW or ix >= SZ-HW or iy >= SZ-HW: continue
        sl = (slice(iy-HW, iy+HW+1), slice(ix-HW, ix+HW+1)); a = np.abs(T-T[j]); q = np.flatnonzero((a >= 1.5) & (a <= 3))
        if len(q) == 0: continue
        B = R[q][(slice(None),)+sl].copy(); B[(XX[sl][None]-path[q, 0, None, None])**2+(YY[sl][None]-path[q, 1, None, None])**2 <= r*r] = np.nan
        f[j], v[j] = fit1(R[j][sl]-np.nanmedian(B, axis=0), m, NOISE[sl]**2)
    return f, v
def donut(R, path, r=3.0):
    """R 减去前后 1.5–3 天的时间中值；path 3 像素以内的像素不参与中值。"""
    B = R.copy()
    if path is not None:
        for j in range(n): B[j][(XX-path[j, 0])**2+(YY-path[j, 1])**2 <= r*r] = np.nan
    out = np.empty_like(R)
    for j in range(n):
        a = np.abs(T-T[j]); out[j] = R[j]-np.nanmedian(B[(a >= 1.5) & (a <= 3)], axis=0)
    return out
MODE = os.environ.get('MODE', 'C')   # A: 只拟合流量；B: 流量+常数背景；C: 同 B，像素按噪声反方差加权
def fit1(c, m, s2):
    ok = np.isfinite(c) & np.isfinite(s2)                  # 扇区首尾有些像素没有可用的中值，拟合时不用
    if m[ok].sum() < .8*m.sum(): return np.nan, np.nan
    c, s2, m = np.where(ok, c, 0).astype(float), np.where(ok, s2, 1), np.where(ok, m, 0)
    u = ok/s2 if MODE == 'C' else ok*1.0
    h = m if MODE == 'A' else ok*(m-(u*m).sum()/u.sum()); g = u*h/(u*h*m).sum()       # 线性估计 f = sum(g*c)
    return (g*c).sum(), (g*g*s2).sum()
colmed = lambda R: R-np.nanmedian(R, axis=1, keepdims=True)
RES = colmed(D['res']); EP = D['epsf'].reshape(n, OV, OV)*1.0
# 归一：ePSF 网格每像素 FAC^2 个节点，像素值之和对亚像素位置取平均
NORM = np.ones(n)
NORM = np.array([np.mean([psf(j, 50+a, 50+b)[2].sum() for a in (-.4, -.1, .2, .5) for b in (-.4, -.1, .2, .5)]) for j in range(n)])
FINJ = 0.8; INJ_DY = [-46, -40, -34, -28, -22, -16, -10, 10, 16, 22, 28, 34, 40, 46]
OFF = [(0, d) for k in range(8, 50) for d in (k, -k)]
def job(a):
    kind, arg = a
    if kind == 'ctl': return track(RES, P0+[0, arg[1]])
    if kind == 'scan': return track(RES, P0, arg)
    if kind == 'inj':                                              # 假天体已加进原始图像并重新减星（starsub.py --inject）
        q = P0+[0, arg]
        one = D['res'].copy()                                      # 14 个假天体同列，会抬高列中值；真天体每列只有一个，所以列中值按只有这一个来算
        for j in range(n): ix, iy, m = psf(j, q[j, 0], q[j, 1]); one[j, iy-HW:iy+HW+1, ix-HW:ix+HW+1] += FINJ*m
        fr, frv = track(RES, q); fi, _ = track(RINJ-np.nanmedian(one, axis=1, keepdims=True), q); return fi, fr, frv
def combine(f, w): k = np.isfinite(f) & np.isfinite(w); return (f[k]*w[k]).sum()/w[k].sum()
if __name__ == '__main__':
    R0 = RES; RD = donut(R0, P0); NOISE = mad(donut(R0, None), 0)
    a = np.median([mad(x) for x in RES]); b = np.nanmedian([mad(x) for x in RD])
    print(f'像素散布: 减星后 {a:.2f}，再减中值后 {b:.2f} e-/s；像素噪声(时间方向)中位 {np.median(NOISE):.2f}')
    with Pool(12) as pool:
        ctl = pool.map(job, [('ctl', o) for o in OFF]); FC = np.array([c[0] for c in ctl]); VC = np.array([c[1] for c in ctl])
        f, v = track(RES, P0)
        # 每帧方差 = 该帧对照轨道的散布^2 x (这条轨道所在处的像素噪声方差 / 对照的中位)。每条轨道都用自己的权重。
        spread = mad(FC, 0)**2; vm = np.nanmedian(VC, axis=0); W_ = lambda v: 1/(spread*v/vm); w = W_(v); k = np.isfinite(w) & np.isfinite(f); print('测光方式', MODE, ' 用到的帧', k.sum(), '/', len(KEEP), '，因散射光丢掉', (~KEEP).sum())
        F = combine(f, w); cc = np.array([combine(x, W_(y)) for x, y in zip(FC, VC)]); sig = cc.std(ddof=1); smad = mad(cc)
        print(f'\n预测位置: 流量 {F:.3f} ± {sig:.3f} e-/s，S/N = {F/sig:.1f}（MAD 口径 {F/smad:.1f}）；对照轨道平均 {cc.mean():+.3f}，最大 |S/N| {np.abs(cc-cc.mean()).max()/sig:.1f}')
        print('论文 (TICA): ', {19: '流量 0.81 ± 0.08，S/N 10.3', 59: '流量 0.88 ± 0.08，S/N 10.6', 73: '流量 1.02 ± 0.11，S/N 9.5'}[s])
        g = np.arange(-4, 4.01, .5); M = pool.map(job, [('scan', (dx, dy)) for dy in g for dx in g]); M = np.array([combine(x, W_(y)) for x, y in M]).reshape(len(g), len(g)); i = np.unravel_index(M.argmax(), M.shape)
        print(f'位置扫描 ±4 像素: 峰在 dx={g[i[1]]:+.1f}, dy={g[i[0]]:+.1f}，流量 {M.max():.3f}，S/N {M.max()/sig:.1f}')
        for name, q in (('时间反转', P0[::-1]), ('推迟 4 天', None), ('提前 4 天', None)):
            if q is None: dt = 4 if '推迟' in name else -4; q = np.c_[np.interp(T-dt, T, P0[:, 0], left=np.nan, right=np.nan), np.interp(T-dt, T, P0[:, 1], left=np.nan, right=np.nan)]
            ff, fv = track(RES, q)
            print(f'错误时刻的对照 {name}: S/N {combine(ff, W_(fv))/sig:+.1f}')
        if '--quick' in sys.argv: sys.exit()
        J = np.zeros(1); fn = f'{ephem.DATA}/s{s:04d}_starsub_inj.npy'
        if os.path.exists(fn):
            RINJ = np.load(fn)[KEEP]
            with Pool(7) as p2: Q = p2.map(job, [('inj', d) for d in INJ_DY], chunksize=1)
            J = np.array([combine(a_-b_, W_(c_)) for a_, b_, c_ in Q])/FINJ; A_ = np.array([combine(a_, W_(c_)) for a_, b_, c_ in Q])
            T_ = np.array([combine(b_, W_(c_)) for a_, b_, c_ in Q]); print(f'同一条轨道没有注入时 {T_.mean():+.3f} ± {T_.std(ddof=1):.3f}'); print(f'注入 {len(J)} 个 {FINJ} e-/s 的假天体（加在原始图像里）: 流量损失后剩 {J.mean()*100:.0f}%（{J.min()*100:.0f}–{J.max()*100:.0f}%）；直接测得 {A_.mean():.2f} ± {A_.std(ddof=1):.2f} e-/s')
    # 沿路径叠图
    H = 9; S = np.zeros((2*H+1, 2*H+1)); W = S.copy(); from scipy.ndimage import shift
    for j in np.flatnonzero(k):
        ix, iy = np.round(P0[j]).astype(int); c = RD[j, iy-H-1:iy+H+2, ix-H-1:ix+H+2]; ok = np.isfinite(c); c = shift(np.where(ok, c, 0), (iy-P0[j, 1], ix-P0[j, 0]), order=1)[1:-1, 1:-1]; ok = ok[1:-1, 1:-1]; q2 = w[j]*ok/np.maximum(NOISE[iy-H:iy+H+1, ix-H:ix+H+1], .3)**2; S += q2*c; W += q2
    S /= W; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2)); m = ax[0].imshow(S, origin='lower', cmap='gray', extent=[-H-.5, H+.5]*2, vmin=-.25, vmax=.45); ax[0].set_title(f'S{s}: stack along the predicted path'); ax[0].set_xlabel('pixel offset'); plt.colorbar(m, ax=ax[0], label='e-/s per pixel')
    m = ax[1].imshow(M/sig, origin='lower', extent=[-4.25, 4.25]*2); ax[1].plot(0, 0, 'r+'); ax[1].set_title('S/N vs offset of the path'); ax[1].set_xlabel('dx (pixel)'); ax[1].set_ylabel('dy (pixel)'); plt.colorbar(m, ax=ax[1])
    ax[2].hist(cc/sig, 20, color='gray'); ax[2].axvline(F/sig, color='r', label=f'TNO-2 path: {F/sig:.1f}'); ax[2].legend(); ax[2].set_xlabel('S/N'); ax[2].set_title('84 control tracks'); plt.tight_layout(); plt.savefig(sys.argv[2], dpi=130)
    np.savez(f'{ephem.DATA}/s{s:04d}_l0.npz', f=f, w=w, ctl=cc, grid=M, F=F, sig=sig, stack=S, inj=J)
