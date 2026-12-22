"""从 Han et al. 2026b 图 1（矢量图）恢复 TNO-2 的完整轨道。
表 1 只给 a、e、i、q，缺 Ω、ω、过近日点时刻。输入 fig.json 由 PDF 的矢量路径提取。
用法: python orbit_from_figure.py fig.json out.json"""
import sys, json, numpy as np
from scipy.optimize import least_squares
from astropy.time import Time
f = json.load(open(sys.argv[1])); V, H = np.array(f['V']), np.array(f['H'])
GM = 0.01720209895**2*(1+1/1047.3486+1/3497.9+1/22902.9+1/19412.2+1/332946)   # 太阳系总质量
EPOCH = 2460000.5
sc = 25/np.mean(np.diff(V)); X0 = V[3]                       # x = 0 的网格线
Ya, Yb = H[2], H[7]                                          # (a) y=0, (b) z=0
def rot(i, O, w):
    ci, si, cO, sO, cw, sw = np.cos(i), np.sin(i), np.cos(O), np.sin(O), np.cos(w), np.sin(w)
    return (np.array([cO*cw-sO*sw*ci, sO*cw+cO*sw*ci, sw*si]), np.array([-cO*sw-sO*cw*ci, -sO*sw+cO*cw*ci, cw*si]))
def pos(E, p):
    a, e, i, O, w = p; P, Q = rot(i, O, w)
    return a*((np.cos(E)-e)[:, None]*P+(np.sqrt(1-e*e)*np.sin(E))[:, None]*Q)
main = [np.array(c[0]) for c in f['curves'] if c[2] == 1.0]
A = [c for c in main if c[:, 1].mean() < 440][0]; B = [c for c in main if c[:, 1].mean() > 440][0]
xy = np.c_[(A[:, 0]-X0)*sc, -(A[:, 1]-Ya)*sc]; xz = np.c_[(B[:, 0]-X0)*sc, -(B[:, 1]-Yb)*sc]
def res(q):
    p = q[:5]; Ea = q[5:5+len(xy)]; Eb = q[5+len(xy):]
    return np.r_[(pos(Ea, p)[:, :2]-xy).ravel(), (pos(Eb, p)[:, [0, 2]]-xz).ravel()]
g = np.linspace(0, 2*np.pi, 4000); best = None
m = [x for x in f['marks'] if x[3] in (4.509, 4.099)]; top = [x for x in m if x[1] < 440]; bot = [x for x in m if x[1] > 440]
R3 = np.array([[(u[0]-X0)*sc, -(u[1]-Ya)*sc, -(v[1]-Yb)*sc] for u, v in zip(top, bot)])
# 初值：在 (Ω, ω) 上粗扫，同时要求曲线和 7 个标记点（三维）都贴合
for O in np.radians(np.arange(0, 360, 6)):
    for w in np.radians(np.arange(0, 360, 6)):
        p = (62.645, .45106, np.radians(16.4004), O, w); Q = pos(g[::10], p)
        c = sum(((Q[None][:, :, k]-c2[::8, None])**2).sum(2).min(1).sum() for k, c2 in (([0, 1], xy), ([0, 2], xz)))
        c += 5*((Q[None]-R3[:, None])**2).sum(2).min(1).sum()
        if best is None or c < best[0]: best = (c, p)
print('初值 Ω, ω =', np.degrees(best[1][3:]), '代价', best[0])
p = best[1]; Q = pos(g, p)
Ea = g[((Q[None, :, :2]-xy[:, None])**2).sum(2).argmin(1)]; Eb = g[((Q[None][:, :, [0, 2]]-xz[:, None])**2).sum(2).argmin(1)]
s = least_squares(res, np.r_[p, Ea, Eb], method='trf', x_scale='jac', xtol=1e-14, ftol=1e-14)
rms = np.sqrt(np.mean(s.fun**2)); p = s.x[:5]; J = s.jac; cov = np.linalg.pinv(J.T@J)*rms**2; sd = np.sqrt(np.diag(cov))[:5]
print(f'曲线拟合残差 rms = {rms:.2e} au  (在 57 au 处约 {rms/57*206265:.2f} 角秒)')
print('           图 1 拟合                    表 1')
for n, v, d, t in zip(('a', 'e', 'i', 'Ω', 'ω'), np.r_[p[:2], np.degrees(p[2:]) % 360], np.r_[sd[:2], np.degrees(sd[2:])], ('62.645(20)', '0.45106(17)', '16.40040(10)', '未给出', '未给出')):
    print(f'{n:>3} {v:12.5f} ± {d:.5f}     {t}')
# 标记点 -> 偏近点角 -> 时刻（二体）
n = np.sqrt(GM/p[0]**3); out = []
for u, v in zip(top, bot):
    r3 = np.array([(u[0]-X0)*sc, -(u[1]-Ya)*sc, -(v[1]-Yb)*sc])
    q = least_squares(lambda E: (pos(E, p)[0]-r3), [g[((pos(g, p)-r3)**2).sum(1).argmin()]], xtol=1e-14)
    out.append(('TESS' if u[3] == 4.509 else '地面', q.x[0], q.x[0]-p[1]*np.sin(q.x[0]), np.linalg.norm(r3), np.linalg.norm(q.fun), r3.tolist()))
mids = {'S19': '2019-12-10', 'S59': '2022-12-10', 'S73': '2023-12-20.5'}
t0 = [Time('2019-12-10T00:00').jd, Time('2022-12-10T00:00').jd, Time('2023-12-20T12:00').jd]
T = [o for o in out if o[0] == 'TESS']; Ms = np.array([o[2] for o in T])
M0s = Ms-n*(np.array(t0)-EPOCH); M0 = M0s.mean()
print('三个 TESS 点各自推出的历元平近点角 (度):', np.degrees(M0s) % 360)
print('标记点（用 M0 换成日期）:')
for o in out:
    jd = EPOCH+(o[2]-M0)/n; print(f'  {o[0]}  {Time(jd, format="jd").iso[:10]}  r={o[3]:.2f} au  离轨道 {o[4]:.1e} au')
json.dump(dict(a=p[0], e=p[1], i=np.degrees(p[2]), Om=np.degrees(p[3]) % 360, w=np.degrees(p[4]) % 360, M0=float(np.degrees(M0) % 360), M0_each=(np.degrees(M0s) % 360).tolist(), epoch=EPOCH, tess_xyz=[o[5] for o in T], source='Han 2026b Fig.1 vector paths'), open(sys.argv[2], 'w'), indent=1)
