"""Phase 0 第 1 步：下载 Gaia DR4 黑洞候选表 gaiadr4.bh_two_body_orbit，按类别清点，并和论文（arXiv 2612.04279）核对。

用法（在 gaia/ 下）：python src/01_bh_table.py ../refs/2612.04279v1.pdf
输出：
  data/bh_two_body_orbit.csv            整张表（SELECT *），原始下载
  data/bh_two_body_orbit_columns.csv    字段说明（tap_schema.columns）
  results/01_counts.csv                 按 confidence_level × solution_type 清点
  results/01_refute_reasons.csv         被否定或不可靠的原因及条数
  results/01_table1_check.csv           档案和论文表 1 的 26 个可靠候选逐行对比
只用 Python 标准库；下载用 curl，论文表 1 用 pdftotext 读出。
"""
import sys, io, csv, re, subprocess
from collections import Counter

TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
def tap(q):  # 用 curl（系统证书）；Python 自带的 ssl 在这台机器上不认 ESA 的证书链
    out = subprocess.run(['curl', '-sS', '-f', '-m', '300', TAP, '--data-urlencode', 'REQUEST=doQuery', '--data-urlencode', 'LANG=ADQL',
                          '--data-urlencode', 'FORMAT=csv', '--data-urlencode', f'QUERY={q}'], capture_output=True, text=True, check=True)
    return out.stdout

# 1. 下载
raw = tap('SELECT * FROM gaiadr4.bh_two_body_orbit')
open('data/bh_two_body_orbit.csv', 'w').write(raw)
open('data/bh_two_body_orbit_columns.csv', 'w').write(tap("SELECT column_name, datatype, unit, description FROM tap_schema.columns WHERE table_name='gaiadr4.bh_two_body_orbit'"))
R = list(csv.DictReader(io.StringIO(raw)))
print('行数', len(R))

# 2. 清点
LV = {'1': '可靠 solid', '2': '不确定 uncertain', '3': '否定或不可靠 refuted/unreliable'}
c = Counter((r['confidence_level'], r['solution_type']) for r in R)
types = sorted({r['solution_type'] for r in R})
with open('results/01_counts.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['confidence_level', '含义'] + types + ['合计'])
    for lv in sorted(LV):
        row = [c[(lv, t)] for t in types]; w.writerow([lv, LV[lv]] + row + [sum(row)])
    w.writerow(['', '合计'] + [sum(c[(lv, t)] for lv in LV) for t in types] + [len(R)])
print(open('results/01_counts.csv').read())
rr = Counter(r['refute_reason'] or '(空)' for r in R if r['confidence_level'] == '3')
with open('results/01_refute_reasons.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['refute_reason', '条数']); [w.writerow(x) for x in rr.most_common()]
print('否定原因：', dict(rr.most_common()))
src = Counter(r['source_id'] for r in R); print('重复的 source_id：', {k: v for k, v in src.items() if v > 1} or '无')

# 3. 论文表 1：每行以 BHn 开头，接 source_id，之后依次是 G、BP−RP、M_G、[M/H]、ϖ±σ、P、a0、e
txt = subprocess.run(['pdftotext', '-layout', '-f', '7', '-l', '7', sys.argv[1], '-'], capture_output=True, text=True).stdout
num = r'-?\d+(?:\.\d+)?'
def val(tok):  # '185.425 ± 0.002' 或 '1.877802(12)' 或 '0.432275(62)' -> 数值
    return float(re.match(num, tok.replace('−', '-')).group())
P1 = {}
for line in txt.splitlines():
    m = re.match(r'\s*BH(\d+)\S*\s+(\d{15,19})\s+(.*)', line)
    if not m: continue
    rest = m.group(3).replace('−', '-')
    vals = re.findall(rf'{num}\s*±\s*{num}|{num}\(\d+\)|{num}|—', rest)
    # vals: G, BP-RP, MG, [M/H] or —, plx±, P, a0, e, M1...
    P1[int(m.group(1))] = dict(source_id=m.group(2), plx=val(vals[4]), period=val(vals[5]), a0=val(vals[6]), e=val(vals[7]))
print('论文表 1 读出', len(P1), '行')

solid = {r['source_id']: r for r in R if r['confidence_level'] == '1'}
rows = []
for n in sorted(P1):
    p = P1[n]; a = solid.get(p['source_id'])
    if a is None:
        other = [r for r in R if r['source_id'] == p['source_id']]
        rows.append(dict(name=f'BH{n}', source_id=p['source_id'], 在档案中='否' if not other else f"是，但 confidence_level={other[0]['confidence_level']}")); continue
    dP = float(a['period'])/p['period']-1; da = float(a['semi_major_axis'])/p['a0']-1 if a['semi_major_axis'] else float('nan')
    rows.append(dict(name=f'BH{n}', source_id=p['source_id'], 在档案中='是', 档案名字=a['gaia_black_hole_name'], 档案编号=a['gaia_black_hole_candidate_id'],
                     solution_type=a['solution_type'], P_论文=p['period'], P_档案=float(a['period']), P_相对差=f'{dP:+.1e}',
                     a0_论文=p['a0'], a0_档案=a['semi_major_axis'], a0_相对差=f'{da:+.1e}', e_论文=p['e'], e_档案=float(a['eccentricity']),
                     m2_档案=a['m2'], special_solution_flag=a['special_solution_flag']))
keys = list(dict.fromkeys(k for r in rows for k in r))
with open('results/01_table1_check.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
miss = [r['name'] for r in rows if r['在档案中'] != '是']
extra = sorted(set(solid) - {p['source_id'] for p in P1.values()})
print('表 1 中不在档案可靠类的：', miss or '无'); print('档案可靠类中不在表 1 的：', extra or '无')
bad = [r['name'] for r in rows if r['在档案中'] == '是' and (abs(float(r['P_相对差'])) > 1e-3 or abs(r['e_论文']-r['e_档案']) > .01)]
print('周期差 > 0.1% 或偏心率差 > 0.01 的：', bad or '无')
