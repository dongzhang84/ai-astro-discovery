from cand import *
import csv
rows=[]
for sec in SECT:
    a=json.load(open(f'{ROOT}/work/{sec}_cand.json'));s=json.load(open(f'{ROOT}/work/{sec}_sub.json'));c=np.load(f'{ROOT}/work/{sec}_clean.npz');geo=Geo(sec);P=search.Path(geo,c['t'],c['o'])
    C0=np.array([np.interp(P.tref,P.t,P.C[:,k]) for k in (0,1)]);same=lambda r,q:np.hypot(r['x']-q['x'],r['y']-q['y'])<2.5 and np.hypot(r['vx']-q['vx'],r['vy']-q['vy'])<.25
    main=max(a['fwd'],key=lambda r:r['sn']);cal=s['F']/main['flux'];revmax=max(r['sn'] for r in a['rev'] if r['ok']);seen=[]
    for src,L in (('原图',a['fwd']),('减去主信号后',s['fwd'])):
        for r in sorted(L,key=lambda r:-r['sn']):
            if any(same(r,q) for q in seen) or (r['sn']<7 and r['lsn']<5.5 and r['sn']<6):continue
            seen.append(r);x,y=np.array([r['x'],r['y']])+C0/r['dist'];ra,dec=radec(geo.tou(x,y));fl=[f'T{i}' for i in range(1,7) if not r[f'T{i}']]
            gone=src=='原图' and r is not main and not any(same(r,q) and q['sn']>.85*r['sn'] for q in s['fwd'])
            if r is main:n='主候选：全部通过，S/N 远高于对照'
            elif gone:n='假：减去主信号后消失或明显减弱，是主信号的旁瓣/受其影响'
            elif fl:n='假：未过 '+' '.join(fl)
            elif r['sn']<7:n=f'不可信：低于门限 7，与时间反转对照（最高 {revmax:.1f}）无差别'
            else:n='通过但孤立'
            rows.append(dict(sector=sec,ref_jd_tdb=f'{P.tref:.5f}',x=round(x,2),y=round(y,2),ra_deg=round(float(ra),5),dec_deg=round(float(dec),5),vx_pix_day=round(r['vx'],3),vy_pix_day=round(r['vy'],3),sn_full=round(r['sn'],2),sn_local=round(r['lsn'],2),flux_e_s=round(r['flux']*cal,2),eflux_e_s=round(r['eflux']*cal,2),chi2_dof=round(r['chi'],2),drop_best_seg=round(r['drop'],2),coverage=round(r['cov'],2),circ_dist_au=round(r['dist'],1),
              **{f'T{i}':int(r[f'T{i}']) for i in range(1,7)},all_pass=int(r['ok'] and r['sn']>=7),verdict=n,found_in=src,x_fit=r['x'],y_fit=r['y']))
rows.sort(key=lambda r:-r['sn_full'])
with open(f'{ROOT}/results/candidates.csv','w') as f:
    w=csv.DictWriter(f,[k for k in rows[0] if k not in('x_fit','y_fit')],extrasaction='ignore');w.writeheader();w.writerows(rows)
json.dump(rows,open(f'{ROOT}/work/cands.json','w'))
print(len(rows),{s:sum(r['sector']==s for r in rows) for s in SECT},'连接用 lsn>=5.5:',{s:sum(r['sector']==s and r['sn_local']>=5.5 for r in rows) for s in SECT})
