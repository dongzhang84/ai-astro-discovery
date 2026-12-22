from nbody import *; import json,csv,forced as F
b=np.load('work2/best.npz')['rows']; b=b[np.argsort(b[:,5])]; mj=b[:,5]
sg=np.hypot(np.maximum(np.hypot(b[:,3],b[:,4])/2**.5,.02),.08); D=lambda c:np.sqrt(np.diag(c))
def els(p,c,n=3000):
    q=np.random.default_rng(0).multivariate_normal(p,c,n); E=np.array([elements(x) for x in q]); per=365.25636*E[:,0]**1.5/1.00134**.5; tp=2000+(EP-2451545-E[:,5]/360*per)/365.25; return np.array(elements(p)),E.std(0),np.median(tp),tp.std()
p,c,r,z=fit(mj,b[:,1],b[:,2],sg); el,ee,tp,te=els(p,c); print('FINAL chi2 %.1f/%d+prior %.2f rms %s'%(((r/sg[:,None])**2).sum(),r.size,z@z,r.std(0).round(3))); print(el.round(4),ee.round(4),tp,te)
k=np.abs(mj-55843.507)>.01
for nm,a in (('without 55843',(mj[k],b[k,1],b[k,2],sg[k],1.)),('TESS prior x3',(mj,b[:,1],b[:,2],sg,3.)),('PS1 only (TESS x100)',(mj,b[:,1],b[:,2],sg,100.))):
    q,cq,_,zq=fit(*a); e2,s2,_,_=els(q,cq,800); print(nm,e2.round(4),s2.round(4)); 
    if 'only' in nm: d=q-P0; print('  PS1-only vs TESS chi2 (6 dof) %.2f; sigma'%(d@np.linalg.solve(CV+cq,d)),(d/D(CV+cq)).round(2)); s=predN(q,[59923.9]); s0=predN(P0,[59923.9]); print('  PS1-only predicts 2022-12 position minus TESS "',(s[0]-s0[0])*.78*3600,(s[1]-s0[1])*3600)
# image centroids: catalogue ones calibrate, non-catalogue ones are an independent test
im=[]; 
for kk in F.K:
    A=F.rows[kk]['A'][0]
    if not A['ok'] or not A['snr']>4.5 or 56638<kk[0]<56639 or 55463<kk[0]<55464: continue
    yy,xx=np.mgrid[:100,:100]; x,y=A['x'],A['y']; I=np.nan_to_num(A['im'])
    for _ in range(12):
        w=I*np.exp(-((xx-x)**2+(yy-y)**2)/2/2.3**2); x1,y1=(w*xx).sum()/w.sum(),(w*yy).sum()/w.sum(); x+=1.6*(x1-x); y+=1.6*(y1-y)
    cat=np.abs(mj-kk[0])<.0015; im.append((kk[0],kk[1],A['snr'],-(x-A['x'])*.25,(y-A['y'])*.25,cat.any(),A['mag']))
OX=np.median([i[3] for i in im if i[5]]); OY=np.median([i[4] for i in im if i[5]]); print('warp frame offset',OX,OY); im=[(*i[:3],i[3]-OX,i[4]-OY,*i[5:]) for i in im]; SC=[np.std([i[j] for i in im if i[5]]) for j in (3,4)]; print('cat scatter',SC)
SNR={}
for kk in F.K:
    A=F.rows[kk]['A'][0]
    for t in mj:
        if A['ok'] and abs(t-kk[0])<.0015: SNR[t]=A['snr']
for i in im: print('image %.5f %s snr %.1f offset from track %.2f %.2f %s'%(*i[:5],'cat' if i[5] else 'NOT IN CATALOGUE'))
a0,d0=pred([P0],mj)[0]; a0,d0=predN(P0,mj); cd=np.cos(np.radians(b[:,2]))
with open('results2/detections.csv','w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f); w.writerow('mjd_utc,ra_deg,dec_deg,ra_err_arcsec,dec_err_arcsec,adopted_err_arcsec,band,mag_ab,mag_err,dRA_vs_TESS_prediction_arcsec,dDec_vs_TESS_prediction_arcsec,dRA_vs_final_arcsec,dDec_vs_final_arcsec,source,used_in_orbit,ps1_detectID,reason'.split(','))
    for i in range(len(b)):
        wk=abs(mj[i]-55843.507)<.01; base='14晚同一条轨道；1角秒内无其他夜晚的探测；'+('切图强制测光信噪比%.1f'%SNR[mj[i]] if mj[i] in SNR else '切图此处无可用数据')+('（图上偏弱，主要依据目录）' if SNR.get(mj[i],9)<4 else '')
        w.writerow(['%.6f'%mj[i],'%.7f'%b[i,1],'%.7f'%b[i,2],'%.3f'%b[i,3],'%.3f'%b[i,4],'%.3f'%sg[i],' grizy'[int(b[i,6])],'%.2f'%b[i,10],'%.2f'%(1.0857*b[i,8]/b[i,7]),'%.2f'%((b[i,1]-a0[i])*cd[i]*3600),'%.2f'%((b[i,2]-d0[i])*3600),'%.2f'%r[i,0],'%.2f'%r[i,1],'PS1 DR2 detection','yes','%d'%b[i,0],('把握较低：信噪比约4.5，残差约3.5倍误差；仍符合事先的0.5角秒标准，去掉它轨道几乎不变。' if wk else '')+base])
    for i in im:
        if i[5]: continue
        a,d=predN(p,i[0]+.0006); ra=a[0]+i[3]/3600/np.cos(np.radians(d[0])); de=d[0]+i[4]/3600; s=max(.15,1.2/i[2]); w.writerow(['%.6f'%(i[0]+.0006),'%.6f'%ra,'%.6f'%de,'%.2f'%s,'%.2f'%s,'%.2f'%s,i[1],'','','%.2f'%((ra-predN(P0,i[0]+.0006)[0][0])*np.cos(np.radians(d[0]))*3600),'%.2f'%((de-predN(P0,i[0]+.0006)[1][0])*3600),'%.2f'%i[3],'%.2f'%i[4],'warp image centroid','no','','目录无此条；在切图预测位置测到，信噪比%.1f；只作独立检验（位置已减去切图坐标系的整体偏移）'%i[2]+('；偏离较大，把握较低' if np.hypot(i[3],i[4])>.5 else '')])
E0=np.array([elements(x) for x in CH]); o=list(csv.DictReader(open('results/objects.csv',encoding='utf-8-sig')))[0]
U=[('a_au','a_au'),('e','e'),('i_deg','i_deg'),('node_deg','node_deg'),('argperi_deg','argperi_deg'),('M_deg','M_deg'),('q_au','q_au'),('r_bary_au','r_bary_au')]
with open('results2/orbit.csv','w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f); w.writerow(['parameter','TESS_only','TESS_only_err','TESS_plus_PS1','TESS_plus_PS1_err','error_ratio','note']); N='历元 JD 2459900.0 TDB；质心吻切根数；黄道 J2000'
    for i,(n,_) in enumerate(U): t=float(o[n+'_err']); w.writerow([n,o[n],o[n+'_err'],'%.5f'%el[i],'%.5f'%ee[i],'%.0f'%(t/ee[i]),N])
    w.writerow(['perihelion_year',o['perihelion_year'],o['perihelion_year_err'],'%.2f'%tp,'%.2f'%te,'%.0f'%(float(o['perihelion_year_err'])/te),N])
    for n,i,s in (('ra_bary_deg',0,1),('dec_bary_deg',1,1),('mu_ra_cosdec_arcsec_per_day',3,1),('mu_dec_arcsec_per_day',4,1),('rdot_au_per_day',5,1)): w.writerow([n,'%.7f'%P0[i],'%.7f'%D(CV)[i],'%.8f'%p[i],'%.8f'%D(c)[i],'%.0f'%(D(CV)[i]/D(c)[i]),'状态参数，TESS列为后验样本'])
np.savez('work2/final.npz',p=p,cov=c); print('perr',p,D(c))
for q in range(1,6):
    s=b[:,6]==q
    if s.any(): R_=np.array([1/(1.0857*b[i,8]/b[i,7])**2 for i in np.where(s)[0]]); X=[topoN(p,*obs(t))[0] for t in mj[s]]; m=(b[s,10]*R_).sum()/R_.sum(); H=((b[s,10]-np.array([5*np.log10(np.linalg.norm(x)*np.linalg.norm(x+obs(t)[1][0])) for x,t in zip(X,mj[s])]))*R_).sum()/R_.sum(); print(' grizy'[q],s.sum(),'mean %.2f +- %.2f H %.2f'%(m,R_.sum()**-.5,H))
