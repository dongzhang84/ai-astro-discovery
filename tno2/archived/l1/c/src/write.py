import numpy as np,csv
from common import *; from orbit import *; from fit import nw,data,PSF,ZP
from astropy.time import Time
z=np.load('work/joint_v2.npz')['p0']; ch=np.load('work/chain_v2.npy'); cf=np.load('work/copyfit.npz'); th=np.median(cf['th'],0)
SIG={'s0019':18.1,'s0059':15.7,'s0073':15.1}   # raw per-sector S / search norm (.97,.97,.88)
MAIN={'s0019':(109.542,157.224,-2.631,-.019,.654,.037,2458828.34),'s0059':(114.734,146.633,-2.710,.006,.596,.039,2459924.41),'s0073':(70.093,80.554,-2.700,-.075,.571,.043,2460299.22)}
rows=[];Ts=[]
for k,s in enumerate(SECT):
    g=Geo(s); x,y,vx,vy,F,e,t0=MAIN[s]; a=g.pix2sky(x,y); T=ZP[s]-2.5*np.log10(F/th[k]); Ts.append(T); d=np.load(f'data/{s}.npz'); xb=np.array([np.interp(t0,d['jd_tdb'],d['tess_xyz_au'][:,j]) for j in range(3)]); X=topo(z,np.array([t0]),xb[None])[0]; rr=np.linalg.norm(X+xb); dl=np.linalg.norm(X); print(s,'T %.2f'%T,'r %.2f delta %.2f'%(rr,dl),'H_T %.2f'%(T-5*np.log10(rr*dl)))
    rows.append([s,'%.4f'%t0,'%.2f'%x,'%.2f'%y,'%.5f'%a[0],'%.5f'%a[1],'%.3f'%vx,'%.3f'%vy,'%.1f'%SIG[s],'%.2f'%(F/th[k]),'%.2f'%(e/th[k]),'真实（天体A）','三个扇区均>15σ；前后两半及六个时段都为正；点状；同一条束缚轨道连上三个扇区；对照搜索无类似信号。流量已按注入副本的通过率改正，T=%.2f'%T])
    R={p:data(s,p) for p in ('fast','slow')}; c=np.load(f'work/all_{s}.npy'); keep=[]
    for r in c[np.argsort(-c[:,1])]:
        if r[1]<5.7: break
        if any(np.hypot(r[2]-q[2],r[3]-q[3])<5 and abs(r[4]-q[4])<.6 for q in keep): continue
        keep.append(r)
    for r in keep:
        if np.hypot(r[2]-x,r[3]-y)<7:
            if abs(r[4]-vx)<.15: continue
            v,w='假','天体A的旁瓣：位置在A的几像素内、速度略偏，不是独立信号'
        elif abs(r[4])<.7: v,w='假','速度贴着搜索网格最慢一端，等同于不动；位置在较亮恒星上或视场边缘，是变星或恒星残差'
        elif s=='s0019' and abs(r[2]-76.5)<2 and abs(r[4]+7.66)<.2: v,w='未确认，倾向噪声','八个时段均为正、两种去趋势一致、拟合距离约20 au；但对照搜索也出现6.9-7.0的假峰，且只在一个扇区，未过7.5门槛'
        else: v,w='假（噪声）','低于单扇区门槛7.5，在对照搜索的噪声峰范围内；没有跨扇区的可信对应'
        P=R['fast' if r[0]<3 else 'slow']; tt=P[2]-r[6]; N,W=nw(P[0],P[1],np.clip(r[2]+r[4]*tt,-50,250),np.clip(r[3]+r[5]*tt,-50,250),*PSF[s],3); a=g.pix2sky(r[2],r[3])
        rows.append([s,'%.4f'%r[6],r[2],r[3],'%.5f'%a[0],'%.5f'%a[1],'%.2f'%r[4],'%.2f'%r[5],'%.1f'%r[1],'%.2f'%(N.sum()/W.sum()),'%.2f'%(W.sum()**-.5),v,w])
with open('results/candidates.csv','w',encoding='utf-8-sig',newline='') as f: w=csv.writer(f); w.writerow('sector,t_ref_jd_tdb,x,y,ra_deg,dec_deg,vx_pix_per_day,vy_pix_per_day,significance,flux_e_per_s,flux_err,verdict,reason'.split(',')); w.writerows(rows)
el=np.array(elements(z)); es=np.array([elements(c[:6]) for c in ch]); err=np.hypot(es.std(0),np.sqrt((cf['de']**2).mean(0))); per=el[0]**1.5/1.00134**.5; n=360/per
nm=['a_au','e','i_deg','node_deg','argperi_deg','M_deg','q_au','r_bary_au']; tp=es[:,5]*-1/(360/es[:,0]**1.5*1.00067); yr=2022.89+tp
H=['id','sectors','epoch_jd_tdb','frame']; V=['A','s0019;s0059;s0073','2459900.0','barycentric, ecliptic J2000']
for a,b,c in zip(nm,el,err): H+=[a,a+'_err']; V+=['%.4f'%b,'%.4f'%c]
H+=['ra_bary_deg','dec_bary_deg','rdot_au_per_day','rdot_err','perihelion_year','perihelion_year_err','T_mag_s19_s59_s73','note']; V+=['%.5f'%z[0],'%.5f'%z[1],'%.6f'%z[5],'%.6f'%ch[:,5].std(),'%.0f'%np.median(yr),'%.1f'%yr.std(),'/'.join('%.2f'%t for t in Ts),'误差=MCMC与8个注入副本拟合散布的平方和；对太阳系质心的二体轨道，未计行星摄动；未认出对应的已知天体']
with open('results/objects.csv','w',encoding='utf-8-sig',newline='') as f: w=csv.writer(f); w.writerow(H); w.writerow(V)
print(dict(zip(H,V))); print('period',per); print(len(rows),'rows'); [print(r[0],r[2:4],r[6:12]) for r in rows]
