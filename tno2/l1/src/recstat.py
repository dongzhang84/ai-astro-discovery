from common import *
import json
tot=[]
for sec in SECT:
    R=[r for r in json.load(open(f'{ROOT}/work/{sec}_rec.json')) if r['inrange']]
    hit=lambda r:bool(r['c']['sn']>=7 and r['c']['ok']) and np.hypot(r['c']['vx']-r['vx'],r['c']['vy']-r['vy'])<.25
    det=lambda r:r['c']['sn']>=7;print(sec,'n',len(R))
    for a,b in ((19.7,20.2),(20.2,20.7),(20.7,21.2),(21.2,21.7),(21.7,22.2)):
        q=[r for r in R if a<=r['T']<b];print('  T %.1f-%.1f n=%d  sn>=7: %.2f  全部检验: %.2f  median sn %.1f'%(a,b,len(q),np.mean([det(r) for r in q]),np.mean([hit(r) for r in q]),np.median([r['c']['sn'] for r in q])))
    g=[r for r in R if r['c']['sn']>10];tot+=[(sec,r) for r in R]
    print('  sn>10: flux ratio %.2f'%np.median([r['c']['flux']/r['F'] for r in g]),'rms dv',np.std([r['c']['vx']-r['vx'] for r in g]).round(3),np.std([r['c']['vy']-r['vy'] for r in g]).round(3))
    for t in ['T1','T2','T3','T4','T5','T6']:print('  ',t,'pass(sn>=7) %.2f'%np.mean([r['c'][t] for r in R if det(r)]),end='')
    print()
