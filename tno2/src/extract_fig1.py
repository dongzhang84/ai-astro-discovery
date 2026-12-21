"""从 2611.18452 图 1 的矢量路径提取 TNO-2 的曲线和标记点（需要 pymupdf）。用法: python extract_fig1.py paper.pdf fig.json"""
import pymupdf, json, sys, numpy as np
d=pymupdf.open(sys.argv[1]); p=d[1]; dr=p.get_drawings()
blue=(0,0.447,0.698)
def isb(c): return c is not None and max(abs(a-b) for a,b in zip(c,blue))<.01
# grid lines
V=set();H=set()
for x in dr:
    c=x.get('color')
    if c and abs(c[0]-.925)<.003 and len(x['items'])==1 and x['items'][0][0]=='l':
        a,b=x['items'][0][1:3]
        (V if abs(a.x-b.x)<1e-3 else H).add((round(a.x,4) if abs(a.x-b.x)<1e-3 else round(a.y,4)))
print('V',sorted(V));print('H',sorted(H))
curves=[];marks=[]
for x in dr:
    if isb(x.get('color')) and x['type']=='s' and len(x['items'])>20:
        P=[x['items'][0][1]]+[i[-1] for i in x['items']]
        curves.append(([(q.x,q.y) for q in P],x.get('width'),x.get('stroke_opacity')))
    elif isb(x.get('fill')) or (isb(x.get('color'))):
        r=x['rect']; marks.append((round((r.x0+r.x1)/2,4),round((r.y0+r.y1)/2,4),round(r.width,3),round(r.height,3),x['type'],len(x['items']),x.get('width')))
print(len(curves),[ (len(c[0]),c[1],c[2]) for c in curves][:3],[ (len(c[0]),c[1],c[2]) for c in curves][-3:])
for m in marks: print(m)
json.dump(dict(V=sorted(V),H=sorted(H),curves=curves,marks=marks),open(sys.argv[2],'w'))
