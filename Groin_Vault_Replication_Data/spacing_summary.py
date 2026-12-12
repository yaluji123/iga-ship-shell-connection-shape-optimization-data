from pathlib import Path
import csv,os,sys
g=Path(__file__).resolve().parent
root=g/'sampling'
root.mkdir(exist_ok=True)

import numpy as np
from collections import defaultdict
def grades():
 tab=[]
 for method,name in [('FE','fe_sweep.csv'),('IGA','evaluation.csv')]:
    gr=defaultdict(list)
    for x in csv.DictReader((root/name).open()):
        if method=='IGA' and int(x['n'])!=32:continue
        grid=x.get('grid','FE')
        key=x.get('profile',x.get('design'))
        gr[float(x.get('grading',x.get('grade'))),grid,key].append(x)
    for (e,n,k),v in gr.items():
        assert len(v)==16
        pk=max(v,key=lambda z:float(z['peak_MPa']))
        en=max(float(z['energy_Nm']) for z in v)
        tab.append([e,n,k,float(pk['peak_MPa']),pk['load'],float(pk.get('control_r_mm',pk.get('r_mm'))),en])
 for e in [1.,1.3,1.65]:
    for grid in ['8x6','12x8','FE']:
        rows=[r for r in tab if r[:2]==[e,grid]]
        assert len(rows)==7
        base=[r for r in rows if r[2]=='reference'][0];T=sorted([z for z in rows if z!=base],key=lambda z:z[3])
        for j,z in enumerate([base]+T):z.extend([j,100*(1-z[3]/base[3]),100*(1-z[6]/base[6])])
        print(e,grid,'ranked',[(z[2], round(z[3],3)) for z in T],'matched',[(z[4],z[5],round(z[8],3),round(z[9],3)) for z in T if z[2]=='matched'],'min E drop',min(z[9] for z in T))
 with (root/'rankings.csv').open('w',encoding='utf-8-sig',newline='') as f:
    wr=csv.writer(f);wr.writerow('grading grid profile peak_MPa governing_case peak_radius_mm energy_Nm rank peak_drop_pct energy_drop_pct'.split());wr.writerows(tab)
if __name__=='__main__':grades()
