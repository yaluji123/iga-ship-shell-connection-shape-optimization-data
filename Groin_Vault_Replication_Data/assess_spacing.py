"""Load-specific checks for all seven fixed geometries at three grading exponents."""
from pathlib import Path
from collections import defaultdict
import csv,numpy as np
base=Path(__file__).resolve().parent/'sampling'
def read(f):
    with (base/f).open(encoding='utf-8-sig') as h:return list(csv.DictReader(h))
def write(f,a):
    with (base/f).open('w',encoding='utf8',newline='') as h:
        w=csv.DictWriter(h,fieldnames=a[0].keys());w.writeheader();w.writerows(a)
def run():
    models=['8x6','12x8','FE']
    profiles=['reference','4x3','mean_4x3','6x4','mean_6x4','full_design','matched']
    allr=defaultdict(list)
    for f in ('evaluation.csv','fe_sweep.csv'):
        rows=read(f)
        assert len(rows)==(1120 if f.startswith('evaluation') else 336)
        for z in rows:
            label=z.get('profile',z.get('design'))
            mesh=z.get('grid','FE')
            n=int(z.get('n','32'))
            grade=float(z.get('grade',z.get('grading')))
            allr[mesh,n,grade,label].append(z)
    out=[]
    for mesh in models:
        for n,grade in ([(16,1.3),(24,1.3)] if mesh!='FE' else [])+[(32,1.),(32,1.3),(32,1.65)]:
            group=[]
            for label in profiles:
                u=allr[mesh,n,grade,label]
                assert [z['load'] for z in u]==[format(j,'04b') for j in range(16)]
                peak=max(u,key=lambda r:float(r['peak_MPa']))
                r=float(peak.get('control_r_mm',peak.get('r_mm')))
                A={k:max(float(x[k]) for x in u) for k in ['peak_MPa','energy_Nm','mean100_MPa','mean200_MPa']}
                if label=='reference':ref=A
                drop={k+'_drop_pct':100*(1-A[k]/ref[k]) for k in A}
                if n==32 and label!='reference':assert drop['energy_Nm_drop_pct']>1
                row=dict(grid=mesh,divisions=n,grading=grade,profile=label,case=peak['load'],r_mm=r,**A,**drop)
                group.append(row)
            rank=sorted(group[1:],key=lambda x:x['peak_MPa'])
            for j,z in enumerate([group[0]]+rank):z['rank']=j
            group.sort(key=lambda z:profiles.index(z['profile']))
            out.extend(group)
            if grade==1.3:assert sorted(range(1,5),key=lambda i:group[i]['peak_MPa'])==[1,2,3,4]
            print(mesh,n,grade,'rank',group[-1]['rank'],*[round(group[-1][k+'_drop_pct'],4) for k in A])
    write('grading_comparison.csv',out)
    assert len(out)==91
if __name__=='__main__':run()
