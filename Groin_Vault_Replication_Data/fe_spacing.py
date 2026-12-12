from pathlib import Path
import csv,os,sys
g=Path(__file__).resolve().parent
root=g/'sampling'
root.mkdir(exist_ok=True)

sys.path.insert(0,str(g))
from rank_evaluation import labels,profile
from fe_probe import solve,responses
os.chdir(g)
allrows=[]
for exponent in (1.3,1.,1.65):
 for k in labels:
    c=profile(k)
    m=solve(32,*c[:2],power=exponent)
    q=list(responses(m,.56,12288,k))
    if exponent==1.3:
        v=next(w for w in csv.DictReader(open('common_search/comparison.csv')) if w['profile']==k)
        assert abs(max(w['peak_MPa'] for w in q)-float(v['fe32']))<1e-6
        assert abs(max(w['energy_Nm'] for w in q)-float(v['U32']))<1e-7
    assert len(q)==16 and max(w['balance_rel'] for w in q)<1e-6
    print(exponent,k,max(w['peak_MPa'] for w in q),max(w['energy_Nm'] for w in q),flush=True)
    allrows.extend([dict(grading=exponent,**w) for w in q])
    with (root/'fe_sweep.csv').open('w',newline='',encoding='utf8') as fp:
        wr=csv.DictWriter(fp,fieldnames=allrows[0].keys());wr.writeheader();wr.writerows(allrows)
    del m

