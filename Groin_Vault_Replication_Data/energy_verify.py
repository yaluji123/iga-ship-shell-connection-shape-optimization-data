"""Independent shell FE checks and comparison of elevations at fixed plan coordinates."""
import os
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
from cross_staged import evaluate
from pathlib import Path
import json,sys,numpy as np,csv
from groin_iga import plan_profile_values
p=Path(sys.argv[1])
def load(name):return json.loads(name.read_text(encoding='utf8'))
ref=load(Path('results/fe_reference.json'))['mesh_results']
inputs=sorted(p.glob('case_*.json'))+sorted(p.glob('envelope_*.json'))
rows={}
for file in inputs:
    d=load(file)
    rows['initial']=d['initial']['x']
    rows['published']=d['published']['x']
    rows[file.stem]=d['final']['x']
sites=np.linspace(0.,1.,1001)
z={s:plan_profile_values(sites,x)[1] for s,x in rows.items()}
np.savetxt(p/'profiles.csv',np.column_stack([62.5+937.5*sites,*z.values()]),delimiter=',',header=','.join(['X_mm']+[k+'_mm' for k in z]),comments='')
for key,y in z.items():
    print(key,rows[key],np.max(abs(y-z['published'])),flush=True)
for key,x in rows.items():
    f=p/('fe_'+key+'.json')
    if key=='published':continue
    data=load(f) if f.exists() else {}
    for n in [16,24,32]:
        if str(n) not in data:
            data[str(n)]=evaluate(n,*x[:2],[x[2]],'SparseGeneral')[str(x[2])]
            f.write_text(json.dumps(data,indent=2),encoding='utf8')
        fe=data[str(n)]
        print(key,n,*[(a,fe[a],fe[a]/ref[str(n)]['0.56'][a]) for a in ('case_total_max_N_m','pointwise_envelope_N_m')],max(fe['peak_by_case_MPa']),flush=True)
