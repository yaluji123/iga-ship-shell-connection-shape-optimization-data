"""Check the fixed-profile shell finite element tables without loading a solver."""
from pathlib import Path
import sys,csv,json,math
out=Path(sys.argv[1] if len(sys.argv)>1 else '.')
def rows(which,n):
    a=list(csv.DictReader((out/('fe_'+which+'.csv')).open(encoding='utf-8-sig')))
    assert len(a)==n,(which,len(a))
    return a
for r in rows('probe',96):
    q=json.loads(Path('inputs/fe_'+r['design']+'.json').read_text(encoding='utf8'))['mesh_results']
    archived=q[str(round(math.sqrt(int(r['mesh'])/12)))]['0.56']
    case=int(r['load'],2)
    assert abs(float(r['peak_MPa'])-archived['peak_by_case_MPa'][case])<1e-5
    assert abs(float(r['energy_Nm'])-archived['energy_by_case_Nm'][case])<1e-7
for r in rows('prestrain',288):
    assert abs(sum(float(r[k]) for k in ['E0_100_Nm','E100_200_Nm','E200_inf_Nm'])-float(r['energy_Nm']))<1.e-8
    assert float(r['balance_rel'])<1.e-7
    assert float(r['peak_MPa'])>=float(r['peak_r100_MPa'])>=float(r['peak_r200_MPa'])
for r in rows('direct',6):
    assert max(float(r[k]) for k in ('section_difference_rel','tie_difference_rel'))<1e-6
for r in rows('modes',72):
    u,c,x,p,m=[float(r[k]) for k in ('uniform_703_Nm','alternating_Nm','cross_Nm','total_0101_Nm','total_1010_Nm')]
    assert max(abs(u+c+x-p),abs(u+c-x-m))<1.e-11 and abs(x)<1.e-6
for r in rows('sites',162):
    q,t,x,v=[float(r[k]) for k in ('pressure_VM_at_site_MPa','tie_VM_at_site_MPa','interaction_MPa2','site_peak_MPa')]
    assert abs(q*q+t*t+x-v*v)<1e-8
print('Verified the fixed-profile finite element tables.')
