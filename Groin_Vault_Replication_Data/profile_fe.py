"""Finite element evaluation of selected profiles, including fixed-area checks."""
import os,sys
if sys.platform=='win32':
    import ctypes
    ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1),0x4000)
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
from pathlib import Path
import json,argparse
from cross_staged import evaluate
def execute(folder,k):
    x=[.385,.326,.56] if k=="reference" else json.loads((folder/('search_'+k+'.json')).read_text())['final']['x']
    a,b,e=x
    out=folder/f'fe_{k}.json'
    record={'a_b':[a,b], 'mesh_coordinate':'projected_x', 'tie_E_MPa':210000.,
            'tie_attachment':'outer corner','mesh_results':{},'case_order':'Lexicographic masks 0000..1111, bits SE,NE,NW,SW. One denotes high load. Bearing cells excluded from pressure, energy and stress evaluation.',
            'regional_mean_definition':'On flexible shell cells only, for each corner and load case use plan area times max(0,1-r^2/R^2)^2, where r is the plan distance from the inner corner of that bearing. Average the larger von Mises stress on the two faces at each station. Take the largest such average over the corners and load cases.'}
    for n in (16,24,32):
        res=evaluate(n,a,b,[e],"SparseGeneral")
        record['mesh_results'][str(n)]=res
        out.write_text(json.dumps(record,indent=2),encoding='utf8')
        q=res[str(e)]
        print(k,n,q['max_von_mises']['value_MPa'],q['case_total_max_N_m'],q['regional_vm']['100']['value_MPa'],q['regional_vm']['200']['value_MPa'],flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('keys',nargs='+')
 p.add_argument('--out',type=Path,default=Path("results"))
 args=p.parse_args()
 args.out.mkdir(exist_ok=True,parents=True)
 for k in args.keys:execute(args.out,k)
