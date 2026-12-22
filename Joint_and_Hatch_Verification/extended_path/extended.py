"""Re-evaluate the two faces at z=100 mm using the equilibrium state of each existing profile.
The extra samples do not enter the original 123-sample objective.
"""
import sys
from pathlib import Path
MODEL=Path(__file__).resolve().parents[2]/'data'/'hatch_corner'
sys.path.insert(0, str(MODEL))
import hatch_iga as iga
import hatch_geometry as geom
import json, csv, argparse, gc
from pathlib import Path
import numpy as np
from scipy import linalg
import hashlib
def solve_extra(ana,b):
    recovered=[]
    original=iga.project
    def save_map(*args):
        k,z=original(*args)
        recovered.append(z)
        return k,z
    iga.project=save_map
    try:K,s,mode,scale,bulk=ana.assemble(np.asarray(b))
    finally:iga.project=original
    d=1/np.sqrt(K[:-1,:-1].diagonal())
    lu=linalg.lu_factor(d[:,None]*K[:-1,:-1]*d)
    u=np.r_[-d*linalg.lu_solve(lu,d*K[:-1,-1]),1.]
    err=np.linalg.norm((K@u)[:-1])/np.linalg.norm(K[:-1,-1])
    assert err<1.e-9
    ks,vm,_,_=ana.response(s,u)
    del K,lu,bulk
    q=np.unique(np.round(np.r_[np.arange(-100,501)/400,ana.sample_q],10))
    vals=[]
    for part in np.array_split(q,12):
        fld=ana.coam.field((np.full_like(part,iga.SAMPLE_COAMING_Z),part),second=True)
        _,curv,_=iga.coam_strains(fld,part,b)
        res=[iga.stress_map(fld,recovered[1],curv,sgn*geom.COAM_T/2)@u[ana.idc] for sgn in [-1,1]]
        vals.append(np.stack([np.sqrt(t[:,0]**2-t[:,0]*t[:,1]+t[:,1]**2+3*t[:,2]**2) for t in res],1))
    val=np.vstack(vals)
    match=val[np.searchsorted(q,np.round(ana.sample_q,10))]
    assert np.abs(match.T.ravel()-vm[41:]).max()<1e-7
    xy=geom.curve(q,b)
    data=dict(KS_original_MPa=float(ks),orig_coam_MPa=float(max(vm[41:])),releq=float(err),free=int(ana.n))
    for label,m in [('extended',(q>=-.25)),('arc',(q>=0)&(q<=1)),('straight_beyond',(q>1))]:
        ix=np.flatnonzero(m)[np.argmax(val[m].max(1))]
        data[label]=dict(peak_MPa=float(val[ix].max()),q=float(q[ix]),mm_from_tangent_on_straight=float(np.linalg.norm(xy[ix]-geom.curve([1. if q[ix]>=1 else 0.],b)[0])) if q[ix]>=1 or q[ix]<=0 else None)
    return data,np.column_stack([q,xy,val])
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument('level',type=int);args=p.parse_args()
    ana=iga.Analysis(args.level)
    record=json.loads((MODEL/'hatch_corner_results.json').read_text(encoding='utf8'))
    summary={}
    with open(f'extended_L{args.level}.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['profile','q','x_mm','y_mm','vm_minus_MPa','vm_plus_MPa'])
        for key in ['initial','axis_100','local_100','axis_200','local_200']:
            res,points=solve_extra(ana,record['iga'][key]['ratio'])
            if args.level==2:assert abs(res['KS_original_MPa']-record['iga'][key]['ks_MPa'])<1e-5
            summary[key]=res; print(key,res,flush=True)
            w.writerows([[key,*row] for row in points]);f.flush()
            Path(f'extended_L{args.level}.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
            gc.collect()
