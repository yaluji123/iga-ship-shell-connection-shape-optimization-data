"""Check the two definitions on a common grid, with identical geometries, and optimize only initial tie prestrain."""
from pathlib import Path
import os,sys
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
here=Path(__file__).resolve().parent
root=here.parent/'Groin_Vault_Replication_Data'
sys.path.insert(0,str(root))
from split_search import Split,lib,ALL
from scipy.optimize import minimize_scalar
import numpy as np,json
def read(n):return json.loads((root/(n+'.json')).read_text(encoding='utf8'))
en=read('energy_reference/envelope_4');disc=read('energy_reference/discrete');case=read('energy_reference/case_4')
lib.CompactAssembly.endpoint_rule='segment'
def check(n,spans):
 m=Split(spans,4)
 m.objective='envelope'
 out={}
 for name,x in [('fit',en['initial']['x']),('published',en['published']['x']),('grid',disc['final']['x']),('max_solution',case['final']['x']),('parabola',None)]:
    s=m.assemble(None if x is None else np.array(x));U,*_=m.solve(s)
    base=.56 if x is None else x[2]
    def rec(u):
        v,e,*_=m.energy(s,u)
        return dict(local=float(v),whole=float(max(e)))
    q=rec(U)
    if n==4 and name!='parabola':
        target={'fit':en['initial']['envelope'],'published':en['published']['envelope'],'grid':disc['final']['value'],'max_solution':case['final']['envelope']}[name]
        np.testing.assert_allclose(target,q['local'],rtol=1e-7)
    if n==4 and name in ['fit','parabola']:
        # In the supplied linear model, stiffness at fixed geometry is independent of the prestrain.
        t=s['F'].copy()
        _,anchor=lib.groin_iga.support_motion(m.spans,m.gauge,m.fixed_slope,None if x is None else np.array(x))
        _,force=lib.groin_iga.tie_operators(len(t),anchor,1.)
        t[:,0]-=base*force
        free=m.solve(dict(s,F=t))[0]
        def at(v):return rec(free+(U-free)*v/base)
        for measure in ('local','whole'):
            opt=minimize_scalar(lambda v:at(v)[measure],bounds=(0.,1.2),method='bounded',options={'xatol':1e-10})
            t2=t.copy();t2[:,0]+=opt.x*force
            direct=rec(m.solve(dict(s,F=t2))[0])[measure]
            np.testing.assert_allclose(direct,opt.fun,rtol=1e-7)
            q[measure+'_min']=dict(value=float(direct),prestrain=float(opt.x))
    out[name]=q
    print(n,name,q,flush=True)
 return out
if __name__=='__main__':
 out={}
 for n,sp in [(4,(4,3)),(6,(6,4))]:
    out[n]=check(n,sp)
    (here/'fixed_replay.json').write_text(json.dumps(out,indent=2),encoding='utf8')

