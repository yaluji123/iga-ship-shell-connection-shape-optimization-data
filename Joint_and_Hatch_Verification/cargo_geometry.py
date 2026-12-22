"""Reproduce ideal, unloaded plan gaps and compare two stress sampling rules."""
from pathlib import Path
import sys,csv,json
import numpy as np
from numpy.polynomial import Chebyshev
from scipy.optimize import brentq,minimize_scalar
root=Path(__file__).resolve().parent
folder=root/'hatch_verification'
M=root.parent/'data'/'hatch_corner'
sys.path.insert(0,str(M))
import hatch_geometry as h
def xy(q,p):
    c=h.curve(q,p)
    return np.stack([c[...,0]-h.ELL,h.B_HATCH-c[...,1]],axis=-1)
def separation(q,p):
    return np.linalg.norm(np.maximum(0.,h.CARGO_INSET-xy(q,p)),axis=-1)-.5*h.COAM_T
def minimum(p):
    # Split also at transitions between corner and side distances to the cargo.
    cuts=list(h.rounded_spans())
    for i in [0,1]:
        cuts.append(brentq(lambda q:float(xy(q,p)[i]-h.CARGO_INSET),0,1))
    cuts=np.unique(cuts)
    candidates=list(cuts)
    for a,b in zip(cuts[:-1],cuts[1:]):
        active=np.flatnonzero(xy(.5*(a+b),p)<h.CARGO_INSET)
        D=sum((h.CARGO_INSET-Chebyshev.interpolate(lambda q:xy(q,p)[:,j],9,domain=[a,b]))**2 for j in active)
        assert len(active)>0
        candidates.extend(h.stationary_points(D.deriv(),a,b))
    q=np.array(candidates); v=separation(q,p)
    i=v.argmin()
    grid=np.linspace(0.,1.,50001)
    j=separation(grid,p).argmin()
    assert 0<j<len(grid)-1
    check=minimize_scalar(lambda t:separation(t,p),bounds=grid[[j-1,j+1]],method='bounded',options={'xatol':1.e-13})
    assert abs(v[i]-check.fun)<1.e-7 and v[i]<h.CARGO_INSET-.5*h.COAM_T
    assert (xy(q[i],p)<h.CARGO_INSET).all()
    return q[i],v[i],abs(v[i]-check.fun)
def data(path):return list(csv.DictReader(path.open(encoding='utf-8-sig')))
def write(name,items):
    with (root/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=items[0].keys());w.writeheader();w.writerows(items)
if __name__=='__main__':
    meta=json.loads((folder/'corner_definitions.json').read_bytes())['geometries']
    gaps=[];sections=[]
    for k,d in meta.items():
        p=d['parameters'];q,v,e=minimum(p)
        c=xy(q,p)
        lb=h.CARGO_INSET-max(xy(.5,p))-.5*h.COAM_T
        assert abs(lb-d['conservative_gap_to_cargo_mm'])<1.e-7 and v>=lb>=10
        gaps.append(dict(profile=k,bound_mm=lb,static_gap_mm=v,q_closest=q,X_mm=c[0],Y_mm=c[1],check_mm=e))
    for mesh in [32.5,16.25]:
        def pick(file,col):return {r['shape']:r for r in data(file) if float(r[col])==mesh}
        m=pick(M/'table11_responses.csv','corner_target_size_mm')
        n=pick(M/'junction_and_projection'/'junction_peaks.csv','corner_size_mm')
        f=pick(M/'fixed_distance_90mm'/'fixed_offset_results.csv','mesh_mm')
        for k in meta:
            sections.append(dict(profile=k,mesh_mm=mesh,material_KS_MPa=float(m[k]['ks_MPa']),normal90_KS_MPa=float(f[k]['ks_MPa']),deck_joint_MPa=float(n[k]['deck_joint_peak_MPa']),coaming_joint_MPa=float(n[k]['coaming_root_peak_MPa'])))
    write('cargo_geometry.csv',gaps)
    write('path_comparison.csv',sections)
    print('Checked',len(gaps),'gaps and',len(sections),'stress comparisons.')
