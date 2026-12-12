"""Geometry checks for the two optimized surface maps and a geometry-only knot insertion."""
import os
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[var]='1'
import json
import numpy as np
from pathlib import Path
from scipy.interpolate import BSpline
from scipy.optimize import minimize_scalar
read=lambda name:json.loads(Path(name+'.json').read_text(encoding='utf8'))
K=[0.]*4+[1.]*4
Ki=[0.]*4+[.5]+[1.]*4
C0=[1.,-8/15,-4/15,0.]
W=BSpline(K,C0,3)
Wq=BSpline(K,[1.,-1/3,-2/3,0],3)
W0=BSpline(K,[1.,0.,0.,0.],3)
B=BSpline(Ki,np.eye(5),3)
T=B([0.,1/3,1.])
ci=np.linalg.pinv(T,rcond=1.e-12)@np.array([1.,0.,0.])
Wi=BSpline(Ki,ci,3)
# Exact control transformation for a cubic Bezier split at a single simple knot.
ct=[C0[0],*(.5*(x+y) for x,y in zip(C0,C0[1:])),C0[-1]]
Wt=BSpline(Ki,ct,3)
def dz(q,p,d=0):
    a,b=p
    x=np.poly1d([3*(a-b),3*(b-2*a),3*a,0.])
    return np.polyder(x,d)(q)
def peak(p):
    a,b=p
    roots=np.roots([3*(a-b),2*(b-2*a),a])
    q=max([0.,1.,*[float(t.real) for t in roots if 0<t.real<1 and abs(t.imag)<1.e-8]],key=lambda t:abs(dz(t,p)))
    return dict(q=q,abs_max_mm=float(abs(dz(q,p))))
def geom(p,w):
    def normal(q):
        zp=240+12*(1-2/3)+w(1/3,1)*dz(q,p)
        zq=96*(1-2*q)+w(1/3)*dz(q,p,1)
        return np.array([-zq/600,-zp/160,1.])
    def angle(q):
        ref=np.array([-96*(1-2*q)/600,-244/160,1.])
        new=normal(q)
        return np.degrees(np.arctan2(np.linalg.norm(np.cross(ref,new)),ref@new))
    gauss,wt=np.polynomial.legendre.leggauss(60)
    q=(gauss[:,None]+1)/2;v=q.T
    areas=[]
    for side in [0,1]:
        mode=w if side else W0
        yr=160. if side else -220.
        zv=(240+12*(1-2*v) if side else 8*(1-2*v))+mode(v,1)*dz(q,p)
        zq=96*(1-2*q)+mode(v)*dz(q,p,1)
        J=600.*abs(yr)*np.sqrt(1.+(zq/600)**2+(zv/yr)**2)
        areas.append(float(wt@J@wt/4.))
    u0=minimize_scalar(lambda q:-angle(q),bounds=(0.,1.),method='bounded')
    return dict(peak=peak(p),normal_angle_deg=float(-u0.fun),area_A=areas[0],area_B=areas[1],normal_angle_station=float(u0.x))
def run():
    v=np.linspace(0.,1.,4001)
    out={'inserted_knots':Ki,'inserted_anchor_row':B(1/3).tolist(),'transported_coefs':ct,'recomputed_coefs':ci.tolist(),
        'transfer_error':float(np.abs(W(v)-Wt(v)).max()),'value_at_half':{'minimum':float(W(.5)),'quadratic':float(Wq(.5)),
          'transported':float(Wt(.5)),'recomputed':float(Wi(.5))},'reference':geom([0.,0.],W)}
    assert out['transfer_error']<1.e-12
    for w in [W,Wq,Wi,Wt]:assert np.abs(w([0.,1/3,1.])-[1.,0.,0.]).max()<1.e-12
    a=np.array(read('opt_C_1')['final']['beta_mm']);b=np.array(read('quadratic_opt_C_1')['final']['beta_mm'])
    out.update(seam_change_between_extensions=peak(a-b),
       inserted_refit_at_half_mm=float(abs(Wi(.5)-W(.5))*peak(a)['abs_max_mm']),
       no_interior_constraint_drift_mm=float(W0(1/3)*peak(a)['abs_max_mm']))
    for mode,pre,w in [('minimum','',W),('quadratic','quadratic_',Wq)]:
        coarse=read(pre+'opt_C_0')['final']
        middle=read(pre+'opt_C_1')['final']
        p=np.array(middle['beta_mm']);qc=np.array(coarse['beta_mm'])
        out[mode]=geom(p,w)
        out[mode].update(difference_between_optimizations=peak(p-qc),fold_deg_401=middle['fold_range_deg'])
        t=out[mode]
        assert abs(t['area_A']+t['area_B']-middle['area_mm2'])<.001
    Path('geometry_checks.json').write_text(json.dumps(out,indent=2),encoding='utf8')
    print(json.dumps(out,indent=2))
if __name__=='__main__':run()
