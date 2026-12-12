"""Same projected-x independent Hawkins model, with exact affine tie response.

Numerical optimization uses elastic OpenSees response bases and all binary
quadrant load arrangements. Nothing is replaced in the independent replay.
"""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import product
from pathlib import Path
import json
import os
import sys

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from scipy.optimize import minimize

if os.environ.get("OPENSEES_PYTHON_DIR"):
    sys.path.insert(0, os.environ["OPENSEES_PYTHON_DIR"])
import hawkins_independent as h
try:
    import openseespy.opensees as ops
except ModuleNotFoundError:
    import openseespywin as ops
from staged_basis import response_basis

BOUNDS = ((.15,.85),(.07,.62),(0.,1.20))
START = np.array([*h.PUBLISHED,.56])
QUADRANTS = list(product((0,1),repeat=2))
MASKS = list(product((0,1),repeat=4))
VM = np.array([[1.,-.5,0.],[-.5,1.,0.],[0.,0.,3.]])


def face_stress(resultants):
    membrane=resultants[:,:,:3]/h.T
    bending=6.*resultants[:,:,3:6]/h.T**2
    return np.stack((membrane-bending,membrane+bending),axis=2)


def energy_product(moment,other,area):
    return float(.5*np.einsum("egi,ij,egj,eg->",moment,h.INV_BENDING,other,area))/1000.


def mises_product(stress,other):
    return np.einsum("egfi,ij,egfj->egf",stress,VM,other,optimize=True).ravel()


class Response:
    def __init__(self,n,trace,artifact,staged=False):
        self.n=n
        self.trace=trace
        self.artifact=artifact
        self.assembly_count=0
        self.staged=staged

    @lru_cache(maxsize=7)
    def geometry(self,a,b):
        nodes,elements,quarters,pads=h.build_mesh(self.n,self.n,(a,b),1.3,"projected_x")
        plan,area,shape=h.cell_measures(nodes,elements)
        system=(nodes,elements,quarters,pads,plan,area,shape)
        def solve(mask,prestrain):
            self.assembly_count+=1
            return h.solve(ops,system,mask,"free_yaw","outer_corner",210000.,prestrain)[0]
        if self.staged:
            base,prestress,increments=response_basis(ops,h,system,QUADRANTS)
            self.assembly_count+=6
        else:
            base=solve(set(),0.)
            prestress=solve(set(),.001)-base
            increments=np.array([solve({q},0.)-base for q in QUADRANTS])
        stress_pre=face_stress(prestress)
        moment_pre=prestress[:,:,3:6]
        a_stress=mises_product(stress_pre,stress_pre)
        a_energy=energy_product(moment_pre,moment_pre,area)
        c_stress=[]; b_stress=[]; c_energy=[]; b_energy=[]
        for mask in MASKS:
            output=base+np.einsum("i,iegf->egf",np.array(mask),increments)
            stress=face_stress(output)
            moment=output[:,:,3:6]
            c_stress.append(mises_product(stress,stress))
            b_stress.append(2.*mises_product(stress,stress_pre))
            c_energy.append(energy_product(moment,moment,area))
            b_energy.append(2.*energy_product(moment,moment_pre,area))
        return (np.array(c_energy),np.array(b_energy),a_energy,
                np.array(c_stress),np.array(b_stress),a_stress)

    def metrics(self,q,log=False):
        a,b,e=map(float,q)
        U0,U1,U2,S0,S1,S2=self.geometry(a,b)
        per_case=U0+e*U1+e*e*U2
        stress_squared=S0+e*S1+e*e*S2[None,:]
        m=int(np.argmax(per_case))
        c,p=np.unravel_index(int(np.argmax(stress_squared)),stress_squared.shape)
        stress=float(np.sqrt(stress_squared[c,p]))
        result={
            "parameters":[a,b,e], "objective_N_m":float(per_case[m]),
            "stress_MPa":stress,
            "d_energy_d_prestrain_N_m_per_mm_per_m":float(U1[m]+2.*e*U2),
            "d_stress_d_prestrain_MPa_per_mm_per_m":float((S1[c,p]+2.*e*S2[p])/(2.*stress)),
            "energy_quadrants":[i for i,enabled in enumerate(MASKS[m]) if enabled],
            "stress_quadrants":[i for i,enabled in enumerate(MASKS[c]) if enabled],
            "stress_element_zero_based":int(p//8),
            "stress_gauss_zero_based":int((p//2)%4),
            "stress_face_zero_based":int(p%2)
        }
        if log:
            row={"mesh":self.n,"assembled_load_cases":self.assembly_count,**result}
            self.trace.append(row)
            print(self.n, f"{a:.7f},{b:.7f},{e:.7f}",
                  f"U={result['objective_N_m']:.8f} stress={stress:.6f}",flush=True)
            with self.artifact.open("a",encoding="utf8") as target:
                target.write(json.dumps(row)+"\n")
        return result

    def strict_prestrain(self,a,b,target_stress,prestrain):
        _,_,_,S0,S1,S2=self.geometry(float(a),float(b))
        A=np.broadcast_to(S2,S0.shape)
        B=S1
        C=S0-target_stress**2
        curved=A>1.e-14
        linear=~curved&(np.abs(B)>1.e-13)
        nonvariable=~curved&~linear
        if np.any(C[nonvariable]>0.):
            return None
        D=B[curved]**2-4.*A[curved]*C[curved]
        if np.any(D<0):
            return None
        lo=max(BOUNDS[2][0],np.max((-B[curved]-np.sqrt(D))/(2.*A[curved]),initial=-np.inf),
               np.max(-C[linear&(B<0.)]/B[linear&(B<0.)],initial=-np.inf))
        hi=min(BOUNDS[2][1],np.min((-B[curved]+np.sqrt(D))/(2.*A[curved]),initial=np.inf),
               np.min(-C[linear&(B>0.)]/B[linear&(B>0.)],initial=np.inf))
        if lo>hi:
            return None
        return float(np.clip(prestrain,lo,hi))


    def strict_energy_prestrain(self,a,b,target_energy,prestrain):
        U0,U1,U2,*_=self.geometry(float(a),float(b))
        D=U1**2-4.*U2*(U0-target_energy)
        if np.any(D<0.):
            return None
        lo=max(BOUNDS[2][0],float(np.max((-U1-np.sqrt(D))/(2.*U2))))
        hi=min(BOUNDS[2][1],float(np.min((-U1+np.sqrt(D))/(2.*U2))))
        return None if lo>hi else float(np.clip(prestrain,lo,hi))


def optimization(response,start,objective_kind,iterations,step):
    baseline=response.metrics(START,log=True)
    cap=baseline["stress_MPa"]
    scale=baseline["objective_N_m"]
    bending=objective_kind=="bending"
    energy_guard=objective_kind=="stress_energy_cap"
    evaluated={}
    def point(q):
        key=tuple(map(float,q))
        if key not in evaluated:
            evaluated[key]=response.metrics(q,log=True)
        return evaluated[key]
    def vector(q):
        m=point(q)
        return np.array([m["objective_N_m"]/scale,m["stress_MPa"]/cap])
    def jacobian(q):
        origin=vector(q)
        out=[]
        for i in (0,1):
            x=np.array(q)
            x[i]+=step if x[i]+step<=BOUNDS[i][1] else -step
            out.append((vector(x)-origin)/(x[i]-q[i]))
        m=point(q)
        out.append(np.array([m["d_energy_d_prestrain_N_m_per_mm_per_m"]/scale,
                            m["d_stress_d_prestrain_MPa_per_mm_per_m"]/cap]))
        return np.column_stack(out)

    component=0 if bending else 1
    constraints=[]
    if bending or energy_guard:
        cap_component=1-component
        constraints=[{"type":"ineq","fun":lambda q:1.-vector(q)[cap_component],
                      "jac":lambda q:-jacobian(q)[cap_component]}]
        clip=response.strict_prestrain if bending else response.strict_energy_prestrain
        limit=cap if bending else scale
        initial_e=clip(*start[:2],limit-1.e-9,float(start[2]))
        if initial_e is not None:
            start=np.array([*start[:2],initial_e])
        else:
            print("Warm start skipped because its target-mesh constraint interval is empty.",flush=True)
            start=START.copy()

    result=minimize(lambda q:vector(q)[component],start,method="SLSQP",bounds=BOUNDS,
                    constraints=constraints,jac=lambda q:jacobian(q)[component],
                    options={"maxiter":iterations,"ftol":1.e-8,"disp":True})
    q=result.x.copy()
    if bending or energy_guard:
        e=clip(*q[:2],limit-1.e-9,float(q[2]))
        if e is not None:
            q[2]=e
    candidates=[response.metrics(q,log=True),baseline,*evaluated.values()]
    if bending or energy_guard:
        constraint_key="stress_MPa" if bending else "objective_N_m"
        candidates=[m for m in candidates if m[constraint_key]<=limit]
    objective_key="objective_N_m" if bending else "stress_MPa"
    chosen=min(candidates,key=lambda z:z[objective_key])
    return {
        "reference":baseline,
        "start":list(start),
        "optimizer_success":bool(result.success),
        "optimizer_message":str(result.message),
        "iterations":int(result.nit),
        "objective":objective_kind,
        "terminal":chosen,
        "load_case_forward_solves":response.assembly_count,
    }


def main():
    parser=ArgumentParser(__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--mesh",type=int,nargs="+",default=[10,16,24])
    parser.add_argument("--iterations",type=int,default=14)
    parser.add_argument("--step",type=float,default=.0002)
    parser.add_argument("--warm",type=float,nargs=3)
    parser.add_argument("--verify",type=float,nargs=3)
    parser.add_argument("--staged",action="store_true")
    parser.add_argument("--objective",choices=("bending","stress","stress_energy_cap"),default="bending")
    args=parser.parse_args()
    artifact=args.output.with_suffix(".jsonl")
    with artifact.open("x",encoding="utf8"): pass
    with args.output.open("x",encoding="utf8"): pass
    start=np.array(args.warm) if args.warm else START.copy()
    data={"bounds_a_b_prestrain_mm_per_m":BOUNDS,"fixed_plan_mesh":True,
          "single_factorization_per_geometry":args.staged,"searches":{}}
    for n in args.mesh:
        trace=[]
        response=Response(n,trace,artifact,args.staged)
        if args.verify:
            pub=response.metrics(START,log=True)
            trial=response.metrics(args.verify,log=True)
            record={
                "reference":pub, "terminal":trial, "optimizer_success":None,
                "stress_change_percent":100*(trial["stress_MPa"]/pub["stress_MPa"]-1.),
                "energy_change_percent":100*(trial["objective_N_m"]/pub["objective_N_m"]-1.),
                "load_case_forward_solves":response.assembly_count,
            }
        else:
            record=optimization(response,start,args.objective,args.iterations,args.step)
        data["searches"][str(n)]={**record}
        args.output.write_text(json.dumps(data,indent=2),encoding="utf8")
        print("terminal", n, json.dumps(record),flush=True)
        start=np.array(record["terminal"]["parameters"])
        response.geometry.cache_clear()


if __name__=="__main__":
    main()
