"""Adjoint-constrained shape optimization of the Hawkins groin vault.

The stress threshold is the peak on the published design evaluated with the
same projected shell discretization, quadrature samples, faces and load cases.
"""
from pathlib import Path
import argparse
import json
import os
import sys

base=Path(os.environ.get("GROIN_BENCHMARK_DIR",str(Path(__file__).resolve().parent)))
sys.path.insert(0,str(base))
import groin_iga
from groin_iga import ALL, PUBLISHED, PATTERNS, Model, kl, np, linalg, optimize

PRIOR = np.array([0.36421705441301305,0.2874164188291578,0.5337485005040385])
BOUNDS = [(0.15,0.85),(0.07,0.62),(0.,1.20)]


class CompactAssembly(kl.Assembly):
    """Assemble the same shell and joint operators without unused global reductions."""
    def __init__(self, patches, joints, design, order=5, sample_count=2):
        self.patches=[kl.Patch(spec,design,order,sample_count) for spec in patches]
        self.offsets=np.cumsum([0,*(p.dofs for p in self.patches)])
        self.K=linalg.block_diag(*(p.bulk for p in self.patches))
        self.diagnostics=[]
        for joint in joints:
            self.add_joint(joint)


def compact_ties(n,anchor,prestrain):
    stiff=np.zeros((n,n))
    force=np.zeros(n)
    area=np.pi*groin_iga.TIE_DIAMETER**2/4
    for i in range(4):
        j=(i+1)%4
        tangent=groin_iga.CORNERS[j]-groin_iga.CORNERS[i]
        length=np.linalg.norm(tangent)
        direction=tangent/length
        selected=[(int(index),sign*direction[k]) for node,sign in ((i,-1.),(j,1.))
                  for k,index in enumerate(anchor[node]) if index>=0 and direction[k]!=0.]
        tags=np.array([x[0] for x in selected],dtype=int)
        v=np.array([x[1] for x in selected])
        stiff[np.ix_(tags,tags)] += (groin_iga.TIE_E*area/length)*np.outer(v,v)
        force[tags] -= groin_iga.TIE_E*area*prestrain/1000*v
    return stiff,force


class StressLimitedVault(Model):
    def __init__(self, spans, order):
        super().__init__(spans,order,objective="case")
        self.cache = {}
        self.history = []

    def local_response(self, system, reduced_states, sample=None, with_row=False):
        T=system["T"]
        U=T@reduced_states@ALL
        if sample is not None:
            i,q,side,case=sample
            sl=slice(*system["offsets"][i:i+2])
            return float(kl.vm(system["patches"][i].gauss_stress[q,side]@U[sl,case]))

        found=None
        principal=0.
        for i,patch in enumerate(system["patches"]):
            sl=slice(*system["offsets"][i:i+2])
            S=patch.gauss_stress@U[sl]
            value=kl.vm(np.moveaxis(S,2,-1))
            q,side,case=np.unravel_index(np.argmax(value),value.shape)
            if found is None or value[q,side,case]>found["vm_MPa"]:
                found=dict(vm_MPa=float(value[q,side,case]),
                           sample=tuple(map(int,(i,q,side,case))),
                           peak_xyz_mm=patch.gauss_xyz[q].tolist(),load_pattern=PATTERNS[case])
            centre=(S[:,:,0]+S[:,:,1])/2
            radius=np.hypot((S[:,:,0]-S[:,:,1])/2,S[:,:,2])
            principal=max(principal,float(np.max(abs(centre)+radius)))
        found["principal_MPa"]=principal

        if with_row:
            i,q,side,case=found["sample"]
            sl=slice(*system["offsets"][i:i+2])
            H=system["patches"][i].gauss_stress[q,side]
            derivative=kl.vm_gradient(H@U[sl,case])@H
            full=np.zeros(T.shape[0])
            full[sl] = derivative
            found["stress_solution_row"]=T.T@full
        return found

    def diagnostics_hook(self, system, states, energies):
        return {}

    ndesign=3
    def response(self, design, derivatives=False):
        key=tuple(np.asarray(design,dtype=float)) if design is not None else None
        if key in self.cache and (not derivatives or "gradient" in self.cache[key]):
            return self.cache[key]
        sys=self.assemble(design)
        U,lu,D,residual=self.solve(sys)
        energy,by_case,G,_,_,envelope=self.energy(sys,U,detail=derivatives)
        stress=self.local_response(sys,U,with_row=derivatives)
        response=dict(x=key,bending_Nm=energy,spatial_envelope_Nm=envelope,
                      governing_energy_load=PATTERNS[int(np.argmax(by_case))],
                      residual=residual,geometry_gap_mm=sys["gap"])
        response.update(self.diagnostics_hook(sys,U,by_case))
        if derivatives:
            # Two adjoints suffice for the active energy case and peak-stress sample.
            ie=int(np.argmax(by_case))
            qa=ALL[:,ie]
            ib=stress["sample"][-1]
            qb=ALL[:,ib]
            adjoint_load=np.column_stack((G[:,0],stress.pop("stress_solution_row")))
            adjoint=linalg.lu_solve(lu,adjoint_load*D[:,None],trans=1,
                                     check_finite=False)*D[:,None]
            self.n_adjoint += adjoint.shape[1]
            gradient=[]
            states=U@np.column_stack((qa,qb))
            design_cases=np.column_stack((qa,qb))
            del sys
            def evaluate_branch(point):
                perturbed=self.assemble(point)
                residual=perturbed["F"]@design_cases-perturbed["K"]@states
                energy=self.energy(perturbed,U)[1][ie]
                peak=self.local_response(perturbed,U,stress["sample"])
                return np.array([energy,peak])+np.sum(adjoint*residual,axis=0)

            for j,h in enumerate((0.0001,)*self.ndesign):
                step=np.eye(3)[j]*h
                p=evaluate_branch(np.asarray(design)+step)
                m=evaluate_branch(np.asarray(design)-step)
                gradient.append((p-m)/(2*h))
            response["gradient"]=np.asarray(gradient).T.tolist()
        response.update(stress)
        self.cache[key]=response
        self.history.append(dict(response))
        return response


def optimize_case(vault, mode, start, reference, factor=1., tolerance=1e-9, scale=1., checkpoint=None):
    obj_name,cap_name = (("bending_Nm","vm_MPa") if mode=="energy" else ("vm_MPa","bending_Nm"))
    obj_i,cap_i = (0,1) if mode=="energy" else (1,0)
    cap=reference[cap_name]*factor
    def obj(x):
        r=vault.response(x)
        return scale*r[obj_name]/reference[obj_name]
    def jac(x):
        r=vault.response(x,True)
        return scale*np.asarray(r["gradient"][obj_i])/reference[obj_name]
    def constraint(x):
        r=vault.response(x)
        return (cap-r[cap_name])/reference[cap_name]
    def constraint_jac(x):
        r=vault.response(x,True)
        return -np.asarray(r["gradient"][cap_i])/reference[cap_name]
    iters=[]
    def callback(x):
        r=vault.response(x)
        iters.append(r)
        if checkpoint is not None:
            checkpoint.write_text(json.dumps(iters,indent=2),encoding="utf8")
        print(mode,np.round(x,7),f"E={r['bending_Nm']:.7f}, VM={r['vm_MPa']:.6f}",flush=True)
    sol=optimize.minimize(obj,start,jac=jac,bounds=BOUNDS,method="SLSQP",
        constraints=[{"type":"ineq","fun":constraint,"jac":constraint_jac}],
        callback=callback,options={"maxiter":40,"ftol":tolerance})
    final=vault.response(sol.x,True)
    return dict(mode=mode,cap=cap,success=bool(sol.success),message=str(sol.message),
                iterations=int(sol.nit),evaluations=int(sol.nfev),final=final,iterates=iters)


def graded_chart(chart,fraction):
    def evaluate(params,design):
        r,v=params.T
        grade=fraction*r+(1.0-fraction)*r*r
        first=fraction+2.0*(1.0-fraction)*r
        second=2.0*(1.0-fraction)
        x,xu,xv,xuu,xuv,xvv=chart(np.column_stack((grade,v)),design)
        return (x,first[:,None]*xu,xv,
                first[:,None]**2*xuu+second*xu,first[:,None]*xuv,xvv)
    return evaluate


def main():
    ap=argparse.ArgumentParser(__doc__)
    ap.add_argument("output",type=Path)
    ap.add_argument("--spans",nargs=2,type=int,default=(4,3))
    ap.add_argument("--order",type=int,default=4)
    ap.add_argument("--grade",type=float,default=1.)
    ap.add_argument("--mode",choices=["energy","stress","verify"],default="energy")
    ap.add_argument("--start",nargs=3,type=float)
    ap.add_argument("--verify",nargs=3,type=float,action="append",default=[])
    ap.add_argument("--factor",type=float,default=1.)
    ap.add_argument("--scale",type=float,default=1.)
    ap.add_argument("--tolerance",type=float,default=1e-9)
    ap.add_argument("--check-gradient",action="store_true")
    args=ap.parse_args()
    if not 0.<args.grade<=1.:
        ap.error("grade must be in (0,1]")
    if args.grade != 1.:
        groin_iga.CHARTS=[graded_chart(c,args.grade) for c in groin_iga.CHARTS]
    kl.Assembly=CompactAssembly
    groin_iga.tie_operators=compact_ties
    m=StressLimitedVault(tuple(args.spans),args.order)
    ref=m.response(PUBLISHED)
    out=dict(spans=args.spans,order=args.order,grade=args.grade,published=ref,
             initial=m.response(None),prior_unconstrained=m.response(PRIOR))
    print("Published",ref,flush=True)
    if args.check_gradient:
        v=np.array([0.6,-0.4,0.5])
        h=5e-5
        xp,xm=(m.response(PUBLISHED+sign*h*v) for sign in (1.,-1.))
        grad=m.response(PUBLISHED,True)["gradient"]
        a=np.asarray(grad)@v
        fd=np.array([(xp[k]-xm[k])/(2*h) for k in ("bending_Nm","vm_MPa")])
        out["derivative_check"]=dict(direction=v.tolist(),adjoint=a.tolist(),state_finite_difference=fd.tolist(),
                                     relative=np.abs((a-fd)/np.maximum(abs(fd),1e-6)).tolist())
        print("Derivative check",out["derivative_check"],flush=True)
    if args.mode!="verify":
        out["search"]=optimize_case(m,args.mode,PUBLISHED if args.start is None else np.array(args.start),ref,args.factor,tolerance=args.tolerance,scale=args.scale,
                                     checkpoint=args.output.with_suffix(".progress.json"))
    out["selected_checks"]=[m.response(d) for d in args.verify]
    out["history"]=m.history
    out["calls"]=dict(assembly=m.n_assembly,forward_rhs=m.n_state,adjoint=m.n_adjoint)
    args.output.write_text(json.dumps(out,indent=2),encoding="utf8")


if __name__=="__main__":
    main()
