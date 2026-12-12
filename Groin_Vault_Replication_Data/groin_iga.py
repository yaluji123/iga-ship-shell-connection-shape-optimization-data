"""Hawkins et al. (2019) groin vault: projected KL shell optimization."""
import os
import sys
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import argparse
import json
from itertools import product
from functools import lru_cache
import numpy as np
from scipy import linalg, optimize, sparse
from scipy.interpolate import BPoly

sys.path.insert(0, str(Path(os.environ.get(
    "PROJECTED_KL_DIR", str(Path(__file__).resolve().parent)))))
import projected_kl as kl

L = 1000.0
H = 200.0
PAD = 62.5
THICKNESS = 18.0
CONCRETE_E = 33000.0
NU = 0.2
TIE_DIAMETER = 14.1
TIE_E = 210000.0
PUBLISHED = np.array([0.385, 0.326, 0.56])
# Counterclockwise: south-east, north-east, north-west, south-west.
SIX = [(0, 0, 0, 0), (0, 0, 1, 0), (0, 0, 1, 1),
       (1, 0, 1, 0), (1, 1, 1, 0), (1, 1, 1, 1)]
PATTERNS = list(product((0,1), repeat=4))
ALL = np.vstack((np.ones(16),np.array(PATTERNS).T))
ROT = [np.array([[0., -1.], [1., 0.]])]
ROT = [np.linalg.matrix_power(ROT[0], k) for k in range(4)]


def modulus(e, nu):
    return e / (1.0-nu**2)*np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1.0-nu)/2]])


kl.C = modulus(CONCRETE_E, NU)


def profile_values(t, design):
    if design is None:
        x = PAD+(L-PAD)*t
        return x, H*(2*t-t**2), np.full_like(t, L-PAD), 2*H*(1-t), np.zeros_like(t), np.full_like(t, -2*H)
    a, b = design[:2]
    control = np.array([[PAD, 0], [PAD+0.25*L, a*H], [(1-b)*L, H], [L, H]])
    bezier = BPoly(control[:, None, :], [0, 1])
    return (*bezier(t).T, *bezier(t, nu=1).T, *bezier(t, nu=2).T)


def plan_profile_values(u, design):
    if design is None:
        return profile_values(u,None)
    length = L-PAD
    x = PAD+length*u
    t = u.copy()
    for _ in range(12):
        X,Z,Xt,Zt,Xtt,Ztt = profile_values(t,design)
        residual = X-x
        if np.max(abs(residual)) < 5e-9:
            return (x,Z,np.full_like(u,length),length*Zt/Xt,np.zeros_like(u),
                    length**2*(Ztt*Xt-Zt*Xtt)/Xt**3)
        t -= residual/Xt
    raise ValueError("Could not invert the monotone Bézier arch coordinate")


def chart(side, half):
    def evaluate(uv, design):
        u, v = uv.T
        X, Z, Xu, Zu, Xuu, Zuu = plan_profile_values(u, design)
        zero = np.zeros_like(u)

        def rotate(x, y, z):
            xy = np.column_stack((x, y))@ROT[side].T
            return np.column_stack((xy, z))

        return (rotate(half*(L-X), -L+v*X, Z),
                rotate(-half*Xu, v*Xu, Zu),
                rotate(zero, X, zero),
                rotate(-half*Xuu, v*Xuu, Zuu),
                rotate(zero, Xu, zero),
                rotate(zero, zero, zero))
    return evaluate


CHARTS = [chart(i, h) for i in range(4) for h in (-1, 1)]
JOINTS = ([kl.JointSpec(2*i, (0, 1), 2*i+1, (0, 1)) for i in range(4)]
          + [kl.JointSpec(2*i+1, (1, 1), 2*((i+1)%4), (1, 1)) for i in range(4)])
CORNERS = np.array([[L,-L],[L,L],[-L,L],[-L,-L]])


@lru_cache(maxsize=12)
def support_map(spans, gauge, fixed_slope):
    n_u, n_v = np.array(spans)+3
    n_patch = n_u*n_v*3
    ids = np.empty((8, n_u, n_v, 3), dtype=int)
    for side in range(4):
        for half in range(2):
            idx = 2*side+half
            ids[idx] = np.arange(idx*n_patch, (idx+1)*n_patch).reshape(n_u,n_v,3)
    key = np.arange(8*n_patch)
    representatives = ids[[1,3,5,7],0,0,:2].copy()
    fixed = set()
    for side in range(4):
        for slot, corner in ((2*side, (side-1)%4), (2*side+1, side)):
            key[ids[slot,0,:,:2].ravel()] = np.tile(representatives[corner],n_v)
            fixed.update(ids[slot,0,:,2])
    if fixed_slope:
        fixed.update(ids[:,1,:,2].ravel())
    # Remove only the rigid translations and in-plane rotation.
    if gauge is not None:
        assert gauge in range(4)
        fixed.update(representatives[gauge])
        fixed.add(representatives[(gauge+1)%4, 0 if gauge%2==0 else 1])
    allowed = ~np.isin(key, list(fixed))
    active = np.unique(key[allowed])
    rows = list(np.flatnonzero(allowed))
    cols = list(np.searchsorted(active,key[allowed]))
    coefficients = list(np.ones(len(rows)))
    knots = kl.uniform_knots(spans[1],3)
    v = np.array([np.mean(knots[i+1:i+4]) for i in range(n_v)])
    for side in range(4):
        for slot, half, corner in ((2*side,-1,(side-1)%4), (2*side+1,1,side)):
            feet = np.column_stack((np.full(n_v, half*(L-PAD)),-L+v*PAD))@ROT[side].T
            dx,dy = ((feet-CORNERS[corner])/PAD).T
            rows.extend(ids[slot,0,:,:2].ravel())
            cols.extend([len(active)+corner]*(2*n_v))
            coefficients.extend(np.column_stack((-dy,dx)).ravel())
    T = sparse.csr_matrix((coefficients,(rows,cols)),
                          shape=(len(key),len(active)+len(CORNERS)))
    tie_indices = np.searchsorted(active, representatives)
    tie_indices[np.isin(representatives,list(fixed))] = -1
    return T, tie_indices, ids


@lru_cache(maxsize=48)
def _slope_motion(spans,gauge,plan_derivative):
    # Derivative of the clamped slope map w.r.t. dZ/dX.
    # The bearing can yaw. The local x derivative is taken at fixed
    # physical y, not at fixed transverse parameter v. The final four
    # generalized coordinates are PAD times the bearing yaw angles.
    T,anchor,ids=support_map(spans,gauge,True)
    k=kl.uniform_knots(spans[1],3)
    v=np.array([k[j+1:j+4].mean() for j in range(spans[1]+3)])
    rows=[];cols=[];values=[]
    wr=[];wc=[];wv=[]
    for i in range(4):
        for patch,half,corner in ((2*i,-1,(i-1)%4),(2*i+1,1,i)):
            direction=-half*ROT[i][:,0]
            for row,sg in ((0,-1.),(1,1.)):
                rows.extend(np.repeat(ids[patch,1,:,2],2))
                cols.extend(ids[patch,row,:,:2].ravel())
                values.extend(np.tile(sg*direction,len(v)))
            wr.extend(ids[patch,1,:,2])
            wc.extend([T.shape[1]-4+corner]*len(v))
            wv.extend(-half*v*plan_derivative/(3*spans[0]*PAD))
    slope=sparse.csr_matrix((values,(rows,cols)),shape=(T.shape[0],)*2)
    yaw=sparse.csr_matrix((wv,(wr,wc)),shape=T.shape)
    return slope@T+yaw

def support_motion(spans,gauge,fixed_slope,design,derivative=False):
    """Return the support map, tie indices, and optionally dT/d(a,b,e).
    X(0)=PAD, dX/dxi is design independent. Z_X(0)=4 H a/L
    for the cubic profiles. Its variation vanishes for b and prestrain.
    """
    T,anchor,_=support_map(spans,gauge,fixed_slope)
    zero=sparse.csr_matrix(T.shape,dtype=float)
    if fixed_slope:
        xr=float(CHARTS[0](np.zeros((1,2)),design)[1][0,0])
        if xr<=0:raise ValueError("invalid plan derivative")
        W=_slope_motion(spans,gauge,xr)
        if design is None:
            zx=2*H/(L-PAD)
            dTa=zero
        else:
            zx=4*H*design[0]/L
            dTa=(4*H/L)*W
        T=T+zx*W
    else:dTa=zero
    if derivative:return T,anchor,(dTa,zero,zero)
    return T,anchor


def tie_operators(n, anchor, mm_per_m):
    stiff = np.zeros((n,n))
    force = np.zeros(n)
    area = np.pi*TIE_DIAMETER**2/4.
    for i in range(4):
        j = (i+1)%4
        tangent = CORNERS[j]-CORNERS[i]
        length = np.linalg.norm(tangent)
        tangent /= length
        v = np.zeros(n)
        for node, sign in ((i,-1.),(j,1.)):
            for component, index in enumerate(anchor[node]):
                if index >= 0:
                    v[index] = sign*tangent[component]
        stiff += (TIE_E*area/length)*np.outer(v,v)
        force -= TIE_E*area*(mm_per_m/1000)*v
    return stiff, force


class Model:
    def __init__(self, spans=(3,2), order=4, gauge=0, fixed_slope=True, objective="case"):
        self.spans = tuple(spans)
        self.order = order
        self.gauge,self.fixed_slope,self.objective = gauge,fixed_slope,objective
        U, uw = kl.quadrature(np.linspace(0,1,spans[0]+1),order)
        V, vw = kl.quadrature(np.linspace(0,1,spans[1]+1),order)
        self.uv = kl.grid(U,V)
        self.quad = np.outer(uw,vw).ravel()
        self.n_assembly = 0
        self.n_state = 0
        self.n_adjoint = 0

    def assemble(self, design):
        self.n_assembly += 1
        a = kl.Assembly([kl.PatchSpec(str(i),THICKNESS,self.spans,c)
                         for i,c in enumerate(CHARTS)],JOINTS,design,self.order,1)
        T,anchor = support_motion(self.spans,self.gauge,self.fixed_slope,design)
        K = (T.T@(T.T@a.K).T).T
        ties, pretension = tie_operators(K.shape[0],anchor,
                                       PUBLISHED[2] if design is None else design[2])
        F = np.zeros((a.K.shape[0],5))
        bends, weights = [], []
        load_resultants = np.zeros(5)
        shell_area = 0.
        for i, part in enumerate(a.patches):
            xyz, _, _, _, _, jac, normal, N, _, Bb, _ = part.geometry(self.uv)
            ix = a.indexes(i)
            # Plan pressures are constant inside each quadrant; the downward load is dead.
            q = np.zeros(5)
            q[0] = 3.75e-3
            q[(i//2+i%2-1)%4+1] = 6.56e-3
            plan = self.quad*jac*abs(normal[:,2])
            f = -N[0,0].T@plan
            F[ix[2::3],:] = f[:,None]*q[None,:]
            load_resultants += f.sum()*q
            bends.append(Bb)
            weights.append(self.quad*jac)
            shell_area += weights[-1].sum()
        if getattr(self,"audit_full",False):
            self.unconstrained=(a.K,F.copy())
        reduced = T.T@F
        reduced[:,0] += pretension
        return dict(K=K+ties,F=reduced,bends=bends,weights=weights,T=T, traces=a.trace_rows, diagnostics=a.diagnostics,
                    patches=a.patches,offsets=a.offsets,
                    area=shell_area,load_N=load_resultants,
                    gap=max(d["join_gap_mm"] for d in a.diagnostics))

    def solve(self, system):
        K,F=system["K"],system["F"]
        scale = 1./np.sqrt(np.diag(K))
        lu = linalg.lu_factor(K*scale[:,None]*scale[None,:],check_finite=False)
        self.n_state += F.shape[1]
        states = linalg.lu_solve(lu,F*scale[:,None],check_finite=False)*scale[:,None]
        for _ in range(3):
            free = K@states-F
            residual = float(np.linalg.norm(free)/np.linalg.norm(F))
            if residual <= 2e-8:
                break
            states -= linalg.lu_solve(lu,free*scale[:,None],check_finite=False)*scale[:,None]
        if residual > 2e-8 or not np.isfinite(residual):
            raise RuntimeError(f"Free equilibrium error {residual}")
        return states,lu,scale,residual

    def energy(self, system, reduced_states, detail=False):
        T = system["T"]
        states = (T@reduced_states)@ALL
        case_energy = np.zeros(states.shape[1])
        aggregation = 0.
        peaks = np.zeros(states.shape[1])
        G = np.zeros_like(states) if detail else None
        stiffness = kl.C*THICKNESS**3/12.
        active = np.zeros(states.shape[1],dtype=int)
        bending_states = []
        for i, (B, w) in enumerate(zip(system["bends"],system["weights"])):
            sl = slice(*system["offsets"][i:i+2])
            local=states[sl]
            curvature = B@local
            moment = stiffness@curvature
            density = 0.5*np.sum(curvature*moment,axis=1)
            case_energy += w@density
            c = np.argmax(density,axis=1)
            aggregation += w@density[np.arange(len(w)),c]
            active += np.bincount(c,minlength=len(active))
            if detail:
                chosen = (c[:,None] == np.arange(states.shape[1])[None,:])
                bending_states.append((B,w,moment,sl,chosen))
                stress = system["patches"][i].gauss_stress@local
                centre = (stress[:,:,0]+stress[:,:,1])/2
                radius = np.hypot((stress[:,:,0]-stress[:,:,1])/2,stress[:,:,2])
                peaks = np.maximum(peaks,np.max(abs(centre)+radius,axis=(0,1)))
        governing = int(np.argmax(case_energy))
        if detail:
            for B,w,moment,sl,chosen in bending_states:
                if self.objective == "envelope":
                    G[sl] = np.einsum("qkd,qkc,qc->dc",B,moment,w[:,None]*chosen)
                else:
                    G[sl,governing] = np.einsum("qkd,qk,q->d",B,moment[:,:,governing],w)
        value = aggregation if self.objective == "envelope" else case_energy[governing]
        return (value/1000, case_energy/1000, None if G is None else (T.T@G)@ALL.T/1000,
                peaks,active,aggregation/1000)

    def evaluate(self, design, gradient=False):
        system = self.assemble(design)
        states,lu,scale,residual = self.solve(system)
        value,energies,G,peaks,active,envelope = self.energy(system,states,detail=True)
        report = dict(design=None if design is None else np.asarray(design).tolist(),
                      objective_Nm=value, envelope_Nm=envelope, maximum_case_Nm=float(max(energies)),
                      case_bending_Nm=energies.tolist(), case_peak_abs_principal_MPa=peaks.tolist(), six_case_bending_Nm=energies[[PATTERNS.index(p) for p in SIX]].tolist(),
                      active_in_envelope=active.tolist(), projected_total_load_N=(system["load_N"]@ALL).tolist(),
                      shell_area_m2=system["area"]/1e6,
                      largest_midsurface_match_error_mm=system["gap"], free_residual=residual,
                      max_transverse_displacement_mm=np.max(abs((system["T"]@states@ALL)[2::3,:]),axis=0).tolist())
        if gradient:
            adjoint = linalg.lu_solve(lu,G*scale[:,None],trans=1,check_finite=False)*scale[:,None]
            self.n_adjoint += G.shape[1]
            derivatives = []
            for j, h in enumerate((1e-4, 1e-4, 1e-4)):
                shift = np.eye(3)[j]*h
                plus, minus = [self.assemble(d) for d in (design+shift,design-shift)]
                direct = self.energy(plus,states)[0]-self.energy(minus,states)[0]
                residuals = (plus["F"]-minus["F"])-(plus["K"]-minus["K"])@states
                derivatives.append((direct+np.sum(adjoint*residuals))/(2*h))
            report["gradient_Nm"] = derivatives
        return report


def cubic_from_parabola():
    t = np.linspace(0,1,201)
    def residual(ab):
        x,z,*_ = profile_values(t, ab)
        f = 1-(L-x)**2/(L-PAD)**2
        return z-H*f
    result = optimize.least_squares(residual,[.4,.35],bounds=([.05,.03],[.95,.68]))
    return np.r_[result.x,PUBLISHED[2]],float(np.max(abs(result.fun)))


def main():
    p = argparse.ArgumentParser(__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--spans",type=int,nargs=2,default=(3,2))
    p.add_argument("--gauge",type=int,default=0)
    p.add_argument("--order",type=int,default=4)
    p.add_argument("--stage",choices=["check","optimize","validate"],default="optimize")
    p.add_argument("--design",type=float,nargs=3)
    p.add_argument("--objective",choices=["case","envelope"],default="case")
    p.add_argument("--free-slope",action="store_true")
    args = p.parse_args()
    m = Model(args.spans,args.order,args.gauge,not args.free_slope,args.objective)
    start,error = cubic_from_parabola()
    report = {"spans_per_patch":args.spans,"quadrature_order":args.order,"case_patterns":PATTERNS,
              "assumptions":{"tie_end_locations_mm":CORNERS.tolist(),
                             "tie_effective_diameter_mm":TIE_DIAMETER,
                             "poisson_ratio":NU,"gauge":args.gauge,"support_normal_rotation_fixed":not args.free_slope,"objective":args.objective},
              "cubic_fit_max_error_to_parabola_mm":error}
    for name, design in (("parabola",None),("starting_cubic",start),("published",PUBLISHED)):
        report[name]=m.evaluate(design,args.stage=="check" and name=="published")
        print(name,report[name]["objective_Nm"],flush=True)
    if args.stage=="check":
        q = np.array([0.6,-0.8,0.])
        h = 3e-4
        direct = (m.evaluate(PUBLISHED+h*q)["objective_Nm"]-m.evaluate(PUBLISHED-h*q)["objective_Nm"])/(2*h)
        adjoint = q@report["published"]["gradient_Nm"]
        report["direction_check"] = {"direction":q.tolist(),"state_resolve":direct,
                                     "adjoint":float(adjoint),"relative_difference":float(abs(adjoint-direct)/max(abs(direct),1e-10))}
        print(report["direction_check"],flush=True)
    if args.stage=="optimize":
        history=[]
        def fun(d):
            r=m.evaluate(d,True)
            history.append(r)
            print("iterate",np.round(d,6).tolist(),r["objective_Nm"],r["gradient_Nm"],flush=True)
            return r["objective_Nm"]/10.,np.asarray(r["gradient_Nm"])/10.
        sol=optimize.minimize(fun,start,method="SLSQP",jac=True,
                              bounds=[(.15,.85),(.07,.62),(0.,1.20)],
                              options={"ftol":1e-7,"maxiter":30})
        report["optimization"]={"success":bool(sol.success),"message":str(sol.message),
                                "iterations":int(sol.nit),"evaluations":int(sol.nfev),
                                "history":history}
        report["iga_optimum"]=m.evaluate(sol.x,True)
    if args.stage=="validate":
        report["iga_optimum"]=m.evaluate(np.asarray(args.design))
    report["solves"]={"assembly":m.n_assembly,"forward_rhs":m.n_state,"adjoint_rhs":m.n_adjoint}
    args.output.write_text(json.dumps(report,indent=2),encoding="utf-8")


if __name__ == "__main__":
    main()
