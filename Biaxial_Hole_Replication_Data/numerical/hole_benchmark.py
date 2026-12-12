"""Biaxially loaded, area-preserving hole in a plane-strain square plate.

Numerical baseline: Bandara, Rüberg and Cirak (2016), §5.1.2.
The projected strain operator is the in-plane specialization of the
manuscript's cubic shell membrane operator. There is no bending, plate
coupling or change in external loading as the cavity evolves.
"""

import argparse
from dataclasses import dataclass
from functools import lru_cache
import json
import os
from pathlib import Path

for env_var in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[env_var] = "1"

import numpy as np
from scipy import optimize, sparse
from scipy.interpolate import BSpline
from scipy.sparse.linalg import splu


@lru_cache(maxsize=40)
def spline_axis(spans, degree):
    breaks = np.linspace(0., 1., spans + 1)
    knots = np.r_[np.zeros(degree), breaks, np.ones(degree)]
    n = len(knots)-degree-1
    return BSpline(knots, np.eye(n), degree)


def span_quadrature(spans, order):
    x, w = np.polynomial.legendre.leggauss(order)
    centres = (np.arange(spans) + .5) / spans
    q = (centres[:, None] + .5 * x / spans).ravel()
    weights = np.tile(w / (2 * spans), spans)
    return q, weights


def basis(spans, params, degrees=(3, 3), derivatives=(0, 0)):
    rows = [
        sparse.csr_matrix(spline_axis(n, p)(q, nu=d))
        for n, q, p, d in zip(spans, params, degrees, derivatives)
    ]
    return sparse.kron(*rows, format="csr")


def angle_grid(params, angle_band):
    rr, tt = np.meshgrid(*params, indexing="ij")
    return rr.ravel(), (tt.ravel()+angle_band) * (np.pi/4)


@lru_cache(maxsize=1)
def area_rule():
    p, w = np.polynomial.legendre.leggauss(128)
    return (p+1.)*np.pi/4, w*np.pi/4


def hole(angles, coefficients, ellipse_ratio=None):
    if ellipse_ratio is not None:
        a, b = .5*np.sqrt(ellipse_ratio), .5/np.sqrt(ellipse_ratio)
        x, y = np.cos(angles)**2 / a**2, np.sin(angles)**2 / b**2
        inverse_radius_squared = x+y
        r = 1/np.sqrt(inverse_radius_squared)
        derivative = -r**3 * np.cos(angles) * np.sin(angles) * (1/b**2-1/a**2)
        return r, derivative

    mode = 2*np.arange(1, len(coefficients)+1)
    qa, qw = area_rule()
    norm = np.sqrt((2/np.pi) * (qw @ np.exp(2*(np.cos(qa[:, None]*mode) @ coefficients))))
    r = .5*np.exp(np.cos(angles[:, None]*mode) @ coefficients)/norm
    dr = -r * ((np.sin(angles[:, None]*mode) * mode) @ coefficients)
    return r, dr


@dataclass
class State:
    coefficients: np.ndarray
    auxiliary: np.ndarray
    displacement: np.ndarray
    compliance: float
    residual: float
    gradient: np.ndarray | None = None


class QuarterPlate:
    """Two angular charts with a common displacement row on the diagonal ray."""

    def __init__(self, length, alpha, spans, nmode=5, order=5):
        self.length, self.alpha, self.spans = float(length), float(alpha), tuple(spans)
        self.nmode = nmode
        self.e, self.nu = 100., .4
        self.stiffness = self.e / ((1+self.nu)*(1-2*self.nu)) * np.array(
            [[1-self.nu, self.nu, 0.], [self.nu, 1-self.nu, 0.],
             [0., 0., (1-2*self.nu)/2]]
        )
        nr, nt = np.array(spans)+3
        global_nodes = np.arange(nr * (2*nt-1)).reshape(nr, 2*nt-1)
        n0 = global_nodes.size
        ids = [global_nodes[:, :nt].ravel(), global_nodes[:, nt-1:].ravel()]
        self.local_to_global = [np.r_[v, v+n0] for v in ids]
        self.ndof = 2*n0
        self.free = np.ones(self.ndof, dtype=bool)
        self.free[global_nodes[:, 0]+n0] = False    # y=0: vertical displacement vanishes
        self.free[global_nodes[:, -1]] = False     # x=0: horizontal displacement vanishes
        self.free = self.free.nonzero()[0]

        nodes, weights = zip(*(span_quadrature(n, order) for n in spans))
        self.gauss_weights = np.outer(*weights).ravel()
        self.mesh_params = [angle_grid(nodes, i) for i in range(2)]
        self.ns = basis(spans, nodes, derivatives=(1, 0))
        self.nt = basis(spans, nodes, derivatives=(0, 1))
        self.project = [basis(spans, nodes, degrees=p) for p in [(2, 3), (3, 2), (2, 2)]]
        self.mode_sizes = [p.shape[1] for p in self.project]
        self.naux = 2*sum(self.mode_sizes)
        self.force = self.traction_force(order)
        self.cache = {}
        self.state_solves = 0
        self.operator_derivative_evaluations = 0

    def traction_force(self, order):
        force = np.zeros(self.ndof)
        q, w = span_quadrature(self.spans[1], order)
        N = basis(self.spans, (np.array([1.]), q))
        nloc = N.shape[1]
        angle_base = q*np.pi/4
        jac_x_face = (self.length/2)*(np.pi/4)/np.cos(angle_base)**2
        jac_y_face = (self.length/2)*(np.pi/4)/np.sin(angle_base+np.pi/4)**2
        force[self.local_to_global[0][:nloc]] += self.alpha*(N.T @ (w*jac_x_face))
        force[self.local_to_global[1][nloc:]] += N.T @ (w*jac_y_face)
        assert np.allclose([force[:self.ndof//2].sum(), force[self.ndof//2:].sum()],
                           np.array([self.alpha, 1.])*self.length/2)
        return force

    def geometry(self, radial_coordinate, angles, band, coefficients, ellipse_ratio=None):
        inner, inner_theta = hole(angles, coefficients, ellipse_ratio)
        c, s = np.cos(angles), np.sin(angles)
        if band == 0:
            outer = (self.length/2)/c
            outer_theta = outer*s/c
        else:
            outer = (self.length/2)/s
            outer_theta = -outer*c/s
        stretch = np.log(self.length)
        blending = np.expm1(stretch*radial_coordinate)/np.expm1(stretch)
        blending_prime = (stretch/np.expm1(stretch))*np.exp(stretch*radial_coordinate)
        radius = inner+blending*(outer-inner)
        rs = blending_prime*(outer-inner)
        rt = (inner_theta+blending*(outer_theta-inner_theta))*(np.pi/4)
        return radius, rs, rt, c, s

    def strain_and_measure(self, band, coefficients, ellipse_ratio=None):
        u, theta = self.mesh_params[band]
        rad, rs, rt, c, s = self.geometry(u, theta, band, coefficients, ellipse_ratio)
        angle_scale = rad*(np.pi/4)
        ds = self.ns.multiply((1/rs)[:, None])
        dt = ((self.nt-self.ns.multiply((rt/rs)[:, None])).multiply((1/angle_scale)[:, None]))
        rr = sparse.hstack([ds.multiply(c[:, None]), ds.multiply(s[:, None])], format="csr")
        tt = sparse.hstack([dt.multiply(-s[:, None]), dt.multiply(c[:, None])], format="csr")
        rt = sparse.hstack([dt.multiply(c[:, None])-ds.multiply(s[:, None]),
                            dt.multiply(s[:, None])+ds.multiply(c[:, None])], format="csr")
        measure = self.gauss_weights*rs*angle_scale
        return (rr, tt, rt), measure

    def energy_operators(self, band, coefficients, ellipse_ratio):
        B, weights = self.strain_and_measure(band, coefficients, ellipse_ratio)
        if not np.all(weights > 0):
            raise ValueError("Cavity leaves the square or turns over")
        WP = [P.multiply(weights[:, None]) for P in self.project]
        C = self.stiffness
        M = sparse.bmat([
            [P.T @ (C[i,j]*WP[j]) if C[i,j] else None for j in range(3)]
            for i, P in enumerate(self.project)
        ], format="csc")
        G = sparse.vstack([
            W_i.T @ sum((C[i,j]*B[j] for j in range(3) if C[i,j]), start=sparse.csr_matrix(B[0].shape))
            for i, W_i in enumerate(WP)
        ], format="coo")
        return M, sparse.coo_matrix(
            (G.data, (G.row, self.local_to_global[band][G.col])),
            shape=(G.shape[0], self.ndof)
        ).tocsr()

    def state(self, coefficients, ellipse_ratio=None):
        k = (tuple(coefficients), ellipse_ratio)
        if k in self.cache:
            return self.cache[k]
        subs = [self.energy_operators(i, coefficients, ellipse_ratio) for i in range(2)]
        M = sparse.block_diag([x[0] for x in subs], format="csc")
        G = sparse.vstack([x[1] for x in subs], format="csr")[:, self.free]
        A = sparse.bmat([[M, -G], [G.T, None]], format="csc")
        f = self.force[self.free]
        b = np.r_[np.zeros(self.naux), f]
        z = splu(A).solve(b)
        residual = np.linalg.norm(A@z-b)/np.linalg.norm(b)
        if not np.isfinite(residual) or residual > 1e-8:
            raise RuntimeError(f"Failed linear equilibrium: {residual:g}")
        u = np.zeros(self.ndof)
        u[self.free] = z[self.naux:]
        compliance = float(u@self.force*4)
        self.state_solves += 1
        st = State(np.array(coefficients), z[:self.naux], u, compliance, residual)
        self.cache[k] = st
        return st

    def adjoint(self, coefficients):
        state = self.state(coefficients)
        if state.gradient is not None:
            return state.gradient
        gradient = np.zeros(self.nmode)
        perturbation = 1e-27
        # Fixed traction: dC=-u^T K' u. The in-plane stiffness
        # K=G^T M^{-1}G is the condensed projected membrane operator.
        # For a fixed primal displacement and its projection v,
        # u^T K' u = 2 v^T G' u - v^T M' v.
        for k in range(self.nmode):
            trial = coefficients.astype(complex)
            trial[k] += perturbation*1j
            for band in range(2):
                B, weights = self.strain_and_measure(band, trial)
                i0 = band*sum(self.mode_sizes)
                i1 = i0+sum(self.mode_sizes)
                v_blocks = np.split(state.auxiliary[i0:i1], np.cumsum(self.mode_sizes)[:-1])
                p = np.column_stack([P @ q for P, q in zip(self.project, v_blocks)])
                u = state.displacement[self.local_to_global[band]]
                b_u = np.column_stack([B_j @ u for B_j in B])
                scalar = np.sum(weights*np.einsum("qi,ij,qj->q", p, self.stiffness, 2*b_u-p))
                gradient[k] -= 4*scalar.imag/perturbation
                self.operator_derivative_evaluations += 1
        state.gradient = gradient
        return gradient

    def contour(self, coefficients, ellipse_ratio=None):
        th = np.linspace(0., np.pi/2, 401)
        r, _ = hole(th, coefficients, ellipse_ratio)
        x, y = r*np.cos(th), r*np.sin(th)
        p,w = area_rule()
        rho, _ = hole(p, coefficients, ellipse_ratio)
        return {
            "parameters": coefficients.tolist(), "r_x": float(x[0]), "r_y": float(y[-1]),
            "axis_ratio_x_over_y": float(x[0]/y[-1]), "area": float(2*w@(rho*rho)),
            "theta_rad": th.tolist(), "x": x.tolist(), "y": y.tolist()
        }

    def boundary_stress(self, coefficients, ellipse_ratio=None):
        th = []; stress = []
        for band in (0,1):
            t = np.linspace(0,1,201)
            angle = (t+band)*np.pi/4
            angle_drop = slice(None) if band == 0 else slice(1,None)
            # At the inner boundary the direction e_theta is tangent only
            # when the radius is angularly constant. Use the true tangent.
            v = self.state(coefficients, ellipse_ratio).auxiliary
            i0 = band*sum(self.mode_sizes);i1=i0+sum(self.mode_sizes)
            q = np.split(v[i0:i1],np.cumsum(self.mode_sizes)[:-1])
            data = np.column_stack([basis(self.spans,(np.array([0.]),t),p)@v_i
                                      for p,v_i in zip([(2,3),(3,2),(2,2)],q)])
            sigma = data@self.stiffness.T
            rad, dr = hole(angle, coefficients, ellipse_ratio)
            a, b = dr/np.hypot(rad,dr), rad/np.hypot(rad,dr)
            hoop = a*a*sigma[:,0]+b*b*sigma[:,1]+2*a*b*sigma[:,2]
            normal = b*b*sigma[:,0]+a*a*sigma[:,1]-2*a*b*sigma[:,2]
            th.extend(angle[angle_drop])
            stress.extend(np.column_stack([hoop,normal])[angle_drop])
        h=np.array(stress)
        return dict(theta_rad=np.array(th).tolist(), tangent=h[:,0].tolist(),normal=h[:,1].tolist(),
                    peak_tangent=float(h[:,0].max()),
                    min_tangent=float(h[:,0].min()))


def gradient_check(model, p):
    adj = model.adjoint(p)
    results = []
    for h in [.0001,.00002,.000004]:
        trial = np.eye(model.nmode)*h
        vals = [(model.state(p+e).compliance-model.state(p-e).compliance)/(2*h) for e in trial]
        err = np.linalg.norm(np.array(vals)-adj)
        results.append({"step": h, "adjoint": adj.tolist(), "finite_difference": vals,
                        "absolute_error": err, "relative_error": err/max(1e-6,np.linalg.norm(adj))})
    return results


def optimize_hole(length, alpha, spans, nmode, warm=None, ftol=4e-15):
    model = QuarterPlate(length, alpha, spans, nmode)
    p0=np.zeros(nmode)
    start = model.state(p0)
    # Coefficients of the log-radial graph are bounded for mesh validity.
    # Full hole area is imposed through the exact scale integral.
    bound=np.array([.65]+[.18]*(nmode-1))
    calls = []
    search = optimize.minimize(
        lambda p: model.state(p).compliance/start.compliance,
        p0 if warm is None else np.array(warm), method="SLSQP",
        jac=lambda p: model.adjoint(p)/start.compliance,
        bounds=optimize.Bounds(-bound,bound),
        callback=lambda p: calls.append({"design": p.tolist(), "compliance": model.state(p).compliance}),
        options=dict(maxiter=150,ftol=ftol)
    )
    p = search.x
    terminal=model.state(p)
    p_checks={"circle":p0,"intermediate":.5*p,"terminal":p}
    audits={n:gradient_check(model,q) for n,q in p_checks.items()}
    ellipse=model.state(p0, alpha)
    rb = model.contour(p)
    rb["boundary_stress"] = model.boundary_stress(p)
    rb["ellipse_boundary_stress"] = model.boundary_stress(p0,alpha)
    rb["initial_boundary_stress"] = model.boundary_stress(p0)
    direction=model.adjoint(p)/start.compliance
    status=bool(search.success and np.linalg.norm(direction, np.inf)<1e-6)
    return {
        "length_over_diameter": length,"biaxial_stress_ratio":alpha,
        "radial_angular_spans_per_chart": list(spans),"fourier_modes":nmode,
        "primal_unknowns":len(model.free),"traction_integral_quarter_plate":model.force.reshape(2,-1).sum(axis=1).tolist(),
        "start_from_circle":warm is None,"initial_design":p0.tolist() if warm is None else list(warm),
        "solver_converged":status,"optimizer_success":bool(search.success),"message":search.message,
        "iterations":int(search.nit),"objective_forward_evals":int(search.nfev),
        "optimizer_ftol":ftol,
        "equilibrium_solves_including_validation":model.state_solves,
        "gradient_at_terminal_normalized":direction.tolist(),
        "terminal_residual":terminal.residual,"initial_compliance":start.compliance,
        "final_compliance":terminal.compliance,"analytic_ellipse_compliance_on_same_grid":ellipse.compliance,
        "compliance_ratio":terminal.compliance/start.compliance,
        "analytic_ellipse_compliance_ratio_on_same_grid":ellipse.compliance/start.compliance,
        "terminal_shape":rb,"gradient_checks":audits,"iterates":calls
    }


def main():
    p=argparse.ArgumentParser()
    p.add_argument("out",type=Path)
    p.add_argument("--length",type=float,default=4.)
    p.add_argument("--alpha",type=float,default=.5)
    p.add_argument("--spans",type=int,nargs=2,default=(10,8))
    p.add_argument("--nmode",type=int,default=5)
    p.add_argument("--ftol",type=float,default=4e-15)
    args=p.parse_args()
    record=optimize_hole(args.length,args.alpha,args.spans,args.nmode,ftol=args.ftol)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(record,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print("converged:",record["solver_converged"],"ratio:",record["terminal_shape"]["axis_ratio_x_over_y"],
          "cost:",record["compliance_ratio"],"same-grid analytic ellipse:",
          record["analytic_ellipse_compliance_ratio_on_same_grid"],flush=True)


if __name__=="__main__":
    main()
