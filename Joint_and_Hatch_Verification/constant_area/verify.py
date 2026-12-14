"""Section 5.3.3. Directional derivative along a constant-area hatch design path."""
from pathlib import Path
import sys, json, csv, types, ast
from unittest.mock import patch
from threadpoolctl import threadpool_limits
import numpy as np
from scipy import linalg
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
MODEL = ROOT / 'extended_path'
sys.path.insert(0, str(MODEL))
# The shell model requires four dimensions from the separate deck benchmark.
# Read only those literals to avoid loading its external meshing libraries.
names = ('CROSS_DECK', 'DECK_BREADTH', 'OPENING_BREADTH', 'OPENING_LENGTH')
dims = types.ModuleType('fukuda_reference')
for item in ast.parse((MODEL/'fukuda_reference.py').read_text(encoding='utf-8-sig')).body:
    if isinstance(item, ast.Assign) and isinstance(item.targets[0],ast.Name) and item.targets[0].id in names:
        setattr(dims, item.targets[0].id, ast.literal_eval(item.value))
sys.modules[dims.__name__] = dims
import hatch_geometry as h
import hatch_iga as ig

H_COMPLEX = 1e-26
RESPONSES = ("ks_MPa", "reaction_N")
VARIANTS = {
    "complete": (False, False),
    "freeze_stress": (True, False),
    "freeze_traction": (False, True),
    "freeze_both": (True, True),
}


class CommonState:
    def __init__(self, iga, model, ratios):
        self.iga = iga
        self.model = model
        self.ratios = np.array(ratios, dtype=float)
        self.projections = []
        self.original_stress_map = iga.stress_map
        original_project = iga.project

        def capture(*args):
            result = original_project(*args)
            self.projections.append(result[1])
            return result

        with patch.object(iga, "project", side_effect=capture):
            k, stress, self.mode, _, bulk = model.assemble(self.ratios)
        if len(self.projections) != 2:
            raise RuntimeError("Expected separate deck and coaming projections.")
        scale = 1 / np.sqrt(k[:-1, :-1].diagonal())
        factor = linalg.lu_factor(scale[:, None] * k[:-1, :-1] * scale)
        free = -scale * linalg.lu_solve(factor, scale * k[:-1, -1])
        self.u = np.r_[free, 1.]
        self.reaction, reaction_du = model.reaction(bulk, self.u, True)
        self.ks, vm, values, exp = model.response(stress, self.u)
        a, b, shear = values.T
        d_vm = np.c_[a - b / 2, b - a / 2, 3 * shear] / vm[:, None]
        d_ks = d_vm * exp[:, None]
        ks_du = np.zeros_like(self.u)
        for part, op, indices in zip(np.split(d_ks, 3), stress, (model.idd, model.idc, model.idc)):
            ks_du[indices] += np.einsum("qi,qin->n", part, op)
        rhs = np.column_stack((ks_du[:-1], reaction_du[:-1]))
        self.adjoints = scale[:, None] * linalg.lu_solve(factor, scale[:, None] * rhs, trans=1)

    def differentiated_operators(self, ratio, freeze_stress, freeze_traction):
        # Patch the projection only at the point of use. The bulk projection and
        # its energy derivative are evaluated by the original assembly in every arm.
        deck, coaming = self.projections
        frozen_at = {}
        if freeze_stress:
            frozen_at[id(self.model.sample_deck)] = deck
            frozen_at[id(self.model.sample_coam)] = coaming
        if freeze_traction:
            frozen_at[id(self.model.deck_edge)] = deck

        def stress_map(field, projection, *args, **kwargs):
            return self.original_stress_map(field, frozen_at.get(id(field), projection), *args, **kwargs)

        with patch.object(self.iga, "stress_map", side_effect=stress_map):
            # Using the same eigenvector witness gives the full directional
            # Rayleigh derivative, including any change in the flux used here.
            return self.model.assemble(ratio, mode=self.mode)

    def slopes(self, freeze_stress, freeze_traction):
        slopes = []
        for perturbation in (1j * H_COMPLEX) * np.eye(len(self.ratios)):
            k, stress, _, _, bulk = self.differentiated_operators(
                self.ratios + perturbation, freeze_stress, freeze_traction
            )
            explicit = np.array([
                self.model.response(stress, self.u)[0].imag,
                self.model.reaction(bulk, self.u)[0].imag,
            ])
            slopes.append((explicit - self.adjoints.T @ (k.imag @ self.u)[:-1]) / H_COMPLEX)
        return np.column_stack(slopes)


def check():
    x0 = np.array([1., 1., 0., 0.])
    initial_area = h.swept_corner_area(x0)
    def design(t):
        def area_error(b):
            return h.swept_corner_area(np.array([b,1.,t,0.])) - initial_area
        beta = brentq(area_error, 0.9, 1.1, xtol=2e-14)
        return np.array([beta,1.,t,0.])

    # Implicit differentiation of the equality constraint on the corner area.
    grad = np.array([h.swept_corner_area(x0+d).imag / H_COMPLEX
                     for d in (1j*H_COMPLEX)*np.eye(4)])
    dx = np.array([-grad[2]/grad[0],0.,1.,0.])
    np.testing.assert_allclose(dx, (design(1e-5)-design(-1e-5))/2e-5, atol=1e-8, rtol=0)
    model = ig.Analysis(0)
    state = CommonState(ig, model, x0)
    stored = json.loads((ROOT/'hatch_verification'/'projection_derivatives.json').read_text(encoding='utf8'))
    slopes = {}
    for key,flags in VARIANTS.items():
        mat = state.slopes(*flags)
        np.testing.assert_allclose(mat,stored['centres']['reference']['variants'][key],rtol=1e-6,atol=1e-5)
        slopes[key] = float(mat[0] @ dx)
    knots = h.rounded_spans()
    stations = np.unique(np.concatenate([np.linspace(a,b,17) for a,b in zip(knots[:-1],knots[1:])]))[1:-1]
    lo, hi = h.ratio_bounds(200.)
    rows = []
    for step in (4e-4, 2e-4, 1e-4):
        for t in (-step,step):
            x = design(t)
            margins = ig.geometry_margins(x,stations,initial_area,200.)
            metrics = h.fit_metrics(x,200.)
            result = model.solve(x,gradient=False)
            ratio = result['reaction_N']/state.reaction
            if not (lo<x[0]<hi and abs(t)<h.LOCAL_LIMIT and abs(margins[0]) < 1e-10
                    and min(margins)>-1e-10 and ratio>=ig.MIN_FORCE_RATIO
                    and metrics['maximum_seating_line_shift_mm']<=200
                    and metrics['minimum_mid_surface_radius_mm']>=h.MIN_RADIUS
                    and metrics['maximum_signed_curvature_per_mm']<1e-10
                    and metrics['conservative_gap_to_cargo_mm']>=h.MIN_CARGO_GAP):
                raise ValueError('Infeasible perturbation',t)
            rows.append(dict(gamma_x=t,beta_x=x[0],d_beta_x_d_gamma_x_at_zero=dx[0],
                             KS_MPa=result['ks_MPa'],reaction_ratio=ratio,area_error_ratio=margins[0],
                             clearance_bound_mm=metrics['conservative_gap_to_cargo_mm'],
                             min_radius_mm=metrics['minimum_mid_surface_radius_mm'],
                             max_offset_mm=metrics['maximum_seating_line_shift_mm'],
                             relative_residual=result['relative_equilibrium_residual']))
        fd=(rows[-1]['KS_MPa']-rows[-2]['KS_MPa'])/(2*step)
        np.testing.assert_allclose(fd,slopes['complete'],rtol=2.e-6)
        for row in rows[-2:]:
            row.update(central_difference=fd,**slopes)
        print(step,fd,slopes,flush=True)
    output = Path(sys.argv[1]) if len(sys.argv)>1 else Path('constant_area_recomputed.csv')
    with output.open('w',encoding='utf-8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

if __name__=='__main__':
    with threadpool_limits(limits=1):
        check()
