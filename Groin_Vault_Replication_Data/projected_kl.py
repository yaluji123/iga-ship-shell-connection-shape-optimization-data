"""Projected cubic Kirchhoff–Love shell operator for joined material edges.

The bulk uses the directional projected strain spaces and material inner
product of the manuscript's hatch and manufactured-shell operators. Edge
assembly applies the manuscript's skew Nitsche sign and separate calibration
for translational and rotational traces. Units are N, mm, and MPa.
"""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy import linalg
from scipy.interpolate import BSpline


E = 210000.
NU = 0.3
C = E/(1-NU**2)*np.array([[1, NU, 0], [NU, 1, 0], [0, 0, (1-NU)/2]])
DERIVATIVES = ((0,0), (1,0), (0,1), (2,0), (0,2), (1,1))


@dataclass(frozen=True)
class PatchSpec:
    name: str
    thickness: float
    spans: tuple
    chart: object
    pressure: float = 0.
    # (axis, end, (Cartesian components), slope constrained)
    supports: tuple = ()
    bulk_scale: float = 1.
    fixed_components: tuple = ()
    slope_corner_skip: int = 0


@dataclass(frozen=True)
class JointSpec:
    first: int
    side_a: tuple
    second: int
    side_b: tuple
    reverse: bool = False


def dot(a, b):
    return np.einsum("...k,...k->...", a, b)


def norm(a):
    return np.sqrt(dot(a,a))


def unit(a):
    return a/norm(a)[:,None]


def flat_block(basis, vec):
    return (basis[:,:,None]*vec[:,None,:]).reshape(len(basis), -1)


@lru_cache(maxsize=64)
def uniform_knots(spans, degree):
    knots = np.linspace(0.,1.,spans+1)
    return np.r_[np.zeros(degree), knots, np.ones(degree)]


@lru_cache(maxsize=192)
def spline_axis(spans, degree, derivative):
    k = uniform_knots(spans,degree)
    base = BSpline(k,np.eye(spans+degree),degree,extrapolate=True)
    return base if derivative == 0 else base.derivative(derivative)


def tensor(spans, points, degree=(3,3), deriv=(0,0)):
    terms = [spline_axis(n,p,d)(points[:,i]) for i,(n,p,d)
             in enumerate(zip(spans,degree,deriv))]
    return (terms[0][:,:,None]*terms[1][:,None,:]).reshape(len(points),-1)


def quadrature(breaks, order):
    q, w = np.polynomial.legendre.leggauss(order)
    left = breaks[:-1]
    right = breaks[1:]
    x = ((left+right)[:,None]+(right-left)[:,None]*q)/2
    a = (right-left)[:,None]*w/2
    return x.ravel(), a.ravel()


def grid(xs, ys):
    return np.column_stack((np.repeat(xs,len(ys)), np.tile(ys,len(xs))))


def gram(left, right, d, weights):
    a = left.reshape(-1,left.shape[-1])
    b = np.einsum("ij,qjk->qik",d,right,optimize=True)
    return a.T@(weights[:,None,None]*b).reshape(-1,right.shape[-1])


def low_strains(spans, points):
    blocks = [tensor(spans,points,p) for p in ((2,3),(3,2),(2,2))]
    ranges = np.cumsum([0,*(b.shape[1] for b in blocks)])
    phi = np.zeros((len(points),3,ranges[-1]))
    for i,b in enumerate(blocks):
        phi[:,i,ranges[i]:ranges[i+1]] = b
    return phi


def physical_ops(chart, design, spans, uv):
    """Use material-frame strain components and physical compatible curvature."""
    x, xa, xb, xaa, xab, xbb = chart(uv, design)
    jac = norm(np.cross(xa,xb))
    n = np.cross(xa,xb)/jac[:,None]
    basis = np.stack((xa,xb),axis=1)
    dual = np.stack((np.cross(xb,n),np.cross(n,xa)),axis=1)/jac[:,None,None]
    e1 = unit(xa)
    e2 = np.cross(n,e1)
    frame = np.stack((e1,e2),axis=1)
    map_ = np.einsum("qki,qli->qkl",frame,dual)
    a,b = map_[:,0,0],map_[:,0,1]
    c,d = map_[:,1,0],map_[:,1,1]
    convert = np.stack((a*a,b*b,a*b,c*c,d*d,c*d,2*a*c,2*b*d,a*d+b*c),axis=1)
    convert = convert.reshape(-1,3,3)
    derivatives = {dv:tensor(spans,uv,deriv=dv) for dv in DERIVATIVES}
    dx,dy = derivatives[1,0], derivatives[0,1]
    eps = np.stack((flat_block(dx,xa),flat_block(dy,xb),
                    flat_block(dx,xb)+flat_block(dy,xa)),axis=1)
    kap = []
    for second, ls in ((xaa,(2,0)),(xbb,(0,2)),(xab,(1,1))):
        shear = 2 if ls == (1,1) else 1
        compatible = derivatives[ls]-dot(dual[:,0],second)[:,None]*dx
        compatible -= dot(dual[:,1],second)[:,None]*dy
        kap.append(shear*flat_block(compatible,n))
    return (x, basis, dual, frame, map_, jac,n, derivatives,
            convert@eps,convert@np.stack(kap,axis=1), np.stack((xaa,xab,xbb),axis=1))


class Patch:
    relative_cutoff=float(os.environ.get("VAULT_CALIBRATION_CUTOFF","1e-13"))
    def __init__(self,spec,design,order,sample_count):
        self.spec, self.design, self.spans = spec,design,spec.spans
        self.t = spec.thickness
        self.bulk_scale = spec.bulk_scale
        x,wx = quadrature(np.linspace(0,1,spec.spans[0]+1),order)
        y,wy = quadrature(np.linspace(0,1,spec.spans[1]+1),order)
        uv = grid(x,y)
        w = np.outer(wx,wy).ravel()
        xyz,_,_,_,_,J,n,N,Bm,Bb,_ = self.geometry(uv)
        phi = low_strains(self.spans,uv)
        M = gram(phi,phi,C,w*J*self.t)
        G = gram(phi,Bm,C,w*J*self.t)
        self.min_jac = float(np.min(J))
        D = 1/np.sqrt(np.diag(M))
        self.fit = D[:,None]*linalg.solve(
            D[:,None]*M*D[None,:], D[:,None]*G, assume_a="pos",check_finite=False)
        self.bulk = G.T@self.fit+gram(Bb,Bb,C,w*J*self.t**3/12)
        self.bulk = self.bulk_scale*(self.bulk+self.bulk.T)/2
        self.force = spec.pressure*flat_block(N[0,0],n).T@(w*J)
        self.dofs = self.bulk.shape[0]
        self.gauss_uv = uv
        self.gauss_xyz = xyz
        self.gauss_stress = self.section_stress(phi@self.fit,Bb)
        knots = [np.linspace(0,1,s*sample_count+1) for s in self.spans]
        self.uv = grid(*knots)
        self.xyz, self.responses = self.stress_rows(self.uv)
        self.reduction,self.slope_constraints,self.translation_space = self.boundary_reduction()
        self.spectral = None

    def boundary_reduction(self):
        n1,n2 = np.array(self.spans)+3
        indexes = np.arange(self.dofs).reshape(n1,n2,3)
        free = np.ones(self.dofs,dtype=bool)
        slope_sides = []
        for axis,end,components,slope in self.spec.supports:
            oriented = indexes if axis == 0 else indexes.transpose(1,0,2)
            edge = 0 if end == 0 else len(oriented)-1
            free[oriented[edge][:,components]] = False
            if slope:
                slope_sides.append((axis,end))
        free[indexes[:,:,self.spec.fixed_components]] = False
        allowed = np.flatnonzero(free)

        def slope_rows(design):
            rows = []
            for axis,end in slope_sides:
                b = 1-axis
                knots = uniform_knots(self.spans[b],3)
                t = np.array([np.mean(knots[i+1:i+4]) for i in range(self.spans[b]+3)])
                if axis == 1 and self.spec.slope_corner_skip:
                    skip = self.spec.slope_corner_skip
                    t = t[skip:-skip]
                uv = np.empty((len(t),2)); uv[:,axis],uv[:,b] = end,t
                x,basis,dual,frame,mp,J,n,N,Bm,Bb,dd = physical_ops(self.spec.chart,design,self.spans,uv)
                mu = unit(dual[:,axis])
                deriv = N[1,0]*dot(dual[:,0],mu)[:,None]+N[0,1]*dot(dual[:,1],mu)[:,None]
                rows.append(flat_block(deriv,n))
            M = np.vstack(rows) if rows else np.empty((0,self.dofs))
            scale = norm(M[:,allowed])
            return M/np.where(scale>1e-12,scale,1.)[:,None]

        c = slope_rows(self.design)
        T = np.zeros((self.dofs,len(allowed)))
        T[allowed,np.arange(len(allowed))] = 1.
        local = c[:,allowed]
        null = linalg.null_space(local,rcond=1e-10) if len(local) else np.eye(len(allowed))
        return T@null,c,T

    def stress_rows(self, uv):
        xyz,_,_,_,_,_,_,_,_,kappa,_ = self.geometry(uv)
        ep = low_strains(self.spans,uv)@self.fit
        return xyz,self.section_stress(ep,kappa)

    def section_stress(self, ep, kappa):
        return np.einsum("ki,qmij->qmkj",C,np.stack((ep-self.t/2*kappa,ep+self.t/2*kappa),axis=1),optimize=True)

    def geometry(self, uv):
        return physical_ops(self.spec.chart,self.design,self.spans,uv)

    def edge_wave(self, uv, axis, side, orientation=1):
        x, basis, dual, frame,mapping,J,n,N,_,Bb,second = self.geometry(uv)
        b = 1-axis
        tangent = orientation*unit(basis[:,b])
        lateral = np.cross(tangent,n)
        scale = np.stack((dot(dual[:,0],lateral),dot(dual[:,1],lateral)),axis=1)
        rotation = -flat_block(N[1,0]*scale[:,0,None]+N[0,1]*scale[:,1,None],n)
        displacement = np.stack([flat_block(N[0,0],a)
                                 for a in np.broadcast_to(np.eye(3)[:,None,:],(3,len(uv),3))],axis=1)
        db = np.einsum("ij,qjd->qid",C,Bb,optimize=True)*(self.t**3/12)
        md = np.zeros((len(uv),2,2,self.dofs))
        md[:,0,0],md[:,1,1],md[:,0,1],md[:,1,0] = db[:,0],db[:,1],db[:,2],db[:,2]
        q = np.einsum("qki,qkld,qlj->qijd",mapping,md,mapping,optimize=True)
        H = J[:,None,None,None,None]*q[:,:,:,None,:]*n[:,None,None,:,None]
        gamma = np.einsum("qij,qkj->qik",dual,second,optimize=True)
        Christoffel_work = -(H[:,0,0]*gamma[:,axis,0,None,None]
            +2*H[:,0,1]*gamma[:,axis,1,None,None]+H[:,1,1]*gamma[:,axis,2,None,None])
        sign = 1 if side == 1 else -1
        twisting = sign*(H[:,axis,b]-H[:,axis,axis]*(
            scale[:,b]/scale[:,axis])[:,None,None])
        moment = -sign*J[:,None]*q[:,axis,axis]/scale[:,axis,None]
        return x, basis, mapping,J,displacement, rotation, H, Christoffel_work, twisting, moment

    def trace(self, q, axis, side, orientation=1, endpoints=False):
        b = 1-axis
        uv = np.empty((len(q),2))
        uv[:,axis],uv[:,b] = side,q
        x,basis,mp,J,disp,rot,H,S,twist,moment = self.edge_wave(uv,axis,side,orientation)
        trace = np.concatenate((disp,rot[:,None]),axis=1)
        edge_j = norm(basis[:,b])
        if endpoints:
            return trace,orientation*twist*self.bulk_scale,x,edge_j
        steps = [2e-4/(self.spans[i]+1) for i in (0,1)]
        flux = S.copy()
        twist_derivative = None
        for i,step in enumerate(steps):
            shift = np.zeros(2); shift[i]=step
            samples = [self.edge_wave(uv+k*shift,axis,side,orientation) for k in (-2,-1,1,2)]
            flux -= (samples[0][6][:,i,axis]-8*samples[1][6][:,i,axis]
                     +8*samples[2][6][:,i,axis]-samples[3][6][:,i,axis])/(12*step)
            if i == b:
                twist_derivative = (samples[0][8]-8*samples[1][8]+8*samples[2][8]-samples[3][8])/(12*step)
        sign = 1 if side == 1 else -1
        ep = low_strains(self.spans,uv)@self.fit
        hm = self.t*np.einsum("ij,qjd->qid",C,ep,optimize=True)
        t_m = np.zeros((len(uv),2,2,self.dofs))
        t_m[:,0,0],t_m[:,1,1],t_m[:,0,1],t_m[:,1,0] = hm[:,0],hm[:,1],hm[:,2],hm[:,2]
        resultant = np.einsum("qk,qkld,qli->qid",mp[:,:,axis],t_m,mp,optimize=True)
        force = sign*(flux+J[:,None,None]*np.einsum("qid,qic->qcd",resultant,basis,optimize=True))
        force -= twist_derivative
        V = np.concatenate((force,moment[:,None]),axis=1)/edge_j[:,None,None]
        return trace,V*self.bulk_scale,x,edge_j

    def spectral_bound(self,flux,weights):
        if self.spectral is None:
            s = 1/np.sqrt(np.diag(self.bulk))
            val,vec = linalg.eigh(s[:,None]*self.bulk*s[None,:],check_finite=False)
            eligible = val>val[-1]*self.relative_cutoff
            self.spectral_status = dict(size=len(val),rank=int(eligible.sum()),
                min_scaled_eigenvalue=float(val[0]),smallest_kept_relative=float(val[eligible][0]/val[-1]),
                minimum_J_mm2=self.min_jac)
            transform = s[:,None]*vec
            self.spectral = (transform[:,~eligible],
                             transform[:,eligible]/np.sqrt(val[eligible]))
        nullspace, transform = self.spectral
        f = (flux*np.sqrt(weights)[:,None,None]).reshape(-1,self.dofs)
        magnitude = linalg.norm(f@nullspace)/max(linalg.norm(f/np.sqrt(np.diag(self.bulk))[None,:]),1.e-30)
        scaled = f@transform
        if len(scaled) <= self.dofs:
            cov = scaled@scaled.T
        else:
            cov = scaled.T@scaled
        eig = linalg.eigh(cov,subset_by_index=[len(cov)-2,len(cov)-1],eigvals_only=True,check_finite=False)
        return float(eig[-1]),float(1-eig[-2]/eig[-1]),float(magnitude)


class Assembly:
    # In the legacy check, each endpoint is weighted by the average segment length.
    # The default is the actual length of the parent segment (two entries per segment).
    endpoint_rule = "segment"
    # Only the rotation penalty on folded (v=1) groins uses a projected jump.
    # Set to None for the unprojected control. The smooth median is unchanged.
    groin_rotation_degree = 2
    def __init__(self,patches,joints,design,order=5,sample_count=2):
        self.patches = [Patch(spec,design,order,sample_count) for spec in patches]
        self.offsets = np.cumsum([0,*(p.dofs for p in self.patches)])
        self.T = linalg.block_diag(*[p.reduction for p in self.patches]).astype(float)
        self.C = linalg.block_diag(*[p.slope_constraints for p in self.patches])
        self.Q = linalg.block_diag(*[p.translation_space for p in self.patches])
        self.K = linalg.block_diag(*[p.bulk for p in self.patches])
        self.F = np.concatenate([p.force for p in self.patches])
        self.diagnostics = []
        for joint in joints:
            self.add_joint(joint)

    def indexes(self,i):
        return np.arange(self.offsets[i],self.offsets[i+1])

    def add_joint(self,joint):
        ids = (joint.first,joint.second)
        patch = [self.patches[i] for i in ids]
        sides = (joint.side_a,joint.side_b)
        reverse = -1 if joint.reverse else 1
        breaks = np.unique(np.round(np.r_[
            np.linspace(0,1,patch[0].spans[1-sides[0][0]]+1),
            np.linspace(0,1,patch[1].spans[1-sides[1][0]]+1)],12))
        p,w = quadrature(breaks,5)
        uv = (p, p if reverse == 1 else 1-p)
        tr = [part.trace(q,*side,orient) for part,q,side,orient
              in zip(patch,uv,sides,(1,reverse))]
        error = norm(tr[0][2]-tr[1][2]).max()
        if error > 1e-7:
            raise ValueError(f"Joint physical mismatch {error:g} mm")
        weights = w*tr[0][3]
        edge_length = weights.sum()
        # Whole-chain endpoint terms and both traces at explicit geometric
        # span splits. The interior one-sided weights give the correct
        # distributional force if there is a jump in twisting work.
        endpoint_q = np.column_stack((breaks[:-1],breaks[1:])).ravel()
        endpoint_sign = np.tile([-1.,1.],len(breaks)-1)
        offsets = np.tile([1.,-1.],len(breaks)-1)*1e-10
        endpoint_q += offsets
        q_end = (endpoint_q, endpoint_q if reverse == 1 else 1-endpoint_q)
        endpoint = [part.trace(q,*side,orient,endpoints=True) for part,q,side,orient
                    in zip(patch,q_end,sides,(1,reverse))]
        assert self.endpoint_rule in ("segment","mean")
        lengths=weights.reshape(len(breaks)-1,5).sum(axis=1)
        end_w = (np.repeat(lengths,2) if self.endpoint_rule == "segment" else
                 np.full(len(endpoint_q),edge_length/(len(breaks)-1)))
        assert np.all(end_w>0) and abs(0.5*end_w.sum()-edge_length)<1.e-9
        all_weights = np.r_[weights,end_w]
        n = [np.concatenate([t[0],e[0]],axis=0) for t,e in zip(tr,endpoint)]
        flux = [np.concatenate([t[1],np.concatenate([
            e[1]*endpoint_sign[:,None,None]/end_w[:,None,None],
            np.zeros((len(endpoint_q),1,part.dofs))],axis=1)],axis=0)
            for t,e,part in zip(tr,endpoint,patch)]
        combined = np.zeros((sum(x.dofs for x in patch),)*2)
        calibrations = []
        for group in (slice(0,3),slice(3,4)):
            spectral = [part.spectral_bound(f[:,group],all_weights)
                        for part,f in zip(patch,flux)]
            d = np.array([x[0] for x in spectral])
            eta = 9*d.prod()/sum(d)
            gamma = d[::-1]/sum(d)
            J = np.concatenate([n[0][:,group],-n[1][:,group]],axis=2)
            V = np.concatenate([gamma[0]*flux[0][:,group],-gamma[1]*flux[1][:,group]],axis=2)
            measure = np.sqrt(all_weights)[:,None,None]
            A = (J*measure).reshape(-1,combined.shape[0])
            B = (V*measure).reshape(-1,combined.shape[0])
            H = A.T@B
            if group.start==3 and joint.side_a==(1,1) and self.groin_rotation_degree is not None:
                # Orthogonal projection in the discrete physical line and endpoint norm.
                # Use the common parameter, including its one-sided endpoint samples.
                assert np.allclose(breaks,np.linspace(0.,1.,len(breaks)),rtol=0,atol=2.e-12)
                phi = spline_axis(len(breaks)-1,self.groin_rotation_degree,0)(np.r_[p,endpoint_q])
                Q, R = np.linalg.qr(np.sqrt(all_weights)[:,None]*phi, mode='reduced')
                if np.min(abs(np.diag(R))) < 1.e-12*np.max(abs(np.diag(R))):
                    raise ValueError("Rank-deficient rotation trace")
                A=Q.T@A
            combined += eta*A.T@A-H+H.T
            calibrations.append(dict(bound=d.tolist(),gamma=gamma.tolist(),
                                     eta=eta,spectral_gap=[r[1] for r in spectral],
                                     rigid_trace_rel=[r[2] for r in spectral]))
        which = np.r_[self.indexes(ids[0]),self.indexes(ids[1])]
        self.K[np.ix_(which,which)] += combined
        if not hasattr(self,"trace_rows"):
            self.trace_rows=[]
        self.trace_rows.append((which,np.concatenate((tr[0][0],-tr[1][0]),axis=2),weights))
        self.diagnostics.append(dict(patches=list(ids), join_gap_mm=float(error),length_mm=float(edge_length),
                                     lengths_mm=lengths.tolist(), weights_mm=end_w[::2].tolist(),
                                     calibrations=calibrations))
        self.edge_trace = (tr[0][0],tr[1][0],weights,which)

    def solve(self):
        k = self.T.T@self.K@self.T
        f = self.T.T@self.F
        denom = np.sqrt(np.diag(k))
        lu = linalg.lu_factor(k/denom[:,None]/denom[None,:],check_finite=False)
        u = self.T@(linalg.lu_solve(lu,f/denom,check_finite=False)/denom)
        r = self.K@u-self.F
        residual = linalg.norm(self.T.T@r)/linalg.norm(f)
        if not np.isfinite(residual) or residual > 5e-9:
            raise ValueError(f"Invalid free equilibrium residual {residual:g}")
        return u, r, lu, denom


def vm(stress):
    a,b,c = np.moveaxis(stress,-1,0)
    return np.sqrt(a*a+b*b-a*b+3*c*c)


def vm_gradient(stress):
    a,b,c = stress
    return np.array([a-.5*b,b-.5*a,3*c])/vm(stress)
