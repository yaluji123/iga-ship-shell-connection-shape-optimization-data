"""Non-matching curved shell pair. Lengths in mm and forces in N.
Joint and attachment geometry ahead of the structural solve is determined
by the trace equations, not by a computed surface intersection.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name]='1'
import joint_kl as kl
import numpy as np
from pathlib import Path
import json, argparse
from scipy import linalg, optimize
from scipy.special import logsumexp
from functools import lru_cache
L=600.
T=8.
LOAD=0.45
ANCHOR=1/3
LEVELS=[((4,3),(5,5)),((6,5),(8,8)),((8,7),(11,11))]
Q=np.linspace(.1,.9,17)
V=.1
RHO=.5
def bern(q,derivative=0):return kl.spline_axis(1,3,derivative)(np.array(q))
# Tensor product control arrays use the q index first.
def trace(v):return np.kron(np.eye(4),bern([v]))
def extension(side, mode="minimum"):
    c=trace(0.)
    fixed=np.vstack([trace(ANCHOR),trace(1.)]) if side else trace(1.)
    null=linalg.null_space(fixed,rcond=1.e-12)
    prescribed=np.eye(4)[:,1:3]
    D=null@np.linalg.pinv(c@null,rcond=1.e-12)@prescribed
    if side and mode=="quadratic":
        # (1-v)(1-3v) represented in the exact same cubic Bernstein basis.
        D=np.kron(prescribed,np.array([1.,-1./3.,-2./3.,0.])[:,None])
    assert np.max(abs(c@D-prescribed))<1.e-12 and np.max(abs(fixed@D))<1.e-12
    return D,dict(anchor_rank=int(np.linalg.matrix_rank(fixed)),effective_rank=int(np.linalg.matrix_rank(c@null)),
                  joint_residual=float(np.max(abs(c@D-prescribed))),anchor_residual=float(np.max(abs(fixed@D))),D=D.tolist())
EXT=[extension(s) for s in range(2)]
def select_extension(mode):
    if mode not in {"minimum","quadratic"}:raise ValueError(mode)
    EXT[:]=[extension(s,mode) for s in range(2)]
@lru_cache(None)
def base(s):
    P=np.zeros((4,4,3))
    P[:,:,0]=np.linspace(0,L,4)[:,None]
    P[:,:,1]=np.linspace(0,160 if s else -220,4)
    P[:,:,2]=np.array([0,32,32,0])[:,None]+np.linspace(0,240 if s else 0,4)+np.array([0,4,4,0] if s else [0,8/3,8/3,0])
    return P.reshape(-1,3)
def net(s,beta):
    P=base(s).copy()
    P[:,2]+=EXT[s][0]@beta
    return P
def patch(s):
    def evaluate(uv,beta):
        P=net(s,beta)
        return tuple(kl.tensor((1,1),uv,deriv=ab)@P for ab in [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)])
    return evaluate
def xyz(s,u,v,beta):
    u,v=np.broadcast_arrays(u,v)
    return kl.tensor((1,1),np.column_stack([u.ravel(),v.ravel()]))@net(s,beta)
def shape_diag(beta):
    q=np.linspace(0,1,401)
    x=xyz(0,q,0.,beta)
    y=xyz(1,q,0.,beta)
    a=xyz(1,q,ANCHOR,beta)
    anchor_ref=xyz(1,q,ANCHOR,[0,0])
    # The x,y projection has constant nonzero determinant on either surface.
    uv=np.column_stack((q,q*0))
    tang=[patch(i)(uv,beta) for i in range(2)]
    dirs=[kl.unit(np.cross(k[1],k[2])) for k in tang]
    angles=np.rad2deg(np.arccos(np.clip(-kl.dot(*dirs),-1,1)))
    return dict(gap_mm=float(kl.norm(x-y).max()),anchor_drift_mm=float(kl.norm(a-anchor_ref).max()),
                max_dz_mm=float(abs(x[:,2]-xyz(0,q,0,[0,0])[:,2]).max()),
                fold_range_deg=[float(angles.min()),float(angles.max())])
@lru_cache(None)
def supports(level):
    A,B=LEVELS[level];nb=(B[0]+3)*(B[1]+3)
    # Exact zero displacement over the attachment and far edge, free rotation.
    Vb=kl.spline_axis(B[1],3,0)([ANCHOR,1.])
    R=linalg.null_space(Vb,rcond=1.e-12)
    P=linalg.block_diag(np.eye(3*(A[0]+3)*(A[1]+3)),np.kron(np.eye(B[0]+3),np.kron(R,np.eye(3))))
    x,w=kl.quadrature(np.linspace(0.,1.,A[0]+1),5)
    f=np.zeros(P.shape[0]); n=kl.tensor(A,np.stack((x,np.ones_like(x)),axis=1))
    f[2:3*n.shape[1]:3]=-LOAD*L*((w*(.7+.6*x))@n)
    assert abs(f.sum()+LOAD*L)<1.e-9
    return P,P.T@f
def assemble(b,level):
    sp=LEVELS[level]
    patches=[kl.PatchSpec("AB"[s],T,sp[s],patch(s)) for s in range(2)]
    asm=kl.Assembly(patches,[kl.JointSpec(0,(1,0),1,(1,0))],b,order=5,sample_count=1)
    P,F=supports(level)
    K=P.T@asm.K@P
    S=[]
    for i,p in enumerate(asm.patches):
        row=p.stress_rows(np.stack([Q,np.full_like(Q,V)],axis=1))[1].reshape(-1,3,p.dofs)
        S.append(row@P[asm.indexes(i)])
    return K,F,np.concatenate(S),sum(p.area for p in asm.patches),asm
def metrics(S,u):
    sig=S@u
    vm=kl.vm(sig)
    return logsumexp(RHO*vm)/RHO,vm,sig
def finite(x):
    return float(np.real(x))
def state(b,level,grad=False,detail=True):
    K,F,S,area,asm=assemble(b,level)
    d=1/np.sqrt(np.diag(K))
    nor=K*d[:,None]*d[None,:]
    lu=linalg.lu_factor(nor)
    def inv(f,trans=0):
        return d*linalg.lu_solve(lu,d*f,trans=trans)
    u=inv(F)
    for _ in range(2):u+=inv(F-K@u)
    ks,vm,sigma=metrics(S,u)
    P,_=supports(level)
    disp=P@u
    a,btr,w,_=asm.edge_trace
    u0,u1=[disp[asm.indexes(i)] for i in range(2)]
    jumps=a@u0-btr@u1
    cal=asm.diagnostics[0]['calibrations']
    phi=cal[1]['gamma']
    mom=phi[0]*(asm.line_flux[0][:,3]@u0)-phi[1]*(asm.line_flux[1][:,3]@u1)
    residual=float(linalg.norm(K@u-F)/linalg.norm(F))
    out=dict(beta_mm=list(map(float,b)),level=level,free=len(u),C_Nmm=float(F@u),
             KS_MPa=float(ks),path_peak_MPa=float(vm.max()),area_mm2=float(area),residual=residual,
             max_u_mm=float(kl.norm(disp.reshape(-1,3)).max()),min_J_mm2=min(p.min_J for p in asm.patches),
             nullities=[p.spectral[0].shape[1] for p in asm.patches],min_gram=min(p.min_scaled_gram for p in asm.patches),
             min_gap=min(min(c['spectral_gap']) for c in cal),line_moment_rms_N=float(np.sqrt(w@(mom*mom)/sum(w))),
             translation_jump_rms_mm=float(np.sqrt(w@(kl.norm(jumps[:,:3])**2)/sum(w))),
             rotation_jump_rms_rad=float(np.sqrt(w@(jumps[:,3]**2)/sum(w))),**shape_diag(b))
    if detail:
        out.update(calibrations=cal,weights_mm=asm.end_w.tolist(),path_vm_MPa=vm.tolist(),
                   minimum_scaled_symmetric_eigenvalue=float(linalg.eigvalsh((nor+nor.T)/2,subset_by_index=[0,0])[0]))
    if grad:
        probs=np.exp(RHO*(vm-ks))
        ks_u=np.einsum('j,jk,jkl->l',probs,np.array([kl.vm_gradient(t) for t in sigma]),S,optimize=True)
        adj=np.array([inv(F,1),inv(ks_u,1)])
        # Centred differences of operators at fixed state. Adjoint accounts for equilibrium.
        def partial(beta):
            kp,fp,sp,ar,_=assemble(beta,level)
            return np.r_[np.array([fp@u,metrics(sp,u)[0]])+adj@(fp-kp@u),ar]
        h=0.002
        jac=np.array([(partial(b+step)-partial(b-step))/(2*h) for step in np.eye(2)*h]).T
        out['jac']=jac.tolist()
    return out
if __name__=='__main__':
    for beta in [[0.,0.],[20.,15.],[-20.,-15.]]:
        s=state(np.array(beta),0,True)
        print({k:v for k,v in s.items() if k not in ['path_vm_MPa','calibrations','weights_mm']},flush=True)
