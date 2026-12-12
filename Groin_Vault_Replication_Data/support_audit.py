"""Bearing patch tests, unchanged-load comparisons and cyclic load symmetry.
The test uses the same unconstrained shell matrices for all four gauges.
A gauge merely eliminates three redundant horizontal degrees of freedom.
"""
from profile_search import *
from epigraph import vm_cases,selected_response
from scipy import sparse,linalg
import csv
gr=lib.groin_iga
kl=gr.kl
patterns=[format(i,'04b') for i in range(16)]
def maxabs(a):
    return float(np.max(np.abs(a)))
def cleannorm(a):
    return np.linalg.norm(a.reshape(-1,a.shape[-1]),axis=0)
def difference(A,B):
    return cleannorm(A-B)/np.maximum(cleannorm(B),1.e-15)
def greville(n):
    knots=kl.uniform_knots(n,3)
    return np.array([knots[i+1:i+4].mean() for i in range(n+3)])
def support_test(model,sys,Kfull,beta):
    nu,nv=model.spans
    gu,gv=greville(nu),greville(nv)
    grid=kl.grid(gu,gv)
    invb=linalg.inv(kl.tensor((nu,nv),grid))
    # Exact spline coefficients for the two in-plane translations and a
    # rotation of 0.001 rad. Only the plan coordinates are needed.
    blocks=[]
    for patch in sys['patches']:
        cp=invb@patch.spec.chart(grid,beta)[0][:,:2]
        arr=np.zeros((3*len(cp),3))
        arr[::3,0]=1.;arr[1::3,1]=1.
        arr[::3,2]=-cp[:,1]/1000.;arr[1::3,2]=cp[:,0]/1000.
        blocks.append(arr)
    R=np.vstack(blocks)
    T0,anchors,_=gr.support_map((nu,nv),None,True)
    T,_,dT=gr.support_motion((nu,nv),None,True,beta,True)
    # T0 columns other than yaw are unit selection/repetition columns.
    yaw=np.zeros((4,3));yaw[:,2]=gr.PAD/1000.
    a=T0[:,:-4]
    z=np.vstack([(a.T@(R-T0[:,-4:]@yaw))/a.power(2).sum(axis=0).A1[:,None],yaw])
    probes=T@z
    ties,_=gr.tie_operators(len(z),anchors,float(beta[2]))
    err=[]
    for g in [None,0,1,2,3]:
        tg,_,dg=gr.support_motion((nu,nv),g,True,beta,True)
        for j,step in enumerate(np.eye(3)*1.e-5):
            tp=gr.support_motion((nu,nv),g,True,beta+step)[0]
            tm=gr.support_motion((nu,nv),g,True,beta-step)[0]
            err.append(float(sparse.linalg.norm((tp-tm)/2.e-5-dg[j])/max(1.,sparse.linalg.norm(dg[j]))))
    errors=[]
    for k,key in enumerate(('translation_x','translation_y','yaw_0.001')):
        p=probes[:,k];sig=[];curvature=[];membrane=[];work=[]
        for patch,rr in zip(sys['patches'],blocks):
            bm,bb=patch.geometry(patch.gauss_uv)[8:10]
            membrane.append(maxabs(bm@rr[:,k]))
            curvature.append(maxabs(bb@rr[:,k]))
            sig.append(maxabs(patch.gauss_stress@rr[:,k]))
            work.append(abs(rr[:,k]@patch.bulk@rr[:,k]/2))
        jt=max(maxabs(op[:,:3]@p[ids]) for ids,op,w in sys['traces'])
        jr=max(maxabs(op[:,3]@p[ids]) for ids,op,w in sys['traces'])
        errors.append(dict(mode=key,fit_error_mm=maxabs(p-R[:,k]),strain=max(membrane),curvature_per_mm=max(curvature),absolute_patch_energy_Nmm=max(work),stress_MPa=max(sig),translation_jump_mm=jt,rotation_jump_rad=jr,tie_force_N=maxabs(ties@z[:,k]),relative_stiffness_residual=float(linalg.norm(Kfull@p)/(linalg.norm(Kfull)*linalg.norm(p)))))
    # Compare with the held-v derivative which omits the skew-coordinate term.
    xprime=gr.CHARTS[0](np.zeros((1,2)),beta)[1][0,0]
    old=abs(.8*beta[0]*xprime*.001)
    result=dict(modes=errors,prior_yaw_local_slope_residual_mm_at_v1=old,
             dT_da_db_de_max_scaled_error=max(err),rigid_map_derivative=max(maxabs(dm@z) for dm in dT))
    return R,result
def test(mesh,beta,rule):
    lib.CompactAssembly.endpoint_rule=rule
    model=Fixed(mesh,4)
    model.audit_full=True
    sys=model.assemble(beta)
    Kfull,ff=model.unconstrained
    R,patches=support_test(model,sys,Kfull,beta)
    qr=linalg.qr(R,mode='economic')[0]
    ref=None
    comparisons=[]
    Ffull=ff@gr.ALL
    # Unit vertical displacement of each entire rigid pad, satisfying the slope condition.
    _,_,ids=gr.support_map(mesh,None,True)
    vertical=np.zeros((len(Kfull),4))
    for i in range(4):
        for slot,corner in ((2*i,(i-1)%4),(2*i+1,i)):
            vertical[ids[slot,:2,:,2].ravel(),corner]=1
    for gauge in range(4):
        T,anchors=gr.support_motion(mesh,gauge,True,beta)
        kt,pre=gr.tie_operators(T.shape[1],anchors,float(beta[2]))
        reduced=T.T@ff;reduced[:,0]+=pre
        system=dict(sys,K=(T.T@(T.T@Kfull).T).T+kt,T=T,F=reduced)
        U,_,_,_=model.solve(system)
        state=U@gr.ALL
        dis=T@state
        force=reduced@gr.ALL
        rel=cleannorm(system['K']@state-force)/cleannorm(force)
        smax,tags=vm_cases(system,dis)
        en=selected_response(system,U,tags)[0][:16]
        react=vertical.T@(Kfull@dis-Ffull)
        errorF=abs(react.sum(axis=0)+Ffull[2::3].sum(axis=0))/abs(Ffull[2::3].sum(axis=0))
        align=dis-qr@(qr.T@dis)
        # Signed stress fields at corresponding physical integration points.
        field=[]
        for i,part in enumerate(system['patches']):
            sl=slice(*system['offsets'][i:i+2])
            field.append((part.gauss_stress@dis[sl]).reshape(-1,16))
        stress=np.vstack(field)
        if ref is None:ref=(align,stress,en,smax,react)
        diffs=[difference(u,v) for u,v in zip((align,stress,en,smax,react),ref)]
        # +90 degree rotation advances the loaded quadrant and shifts patch indices by two.
        pshape=(8,-1,3,16)
        rot_d=np.roll(align.reshape(pshape),2,axis=0)
        rot_d=np.stack((-rot_d[:,:,1],rot_d[:,:,0],rot_d[:,:,2]),axis=2).reshape(-1,16)
        rot_s=np.roll(stress.reshape(8,-1,16),2,axis=0).reshape(-1,16)
        comp=[]
        for j,mask in enumerate(patterns):
            ri=int(mask[-1]+mask[:-1],2)
            comp.append(dict(gauge=gauge,load=mask,rotation_target=patterns[ri],peak_MPa=float(smax[j]),energy_Nm=float(en[j]),
                         vertical_reactions_N=react[:,j].tolist(),force_balance_rel=float(errorF[j]),free_residual_rel=float(rel[j]),
                         same_u_rel=float(diffs[0][j]),same_stress_rel=float(diffs[1][j]),same_energy_rel=float(diffs[2][j]),same_peak_rel=float(diffs[3][j]),same_reactions_rel=float(diffs[4][j]),
                         rot_u_rel=float(linalg.norm(align[:,ri]-rot_d[:,j])/linalg.norm(align[:,ri])),
                         rot_stress_rel=float(linalg.norm(stress[:,ri]-rot_s[:,j])/linalg.norm(stress[:,ri])),
                         rot_reactions_rel=float(linalg.norm(react[:,ri]-np.roll(react[:,j],1))/linalg.norm(react[:,ri])),
                         rot_peak_diff_MPa=abs(float(smax[ri]-smax[j])),rot_peak_rel=abs(float(smax[ri]-smax[j]))/float(smax[ri]),
                         rot_energy_rel=abs(float(en[ri]-en[j]))/float(en[ri])))
        comparisons+=comp
    maxima={k:max(c[k] for c in comparisons) for k in comparisons[0] if k.endswith('_rel') or k.endswith('_diff_MPa')}
    result=dict(mesh=mesh,shape=beta.tolist(),rule=rule,rigid=patches,worst=maxima,cases=comparisons)
    return result
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--name',nargs='+',required=True)
    p.add_argument('--out',type=Path,default=Path('checks'))
    p.add_argument('--inputs',type=Path,default=Path('results'))
    p.add_argument('--grids',nargs='+',default=['4x3','6x4','8x6'])
    p.add_argument('--rule',choices=['segment','mean'],default='segment')
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    for k in a.name:
        beta=published if k=='published' else np.asarray(read(a.inputs/('search_'+k+'.json'))['final']['x'])
        for grid in a.grids:
            r=test(tuple(map(int,grid.split('x'))),beta,a.rule)
            save(a.out/(a.rule+'_'+grid+'_'+k+'.json'),r)
            print(k,grid,a.rule,r['worst'],r['rigid']['dT_da_db_de_max_scaled_error'],r['rigid']['modes'][-1],flush=True)
if __name__=='__main__':main()
