"""Test an actual reversal of the parameter on the second shell and full interface equilibrium."""
from anchored import *
from unittest.mock import patch as patch_method
import csv

def reverse_chart(uv,beta):
    points=uv.copy()
    points[:,0]=1.-points[:,0]
    xyz_,xa,xb,xaa,xab,xbb=patch(1)(points,beta)
    return xyz_,-xa,xb,xaa,-xab,xbb

def assembly(b,level,reverse,negative=False):
    a,c=LEVELS[level]
    specs=[kl.PatchSpec("A",T,a,patch(0)),
           kl.PatchSpec("B",T,c,reverse_chart if reverse else patch(1))]
    joint=kl.JointSpec(0,(1,0),1,(1,0),reverse=reverse)
    def build():return kl.Assembly(specs,[joint],b,order=5,sample_count=1)
    if negative:
        # Experimental omission solely for testing. Restore the production sign on return.
        trace=kl.Patch.trace
        def omit(self,q,axis,side,orientation=1,endpoints=False):
            y,f,x,j=trace(self,q,axis,side,orientation,endpoints)
            return (y,f*orientation,x,j) if endpoints else (y,f,x,j)
        with patch_method.object(kl.Patch,"trace",omit):
            model=build()
    else:
        model=build()
    # Both global matrices are compared in the physical order (increasing q).
    i,j=model.indexes(0),model.indexes(1)
    rev=np.arange(len(j)).reshape(c[0]+3,c[1]+3,3)[::-1].reshape(-1)
    perm=np.r_[i,j[rev] if reverse else j]
    K=model.K[np.ix_(perm,perm)]
    H=model.interface_matrix[np.ix_(perm,perm)]
    P,F=supports(level)
    k=P.T@K@P
    d=1./np.sqrt(k.diagonal())
    lu=linalg.lu_factor(d[:,None]*k*d)
    solve=lambda f: d*linalg.lu_solve(lu,d*f)
    y=solve(F)
    for _ in range(2):y+=solve(F-k@y)
    disp=P@y
    vm=[]
    for idx,part in enumerate(model.patches):
        revface=reverse and idx==1
        samples=part.stress_rows(np.stack((1.-Q if revface else Q,np.full_like(Q,V)),axis=1))[1]
        s=kl.vm(samples@disp[perm][model.indexes(idx)])
        if revface:s=s[:,::-1]
        vm.extend(s.ravel().tolist())
    return model,K,H,disp,perm,dict(compliance=float(F@y),KS=float(logsumexp(RHO*np.asarray(vm))/RHO),
           vm=vm,residual=float(linalg.norm(k@y-F)/linalg.norm(F)),
           mismatch=model.diagnostics[0]['join_gap_mm'])

def rel(x,y):return float(linalg.norm(x-y)/max(linalg.norm(x),1.e-30))

def rigid_fields(level,side,beta):
    # The bicubic geometry belongs to every cubic displacement space tested.
    # Interpolate its three coordinate fields exactly at the Greville stations.
    sp=LEVELS[level][side]
    stations=[]
    for n in sp:
        knots=kl.uniform_knots(n,3)
        stations.append(np.array([np.mean(knots[i+1:i+4]) for i in range(n+3)]))
    uv=kl.grid(*stations)
    pts=patch(side)(uv,beta)[0]
    G=kl.tensor(sp,uv)
    coeff=linalg.solve(G,pts)
    assert np.max(abs(G@coeff-pts))<1.e-9
    R=np.zeros((len(coeff),3,6))
    R[:,:,:3]=np.eye(3)
    for i in range(3):
        R[:,:,3+i]=np.cross(np.eye(3)[i],coeff)
    return R.reshape(-1,6)
def wrenches(res,b,level):
    model,K,H,disp,perm,m=res
    reference=np.array([0.,0.,-270.,59400.,89100.,0.])
    loads=supports(level)[0]@supports(level)[1]
    resultant=[]
    bulk=[]
    applied=[]
    for s in [0,1]:
        idx=model.indexes(s)
        R=rigid_fields(level,s,b)
        block=R.T@H[idx,:]
        resultant.append((block@disp).tolist())
        bulk.append((R.T@model.patches[s].bulk@disp[idx]).tolist())
        applied.append((R.T@loads[idx]).tolist())
    assert np.allclose(applied[0],reference,atol=1.e-7,rtol=1.e-10)
    error=np.array(resultant)-np.array([reference,-reference])
    return dict(external_A=applied[0],expected_A=reference.tolist(),joint_A=resultant[0],
        joint_B=resultant[1],bulk_residuals=bulk,
        relative_force_error=float(np.max(linalg.norm(error[:,:3],axis=1))/linalg.norm(reference[:3])),
        relative_moment_error=float(np.max(linalg.norm(error[:,3:],axis=1))/linalg.norm(reference[3:])))
def endpoint(res,trial):
    # Signed endpoint cross-work for a prescribed nonconstant virtual translation jump.
    model,K,H,disp,perm,m=res
    l=model.diagnostics[0]['calibrations'][0]['gamma']
    s=trial[perm]
    phi=np.array([l[0],-l[1]])
    ep=[phi[i]*model.endpoint_operators[i]@s[model.indexes(i)] for i in range(2)]
    q=model.endpoint_q
    jump=np.column_stack((.3+q,.2-.6*q,1.-.4*q))
    return [float(np.sum(z*jump)) for z in ep]
def comparison(ref,test):
    m,k,h,u,_,a=ref
    m2,k2,h2,u2,_,d=test
    work1,work2=endpoint(ref,u),endpoint(test,u)
    return dict(C_Nmm=d['compliance'],KS_MPa=d['KS'],rel_matrix=rel(k,k2),rel_joint=rel(h,h2),
          rel_displacement=rel(u,u2),rel_C=rel(a['compliance'],d['compliance']),rel_KS=rel(a['KS'],d['KS']),
          rel_samples=rel(np.array(a['vm']),np.array(d['vm'])),baseline_work_Nmm=work1,
          test_work_Nmm=work2,work_difference_Nmm=float(sum(work2)-sum(work1)),
          free_residual=d['residual'],gap_mm=d['mismatch'])
def run():
    out=[]
    for ext in ['minimum','quadratic']:
        select_extension(ext)
        prefix='' if ext=='minimum' else 'quadratic_'
        b=json.loads(Path(prefix+'opt_C_1.json').read_text())['final']['beta_mm']
        for level in range(3):
            for label,beta in [('reference',[0.,0.]),('design',b)]:
                if ext=='quadratic' and label=='reference': continue
                ref=assembly(beta,level,False)
                good=comparison(ref,assembly(beta,level,True))
                bad=comparison(ref,assembly(beta,level,True,True))
                balance=wrenches(ref,beta,level)
                out.append(dict(extension=ext,design=label,mesh=level+1,beta_mm=beta,corrected=good,omission=bad,wrenches=balance))
                print(ext,label,level+1,'correct matrix/joint/response',good['rel_matrix'],good['rel_joint'],good['rel_C'],
                      'work differences',good['work_difference_Nmm'],bad['work_difference_Nmm'],
                      'balance',balance['relative_force_error'],balance['relative_moment_error'],flush=True)
                Path('orientation.json').write_text(json.dumps(out,indent=2),encoding='utf8')
if __name__=='__main__':run()
