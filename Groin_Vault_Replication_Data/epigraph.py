"""Resolve load switching with separate epigraph constraints for the 16 load cases."""
from profile_search import *
from scipy import linalg
from scipy.optimize import nnls
ALL=lib.ALL

def vm_cases(sys,states):
    vals=np.zeros(ALL.shape[1]);tags=[None]*ALL.shape[1]
    for i,p in enumerate(sys['patches']):
        sl=slice(*sys['offsets'][i:i+2])
        field=lib.kl.vm(np.moveaxis(p.gauss_stress@states[sl],2,-1))
        q,face=np.unravel_index(np.argmax(field.reshape(-1,ALL.shape[1]),axis=0),field.shape[:2])
        for j in range(len(vals)):
            if field[q[j],face[j],j]>vals[j]:
                vals[j]=field[q[j],face[j],j];tags[j]=(i,int(q[j]),int(face[j]))
    return vals,tags

def selected_response(sys,U,tags,detail=False):
    states=sys["T"]@U@ALL
    p=lib.groin_iga.THICKNESS**3/12*lib.kl.C
    val=np.zeros((2,16))
    grad=np.zeros((len(states),32)) if detail else None
    for i,part in enumerate(sys['patches']):
        sl=slice(*sys['offsets'][i:i+2])
        a=states[sl];w=sys['weights'][i];B=sys['bends'][i]
        k=B@a;mom=p@k
        val[0]+=0.5*w@np.sum(k*mom,axis=1)/1000.
        if detail:grad[sl,:16]=np.einsum("qkd,qkz,q->dz",B,mom,w,optimize=True)/1000.
        for j,(idx,q,face) in enumerate(tags):
            if idx!=i:continue
            row=part.gauss_stress[q,face]
            v=row@a[:,j]
            val[1,j]=lib.kl.vm(v)
            if detail:grad[sl,16+j]=lib.kl.vm_gradient(v)@row
    return val.ravel(),sys['T'].T@grad if detail else None

class Branch(Fixed):
    def probes(self,ab,diff=False):
        key=tuple(ab[:2])
        if key in self.cache and ('gradient' in self.cache[key] or not diff):return self.cache[key]
        x=np.r_[key,.56]
        sys=self.assemble(x)
        U,lu,D,res=self.solve(sys)
        peaks,tags=vm_cases(sys,sys['T']@U@ALL)
        val,G=selected_response(sys,U,tags,diff)
        rec=dict(x=x.tolist(),values=val.tolist(),tags=tags,residual=res,geometry_gap_mm=sys['gap'],
                 patch_ranks=[p.spectral_status["rank"] for p in sys["patches"]],min_gap=min(min(b['spectral_gap']) for d in sys['diagnostics'] for b in d['calibrations']))
        assert np.allclose(val[16:],peaks)
        if diff:
            adj=linalg.lu_solve(lu,G*D[:,None],trans=1,check_finite=False)*D[:,None]
            self.n_adjoint+=32
            states=U@ALL
            del sys
            def evalf(xnew):
                q=self.assemble(xnew)
                f=q['F']@ALL-q['K']@states
                return selected_response(q,U,tags)[0]+np.sum(adj*np.tile(f,(1,2)),axis=0)
            g=np.column_stack([(evalf(x+dx)-evalf(x-dx))/.0002 for dx in np.eye(3)[:2]*.0001])
            rec['gradient']=g.tolist()
        self.cache[key]=rec
        self.history.append(rec)
        return rec

def solve_epigraph(n,folder,rule="segment",tol=2.e-8):
    spans=(n,{4:3,6:4,8:6}[n])
    lib.CompactAssembly.endpoint_rule=rule
    m=Branch(spans,4)
    start=np.r_[published[:2],1.]
    ref=m.probes(start)
    en,pk=np.max(np.array(ref['values']).reshape(2,16),axis=1)
    def slack(x):
        val=np.array(m.probes(x)['values'])
        return np.r_[.99-val[:16]/en,x[2]-val[16:]/pk]
    def jac(x):
        g=np.asarray(m.probes(x,True)['gradient'])
        return np.column_stack((np.vstack((-g[:16]/en,-g[16:]/pk)),np.r_[np.zeros(16),np.ones(16)]))
    hist=[]
    name=("" if rule=="segment" else "mean_")+f"{spans[0]}x{spans[1]}"
    def callback(x):
        hist.append(dict(abt=x.tolist(),slack=slack(x).tolist()))
        print(name,len(hist),x,slack(x).min(),flush=True)
        save(folder/f'search_{name}.progress.json',hist)
    sol=minimize(lambda x:x[2],start,jac=lambda x:[0.,0.,1.],bounds=lib.BOUNDS[:2]+[(0.,2.)],
                 constraints=[dict(type="ineq",fun=slack,jac=jac)],method='SLSQP',callback=callback,
                 options=dict(ftol=tol,maxiter=40))
    end=m.probes(sol.x,True)
    e=np.asarray(end['values'])
    active=np.where(slack(sol.x)<=1.e-6)[0]
    lmb,rs=nnls(jac(sol.x)[active].T,[0.,0.,1.],maxiter=100)
    out=dict(spans=spans,rule=rule,formulation='min t, all 16 load cases constrained s_i <= t*peak_ref and E_i <= 0.99*E_ref, ordered as in PATTERNS',
       configuration=dict(order=4,grade=.12,tolerance=tol,bounds=lib.BOUNDS[:2],fd_operator_step=1.e-4),
       reference=dict(x=published.tolist(),vm_MPa=pk,bending_Nm=en),
       final=dict(x=end['x'],vm_MPa=max(e[16:]),bending_Nm=max(e[:16]),energy_load=np.argmax(e[:16]).item(),peak_load=np.argmax(e[16:]).item(),epigraph=sol.x[2],state=end),
       active_rows=active.tolist(),multipliers=lmb.tolist(),stationarity_residual=float(rs),
       max_complementarity=float(np.max(np.abs(slack(sol.x)[active]*lmb))),
       energy_cap_Nm=.99*en,minimum_slack=float(slack(sol.x).min()),message=sol.message,success=bool(sol.success),
       status=int(sol.status),iterations=int(sol.nit),forward_rhs=m.n_state,adjoint_rhs=m.n_adjoint,
       assemblies=m.n_assembly,history=m.history,iterates=hist)
    save(folder/f'search_{name}.json',out)
    print(sol.success,sol.message,sol.x,rs,active,lmb,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('n',type=int);p.add_argument('--out',type=Path,default=Path("results"))
 p.add_argument("--rule",choices=["segment","mean"],default="segment")
 a=p.parse_args()
 a.out.mkdir(exist_ok=True)
 solve_epigraph(a.n,a.out,a.rule)
