"""Supplemental 6 x 4 epigraph searches including tie prestrain."""
from epigraph import *
class JointSearch(Fixed):
    ndesign=3
    def probes(self,ab,diff=False):
        key=tuple(ab[:3])
        if key in self.cache and ('gradient' in self.cache[key] or not diff):return self.cache[key]
        x=np.array(key)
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
            g=np.column_stack([(evalf(x+dx)-evalf(x-dx))/.0002 for dx in np.eye(3)*.0001])
            rec['gradient']=g.tolist()
        self.cache[key]=rec
        self.history.append(rec)
        return rec

def run(mode,out,tol=2.e-8):
    lib.CompactAssembly.endpoint_rule="segment"
    m=JointSearch((6,4),4)
    ref=m.probes(published)
    scale=np.repeat(np.max(np.asarray(ref["values"]).reshape(2,16),axis=1),16)
    ep=np.r_[np.zeros(16),np.ones(16)] if mode=="stress" else np.r_[np.ones(16),np.zeros(16)]
    const=(1.-ep)*(.99 if mode=="stress" else .995)
    def margin(x):return const+ep*x[3]-np.asarray(m.probes(x)['values'])/scale
    def jac(x):return np.column_stack((-np.asarray(m.probes(x,True)['gradient'])/scale[:,None],ep))
    hist=[]
    def store_step(x):
        hist.append(dict(x=x.tolist(),slack=margin(x).tolist()))
        print(mode,len(hist),x,min(hist[-1]['slack']),flush=True)
    g=np.r_[0.,0.,0.,1.]
    sol=minimize(lambda x:x[3],np.r_[published,1.],method="SLSQP",jac=lambda x:g,bounds=lib.BOUNDS+[(0.,2.)],
           constraints=[dict(type="ineq",fun=margin,jac=jac)],callback=store_step,options=dict(maxiter=40,ftol=tol))
    end=m.probes(sol.x,True)
    slack=margin(sol.x)
    act=np.flatnonzero(slack<=1.e-6)
    mult,stat=nnls(jac(sol.x)[act].T,g,maxiter=200)
    vals=np.array(end["values"])
    result=dict(mode=mode,success=bool(sol.success),status=sol.message,iterations=int(sol.nit),initial=ref,
       normalized_cap=float(max(const)),ftol=tol,minimum_margin=float(slack.min()),stationarity=float(stat),multipliers=mult.tolist(),
       active_rows=act.tolist(),history=m.history,accepted=hist,final=end,energy_Nm=float(max(vals[:16])),stress_MPa=float(max(vals[16:])))
    save(out/f'{mode}_opt.json',result)
    print('summary',mode,sol.x,sol.success,stat,flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['stress','energy']);p.add_argument('--out',type=Path,default=Path('adjustable'))
    a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True);run(a.mode,a.out)
