"""Epigraph with a separate constraint on each patch maximum for each load case."""
from epigraph import *
class Split(Fixed):
    def fixed_sites(self,xx,sites):
        return self.assemble(xx)
    def probes(self,x,diff=False):
        key=tuple(x)
        if key in self.cache and ('gradient' in self.cache[key] or not diff):return self.cache[key]
        sys=self.assemble(x)
        U,lu,D,res=self.solve(sys);Y=U@ALL
        u=sys['T']@Y
        peaks,tags=vm_cases(sys,u)
        vals,G=selected_response(sys,U,tags,diff)
        sites=[];out=[]
        if diff: rows=np.zeros((len(u),128))
        for i,part in enumerate(sys['patches']):
            sl=slice(*sys['offsets'][i:i+2])
            field=lib.kl.vm(np.moveaxis(part.gauss_stress@u[sl],2,-1))
            q,f=np.unravel_index(np.argmax(field.reshape(-1,16),axis=0),field.shape[:2])
            for j in range(16):
                sites.append((i,int(q[j]),int(f[j])))
                out.append(field[q[j],f[j],j])
                if diff:
                    B=part.gauss_stress[q[j],f[j]]
                    rows[sl,16*i+j]=lib.kl.vm_gradient(B@u[sl,j])@B
        idx=np.argmax(np.reshape(out,(8,16)),axis=0)*16+np.arange(16)
        assert np.allclose(np.array(out)[idx],peaks)
        rec=dict(x=list(key),values=vals.tolist(),tags=tags,residual=res,geometry_gap_mm=sys['gap'],
            patch_maxima=out,sites=sites,patch_ranks=[p.spectral_status['rank'] for p in sys['patches']],
            min_gap=min(min(b['spectral_gap']) for d in sys['diagnostics'] for b in d['calibrations']))
        if diff:
            R=np.column_stack([G[:,:16],sys['T'].T@rows])
            adj=linalg.lu_solve(lu,R*D[:,None],trans=1,check_finite=False)*D[:,None]
            self.n_adjoint+=R.shape[1]
            del sys,lu
            def at(xx):
                s=self.fixed_sites(xx,sites);F=s['F']@ALL-s['K']@Y
                state=s['T']@Y
                e=selected_response(s,U,tags)[0][:16]
                b=[]
                for n,(i,q,f) in enumerate(sites):
                    sl=slice(*s['offsets'][i:i+2])
                    b.append(lib.kl.vm(s['patches'][i].gauss_stress[q,f]@state[sl,n%16]))
                return np.r_[e,b]+np.sum(adj*np.tile(F,(1,9)),axis=0)
            g=np.column_stack([(at(x+v)-at(x-v))/.0002 for v in np.eye(3)[:self.ndesign]*1e-4])
            rec['gradient']=np.vstack([g[:16],g[16+idx]]).tolist()
            rec['patch_gradient']=g[16:].tolist()
        self.cache[key]=rec;self.history.append(rec)
        return rec

def solve(n,rule,out,mode='fixed',model_type=Split):
    spans=(n,{4:3,6:4,8:6}[n])
    lib.CompactAssembly.endpoint_rule=rule
    m=model_type(spans,4);m.ndesign=2 if mode=='fixed' else 3
    tag=(('mean_' if rule=='mean' else '')+'%dx%d'%spans) if mode=='fixed' else mode
    a=m.probes(published)
    E,S=np.asarray(a['values']).reshape(2,16).max(axis=1)
    scale=np.r_[np.full(16,E),np.full(128,S)]
    t=np.r_[np.zeros(16),np.ones(128)]
    if mode=='energy':t=1.-t
    c=(1.-t)*(.995 if mode=='energy' else .99)
    def x(z):return np.r_[z[:2],.56] if mode=='fixed' else z[:-1].copy()
    def margin(z):
        v=m.probes(x(z))
        return c+t*z[-1]-np.r_[v['values'][:16],v['patch_maxima']]/scale
    def jac(z):
        b=m.probes(x(z),True)
        return np.column_stack((-np.vstack([b['gradient'][:16],b['patch_gradient']])/scale[:,None],t))
    history=[]
    def callback(z):
        hist=dict(abt=z.tolist(),slack=margin(z).tolist())
        history.append(hist)
        print(tag,len(history),z,min(hist['slack']),flush=True)
    g=np.r_[np.zeros(m.ndesign),1.]
    z0=np.r_[published[:m.ndesign],1.]
    tol=2e-8
    opt=minimize(lambda z:z[-1],z0,jac=lambda z:g,method='SLSQP',bounds=lib.BOUNDS[:m.ndesign]+[(0.,2.)],
       constraints=[dict(type='ineq',fun=margin,jac=jac)],callback=callback,options=dict(ftol=tol,maxiter=40))
    r=m.probes(x(opt.x),True)
    sm=margin(opt.x)
    active=np.flatnonzero(sm<=1e-6)
    lam,stat=nnls(jac(opt.x)[active].T,g,maxiter=500)
    d=dict(spans=spans,rule=rule,mode=mode,formulation='Epigraph. Rows 0-15: bending energy. Rows 16-143: maximum stress by patch, then by load.',
        configuration=dict(order=4,grade=.12,tolerance=tol,bounds=lib.BOUNDS[:m.ndesign],fd_operator_step=1.e-4,rotation_projector_degree=2),
        reference=dict(x=published.tolist(),vm_MPa=S,bending_Nm=E),initial=a,final=dict(x=list(x(opt.x)),vm_MPa=max(r['values'][16:]),bending_Nm=max(r['values'][:16]),
        energy_load=int(np.argmax(r['values'][:16])),peak_load=int(np.argmax(r['values'][16:])),epigraph=float(opt.x[-1]),state=r),
        active_rows=active.tolist(),multipliers=lam.tolist(),stationarity_residual=float(stat),minimum_slack=float(sm.min()),
        max_complementarity=float(max(abs(sm[active]*lam))),message=opt.message,success=bool(opt.success),iterations=int(opt.nit),forward_rhs=m.n_state,adjoint_rhs=m.n_adjoint,
        assemblies=m.n_assembly,history=m.history,iterates=history,energy_cap_Nm=None if mode=='energy' else .99*E)
    if mode!='fixed':
        d.update(stationarity=float(stat),minimum_margin=float(sm.min()),stress_MPa=d['final']['vm_MPa'],energy_Nm=d['final']['bending_Nm'],final=r)
    save(out/(('search_'+tag if mode=='fixed' else mode+'_opt')+'.json'),d)
    print(tag,opt.success,stat,min(sm),active,flush=True)
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('n',type=int);cli.add_argument('--rule',default='segment',choices=['mean','segment'])
    cli.add_argument('--mode',choices=['fixed','energy','stress'],default='fixed')
    cli.add_argument('--out',type=Path,required=True)
    a=cli.parse_args(); a.out.mkdir(parents=True,exist_ok=True)
    solve(a.n,a.rule,a.out,a.mode)
