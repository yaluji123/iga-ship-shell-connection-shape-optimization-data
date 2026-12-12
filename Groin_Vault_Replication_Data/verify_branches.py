"""Verify derivatives at fixed sites and check one-sided changes of maxima.

The response selections are frozen when differencing a branch. Separate
positive and negative secants reselect the largest value after each solve.
Proximity within one part per million does not establish an exact tie.
"""
from epigraph import *
NEAR=1.e-6

def probes_spatial(m,ab):
    x=np.r_[ab[:2],.56]
    sys=m.assemble(x)
    U,lu,D,res=m.solve(sys)
    states=sys['T']@U@ALL
    peaks,tags=vm_cases(sys,states)
    val,G=selected_response(sys,U,tags,True)
    # Include every station within 1 ppm of that load pattern's peak.
    found=[]
    for i,patch in enumerate(sys['patches']):
        sl=slice(*sys['offsets'][i:i+2])
        field=lib.kl.vm(np.moveaxis(patch.gauss_stress@states[sl],2,-1))
        for q,face,case in np.argwhere(field>=(1.-NEAR)*peaks[None,None,:]):
            found.append((int(case),i,int(q),int(face)))
    found.sort()
    def spatial(t,detail=False):
        s=t['T']@U@ALL
        y=[]
        if detail:rows=np.zeros((len(s),len(found)))
        for j,(case,i,k,face) in enumerate(found):
            sl=slice(*t['offsets'][i:i+2])
            H=t['patches'][i].gauss_stress[k,face]
            v=H@s[sl,case]
            y.append(float(lib.kl.vm(v)))
            if detail:rows[sl,j]=lib.kl.vm_gradient(v)@H
        return np.array(y),t['T'].T@rows if detail else None
    V,H=spatial(sys,True)
    G=np.column_stack([G,H])
    adj=linalg.lu_solve(lu,G*D[:,None],trans=1,check_finite=False)*D[:,None]
    cols=np.r_[np.arange(16),np.arange(16),[t[0] for t in found]]
    u=U@ALL
    def evalf(y):
        sy=m.assemble(y)
        f=sy['F']@ALL-sy['K']@u
        q=selected_response(sy,U,tags)[0]
        s=spatial(sy)[0]
        return np.r_[q,s]+np.sum(adj*f[:,cols],axis=0)
    g=np.column_stack([(evalf(x+dx)-evalf(x-dx))/.0002 for dx in np.eye(3)[:2]*.0001])
    centre=dict(x=x.tolist(),values=val.tolist(),tags=tags,residual=res,geometry_gap_mm=sys['gap'],
                min_gap=min(min(b['spectral_gap']) for d in sys['diagnostics'] for b in d['calibrations']),
                gradient=g[:32].tolist())
    site=dict(tags=found,values=V.tolist(),gradient=g[32:].tolist(),per_case=[sum(t[0]==c for t in found) for c in range(16)])
    near_load=val[16:]>=val[16:].max()*(1.-NEAR)
    spread=[]
    for i in range(16):
        ids=[j for j,tag in enumerate(found) if tag[0]==i]
        allg=g[32:][ids]
        spread.append(float(np.max(np.linalg.norm(allg-g[16+i],axis=1))/max(1e-10,np.linalg.norm(g[16+i]))))
    site['relative_gradient_spread_by_load']=spread
    site['max_active_load_relative_gradient_spread']=max(v for i,v in enumerate(spread) if near_load[i])
    return centre,site

def resolved(m,ab,sites):
    x=np.r_[ab[:2],.56]
    sys=m.assemble(x)
    U,lu,D,res=m.solve(sys)
    full=sys['T']@U@ALL
    peaks,tags=vm_cases(sys,full)
    val=selected_response(sys,U,tags)[0]
    out=[]
    for case,i,k,face in sites:
        sl=slice(*sys['offsets'][i:i+2])
        out.append(float(lib.kl.vm(sys['patches'][i].gauss_stress[k,face]@full[sl,case])))
    assert np.allclose(val[16:],peaks,rtol=1.e-10,atol=1.e-9)
    return dict(values=val.tolist(),tags=tags,residual=res,site_values=out,
                patch_ranks=[p.spectral_status['rank'] for p in sys['patches']],
                min_gap=min(min(b['spectral_gap']) for d in sys['diagnostics'] for b in d['calibrations']))
def verify_search(search):
    """Reconstruct all 144 inequalities, including the active stress sites."""
    assert search['success'] and search['mode']=='fixed'
    assert search['configuration']['rotation_projector_degree']==2
    assert search['reference']['x']==published.tolist()
    assert search['final']['x'][2]==.56
    # Stationarity of the epigraph formulation in (a,b,t).
    end=search['final']
    a,b,_=end['x']
    assert all(lo+NEAR<z<hi-NEAR for z,(lo,hi) in zip([a,b],lib.BOUNDS[:2]))
    assert NEAR<end['epigraph']<2.-NEAR
    r=end['state']
    energy=np.asarray(r['values'][:16])
    stress=np.asarray(r['patch_maxima']).reshape(8,16)
    assert np.allclose(stress.max(0),r['values'][16:],rtol=1.e-10,atol=1.e-9)
    assert abs(stress.max()-end['vm_MPa'])<1.e-9 and abs(energy.max()-end['bending_Nm'])<1.e-10
    E=search['reference']['bending_Nm']
    S=search['reference']['vm_MPa']
    slack=np.r_[.99-energy/E,end['epigraph']-stress.ravel()/S]
    jac=np.column_stack([np.vstack((-np.array(r['gradient'][:16])/E,
                       -np.array(r['patch_gradient'])/S)),np.r_[np.zeros(16),np.ones(128)]])
    active=np.flatnonzero(slack<=NEAR)
    assert active.tolist()==search['active_rows']
    lam=np.asarray(search['multipliers'])
    stat=np.linalg.norm(np.array([0.,0.,1.])-jac[active].T@lam)
    comp=np.max(np.abs(slack[active]*lam))
    assert abs(slack.min()-search['minimum_slack'])<1.e-12 and slack.min()>-2.e-8
    assert lam.min()>=0 and stat<2.e-5 and comp<2.e-8
    assert abs(stat-search['stationarity_residual'])<1.e-12
    assert abs(comp-search['max_complementarity'])<1.e-12
    return active

def test(n,folder,rule):
    name={4:'4x3',6:'6x4'}[n]
    trial=('mean_' if rule=='mean' else '')+name
    path=folder/f'branch_check_{name}.json'
    out=read(path) if path.exists() else {}
    lib.CompactAssembly.endpoint_rule=rule
    m=Branch((n,3 if n==4 else 4),4)
    search=read(folder/f'search_{trial}.json')
    active=verify_search(search)
    assert search['rule']==rule and tuple(search['spans'])==m.spans
    for key,x in [('published',published),('optimized',np.array(search['final']['x']))]:
        data,sites=probes_spatial(m,x)
        v=np.asarray(data['values'])
        g=np.asarray(data['gradient'])
        peak=v[16:].max()
        critical=np.r_[np.where(v[:16]>=v[:16].max()*(1.-NEAR))[0],np.where(v[16:]>=peak*(1.-NEAR))[0]+16]
        e_rows=critical[critical<16]
        s_rows=[i for i,(tag,value) in enumerate(zip(sites['tags'],sites['values'])) if value>=peak*(1.-NEAR)]
        # Map each load-specific maximum to the same material station in
        # the positive and negative perturbations. Other near-active sites
        # of that load must be checked too, as their gradients can differ.
        ids={tuple(tag):j for j,tag in enumerate(sites['tags'])}
        selected=[ids[(i,*tag)] for i,tag in enumerate(data['tags'])]
        sg=np.asarray(sites['gradient'])
        sv=np.asarray(sites['values'])
        assert np.allclose(g[16:],sg[selected],rtol=1.e-5,atol=2.e-6)
        assert np.allclose(v[16:],sv[selected],rtol=1.e-10,atol=1.e-9)
        if key=='optimized':
            end=search['final']['state']
            assert np.allclose(v,end['values'],rtol=2.e-8,atol=1.e-8)
            for k in active:
                if k<16:
                    assert k in e_rows
                    ga=np.array(end['gradient'][k]);gb=g[k]
                else:
                    site=(int((k-16)%16),*end['sites'][k-16])
                    assert ids[site] in s_rows
                    ga=np.array(end['patch_gradient'][k-16]);gb=sg[ids[site]]
                assert np.linalg.norm(ga-gb)/max(1.e-10,np.linalg.norm(gb))<1.e-4
        checks=[]
        dirs=np.array([[1.,0.],[0.,1.],[1./np.sqrt(2),1./np.sqrt(2)]])
        for h in (2.e-4,1.e-4):
            rp=[resolved(m,x[:2]+h*d,sites['tags']) for d in dirs]
            rm=[resolved(m,x[:2]-h*d,sites['tags']) for d in dirs]
            p1=np.asarray([a['values'] for a in rp]).T
            m1=np.asarray([a['values'] for a in rm]).T
            expected=(n+3)*(m.spans[1]+3)*3-4
            assert all(all(rank==expected for rank in r['patch_ranks']) and
                       r['min_gap']>1.e-6 and r['residual']<2.e-8 for r in rp+rm)
            ps=np.asarray([a['site_values'] for a in rp]).T
            ms=np.asarray([a['site_values'] for a in rm]).T
            dsite=(ps-ms)/(2*h)
            cd=np.vstack(((p1[:16]-m1[:16])/(2*h),dsite[selected]))
            err=np.linalg.norm(cd[:,:2]-g,axis=1)/np.maximum(np.linalg.norm(cd[:,:2],axis=1),1.e-10)
            serr=np.linalg.norm(dsite[:,:2]-sg,axis=1)/np.maximum(1.e-10,np.linalg.norm(dsite[:,:2],axis=1))
            err_diag=(dsite[:,2]-sg@dirs[2])/np.maximum(1.e-10,np.linalg.norm(sg,axis=1))
            escalars=(cd[:16,2]-g[:16]@dirs[2])/np.maximum(1.e-10,np.linalg.norm(g[:16],axis=1))
            right=[];left=[];full=[];linear=[];scaled=[]
            for ip,active_g in [(0,g[e_rows]),(16,sg[s_rows])]:
                ff=slice(ip,ip+16)
                right.append((p1[ff].max(axis=0)-v[ff].max())/h)
                left.append((m1[ff].max(axis=0)-v[ff].max())/h)
                pred=active_g@dirs.T
                full.append(np.vstack([pred.max(axis=0),-pred.min(axis=0)]))
                initial=v[e_rows] if ip==0 else sv[s_rows]
                bias=(initial-initial.max())[:,None]/h
                prediction=np.vstack([(bias+pred).max(axis=0),(bias-pred).max(axis=0)])
                linear.append(prediction)
                denom=max(1.e-10,np.linalg.norm(active_g,axis=1).max())
                scaled.append(abs(prediction-np.vstack((right[-1],left[-1])))/denom)
            checks.append(dict(h=h,directions=dirs.tolist(),plus=rp,minus=rm,
                central_slopes_by_branch=cd.tolist(),relative_by_branch=err.tolist(),
                active_energy_max_relative_error=float(err[e_rows].max()),
                max_all_site_relative_error=float(serr.max()),
                active_row_max_relative_error=float(err[critical].max()),relative_by_site=serr.tolist(),
                active_site_max_relative_error=float(serr[s_rows].max()),
                max_scaled_combined_direction_error=float(max(abs(err_diag[s_rows]).max(),abs(escalars[e_rows]).max())),
                positive_step_slope=np.asarray(right).tolist(),negative_step_slope=np.asarray(left).tolist(),
                linearized_step_slope=np.asarray(linear).tolist(),scaled_step_discrepancy=np.asarray(scaled).tolist(),
                near_active_prediction=np.asarray(full).tolist()))
        rec=dict(centre=data,near_load_rows=critical.tolist(),rho_near=NEAR,sites=sites,near_global_sites=s_rows,checks=checks,
                 representative_site_indices=selected,rotation_projection_degree=lib.CompactAssembly.groin_rotation_degree,
                 central_definition="16 energies and 16 fixed representative sites. Each additional site is checked separately.",
                 secant_definition="Maxima after re-solving and reselecting all sites. Both secants use positive h in the denominator.",
                 prediction_definition="The linearized step slope includes the initial gaps among near-active values. The near-active prediction neglects these gaps.")
        out[rule+'_'+key]=rec
        save(path,out)
        print(name,rule,key,critical,len(s_rows),sites['max_active_load_relative_gradient_spread'],
              checks[-1]['active_row_max_relative_error'],checks[-1]['active_site_max_relative_error'],
              checks[-1]['max_scaled_combined_direction_error'],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('span',type=int)
    p.add_argument('--rule',choices=['segment','mean','both'],default='both')
    p.add_argument('--out',type=Path,default=Path('results'))
    x=p.parse_args()
    for k in ['segment','mean'] if x.rule=='both' else [x.rule]:
        test(x.span,x.out,k)
