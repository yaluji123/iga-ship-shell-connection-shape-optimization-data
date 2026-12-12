"""Check perturbed equilibria against load-specific and spatially resolved derivatives."""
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
    return dict(values=val.tolist(),tags=tags,residual=res,site_values=out)
def test(n,folder,rule):
    name={4:'4x3',6:'6x4'}[n]
    trial=('mean_' if rule=='mean' else '')+name
    path=folder/f'branch_check_{name}.json'
    out=read(path) if path.exists() else {}
    lib.CompactAssembly.endpoint_rule=rule
    m=Branch((n,3 if n==4 else 4),4)
    search=read(folder/f'search_{trial}.json')
    for key,x in [('published',published),('optimized',np.array(search['final']['x']))]:
        data,sites=probes_spatial(m,x)
        v=np.asarray(data['values'])
        g=np.asarray(data['gradient'])
        peak=v[16:].max()
        critical=np.r_[np.where(v[:16]>=v[:16].max()*(1.-NEAR))[0],np.where(v[16:]>=peak*(1.-NEAR))[0]+16]
        e_rows=critical[critical<16]
        s_rows=[i for i,(tag,value) in enumerate(zip(sites['tags'],sites['values'])) if value>=peak*(1.-NEAR)]
        checks=[]
        dirs=np.array([[1.,0.],[0.,1.],[1./np.sqrt(2),1./np.sqrt(2)]])
        for h in (2.e-4,1.e-4):
            rp=[resolved(m,x[:2]+h*d,sites['tags']) for d in dirs]
            rm=[resolved(m,x[:2]-h*d,sites['tags']) for d in dirs]
            p1=np.asarray([a['values'] for a in rp]).T
            m1=np.asarray([a['values'] for a in rm]).T
            cd=(p1-m1)/(2*h)
            err=np.linalg.norm(cd[:,:2]-g,axis=1)/np.maximum(np.linalg.norm(cd[:,:2],axis=1),1.e-10)
            ps=np.asarray([a['site_values'] for a in rp]).T
            ms=np.asarray([a['site_values'] for a in rm]).T
            dsite=(ps-ms)/(2*h)
            sg=np.asarray(sites['gradient'])
            serr=np.linalg.norm(dsite[:,:2]-sg,axis=1)/np.maximum(1.e-10,np.linalg.norm(dsite[:,:2],axis=1))
            err_diag=(dsite[:,2]-sg@dirs[2])/np.maximum(1.e-10,np.linalg.norm(sg,axis=1))
            escalars=(cd[:16,2]-g[:16]@dirs[2])/np.maximum(1.e-10,np.linalg.norm(g[:16],axis=1))
            right=[];left=[];full=[]
            for ip,active_g in [(0,g[e_rows]),(16,sg[s_rows])]:
                ff=slice(ip,ip+16)
                right.append((p1[ff].max(axis=0)-v[ff].max())/h)
                left.append((m1[ff].max(axis=0)-v[ff].max())/h)
                pred=active_g@dirs.T
                full.append(np.vstack([pred.max(axis=0),-pred.min(axis=0)]))
            checks.append(dict(h=h,directions=dirs.tolist(),plus=rp,minus=rm,
                central_slopes_by_branch=cd.tolist(),relative_by_branch=err.tolist(),
                active_row_max_relative_error=float(err[critical].max()),relative_by_site=serr.tolist(),
                active_site_max_relative_error=float(serr[s_rows].max()),
                max_scaled_combined_direction_error=float(max(abs(err_diag[s_rows]).max(),abs(escalars[e_rows]).max())),
                right_derivative=np.asarray(right).tolist(),left_step_slope=np.asarray(left).tolist(),
                near_active_prediction=np.asarray(full).tolist()))
        rec=dict(centre=data,near_load_rows=critical.tolist(),rho_near=NEAR,sites=sites,near_global_sites=s_rows,checks=checks)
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
