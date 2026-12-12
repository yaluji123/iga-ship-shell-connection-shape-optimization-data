"""Verify the supplementary coupled shape/prestrain cases independently."""
from split_search import *
from support_audit import test
from cross_staged import evaluate
def check(mode,out,main):
    x=read(out/f'{mode}_opt.json')
    b=np.array(x['final']['x'])
    assert x['success'] and x['minimum_margin']>-2.e-8
    lib.CompactAssembly.endpoint_rule='segment'
    m=Split((6,4),4);m.ndesign=3
    rec=m.probes(b,True)
    val=np.array(rec['values'])
    assert np.max(abs(val-np.array(x['final']['values'])))<1e-6
    g=np.vstack([rec['gradient'][:16],rec['patch_gradient']])
    sites=rec['sites']
    def measure(y):
        sys=m.assemble(y);U=m.solve(sys)[0];u=sys['T']@U@ALL
        energy=selected_response(sys,U,rec['tags'])[0][:16]
        vm=[]
        for n,(i,q,f) in enumerate(sites):
            sl=slice(*sys['offsets'][i:i+2])
            vm.append(lib.kl.vm(sys['patches'][i].gauss_stress[q,f]@u[sl,n%16]))
        return np.r_[energy,vm]
    pairs=np.asarray([[measure(b+v),measure(b-v)] for v in np.eye(3)*.0001])
    df=((pairs[:,0]-pairs[:,1])/.0002).T
    indices=x['active_rows']
    err=np.linalg.norm(df-g,axis=1)/np.maximum(np.linalg.norm(df,axis=1),1.e-12)
    audits=test((6,4),b,'segment')
    assert max(audits['worst'].values())<1.e-6
    for rec in audits['cases']:
        j=int(rec['load'],2)
        assert abs(rec['peak_MPa']-val[16+j])<1.e-6
        assert abs(rec['energy_Nm']-val[j])<1.e-7
    check=dict(fixed_sites=sites,perturbations=pairs.tolist(),step=.0001,optimum=b.tolist(),near_active_rows=indices,finite_difference=df.tolist(),relative_errors=err.tolist(),max_active_error=max(err[indices]),support_checks=audits)
    save(out/f'{mode}_checks.json',check)
    print(mode,b,max(err[indices]),flush=True)
    refs=read(main/'fe_reference.json')['mesh_results']
    values={}
    for n in [16,24,32]:
        row=evaluate(n,*b[:2],[b[-1]],"SparseGeneral")[str(b[-1])]
        ref=refs[str(n)]['0.56']
        p=row['max_von_mises']['value_MPa']/ref['max_von_mises']['value_MPa']
        u=row['case_total_max_N_m']/ref['case_total_max_N_m']
        row.update(stress_ratio=p,energy_ratio=u)
        values[str(n)]=row
        print('FE',n,mode,p,u,flush=True)
        save(out/f'{mode}_fe.json',values)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['stress','energy'])
    p.add_argument('--out',type=Path,default=Path('adjustable'))
    p.add_argument('--main',type=Path,default=Path('results'))
    args=p.parse_args()
    check(args.mode,args.out,args.main)
