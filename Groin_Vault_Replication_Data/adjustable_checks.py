"""Verify the supplementary coupled shape/prestrain cases independently."""
from adjustable import *
from support_audit import test
from cross_staged import evaluate
def check(mode,out,main):
    x=read(out/f'{mode}_opt.json')
    b=np.array(x['final']['x'])
    assert x['success'] and x['minimum_margin']>-2.e-8
    lib.CompactAssembly.endpoint_rule='segment'
    m=JointSearch((6,4),4)
    rec=m.probes(b,True)
    val=np.array(rec['values']);g=np.asarray(rec['gradient'])
    df=np.array([ (np.array(m.probes(b+v)['values'])-np.array(m.probes(b-v)['values']))/2.e-4 for v in .0001*np.eye(3)]).T
    indices=x['active_rows']
    err=np.linalg.norm(df-g,axis=1)/np.linalg.norm(df,axis=1)
    audits=test((6,4),b,'segment')
    assert max(audits['worst'].values())<1.e-6
    for rec in audits['cases']:
        j=int(rec['load'],2)
        assert abs(rec['peak_MPa']-val[16+j])<1.e-6
        assert abs(rec['energy_Nm']-val[j])<1.e-7
    check=dict(optimum=b.tolist(),near_active_rows=indices,finite_difference=df.tolist(),relative_errors=err.tolist(),max_active_error=max(err[indices]),support_checks=audits)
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
