"""Directional checks isolating only the contribution of the changing support.
The full gradient including all geometric terms is checked by verify_branches.py.
"""
from support_audit import *
def check(spans,design,rule):
    model=Fixed(spans,4)
    model.audit_full=True
    lib.CompactAssembly.endpoint_rule=rule
    system=model.assemble(design)
    K,f=model.unconstrained
    T,anchor,deriv=gr.support_motion(spans,0,True,design,True)
    assert deriv[1].nnz==0 and deriv[2].nnz==0
    Ta=deriv[0]
    U,lu,D,resid=model.solve(system)
    dR=Ta.T@(K@(T@U)-f)+T.T@(K@(Ta@U))
    dU=-D[:,None]*linalg.lu_solve(lu,D[:,None]*dR)
    Y=(T@U)@gr.ALL;Ya=(Ta@U+T@dU)@gr.ALL
    # Compare energy and stresses at fixed physical sample identities.
    _,tags=vm_cases(system,Y)
    de=np.zeros(16);ds=np.zeros(16)
    for i,part in enumerate(system['patches']):
        sl=slice(*system['offsets'][i:i+2])
        B=system['bends'][i];H=gr.THICKNESS**3/12*kl.C
        de+=system['weights'][i]@np.sum((H@(B@Y[sl]))*(B@Ya[sl]),axis=1)/1000.
        for j,(ii,q,face) in enumerate(tags):
            if i!=ii:continue
            row=part.gauss_stress[q,face]
            ds[j]=kl.vm_gradient(row@Y[sl,j])@row@Ya[sl,j]
    kt,pre=gr.tie_operators(T.shape[1],anchor,design[2])
    def perturb(h):
        P,_=gr.support_motion(spans,0,True,design+np.array([h,0.,0.]))
        F=P.T@f;F[:,0]+=pre
        ss=dict(system,T=P,K=(P.T@(P.T@K).T).T+kt,F=F)
        W=model.solve(ss)[0]
        return P@W@gr.ALL,selected_response(ss,W,tags)[0]
    result=dict(mesh=spans,rule=rule,design=list(design),support_dE_da=de.tolist(),support_dVM_da=ds.tolist(),checks=[])
    for h in (.001,.0005,.0001):
        plus=perturb(h);minus=perturb(-h)
        dy=(plus[0]-minus[0])/(2*h)
        df=(plus[1]-minus[1])/(2*h)
        def err(a,b):return float(linalg.norm(a-b)/max(1.e-18,linalg.norm(a)))
        result['checks'].append(dict(step=h,displacement=err(Ya,dy),energy=err(de,df[:16]),peak_branch=err(ds,df[16:]),
           max_absolute_stress_error=maxabs(ds-df[16:]),central=df.tolist()))
    return result
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--inputs',type=Path,default=Path('results'));p.add_argument('--out',type=Path,default=Path('checks'))
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    results=[]
    for rule in ('segment','mean'):
        for n,m in [(4,3),(6,4)]:
            tag=('mean_' if rule=='mean' else '')+f'{n}x{m}'
            for b in [published,np.array(read(args.inputs/('search_'+tag+'.json'))['final']['x'])]:
                out=check((n,m),b,rule);results.append(out)
                print(tag,[(c['step'],c['displacement'],c['energy'],c['peak_branch']) for c in out['checks']],flush=True)
    save(args.out/'support_variation.json',results)
