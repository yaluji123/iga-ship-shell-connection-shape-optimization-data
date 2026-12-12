"""Re-solve at perturbed shapes. Hold each tagged face and plan position fixed for its derivative."""
from matched_search import *
from verify_branches import verify_search
from support_audit import test
def evaluate(z,m):
    x=np.array(z['x']);tags=z['sites']
    gradient=np.vstack([z['gradient'][:16],z['patch_gradient']])
    def values(y):
        s=m.fixed_sites(y,tags);U,_,_,res=m.solve(s)
        assert res<2.e-8
        v=s['T']@U@ALL
        e=selected_response(s,U,z['tags'])[0][:16]
        a=[]
        for j,(i,q,f) in enumerate(tags):
            H=s['patches'][i].gauss_stress[q,f]
            a.append(lib.kl.vm(H@v[slice(*s['offsets'][i:i+2]),j%16]))
        return np.r_[e,a]
    y=np.r_[z['values'][:16],z['patch_maxima']]
    assert np.max(abs(values(x)-y))<1e-7
    subset=np.r_[y[:16]>=max(y[:16])*(1-1e-6),y[16:]>=max(y[16:])*(1-1e-6)]
    result=[]
    for h in (2.e-4,1.e-4):
        diff=np.asarray([[values(x+v),values(x-v)] for v in h*np.eye(3)[:2]])
        d=((diff[:,0]-diff[:,1])/(2*h)).T
        rel=np.linalg.norm(gradient-d,axis=1)/np.maximum(1.e-10,np.linalg.norm(d,axis=1))
        result.append(dict(step=h,perturbations=diff.tolist(),central=d.tolist(),relative_errors=rel.tolist(),max_near_envelope=max(rel[subset]),max_all=max(rel)))
    return result
if __name__=='__main__':
    f=Path('common_search');o=read(f/'search_6x4.json')
    verify_search(o)
    lib.CompactAssembly.endpoint_rule='segment'
    # Obtain the gradients at the initial shape from the differentiated evaluation.
    m=Matched((6,4),4)
    k=next(k for k in o['history'] if k['x']==o['reference']['x'] and 'patch_gradient' in k)
    report={}
    for label,v in [('initial',k),('final',o['final']['state'])]:
        report[label]=evaluate(v,m)
        print(label,[(p['max_near_envelope'],p['max_all']) for p in report[label]],flush=True)
        save(f/'fixed_site_checks.json',report)
    a=test((6,4),np.asarray(o['final']['x']),'segment')
    assert max(a['worst'].values())<1.e-6
    save(f/'gauge_native.json',a)
