"""Check derivatives on fixed load branches and measure changes in the active pattern."""
from split_search import *
import sys
folder=Path(sys.argv[1])
m=Split((4,3),4);m.objective='envelope';lib.CompactAssembly.endpoint_rule='segment'
def terms(s,U):
    state=(s['T']@U)@ALL
    C=lib.kl.C*lib.groin_iga.THICKNESS**3/12.
    rows=[]
    for i,(B,w) in enumerate(zip(s['bends'],s['weights'])):
        k=B@state[slice(*s['offsets'][i:i+2])]
        rows.append(.0005*w[:,None]*np.sum(k*(C@k),axis=1))
    return np.vstack(rows)
def test(x):
    x=np.array(x);s=m.assemble(x);U,lu,D,_=m.solve(s)
    value,_,G,*_=m.energy(s,U,True)
    adj=linalg.lu_solve(lu,G*D[:,None],trans=1,check_finite=False)*D[:,None]
    idx=terms(s,U).argmax(1)
    def score(y):
        a=m.assemble(y)
        v=m.solve(a)[0]
        t=terms(a,v)
        fixed=lambda vals:np.take_along_axis(vals,idx[:,None],axis=1).sum()
        return np.array([fixed(terms(a,U))+np.sum(adj*(a['F']-a['K']@U)),fixed(t),t.max(1).sum(),(idx!=t.argmax(1)).sum()])
    result={}
    for h in [1e-4,1e-5]:
        pos,neg=[np.array([score(x+dx) for dx in np.eye(3)*delta]) for delta in (h,-h)]
        grad=((pos-neg)/(2*h)).T
        result[str(h)]=dict(fixed_adjoint=grad[0].tolist(),fixed_re_solve=grad[1].tolist(),max_fixed_error=float(max(abs(grad[1]-grad[0]))),unrestricted_central=grad[2].tolist(),plus=((pos[:,2]-value)/h).tolist(),minus=((neg[:,2]-value)/h).tolist(),sites_changed_plus=pos[:,3].tolist(),sites_changed_minus=neg[:,3].tolist())
    print(x,result['1e-05'],flush=True)
    return result
save(folder/'branch_check.json',{f:test(read(folder/(f+'.json'))['final']['x']) for f in ('envelope_4','discrete')})
