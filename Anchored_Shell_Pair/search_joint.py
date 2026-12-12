"""Two-coefficient compliance and KS searches, shape and response checks."""
from anchored import *
from time import perf_counter
LIMIT=36.
def responses(d): return np.array([d["C_Nmm"],d["KS_MPa"],d["area_mm2"]])
def trace_row(r):
    return {k:v for k,v in r.items() if k not in ("path_vm_MPa","weights_mm","calibrations")}
def run(level,obj,verify=True):
    now=perf_counter()
    history=[]
    @lru_cache(None)
    def data(key):
        out=state(np.array(key)*LIMIT,level,True,False)
        history.append(out)
        return out
    initial=data((0.,0.))
    ref=responses(initial)
    def all_y(x):
        r=data(tuple(x))
        return responses(r)/ref,np.asarray(r['jac'])*LIMIT/ref[:,None]
    def F(x):return 10*(all_y(x)[0][obj]-1)
    def dF(x):return 10*all_y(x)[1][obj]
    other=[1-obj,2]
    def g(x): return np.r_[1-x@x,1-all_y(x)[0][other]]
    def dg(x): return np.vstack([-2*x,-all_y(x)[1][other,:]])
    res=optimize.minimize(F,np.zeros(2),method='SLSQP',jac=dF,
        bounds=[(-1.,1.)]*2,constraints={'type':'ineq','fun':g,'jac':dg},
        options=dict(ftol=1.e-9,maxiter=30))
    a=np.asarray(res.x)
    active=np.where(g(a)<1.e-6)[0]
    mat=dg(a)[active].T
    lam,rs=optimize.nnls(mat,dF(a)) if active.size else (np.array([]),linalg.norm(dF(a)))
    result=dict(level=level,spans=LEVELS[level],objective=['C','KS'][obj],success=bool(res.success),
        message=res.message,iterations=int(res.nit),margins=g(a).tolist(),multipliers=lam.tolist(),
        stationarity=float(rs),initial=state(np.zeros(2),level,True),final=state(a*LIMIT,level,True),
        history=history,trace_extension=[s[1] for s in EXT])
    print('RESULT',level,obj,res.success,res.nit,a*LIMIT,g(a),rs,resp(result),round(perf_counter()-now,2),flush=True)
    if verify:
        checks=[]
        for loc,b in [('initial',np.zeros(2)),('middle',a*LIMIT/2),('final',a*LIMIT)]:
            curr=state(b,level,True)
            for h in [.08,.04,.02,.01]:
                plus=np.column_stack([responses(state(b+d,level,False,False)) for d in np.eye(2)*h])
                minus=np.column_stack([responses(state(b-d,level,False,False)) for d in np.eye(2)*h])
                central=(plus-minus)/(2*h)
                err=linalg.norm(central-curr['jac'],axis=1)/linalg.norm(central,axis=1)
                checks.append(dict(point=loc,h_mm=h,central=central.tolist(),plus=plus.tolist(),minus=minus.tolist(),adjoint=curr['jac'],rel_error=err.tolist()))
            print(loc,err,flush=True)
        result.update(checks=checks)
    return result
def resp(r): return np.round((1-responses(r['final'])/responses(r['initial']))*100,5)
def write(name,values):
    Path(name+'.json').write_text(json.dumps(values,indent=2,allow_nan=False),encoding='utf8')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--mesh',type=int,default=0)
    p.add_argument('--objective',choices=('C','KS'),default='C')
    p.add_argument('--cross',action='store_true')
    p.add_argument('--extension',choices=('minimum','quadratic'),default='minimum')
    x=p.parse_args()
    select_extension(x.extension)
    prefix='' if x.extension=='minimum' else 'quadratic_'
    if not x.cross:
        result=run(x.mesh,int(x.objective=='KS'))
        write(prefix+'opt_'+x.objective+'_'+str(x.mesh),result)
    else:
        des={'reference':np.zeros(2)}
        for f in sorted(Path('.').glob(prefix+'opt_*.json')):
            des[f.stem]=np.asarray(json.loads(f.read_text())['final']['beta_mm'])
        z={}
        for l in range(3):
            z[l]={}
            for k,b in des.items():
                y=state(b,l)
                z[l][k]=y
                print(l,k,responses(y),y["path_peak_MPa"],y["min_gap"],y["nullities"],y['residual'],flush=True)
        write(prefix+'cross_iga',z)
