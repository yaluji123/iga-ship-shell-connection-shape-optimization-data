"""Optimize the vault for bending energy alone, starting from a fitted parabola."""
from split_search import *
from pathlib import Path
import time
def search(n,mode,out):
    spans=(n,{4:3,6:4,8:6}[n])
    lib.CompactAssembly.endpoint_rule='segment'
    m=Split(spans,4);m.ndesign=3;m.objective=mode
    x0,err=lib.groin_iga.cubic_from_parabola()
    def eval_x(x,der=False):
        if mode=='case':
            r=m.probes(x,der)
            return np.array(r['values'][:16]),np.array(r['gradient'][:16]) if der else None
        key=tuple(x)
        if key in m.cache and (not der or m.cache[key][1] is not None):return m.cache[key]
        s=m.assemble(x);U,lu,D,res=m.solve(s)
        value,_,G,*_=m.energy(s,U,detail=der)
        g=None
        if der:
            adj=linalg.lu_solve(lu,G*D[:,None],trans=1,check_finite=False)*D[:,None]
            def partial(y):
                a=m.assemble(y)
                return m.energy(a,U)[0]+np.sum(adj*(a['F']-a['K']@U))
            g=np.array([[(partial(x+dx)-partial(x-dx))/(2e-4) for dx in np.eye(3)*1e-4]])
        m.cache[key]=(np.array([value]),g)
        return m.cache[key]
    def record(x):
        s=m.assemble(x);U,_,_,res=m.solve(s)
        _,by_case,_,_,_,local=m.energy(s,U)
        peaks,_=vm_cases(s,s['T']@U@ALL)
        return dict(x=list(x),energy_by_case_Nm=by_case.tolist(),peak_by_case_MPa=peaks.tolist(),case=float(max(by_case)),envelope=float(local),residual=res,gap=s['gap'])
    t0=time.time(); hist=[]
    ref=record(published);start=record(x0);base=start[mode]
    def fun(z):return z[3]
    def mar(z):return z[3]-eval_x(z[:3])[0]/base
    def jac(z):
        g=eval_x(z[:3],True)[1]
        return np.column_stack((-g/base,np.ones(len(g))))
    def cb(z):
        hist.append(z.tolist());print(n,mode,len(hist),z,round(time.time()-t0,2),flush=True)
    sol=minimize(fun,np.r_[x0,1.],jac=lambda z:np.array([0.,0.,0.,1.]),callback=cb,method='SLSQP',bounds=lib.BOUNDS+[(0,2)],constraints=[dict(type='ineq',fun=mar,jac=jac)],options=dict(ftol=2e-8,maxiter=40))
    x=sol.x[:3];opt=record(x)
    actual,g=eval_x(x,True)
    h=1e-5
    fd=np.column_stack([(eval_x(x+v)[0]-eval_x(x-v)[0])/(2*h) for v in np.eye(3)*h])
    result=dict(mesh=spans,mode=mode,initial=start,published=ref,parabolic_fit_error_mm=err,final=opt,iterations=hist,success=bool(sol.success),message=sol.message,minimum_margin=float(min(mar(sol.x))),adjoint=g.tolist(),fd_step=h,finite_difference=fd.tolist(),relative_error=float(np.linalg.norm(g-fd)/np.linalg.norm(fd)))
    save(out/(mode+'_'+str(n)+'.json'),result)
    print(sol.success,ref[mode],start[mode],opt[mode],result['relative_error'],flush=True)
if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('n',type=int);cli.add_argument('mode',choices=['case','envelope']);cli.add_argument('--out',type=Path,required=True)
    args=cli.parse_args();args.out.mkdir(exist_ok=True,parents=True)
    search(args.n,args.mode,args.out)
