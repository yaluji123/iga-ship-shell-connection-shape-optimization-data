from pathlib import Path
import csv,os,sys
g=Path(__file__).resolve().parent
root=g/'sampling'
root.mkdir(exist_ok=True)

sys.path.insert(0,str(g))
from rank_evaluation import profile, labels, Fixed, gr, np, lib
from epigraph import vm_cases, selected_response
os.chdir(g)
def points(n,grade):
    gauss=(1+np.array([-1,1])/np.sqrt(3))/2
    cuts=62.5+937.5*np.linspace(0.,1.,n+1)**grade
    x=(cuts[:-1,None]+np.diff(cuts)[:,None]*gauss[None,:]).ravel()
    v=((np.arange(n)[:,None]+gauss[None,:])/n).ravel()
    X,V=[z.ravel() for z in np.meshgrid(x,v,indexing='ij')]
    U=2*((X-62.5)/937.5)/(.12+np.sqrt(.12**2+3.52*(X-62.5)/937.5))
    plan=X*np.repeat(np.diff(cuts),4*n)/(4*n)
    assert abs(np.sum(plan)-.5*(1000.**2-62.5**2))<1.e-6
    return np.column_stack((U,V)),np.hypot(X-62.5,V*X-62.5),plan
def run(mesh,k):
    lib.CompactAssembly.endpoint_rule='segment'
    m=Fixed(mesh,4); x=profile(k)
    s=m.assemble(x);u,_,_,res=m.solve(s); state=s['T']@u@gr.ALL
    pk,tags=vm_cases(s,state)
    e=selected_response(s,u,tags)[0][:16]
    assert res<1e-6
    rec=[]
    for n,grade in [(16,1.3),(24,1.3),(32,1.3),(32,1.),(32,1.65)]:
        uv,radius,plan=points(n,grade)
        allvals=[];xy=[]
        peak=np.zeros(16);loc=np.zeros(16)
        for ix,p in enumerate(s['patches']):
            samples=[]
            y=state[slice(*s['offsets'][ix:ix+2])]
            for j in range(0,len(uv),384):
                pts,H=p.stress_rows(uv[j:j+384])
                xx,yy,tt=np.moveaxis(H@y,2,0)
                v=np.sqrt(xx*xx+yy*yy-xx*yy+3*tt*tt).max(axis=1)
                samples.append(v);xy.append(pts[:,:2])
                mask=v.max(axis=0)>peak
                peak=np.maximum(peak,v.max(axis=0))
                loc[mask]=radius[j+v.argmax(axis=0)[mask]]
            allvals.append(np.vstack(samples))
        dsq=np.sum((np.vstack(xy)[:,None,:]-.9375*gr.CORNERS[None,:,:])**2,axis=2)
        av=[]
        for R in (100.,200.):
            w=np.tile(plan,8)[:,None]*np.maximum(0.,1.-dsq/(R*R))**2
            av.append(((w.T@np.vstack(allvals))/w.sum(axis=0)[:,None]).max(0))
        if n==32 and grade==1.3:
            disk=[z for z in csv.DictReader(open(f'common_search/station_{k}.csv')) if z['mesh']=='%dx%d'%mesh and z['rotational_penalty']=='quadratic']
            assert len(disk)==16
            for v,field in [(peak,'peak_MPa'),(pk,'native_peak_MPa'),(e,'energy_Nm'),(av[0],'mean100_MPa')]:
                err=max(abs(v-np.array([float(t[field]) for t in disk])))
                assert err<1e-6,(field,err)
        for j in range(16):rec.append(['%dx%d'%mesh,k,n,grade,format(j,'04b'),peak[j],loc[j],pk[j],e[j],res,av[0][j],av[1][j]])
        print(mesh,k,n,grade,round(peak.max(),4),round(loc[peak.argmax()],3),flush=True)
    return rec
if __name__=='__main__':
    records=[]
    for mesh in [(8,6),(12,8)]:
        for k in labels:
            records.extend(run(mesh,k))
            with (root/'evaluation.csv').open('w',encoding='utf8',newline='') as h:
                writer=csv.writer(h);writer.writerow('grid,profile,n,grade,load,peak_MPa,control_r_mm,native_MPa,energy_Nm,rel_residual,mean100_MPa,mean200_MPa'.split(','));writer.writerows(records)


