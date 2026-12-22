"""Recover the two IGA face stresses at the plan positions of the FE Gauss points."""
from profile_search import *
from support_audit import gr, kl, patterns
import csv

def dump(f,records):
    with open(f,'w',newline='',encoding='utf8') as h:
        writer=csv.DictWriter(h,fieldnames=records[0].keys())
        writer.writeheader();writer.writerows(records)

import hawkins_independent as h
def match(name,design,mesh,n,include_native=False):
    M=Fixed(mesh,4)
    S=M.assemble(design)
    U=M.solve(S)[0]
    state=S['T']@U@gr.ALL
    if include_native:
        from epigraph import vm_cases,selected_response
        native,tags=vm_cases(S,state)
        energy=selected_response(S,U,tags)[0][:16]
    xyz,conn,_,pads=h.build_mesh(n,n,design[:2],1.3,'projected_x')
    plan,_,basis=h.cell_measures(xyz,conn)
    flex=~np.all(np.isin(conn,np.concatenate(list(pads.values()))),axis=1)
    pts=np.einsum('ab,ebd->ead',basis,xyz[conn[flex]-1]).reshape(-1,3)
    pos=pts[:,:2]-1000.
    side=np.argmax(pos@np.array([[0.,-1.],[1.,0.],[0.,1.],[-1.,0.]]).T,axis=1)
    count=np.zeros(len(pts),int)
    vals=np.zeros((len(pts),16))
    err=0.
    for i,p in enumerate(S['patches']):
        xy=pos@gr.ROT[i//2]
        keep=np.where((side==i//2)&((xy[:,0]>0)==(i%2==1)))[0]
        assert len(keep)==4*n*n
        X=1000-abs(xy[keep,0]);v=(1000+xy[keep,1])/X
        xi=(np.sqrt(.12**2+3.52*(X-62.5)/937.5)-.12)/1.76
        uv=np.column_stack([xi,v])
        assert uv.min()>0 and uv.max()<1
        local=state[slice(*S['offsets'][i:i+2])]
        # The local chart and basis are common under quarter turns. Evaluate
        # stress in small blocks to keep the memory footprint bounded.
        for k in range(0,len(keep),256):
            idx=keep[k:k+256]
            x,r=p.stress_rows(uv[k:k+256])
            err=max(err,abs(x[:,:2]-pos[idx]).max())
            vals[idx]=kl.vm(np.moveaxis(r@local,2,-1)).max(1)
            count[idx]+=1
    assert (count==1).all() and err<1.e-8
    d=np.linalg.norm(pos[:,None]-gr.CORNERS[None]*.9375,axis=2)
    w=plan[flex].ravel()[:,None]*np.maximum(0,1.-(d/100)**2)**2
    reg=(w.T@vals/w.sum(0)[:,None]).max(0)
    results=[dict(shape=name,mesh='%dx%d'%mesh,fe_elements=12*n*n,load=pat,peak_MPa=vals[:,j].max(),
         r_mm=d[vals[:,j].argmax()].min(),mean100_MPa=reg[j],max_plan_error_mm=err,count=len(vals))
         for j,pat in enumerate(patterns)]
    if include_native:
        for j,row in enumerate(results):
            row.update(native_peak_MPa=native[j],energy_Nm=energy[j])
    return results
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--inputs',type=Path,default=Path('common_search'))
    cli.add_argument('--out',type=Path,default=Path('diagnostics'))
    a=cli.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    out=[]
    for mesh in [(8,6),(12,8)]:
        for name in ('reference','6x4'):
            x=published if name=='reference' else np.array(read(a.inputs/'search_6x4.json')['final']['x'])
            b=match(name,x,mesh,32)
            print(b[0],flush=True)
            out.extend(b)
            dump(a.out/'common_plan.csv',out)
