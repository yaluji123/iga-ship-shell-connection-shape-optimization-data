"""Load-by-load diagnostics of the projected shell model. N, mm, MPa and N m."""
from profile_search import *
from support_audit import gr,kl,patterns
import csv
def compare(mesh,x,order=4,rule='segment',model_class=Fixed):
    lib.CompactAssembly.endpoint_rule=rule
    model=model_class(mesh,order)
    z=model.assemble(x)
    U,lu,D,res=model.solve(z)
    del lu
    states=U@gr.ALL
    disp=z['T']@states
    xyz=[]; area=[]; plan=[]; energy=[]; vm=[]; modes=[]
    for i,p in enumerate(z['patches']):
        sl=slice(*z["offsets"][i:i+2])
        local=disp[sl]
        B=z['bends'][i]
        k=B@local
        # Uniform 7.03 kPa and alternating 3.28 kPa components.
        A=.5*(k[:,:,5]+k[:,:,10]); B=.5*(k[:,:,5]-k[:,:,10])
        M=gr.THICKNESS**3/12*kl.C
        modes.append(.5*z['weights'][i][:,None]*np.stack([np.sum(A*(M@A.T).T,axis=1),
                     np.sum(B*(M@B.T).T,axis=1),2*np.sum(A*(M@B.T).T,axis=1)],axis=1)/1000.)
        xyz.append(p.gauss_xyz)
        area.append(z['weights'][i])
        c=p.spec.chart(p.gauss_uv,x)
        plan.append(model.quad*abs(np.cross(c[1],c[2])[:,2]))
        energy.append(.5*np.sum(k*((gr.THICKNESS**3/12*kl.C)@k),axis=1)*area[-1][:,None]/1000.)
        vm.append(kl.vm(np.moveaxis(p.gauss_stress@local,2,-1)).max(axis=1))
    X=np.vstack(xyz);v=np.vstack(vm);P=np.concatenate(plan);E=np.vstack(energy)
    assert abs(P.sum()-3984375.)<1e-6
    dist=np.linalg.norm(X[:,None,:2]-gr.CORNERS[None,:,:2]*.9375,axis=2)
    r=dist.min(axis=1)
    def avg(R):
        weights=P[:,None]*np.maximum(0.,1-(dist/R)**2)**2
        return ((weights/weights.sum(axis=0)).T@v).max(0)
    mean1,mean2=avg(100),avg(200)
    anc=gr.support_motion(mesh,0,True,x)[1]
    uv=np.vstack((states,np.zeros(16)))[anc]
    force=gr.TIE_E*np.pi*gr.TIE_DIAMETER**2/4.*(x[2]*.001+np.einsum('ij,ijk->ik',np.roll(gr.CORNERS,-1,0)-gr.CORNERS,np.roll(uv,-1,0)-uv)/4.e6)
    out=[]
    for j,pat in enumerate(patterns):
        i=np.argmax(v[:,j]); pos=X[i]
        out.append(dict(mesh='%dx%d'%mesh,load=pat,peak_MPa=v[i,j],x_mm=pos[0],y_mm=pos[1],z_mm=pos[2],x_fold_mm=1000-abs(pos[0]),y_fold_mm=1000-abs(pos[1]),r_mm=r[i],peak_r100_MPa=max(v[r>=100,j]),peak_r200_MPa=max(v[r>=200,j]),mean100_MPa=mean1[j],mean200_MPa=mean2[j],energy_Nm=E[:,j].sum(),E0_100_Nm=E[r<100,j].sum(),E100_200_Nm=E[(r>=100)&(r<200),j].sum(),E200_inf_Nm=E[r>=200,j].sum(),tie_min_N=min(force[:,j]),tie_max_N=max(force[:,j]),tie_E_N=force[0,j],tie_N_N=force[1,j],tie_W_N=force[2,j],tie_S_N=force[3,j],res_rel=res,rank=z['patches'][0].spectral_status['rank'],dofs=z['patches'][0].dofs,discarded_flux=max(max(c['rigid_trace_rel']) for dd in z['diagnostics'] for c in dd['calibrations'])))
    m=np.vstack(modes)
    split=[]
    for name,select in [('all',r>=0),('0_100',r<100),('100_200',(r>=100)&(r<200)),('200_inf',r>=200)]:
        u,b,c=m[select].sum(0);t=E[select].sum(0)
        assert abs(u+b+c-t[5])<1.e-10 and abs(u+b-c-t[10])<1.e-10
        split.append(dict(mesh='%dx%d'%mesh,region=name,uniform_703_Nm=u,alternating_Nm=b,cross_Nm=c,total_0101_Nm=t[5],total_1010_Nm=t[10]))
    return out,split
def dump(f,records):
    with open(f,'w',newline='',encoding='utf8') as h:
        writer=csv.DictWriter(h,fieldnames=records[0].keys())
        writer.writeheader();writer.writerows(records)
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--mesh',nargs='+',default=['4x3','6x4','8x6','12x8'])
    cli.add_argument('--inputs',type=Path,default=Path('results'))
    cli.add_argument('--out',type=Path,default=Path('diagnostics'))
    cli.add_argument('--previous',type=Path,default=Path('diagnostics/previous_search_6x4.json'))
    a=cli.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    rec=[];spl=[]
    for mesh in a.mesh:
        for treatment,degree in [('original',None),('quadratic',2)]:
            lib.CompactAssembly.groin_rotation_degree=degree
            for name,x in [('reference',published),('prior',np.asarray(read(a.previous)['final']['x'])),('6x4',np.asarray(read(a.inputs/'search_6x4.json')['final']['x']))]:
                t=time.time()
                group,parts=compare(tuple(map(int,mesh.split('x'))),x)
                for g in group+parts:g.update(design=name,treatment=treatment)
                rec.extend(group);spl.extend(parts)
                dump(a.out/'iga_probe.csv',rec);dump(a.out/'iga_modes.csv',spl)
                print(name,treatment,mesh,'time',round(time.time()-t,2),'0000',group[0]['peak_MPa'],'0101',group[5]['energy_Nm'],'alternating',parts[0]['alternating_Nm'],flush=True)
