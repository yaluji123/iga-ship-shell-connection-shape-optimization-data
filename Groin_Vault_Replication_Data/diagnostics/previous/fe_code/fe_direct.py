"""Verify selected finite element combinations with one static solve per case."""
from fe_probe import *

def check(n,design,ab):
    pos,plan,area,pad,obs,(base,prestress,increments,checks)=solve(n,*ab)
    xyz,el,quarters,pads=h.build_mesh(n,n,ab,1.3,"projected_x")
    shape=h.cell_measures(xyz,el)[2]
    model=(xyz,el,quarters,pads,plan,area,shape)
    for k in [0,5,15]:
        mask=MASKS[k]
        full={q for q,b in zip(QUADRANTS,mask) if b}
        direct,disp,force,residual=h.solve(ops,model,full,'free_yaw','outer_corner',210000.,.00056)
        ops.wipe()
        combined=base+.56*prestress+np.einsum("i,iegf->egf",mask,increments)
        f=np.array(obs.f)
        ft=f[0]+.56*(f[1]-f[0])+np.einsum('i,ij->j',mask,f[2:]-f[0])+210000.*np.pi*h.TIE_DIAMETER**2/4.*.00056
        match=force[[1,2,3,0]]
        def rel(a,b):return np.linalg.norm(a-b)/np.linalg.norm(a)
        def stat(c):
            m=c[:,:,3:]
            e=.5*np.einsum('egi,ij,egj,eg->',m,h.INV_BENDING,m,area)/1000.
            v=face_stress(c)[~pad]
            return np.sqrt(np.einsum('...i,ij,...j->...',v,np.array([[1.,-.5,0.],[-.5,1.,0.],[0.,0.,3.]]),v)).max(),e
        vm,e=stat(combined);vm2,e2=stat(direct)
        assert rel(match,ft)<1e-6 and rel(combined[~pad],direct[~pad])<1e-6
        yield dict(mesh=12*n*n,design=design,load=f'{k:04b}',section_difference_rel=rel(combined[~pad],direct[~pad]),
                   tie_difference_rel=rel(match,ft),peak_difference_abs_MPa=abs(vm-vm2),
                   energy_difference_abs_Nm=abs(e-e2),direct_imbalance_N=np.linalg.norm(residual))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,default=Path('inputs'))
    p.add_argument('--out',type=Path,default=Path('replay_fe'))
    p.add_argument('--n',type=int,default=16)
    args=p.parse_args();args.out.mkdir(exist_ok=True,parents=True)
    allrows=[]
    for name in ['reference','6x4']:
        design,a,b,eps,_=read_design(args.input,name)
        assert eps==.56
        allrows.extend(check(args.n,name,(a,b)))
    write(args.out/'fe_direct.csv',allrows)
    print(allrows)
