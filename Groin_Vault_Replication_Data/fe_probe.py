"""Case-by-case ShellMITC4 audit of the groin vault, in N, mm and MPa.

All shell elements and restraints follow the published independent FE replay.
The two flexible faces at each station are combined by taking the larger
von Mises stress. Distances and window areas are projected in plan. Energy
uses physical surface area. The tie order is east, north, west, south.
"""
import os
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable]="1"
import csv,json,math,argparse
from pathlib import Path
import numpy as np
from hawkins_stress_opt import ops, h, MASKS, face_stress
from cross_staged import QUADRANTS
from staged_basis import response_basis

class Observer:
    """Record the tie elongations at each load basis state without changing it."""
    def __init__(self,model):
        self.xyz=model[0]
        self.ends=[int(np.argmin(np.linalg.norm(self.xyz[:,:2]-np.array(j)*2*h.L,axis=1))) for j in QUADRANTS]
        self.f=[]
        self.control=[]
    def __getattr__(self,key):
        return getattr(ops,key)
    def reactions(self):
        ops.reactions()
        x=self.xyz[self.ends,:2]
        u=np.array([ops.nodeDisp(i+1)[:2] for i in self.ends])
        arm=np.roll(x,-1,axis=0)-x
        d=np.roll(u,-1,axis=0)-u
        assert np.allclose(np.linalg.norm(arm,axis=1),2*h.L)
        self.f.append(210000.*np.pi*h.TIE_DIAMETER**2/4.*np.sum(d*arm,axis=1)/(2*h.L)**2)
        self.control.append([ops.nodeDisp(i) for i in range(len(self.xyz)+1,len(self.xyz)+5)])

def solve(n,a,b,power=1.3,solver="SparseGeneral"):
    xyz,el,quarters,pads=h.build_mesh(n,n,(a,b),power,"projected_x")
    plan,area,shape=h.cell_measures(xyz,el)
    pad=np.all(np.isin(el,np.concatenate(list(pads.values()))),axis=1)
    assert pad.sum()==4*n*n and np.isclose(plan[pad].sum(),4*h.PAD**2)
    plan[pad]=0.; area[pad]=0.
    assert np.isclose(plan.sum(),4*(h.L*h.L-h.PAD*h.PAD),rtol=1.e-12)
    model=(xyz,el,quarters,pads,plan,area,shape)
    obs=Observer(model)
    data=response_basis(obs,h,model,QUADRANTS,solver,return_checks=True)
    ops.wipe()
    pos=np.einsum("gi,eij->egj",shape,xyz[el-1])
    return pos,plan,area,pad,obs,data

def responses(model,eps,mesh,design,archive=None):
    pos,plan,area,pad,obs,(base,prestress,increments,checks)=model
    centre=pos[:,:,:2]-h.L
    fold=h.L-np.abs(centre)
    r=np.linalg.norm(fold-h.PAD,axis=2)
    f=np.array(obs.f)
    rc=np.array(checks["support_reactions_xyz_N"])
    y=np.array(obs.control)
    assert np.max(np.abs(y[:,:,2:5]))<1e-10
    def combine(values,mask):
        return values[0]+eps*(values[1]-values[0])+np.einsum('i,i...->...',mask,values[2:]-values[0])
    for k,mask in enumerate(MASKS):
        load=f'{k:04b}'
        c=base+eps*prestress+np.einsum("i,iegf->egf",mask,increments)
        moment=c[:,:,3:]
        de=.5*np.einsum("egi,ij,egj->eg",moment,h.INV_BENDING,moment)*area/1000.
        sx,sy,xy=np.moveaxis(face_stress(c),-1,0)
        vm=np.sqrt(sx*sx+sy*sy-sx*sy+3.*xy*xy).max(axis=2)
        vm[pad]=0.
        if archive is not None:
            assert abs(de.sum()-archive['energy_by_case_Nm'][k])<1e-7
            assert abs(vm.max()-archive['peak_by_case_MPa'][k])<1e-5
        index=np.unravel_index(vm.argmax(),vm.shape)
        x,y0=centre[index]
        xf,yf=fold[index]
        def window(radius):
            out=[]
            for quad in QUADRANTS:
                corner=(2*np.array(quad)-1)*(h.L-h.PAD)
                w=plan*np.maximum(0.,1.-np.sum((centre-corner)**2,axis=2)/radius**2)**2
                out.append(np.sum(w*vm)/w.sum())
            return max(out)
        ties=combine(f,mask)+210000.*np.pi*h.TIE_DIAMETER**2/4.*eps/1000
        total=(4*h.Q_DEAD+sum(mask)*(h.Q_FULL-h.Q_DEAD))*(h.L*h.L-h.PAD*h.PAD)/1000.
        balance=np.linalg.norm(combine(rc,mask).sum(axis=0)-[0.,0.,total])/total
        assert balance<1e-7
        row=dict(mesh=mesh,design=design,load=load,peak_MPa=vm.max(),x_mm=x,y_mm=y0,z_mm=pos[index][2],
                 x_fold_mm=xf,y_fold_mm=yf,r_mm=r[index],peak_r100_MPa=vm[r>=100].max(),
                 peak_r200_MPa=vm[r>=200].max(),mean100_MPa=window(100.),mean200_MPa=window(200.),
                 energy_Nm=de.sum(),E0_100_Nm=de[r<100].sum(),E100_200_Nm=de[(r>=100)&(r<200)].sum(),
                 E200_inf_Nm=de[r>=200].sum(),tie_min_N=ties.min(),tie_max_N=ties.max(),
                 tie_E_N=ties[0],tie_N_N=ties[1],tie_W_N=ties[2],tie_S_N=ties[3],balance_rel=balance)
        yield row

def write(path,records):
    with path.open("w",encoding="utf8",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0])
        writer.writeheader();writer.writerows(records)

def split_response(model,n,design,exponent,eps):
    """Split 0101 into uniform pressure with prestrain and an alternating load.

    The inner site covers stations less than 20 mm from the inner corner.
    The outer site covers stations less than 20 mm from the junction between
    a flexible free edge and its rigid bearing. Both distances are in plan.
    """
    pos,plan,area,pad,obs,(base,prestress,increments,checks)=model
    first=base+eps*prestress
    def allq(scale):return first+scale*increments.sum(axis=0)
    def vm(c):
        s,t,q=np.moveaxis(face_stress(c),-1,0)
        v=np.sqrt(s*s+t*t-s*t+3.*q*q)
        v[pad]=0.
        return v
    def energy(c,d):
        return .5*np.einsum("egi,ij,egj->eg",c[:,:,3:],h.INV_BENDING,d[:,:,3:])*area/1000.
    out=[]
    fold=h.L-np.abs(pos[:,:,:2]-h.L)
    r=np.linalg.norm(fold-h.PAD,axis=2)
    r_end=np.linalg.norm(np.sort(fold,axis=2)-np.array([0.,h.PAD]),axis=2)
    average=allq(.5)
    alternating=np.einsum("i,iegf->egf",[-.5,.5,-.5,.5],increments)
    avg=energy(average,average)
    alt=energy(alternating,alternating)
    mixed=2*energy(average,alternating)
    positive=energy(average+alternating,average+alternating)
    negative=energy(average-alternating,average-alternating)
    for region,select in [('all',r>=0),('0_100',r<100),('100_200',(r>=100)&(r<200)),('200_inf',r>=200)]:
        mean,checker,cross,p,m=[float(y[select].sum()) for y in [avg,alt,mixed,positive,negative]]
        assert abs(mean+checker+cross-p)<1.e-11 and abs(mean+checker-cross-m)<1.e-11
        assert abs(cross)<1.e-6
        out.append(dict(mesh=12*n*n,design=design,grading=exponent,region=region,
                     uniform_703_Nm=mean,alternating_Nm=checker,cross_Nm=cross,
                     total_0101_Nm=p,total_1010_Nm=m))
    sites=[]
    for e in (0.,eps):
        c=base+e*prestress
        stress=vm(c)
        for label,select in [('inner',r<20.),('outer',r_end<20.),('other',(r>=20.)&(r_end>=20.))]:
            sel=select&(~pad[:,None])
            if not sel.any():continue
            ploc=np.unravel_index(np.where(sel[:,:,None],stress,-np.inf).argmax(),stress.shape)
            x,y=fold[ploc[:2]]
            x0,y0=sorted([x,y])
            only_q=face_stress(base)[ploc]
            only_t=face_stress(e*prestress)[ploc]
            def prod(p,q):
                return p[0]*q[0]+p[1]*q[1]+3*p[2]*q[2]-.5*(p[0]*q[1]+p[1]*q[0])
            q_mag=math.sqrt(prod(only_q,only_q));t_mag=math.sqrt(prod(only_t,only_t))
            cross_term=2*prod(only_q,only_t)
            assert abs(q_mag**2+t_mag**2+cross_term-stress[ploc]**2)<1.e-8
            sites.append(dict(mesh=12*n*n,design=design,grading=exponent,
                prestrain_mm_per_m=e,load='0000',site=label,x_small_mm=x0,x_large_mm=y0,
                inner_dist_mm=r[ploc[:2]],outer_dist_mm=r_end[ploc[:2]],
                site_peak_MPa=stress[ploc],all_peak_MPa=stress.max(),
                pressure_VM_at_site_MPa=q_mag,tie_VM_at_site_MPa=t_mag,
                interaction_MPa2=cross_term))
    return out,sites

def read_design(folder,design):
    """Use an explicit profile, an archived FE result or an IGA search endpoint.

    A literal profile has form tag:a:b:eps. Prestrain eps is in mm/m.
    """
    if ':' in design:
        name,a,b,eps=design.split(':')
        return name,float(a),float(b),float(eps),{}
    path=folder/f'fe_{design}.json'
    search=folder/f'search_{design}.json'
    d=json.loads(path.read_text(encoding='utf8')) if path.exists() else {}
    if search.exists():
        x=json.loads(search.read_text(encoding='utf8'))['final']['x']
        a,b,eps=x[:3]
        if d and (list(d['a_b'])!=[a,b] or eps!=.56):
            raise ValueError('FE record and search endpoint disagree. Use an explicit tag:a:b:eps to compare a new profile.')
    elif d:
        a,b=d['a_b']; eps=.56
    elif design=='reference':
        a,b=h.PUBLISHED;eps=.56
    else:
        raise FileNotFoundError(search)
    return design,a,b,eps,d.get('mesh_results',{})

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,default=Path('paired'))
    p.add_argument('--out',type=Path,default=Path('diagnostics/current'))
    p.add_argument('--meshes',nargs='+',type=int,default=[16,24,32])
    p.add_argument('--designs',nargs='+',default=['reference','6x4'])
    p.add_argument('--power',type=float,default=1.3)
    p.add_argument('--compare-prestrain',action='store_true')
    args=p.parse_args(); args.out.mkdir(exist_ok=True,parents=True)
    cases=[];controls=[];modes=[];sites=[]
    manifest=[dict(design=name,a=a,b=b,prestrain_mm_per_m=eps,grading=args.power)
              for name,a,b,eps,_ in (read_design(args.input,z) for z in args.designs)]
    if len(set(x['design'] for x in manifest))!=len(manifest):
        raise ValueError('Profile tags must be unique.')
    write(args.out/'fe_probe_designs.csv',manifest)
    for n in args.meshes:
        for profile in args.designs:
            design,a,b,eps,archived=read_design(args.input,profile)
            archive=archived.get(str(n),{}).get(str(eps)) if args.power==1.3 else None
            model=solve(n,a,b,args.power)
            cases.extend(responses(model,eps,12*n*n,design,archive))
            write(args.out/'fe_probe.csv',cases)
            mm,ss=split_response(model,n,design,args.power,eps)
            modes.extend(mm);sites.extend(ss)
            write(args.out/'fe_modes.csv',modes);write(args.out/'fe_sites.csv',sites)
            if args.compare_prestrain:
                for eps in (0.,.28,.56):
                    for row in responses(model,eps,12*n*n,design):
                        controls.append(dict(prestrain_mm_per_m=eps,**row))
                write(args.out/'fe_prestrain.csv',controls)
            print(n,design,cases[-16]['peak_MPa'],cases[-11]['energy_Nm'],flush=True)
            del model
if __name__=='__main__':main()
