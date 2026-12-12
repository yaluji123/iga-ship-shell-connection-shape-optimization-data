"""Independent finite element diagnostics for local support peaks and load modes.

Only the longitudinal mesh grading changes in the site test. The mesh index n
counts divisions in each direction of a half-panel. Responses at 7.03 kPa
retain tie prestrain. The checkerboard component is pressure only, with
increments -3.28, +3.28, -3.28, +3.28 kPa in SE, NE, NW and SW. All terms
in the energy decomposition below have units of N m.
"""
from fe_probe import *

def inspect(n,design,ab,exponent):
    model=solve(n,*ab,exponent)
    pos,plan,area,pad,obs,(base,prestress,increments,checks)=model
    first=base+.56*prestress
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
    for e in [0.,.28,.56]:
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

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,default=Path('inputs'))
    p.add_argument('--out',type=Path,default=Path('replay_fe'))
    p.add_argument('--meshes',nargs='+',type=int,default=[16,24,32])
    p.add_argument('--designs',nargs='+',default=['reference','6x4'])
    p.add_argument('--powers',nargs='+',type=float,default=[1.3,1.,1.65])
    args=p.parse_args();args.out.mkdir(exist_ok=True,parents=True)
    modes=[];sites=[]
    for n in args.meshes:
        for pwr in args.powers:
            for name in args.designs:
                d=json.loads((args.input/f'fe_{name}.json').read_text(encoding='utf8'))
                mm,ss=inspect(n,name,d['a_b'],pwr)
                modes.extend(mm);sites.extend(ss)
                print(n,name,pwr,mm[0]['total_0101_Nm'],[round(k['site_peak_MPa'],3)
                    for k in ss if k['prestrain_mm_per_m']==.56],flush=True)
                write(args.out/'fe_modes.csv',modes);write(args.out/'fe_sites.csv',sites)
if __name__=='__main__':main()
