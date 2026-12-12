"""Cross-evaluate supplied projected-x geometries and prestress levels."""
import argparse
import json
from pathlib import Path
import numpy as np

from hawkins_stress_opt import MASKS, face_stress, h, ops
# Match the IGA ordering, with coordinates in [0,2L]^2.
QUADRANTS = [(1,0),(1,1),(0,1),(0,0)]
from staged_basis import response_basis


def evaluate(n,a,b,prestrains,solver):
    xyz,el,quarters,pads=h.build_mesh(n,n,(a,b),1.3,"projected_x")
    plan,area,shape=h.cell_measures(xyz,el)
    # Keep the rigid bearing cells in the mesh but exclude them from all
    # pressure and shell-response integrals to match the IGA material domain.
    pad_nodes=np.unique(np.concatenate(list(pads.values())))
    pad_cell=np.all(np.isin(el,pad_nodes),axis=1)
    assert pad_cell.sum()==4*n*n
    assert np.isclose(plan[pad_cell].sum(),4*h.PAD**2,rtol=1e-12)
    plan[pad_cell]=0.;area[pad_cell]=0.
    assert np.isclose(plan.sum(),4*(h.L**2-h.PAD**2),rtol=1e-12)
    model=(xyz,el,quarters,pads,plan,area,shape)
    base,prestress,increments,checks=response_basis(ops,h,model,QUADRANTS,solver,return_checks=True)
    point_xyz=np.einsum("gi,eij->egj",shape,xyz[el-1])
    loads=[np.einsum("i,iegf->egf",np.asarray(mask),increments) for mask in MASKS]
    summary={}
    for eps in prestrains:
        state=base+eps*prestress
        densities=[]; maxima=[]; principal=[]; signed_principal=[]
        for j,pattern in enumerate(MASKS):
            c=state+loads[j]
            moment=c[:,:,3:]
            density=.5*np.einsum("egi,ij,egj->eg",moment,h.INV_BENDING,moment)
            densities.append(density)
            sx,sy,xy=np.moveaxis(face_stress(c),-1,0)
            vm=np.sqrt(sx*sx+sy*sy-sx*sy+3.*xy*xy)
            center=.5*(sx+sy)
            radius=np.hypot(.5*(sx-sy),xy)
            ap=np.abs(center)+radius
            vm[pad_cell]=0.;ap[pad_cell]=0.
            signed_principal.append(np.where(center>=0.,ap,-ap))
            maxima.append(vm); principal.append(ap)
        def peak(values,signed=None):
            case,elem,station,side=np.unravel_index(int(np.argmax(values)),np.shape(values))
            outcome={"value_MPa":float(values[case][elem,station,side]),
                    "coordinate_mm":point_xyz[elem,station].tolist(),
                    "full_quadrants":[QUADRANTS[j] for j,k in enumerate(MASKS[case]) if k],
                    "element_one_based":int(elem)+1,"gauss_station_one_based":int(station)+1,
                    "face_slot":int(side)}
            if signed is not None:
                outcome["signed_principal_MPa"]=float(signed[case][elem,station,side])
            return outcome
        # Fixed physical windows around the four inner bearing corners.
        # Integrate max of two face VM samples at each material station
        # with the plan area and a compact, continuously differentiable taper.
        regional={}
        planar=point_xyz[...,:2]
        vm_faces=np.asarray(maxima).max(axis=3)
        for radius in (100.,200.):
            patterns=[]
            for bx,by in QUADRANTS:
                centre=np.array([h.PAD if bit==0 else 2*h.L-h.PAD for bit in [bx,by]])
                r2=np.sum((planar-centre)**2,axis=2)
                w=plan*np.maximum(0.,1.-r2/radius**2)**2
                if w.sum()<=0: raise RuntimeError("Empty bearing window")
                patterns.append((np.sum(vm_faces*w[None,:,:],axis=(1,2))/w.sum()).tolist())
            regional[str(int(radius))]=dict(
                value_MPa=float(np.max(patterns)),means_by_corner_and_case_MPa=patterns,
                weighted_plan_area_per_corner_mm2=float(w.sum()),positions_in_radius_per_corner=int(np.sum(w>0)))
        fields=np.asarray(densities)
        element_energy=np.sum(fields*area[None,:,:],axis=2)
        total=np.sum(element_energy,axis=1)
        case=int(np.argmax(total))
        vmcase=np.max(maxima,axis=(1,2,3))
        cc=np.array(MASKS,dtype=float)
        rc=np.asarray(checks["support_reactions_xyz_N"])
        # Each saved reaction vector combines base pressure with one increment.
        react=rc[0]+eps*(rc[1]-rc[0])+np.einsum('ci,ijk->cjk',cc,rc[2:]-rc[0])
        loads_N=((4*h.Q_DEAD+cc.sum(1)*(h.Q_FULL-h.Q_DEAD))*(h.L**2-h.PAD**2)/1000)
        balance=np.linalg.norm(react.sum(1)-np.c_[loads_N*0.,loads_N*0.,loads_N],axis=1)/loads_N
        assert balance.max()<1e-6,balance.max()
        summary[str(eps)]={
          "elements_total":int(len(el)), "elements_flexible":int(np.sum(~pad_cell)),
          "pressure_plan_area_mm2":float(plan.sum()),"pressure_load_by_case_N":loads_N.tolist(),
          "energy_by_case_Nm":(total/1000).tolist(),"peak_by_case_MPa":vmcase.tolist(),
          "reaction_by_case_xyz_N":react.tolist(),"relative_force_balance":balance.tolist(),
          "support_order":checks["support_order"],"basis_check":checks,
          "regional_vm":regional,
          "pointwise_envelope_N_m":float(np.sum(fields.max(axis=0)*area))/1000.,
          "elementwise_envelope_N_m":float(np.sum(element_energy.max(axis=0)))/1000.,
          "case_total_max_N_m":float(total[case])/1000.,
          "total_energy_controlling_full_quadrants":
                 [QUADRANTS[j] for j,k in enumerate(MASKS[case]) if k],
          "max_von_mises":peak(maxima),"max_abs_principal":peak(principal,signed_principal)}
    return summary


def main():
    p=argparse.ArgumentParser(__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--mesh",type=int,nargs="+",default=[16,24])
    p.add_argument("--ab",type=float,nargs=2,required=True)
    p.add_argument("--e",type=float,nargs="+",required=True)
    p.add_argument("--solver",choices=("UmfPack","SparseGeneral"),default="SparseGeneral")
    args=p.parse_args()
    with args.output.open("x"): pass
    result={"a_b":args.ab,"mesh_coordinate":"projected_x","tie_E_MPa":210000.,
            "tie_attachment":"outer corner","mesh_results":{}}
    for n in args.mesh:
        current=evaluate(n,*args.ab,args.e,args.solver)
        result["mesh_results"][str(n)]=current
        args.output.write_text(json.dumps(result,indent=2),encoding="utf8")
        print(n,json.dumps(current),flush=True)


if __name__=="__main__":
    main()
