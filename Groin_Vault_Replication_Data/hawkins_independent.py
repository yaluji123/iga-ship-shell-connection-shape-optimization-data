"""Independent elastic ShellMITC4 replay of Hawkins et al. 2019, section 3.

Use N, mm, and MPa. This is the unfilled Karamba design-load model, with a
conforming OpenSees discretization and explicit corner-bearing assumptions.
"""
import argparse
import importlib
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq, least_squares

L, H, PAD = 1000., 200., 62.5
E, NU, T = 33000., .2, 18.
TIE_E, TIE_DIAMETER, TIE_PRESTRAIN = 200000., 14.1, .00056
Q_DEAD, Q_FULL = 3.75, 10.31
PUBLISHED = .385, .326
MASKS = {
    "A": set(),
    "B": {(0, 1)},
    "C": {(0, 0), (0, 1)},
    "D": {(0, 1), (1, 0)},
    "E": {(0, 1), (1, 1), (1, 0)},
    "F": {(0, 0), (0, 1), (1, 0), (1, 1)},
}
C = np.array([[1., NU, 0.], [NU, 1., 0.], [0., 0., (1-NU)/2]]) * E/(1-NU*NU)
INV_BENDING = np.linalg.inv(C*T**3/12.)
TIE_EDGES = (((0,0),(1,0)), ((1,0),(1,1)), ((1,1),(0,1)), ((0,1),(0,0)))
GAUSS = tuple((r/math.sqrt(3.),s/math.sqrt(3.))
              for r,s in ((-1,-1),(1,-1),(1,1),(-1,1)))


def parabola(x):
    return H*(1-(1-(x-PAD)/(L-PAD))**2)


def curve(t, design):
    if design is None:
        x=PAD+(L-PAD)*t
        return x, parabola(x)
    a,b=design
    basis=np.stack(((1-t)**3,3*t*(1-t)**2,3*t*t*(1-t),t**3),axis=-1)
    return basis@np.array([PAD,PAD+.25*L,(1-b)*L,L]),basis@np.array([0,a*H,H,H])


def parabola_fit():
    t=np.linspace(0,1,1001)
    def residual(ab):
        x,z=curve(t,ab)
        return z-parabola(x)
    res=least_squares(residual, [.53,.30], bounds=([.0,.05],[1.,.65]),
                      ftol=1e-13,xtol=1e-13,gtol=1e-13)
    return tuple(res.x), float(np.max(np.abs(res.fun)))


def build_mesh(nlong, ntrans, design, xi_power, mesh_coordinate):
    ts=np.linspace(0.,1.,nlong+1)**xi_power
    vs=np.linspace(0.,1.,ntrans+1)
    if mesh_coordinate == "projected_x" and design is not None:
        x=PAD+(L-PAD)*ts
        t_at_x=[0.,*(brentq(lambda t: curve(t,design)[0]-xx,0.,1.,xtol=1.e-14)
                      for xx in x[1:-1]),1.]
        _,z=curve(np.array(t_at_x),design)
    else:
        x,z=curve(ts,design)
    if np.any(np.diff(x)<=0.):
        raise ValueError("Non-monotone profile")
    nodes=[]; labels={}; quads=[]; quarters=[]; pads={}
    def add_node(xx,yy,zz):
        point=np.array([xx,yy,zz])
        key=tuple(np.round(point[:2],9))
        if key in labels:
            old=nodes[labels[key]-1]
            if np.linalg.norm(old-point)>2.e-7:
                raise ValueError("Adjacent patches do not describe the same curve")
            return labels[key]
        nodes.append(point); labels[key]=len(nodes)
        return len(nodes)
    def add_grid(xyz, q):
        grid=np.array([[add_node(*pt) for pt in row] for row in xyz])
        subset=np.stack((grid[:-1,:-1],grid[1:,:-1],
                         grid[1:,1:],grid[:-1,1:]),axis=-1).reshape(-1,4)
        for cell in subset:
            pts=np.asarray([nodes[i-1] for i in cell])
            cross=np.cross(pts[1]-pts[0], pts[3]-pts[0])
            if abs(cross[2])<1.e-10:
                raise ValueError("Zero projected area in element")
            quads.append(cell if cross[2]>0. else cell[[0,3,2,1]])
            quarters.append(q)
        return grid
    for bx,by in itertools.product((0,1),repeat=2):
        def reflect(xg,yg,zg):
            xg=xg if not bx else 2*L-xg
            yg=yg if not by else 2*L-yg
            return np.stack((xg,yg,zg),axis=-1)
        xg=x[:,None]*np.ones_like(vs)[None,:]
        yg=x[:,None]*vs[None,:]
        zg=z[:,None]*np.ones_like(vs)[None,:]
        add_grid(reflect(xg,yg,zg),(bx,by))
        add_grid(reflect(yg,xg,zg),(bx,by))
        a,b=np.meshgrid(vs*PAD,vs*PAD,indexing="ij")
        pads[bx,by]=np.unique(add_grid(reflect(a,b,np.zeros_like(a)),(bx,by)))
    return np.array(nodes),np.array(quads),quarters,pads


def cell_measures(nodes,quads):
    points=nodes[quads-1]
    normal=np.array([-1.,1.,1.,-1.])
    lateral=np.array([-1.,-1.,1.,1.])
    plan=[]; area=[]; shape=[]
    for r,s in GAUSS:
        a=np.einsum("eni,n->ei",points,.25*normal*(1+lateral*s))
        b=np.einsum("eni,n->ei",points,.25*lateral*(1+normal*r))
        n=np.cross(a,b)
        if np.any(n[:,2]<=0):
            raise ValueError("Invalid orientation or inverted element")
        plan.append(n[:,2]); area.append(np.linalg.norm(n,axis=1))
        shape.append(.25*(1+normal*r)*(1+lateral*s))
    return np.array(plan).T,np.array(area).T,np.array(shape)


def forces_on_nodes(quads, quarters, plan, shape, nnode, mask):
    patch_q=np.array([Q_FULL if q in mask else Q_DEAD for q in quarters])
    each=(patch_q/1000)[:,None]*(plan@shape)
    total=np.zeros(nnode)
    np.add.at(total,quads.ravel()-1,each.ravel())
    return total


def solve(ops, model, mask, support_mode, tie_attachment, tie_e, tie_prestrain):
    nodes, quads, quarters, pads, plan, area, shape=model
    ops.wipe()
    ops.model("basic","-ndm",3,"-ndf",6)
    for i,xyz in enumerate(nodes,1):
        ops.node(i,*xyz)
    ops.section("ElasticMembranePlateSection",1,E,NU,T,0.)
    for i,conn in enumerate(quads,1):
        ops.element("ShellMITC4",i,*map(int,conn),1)
    coords={}
    tags={}
    for j,(bx,by) in enumerate(pads,1):
        xyz=np.array([PAD/2 if not bx else 2*L-PAD/2, PAD/2 if not by else 2*L-PAD/2, 0.])
        tag=len(nodes)+j
        ops.node(tag,*xyz)
        ops.fix(tag,int((bx,by)==(0,0)),int((bx,by) in ((0,0),(1,0))),1,1,1,
                int(support_mode=="translation_locked"))
        coords[bx,by]=xyz; tags[bx,by]=tag
        for node in pads[bx,by]:
            ops.rigidLink("beam",tag,int(node))
    if tie_attachment == "outer_corner":
        for bx,by in pads:
            corner=np.array([bx*2*L,by*2*L,0.])
            node=next(int(i) for i in pads[bx,by] if np.linalg.norm(nodes[i-1]-corner)<1.e-7)
            coords[bx,by]=corner
            tags[bx,by]=node
    ops.uniaxialMaterial("Elastic",1,tie_e)
    atie=math.pi*TIE_DIAMETER**2/4.
    pretension=tie_e*atie*tie_prestrain
    loads={i:np.zeros(3) for i in tags.values()}
    for idx,(a,b) in enumerate(TIE_EDGES,1):
        ops.element("Truss",len(quads)+idx,tags[a],tags[b],atie,1)
        d=coords[b]-coords[a]; d/=np.linalg.norm(d)
        loads[tags[a]]+=pretension*d
        loads[tags[b]]-=pretension*d
    f=forces_on_nodes(quads,quarters,plan,shape,len(nodes),mask)
    ops.timeSeries("Linear",1); ops.pattern("Plain",1,1)
    for node,v in enumerate(f,1):
        if node in loads:
            loads[node][2]-=v
        elif v:
            ops.load(node,0.,0.,-v,0.,0.,0.)
    for node,v in loads.items():
        ops.load(node,*v,0.,0.,0.)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.algorithm("Linear")
    ops.integrator("LoadControl",1.)
    ops.analysis("Static")
    if ops.analyze(1)!=0:
        raise RuntimeError(f"ShellMITC4 failed at pattern {mask}")
    # The resisting-force evaluation refreshes ShellMITC4 section resultants.
    ops.reactions()
    m=np.array([ops.eleResponse(i,"stresses") for i in range(1,len(quads)+1)])
    m=m.reshape(-1,4,8)[:,:,:6]
    tie_forces=[]
    for a,b in TIE_EDGES:
        delta=np.array(ops.nodeDisp(tags[b])[:3])-np.array(ops.nodeDisp(tags[a])[:3])
        arm=coords[b]-coords[a]
        tie_forces.append(pretension+tie_e*atie*float(delta@arm)/(arm@arm))
    total_r=np.sum([ops.nodeReaction(i)[:3] for i in range(1,len(nodes)+5)],axis=0)
    res=total_r-np.array([0.,0.,float(np.sum(f))])
    if np.linalg.norm(res)>1.e-3:
        raise RuntimeError(f"Force closure error {res} in {mask}")
    disps=np.array([ops.nodeDisp(i)[:3] for i in range(1,len(nodes)+1)])
    return m, disps, np.array(tie_forces), res


def evaluate(ops,nlong,ntrans,design, support, xi_power, tie_attachment, tie_e, tie_prestrain, mesh_coordinate):
    nodes,quads,quarters,pads=build_mesh(nlong,ntrans,design,xi_power,mesh_coordinate)
    plan,area,shape=cell_measures(nodes,quads)
    if abs(plan.sum()-(2*L)**2)>1.e-6:
        raise ValueError("Wrong integrated projected plan")
    model=(nodes,quads,quarters,pads,plan,area,shape)
    base=solve(ops,model,set(),support,tie_attachment,tie_e,tie_prestrain)
    quadrant=tuple(itertools.product((0,1),repeat=2))
    def subtract(a,b):
        return tuple(x-y for x,y in zip(a,b,strict=True))
    increments={q:subtract(solve(ops,model,{q},support,tie_attachment,tie_e,tie_prestrain),base) for q in quadrant}
    def compose(mask):
        return tuple(origin+sum(increments[q][i] for q in sorted(mask)) for i,origin in enumerate(base))
    direct=solve(ops,model,set(quadrant),support,tie_attachment,tie_e,tie_prestrain)
    combined=compose(set(quadrant))
    linear_error=[float(np.max(np.abs(a-b))) for a,b in zip(direct,combined,strict=True)]
    if max(linear_error)>1.e-3:
        raise ValueError("Linear case superposition failed")
    sample_xyz=np.einsum("gi,eij->egj",shape,nodes[quads-1])
    def response(mask):
        resultant,u,tie,res=compose(mask)
        m=resultant[:,:,3:6]
        density=.5*np.einsum("egi,ij,egj->eg",m,INV_BENDING,m)
        n=resultant[:,:,:3]/T
        b=6.*m/T**2
        sigma=np.stack((n-b,n+b),axis=2)
        sx,sy,txy=np.moveaxis(sigma,-1,0)
        vm=np.sqrt(sx*sx+sy*sy-sx*sy+3.*txy*txy)
        ap=np.abs(.5*(sx+sy))+np.hypot(.5*(sx-sy),txy)
        def peak(values):
            e,g,side=np.unravel_index(int(np.argmax(values)),values.shape)
            xyz=sample_xyz[e,g]
            return {
                "value_MPa":float(values[e,g,side]),
                "xyz_mm":xyz.tolist(),
                "shell_element":int(e)+1,
                "gauss_station":int(g)+1,
                "face_slot":int(side),
            }
        area_loaded=Q_DEAD*(2*L)**2/1.e6+(Q_FULL-Q_DEAD)*len(mask)*L**2/1.e6
        return density,{
            "vertical_load_kN":area_loaded,
            "global_force_residual_N":res.tolist(),
            "bending_energy_N_m":float(np.sum(density*area))/1000.,
            "maximum_sag_mm":float(-np.min(u[:,2])),
            "total_tie_forces_kN":(tie/1000).tolist(),
            "von_mises_peak":peak(vm),
            "absolute_principal_peak":peak(ap),
        }
    results={}
    representatives=[]
    for case,mask in MASKS.items():
        part,metrics=response(mask)
        results[case]=metrics
        representatives.append(part)
    densities=[]
    whole={}
    masks=[set(q for enabled,q in zip(bitmask,quadrant,strict=True) if enabled)
           for bitmask in itertools.product((0,1),repeat=4)]
    for mask in masks:
        part,metrics=response(mask)
        densities.append(part)
        whole[tuple(sorted(mask))]=metrics
    def global_stress(name):
        mask=max(whole,key=lambda k:whole[k][name]["value_MPa"])
        return {"full_quadrants":mask,**whole[mask][name]}
    def envelope(density):
        array=np.asarray(density)
        element_energy=np.sum(array*area[None,:,:],axis=2)
        return (float(np.sum(np.max(array,axis=0)*area))/1000.,
                float(np.sum(np.max(element_energy,axis=0)))/1000.)
    env_point,env_elem=envelope(densities)
    env_rep_point,env_rep_elem=envelope(representatives)
    if env_point<=0. or env_point<env_elem:
        raise RuntimeError("Invalid bending-energy envelope")
    return {
        "shell_elements":len(quads),
        "shell_nodes":len(nodes),
        "plan_area_m2":float(plan.sum()/1.e6),
        "shell_area_m2":float(area.sum()/1.e6),
        "pointwise_envelope_N_m":env_point,
        "elementwise_envelope_N_m":env_elem,
        "six_representatives_pointwise_envelope_N_m":env_rep_point,
        "six_representatives_elementwise_envelope_N_m":env_rep_elem,
        "case_total_max_N_m":max(row["bending_energy_N_m"] for row in results.values()),
        "case_total_max_tag":max(results,key=lambda key:results[key]["bending_energy_N_m"]),
        "max_superposition_error_resultants_u_tie_force":linear_error,
        "sixteen_case_global_von_mises_peak":global_stress("von_mises_peak"),
        "sixteen_case_global_absolute_principal_peak":global_stress("absolute_principal_peak"),
        "cases":results,
    }


def main():
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--mesh",type=int,nargs="+",default=[6,10,16])
    parser.add_argument("--max-transverse",type=int)
    parser.add_argument("--design",choices=("initial","fit","published","candidate","both"),default="both")
    parser.add_argument("--candidate",type=float,nargs=2)
    parser.add_argument("--candidate-prestrain-millistrain",type=float)
    parser.add_argument("--support",choices=("free_yaw","translation_locked"),default="free_yaw")
    parser.add_argument("--tie-attachment",choices=("pad_center","outer_corner"),default="outer_corner")
    parser.add_argument("--tie-e",type=float,default=210000.)
    parser.add_argument("--prestrain-millistrain",type=float,default=TIE_PRESTRAIN*1000.)
    parser.add_argument("--xi-power",type=float,default=1.3)
    parser.add_argument("--mesh-coordinate",choices=("design_t","projected_x"),default="design_t")
    parser.add_argument("--opensees",type=Path,default=Path(
        str(Path(__file__).resolve().parent)))
    args=parser.parse_args()
    sys.path.insert(0,str(args.opensees))
    try:
        solver=importlib.import_module("openseespy.opensees")
    except ModuleNotFoundError:
        solver=importlib.import_module("openseespywin")
    ab,error=parabola_fit()
    designs={"initial":None,"fit":ab,"published":PUBLISHED}
    select=("initial","published") if args.design=="both" else (args.design,)
    if args.design=="candidate" and not args.candidate:
        parser.error("--design candidate requires --candidate")
    if args.candidate:
        designs["candidate"]=args.candidate
        if args.design!="candidate":
            select=(*select,"candidate")
    epsilons={key:args.prestrain_millistrain/1000. for key in select}
    if args.candidate_prestrain_millistrain is not None:
        if not args.candidate:
            parser.error("Candidate prestrain requires --candidate")
        epsilons["candidate"]=args.candidate_prestrain_millistrain/1000.
    report={
        "scope":"Independent same-profile-family static elastic comparison",
        "source":"https://doi.org/10.1016/j.istruc.2018.10.006",
        "parameters":{k:designs[k] for k in select},
        "fitted_parabola":{"parameters":ab,"max_same_x_difference_mm":error},
        "support_mode":args.support,"xi_power":args.xi_power,"mesh_coordinate":args.mesh_coordinate,
        "tie_attachment":args.tie_attachment,"tie_E_MPa":args.tie_e,
        "tie_diameter_mm":TIE_DIAMETER,"tie_prestrain_by_design":epsilons,
        "quadrants_xy_with_full_load":{key:sorted(v) for key,v in MASKS.items()},
        "solver_version":solver.version(),
        "models":{},
    }
    with args.output.open("x",encoding="utf-8"): pass
    for n in args.mesh:
        ntrans=min(n,args.max_transverse) if args.max_transverse else n
        key=f"{n}x{ntrans}"
        report["models"][key]={}
        for name in select:
            result=evaluate(solver,n,ntrans,designs[name],args.support,args.xi_power,
                            args.tie_attachment,args.tie_e,epsilons[name],args.mesh_coordinate)
            report["models"][key][name]=result
            print(key,name,"pointwise",result["pointwise_envelope_N_m"],
                  "elementwise",result["elementwise_envelope_N_m"],
                  "case-total",result["case_total_max_N_m"],flush=True)
            args.output.write_text(json.dumps(report,indent=2),encoding="utf-8")


if __name__=="__main__":
    main()
