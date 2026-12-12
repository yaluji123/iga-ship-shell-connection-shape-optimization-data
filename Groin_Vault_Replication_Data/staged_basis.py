"""Equivalent linear response-basis solve with one factorization per geometry."""
import math

import numpy as np


def response_basis(ops,h,model,quadrants,solver="UmfPack",return_checks=False):
    nodes,quads,quarters,pads,plan,area,shape=model
    ops.wipe()
    ops.model("basic","-ndm",3,"-ndf",6)
    for i,xyz in enumerate(nodes,1):
        ops.node(i,*xyz)
    ops.section("ElasticMembranePlateSection",1,h.E,h.NU,h.T,0.)
    for i,conn in enumerate(quads,1):
        ops.element("ShellMITC4",i,*map(int,conn),1)
    corners={}
    for j,(bx,by) in enumerate(pads,1):
        center=np.array([h.PAD/2 if not bx else 2*h.L-h.PAD/2,
                         h.PAD/2 if not by else 2*h.L-h.PAD/2,0.])
        tag=len(nodes)+j
        ops.node(tag,*center)
        ops.fix(tag,int((bx,by)==(0,0)),int((bx,by) in ((0,0),(1,0))),1,1,1,0)
        at=np.array([bx*2*h.L,by*2*h.L,0.])
        for sn in pads[bx,by]:
            ops.rigidLink("beam",tag,int(sn))
        corner=next(int(i) for i in pads[bx,by] if np.linalg.norm(nodes[i-1]-at)<1.e-7)
        corners[bx,by]=(corner,at)

    tie_e=210000.
    atie=math.pi*h.TIE_DIAMETER**2/4.
    ops.uniaxialMaterial("Elastic",1,tie_e)
    gravity=h.forces_on_nodes(quads,quarters,plan,shape,len(nodes),set())
    external=np.zeros((7,len(nodes),3))
    external[1,:,2]=-gravity
    for idx,(a,b) in enumerate(h.TIE_EDGES,1):
        ia,pa=corners[a]; ib,pb=corners[b]
        ops.element("Truss",len(quads)+idx,ia,ib,atie,1)
        d=pb-pa
        f=d/np.linalg.norm(d)*tie_e*atie*.001
        external[2,ia-1]+=f
        external[2,ib-1]-=f
    for idx,quarter in enumerate(quadrants,3):
        full=h.forces_on_nodes(quads,quarters,plan,shape,len(nodes),{quarter})
        external[idx,:,2]=-(full-gravity)

    for idx,pattern in enumerate(external[1:],1):
        if idx==1:
            ops.timeSeries("Constant",idx)
        else:
            values=np.zeros(7); values[idx]=1.
            ops.timeSeries("Path",idx,"-dt",1.,"-values",*values.tolist(),"-useLast")
        ops.pattern("Plain",idx,idx)
        for i,f in enumerate(pattern,1):
            if np.any(f):
                ops.load(i,*f,0.,0.,0.)

    ops.constraints("Transformation")
    ops.numberer("RCM")
    if solver == "SparseGeneral":
        ops.system(solver,"-piv")
    else:
        ops.system(solver)
    ops.algorithm("Linear","-factorOnce")
    ops.integrator("LoadControl",1.)
    ops.analysis("Static")
    resultants=[]
    checks=dict(support_order=list(pads),support_reactions_xyz_N=[],force_residual_N=[])
    for idx in range(1,7):
        if ops.analyze(1)!=0:
            raise RuntimeError(f"Staged OpenSees static step {idx} failed")
        ops.reactions()
        r=np.sum([ops.nodeReaction(i)[:3] for i in range(1,len(nodes)+5)],axis=0)
        load=external[1]+(external[idx] if idx!=1 else 0.)
        if np.linalg.norm(r+np.sum(load,axis=0))>1.e-3:
            raise RuntimeError(f"Staged OpenSees static step {idx} force equilibrium failed")
        checks["force_residual_N"].append(float(np.linalg.norm(r+np.sum(load,axis=0))))
        # Sum applied and internal force residuals of all rigidly linked
        # bearing nodes and their reference node at each bearing.
        checks["support_reactions_xyz_N"].append([np.sum([ops.nodeReaction(int(node))[:3]
            for node in [*ids,len(nodes)+j]],axis=0).tolist() for j,ids in enumerate(pads.values(),1)])
        output=np.array([ops.eleResponse(i,"stresses") for i in range(1,len(quads)+1)])
        resultants.append(output.reshape(-1,4,8)[:,:,:6])
    result=(resultants[0],resultants[1]-resultants[0],np.array(resultants[2:])-resultants[0])
    return (*result,checks) if return_checks else result
