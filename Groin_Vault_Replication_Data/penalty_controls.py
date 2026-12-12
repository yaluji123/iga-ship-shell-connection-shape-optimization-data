"""Isolate the effects of changing a penalty term at fixed vault geometry.

The baseline is the full jump penalty on all lines. One group of four
interfaces is changed per test. Adjacent projection degrees are alternative
discretizations. Reductions of a single penalty by 100 are diagnostic tests,
not fitted analysis parameters. Traction averaging, calibration, consistency
terms and all loads are unchanged. Lengths are in mm and forces in N.
"""
import argparse
import csv
import json
from pathlib import Path

from profile_search import Fixed,lib,published
import numpy as np

kl = lib.kl
gr = lib.groin_iga


def isolate(system, mesh, target, component):
    """Scale only one penalty to 1%. Rebuild jump norms independently."""
    T = system['T']
    difference = np.zeros((T.shape[0], T.shape[0]))
    for j, joint in enumerate(gr.JOINTS):
        if (joint.side_a == (1, 1)) != (target == 'groin'):
            continue
        assert not joint.reverse and joint.side_a == joint.side_b
        ix = [joint.first, joint.second]
        pts = [system['patches'][i] for i in ix]
        axis, side = joint.side_a
        breaks = np.round(np.linspace(0., 1., mesh[1-axis]+1),12)
        q, w = kl.quadrature(breaks,5)
        ends = np.column_stack([breaks[:-1]+1e-10, breaks[1:]-1e-10]).ravel()
        points = np.r_[q, ends]
        uv = np.zeros((len(points),2))
        uv[:,axis] = side
        uv[:,1-axis] = points
        operators = [p.edge_wave(uv,axis,side) for p in pts]
        weights = w*kl.norm(operators[0][1][:len(q),1-axis])
        lengths = weights.reshape(-1,5).sum(1)
        weight = np.r_[weights, np.repeat(lengths,2)]
        block = int(component == 'rotation')
        rows = [op[5][:,None,:] if block else op[4] for op in operators]
        jump = np.concatenate([rows[0],-rows[1]],axis=2)
        norm_matrix = (np.sqrt(weight)[:,None,None]*jump).reshape(-1,jump.shape[-1])
        diagnostic = system['diagnostics'][j]
        assert diagnostic['patches'] == ix
        assert np.allclose(diagnostic['weights_mm'],lengths)
        factor = diagnostic['calibrations'][block]['eta']
        index = np.concatenate([np.arange(*system['offsets'][i:i+2]) for i in ix])
        difference[np.ix_(index,index)] += (-.99*factor*norm_matrix.T)@norm_matrix
    return dict(system,K=system['K'] + (T.T@(T.T@difference).T).T)


def summarize(model, system, label, profile):
    U, lu, _, _ = model.solve(system)
    del lu
    state = U@gr.ALL
    full = system['T']@state
    peaks = []
    coords = []
    bend = np.zeros(16)
    for i,patch in enumerate(system['patches']):
        x = full[slice(*system['offsets'][i:i+2])]
        peaks.append(kl.vm(np.moveaxis(patch.gauss_stress@x,2,-1)).max(axis=1))
        coords.append(patch.gauss_xyz)
        k = system['bends'][i]@x
        density = .5*np.sum((gr.THICKNESS**3/12*kl.C@k)*k,axis=1)
        bend += system['weights'][i]@density/1000
    v = np.vstack(peaks)
    X = np.vstack(coords)
    r = np.linalg.norm(1000-np.abs(X[:,:2])-gr.PAD,axis=1)
    tr,rt,sq,wt = [],[],[],0.
    for j,(ids,operator,weights) in enumerate(system['traces']):
        actual = operator@full[ids]
        tr.append(np.linalg.norm(actual[:,:3,:],axis=1))
        rt.append(abs(actual[:,3,:]))
        if gr.JOINTS[j].side_a == (1,1):
            sq.append(weights@actual[:,3,:]**2)
            wt += weights.sum()
    rms = np.sqrt(np.sum(sq,axis=0)/wt)
    res = system['K']@state-system['F']@gr.ALL
    residual = np.linalg.norm(res,axis=0)/np.linalg.norm(system['F']@gr.ALL,axis=0)
    assert np.max(residual)<1.e-6
    def cycled(a):
        rot = [i//2+8*(i%2) for i in range(16)]
        return np.max(abs(a[rot]-a))
    assert cycled(bend) < 1.e-6 and cycled(v.max(axis=0)) < 1.e-4
    return dict(mesh='%dx%d'%model.spans, profile=profile, treatment=label,
                peak0000_MPa=v[:,0].max(), peak0000_r_mm=r[np.argmax(v[:,0])],
                energy0101_Nm=bend[5], peak_envelope_MPa=v.max(),
                energy_envelope_Nm=max(bend),
                line_translation_max_um=np.max(np.vstack(tr))*1e3,
                line_rotation_max_mrad=np.max(np.vstack(rt))*1e3,
                groin_rotation_rms_max_mrad=max(rms)*1e3,
                max_force_residual_rel=max(residual),
                rotational_peak_difference_MPa=cycled(v.max(axis=0)),
                rotational_energy_difference_Nm=cycled(bend))


def run(mesh, name, beta, controls):
    lib.CompactAssembly.endpoint_rule = 'segment'
    model = Fixed(mesh,4)
    lib.CompactAssembly.groin_rotation_degree = None
    base = model.assemble(beta)
    yield summarize(model,base,'full',name)
    if controls:
        for edges,field in [('midline','rotation'),('groin','translation'),('groin','rotation')]:
            yield summarize(model,isolate(base,mesh,edges,field),edges+'_'+field+'_x0.01',name)
    del base
    for degree in (1,2,3):
        lib.CompactAssembly.groin_rotation_degree = degree
        system = model.assemble(beta)
        yield summarize(model,system,'groin_rotation_p%d'%degree,name)
        del system


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--previous',type=Path,default=Path('diagnostics/previous_search_6x4.json'))
    parser.add_argument('--output',type=Path,default=Path('diagnostics/penalty_controls.csv'))
    args = parser.parse_args()
    old = np.array(json.loads(args.previous.read_text(encoding='utf-8'))['final']['x'])
    assert np.allclose(old,[.47168707,.2444803,.56],rtol=0,atol=1.e-7)
    rows = []
    previous = lib.CompactAssembly.groin_rotation_degree
    try:
        for grid in [(4,3),(6,4),(8,6)]:
            for key,design in [('reference',published),('previous_6x4',old)]:
                for row in run(grid,key,design,grid in [(6,4),(8,6)]):
                    rows.append(row)
                    print(grid,key,row['treatment'],row['peak0000_MPa'],row['energy0101_Nm'],flush=True)
    finally:
        lib.CompactAssembly.groin_rotation_degree = previous
    args.output.parent.mkdir(exist_ok=True,parents=True)
    with args.output.open('w',newline='',encoding='utf8') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
