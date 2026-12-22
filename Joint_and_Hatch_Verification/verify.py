"""Check the stored joint and hatch data without running a structural solver."""
from pathlib import Path
import json, io, csv, hashlib, sys
from collections import Counter
import numpy as np
base=Path(__file__).resolve().parent
J=base/'joint_verification'
H=base/'hatch_verification'
M=base.parent/'data'/'hatch_corner'
sys.path.insert(0,str(M))
import hatch_geometry as G

def load(p):return json.loads(p.read_text(encoding='utf8'))
def read(p):
    with p.open(encoding='utf8',newline='') as h:return list(csv.DictReader(h))
def write(p,records):
    with p.open('w',encoding='utf8',newline='') as h:
        writer=csv.DictWriter(h,fieldnames=records[0].keys())
        writer.writeheader(); writer.writerows(records)
def check(x,y,tol=1.e-9):
    if not np.allclose(x,y,atol=tol,rtol=0):raise ValueError((x,y))
def demand(predicate):
    if not predicate:raise ValueError("Inconsistent record")
def verify(output):
    output.mkdir(parents=True,exist_ok=True)
    # Audit every archived evaluation, including perturbed states and final checks.
    joint=load(J/'T_search_records.json')
    tmodel=load(J/'T_model.json')
    arm_totals=[]
    for key,arm in joint.items():
        logs=arm['evaluations']
        totals=sum((Counter(x['linear_systems']) for x in logs),Counter())
        demand(totals==arm['by_role'])
        demand(len(logs)==arm['factorizations']==totals['equilibrium'])
        demand(sum(totals.values())==arm['right_hand_sides'])
        demand([x['evaluation'] for x in logs]==list(range(len(logs))))
        check(logs[0]['KS_MPa'],tmodel['configurations']['initial_curved']['archived_response']['KS_MPa'])
        check(logs[-1]['KS_MPa'],tmodel['configurations']['optimized']['archived_response']['KS_MPa'])
        check(logs[-1]['beta_mm'],arm['final_beta_mm'])
        probes=sum(x['stage'].startswith('fd_') for x in logs)
        demand(probes==(0 if key=='analytic' else 6*arm['iteration_count']))
        arm_totals.append(dict(method=key,iterations=arm['iteration_count'],perturbations=probes,**totals,total_rhs=sum(totals.values()),KS_MPa=logs[-1]['KS_MPa'],stationarity=arm['kkt']['stationarity_relative']))
    write(output/'T_search_counts.csv',arm_totals)
    # Check the two edge-traction calibration blocks at both orientations.
    stats=[]
    for key,a in load(J/'L_calibration.json').items():
        for block,rec in a['center_spectra'].items():
            demand(rec['nullity']==0 and rec['rank']==(36 if block.endswith("side1") else 24))
            stats.append(dict(edge=key,block='translation' if 'mask7' in block else 'rotation',side='web' if block.endswith('side1') else 'panel',rank=rec['rank'],eigenvalue_gap=rec['relative_top_eigenvalue_gap'],calibration=rec['C']))
    write(output/'L_calibration.csv',stats)
    corners=load(H/'corner_definitions.json')
    q=np.array(corners['sample_q'])
    g=G.base_curve(q)
    tangent=G.base_curve(q,1)
    normal=np.column_stack((-tangent[:,1],tangent[:,0]))/np.linalg.norm(tangent,axis=1)[:,None]
    start=(g+90*normal).T
    check(start,corners['deck_stations_mm'],1.e-8)
    for key,desc in corners['geometries'].items():
        shape=desc['parameters']
        metrics=G.fit_metrics(shape,desc['seat_shift_limit_mm'] or 0.)
        for param in ('minimum_mid_surface_radius_mm','maximum_seating_line_shift_mm','conservative_gap_to_cargo_mm','open_area_of_symmetry_sector_m2'):
            check(metrics[param],desc[param],1.e-6)
    profiles=[]
    for key,desc in corners['geometries'].items():
        x,y=G.curve(q,desc['parameters']).T
        xdeck,ydeck=G.deck_map(start,desc['parameters'])
        for i in range(len(q)):
            profiles.append(dict(profile=key,q=q[i],junction_x_mm=x[i],junction_y_mm=y[i],deck_x_mm=xdeck[i],deck_y_mm=ydeck[i],coaming_z_mm=100))
    write(output/'hatch_material_points.csv',profiles)
    # The two coaming faces are both included in the KS value at each parameter.
    stress=read(M/'figure13_stress_profiles.csv')
    peaks=read(M/'junction_and_projection'/'junction_peaks.csv')
    responses=read(M/'table11_responses.csv')
    comparison=[]
    for mesh in (32.5,16.25):
        for upper in (100,200):
            row=dict(mesh_mm=mesh,deviation_limit_mm=upper)
            for arm in ('axis','local'):
                key=f'{arm}_{upper}'
                sequence=[s for s in stress if s['shape']==key and float(s['corner_target_size_mm'])==mesh]
                demand(len(sequence)==41)
                v=np.array([[float(s[c]) for c in ('deck_vm_MPa','coaming_face_1_vm_MPa','coaming_face_2_vm_MPa')] for s in sequence])
                ks=2*np.log(np.sum(np.exp(.5*v)))
                check(ks,next(float(s['ks_MPa']) for s in responses if s['shape']==key and float(s['corner_target_size_mm'])==mesh))
                peak=next(s for s in peaks if s['shape']==key and float(s['corner_size_mm'])==mesh)
                row.update({arm+'_KS_MPa':ks,arm+'_deck_junction_MPa':float(peak['deck_joint_peak_MPa']),arm+'_coaming_junction_MPa':float(peak['coaming_root_peak_MPa']),arm+'_cargo_lower_bound_mm':corners['geometries'][key]['conservative_gap_to_cargo_mm']})
            row.update(lower_deck_junction_peak=min(('axis','local'),key=lambda a:row[a+'_deck_junction_MPa']))
            demand(row['local_KS_MPa']<row['axis_KS_MPa'] and row['local_cargo_lower_bound_mm']>row['axis_cargo_lower_bound_mm'])
            demand(row['lower_deck_junction_peak']==('local' if upper==100 else 'axis'))
            comparison.append(row)
    write(output/'hatch_design_comparison.csv',comparison)
    derivatives=[]
    for loc,rec in load(M/'junction_and_projection'/'projection_derivatives.json')['centres'].items():
        for h,step in rec['central_differences'].items():
            ref=np.array(step['derivatives'])
            for name,data in rec['variants'].items():
                g=np.array(data)
                err=np.linalg.norm(g-ref,axis=1)/np.linalg.norm(ref,axis=1)
                check(err,step['relative_L2_error'][name],1e-10)
                derivatives.append(dict(profile=loc,variant=name,step=h,dKS_dgamma_x_MPa=g[0,2],central_dKS_dgamma_x_MPa=ref[0,2],KS_gradient_relative_error=err[0],reaction_gradient_relative_error=err[1]))
        demand(rec['variants']['complete'][0][2]>0 and rec['variants']['freeze_stress'][0][2]<0)
    write(output/'hatch_projection_derivatives.csv',derivatives)
    searches=[]
    for key in ('adjoint','difference'):
        rec=load(M/'matched_search'/(key+'_200mm.json'))
        end=rec['verified_endpoint']
        counts=rec['search_states']
        total=counts['center']+counts['probe']+end['independent_endpoint_solves']
        demand(total==(8 if key=='adjoint' else 64))
        searches.append(dict(method=key,unperturbed=counts['center'],perturbed=counts['probe'],endpoint_check=end['independent_endpoint_solves'],total_forward=total,KS_MPa=end['ks_MPa'],stationarity=end['kkt_residual']))
    write(output/'hatch_matched_search.csv',searches)
    print('Checked joint records, hatch geometry, gradient comparisons, finite element rankings and search counts.')
if __name__=='__main__':
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else base/'tables')
