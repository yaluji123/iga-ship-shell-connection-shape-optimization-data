"""Rebuild audits and tables from stored response arrays. This script performs no equilibrium solves."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
import csv,json,math
from pathlib import Path
import numpy as np
from geometry_checks import peak
def load(name):return json.loads(Path(name+'.json').read_text(encoding='utf8'))
def pct(after,before):return 100*(1-after/before)
def columns(name,rows):
    with open(name+'.csv','w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def norm(v):return float(np.linalg.norm(v))
def largest(x):return max(map(abs,x))
def check_sample(s,iga):
    vm=s['path_vm_MPa' if iga else 'sample_MPa']
    assert len(vm)==68
    assert abs(2*math.log(sum(math.exp(.5*x) for x in vm))-s['KS_MPa'])<1.e-9
    assert abs(max(vm)-s['path_peak_MPa' if iga else 'peak_on_paths_MPa'])<1.e-10
    if iga:
        assert s['min_gram']>0 and s['minimum_scaled_symmetric_eigenvalue']>0
        assert s['nullities']==[6,6] and s['min_gap']>1.e-6
        assert s['residual']<1.e-8 and s['min_J_mm2']>0
        assert s['gap_mm']<1.e-9 and s['anchor_drift_mm']<1.e-9
    else:assert s['imbalance']<1.e-8
    return np.array(vm)
def main():
    out={};rows=[];slopes=[];sol=[]
    for pre,ext in [('','minimum'),('quadratic_','quadratic')]:
        for i in range(2):
            x=load(pre+'opt_C_'+str(i));b=x['final']
            hist=x['history']+[x['initial'],b]
            e=[]
            assert x['success'] and min(x['margins'])>-1.e-8 and x['margins'][1]>0 and x['margins'][2]>0
            assert all(p['min_gram']>0 and p['nullities']==[6,6] and p['min_gap']>1.e-6 for p in hist)
            assert all(p['gap_mm']<1.e-9 and p['anchor_drift_mm']<1.e-9 and p['min_J_mm2']>0 and p['residual']<1.e-8 for p in hist)
            assert all(t['anchor_residual']<1.e-12 and t['joint_residual']<1.e-12 and t['effective_rank']==4 for t in x['trace_extension'])
            assert x['trace_extension'][1]['anchor_rank']==8 and b['line_moment_rms_N']>1.e-5
            grad=np.array(b['jac'][0]);pos=np.array(b['beta_mm'])/36
            lag=360*grad/x['initial']['C_Nmm']+2*pos*x['multipliers'][0]
            assert abs(norm(lag)-x['stationarity'])<1.e-11
            for c in x['checks']:
                fd=(np.array(c['plus'])-c['minus'])/(2*c['h_mm'])
                assert np.allclose(fd,c['central'],atol=1.e-11,rtol=1.e-10)
                err=np.linalg.norm(fd-c['adjoint'],axis=1)/np.linalg.norm(fd,axis=1)
                assert np.allclose(err,c['rel_error'],atol=1.e-12)
                if c['h_mm']==.01:e.append(err)
                slopes.append(dict(extension=ext,level=i+1,point=c['point'],step_mm=c['h_mm'],C_error=err[0],KS_error=err[1],area_error=err[2]))
            assert len(e)==3 and len(x['checks'])==12
            out[pre+'search_'+str(i)]=dict(final=b['beta_mm'],iterations=x['iterations'],stationarity=norm(lag),margins=x['margins'],
            max_relative_gradient_errors=np.max(e,axis=0).tolist(),max_gap_mm=max(y['gap_mm'] for y in hist),
            max_anchor_error_mm=max(y['anchor_drift_mm'] for y in hist),min_gap=min(y['min_gap'] for y in hist),
            min_jacobian=min(y['min_J_mm2'] for y in hist),max_eq=max(y['residual'] for y in hist))
            sol.append(dict(extension=ext,level=i+1,p1=b['beta_mm'][0],p2=b['beta_mm'][1],iterations=x['iterations'],norm_p_mm=norm(b['beta_mm']),
                    min_margin=min(x['margins']),KS_margin=x['margins'][1],area_margin=x['margins'][2],lambda_scaled=x['multipliers'][0],
                    stationarity_scaled=norm(lag),stationarity_unscaled=norm(lag)/10,max_joint_change_mm=peak(b['beta_mm'])['abs_max_mm'],
                    min_fold_deg=b['fold_range_deg'][0],max_fold_deg=b['fold_range_deg'][1],moment_RMS_N=b['line_moment_rms_N'],
                    rms_jump_mm=b['translation_jump_rms_mm'],rms_rotation_jump_rad=b['rotation_jump_rms_rad']))
        t=load(pre+'cross_iga')
        add=load('fixed_profile_cross')[ext]
        for i,n in enumerate([40,80,120]):
            for ig,k,record,other in [(True,'IGA',t[str(i)],add['iga'][str(i)]),(False,'FE',load(pre+'fe_'+str(n)),add['fe'][str(n)])]:
                c='C_Nmm' if ig else 'compliance_Nmm'
                comp='path_vm_MPa' if ig else 'sample_MPa'
                x=record['reference'];initial=np.asarray(x[comp])
                for name,d in list(record.items())+[('cross',other)]:
                    vm=check_sample(d,ig)
                    if name!='reference':
                        assert d[c]<x[c] and d['KS_MPa']<x['KS_MPa']
                        assert np.allclose(d['beta_mm'],add['p_mm'] if name=='cross' else load(name)['final']['beta_mm'])
                    rows.append(dict(extension=ext,analysis=k,level=i+1,contour=name,compliance_Nmm=d[c],compliance_drop_pct=pct(d[c],x[c]),
                        KS_MPa=d['KS_MPa'],KS_drop_pct=pct(d['KS_MPa'],x['KS_MPa']),peak_A_MPa=max(vm[:34]),peak_B_MPa=max(vm[34:]),
                        percent_change_A=-pct(max(vm[:34]),max(initial[:34])),percent_change_B=-pct(max(vm[34:]),max(initial[34:])),
                        increased=int(np.sum(vm>initial)),max_increase_pct=float(np.max((vm/initial-1.)*100))))
    O=load("orientation");assert len(O)==9
    oh=[]
    for y in O:
        pos,neg,wr=y['corrected'],y['omission'],y['wrenches']
        assert pos['rel_matrix']<1.e-10 and max(pos['rel_C'],pos['rel_KS'],pos['rel_displacement'])<1.e-8
        assert abs(pos['work_difference_Nmm'])<1.e-8 and abs(neg['work_difference_Nmm'])>1.
        assert wr['relative_force_error']<1.e-8 and wr['relative_moment_error']<1.e-8
        oh.append(dict(extension=y['extension'],contour=y['design'],mesh=y['mesh'],
            corrected_matrix_error=pos['rel_matrix'],omitted_matrix_error=neg['rel_matrix'],
            work_forward_Nmm=sum(pos['baseline_work_Nmm']),work_reversed_Nmm=sum(pos['test_work_Nmm']),
            correct_work_diff_Nmm=pos['work_difference_Nmm'],omitted_work_diff_Nmm=neg['work_difference_Nmm'],
            C_error=pos['rel_C'],KS_error=pos['rel_KS'],displacement_error=pos['rel_displacement'],
            rel_force_residual=wr['relative_force_error'],rel_moment_residual=wr['relative_moment_error']))
    geo=load('geometry_checks')
    out['max_change_mm']=geo['minimum']['peak']['abs_max_mm']
    out['unconstrained_anchor_mm']=geo['no_interior_constraint_drift_mm']
    out['max_profile_difference_mm']=geo['minimum']['difference_between_optimizations']['abs_max_mm']
    out['reversal_absolute_max']={k:largest(y[k] for y in oh) for k in list(oh[0])[3:]}
    out['FD_at_0p01mm']={k:max(s[k] for s in slopes if s['step_mm']==.01) for k in ['C_error','KS_error','area_error']}
    columns('common_checks',rows);columns('gradient_checks',slopes);columns('shape_solutions',sol);columns('interface_checks',oh)
    Path('verification.json').write_text(json.dumps(out,indent=2,allow_nan=False),encoding='utf8')
    print(json.dumps(out,indent=1))
if __name__=='__main__':main()
