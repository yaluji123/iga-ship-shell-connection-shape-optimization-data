from pathlib import Path
import csv, argparse
from profile_search import np,read,save,lib
from verify_branches import verify_search, NEAR

def verify_perturbations(block, check):
    """Audit all selected derivatives from stored positive and negative states."""
    s=block['sites']
    u=block['centre']
    assert block['rotation_projection_degree']==2 and block['rho_near']==NEAR
    idx=np.array(block['representative_site_indices'])
    assert len(idx)==16 and all(s['tags'][j]==[i,*u['tags'][i]] for i,j in enumerate(idx))
    assert np.allclose(np.asarray(s['values'])[idx],u['values'][16:],rtol=1.e-10,atol=1.e-9)
    val=np.asarray(u['values']); sites=np.asarray(s['values'])
    near=np.array(block['near_load_rows']); si=np.array(block['near_global_sites'])
    assert np.array_equal(near,np.r_[np.where(val[:16]>=val[:16].max()*(1.-NEAR))[0],
                        16+np.where(val[16:]>=val[16:].max()*(1.-NEAR))[0]])
    assert np.array_equal(si,np.where(sites>=val[16:].max()*(1.-NEAR))[0])
    a=near[near<16]
    g=np.asarray(u['gradient'])
    gs=np.asarray(s['gradient'])
    h=check['h'];dirs=np.array(check['directions'])
    assert len(dirs)==3 and np.allclose(dirs[:2],np.eye(2))
    def collect(arm,key):
        return np.asarray([row[key] for row in check[arm]]).T
    p,m=[collect(arm,'values') for arm in ('plus','minus')]
    ps,ms=[collect(arm,'site_values') for arm in ('plus','minus')]
    # The tags for finite differences are exactly those of the centre.
    dsite=(ps-ms)/(2*h)
    dif=np.vstack(((p[:16]-m[:16])/(2*h),dsite[idx]))
    def error(x,y):
        return np.linalg.norm(x[:,:2]-y,axis=1)/np.maximum(1.e-10,np.linalg.norm(x[:,:2],axis=1))
    def close(x,y):
        assert np.allclose(x,y,rtol=1.e-8,atol=1.e-10)
    close(dif,check['central_slopes_by_branch'])
    close(error(dif,g),check['relative_by_branch'])
    close(error(dsite,gs),check['relative_by_site'])
    close(max(error(dif,g)[a]),check['active_energy_max_relative_error'])
    close(max(error(dif,g)[near]),check['active_row_max_relative_error'])
    close(max(error(dsite,gs)[si]),check['active_site_max_relative_error'])
    close(max(error(dsite,gs)),check['max_all_site_relative_error'])
    for response,grad,initial in [(0,g[a],val[a]),(1,gs[si],sites[si])]:
        face=slice(16*response,16*(response+1))
        for sign,arm in enumerate([p,m]):
            field='positive_step_slope' if not sign else 'negative_step_slope'
            fd=(arm[face].max(axis=0)-val[face].max())/h
            slopes=(-1)**sign*grad@dirs.T
            linear=(slopes+(initial-initial.max())[:,None]/h).max(axis=0)
            scale=max(1.e-10,np.linalg.norm(grad,axis=1).max())
            close(fd,check[field][response])
            close(slopes.max(axis=0),check['near_active_prediction'][response][sign])
            close(linear,check['linearized_step_slope'][response][sign])
            close(abs(fd-linear)/scale,check['scaled_step_discrepancy'][response][sign])


grids=('4x3','6x4','8x6')
designs=('4x3','mean_4x3','6x4','mean_6x4')
def summarize(folder):
    def get(f):return read(folder/(f+'.json'))
    def write(fn,rows):
        with (folder/fn).open('w',newline='',encoding='utf8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader();w.writerows(rows)
    def drop(x,d):return 100*(1-x/d)
    def orbit_max(a):
        x=np.array(a)
        y=x[[int(format(i,'04b')[1:]+format(i,'04b')[0],2) for i in range(16)]]
        return float(np.abs(x-y).max())
    ref=[.385,.326,.56]
    X={'published':ref}
    summary={};iga=[];fe=[];checks=[];eql=[];sens=[]
    q=np.linspace(0.,1.,301)
    def z(x):return lib.groin_iga.plan_profile_values(q,np.asarray(x))[1]
    for key in designs:
        s=get('search_'+key)
        assert s['success'] and s['minimum_slack']>=-2.e-8
        assert s['reference']['x']==ref and s['final']['x'][-1]==.56
        assert s['configuration']['tolerance']==2.e-8
        assert s['rule']==('mean' if 'mean' in key else 'segment')
        X[key]=s['final']['x']
        verify_search(s)
        assert all(len(row['patch_maxima'])==128 for row in s['history'])
        assert all(k==(126 if key.endswith('4x3') else 189)-4 for h in s['history'] for k in h['patch_ranks'])
        assert min(r['min_gap'] for r in s['history'])>1.e-6
        rec={k:s[k] for k in ['iterations','success','energy_cap_Nm','minimum_slack','stationarity_residual','max_complementarity']}
        rec.update(x=X[key],max_elevation_difference_mm_301_stations=float(np.max(abs(z(X[key])-z(ref)))),
                   min_gap_iterates=min(d['min_gap'] for d in s['history']),
                   max_case_symmetry_spread_MPa=max(orbit_max(d['values'][16:]) for d in s['history']))
        summary[key]=rec
    curves=[]
    for h,k in [('4x3','mean_4x3'),('6x4','mean_6x4'),('4x3','6x4'),('mean_4x3','mean_6x4')]:
        curves.append(dict(first=h,second=k,max_height_difference_mm=float(np.max(np.abs(z(X[h])-z(X[k]))))))
    for mesh in grids:
        for rule in ['segment','mean']:
            data=get('checks_'+rule+'_'+mesh)['designs']
            d=data['published']
            assert set(data)==set(X)
            for key,val in data.items():
                assert val['x']==X[key]
                assert val['geometry_gap_mm']<1.e-6 and val['residual']<2.e-8
                assert all(w['size']-w['rank']==4 for w in val['rank'])
                for link in val['interface_details']:
                    lengths=np.array(link['lengths_mm'])
                    assert np.max(abs(np.array(link['weights_mm'])-(lengths if rule=='segment' else lengths.mean())))<1.e-8
                    for ac in link['calibrations']:
                        x,y=ac['bound']
                        assert abs(1-9*x*y/(x+y)/ac['eta'])<1.e-12
                link=val['interface_details'][4]
                assert abs(max(val['energy_by_case'])-val['bending_Nm'])<1.e-10
                assert abs(max(val['stress_by_case'])-val['vm_MPa'])<1.e-10
                detail=dict(grid=mesh,rule=rule,design=key,stress_MPa=val['vm_MPa'],energy_Nm=val['bending_Nm'],
                    stress_reduction_pct=drop(val['vm_MPa'],d['vm_MPa']),energy_reduction_pct=drop(val['bending_Nm'],d['bending_Nm']),
                    groin_translation_penalty_N_mm2=link['calibrations'][0]['eta'],groin_rotation_penalty_N=link['calibrations'][1]['eta'],
                    translation_jump_max_mm=val['translation_jump_mm_max'],rotation_jump_max_rad=val['rotation_jump_rad_max'],
                    min_gap=min(w['min_gap'] for w in val['controls']),rank=val['rank'][0]['rank'],patch_dofs=val['rank'][0]['size'],
                    max_relative_flux_on_discarded_modes=max(w['max_zero_energy_flux_ratio'] for w in val['controls']),
                    min_J_mm2=min(w['minimum_J_mm2'] for w in val['rank']),min_kept_relative=min(w['smallest_kept_relative'] for w in val['rank']),
                    residual=val['residual'],geometry_gap_mm=val['geometry_gap_mm'],max_cyclic_difference_MPa=orbit_max(val['stress_by_case']),
                    max_cyclic_difference_Nm=orbit_max(val['energy_by_case']))
                assert detail['min_gap']>1.e-6 and detail['min_J_mm2']>0
                iga.append(detail)
    for mesh in grids[:2]:
        for key,y in get('branch_check_'+mesh).items():
            rule,point=key.split('_')
            choice='published' if point=='published' else (('mean_' if rule=='mean' else '')+mesh)
            assert y['centre']['x']==X[choice]
            near=y['near_load_rows']
            k=[i-16 for i in near if i>=16]
            mx=np.array(y['centre']['values'])[16:][k]
            assert [r['h'] for r in y['checks']]==[2.e-4,1.e-4]
            secants=[np.max(r['scaled_step_discrepancy']) for r in y['checks']]
            # Require a decreasing worst scaled discrepancy on halving h.
            assert secants[1] < secants[0] < .01
            for r in y['checks']:
                verify_perturbations(y,r)
                record=dict(grid=mesh,rule=rule,point=point,step=r['h'],active_energies=len(near)-len(k),
                   near_peak_loads=len(k),near_peak_sites=len(y['near_global_sites']),
                   load_peak_spread_MPa=float(np.ptp(mx)),max_active_gradient_relative_error=r['active_row_max_relative_error'],
                   max_peak_site_gradient_relative_error=r['active_site_max_relative_error'],
                   max_scaled_combined_direction_error=r['max_scaled_combined_direction_error'],
                   max_same_case_relative_gradient_spread=y['sites']['max_active_load_relative_gradient_spread'],
                   max_near_maximum_energy_gradient_relative_error=r['active_energy_max_relative_error'],
                   max_per_load_site_gradient_relative_error=r['max_all_site_relative_error'],
                   max_scaled_one_sided_discrepancy=np.max(r['scaled_step_discrepancy']))
                checks.append(record)
                # A spread of gradients at nearby maxima is evidence of branch
                # switching. It is not a central-difference error.
                assert max(r['active_row_max_relative_error'],r['active_site_max_relative_error'],
                           r['max_scaled_combined_direction_error'],r['max_all_site_relative_error'])<1.e-4
                assert np.all(np.isfinite(r['scaled_step_discrepancy']))
                for i,j in enumerate(('energy','stress')):
                    for d,label in enumerate(('a','b','diagonal')):
                        for sign,fd in enumerate(['positive_step_slope','negative_step_slope']):
                            sens.append(dict(grid=mesh,rule=rule,point=point,step=r['h'],response=j,
                                direction=('+' if sign==0 else '-')+label,
                                near_active_slope=r['near_active_prediction'][i][sign][d],finite_step_slope=r[fd][i][d],
                                linearized_step_slope=r['linearized_step_slope'][i][sign][d],
                                scaled_step_discrepancy=r['scaled_step_discrepancy'][i][sign][d]))
    for n in (16,24,32):
        for label,key in [('reference','published')]+[(k,k) for k in designs]:
            data=get('fe_'+label)
            assert data['a_b']==X[key][:2]
            r=data['mesh_results'][str(n)]['0.56']
            assert abs(r['pressure_plan_area_mm2']-3984375.)<1.e-5 and r['elements_flexible']==8*n*n
            assert max(r['relative_force_balance'])<1.e-6
            for roi,v in r['regional_vm'].items():
                assert abs(np.max(v['means_by_corner_and_case_MPa'])-v['value_MPa'])<1.e-10
            assert max(r['peak_by_case_MPa'])==r['max_von_mises']['value_MPa']
            ar=dict(peak_MPa=r['max_von_mises']['value_MPa'],max_energy_Nm=r['case_total_max_N_m'],
              maximum_absolute_principal_MPa=r['max_abs_principal']['value_MPa'],pointwise_integral_Nm=r['pointwise_envelope_N_m'],
              R100_MPa=r['regional_vm']['100']['value_MPa'],R200_MPa=r['regional_vm']['200']['value_MPa'])
            if key=='published':ref_value=ar
            fe.append(dict(elements=12*n*n,flexible_elements=8*n*n,design=label,**ar,
               **{k+'_reduction_pct':drop(a,ref_value[k]) for k,a in ar.items()},
               max_force_balance=max(r['relative_force_balance']),max_cyclic_difference_MPa=orbit_max(r['peak_by_case_MPa']),
               max_cyclic_difference_Nm=orbit_max(r['energy_by_case_Nm'])))
            for i in range(16):
                eql.append(dict(elements=12*n*n,design=label,mask=format(i,'04b'),stress_MPa=r['peak_by_case_MPa'][i],
                  max_energy_for_this_case_Nm=r['energy_by_case_Nm'][i],load_N=r['pressure_load_by_case_N'][i],
                  relative_imbalance=r['relative_force_balance'][i]))
    assert len(iga)==30 and len(fe)==15 and len(checks)==16
    for fn,items in [('iga_comparison',iga),('fe_comparison',fe),('load_cases_fe',eql),('sensitivity_comparison',checks),('finite_step_slopes',sens),('design_contrasts',curves)]:
        write(fn+'.csv',items)
    answer=dict(cutoff=1.e-13,rotation_projection_degree=2,searches=summary,profile_comparisons=curves,iga=iga,fe=fe,branch_checks=checks)
    save(folder/'summary.json',answer)
    print('Searches',summary)
    print('Shape comparisons',curves)
    print('Active checks',len(checks),'worst discrepancy at step 1e-4:',max(x['max_active_gradient_relative_error'] for x in checks if x['step']==1.e-4))
    for table in [iga,fe]:
        print('Maximum rotation discrepancy MPa and N m:',*[max(q[k] for q in table) for k in ['max_cyclic_difference_MPa','max_cyclic_difference_Nm']])
    print('All cases force residual',max(q['max_force_balance'] for q in fe))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=Path('results'))
    summarize(p.parse_args().out)
