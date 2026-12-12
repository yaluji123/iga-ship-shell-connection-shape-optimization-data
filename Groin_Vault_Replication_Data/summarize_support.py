"""Read all recorded support checks. Check all IGA and FE loads, output unrounded CSV."""
from pathlib import Path
import numpy as np
import json,csv, argparse
from itertools import product
def read(f):return json.loads(f.read_text(encoding='utf-8-sig'))
def save_table(file,rows):
    with file.open('w',encoding='utf8',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=rows[0].keys())
        w.writeheader();w.writerows(rows)
def evaluate(folder,results):
    configurations=[];all_cases=[];rigid=[]
    for rule,grid,design in product(('segment','mean'),('4x3','6x4','8x6'),('published','4x3','6x4','mean_4x3','mean_6x4')):
        d=read(folder/(rule+'_'+grid+'_'+design+'.json'))
        assert d['mesh']==list(map(int,grid.split('x'))) and d['rule']==rule
        if design!='published':
            assert d['shape']==read(results/('search_'+design+'.json'))['final']['x']
        record=dict(rule=rule,spans=grid,profile=design)
        for r in d['rigid']['modes']:
            assert r['strain']<1.e-10 and r['curvature_per_mm']<1.e-10
            assert max(r['fit_error_mm'],r['translation_jump_mm'],r['rotation_jump_rad'])<1.e-10
            assert max(r['absolute_patch_energy_Nmm'],r['tie_force_N'],r['stress_MPa'])<1.e-6
            rigid.append({**record,**r})
        assert d['rigid']['dT_da_db_de_max_scaled_error']<1.e-8
        assert d['rigid']['rigid_map_derivative']<1.e-10
        cases=d['cases']
        assert len({(c['gauge'],c['load']) for c in cases})==64
        for key,num in d['worst'].items():
            assert max(c[key] for c in cases)==num
            assert num<1.e-6,(record,key,num)
        det=read(results/f'checks_{rule}_{grid}.json')['designs'][design]
        for c in cases:
            if c['gauge']==0:
                idx=int(c['load'],2)
                assert abs(c['peak_MPa']-det['stress_by_case'][idx])<1.e-6
                assert abs(c['energy_Nm']-det['energy_by_case'][idx])<1.e-7
            all_cases.append({**record,**c})
        configurations.append({**record,**d['worst'],'dT_scaled_error':d['rigid']['dT_da_db_de_max_scaled_error']})
    save_table(folder/'iga_gauge_cases.csv',all_cases)
    save_table(folder/'iga_gauge_maxima.csv',configurations)
    save_table(folder/'rigid_modes.csv',rigid)
    fe=[]
    for design in ['reference','4x3','6x4','mean_4x3','mean_6x4']:
        d=read(results/('fe_'+design+'.json'))
        if design!='reference':assert d['a_b']==read(results/('search_'+design+'.json'))['final']['x'][:2]
        for name,t in d['mesh_results'].items():
            r=t['0.56']
            e,p=np.asarray(r['energy_by_case_Nm']),np.asarray(r['peak_by_case_MPa'])
            order=r['support_order'];arr=np.asarray(r['reaction_by_case_xyz_N'])
            ids=[order.index(i) for i in ([1,0],[1,1],[0,1],[0,0])]
            forces=arr[:,ids,:]
            for i in range(16):
                j=(i>>1)+8*(i%2)
                assert abs(r['pressure_load_by_case_N'][i]-(3.75+.25*bin(i).count('1')*6.56)*3984.375)<1.e-6
                vec=np.roll(forces[i],1,axis=0)
                expected=np.column_stack((-vec[:,1],vec[:,0],vec[:,2]))
                rf=np.linalg.norm(expected-forces[j])/np.linalg.norm(expected)
                row=dict(profile=design,elements=r['elements_total'],load=f"{i:04b}",rotated=f"{j:04b}",
                  peak_MPa=p[i],energy_Nm=e[i],abs_rotation_peak_error_MPa=abs(p[i]-p[j]),
                  relative_energy_error=abs(e[i]-e[j])/e[i],relative_reaction_error=rf,relative_force_balance=r['relative_force_balance'][i])
                assert max(list(row.values())[-4:])<1.e-6,row
                fe.append(row)
    save_table(folder/'fe_rotations.csv',fe)
    assert len(fe)==240
    orient=read(folder/'orientation.json')
    assert len(orient)==8 and all(r['relative_K']<1.e-8 and r['relative_endpoint_error']<1.e-9 for r in orient)
    var=read(folder/'support_variation.json')
    err={k:max(r['checks'][-1][k] for r in var) for k in ['energy','displacement','peak_branch']}
    assert max(err.values())<1.e-3
    summary=dict(counts=[len(rigid),len(all_cases),len(fe)],iga={k:max(a[k] for a in configurations) for k in list(configurations[0])[3:]},
                 fe={k:max(a[k] for a in fe) for k in list(fe[0])[-4:]},
                 rigid={k:max(a[k] for a in rigid) for k in list(rigid[0])[4:]},variation_h1e4=err,
                 reversed_K=max(r['relative_K'] for r in orient),reversed_endpoint=max(r['relative_endpoint_error'] for r in orient))
    (folder/'audit_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
    print(summary)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,default=Path('checks'))
    p.add_argument('--inputs',type=Path,default=Path('results'))
    args=p.parse_args()
    evaluate(args.out,args.inputs)
