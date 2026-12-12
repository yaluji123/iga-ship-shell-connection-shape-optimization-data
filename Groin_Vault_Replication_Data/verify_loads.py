from pathlib import Path
import json,csv,numpy as np
R=Path('paired')
D=Path('diagnostics')
def load(p):return json.loads(p.read_bytes())
def read(p):
 with p.open(encoding='utf-8-sig') as f: return list(csv.DictReader(f))
def ratio(ys):
 return 100*(np.asarray(ys[1])/ys[0]-1)
def select(rows,mesh,name,t=None):
 z=[q for q in rows if q['mesh']==mesh and q['design']==name and (t==None or q['treatment']==t)]
 assert len(z)==16 and [s['load'] for s in z]==[format(i,'04b') for i in range(16)]
 return z
def vals(z,k):return np.asarray([float(v[k]) for v in z])
def check(R,D,A,C):
 checks=load(C/'audit_summary.json')
 assert checks['counts']==[90,1920,240] and max(checks['iga'].values())<1e-6 and max(checks['fe'].values())<1e-6 and max(checks['variation_h1e4'].values())<1.e-3
 rr=read(R/'sensitivity_comparison.csv')
 assert len(rr)==16
 for site in ['max_active_gradient_relative_error','max_peak_site_gradient_relative_error','max_per_load_site_gradient_relative_error']:
    assert max(float(r[site]) for r in rr if float(r['step'])==1.e-4)<3.e-5
 Y=load(R/'summary.json')
 for n,z in Y['searches'].items():
    assert z['success'] and z['minimum_slack']>=-2e-8 and z['stationarity_residual']<2.e-5
 for z in Y['fe']:
    if z['design']=='reference':continue
    assert z['max_energy_Nm_reduction_pct']>=1 and z['peak_MPa_reduction_pct']>0
 for tag in ['stress','energy']:
    r=load(A/(tag+'_opt.json')); a=load(A/(tag+'_checks.json')); f=load(A/(tag+'_fe.json'))
    assert r['success'] and r['minimum_slack']>=-2.e-8 and r['stationarity']<3.e-5 and a['max_active_error']<1.3e-4
    assert len(f)==3 and all(len(z['energy_by_case_Nm'])==16 for z in f.values())
    if tag=='stress':assert all(z['energy_ratio']<=.99 for z in f.values())
    if tag=='energy':assert all(z['stress_ratio']>.995 for z in f.values())
    print('adjustable',tag,r['final']['x'],a['max_active_error'],[(u,round(z['stress_ratio'],6),round(z['energy_ratio'],6)) for u,z in f.items()])
 i=read(D/'iga_probe.csv'); f=read(D/'current/fe_probe.csv')
 assert len(i)==384 and len(f)==96
 a=read(D/'common_plan.csv');assert len(a)==64 and max(vals(a,'max_plan_error_mm'))<1.e-8
 for n in ['reference','6x4']:
    opt=load(D/f'refinement_{n}.json')
    assert max(opt['worst'].values())<1.e-6
    assert len(opt['cases'])==64
 t=read(D/'fine_cutoff.csv');assert len(t)==64 and max(abs(vals(t,'energy_shift')))<1.e-6 and max(abs(vals(t,'peak_shift')))<1.e-6
 out=[]
 for kind,grids in [('IGA',['4x3','6x4','8x6','12x8']),('FE',['3072','6912','12288'])]:
    for mesh in grids:
        ref,end=[select(i,mesh,n,'quadratic') if kind=='IGA' else select(f,mesh,n) for n in ['reference','6x4']]
        da=ratio([vals(k,'peak_MPa') for k in [ref,end]])
        de=ratio([vals(k,'energy_Nm') for k in [ref,end]])
        assert list(np.where(da>0)[0])==[0],(kind,mesh,da)
        if mesh!='4x3':assert list(np.where(de>0)[0])==[0,7,11,13,14,15],(kind,mesh,de)
        for j in range(16):
            out.append([kind,mesh,ref[j]['load'],ref[j]['peak_MPa'],end[j]['peak_MPa'],da[j],ref[j]['energy_Nm'],end[j]['energy_Nm'],de[j],ref[j]['mean100_MPa'],end[j]['mean100_MPa']])
 with (D/'paired_loads.csv').open('w',encoding='utf8',newline='') as h:
    wr=csv.writer(h);wr.writerow('method mesh load reference_peak_MPa optimized_peak_MPa peak_change_percent reference_bending_Nm optimized_bending_Nm bending_change_percent reference_mean100_MPa optimized_mean100_MPa'.split());wr.writerows(out)
 print('same load cases',len(out))
 for mesh in ['8x6','12x8']:
    for key in ['reference','6x4']:
        R1=select(i,mesh,key,'quadratic');R2=select(f,'12288',key)
        for k in ['energy_Nm','mean100_MPa']:
            shift=vals(R1,k)/vals(R2,k)-1
            print(mesh,key,k,np.max(abs(shift)),shift[5])
 zs=read(D/'penalty_controls.csv')
 assert len(zs)==36
 for z in zs:
    if not z['treatment'] in ['full','groin_rotation_p2']:continue
    g=select(i,z['mesh'],'reference' if z['profile']=='reference' else 'prior','original' if z['treatment']=='full' else 'quadratic')
    assert abs(float(z['peak0000_MPa'])-float(g[0]['peak_MPa']))<1.e-6 and abs(float(z['energy0101_Nm'])-float(g[5]['energy_Nm']))<1.e-7
 print('PASS')
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser()
 p.add_argument('--inputs',default=Path('results'),type=Path);p.add_argument('--checks',default=Path('checks'),type=Path)
 p.add_argument('--auxiliary',default=Path('adjustable'),type=Path)
 a=p.parse_args();check(a.inputs,D,a.auxiliary,a.checks)
