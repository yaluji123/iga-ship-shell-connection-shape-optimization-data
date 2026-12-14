import json,csv
from pathlib import Path
folder=Path(__file__).resolve().parent
root=folder.parent/'Groin_Vault_Replication_Data'
def load(n):return json.loads((root/(n+'.json')).read_text(encoding='utf8'))
fixed=json.loads((folder/'fixed_replay.json').read_text(encoding='utf8'))
def ch(x,y):return (y/x-1)*100
for n,v in fixed.items():
 for key in ('local','whole'):
    print(n,key,'to lit, grid, maxsol',*[round(ch(v['fit'][key],v[q][key]),5) for q in ('published','grid','max_solution')])
    if key+'_min' in v['fit']:print('min base',ch(v['fit'][key+'_min']['value'],v['published'][key]),ch(v['fit'][key+'_min']['value'],v['grid'][key]),'needed for 9.8%',v['grid'][key]/.902)
rows=[]
for n in ['16','24','32']:
    r=load('results/fe_reference')['mesh_results'][n]['0.56']
    e=load('energy_reference/lattice_fe_'+n)
    s=load('common_search/fe_6x4')['mesh_results'][n]['0.56']
    p=load('energy_reference/fe_initial')[n]
    for k in ('pointwise_envelope_N_m','case_total_max_N_m','elementwise_envelope_N_m','stress_MPa'):
        a,b,c,d=[v[k] if k!='stress_MPa' else max(v['peak_by_case_MPa'])for v in (p,r,e,s)]
        rows.append([r['elements_total'],k,a,b,c,d,ch(a,b),ch(b,d),ch(a,d),ch(b,c)])
        print(n,k[:6],*(round(x,4)for x in rows[-1][2:]))
with (folder/'fe_contrasts.csv').open('w',encoding='utf-8-sig',newline='')as o:
    w=csv.writer(o);w.writerow(['Elements','Measure','ParabolaFit','Hawkins','EnergyDesign','StressDesign','PtoH_percent','HtoS_percent','PtoS_percent','HtoE_percent']);w.writerows(rows)
