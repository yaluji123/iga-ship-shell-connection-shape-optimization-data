"""Assemble the common-position comparisons from the individual analysis files."""
from rank_evaluation import *
import csv
root=Path('common_search')
def stations(k,mesh,penalty='quadratic'):
    with (root/('station_'+k+'.csv')).open(encoding='utf8') as f:
        z=[v for v in csv.DictReader(f) if v['mesh']==mesh and v['rotational_penalty']==penalty]
    assert [a['load'] for a in z]==[format(i,'04b') for i in range(16)]
    assert all(abs(float(a['max_plan_error_mm']))<1.e-8 and int(a['count'])==32768 for a in z)
    return z
def vec(z,col):return np.asarray([float(i[col]) for i in z])
def fe(k,n):
    f={'full_design':'diagnostics/previous/inputs/fe_6x4.json','matched':'common_search/fe_6x4.json'}.get(k,'results/fe_'+k+'.json')
    doc=read(Path(f))
    assert np.max(abs(np.array(doc['a_b'])-profile(k)[:2]))<1e-10
    return doc['mesh_results'][str(n)]['0.56']
def run():
    results=[];accuracy=[];comparison=[]
    for key in labels:
        x=profile(key)
        rec=dict(profile=key,a=x[0],b=x[1])
        for num,mesh in [(8,'8x6'),(12,'12x8')]:
            z=stations(key,mesh)
            for v,k in [('native','native_peak_MPa'),('common','peak_MPa'),('energy','energy_Nm')]:
                rec[v+str(num)]=max(vec(z,k))
            if key in ['reference','6x4']:
                for penalty in ['full','quadratic']:
                    u=stations(key,mesh,penalty)
                    ff=np.array(fe(key,32)['peak_by_case_MPa'])
                    for method,name in [('native','native_peak_MPa'),('common','peak_MPa')]:
                        rel=abs(vec(u,name)/ff-1)*100
                        accuracy.append(dict(profile=key,grid=mesh,rotation=penalty,stations=method,mean_abs_pct=rel.mean(),max_abs_pct=rel.max()))
        for n in (16,24,32):
            z=fe(key,n)
            pk=np.array(z['peak_by_case_MPa']);en=np.array(z['energy_by_case_Nm'])
            b=fe('reference',n)
            rec['fe'+str(n)]=max(pk)
            rec['U'+str(n)]=max(en)
            rec['low'+str(n)]=pk[0]
            if key!='reference':assert max(en)<=.99*max(b['energy_by_case_Nm'])
            if key=='matched':
                assert max(z['relative_force_balance'])<1.e-6
                for i in range(16):
                    j=int((i>>1)+8*(i%2))
                    assert abs(pk[j]-pk[i])<1e-6 and abs(en[j]-en[i])<1e-6
                    comparison.append(dict(elements=12*n*n,load=format(i,'04b'),peak_MPa=pk[i],energy_Nm=en[i],peak_change_pct=100*(pk[i]/b['peak_by_case_MPa'][i]-1),energy_change_pct=100*(en[i]/b['energy_by_case_Nm'][i]-1),force_imbalance=z['relative_force_balance'][i]))
        results.append(rec)
    def order(c):return [q['profile'] for q in sorted(results[1:5],key=lambda r:r[c])]
    assert order('common8')==order('common12')==order('fe16')==order('fe24')==order('fe32')
    for key in ('energy8','energy12'):
        assert all(r[key]<=.99*results[0][key] for r in results[1:])
    assert max(read(root/'gauge_native.json')['worst'].values())<1e-6
    for z in read(root/'fixed_site_checks.json').values():
        assert z[-1]['max_near_envelope']<3e-5 and z[-1]['max_all']<1e-4
    dump(root/'comparison.csv',results)
    dump(root/'sampling_discrepancy.csv',accuracy)
    dump(root/'matched_by_load.csv',comparison)
    print('Verified',len(results),'profiles and',len(comparison),'independent matched load cases.')
if __name__=='__main__':run()
