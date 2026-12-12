"""Cross evaluation at identical p. Both profiles are imposed in both shell constructions."""
from anchored import *
import fe_check, csv
def read(n): return json.loads(Path(n+'.json').read_text(encoding='utf8'))
def run():
    raw={};table=[]
    for mode,prefix in [('minimum',''),('quadratic','quadratic_')]:
        select_extension(mode)
        name=prefix+'opt_C_1'
        k='quadratic_opt_C_1' if mode=='minimum' else 'opt_C_1'
        beta=read(k)['final']['beta_mm']
        other_name='quadratic' if mode=='minimum' else 'minimum'
        raw[mode]=dict(imposed=other_name,p_mm=beta,iga={},fe={})
        for level in range(3):
            combined=read(prefix+'cross_iga')[str(level)]
            own=combined[name]
            reference=combined['reference']
            other=state(beta,level)
            raw[mode]['iga'][level]=other
            for shape,r in ((mode,own),(other_name,other)):
                table.append(['IGA',level+1,mode,shape,*r['beta_mm'],r['C_Nmm'],100*(1-r['C_Nmm']/reference['C_Nmm']),r['KS_MPa'],r['area_mm2']])
            print(mode,level+1,'IGA',other['C_Nmm'],other['KS_MPa'],flush=True)
        for level,n in enumerate((40,80,120)):
            combined=read(prefix+'fe_'+str(n))
            own=combined[name]
            reference=combined['reference']
            other=fe_check.solve(n,beta,mode)
            raw[mode]['fe'][n]=other
            for shape,r in ((mode,own),(other_name,other)):
                table.append(['FE',level+1,mode,shape,*r['beta_mm'],r['compliance_Nmm'],100*(1-r['compliance_Nmm']/reference['compliance_Nmm']),r['KS_MPa'],''])
            print(mode,level+1,'FE',other['compliance_Nmm'],other['KS_MPa'],flush=True)
        Path('fixed_profile_cross.json').write_text(json.dumps(raw,indent=2,allow_nan=False),encoding='utf8')
    with open('fixed_profile_cross.csv','w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['method','level','extension_B','joint_from_level_2_search','p1_mm','p2_mm','C_Nmm','C_reduction_pct','KS_MPa','IGA_area_mm2'])
        w.writerows(table)
if __name__=='__main__':run()
