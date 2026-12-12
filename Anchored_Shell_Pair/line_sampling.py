"""Perturb the local finite-difference increment and endpoint offset independently."""
from anchored import *
from unittest.mock import patch as change
import csv
def run():
    rows=[]
    for mode,pre in [('minimum',''),('quadratic','quadratic_')]:
        select_extension(mode)
        rec=json.loads(Path(pre+'opt_C_1.json').read_text())
        for p in ['initial','final']:
            if mode=='quadratic' and p=='initial':continue
            x=rec[p]['beta_mm']
            for key,settings in [('PARAMETRIC_STEP',[1.e-4,2.e-4,4.e-4]),('ENDPOINT_OFFSET',[1.e-11,1.e-9])]:
                for h in settings:
                    with change.object(kl,key,h):
                        context=(kl.PARAMETRIC_STEP,kl.ENDPOINT_OFFSET)
                        y=state(x,1,False,False)
                    err=[abs(y[k]/rec[p][k]-1) for k in ['C_Nmm','KS_MPa','line_moment_rms_N']]
                    rows.append([mode,p,*context,y['C_Nmm'],y['KS_MPa'],y['line_moment_rms_N'],*err])
    with open('line_sampling.csv','w',encoding='utf8',newline='') as f:
        w=csv.writer(f)
        w.writerow(['extension','state','local_step_factor','endpoint_offset','C_Nmm','KS_MPa','moment_RMS_N','rel_C','rel_KS','rel_RMS_moment'])
        w.writerows(rows)
    print('Maximum relative changes in C, KS and moment RMS:',np.max(np.asarray([r[-3:] for r in rows]),axis=0))
if __name__=='__main__':run()
