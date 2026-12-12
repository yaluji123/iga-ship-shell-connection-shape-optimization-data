"""Groin profile optimization and sensitivity checks with explicit endpoint rules."""
from pathlib import Path
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key]="1"
for key in ("GROIN_BENCHMARK_DIR","PROJECTED_KL_DIR"):
    os.environ.pop(key,None)
import sys, json, time, argparse
if sys.platform=='win32':
    import ctypes
    ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1),0x4000)
import numpy as np
from scipy.optimize import minimize
import stress_limited_vault as lib
lib.groin_iga.CHARTS=[lib.graded_chart(c,.12) for c in lib.groin_iga.CHARTS]
lib.kl.Assembly=lib.CompactAssembly
lib.groin_iga.tie_operators=lib.compact_ties
published=lib.PUBLISHED.copy()
def save(f,r):
    f.write_text(json.dumps(r,indent=2,allow_nan=False),encoding='utf8')
def read(f):
    return json.loads(f.read_text(encoding='utf8'))

class Fixed(lib.StressLimitedVault):
    ndesign=2
    detail=False
    def diagnostics_hook(self,sys,U,by_case):
        if not self.detail:
            return {}
        full=(sys["T"]@U)@lib.ALL
        ts=[]; rs=[]; w=[]
        for j,(vi,tr,we) in enumerate(sys["traces"]):
            v=tr@full[vi]
            ts.append(np.sum(v[:,:3]**2,axis=1))
            rs.append(v[:,3]**2)
            w.append(we)
        t,q,a=np.vstack(ts),np.vstack(rs),np.concatenate(w)
        statuses=[p.spectral_status for p in sys['patches']]
        metrics=[]
        for s in range(2):
            ca=[d['calibrations'][s] for d in sys['diagnostics']]
            pen=np.array([c['eta'] for c in ca])
            metrics.append(dict(penalty_min=float(pen.min()),penalty_max=float(pen.max()),
                            min_gap=min(min(c['spectral_gap']) for c in ca),max_zero_energy_flux_ratio=max(max(c['rigid_trace_rel']) for c in ca)))
        peaks=np.zeros(16)
        for i,part in enumerate(sys['patches']):
            sl=slice(*sys['offsets'][i:i+2])
            ss=part.gauss_stress@full[sl]
            peaks=np.maximum(peaks,lib.kl.vm(np.moveaxis(ss,2,-1)).max(axis=(0,1)))
        return dict(translation_jump_mm_max=float(np.sqrt(t.max())),rotation_jump_rad_max=float(np.sqrt(q.max())),
                    translation_jump_mm_rms_max=float(np.sqrt((a@t).max()/a.sum())),rotation_jump_rad_rms_max=float(np.sqrt((a@q).max()/a.sum())),
                    controls=metrics,rank= statuses,energy_by_case=by_case.tolist(),stress_by_case=peaks.tolist(),
                    interface_details=sys['diagnostics'])
