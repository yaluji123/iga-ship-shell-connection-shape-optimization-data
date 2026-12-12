"""Check fixed FE plan coordinates, the final objective, and all load cases."""
from rank_evaluation import *
from verify_branches import verify_search
def check():
    out=Path('common_search')
    v=read(out/'search_6x4.json')
    verify_search(v)
    repeat=[]
    for key in ('reference','6x4','matched'):
        rec=match(key,profile(key),(6,4),32,True)
        if key!='6x4':
            q=v['initial'] if key=='reference' else v['final']['state']
            for col,start in [('energy_Nm',0),('peak_MPa',16)]:
                assert np.allclose([r[col] for r in rec],q['values'][start:start+16],rtol=1.e-8)
        else:
            for col,start in [('energy_Nm',0),('native_peak_MPa',16)]:
                q=read(Path('results/search_6x4.json'))['final']['state']
                assert np.allclose([r[col] for r in rec],q['values'][start:start+16],rtol=1.e-8)
        print(key,*[max(r[c] for r in rec) for c in ['native_peak_MPa','peak_MPa','energy_Nm']])
        repeat.extend(rec)
    dump(out/'search_grid.csv',repeat)
if __name__=='__main__':check()
