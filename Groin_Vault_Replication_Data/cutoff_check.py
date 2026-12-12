"""Check sensitivity to the rank cutoff for the most closely spaced small eigenvalues."""
from profile_search import *
def run(folder):
    rows=[]
    try:
        for tol in (5.e-14,2.e-13,1.e-12):
            lib.kl.Patch.relative_cutoff=tol
            for mesh in ['4x3','6x4','8x6']:
                base=read(folder/f'checks_segment_{mesh}.json')
                for key in ['published','6x4']:
                    lib.CompactAssembly.endpoint_rule='segment'
                    m=Fixed(tuple(base['spans']),4)
                    m.detail=True
                    rec=base['designs'][key]
                    after=m.response(np.array(rec['x']))
                    diffs={k:after[k]/rec[k]-1 for k in ['vm_MPa','bending_Nm']}
                    row=dict(tol=tol,mesh=mesh,design=key,relative_changes=diffs,
                            numerical_nullity=[p['size']-p['rank'] for p in after['rank']],
                            min_kept_relative=min(p['smallest_kept_relative'] for p in after['rank']),
                            max_zero_energy_flux_ratio=max(p['max_zero_energy_flux_ratio'] for p in after['controls']))
                    print(row,flush=True)
                    rows.append(row)
                    save(folder/'cutoff_check.json',rows)
    finally:lib.kl.Patch.relative_cutoff=1.e-13
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=Path('results'))
    run(parser.parse_args().out)
