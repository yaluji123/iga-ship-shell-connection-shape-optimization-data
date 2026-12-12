"""A finer-grid check at fixed designs only. No sensitivity across a rank change."""
from iga_probe import *
from support_audit import test
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--inputs',type=Path,default=Path('results'))
    cli.add_argument('--out',type=Path,default=Path('diagnostics'))
    a=cli.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    cases=[]
    for key,x in [('reference',published),('6x4',np.array(read(a.inputs/'search_6x4.json')['final']['x']))]:
        mesh=(12,8)
        kl.Patch.relative_cutoff=1.e-13
        r=test(mesh,x,'segment')
        assert max(r['worst'].values())<1.e-6
        save(a.out/('refinement_'+key+'.json'),r)
        for cutoff in [1.e-14,1.e-12]:
            kl.Patch.relative_cutoff=cutoff
            group,_=compare(mesh,x)
            for j,g in enumerate(group):
                g.update(design=key,cutoff=cutoff,peak_shift=g['peak_MPa']/r['cases'][j]['peak_MPa']-1,energy_shift=g['energy_Nm']/r['cases'][j]['energy_Nm']-1)
            print(key,cutoff,group[0]['rank'],*[max(abs(g[k]) for g in group) for k in ['peak_shift','energy_shift']],flush=True)
            cases.extend(group)
            dump(a.out/'fine_cutoff.csv',cases)
