"""Fixed profiles on a common stress recovery grid. The IGA integration rule stays unchanged."""
from common_plan import *
def profile(label):
    if label=='reference':return published
    if label=='full_design':f='diagnostics/previous_search_6x4.json'
    elif label=='matched':f='common_search/search_6x4.json'
    else:f='results/search_'+label+'.json'
    return np.asarray(read(Path(f))['final']['x'])
labels=['reference','4x3','mean_4x3','6x4','mean_6x4','full_design','matched']
def compare(out,which):
    out.mkdir(exist_ok=True,parents=True)
    for label in which:
        x=profile(label)
        results=[]
        for mesh in [(8,6),(12,8)]:
            for order in ([2,None] if label in ('reference','6x4') else [2]):
                lib.CompactAssembly.groin_rotation_degree=order
                records=match(label,x,mesh,32,True)
                for row in records:row.update(rotational_penalty='quadratic' if order==2 else 'full')
                print(label,mesh,order,*[max(row[k] for row in records) for k in ['native_peak_MPa','peak_MPa','energy_Nm']],flush=True)
                results.extend(records)
        dump(out/('station_'+label+'.csv'),results)
    lib.CompactAssembly.groin_rotation_degree=2
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,default=Path('common_search'));p.add_argument('--profiles',nargs='+',default=labels)
    a=p.parse_args()
    compare(a.out,a.profiles)
