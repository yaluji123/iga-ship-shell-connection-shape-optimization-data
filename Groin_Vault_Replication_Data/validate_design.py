"""Verify local discrete optimality on the parameter grid of Hawkins et al."""
from split_search import *
import itertools,sys
folder=Path(sys.argv[1]);base=read(folder/'envelope_4.json')
m=Split((4,3),4);m.objective='envelope';lib.CompactAssembly.endpoint_rule='segment'
scale=np.array([1000,1000,100])
z=np.rint(np.array(base['final']['x'])*scale).astype(int)
cache={}
def probe(z):
    key=tuple(z)
    if key not in cache:
        sys=m.assemble(z/scale)
        u,_,_,res=m.solve(sys)
        env,cases,*_=m.energy(sys,u)
        cache[key]=dict(x=list(z/scale),value=env,case=max(cases),residual=res,gap=sys['gap'])
    return cache[key]['value']
history=[]
for step in range(30):
    choices=[z+delta for delta in itertools.product([-1,0,1],repeat=3)]
    best=min(choices,key=probe)
    history.append(dict(centre=list(z/scale),selected=list(best/scale),new_value=probe(best)))
    print(len(cache),z,best,probe(z),probe(best),flush=True)
    if (best==z).all():break
    z=best
else:raise ValueError('Discrete search did not converge')
last=cache[tuple(z)]
margin=min(probe(i) for i in choices if (i!=z).any())-last['value']
assert margin>0
sites=np.linspace(0.,1.,1001)
elev=lambda x:lib.groin_iga.plan_profile_values(sites,x)[1]
dz=elev(z/scale)-elev(published)
np.savetxt(folder/'discrete_profile.csv',np.column_stack((62.5+937.5*sites,elev(base['initial']['x']),elev(published),elev(z/scale),dz)),delimiter=',',header='X_mm,initial_mm,published_mm,design_mm,difference_mm',comments='')
save(folder/'discrete.json',dict(history=history,minimum_margin_Nm=margin,final=last,delta_max_mm=float(np.max(abs(dz))),samples=list(cache.values())))
print('diff',max(abs(dz)),flush=True)
from cross_staged import evaluate
for n in [16,24,32]:
    x=z/scale
    r=evaluate(n,*x[:2],[x[2]],'SparseGeneral')[str(x[2])]
    save(folder/('lattice_fe_'+str(n)+'.json'),r)
    r0=read(Path('results/fe_reference.json'))['mesh_results'][str(n)]['0.56']
    print(n,r['pointwise_envelope_N_m']/r0['pointwise_envelope_N_m'],max(r['peak_by_case_MPa']),flush=True)
