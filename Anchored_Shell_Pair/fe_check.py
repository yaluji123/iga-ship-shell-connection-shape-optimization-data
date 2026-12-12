"""Independent matching-mesh OpenSees ShellMITC4 re-evaluation.
The geometry is computed directly from cubic polynomials. No IGA code is called.
"""
import os,sys
for n in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[n]='1'
from pathlib import Path
import json
if os.environ.get('OPENSEES_PYTHON_DIR'):sys.path.insert(0,os.environ['OPENSEES_PYTHON_DIR'])
try:import openseespy.opensees as ops
except ModuleNotFoundError:import openseespywin as ops
import numpy as np
from scipy.special import logsumexp
def coords(x,y,side,b,extension="minimum"):
    q,v=np.meshgrid(x,y,indexing='ij')
    dz=3*q*(1-q)*((1-q)*b[0]+q*b[1])
    z=96*q*(1-q)
    if side:
        # Bernstein coefficients of the minimum-norm cubic: 1,-8/15,-4/15,0.
        y1=160*v
        c=(1-v)**3-1.6*(1-v)**2*v-.8*(1-v)*v**2
        if extension=="quadratic":c=(1-v)*(1-3*v)
        z=z+240*v+12*v*(1-v)+c*dz
    else:
        y1=-220*v
        z=z+8*v*(1-v)+(1-v)**3*dz
    return np.stack((600*q,y1,z),axis=2)
def solve(n,b,extension="minimum"):
    ops.wipe()
    ops.model('basic','-ndm',3,'-ndf',6)
    ops.section('ElasticMembranePlateSection',1,210000.,.3,8.,0.)
    q=np.linspace(0.,1.,n+1)
    nodes={}; count=0; locs=[]
    for side,ny in enumerate([n//2,3*n//4]):
        v=np.linspace(0.,1.,ny+1)
        pos=coords(q,v,side,b,extension)
        ids=np.zeros((n+1,ny+1),int)
        if side:ids[:,0]=nodes[0][:,0]
        for i in range(n+1):
            for j in range(side,ny+1):
                count+=1
                ids[i,j]=count
                ops.node(count,*pos[i,j].tolist())
                if side and j in (ny//3,ny):ops.fix(count,1,1,1,0,0,0)
        nodes[side]=ids
    ec=0
    for side in [0,1]:
        ids=nodes[side]
        for i in range(n):
            for j in range(ids.shape[1]-1):
                ec+=1
                el=[ids[i,j],ids[i+1,j],ids[i+1,j+1],ids[i,j+1]]
                if side==0:el=[el[0],el[3],el[2],el[1]]
                ops.element('ShellMITC4',ec,*map(int,el),1)
                locs.append((side,i,j))
    ops.timeSeries('Linear',1);ops.pattern('Plain',1,1)
    f=np.zeros(n+1)
    # Consistent nodal line load per projected mm in x.
    p=-.45*(.7+.6*q)
    f[:-1]+=600/n*(2*p[:-1]+p[1:])/6
    f[1:]+=600/n*(p[:-1]+2*p[1:])/6
    for tag,force in zip(nodes[0][:,-1],f):ops.load(int(tag),0.,0.,float(force),0.,0.,0.)
    ops.constraints('Transformation');ops.numberer('RCM');ops.system('UmfPack')
    ops.algorithm('Linear');ops.integrator('LoadControl',1.);ops.analysis('Static')
    if ops.analyze(1)!=0:raise RuntimeError('FE linear solve failed')
    ops.reactions()
    compliance=sum(w*ops.nodeDisp(int(tag),3) for tag,w in zip(nodes[0][:,-1],f))
    reac=sum((np.asarray(ops.nodeReaction(int(tag)))[:3] for tag in nodes[1][:,[n//4,-1]].ravel()),start=np.zeros(3))
    q0=np.linspace(.1,.9,17)
    # For each path station the four nearest element centres surround the station.
    # Average surface von Mises values from four Gauss points in each of these elements.
    stress=[]
    for s,ny in enumerate([n//2,3*n//4]):
        for u in q0:
            i0,j0=int(round(n*u)),int(round(.1*ny))
            vals=[]
            for i in [i0-1,i0]:
                for j in [j0-1,j0]:
                    tag=s*n*(n//2)+i*ny+j+1
                    assert locs[tag-1]==(s,i,j)
                    res=np.array(ops.eleResponse(tag,"stresses")).reshape(4,8)
                    faces=np.stack([res[:,:3]/8+sg*6*res[:,3:6]/64 for sg in [1,-1]],1)
                    x,y,z=faces.transpose(2,0,1)
                    vals.append(np.sqrt(x*x-x*y+y*y+3*z*z))
            stress.extend(np.array(vals).mean(axis=(0,1)).tolist())
    ops.wipe()
    return dict(nq=n,n_elements=ec,beta_mm=b,compliance_Nmm=float(compliance),reaction_N=reac.tolist(),
                imbalance=float(np.linalg.norm(reac+np.array([0,0,sum(f)]))/abs(sum(f))),
                KS_MPa=float(2*logsumexp(.5*np.array(stress))),peak_on_paths_MPa=float(max(stress)),sample_MPa=stress)
if __name__=='__main__':
    extension=sys.argv[1] if len(sys.argv)>1 else 'minimum'
    assert extension in ('minimum','quadratic')
    prefix='' if extension=='minimum' else 'quadratic_'
    cases={'reference':[0.,0.]}
    for f in sorted(Path('.').glob(prefix+'opt_*.json')):
        cases[f.stem]=json.loads(f.read_text())['final']['beta_mm']
    for n in [40,80,120]:
        record={}
        for k,b in cases.items():
            r=solve(n,b,extension)
            print(n,k,r['n_elements'],r['compliance_Nmm'],r['KS_MPa'],r['peak_on_paths_MPa'],r['imbalance'],flush=True)
            record[k]=r
        Path(prefix+f'fe_{n}.json').write_text(json.dumps(record,indent=2),encoding='utf8')
