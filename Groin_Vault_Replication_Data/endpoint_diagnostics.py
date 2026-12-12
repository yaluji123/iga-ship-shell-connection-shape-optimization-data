"""Endpoint calibration diagnostics, cross-evaluation and full-state derivative checks."""
from profile_search import *
def picks(folder):
 d={'published':published}
 for m in ['4x3','6x4','mean_4x3','mean_6x4']:
    p=folder/f"search_{m}.json"
    if p.exists(): d[m]=read(p)['final']['x']
 return {k:np.asarray(v) for k,v in d.items()}
def force(v):
 return np.array([v['bending_Nm'],v['vm_MPa']])
def evaluate(rule,spans,names,folder,checks):
 lib.CompactAssembly.endpoint_rule=rule
 choices=picks(folder)
 data={"spans":spans,"rule":rule,"grade":.12,"quadrature":4,"designs":{}}
 file=folder/f"checks_{rule}_{spans[0]}x{spans[1]}.json"
 if file.exists():
    data=read(file)
 for name in names:
    x=choices[name]
    model=Fixed(spans,4)
    model.detail=True
    check=name in checks or 'all' in checks
    rec=model.response(x,check)
    model.detail=False
    if check:
        grad=np.array(rec['gradient'])
        rec['checks']=[]
        for step in [2.e-4,1.e-4]:
            fd=[];plus=[];minus=[]
            for e in np.eye(3)[:2]*step:
                v1=force(model.response(x+e))
                v2=force(model.response(x-e))
                fd.append((v1-v2)/(2*step))
                plus.append((v1-force(rec))/step)
                minus.append((force(rec)-v2)/step)
            fd=np.array(fd).T
            err=np.linalg.norm(fd-grad,axis=1)/np.linalg.norm(fd,axis=1)
            rec['checks'].append(dict(step=step,central=fd.tolist(),relative_error=err.tolist(),
                  right=np.asarray(plus).T.tolist(),left=np.asarray(minus).T.tolist()))
    data['designs'][name]=rec
    save(file,data)
    print(rule,spans,name,force(rec),rec['translation_jump_mm_max'],rec['rotation_jump_rad_max'],
          rec['checks'][-1]['relative_error'] if check else [],flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('span',type=int)
 p.add_argument('names',nargs='+')
 p.add_argument('--rules',nargs='+',default=['segment','mean'])
 p.add_argument('--check',nargs='+',default=[])
 p.add_argument('--out',type=Path,default=Path("results"))
 a=p.parse_args()
 for r0 in a.rules:evaluate(r0,(a.span,{4:3,6:4,8:6}[a.span]),a.names,a.out,a.check)
