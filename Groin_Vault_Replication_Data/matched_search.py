"""Control search using fixed plan points only for stress recovery."""
from split_search import *
import hawkins_independent as h
from functools import lru_cache
@lru_cache(None)
def positions(n=32):
    xyz,conn,_,pads=h.build_mesh(n,n,published[:2],1.3,'projected_x')
    _,_,basis=h.cell_measures(xyz,conn)
    flex=~np.all(np.isin(conn,np.concatenate(list(pads.values()))),axis=1)
    pos=np.einsum('ab,ebd->ead',basis,xyz[conn[flex]-1]).reshape(-1,3)[:,:2]-1000.
    side=np.argmax(pos@np.array([[0.,-1.],[1.,0.],[0.,1.],[-1.,0.]]).T,axis=1)
    uv=[]
    for i in range(8):
        xy=pos@lib.groin_iga.ROT[i//2]
        keep=np.where((side==i//2)&((xy[:,0]>0)==(i%2==1)))[0]
        X=1000-abs(xy[keep,0]);v=(1000+xy[keep,1])/X
        xi=(np.sqrt(.12**2+3.52*(X-62.5)/937.5)-.12)/1.76
        u=np.column_stack([xi,v])
        assert len(keep)==4*n*n and u.min()>0 and u.max()<1
        uv.append((u,pos[keep]))
    return uv

class FixedRows:
    def __init__(self,p,uv,ids):
        self.data=p.stress_rows(uv[ids])[1]
        self.ids={q:j for j,q in enumerate(ids)}
    def __getitem__(self,idx):
        q,face=idx
        return self.data[self.ids[q],face]

class Matched(Split):
    def assemble(self,x):
        s=super().assemble(x)
        for p,(uv,xy) in zip(s['patches'],positions()):
            out=np.empty((len(uv),2,3,p.dofs))
            for j in range(0,len(uv),256):
                pts,arr=p.stress_rows(uv[j:j+256])
                assert np.max(abs(pts[:,:2]-xy[j:j+256]))<1e-8
                out[j:j+256]=arr
            p.gauss_stress=out
        return s
    def fixed_sites(self,x,sites):
        s=super().assemble(x)
        for i,(p,(uv,_)) in enumerate(zip(s['patches'],positions())):
            ids=sorted({q for j,q,f in sites if j==i})
            p.gauss_stress=FixedRows(p,uv,ids)
        return s

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=Path('common_search'))
    a=parser.parse_args();a.out.mkdir(exist_ok=True)
    solve(6,'segment',a.out,model_type=Matched)
