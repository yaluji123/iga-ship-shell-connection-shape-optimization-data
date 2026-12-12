"""Reverse one groin chart and compare the physical operators and endpoint work."""
from profile_search import *
from pathlib import Path
from scipy import linalg
gr=lib.groin_iga
kl=gr.kl
def rev(chart):
    def f(uv,design):
        z=np.copy(uv);z[:,0]=1-z[:,0]
        x,xu,xv,xuu,xuv,xvv=chart(z,design)
        return x,-xu,xv,xuu,-xuv,xvv
    return f
def delta(a,b):return float(linalg.norm(a-b)/max(linalg.norm(a),1.e-20))
def orientation(spans,x,rule):
    def build(flag):
        charts=[gr.CHARTS[1],rev(gr.CHARTS[2]) if flag else gr.CHARTS[2]]
        pp=[kl.PatchSpec(str(i),gr.THICKNESS,spans,c) for i,c in enumerate(charts)]
        lib.CompactAssembly.endpoint_rule=rule
        return lib.CompactAssembly(pp,[kl.JointSpec(0,(1,1),1,(1,1),flag)],x,4,1)
    a=build(False);b=build(True)
    n=a.patches[0].dofs
    p=np.arange(n).reshape(spans[0]+3,spans[1]+3,3)[::-1].ravel()
    m=np.r_[np.arange(n),p+n]
    q=np.array([1.e-10,1-1.e-10])
    end=a.patches[1].trace(q,1,1,1,True)[1]
    alt=b.patches[1].trace(1-q,1,1,-1,True)[1][:,:,p]
    # A deterministic virtual jump acts on the nonzero signed endpoint rows.
    rigid_jump=np.array([[.2,.5,.7],[-.1,.3,1.]])
    row=np.einsum('qj,qji->i',np.array([-1,1])[:,None]*rigid_jump,end)
    virtual=row/linalg.norm(row)
    work=lambda H:float(np.sum((H@virtual)*rigid_jump*np.array([-1,1])[:,None]))
    a12=a.K[:n,n:]
    result=dict(spans=list(spans),rule=rule,x=list(x),endpoint_work_Nmm=work(end),reversed_work_Nmm=work(alt),
        relative_endpoint_error=delta(end,alt),uncorrected_endpoint_error=delta(end,-alt),
        relative_K=delta(a.K,b.K[np.ix_(m,m)]),relative_interface_block=delta(a12,b.K[:n,n:][:,p]))
    return result
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--inputs',type=Path,default=Path('results'));p.add_argument('--out',type=Path,default=Path('checks'))
    a=p.parse_args()
    result=[]
    for n,s in [(4,(4,3)),(6,(6,4))]:
        for rule in ['segment','mean']:
            tag=('mean_' if rule=='mean' else '')+str(n)+'x'+str(s[1])
            for x in (published,read(a.inputs/('search_'+tag+'.json'))['final']['x']):
                r=orientation(s,np.array(x),rule);result.append(r)
                print(r,flush=True)
    save(a.out/'orientation.json',result)
