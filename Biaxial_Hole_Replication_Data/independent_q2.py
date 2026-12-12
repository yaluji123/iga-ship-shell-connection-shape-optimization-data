"""Conforming biquadratic plane-strain FE reference for a hole in biaxial tension.

The two angle bands fit a square exactly on the outer boundary. Radial geometry
and area are represented independently of the nodal finite element displacement.
"""
import os
for setting in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[setting] = "1"
import argparse
import json
from pathlib import Path
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.optimize import minimize


def shape(x):
    # Nodal abscissae -1, 0 and 1.
    val = np.stack([x*(x-1)/2, 1-x*x, x*(x+1)/2],axis=-1)
    der = np.stack([x-.5, -2*x, x+.5],axis=-1)
    return val,der


def tangents(theta,coeff):
    mode=2*np.arange(1,len(coeff)+1)
    height=np.cos(theta[...,None]*mode)@coeff
    derivative=-np.sin(theta[...,None]*mode)@(mode*coeff)
    t,w=leggauss(72)
    area_measure=.25*np.sum(w*np.exp(2*(np.cos((np.pi/4*(1+t))[:,None]*mode)@coeff)))
    rad=.5*np.exp(height)/np.sqrt(2*area_measure)
    return rad,rad*derivative


class Plate:
    def __init__(self,length,alpha,nr,na):
        self.alpha,self.length=alpha,length
        self.na=na
        self.nr=nr
        E,nu=100.,.4
        self.D=E/((1+nu)*(1-2*nu))*np.array([[1-nu,nu,0],[nu,1-nu,0],[0,0,(1-2*nu)/2]])
        theta_edges=np.linspace(0,np.pi/2,2*na+1)
        s_edges=np.linspace(0,1,nr+1)
        g,w=leggauss(5)
        x,y=np.meshgrid(g,g,indexing="ij")
        q0,q1=x.ravel(),y.ravel()
        n0,d0=shape(q0)
        n1,d1=shape(q1)
        self.dNs=np.einsum("qi,qj->qij",d0,n1).reshape(len(q0),9)*(2*nr)
        self.dNt=np.einsum("qi,qj->qij",n0,d1).reshape(len(q1),9)*(8*na/np.pi)
        self.weight=(w[:,None]*w).ravel()*(np.pi/(16*na*nr))
        ids=np.arange((2*nr+1)*(4*na+1)).reshape(2*nr+1,4*na+1)
        self.num=ids.size*2
        r_id,a_id=np.meshgrid(np.arange(nr),np.arange(2*na),indexing="ij")
        r_id,a_id=r_id.ravel(),a_id.ravel()
        corners=ids[2*r_id[:,None,None]+np.arange(3)[None,:,None],
                    2*a_id[:,None,None]+np.arange(3)[None,None,:]].reshape(len(r_id),9)
        self.dofs=(2*corners[...,None]+np.arange(2)).reshape(len(r_id),18)
        self.row=np.broadcast_to(self.dofs[:,:,None],(len(r_id),18,18)).ravel()
        self.col=np.broadcast_to(self.dofs[:,None,:],(len(r_id),18,18)).ravel()
        self.s=(s_edges[r_id,None]+(1+q0)[None,:]/(2*nr))
        self.theta=theta_edges[a_id,None]+(1+q1)[None,:]*(np.pi/(8*na))
        self.cos=np.cos(self.theta)
        self.sin=np.sin(self.theta)
        self.R=length/2/np.maximum(self.cos,self.sin)
        self.dR=np.where(self.theta<np.pi/4,self.R*np.tan(self.theta),-self.R/np.tan(self.theta))
        self.fixed=np.r_[2*ids[:,0]+1,2*ids[:,-1]]
        self.free=np.setdiff1d(np.arange(self.num),self.fixed)
        self.load=np.zeros(self.num)
        outer_shape,_=shape(g)
        for j in range(2*na):
            theta=theta_edges[j]+(1+g)*(np.pi/(8*na))
            component=int(j>=na)
            magn=(alpha,1.)[component]
            arclength=length/2/np.maximum(np.cos(theta),np.sin(theta))**2
            lump=outer_shape.T@(w*np.pi/(8*na)*arclength*magn)
            np.add.at(self.load,2*ids[-1,2*j:2*j+3]+component,lump)

    def solve(self,coeff):
        r,dr=tangents(self.theta,coeff)
        p=(self.s+self.s**2)/2.
        dp=.5+self.s
        rho=r+p*(self.R-r)
        rho_s=dp*(self.R-r)
        rho_t=dr+p*(self.dR-dr)
        if rho_s.min()<=0:
            raise ValueError("The trial hole intersects the square boundary.")
        xs=rho_s*self.cos
        ys=rho_s*self.sin
        xt=rho_t*self.cos-rho*self.sin
        yt=rho_t*self.sin+rho*self.cos
        J=rho*rho_s
        Nx=(yt[...,None]*self.dNs-ys[...,None]*self.dNt)/J[...,None]
        Ny=(-xt[...,None]*self.dNs+xs[...,None]*self.dNt)/J[...,None]
        B=np.zeros((*Nx.shape[:2],3,18))
        B[...,0,::2]=Nx
        B[...,1,1::2]=Ny
        B[...,2,::2]=Ny
        B[...,2,1::2]=Nx
        ke=np.einsum("eqsi,eqsj,eq->eij",B,self.D@B,J*self.weight,optimize=True)
        k=sparse.coo_matrix((ke.ravel(),(self.row,self.col)),shape=(self.num,self.num)).tocsr()
        u=spsolve(k[self.free][:,self.free],self.load[self.free])
        return 4*self.load[self.free]@u


def run(length,alpha,nr,na,modes,coefficient_vectors):
    mod=Plate(length,alpha,nr,na)
    initial=np.zeros(modes)
    if coefficient_vectors:
        designs={"circle":float(mod.solve(initial))}
        for name,v in coefficient_vectors.items():
            v=np.asarray(v,dtype=float)
            assert len(v)==modes
            designs[name]=float(mod.solve(v))
        return dict(length=length,alpha=alpha,mesh=[nr,2*na],fixed_designs=designs)
    j0=mod.solve(initial)
    hist=[]
    cache={}
    def func(x):
        key=tuple(x)
        if key not in cache:
            cache[key]=float((mod.solve(x)-j0)/j0)
        return cache[key]
    def gradient(x):
        h=2.e-5
        return np.asarray([(func(x+e*h)-func(x-e*h))/(2*h) for e in np.eye(modes)])
    def report(x):
        hist.append(dict(p=x.tolist(),delta=func(x)))
        print(length,alpha,nr,na,len(hist),round(hist[-1]["delta"],9),flush=True)
    limits=[.65]+[.18]*(modes-1)
    res=minimize(func,initial,jac=gradient,bounds=[(-v,v) for v in limits],
                 method="SLSQP",callback=report,options={"ftol":1.e-13,"maxiter":130})
    r0,r1=tangents(np.array([0.,np.pi/2]),res.x)[0]
    print("terminal:",res.success,res.message,len(cache),j0,float(r0/r1),float(res.fun),flush=True)
    return dict(length=length,alpha=alpha,mesh=[nr,2*na],coefficient=res.x.tolist(),coefficient_bounds=limits,
                initial_compliance=float(j0),final_compliance=float((1+res.fun)*j0),profile_axis_ratio=float(r0/r1),
                nstates=len(cache)+1,solver_success=bool(res.success),kkt_inf=float(abs(gradient(res.x)).max()),
                feasible=bool(res.success),history=hist)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("output",type=Path)
    p.add_argument("--length",type=float,default=4.)
    p.add_argument("--alpha",type=float,default=.5)
    p.add_argument("--nr",type=int,default=12)
    p.add_argument("--na",type=int,default=8)
    p.add_argument("--modes",type=int,default=5)
    p.add_argument("--evaluate-vectors",type=Path)
    a=p.parse_args()
    t=time.perf_counter()
    v=json.loads(a.evaluate_vectors.read_text()) if a.evaluate_vectors else None
    d=run(a.length,a.alpha,a.nr,a.na,a.modes,v)
    print("seconds",round(time.perf_counter()-t,2))
    a.output.write_text(json.dumps(d,indent=2)+"\n",encoding="utf8")
