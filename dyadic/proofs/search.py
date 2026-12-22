"""Optional floating-point search. All returned candidates must pass the exact check."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
from branch import S, family, verify
from replay import build, compute, finish
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import minimize

def solvelevel(M,u,tau,nv=5,it=110,x0=None):
    ind=np.asarray(M.sum(axis=1)).ravel()
    cond=np.maximum(1e-10,ind*2+tau*u*.015)
    def unpack(z):
        z=z.reshape(-1,nv)
        r=np.maximum(1e-19,np.linalg.norm(z,axis=1))
        return z/r[:,None],r
    def fun(z):
        x,r=unpack(z)
        grad=M@x+tau*(u[:,None]*(u@x))
        score=np.sum(x*grad,axis=1)
        return score.sum()*1e4, 2e4*((grad-score[:,None]*x)/r[:,None]).ravel()
    rng=np.random.default_rng(555)
    if x0 is None:x,r=unpack(rng.normal(size=(len(u),nv)))
    else:x=x0
    result=minimize(fun,(x*np.sqrt(cond)[:,None]).ravel(),jac=True,method='L-BFGS-B',options={'maxiter':it,'ftol':1e-14,'gtol':1e-7,'maxcor':6})
    x,r=unpack(result.x)
    z=M@x+tau*u[:,None]*(u@x)
    cost=np.sum(x*z,axis=1)
    return x,cost,np.linalg.norm(u@x)

def propose(data):
    ed,z,cap,slack,r,constant=data
    i,j,w=map(np.array,zip(*ed))
    u=np.array(z,dtype=float)/S
    C=coo_matrix((w/S,(i,j)),shape=(len(u),len(u))).tocsr()
    C+=C.T
    t=2.**(-r)
    x,c,h=solvelevel(C,u,t,nv=6,it=500)
    bound=np.r_[-np.array(slack,dtype=float)/S,np.zeros(len(z)-len(slack))]
    d=np.maximum(np.maximum(-c,1.5e-10),bound)
    return [int(q*1.002*S)for q in d]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study',action='store_true')
    parser.add_argument('--depth',type=int,choices=(1,2,3,4),default=4)
    parser.add_argument('--save',type=Path,help='new file for the verified diagonal')
    args=parser.parse_args()
    K=10001 if args.study else 12900
    with TemporaryDirectory(prefix='tower-find-')as td:
        tmp=Path(td)
        inputs=compute(tmp,K)
        psd=build(tmp,'psd','sparse.cpp')
        for d,data in family(K,*inputs,depths=(args.depth,)):
            D=propose(data)
            path=tmp/'form.txt'
            score=verify(data,D,path)
            finish(tmp,psd,K,inputs[0],score,path)
            if args.save:
                with args.save.open('x',encoding='ascii')as f:
                    for v in D:print(v,file=f)
if __name__=='__main__':main()
