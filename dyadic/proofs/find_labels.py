"""Optional search for the label comparison multipliers, followed by exact replay."""
from search import solvelevel, np, coo_matrix, minimize, argparse
from labels import constraints,enriched,T
from base import ROOT
from branch import family, S
from replay import build, compute, finish
from tempfile import TemporaryDirectory
from pathlib import Path
from scipy.sparse.linalg import eigsh, LinearOperator

def fit(K,pack,edges,steps=20):
    ed,z,cap,slack,exponent,const=pack
    a,b,w=map(np.array,zip(*ed))
    u=np.array(z,dtype=float)/S
    C=coo_matrix((w/S,(a,b)),shape=(len(u),len(u))).tocsr()
    C+=C.T
    tau=2.**(-exponent)
    x,_,_=solvelevel(C,u,tau,nv=6,it=500)
    d=np.array(list(map(int,(ROOT/('h-%d-4.txt'%K)).read_text().split())),float)/S
    i,j,t=np.array(edges,int).T
    r=t/T
    n=len(d);ix=np.arange(len(r))
    P=coo_matrix((np.r_[-r,np.ones(len(r))],(np.r_[ix,ix],np.r_[i,j])),shape=(len(i),n)).tocsr()
    p0=np.maximum(5e-11,d);price=np.maximum(1e-10,d[j]/5)
    L=(1-r)**2
    sigma=np.zeros(len(r));diag=d.copy()
    init=d.sum()
    rng=np.random.default_rng(256)
    x=x+.01*rng.standard_normal(x.shape)
    print('terms',len(i),'x',x.shape,'D',d.sum(),flush=True)
    def cert():
        esc=P.T@P.multiply(sigma[:,None])
        vec=np.maximum(p0,.2*(esc.diagonal()+diag))
        inv=1/np.sqrt(vec)
        m=C+esc
        op=LinearOperator(C.shape,matvec=lambda s:inv*(m@(inv*s)+diag*inv*s+tau*u*(u@(inv*s)))-2*s)
        eig=eigsh(op,1,which='SA',return_eigenvectors=False,tol=1e-5,maxiter=700)[0]+2
        lam=max(.001,-eig*1.05+.001)
        D=diag+lam*vec+1.2e-10
        print('PSD delta',eig,'gamma',lam,'adjust',D.sum()-diag.sum(),'gain',init-D.sum()-sigma@L,flush=True)
        return [int(t*S) for t in np.r_[D,sigma]]
    for step in range(steps):
        mult=2**min(5,1+step//3)
        v0=mult*p0;price0=price*mult
        cond=np.sqrt(v0+P.T.power(2)@price0).reshape(-1,1)
        def fun(z):
            y=z.reshape(x.shape)/cond
            G=C@y+tau*u[:,None]*(u@y)
            V=P@y
            old=np.maximum(0,diag+v0*((y*y).sum(axis=1)-1))
            sig=np.maximum(0,sigma+price0*((V*V).sum(axis=1)-L))
            val=(G*y).sum()+.5*(((old-diag)*(old+diag)/v0).sum()+((sig-sigma)*(sig+sigma)/price0).sum())
            grad=G+old[:,None]*y+P.T@(sig[:,None]*V)
            return val*1e4,2e4*(grad/cond).ravel()
        ret=minimize(fun,(x*cond).ravel(),jac=True,method='L-BFGS-B',options={'maxiter':110,'ftol':1e-13,'gtol':1e-6,'maxcor':6})
        x=ret.x.reshape(x.shape)/cond
        V=P@x
        diag=np.maximum(0,diag+v0*((x*x).sum(axis=1)-1))
        sigma=np.maximum(0,sigma+price0*((V*V).sum(axis=1)-L))
        print('step',step,'loss %.9f'%(diag.sum()+sigma@L),'gain %.9f'%(init-diag.sum()-sigma@L),flush=True)
    return cert()

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--study',action='store_true')
    ap.add_argument('--save',type=Path,help='new file for the verified diagonal and multipliers')
    args=ap.parse_args()
    K=10001 if args.study else 12900
    with TemporaryDirectory(prefix='tower-label-search-')as td:
        tmp=Path(td)
        bounds=[]
        data=compute(tmp,K,bounds)
        edges=constraints(data[3],bounds)
        psd=build(tmp,'psd','sparse.cpp')
        for depth,pack in family(K,*data,depths=(4,)):
            values=fit(K,pack,edges)
            path=tmp/'matrix.txt'
            n=len(pack[1])
            score=enriched(pack,edges,values[:n],values[n:],path)
            finish(tmp,psd,K,data[0],score,path)
            if args.save:
                with args.save.open('x',encoding='ascii')as f:
                    for v in values:print(v,file=f)
