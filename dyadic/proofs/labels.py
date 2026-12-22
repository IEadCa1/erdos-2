"""A certificate for the monotonicity of each label's marginal in the odd root."""
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
from base import require, fmt, ROOT
from roots import O
from branch import family, D, N, S
from replay import build, compute, finish
import argparse

T=10**6
def constraints(table,bounds):
    require(len(bounds)==2*N,"marginal upper table")
    low=[F(t[1],2*10**12)for t in table]+[F(2*t[0]-t[1],2*10**12)for t in table]
    require(all(0<=x<=y for x,y in zip(low,bounds)),"comparison intervals")
    pairs=[]
    for i in range(2*N):
        for k,q in enumerate(O):
            if i>>k&1:continue
            j=i|(1<<k)
            if not low[i]or not low[j]:continue
            r=int(low[i]*T/((q-1)*bounds[j]))
            require(0<=r<=T,"isotone ratio")
            if r:pairs.append((i+N*(D+1),j+N*(D+1),r))
    return pairs

def enriched(data,edges,diag,multipliers,path):
    ed,z,cap,slack,exponent,const=data
    n=len(z)
    require(len(diag)==n and len(edges)==len(multipliers),"lengths")
    require(all(0<=x<S for x in diag+multipliers),"multiplier domain")
    loss=sum(max(0,-x-a)for x,a in zip(slack,diag))
    f0=2*sum(h for i,j,h in ed)
    score=F(f0-sum(diag)-loss,S)+const-cap**2/(1<<exponent)
    sd=diag.copy()
    adjust=[]
    spent=0
    for (i,j,r),h in zip(edges,multipliers):
        if not h:continue
        # Round off-diagonal magnitude down. Reducing both diagonal
        # entries by one unit dominates the resulting error.
        sd[i]+=h*r*r//(T*T)-1
        sd[j]+=h-1
        x=h*r//T
        if x:adjust.append((i,j,-x))
        spent+=h*(T-r)**2
    with path.open("w",encoding="ascii")as f:
        print(n,len(ed)+len(adjust),exponent,file=f)
        print(*sd,file=f)
        print(*z,file=f)
        for e in ed:print(*e,file=f)
        for e in adjust:print(*e,file=f)
    fee=F(spent,S*T*T)
    print("Label comparisons",len(edges),"nonzero multipliers",sum(v>0 for v in multipliers))
    print("Total diagonal",fmt(F(sum(diag),S)),"shortfall charge",fmt(F(loss,S)),
          "monotonicity charge",fmt(fee),flush=True)
    return score-fee

def run(tmp,K,data,bounds,dense=False):
    edges=constraints(data[3],bounds)
    raw=list(map(int,(ROOT/("labels%d.txt"%K)).read_text().split()))
    program=build(tmp,'form','psd.cpp' if dense else 'sparse.cpp')
    for depth,pack in family(K,*data,depths=(4,)):
        path=tmp/'matrix.txt'
        n=len(pack[1])
        score=enriched(pack,edges,raw[:n],raw[n:],path)
        finish(tmp,program,K,data[0],score,path)

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--study',action='store_true')
    ap.add_argument('--dense',action='store_true')
    args=ap.parse_args()
    K=10001 if args.study else 12900
    with TemporaryDirectory(prefix='tower-labels-') as td:
        tmp=Path(td)
        bounds=[]
        run(tmp,K,compute(tmp,K,bounds),bounds,args.dense)
