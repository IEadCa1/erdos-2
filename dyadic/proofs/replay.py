"""Replay the finite comparison and the certificate. No cached inputs required."""
import argparse, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from math import prod
from fractions import Fraction as F
from roots import O
from base import ROOT, P, elementary_checks, require, fmt
from scalar import law, c, schedule, mid_tail
from parity import graph,certificate

def build(tmp,name,source,extra=()):
    exe=tmp/(name+(".exe" if os.name=="nt" else ""))
    subprocess.run([os.environ.get("CXX","g++"),"-std=c++17","-O3",
                    "-D_GLIBCXX_ASSERTIONS","-ftrapv","-Wall","-Wextra","-Werror",
                    *extra,str(ROOT/source),"-o",str(exe)],cwd=tmp,check=True)
    return exe

def tower(tmp,K,lower):
    program=build(tmp,'lower' if lower else 'upper','tower.cpp',['-DLOWER'] if lower else [])
    result=subprocess.check_output([str(program),str(K)],cwd=tmp,text=True)
    nums=[list(map(int,line.split()))for line in result.splitlines()]
    return nums[0],nums[1:]

def finite(K,Q,W,tail,top,bottom,bounds=None):
    w=Q[::2][::-1]
    (cnt,s,lam,e,flag),hi=top
    (cnt2,s2,lam0,e2,flag2),lo=bottom
    require((cnt,s,e,flag,flag2)==(cnt2,s2,e2,0,1) and len(hi)==len(lo)==1024
            and 0<lam0<=lam and (s,e)==(10**11,28),"table headers")
    mean=[prod(F(2*q-1,q*(q-1)) if i>>k&1 else F(q-1,q)
                for k,q in enumerate(O))for i in range(1024)]
    J=M=J0=M0=Jlo=pay=F(0)
    table=[]
    layer=[F(0)]*7
    gp=[[],[]]
    for i,(u,v,m)in enumerate(zip(hi,lo,mean)):
        require(len(u)==2*(e+1)and len(v)==e+1 and min(u)>=0,"length")
        require(all(0<=x<=y for x,y in zip(v,u)),"enclosures")
        up=[(lam*m*(d+1)-u[d+e+1])/s for d in range(e+1)]
        require(all(y>=F(x,s)for x,y in zip(v,up)),"upper bounds")
        if bounds is not None:
            gp[0].append((up[1]-F(v[0],s))/2)
            gp[1].append(sum(up[d]/2**(d+1)for d in range(2,e+1))+
                         m*lam*(e+3)/s/(2<<e)-F(v[1],4*s))
        J0+=(W[2*i]+w[i])*up[0]/2
        J+=W[2*i]*up[0]/2+w[i]*(sum(up[d]/2**(d+1)for d in range(1,e+1))
                                  +m*lam*(e+3)/s/(2<<e))
        Jlo+=W[2*i]*F(v[0],2*s)+w[i]*sum(F(v[d],s<<(d+1))for d in range(1,e+1))
        for j in range(1,7):layer[j]+=w[i]*(up[j]-F(v[j-1],s))/(1<<j)
        M+=up[0]
        M0+=F(v[0],s)
        ff=[max(0,v[j]-u[j-1])for j in range(1,e+1)]
        table.append([sum(x*10//(2<<k)for k,x in enumerate(ff))]+[x*10 for x in ff])
        pay+=w[i]*table[-1][0]/10**12
    if bounds is not None:bounds.extend(gp[0]+gp[1])
    C=1-(J0+tail)/Q[-1]
    print("Odd roots",cnt,"upper slope",fmt(F(lam,s)))
    print("Q lower",fmt(Q[-1],False),"Q_odd lower",fmt(Q[-2],False))
    print("Finite interval",fmt(Jlo,False),fmt(J))
    print("Odd interval",fmt(M0,False),fmt(M))
    print("Tail upper",fmt(tail),"odd baseline upper",fmt(J0))
    print("Available coefficient lower",fmt(C,False))
    print("Future weight lower",fmt(pay,False))
    print("Gap upper",fmt(J+tail-Q[-1]),flush=True)
    if K==10001:
        require(C>=F(843,1000),"h guarantee")
        from quotas import quotas
        quotas(K,Q,M,layer,tail,J+tail-Q[-1])
        from integral import barrier_integer
        barrier_integer(K,Q,W,top,bottom)
    return J+tail-Q[-1],J0+tail,M0,table

def compute(tmp,K,bounds=None):
    print("Uniform cutoff",K,flush=True)
    Q,W=law(K)
    rows=list(schedule(c))
    elementary_checks(rows)
    require(P==[2]+O,'initial primes')
    (tmp/"deltas.txt").write_text(" ".join(map(str,c["deltas_num"])),encoding="ascii")
    with ThreadPoolExecutor(2)as jobs:
        upper=jobs.submit(tower,tmp,K,False)
        lower=jobs.submit(tower,tmp,K,True)
        _,a,b=mid_tail(c,W,rows)
        print("Prime bounds and scalar tail checked",flush=True)
        return finite(K,Q,W,a+b,upper.result(),lower.result(),bounds)

def finish(tmp,psd,K,gap,value,path):
    line=subprocess.check_output([str(psd),str(path)],cwd=tmp,text=True)
    require("positive integer lower pivots" in line,"matrix")
    print(line.strip())
    print("Conditional credit at least",fmt(value,False))
    print("Upper endpoint",fmt(1+gap-value))
    if K==12900:
        require(value>gap,"no separation")
        print("PASS, conditional on the analytic proof, C90 <= 12899",flush=True)
    else:
        print("Study only. Upper estimate for the remaining gap",fmt(gap-value),flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study',action='store_true',help='use K=10001')
    parser.add_argument('--depth',type=int,choices=(1,2,3,4),default=4,
                        help='include witnesses up to this depth')
    parser.add_argument('--profile',action='store_true',help='verify all four depths')
    parser.add_argument('--short',action='store_true',help='4096-variable parity proof')
    parser.add_argument('--dense',action='store_true',help='use direct elimination without a border')
    args=parser.parse_args()
    K=10001 if args.study else 12900
    with TemporaryDirectory(prefix="tower-replay-") as name:
        tmp=Path(name)
        data=compute(tmp,K)
        psd=build(tmp,'psd','psd.cpp' if args.dense else 'sparse.cpp')
        path=tmp/'input.txt'
        if args.study:
            from barrier import barrier
            barrier(K,data[2],data[3])
        if args.short:
            dat=graph(K,*data)
            D=list(map(int,(ROOT/('diagonal%d.txt'%K)).read_text().split()))
            score=certificate(dat,D,path)
            finish(tmp,psd,K,data[0],score,path)
        else:
            from branch import family,verify
            for d,dat in family(K,*data,depths=(1,2,3,4) if args.profile else (args.depth,)):
                print('Maximum witness depth',d,flush=True)
                D=list(map(int,(ROOT/('h-%d-%d.txt'%(K,d))).read_text().split()))
                score=verify(dat,D,path)
                finish(tmp,psd,K,data[0],score,path)

if __name__=="__main__":main()
