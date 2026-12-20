"""A flow proving a sign against every increasing function on the smooth roots."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import re
import sys
import subprocess

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"upper"))
from scalar import law,P,c
from audit import require
from verify import fmt

G=96
U=1<<42
S=1<<60
T=1<<256


def setup(directory):
    q,w=law(10001)
    eta=prod(F(p-1,p) for p in P)
    require(P==[2,3,5,7,11,13,17,19,23,29,31] and
            c['p0']==37 and c['P_R']==239999 and
            c['delta_scale']==10**6 and len(c['deltas_num'])==21210,
            "input domain")
    with open(directory/"pressure.txt","w",encoding="ascii") as out:
        for v in w:
            a=eta*v*S
            print(a//1,-(-a//1),file=out)
        print(*c['deltas_num'],file=out)
    return q[-1]


def nodes(directory):
    with open(directory/"pressure.txt") as f:
        mass=[tuple(map(int,next(f).split())) for j in range(2048)]
    with open(directory/"atoms.txt") as f:
        base=[0]+[int(next(f)) for _ in range(G)]
        require(min(base)>=0,"negative increment")
        small={a:b for a,b in (map(int,row.split()) for row in f)}
    require(len(small)==110090,"compressed atom count")

    def visit(j,n,t,mask):
        if j<len(P):
            for e in range(G//t):
                yield from visit(j+1,n,t*(1+e),mask)
                n*=P[j]
                mask|=1<<j
            return
        if n<=10**12:
            v=small.pop(n)*(T//S)
        else:
            # No cutoff on n at tau<=96. Python integers include even
            # powers as large as 31^95. The other omitted signs are positive.
            k=sum(n%i==0 for i in range(1,271))
            h=sum(n%i==0 for i in range(1,8))
            z=t*37**2-36*(37*k+h)
            den=37**2*36
            g=z*U//den+base[t]-U
            if 1000*z<=65*den:g=max(0,g)
            v=g*mass[mask][int(g<0)]*T//(S*U*n)
        yield (n,v)
    out=dict(visit(0,1,1,0))
    require(not small and len(out)==151812,"smooth divisor lattice")
    return out


def transport(z):
    # Dinic's algorithm is just a witness generator. The conservation
    # inequalities below are checked without its labels or residual cuts.
    idx={m:i for i,m in enumerate(z)}
    names=list(z)
    s=len(idx)
    t=s+1
    adj=[[] for _ in range(s+2)]
    to=[]
    cap=[]
    def arc(i,j,w):
        pos=len(cap)
        adj[i].append(pos)
        adj[j].append(pos+1)
        to.extend((j,i))
        cap.extend((w,0))
    total=sum(-x for x in z.values() if x<0)
    for m,v in z.items():
        i=idx[m]
        if v>0:arc(i,t,v)
        if v<0:arc(s,i,-v)
        for r in P:
            if m%r==0:arc(idx[m//r],i,total+1)
    print("Divisor vertices",s,"network arcs",len(cap)//2,flush=True)
    def bfs():
        d=[-1]*len(adj)
        d[s]=0
        queue=[s]
        for i in queue:
            for e in adj[i]:
                j=to[e]
                if cap[e] and d[j]<0:
                    d[j]=d[i]+1
                    if j==t:return d
                    queue.append(j)
        return d
    def push(i,w):
        if i==t:return w
        row=adj[i]
        while it[i]<len(row):
            e=row[it[i]]
            j=to[e]
            if cap[e] and d[j]==d[i]+1:
                v=push(j,min(w,cap[e]))
                if v:
                    cap[e]-=v
                    cap[e^1]+=v
                    return v
            it[i]+=1
        return 0
    remaining=total
    while remaining:
        d=bfs()
        if d[t]<0:break
        it=[0]*len(adj)
        while remaining:
            x=push(s,remaining)
            if not x:break
            remaining-=x
    require(remaining==0,"unpaid negative mass")
    return [(names[to[i+1]],names[to[i]],cap[i+1])
            for i in range(0,len(cap),2) if to[i+1]<s and to[i]<s and cap[i+1]]


def check_edges(z,edges):
    # This is sufficient even without knowing the source or sink capacities.
    # z(u) + sum_out f - sum_in f must be nonnegative at every u.
    balance=dict(z)
    for u,v,f in edges:
        require(u in z and v in z and 0<u<v and v%u==0,"not a divisor edge")
        require(isinstance(f,int) and f>0,"invalid flow")
        balance[u]+=f
        balance[v]-=f
    require(min(balance.values())>=0 and sum(balance.values())==sum(z.values()),
            "unverified sign on the divisor lattice")
    print("Positive internal transfers",len(edges))
    print("Negative mass funded x 10^15",sum(-x for x in z.values() if x<0)*10**15//T)
    print("Residual total x 10^15",sum(balance.values())*10**15//T)


def run():
    with TemporaryDirectory(prefix="c90-order-flow-") as d:
        path=Path(d)
        q=setup(path)
        exe=path/("pressure.exe" if os.name=="nt" else "pressure")
        subprocess.run([os.environ.get("CXX","g++"),"-O3","-std=c++17","-ftrapv",
                        "-D_GLIBCXX_ASSERTIONS","-Wall","-Wextra","-Werror",
                        str(HERE/"pressure.cpp"),"-o",str(exe)],check=True,cwd=path)
        data=subprocess.check_output([str(exe)],text=True,cwd=path)
        print(data.strip())
        V,B,active,A,scale=map(int,re.search(
             r"active units (\d+) (\d+) (\d+) (\d+) / (\d+)",data).groups())
        require(scale==S and 0<active<S and min(V,B,A)>0,"moment units")
        z=nodes(path)
    check_edges(z,transport(z))
    lower=F(V+B+A,S)
    print("Miss, increment and active-load lower values",fmt(F(V,S),False),
          fmt(F(B,S),False),fmt(F(A,S),False))
    print("Increasing-rate lower bound",fmt(lower,False),"Q upper",fmt(q))
    require(lower>F(820764,10**6)>q,"comparison could not be ruled out")
    print("PASS: for the specified future, no increasing first-stage rate reaches the threshold.")


if __name__=="__main__":
    run()
