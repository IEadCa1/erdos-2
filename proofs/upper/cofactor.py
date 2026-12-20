"""Price the original moduli by a cofactor under a conditional product law.

The proposal and the source-capacity audit use separate recurrences and
different precisions. Both work with lower probability tables.
"""
import os
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
from math import prod
from itertools import accumulate
from collections import defaultdict
from bisect import bisect_right
from scalar import P,initial,S,schedule,c
from audit import require
from verify import fmt

ROOT=Path(__file__).resolve().parent
K=10001
T=1<<60
D=1<<24
L=9
B=30000
H=512
ZERO=999999999
KEYS=[(l-j,j) for l in range(L+1) for j in range(l+1)]


def propose(rows):
    _,_,pmf=initial(P,[F(1)]*(1<<len(P)))
    pmf={h:x for h,x in pmf.items() if h<=H}
    cnt={(0,0):S}
    a0=a1=F(1)
    bands=[]
    for p,a,b in rows:
        require(b==10**6,"profile scale")
        if not bands or p*50>51*bands[-1][0]:
            bands.append([p,p,a,[0]*len(KEYS),[(0,0)]*len(KEYS)])
        band=bands[-1]
        band[1]=p
        band[2]=max(a,band[2])
        for i,j in enumerate(KEYS):
            band[3][i]+=cnt.get(j,0)*b*T//(S*p*(b-a))
        ranks=sorted(pmf)
        weights=list(accumulate(pmf[t] for t in ranks))
        for index,(j,k) in enumerate(KEYS):
            # Upper quantile for 1/(10 c_p a0^j a1^k). Send missing mass
            # to infinity. The cut is zero below v and one strictly above.
            numerator=(b-a)*a0.denominator**j*a1.denominator**k
            denominator=10*b*a0.numerator**j*a1.numerator**k
            threshold=(denominator-numerator)*S
            i=bisect_right(weights,threshold//denominator)
            if i<len(ranks):
                v=ranks[i]
                z=(weights[i]*denominator-threshold)*D//(pmf[v]*denominator)
                require(0<=z<=D,"price fraction")
            else:
                v,z=ZERO,0
            # Larger threshold and then smaller atom give the lower function.
            band[4][index]=max(band[4][index],(v,-z))
        small=5*a<=b
        if small:a0=max(a0,F(b,b-a))
        else:a1=max(a1,F(b,b-a))
        den=p*(b-a)
        tmp=defaultdict(int)
        for (j,k),x in cnt.items():
            tmp[j,k]+=x*(den-b)//den
            if j+k<L:
                tmp[j+int(small),k+int(not small)]+=x*b//den
        cnt=tmp
        nxt=defaultdict(int)
        for t,x in pmf.items():
            nxt[t]+=x*(den-b)//den
            v=x*b*(p-1)//(den*p)
            i=2
            while v and t*i<=H:
                nxt[t*i]+=v
                i+=1
                v//=p
        pmf={h:x for h,x in nxt.items() if x>0}
    return bands


def audit_sources(rows,bands):
    # This calculation starts at 1 and convolves prime factors, including
    # 2,...,31, from the exact rational depth probabilities. It never uses
    # the proposal's table of divisor counts or reference row frequencies.
    scale=1<<144
    def extend(p,a,b,law):
        den=p*(b-a)
        out=defaultdict(int)
        for n,mass in law.items():
            out[n]+=mass*(den-b)//den
            div=den*p
            u=mass*b*(p-1)
            for e in range(2,H//n+1):
                val=u//div
                if val==0:break
                out[n*e]+=val
                div*=p
        return out
    law={1:scale}
    for p in P:law=extend(p,0,1,law)
    caps=[F(1),F(1)]
    num=0
    pos=0
    pm={key:(scale if key==(0,0) else 0) for key in KEYS}
    for left,right,delta,weights,cuts in bands:
        require(left==rows[pos][0] and left<=right,"band start")
        checkmass=[0]*len(KEYS)
        while pos<len(rows) and rows[pos][0]<=right:
            p,a,b=rows[pos]
            require(p>=left and a<=delta and b==10**6,"band range")
            pos+=1
            cumulative=list(accumulate(law.get(t,0) for t in range(H+1)))
            require(cumulative[-1]<=scale and sum(pm.values())<=scale,"mass")
            costs=[[x**i for i in range(L+1)] for x in caps]
            den=p*(b-a)
            for index,(i,j) in enumerate(KEYS):
                checkmass[index]+=pm[i,j]*b*T//(den*scale)
                v,negative=cuts[index]
                z=-negative
                if v==ZERO:
                    require(z==0,"nonzero null price")
                else:
                    require(1<=v<=H and 0<=z<=D,"band cut")
                    # Upper probability of payment, with any unretained
                    # mass paid in full. Multiplication by c_p times the
                    # product of all earlier rate factors must cost <= 1/10.
                    payment=(scale-cumulative[v])*D+z*law.get(v,0)
                    x,y=costs[0][i],costs[1][j]
                    require(10*b*x.numerator*y.numerator*payment<=
                            (b-a)*x.denominator*y.denominator*D*scale,
                            "source budget exceeded")
                num+=1
            family=int(5*a>b)
            caps[family]=max(caps[family],F(b,b-a))
            pm={(i,j):pm[i,j]*(den-b)//den+
                pm.get((i-1+family,j-family),0)*b//den for i,j in KEYS}
            law=extend(p,a,b,law)
        require(rows[pos-1][0]==right and all(0<=x<=y for x,y in zip(weights,checkmass)),
                "excess history weight")
    require(pos==len(rows),"profile coverage")
    print("Checked",num,"source bounds over",len(rows),"primes and",len(bands),"bands",flush=True)


def certificate(directory,rows,w):
    bands=propose(rows)
    audit_sources(rows,bands)
    eta=prod(F(p-1,p) for p in P)
    with open(directory/"prices.txt","w",encoding="ascii") as f:
        print(K,B,L,H,D,T,file=f)
        print(*(int(x*eta*T) for x in w),file=f)
        print(len(bands),file=f)
        for p,q,a,m,cuts in bands:
            print(p,q,a,file=f)
            print(*m,file=f)
            print(*(x for v,z in cuts for x in (v,-z)),file=f)


def density(q,w,scalar):
    rows=[r for r in schedule(c) if r[0]<=B]
    with TemporaryDirectory(prefix="c90-density-") as temp:
        directory=Path(temp)
        certificate(directory,rows,w)
        exe=directory/("flow.exe" if os.name=="nt" else "flow")
        subprocess.run([os.environ.get("CXX","g++"),"-O3","-std=c++17","-ftrapv",
                        "-D_GLIBCXX_ASSERTIONS","-Wall","-Wextra","-Werror",
                        str(ROOT/"cofactor.cpp"),"-o",str(exe)],check=True,cwd=directory)
        result=subprocess.check_output([str(exe)],text=True,cwd=directory)
    print(result.strip())
    x,y=map(int,re.search(r"density refund units (\d+) / (\d+)",result).groups())
    require(y==T and 0<x<y,"price units")
    lower=10*(q+F(x,y)-scalar)
    print("Lower bound on restricted reciprocal sum",fmt(lower,False))
    require(lower>F(215,100),"density target")
    print("PASS: reciprocal sum > 2.15 on moduli with largest prime 37..30000 of exponent 1.")


if __name__=="__main__":
    from size import run
    density(*run())

