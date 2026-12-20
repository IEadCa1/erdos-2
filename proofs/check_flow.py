"""Exact tests of the history transformation and conditional source caps."""
from pathlib import Path
from math import prod,comb
from random import Random
from fractions import Fraction as F
from itertools import product
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent/"upper"))
from cofactor import propose,audit_sources,KEYS,D,ZERO
from scalar import P,c,schedule
from audit import require


def rejects(fn):
    try:
        fn()
    except (ValueError,ArithmeticError):
        return
    raise ArithmeticError("damaged flow witness accepted")


def pairs(spectrum):
    # For each divisor return its value, the complementary divisor count
    # and the two counts of distinct large primes in the divisor.
    z=[(1,1,0,0)]
    for p,e,f in spectrum:
        z=[(a*p**k,y*(e+1-k),u+int(k>0 and f==0),v+int(k>0 and f==1))
           for a,y,u,v in z for k in range(e+1)]
    return z


def run():
    rows=[]
    for p,a,b in schedule(c):
        if p>2500:break
        rows.append((p,a,b))
    bands=propose(rows)
    audit_sources(rows,bands)
    cuts=bands[0][-1]
    old=cuts[0]
    cuts[0]=(1,-D)
    rejects(lambda:audit_sources(rows,bands))
    cuts[0]=old
    masses=bands[0][-2]
    val=masses[0]
    masses[0]=10**20
    rejects(lambda:audit_sources(rows,bands))
    masses[0]=val
    print("Two damaged source and history prices rejected")
    rng=Random(29989)
    count=0
    for _ in range(460):
        idx=rng.randrange(len(rows)) if count%2 else rng.randrange(26)
        p,a,b=rows[idx]
        initial=[(q,rng.randrange(1,4),-1) for q in rng.sample(P,rng.randrange(5))]
        past=[(q,rng.randrange(1,3),int(5*z>y)) for q,z,y in
              rng.sample(rows[:idx],rng.randrange(min(5,idx)+1))]
        lo=sum(y==0 for _,e,y in past)
        hi=len(past)-lo
        l=lo+hi
        left,right,delta,w,table=next(row for row in bands if row[0]<=p<=row[1])
        cuts=dict(zip(KEYS,table))
        def val(i,j,m):
            v,z=cuts[i,j]
            return 0 if v==ZERO or m<v else (-z if m==v else D)
        # Direct calculation on the complete history, keeping prime powers.
        exact=pairs(initial+past)
        k=10000//p
        full=F(len(exact)*p,p-1)-sum(u<=k for u,*_ in exact)
        full-=F(sum(u*p<=k for u,*_ in exact),p)+F(p*a,b)
        amount=sum(val(i,j,v) for u,v,i,j in exact if u>k)
        direct=min(max(0,full),F(amount,D))
        # Clamping the previous prime powers to one, grouping by the two
        # numbers of hits and using worst endpoints over the entire band.
        small=pairs(initial)
        gross=len(small)*(1<<l)
        k=10000//left
        slack=F(gross*right,right-1)-F(right*delta,10**6)
        residual=0
        for u,v,_,_ in small:
            for i,j in product(range(lo+1),range(hi+1)):
                residual+=comb(lo,i)*comb(hi,j)*val(i,j,v<<(l-i-j))
            if u<=k:
                residual-=val(0,0,v<<l)
                slack-=1
            if u*left<=k:
                slack-=F(1,left)
            if u*37<=k and l:
                residual-=lo*val(1,0,v<<(l-1))+hi*val(0,1,v<<(l-1))
                slack-=l
        computed=min(max(0,slack),F(residual,D))
        require(0<=computed<=direct,"bad histogram comparison")
        # Independently test the small-divisor ceiling for a whole shape.
        exponents=sorted((e for p,e,_ in initial),reverse=True)
        sorted_ds=pairs([(p,e,-1) for p,e in zip(P,exponents)])
        for y in (k,k//37,k//left):
            require(sum(u<=y for u,*_ in sorted_ds)>=sum(u<=y for u,*_ in small),
                    "divisor ceiling")
        count+=1
    print(count,"cofactor aggregations checked against full divisor enumeration")


if __name__=="__main__":
    run()
