"""Small tree checks of the simultaneous stage bound and divisor transfers."""
from fractions import Fraction as F
from random import Random
from itertools import combinations
from pathlib import Path
import sys
from contextlib import redirect_stdout
from io import StringIO

sys.path.insert(0,str(Path(__file__).resolve().parent/"obstruction"))
from stages import allowance,worst
from order_flow import check_edges
from audit import require


def stage_test():
    rng=Random(30000)
    ps=[5,7,11,13,17]
    def mean(p,r,values,i):
        return ((p-r)*values[i]/p
                +r*(p-1)*values[i+1]/p**2+r*values[i+2]/p**2)
    all_sets=[set(z) for k in range(len(ps)+1) for z in combinations(ps,k)]
    count=0
    for trial in range(24):
        c={p:F(rng.randint(10,19),10) for p in ps}
        a={p:sorted(F(rng.randint(0,200),100) for i in range(2*j+1))
           for j,p in enumerate(ps)}
        def rate(p,i):
            return 1/(1-min(a[p][i],1-1/c[p]))
        def ordinary(p,i):
            return max(0,1+c[p]*(a[p][i]-1))
        def exceptional(p,i):
            return a[p][i] if a[p][i]>=1 else F(0)
        def backwards(S):
            tables={None:[F(0)]*(2*len(ps)+1)}
            suffix=tables[None]
            for p in reversed(ps):
                nxt=[]
                for i in range(len(a[p])):
                    rr=F(1) if p in S else rate(p,i)
                    g=exceptional(p,i) if p in S else ordinary(p,i)
                    nxt.append(g+mean(p,rr,suffix,i))
                tables[p]=nxt
                suffix=nxt
            return tables
        ref=backwards(set())
        baseline=ref[ps[0]][0]
        prices=[]
        current=[F(1)]
        for j,p in enumerate(ps):
            future=ref[ps[j+1] if j+1<len(ps) else None]
            next_mass=[F(0)]*(len(current)+2)
            loss=0
            for i,w in enumerate(current):
                r=rate(p,i)
                next_mass[i]+=w*(1-r/p)
                next_mass[i+1]+=w*r*(p-1)/p**2
                next_mass[i+2]+=w*r/p**2
                loss+=w*(ordinary(p,i)-exceptional(p,i)
                         +max(0,mean(p,r,future,i)-mean(p,F(1),future,i)))
            prices.append((p,loss,(p-1)/(p-c[p])))
            current=next_mass
        for subset in all_sets:
            changed=backwards(subset)[ps[0]][0]
            require(changed>=baseline-allowance(prices,subset),"subset budget")
            count+=1
        suffix={13,17}
        brute=max(allowance(prices,s) for s in all_sets
                  if suffix<=s and len(s)-len(suffix)<=2)
        require(brute==worst(prices,11,2),"suffix DP")
    print(count,"exceptional-stage choices verified by rational recursion")


def transfers():
    z={1:-3,2:1,3:1,6:1}
    links=[(1,2,2),(1,3,1),(2,6,1)]
    with redirect_stdout(StringIO()):
        check_edges(z,links)
    for v in (links[:-1],[(1,2,3),(2,3,2),(3,6,1)],[(1,2,-1)]):
        try:check_edges(z,v)
        except ArithmeticError:continue
        raise ArithmeticError("bad transport accepted")
    print("Three corrupted divisor transports rejected")


if __name__=="__main__":
    stage_test()
    transfers()
