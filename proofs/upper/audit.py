"""Independent logical and rational check of every packed constraint.

No estimate about the quality of the greedy packing is assumed.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod

from generator import propose

ODD=(3,5,7,11,13,17,19,23,29,31)
UNIT=10**17
A=F(54,100)
B=F(8,100)
MASK=1023


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def masses(K):
    # Unlike the generator, work in unconditional masses. At type C
    # all exponents >= 3 contribute a total binary factor 1/4.
    basic=[F(1,prod(q-1 for i,q in enumerate(ODD) if s>>i&1))
           for s in range(1024)]
    law=[[x*b for x in basic] for b in (1,F(1,2),F(1,4),F(1,4))]
    for n in range(1,K):
        e=(n&-n).bit_length()-1
        m=n>>e
        s=0
        for i,p in enumerate(ODD):
            while m%p==0:
                s|=1<<i
                m//=p
        if m==1:
            law[min(e,3)][s]-=F(1,n)
    require(not any(a[0] for a in law[:3]) and min(map(min,law))>=0,"support masses")
    return law


def totals(a):
    return [sum((a[t] for t in range(s+1) if t&s==t),F(0)) for s in range(1024)]


@lru_cache(None)
def inconsistent(types, forbidden, pressure):
    # If all pressure arcs are uncharged, all vertices pointing to the
    # same pressure label have equal parity. Eliminate those labels.
    for c in product(*(range(2 if j==0 else 4) for j in types)):
        if any((c[x]-c[y])%(2 if 0 in (types[x],types[y]) else 4)==0
               for x,y in forbidden):
            continue
        labels={}
        for v,t in pressure:
            bit=c[v]%2
            if labels.setdefault(t,bit)!=bit:
                break
        else:
            return False
    return True


class Ledger:
    def __init__(self):
        self.pairs=Counter()
        self.pressure=Counter()
        self.total=0
        self.count=0
        self.by_shape=Counter()

    def record(self,v,pairs,arcs):
        require(type(v) is int and v>0, "nonpositive allocation")
        vertices={}
        labels={}
        def ix(i):
            require(0<=i<3072,"bad type")
            return vertices.setdefault(i,len(vertices))
        e=tuple((ix(i),ix(j)) for i,j in pairs)
        a=tuple((ix(i),labels.setdefault(t,len(labels))) for i,t in arcs)
        require(inconsistent(tuple(i//1024 for i in vertices),e,a),"satisfiable witness")
        for i,j in pairs:self.pairs[tuple(sorted((i,j)))]+=v
        for i,t in arcs:self.pressure[i,t]+=v
        self.total+=v
        self.by_shape[len(e),len(a)]+=v
        self.count+=1

    def verify(self,K,alpha,f,Q):
        # Q uses masks with 2 as the low bit.
        require(alpha>B and (alpha-B)*Q[2046]>=A*(Q[2047]+F(1,100)),
                "insufficient marginal at prime 2")
        require((alpha-B)*Q[2046]*F(1,100)>=(Q[2047]+F(1,100))*F(self.total,UNIT),
                "large-delta alternative")
        w,a,b,c=masses(K)
        u=a+b+c
        W,X,Y,Z=map(totals,(w,a,b,c))
        require(W[-1]+2*X[-1]+4*Y[-1]+4*Z[-1]<1,"conditional Shearer domain")
        # Exact pair capacities. All comparisons below are rational.
        J=[1-W[s]-(2*X[s]+4*Y[s])/3 for s in range(1024)]
        I=[z-4*y/3 for z,y in zip(J,Z)]
        for (i,j),v in self.pairs.items():
            require(i<j and i<2048 and (i&j&MASK)==0, "overlapping supports")
            free=MASK^(i&MASK)^(j&MASK)
            strength=(J if j>=2048 else I)[free]
            m=2 if i<1024 else 4
            require(F(v,UNIT)<=A*m*u[i]*u[j]*strength,"pair capacity")
        # To avoid expensive operations with large rational denominators,
        # round each available mass DOWN after multiplying by 10^28.
        scaled=[int(10**28*u[i]*Q[(MASK^(i&MASK))*2]) for i in range(3072)]
        sums=Counter()
        for (i,t),v in self.pressure.items():
            require(0<=t<=MASK and not i&t&MASK,"blocked pressure set")
            require(v*10**28*10**12<=f[t]*scaled[i]*UNIT,"pressure capacity")
            sums[i]+=v
        for i,v in sums.items():
            require(v*10**28*100<=8*scaled[i]*UNIT,"vertex capacity")
        return F(self.total,UNIT)


def verified_packing(K,g,f,Q):
    require(len(g)==len(f)==1024 and min(g+f)>=0,"marginal table")
    ledger=Ledger()
    propose(f,K,ledger.record)
    gain=ledger.verify(K,F(sum(g),10**12),f,Q)
    print("Checked",ledger.count,"incompatible sets and",
          len(ledger.pairs),"pair /",len(ledger.pressure),"pressure capacities")
    print("Credits by (pairs, pressure arcs) in units of 10^-17",
          sorted(ledger.by_shape.items()))
    return gain
