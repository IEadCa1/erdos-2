"""Small product-space checks of the retained first-digit deficit (UPPER 2)."""
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random


def test():
    # Use a finite family of available moduli, with no repeated modulus
    # among the initially excluded rows. The future cost is a convex hinge.
    primes=(2,3,5,7)
    ext=(8,3,5,7)
    space=prod(ext)
    allmask=15
    def supp(m):
        return sum(1<<i for i,p in enumerate(primes) if m%p==0)
    def poly(allowed):
        w=[F(0) for _ in range(16)]
        for m in allowed:
            w[supp(m)]+=F(1,m)
        q=[F(1)]*16
        for t in range(1,16):
            b=t&-t
            q[t]=q[t-b]-sum(w[a]*q[t-a] for a in range(1,16)
                             if (a&b) and (a&t)==a)
        if min(q)<=0:
            raise ArithmeticError("bad family")
        W=[]
        for t in range(16):
            u=t^15
            d=F(1)
            value=q[u]
            for j,p in enumerate(primes):
                if t>>j&1: break
                d*=F(p-1,p)
                value-=(q[u^(1<<j)]-q[u])/(p*d)
            W.append(value)
        return q,W
    rng=Random(1945)
    available=[d for d in range(14,space+1) if space%d==0]
    options=[d for d in range(1,space+1) if space%d==0]
    checks=0
    nonzero=0
    for example in range(64):
        q,W=poly(available)
        early=[(d,rng.randrange(d)) for d in available if rng.randrange(4)]
        later=[(d,rng.randrange(d),rng.randrange(1,17)) for d in options
               if rng.randrange(3)]
        if example%3==0:
            later=[(d,0,c) for d,a,c in later]
        h=rng.randrange(10,50)
        def cost(n,stack):
            t=sum(c for d,a,c in later if (n-(0 if stack else a))%d==0)
            return max(t-h,0)**2+3*t
        # Direct uniform enumeration on the initial CRT product.
        keep=[]
        for x in range(space):
            hits=[supp(d) for d,a in early if x%d==a]
            keep.append([not any((t&m)==t for t in hits) for m in range(16)])
        s=[F(sum(r[m] for r in keep),space) for m in range(16)]
        D={(t,b): F(sum(keep[x][14^t] and not keep[x][15^t]
                        for x in range(b,space,2)),space)
           for t in range(0,16,2) for b in range(2)}
        actual=sum(F(cost(x,False),space) for x in range(space) if keep[x][15])
        # Independent geometric exponents, clamped at the maximum depths.
        def distribution(p,e):
            return [(p**j,F(p-1,p**(j+1))) for j in range(e)]+[(p**e,F(1,p**e))]
        alpha=base=pressure=F(0)
        for draw in product(*(distribution(p,1) for p in primes[1:])):
            n=prod(v for v,t in draw)
            weight=prod(t for v,t in draw)
            mask=supp(n)
            u=cost(n,True)
            pressure+=weight*(cost(n*2,True)-u)*min(D[mask,0],D[mask,1])
            for d,w in distribution(2,3):
                z=cost(n*d,True)
                base+=weight*w*W[supp(n*d)]*z
                alpha+=weight*w*(z-u)
        r=q[15]/s[15]
        loss=alpha*(q[14]-r*s[14])+r*pressure
        if base-r*actual<loss or loss<0:
            raise ArithmeticError("violation of parity inequality")
        if pressure>0: nonzero+=1
        checks+=1
    if not nonzero:raise ArithmeticError("no parity pressure")
    print(checks,"exact CRT tests of the parity inequality, positive first-layer term in",nonzero)


if __name__=="__main__":
    test()

