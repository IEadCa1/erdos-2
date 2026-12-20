"""Capacity bound for rough parts of degree >=4."""
from fractions import Fraction as F
from math import prod
from bisect import bisect_right
from scalar import P,c,schedule
from audit import require
from fibres import smooth_roots


def fourth(Q,J,S3,limit_price=F(874,1000)):
    # Round constants for the analytic part.
    require(J<=limit_price and S3<F(74,100),"degree budget")
    mu=F(613,100)
    cap=mu/34**5
    limit=2500
    require(F(41,20)/limit< F(1,34**2),"out-of-range cap")
    eta=prod(F(p-1,p) for p in P)
    unit=F(1,1<<29)
    roots=smooth_roots(1000)
    H=[F(0)]
    for d in roots:H.append(H[-1]+eta/d)

    def dual(w):
        j=bisect_right(roots,eta*w/unit)
        require(j<len(roots),"short smooth list")
        return H[j]-unit*j/w

    common=dual(cap)
    total=0
    extra_caps=0
    count=0
    ps=[]
    for p,a,b in schedule(c):
        require(p*(b-a)>=34*b and 20*b<=41*(b-a),"local cap")
        if p<=limit:ps.append((p,F(b,(b-a)*p)))
    require(F(1000,489)<F(41,20),"infinite cap")
    after=[0]*(1+len(ps))
    for i in range(len(ps)-1,-1,-1):after[i]=max(after[i+1],ps[i][1])

    def visit(start,left,w,last):
        nonlocal count,total,extra_caps
        if not left:
            if w>cap:
                count+=1
                extra_caps+=-(-(w-cap)*10**21//1)
                total+=-(-w*(dual(w)-common)*10**21//1)
            return
        for i in range(start,len(ps)):
            if w*after[i]**left<=cap:break
            p,v=ps[i]
            visit(i,left-1,w/p if p==last else w*v,p)

    visit(0,4,mu,0)
    extra=F(total,10**21)
    N=10**7
    upper=(1-common)*F(74,100)+common*limit_price+unit*N+extra
    print("Exceptional rough parts:",count)
    print("Dual intercept x 10^12 upper",-(-common*10**12//1))
    print("Excess weighted price x 10^12 upper",-(-extra*10**12//1))
    diff=F(extra_caps,10**21)
    parts=(Q-F(74,100)-diff)/cap
    print("Sum of excess capacities x 10^12 upper",-(-diff*10**12//1))
    print("Distinct rough parts of degree >=4 required, at least",-(-parts//1))
    require(parts>473560,"distinct parts")
    print("Upper for 10^7 rows of degree >=4 x 10^12:",-(-upper*10**12//1))

    require(upper<Q,"insufficient row lower bound")
    print("PASS: more than 10^7 moduli have >=4 prime factors above 31, counted with multiplicity.")


