"""A necessary multiplicity condition at K = 10001, using the upper study."""
from math import prod

from fractions import Fraction as F
from bisect import bisect_right
from scalar import c,P,law,schedule
from audit import require

K=10001


def smooth_roots(maximum):
    a=[1]
    for p in P:
        for n in a:
            if n*p<=maximum:a.append(n*p)
    return sorted(a)


def small_part(k):
    """Upper bound for the large-prime-only costs weighted by #(d>=8, dp<K)."""
    Q,W=law(k)
    require(all(W[s|1<<j]>=W[s] for j in range(11) for s in range(2048)),
            "initial weight not monotone")
    eta=prod(F(p-1,p) for p in P)
    hmean=sum(w*prod(F(2*p-1,p*(p-1)) if s>>j&1 else F(p-1,p)
                    for j,p in enumerate(P)) for s,w in enumerate(W))
    U=10**28
    inv=[int(eta*w*U) for w in W]
    roots=smooth_roots(2000)
    kmax=(k-1)//37
    phis=roots[:bisect_right(roots,kmax)]
    require(len(phis)==173 and phis[:8]==list(range(1,9)),"old divisors")
    require(roots[637]==1815,"rank 638")
    small=[]
    for p,a,b in schedule(c):
        if 8*p>=k:break
        t=bisect_right(phis,(k-1)//p)
        small.append((p,a,b,t))
    refund=[0]*len(small)
    maxn=10**8
    # For each root increase C_p by its exact small-divisor count.
    # Prices are floors, so any unenumerated roots get no refund.
    def visit(j,n,s,t,divs):
        if j==len(P):
            w=inv[s]//n
            d=sorted(divs)
            for i,(p,a,b,x) in enumerate(small):
                C=bisect_right(d,(k-1)//p)
                refund[i]+=w*min(b*t,C*b+p*a)
            return
        visit(j+1,n,s,t,divs)
        p=P[j]
        v=p
        e=1
        ds=divs
        while n*v<=maxn:
            if v<=kmax:
                ds=ds+[z*v for z in divs if z*v<=kmax]
            visit(j+1,n*v,s|(1<<j),t*(e+1),ds)
            v*=p
            e+=1
    visit(0,1,0,1,[1])
    G=A=F(0)
    for i,(p,a,b,t) in enumerate(small):
        val=(b*hmean-F(refund[i],U))/(p*(b-a))
        require(val>=0,"negative bound")
        G+=(t-7)*val
        A+=val
    require(A<=F(256,1000) and hmean<F(6121,1000),"small-prime total")
    print("Upper for early prime group x 10^9:",-(-A*10**9//1))
    return Q[-1],G,eta*sum(F(1,d) for d in roots[:637]),eta/F(1815)


def conclusion(uncorrected,middle_plus_tail):
    q,g,a,s=small_part(K)
    require(q-s*g>0 and g<26,"small-prime bound")
    cap=q+uncorrected-1
    require(q<=cap and q/cap>a,"threshold")
    lower=630+((q-s*g)/cap-a)/s
    print("Upper on weighted single-prime sum x 10^9:",-(-g*10**9//1))
    print("Lower on weighted mean x 10^6:",lower*10**6//1)
    require(lower>601,"multiplicity target")
    print("PASS: a putative cover requires at least 602 moduli with the same nontrivial 31-rough part.")
    from degree import three
    from fourth import fourth
    z,bonus=three(law(K)[1])
    print("Complete price up to degree 3 x 10^12 upper",-(-(z+middle_plus_tail)*10**12//1))
    fourth(q,cap,z+middle_plus_tail)
    return lower


