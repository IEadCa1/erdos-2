"""A limitation of the additive branch test with one actual label per column.
This script is a variance calculation. It does not construct a covering.
"""
from fractions import Fraction as F
from math import factorial,isqrt,prod
from roots import O,root_mass,zs
from base import fmt,require
from scalar import schedule,c


def sqrtup(v):
    require(v>=0,"square root")
    n=10**18
    return F(isqrt(int(v*n*n))+1,n)


def barrier_integer(K,Q,W,top,bottom):
    require(K==10001,"cutoff")
    w=Q[::2][::-1]
    (cnt,s,lam,e,flag),hi=top
    (_,_,_,_,_),lo=bottom
    require(e==28 and s==10**11 and not flag,"finite commitment")
    mean=[prod(F(2*q-1,q*(q-1)) if i>>k&1 else F(q-1,q)
               for k,q in enumerate(O))for i in range(1024)]
    Jhi=Jlo=Mlo=Mhi=Jolo=F(0)
    vhi=[F(0)]*(e+1)
    vlo=[F(0)]*(e+1)
    tail=F(0)
    possible=[]
    for i,(u,l,m)in enumerate(zip(hi,lo,mean)):
        up=[(lam*m*(d+1)-u[d+e+1])/s for d in range(e+1)]
        bt=m*lam*(e+3)/s/(2<<e)
        full=sum(up[d]/2**(d+1)for d in range(1,e+1))+bt
        Jolo+=(W[2*i]+w[i])*F(l[0],2*s)
        Jhi+=W[2*i]*up[0]/2+w[i]*full
        Jlo+=W[2*i]*F(l[0],2*s)+w[i]*sum(F(l[d],s<<(d+1))for d in range(1,e+1))
        Mlo+=F(l[0],s)
        Mhi+=up[0]
        for d in range(1,e+1):
            vhi[d]+=w[i]*(up[d]-F(l[d-1],s))/(1<<d)
            vlo[d]+=w[i]*F(max(0,l[d]-u[d-1]),s<<d)
        tail+=w[i]*bt
        possible.append(full-F(l[0],2*s))
    require(min(possible+vhi)>=0 and sum(possible)<1-Mhi,"old mark range")
    primes=[]
    scale=10**15
    low_sum=high_sum=second_sum=0
    for p,a,b in schedule(c):
        if p>239999:break
        v=F(b,b-a)
        require(v<2 and v/p<=F(3,100),"rough slope")
        primes.append((p,v))
        low_sum+=int(v*scale/p)
        high_sum+=int(v*scale/p)+1
        second_sum+=int(v*v*scale/(p*p))+1
    require(len(primes)==21210,"schedule")
    early=[(p,v) for p,v in primes if p<1000]
    variance=tail*F(3,100)
    for d in range(1,e+1):
        q=1<<d
        if d>8:
            variance+=vhi[d]*F(3,100)
            continue
        cap=max(F(4,q*37*1000),F(8,q*37**3))
        cap=max(cap,max(x/max(K,q*p)for p,x in primes))
        cap=max(cap,max(x*y/max(K,q*p*r)for p,x in early for r,y in early if p<r))
        variance+=vhi[d]*(q-1)*cap
    H=prod(F(q,q-1)for q in O)
    H2=prod(F(q*q,q*q-1)for q in O)
    square=H2/3
    heavy=H2
    for k in range(2,K,2):
        a=k//(k&-k)
        for p in O:
            while a%p==0:a//=p
        if a==1:
            square-=F(1,k*k)
            heavy-=F(k&-k,k*k)
    weights=root_mass(K,6)
    U=[sum(t)for t in zip(*weights[1:])]
    u=sum(U)
    marg=[sum(x*z for x,z in zip(layer,w))for layer in weights]
    require(min(square,heavy)>0 and 0<u<1 and sum(marg[1:])==Q[-2]-Q[-1],"masses")
    loS=Q[-2]*(1-u+(u*u-square)/2-u**3/6)
    hiS=Q[-2]/sum(u**k/factorial(k)for k in range(6))
    coeff=1-Jolo/Q[-1]
    eta=1-Mlo
    require(0<coeff<1 and 0<eta<1 and Q[-1]<loS<hiS,"coefficient")
    expected_E=sum(a*b for a,b in zip(possible,zs([v*x for v,x in zip(w,U)])[::-1]))
    expected_R=Jhi-Jolo-(1-Mhi)*loS
    total_var=variance+eta*eta*heavy
    score=coeff*(hiS-Q[-1])+(expected_E+expected_R+
              sqrtup((expected_E-expected_R)**2+total_var))/2
    gap=Jlo-Q[-1]
    print("Integral-label obstruction at 10001, no tail subsidy")
    print("Mean survival bounds",fmt(loS,False),fmt(hiS),"coefficient upper",fmt(coeff))
    print("Marks upper",fmt(sum(possible)),"old variance factor",fmt(heavy))
    print("Two mean upper bounds",fmt(expected_E),fmt(expected_R))
    print("Conditional variance upper",fmt(variance),"total variance upper",fmt(total_var))
    print("Expected test upper",fmt(score),"available excess lower",fmt(gap,False))
    require(score<gap,"insufficient gap")
    # Simultaneous concentration of transversal supplies, using three rough primes.
    px=F(low_sum,scale)
    py=F(high_sum,scale)
    p2=F(second_sum,scale)
    triple=H*(px**3-3*py*p2)/6
    triplevar=H2*p2**3/6
    target=F(5,2)
    require(triple>target and all((1<<d)*(vhi[d]+marg[d])<=target for d in range(1,7)),
            "per-level overfill")
    need=Q[-2]-Mlo
    supply=sum(vlo[1:7])+sum(marg[1:7])
    require(supply>need,"sum of six levels")
    fail=triplevar*sum(4**d for d in range(1,7))/(triple-target)**2
    success=1-score/gap-fail
    print("Triples, scaled mean lower",fmt(triple,False),"square upper",fmt(triplevar))
    print("Six-level supply lower",fmt(supply,False),"demand upper",fmt(need))
    print("Tree failure upper",fmt(fail),"common success lower",fmt(success,False))
    require(success>F(1,1000),"union estimate")
    return success
