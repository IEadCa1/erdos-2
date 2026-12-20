"""An upper price on completed columns with at most three rough factors."""
from fractions import Fraction as F
from bisect import bisect_right as bisect
from math import prod
from collections import defaultdict
from scalar import initial,P,law,c,S,up,schedule
from audit import require


def smooth_data(W):
    w=[int(a*prod(F(p-1,p) for p in P)*S) for a in W]
    def visit(i,n,mask,t,ds):
        if i==len(P):
            yield (w[mask]//n,t,sorted(ds))
            return
        yield from visit(i+1,n,mask,t,ds)
        p=P[i];v=p;e=1;old=ds
        while n*v<=10**8:
            if v<=270:ds=ds+[d*v for d in old if d*v<=270]
            yield from visit(i+1,n*v,mask|1<<i,t*(e+1),ds)
            e+=1;v*=p
    return list(visit(0,1,0,1,[1]))


def three(W):
    mean,_,dist=initial(P,W)
    data=smooth_data(W)
    tt=sorted(dist)
    M=[0];U=[0]
    for t in tt:
        M.append(M[-1]+dist[t]);U.append(U[-1]+t*dist[t])
    counts={(0,0):S}
    activ=[]
    tot=0
    bonus=0
    mu=mu2=both=0
    for p,a,b in schedule(c):
        if p>239999:break
        # V=p^2 times the scalar coefficient inside the p-normalized load.
        V=(S+mu+both+mu2)*p*p+(S+mu)*p+S
        gross=b*mean*V
        price=p**3*a
        div=p**3*(b-a)
        sub=0
        if p<=1250:
            # Censor larger initial roots on the subtracted part.
            k=10000//p
            k2=k//p
            hist=defaultdict(int)
            active=[(k//r,z) for r,z in activ if r<=k]
            for m,t,ds in data:
                e=bisect(ds,k)*p+bisect(ds,k2)
                hist[t,e]+=m
                if active:
                    setup=b*(t*(2*p*p+2*p+1)-e*p)-price
                    if setup>0:
                        sub+=m*sum(z*min(b*p*p*bisect(ds,index),setup)
                                   for index,z in active)
            # The same cross exclusion is also affordable at full degree.
            # For the remaining discount use the smaller divisor count
            # 2^(i-j) 3^j instead of the true multiplier.
            bonus+=sub//(div*S)
            G=sorted(((1<<(i-j))*3**j,z) for (i,j),z in counts.items())
            vals=[v for v,z in G]
            prob=[0];moment=[0]
            for v,z in G:
                prob.append(prob[-1]+z)
                moment.append(moment[-1]+v*z)
            rebate=0
            for (t,e),m in hist.items():
                # min(C,(tV/(p-1)-delta)_+) equals the difference of
                # the two hinge functions, with thresholds delta and delta+C.
                off=p*p*(p-1)*a
                unit=p*p*b*t
                cap=e*b*(p-1)
                i=bisect(vals,off//unit)
                j=bisect(vals,(cap+off)//unit)
                rebate+=m*((moment[j]-moment[i])*unit-(prob[j]-prob[i])*off+(prob[-1]-prob[j])*cap)
            bonus+=rebate//((b-a)*p*p*(p-1)*S)
            L=sorted(((1+i+i*(i-1)//2+j)*p*p+(1+i)*p+1,z)
                     for (i,j),z in counts.items())
            vals=[v for v,_ in L]
            prob=[0];moment=[0]
            for v,z in L:
                prob.append(prob[-1]+z)
                moment.append(moment[-1]+z*v)
            for (t,e),m in hist.items():
                thresh=price+b*e*p
                idx=bisect(vals,thresh//(b*t))
                sub+=m*(b*t*moment[idx]+(prob[-1]-prob[idx])*thresh)
        else:
            for (i,j),z in counts.items():
                v=(1+i+i*(i-1)//2+j)*p*p+(1+i)*p+1
                idx=bisect(tt,price//(v*b))
                sub+=z*(v*b*U[idx]+price*(M[-1]-M[idx]))
        require(gross>=sub,"wrong interval")
        tot+=up(gross-sub,div*S)
        # Independent events with probabilities c_p/p and c_p/p^2.
        den=p*(b-a)
        both+=up(mu*b,den)
        mu+=up(S*b,den)
        mu2+=up(S*b,den*p)
        activ.append((p,S*b//den))
        nxt=defaultdict(int)
        for (i,j),z in counts.items():
            stay=z*(den-b)//den
            if stay:nxt[i,j]+=stay
            if i<17:
                v=z*b*(p-1)//(den*p)
                e=z*b//(den*p)
                if v:nxt[i+1,j]+=v
                if j<4 and e:nxt[i+1,j+1]+=e
        counts=nxt
    return F(tot,S),F(bonus,S)


if __name__=="__main__":
    Q,W=law(10001)
    L,bonus=three(W)
    print("Full scalar refund floor x 10^12:",bonus*10**12//1)
    print("Finite price for degree <=3 x 10^12 upper:",up(L.numerator*10**12,L.denominator))
