"""Alternative middle and infinite tails. Exact size-biased distributions.

This module uses the same schedule as verify.py. It constructs its own
prime list, initial law, finite product law and third-moment envelope.
"""
from math import isqrt, prod
from fractions import Fraction as F
from bisect import bisect
from collections import defaultdict

S = 1 << 80


def require(b):
    if not b:
        raise ArithmeticError("inconsistent tilted-law data")


def old_block(K,small):
    n=1<<len(small)
    mass=[prod(F(1,p-1) for i,p in enumerate(small) if s>>i&1) for s in range(n)]
    for j in range(1,K):
        u=j
        mask=0
        for i in reversed(range(len(small))):
            p=small[i]
            while not u%p:
                u//=p
                mask|=1<<i
        if u==1:
            mass[mask]-=F(1,j)
    require(min(mass)>=0 and mass[0]==0)
    q=[F(1)]*n
    for i in range(1,n):
        bit=1<<(i.bit_length()-1)
        r=i-bit
        q[i]=q[r]
        while True:
            q[i]-=mass[bit|r]*q[i-bit-r]
            if not r:break
            r=(r-1)&(i-bit)
    w=[]
    for t in range(n):
        r=n-1-t
        v=q[r];f=F(1)
        for i,p in enumerate(small):
            if t>>i&1:break
            # W(T)=Q_U/prob(no smaller hits) minus the shifted terms.
            v+=f*(q[r]-q[r^(1<<i)])/(p-1)
            f*=F(p,p-1)
        w.append(v)
    require(min(q)>0 and min(w)>0)
    return q,w


def biased_initial(small,w):
    dist={}
    m1=m3=total=0
    for t,x in enumerate(w):
        a=b=h=x
        for i,p in enumerate(small):
            if t>>i&1:
                a*=F(1,p)+F(1,p-1)
                b*=F(1,p)+F(7*p*p-2*p+1,(p-1)**3)
                h/=p
            else:
                a*=F(p-1,p)
                b*=F(p-1,p)
                h*=F(p-1,p)
        m1+=a;m3+=b;total+=h
        dist[t]={1:int(a*S)}
    for i,p in enumerate(small):
        result=defaultdict(lambda:defaultdict(int))
        for t,law in dist.items():
            dst=result[t>>1]
            for r,z in law.items():
                if not t&1:
                    dst[r]+=z
                    continue
                e=1
                while z:
                    v=z*(e+1)*(p-1)**2//(p*(2*p-1))
                    if v:dst[r*(e+1)]+=v
                    z//=p
                    e+=1
        dist=result
    return total,m1,m3,dist[0]


def all_primes(N):
    # Odd integers only.
    s=bytearray([1])*(N//2)
    s[0]=0
    for i in range(1,isqrt(N)//2+1):
        if s[i]:
            p=2*i+1;z=p*p//2
            s[z::p]=bytes((len(s)-1-z)//p+1)
    return [2]+[2*i+1 for i,x in enumerate(s) if x]


def over(x):
    return -(-x//1)


def first_part(early,old):
    d={1:S}
    for p,a,b in early:
        r=(b-a)*(p-1)+b
        stay=(p*(b-a)-b)*(p-1)
        nxt=defaultdict(int)
        for u,z in d.items():
            v=z*stay//(p*r)
            if v:nxt[u]+=v
            v=z*b*(p-1)**2//(p*p*r)
            for k in range(2,7):
                if not v:break
                nxt[u*k]+=v*k
                v//=p
        d=nxt
    # Combine the tilted old submass (in units of the old mean) and the
    # tilted product subprobability. All missing mass is paid at full price.
    x=defaultdict(int)
    for v,z in d.items():
        for t,y in old.items():
            if z*y>=S:x[v*t]+=z*y//S
    return sorted(x.items())


def integral_table(pairs):
    vals=[v for v,x in pairs]
    inside=[0]
    for v,x in pairs:inside.append(inside[-1]+x)
    tail=[0]*(1+len(vals))
    for i in reversed(range(len(vals))):
        v,x=pairs[i]
        tail[i]=tail[i+1]+S*x//v
    def discount(a,b):
        # Scaled lower integral min(1,a/(b*y)).
        i=bisect(vals,a//b)
        return inside[i]+(a*tail[i])//(S*b)
    return discount


def mid(m1,early,later,old):
    discount=integral_table(first_part(early,old))
    scale=over(S*m1)
    product=S
    for p,a,b in early:
        product+=-(-product*b//((b-a)*(p-1)))
    # Upper bound the normalized payoff on each block by the law at its
    # right endpoint and the smallest threshold in that block.
    t={1:S}
    upper=0
    block=0
    start=0
    for j,(p,a,b) in enumerate(later):
        if not start:start=p;tn=a*(p-1);td=b
        price=-(-product*b//((b-a)*(p-1)))
        block+=price
        product+=price
        r=(b-a)*(p-1)+b
        u=(p*(b-a)-b)*(p-1)
        v=b*(p-1)**2
        nxt=defaultdict(int)
        for h,w in t.items():
            stay=w*u//(p*r)
            if stay:nxt[h]+=stay
            hit=2*v*w//(p*p*r)
            if hit and h<=2**22:nxt[2*h]+=hit
            extra=3*v*w//(p**3*r)
            if extra and h%3 and h<=2**22:nxt[3*h]+=extra
        t=nxt
        if (j+1==len(later) or later[j+1][1:]!=(a,b)
            or later[j+1][0]*1000>start*1001):
            cap=scale*S-sum(w*discount(tn,td*h) for h,w in t.items())
            require(cap>=0)
            upper+=cap*block
            start=0;block=0
    return F(upper,S**3)


def cubic_envelope(pairs):
    # A lower sublaw of Y under the cubic tilt. The function of t to
    # maximize is sum prob/y^2 * t^2 * (1-t/y)_+.
    A=B=F(0)
    peak=F(0)
    for i in reversed(range(len(pairs))):
        y,v=pairs[i]
        A+=F(v,y*y);B+=F(v,y**3)
        left=pairs[i-1][0] if i else 0
        t=min(y,max(left,2*A/(3*B)))
        peak=max(peak,t*t*(A-B*t))
    missing=S-sum(z for y,z in pairs)
    require(missing>=0)
    return (missing+F(27,4)*peak)/S


def cubic(m3,rows):
    # The tilted upper factor comes from the primes >=37 alone.
    first={1:S}
    binary=[S]+[0]*42
    moment=over(m3*S)
    for p,a,b in rows:
        r=7*p*p-2*p+1
        w=(b-a)*(p-1)**3
        moment+=-(-moment*b*r//w)
        den=w+b*r
        stay=(p*(b-a)-b)*(p-1)**3
        hit=b*(p-1)**4
        if p<=2000:
            out=defaultdict(int)
            for d,z in first.items():
                v=z*stay//(p*den)
                if v:out[d]+=v
                v=z*hit//(p*p*den)
                for k in range(2,5):
                    if not v:break
                    out[k*d]+=k**3*v
                    v//=p
            first=out
        else:
            f=p*stay;g=8*hit
            div=p*p*den
            for k in reversed(range(len(binary))):
                binary[k]=(f*binary[k]+(g*binary[k-1] if k else 0))//div
    final=defaultdict(int)
    for j,v in enumerate(binary):
        for y,t in first.items():
            if v*t>=S:final[y<<j]+=v*t//S
    return cubic_envelope(sorted(final.items()))*F(moment,S)


def bounds(data):
    ps=all_primes(10**7)
    require(len(ps)==664579 and sum(v.bit_length()-1 for v in ps)==14094680)
    small=ps[:11]
    q,w=old_block(12900,small)
    total,m1,m3,old=biased_initial(small,w)
    require(total==q[-1] and small==data["P0"])
    early=list(zip(ps[11:11+21210],data["deltas_num"],[10**6]*21210))
    require(early[-1][0]==239999 and len(early)==21210)
    later=[(p,4500 if p<=500000 else 4288 if p<=1500000 else
            4713 if p<=4000000 else 4388,10000) for p in ps[11+21210:]]
    middle=mid(m1,early,later,old)
    coeff=cubic(m3,early+later)
    d=F(511,1000);c=1/(1-d)
    tail=4*c*coeff/(27*d**2*169*(26-F(7001,1000)*c)*len(ps)**2)
    return q,w,m1,middle,tail


if __name__=="__main__":
    import json
    from pathlib import Path
    data=json.loads(Path(__file__).with_name("cert_90a_ub.json").read_bytes())
    q,w,m1,middle,tail=bounds(data)
    print("Middle and tail upper bounds, in units 10^-16:",
          over(middle*10**16),over(tail*10**16))
    print("Initial mass and mean in units 10^-16:",
          over(q[-1]*10**16),over(m1*10**16))
