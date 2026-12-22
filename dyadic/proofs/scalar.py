"""Exact small-block polynomials and upper bounds on scalar expectations.
All numerical certificates use only integer and rational arithmetic.
"""
import json
from hashlib import sha256
from fractions import Fraction as F
from math import prod
from pathlib import Path

from math import isqrt
from collections import defaultdict
from bisect import bisect_right
RAW=Path(__file__).with_name("cert_90a_ub.json").read_bytes()
if sha256(RAW).hexdigest()!="5d5b71771a6b115f152cc7798a1fefd3faf9951d9c733213e4e5c11049bfe707":
    raise ValueError("unexpected source schedule")
c=json.loads(RAW)
P=c["P0"]
H=2047
def law(k):
    w=[F(1,prod(q-1 for i,q in enumerate(P) if 1<<i&s)) for s in range(2048)]
    for d in range(1,k):
        z=d
        s=0
        for i,q in enumerate(P):
            if z%q==0:
                s|=1<<i
                while z%q==0:z//=q
        if z==1:w[s]-=F(1,d)
    Q=[F(1)]*2048
    for s in range(1,H+1):
        t=s
        x=Q[s&(s-1)]
        while t:
            if t&(s&-s):x-=w[t]*Q[s^t]
            t=(t-1)&s
        Q[s]=x
    W=[]
    for t in range(H+1):
        u=H^t
        v=Q[u]
        prob=F(1)
        for i,q in enumerate(P):
            if t&(1<<i):break
            prob*=F(q-1,q)
            v-=(Q[u^(1<<i)]-Q[u])/(prob*q)
        W.append(v)
    if not min(w)>=0 or not min(Q)>0 or not 0<min(W)<=max(W)<=1:raise ValueError
    return Q,W
def up(a,b):
    return -((-a)//b)

def schedule(c):
    """Finite (p, delta_num, delta_den) schedule."""
    m=c["P_1"]
    sieve=bytearray(m+1)
    for i in range(2,isqrt(m)+1):
        if not sieve[i]:
            sieve[i*i::i]=b'\1'*((m-i*i)//i+1)
    ds=iter(c['deltas_num'])
    for p in range(c['p0'],m+1):
        if sieve[p]:continue
        if p<=c['P_R']:
            a,b=next(ds),c['delta_scale']
        else:
            idx=next(j for j,right in enumerate(c['mid_breaks']) if p<=right)
            a,b=c['mid_deltas_num'][idx],c['mid_deltas_den']
        if not 0<a<b or p*(b-a)<=b:raise ValueError('distortion parameter')
        yield p,a,b

S=1<<118
def initial(base,weights):
    # Lower mass table conditional on each nonzero support.
    law={t:w*prod(F(1,q) if t>>i&1 else F(q-1,q) for i,q in enumerate(base))
         for t,w in enumerate(weights)}
    maskmap={mask:{1:int(w*S)} for mask,w in law.items()}
    mean=cubic=F(0)
    for t,prob in law.items():
        mean+=prob*prod(F(2*q-1,q-1) for i,q in enumerate(base) if t>>i&1)
        cubic+=prob*prod(F(8*q**3-5*q*q+4*q-1,(q-1)**3) for i,q in enumerate(base) if t>>i&1)
    for i in reversed(range(len(base))):
        q=base[i]
        nxt={}
        for m,pmf in maskmap.items():
            out=nxt.setdefault(m & ~(1<<i),defaultdict(int))
            if (m>>i)&1:
                for h,u in pmf.items():
                    d=2
                    while u:
                        part=u*(q-1)//q
                        if part:out[h*d]+=part
                        d+=1
                        u//=q
            else:
                for h,u in pmf.items():out[h]+=u
        maskmap=nxt
    return up(mean.numerator*S,mean.denominator),up(cubic.numerator*S,cubic.denominator),maskmap[0]

def middle_law(c,weights,rows):
    # E[(Y-a)+] = E[Y] - E[min(Y,a)]. Subtract only the mass
    # explicitly retained, never a rounded estimate of omitted mass.
    mean,cubic,first=initial(c["P0"],weights)
    mul={1:S}
    ks=sorted(first)
    mass=[0];sums=[0]
    for t in ks:
        mass.append(mass[-1]+first[t])
        sums.append(sums[-1]+t*first[t])
    finite=0
    for p,a,b in rows:
        if p>c["P_R"]:break
        den=b-a
        x=a*(p-1)
        discount=0
        for h,prob in mul.items():
            k=bisect_right(ks,x//(b*h))
            discount+=prob*(b*h*sums[k]+x*(mass[-1]-mass[k]))
        finite+=up(S*b*mean-discount,den*(p-1)*S)
        mean+=up(mean*b,den*(p-1))
        cubic+=up(cubic*b*(7*p*p-2*p+1),den*(p-1)**3)
        nxt=defaultdict(int)
        for h,prob in mul.items():
            keep=prob-up(prob*b,den*p)
            if keep:nxt[h]+=keep
            term=prob*b*(p-1)//(den*p*p)
            d=2
            while d<=6 and term:
                nxt[h*d]+=term
                d+=1
                term//=p
        mul=nxt
    Y=defaultdict(int)
    for h,prob in mul.items():
        for k,u in first.items():
            val=prob*u//S
            if val:Y[h*k]+=val
    return mean,cubic,Y,finite

def envelope(cubic,pairs):
    # Supremum of (27/4) t^2 sum_y mass(y)*(y-t)_+; missing mass costs its third moment.
    best=0
    tot=lin=0
    remain=cubic
    for k in range(len(pairs)-1,-1,-1):
        y,prob=pairs[k]
        tot+=prob
        lin+=prob*y
        remain-=prob*y**3
        left=pairs[k-1][0] if k else 0
        if 2*lin>3*y*tot: peak=up(27*y*y*(lin-tot*y),4)
        elif 2*lin<3*left*tot:peak=up(27*left*left*(lin-tot*left),4)
        else:peak=up(lin**3,tot**2)
        best=max(best,peak)
    if remain<0:raise ValueError('lost cubic mass negative')
    return min(cubic,best+remain)

def mid_tail(c,weights,rows=None):
    if rows is None:rows=list(schedule(c))
    mean,cubic,Y,finite=middle_law(c,weights,rows)
    pairs=sorted(Y.items())
    vals=[v for v,_ in pairs]
    cdf=[0]
    et=[0]
    for y,w in pairs:
        cdf.append(cdf[-1]+w)
        et.append(et[-1]+y*w)
    z=[[S]+[0]*15,[0]*16]
    v_up=S
    mid=0
    fac3=S
    for p,a,b in rows:
        if p<=c["P_R"]:continue
        x=a*(p-1)
        subtotal=0
        for j in range(2):
            for i,prob in enumerate(z[j]):
                if not prob:continue
                vb=(1+2*j)*b<<i
                k=bisect_right(vals,x//vb)
                subtotal+=prob*(vb*et[k]+x*(cdf[-1]-cdf[k]))
        mid+=up(v_up*b*mean-subtotal,(b-a)*(p-1)*S)
        v_up+=up(v_up*b,(b-a)*(p-1))
        fac3+=up(fac3*b*(7*p*p-2*p+1),(b-a)*(p-1)**3)
        den=(b-a)*p**3
        u1=den-b*p*p;u2=b*p*(p-1);u3=b*(p-1)
        for j in (1,0):
            row=z[j]
            for i in reversed(range(16)):
                row[i]=(u1*row[i]+(u2*row[i-1] if i else 0)+(u3*z[0][i] if j else 0))//den
    end=defaultdict(int)
    for j in range(2):
        for i,prob in enumerate(z[j]):
            v=(1+2*j)<<i
            for y,w in pairs:
                count=prob*w//S
                if count:end[v*y]+=count
    cubic=up(cubic*fac3,S)
    local=envelope(cubic,sorted(end.items()))
    delta=F(c["delta_tail_num"],c["delta_tail_den"])
    coeff=1/(1-delta)
    # Elementary Chebyshev estimate in the proof gives p_j - 1 > 13j.
    tail=4*coeff*F(local,S)/(27*delta**2*169*(26-F(7001,1000)*coeff)*c["pi_P1"]**2)
    return F(finite,S),F(mid,S),tail

