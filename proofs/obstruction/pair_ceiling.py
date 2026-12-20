"""Exact rational ceiling on the pair/first-digit corrections in Note 01.
The only input is the transcript of joint.cpp compiled with -DANY_ORDER.
To recompute the theorem run the C++ program first, without editing its output.
"""
from fractions import Fraction as F
from math import prod
import re
import sys

P = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
FULL = 2047
K = 10001


def check(b):
    if not b:
        raise ArithmeticError("failed check")


def weights():
    w = [prod(F(1,p-1) for j,p in enumerate(P) if t>>j&1)
         for t in range(FULL+1)]
    for n in range(1,K):
        v=n
        t=0
        for j,p in enumerate(P):
            while v%p==0:
                v//=p
                t|=1<<j
        if v==1:
            w[t]-=F(1,n)
    check(min(w)>=0 and w[0]==0)
    return w


def exact_q(w):
    Q=[F(1)]*(FULL+1)
    for s in range(1,FULL+1):
        bit=1<<(s.bit_length()-1)
        t=s-bit
        Q[s]=Q[t]
        while True:
            Q[s]-=w[t+bit]*Q[s^bit^t]
            if not t:
                break
            t=(t-1)&(s^bit)
    check(min(Q)>0)
    return Q[-1]


def ceilings(w):
    for j,p in enumerate(P):
        bit=1<<j
        Z=[w[t] if bit&t else F(0) for t in range(FULL+1)]
        for i in range(11):
            if i!=j:
                for t in range(FULL+1):
                    if t>>i&1:
                        Z[t]+=Z[t^(1<<i)]
        h=F(p,2*(p-1))*sum(w[t]*Z[(FULL^t)|bit] for t in range(FULL+1) if t&bit)
        print("Prime",p,"ceiling <=",-(-h*10**15//1),"x 10^-15")
        yield h


if __name__=='__main__':
    data=sys.stdin.read()
    values=re.findall(r"uniform lower numerator = (\d+)",data)
    check(values==["944130537616765102"] and 'PASS:' in data)
    J=F(int(values[0]),1<<60)
    w=weights()
    Q=exact_q(w)
    L=max(ceilings(w))
    check(Q>F(81249,100000) and L<F(51406,10000000))
    gap=J*(1-L/Q)-Q
    print("Gap >",gap*10**12//1,"x 10^-12")
    check(gap>F(1227,1000000))
