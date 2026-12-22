from fractions import Fraction as F
import math

from scalar import law
O=[3,5,7,11,13,17,19,23,29,31]
Z=1023
def root_mass(K,k):
    odd=[F(1,math.prod(p-1 for j,p in enumerate(O)if t>>j&1))for t in range(Z+1)]
    a=[[x/F(1<<e)for x in odd]for e in range(k+1)]+[[x/F(1<<k)for x in odd]]
    for n in range(1,K):
        e=(n&-n).bit_length()-1
        b=n>>e;m=0
        for i,p in enumerate(O):
            if b%p==0:m|=1<<i
            while b%p==0:b//=p
        if b==1:a[min(k+1,e)][m]-=F(1,n)
    if min(map(min,a))<0 or a[0][0]:raise ArithmeticError("smooth masses")
    return a
def sub(S):
    mask=S
    while S:
        yield S
        S=(S-1)&mask
    yield 0
def zs(a):
    y=a[:]
    for j in range(10):
        for m in range(Z+1):
            if m>>j&1:y[m]+=y[m^(1<<j)]
    return y
