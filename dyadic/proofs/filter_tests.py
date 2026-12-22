"""Exact tests of the divisibility filter and the finite prefix repair."""
from itertools import product
from math import prod
from fractions import Fraction as F
from base import require

def boxes():
    P=(2,3,5,7)
    total=0
    for exp in product(range(4),range(3),range(2),range(2)):
        divs=sorted(prod(q**a for a,q in zip(es,P))
                    for es in product(*(range(e+1)for e in exp)))
        for t in divs[1:]:
            for r in P:
                if t%r:continue
                v=t
                while not v%r:v//=r
                d=t//v
                den=sum(m%d==0 for m in divs)
                num=sum(m%t==0 for m in divs)
                x=y=0
                # Every upper size threshold for the subject divisor set.
                for m in reversed(divs):
                    x+=int(m%t==0)
                    y+=int(m%d==0)
                    require(x*den>=y*num,"monotone conditional probability")
                    total+=1
    print('Divisibility inequalities checked',total)

def labels():
    H=11
    count=0
    for k in (5,6):
        for word in range(1<<k):
            for b in range(1<<H):
                lower=[j for j in range(1,k+1)if (b-word)%(1<<j)==0]
                upper=[j for j in range(k+1,H+1)if (b-word)%(1<<j)==1<<(j-1)]
                if b==word:
                    require(len(lower)==k and not upper and b<64,'finite guard')
                elif (b-word)%(1<<k)==0:
                    require(len(lower)==k and len(upper)==1,'single additional hit')
                else:
                    require(not upper and len(lower)<k and lower==list(range(1,len(lower)+1)),'prefix')
                count+=1
    print('Finite binary labels checked',count)
    exponents=[9+37*r+i for r in range(64)for i in range(37)]
    require(len(set(exponents))==2368 and max(exponents)==2376,"guard partition")

def projection_weights():
    # The second-moment identity for a pair of independently sampled units.
    for m,n in product((3,5,7,9,15,21,35,45),repeat=2):
        from math import gcd
        units=lambda x:[r for r in range(x)if gcd(r,x)==1]
        a,b=units(m),units(n)
        common=gcd(m,n)
        p=F(sum((x-y)%common==0 for x in a for y in b)*common,m*n*len(a)*len(b))
        r=F(1,m*n)*prod(F(q,q-1)for q in (3,5,7)if not common%q)
        require(p==r,'unit intersection')
    print('Unit intersections checked',64)

if __name__=='__main__':
    boxes()
    labels()
    projection_weights()
