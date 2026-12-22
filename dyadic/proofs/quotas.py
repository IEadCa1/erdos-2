"""Dyadic transversals, a conditional structure theorem at 10001."""
from fractions import Fraction as F
from roots import root_mass,O
from scalar import c,schedule
from base import require,fmt
from math import factorial,prod

def quotas(K,Q,M,v,tail,gap):
    require(K==10001 and len(v)>=7,"transversal parameters")
    primes=[]
    S=10**15
    L=0
    for p,a,b in schedule(c):
        if p>239999:break
        require(2*a<b,"factor above two")
        primes.append((p,F(b,b-a)))
        L+=-(-b*S//((b-a)*(p-1)))
    L=F(L,S)
    require(len(primes)==21210 and L<2,'Euler factor sum')
    # Omit all terms with ten or more distinct primes above 31.
    high=prod(F(r,r-1)for r in O)*L**10/factorial(10)/(1-L/11)
    require(gap>0,'nonnegative assumed slack')
    far=(1+gap/(F(843,1000)*Q[-1]))*tail
    print('Dyadic transversals at 10001, at most nine distinct primes above 31')
    print('L upper',fmt(L),'large-support charge before binary factor',fmt(high),'tail',fmt(far))
    weights=Q[::2][::-1]
    mass=root_mass(K,6)
    budget=[0]+[z+sum(b*r for b,r in zip(weights,mass[t]))for t,z in enumerate(v[1:7],1)]
    for e in range(1,7):print('level',e,'v upper',fmt(v[e]),'total upper',fmt(budget[e]))
    out={}
    for d in range(1,7):
        # Universal per-row price at depth d or deeper, all prime powers allowed.
        q=1<<d
        cap=max(F(1,K),F(8,q*37**3))
        cap=max(cap,max(x/max(K,q*p)for p,x in primes))
        small=[(p,x)for p,x in primes if p<1000]
        cap=max(cap,F(4,q*37*1000))
        cap=max(cap,max(x*y/max(K,q*p*r)for p,x in small for r,y in small if p<r))
        for j in range(d):
            a=1<<j
            val=F(a,q)*(Q[-2]-M-sum(budget[e]*(1<<max(0,e-j))for e in range(1,d)))
            val-=far+F(2,q)*high
            if val<=0:continue
            cnt=-(-val//cap)
            leaf=-(-cnt//a)
            out[d,j]=leaf
            distinct_odd=int(val/(2*cap*a))
            print('d',d,'j',j,'net lower',fmt(val,False),'price upper',fmt(cap),
                  'sum of minima >=',cnt,'per lift >=',leaf,'disjoint odd parts per lift >=',distinct_odd)
    for ij,bound in [((1,0),2409),((2,0),457),((2,1),849),((3,1),100),((3,2),270),
                     ((4,2),15),((4,3),79),((5,4),20),((6,5),4)]:
        require(out.get(ij,0)>=bound,'transversal certificate')
    return out
