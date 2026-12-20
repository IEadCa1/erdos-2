"""Small-input exact checks of the two structural reductions."""
from fractions import Fraction as F
from math import prod
from itertools import product
from random import Random


def check(flag):
    if not flag:raise ArithmeticError("failed structural identity")


def lists(n):
    return [i for i in range(1,n+1) if n%i==0]


def boxes():
    rng=Random(602)
    # Truncated geometric laws. Their upper endpoint holds the whole tail.
    bases=(2,3,5)
    def law(p,depth):
        return [(p**e, F(p-1,p**(e+1))) for e in range(depth)]+[(p**depth,F(1,p**depth))]
    pop=[]
    for sample in product(*(law(p,2) for p in bases)):
        y=prod(k for k,_ in sample)
        pop.append((y,lists(y),prod(v for _,v in sample),
                    1+sum(y%p==0 for p in bases)))
    mu=sum(prob*len(ds) for y,ds,prob,w in pop)
    universe=lists(2**2*3**2*5**2)
    for _ in range(120):
        k=rng.randrange(15,250)
        groups=[7,11,13,17,19,23]
        rng.shuffle(groups)
        coeff=[rng.randrange(1,8) for m in groups]
        shapes=[]
        for m in groups:
            roots=rng.sample(universe,rng.randrange(1,7))
            shapes.append(set(d for d in universe if any(t%d==0 for t in roots)))
        tax=rng.randrange(0,14)
        def val(v):return max(0,v-tax)**2
        marginal=[F(0)]*len(groups)
        real=F(0)
        for n,ds,prob,w in pop:
            part=full=0
            for i,m in enumerate(groups):
                old=full
                full+=coeff[i]*sum(d*m>=k for d in ds)
                part+=coeff[i]*sum(d*m>=k and d in shapes[i] for d in ds)
                marginal[i]+=prob*w*(val(full)-val(old))
            real+=prob*w*val(part)
        bound=sum(x*sum(F(1,d) for d in shape)/mu for x,shape in zip(marginal,shapes))
        check(real<=bound)
    print("120 weighted divisor-ideal tests passed")


def degree_test():
    prev=(37,41,43,47)
    def D(n,k):return sum(x<=k for x in lists(n))
    num=0
    for p in (53,89,127,277):
        k=10000//p
        for e in product(range(3),repeat=len(prev)):
            l=sum(v>0 for v in e);j=sum(v==2 for v in e)
            rough=[(prod(q**v for q,v in zip(prev,f)),sum(f))
                   for f in product(*(range(v+1)for v in e))]
            for n in (1,2,6,30,90,196,256,720):
                small=lists(n)
                t=len(small)
                true=sum(p**(3-i)*sum(a*b*p**i>=10001 for a in small
                         for b,u in rough if u+i<=3) for i in (1,2,3))
                z=t*((1+l+l*(l-1)//2+j)*p*p+(1+l)*p+1)
                price=D(n,k)*p*p+D(n,k//p)*p
                cross=[D(n,k//q)*p*p for q,v in zip(prev,e) if v]
                check(true==z-price-sum(cross))
                for alpha in (F(1,7),F(1,4),F(3,8),F(1,2)):
                    s=alpha*p**3
                    initial=max(0,z-price-s)
                    actual=max(0,true-s)
                    cheapest=max(0,t*(2*p*p+2*p+1)-price-s)
                    check(initial-actual>=sum(min(x,cheapest) for x in cross))
                num+=1
    print(num,"degree-three profiles with repeated prime factors checked")


if __name__=="__main__":
    boxes()
    degree_test()
