"""Exact branch tests in EXTENSIONS.md, using low bits in numerical order."""
from fractions import Fraction as F
from itertools import product, permutations
from base import require


def read(x):
    if not isinstance(x,(int,F,str)):
        raise ValueError("use integer, Fraction or rational string")
    q=F(x)
    if q<0: raise ValueError("nonnegative data required")
    return q


def level(caps,budget,nu):
    """Return the support function and one maximizing allocation."""
    caps=list(map(read,caps))
    budget=read(budget)
    nu=list(map(read,nu))
    if len(nu)!=len(caps):raise ValueError("node array")
    order=sorted(range(len(caps)),key=nu.__getitem__,reverse=True)
    take=[F(0)]*len(caps)
    for s in order:
        take[s]=min(caps[s],budget)
        budget-=take[s]
        if not budget:break
    return sum(x*v for x,v in zip(take,nu)),take


def test_bound(caps,budgets,tail,weights):
    """A cover needs Q_odd - M <= this bound for every leaf law.

    caps[e-1][r] and budgets[e-1] refer to depth e, starting at one.
    The final depth aggregates all deeper contributions. Weights are normalized.
    """
    nu=list(map(read,weights))
    D=len(caps)
    if not D or len(nu)!=1<<D or not sum(nu) or len(budgets)!=D:
        raise ValueError("tree shape or leaf weights")
    result=read(tail)*len(nu)*max(nu)
    total=sum(nu)
    for e in reversed(range(1,D+1)):
        result+=(1<<e)*level(caps[e-1],budgets[e-1],nu)[0]
        nu=[a+b for a,b in zip(nu[:1<<(e-1)],nu[1<<(e-1):])]
    return result/total


def clique_tests():
    # Up to relabeling, only an equal or a distinct endpoint pair can occur.
    for p in range(2,9):
        for x,y in [(0,0),(0,1)]:
            possible=any(x not in z and y not in z for z in permutations(range(p),p-1))
            require(possible==(x==y),"p-ary propagation")
    print("Prime-power helper checks through alphabet size eight")


def main():
    count=0
    for caps in product(range(3),repeat=3):
        for b in range(5):
            for w in product(range(3),repeat=3):
                a,_=level(caps,b,w)
                z=max(sum(x*y for x,y in zip(z,w))for z in product(*(range(k+1)for k in caps))
                      if sum(z)<=b)
                cuts={0,*w}
                h=min(t*b+sum(x*max(0,r-t)for x,r in zip(caps,w))for t in cuts)
                require(z==a==h,'support function')
                count+=1
    print('Exact single-level tests',count)
    # A visibly deficient low-bit prefix survives an adequate gross budget.
    caps=[[F(1,2),F(1,2)],[1,0,1,0]]
    budgets=[F(1,4),1]
    require(test_bound(caps,budgets,0,[1]*4)==F(5,4),'uniform bound')
    require(test_bound(caps,budgets,0,[0,1,0,1])==F(1,2),'odd obstruction')
    clique_tests()
    for d in range(1,6):
        for j in range(d):
            a=[1 if i<1<<j else 0 for i in range(1<<d)]
            for e in range(1,d):
                vals=[sum(a[i::1<<e])for i in range(1<<e)]
                require((1<<e)*max(vals)==(1<<j)*(1<<max(0,e-j)),'transversal')
    print("Low-bit ordering and transversal factors passed")


if __name__=='__main__':main()
