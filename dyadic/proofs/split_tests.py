"""Exhaustive local checks for the nonlinear binary-branch inequalities."""
from fractions import Fraction as F
from itertools import product
from base import require


def example(depths,labels,D):
    n=1<<D
    actual=[sum((x-b)%(1<<e)==0 for e,b in zip(depths,labels) if b>=0)
            for x in range(n)]
    nested=[sum(x%(1<<e)==0 for e in depths)for x in range(n)]
    active=[sum(x%(1<<e)==0 for e,b in zip(depths,labels)if b>=0)for x in range(n)]
    # Twice the integer threshold, in half-unit steps.
    for a in range(1,2*len(depths)+1):
        hinge=lambda x:max(0,2*x-a)
        full=sum(map(hinge,nested))
        observed=sum(map(hinge,actual))
        u=sum(2*x>a for x in actual)
        require(observed<=full,'nesting')
        first=0
        for j in range(D+1):
            q=sum(e<=j for e in depths)
            counts=[sum(e<=j and b>=0 and b%2==v for e,b in zip(depths,labels))for v in (0,1)]
            scale=n//(1<<(j+1))if j<D else 1
            if j>0:first+=scale*min(a,max(0,2*q-a),2*(q-max(counts)))
            best=max(sum(e<=j and b>=0 and (x-b)%(1<<e)==0
                         for e,b in zip(depths,labels))for x in range(n))
            missed=q-best
            prefix=sum((n>>(i+1))*hinge(sum(e<=i for e in depths))for i in range(j))
            line=prefix+(n>>j)*(2*q-a)+u*(a-2*q+2*missed)
            require(full-observed>=line,'word line')
        require(full-observed>=first,'parity lower bound')
        defect=0
        for t in range(1,D+1):
            for parent in range(1<<(t-1)):
                base=sum(b>=0 and e<t and (parent-b)%(1<<e)==0 for e,b in zip(depths,labels))
                for j in range(t,D+1):
                    scale=n//(1<<(j+1))if j<D else 1
                    p,q=[sum(t<=e<=j and b>=0 and b%(1<<t)==parent+v*(1<<(t-1))
                             for e,b in zip(depths,labels))for v in (0,1)]
                    step=hinge(base)+hinge(base+p+q)-hinge(base+p)-hinge(base+q)
                    require(step>=0,'negative defect')
                    defect+=scale*step
        require(sum(map(hinge,active))-observed==defect,'all levels')
    return 2*len(depths)


if __name__=='__main__':
    count=0
    for levels in [(1,2,3),(1,1,2,3),(1,2,3,4)]:
        for labels in product(*(range(-1,1<<e)for e in levels)):
            count+=example(levels,labels,max(levels))
    print(count,'integer cases passed, including missing rows')

