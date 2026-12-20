"""Exact small-stage solver for the affine marked-load comparison.

A history is (mass, total_load, B, V0, marked_loads). The last field is a
tuple of contributions from disjoint classes of rows. They can be selected
fractionally. Inputs must be integers or fractions. The solver enumerates
vertices and is intended for small instances. A primal-dual pair can be
checked by 'value' and 'lower' without vertex enumeration.
"""
from fractions import Fraction as Q
from itertools import combinations,product


def require(b):
    if not b:raise ArithmeticError("invalid marked-load input or witness")


def dimension(p,histories):
    require(isinstance(p,int) and p>=2 and histories)
    n=len(histories[0][-1])
    for mass,a,b,v,z in histories:
        require(len(z)==n and sum(z)<=a)
        require(all(isinstance(x,(int,Q)) and x>=0 for x in [mass,a,b,v,*z]))
    return 1+n


def lines(p,a,b,v):
    """Pairs (intercept,slope) for the maximum at one history."""
    base=[(Q(1),a+b-1)]
    if a+b<1:
        base.append((Q(b,1-a),Q(0)))
    extra=[(v,Q(0))]
    if v>0:extra.append((Q(0),Q(v,p)))
    return [(i+j,s+t) for i,s in base for j,t in extra]


def value(p,histories,policy):
    require(dimension(p,histories)==len(policy))
    require(all(isinstance(x,(int,Q)) for x in policy))
    q,*coeff=policy
    require(1<=q<=p and all(0<=k<=2*q-1 for k in coeff))
    total=Q(0)
    for mass,a,b,v,z in histories:
        c=q+sum(x*k for x,k in zip(z,coeff))
        total+=mass*max(i+s*c for i,s in lines(p,a,b,v))
    return total


def lower(p,histories,mixtures):
    """Check a dual certificate. Mixture entries correspond to 'lines'."""
    n=dimension(p,histories)
    require(len(mixtures)==len(histories))
    const=Q(0)
    g=[Q(0)]*n
    for (mass,a,b,v,z),mix in zip(histories,mixtures):
        pieces=lines(p,a,b,v)
        require(len(mix)==len(pieces) and sum(mix)==1)
        for weight,(i,s) in zip(mix,pieces):
            require(isinstance(weight,(int,Q)) and weight>=0)
            const+=mass*weight*i
            for j,t in enumerate([1,*z]):g[j]+=mass*weight*s*t
    neg=sum(min(0,x) for x in g[1:])
    return const+min(q*g[0]+(2*q-1)*neg for q in (1,p))


def solve_linear(rows):
    n=len(rows)
    a=[list(map(Q,row)) for row in rows]
    for j in range(n):
        k=next((i for i in range(j,n) if a[i][j]),None)
        if k is None:return None
        a[k],a[j]=a[j],a[k]
        p=a[j][j]
        a[j]=[x/p for x in a[j]]
        for i in range(n):
            if i==j:continue
            b=a[i][j]
            if b:a[i]=[x-b*y for x,y in zip(a[i],a[j])]
    return tuple(row[-1] for row in a)


def small_optimum(p,histories):
    """Exact minimizer by cutting the bounded policy polytope into cells."""
    n=dimension(p,histories)
    planes={(1,)+(0,)*(n-1)+(t,) for t in (1,p)}
    for i in range(1,n):
        eq=[0]*n
        eq[i]=1
        planes.add((*eq,0))
        eq[0]=-2
        planes.add((*eq,-1))
    for mass,a,b,v,z in histories:
        if a+b<1:planes.add((1,*z,Q(1,1-a)))
        if v:planes.add((1,*z,p))
    best=None
    for system in combinations(sorted(planes),n):
        point=solve_linear(system)
        if point is None:continue
        q=point[0]
        if 1<=q<=p and all(0<=w<=2*q-1 for w in point[1:]):
            trial=(value(p,histories,point),point)
            if best is None or trial<best:best=trial
    require(best is not None)
    return best


def example(p,n,m):
    b,h=Q(n,p),Q(m,p)
    t=((h+b-1)+(h-1)/(1+2*b))/(2*(1-b))
    histories=[]
    dual=[]
    for x,y in product((0,b),(0,h)):
        hist=(Q(1 if y else 2,6),x+y,0,0,(x,y))
        histories.append(hist)
        if y:dual.append([1])
        elif x:dual.append([t,1-t])
        else:dual.append([0,1])
    r=1/(1-b)
    q=(r+b)/(1+2*b)
    policy=(q,2*q-1,0)
    result=value(p,histories,policy)
    exact,point=small_optimum(p,histories)
    require(result==lower(p,histories,dual)==exact)
    print("Prime",p,"LP optimum",result,"base",q,"coefficients",policy[1:])
    return result


def run():
    joint=example(37,13,43)+example(41,14,48)
    require(joint==Q(939848363,949593456)<1)
    print("Combined affine price",joint,"primal, dual and vertex calculation agree")
    # Check the affine formula including the positivity correction.
    n=0
    for a,b,v,u in product(
            (0,Q(1,5),Q(1,2),Q(9,10),1,2),
            (0,Q(1,5),Q(1,2),1,2),
            (0,Q(1,3),1),
            (1,Q(4,3),Q(7,4),2,3,5)):
        old=max(0,1+u*(a-1))+Q(b)/(1-min(a,1-1/Q(u)))
        joint=max(old,1+u*(a+b-1))+max(1,Q(u,3))*v
        require(joint==max(i+s*u for i,s in lines(3,a,b,v)))
        n+=1
    print(n,"two-branch comparisons checked against the LP formula")


if __name__=="__main__":
    run()

