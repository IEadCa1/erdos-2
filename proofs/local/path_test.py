"""Finite CRT checks of the signed error and the stopping argument."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from random import Random
from counterexample import opt,check

P=(3,5,7)


def project(rows,digit):
    # -2 denotes the all-hit nested branch. -1 denotes a miss.
    return tuple(row[1:] for row in rows if
                 any(u!=-1 for u in row[1:]) and
                 (digit==-2 or row[0]==-1 or row[0]==digit))


@lru_cache(None)
def price(j,rows):
    if j==len(P):
        check(not rows)
        return F(0)
    p=P[j]
    a=F(len(pure(rows)),p)
    v0=price(j+1,project(rows,-1))
    v1=price(j+1,project(rows,-2))
    check(v1>=v0)
    return v0+opt(a,(v1-v0)/p)


def pure(rows):
    return [s[0] for s in rows if all(x==-1 for x in s[1:])]


def check_cover(rows):
    for point in product(*(range(p) for p in P)):
        check(any(all(x==-1 or x==y for x,y in zip(row,point)) for row in rows))
    root=price(0,rows)
    signed=F(0)
    losses=F(0)
    for j,p in enumerate(P):
        u=price(j,rows)
        if u>=1:break
        v=price(j+1,project(rows,-1))
        b=(price(j+1,project(rows,-2))-v)/p
        blocked=pure(rows)
        a=F(len(blocked),p)
        alpha=F(len(set(blocked)),p)
        check(alpha<=a<1)
        kids=[project(rows,r) for r in range(p)]
        values=[price(j+1,z) for z in kids]
        good=[r for r in range(p) if r not in blocked]
        left=sum(min(1,values[r])-v for r in good)/p
        raw=sum(values)/p-v-b
        # Use rational sums even if every clipped term vanishes.
        occupied=sum((values[r]-v for r in set(blocked)),F(0))/p
        clipped=sum((max(0,values[r]-1) for r in good),F(0))/p
        check(left-b==raw-occupied-clipped)
        err=left/(1-alpha)-opt(a,b)
        check(err<=2*max(0,left-b))
        signed+=err
        losses+=2*max(0,left-b)
        selected=min(good,key=lambda r:min(1,values[r]))
        check(min(1,values[selected])-u<=err)
        rows=kids[selected]
    check(1<=root+signed<=root+losses)
    return root<1


if __name__=='__main__':
    rng=Random(905)
    number=0
    for _ in range(50):
        # Partition the final axis. Each digit is assigned to a whole
        # cylinder or partitioned further along a random earlier axis.
        rows=[]
        for d in range(7):
            coords=rng.randrange(4)
            for x in (range(3) if coords&1 else [-1]):
                for y in (range(5) if coords&2 else [-1]):
                    rows.append((x,y,d))
        for j in range(rng.randrange(4)):
            rows.append((rng.randrange(3),rng.randrange(5),-1))
        number+=check_cover(tuple(rows))
    check(number>0)
    print("50 complete CRT projections passed the signed path test;",
          number,"start below 1")
