"""Exact finite linear prices for a sum of weighted positive parts.

Rows are possible moduli. A history is (demand threshold, row values).
Both its threshold and its row values include the history weight.
Pass nonnegative int or Fraction inputs. No third-party libraries required.
This small-network solver is independent of the large cofactor certificate.
"""
from collections import deque
from fractions import Fraction as F
from itertools import product,permutations
from random import Random


def check(b):
    if not b:raise ArithmeticError("finite pricing identity")


def cost(histories,selected):
    return sum(max(0,sum(amounts[i] for i in selected)-threshold)
               for threshold,amounts in histories)


def certificate(prices,histories):
    """Return full value, max flow, a maximizing subset and a flow matrix.

    The full value minus the flow equals max over subsets of
    (cost(histories, subset) - sum of their prices).
    The returned matrix has one row per modulus and one column per history.
    """
    m=len(prices)
    n=len(histories)
    def valid(x):return isinstance(x,(int,F)) and x>=0
    if not all(valid(z) for z in prices):raise ValueError("price")
    for t,row in histories:
        if not valid(t) or len(row)!=m or not all(valid(z) for z in row):
            raise ValueError("threshold, dimensions or weight")
    start=m+n
    end=start+1
    edges=[{} for _ in range(end+1)]
    def insert(i,j,k):
        edges[i][j]=k
        edges[j][i]=0
    for i,x in enumerate(prices):insert(start,i,x)
    full=0
    for h,(t,values) in enumerate(histories):
        cap=max(0,sum(values)-t)
        insert(m+h,end,cap)
        full+=cap
        for i,x in enumerate(values):
            if x:insert(i,m+h,x)
    total=0
    while True:
        parent={start:start}
        queue=deque([start])
        while queue and end not in parent:
            i=queue.popleft()
            for j,x in edges[i].items():
                if x>0 and j not in parent:
                    parent[j]=i
                    queue.append(j)
        if end not in parent:break
        x=end
        path=[]
        while x!=start:
            u=parent[x]
            path.append((u,x))
            x=u
        flow=min(edges[u][v] for u,v in path)
        total+=flow
        for u,v in path:
            edges[u][v]-=flow
            edges[v][u]+=flow
    selected=tuple(i for i in range(m) if i not in parent)
    paid=[[edges[m+h].get(i,0) for h in range(n)] for i in range(m)]
    check(sum(sum(row) for row in paid)==total)
    check(all(sum(row)<=p for row,p in zip(paid,prices)))
    for h,(t,v) in enumerate(histories):
        check(all(0<=paid[i][h]<=v[i] for i in range(m)))
        check(sum(row[h] for row in paid)<=max(0,sum(v)-t))
    check(full-total==cost(histories,selected)-sum(prices[i] for i in selected))
    return full,total,selected,paid


def marginal(cost_function,order):
    """Cost function on tuples of row indices. Return marginal row prices."""
    current=()
    old=cost_function(current)
    if old!=0:raise ValueError("expected zero cost at the empty set")
    values=[0]*len(order)
    if sorted(order)!=list(range(len(order))):raise ValueError("permutation")
    for i in order:
        current=current+(i,)
        value=cost_function(current)
        values[i]=value-old
        old=value
    return values


def layered(cost_function,x):
    """Integral of the set cost on threshold sets of fractional coordinates."""
    if any(not isinstance(z,(F,int)) or z<0 or z>1 for z in x):
        raise ValueError("fractions in [0,1]")
    order=sorted(range(len(x)),key=lambda i:-x[i])
    weights=marginal(cost_function,order)
    return sum(v*w for v,w in zip(x,weights))


def self_test():
    rng=Random(9004)
    for _ in range(128):
        m=rng.randrange(1,9)
        n=rng.randrange(1,9)
        prices=[F(rng.randrange(0,18),7) for i in range(m)]
        histories=[]
        for j in range(n):
            hist=[F(rng.randrange(1,7),9) if rng.randrange(2) else F(0)
                  for i in range(m)]
            histories.append((F(rng.randrange(0,11),10),hist))
        full,total,chosen,matrix=certificate(prices,histories)
        best=F(0)
        for b in product(range(2),repeat=m):
            z=[i for i in range(m) if b[i]]
            best=max(best,cost(histories,z)-sum(prices[i] for i in z))
        check(full-total==best)
    print("128 max-flow prices verified by enumerating all row subsets")
    for _ in range(40):
        m=5
        # Supermodular test using nested positive parts and squared increments.
        v=[rng.randrange(1,20) for _ in range(m)]
        z=[rng.randrange(1,20) for _ in range(m)]
        def joint(A):
            outer=max(sum(v[i] for i in A)-10,0)
            inner=max(sum(z[i] for i in A)-18,0)
            return max(outer+inner**2-13,0)
        x=[F(rng.randrange(0,9),8) for _ in range(m)]
        truth=sum(F(joint(tuple(i for i in range(m) if 8*x[i]>=h)),8)
                  for h in range(1,9))
        check(layered(joint,x)==truth)
        check(min(sum(a*b for a,b in zip(x,marginal(joint,order)))
                  for order in permutations(range(m)))==truth)
    print("40 exact threshold decompositions, each compared to all 120 orders")
    # Neither deterministic insertion order attains the mixed optimum here.
    two=lambda A:int(len(A)==2)
    check(layered(two,[F(1,2),F(1,2)])==F(1,2))
    check([marginal(two,order) for order in ((0,1),(1,0))]==[[0,1],[1,0]])
    # The two sides of a cut can both be nonempty.
    prices=[3,2,4]
    histories=[(4,[5,5,0]),(3,[0,2,3])]
    full,total,chosen,paid=certificate(prices,histories)
    print("Example full",full,"flow",total,"best subset",chosen,"paid",paid)


if __name__=="__main__":
    self_test()
