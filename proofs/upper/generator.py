"""Generate fractional packings for the mod-4 obstruction. Only audit.py certifies them."""
from fractions import Fraction
from math import prod


ODD = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
SIZE = 1 << len(ODD)
FULL = SIZE - 1


def subsets(S):
    T=S
    while T:
        yield T
        T = (T-1) & S

def fourmass(K):
    if not 5 <= K <= 10**6:
        raise ValueError("threshold out of range")
    base = [Fraction(1,prod(q-1 for i,q in enumerate(ODD) if S >> i & 1))
            for S in range(SIZE)]
    w, a, b, c = [base.copy() for _ in range(4)]
    for d in range(1,K):
        n = d
        while n % 2 == 0:
            n //= 2
        S = 0
        for i,q in enumerate(ODD):
            if n % q == 0:
                S |= 1 << i
                while n % q == 0:
                    n //= q
        if n == 1:
            if d % 2: w[S] -= Fraction(1,d)
            elif d % 4: a[S] -= Fraction(2,d)
            elif d % 8: b[S] -= Fraction(4,d)
            else: c[S] -= Fraction(4,d)
    if w[0] or a[0] or b[0] or min(w+a+b+c) < 0 or sum(w+a+b+c) >= 1:
        raise ArithmeticError('conditional hypotheses fail')
    return w,a,b,c



M=10**17
F=1023
def sub(U):
    yield from subsets(U)
    yield 0
def zsum(x):
    a=[-(-v*M//1) for v in x]
    for j in range(10):
        for i in range(1024):
            if i>>j&1:a[i]+=a[i^(1<<j)]
    return a
def propose(ff,K,record):
    A=540
    B=80
    w,a,b,c=fourmass(K)
    a=[v/2 for v in a]
    b=[v/4 for v in b]
    c=[v/4 for v in c]
    W,X,Y,Z=map(zsum,(w,a,b,c))
    v=[v*M//1 for v in a+b+c]
    q=[(M-W[F^(i&F)])*x//M for i,x in enumerate(v)]

    edges={}
    
    for i in range(1,1024):
        for j in sub(F^i):
            u=F^i^j
            for k in ([2048+j,1024+j,j] if j>i else [2048+j,1024+j]):
                L=3*(M-W[u])-2*X[u]-4*Y[u]-(4*Z[u] if k<2048 else 0)
                val=2*A*v[i]*v[k]*L//(3000*M*M)
                if val>0:edges[i,k]=val
    mod4={}
    for i in range(1,1024):
        for j in sub(F^i):
            u=F^i^j
            for k in ([2048+j,1024+j] if j>i else [2048+j]):
                L=3*(M-W[u])-2*X[u]-4*Y[u]-(4*Z[u] if k<2048 else 0)
                val=4*A*v[1024+i]*v[k]*L//(3000*M*M)
                if val>0:mod4[1024+i,k]=val
    # Vertex budgets are in units of 1/M. Pressure arcs are pairs (type, support).
    cap=[x*B//1000 for x in q]
    budgets=[]
    for t in sorted(range(1024),key=lambda j:(-j.bit_count(),-j)):
        vs=list(sub(F^t))
        both=[i+z for z in [0,1024,2048] for i in vs if i+z]
        budget={i:min(cap[i],ff[t]*q[i]//10**12) for i in both}
        for i in vs:
            if not i or not budget[i]:continue
            for j in sub(F^t^i):
                for k in ([2048+j,1024+j,j] if j>i else [2048+j,1024+j]):
                    if not budget[k]:continue
                    x=min(edges.get((i,k),0),budget[i],budget[k])
                    if x:
                        record(x,((i,k),),((i,t),(k,t)))
                        edges[i,k]-=x
                        cap[i]-=x;cap[k]-=x
                        budget[i]-=x;budget[k]-=x
                if not budget[i]:break
        budgets.append((t,budget))
    paths=[{} for i in q]
    for t,bud in budgets:
        for i,d in bud.items():
            if d:paths[i][t]=d
    # Longer paths use a third vertex of type C.
    avail=[0]*1024
    for h in range(2048,3072):
        if cap[h]>=2:
            for t in paths[h]:avail[t] |= 1 << (h-2048)
    for (i,j),val in edges.items():
        if not val or not cap[i] or not cap[j]:continue
        for s in paths[i]:
            if not paths[i][s]:continue
            for t in paths[j]:
                if not paths[j][t] or t==s:continue
                common=avail[s]&avail[t]
                while common:
                    h=2047+common.bit_length()
                    common^=1<<(h-2048)
                    if h==j or cap[h]<2:continue
                    d=min(val,cap[i],cap[j],cap[h]//2,paths[i][s],paths[j][t],paths[h].get(s,0),paths[h].get(t,0))
                    if d:
                        record(d,((i,j),),((i,s),(h,s),(h,t),(j,t)))
                        cap[i]-=d;cap[j]-=d;cap[h]-=2*d
                        paths[i][s]-=d;paths[j][t]-=d;paths[h][s]-=d;paths[h][t]-=d
                        val-=d
                        if not paths[h][s]: avail[s] &= ~(1<<(h-2048))
                        if not paths[h][t]: avail[t] &= ~(1<<(h-2048))
                        if cap[h]<2:
                            for y in paths[h]: avail[y] &= ~(1<<(h-2048))
                    if not val or not paths[i][s] or not paths[j][t] or not cap[i] or not cap[j]:break
                if not val or not paths[i][s] or not cap[i] or not cap[j]:break
            if not val or not cap[i] or not cap[j]:break
        edges[i,j]=val
    for (i,j),val in edges.items():
        if j>=1024 or not val:continue
        for k in sub(F^i^j):
            for h in ([2048+k,1024+k,k] if k>j else [2048+k,1024+k]):
                d=min(edges[i,j],edges.get((i,h),0),edges.get((j,h),0))
                if d:
                    record(d,((i,j),(i,h),(j,h)),())
                    edges[i,j]-=d;edges[i,h]-=d;edges[j,h]-=d
            if not edges[i,j]:break
    # Pack triples of types B,B,C. First use a common support.
    for t,bud in budgets:
        vs=[i for i in sub(F^t) if i and paths[1024+i].get(t,0) and cap[1024+i]]
        for i in vs:
            p=1024+i
            for j in sub(F^t^i):
                if not paths[p][t] or not cap[p]:break
                q=1024+j
                if j<=i or not cap[q] or not paths[q].get(t,0) or not mod4.get((p,q),0):continue
                for k in sub(F^t^i^j):
                    if not mod4[p,q] or not paths[p][t] or not paths[q][t] or not cap[p] or not cap[q]:break
                    r=2048+k
                    if not paths[r].get(t,0) or not cap[r]:continue
                    val=min(mod4[p,q],mod4.get((p,r),0),mod4.get((q,r),0),paths[p][t],paths[q][t],paths[r][t],cap[p],cap[q],cap[r])
                    if val:
                        mod4[p,q]-=val;mod4[p,r]-=val;mod4[q,r]-=val
                        for y in (p,q,r):
                            paths[y][t]-=val;cap[y]-=val
                        record(val,((p,q),(p,r),(q,r)),((p,t),(q,t),(r,t)))
    available=[sum(1<<t for t,x in path.items() if x) for path in paths]
    def spend(h,t,d):
        paths[h][t]-=d
        cap[h]-=d
        if not paths[h][t]: available[h]^=1<<t
    def bind(i,j,k,p,q,r):

        while cap[i] and cap[j]>=2 and cap[k] and mod4[p,q] and mod4[p,r] and mod4[q,r]:
            at=available[i]&available[j]
            bt=available[j]&available[k]
            if not at or not bt:break
            t=at.bit_length()-1
            u=bt.bit_length()-1
            if t==u:
                x=min(cap[i],cap[j],cap[k],paths[i][t],paths[j][t],paths[k][t],mod4[p,q],mod4[p,r],mod4[q,r])
                record(x,((p,q),(p,r),(q,r)),((i,t),(j,t),(k,t)))
                spend(i,t,x);spend(j,t,x);spend(k,t,x)
            else:
                x=min(cap[i],cap[j]//2,cap[k],paths[i][t],paths[j][t],paths[j][u],paths[k][u],mod4[p,q],mod4[p,r],mod4[q,r])
                record(x,((p,q),(p,r),(q,r)),((i,t),(j,t),(j,u),(k,u)))
                spend(i,t,x);spend(j,t,x);spend(j,u,x);spend(k,u,x)
            mod4[p,q]-=x;mod4[p,r]-=x;mod4[q,r]-=x
    for (p,q),x in mod4.items():
        if q>=2048 or not x or not cap[p] or not cap[q] or not available[p] or not available[q]:continue
        for k in sub(F^(p&F)^(q&F)):
            r=2048+k
            if not mod4[p,q] or not cap[p] or not cap[q] or not available[p] or not available[q]:break
            if not mod4.get((p,r),0) or not mod4.get((q,r),0) or not cap[r] or not available[r]:continue
            bind(p,r,q,p,q,r);bind(r,p,q,p,q,r);bind(p,q,r,p,q,r)

