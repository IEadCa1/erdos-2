"""Small exact tests of the analytic ingredients. Run with Python 3.10+."""
from fractions import Fraction as F
from itertools import product,permutations
from functools import lru_cache
from random import Random
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
from base import require
from replay import build

def path_tests():
    count=0
    for d in range(2,5):
        last=1<<(d-1)
        levels=[min(d,2+((i&-i).bit_length()-1)) if i else d for i in range(last+1)]
        contacts=[(0,last,d)]
        for t in range(2,d+1):
            step=1<<(t-2)
            contacts.extend((i,i+step,t)for i in range(0,last,step))
        for row in product(*(range(0,1<<v,2)for v in levels)):
            require(any((row[i]-row[j])%(1<<t)==0 for i,j,t in contacts),"uncovered path")
            count+=1
    cases=0
    for m in range(3,10):
        for row in product((-1,0,1),repeat=m):
            bad=sum(a!=b or a==-1 for a,b in zip(row,row[1:]+row[:1]))
            require(bad>=2 or (len(set(row))==1 and row[0]>=0),"cycle")
            cases+=1
    print("Direct enumeration",count,"common-parity assignments and",cases,"cycles")

def crt(trials=48):
    rng=Random(960370)
    primes=(3,5)
    size=2**4*15
    space=range(size)
    allset=(1<<size)-1
    base=[1,3,5,15]
    mass=lambda a:F(a.bit_count(),size)
    @lru_cache(None)
    def coset(m,b):return sum(1<<x for x in range(b,size,m))
    @lru_cache(None)
    def prefix(d,b):return coset(1<<d,b)
    # Each row is (binary depth, odd support). Allow unused rows.
    odd=[(0,2),(0,3)]
    even=[(d,s)for d in range(1,5)for s in (1,2,3)]+[(4,0)]
    mod=lambda r:base[r[1]]<<r[0]
    Q=[F(1),F(1),F(4,5),1-F(1,5)-F(1,15)]
    q={r:Q[3^r[1]]/mod(r)for r in even}
    full=Q[3]-sum(q.values())
    require(full>0,'small comparison')
    qP=[Q[j]-sum(Q[j^r[1]]/mod(r)for r in even if not (r[1]&~j))for j in range(4)]
    require(full==qP[3] and min(qP)>0,'recurrence')
    checks=0
    for t in range(trials):
        res={r:rng.randrange(mod(r))for r in odd+even}
        actual={r:coset(mod(r),res[r]) if rng.randrange(6) else 0 for r in odd+even}
        R=[];P=[]
        for j in range(4):
            v=allset
            for r in odd:
                if not (r[1]&~j):v&=~actual[r]
            R.append(v)
            for r in even:
                if not (r[1]&~j):v&=~actual[r]
            P.append(v)
        lam=Q[3]/mass(R[3])
        h=lam*mass(P[3])-full
        require(h>=0 and all(lam*mass(R[j])<=Q[j]for j in range(4)),'initial ratios')
        x={}
        alive=R[3]
        for d in range(1,5):
            current=[r for r in even if r[0]==d]
            for i in current:
                a=0
                for order in permutations(current):
                    cell=alive&actual[i]
                    for p in order:
                        if p==i:break
                        cell&=~actual[p]
                    a+=cell.bit_count()
                x[i]=lam*F(a,size*(24 if d==4 else 6))
            for i in current:alive&=~actual[i]
        require(alive==P[3] and sum(q[i]-x[i]for i in even)==h,'first-hit partition')
        agree=lambda a,b,d:(a-b)%(1<<d)==0
        for j in even:
            lhs=q[j]-x[j]
            rhs=sum(x[i]*(1<<i[0])/mod(j)/(2 if i[0]==j[0]else 1)
                    for i in even if i!=j and not i[1]&j[1] and i[0]<=j[0]
                    and agree(res[i],res[j],i[0]))
            require(lhs>=rhs,'tie-averaged capacity')
        # Arbitrary labelled future columns. Phi(x)=(x-6)_+^2 is increasing dcx.
        cols=sorted((rng.randrange(5),rng.randrange(4),rng.randrange(16),
                     rng.randrange(15),rng.randrange(1,4))for _ in range(21))
        fun=lambda u:max(u-6,0)**2
        loads=[0]*size
        for e,s,b,c,v in cols:
            for n in space:
                if agree(n,b,e)and (n-c)%base[s]==0:loads[n]+=v
        @lru_cache(None)
        def value(T):return fun(sum(v for e,s,b,c,v in cols if e==0 and not s&~T))
        beta=[value(0),F(4,15)*(value(1)-value(0)),F(1,5)*(value(2)-value(0)),F(1,15)*(value(3)-value(2))]
        mu=[F(8,15),F(4,15),F(2,15),F(1,15)]
        require(sum(b for b in beta)==sum(mu[j]*value(j)for j in range(4)),'odd coefficients')
        for d in range(5):
            for z in range(1<<d):
                B=prefix(d,z);Y=F(0);charge=F(0)
                Z=lam*sum(beta[j]*mass(P[3^j]&B)for j in range(4))
                X=sum(x[i]*F(1,1<<max(0,d-i[0]))for i in even if agree(res[i],z,min(d,i[0])))
                require(lam*mass(P[3]&B)==Q[3]/(1<<d)-X,'dyadic first-hit measure')
                for T in range(4):
                    u=0
                    for e,s,b,c,v in cols:
                        if s&~T:continue
                        m=mu[T]*(fun(u+v)-fun(u));u+=v
                        if not e:continue
                        Y+=m*Q[3^T]*mass(B&prefix(e,b%(1<<e)))
                        for i in even:
                            if i[1]&T:continue
                            J=B&prefix(e,b%(1<<e))&prefix(i[0],res[i]%(1<<i[0]))
                            charge+=m*x[i]*(1<<i[0])*mass(J)
                actual_cost=lam*F(sum(fun(loads[n])for n in space if (P[3]&B)>>n&1),size)
                require(actual_cost<=Z+Y-charge,'restricted hybrid')
                checks+=1
    print('CRT checks',checks,'dyadic cylinders over',trials,'label systems')

def arithmetic():
    with TemporaryDirectory(prefix='psd-controls-')as td:
        root=Path(td)
        # Zero demand, one edge. Swapping between the two diagonals
        # gives exact eigenvalues m+/-w in the input units.
        for src in ('sparse','psd'):
            exe=build(root,src,src+'.cpp')
            f=root/'test.txt'
            for m,positive in [(1000000,True),(200000,False)]:
                f.write_text('2 1 4\n%d %d\n0 0\n0 1 500000\n'%(m,m),encoding='ascii')
                p=subprocess.run([str(exe),str(f)],cwd=root,capture_output=True)
                require((p.returncode==0)==positive,'Schur control')
    print('Two positive and two negative matrix controls passed')

if __name__=='__main__':
    path_tests()
    crt()
    arithmetic()

