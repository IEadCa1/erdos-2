"""An inequality for all 31-smooth divisibility filters at the cutoff 10001."""
import subprocess
from fractions import Fraction as F
from collections import defaultdict
from math import prod,factorial,lcm
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from base import fmt,require,ROOT,elementary_checks
from scalar import c,P,law,mid_tail,schedule
from parity import graph,certificate
from crosscheck import assemble
from replay import build

def screen_data(Q,W,tail,high,low):
    mu=sum(v*prod(F(2*p-1,p*(p-1)) if i>>j&1 else F(p-1,p)
                  for j,p in enumerate(P))for i,v in enumerate(W))
    gap,base,M,table=assemble(Q,W,mu,tail,high[:1025],low[:1025])
    # For every filter divisible by 2 and by either of the final two
    # initial primes, all the labels at the retained supports are unchanged.
    f=[v if i&768==0 else [0,0] for i,v in enumerate(table)]
    info=graph(10001,F(3,1000),base,M,f,screen=True)
    return gap,info

def lower_prices(tmp,info):
    diagonal=list(map(int,(ROOT/'screen.txt').read_text().split()))
    name=tmp/'screen.in'
    score=certificate(info,diagonal,name)
    exe=build(tmp,'screen','sparse.cpp')
    print(subprocess.check_output([str(exe),str(name)],cwd=tmp,text=True).strip())
    return min(F(3,1000),score)

def verify_tables(tmp,Q,W,tail,high,low,rows):
    gap,info=screen_data(Q,W,tail,high,low)
    extra=lower_prices(tmp,info)
    print('Protected binary credit lower',fmt(extra,False))
    s=int(high[0].split()[2])
    correction=defaultdict(list)
    up=[tuple(map(int,r.split()))for r in high[1025:]]
    dn=[tuple(map(int,r.split()))for r in low[1025:]]
    require(len(up)==len(dn)and len(dn)>0,"filter table")
    allowed=[]
    for t in range(2,65):
        h=t
        for p in P:
            while h%p==0:h//=p
        if h==1:allowed.append(t)
    for (t,r,u),(t1,r1,v)in zip(up,dn):
        require(t==t1 and r==r1 and r in P and not t%r and t in allowed and min(u,v)>=0,'pivot')
        correction[t].append((F(v-u,s),r))
    require(sorted(correction)==allowed,'eligible divisors')
    pr=[(p,F(b,b-a)) for p,a,b in rows if p<=239999]
    require(len(pr)==21210 and max(y for p,y in pr)<2,'schedule')
    first=[(p,x)for p,x in pr if p<1000]
    z=10**15
    L=F(sum(int(y*z/(p-1))+1 for p,y in pr),z)
    large=prod(F(q,q-1)for q in P)*L**10/factorial(10)/(1-L/11)
    require(L<2 and large<F(894,10**6),'many-prime upper')
    counts={}
    for t in allowed:
        value,r=max(correction[t])
        # All moduli counted here have at least one prime outside P.
        B=max(F(8,t*37**3),F(4,t*37*1000))
        B=max(B,max(y/max(10001,t*p)for p,y in pr))
        B=max(B,max(x*y/max(10001,t*p*q)for p,x in first for q,y in first if p<q))
        gain=extra if not t%2 and (not t%29 or not t%31) else F(0)
        target=value-gap-large/t+gain
        counts[t]=-(-target//B)
        print('factor',t,'pivot',r,'loss lower',fmt(value,False),
              'net lower',fmt(target,False),'rows >=',counts[t])
    print('Least count through 36',min(counts[t]for t in range(2,37)))
    print('Least count through 64 among smooth factors',min(counts.values()))
    print('Required LCM divisor',lcm(*allowed))
    require(min(counts[t]for t in range(2,37))>=207 and min(counts.values())>=3,'quotas')
    return counts

def run(tmp):
    rows=list(schedule(c))
    elementary_checks(rows)
    q,w=law(10001)
    rho=prod(F(p-1,p)for p in P)
    (tmp/'deltas.txt').write_text(' '.join(map(str,c['deltas_num'])),encoding='ascii')
    wt=[2*rho]+[v*rho for v in w]
    (tmp/'wts.txt').write_text(' '.join(str(int(x*(1<<60)))for x in wt),encoding='ascii')
    def part(up):
        exe=build(tmp,'positive'if up else 'negative','discount.cpp',['-DUPPER_PRICE'] if up else [])
        return subprocess.check_output([str(exe),'--filters'],cwd=tmp,text=True).splitlines()
    with ThreadPoolExecutor(2)as pool:
        hi=pool.submit(part,True)
        lo=pool.submit(part,False)
        _,middle,tail=mid_tail(c,w,rows)
        return verify_tables(tmp,q,w,middle+tail,hi.result(),lo.result(),rows)
if __name__=='__main__':
    with TemporaryDirectory(prefix='all-factors-')as td:run(Path(td))

