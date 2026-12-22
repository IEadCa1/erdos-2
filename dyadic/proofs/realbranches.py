"""A noncover satisfying the fixed-kernel scalar test on every binary fibre."""
from fractions import Fraction as F
from math import prod
from heapq import heapreplace
from pathlib import Path
from tempfile import TemporaryDirectory
from base import ROOT,c,fmt,require,elementary_checks
from scalar import schedule
from replay import build as compile_cpp
import subprocess
P=[3,5,7,11,13,17,19,23,29,31]
S=1<<60
T=1024
def build():
    odd=[]
    def rec(start,n,phi,m):
        odd.append((n,phi,m))
        for i in range(start,len(P)):
            p=P[i];v=n;q=phi
            for j in range(1,35):
                if v>10**9//p:break
                v*=p;q*=p if j>1 else p-1
                rec(i+1,v,q,m|(1<<i))
    rec(0,1,1,0)
    odd.sort()
    mass=[[0]*T for _ in range(64)]
    amount=[0]*64
    count=0
    for d in range(7):
        st=[(0,b)for b in range(1<<d)]
        for n,q,m in odd:
            if (n<<d)<10001:continue
            count+=1
            w,b=st[0]
            heapreplace(st,(w+S//n,b))
            mass[b][m]+=(S+q-1)//q
            amount[b]+=S//n
        for i in range(1<<d, min(64,2<<d)):
            mass[i]=mass[i^(1<<d)].copy()
            amount[i]=amount[i^(1<<d)]
    rho=prod(F(p-1,p)for p in P)
    den=prod(P)
    probs=[prod(p-1 for j,p in enumerate(P)if not m&(1<<j))for m in range(T)]
    survival=[];wt=[]
    for b,m in enumerate(mass):
        for i in range(10):
            for j in range(T):
                if j&(1<<i):m[j]+=m[j^(1<<i)]
        m=m[::-1]
        require(min(m)>=0 and max(m)<S,'conditional masses')
        z=F(S-amount[b],S)+F(sum(w*v*v for v,w in zip(m,probs)),2*S*S*den)
        survival.append(-(-z*S//1))
        wt.append([int(rho*(S-x))for x in m])
    require(count==404800,'old list')
    print("old rows",count,"survival",fmt(F(min(survival),S),False),fmt(F(max(survival),S)))
    return survival,wt
def write(path):
    v,w=build()
    with path.open('w',encoding='ascii')as f:
        print(*v,file=f)
        for row in zip(*w):print(*row,file=f)

def verify(tmp,propose=None):
    rows=list(schedule(c))
    elementary_checks(rows)
    growth=S
    for p,a,b in rows:
        if p>239999:break
        require(b>2*a and p>=37,"rates")
        growth+=-(-growth*b//((b-a)*(p-1)))
    old=prod(F(p,p-1)for p in P)
    eps=F(16*growth,S)*old/(6*35**6)
    require(eps<F(1,10**6) and 128*37<10001 and 512*37>=10001,"finite truncation")
    print('Finite power loss at most',fmt(eps))
    write(tmp/'old.txt')
    (tmp/'deltas.txt').write_text(' '.join(map(str,c["deltas_num"])),encoding='ascii')
    words=(ROOT/'centres.txt').read_text(encoding='ascii')
    require(len(words.split())==2*21210,'word count')
    (tmp/'centres.txt').write_text(words,encoding='ascii')
    if propose is not None:
        lookup=compile_cpp(tmp,'tables','realbranches.cpp',['-DMAKE_TABLE'])
        subprocess.run([str(lookup),'old.txt'],cwd=tmp,check=True,stdout=subprocess.DEVNULL)
        find=compile_cpp(tmp,'placement','placement.cpp')
        subprocess.run([str(find)],cwd=tmp,check=True)
        words=(tmp/'proposal.txt').read_text(encoding='ascii')
        (tmp/'centres.txt').write_text(words,encoding='ascii')
    program=compile_cpp(tmp,'fibres','realbranches.cpp')
    values=subprocess.check_output([str(program),'old.txt'],cwd=tmp,text=True)
    records=[tuple(map(int,t.split()))for t in values.splitlines()]
    require([i for i,v,s in records]==list(range(64)),"fibres")
    gap=min(F(v-s,S)for i,v,s in records)
    print('Scalar excess before finite truncation, lower',fmt(gap,False))
    print('Excess on all ordinary branches, lower',fmt(gap-eps,False))
    require(gap-eps>F(7,1000),'insufficient obstruction')
    print('PASS, all ordinary branches. Exceptional fibres are covered by the 37-row guards.')
    print('The system is a noncover. This checks only the scope of the scalar comparison.')

    if propose is not None:
        with propose.open('x',encoding='ascii')as f:f.write(words)

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--find',type=Path,help='optional new file for regenerated centres')
    args=ap.parse_args()
    with TemporaryDirectory(prefix='assigned-fibres-')as td:verify(Path(td),args.find)
