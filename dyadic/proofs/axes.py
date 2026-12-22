"""Actual-row quotas on every residue at each of the first eleven primes."""
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
from math import prod,factorial
from concurrent.futures import ThreadPoolExecutor
import subprocess
from base import ROOT,fmt,require,elementary_checks
from scalar import P,c,law,mid_tail,schedule
from dispersion import value
from replay import build


def evaluate(Q,raw,tail,rows,joint=False):
    print('Joint deleted-axis prices' if joint else 'Scalar deleted-axis prices',flush=True)
    pr=[(p,F(b,b-a))for p,a,b in rows if p<=239999]
    require(len(pr)==21210 and max(v for _,v in pr)<2,'finite rates')
    short=[(p,u)for p,u in pr if p<1000]
    scale=10**15
    t=F(sum(int(u*scale/(p-1))+1 for p,u in pr),scale)
    large=prod(F(q,q-1)for q in P)*t**10/factorial(10)/(1-t/11)
    require(large<F(894,10**6),'support tail')
    print("Large-support total upper",fmt(large))
    minima=([2411,1292,540,291,120,84,45,34,19,8,5]if joint else [2399,1275,525,279,111,76,39,28,14,3,1])
    for j,r in enumerate(P):
        bit=1<<j
        U=2047^bit
        weights=[]
        for mask in range(2048):
            if mask&bit:
                weights.append(F(0))
                continue
            A=U^mask
            z=Q[A];f=F(1)
            for i,p in enumerate(P):
                if p==r:continue
                if mask>>i&1:break
                f*=F(p-1,p)
                z-=(Q[A^(1<<i)]-Q[A])/(f*p)
            require(z>0,'deleted weight')
            weights.append(z*F(r,r-1))
        # value uses the even mask directly and index 2046-2i for a
        # positive binary exponent. Reversing weights selects 2i+1 there.
        base=value(weights,weights[::-1],raw)
        gap=(Q[U]-base-large)/r-tail*Q[U]/Q[-1]
        cap=max(F(1,10001),F(8,r*37**3),F(4,r*37*1000))
        cap=max(cap,max(x/max(10001,r*p)for p,x in pr))
        cap=max(cap,max(x*y/max(10001,r*p*q)for p,x in short for q,y in short if p<q))
        bound=-(-gap//cap)
        print('prime',r,'base upper',fmt(base),'price lower',fmt(gap,False),
              'max row upper',fmt(cap),'rows per residue >=',bound)
        require(gap>0 and bound>=minima[j],'not enough rows')
        lost=Q[U]-Q[-1]
        values=[-(-((Q[U]-base)*z/r-tail*Q[U]/Q[-1]-large/r-lost)//cap)
                for z in range(1,r+1)]
        print('  later rows in each residue >=',max(0,values[0]),'and occupied residues >=',
              sum(x>0 for x in values))
        if r in (2,3,5):require(values[0]>0,'later residue missing')
        if joint:
            require(sum(x>0 for x in values)>=[2,3,5,6,9,10,12,13,14,15,15][j],'occupied later residues')
            if j<3:require(values[0]>=[1614,628,18][j],'later requirements')
    if joint:return
    # A simple way to detect the explicit scalar obstruction. Keep x_3 a unit.
    unit=[F(0) if m&2 else F(3,2) for m in range(2048)]
    limit=value(unit,unit[::-1],raw)
    require(limit<F(284,1000)and Q[-1]>F(81,100),'second-coordinate check')
    print('Unit trits, unrestricted old average of the scalar price upper',fmt(limit),
          'old survival lower',fmt((3*Q[-1]-1)/2,False))


def check():
    rows=list(schedule(c))
    elementary_checks(rows)
    Q,W=law(10001)
    with TemporaryDirectory(prefix='prime-axes-')as td, ThreadPoolExecutor(2)as runner:
        tmp=Path(td)
        (tmp/'deltas.txt').write_text(' '.join(map(str,c["deltas_num"])),encoding='ascii')
        program=build(tmp,'finite','tower.cpp',['-DSCALAR'])
        job=runner.submit(subprocess.check_output,[str(program),'10001'],cwd=tmp,text=True)
        alt=build(tmp,'joint','tower.cpp')
        other=runner.submit(subprocess.check_output,[str(alt),'10001'],cwd=tmp,text=True)
        _,mid,tail=mid_tail(c,W,rows)
        evaluate(Q,job.result().splitlines(),mid+tail,rows)
        evaluate(Q,other.result().splitlines(),mid+tail,rows,True)

if __name__=='__main__':check()

