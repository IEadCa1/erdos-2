"""Bounds for arbitrary sets of changed prime layers. See BARRIER.md section 11."""
from fractions import Fraction as F
from tempfile import TemporaryDirectory
from pathlib import Path
import os
import subprocess
import re

from order_flow import setup
from scalar import schedule,c
from verify import fmt
from audit import require

ROOT=Path(__file__).resolve().parent
S=1<<43
T=1<<80


def round_up(x):
    return F(-(-x*T//1),T)


def allowance(rows,changed):
    """Upper cost of allowing arbitrary rates on the given set of primes.

    Rows have increasing prime, local price, arrival ratio. The returned
    value can be subtracted from the baseline comparison lower bound.
    """
    result=F(0)
    for p,l,r in reversed(rows):
        if p in changed:
            result=round_up(l+r*result)
    return result


def worst(rows,border,slots):
    """All primes above border plus up to 'slots' earlier ones.

    The suffix recursion accounts for an earlier change inflating the
    arrival masses of every later change. Rounding is always upwards.
    """
    v=[F(0)]*(slots+1)
    for p,l,r in reversed(rows):
        if p>border:
            x=round_up(l+r*v[0])
            v=[x]*(slots+1)
        else:
            for k in range(slots,0,-1):
                v[k]=max(v[k],round_up(l+r*v[k-1]))
    return v[-1]


def compute(directory):
    q=setup(directory)
    target=directory/("stages.exe" if os.name=="nt" else "stages")
    subprocess.run([os.environ.get("CXX","g++"),"-O3","-std=c++17","-ftrapv",
                    "-D_GLIBCXX_ASSERTIONS","-Wall","-Wextra","-Werror",
                    str(ROOT/"stages.cpp"),"-o",str(target)],check=True,cwd=directory)
    data=subprocess.check_output([str(target)],text=True,cwd=directory)
    print(data.strip(),flush=True)
    x,y=map(int,re.search(r"Unchanged price units (\d+) / (\d+)",data).groups())
    z,u=map(int,re.search(r"gap units (\d+) / (\d+)",data).groups())
    require(y==S==u and 0<=z*10000<u,"forward/backward consistency")
    baseline=F(x,y)
    rows=[]
    with open(directory/"charges.txt") as file:
        for p,a,b in schedule(c):
            if p>239999:break
            index,delta,w=map(int,next(file).split())
            require(index==p and delta==a and b==10**6 and 0<=w<S,"row data")
            r=F((p-1)*(b-a),p*(b-a)-b)
            rows.append((p,F(w,S),r))
        require(not file.read().strip() and len(rows)==21210,"horizon")
    return q,baseline,rows


def report(q,baseline,rows):
    peak=max(l for p,l,r in rows)
    ratio=max(r for p,l,r in rows)
    after=allowance(rows,{p for p,l,r in rows if p>30000})
    crude=baseline-peak*(1+ratio)-ratio**2*after
    exact=baseline-worst(rows,30000,2)
    tail=baseline-worst(rows,5000,0)
    print("Reference lower",fmt(baseline,False))
    print("Max price and ratio upper",fmt(peak),fmt(ratio))
    print("All stages >30000, price upper",fmt(after))
    print("Two arbitrary earlier stages, coarse lower",fmt(crude,False))
    print("Two arbitrary earlier stages, suffix lower",fmt(exact,False))
    print("All stages >5000, lower",fmt(tail,False))
    print("Q upper",fmt(q))
    require(baseline>F(85867,100000) and peak<F(1964,10**5)
            and ratio<F(10026,10**4) and after<F(578,100000),"displayed bounds")
    require(exact>=crude-F(1,10**15) and min(exact,crude,tail)>q,"stage budget")
    print("PASS: arbitrary rate changes at any two primes through 30000,")
    print("and all primes beyond 30000, do not suffice in the specified comparison.")


if __name__=="__main__":
    with TemporaryDirectory(prefix="c90-layers-") as temp:
        report(*compute(Path(temp)))
