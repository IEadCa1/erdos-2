"""A benchmark for the transfer problem, not an upper bound for C90."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import re
import os
import sys

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/"upper"))
from scalar import P,c,schedule,law
from verify import fmt,elementary_checks
from audit import require

S=1<<50
Z=1<<60
V=1<<90


def setup(path):
    q,w=law(10001)
    rows=list(schedule(c))
    elementary_checks(rows)
    def ceiling(x,y):return -(-x//y)
    # For all p>10^7, 2(3p-1)/(p-1)^2 <= 6.001/p.
    p=10**7
    require(2000*(3*p-1)*p<=6001*(p-1)**2,"quadratic factor")
    y=F(1,13*(13-F(6001,1000))*664579)
    K=ceiling(y.numerator*V,y.denominator)
    for p,_,_ in reversed(rows):
        if p<=239999:break
        K+=ceiling(V+2*K*(3*p-1),(p-1)**2)
    print("Upper coefficient on h squared at 239999:",fmt(F(K,V)),flush=True)
    eta=prod(F(p-1,p) for p in P)
    old=[v*prod(F(1,p) if j>>i&1 else F(p-1,p)
                for i,p in enumerate(P)) for j,v in enumerate(w)]
    def moment(f):
        k=sum(v*prod(f(p) for i,p in enumerate(P) if j>>i&1)
              for j,v in enumerate(old))
        return -(-k*S//1)
    with open(path/"oracle.txt","w",encoding="ascii") as out:
        a=moment(lambda p:F(2*p-1,p-1))
        b=moment(lambda p:F(4*p*p-3*p+1,(p-1)**2))
        print(a,b,ceiling(K*Z,V),file=out)
        for x in w:print(int(x*eta*S),-(-x*eta*S//1),file=out)
    return q[-1]


def run():
    print("Artificial nested comparison only. No noncoverage conclusion.")
    with TemporaryDirectory(prefix="c90-ideal-") as temp:
        path=Path(temp)
        q=setup(path)
        target=path/("pointwise.exe" if os.name=="nt" else "pointwise")
        subprocess.run([os.environ.get("CXX","g++"),"-O3","-std=c++17","-ftrapv",
                      "-D_GLIBCXX_ASSERTIONS","-Wall","-Wextra","-Werror",
                      str(ROOT/"pointwise.cpp"),"-o",str(target)],check=True,cwd=path)
        result=subprocess.check_output([str(target)],text=True,cwd=path)
    print(result.strip())
    num,den=map(int,re.search(r"cost units (\d+) / (\d+)",result).groups())
    require(den==S and num>0,"cost units")
    bound=F(num,den)
    print("Artificial upper",fmt(bound),"Q lower",fmt(q,False))
    print("Transfer deficit required under coverage, at least",fmt(q-bound,False))
    require(q-bound>F(2039,10000),"transfer target")
    print("PASS for benchmark only. A separate defect estimate would be necessary.")


if __name__=="__main__":
    run()
