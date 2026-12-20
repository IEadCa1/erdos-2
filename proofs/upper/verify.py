"""Replay the uniform comparison at a fixed threshold. Python 3.10+."""

import os
import re
import sys
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
from math import prod
from concurrent.futures import ThreadPoolExecutor

from scalar import law, c, P, schedule, mid_tail
from audit import verified_packing, require

ROOT = Path(__file__).resolve().parent


def elementary_checks(rows):
    primes = P + [p for p, a, b in rows]
    require(len(primes) == 664579 and sum(p.bit_length()-1 for p in primes)
            == 14094680, "sieve count")
    require(c["P_1"] == 10**7 and c["P_R"] == 239999
            and c["pi_P1"] == len(primes), "horizons")
    require(sum(p <= c["P_R"] for p, _, _ in rows) == 21210 and
            len(c["deltas_num"]) == 21210, "finite interval")
    require(P == [2,3,5,7,11,13,17,19,23,29,31], "small primes")
    require(c["p0"] == 37 and c["delta_scale"] == 10**6, "schedule")
    for j in range(30):
        v = j-j//2-j//3-j//5+j//30
        require(v>=0 and (not 1<=j<=5 or v==1), "Chebyshev weights")
    def log_interval(n):
        x=F(n-1,n+1)
        L=sum(2*x**i/i for i in range(1,122,2))
        return L,L+2*x**123/(123*(1-x*x))
    l2,u2=log_interval(2)
    l3,u3=log_interval(3)
    l5,u5=log_interval(5)
    require(l2>F(693,1000) and u2<F(7,10) and l2+l3>1, "log checks")
    require(u2/2+u3/3+u5/5-(l2+l3+l5)/30<F(923,1000), "factorial constant")
    require(14094680*l2 > F(146,10)*len(primes)
            and 23*l2>F(146,10), "theta slope")
    require(F(6,5)*F(923,1000)+F(5*18**2,10**7)<F(111,100), "theta bound")
    require(F(146,10)/F(111,100)>13+F(1,len(primes)), "nth prime")
    require(c["delta_tail_num"]==511 and c["delta_tail_den"]==1000, "tail series")


def build_and_run(directory, unit, k):
    exe=directory/(unit+(".exe" if os.name=="nt" else ""))
    subprocess.run([os.environ.get("CXX","g++"), "-O3","-std=c++17","-ftrapv",
                    "-D_GLIBCXX_ASSERTIONS","-Wall","-Wextra","-Werror",str(ROOT/(unit+".cpp")),
                    "-o",str(exe)],cwd=directory,check=True)
    return subprocess.check_output([str(exe),str(k)],cwd=directory,text=True)


def fmt(v,upper=True):
    x = -(-v*10**16//1) if upper else v*10**16//1
    return "%d.%016d"%divmod(x,10**16)


def verify(k,alternative=False):
    print("Uniform comparison at K =", k,flush=True)
    q,w=law(k)
    rows=list(schedule(c))
    elementary_checks(rows)
    with TemporaryDirectory(prefix="c90-") as tmp, ThreadPoolExecutor(2) as pool:
        d=Path(tmp)
        (d/"deltas.txt").write_text(" ".join(map(str,c["deltas_num"])),encoding="ascii")
        density=prod(F(p-1,p) for p in P)
        mass=[int(density*z*(1<<60)) for z in w]
        (d/("mass%d.txt"%k)).write_text(" ".join(map(str,mass)),encoding="ascii")
        t=pool.submit(build_and_run,d,"alternative" if alternative else "residual",k)
        binary_job=pool.submit(build_and_run,d,"binary",k)
        L0,L1,L2=mid_tail(c,w,rows)
        print("Primes, factorial and tail checks passed")
        print("1-Q upper",fmt(1-q[-1]))
        print("Scalar upper bounds",*[fmt(x) for x in (L0,L1,L2)])
        print("Total before corrections",fmt(1-q[-1]+L0+L1+L2),flush=True)
        result=t.result()
        print(result.strip())
        if alternative:
            scale=int(re.search(r"scale (\d+)",result)[1])
            a=F(int(re.search(r"slope upper numerator (\d+)",result)[1]),scale)
            b=F(int(re.search(r"saving lower numerator (\d+)",result)[1]),scale)
            mu=sum(w[t]*prod(F(2*p-1,p*(p-1)) if t>>i&1 else F(p-1,p)
                for i,p in enumerate(P)) for t in range(2048))
            finite=a*mu-b
            print("Alternate finite upper",fmt(finite))
        else:
            saving=F(int(re.search(r"saving scaled (\d+)",result)[1]),1<<60)
            finite=L0-saving
        g,f=zip(*(map(int,row.split()) for row in binary_job.result().splitlines()))
    price=1-q[-1]+finite+L1+L2
    print("Uniform bound before the mod-4 correction",fmt(price))
    print("2-adic marginal floor and first layer",sum(g),sum(f),"over",10**12)
    print("Q and Q_odd lower",fmt(q[-1],False),fmt(q[-2],False))
    extra=verified_packing(k,g,f,q)
    total=price-extra
    print("Mod-4 correction lower",fmt(extra,False))
    print("Final upper",fmt(total))
    if k==13000:
        require(total<1, "exclusion not obtained")
        print("Margin lower",fmt(1-total,False))
        print("PASS: under the analytic reduction, C90 <= 12999")
    else:
        print("Diagnostic only. Exclusion requires a final upper strictly below one.")
        from fibres import conclusion
        conclusion(price,L1+L2)
    return total


if __name__=="__main__":
    if sys.argv[1:] not in ([],["--study"],["--alternate"]):
        raise SystemExit("python verify.py [--study|--alternate]")
    verify(10001 if "--study" in sys.argv else 13000, "--alternate" in sys.argv)



