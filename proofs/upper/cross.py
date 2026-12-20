"""Recompute all the numerical components except the common logical graph audit."""
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
from math import prod
import re
from scalar import c
from tilted import bounds
from audit import require, verified_packing
from verify import elementary_checks,build_and_run,fmt,schedule


def replay():
    k=13000
    elementary_checks(list(schedule(c)))
    with TemporaryDirectory(prefix="c90b-") as tmp, ThreadPoolExecutor(2) as pool:
        d=Path(tmp)
        (d/"deltas.txt").write_text(" ".join(map(str,c["deltas_num"])),encoding="ascii")
        b=pool.submit(build_and_run,d,"alternate_binary",k)
        from tilted import old_block
        _,W0=old_block(k,c["P0"])
        density=prod(F(p-1,p) for p in c["P0"])
        mass=[int(density*z*(1<<60)) for z in W0]
        (d/"mass13000.txt").write_text(" ".join(map(str,mass)),encoding="ascii")
        t=pool.submit(build_and_run,d,"alternative",k)
        q,w,mean,middle,tail=bounds(c)
        require(w==W0,"weights")
        print("Alternate middle and tail",fmt(middle),fmt(tail),flush=True)
        g,f=zip(*(map(int,row.split()) for row in b.result().splitlines()))
        print("Binary sums over 10^12",sum(g),sum(f),flush=True)
        extra=verified_packing(k,g,f,q)
        print("Mod-4 lower",fmt(extra,False),flush=True)
        result=t.result()
        print(result.strip())
        scale=int(re.search(r"scale (\d+)",result)[1])
        slope=F(int(re.search(r"slope upper numerator (\d+)",result)[1]),scale)
        saving=F(int(re.search(r"saving lower numerator (\d+)",result)[1]),scale)
        finite=slope*mean-saving
    price=1-q[-1]+finite+middle+tail
    total=price-extra
    print("Alternate finite upper",fmt(finite))
    print("Initial and future contributions before correction",fmt(price))
    print("Final upper",fmt(total))
    require(total<1,"cross check failed")
    print("PASS: alternate components, shared graph audit")


if __name__=="__main__":
    replay()
