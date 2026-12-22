"""Treat the powers of 2 and 3 jointly. Use the original tail bound."""
from fractions import Fraction as F
from tempfile import TemporaryDirectory
from math import prod
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess
from base import require,fmt,elementary_checks
from replay import build
from roots import O,law
from scalar import c,schedule,mid_tail
from dispersion import value

def evaluate(raw,terms,Q,tail,rows):
    # Every odd support in the scalar summation obtains the cofactor with
    # both 2 and 3 deleted, whether or not their depths are positive.
    J=value([Q[2047^(m|3)] for m in range(2048)],
            [Q[i&~3]for i in range(2048)],raw)+tail
    gap=J-Q[-1]
    triples=[tuple(map(int,row.split()))for row in terms]
    require([p for p,a,b in triples]==[p for p,a,b in rows if p<=30000],"prime order")
    require(all(0<=a<=b for p,a,b in triples),"defects")
    price=F(sum(a for p,a,b in triples),1<<60)
    credit=F(sum(b for p,a,b in triples),1<<60)
    print("Mixed test, finite plus tail upper",fmt(J),"gap upper",fmt(gap))
    print("Lines only, credit lower",fmt(price,False))
    print("Best of lines or interpolation, credit lower",fmt(credit,False))
    print("Upper endpoint without a mixed exceptional prime",fmt(1+gap-credit))
    require(credit>gap>0,'mixed separation')
    left=credit
    count=0
    for a in sorted((b for p,z,b in triples),reverse=True):
        count+=1
        if left-F(a,1<<60)<=gap:break
        left-=F(a,1<<60)
    print('Credit after allowing',count-1,'exceptional primes',fmt(left,False))
    print('Endpoint with',count-1,'exceptional primes at most',fmt(1+gap-left))
    print('Required mixed exceptional primes at least',count)
    require(left>gap and count>=8,"last comparison")
    return count

def verify(tmp):
    Q,W=law(10001)
    rows=list(schedule(c))
    elementary_checks(rows)
    (tmp/'deltas.txt').write_text(' '.join(map(str,c["deltas_num"])),encoding='ascii')
    weight=prod(F(p-1,p)for p in O[1:])
    (tmp/'mixedweights.txt').write_text(' '.join(str(int(v*weight*(1<<60)))
                            for v in Q[::4][::-1]),encoding='ascii')
    def worker(t):
        cmd=([str(build(tmp,'plain','tower.cpp',['-DSCALAR'])),'10001']if t else
             [str(build(tmp,'mixed','mixed.cpp'))])
        return subprocess.check_output(cmd,cwd=tmp,text=True).splitlines()
    with ThreadPoolExecutor(2)as pool:
        x=pool.submit(worker,True);z=pool.submit(worker,False)
        _,mid,tail=mid_tail(c,W,rows)
        return evaluate(x.result(),z.result(),Q,mid+tail,rows)

if __name__=='__main__':
    with TemporaryDirectory(prefix='crt-two-')as td:verify(Path(td))
