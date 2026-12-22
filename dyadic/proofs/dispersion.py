"""Uniform inequality for the parity split of the columns at their largest prime."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
import subprocess
from roots import law,O
from scalar import c,schedule,mid_tail
from base import require,fmt,elementary_checks
from replay import build

def value(W,Q,raw):
    cnt,s,lam,e,flag=map(int,raw[0].split())
    require((cnt,s,e,flag)==(2098581,10**11,28,0),"scalar table")
    J=F(0)
    require(len(raw)==1025,"support count")
    for mask,row in enumerate(raw[1:]):
        m=prod(F(2*q-1,q*(q-1))if mask>>k&1 else F(q-1,q)for k,q in enumerate(O))
        u=list(map(int,row.split()))
        require(len(u)==2*(e+1)and min(u)>=0,"table width")
        up=[(lam*m*(d+1)-u[d+e+1])/s for d in range(e+1)]
        require(min(up)>=0,"upper values")
        J+=W[2*mask]*up[0]/2+Q[2046-2*mask]*(sum(up[d]/(2<<d)for d in range(1,e+1))
                                                    +m*lam*(e+3)/s/(2<<e))
    return J

def conclude(W,Q,raw,output,tail,rows,word=False):
    J=value(W,Q,raw)+tail
    pairs=[tuple(map(int,row.split()))for row in output]
    require([i for i,z in pairs]==[p for p,a,b in rows if p<=30000],"prime order")
    require(min(z for i,z in pairs)>=0,"negative credit")
    credit=F(sum(z for i,z in pairs),1<<60)
    gap=J-Q[-1]
    print('Binary word test' if word else 'Parity test')
    print('Fixed K = 10001, primes =',len(pairs))
    print('Q lower',fmt(Q[-1],False),'full scalar upper',fmt(J))
    print('Gap upper',fmt(gap),'split credit lower',fmt(credit,False))
    print('Endpoint with no exceptional prime',fmt(1+gap-credit))
    require(credit>gap>0,'no split separation')
    left=credit
    n=0
    for p,z in sorted(pairs,key=lambda t:-t[1]):
        x=F(z,1<<60)
        n+=1
        if left-x<=gap:break
        left-=x
    print('Credit after allowing',n-1,'exceptional primes',fmt(left,False))
    print('Endpoint with',n-1,'exceptional primes at most',fmt(1+gap-left))
    print('Required exceptional primes at least',n)
    require(left>gap and n>=(1 if word else 23),"exception count")
    return n

def run(tmp,K=10001):
    Q,W=law(K)
    rows=list(schedule(c));elementary_checks(rows)
    (tmp/'deltas.txt').write_text(' '.join(map(str,c["deltas_num"])),encoding='ascii')
    density=prod(F(p-1,p)for p in O)
    (tmp/'oddweights.txt').write_text(' '.join(str(int(x*density*(1<<60)))
             for x in Q[::2][::-1]),encoding='ascii')
    def worker(mode):
        if mode=='tower':
            cmd=[str(build(tmp,'plain','tower.cpp',['-DSCALAR'])),str(K)]
        else:
            cmd=[str(build(tmp,mode,mode+'.cpp'))]
        return subprocess.check_output(cmd,cwd=tmp,text=True).splitlines()
    with ThreadPoolExecutor(2)as pool:
        a=pool.submit(worker,'tower')
        b=pool.submit(worker,'difference')
        g=pool.submit(worker,'words')
        _,mid,tail=mid_tail(c,W,rows)
        par=conclude(W,Q,a.result(),b.result(),mid+tail,rows)
        words=conclude(W,Q,a.result(),g.result(),mid+tail,rows,True)
        # A family whose only later rows have rough part the product of
        # exactly three distinct primes misses both concentration requirements.
        for ell in range(2,20):
            ratio=F(ell*(ell-1),2*((1<<ell)-1))*(1+F(3*ell,32))
            require(ratio<=F(11,20),'three-prime ratio')
        print("Triple construction, fraction at most 11/20")
        return par,words
if __name__=='__main__':
    with TemporaryDirectory(prefix='parity-split-')as name:
        run(Path(name))
