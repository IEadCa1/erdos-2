"""Second finite route and tilted tail, with a direct (unbordered) parity check."""
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from math import prod
from fractions import Fraction as F
from pathlib import Path
import subprocess
from tilted import bounds
from base import c,P,ROOT,fmt,require,elementary_checks
from scalar import schedule,law
from replay import build,finish
from parity import graph,certificate

def invoke(tmp,upper):
    exe=build(tmp,'discount_hi'if upper else 'discount_lo','discount.cpp',
              ['-DUPPER_PRICE']if upper else [])
    return subprocess.check_output([str(exe)],cwd=tmp,text=True).splitlines()

def assemble(q,w,mu,tail,high,low):
    n,k,s,small,big,disc,odd,zero=map(int,high[0].split())
    n2,k2,s2,small2,big2,a,b,lower=map(int,low[0].split())
    require((n,k,s,small,big)==(n2,k2,s2,small2,big2) and
            0<small<=big and zero==a==b==0 and s==1<<39,'headers')
    require(len(high)==len(low)==1025,'tables')
    moment=sum(w[i]*prod(F(2*p-1,p*(p-1))if i>>j&1 else F(p-1,p)
               for j,p in enumerate(P))for i in range(2048))
    require(moment==mu,"initial first moment")
    main=(big*mu-disc)/s
    mo=prod(F(p,p-1)for p in P[1:])
    base=(big*mo-odd)/s
    require(F(lower,s)<=base,"odd mean")
    f=[]
    for us,ls in zip(high[1:],low[1:]):
        v1,v2=map(int,us.split())
        t1,t2=map(int,ls.split())
        require(min(v1,v2,t1,t2)>=0,"marginals")
        p,g=[(max(0,t-v)*10**12)//s for t,v in [(t1,v1),(t2,v2)]]
        f.append([p+g,2*p])
    print('Full smooth roots',n,'finite states',k)
    print('Finite upper',fmt(main),'odd price upper',fmt(base),'odd lower',fmt(F(lower,s),False))
    print('Prime tail upper',fmt(tail))
    print('Gap upper',fmt(main+tail-q[-1]),'coefficient lower',fmt(1-(base+tail)/q[-1],False))
    print('Unweighted binary marginal lower',fmt(F(sum(t[0]for t in f),10**12),False))
    return main+tail-q[-1],base+tail,F(lower,s),f

def verify(tmp):
    elementary_checks(list(schedule(c)))
    require(c['mid_breaks']==[500000,1500000,4000000,10000000] and c['mid_deltas_num']==[4500,4288,4713,4388] and c['mid_deltas_den']==10000,'band definitions')
    q,w,mu,mid,tail=bounds(c)
    require((q,w)==law(12900),"different initial polynomials")
    (tmp/'deltas.txt').write_text(' '.join(map(str,c["deltas_num"])),encoding="ascii")
    rho=prod(F(p-1,p)for p in P)
    values=[rho*2]+[rho*v for v in w]
    (tmp/'wts.txt').write_text(' '.join(str(int(x*(1<<60)))for x in values),encoding='ascii')
    with ThreadPoolExecutor(2)as pool:
        upper=pool.submit(invoke,tmp,True)
        lower=pool.submit(invoke,tmp,False)
        data=assemble(q,w,mu,mid+tail,upper.result(),lower.result())
    psd=build(tmp,'matrix','psd.cpp')
    info=graph(12900,*data,alternate=True)
    D=list(map(int,(ROOT/'diagonal12900.txt').read_text().split()))
    path=tmp/'form.txt'
    value=certificate(info,D,path)
    finish(tmp,psd,12900,data[0],value,path)

if __name__=='__main__':
    with TemporaryDirectory(prefix='tower-cross-')as td:verify(Path(td))


