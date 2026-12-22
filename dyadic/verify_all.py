"""Rebuild and verify the complete distribution, sharing only freshly computed tables."""
import sys,subprocess
from pathlib import Path
from fractions import Fraction as F
from tempfile import TemporaryDirectory
from math import prod
from concurrent.futures import ThreadPoolExecutor

BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/'proofs'))
import parity,branch,barrier,labels,dispersion,mixed,axes
from replay import build,finish,tower,finite
from roots import O
from base import ROOT,require,elementary_checks
from scalar import law,c,schedule,mid_tail


def execute(name):
    print('\nChecking',name,flush=True)
    subprocess.run([sys.executable,'-B','-u',str(BASE/name)],cwd=BASE,check=True)


def table(title,program,tmp,*args):
    print('Computing',title,flush=True)
    return subprocess.check_output([str(program),*args],cwd=tmp,text=True).splitlines()


def cutoff(tmp,K):
    print('\nUniform cutoff',K,flush=True)
    q,w=law(K)
    rows=list(schedule(c));elementary_checks(rows)
    (tmp/'deltas.txt').write_text(' '.join(map(str,c['deltas_num'])),encoding='ascii')
    with ThreadPoolExecutor(2)as pool:
        top=pool.submit(tower,tmp,K,False)
        bottom=pool.submit(tower,tmp,K,True)
        _,mid,last=mid_tail(c,w,rows)
        bounds=[]
        high=top.result()
        data=finite(K,q,w,mid+last,high,bottom.result(),bounds)
    if K==10001:barrier.barrier(K,data[2],data[3])
    psd=build(tmp,'psd','sparse.cpp')
    path=tmp/'matrix.txt'
    print('Short certificate',flush=True)
    diag=list(map(int,(ROOT/('diagonal%d.txt'%K)).read_text().split()))
    score=parity.certificate(parity.graph(K,*data),diag,path)
    finish(tmp,psd,K,data[0],score,path)
    for d,info in branch.family(K,*data):
        print('Maximum witness depth',d,flush=True)
        diag=list(map(int,(ROOT/('h-%d-%d.txt'%(K,d))).read_text().split()))
        score=branch.verify(info,diag,path)
        finish(tmp,psd,K,data[0],score,path)
        if d==4:
            print('Linked labels',flush=True)
            edges=labels.constraints(data[3],bounds)
            raw=list(map(int,(ROOT/('labels%d.txt'%K)).read_text().split()))
            n=len(info[1])
            score=labels.enriched(info,edges,raw[:n],raw[n:],path)
            finish(tmp,psd,K,data[0],score,path)
        del info
    if K!=10001:return
    # For the remaining comparisons reuse only this run's computed scalar table.
    tail=mid+last
    for name,subset,cofactors in [('oddweights',O,q[::2][::-1]),('mixedweights',O[1:],q[::4][::-1])]:
        rho=prod(F(p-1,p)for p in subset)
        (tmp/(name+'.txt')).write_text(' '.join(str(int(v*rho*(1<<60)))for v in cofactors),encoding='ascii')
    def job(name):
        if name=='plain':return table(name,build(tmp,name,'tower.cpp',['-DSCALAR']),tmp,'10001')
        return table(name,build(tmp,name,name+'.cpp'),tmp)
    with ThreadPoolExecutor(2)as pool:
        plain,terms,words,lines=pool.map(job,['plain','mixed','words','difference'])
    dispersion.conclude(w,q,plain,lines,tail,rows)
    dispersion.conclude(w,q,plain,words,tail,rows,True)
    for ell in range(2,20):
        require(F(ell*(ell-1),2*((1<<ell)-1))*(1+F(3*ell,32))<=F(11,20),'triple bound')
    mixed.evaluate(plain,terms,q,tail,rows)
    raw=[' '.join(map(str,x))for x in [high[0]]+high[1]]
    axes.evaluate(q,plain,tail,rows)
    axes.evaluate(q,raw,tail,rows,True)


def main():
    for name in ['check_files.py','proofs/tests.py','proofs/tree.py',
                 'proofs/split_tests.py','proofs/mixed_tests.py','proofs/filter_tests.py']:
        execute(name)
    for K in (12900,10001):
        with TemporaryDirectory(prefix='uniform-')as td:cutoff(Path(td),K)
    for name in ('crosscheck','multiples','realbranches'):execute('proofs/'+name+'.py')
    print('All certificate checks passed. Analytic arguments require separate review.',flush=True)

if __name__=='__main__':main()
