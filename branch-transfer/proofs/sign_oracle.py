"""Minimize signed-unit tree inequalities with a residue counter.

All input correlations are complete. Missing graph edges in the internal
optimizer have exactly zero cost. See RAY.md. Use --levels 1 3 to test
a gap. The first variable of each sign list is normalized to plus.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations,product
from math import gcd,lcm,prod
from random import Random
from pathlib import Path
import json

from signed_tree import require, price


def solve(n,entries,q,*,restricted=False):
    """One exact sparse quadratic problem and an optional endpoint remainder."""
    require(n>=2 and q>=1 and (not restricted or q==4 and n%2==0),"order")
    period=q//gcd(q,2)
    last=list(range(n))
    inc=[[] for _ in range(n)]
    unit=1
    for i,j,x in entries:
        require(0<=i<j<n and type(x) in (F,int),"edge or cost")
        unit=lcm(unit,x.denominator)
    for i,j,x in entries:
        if x:
            inc[j].append((i,int(x*unit)))
            last[i]=max(last[i],j)
    # Stored paths use a full integer bit string. Only the active bits
    # are retained in the dictionary key, where coalescence occurs.
    current={(0,0):(0,0)}
    front=0;peak=0;total=0
    expire=[0]*n
    for i,j in enumerate(last):
        expire[j]|=1<<i
    for j in range(n):
        updated={}
        after=(front|(1<<j))^expire[j]
        require(after>=0 and (front|(1<<j))&expire[j]==expire[j],"frontier")
        for (mask,count),(value,path) in current.items():
            delta=sum(-x if mask>>i&1 else x for i,x in inc[j])
            for b in range(1 if j==0 else 2):
                word=path | (b<<j)
                key=word&after,(count+b)%period
                record=(value+(delta if b==0 else -delta),word)
                if key not in updated or record<updated[key]:
                    updated[key]=record
        current=updated
        front=after
        peak=max(peak,front.bit_count())
        total+=len(current)
    require(not front,"last entry")
    best=None
    for (mask,count),(value,path) in current.items():
        r=(n-2*count)%q
        if restricted and r!=2:
            continue
        score=F(value,unit)-F(r*(q-r),2)
        if best is None or (score,path)<best:
            best=score,path
    require(best is not None,"empty sign domain")
    value,path=best
    signs=tuple(1-2*(path>>i&1) for i in range(n))
    raw=sum((x*signs[i]*signs[j] for i,j,x in entries),F())
    r=sum(signs)%q
    require(raw-F(r*(q-r),2)==value and (not restricted or r==2),"witness")
    return value,signs,peak,total


def separate(n,radix,levels,data,restricted=False):
    """Return one minimizing choice at a specified set of levels."""
    d=len(radix)
    require(n>=2 and d>0 and all(type(k)is int and k>=2 for k in radix),"shape")
    require(levels and tuple(levels)==tuple(sorted(set(levels)))
            and 0<=min(levels)<=max(levels)<d,"selected levels")
    m=n*(n-1)//2
    require(len(data)==d and all(len(row)==m for row in data),"complete pair probabilities")
    split=radix[levels[-1]]==2 and len(levels)>1
    early=[F()]*m; late=[F()]*m
    q=1
    for t in levels:
        raw=late if split and t==levels[-1] else early
        for i,x in enumerate(data[t]):
            before=data[t-1][i] if t else F(1)
            raw[i]+=q*(radix[t]*x-before)
        q*=radix[t]
    if restricted:
        require(split and q==4,"two selected binary levels")
    def costs(seq):
        return [(i,j,x)for (i,j),x in zip(combinations(range(n),2),seq) if x]
    a,b,peak,size=solve(n,costs(early),q,restricted=restricted)
    if split:
        delta,c,h,k=solve(n,costs(late),1)
        peak=max(peak,h)
        size+=k
    else:
        delta=0;c=b
    return F((q-1)*n,2)+a+delta,b,c,peak,size


def test():
    rng=Random(43074)
    cases=0
    for n in range(3,9):
        for q in [1,2,3,4,6,8,9,12]:
            for _ in range(3):
                table=[(i,j,F(rng.randrange(-11,12),rng.randrange(1,6)))
                       for i,j in combinations(range(n),2)if rng.randrange(3)]
                sols=solve(n,table,q)
                best=None
                for signs in product((-1,1),repeat=n):
                    r=sum(signs)%q
                    score=sum((s*signs[i]*signs[j]for i,j,s in table),F())-F(r*(q-r),2)
                    if best is None or score<best:best=score
                require(sols[0]==best,"exhaustive cost")
                cases+=1
    demo=Path(__file__).resolve().parents[1]/"examples"/"signed-six.json"
    record=json.loads(demo.read_text())
    a=[[F(x)for x in row]for row in record["agreement"]]
    value,b,c,_,states=separate(6,[2,2],[0,1],a,True)
    require(value==-2 and b==(1,1,1,1,-1,-1) and c==(1,)*6,"six-row recovery")
    # The full graph has far too many sign choices to enumerate.
    n=4096
    p=solve(n,[(i,i+1,(-1)**i)for i in range(n-1)],4,restricted=True)
    require(p[2]==1 and p[3]<=4*n,"path accounting")
    print("Exact checks",cases,"six-row slack",value,"states",states)
    print("Path vertices",n,"width",p[2],"states",p[3])
    print("PASS exact sign elimination and modular total")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("input",nargs="?",type=Path)
    p.add_argument("--levels",nargs="+",type=int)
    p.add_argument("--mod-four",action="store_true",help="require signed remainder two")
    p.add_argument("--price-output",type=Path)
    args=p.parse_args()
    if not args.input:test()
    else:
        z=json.loads(args.input.read_text())
        rad=z["alphabets"]
        levels=args.levels or list(range(1,len(rad)+1))
        table=[[F(x)for x in row]for row in z["agreement"]]
        score,b,c,peak,total=separate(z["words"],rad,[j-1 for j in levels],table,args.mod_four)
        print("Slack",score,"first signs",b,"last signs",c,"width",peak,"states",total)
        if args.price_output:
            require(set(rad)=={2} and max(levels)<=7,"binary price scope")
            out=price(b,c,levels,1<<max(levels))
            with args.price_output.open("x")as f:json.dump([out],f,indent=2)
