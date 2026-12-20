"""Exact counterexamples to transferring the pointwise minimum to real fibres."""
from fractions import Fraction as F
from itertools import product


def check(ok):
    if not ok:raise ArithmeticError("transfer check failed")


def opt(a,b):
    return min(a+b,b/(1-a) if 2*a<1 else 2*(a+b)-1)


def example(r=31,p=37):
    # Take the point zero on the old 2-adic fibre. There are m rows
    # modulo p, and p-m additional rows for each of the r branches.
    m=(p-1)//2
    projected=[(None,b) for b in range(m)]
    projected.extend((j,b) for j in range(r) for b in range(m,p))
    for i,x in product(range(r),range(p)):
        check(sum((j is None or i==j) and x==b for j,b in projected)==1)
    # Lift every projection to a distinct original modulus >=10001.
    # Complete all other old points by the disjoint dyadic chain.
    # The remaining point is 0 mod 2^N, whose other coordinates are free.
    start=9
    N=start+len(projected)-1
    raw=[]
    for i,(j,b) in enumerate(projected):
        e=start+i
        modulus=p if j is None else r*p
        a=b if j is None else b+p*((j-b)*pow(p,-1,r)%r)
        residue=(1<<e)*(a*pow(1<<e,-1,modulus)%modulus)
        check(residue%p==b and (j is None or residue%r==j))
        check(residue%(1<<e)==0)
        raw.append((1<<e)*modulus)
    check(len(raw)==len(set(raw)) and min(raw)>=10001)
    chain=[1<<e for e in range(1,N+1)]
    check(len(set(chain+raw))==len(chain)+len(raw))
    # Dyadic residues 2^(e-1) modulo 2^e cover exactly the integers with
    # 2-adic valuation e-1. This verifies the completion for all e at once.
    check(sum(F(1,d) for d in chain)+F(1,1<<N)==1)
    for e,d in enumerate(chain,1):
        residue=d//2
        check(residue==1<<(e-1) and residue%d!=0)
        check(all(residue%a==0 for a in chain[:e-1]))
    a0=F(m,p)
    a1=F(len(projected),p)
    new=((r-1)*opt(a0,F(0))+opt(a1,F(0)))/r
    check(new==1-a0+F(m,r*p))
    check(new<1 and new>=F(1,2))
    print("Actual projected incidence exactly 1 on all",p*r,"points")
    print("Projection rows",len(projected),"dyadic prefix length",N,
          "nested value",new)
    return new


def local_check():
    ns=0
    for a,b in product([F(j,40) for j in range(81)],repeat=2):
        def H(c):
            delta=1-1/c
            return max(max(0,1+c*(a-1))+b/(1-min(a,delta)),1+c*(a+b-1))
        check(opt(a,b)==min(H(F(1)),H(F(2))))
        ns+=1
    for a0 in range(20):
        alpha=F(a0,20)
        for i in range(a0,25):
            a=F(i,20)
            for k in range(21-a0):
                real=F(k,20)
                for j in range(21):
                    b=F(j,20)
                    check(real/(1-alpha)<=opt(a,b)+2*max(0,real-b))
    print(ns,"checks of endpoint selection, and local defect tests passed")


if __name__=="__main__":
    check(example()==F(607,1147))
    local_check()
