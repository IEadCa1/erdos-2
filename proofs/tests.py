"""Lightweight exact identity checks and deliberately failing witnesses."""
from fractions import Fraction as F
from math import prod
from random import Random
from pathlib import Path
import sys

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/"upper"))
from audit import Ledger, require
from scalar import law, P, envelope


def reject(call):
    try:
        call()
    except (ValueError,ArithmeticError):
        return
    raise RuntimeError("bad witness accepted")


def polynomial_test(k):
    Q,W=law(k)
    probs=[prod(F(1,q) if t>>j&1 else F(q-1,q) for j,q in enumerate(P))
           for t in range(2048)]
    require(sum(a*b for a,b in zip(probs,W))==Q[-1],"mass identity")
    require(all(W[t+1]>=W[t] for t in range(0,2048,2)), "binary monotonicity")
    # Compare the regrouped sum of marginal increments with the W formula.
    # Here each hit is given exactly depth one, so this is finite.
    f=[F(3+t.bit_count()**3+sum(P[j] for j in range(11) if t>>j&1),37)
       for t in range(2048)]
    value=Q[-1]*f[0]
    for t in range(1,2048):
        j=(t&-t).bit_length()-1
        value+=Q[2047^t]*probs[t]*(f[t]-f[t^(1<<j)])/prod(F(q-1,q) for q in P[:j])
    require(value==sum(a*b*z for a,b,z in zip(probs,W,f)),"coefficient identity")
    print("Initial weights and telescoping verified at",k)
    return Q


def ledger_test(Q):
    reject(lambda: Ledger().record(0,((1,2),),((1,0),(2,0))))
    reject(lambda: Ledger().record(1,((1,2),),((1,0),(2,3))))
    reject(lambda: Ledger().record(1,((1025,1026),),((1025,0),(1026,0))))
    # Inconsistent constraints can still exceed the available capacity.
    ledger=Ledger()
    ledger.record(10**15,((1,2),),((1,0),(2,0)))
    reject(lambda: ledger.verify(13000,F(100),[10**12]*1024,Q))
    ledger=Ledger()
    ledger.record(1,((1,2),),((1,1),(2,1)))
    reject(lambda: ledger.verify(13000,F(1),[10**12]*1024,Q))
    print("Five invalid graph witnesses rejected")


def algebra_test():
    rng=Random(10001)
    q=[F(1,2),F(1,4),F(1,4)]
    p=5
    def B(v):
        return sum(q[i]*(v[i+1]-v[0]) for i in range(3))/p
    def K(x,v):
        return v[0]+x*B(v)
    def pos(x):
        return max(x,0)
    for _ in range(1000):
        x=F(rng.randrange(2,250),100)
        delta=F(rng.randrange(0,75),100)
        c=1/(1-delta)
        C=min(x,F(rng.randrange(0,200),100))
        z=x-C
        r=1/(1-min(z,delta))
        M,E,X=[[F(rng.randrange(-60,150),17) for i in range(4)] for j in range(3)]
        V=[m-e+s for m,e,s in zip(M,E,X)]
        combined=max(c*(z-delta)+K(c,V),c*pos(z-delta)+K(r,V))
        residual=combined-(c*pos(x-delta)+K(c,M))+(c*C+K(c,E))
        test=max(K(c,X)-c*pos(delta-x),
                 K(r,X)+c*min(C,pos(delta-z))-(c-r)*(B(M)-B(E)))
        require(residual==test,"residual identity")
    print("1000 exact Bellman algebra tests passed")


def envelope_test():
    raw=[(1,8),(2,3),(3,1),(9,2)]
    cubic=sum(y**3*t for y,t in raw)
    cap=envelope(cubic,raw)
    require(0<cap<=cubic,"cubic envelope")
    for j in range(1001):
        x=F(j,100)
        val=F(27,4)*x*x*sum(max(y-x,0)*t for y,t in raw)
        require(val<=cap,"sampled excess")
    reject(lambda: envelope(cubic-1,raw))
    print("Cubic piecewise extremum and missing mass check passed")


if __name__=="__main__":
    polynomial_test(10001)
    ledger_test(polynomial_test(13000))
    algebra_test()
    envelope_test()
    import check_crt
    check_crt.test()

