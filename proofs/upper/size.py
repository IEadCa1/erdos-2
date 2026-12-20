"""Pure Python bound for systems with <= 10^7 moduli of rough degree >=4.

The positivity/monotonicity and first-moment checks, scalar cost and
degree/capacity calculations do not use a C++ checker or the graph saving.
"""
from fractions import Fraction as F
from math import prod
from scalar import P,c,law,mid_tail,schedule
from verify import elementary_checks,fmt
from audit import require
from degree import three
from fourth import fourth


def run():
    q,w=law(10001)
    require(all(w[m|1<<i]>=w[m] for m in range(2048) for i in range(11)),
            "non-monotone support weight")
    mu=sum(a*prod(F(2*p-1,p*(p-1)) if m>>j&1 else F(p-1,p)
                  for j,p in enumerate(P)) for m,a in enumerate(w))
    require(mu<F(613,100),"mean")
    print("Q lower",fmt(q[-1],False),"mean upper",fmt(mu),flush=True)
    rows=list(schedule(c))
    elementary_checks(rows)
    finite,middle,tail=mid_tail(c,w,rows)
    low,credit=three(w)
    print("Scalar uncensored upper",fmt(finite+middle+tail))
    print("Scalar refund lower",fmt(credit,False))
    J=finite+middle+tail-credit
    S3=low+middle+tail
    print("Scalar upper",fmt(J),"degree-three upper",fmt(S3))
    fourth(q[-1],J,S3,F(9,10))
    return q[-1],w,J


if __name__=="__main__":
    run()
