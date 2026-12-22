"""Replay the uniform comparison at a fixed threshold. Python 3.10+."""

from pathlib import Path
from fractions import Fraction as F

from scalar import c, P
def require(ok,msg):
    if not ok:raise ArithmeticError(msg)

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


def fmt(v,upper=True):
    x = -(-v*10**16//1) if upper else v*10**16//1
    return "%d.%016d"%divmod(x,10**16)
