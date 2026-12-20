"""Product-packing consequences for all distinct covering systems.

The Chebyshev estimate for primes after 10^7 is proved in Note 02, ?11.
No input parameter schedule is used here.
"""
from fractions import Fraction as F
from math import isqrt
from branches import lower_missed, poisson_binomial, balanced, primes


def prime_tail():
    P=10**7
    sieve=bytearray(P+1)
    degree=0
    n=0
    unit=2**100
    m3=unit
    after31=unit
    for p in range(2,P+1):
        if sieve[p]: continue
        if p<=isqrt(P):
            sieve[p*p::p]=bytes([1])*((P-p*p)//p+1)
        n+=1
        degree+=p.bit_length()-1
        den=(p-1)**3
        factor=7*p*p-2*p+1
        m3+=(m3*factor+den-1)//den
        if p>=37:
            after31+=(after31*factor+den-1)//den
    if n!=664579 or degree!=14094680:
        raise ArithmeticError("prime sieve")
    multiplier=F(32,27)/(169*(26-2*F(7001,1000))*n*n)
    return multiplier*m3/unit, multiplier*after31/unit


def certificate():
    full,conditional=prime_tail()
    print("Full missed mass ceiling x 10^-16:",-(-full*10**16//1))
    print("Conditional tail ceiling for multiplicity one x 10^-16:",
          -(-conditional*10**16//1))
    if full>=F(1049,10**9):
        raise ArithmeticError("full tail")
    qs=primes(41,28)
    budgets=[F((3*q-1)//2,q) for q in qs]
    gap=F(17,592)
    mixed=F(1,100)
    if lower_missed(37,0,budgets,method=balanced)<=gap:
        raise ArithmeticError("packing gap")
    if full/(gap-mixed)>=F(57,10**6) or conditional*256**3>=F(66,10**5):
        raise ArithmeticError("fibre bounds")
    print("At most 57 parts per million of old fibres can have the specified profile.")
    print("Such a fibre needs more than 256 compatible lifts at some tail modulus.")


if __name__=="__main__":
    certificate()
