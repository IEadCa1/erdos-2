"""A local noncoverage test on a finite product of residue spaces.

All numbers in this file are exact. Budgets are expressed as sums over the
remaining pivot branches, not averages. No external dependencies.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt, prod


def _rational(x):
    if not isinstance(x, (int, Q, str)):
        raise TypeError("provide int, Fraction, or a rational string")
    a = Q(x)
    if a < 0:
        raise ValueError("negative budget")
    return a


def decompose(branches, budgets):
    """Return the remaining integer demand and the nonzero remainders."""
    if not isinstance(branches, int) or branches < 0:
        raise ValueError("integer branch count required")
    rest = []
    for x in budgets:
        q = _rational(x)
        branches -= q // 1
        if q % 1:
            rest.append(q % 1)
    return max(0, branches), tuple(rest)


def poisson_binomial(branches, budgets):
    """Independent integer rounding lower bound on total missed branches."""
    m, parts = decompose(branches, budgets)
    if not m:
        return Q(0)
    h = [Q(1)]
    for a in parts:
        # States j >= m have zero final payoff, so may be dropped.
        hh = [Q(0)] * min(len(h) + 1, m)
        for j, v in enumerate(h):
            hh[j] += v * (1-a)
            if j+1 < m:
                hh[j+1] += v * a
        h = hh
    return sum(((m-j)*x for j, x in enumerate(h)), Q(0))


def balanced(branches, budgets):
    """Minimise after raising each remainder to the largest one."""
    m, parts = decompose(branches, budgets)
    if not m:
        return Q(0)
    x = 1-max(parts, default=Q(0))
    b, a = divmod(len(parts), m)
    return (m-a)*x**b + a*x**(b+1)


def partition_bound(branches, budgets):
    """Sharp lower bound given only independence and per-group budgets.

    For unequal remainders this can take exponential time. The other two
    functions are alternatives when there are many distinct remainders.
    """
    m, parts = decompose(branches, budgets)
    if not m:
        return Q(0)
    if len(parts) <= m:
        return Q(m) - sum(parts, Q(0))
    factors = tuple(1-x for x in parts)
    if min(factors) == max(factors):
        b, a = divmod(len(parts), m)
        x = factors[0]
        return (m-a)*x**b + a*x**(b+1)
    if m == 1:
        return prod(factors)
    @lru_cache(None)
    def single(mask):
        if not mask:
            return Q(1)
        j = mask & -mask
        return factors[j.bit_length()-1] * single(mask ^ j)

    @lru_cache(None)
    def solve(mask, bins):
        if bins == 1:
            return single(mask)
        earliest = mask & -mask
        others = mask ^ earliest
        sub = others
        best = None
        while True:
            rest = others ^ sub
            if rest.bit_count() >= bins-1:
                cost = single(earliest | sub) + solve(rest, bins-1)
                if best is None or cost < best:
                    best = cost
            if not sub:
                return best
            sub = (sub-1) & others
    return solve((1 << len(parts))-1, m)


def lower_missed(pivot_size, removed, budgets, mixed=0, method=partition_bound):
    """Lower bound on missed probability. mixed is an upper probability."""
    if not isinstance(pivot_size, int) or pivot_size < 1:
        raise ValueError("pivot_size")
    if not isinstance(removed, int) or not 0 <= removed <= pivot_size:
        raise ValueError("removed")
    return max(Q(0), method(pivot_size-removed, budgets)/pivot_size
               - _rational(mixed))


def primes(start, n):
    ans = []
    while len(ans) < n:
        if all(start % i for i in range(2, isqrt(start)+1)):
            ans.append(start)
        start += 1
    return ans


def separation():
    p, k = 37, 28
    qs = primes(p+1, k)
    counts = [(3*q-1)//2 for q in qs]
    # Fix old coordinates at zero. Powers 2^e label distinct original rows.
    originals = [2**e*p*q for q, count in zip(qs, counts)
                 for e in range(3, 3+count)]
    if min(originals) < 10001 or len(set(originals)) != len(originals):
        raise ArithmeticError("invalid lifting")
    s = [Q(v,q) for v,q in zip(counts,qs)]
    old = sum(s, Q(0))/p
    pb = lower_missed(p,0,s,method=poisson_binomial)
    bound = lower_missed(p,0,s,method=balanced)
    base = lower_missed(p,0,[Q(3,2)]*k)
    if not (old > 1 and bound > base == Q(17,592) and pb > 0):
        raise ArithmeticError("separation failed")
    print(f"pivot {p}, satellite primes {qs[0]} to {qs[-1]}, {k} groups")
    print(f"{len(originals)} distinct lifts, smallest modulus {min(originals)}")
    print("old infimum > 1,", old*10**8//1, "x 10^-8 (rounded down)")
    print("new missed fraction >", base)
    print("new balanced bound >=", bound*10**8//1, "x 10^-8 (rounded down)")
    print("independent rounding bound >=", pb*10**8//1, "x 10^-8 (rounded down)")


def self_test():
    # Exhaustive small instances with integer cell counts. For fixed counts
    # within a group the worst union uses distinct values at each branch.
    checks = 0
    for p,qs in [(2,(3,5)), (3,(2,5)), (3,(2,2,2)), (4,(2,3))]:
        # Equal sizes denote separate abstract coordinates, so are allowed.
        tables = []
        for q in qs:
            d = {}
            for row in product(range(q+1), repeat=p):
                d.setdefault(sum(row),[]).append(row)
            tables.append(d)
        for counts in product(*(list(d) for d in tables)):
            budgets = [Q(n,q) for n,q in zip(counts,qs)]
            brute = min(sum(prod(q-r[j] for q,r in zip(qs,rows))
                            for j in range(p))
                        for rows in product(*(d[n] for d,n in zip(tables,counts))))
            exact = partition_bound(p, budgets)
            if (exact != Q(brute,prod(qs)) or
                    max(balanced(p,budgets),poisson_binomial(p,budgets)) > exact):
                raise ArithmeticError((p, qs, counts))
            checks += 1
    print(checks,"budget vectors checked by exhaustive allocation")


if __name__ == "__main__":
    self_test()
    separation()
