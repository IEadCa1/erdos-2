"""Use the same missed points on several different first digits.

This module checks two finite implications of the incidence inequalities
in INCIDENCE.md. They apply to actual moduli before prime compression.
A separate case uses the recorded projection from 73 onto 71.
"""

from bisect import bisect_left
from fractions import Fraction as F
from math import gcd

from axis_prices import END, K
from baseline import HERE, c, elementary_checks, fmt, require, schedule

PRICE = 10**12
N = 139
DELTA = F(11, 10**4)
PROJECTION = F(6, 10000)
MAXRATE = F(21, 10)
SMALL_END = 256


def rounded(value):
    return -(-value * PRICE // 1)


def factors(rows, omit):
    """U_p(k) and an upper price for 1/k times this factor."""
    rate = [F(1)] * (END + 1)
    for q, a, b in rows:
        if q > END:
            break
        if q != omit:
            r = F(b, b - a)
            require(1 < r <= MAXRATE and 32 * r <= q, "short prime rates")
            for v in range(q, END + 1, q):
                rate[v] *= r
    return [0] + [rounded(x / t) for t, x in enumerate(rate[1:], 1)]


def neighbors(p, rows, lower, limit=N):
    """Cap the mass charged to each index k after deleting all p-multiples."""
    require(p in (59, 61, 67) and p <= limit and lower > 0, "degree test")
    start = (K - 1) // p + 1
    price = factors(rows, p)
    divisors = [[] for _ in range(END + 1)]
    for x in range(1, END + 1):
        for m in range(x, END + 1, x):
            divisors[m].append(x)
    # alpha above SMALL_END either has at most one rate, or at least
    # two prime factors above 31. The bound for k at END splits at 3.
    last = rounded(max(MAXRATE / SMALL_END, MAXRATE**2 / (37 * 41)))
    outer = rounded(max(MAXRATE**2 / END, MAXRATE**3 / (37 * 41 * 43)))
    order = sorted(
        ((price[v], v) for v in range(1, SMALL_END + 1) if price[v] > last),
        reverse=True,
    )
    upper = [outer] * limit
    tested = 0
    for k in range(start, END + 1):
        if price[k] <= outer:
            continue
        d = k
        while d % p == 0:
            d //= p
        divs = divisors[d]
        partners = []
        for payment, alpha in order:
            ix = bisect_left(divs, (start + alpha - 1) // alpha)
            count = sum(gcd(d // g, alpha) == 1 for g in divs[ix:])
            # The self index k corresponds to g=d and alpha=k/d.
            if alpha == k // d:
                count -= 1
            require(count >= 0, "partner multiplicity")
            partners.extend([payment] * min(count, limit - 1 - len(partners)))
            if len(partners) == limit - 1:
                break
        partners.extend([last] * (limit - 1 - len(partners)))
        total = sum(partners)
        bound = price[k]
        for dropped in range(p - 1):
            den = PRICE * (p - 1 - dropped)
            bound = min(bound, (price[k] * total + den - 1) // den)
            total -= partners[dropped]
        require(bound > 0, "positive row cap")
        tested += 1
        if bound > outer:
            upper.append(bound)
    ordered = sorted(upper, reverse=True)
    amount = F(sum(ordered[:limit]), PRICE)
    print(
        "Prime",
        p,
        "tested",
        tested,
        "indices, total at",
        limit,
        "upper",
        fmt(amount),
        "needs above",
        fmt(p * lower, False),
        flush=True,
    )
    require(amount < p * lower, "incidence count")
    return amount


def singleton(p, rows):
    """Three single-row digits would constrain the entire uncovered set."""
    require(p in (71, 73) and N < 2 * p - 2, "at least three singles")
    start = (K - 1) // p + 1
    w = factors(rows, 73)
    require(
        max(MAXRATE**2 / END, MAXRATE**3 / (37 * 41 * 43)) < PROJECTION,
        "only small common moduli",
    )
    # For alpha >= 32 a small prime factor contributes at most 1/32
    # as soon as the product reaches 32. A single larger prime also
    # suffices, as checked in factors() and for q>END by MAXRATE.
    require(MAXRATE * 32 <= END, "large prime rate")
    den = PRICE * 32
    worst = F(-1)
    witness = None
    cases = 0
    for d in range(start, END + 1):
        if d % p == 0 or d % 73 == 0 or F(w[d], PRICE) <= PROJECTION:
            continue
        ds = [g for g in range(1, d + 1) if d % g == 0]
        if sum(g >= start for g in ds) < 3:
            continue
        cases += 1
        left = N - 3
        total = F()
        for a in range(1, 32):
            count = sum(a * g >= start and gcd(d // g, a) == 1 for g in ds)
            if a == 1:
                count -= 3
            require(count >= 0, "three distinct indices")
            take = min(count, left)
            total += F(take * w[d], PRICE * a)
            left -= take
        total += F(left * w[d], den)
        ratio = total / (p - 3)
        if ratio > worst:
            worst = ratio
            witness = d
    print(
        "Prime",
        p,
        "common moduli tested",
        cases,
        "worst modulus",
        witness,
        "mass upper",
        fmt(worst),
        "needs above",
        fmt(PROJECTION),
        flush=True,
    )
    require(witness is not None and 0 < worst < PROJECTION, "single-row obstruction")


def profile():
    values = list(map(int, (HERE / "omit73.txt").read_text(encoding="ascii").split()))
    require(
        len(values) == 21210 and all(0 < v < 500000 for v in values), "control profile"
    )
    params = dict(c, deltas_num=values)
    data = list(schedule(params))
    elementary_checks(data)
    require(
        max(F(b, b - a) for _, a, b in data) <= MAXRATE
        and F(c["delta_tail_den"], c["delta_tail_den"] - c["delta_tail_num"])
        <= MAXRATE,
        "large-prime rate",
    )
    return params, data


def test():
    base = list(schedule(c))
    elementary_checks(base)
    require(max(F(b, b - a) for _, a, b in base) <= MAXRATE, "original rates")
    _, tuned = profile()
    neighbors(59, base, F(542, 100000))
    neighbors(61, base, F(319, 100000))
    neighbors(67, tuned, DELTA)
    singleton(71, tuned)
    singleton(73, tuned)
    print("PASS finite price implications for the five primes from 59 to 73")


if __name__ == "__main__":
    test()
