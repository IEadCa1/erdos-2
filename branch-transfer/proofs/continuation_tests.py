"""Finite controls for the continuation and its use of a single new column.

These checks use exact rationals and bounded examples. The general estimates
are in CONTINUATION.md. The scalar supplement itself runs in continuation.py.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import prod
from random import Random

from baseline import c as base_rates, require, schedule
from continuation import STANDARD_RATES, history_law


def phi(a, B, c):
    return max(
        max(0, 1 + c * (a - 1)) + min(c, 1 / (1 - a) if a < 1 else c) * B,
        1 + c * (a + B - 1),
    )


def finite():
    # The three primes occur to first powers only, with all seven supports.
    ps = [3, 5, 7]
    controls = [F(4, 3), F(7, 4), F(11, 6)]

    @lru_cache(None)
    def value(pos, last, list0):
        if pos == last:
            return F(0)
        p = ps[pos]
        a = F(list0[1], p)
        miss = list0[::2]
        full = tuple(x + y for x, y in zip(miss, list0[1::2]))
        base = value(pos + 1, last, miss)
        gain = (value(pos + 1, last, full) - base) / p
        return base + phi(a, gain, controls[pos])

    tab = {}
    for v in product(range(3), repeat=7):
        row = (0,) + v
        a = value(0, 2, row[:4])
        b = value(0, 3, row)
        require(0 <= a <= b, "monotone extension")
        tab[v] = (a, b, b - a)
    tests = 0
    for v, score in tab.items():
        for i in range(7):
            if v[i] == 2:
                continue
            w = list(v)
            w[i] += 1
            hi = tab[tuple(w)]
            require(hi[2] >= score[2], "monotone increase")
            tests += 1
    # Ordered charges telescope even though the difference need not have
    # increasing differences. Some columns are paired to both horizons.
    rng = Random(103)
    for _ in range(500):
        items = [(t, rng.randrange(5)) for t in range(7) for repeat in range(2)]
        items.sort(key=lambda row: row[1])
        old, new = F(0), F(0)
        groups = [F(0)] * 5
        v = [0] * 7
        for t, level in items:
            v[t] += 1
            a, b, _ = tab[tuple(v)]
            diff = (b - new) - (a - old)
            require(diff >= 0, "individual ordered increase")
            groups[level] += diff
            old, new = a, b
        left = sum(x / 2**j for j, x in enumerate(groups))
        right = (
            sum(sum(groups[: j + 1]) / 2 ** (j + 1) for j in range(4))
            + sum(groups) / 16
        )
        require(left == right, "binary geometric sum")
    return tests


def derivative():
    q = F(2)
    differences = [phi(F(x, 5), F(1, 5), q) - phi(F(x, 5), F(0), q) for x in (2, 3, 4)]
    require(differences == [F(1, 3), F(2, 5), F(2, 5)], "difference can lack convexity")
    count = 0
    for c in (F(1), F(6, 5), F(5, 3), F(2), F(11, 4)):
        for i in range(32):
            a = F(i, 20)
            change = [
                phi(a + F(1, 13), F(j, 16), c) - phi(a, F(j, 16), c) for j in range(26)
            ]
            require(
                0 <= change[0] and change[-1] <= c / 13 and change == sorted(change),
                "one added column",
            )
            count += len(change)
    return count


def histories():
    # Alternative enumeration by exact support, without extending a divisor list.
    params = dict(base_rates, deltas_num=list(map(int, STANDARD_RATES.read_text().split())))
    factors = [(p, F(1)) for p in (2, 3, 5, 7, 13, 17, 19, 23, 29, 31, 37, 41, 43)]
    for q, a, b in schedule(params):
        if q >= 103:
            break
        if q > 43:
            factors.append((q, F(b, b - a)))
    want, tail = history_law(factors)
    miss = prod(1 - x / q for q, x in factors)
    ans = defaultdict(F)
    checked = 0

    def positive(active, h, n, weight):
        nonlocal checked
        if not active:
            k = sum(n % j == 0 for j in range(1, 121))
            ans[h, k] += weight
            checked += 1
            return
        p, x = active[0]
        for d in range(2, 54 // h + 1):
            v = x * (p - 1) / p**d / (1 - x / p)
            positive(active[1:], h * d, n * p ** (d - 1), weight * v)

    for d in range(3, 55):
        for r in range(5):
            if d * (1 << r) > 54:
                break
            for active in combinations(factors, r):
                positive(active, d, 11 ** (d - 1), F(10, 11**d) * miss)
    require(
        ans == want and sum(ans.values()) + tail == F(1, 121),
        "prime 103 conditional law",
    )
    return checked


def blocks():
    # The geometric depth is capped at two in these miniature comparisons.
    # No approximation in h or in the branch test.
    ps = (5, 7, 11, 13, 17, 19)
    rates = (F(4, 3), F(4, 3), F(5, 3), F(5, 3), F(2), F(2))
    steps = len(ps)
    cutoff = 2

    def B(row, p):
        return ((p - 1) * row[1] + row[2] - p * row[0]) / (p * p)

    @lru_cache(None)
    def joint(i, h, start):
        if i == start:
            return F(0)
        p = ps[i]
        vs = [joint(i + 1, h * d, start) for d in (1, 2, 3)]
        return vs[0] + phi(F(h, p - 1), B(vs, p), rates[i])

    def product_rate(i):
        return prod(1 + r / (p - 1) for r, p in zip(rates[i:], ps[i:]))

    def rate(p, c, h, prod):
        if h * prod <= p - 1 and c * h < (c - 1) * (p - 1):
            return F(p - 1, p - 1 - h)
        return c

    def charge(p, c, h):
        return max(F(0), 1 + c * (F(h, p - 1) - 1))

    @lru_cache(None)
    def direct(i, h):
        if i == steps:
            return F(0)
        p = ps[i]
        c = rates[i]
        r = rate(p, c, h, product_rate(i + 1))
        v = [direct(i + 1, h * d) for d in (1, 2, 3)]
        return (charge(p, c, h) if i >= cutoff else 0) + v[0] + r * B(v, p)

    @lru_cache(None)
    def grouped(i, h):
        if i == steps:
            return F(0)
        if h > 2000:
            return (product_rate(i) - 1) * h
        p = ps[i]
        c = rates[i]
        r = rate(p, c, h, product_rate(i))
        require(2 * r < p, "probability")
        no = grouped(i + 2, h)
        yes = ((p - 1) * grouped(i, 2 * h) + grouped(i, 3 * h)) / p
        budget = 2 * charge(p, c, h) if i >= cutoff else 0
        return min(
            (product_rate(i) - 1) * h, budget + no + 2 * r * max(0, yes - no) / p
        )

    for h in range(1, 45):
        for i in (0, 2, 4):
            diff = joint(i, h, steps) - (joint(i, h, cutoff) if i < cutoff else F(0))
            require(
                0 <= diff <= direct(i, h) <= grouped(i, h), "block upper comparison"
            )
    return 132


if __name__ == "__main__":
    print("One-column slope checks", derivative())
    print("Monotone finite extensions", finite())
    print("Individual histories through 101", histories())
    print("Short blocks and joint trial comparisons", blocks())
    print("PASS increasing continuation, marked histories and first-hit bounds")
