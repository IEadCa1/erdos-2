"""A second deletion calculation from the upstream joint root table.

Supports no additional numerical assumption. A grid can suppress any
subset of old odd primes and cap the binary depth. A single composite
divisibility test can also be embedded in a longer binary chain.
See SPREAD.md.
"""

from fractions import Fraction as F
from math import prod
from functools import lru_cache
from baseline import tower, P, c, sub, require
from initial import STANDARD


def split(code):
    b = abs(code)
    a = (b & -b).bit_length() - 1
    q = b >> a
    odd = [p for p in P[1:] if q % p == 0]
    if prod(odd) != q:
        return None
    deleted = sum(1 << P.index(p) for p in odd)
    if code < 0 or b in P or q == 1:
        return a, deleted, 0
    if a >= 2 and len(odd) == 1 and q <= 1 << a:
        return a, 0, q
    return None


@lru_cache(None)
def avoidance(code):
    """Rebuild the avoidance polynomial and the initial weights.
    The argument at a mask T uses Q(P without T)."""
    from spread import old_multiples

    a, removed, fold = split(code)
    allowed = STANDARD.masses(10001, 0)[1]
    drop = old_multiples(abs(code) if fold else (1 << a))[1::2] if a else [F(0)] * 1024
    even = [u - v for u, v in zip(allowed, drop)]
    require(min(even) >= 0, "available masses after deletion")
    Q = STANDARD.law(10001)[0]
    odd = Q[::2]
    # Use the unmodified Q on odd subsets. On a set containing
    # 2 the recurrence contains exactly one even row in each term.
    compl = [None] * 2048
    weights = [F(0)] * 2048
    full = 2047 ^ removed
    for t in sub(full >> 1):
        left = full ^ ((t << 1) | 1)
        compl[t * 2 + 1] = Q[left]
        compl[t * 2] = Q[left] - sum(even[s] * odd[(left >> 1) ^ s] for s in sub(left >> 1))
    for t in range(2048):
        if t & removed:
            compl[t] = compl[t & ~removed]
            continue
        r = compl[t]
        miss = F(1)
        for j, p in enumerate(P):
            bit = 1 << j
            if removed & bit:
                continue
            if t & bit:
                break
            miss *= F(p - 1, p)
            r -= (compl[t | bit] - compl[t]) / (p * miss)
        require(0 < r <= compl[t] <= 1, "positive reduced weights")
        weights[t] = r
    return compl, weights


class Joint:
    def __init__(self, table):
        (count, unit, slope, depth, flag), hi = table
        require(
            (count, unit, depth, flag) == (2098581, 10**11, 28, 0)
            and len(hi) == 1024
            and slope > 0
            and all(len(h) == 2 * (depth + 1) and min(h) >= 0 for h in hi),
            "joint root data",
        )
        self.cap = depth
        self.mom = [mean * slope / unit for mean in STANDARD.moments()]
        self.price = [
            [(e + 1) * mean - F(row[depth + 1 + e], unit) for e in range(depth + 1)]
            for mean, row in zip(self.mom, hi)
        ]
        require(min(map(min, self.price)) >= 0, "joint upper costs")
        self.positive = [
            sum(row[e] / (2 << e) for e in range(1, depth + 1)) + mean * F(depth + 3, 2 << depth)
            for row, mean in zip(self.price, self.mom)
        ]

    def folded(self, a, p):
        # At positive p-power j and binary exponent e>=a the new
        # binary exponent is r=e+a*j. The weights relative to the
        # p-miss in the table are p^(-j) / 2^(e+1).
        D = self.cap
        laws = [
            sum((F(1, p**j * (2 << (r - a * j))) for j in range(1, (r - a) // a + 1)), F(0))
            for r in range(D + 1)
        ]
        # Sum of (e+1+a*j) over all terms, including those off the table.
        mean = F(1, 1 << a) * (F(a + 2, p - 1) + F(a * p, (p - 1) ** 2))
        left = mean - sum((r + 1) * w for r, w in enumerate(laws))
        require(left >= 0, "binary embedding tail")
        return laws, left

    def upper(self, code):
        a, removed, p = split(code)
        require(0 <= a <= self.cap, "binary depth")
        comp, weights = avoidance(code)
        normal = prod(F(r, r - 1) for i, r in enumerate(P) if removed >> i & 1)
        if p:
            laws, left = self.folded(a, p)
            bit = 1 << (P.index(p) - 1)
        total = F(0)
        for t, row in enumerate(self.price):
            if 2 * t & removed:
                continue
            plus = self.positive[t]
            if a and not p:
                # The tail e>=a is identical to depth a-1.
                plus = sum(row[e] / (2 << e) for e in range(1, a)) + row[a - 1] / (1 << a)
            if p and t & bit:
                u = t ^ bit
                plus = sum(row[e] / (2 << e) for e in range(1, a))
                plus += sum(x * y for x, y in zip(self.price[u], laws)) + self.mom[u] * left
            total += normal * (weights[2 * t] * row[0] / 2 + weights[2 * t + 1] * plus)
        return comp, total


def evaluate(folder):
    (folder / "deltas.txt").write_text(" ".join(map(str, c["deltas_num"])), encoding="ascii")
    return Joint(tower(folder, 10001, False))
