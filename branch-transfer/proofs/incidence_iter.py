"""Propagate simultaneous coverage requirements to intersections of cylinders.

Each scale represents an upper bound on ONE cylinder, including the same
missed set on every first digit. No iteration assumes independence of hits.
"""

from bisect import bisect_left
from fractions import Fraction as F
from math import gcd

from baseline import c, elementary_checks, fmt, require, schedule
from incidence import MAXRATE, profile

SCALE = 10**14


def ceil(a, b):
    return (a + b - 1) // b


def upper(x):
    return ceil(x.numerator * SCALE, x.denominator)


def prices(rows, omit, limit):
    rates = [F(1)] * (limit + 1)
    for p, a, b in rows:
        if p > limit:
            break
        if p != omit:
            u = F(b, b - a)
            require(1 <= u <= MAXRATE and 32 * u <= p, "one factor per later prime")
            for i in range(p, limit + 1, p):
                rates[i] *= u
    return [0] + [upper(rates[i] / i) for i in range(1, limit + 1)]


def after_deletions(ordered, groups):
    """Skip the largest j contacts. At least groups-j digits remain."""
    require(len(ordered) >= groups >= 1, "positive number of labels")
    t = sum(ordered)
    best = ceil(t, groups)
    for j in range(1, groups):
        t -= ordered[j - 1]
        best = min(best, ceil(t, groups - j))
    return best


def direct(rows, p, beta, n, T, A, *, export=False):
    """Disprove the hypothesis of at most n rows divisible by p.

    The deleted coordinate is ordinary except at 71. There the prime
    73 of the original system is read on a separate coordinate of size
    71. The coordinate for lifting the deleted rows stays independent.
    """
    require(
        p in (37, 41, 43, 47, 53, 59, 61, 67, 71, 73)
        and T >= A >= 256
        and beta > 0
        and n >= p,
        "parameters",
    )
    omitted = 73 if p == 71 else p
    start = 10000 // p + 1
    if p == 71:
        require(
            start == 141 and 71 < start <= 2 * 71 and 73 < start,
            "projected cofactor floor",
        )
    cap = prices(rows, omitted, T)
    mass = upper(beta)
    require(F(mass, SCALE) == beta, "exact normalization")
    divisors = [[] for d in range(T + 1)]
    for g in range(1, T + 1):
        for d in range(g, T + 1, g):
            divisors[d].append(g)
    last = upper(max(MAXRATE / A, F(1, 32**2)))
    outer = upper(max(MAXRATE**2 / T, F(1, 32**3)))
    seq = sorted(
        (a for a in range(1, A + 1) if cap[a] > last and a % omitted),
        key=cap.__getitem__,
        reverse=True,
    )
    C = [min(v, mass) for v in cap]
    improved = 0
    for d in range(T, start - 1, -1):
        if d % omitted == 0 or 7 * cap[d] <= outer:
            continue
        # A label with a higher p-digit costs C[d]/p. For the ordinary
        # translated cylinders, alpha outside seq costs cap[d]*last.
        outside = max(ceil(cap[d] * last, SCALE), ceil(C[d], p))
        if n * outside >= C[d] * p:
            continue
        chosen = []
        div = divisors[d]
        for a in seq:
            bound = ceil(cap[d] * cap[a], SCALE)
            if bound <= outside or (len(chosen) == n and bound <= chosen[-1]):
                break
            if a * d <= T:
                bound = min(bound, C[a * d])
            if bound <= outside:
                continue
            pos = bisect_left(div, ceil(start, a))
            count = sum(gcd(d // g, a) == 1 for g in div[pos:])
            if count:
                chosen.extend([bound] * min(count, n))
                if len(chosen) >= n:
                    chosen.sort(reverse=True)
                    del chosen[n:]
        chosen.sort(reverse=True)
        chosen.extend([outside] * (n - len(chosen)))
        value = after_deletions(chosen, p)
        if value < C[d]:
            C[d] = value
            improved += 1
    # At d=1 use all of the cylinder table and no truncation at A.
    outside = max(outer, ceil(mass, p))
    z = sorted(
        [C[d] for d in range(start, T + 1) if d % omitted and C[d] > outside]
        + [outside] * n,
        reverse=True,
    )[:n]
    final = F(after_deletions(z, p), SCALE)
    print(
        "Prime",
        p,
        "hypothesis",
        n,
        "tightened cylinders",
        improved,
        "upper",
        fmt(final),
        "needed",
        fmt(beta, False),
        flush=True,
    )
    if export:
        return C, cap, seq, last, outer
    require(final < beta, "inconclusive cylinder bound")
    return final


def run():
    original = list(schedule(c))
    elementary_checks(original)
    _, adjusted = profile()
    for p, lower, limit, domain, span in REQUESTS:
        direct(
            original if p <= 61 else adjusted,
            p,
            F(lower, 10**6) if p == 71 else F(lower, 10**5),
            limit,
            domain,
            span,
        )
    print("PASS under the cylinder recurrence and the omitted-prime bounds")


REQUESTS = (
    (37, 4220, 919, 30000, 600),
    (41, 3320, 899, 30000, 600),
    (43, 2900, 849, 30000, 600),
    (47, 2180, 779, 30000, 600),
    (53, 1280, 639, 30000, 600),
    (59, 542, 459, 30000, 600),
    (61, 319, 379, 30000, 600),
    (67, 110, 249, 60000, 888),
    (71, 645, 219, 105000, 1200),
    (73, 85, 249, 60000, 888),
)
if __name__ == "__main__":
    run()
