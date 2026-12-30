"""Pay for the same retained cofactor only once across cylinder estimates.

The input lists integer multipliers. Every cylinder cap and every positive
transfer is regenerated. No optimizer or recorded LP value enters the proof.
"""

import gzip
from collections import Counter
from fractions import Fraction as F
from math import gcd

from baseline import HERE, c, elementary_checks, fmt, require, schedule
from incidence import MAXRATE, profile
from incidence_iter import SCALE, ceil, direct
from omitted_extension import LOW, NEW

R = 10**8
TESTS = {
    37: (42200, 999),
    41: (33200, 999),
    43: (29000, 999),
    47: (21800, 999),
    53: (12800, 999),
    59: (5420, 659),
    61: (3190, 499),
    67: (1100, 299),
    71: (790, 269),
    73: (1029, 329),
}


def bounds(p, n, beta, rows):
    T, A = (30000, 600) if p <= 61 else ((60000, 900) if p == 67 else (105000, 1200))
    return direct(rows, p, beta, n, T, A, export=True)


def read():
    out = {}
    with gzip.open(HERE / "incident-shares.txt.gz", "rt", encoding="ascii") as stream:
        code, num = stream.readline().split()
        require(code == "C90-shares-1" and int(num) == len(TESTS), "parameter profile")
        for p, (_, n) in TESTS.items():
            q, m, k = map(int, stream.readline().split())
            require((p, n) == (q, m) and 0 < k <= 6000, "prime parameters")
            shares = [tuple(map(int, stream.readline().split())) for _ in range(k)]
            require(
                len(set(shares)) == k and all(len(row) == 3 for row in shares),
                "row format",
            )
            out[p] = shares
        require(not stream.read().strip(), "trailing data")
    return out


def eligible(div, a, start):
    for g in range(1, div + 1):
        if div % g == 0 and g * a >= start and gcd(div // g, a) == 1:
            yield g * a


def transfers(d, cut, grid, p, start):
    C, w, seq, last, outside = grid
    limit = len(C) - 1
    require(
        cut >= ceil(C[d], p) and cut >= ceil(w[d] * last, SCALE),
        "all remaining contacts",
    )
    div = [g for g in range(1, d + 1) if d % g == 0]
    for a in seq:
        value = ceil(w[d] * w[a], SCALE)
        if value <= cut:
            break
        if d * a <= limit:
            value = min(value, C[d * a])
        value = min(value, C[d])
        if value <= cut:
            continue
        for g in div:
            k = g * a
            if k >= start and gcd(d // g, a) == 1:
                require(gcd(d, k) == g, "cofactor parametrization")
                v = min(value, C[k] if k <= limit else outside)
                if v > cut:
                    yield k, v - cut


def proof(p, n, beta, rows, shares):
    grid = bounds(p, n, beta, rows)
    C, w, seq, _last, outside = grid
    T = len(w) - 1
    start = 1 + 10000 // p
    omit = 73 if p == 71 else p
    mass = int(beta * SCALE)
    require(
        mass == beta * SCALE and all(w[a] <= w[seq[i]] for i, a in enumerate(seq[1:])),
        "upper cap order",
    )
    common = max(outside, ceil(mass, p))
    adjustment = Counter()
    incoming = Counter()
    count = 0
    for d, h, q in shares:
        require(
            start <= d <= T and d % omit != 0 and 0 < h <= SCALE and 0 < q <= R,
            "valid share",
        )
        incoming[d] += q
        require(incoming[d] <= R, "total share at a cofactor")
        adjustment[d] += q * (n * h - p * C[d])
        for k, v in transfers(d, h, grid, p, start):
            require(k % omit != 0 and k >= start, "projected cofactor")
            adjustment[k] += q * v
            count += 1
    keys = set(adjustment) | {
        i for i in range(start, T + 1) if i % omit and C[i] > common
    }
    floor = p * R * common
    costs = [floor] * n
    for k in keys:
        base = max(common, C[k]) if k <= T else common
        value = p * R * base + adjustment[k]
        require(value >= 0, "nonnegative posted price")
        if value > floor:
            costs.append(value)
    costs.sort(reverse=True)
    top = sum(costs[:n])
    endpoint = F(top, p * p * R * SCALE)
    print(
        "Shared price prime",
        p,
        "rows required",
        n + 1,
        "transfers",
        count,
        "upper",
        fmt(endpoint),
        "target",
        fmt(beta, False),
        flush=True,
    )
    require(endpoint < beta, "joint cylinder prices")
    return endpoint


def main():
    original = list(schedule(c))
    elementary_checks(original)
    _, tuned = profile()
    require(
        LOW == F(TESTS[71][0], 10**6)
        and NEW == F(TESTS[73][0], 10**6)
        and MAXRATE >= F(1000, 489),
        "extension bounds",
    )
    data = read()
    for p, (l, n) in TESTS.items():
        proof(p, n, F(l, 10**6), original if p <= 61 else tuned, data[p])
    print("PASS shared cofactor counts under the recorded prime omission inequalities")


if __name__ == "__main__":
    main()
