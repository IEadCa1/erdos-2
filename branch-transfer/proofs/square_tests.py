"""Small exhaustive tests for the extra square-prime credits in ONE_SQUARE.md."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from random import Random


def check(ok, why):
    if not ok:
        raise ValueError(why)


def column(l, j, old, threshold, square):
    if square and (not j or not l):
        return F()

    def prefix(x, y):
        return sum(comb(x, i) for i in range(y + 1))

    begin = prefix(l - 1, j - 2) + (1 << l) if square else prefix(l, j - 1)
    count = comb(l - 1, j - 1) if square else comb(l, j)
    check(count > 0, "layer")
    return min(F(1), max(F(), F((begin + count) * old - threshold, old * count)))


def full(degrees, t, cut):
    return max(F(), t * prod(d + 1 for d in degrees) - cut)


def values(degrees, t, cut):
    # Keyed by set of forced primes and the distinguished square, if any.
    out = {}
    n = len(degrees)
    repeated = [i for i, d in enumerate(degrees) if d > 1]
    sq = repeated[0] if len(repeated) == 1 else None
    for j in range(2, n + 1):
        u = column(n, j, t, cut, False)
        s = column(n, j, t, cut, True)
        for z in combinations(range(n), j):
            out[z, None] = t * u
            if sq in z:
                out[z, sq] = t * s
    return out


def local():
    count = tickets = transitions = 0
    for l in range(6):
        for ds in product((1, 2, 3), repeat=l):
            for t in (1, 4):
                for threshold in (0, 2, 5, 11, 19, 23, 31, 36, 53, 73, 118):
                    x = F(threshold, 2)
                    p = values(ds, t, x)
                    cost = full(ds, t, x)
                    check(
                        sum(p.values()) <= cost
                        and all(0 <= z <= t for z in p.values()),
                        "local allocation",
                    )
                    count += 1
                    tickets += len(p)
                    for e in (1, 2, 4):
                        next_ds = ds + (e,)
                        q = values(next_ds, t, x)
                        # The positive variations bound every possible fixed set
                        # of missing objects, even if the old square disappears.
                        rise = sum(max(0, v - p.get(k, 0)) for k, v in q.items())
                        check(rise <= full(next_ds, t, x) - cost, "retained increase")
                        transitions += 1
    print(
        "Square allocations",
        count,
        "layers and subsets",
        tickets,
        "marked transitions",
        transitions,
    )


def telescoping():
    checks = 0
    for l, t, j0 in product(range(1, 19), (1, 13, 57), (2, 3)):
        h = t << l
        for v in (F(0), F(3 * h, 7), F(h), F(11 * h, 9), F(3 * h, 2), F(5 * h, 2)):
            amount = 0
            for j in range(j0, l + 1):
                x = column(l, j, t, v, True)
                amount += x * t * comb(l - 1, j - 1)
                check(
                    x <= column(l + 1, j, t, v, True)
                    and x <= column(l, j, t + 1, v, True),
                    "source monotonicity",
                )
            first = sum(comb(l - 1, j) for j in range(j0 - 1))
            check(
                amount == max(0, h + h // 2 - v) - max(0, h + t * first - v),
                "square subtotal",
            )
            checks += 1
    print("Repeated subtotals and monotonicity", checks)


def transitions(rates):
    # Exact probabilities, no log aggregation. The last variable is the
    # additive log of the chosen factors, with deliberately tiny bins.
    before = Counter({(0, 0, 0, 0): F(1)})
    for p, c, h, b in rates:
        after = Counter()
        one = c * F(p - 1, p * p)
        for (state, l, j, v), m in before.items():
            after[state, l, j, v] += m * (1 - c / p)
            after[state, l + 1, j, v] += m * one
            after[state, l + 1, j + 1, v + h] += m * one
            if not state:
                after[1, l + 1, j + 1, v + b] += m * c / (p * p)
        before = after
    return before


def brute(rates):
    out = Counter()
    for e in product(range(3), repeat=len(rates)):
        if e.count(2) > 1:
            continue
        probability = prod(
            [1 - c / p, c * F(p - 1, p * p), c / F(p * p)][a]
            for a, (p, c, u, v) in zip(e, rates)
        )
        keys = [k for k, v in enumerate(e) if v == 1]
        hit = len(keys) + e.count(2)
        cost = sum(row[3] for row, a in zip(rates, e) if a == 2)
        for bits in product(range(2), repeat=len(keys)):
            chosen = sum(rates[k][2] * b for k, b in zip(keys, bits))
            out[e.count(2), hit, sum(bits) + e.count(2), chosen + cost] += probability
    return out


def rough():
    rng = Random(50102)
    total = 0
    for j in range(2, 8):
        rows = [
            (p, F(rng.randrange(101, 190), 100), rng.randint(1, 8), rng.randint(17, 30))
            for p in [37, 41, 43, 47, 53, 59, 61][:j]
        ]
        a = transitions(rows)
        b = brute(rows)
        check(a == b, "history distribution")
        total += len(a)
    print("Exact log and degree bins", total)


if __name__ == "__main__":
    local()
    telescoping()
    rough()
    print("PASS two lists, marked increases and exact square histories")
