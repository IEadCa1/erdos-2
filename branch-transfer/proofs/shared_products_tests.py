"""Small exact checks of the convex incidence payment and the count search."""

from fractions import Fraction as F
from itertools import combinations
from math import comb
from random import Random

from baseline import S, require
from shared_products import HIGH, LOW, H, P, assess, hull, tariff


def price(n, s, x):
    return min(F(n - a, n) + x * F(comb(a, s), comb(n, s)) for a in range(n + 1))


def verify_local():
    count = 0
    for n in range(1, 11):
        for s in range(1, n + 1):
            proposed = tariff(n, s)
            for k in range(2 * H + 1):
                # Try every integer occupancy.
                expect = min(
                    (S * (n - a) * comb(n, s) + LOW[k] * n * comb(a, s))
                    // (n * comb(n, s))
                    for a in range(n + 1)
                )
                require(proposed[k] == expect, "lower tariff by enumeration")
                count += 1
    print("All integer occupancies", count)


def projections():
    nchecks = 0
    for t in range(1, 10):
        for n in range(1, t + 1):
            sets = list(combinations(range(t), n))
            for a in range(t + 1):
                seen = [sum(j < a for j in u) for u in sets]
                require(sum(seen) * t == len(sets) * n * a, "sampled occupancy mean")
                for s in range(1, n + 1):
                    require(
                        sum(comb(j, s) for j in seen) * comb(t, s)
                        == len(sets) * comb(n, s) * comb(a, s),
                        "sampled subset mean",
                    )
                    nchecks += 1
    print("Uniform subsamples and all subset means", nchecks)


def debits():
    rng = Random(34122)
    paid = 0
    for _ in range(540):
        t = rng.randint(1, 12)
        s = rng.randint(1, t)
        l = rng.randint(1, 16)
        col = [rng.randrange(1 << t) for _ in range(l)]
        masks = [sum(1 << i for i in s0) for s0 in combinations(range(t), s)]
        beta = [sum(int((u & v) == u) for v in col) for u in masks]
        num = max(beta)
        total = sum(comb(x.bit_count(), s) for x in col)
        require(total == sum(beta) <= num * comb(t, s), "common smooth rows")
        # Independently vary the activation chances of the rough columns.
        wage = F(rng.randint(0, 14), 7)
        full = F()
        debit = F()
        short = F()
        for x in col:
            prob = F(rng.randint(1, 13), 13)
            cutoff = F(rng.randint(1, 8), 8)
            n = rng.randint(s, t)
            amount = prob * min(cutoff, price(n, s, wage / prob))
            missing = prob * F(t - x.bit_count(), t)
            full += amount
            debit += max(F(0), amount - missing)
            short += missing
        require(
            debit <= num * wage and full <= short + debit, "each product billed once"
        )
        paid += 1
    print("Random small rectangles with varied exposure", paid)


def bills():
    rng = Random(78207)
    count = 0
    for i in range(360):
        x = sorted([rng.randrange(1 << 56) for _ in HIGH], reverse=True)
        w = rng.randrange(1, 1 << 59)
        raw = [(w * r, v * P) for r, v in zip(HIGH, x)]
        kept = hull(x, w)
        for b in [0, 1, 2, 313, 3 * 10**6, 4 * 10**10, 5 * 10**16]:

            def best(q, b=b):
                return max([0] + [y - p * b for p, y in q])

            require(best(raw) == best(kept), "trial filtering")
            count += 1
        p = rng.randint(0, x[0])
        y, d = assess([kept], p)
        require(
            best(raw, y) <= p * P and (not y or d == best(raw, y - 1) - p * P > 0),
            "last column",
        )
    print("All trials versus selected lines", count)


if __name__ == "__main__":
    verify_local()
    projections()
    debits()
    bills()
    print("PASS shared smooth rows and the convex incidence bound")
