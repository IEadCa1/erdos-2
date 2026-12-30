"""Independent tests for choices shared by all rows and a price per d."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random

from baseline import S, require
from full_rows import price_rates, tests


def maxlines(values, prices):
    keep = []
    for y, r in zip(values, prices, strict=True):
        while len(keep) >= 2:
            (s, u), (t, v) = keep[-2:]
            if (s - t) * (v - r) < (t - y) * (u - v):
                break
            keep.pop()
        keep.append((y, r))
    return keep


def arithmetic():
    low, high = price_rates()
    rng = Random(16391)
    count = 0
    for _ in range(160):
        mass = [
            (rng.randrange(40), rng.randrange(1, 33), rng.randrange(60, 213))
            for _ in range(16)
        ]
        a = rng.randint(1, 12)
        values = []
        for j in range(107):
            receipts = 0
            for z, h, q in mass:
                charge = min(S * h * 12 // (32 * a), low[max(0, 2 * j - q)])
                part = (z >> 60) * charge + ((z % S) * charge >> 60)
                require(part == z * charge // S, "aggregate payment")
                receipts += part
            values.append(receipts * S // 4)
        keep = maxlines(values, high)
        pos = 0
        for cost in [0, 1, 3, 17, 180, 277, 10134, 10**10, 10**12, 10**14]:
            while (
                pos + 1 < len(keep)
                and keep[pos + 1][0] - cost * keep[pos + 1][1]
                >= keep[pos][0] - cost * keep[pos][1]
            ):
                pos += 1
            value = keep[pos][0] - cost * keep[pos][1]
            require(
                value == max(u - cost * v for u, v in zip(values, high)),
                "edge envelope",
            )
            count += 1
    for _ in range(500):
        z = rng.randrange(1 << 100)
        t = rng.randrange(S + 1)
        require(((z >> 60) * t + ((z % S) * t >> 60)) == z * t // S, "wide receipt")
    print("Envelope trials", count, "wide truncations", 500)


def reprice():
    rng = Random(491)
    strict = 0
    # All roots sharing the same clipping profile are evaluated together.
    for _ in range(440):
        base = range(2, rng.randint(4, 14))
        m = [d for d in base if rng.randrange(2)]
        if not m:
            continue
        columns = range(rng.randint(8, 31))
        labels = {
            (d, r): rng.randrange(d) for d in m for r in columns if rng.randrange(4)
        }
        B = rng.randint(2, 10)
        good = {
            d
            for d in m
            if max(
                Counter(c for (a, r), c in labels.items() if a == d).values(), default=0
            )
            >= B
        }
        costs = {r: F(rng.randint(1, 100), 100) for r in columns}
        caps = {r: F(rng.randint(1, 100), 100) for r in columns}
        raw = sum(
            costs[r] * min(caps[r] * len(m), sum((d, r) not in labels for d in m))
            for r in columns
        )

        def gain(d, p, costs=costs, caps=caps, columns=columns, B=B):
            return sum(min(costs[r] * caps[r], p) for r in columns) - p * d * (B - 1)

        payments = sorted(
            [
                max(gain(d, p) for p in (F(), *[costs[r] * caps[r] for r in columns]))
                for d in m
            ],
            reverse=True,
        )
        require(sum(payments[len(good) :]) <= raw, "drop the successful rows")
        strict += int(sum(payments) > raw)
    require(strict >= 1, "nonzero example")
    print("Random common-row demands", 440, "strict counting tests", strict)


def masks():
    for e in range(6):
        for a in range(4):
            for b in range(3):
                n = 2**e * 3**a * 5**b
                t = (e + 1) * (a + 1) * (b + 1)
                support = {
                    prod(v)
                    for v in product(
                        [2**i for i in range(e + 1)],
                        [3**j for j in range(a + 1)],
                        [5**k for k in range(b + 1)],
                    )
                }
                require(
                    len(support) == t and all(n % v == 0 for v in support), "divisors"
                )
                for m in (1, 2, 3, 4, 6, 8, 12):
                    count = sum(v >= 2 and v % m == 0 for v in support)
                    if count:
                        k = (12 * count + t - 1) // t
                        require(
                            count * 12 <= k * t and count * 12 > (k - 1) * t,
                            "eligibility",
                        )
    require(
        len(tests()) <= 500 and len(set(tests())) == len(tests()), "different demands"
    )
    print("Family specifications", len(tests()))


if __name__ == "__main__":
    arithmetic()
    reprice()
    masks()
    print("PASS complete residue classes, dynamic clipping and family counts")
