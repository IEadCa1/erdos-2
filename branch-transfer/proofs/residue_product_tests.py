"""Independent small checks for uniform and row-wise color agreements."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from random import Random

from baseline import S, require
from residue_products import grid, mono
from shared_products import LOW


def partitions(n, r):
    if r == 1:
        yield (n,)
        return
    for a in range(n + 1):
        for rest in partitions(n - a, r - 1):
            yield (a, *rest)


def thresholds():
    count = tariffs = 0
    for m in range(1, 6):
        for s in range(1, 7):
            C = []
            for a in range(14):
                x = min(sum(comb(k, s) for k in p) for p in partitions(a, m))
                C.append(x)
                require(mono(a, m, s) == x, "composition")
                if a:
                    require(
                        C[a] - C[a - 1] == comb((a - 1) // m, s - 1),
                        "one more occurrence",
                    )
                count += 1
            for n in range((s - 1) * m + 1, 14):
                price = grid(n, m, s)
                q = comb(n, s)
                for j, t in enumerate(LOW):
                    best = min(
                        (S * (n - a) * q + t * n * C[a]) // (n * q)
                        for a in range(n + 1)
                    )
                    require(price[j] == best, "exhaustive cost")
                    tariffs += 1
    print("Minima over compositions", count, "tariff checks", tariffs)


def color_subsamples():
    count = 0
    for m in range(2, 5):
        for t in range(1, 8):
            for shape in partitions(t, m + 1):
                for n in {t, min(t, 4)}:
                    for s in range(1, min(n, 3) + 1):
                        # All possible occupied count vectors in a smaller sample.
                        total = empty = hits = 0
                        for a in partitions(n, m + 1):
                            w = 1
                            for k, v in zip(shape, a):
                                w *= comb(k, v)
                            total += w
                            empty += a[-1] * w
                            hits += sum(comb(k, s) for k in a[:-1]) * w
                        require(
                            total == comb(t, n) and t * empty == total * n * shape[-1],
                            "empty mean",
                        )
                        require(
                            hits * comb(t, s)
                            == total * comb(n, s) * sum(comb(k, s) for k in shape[:-1]),
                            "colored subset mean",
                        )
                        count += 1
    print("Colored subsamples", count)


def inventories():
    rng = Random(7933)
    for _ in range(420):
        n = rng.randint(2, 10)
        s = rng.randint(1, n)
        q = rng.randint(2, 5)
        columns = [
            tuple(rng.randrange(-1, q) for _ in range(n))
            for _ in range(rng.randint(1, 18))
        ]
        by = Counter()
        for row in columns:
            for I in combinations(range(n), s):
                tags = tuple(row[i] for i in I)
                if -1 not in tags:
                    by[I, tags] += 1
        mono_count = sum(
            sum(comb(row.count(c), s) for c in range(q)) for row in columns
        )
        union_count = sum(comb(n - row.count(-1), s) for row in columns)
        agree = [w for (_, c), w in by.items() if len(set(c)) == 1]
        require(
            mono_count == sum(agree) <= max(agree, default=0) * q * comb(n, s),
            "one symbol",
        )
        require(
            union_count
            == sum(by.values())
            <= max(by.values(), default=0) * q**s * comb(n, s),
            "row pattern",
        )
    print("Complete products on random lists", 420)


def exposure():
    rng = Random(991)
    for _ in range(1200):
        t = rng.randint(1, 1600)
        v = rng.randint(1, t)
        k = (12 * v + t - 1) // t
        theta = F(rng.randrange(731), 730)
        x = F(rng.randrange(12001), 12000)
        fee = v * min(x, theta * 12 / k)
        require(fee <= t * theta, "hinge share")
        h = int(theta * 32)
        f = theta * 32 - h
        a = (1 - f) * min(x, F(12 * h, 32 * k)) + f * min(x, F(12 * (h + 1), 32 * k))
        require(v * a <= fee, "share interpolation")
        masses = [rng.randrange(S // 80) for _ in range(33)]
        z = int(x * S)
        j = (z * k >> 55) // 12
        costs = [min(S, S * u * 12 // (32 * k)) for u in range(33)]
        first = sum(w * costs[u] for u, w in enumerate(masses[: j + 1]))
        last = z * sum(masses[j + 1 :])
        direct = sum(w * min(z, r) for w, r in zip(masses, costs))
        true = sum(w * min(x, F(12 * u, 32 * k)) for u, w in enumerate(masses))
        require(
            first + last == direct and direct // S <= true < direct // S + 2,
            "one rounding at the end",
        )
    # A separate floor on both sides of a changing split can lose one.
    cut = 3 * S // 8
    left = 3 * (cut - 1) // S
    right = cut // S + 2 * cut // S
    require((left, right, 3 * cut // S) == (1, 0, 1), "split regression")
    for k, h in product(range(1, 13), range(1, 33)):
        z0 = S * h * 12 // (32 * k)
        if z0 > S:
            continue
        mass = [(u * (k + 3) + 1) ** 3 for u in range(33)]
        costs = [min(S, S * u * 12 // (32 * k)) for u in range(33)]
        prev = -1
        for z in range(max(0, z0 - 2), min(S, z0 + 2) + 1):
            j = (z * k >> 55) // 12
            val = sum(w * costs[u] for u, w in enumerate(mass[: j + 1])) + z * sum(
                mass[j + 1 :]
            )
            require(
                val >= prev and val == sum(w * min(p, z) for p, w in zip(costs, mass)),
                "monotone boundary",
            )
            prev = val
    print("Fixed the rounding split at all 12 eligibility bins")
    for m, s, z in product(range(1, 20), range(1, 9), range(100)):
        ways = m**s
        w = (z + ways - 1) // ways
        require((w - 1) * ways < z <= w * ways, "last multiplier")
    print("Eligibility and price splits", 1200)


if __name__ == "__main__":
    thresholds()
    color_subsamples()
    inventories()
    exposure()
    print("PASS colored product counts and debits for both agreements")
