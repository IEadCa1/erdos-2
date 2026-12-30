"""Small independent checks of row multiplicities and divisor patterns."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from random import Random

from baseline import require
from divisor_packets import FORMS, count
from joint_count_tests import joint, rate


def restoration():
    seen = 0
    for d in (F(1, 7), F(2, 5), F(1, 2), F(4, 5)):
        c = rate(d, d)
        for a, b in combinations(range(15), 2):
            y, x = F(a, 10), F(b, 10)
            for p, q in combinations(range(17), 2):
                v, w = F(p, 12), F(q, 12)
                require(
                    0 <= joint(x, w, d) - joint(y, v, d) <= c * (x - y + w - v),
                    "total restoration",
                )
                seen += 1
    print("Joint upper difference checks", seen)


def covered(t, m, l, j, r, v):
    s = (r << l) + sum(comb(l - r, i) for i in range(j - r + 1))
    u = (2 + r) * (1 << (l - 1))
    c = comb(l - r, j - r)
    w = max(0, u * t - v - (u - s) * (t - m))
    return min(F(t - m, t), F(w, t * c))


def group_costs():
    rng = Random(81771)
    n = 0
    for _ in range(1900):
        l = rng.randint(2, 10)
        t = rng.randrange(3, 100)
        m = rng.randrange(t)
        t0 = t + rng.randrange(10)
        v = F(rng.randrange(1 + (t << (l + 4))), 5)
        vals = [F(), F()]
        for j in range(2, l + 1):
            for r in (0, 1):
                y = covered(t, m, l, j, r, v)
                require(0 <= y * t0 <= t0 - m, "actual missing fraction")
                require(covered(t, m, l + 1, j, r, v) >= y, "more earlier hits")
                vals[r] += comb(l - r, j - r) * t0 * y
        k = rng.randrange(l + 1)
        require(
            vals[0] + k * vals[1] <= max(0, t0 * (2 ** (l - k)) * (3**k) - v),
            "all lists",
        )
        n += 1
    print("Multiplicity allocations and monotonicity", n)


def tiles(shape, coprime, top):
    # Build the sets directly from the ranges of exponents.
    axes = []
    for a, k in zip(top, shape):
        if coprime and k > 1:
            axes.append([0] if a + 1 >= k else [])
        else:
            axes.append(range(a + 1 - k, -1, -k))
    return [
        [
            prod(p ** (r + j) for p, r, j in zip((2, 3, 5), start, delta))
            for delta in product(*(range(k) for k in shape))
        ]
        for start in product(*axes)
    ]


def inputs():
    rng = Random(57703)
    first = second = 0
    for x, y, z in FORMS:
        span = x, y, max(1, z)
        for top in product(range(7), range(5), range(4)):
            shape = tiles(span, not z, top)
            all_d = [d for tile in shape for d in tile]
            require(len(set(all_d)) == len(all_d), "pairwise disjoint tiles")
            for tile in shape:
                base = tile[0]
                D = tile[-1] // base
                require(
                    {d // base for d in tile}
                    == {d for d in range(1, D + 1) if D % d == 0},
                    "divisors",
                )
                if z:
                    for p, k, r in zip((2, 3, 5), span, top):
                        m = tile[-1]
                        u = 0
                        while m % p == 0:
                            u += 1
                            m //= p
                        require(r >= u and (r - u) % k == 0, "alignment")
                else:
                    require(
                        all(base % p for p, k in zip((2, 3, 5), span) if k > 1),
                        "coprime",
                    )
                first += 1
            for _ in range(6):
                rough = rng.choice([37, 41 * 43, 53 * 53, 10301])
                real = {d for d in all_d if rough * d > 10000 and rng.randrange(5)}
                remaining = {d for d in all_d if rough * d > 10000}
                for tile in shape:
                    remaining.discard(tile[0])
                    if set(tile) <= real:
                        remaining.add(tile[0])
                require(len(remaining) >= len(real), "comparison after restoration")
                second += 1
    tests = 0
    for n in (1, 5, 7, 10):
        ranking = sorted([(F(1 + j, 13), j + 1) for j in range(n)], reverse=True)
        for total in (F(3, 7), F(5, 2), F(17, 3)):
            k = count(total, ranking, F(1, 13), 1)
            upper = [c for c, _ in ranking] + [F(1, 13)] * (k + 1)
            require(sum(upper[: k - 1]) < total <= sum(upper[:k]), "last possible base")
            tests += 1
    print("Aligned divisor sets", first, "restorations", second, "top sums", tests)


if __name__ == "__main__":
    restoration()
    group_costs()
    inputs()
    print("PASS grouped prices, aligned divisor sets and restoration bounds")
