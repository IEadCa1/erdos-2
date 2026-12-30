"""Exact finite comparisons with the mark on a hit revealed at the next node.

Use an independent enumeration of a two-power model. All inequalities
are checked on every history. No log, numerical table or C++ code is used.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod
from random import Random

from baseline import require
from density import HI, LO


def layer(p, d, x, terms, scalar):
    # Exponents 0 and 1, then 2 standing for all higher hits.
    v, w, z = terms
    b = ((p - 1) * (w - v) + z - v) / (p * p)
    c = 1 / (1 - d)
    require(v <= w <= z and b >= 0, "history monotonicity")
    j = c * max(0, x - d)
    return v + (j + c * b if scalar else max(j + b / (1 - min(x, d)), c * (x - d + b)))


def envelope(p, d, lo, hi, g0, g1, b0):
    c = 1 / (1 - d)

    def k(r):
        return (1 - r / p) * g0 + r * F(p - 1, p * p) * g1

    def low(x):
        r = 1 / (1 - min(x, d))
        return (c - r) * b0 + k(r)

    return min(low(lo), low(hi), c * max(0, d - hi) + k(c))


def run(n, primes, ds, cutoff, rng, stats):
    size = len(primes)
    weights = []
    for d in ds:
        c = 1 / (1 - d)
        low = LO * (HI - c) / ((HI - LO) * c)
        require(low == 16 * (5 - 11 * d) / 69 and 0 <= low <= 1, "mark law")
        weights.append((low, 1 - low))
    active = {}

    @lru_cache(None)
    def load(path):
        t = len(path)
        p = primes[t]
        total = used = actual = paid = F()
        for i in range(1, n + 1):
            if n % i:
                continue
            h = sum((n // i) % l == 0 for l in range(1, n // i + 1))
            for r in product(*(range(e + 1) for e, _ in path)):
                earlier = prod(q**a for q, a in zip(primes, r))
                j = sum(a > 0 for a in r)
                l = sum(a > 0 for a, _ in path) - j
                high = sum(m for a, (_, m) in zip(r, path) if a)
                # Nested at every fixed cofactor rank.
                fee = min(F(1), max(F(), F((h << l) - 1 - j - high, 9)))
                for e in (1, 2):
                    m = i * earlier * p**e
                    if m < cutoff:
                        continue
                    w = F(1, p**e)
                    total += w
                    used += fee * w
                    if m not in active:
                        active[m] = rng.randrange(4) != 0
                    if active[m]:
                        actual += w
                        paid += fee * w
        return total - used, actual, paid

    @lru_cache(None)
    def recurse(path):
        t = len(path)
        if t == size:
            return (F(),) * 5
        p, d = primes[t], ds[t]
        c = 1 / (1 - d)
        net, real, paid = load(path)

        def child(e):
            cols = [recurse(path + ((e, j),)) for j in (0, 1)]
            return tuple(a * weights[t][0] + b * weights[t][1] for a, b in zip(*cols))

        c0, c1, c2 = (child(e) for e in range(3))
        a, b, v, l, _ = zip(c0, c1, c2)
        full = layer(p, d, real, a, False)
        reveal = layer(p, d, net, b, False)
        scalar = layer(p, d, net, v, True)
        charge = c * paid + layer(p, d, F(), l, True)
        require(full <= reveal + charge and reveal <= scalar, "reveal comparison")
        # Keep the first hit alone and widen all intervals.
        b0 = F(2, 3) * F(p - 1, p * p) * (v[1] - v[0])
        g = envelope(p, d, net * F(3, 4), net + F(1, 91), c0[-1], c1[-1], b0)
        require(0 <= g <= scalar - reveal, "backward lower bound")
        stats["nodes"] += 1
        stats["positive"] += int(g > 0)
        return full, reveal, scalar, charge, g

    _, reveal, scalar, _, g = recurse(())

    def fixed(path, marks):
        t = len(path)
        if t == size:
            return F()
        net = load(path)[0]
        child = [fixed(path + ((e, marks[t]),), marks) for e in range(3)]
        return layer(primes[t], ds[t], net, child, False)

    known = sum(
        prod(w[j] for w, j in zip(weights, marks)) * fixed((), marks)
        for marks in product(range(2), repeat=size)
    )
    require(reveal <= known <= scalar, "advance knowledge")
    stats["strict"] += int(reveal < known)
    stats["cases"] += 1
    stats["root"] += int(g > 0)


if __name__ == "__main__":
    stats = Counter()
    rng = Random(470375)
    for n in (1, 2, 3, 4, 6, 8, 9, 10, 12, 18, 24, 36):
        for k in (16, 41, 105, 212, 371):
            run(n, [5, 7, 11], [F(1, 6), F(3, 8), F(4, 9)], k, rng, stats)
    require(stats["root"] > 0 and stats["positive"] > 0, "nonvacuous savings")
    # A branch switch at the exact threshold B=1-x. This separate
    # kernel example forces a strict Jensen gap.
    p, d, x = 5, F(1, 4), F(1, 10)
    u = F(16, 69) * (5 - 11 * d)

    def branch(v):
        return layer(p, d, x, (F(), v, v), False)

    known = u * branch(F(2)) + (1 - u) * branch(F(7))
    delayed = branch(2 * u + 7 * (1 - u))
    require(delayed < known, "strict kernel example")
    print("Two-continuation example", delayed, "<", known)
    print("Cases", stats["cases"], "nodes", stats["nodes"])
    print("Positive node savings", stats["positive"], "positive roots", stats["root"])
    print("PASS delayed revelation, increasing histories and endpoint minimization")
