"""Check the tagged offers against small exact product spaces.

The source calculation, net-load recurrence, and old-row correction are
tested separately. None of the following data is a numerical input.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
from density import S, LO, HI, MAX_HITS, POWER, TAGS, INFINITE, transitions, evolution, cuts
from baseline import require, sub


def at(rule, height):
    k, z = rule
    if k == INFINITE or height < k:
        return F(0)
    if height == k:
        return F(z, POWER)
    return F(1)


def law_tests():
    # Explicitly enumerate marked Bernoulli outcomes, independently of
    # the triangular single-step implementation.
    params = [(37, 1, 8), (41, 1, 5), (43, 3, 8), (47, 2, 5), (53, 1, 9)]
    laws = []
    data = [(S, 0, 0)] + [(0, 0, 0)] * (len(TAGS) - 1)
    hits = [S] + [0] * MAX_HITS
    for p, a, b in params:
        r = F(b, b - a)
        t = (HI - r) / (HI - LO)
        triple = (1 - r / p, t * LO / p, (1 - t) * HI / p)
        require(transitions(p, a, b) == triple, "tag split")
        laws.append(triple)
        evolution(data, hits, p, a, b)
    mass = Counter()
    ml = Counter()
    mh = Counter()
    for idx in product(range(3), repeat=len(params)):
        u, v = idx.count(1), idx.count(2)
        w = prod(d[x] for d, x in zip(laws, idx))
        mass[u, v] += w
        ml[u, v] += w * sum(F(1, p - 1) for x, (p, _, _) in zip(idx, params) if x == 1)
        mh[u, v] += w * sum(F(1, p - 1) for x, (p, _, _) in zip(idx, params) if x == 2)
    for key, row in zip(TAGS, data):
        for cnt, w in zip(row, (mass, ml, mh)):
            require(0 <= w[key] * S - cnt < 140, "probability moment")
    for j, m in enumerate(hits):
        require(0 <= sum(x for (a, b), x in mass.items() if a + b == j) * S - m < 40, "hit count")
    # Small rational cofactor distribution, with its mass rounded down.
    smooth = {1: F(1, 3), 2: F(1, 4), 3: F(1, 5), 4: F(1, 7), 12: F(31, 420)}
    require(sum(smooth.values()) == 1, "smooth test probability")
    z = F(33, 500)
    offered = cuts({k: int(x * S) for k, x in smooth.items()}, hits, F(1, 4), z)
    for (i, j), c in zip(TAGS, offered):
        total = sum(w * q * at(c, t << (a + b)) for t, w in smooth.items() for (a, b), q in mass.items())
        require(total * LO**i * HI**j * F(4, 3) <= z, "true source cost")
    print("Marked histories", 3 ** len(params), "source classes", len(offered))


def local(rng, n, prime, marks, old, rate, positive):
    # All previous depths 0,1,2 are considered. The prime sequence is
    # short enough to evaluate every branch of the joint comparison.
    cols = []
    for d in range(1, n + 1):
        if n % d == 0:
            tau = sum((n // d) % i == 0 for i in range(1, n // d + 1))
            cols.append((d, tau))

    def frac(h, i, j):
        # Monotone in the cofactor and antitone in a selected mark.
        return max(F(0), min(F(1), F(h - 1 - i - 2 * j, 4)))

    allowed = {}
    for t, q in enumerate(prime):
        for b in (1, 2):
            for d, v in cols:
                for us in product(range(3), repeat=t):
                    m = d * q**b * prod(r**k for r, k in zip(prime, us))
                    if m >= old:
                        allowed[m] = rng.randrange(4) > 0

    def recursion(path):
        t = len(path)
        if t == len(prime):
            return (F(0),) * 5
        q = prime[t]
        c = rate[t]
        children = [recursion(path + (u,)) for u in range(3)]
        X = Y = T = P = F(0)
        count = sum(k > 0 for k in path)
        for b in (1, 2):
            for d, v in cols:
                for us in product(*(range(u + 1) for u in path)):
                    m = d * q**b * prod(r**k for r, k in zip(prime, us))
                    if m < old:
                        continue
                    i = sum(k > 0 and g == 0 for k, g in zip(us, marks))
                    j = sum(k > 0 and g == 1 for k, g in zip(us, marks))
                    u = F(1, q**b)
                    x = u * frac(v << (count - i - j), i, j)
                    X += u
                    T += x
                    if allowed[m]:
                        Y += u
                        P += x
        require(Y <= X - T + P and 0 <= P <= T <= X, "full and actual offers")

        def val(at, load, scalar=False):
            a, b, d = [v[at] for v in children]
            gap = F(q - 1, q * q) * (b - a) + F(1, q * q) * (d - a)
            require(a <= b <= d and gap >= 0, "monotone continuation")
            cp = 1 / (1 - min(load, 1 - 1 / c))
            g = max(0, 1 + c * (load - 1))
            if scalar:
                return a + g + c * gap
            return a + max(g + cp * gap, 1 + c * (load + gap - 1))

        def linear(idx, price):
            a, b, d = [v[idx] for v in children]
            require(a <= b <= d, "increasing price")
            return price * c + a + c * (F(q - 1, q * q) * (b - a) + F(1, q * q) * (d - a))

        result = val(0, Y), val(1, X - T), linear(2, P), val(3, X - T, True), val(4, X, True)
        actual, res, charge, net, gross = result
        require(actual <= res + charge and res <= net <= gross, "comparison after pricing")
        if t == 0:
            positive["total"] += 1
            positive["strict"] += int(actual < res + charge)
            positive["joint"] += int(res < net < gross)
        return result

    recursion(())


def odd_missing(rng):
    primes = [2, 3, 5, 7]
    heights = [2, 2, 1, 1]
    mods = [p**h for p, h in zip(primes, heights)]
    points = list(product(*(range(m) for m in mods)))
    size = len(points)
    strict = 0
    for _ in range(24):
        # Charge missing rows to their own even deficits and to the
        # fall in ratio on each target support.
        cutoff = rng.choice([15, 18, 22, 26])
        allrows = []
        U = [F(0)] * 16
        for powers in product(*(range(h + 1) for h in heights)):
            masks = sum((e > 0) << i for i, e in enumerate(powers))
            mod = [p**e for p, e in zip(primes, powers)]
            m = prod(mod)
            if m < cutoff:
                continue
            U[masks] += F(1, m)
            row = [rng.randrange(p) for p in mod]
            covered = {
                j
                for j, point in enumerate(points)
                if all(x % u == r for r, x, u in zip(row, point, mod))
            }
            allrows.append((m, masks, covered, rng.randrange(4) > 0))
        Q = [F(1)] * 16
        for i in range(1, 16):
            bit = i & -i
            j = i ^ bit
            Q[i] = Q[j] - sum(U[v | bit] * Q[j ^ v] for v in sub(j))
        require(min(Q) > 0, "positive old law")
        free = set(range(size))
        for m, q, A, present in allrows:
            if not q & 1 and present:
                free -= A
        ratio = Q[14] / len(free)
        oldodd = sum(U[::2])
        cost = price = F(0)
        for m, q, A, present in sorted(allrows, key=lambda r: r[0] & -r[0]):
            if not q & 1:
                continue
            target = Q[15 ^ q]
            x = ratio * len(free & A) if present else F(0)
            if present:
                free -= A
            miss = sum((F(1, n) for n, s, _, yes in allrows if not s & 1 and q & s and not yes), F(0))
            require(m * x * (1 + miss) <= target, "missing support ratio")
            z = F(33, 500)
            floor = F(4, 5)
            cost += floor * (target / m - x)
            price += (z * int(not present) + (floor * target - z) * miss / (1 + oldodd)) / m
            strict += int(miss > 0 and x > 0)
        require(price <= cost, "two old charges")
    return len(points) * 24, strict


if __name__ == "__main__":
    law_tests()
    rng = Random(230958)
    stats = Counter()
    for n in [4, 6, 10, 12, 18]:
        for k in [31, 50, 120, 290]:
            for marks in product(range(2), repeat=3):
                local(rng, n, [5, 7, 11], marks, k, [F(9, 8), F(7, 5), F(8, 5)], stats)
    print(
        "Joint finite models", stats["total"], "strict", stats["strict"], "joint savings", stats["joint"]
    )
    pt, active = odd_missing(rng)
    print("Old CRT points", pt, "positive missing corrections", active)
    require(min(stats["joint"], stats["strict"], active) > 0, "positive tests")
    print("PASS marked rates, net loads and old avoidance ratios")
