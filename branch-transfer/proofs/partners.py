"""Price rows and pairs on the two sides of an unobserved binary digit.

The input is a strict lower bound on the mass uncovered after removing
all rows divisible by 128.  This file never creates a lower bound by
itself.  See HEIGHT.md.
"""

from fractions import Fraction as F
from math import gcd
from itertools import combinations
from baseline import HERE, require, fmt

CUTOFF = 1000
GRID = 10**15
UNIT = F(1, 10**6)
SMALL = 22 * UNIT
FIRST = 79


def weights(params, rows):
    cc = F(1000, 489)
    require(
        params["P_R"] == 239999
        and params["delta_tail_num"] == 511
        and params["delta_tail_den"] == 1000
        and rows[0][0] == 37,
        "partner schedule",
    )
    w = [F(0)] + [F(1, 128 * t) for t in range(1, CUTOFF + 1)]
    for p, a, b in rows:
        require(0 < a < b and b * 489 <= 1000 * (b - a), "distortion bound")
        if p <= CUTOFF:
            v = F(b, b - a)
            for k in range(p, CUTOFF + 1, p):
                w[k] *= v
    require(
        cc / (128 * (CUTOFF + 1)) <= SMALL and cc**2 / (128 * 37 * 41) <= SMALL and cc < 43,
        "omitted row cap",
    )
    require((FIRST - 1) * 128 < 10001 <= FIRST * 128 and min(w[1:]) > 0, "first possible row")
    return w


def threshold(w, amount, limit):
    """Lower number of terms for a sum strictly above amount."""
    upper = sorted((x for x in w if x > limit), reverse=True)
    total = F(0)
    for k, x in enumerate(upper, 1):
        total += x
        if total > amount:
            return k
    return len(upper) + (amount - total) // limit + 1


def odd(n):
    return n // (n & -n)


def common(i, j, w):
    """The high bits are drawn independently. Only the odd gcd can help."""
    return w[i] * w[j] / w[odd(gcd(i, j))]


def edges(w, t):
    """Upper weights for the part not paid by the two end vertices."""
    require(t >= SMALL, "edge threshold")
    keys = [i for i in range(FIRST, CUTOFF + 1) if w[i] > t]
    ratio = {i: t / w[i] for i in keys}
    E = []
    for i, j in combinations(keys, 2):
        d = 1 - ratio[i] - ratio[j]
        if d > 0:
            v = -(-(GRID * d * common(i, j, w)) // 1)
            E.append((v, i, j))
    E.sort(reverse=True)
    return E


def packing(E, k, theta):
    """Upper cut price with at most k edges. Integer arithmetic throughout."""
    rest = {(i, j): x - theta for x, i, j in E if x > theta}
    gross = sum(rest.values())
    rebate = 0
    adj = {}
    for i, j in rest:
        adj.setdefault(i, set()).add(j)
        adj.setdefault(j, set()).add(i)
    for i, j in rest:
        if not rest[i, j]:
            continue
        for u in sorted(adj[i] & adj[j]):
            l = min(i, u), max(i, u)
            r = min(j, u), max(j, u)
            q = min(rest[i, j], rest[l], rest[r])
            rest[i, j] -= q
            rest[l] -= q
            rest[r] -= q
            rebate += q
            if not rest[i, j]:
                break
    require(3 * rebate + sum(rest.values()) == gross, "triangle edge accounts")
    return k * theta + gross - rebate, rebate


def bound(n, t, E):
    k = n * n // 4
    # Subtract a common edge fee first.  Each attempted fee is valid.
    trials = {0}
    for j in (k, 5 * k // 4, 3 * k // 2, 2 * k):
        if j < len(E):
            trials.add(E[j][0])
    value, z, r = min((q, h, g) for h in trials for q, g in (packing(E, k, h),))
    return n * t + F(value, GRID), z, r


def refinement(w, lower, match, path, detail=True):
    """Use a degree allowance for each row of a proposed small system."""
    with path.open(encoding="ascii") as f:
        n, k, t = map(int, f.readline().split())
        require(1 <= k <= n and SMALL * GRID <= t <= GRID, "partner trial")
        if lower != n or k > match:
            return None
        degree = n - k
        prices = {}
        for line in f:
            i, a, b = map(int, line.split())
            require(
                i not in prices and FIRST <= i <= CUTOFF and 0 <= a <= GRID and 0 <= b <= GRID,
                "vertex proposal",
            )
            prices[i] = (a, b)
    base = n * t
    for i in range(FIRST, CUTOFF + 1):
        a, b = prices.get(i, (GRID, 0))
        base += max(0, -(-(a * w[i]) // 1) + degree * b - t)
    # An unlisted vertex has endpoint fraction one and no residual edge.
    off = []
    for i, j in combinations(sorted(prices), 2):
        x, z = prices[i]
        y, v = prices[j]
        if x + y >= GRID:
            continue
        r = -(-((GRID - x - y) * common(i, j, w)) // 1) - z - v
        if r > 0:
            off.append((r, i, j))
    off.sort(reverse=True)
    fee, save = packing(off, n * n // 4, 0)
    full = F(base + fee, GRID)
    if detail:
        print(
            "Rows at most",
            n,
            "matching at least",
            k,
            "adjusted vertex cost",
            fmt(F(base, GRID)),
            "extra pair cost",
            fmt(F(fee, GRID)),
            "triangle credit",
            save,
            "flow upper",
            fmt(full),
        )
    return full


def conclusions(params, rows, loss):
    w = weights(params, rows)
    require(0 <= loss < 1, "loss")
    half = loss / 2
    vmax = max(w[FIRST:])
    gross = threshold(w[FIRST:], loss, SMALL)
    size = threshold(w[FIRST:], half, SMALL)
    firsts = [v for i, v in enumerate(w) if i >= FIRST and (i % 2 or i < 2 * FIRST)]
    parts = threshold(firsts, half, SMALL)
    print("Single deleted row upper", fmt(vmax), "gross rows lower", gross)
    print("Matching of compatible odd parts across bit 7 lower", size)
    print("Distinct odd parts of 128-multiples lower", parts)
    answer = max(gross, 2 * size)
    for tau in (34, 35, 36, 38, 40):
        t = UNIT * tau
        E = edges(w, t)
        while True:
            upper, z, r = bound(answer, t, E)
            if upper > half:
                break
            print(
                "Partner row count at most",
                answer,
                "vertex fee",
                tau,
                "edge fee",
                z,
                "triangle credit",
                r,
                "flow upper",
                fmt(upper),
            )
            answer += 1
    improved = refinement(w, answer, size, HERE / "partners.txt")
    if improved is not None and improved <= half:
        answer += 1
    print("At least", answer, "original moduli divisible by 128")
    return answer, size, parts


def tests():
    from random import Random

    rng = Random(16388)
    total = 0
    for n in range(2, 10):
        for trial in range(12):
            E = sorted(((rng.randrange(1001), i, j) for i, j in combinations(range(n), 2)), reverse=True)
            k = n * n // 4
            actual = max(
                sum(v for v, i, j in E if (1 & (s >> i)) != (1 & (s >> j))) for s in range(1 << (n - 1))
            )
            for h in [0, 5, rng.randrange(1001), 700]:
                val, r = packing(E, k, h)
                require(val >= actual and r >= 0, "upper cut estimate")
                total += 1
    w = [F(0)] + [F(1, 128 * i) for i in range(1, 800)]
    for i in range(79, 164):
        for j in range(i + 1, 220):
            v = common(i, j, w)
            require(v == F(odd(gcd(i, j)), 128 * i * j), "coupled mass")
    print("Exhaustive cut comparisons", total)
    print("PASS independent high bits and bipartite pair accounting")


if __name__ == "__main__":
    tests()
