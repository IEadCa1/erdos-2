"""Lower bound for parity payments using pairs with a common old neighbor.

The only large loop visits the already priced parity edges once.
The suffix sums and the masked union distribution use exact integers.
See NEIGHBORS.md.
"""

from collections import Counter
from fractions import Fraction as F
from random import Random
from baseline import S, fmt, require


def unions(block, mass):
    """Total ordered-pair mass at every exact union of two masks."""
    z = [v * v for v in block.zeta(mass)]
    for j in range(len(block.odd)):
        for i in range(block.size):
            if i & (1 << j):
                z[i] -= z[i ^ (1 << j)]
    require(min(z) >= 0 and sum(z) == sum(mass) ** 2, "union convolution")
    return z


def credit(k, block, tables, local, q, z, adjusted, prices, cap, detail=True):
    """Return a lower bound on P that can be taken from the first cap."""
    M = len(q)
    N = block.width
    require(len(z) == len(adjusted) == 2 * M and M % N == 0 and cap >= 0, "neighbor dimensions")
    full = block.full
    old = block.pool.old if block.pool else list(range(N))
    late = block.pool.later if block.pool else list(range(N))
    # Weights at individually represented later supports. Retain all
    # positive first weights even when no paid neighbor survives.
    first = [0] * block.size
    all_later = [0] * block.size
    first_n = [0] * block.size
    all_n = [0] * block.size
    for j, s in enumerate(late):
        first[s] = adjusted[M + j]
        first_n[s] = int(first[s] > 0)
        for h in range(M + j, 2 * M, N):
            all_later[s] += adjusted[h]
            all_n[s] += int(adjusted[h] > 0)
    counts = [0] * M
    minimum = [None] * M
    for (i, j), entry in prices.items():
        if j < M or not adjusted[j]:
            continue
        require(
            i < M
            and min(i % M, j % M) < N
            and i % N < len(old)
            and j % N < len(late)
            and not old[i % N] & late[j % N],
            "neighbor edge",
        )
        ratio = (2 * entry * S) // adjusted[j]
        counts[i] += 1
        if minimum[i] is None or ratio < minimum[i]:
            minimum[i] = ratio
    expect1 = block.zeta(first_n)
    expect_all = block.zeta(all_n)
    small = [0] * block.size
    together = [0] * block.size
    tail = tables[-1] / block.law(k)[0][-1]
    for i, L in enumerate(minimum):
        if not L:
            continue
        s = old[i % N]
        # Check whole rows, so all products used afterward are present.
        needed = (expect_all if i < N else expect1)[full ^ s]
        require(counts[i] <= needed, "too many priced neighbors")
        if counts[i] != needed:
            continue
        paid = z[i] - adjusted[i]
        spare = int(q[i] * (F(local.ceiling[i], S) - tail)) - paid
        require(paid > 0 and spare >= 0, "null penalty")
        w = L * L * min(paid, spare) // (paid * paid)
        if i < N:
            small[s] += w
        together[s] += w
    narrow = block.zeta(small)[::-1]
    wide = block.zeta(together)[::-1]
    combined = unions(block, all_later)
    early = unions(block, first)
    histogram = Counter()
    for v, w, a, b in zip(combined, early, narrow, wide):
        require(v >= w and b >= a, "nested union mass")
        histogram[a] += v - w
        histogram[b] += w
    knots = sorted(histogram.items())
    total = sum(all_later)
    ignored = sum(adjusted) - total
    bound = 0
    # Each pass starts with a proved lower bound, initially just zero.
    for _ in range(3):
        x = cap * S - bound
        maximum = max(0, -(-x // 1)) + ignored
        slope = total * total - maximum * maximum
        penalty = 0
        best = 0
        for value, mass in knots:
            best = max(best, slope * value + penalty)
            slope -= 2 * mass
            penalty += 2 * mass * value
        bound = max(bound, best // (2 * S * S))
    if detail:
        print(
            "Common-neighbor parity payment lower",
            fmt(F(bound, S), False),
            "first contrast cap upper",
            fmt(max(0, cap - F(bound, S))),
        )
    return F(bound, S)


def tests():
    rng = Random(3212)

    class Box:
        odd = (3, 5, 7)
        size = 8
        full = 7
        pool = None
        width = 8

        @staticmethod
        def zeta(v):
            return [sum(x for t, x in enumerate(v) if t & i == t) for i in range(8)]

        @staticmethod
        def law(k):
            return ([F(1)], None)

    class Local:
        ceiling = [S] * 16

    b = Box()
    checked = improved = 0
    for _ in range(200):
        M = 16
        # Integer units are intentionally widely spaced.
        m = S // 12288
        a = [F(rng.randrange(8, 11), 10) for _ in range(M)]
        z = [F(rng.randrange(-8, 9), 8) * x for x in a]
        t = [F(rng.randrange(-5, 6), 5) for j in range(M)]
        w = [rng.randrange(2, 10) * m for _ in range(M)] + [rng.randrange(50, 90) * m for _ in range(M)]
        prices = {}
        u = w.copy()
        payment = 0
        q = [0] * M
        for i in range(M):
            for j in range(M):
                if min(i, j) >= 8 or (i & 7) & (j & 7):
                    continue
                if i and rng.randrange(13) == 0:
                    continue
                v = rng.randrange(1, 4) * m
                prices[i, M + j] = v
                u[i] += 2 * v
                u[M + j] += 2 * v
                payment += 2 * v * (a[i] + z[i] * t[j])
                q[i] += 2 * v
        # Spare after parity adjustment is at least paid/2.
        q = [x + x // 2 for x in q]
        left = abs(sum(c * x for c, x in zip(w, z + t)))
        charge = sum((v - (u[i] - w[i])) * (1 - a[i]) for i, v in enumerate(q))
        cap = F(left + payment + charge, S)
        bonus = credit(0, b, (F(0),), Local(), q, u, w, prices, cap, False)
        require(0 <= bonus <= (payment + charge) / S, "common-neighbor calculation")
        improved += int(bonus > 0)
        pairs = [rng.randrange(1000) for _ in range(8)]
        result = unions(b, pairs)
        exact = [
            sum(r * s for i, r in enumerate(pairs) for j, s in enumerate(pairs) if (i | j) == z0)
            for z0 in range(8)
        ]
        require(result == exact, "literal union sum")
        checked += 1
    require(improved, "no nonzero credit")
    print("Finite parity models", checked, "positive two-step bounds", improved)
    print("PASS common-neighbor payments and ordered union sums")


if __name__ == "__main__":
    tests()
