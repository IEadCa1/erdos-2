"""Finite verification of the weighted ordering argument.

The first loop does not assume a covering comparison. The second builds
two supermodular functions directly from opposing labels. The last check
keeps both binary digits and exposes two other coordinates successively.
"""

from itertools import pairwise, product
from random import Random

from baseline import require


def greedy(cost, mass, count):
    if not mass:
        return 0
    steps = sorted({0, mass, *count})
    value = 0
    for u, v in pairwise(steps):
        mask = sum(1 << i for i, c in enumerate(count) if c >= v)
        value += (v - u) * cost[mask]
    return value


def check(F, G, sets, weights, a):
    n = len(sets)
    k = len(F).bit_length() - 1
    require(len(F) == len(G) == 1 << k, "domain")
    p = [sum((s >> j) & 1 for s in sets) for j in range(k)]
    b = [sum(w for s, w in zip(sets, weights) if (s >> j) & 1) for j in range(k)]
    h = sum(weights)
    d = [g - f for f, g in zip(F, G)]
    direct = sum(G[s] for s in sets)
    upper = greedy(G, n, p)
    paid = a * (upper - direct) + sum(w * d[s] for s, w in zip(sets, weights))
    middle = greedy(d, h, b)
    floor = (h - max(b, default=0)) * d[0]
    require(paid >= middle >= floor >= 0, "weighted transfer")
    return paid, middle, floor


def exhaustive():
    total = tight = falling = 0
    # Functions on two indicators. Negative values and nonmonotone
    # marginals are allowed. Check all pairs in this grid.
    costs = [x for x in product(range(-1, 2), repeat=4) if x[0] + x[3] >= x[1] + x[2]]
    for f in costs:
        for g in costs:
            d = [b - a for a, b in zip(f, g)]
            if min(d) < 0 or not max(d):
                continue
            for h in product(range(3), repeat=4):
                x, _y, z = check(f, g, [0, 1, 2, 3], h, 2)
                total += 1
                tight += x == z > 0
                falling += min(d[1:]) < d[0]
    require(tight > 0 and falling > 0, "strict coverage of hypotheses")
    print("Integer grids", total, "positive equalities", tight, "falling", falling)


def pairs():
    rng = Random(901512)
    count = positive = zero = 0
    for _ in range(1800):
        # A real ternary coordinate of depth two and a binary coordinate
        # of depth two. Index membership is determined by the binary word.
        k = rng.randint(1, 6)
        cols = []
        for j in range(k + 3):
            t = 2 ** rng.randint(1, 2) if j < k else 1
            q = 3 ** rng.randrange(3)
            cols.append((t, rng.randrange(t), q, rng.randrange(q), rng.randint(1, 4)))
        sets = [
            sum(1 << j for j, (t, b, _, _, _) in enumerate(cols[:k]) if x % t == b)
            for x in range(4)
        ]
        hinge = rng.randint(1, 9)

        def cost(s, nested, cols=cols, k=k, hinge=hinge):
            tot = 0
            for y in range(9):
                num = sum(
                    w
                    for j, (_, _, q, c, w) in enumerate(cols)
                    if (j >= k or s >> j & 1) and y % q == (0 if nested else c)
                )
                tot += max(0, num - hinge) ** 2
            return tot

        f = [cost(s, False) for s in range(1 << k)]
        g = [cost(s, True) for s in range(1 << k)]
        require(min(b - a for a, b in zip(f, g)) >= 0, "nested dominance")
        w = [rng.randrange(7) for _ in range(4)]
        _x, _y, z = check(f, g, sets, w, 6)
        child = min(w[0] + w[2], w[1] + w[3])
        require(z >= child * (g[0] - f[0]), "both parity cells")
        count += 1
        positive += z > 0
        zero += z > 0 and min(w) == 0
    require(positive > 0 and zero > 0, "vanishing coefficients")
    print("Two-axis models", count, "positive", positive, "with a zero weight", zero)


def repeat():
    rng = Random(5713)
    for _ in range(240):
        # The product is level 2 at 2, then level 1 at 3 and 5.
        v = [rng.randrange(12) for _ in range(60)]
        last = [sum(v[j::12]) - max(v[j::12]) for j in range(12)]
        mid = [sum(last[j::4]) - max(last[j::4]) for j in range(4)]
        ends = [mid[0] + mid[2], mid[1] + mid[3]]
        bound = min(ends)
        # A direct minimum by choosing the retained binary parity, followed
        # by a deletion for each of its two distinct low words. For each
        # surviving pair we again make a single choice at 5.
        answers = []
        for bit, x, y in product(range(2), range(3), range(3)):
            a = 0
            for base, cut in [(bit, x), (bit + 2, y)]:
                for c in range(3):
                    if c == cut:
                        continue
                    grid = [v[base + 4 * c + 12 * z] for z in range(5)]
                    a += min(sum(grid) - z for z in grid)
            answers.append(a)
        require(
            bound == min(answers) and bound >= sum(v) - 44 * max(v),
            "successive adaptive deletions",
        )
    print("Three axes with four low binary words", 240)


if __name__ == "__main__":
    exhaustive()
    pairs()
    repeat()
    print("PASS weighted ordering and prefix deletion")
