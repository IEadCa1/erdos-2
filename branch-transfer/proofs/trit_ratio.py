"""Linear bounds from the distance to zero on a binary tree and a trit.

The factor 4/3 is for the budget in TREE_DIGIT.md. At smaller budgets
the lower certificate is checked against its actual cost and scaled
if necessary. Input is the same JSON format as tree_digit.py.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random

from tree_digit import Tree, check, load
from trit_pruning import raw_prices
from weighted_twelve import optimal

EXAMPLE = [[0, 1, 2], [1, 1, 1], [0, 1, 0], [0, 0, 0]]


def transfer(tree, start, pair, amount, rows, share=F(1)):
    # Route one stock without constructing an explicit list of paths.
    unused = [(start, amount)]
    pos = tree.bundles.index(sum(1 << j for j in pair))
    while unused:
        v, u = unused.pop()
        rows[v][pos] += u
        for child in tree.children[v]:
            side = tree.supply(v, child)
            limit = share * min(side[j] for j in pair)
            unused.append((child, max(F(), u - limit)))


def verify(tree, rows, base):
    required = F()
    for u, v in tree.edges:
        delta = [a - (rows[v][k] if v >= 0 else 0) for k, a in enumerate(rows[u])]
        check(min(delta) >= 0, "nonnegative drops")
        gain = sum(delta) + delta[-1]
        check(u or gain >= base, "two root drops")
        supplied = tree.supply(u, v)
        for j, v0 in enumerate(supplied):
            check(
                sum(t for b, t in zip(tree.bundles, delta) if b >> j & 1) <= v0,
                "weight constraint",
            )
        required = max(required, (sum(supplied) - gain) / tree.count(u, v))
    check(required <= max(map(sum, tree.weights)), "row budget")
    return required


def construct(t):
    check(t.radices == [2] * len(t.radices) and t.q == 3, "binary and trit")
    w = t.weights
    dist = raw_prices(w)[3]
    left, right = t.children[0]
    U = t.totals[left]
    V = t.totals[right]
    (x, i), (y, j), (z, k) = sorted(
        (min(u, v), i) for i, (u, v) in enumerate(zip(U, V))
    )
    check(x + y <= dist, "sequential price")
    rows = [[F() for _ in t.bundles] for _ in t.nodes]

    def source(pair, mass):
        s = sum(1 << a for a in pair)
        rows[0][t.bundles.index(s)] += mass

    source([0, 1, 2], x)
    h = dist - x - y
    if not h:
        source([j, k], y - x)
        return dist, dist, verify(t, rows, dist), rows

    if U[i] > V[i]:
        left, right = right, left
        U, V = V, U
    check(
        U[i] == x
        and V[j] == y
        and U[j] >= y + h
        and U[k] >= y + h
        and min(V[i], V[k]) >= x + h,
        "orientation",
    )
    l = max(F(), dist - x - z)
    check(l <= min(h, y - x), "light arm")
    b = l * l / (h + l)
    c = h * h / (h + l)
    source([j, k], y - x - b)
    source([j, k], h)
    source([i, j], b)
    source([i, k], c)
    transfer(t, left, [j, k], h, rows)
    transfer(t, right, [i, j], b, rows, l / (h + l))
    transfer(t, right, [i, k], c, rows, h / (h + l))
    price = dist - h * l / (h + l)
    check(4 * price >= 3 * dist, "uniform fraction")
    return price, dist, verify(t, rows, price), rows


def report(t):
    low, dist, needed, _ = construct(t)
    claim = low * min(F(1), t.budget / needed) if needed else low
    print("Leaves", len(t.weights), "budget", t.budget, "stock cost", needed)
    print("Lower price", claim, "deletion cost", dist)


def tests():
    count = 0
    for p in product((0, 1), repeat=12):
        w = [p[j : j + 3] for j in range(0, 12, 3)]
        low, dist, _, _ = construct(Tree([2, 2], w))
        check(low <= optimal(p)[0] <= dist, "twelve-cell comparison")
        count += 1
    print("All four-row supports", count)
    rng = Random(4551)
    cases = exact = 0
    for d in range(1, 8):
        for i in range(56):
            w = [
                [F(max(0, rng.randint(-(i % 5) - 2, 9)), 7) for _ in range(3)]
                for _ in range(1 << d)
            ]
            t = Tree([2] * d, w)
            low, dist, _, _ = construct(t)
            cases += 1
            if d <= 4 and i < 16:
                check(low <= F(t.solve()["value"]) <= dist, "direct packing optimum")
                exact += 1
    print("Weighted certificates", cases, "LP comparisons", exact)
    for d in range(2, 7):
        w = EXAMPLE * (1 << (d - 2))
        t = Tree([2] * d, w)
        a, b, _, _ = construct(t)
        check(4 * a == 3 * b and b == 1 << (d - 1), "sharp family")
        if d <= 4:
            check(F(t.solve()["value"]) == a, "exact family")
    report(Tree([2, 2], EXAMPLE))
    print("PASS sharp 4/3 comparison with whole-cell erasure")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("file", nargs="?", type=Path)
    args = p.parse_args()
    if args.file:
        report(load(args.file))
    else:
        tests()
