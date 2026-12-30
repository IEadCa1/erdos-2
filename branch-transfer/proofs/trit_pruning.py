"""Bounds and minimum-weight erasure on the full binary-by-trit grid.

The input format has 'weights' in ordinary binary residue order, one
length-three row per residue, and a common 'budget'. Use rational strings
where needed. The upper bound always uses the original weights.
"""

import json
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
from random import Random

from path_prices import path_parts, path_value
from prefix_closure import Tree, check, closure
from weighted_twelve import optimal

EXAMPLE = [[0, 0, 0], [0, 0, 1], [0, 2, 2], [1, 2, 0]]
SECOND = [[3, 3, 1], [2, 0, 1], [0, 0, 0], [0, 2, 1]]


def raw_prices(w):
    mass = [tuple(map(sum, zip(*w[s::2]))) for s in (0, 1)]
    common = list(map(min, *mass))
    alpha = max(range(3), key=common.__getitem__)
    a = sum(common) - common[alpha]
    keep = [[alpha], [alpha]]
    for j in range(3):
        if j != alpha:
            keep[int(mass[1][j] > mass[0][j])].append(j)
    arms = {}
    for s in range(2):
        for u, v in permutations(range(3), 2):
            arms[s, u, v] = path_value([(x[u], x[v]) for x in w[s::2]])[2:]
    val = min(arms[(s, *keep[s])][0] for s in (0, 1)) if len(keep[0]) == 2 else 0
    best = None
    for s in (0, 1):
        for u, v, z in permutations(range(3)):
            score, end = arms[s, u, v]
            for entry in [
                (mass[s][v] + mass[s][z], 0, s, u, v, z, 0),
                (score + mass[s][z] + mass[1 - s][v], 1, s, u, v, z, end),
            ]:
                if best is None or entry < best:
                    best = entry
    price, b, s, u, v, z, end = best
    mask = set()
    if not b:
        mask = {(i, j) for i in range(s, len(w), 2) for j in (v, z)}
    else:
        region = path_parts([(x[u], x[v]) for x in w[s::2]], end)
        for i in range(len(w)):
            if i % 2 != s:
                mask.add((i, v))
                continue
            mask.add((i, z))
            k = (i // 2) ^ end
            r = (k & -k).bit_length() - 1 if k else len(region) - 1
            x, y = region[r]
            mask.add((i, u if x <= y else v))
    mask = [
        (i, j) for i in range(len(w)) for j in range(3) if (i, j) in mask and w[i][j]
    ]
    check(sum(w[i][j] for i, j in mask) == price, "cost of erased cells")
    check(max(a, val) <= price <= a + val, "price sandwich")
    return a, val, keep, price, mask


def evaluate(w, budget):
    check(
        budget >= 0
        and len(w) >= 2
        and not len(w) & (len(w) - 1)
        and all(len(x) == 3 and min(x) >= 0 for x in w),
        "binary-by-trit input",
    )
    if budget == 0:
        print("Price and deletion cost are both zero at budget zero.")
        return
    clipped = [[min(v, budget) for v in x] for x in w]
    a, p, keep, z, _ = raw_prices(clipped)
    _, _, _, price, mask = raw_prices(w)
    print("Binary rows", len(w), "first order", a, "pruned", p, "kept", keep)
    print("Bounds", max(a, p), price, "clipped deletion cost", z)
    print("Exact raw deletion cost", price, "remove", mask)


def positive(w):
    rows = Tree([2] * (len(w).bit_length() - 1))
    cols = Tree([3])
    k = {
        (rows.last[i], cols.last[j]): 1
        for i, x in enumerate(w)
        for j, v in enumerate(x)
        if v
    }
    return bool(closure([rows, cols], k)[0][0, 0])


def tests():
    for w, total, z in ((EXAMPLE, 2, 2), (SECOND, F(7, 2), 4)):
        a, p, _, d, _ = raw_prices(w)
        check(d == z and optimal([v for row in w for v in row])[0] == total, "examples")
        if w == EXAMPLE:
            check(a == p == 1, "factor two")
    evaluate(EXAMPLE, 2)
    evaluate(SECOND, 3)
    masks = list(product((0, 1), repeat=12))
    zero = []
    for bit in masks:
        w = [bit[i : i + 3] for i in range(0, 12, 3)]
        c = optimal(bit)[0]
        a, p, _, d, _ = raw_prices(w)
        check(max(a, p) <= c <= d <= a + p and bool(c) == positive(w), "four-row bound")
        if not c:
            zero.append(sum(b << j for j, b in enumerate(bit)))
    check(len(zero) == 1372, "zero cases")
    rng = Random(24126)
    for _ in range(130):
        x = [rng.randrange(8) for j in range(12)]
        a, p, _, d, _ = raw_prices([x[i : i + 3] for i in range(0, 12, 3)])
        check(
            d == min(sum(v for j, v in enumerate(x) if not (s >> j & 1)) for s in zero),
            "exhaustive erasure",
        )
        check(max(a, p) <= optimal(x)[0] <= d, "weighted bound")
    print(
        "Compared all",
        len(masks),
        "four-row supports. Zero",
        len(zero),
        "weight tests",
        130,
    )
    count = 0
    for depth in range(1, 8):
        for _ in range(120):
            w = [
                [rng.choice((0, 0, 0, 1, 2, 4)) for i in range(3)]
                for _ in range(1 << depth)
            ]
            a, p, _, _, mask = raw_prices(w)
            check(bool(a or p) == positive(w), "arbitrary-depth decision")
            for i, j in mask:
                w[i][j] = 0
            check(not positive(w), "erasure witness")
            count += 1
    print("Closure and zero masks at depths 1 through 7", count)
    print("PASS linear trit bounds and exact deletion cost")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path)
    p.add_argument("--example", action="store_true")
    a = p.parse_args()
    if a.example:
        evaluate(EXAMPLE, 2)
    elif a.input:
        data = json.loads(a.input.read_text(encoding="utf-8"))
        evaluate(
            [[F(str(x)) for x in line] for line in data["weights"]],
            F(str(data["budget"])),
        )
    else:
        tests()
