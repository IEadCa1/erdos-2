"""Sharp comparison of balanced representative rows modulo eight.

Use --weights followed by 24 nonnegative rational entries in residue order
and --budget to compute the estimates. The finite proof of the factor 3/2
takes a C++17 compiler. It works with the separately verified 54 prices
from weighted_twelve.py.
"""

import os
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from weighted_twelve import PRICES, check, optimal

ROOT = Path(__file__).resolve().parent
REPS = (
    {0: 6, 15: 6},
    {0: 3, 3: 3, 13: 3, 14: 3},
    {0: 3, 5: 3, 11: 3, 14: 3},
    {0: 4, 7: 2, 11: 2, 13: 2, 14: 2},
)
EXAMPLE = (0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 1, 0)


def bit(s, r):
    return (s >> (3 - r)) & 1


def positive(cols):
    # Coefficients are scaled to total mass 12.
    n = len(cols)
    a = [[F(1)] * n + [F(12)]]
    a.extend([[F(bit(s, r)) for s in cols] + [F(6)] for r in range(4)])
    for j in range(n):
        v = next((i for i in range(j, 5) if a[i][j]), None)
        if v is None:
            return
        a[v], a[j] = a[j], a[v]
        a[j] = [x / a[j][j] for x in a[j]]
        for i in range(5):
            if i != j and a[i][j]:
                a[i] = [x - a[i][j] * y for x, y in zip(a[i], a[j])]
    if any(row[-1] for row in a[n:]):
        return
    x = [row[-1] for row in a[:n]]
    if min(x) <= 0:
        return
    check(all(y.denominator == 1 for y in x), "integer twelfths")
    return tuple((s, int(v)) for s, v in zip(cols, x))


def orbit(base):
    result = set()
    for g, e, o in product(range(2), repeat=3):
        perm = [i ^ g ^ (2 * (e if i % 2 == 0 else o)) for i in range(4)]

        def move(s, perm=perm):
            return sum(bit(s, perm[i]) << (3 - i) for i in range(4))

        for flip in range(16):
            result.add(tuple(sorted((move(s) ^ flip, v) for s, v in base.items())))
    return result


@lru_cache(maxsize=1)
def distributions():
    out = set()
    for b in REPS:
        trial = orbit(b)
        check(not (out & trial), "disjoint orbits")
        out.update(trial)
    return sorted(out)


def lift(weights, a):
    check(len(weights) == 24 and a >= 0 and min(weights) >= 0, "eight by three")

    def rows(s):
        return [
            weights[3 * (i + 4 * bit(s, i)) + j] for i in range(4) for j in range(3)
        ]

    c = [optimal([min(y, a) for y in rows(s)])[0] for s in range(16)]
    p = max(c[s] + c[15 - s] for s in range(8))
    l, pi = max((sum(v * c[s] for s, v in z) / 6, z) for z in distributions())
    avg = [min(a, F(x + y, 2)) for x, y in zip(rows(0), rows(15))]
    u = 2 * optimal(avg)[0]
    return c, p, l, u, pi


def display(weights, a):
    c, p, l, u, pi = lift(weights, a)
    print("Prices on the 16 choices", " ".join(map(str, c)))
    print(
        "Best complementary sum", p, "balanced lower bound", l, "average upper bound", u
    )
    print(
        "One optimal joint distribution",
        [(format(s, "04b"), str(F(w, 12))) for s, w in pi],
    )
    return p, l, u


def special():
    p, l, u = display(EXAMPLE, F(1))
    check(p == 1 and l == F(3, 2) <= u, "sharp example")

    # The last argument marks the binary leaf 4.
    def twice_h(x, y):
        e, o, f = x
        b0, b1, b2 = y
        return 2 - b1 - b2 + e * (b0 + b2 - 1) + o * (b1 + b2 - b0 - 1) + f * (b1 - b2)

    # This expression is separately modular, with nonnegative values
    # for every permitted set of indicators.
    for x in product(range(2), repeat=3):
        if x[2] <= x[0]:
            for y in product(range(2), repeat=3):
                check(twice_h(x, y) >= 0, "modular upper witness")
    check(twice_h((0, 0, 0), (0, 0, 0)) == 2, "root")
    total = 0
    for i, j in product(range(8), range(3)):
        x = (int(i % 2 == 0), i % 2, int(i == 4))
        y = tuple(int(j == k) for k in range(3))
        total += EXAMPLE[3 * i + j] * twice_h(x, y)
    check(total == 3 and sum(EXAMPLE) == 8, "matching witness")
    print("Full joint price in the eight-cell example", F(total, 2))


def verify():
    verts = set()
    for n in range(1, 6):
        for c in combinations(range(16), n):
            z = positive(c)
            if z is not None:
                verts.add(z)
    check(
        verts == set(distributions()) and len(verts) == 48,
        "all balanced extreme points",
    )
    print("Supports of balanced vertices", sorted(Counter(map(len, verts)).items()))
    print("Orbit sizes", *[len(orbit(b)) for b in REPS])
    special()
    vectors = []
    for row in PRICES:
        v = [F(2 * x, row[-1]) for x in row[:-1]]
        check(len(v) == 12 and all(y in (0, 1, 2) for y in v), "doubled templates")
        vectors.extend(map(str, v))
    check(len(PRICES) == 54, "mod-four prices")
    with TemporaryDirectory(prefix="c90-balanced-") as folder:
        z = Path(folder) / "test"
        check_output(
            [
                os.getenv("CXX", "g++"),
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-ftrapv",
                str(ROOT / "suffix_couplings.cpp"),
                "-o",
                str(z),
            ]
        )
        log = check_output([str(z)], input=" ".join(vectors) + "\n", text=True)
    check(
        log.splitlines()
        == [
            "Four slots 0 choices 8503056 final search 288",
            "Four slots 1 choices 8503056 final search 0",
            "Five slots choices 459165024 after heavy 17049204 final search 54216",
        ],
        "all complementary prices",
    )
    print(log, end="")
    print("PASS sharp 3/2 for balanced lifts of the twelve-cell inequality")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--weights", nargs=24, type=F)
    p.add_argument("--budget", type=F, default=F(1))
    p.add_argument("--example", action="store_true")
    a = p.parse_args()
    if a.weights:
        display(a.weights, a.budget)
    elif a.example:
        special()
    else:
        verify()
