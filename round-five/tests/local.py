"""Small independent checks. Uses only the Python standard library."""

from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
from random import Random
from types import SimpleNamespace as NS
from dataclasses import replace
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import check
import atoms as heavy
import twelve as t
import ferrers as f
import global_block as gb
import concentration as c
import joint_atoms as both
import trit_hull as trit
from trit_reserve import reserve_shift, S


def rejected(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise ValueError("corrupted witness was accepted")


def sequences():
    count = 0
    for d, terminal, ps, k in product(
        range(1, 6),
        (False, True),
        ((), (3,), (3, 5), (5, 7), (3, 7, 11)),
        (1, 38, 101, 10001),
    ):
        a = heavy.leading(ps, d, k, 24, terminal)
        b = c.smallest(ps, d, terminal, k, 24)
        check(tuple(b) == a, "two multiplicative enumerators")
        for x in a:
            r = x // (1 << d)
            if terminal:
                while r % 2 == 0:
                    r //= 2
            for p in ps:
                check(not r % p, "required prime absent")
                while r % p == 0:
                    r //= p
            check(r == 1 and x >= k, "extra factor")
        # A bounded exhaustive search does not use either enumerator.
        expected = []
        for m in range(k, k + 1400):
            v = (m & -m).bit_length() - 1
            if v < d or (not terminal and v != d):
                continue
            r = m >> v
            if any(r % p for p in ps):
                continue
            for p in ps:
                while r % p == 0:
                    r //= p
            if r == 1:
                expected.append(m)
        check(
            tuple(expected[:24]) == tuple(x for x in a if x < k + 1400),
            "missing candidate",
        )
        count += 1
    print("Smooth sequence checks", count)


def atom_bounds():
    N = 0
    rng = Random(1597)
    for n in (2, 4, 8):
        for _ in range(200):
            ds = sorted(rng.sample(range(4, 45), n + 2))
            weights = [F(1, x) for x in ds]
            total = sum(weights)
            raw = [w * F(rng.randrange(9), 8) for w in weights]
            placement = [rng.randrange(n) for w in weights]
            mass = [
                sum((w for w, i in zip(raw, placement) if i == j), F())
                for j in range(n)
            ]
            used = sum(mass)
            lost = total - used
            if used:
                result = heavy.prefix_loss(total, weights, [x / used for x in mass])
                check(result.loss <= lost, "actual positions")
            slopes = [F(k, 8) for k in range(9)]
            caps = [F(1), F(7, 5), F(2)]
            values = c.integer_envelopes(
                ds,
                total,
                n,
                [(v.numerator, v.denominator) for v in caps],
                [(v.numerator, v.denominator) for v in slopes],
            )
            for cap, (need, lines) in zip(caps, values, strict=True):
                excess = sum(max(0, x - used * cap / n) for x in mass)
                a = p = F()
                for j, w in enumerate(weights, 1):
                    a += w
                    if j * cap < n:
                        p = max(p, (a - total * cap * j / n) / (1 - cap * j / n))
                check(need <= c.S * p, "integer rounding")
                for l, x in zip(slopes, lines, strict=True):
                    check(x <= c.S * (excess + l * lost), "invalid excess line")
                N += 1
    print("Thinning and supporting line tests", N)


def mask_tests():
    A = [F(1)] * 4
    B = [F(4, 3)] * 3
    z = t.support_profile(A, B)
    check(
        z == t.count_profile(A, B) and tuple(x / 4 for x in z[:7]) == both.MOD12,
        "true joint envelope",
    )
    allowed = tuple(product(range(4), range(3)))
    for n in range(4**3):
        w = tuple(F(1 + (n >> i & 1), 2) for i in range(3))
        sets = tuple(
            tuple(allowed[j] for j in range(12) if (j + i + n) % 3 == 0)
            for i in range(3)
        )
        cap = max(t.assignment_value(A, B, w, v)[0] for v in product(*sets))
        tree, bad = t.enumerate_cuts(A, B, w, sets, cap)
        check(bad is None, "missing cut")
        t.verify_cuts(A, B, w, sets, cap, tree)
        rejected(t.verify_cuts, A, B, w, sets, cap, tree[:-1])
        _, bad = t.enumerate_cuts(A, B, w, sets, cap - F(1, 6))
        check(bad and t.assignment_value(A, B, w, bad)[0] == cap, "missing violation")
    print("Mod 12 cut trees and deletion tests", 64)


def all_layouts():
    # Compare Ferrers residuals to all actual labelled layouts at 3 x 3.
    height = width = 3
    boxes = {}
    for mask in range(512):
        U = [
            (i, j)
            for i, j in product(range(height), range(width))
            if mask >> (width * i + j) & 1
        ]
        shape = f.shape([sum(x == i for x, y in U) for i in range(height)], width)
        for i, j, z in f.residuals(shape, width):
            val = min(
                sum(x not in rows and y not in cols for x, y in U)
                for rows in combinations(range(height), i)
                for cols in combinations(range(width), j)
            )
            check(z <= val, "universal residual")
            key = shape, i, j
            boxes[key] = min(boxes.get(key, val), val)
    for (g, i, j), z in boxes.items():
        check(z == sum(max(0, x - j) for x in g[i:]), "pareto attainment")
    print("Explicit placements", 512, "sharp residuals", len(boxes))


def prices():
    tests = 0
    for g in set(f.shape(x, 3) for x in product(range(4), repeat=3)):
        for a, b in product(
            [F(0), F(2, 7), F(1), F(4, 3), F(7, 3), F(3), F(9, 2)], repeat=2
        ):
            z = f.solve(g, 3, b, a)
            # Transposing a Ferrers board exchanges the two budgets.
            trans = tuple(sum(v > j for v in g) for j in range(3))
            check(z.minimum == f.solve(trans, 3, a, b).minimum, "transpose")
            rejected(f.verify, g, 3, b, a, replace(z, constant=z.constant + F(1, 100)))
            tests += 1
    check(
        f.capacity(12, 7, F(4, 5), F(7, 5), F(3, 5))[0] == 17, "three nonzero budgets"
    )
    check(gb.check_list([12012, 10009, 11003], 11), "small catalogue")
    rejected(gb.project, [3, 3], 5)
    rejected(gb.project, [7], 21)
    print("Sharp grid prices and sign-corruption tests", tests)


def invariant_costs():
    # The common adjustment must round away from the reserved budget.
    x = [1, 99, 100, 101, 150]
    s = [0] * len(x)

    def fee(a, b, slack, *args):
        return -sum(slack)

    check(reserve_shift(fee, 0, x, s, [], [], [], [], 0) == F(7, S), "tax direction")
    p = NS(limit=F(1, 10), vacancy=F(1, 8), floor=F(1, 6), surplus=F(1, 16), power=2)
    args = dict(
        Q_A=F(9, 10),
        old=F(1, 9),
        small=F(1, 5),
        total=F(2, 3),
        dropped=F(1, 100),
        p=p,
        capacity=F(4, 5),
        even=F(1, 10),
        odd=F(1, 2),
    )
    a = trit.select(0, **args)
    b = trit.select(p.limit, **args)
    for i in range(101):
        s = F(i, 100)
        u = 1 - s
        lo = trit.select(s * p.limit, **args)
        floor = a.single * u + b.single * s
        extra = a.extra * u + b.extra * s
        check(3 * floor + extra == a.total * u + b.total * s, "affine trim")
        check(lo.net >= a.net * u + b.net * s, "endpoint chord")
    print("Signed reserve, trit interpolation checks", 102)


if __name__ == "__main__":
    for fn in (
        sequences,
        atom_bounds,
        mask_tests,
        all_layouts,
        prices,
        invariant_costs,
    ):
        fn()
    print("PASS independent small cases and corrupted-certificate controls")
