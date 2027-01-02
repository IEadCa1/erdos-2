"""Independent finite checks of marginal and graph bounds."""

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import collision as w
from common import check


def all_23():
    best = {}
    pars = (F(1, 15), F(1, 2), F(1), F(4, 3), F(9))
    for a in product(range(4), repeat=6):
        x = (a[:3], a[3:])
        key = w.margins(x)
        best[key] = max(best.get(key, 0), w.inner(x, x))
    for (r, c), cost in best.items():
        # The enumeration has cell cap 3. With a small enough row sum
        # that cap cannot possibly affect the true maximum.
        if max(r) <= 3 or max(c) <= 3:
            check(cost == w.maximum_energy(r, c), "saturation oracle")
        for p in pars:
            check(
                w.marginal_price(r, c, p) >= cost and w.marginal_price(c, r, p) >= cost,
                "projection estimate",
            )
    print("Small labelled tables", 4**6, "distinct margin pairs", len(best))


def gram():
    rng = Random(196503)
    tests = 0
    for b, q in ((1, 3), (2, 2), (3, 2), (4, 3), (8, 5), (5, 1)):
        for _ in range(24):
            n = rng.randrange(2, 6)
            x = [
                w.matrix([[rng.randrange(7) for j in range(q)] for i in range(b)])
                for _ in range(n)
            ]
            labels = [[F(rng.randrange(5), 4) for _ in range(3)] for _ in range(n)]

            def g(i, j):
                return sum(a * b for a, b in zip(labels[i], labels[j]))

            e = {(i, j): g(i, j) for i, j in combinations(range(n), 2)}
            diag = [g(i, i) for i in range(n)]
            params = [F(rng.randrange(1, 40), rng.randrange(1, 40)) for _ in range(3)]
            for t in params:
                for y in x:
                    check(w.envelope(y, t) >= w.inner(y, y), "weighted Cauchy")
            val = sum(h * w.inner(x[i], x[j]) for (i, j), h in e.items())
            pairs = list(map(w.margins, x))
            p = w.projection_cut(pairs, diag, e, parameters=params)
            check(0 <= p <= val, "graph lift")
            subset = x[0]
            r, c = w.margins(subset)
            lo, hi, chosen = w.best_axis_bound(r, c, bits=26)
            check(
                lo <= hi and hi - lo <= sum(r) ** 2 * F(1, 1 << 26),
                "width of parameter bracket",
            )
            check(
                hi >= w.inner(subset, subset)
                and all(lo <= w.marginal_price(r, c, t) for t in params),
                "optimized parameter",
            )
            if type(chosen) is F:
                check(hi == w.marginal_price(r, c, chosen), "returned test parameter")
            if b * q <= 6:
                check(
                    p
                    <= w.projection_cut(pairs, diag, e, parameters=params, exact=True)
                    <= val,
                    "energy tightening",
                )
            tests += 1
    for diag in ([1, 1], [0, 5]):
        try:
            w.projection_cut([([1], [1])] * 2, diag, {(0, 1): 2})
        except ValueError:
            continue
        raise ValueError("indefinite matrix accepted")
    print("Graph completions", tests, "negative controls", 2)


def old_projection():
    # Exhaust all 12-positions on three actual moduli. For a common
    # label class the later assignment is a disjoint union complement
    # inside that class. The non-common parts are pairwise coprime.
    factors = (5**5, 7**4, 11**3)
    q = [F(1, 12 * a) for a in factors]
    for residues in product(range(12), repeat=3):
        x = []
        for i, r in enumerate(residues):
            a = q[i]
            for j in range(i):
                if residues[j] == r:
                    a *= 1 - F(1, factors[j])
            x.append(a)
        paid = 12 * sum(
            x[i] * x[j]
            for i, j in combinations(range(3), 2)
            if residues[i] == residues[j]
        )
        check(sum(q) - sum(x) >= paid, "first assignments")
    print("Three-row tests over all label choices", 12**3)


if __name__ == "__main__":
    all_23()
    gram()
    old_projection()
    print("PASS rectangular inequality, graph cut and exact projected conflicts")
