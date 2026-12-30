"""Exact minimax test on real residue cells, after the pure loads are fixed.

There is one placement distribution per column (or proportional bundle).
The LP only chooses local controls on true surviving cells. Its result is
checked as a pair of explicit witnesses, without relying on the pivots.
See FEEDBACK.md for the scope of the result and for the dual argument.
"""

from dataclasses import dataclass, replace
from fractions import Fraction as F
from itertools import product
from random import Random
from feedback import check, psi, comparison


def solve_max(c, constraints):
    """Small rational simplex for max c.x with A.x <= b, x >= 0, b >= 0.

    Rows are sparse dictionaries. Introduce one slack per row and use
    Bland's rule. Return the optimum, original variables and slack prices.
    """
    n = len(c)
    rc = {i: F(t) for i, t in enumerate(c) if t}
    value = F()
    basis, rows, rhs = [], [], []
    for a, b in constraints:
        check(b >= 0 and all(0 <= i < n for i in a), "LP start")
        rows.append({i: F(v) for i, v in a.items() if v})
        rhs.append(F(b))
        basis.append(n + len(basis))

    def subtract(row, k, source):
        for i, v in source.items():
            val = row.get(i, 0) - k * v
            if val:
                row[i] = val
            else:
                row.pop(i, None)

    while True:
        enter = min((j for j, x in rc.items() if x > 0), default=None)
        if enter is None:
            break
        possible = [
            (v / row[enter], basis[i], i)
            for i, (row, v) in enumerate(zip(rows, rhs))
            if row.get(enter, 0) > 0
        ]
        check(possible, "unbounded LP")
        new_rhs, old, pos = min(possible)
        scale = rows[pos].pop(enter)
        rows[pos][old] = F(1)
        new = {j: t / scale for j, t in rows[pos].items()}
        for i, row in enumerate(rows):
            if i != pos and enter in row:
                k = row.pop(enter)
                subtract(row, k, new)
                rhs[i] -= k * new_rhs
                check(rhs[i] >= 0, "lost feasibility")
        k = rc.pop(enter)
        subtract(rc, k, new)
        value += k * new_rhs
        basis[pos], rows[pos], rhs[pos] = enter, new, new_rhs
    basic = dict(zip(basis, rhs))
    return (
        value,
        tuple(basic.get(j, F()) for j in range(n)),
        tuple(-rc.get(n + i, F()) for i in range(len(rows))),
    )


@dataclass(frozen=True)
class Bundle:
    v: F
    w: F
    choices: tuple  # tuples of cell indices for allowable cylinders


@dataclass(frozen=True)
class Game:
    a: tuple
    v0: F
    w0: F
    cap: F  # use a cap strictly below the current prime
    bundles: tuple
    weights: tuple = ()  # empty means optimize over the whole simplex

    def ceilings(self):
        n = len(self.a)
        check(n > 0 and min(self.a) >= 0 and self.v0 >= 0 and self.w0 >= 0 and self.cap >= 1, "game")
        if self.weights:
            check(
                len(self.weights) == n and min(self.weights) >= 0 and sum(self.weights) == 1,
                "cell weights",
            )
        for b in self.bundles:
            check(b.v >= 0 and b.w >= 0 and b.choices, "bundle")
            for C in b.choices:
                check(len(set(C)) == len(C) and all(0 <= i < n for i in C), "cell")
        return tuple(min(F(self.cap), F(1) / (1 - a)) if a < 1 else F(1) for a in self.a)


@dataclass(frozen=True)
class Solution:
    value: F
    rates: tuple
    weights: tuple
    allocations: tuple


def verify(game, sol):
    """An LP-free optimality check using the two strategies only."""
    h = game.ceilings()
    n = len(h)
    pi, c = sol.weights, sol.rates
    check(len(pi) == len(c) == n and min(pi) >= 0 and sum(pi) == 1, "weights")
    check(not game.weights or game.weights == pi, "fixed weights")
    check(all(1 <= x <= y for x, y in zip(c, h)), "undominated rates")
    check(len(sol.allocations) == len(game.bundles), "allocation length")
    upper = sum(pi[i] * (game.v0 + psi(c[i], a, game.w0)) for i, a in enumerate(game.a))
    v, w = [game.v0] * n, [game.w0] * n
    for b, ys in zip(game.bundles, sol.allocations):
        check(len(ys) == len(b.choices) and min(ys) >= 0 and sum(ys) == 1, "fractional placement")
        upper += max(sum(pi[i] * (b.v + c[i] * b.w) for i in C) for C in b.choices)
        for C, t in zip(b.choices, ys):
            for i in C:
                v[i] += t * b.v
                w[i] += t * b.w
    lower_cells = [v[i] + min(psi(1, a, w[i]), psi(h[i], a, w[i])) for i, a in enumerate(game.a)]
    lower = sum(x * y for x, y in zip(lower_cells, pi)) if game.weights else min(lower_cells)
    check(upper == sol.value == lower, "unequal witnesses")
    return sol.value


def optimize(game):
    h = game.ceilings()
    n = len(h)
    # Variables z (or z_i) followed by y_{j,C}. Each y group has sum <= 1.
    nz = n if game.weights else 1
    c = list(game.weights) if game.weights else [F(1)]
    A = []
    for i, a in enumerate(game.a):
        for rate in (1, h[i]):
            A.append(({i if game.weights else 0: 1}, game.v0 + psi(rate, a, game.w0)))
    for b in game.bundles:
        group = {}
        for C in b.choices:
            j = len(c)
            c.append(F(0))
            group[j] = 1
            for i in C:
                A[2 * i][0][j] = -(b.v + b.w)
                A[2 * i + 1][0][j] = -(b.v + h[i] * b.w)
        A.append((group, F(1)))
    value, primal, dual = solve_max(c, A)
    cells = [dual[2 * i] + dual[2 * i + 1] for i in range(n)]
    check(sum(cells) >= 1, "weight normalization")
    pi = game.weights or tuple(v / sum(cells) for v in cells)
    rates = tuple((dual[2 * i] + dual[2 * i + 1] * h[i]) / x if x else F(1) for i, x in enumerate(cells))
    # Extra adversary mass can only improve its objective.
    ys = []
    j = nz
    for b in game.bundles:
        y = primal[j : j + len(b.choices)]
        ys.append((y[0] + 1 - sum(y),) + y[1:])
        j += len(y)
    sol = Solution(value, rates, pi, tuple(ys))
    verify(game, sol)
    return sol


def tree_game(base, loads, v, w, cap, weighted=False):
    """Group a depth when all its columns have proportional increments.

    At fixed uniform cell weights, depths can always be grouped. When
    optimizing the weights use separate bundles for nonproportional columns.
    """
    n = len(loads)
    check(base >= 2 and len(v) == len(w) and n == base ** (len(v) - 1), "tree")
    b = tuple(
        Bundle(F(v[d]), F(w[d]), tuple(tuple(range(j, n, base**d)) for j in range(base**d)))
        for d in range(1, len(v))
        if v[d] or w[d]
    )
    return Game(tuple(map(F, loads)), F(v[0]), F(w[0]), F(cap), b, () if weighted else (F(1, n),) * n)


def four(ncols, weighted=False, depth=2):
    n = 2**depth
    a = [F(12, 25)] * (n // 2) + [F(1)] * (n // 2)
    v = [0] * (depth + 1)
    w = v.copy()
    w[1] = F(ncols, 35)
    return tree_game(2, a, v, w, F(2), weighted)


def trials():
    rng = Random(290881)
    tested = 0
    for base, d, count in [(2, 1, 25), (2, 2, 30), (2, 3, 30), (3, 2, 24), (2, 4, 10)]:
        n = base**d
        for _ in range(count):
            cap = F(rng.randrange(10, 50), 10)
            a = [F(rng.randrange(0, 30), 25) for i in range(n)]
            v = [F(rng.randrange(0, 9), 50) for i in range(d + 1)]
            w = [F(rng.randrange(0, 30), 35) for i in range(d + 1)]
            g = tree_game(base, a, v, w, cap)
            s = optimize(g)
            check(comparison(base, 5, a, s.rates, v, w) == s.value, "independent tree")
            common = comparison(base, 5, a, [cap] * n, v, w)
            improved = optimize(replace(g, weights=()))
            check(improved.value <= s.value <= common, "monotonicity")
            weights = [rng.randrange(0, 7) for i in range(n)]
            weights[0] += 1
            fixed = optimize(replace(g, weights=tuple(F(j, sum(weights)) for j in weights)))
            check(improved.value <= fixed.value, "biased weights")
            tested += 3
    # Partially intersecting cylinder families from two retained axes.
    cells = list(product(range(4), range(3)))
    for _ in range(24):
        bundles = []
        for x, y in [(2, 1), (1, 3), (4, 1), (2, 3), (4, 3)]:
            families = tuple(
                tuple(i for i, (s, t) in enumerate(cells) if s % x == u and t % y == v)
                for u, v in product(range(x), range(y))
            )
            bundles.append(Bundle(F(rng.randrange(0, 5), 27), F(rng.randrange(1, 20), 35), families))
        game = Game(
            tuple(F(rng.randrange(25), 25) for _ in cells), F(2, 25), F(1, 35), F(3), tuple(bundles)
        )
        s = optimize(game)

        # Directly enumerate all pure placements for the recovered strategy.
        def score(places):
            v, w = [game.v0] * len(cells), [game.w0] * len(cells)
            for b, C in zip(game.bundles, places):
                for i in C:
                    v[i] += b.v
                    w[i] += b.w
            return sum(
                t * (v[i] + psi(c, game.a[i], w[i])) for i, (t, c) in enumerate(zip(s.weights, s.rates))
            )

        if _ < 2:
            check(
                max(score(z) for z in product(*(b.choices for b in game.bundles))) == s.value,
                "direct product maximum",
            )
        tested += 1
    return tested


if __name__ == "__main__":
    for ncols, x, y in [(21, F(61, 65), F(15, 26)), (25, F(93, 91), F(125, 182))]:
        for d in range(2, 8):
            a = optimize(four(ncols, depth=d))
            b = optimize(four(ncols, True, d))
            check((a.value, b.value) == (x, y), "four-cell family")
        print("Columns", ncols, "fixed uniform optimum", x, "optimized weights", y)
    print("Other exact minimax comparisons", trials())
    g = four(21)
    w = optimize(g)
    for z in [
        replace(w, value=w.value + 1),
        replace(w, rates=(1, 1, 1, 1)),
        replace(w, weights=(0, 0, 0, 1)),
        replace(w, allocations=((1, 0),)),
    ]:
        try:
            verify(g, z)
        except ArithmeticError:
            continue
        raise ArithmeticError("accepted an incorrect witness")
    print("PASS local two-sided rational certificates")
