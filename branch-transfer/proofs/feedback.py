"""A one-stage comparison with different controls on actual residue cells.

All cells are ordered by ordinary residue. A depth-d word specifies a cell
modulo base**d, so its first digit is the least significant one. The
optimization below never requests a floating-point or external LP solver.
"""

from functools import lru_cache
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def modes(c, a):
    """Pairs (current charge, kernel rate) in the two-branch rule."""
    check(c >= 1 and a >= 0, "control or load")
    v = 1 + c * (a - 1)
    return ((max(F(0), v), 1 / (1 - min(a, 1 - 1 / c))), (v, c))


def psi(c, a, B):
    c, a, B = map(F, (c, a, B))
    check(B >= 0, "negative continuation increment")
    return max(k + r * B for k, r in modes(c, a))


def assignments(base, levels):
    return product(*(range(base**j) for j in range(1, levels + 1)))


def brute(base, loads, rates, b):
    """Direct maximum over one cylinder per level. b[0] is the base value."""

    def payoff(words):
        return sum(
            psi(c, a, b[0] + sum(b[j] for j, w in enumerate(words, 1) if k % base**j == w))
            for k, (a, c) in enumerate(zip(loads, rates))
        )

    return max(payoff(w) for w in assignments(base, len(b) - 1)) / len(loads)


def tree_value(base, loads, rates, b):
    """Exact maximum of the rate-dependent part by a subset recursion.

    A bit with value 2**(j-1) denotes level j. 'assigned' contains levels
    still to place in this subtree. 'above' contains the chosen ancestors.
    """
    loads, rates, b = [tuple(map(F, v)) for v in (loads, rates, b)]
    levels = len(b) - 1
    n = base**levels
    check(base >= 2 and levels >= 0 and len(loads) == len(rates) == n and min(b) >= 0, "dimensions")

    @lru_cache(None)
    def value(d, prefix, above, assigned):
        if d:
            current = 1 << (d - 1)
            above |= assigned & current
            assigned &= ~current
        if d == levels:
            check(not assigned, "unplaced depth")
            inc = b[0] + sum(b[j + 1] for j in range(levels) if above >> j & 1)
            return psi(rates[prefix], loads[prefix], inc)
        bits = [1 << i for i in range(d, levels) if assigned >> i & 1]
        best = None
        for labels in product(range(base), repeat=len(bits)):
            parts = [0] * base
            for i, u in zip(bits, labels):
                parts[u] |= i
            result = sum(value(d + 1, prefix + base**d * j, above, sub) for j, sub in enumerate(parts))
            if best is None or result > best:
                best = result
        return best

    result = value(0, 0, 0, (1 << levels) - 1) / n
    return result


def comparison(base, p, loads, rates, v, b):
    """v and b are the full-predecessor increments, starting at the base."""
    check(len(v) == len(b) and min(v) >= 0 and all(1 <= c < p for c in rates), "data")
    return sum(F(x, base**d) for d, x in enumerate(v)) + tree_value(base, loads, rates, b)


def example(depth=2):
    # Half the cells have load 12/25, the other half load 1.
    n = 2**depth
    loads = [F(12, 25)] * (n // 2) + [F(1)] * (n // 2)
    rates = [F(25, 13)] * (n // 2) + [F(1)] * (n // 2)
    v = [F(0)] * (depth + 1)
    b = v.copy()
    b[1] = F(3, 5)
    actual = comparison(2, 5, loads, rates, v, b)
    common = comparison(2, 5, loads, [F(1)] * n, v, b)
    free = sum(psi(1, a, F(3, 5) if a < 1 else F(0)) for a in loads) / n
    check(actual == F(61, 65) and common == free == F(26, 25), "separation")

    # Split the 21 columns any way between even and odd. At q=7 the
    # continuation is linear. The p=5-hit increment per column is 1/35.
    def charge(h):
        return (
            sum(
                psi(c, a, F(h if i % 2 == 0 else 21 - h, 35))
                for i, (c, a) in enumerate(zip(rates, loads))
            )
            / n
        )

    check(max(charge(h) for h in range(22)) == actual, "exact worst split")
    if depth == 2:
        moduli = [4 * 25] * 12 + [4 * 25] * 12 + [4 * 25] * 25 + [4 * 25] * 25 + [2 * 5 * 7] * 21
        lifted = [m * 3**e for e, m in enumerate(moduli, 5)]
        check(len(set(lifted)) == len(lifted) == 95 and min(lifted) >= 10001, "distinct lift")
    return common, free, actual


def experiments():
    # V_0 and V_hit are increasing functions of nonnegative counts with
    # increasing differences. B=(V_hit-V_0)/p is increasing but can have
    # negative mixed differences. We deliberately include this case.
    rng = Random(23571)
    totals = CounterRecord()
    for base, depth, trials in ((2, 1, 40), (2, 2, 110), (2, 3, 45), (3, 2, 50)):
        n = base**depth
        for case in range(trials):
            p = 5 if case % 2 == 0 else 7
            rates = [F(rng.randrange(10, p * 10), 10) for _ in range(n)]
            loads = [F(rng.randrange(2 * p * p), p * p) for _ in range(n)]
            # One-dimensional continuation, V_hit is V_0 after a positive
            # hit with linear gain plus a capped increment.
            h = rng.randrange(1, 12)

            def funcs(x):
                f = max(0, x - h)
                u = max(0, x + 3 - h)
                g = x * x
                v = F(g + 5 * f, 65)
                inc = F(2 * x + 5 * (u - f), 65 * p)
                return v, inc

            hist = [[] for _ in range(depth + 1)]
            for j in range(depth + 1):
                for _ in range(rng.randrange(1, 6)):
                    hist[j].append((rng.randrange(1, 5), rng.randrange(base**j)))
            b = []
            v = []
            z = 0
            prev = (0, 0)
            for row in hist:
                z += sum(a for a, _ in row)
                x, y = funcs(z)
                v.append(x - prev[0])
                b.append(y - prev[1])
                prev = (x, y)
            direct = F(0)
            for i in range(n):
                z = sum(a for j, row in enumerate(hist) for a, k in row if i % base**j == k)
                x, y = funcs(z)
                direct += x + psi(rates[i], loads[i], y)
            ub = comparison(base, p, loads, rates, v, b)
            check(direct / n <= ub, "ordered insertion")
            check(tree_value(base, loads, rates, b) == brute(base, loads, rates, b), "tree DP")
            # Independently maximize over branch choices before choosing labels.
            if n <= 8:
                best = None
                choices = [modes(c, a) for c, a in zip(rates, loads)]
                for modes0 in product(*choices):
                    w = sum(k + r * b[0] for k, r in modes0)
                    for d in range(1, len(b)):
                        top = max(sum(r for _, r in modes0[i :: base**d]) for i in range(base**d))
                        w += top * b[d]
                    best = w if best is None else max(best, w)
                    totals.modes += 1
                check(best / n == tree_value(base, loads, rates, b), "mode interchange")
            totals.cases += 1
            totals.cylinders += prod(base**j for j in range(1, depth + 1))
    return totals


class CounterRecord:
    def __init__(self):
        self.cases = self.cylinders = self.modes = 0


if __name__ == "__main__":
    x, y, z = example()
    for d in range(3, 8):
        check(example(d) == (x, y, z), "depth extension")
    print("Common and unconstrained checks", x, y, "prefix check", z)
    print("All 22 pure parity splits checked at each depth 2 to 7")
    r = experiments()
    print("Models", r.cases, "cylinder assignments", r.cylinders, "branch choices", r.modes)
    print("PASS local comparison only")
