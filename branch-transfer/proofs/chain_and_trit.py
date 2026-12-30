"""Exact loss tables for a chain of digits and one additional digit.

Rows of the membership test are BEFORE and AFTER the extra digit. Give
the actual unscaled losses in both rows. Values can be integers or fractions.
Price queries use the full command after --prices, with the lower row first.
"""

from argparse import REMAINDER, ArgumentParser
from fractions import Fraction as F
from itertools import product
from random import Random


def need(b, msg):
    if not b:
        raise ValueError(msg)


def factors(bases, q):
    need(all(type(b) is int and b >= 2 for b in [*bases, q]), "positive branching")
    return [F(b - 1, b) for b in bases] + [F(1)], F(q - 1, q)


def ray(bases, q, j, t):
    r, g = factors(bases, q)
    n = len(r)
    need(0 <= j <= t <= n and j < n, "level range")
    u = [F()] * j + [1 / r[j]] + [F(1)] * (n - j - 1)
    return [x if i >= t else F() for i, x in enumerate(u)], [g * x for x in u]


def mixture(bases, q, lower, after):
    """Return (pulse, first active lower level, mass) triples or a failed check.

    Starting earlier mass only when needed keeps the output linear in depth.
    """
    r, g = factors(bases, q)
    n = len(r)
    need(len(lower) == len(after) == n, "one loss per cutoff")
    upper = [x / g for x in after]
    total = active = F()
    unused = []
    out = []
    for i, (lo, hi, b) in enumerate(zip(lower, upper, r)):
        m = b * (hi - total)
        need(m >= 0, f"upper row too small at depth {i}")
        need(lo <= hi, f"step test failed at depth {i}")
        need(lo >= active, f"lower row needs at least {active} at depth {i}, got {lo}")
        left = lo - active
        first = min(m, b * left)
        if first:
            out.append((i, i, first))
        left -= first / b
        while left:
            j, pool = unused.pop()
            amount = min(pool, left)
            out.append((j, i, amount))
            left -= amount
            if pool > amount:
                unused.append((j, pool - amount))
        if m > first:
            unused.append((i, m - first))
        updated = max(b * lo + (1 - b) * active, lo - (1 / b - 1) * m)
        need(updated == lo - first * (1 / b - 1), "least active mass")
        active = updated
        total += m
    out.extend((j, n, amount) for j, amount in unused)
    need(len(out) <= 2 * n, "size of representation")
    return out


def value(bases, q, items):
    r, g = factors(bases, q)
    n = len(r)
    high = [F()] * n
    low = [F()] * n
    for j, t, a in items:
        need(0 <= j <= t <= n and j < n and a >= 0, "mixture record")
        high[j] += a
        if t < n:
            low[t] += a
    # Full starts get one premium at j. Delayed starts never do.
    premium = [F()] * n
    for j, t, a in items:
        if t == j:
            premium[t] += a * (1 / r[t] - 1)
    s = c = F()
    for i in range(n):
        c += low[i]
        low[i] = c + premium[i]
        now = high[i]
        high[i] = g * (s + now / r[i])
        s += now
    return low, high


def optimum(bases, q, fees):
    """Maximize the signed objective per unit of ACTUAL loss at full depth."""
    r, g = factors(bases, q)
    n = len(r)
    need(len(fees) == 2 * n, "two rows of prices")
    lo, up = fees[:n], fees[n:]
    s = c = F()
    best_suffix = (F(), n)
    best = None
    for j in reversed(range(n)):
        add, t = max(best_suffix, (c + lo[j] / r[j], j))
        # The upper generator has actual loss g at the top.
        z = s + up[j] / r[j] + add / g
        if best is None or z > best[0]:
            best = (z, j, t)
        s += up[j]
        c += lo[j]
        best_suffix = max(best_suffix, (c, j))
    return best


def primary_ideals(bases):
    """Return depth, ancestors and level sets in a labelled tree.

    Use bit 0 for the root, which is present in every ideal in this test.
    """
    levels = [[0]]
    parents = [0]
    anc = [1]
    for b in bases:
        row = []
        for p in levels[-1]:
            for _ in range(b):
                k = len(parents)
                parents.append(p)
                anc.append(anc[p] | (1 << k))
                row.append(k)
        levels.append(row)
    masks = [1]
    for k in range(1, len(anc)):
        masks.extend([u | 1 << k for u in masks if u >> parents[k] & 1])
    return levels, parents, anc, masks


def trial(bases, q):
    r, g = factors(bases, q)
    n = len(r)
    levels, parent, anc, masks = primary_ideals(bases)
    pairs = 0
    tested = 0
    steps = []
    for x in masks:
        row = [
            1 << j for j in range(1, len(anc)) if not x >> j & 1 and x >> parent[j] & 1
        ]
        for i, a in enumerate(row):
            for b in row[:i]:
                steps.append((x, x | a, x | b, x | a | b))
    for j in range(n):
        for t in range(j, n + 1):
            lo, hi = ray(bases, q, j, t)
            H = {}
            for x in masks:
                a = c = F()
                for v in levels[j]:
                    if not x >> v & 1:
                        continue
                    z = (
                        F(1)
                        if j == n - 1
                        else F(
                            bases[j]
                            - sum(x >> w & 1 for w in levels[j + 1] if parent[w] == v),
                            bases[j] - 1,
                        )
                    )
                    c += z
                    if t < n and any(x >> w & 1 and anc[w] >> v & 1 for w in levels[t]):
                        a += z
                H[x] = (a, c)
                need(0 <= a <= c, "two ideal functions")
            for h in (0, 1):
                for x, u, v, z in steps:
                    need(
                        H[u][h] + H[v][h] >= H[x][h] + H[z][h],
                        "submodularity on ideals",
                    )
                    pairs += 1
            for i, row in enumerate(levels):
                for w in row:
                    a, z = H[anc[w]]
                    need(a == lo[i] and g * z == hi[i], "path values")
            tested += 1
    return len(masks), tested, pairs


def test():
    rng = Random(543)
    count = solved = 0
    for a in product(range(5), repeat=6):
        A, B, C, x, y, z = a
        ok = A <= 2 * B and x <= 2 * y and A + 2 * B <= 4 * C and x + 2 * y <= 4 * z
        ok = ok and A <= x and B <= y and C <= z and 4 * (B - C) <= 2 * y - x
        lo = list(a[:3])
        hi = [F(v * 2, 3) for v in a[3:]]
        try:
            points = mixture((2, 2), 3, lo, hi)
        except ValueError:
            need(not ok, "rejected feasible mod-four table")
        else:
            need(
                ok and value((2, 2), 3, points) == (lo, hi), "incorrect mod-four table"
            )
            solved += 1
        count += 1
    print("Mod four with a trit, tables", count, "accepted", solved)
    count = 0
    for n in range(1, 12):
        for _ in range(30):
            bases = [rng.randint(2, 10) for _ in range(n - 1)]
            q = rng.randint(2, 11)
            items = [
                (i, rng.randint(i, n), F(rng.randrange(8), rng.randint(1, 8)))
                for i in range(n)
                for j in range(4)
            ]
            lo, hi = value(bases, q, items)
            check = mixture(bases, q, lo, hi)
            need(value(bases, q, check) == (lo, hi), "decomposition")
            p = [F(rng.randint(-8, 10), rng.randint(1, 8)) for j in range(2 * n)]
            c, j, t = optimum(bases, q, p)

            def evaluate(i, k, bases=bases, q=q, p=p):
                a, b = ray(bases, q, i, k)
                return sum(u * v for u, v in zip(a + b, p)) / b[-1]

            need(
                c
                == evaluate(j, t)
                == max(evaluate(i, k) for i in range(n) for k in range(i, n + 1)),
                "support price",
            )
            count += 1
    print("Random rational reconstructions and signed optima", count)
    for bases, q in [([2, 2], 3), ([2, 3], 5), ([3, 2], 2), ([2, 2, 2], 3)]:
        print(
            "Branching",
            bases,
            "extra",
            q,
            "ideals, rays, local comparisons",
            trial(bases, q),
        )
    print("PASS joint cutoff characterization for a chain and one extra step")


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--bases", nargs="+", type=int, default=[2, 2])
    p.add_argument("--extra", type=int, default=3)
    sel = p.add_mutually_exclusive_group()
    sel.add_argument("--rows", nargs=REMAINDER)
    sel.add_argument("--prices", nargs=REMAINDER)
    a = p.parse_args()
    n = len(a.bases) + 1
    if a.rows is not None:
        v = list(map(F, a.rows))
        try:
            items = mixture(a.bases, a.extra, v[:n], v[n:])
        except ValueError as e:
            print("Infeasible or invalid input", e)
            return
        need(value(a.bases, a.extra, items) == (v[:n], v[n:]), "readback")
        print("Generator, lower start, mass")
        for j, t, w in items:
            print(j, t, w)
    elif a.prices is not None:
        c, j, t = optimum(a.bases, a.extra, list(map(F, a.prices)))
        print("Sharp price", c, "generator", j, "lower start", t)
    else:
        test()


if __name__ == "__main__":
    main()
