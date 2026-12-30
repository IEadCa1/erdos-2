"""Two active columns in each parity class, with arbitrary binary depth.

Input uses ordinary residue order, with columns chosen separately by
parity. Run with no arguments for the independent finite checks. No solver
is needed. See PATH_PRICES.md for the proof at arbitrary depth.
"""

import json
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, pairwise, product, zip_longest
from math import prod
from pathlib import Path
from random import Random


def check(ok, why):
    if not ok:
        raise ValueError(why)


def path_value(rows):
    """A bottom-up evaluation. Each tuple stores two totals, best sum and path."""
    q = [(a, b, min(a, b), i) for i, (a, b) in enumerate(rows)]
    check(len(q) > 0 and len(q) & (len(q) - 1) == 0, "complete binary subtree")
    while len(q) > 1:
        h = len(q) // 2
        out = []
        for (a, b, p, i), (x, y, r, j) in zip(q[:h], q[h:]):
            value, leaf = min((p + min(x, y), i), (r + min(a, b), j))
            out.append((a + x, b + y, value, leaf))
        q = out
    return q[0]


def path_parts(rows, chosen):
    """Independently form the shells by the first differing low bit."""
    h = len(rows).bit_length() - 1
    parts = [[0, 0] for _ in range(h + 1)]
    for j, (u, v) in enumerate(rows):
        x = j ^ chosen
        k = (x & -x).bit_length() - 1 if x else h
        parts[k][0] += u
        parts[k][1] += v
    return parts


def price(w, columns, first):
    sub = [path_value(w[t::2]) for t in range(2)]
    if any(a % first == b % first for a, b in columns):
        return 0, sub
    if set(columns[0]) == set(columns[1]):
        return min(min(row[:2]) for row in sub), sub
    return min(row[2] for row in sub), sub


def evaluate(spec):
    r = spec["radices"]
    check(r and all(type(x) is int and x >= 2 for x in r), "second tree")
    columns = spec["columns"]
    n = prod(r)
    check(
        len(columns) == 2
        and all(
            len(u) == 2 and all(type(z) is int and 0 <= z < n for z in u)
            for u in columns
        ),
        "two column indices per class",
    )
    rows = spec["weights"]
    size = len(rows)
    check(
        size >= 2 and size & (size - 1) == 0 and all(len(x) == 2 for x in rows),
        "even power-of-two row count",
    )
    budget = F(str(spec["budget"]))
    weights = [tuple(F(str(z)) for z in x) for x in rows]
    check(budget >= 0 and all(min(x) >= 0 for x in weights), "negative input")
    clipped = [tuple(min(budget, z) for z in x) for x in weights]
    total, sub = price(clipped, columns, r[0])
    print("Grid", size, "by", n, "budget", budget)
    for t, name in enumerate(("even", "odd")):
        a, b, p, i = sub[t]
        print(name, "totals", a, b, "path value", p, "ending at", 2 * i + t)
    print("Sharp total", total, "mean coefficient", F(total, size * n))
    return total


def paths(radices):
    current = [0]
    parents = []
    complete = [0]
    for d in radices:
        nxt = []
        for _ in range(d):
            for m in current:
                nxt.append(m | (1 << len(parents)))
                parents.append(m)
        current = nxt
        complete.append((1 << len(parents)) - 1)
    n = len(current)
    mass = {
        a: n // prod(radices[:j]) - n // prod(radices[: j + 1])
        for j, a in enumerate(complete[:-1])
    }
    mass[complete[-1]] = 1
    return current, mass, parents


def matching(w, arm):
    """Match at the lowest available fork, combining disjoint batches."""

    def visit(i, stride):
        if stride >= len(w):
            a, b = w[i]
            m = min(a, b)
            return [(i, i)] * m, [i] * (a - m), [i] * (b - m), []
        da, pa, qa, a = visit(i, 2 * stride)
        db, pb, qb, b = visit(i + stride, 2 * stride)
        p, q = pa + pb, qa + qb
        m = min(len(p), len(q))
        own = [[(x, y)] for x, y in zip(p, q)]
        descendant = [left + right for left, right in zip_longest(a, b, fillvalue=[])]
        return da + db, p[m:], q[m:], own + descendant

    direct, _, _, parts = visit(arm, 2)
    return direct, parts


class Sort:
    """Replay literal integer copies and check every intermediate inventory."""

    def __init__(self):
        self.bank = Counter()
        self.steps = 0

    def merge(self, p, q):
        x, y = p
        i, j = q
        check(x == i or y == j, "simultaneous change on both axes")
        u = (x & i, y & j)
        v = (x | i, y | j)
        if u not in (p, q):
            self.bank[p] -= 1
            self.bank[q] -= 1
            check(self.bank[p] >= 0 and self.bank[q] >= 0, "missing copies")
            self.bank[u] += 1
            self.bank[v] += 1
            self.steps += 1
        return u, v

    def chain(self, items, second):
        """Insertion into a descending chain, testing the recombination."""
        ordered = []
        pos = int(second)
        for item in items:
            for j, y in enumerate(ordered):
                item, ordered[j] = self.merge(item, y)
            ordered.append(item)
        check(
            all(a[pos] & b[pos] == b[pos] for a, b in pairwise(ordered)),
            "chain",
        )
        return ordered

    def collect(self, condition):
        return [p for p, m in self.bank.items() if condition(*p) for _ in range(m)]


def replay(w, columns, radices, budget):
    """Two different pairs. Second words in a pair differ at the first digit."""
    check(
        set(columns[0]) != set(columns[1])
        and all(a % radices[0] != b % radices[0] for a, b in columns),
        "distinct pairs",
    )
    size = len(w)
    left, L, _ = paths([2] * (size.bit_length() - 1))
    right, R, _ = paths(radices)
    q = Sort()
    init = Counter({(x, y): budget for x in left for y in right})
    for j, x in enumerate(left):
        for c, m in zip(columns[j % 2], w[j]):
            q.bank[x, right[c]] += m
    spare = init.copy()
    spare.subtract(q.bank)
    check(min(spare.values()) >= 0, "budget")
    ready = [[], []]
    later = []
    value, branches = price(w, columns, radices[0])
    for t in range(2):
        a, b = [right[c] for c in columns[t]]
        plain, batches = matching(w, t)
        for i, j in plain:
            low, _ = q.merge((left[i], a), (left[j], b))
            ready[t].append(low)
        for one in batches:
            x = q.chain([(left[i], a) for i, j in one], False)
            y = q.chain([(left[j], b) for i, j in one], False)
            for u, v in zip(x[1:], y[1:]):
                check(u[0] == v[0], "common smaller ideals")
                low, _ = q.merge(u, v)
                ready[t].append(low)
            later.append((one, x[0], y[0], a, b))
        check(len(ready[t]) == branches[t][2], "antichain formula")
    for x, y in zip(*ready):
        low, _ = q.merge(x, y)
        check(low == (0, 0), "common empty pair")
    check(q.bank[0, 0] >= value, "claimed number of empty pairs")
    red = q.steps
    q.bank.update(spare)
    for one, u, v, a, b in later:
        x = q.chain([(left[i], b) for i, j in one], False)
        y = q.chain([(left[j], a) for i, j in one], False)
        check(x[0][0] == u[0] and y[0][0] == v[0], "matching largest ideals")
        q.merge(x[0], u)
        q.merge(y[0], v)
        for r, s in zip(x[1:], y[1:]):
            check(r[0] == s[0], "remaining common ideals")
            q.merge(r, s)
    for i, x in enumerate(left):
        a, b = [right[c] for c in columns[i % 2]]
        check(q.bank[x, a] == q.bank[x, b], "leaf complement")
        for _ in range(q.bank[x, a]):
            q.merge((x, a), (x, b))
    for t in range(2):
        a, b = [right[c] for c in columns[t]]
        ys = [a | b] + [y for y in right if y not in (a, b)]
        lists = []
        for y in ys:
            items = q.collect(lambda x, z, y=y, t=t: x >> t & 1 and z == y)
            check(len(items) == size * budget // 2, "arm size")
            lists.append(q.chain(items, False))
        for group in zip(*lists):
            check(len({x for x, y in group}) == 1, "binary distributions coincide")
            q.chain(group, True)
    for y in R:
        q.chain(q.collect(lambda x, v, y=y: v == y), False)
    expected = Counter(
        {(x, y): budget * m * n for x, m in L.items() for y, n in R.items()}
    )
    check(q.bank == expected, "final counts of every complete pair")
    return red, q.steps - red


def lattice(d):
    """The actual binary ideals and their elementary two-addition moves."""
    paths_x, mass, anc = paths([2] * d)
    ideals = [0]
    for j, p in enumerate(anc):
        ideals += [x | (1 << j) for x in ideals if x & p == p]
    moves = []
    for x in ideals:
        allowed = [1 << j for j, p in enumerate(anc) if x & p == p and not x >> j & 1]
        moves.extend((x, x | e, x | f, x | e | f) for e, f in combinations(allowed, 2))
    return paths_x, mass, ideals, moves


def check_witness(law, h, a, columns):
    """Check H and Q on every binary ideal and the two relevant leaf bits."""
    paths_x, _mass, ideals, moves = law
    w = [tuple(min(v, a) for v in row) for row in h]
    p, rows = price(w, columns, 3)
    same = set(columns[0]) == set(columns[1])
    if same:
        low, t, idx = min((rows[t][k], t, k) for t in range(2) for k in range(2))
        check(low == p, "four totals")
        alpha, beta = columns[t][idx], columns[t][1 - idx]
        bits = sum(1 << (len(h) - 2 + j) for j in range(t, len(h), 2) if h[j][idx] > a)
    else:
        t = int(rows[1][2] < rows[0][2])
        idx = next(j for j in range(2) if columns[t][1 - j] not in columns[1 - t])
        alpha, beta = columns[t][idx], columns[t][1 - idx]
        branch = rows[t][3]
        parts = path_parts(w[t::2], branch)
        # Last spine node present, with index from 1 through d.
        path = paths_x[2 * branch + t]
        markers = [1 << j for j in range(path.bit_length()) if path >> j & 1]
        choice = [0] + [int(z[idx] <= z[1 - idx]) for z in parts]
        sets = [0] * len(choice)
        for j in range(t, len(h), 2):
            r = (path & paths_x[j]).bit_count()
            if h[j][idx if choice[r] else 1 - idx] > a:
                sets[r] |= 1 << (len(h) - 2 + j)

    def values(x):
        e = (x >> (1 - t)) & 1
        if same:
            a1 = (1 - e) * int(bool(x & bits))
            return (1 - e, 1 - e, 0, 0), (0, a1, 0, 0)
        r = sum(bool(x & b) for b in markers)
        k = int(bool(x & sets[r]))
        A = choice[r]
        return (1 - e, A, 1 - A, e), (0, k * A, k * (1 - A), 0)

    table = {x: values(x) for x in ideals}
    for x, (u, v) in table.items():
        check(
            all(0 <= b <= c for b, c in zip(v, u)) and v[0] == v[3] == 0,
            "bounds and complete values",
        )
        check(
            u[0] + u[3] == u[1] + u[2] and v[0] + v[3] <= v[1] + v[2],
            "second-axis signs",
        )
    for x, y, z, b in moves:
        for U, V, Y, Z in zip(table[x], table[y], table[z], table[b]):
            check(all(i + j <= r + s for i, j, r, s in zip(U, Z, V, Y)), "binary sign")
    check(table[0][0][0] == 1, "normalization")
    charge = 0
    for j, x in enumerate(paths_x):
        H, Q = table[x]
        # A full path pays at most one of the two tested indicators.
        for y, h0 in zip(columns[j % 2], h[j]):
            k = int(y == alpha) + 2 * int(y == beta)
            charge += a * Q[k] + h0 * (H[k] - Q[k])
    check(charge == p, "attainment")
    return len(moves) * 8


def test():
    from weighted_twelve import optimal

    sample = json.loads(
        (Path(__file__).parents[1] / "examples" / "path-eight.json").read_text()
    )
    check(evaluate(sample) == 1, "twisted example")
    columns = sample["columns"]
    v = [(1, 1) if i % 2 == 0 else (1, 0) if i % 4 == 1 else (0, 1) for i in range(8)]
    check(price(v, columns, 3)[0] == 0, "repeated blocks")
    rows = list(product(range(2), repeat=2))
    for d in range(1, 13):
        u = [
            (1, 1) if i % 2 == 0 else (1, 0) if i < 1 << (d - 1) else (0, 1)
            for i in range(1 << d)
        ]
        expected = 0 if d == 1 else (1 << (d - 2)) - 1
        check(price(u, columns, 3)[0] == expected, "highest-bit family")
    print("Last-digit family through depth 12 checked")
    zero = 3
    for dep in range(4):
        n = 1 << dep
        u = 2 * (1 << n) - 1
        if dep <= 2:
            brute = sum(not path_value(w)[2] for w in product(rows, repeat=n))
            check(zero == brute, "zero recurrence")
        if dep == 2:
            exact = (4**n - zero) ** 2 - (4**n - 3**n) ** 2
        zero = 2 * zero * u - u * u
    check(exact == 1416, "strict gains by counting")
    tested = improved = nonzero = 0
    for w in product(rows, repeat=8):
        ans, s = price(w, columns, 3)
        for t in range(2):
            best = min(sum(min(z) for z in path_parts(w[t::2], i)) for i in range(4))
            check(best == s[t][2], "path minimization")
        seq = min(sum(min(z) for z in w[t::2]) for t in range(2))
        check(ans >= seq, "sequential")
        tested += 1
        improved += ans > seq
        nonzero += ans > 0 and seq == 0
    print(
        "Binary weight arrays",
        tested,
        "strict gains",
        improved,
        "gains from zero",
        nonzero,
    )
    rng = Random(28124)
    moves = trials = checks = 0
    for d in range(1, 5):
        for rad, pair in [
            ([3], ((0, 1), (0, 2))),
            ([2, 2], ((2, 1), (0, 3))),
            ([3, 2], ((0, 2), (3, 1))),
        ]:
            for m in range(24):
                a = 1 + m % 3
                w = [(rng.randint(0, a), rng.randint(0, a)) for _ in range(1 << d)]
                r, b = replay(w, pair, rad, a)
                moves += r + b
                trials += 1
    print("Two-pass replays", trials, "strict merges", moves)
    for depth in (1, 2, 3, 4):
        n = 1 << depth
        for _ in range(180):
            vals = [(rng.randrange(7), rng.randrange(7)) for j in range(n)]
            p = path_value(vals)[2]
            direct = sum(min(z) for z in vals)
            residual = [(x - min(x, y), y - min(x, y)) for x, y in vals]
            check(
                p == direct + path_value(residual)[2]
                and p - direct <= 6 * (n // 2 - 1),
                "additive gap",
            )
    check(improved == nonzero == exact, "joint and sequential counts")
    for d in (1, 2, 3):
        law = lattice(d)
        for pair in [((0, 1), (0, 2)), ((1, 0), (2, 1)), ((2, 0), (0, 2))]:
            for _ in range(18):
                h = [tuple(rng.randrange(6) for _ in range(2)) for _ in range(1 << d)]
                checks += check_witness(law, h, 2, pair)
    print("Saturation witness elementary binary inequalities", checks)
    tests = 0
    for left, right in product(combinations(range(3), 2), repeat=2):
        for _ in range(80):
            w = [tuple(rng.randrange(8) for _ in range(2)) for i in range(4)]
            table = [0] * 12
            for i, row in enumerate(w):
                for k, b in zip((left, right)[i % 2], row):
                    table[3 * i + k] = b
            ans, _ = price(w, [left, right], 3)
            check(ans == optimal(table)[0], "twelve-cell agreement")
            tests += 1
    print("Direct checks against all 54 prices", tests)
    print("PASS path formula and two-pass sorting")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="?")
    arg = parser.parse_args()
    if arg.input is None:
        test()
    else:
        evaluate(json.loads(arg.input.read_text(encoding="utf-8"), parse_float=str))


if __name__ == "__main__":
    main()
