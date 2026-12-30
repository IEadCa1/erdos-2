"""Can one coupling attain all per-residue ordered upper bounds at once?

Input is a list of nonnegative histograms on integer residues mod 2^D,
all of the same positive total. Return either a compressed coupling of
that denominator or one violated three-row median test. Low bits first.
See ORDERED.md.
"""

import json
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations, pairwise, product
from pathlib import Path
from random import Random


def check(ok, why):
    if not ok:
        raise ValueError(why)


def setup(counts):
    check(isinstance(counts, (tuple, list)) and counts, "empty row list")
    check(all(isinstance(row, (tuple, list)) for row in counts), "histograms")
    width = len(counts[0])
    check(width >= 2 and width & (width - 1) == 0, "power of two required")
    check(
        all(
            len(row) == width and all(type(t) is int and t >= 0 for t in row)
            for row in counts
        ),
        "entry",
    )
    den = sum(counts[0])
    check(den > 0 and all(sum(row) == den for row in counts), "common positive total")
    levels = {width: tuple(tuple(row) for row in counts)}
    step = width
    while step > 1:
        half = step // 2
        levels[half] = tuple(
            tuple(row[j] + row[j + half] for j in range(half)) for row in levels[step]
        )
        step = half
    return den, levels


def node_data(levels, den, m, u):
    return tuple((r[u], r[u + m], den - r[u] - r[u + m]) for r in levels[2 * m])


def midpoint(a, b, c):
    return a + b + c - min(a, b, c) - max(a, b, c)


def obstruction(local, D):
    """Find one triple. A row dominated at every coordinate is unnecessary."""
    for i, j, k in combinations(range(len(local)), 3):
        meds = tuple(midpoint(a, b, c) for a, b, c in zip(local[i], local[j], local[k]))
        if sum(meds) > D:
            return (i, j, k), meds
    return None


def menu_failure(counts):
    """First node having three distinct representatives of the three pairs."""
    D, tables = setup(counts)
    m = 1
    while 2 * m in tables:
        for u in range(m):
            data = node_data(tables, D, m, u)
            pairs = [(0, 1), (1, 2), (2, 0)]
            opts = [
                [i for i, row in enumerate(data) if row[a] and row[b]][:3]
                for a, b in pairs
            ]
            for choices in product(*opts):
                if len(set(choices)) == 3:
                    return (m, u, choices)
        m *= 2
    return None


def packets(local, D):
    """Positive-length slices of the three nested sets. Include the empty set."""
    for c in range(3):
        cuts = sorted({0, D} | {r[c] for r in local})
        for a, b in pairwise(cuts):
            yield c, sum(1 << i for i, r in enumerate(local) if r[c] >= b), b - a


def simplicial_order(edges):
    n = len(edges)
    alive = (1 << n) - 1
    result = []
    while alive:
        for i, row in enumerate(edges):
            if not alive >> i & 1:
                continue
            neighbours = row & alive
            rem = neighbours
            while rem:
                j = (rem & -rem).bit_length() - 1
                rem ^= 1 << j
                if rem & ~edges[j]:
                    break
            else:
                alive ^= 1 << i
                result.append(i)
                break
        else:
            raise ArithmeticError("no simplicial vertex")
    return result


def three(local, D):
    """Integral coloring using interval lengths, with no loop over D."""
    data = list(packets(local, D))
    adj = [0] * len(data)
    for j, (a, A, _) in enumerate(data):
        for i, (b, B, _) in enumerate(data[:j]):
            if a == b or A & B:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    order = simplicial_order(adj)
    runs = [(0, D)]
    for i in reversed(order):
        need = data[i][2]
        out = []
        for used, w in runs:
            if used & adj[i] or not need:
                out.append((used, w))
            else:
                take = min(w, need)
                out.append((used | 1 << i, take))
                if take < w:
                    out.append((used, w - take))
                need -= take
        check(need == 0, "clique capacity")
        runs = out
    for bits, w in runs:
        slots = {a: A for j, (a, A, _) in enumerate(data) if bits >> j & 1}
        check(
            len(slots) == 3 and slots[0] | slots[1] | slots[2] == (1 << len(local)) - 1,
            "three packets",
        )
        yield slots[0] | slots[1], slots[1], w


def refine(samples, local, m, u, D):
    """Join distributions only when the complete incoming row sets agree."""
    bins = defaultdict(list)
    for active, high, count in three(local, D):
        bins[active].append((high, count))
    out = Counter()
    for x, mass in samples.items():
        active = sum(1 << i for i, w in enumerate(x) if w % m == u)
        slot = bins[active]
        while mass:
            check(bool(slot), "incoming activity unavailable")
            high, count = slot.pop()
            n = min(count, mass)
            key = tuple(v + m * ((high >> i) & 1) for i, v in enumerate(x))
            out[key] += n
            if count > n:
                slot.append((high, count - n))
            mass -= n
    check(not any(bins.values()), "incoming activity left over")
    return out


def solve(counts):
    D, tables = setup(counts)
    current = Counter({(0,) * len(counts): D})
    m = 1
    while 2 * m in tables:
        for u in range(m):
            data = node_data(tables, D, m, u)
            fail = obstruction(data, D)
            if fail:
                ids, med = fail
                return {
                    "modulus": m,
                    "residue": u,
                    "rows": ids,
                    "medians": med,
                    "excess": sum(med) - D,
                    "denominator": D,
                }
            current = refine(current, data, m, u, D)
        m *= 2
    return {
        "atoms": tuple((w, x) for x, w in sorted(current.items())),
        "denominator": D,
    }


def verify(counts, result):
    D, tables = setup(counts)
    n = len(counts)
    check(result["denominator"] == D, "sample size")
    if "atoms" not in result:
        m, u = result["modulus"], result["residue"]
        check(2 * m in tables and 0 <= u < m, "node")
        rows = result["rows"]
        check(
            len(set(rows)) == len(rows) == 3 and all(0 <= i < n for i in rows),
            "three rows",
        )
        data = node_data(tables, D, m, u)
        med = tuple(sorted(data[i][c] for i in rows)[1] for c in range(3))
        check(
            tuple(result["medians"]) == med and sum(med) - D == result["excess"] > 0,
            "median excess",
        )
        return
    atoms = result["atoms"]
    width = len(counts[0])
    check(
        sum(w for w, x in atoms) == D
        and all(
            type(w) is int
            and w > 0
            and len(x) == n
            and all(type(v) is int and 0 <= v < width for v in x)
            for w, x in atoms
        ),
        "compressed sample",
    )
    for m, marg in tables.items():
        seen = [[0] * m for _ in range(n)]
        for w, x in atoms:
            for i, v in enumerate(x):
                seen[i][v % m] += w
            for i, j in combinations(range(n), 2):
                u, v = x[i] % m, x[j] % m
                if u != v:
                    check(
                        marg[i][u] > marg[j][u] and marg[j][v] > marg[i][v],
                        "lack of nesting",
                    )
        check(tuple(map(tuple, seen)) == marg, "row counts")


def brute(counts):
    """Try every permutation of each row of a tiny sample."""
    from itertools import permutations

    words = [
        tuple(
            sorted(set(permutations([j for j, v in enumerate(row) for _ in range(v)])))
        )
        for row in counts
    ]
    for tail in product(*words[1:]):
        sample = (words[0][0],) + tail
        try:
            verify(
                counts,
                {
                    "atoms": [(1, column) for column in zip(*sample)],
                    "denominator": sum(counts[0]),
                },
            )
            return True
        except ValueError:
            pass
    return False


def check_menus():
    opts = [tuple((mask >> i) & 1 for i in range(4)) for mask in range(1, 16)]
    bad = good = 0
    for menu in product(opts, repeat=3):
        # Three test rows, one allowed pair per selected row.
        matrix = [tuple(12 * v // sum(row) for v in row) for row in menu]
        no = menu_failure(matrix)

        def witnesses(row):
            allowed = [i for i, v in enumerate(row) if v]
            return [
                tuple(int(i == a) + int(i == b) for i in range(4))
                for a, b in combinations(allowed, 2)
            ] or [tuple(2 * v for v in row)]

        has = any(
            any(obstruction(node_data(setup(test)[1], 2, 2, u), 2) for u in range(2))
            for test in product(*(witnesses(row) for row in menu))
        )
        check(bool(no) == has, "universal menu criterion")
        bad += int(has)
        good += int(not has)
    print("Three menus modulo four", good + bad, "obstructions", bad)


def regression():
    from itertools import combinations_with_replacement

    def rows(b, d):
        return [
            tuple(v.count(i) for i in range(b))
            for v in combinations_with_replacement(range(b), d)
        ]

    total = bad = 0
    for size, D, n in [(4, 2, 4), (4, 3, 3), (8, 2, 3)]:
        for data in combinations_with_replacement(rows(size, D), n):
            result = solve(data)
            verify(data, result)
            check(("atoms" in result) == brute(data), "brute force discrepancy")
            total += 1
            bad += int("atoms" not in result)
    print("Complete small histogram checks", total, "obstructions", bad)
    check_menus()
    rng = Random(402)
    top = 0
    for _ in range(40):
        width = 16
        D = 10**15 + 37
        # All rows supported on a pair at each active node, or with
        # nested quantiles in a true hierarchy. Test large denominators.
        t = [rng.randrange(D) for i in range(9)]
        data = [(u,) + (0,) * (width - 2) + (D - u,) for u in t]
        result = solve(data)
        verify(data, result)
        check("atoms" in result, "two leaves")
        top = max(top, len(result["atoms"]))
    print("Large denominator", D, "largest compressed support", top)
    for entry in [[], [[0, 0]], [[1, 0], [1, 1]], [[1, -1, 1, 1]], [[0, 1, 1]]]:
        try:
            solve(entry)
        except ValueError:
            continue
        raise ArithmeticError("malformed input")
    print("PASS simultaneous ordered labels")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("path", nargs="?", type=Path)
    args = ap.parse_args()
    if args.path:
        doc = json.loads(args.path.read_text(encoding="utf-8"))
        counts = doc["counts"]
        result = solve(counts)
        verify(counts, result)
        print(json.dumps(result, separators=(",", ":")))
        print("First menu obstruction", menu_failure(counts))
    else:
        regression()
