"""Propose side-dependent prices for the unobserved-digit test in PARTNERS.md.

This LP uses floating point. After export, every coefficient and the complete
set of pair capacities are checked by proofs/side_prices.py in rational units.
The output file must be new. A new proposal can fail to separate.
"""

from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "proofs"))
from baseline import c, HERE, schedule, F, require
from branch_prices import costs
from side_prices import side_check


def initial_lists(path):
    if not path:
        return []
    lines = path.read_text(encoding="ascii").splitlines()
    return [tuple(map(int, row.split()[1:-1])) for row in lines if row.startswith("c ")]


def separate(flow, member, nodes, prior, limit):
    """Try triangles and greedy larger lists in the incidence relaxation."""
    ids = sorted(
        (i for i in range(len(nodes)) if member[i] > 1e-7), key=lambda i: -member[i]
    )
    found = {}

    def test(group):
        key = tuple(sorted(group, key=lambda i: (-member[i], i)))
        cost = sum(flow[i, j] for i, j in combinations(key, 2))
        loss = sum((k // 2) * member[i] for k, i in enumerate(key, 1))
        # The pair within a given fee level has interchangeable positions.
        v = [nodes[i] for i in key]
        for j in range(1, len(v), 2):
            v[j : j + 2] = sorted(v[j : j + 2])
        label = tuple(v)
        if label not in prior and cost > loss + 1e-7:
            found[label] = (cost - loss) / (len(key) // 2)
        return cost - loss

    active = []
    for i, j, k in combinations(ids, 3):
        a = flow[i, j] + flow[i, k] + flow[j, k] - member[j] - member[k]
        if a > 1e-7:
            test((i, j, k))
            active.append((a, (i, j, k)))
    if not active and len(ids) > 4:
        active = [(flow[i, j], (i, j)) for i, j in combinations(ids, 2)]
    for _, pair in sorted(active, reverse=True)[: min(60, limit)]:
        current = list(pair)
        while len(current) < min(len(ids), 11):
            last = max((test(current + [u]), u) for u in ids if u not in current)[1]
            current.append(last)
    return sorted(found, key=found.get, reverse=True)[:limit]


def fit(args, w, cap):
    sides = (args.left, args.rows - args.left)
    require(
        1 <= sides[0] <= sides[1]
        and 22 <= args.floor < 100
        and 0 <= args.minimum <= args.floor,
        "row counts and thresholds",
    )
    nodes = [i for i, x in w.items() if x * 10**6 > F(str(args.floor))]
    rank = {s: i for i, s in enumerate(nodes)}
    v = [float(w[i] * 10**6) for i in nodes]
    m = len(nodes)
    require(m >= 2, "insufficient named nodes")
    edges = [
        (i, j, float(cap(a, b) * 10**6))
        for i, a in enumerate(nodes)
        for j, b in enumerate(nodes)
        if i != j and args.minimum / v[i] + args.minimum / v[j] <= 1.00001
    ]
    e = len(edges)
    slot = {(i, j): r for r, (i, j, x) in enumerate(edges)}
    # beta on a marked even neighbor. Very small candidate capacities can
    # be skipped, as the verifier never credits a missing beta.
    mark = {
        (i, j): 0
        for i, j, f in edges
        if nodes[j] % 2 == 0 and f * (nodes[j] & -nodes[j]) >= args.ratio * v[i]
    }
    mark = {ij: a for a, ij in enumerate(mark)}
    k = len(mark)
    y = 2 * m
    special = 4 * m
    threshold = special + 2 * k
    degree = threshold + 2
    excess = degree + 2 * m
    first = excess + m
    fee = first + 2 * e
    base = fee + 1
    matrix = []
    rhs = []

    def row(entries, value=0.0):
        matrix.extend((len(rhs), a, b) for a, b in entries)
        rhs.append(value)

    vertex = [
        [
            (d * m + i, v[i]),
            (degree + d * m + i, sides[1 - d]),
            (threshold + d, -1),
            (excess + i, -1),
        ]
        for d in [0, 1]
        for i in range(m)
    ]
    for pos, (i, j, f) in enumerate(edges):
        off = first + 2 * pos
        eq = [
            (degree + i, -1),
            (degree + m + j, -1),
            (off, -1),
            (off + 1, -1),
            (fee, -1),
        ]
        for d, g, h in [(0, i, j), (1, j, i)]:
            if nodes[h] % 2:
                eq.append((d * m + g, -f))
            else:
                eq.append((y + d * m + g, -f))
                if (g, h) in mark:
                    eq.append(
                        (special + d * k + mark[g, h], -f * (nodes[h] & -nodes[h]))
                    )
        row(eq, -f)
        vertex[i].append((off, 1))
        vertex[m + j].append((off + 1, 1))
    for spec in vertex:
        row(spec)
    restrictions = [[(i, -1), (y + i, 1)] for i in range(2 * m)]
    for (i, j), pos in mark.items():
        for d in [0, 1]:
            restrictions[d * m + i].append((special + d * k + pos, 1))
    for spec in restrictions:
        row(spec)

    cuts = list(
        dict.fromkeys(u for u in initial_lists(args.seed) if set(u) <= rank.keys())
    )
    for it in range(args.rounds):
        entries = matrix.copy()
        for f, group in enumerate(cuts):
            ids = [rank[i] for i in group]
            for i, j in combinations(ids, 2):
                for pair in [(i, j), (j, i)]:
                    if pair in slot:
                        entries.append((slot[pair], base + f, -1))
            for d in [0, 1]:
                for a, j in enumerate(ids, 1):
                    if a >= 2:
                        entries.append((e + d * m + j, base + f, a // 2))
        count = base + len(cuts)
        goal = np.zeros(count)
        goal[threshold : threshold + 2] = sides
        goal[excess:first] = 1
        goal[fee] = sides[0] * sides[1]
        z, i, j = zip(*entries)
        table = coo_matrix((j, (z, i)), shape=(len(rhs), count))
        bounds = [(args.minimum / p, 1.0) for p in v] * 4 + [(0, 1.0)] * (2 * k)
        bounds += [(args.floor, None)] * 2 + [(0, None)] * (count - threshold - 2)
        result = linprog(goal, table, rhs, bounds=bounds, method="highs-ds")
        require(result.success and np.isfinite(result.x).all(), "search failure")
        print(
            "Unverified round",
            it + 1,
            "lists",
            len(cuts),
            "price in millionths",
            result.fun,
            flush=True,
        )
        if it + 1 == args.rounds:
            break
        weights = -result.ineqlin.marginals
        mass = weights[e : e + m] + weights[e + m : e + 2 * m]
        graph = np.zeros((m, m))
        for (a, b, _), u in zip(edges, weights):
            graph[a, b] += u
            graph[b, a] += u
        more = separate(graph, mass, nodes, set(cuts), args.batch)
        if not more:
            break
        cuts.extend(more)
    return (
        sides,
        nodes,
        edges,
        mark,
        cuts,
        result.x,
        (y, special, threshold, degree, first, fee, base),
    )


def prices(sides, nodes, edges, mark, cuts, x, layout):
    y, special, threshold, degree, first, fee, base = layout
    m, k = len(nodes), len(mark)

    def unit(v):
        return max(0, round(float(v) * 10**9))

    def ratio(v):
        return max(0, min(10**15, round(float(v) * 10**15)))

    yield (
        sum(sides),
        sides[0],
        unit(x[threshold]),
        unit(x[threshold + 1]),
        unit(x[fee]),
    )
    for a, i in enumerate(nodes):
        vals = ["v", i]
        for j in (a, m + a):
            v = ratio(x[j])
            vals.extend((v, min(v, ratio(x[y + j])), unit(x[degree + j])))
        yield tuple(vals)
    for (a, b), ix in mark.items():
        for d in (0, 1):
            g = ratio(x[special + d * k + ix])
            if g:
                yield ("b", d, nodes[a], nodes[b], g)
    for j, (a, b, _) in enumerate(edges):
        g = unit(x[first + 2 * j])
        if g:
            yield ("e", nodes[a], nodes[b], g)
    for j, group in enumerate(cuts):
        g = unit(x[base + j])
        if g:
            yield ("c", *group, g)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--rows", type=int, default=27)
    ap.add_argument("--left", type=int, required=True)
    ap.add_argument(
        "--floor", type=float, default=28.5, help="minimum row threshold, in millionths"
    )
    ap.add_argument(
        "--minimum",
        type=float,
        default=0,
        help="lower bound on each ordinary charge in millionths",
    )
    ap.add_argument(
        "--ratio",
        type=float,
        default=0.16,
        help="minimum ratio for a proposed priority price",
    )
    ap.add_argument("--rounds", type=int, default=1)
    ap.add_argument("--batch", type=int, default=350)
    ap.add_argument(
        "--seed", type=Path, help="ordered lists from an existing price file"
    )
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    require(
        not args.output.exists() and min(args.rounds, args.batch) >= 1,
        "fresh path and positive limits",
    )
    params = dict(
        c, deltas_num=list(map(int, (HERE / "height128.txt").read_text().split()))
    )
    w, cap = costs(params, list(schedule(params)))
    fit_result = fit(args, w, cap)
    args.output.parent.mkdir(exist_ok=True, parents=True)
    with args.output.open("x", encoding="ascii") as handle:
        for line in prices(*fit_result):
            print(*line, file=handle)
    exact = side_check(w, cap, args.rows, args.left, args.output)
    print("Verified upper price for this side size only", float(exact))
