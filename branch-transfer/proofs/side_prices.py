"""Allow a different price for a row on each of the two missing-bit sides.

A file specifies the row budget, first-side size, two per-row thresholds,
a common edge charge and optionally a constant transfer between the sides.
The underlying comparison is explained in PARTNERS.md.
"""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from baseline import HERE, c, fmt, require, schedule
from partners import FIRST, GRID, SMALL, threshold
from branch_prices import costs


def side_check(w, edge, n, left, path, detail=True):
    data = path.read_text(encoding="ascii").splitlines()
    header = list(map(int, data[0].split()))
    require(len(header) in (5, 6) and header[:2] == [n, left], "side class")
    T = header[2:4]
    fee = header[4]
    shared = len(header) == 6
    mu = header[5] if shared else 0
    require(fee >= 0 and 0 <= mu <= GRID and 1 <= left <= n - left, "header")
    sizes = (left, n - left)
    signs = (mu, -mu)
    require(all((GRID + signs[d]) * SMALL <= T[d] for d in range(2)), "unlisted tail")
    named = {}
    priority = {}
    subtotal = defaultdict(int)
    pair_cut = defaultdict(int)
    paid = defaultdict(int)
    splits = {}
    blocks = 0
    for row in data[1:]:
        tag, *vals = row.split()
        args = list(map(int, vals))
        require(min(args) >= 0 and tag in ("v", "b", "c", "e"), "fields")
        if tag == "v":
            i, *x = args
            if shared:
                x = x + x
            require(len(x) == 6 and i in w and i not in named, "entry")
            named[i] = [tuple(x[:3]), tuple(x[3:])]
            for a, b, t in named[i]:
                require(b <= a <= GRID, "vertex fractions")
        elif tag == "b":
            if shared:
                i, j, q = args
                sides = (0, 1)
            else:
                side, i, j, q = args
                sides = (side,)
            for d in sides:
                require(
                    d in (0, 1)
                    and i in named
                    and j in named
                    and i != j
                    and j % 2 == 0
                    and (d, i, j) not in priority,
                    "priority",
                )
                priority[d, i, j] = q
                subtotal[d, i] += q
        elif tag == "e":
            i, j, q = args
            require(
                i in named and j in named and i != j and (i, j) not in splits, "edge"
            )
            if shared:
                require(i < j, "undirected payment")
            splits[i, j] = q
        else:
            *ids, q = args
            require(
                len(set(ids)) == len(ids) >= 3 and set(ids) <= named.keys(),
                "ordered set",
            )
            blocks += 1
            for order, i in enumerate(ids, 1):
                paid[i] += (order // 2) * q
            for i, j in combinations(sorted(ids), 2):
                pair_cut[i, j] += q

    total = [{}, {}]
    odd = {}
    for i in w:
        for d in range(2):
            a, b, t = named[i][d] if i in named else (GRID, GRID, 0)
            odd[d, i] = max(a, b + subtotal[d, i])
            adj = odd[d, i] + signs[d]
            val = -(-(max(0, adj) * w[i]) // 1)
            total[d][i] = val + t * sizes[1 - d] + paid[i]

    def rate(d, i, j):
        if j % 2:
            return odd[d, i]
        return named[i][d][1] + (j & -j) * priority.get((d, i, j), 0)

    # Test both possible orientations even if the two input tables agree.
    for a, b in combinations(sorted(named), 2):
        for i, j in ((a, b), (b, a)):
            r = GRID - rate(0, i, j) - rate(1, j, i)
            if r <= 0:
                continue
            remaining = (
                -(-(r * edge(i, j)) // 1)
                - fee
                - named[i][0][2]
                - named[j][1][2]
                - pair_cut[a, b]
            )
            if remaining <= 0:
                continue
            if shared:
                x = min(splits.get((a, b), 0), remaining)
                if i == b:
                    x = remaining - x
            else:
                x = min(splits.get((i, j), 0), remaining)
            total[0][i] += x
            total[1][j] += remaining - x

    tail = sum(max(0, total[0][i] - T[0], total[1][i] - T[1]) for i in w)
    result = F(
        sum(T[d] * sizes[d] for d in range(2)) + fee * sizes[0] * sizes[1] + tail, GRID
    )
    if detail:
        print(
            "Side sizes",
            left,
            n - left,
            "named",
            len(named),
            "lists",
            blocks,
            "priority",
            len(priority),
            "excess units",
            tail,
            "upper",
            fmt(result),
        )
    return result


def report(params, rows, loss, folder=HERE / "side-prices", n=27):
    w, edge = costs(params, rows)
    limit = loss / 2
    match = threshold(w.values(), limit, SMALL)
    parts = threshold([z for i, z in w.items() if i % 2 or i < 2 * FIRST], limit, SMALL)
    print("Matching lower", match, "odd parts lower", parts)
    values = [
        side_check(w, edge, n, l, folder / f"{l}.txt") for l in range(match, n // 2 + 1)
    ]
    require(values and max(values) <= limit, "all side sizes")
    print("Graph flow upper", fmt(max(values)), "required above", fmt(limit, False))
    print("PASS conditional side prices at least", n + 1)
    return n + 1


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--folder", type=Path, default=HERE / "side-prices")
    ap.add_argument("--loss", type=F, default=F(163, 100000))
    ap.add_argument("--rows", type=int, default=27)
    args = ap.parse_args()
    params = dict(
        c, deltas_num=list(map(int, (HERE / "height128.txt").read_text().split()))
    )
    report(params, list(schedule(params)), args.loss, args.folder, args.rows)
