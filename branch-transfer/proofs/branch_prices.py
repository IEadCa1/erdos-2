"""Bound the flow across a missing binary digit by charging selected rows.

See PARTNERS.md. A search program supplies prices. This verifier accounts for
every edge on the finite list and uses a uniform bound above the truncation.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from argparse import ArgumentParser
from baseline import HERE, require, schedule, c, fmt
from initial import Initial
from partners import FIRST, CUTOFF, SMALL, GRID, threshold, common, weights


def costs(params, rows):
    raw = weights(params, rows)
    block = Initial(31)
    # The odd-only avoidance polynomial is the same at the restricted cutoff.
    W = block.law(10001)[0][::2][::-1]
    masks = {
        i: sum(1 << j for j, p in enumerate(block.odd) if not i % p)
        for i in range(FIRST, CUTOFF + 1)
    }
    v = {i: raw[i] * W[masks[i]] for i in masks}

    def edge(i, j):
        return common(i, j, raw) * W[masks[i] | masks[j]]

    return v, edge


def upper(w, edge, limit, match, path, detail=True):
    lines = path.read_text(encoding="ascii").splitlines()
    n, degree, t, uniform = map(int, lines[0].split())
    require(
        1 <= n <= 100
        and n - match <= degree <= n
        and GRID * SMALL <= t <= GRID
        and uniform >= 0,
        "price domain",
    )
    declared = {}
    triangles = defaultdict(int)
    clique = defaultdict(int)
    bonus = defaultdict(int)
    prefix = {}
    prefer = {}
    counts = defaultdict(int)
    for line in lines[1:]:
        tag, *nums = line.split()
        a = tuple(map(int, nums))
        require(tag in ("v", "e", "c", "b") and min(a) >= 0, "price format")
        counts[tag] += 1
        if tag == "v":
            i, x, y, b = a
            require(i not in declared and i in w and 0 <= y <= x <= GRID, "vertex")
            declared[i] = (x, y, b)
        elif tag == "e":
            i, j, h = a
            require(
                i < j and (i, j) not in prefer and i in declared and j in declared,
                "edge split",
            )
            prefer[i, j] = h
        elif tag == "b":
            i, j, h = a
            require(
                i != j
                and i in declared
                and j in declared
                and j % 2 == 0
                and (i, j) not in prefix,
                "depth",
            )
            prefix[i, j] = h
            bonus[i] += h
        else:
            *ids, h = a
            require(
                len(set(ids)) == len(ids) >= 3 and set(ids) <= declared.keys(), "clique"
            )
            for order, i in enumerate(ids, 1):
                clique[i] += (order // 2) * h
            for i, j in combinations(sorted(ids), 2):
                triangles[i, j] += h

    # Round vertex fees up. If upward rounding of the beta fees made
    # the requested odd coefficient too small, raise and pay it in full.
    fee = {}
    odd = {}
    for i in w:
        a, y, b = declared.get(i, (GRID, GRID, 0))
        odd[i] = max(a, y + bonus[i])
        fee[i] = -(-(w[i] * odd[i]) // 1) + degree * b + clique[i]

    def fraction(i, j):
        if j % 2:
            return odd[i]
        return declared[i][1] + (j & -j) * prefix.get((i, j), 0)

    residual = 0
    for i, j in combinations(sorted(declared), 2):
        amount = GRID - fraction(i, j) - fraction(j, i)
        if amount <= 0:
            continue
        charge = -(-(amount * edge(i, j)) // 1)
        due = charge - uniform - declared[i][2] - declared[j][2] - triangles[i, j]
        if due > 0:
            x = min(due, prefer.get((i, j), 0))
            fee[i] += x
            fee[j] += due - x
            residual += due
    # A vertex above CUTOFF has full fractions, no further charges
    # and price at most SMALL. This covers all its incident edges.
    extra = sum(max(0, f - t) for f in fee.values())
    total = F(n * t + extra + (n * n // 4) * uniform, GRID)
    if detail:
        print(
            "Row budget",
            n,
            "degree at most",
            degree,
            "vertices",
            len(declared),
            "ordered cliques",
            counts["c"],
            "priority weights",
            counts["b"],
        )
        print(
            "Uniform node fee",
            t,
            "pair fee",
            uniform,
            "node excess",
            extra,
            "allocated edge remainder",
            residual,
        )
        print("Graph flow upper", fmt(total), "required above", fmt(limit, False))
    return n, total


def report(params, rows, loss, path, detail=True):
    w, edge = costs(params, rows)
    need = loss / 2
    match = threshold(w.values(), need, SMALL)
    parts = threshold([z for i, z in w.items() if i % 2 or i < 2 * FIRST], need, SMALL)
    if detail:
        print("Matching lower", match, "odd parts lower", parts)
    n, val = upper(w, edge, need, match, path, detail)
    require(val <= need, "insufficient charge separation")
    print("PASS conditional partner count at least", n + 1)
    return n + 1


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--prices", type=Path, default=HERE / "branch_prices.txt")
    ap.add_argument("--loss", type=F, default=F(163, 100000))
    a = ap.parse_args()
    params = dict(
        c, deltas_num=list(map(int, (HERE / "height128.txt").read_text().split()))
    )
    report(params, list(schedule(params)), a.loss, a.prices)
