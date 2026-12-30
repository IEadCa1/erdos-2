"""Propose a row-count certificate after the restricted height calculation.

All primal data are recomputed by proofs/partners.py.  The scipy solve
here need not be exact and is never called by the verifier.
"""

from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "proofs"))
from baseline import HERE, schedule, c, require
from partners import FIRST, CUTOFF, GRID, common, weights


def fit(w, n, matching):
    base = 25.0
    D = n - matching
    nodes = [i for i in range(FIRST, CUTOFF + 1) if w[i] * 10**6 > base]
    v = [float(w[i] * 10**6) for i in nodes]
    edges = [
        (i, j, float(common(nodes[i], nodes[j], w) * 10**6))
        for i, j in combinations(range(len(nodes)), 2)
        if base / v[i] + base / v[j] < 1.0000001
    ]
    M = len(nodes)
    T = M
    B = T + 1
    F = B + M
    R = F + M
    cnt = R + len(edges)
    goal = np.zeros(cnt)
    goal[T] = n
    goal[F:] = 1.0
    a = []
    rhs = []

    def row(entries):
        a.extend((len(rhs), j, z) for j, z in entries)
        rhs.append(0.0)

    for i, x in enumerate(v):
        row([(i, x), (T, -1.0), (B + i, D), (F + i, -1.0)])
    for e, (i, j, r) in enumerate(edges):
        row([(i, -r), (j, -r), (B + i, -1.0), (B + j, -1.0), (R + e, -1.0)])
        rhs[-1] = -r
    x, y, z = zip(*a)
    solution = linprog(
        goal,
        coo_matrix((z, (x, y)), shape=(len(rhs), cnt)),
        np.array(rhs),
        bounds=[(base / t, 1.0) for t in v] + [(base, None)] + [(0.0, None)] * (cnt - M - 1),
    )
    require(solution.success, "auxiliary solve")
    out = solution.x
    unit = GRID // 10**6
    data = [
        (i, max(0, min(GRID, round(GRID * out[j]))), max(0, round(unit * out[B + j])))
        for j, i in enumerate(nodes)
    ]
    print("Unverified upper price in millionths", solution.fun)
    return [(n, matching, round(unit * out[T]))] + data


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rows", type=int, default=19)
    parser.add_argument("--matching", type=int, default=8)
    parser.add_argument("--rates", type=Path, default=HERE / "height128.txt")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    params = c.copy()
    params["deltas_num"] = list(map(int, args.rates.read_text().split()))
    data = fit(weights(params, list(schedule(params))), args.rows, args.matching)
    with args.output.open("x", encoding="ascii") as f:
        for row0 in data:
            print(*row0, file=f)
