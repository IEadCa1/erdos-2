"""Propose new cofactor shares for JOINT_INCIDENCE.md.

This heuristic uses a source bound and a finite LP. The proposed integer
shares are tested immediately by the same sorting inequality as in the proof.
"""

import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, csr_matrix, eye, hstack, vstack

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "proofs"))
from baseline import c, elementary_checks, schedule
from incidence import profile
from shared_incidence import SCALE, TESTS, R, bounds, ceil, proof, transfers


def model(rows, p, n, beta, limit):
    grid = bounds(p, n, beta, rows)
    C, w, _seq, last, outer = grid
    T = len(w) - 1
    start = 10000 // p + 1
    omit = 73 if p == 71 else p
    trial = sorted(((C[d], d) for d in range(start, T + 1) if d % omit), reverse=True)
    common = max(outer, ceil(int(beta * SCALE), p))
    H = {d: v for v, d in trial if v > common}
    data = {}
    for value, d in trial[:limit]:
        base = max(ceil(C[d], p), ceil(w[d] * last, SCALE))
        active = {k: v + base for k, v in transfers(d, base, grid, p, start)}
        prices = sorted(active.values(), reverse=True)
        order = sorted(
            {
                prices[m] if m < len(prices) else base
                for m in [n - 1, n // 2, n * 3 // 2, 2 * n]
            }
        )
        for threshold in order:
            if n * threshold >= p * value:
                continue
            record = {k: v - threshold for k, v in active.items() if v > threshold}
            record[d] = record.get(d, 0) + n * threshold - p * value
            data[d, threshold] = record
    return H, data, common


def propose(rows, p, n, beta, pool):
    H, data, root = model(rows, p, n, beta, pool)
    scale = 1.0e-9
    ids = sorted({i for v in data.values() for i in v} | set(H))
    ix = {d: i for i, d in enumerate(ids)}
    b = np.array([H.get(i, root) for i in ids]) * p * scale
    cols = len(data)
    ds = sorted({d for d, _ in data})
    order = {d: i for i, d in enumerate(ds)}
    aux = coo_matrix(
        (np.ones(cols), ([order[d] for d, _ in data], np.arange(cols))),
        shape=(len(ds), cols),
    )
    i = []
    j = []
    v = []
    for k, rec in enumerate(data.values()):
        for d, w in rec.items():
            i.append(ix[d])
            j.append(k)
            v.append(w * scale)
    M = coo_matrix((v, (i, j)), shape=(len(ids), cols)).tocsr()
    limit = max(root * p * scale, np.sort(b)[-n] * 0.4)
    take = (b + np.asarray(M.maximum(0).sum(axis=1)).ravel()) > limit
    M = M[take]
    b = b[take]
    nc = len(b)
    A = vstack(
        [
            hstack([M, -np.ones((nc, 1)), -eye(nc)]),
            hstack([aux, csr_matrix((len(ds), nc + 1))]),
        ]
    )
    B = np.r_[-b, np.ones(len(ds))]
    objective = np.r_[np.zeros(cols), n, np.ones(nc)]
    result = linprog(
        objective,
        A_ub=A,
        b_ub=B,
        bounds=[(0, None)] * cols + [(limit, None)] + [(0, None)] * nc,
        method="highs",
    )
    if not result.success:
        raise ArithmeticError(result.message)
    print("Unverified LP estimate", result.fun / (p**2 * scale * SCALE), flush=True)
    allowance = {}
    shares = []
    for (d, t), v in zip(data, result.x):
        q = max(0, min(R - allowance.get(d, 0), round(v * R)))
        if q:
            shares.append((d, t, q))
            allowance[d] = allowance.get(d, 0) + q
    return sorted(shares)


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--prime", type=int, required=True, choices=TESTS)
    ap.add_argument("--goal", type=int, help="desired number of multiples")
    ap.add_argument("--pool", type=int, help="number of top cylinders")
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if args.output.exists():
        ap.error("use a fresh output path")
    p = args.prime
    l, n = TESTS[p]
    if args.goal is not None:
        n = args.goal - 1
    beta = F(l, 10**6)
    pool = args.pool if args.pool else (2 * n if p in (37, 41, 67, 71) else n + 120)
    if n < p or n > 3000 or not 1 <= pool <= 6000:
        ap.error("invalid goal or pool")
    rows = list(schedule(c)) if p <= 61 else profile()[1]
    elementary_checks(rows)
    shares = propose(rows, p, n, beta, pool)
    with args.output.open("x", encoding="ascii") as out:
        print(p, n, len(shares), file=out)
        for record in shares:
            print(*record, file=out)
    proof(p, n, beta, rows, shares)
    print(
        "PASS proposed integer share test, conditional on the separate prime omission"
    )


if __name__ == "__main__":
    main()
