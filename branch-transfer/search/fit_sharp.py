"""Regenerate polynomial witnesses for the seven universal mod-four repairs.

SciPy only selects possible columns. Rationals recover the coefficients on
those columns. Run proofs/sharp_four.py for a solver-free verification.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import json
import sys

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "proofs"))
from sharp_four import CASES, bank, feature, identities, need, polynomial, size


def interpolate(values):
    """Newton differences at x=0,1,... in the shifted variable x=k-base."""
    coeff = [[F(0)] * len(values[0]) for _ in values]
    basis = [F(1)]
    for step in range(len(values)):
        for j, c in enumerate(basis):
            coeff[j] = [u + c * v for u, v in zip(coeff[j], values[0])]
        values = [[v - u for u, v in zip(a, b)] for a, b in zip(values, values[1:])]
        basis = [
            (p - step * q) / (step + 1) for p, q in zip([F(0)] + basis, basis + [F(0)])
        ]
    return coeff


def solve(columns, target):
    data = [[F(v) for v in row] for row in zip(*columns, target)]
    n = len(columns)
    for j in range(n):
        p = next(r for r in range(j, len(data)) if data[r][j])
        data[p], data[j] = data[j], data[p]
        data[j] = [v / data[j][j] for v in data[j]]
        for k, row in enumerate(data):
            if k != j and row[j]:
                data[k] = [x - row[j] * v for x, v in zip(row, data[j])]
    need(all(not any(t) for t in data[n:]), "support fails an exact equation")
    return [row[-1] for row in data[:n]]


def fit(target, a, rng):
    need(target[0] > 0, "positive coefficient of total mass")
    columns = [feature(*state) for state in bank(a)]
    A = np.array(columns, dtype=float).T
    rhs = np.array([x / target[0] for x in target], dtype=float)
    for i in range(32):
        obj = np.zeros(A.shape[1]) if i == 0 else rng.random(A.shape[1])
        lp = linprog(obj, A_eq=A, b_eq=rhs, method="highs-ds")
        if not lp.success:
            continue
        try:
            idx = [int(v) for v in np.flatnonzero(lp.x > 1e-10)]
            x = solve([columns[j] for j in idx], target)
        except (StopIteration, ArithmeticError):
            continue
        if min(x) < 0:
            continue
        den = lcm(*(v.denominator for v in x))
        return [den] + [[j, int(v * den)] for j, v in zip(idx, x) if v]
    raise ArithmeticError("no exact representation found on the sampled supports")


def run(base):
    rng = np.random.default_rng(91246)
    data = {}
    for d in [0, 1]:
        for t in CASES:
            if t == "zu1":
                continue
            values = [polynomial(k, d, t, base == 48) for k in range(base, base + 5)]
            coeff = interpolate(values)
            if not any(coeff[-1]):
                coeff.pop()
            data[str(d) + t] = [fit(z, size(t), rng) for z in coeff]
    identities(data, base)
    return data


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--second", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    need(not args.output.exists(), "choose a new file")
    out = run(48 if args.second else 18)
    with args.output.open("x", encoding="ascii") as f:
        json.dump(out, f)
        f.write("\n")
    print(
        "Exact polynomial identities checked",
        len(out),
        "families written to",
        args.output,
    )
