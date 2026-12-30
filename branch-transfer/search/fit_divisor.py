"""Find sharp deletion laws in the one-negative family.

A floating solver selects a set of columns. Recompute the weights over Q
and independently test the ordinary agreement probabilities and all
contrasts before saving. See DIVISOR_REPAIR.md and SEARCH.md.
"""

import json
import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
from random import Random

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "proofs"))
from contrast_space import check, divisors
from sharp_divisors import limit, verify_one


def characters(q):
    """Forward triangular solve instead of the checker's Mobius sum."""
    table = {1: np.ones(q, dtype=np.int64)}
    for d in divisors(q)[1:]:
        table[d] = d * (np.arange(q) % d == 0) - sum(
            row for e, row in table.items() if d % e == 0
        )
    table.pop(1)
    return list(table), np.stack(list(table.values()), axis=-1)


def templates(q, a, same, draws, seed):
    # Translation makes one positive position 0. Multiplication by units
    # makes the second designated symbol a divisor, or zero.
    rng = Random(seed + q + same)
    for x in [0] + list(divisors(q)[1:-1]) + [1]:
        if not draws:
            for R in combinations(range(q), a - 1):
                for z in range(q) if same else (x,):
                    if 0 not in R and z != 0:
                        continue
                    if same and x not in R and z != x:
                        continue
                    if same and x == 0 and (z != 0 or 0 not in R):
                        continue
                    yield (x, z, *R)
            continue

        seen = set()
        for rep in range(draws):
            z = x
            if same:
                z = rng.choice([0, x, *range(q)]) if rep % 3 else rng.choice([0, x])
                if not x:
                    z = 0
            forced = set()
            forbidden = set()
            if z or (same and not x):
                forced.add(0)
            if same and z != x:
                forced.add(x)
            if z not in forced:
                (forbidden if rep % 2 else forced).add(z)
            available = sorted(set(range(q)) - (forced | forbidden))
            R = sorted(forced | set(rng.sample(available, a - 1 - len(forced))))
            key = (x, z, *R)
            if key not in seen:
                seen.add(key)
                yield key


def statistics(table, key, same):
    x, z, *R = key
    other = R + [z]
    other.remove(0)
    if same:
        other.remove(x)
    y = np.array(other)
    rows = [table[x], table[y].sum(axis=0), table[y - x].sum(axis=0)]
    if same:
        rows.extend([table[z], table[z - x], table[y - z].sum(axis=0)])
    data = table[y[None, :] - y[:, None]]
    rows.append((data.sum(axis=(0, 1)) - len(y) * table[0]) // 2)
    return tuple(np.array(rows).ravel())


def exact_weights(A, b):
    # The LP presolver may have dropped redundant equations.
    rows = [[*map(int, row), v] for row, v in zip(A, b)]
    n = A.shape[1]
    for j in range(n):
        k = next((k for k in range(j, len(rows)) if rows[k][j]), None)
        check(k is not None, "dependent LP support")
        rows[j], rows[k] = rows[k], rows[j]
        scale = F(rows[j][j])
        pivot = rows[j] = [v / scale for v in rows[j]]
        for i, row in enumerate(rows):
            if i != j and row[j]:
                rows[i] = [x - row[j] * p for x, p in zip(row, pivot)]
    sol = [row[-1] for row in rows[:n]]
    check(sol and min(sol) > 0, "negative or empty support")
    check(
        all(sum(int(v) * p for v, p in zip(row, sol)) == rhs for row, rhs in zip(A, b)),
        "moment solution",
    )
    return sol


def solve(q, same, draws, seed):
    a = q // 2 + 1
    ds, table = characters(q)
    lam = limit(q)
    kept = {statistics(table, k, same): k for k in templates(q, a, same, draws, seed)}
    patterns = list(kept.values())
    mat = np.vstack([np.array(list(kept)).T, np.ones(len(kept), dtype=np.int64)])
    m = a - 1 - int(same)
    mult = (
        [-1 if same else 1, -m, -m if same else m]
        + ([1, 1, m] if same else [])
        + [-comb(m, 2)]
    )
    base = [j * int(x) * lam for j in mult for x in table[0]] + [F(1)]
    for t, e in enumerate(ds):
        rhs = base[:]
        rhs[t] += (2 * same - 1) * (1 - lam)
        out = linprog(
            np.zeros(len(kept)), A_eq=mat, b_eq=list(map(float, rhs)), method="highs-ds"
        )
        check(out.success, "candidate set insufficient or LP unsuccessful")
        cols = np.flatnonzero(out.x > 1.0e-8)
        sol = exact_weights(mat[:, cols], rhs)
        law = [[*patterns[k], str(p)] for k, p in zip(cols, sol)]
        verify_one(q, same, e, law)
        print(
            "Modulus",
            q,
            "two positives",
            same,
            "divisor",
            e,
            "atoms",
            len(law),
            flush=True,
        )
        yield {"q": q, "a": a, "same": int(same), "delete": e, "law": law}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("modulus", nargs="+", type=int)
    parser.add_argument(
        "--draws", type=int, help="tries per second residue, zero for enumeration"
    )
    parser.add_argument("--seed", type=int, default=4190)
    parser.add_argument("--output", type=Path, help="new JSON output file")
    args = parser.parse_args()
    records = []
    for q in args.modulus:
        check(q >= 4 and len(divisors(q)) > 2, "choose a composite modulus")
        draws = args.draws if args.draws is not None else (0 if q <= 14 else 150)
        check(draws >= 0, "negative sample size")
        for same in (False, True):
            records.extend(solve(q, same, draws, args.seed))
    if args.output:
        with args.output.open("x", encoding="ascii") as out:
            json.dump(records, out, separators=(",", ":"))
            print(file=out)
    print("PASS exact weights and congruence counts", len(records))
