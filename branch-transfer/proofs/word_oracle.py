"""Minimize a linear agreement test without listing all tuples of residues.

The elimination tables are indexed by common-prefix patterns in the live
set of words. They work on a chain or on a whole finite divisor lattice.
The small rational LP can also separate incomplete agreement data.
See ORACLE.md.
"""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import gcd, lcm, prod
from random import Random
from argparse import ArgumentParser
from pathlib import Path
import json

from product_lp import factors, representatives
from control_lp import solve_max
from triple_tree import ensure


def pairs(vertices):
    return combinations(vertices, 2)


def key(w, M):
    return tuple(gcd(x - y, M) for x, y in pairs(w))


@lru_cache(maxsize=64)
def patterns(size, M):
    """All realizable gcd tables on one bag, in pair order."""
    axes = []
    for p, e in factors(M):
        power = p**e
        axes.append([key(x, power) for x in representatives(size, p, e)])
    if not axes:
        return ((1,) * (size * (size - 1) // 2),)
    return tuple(tuple(prod(v) for v in zip(*state)) for state in product(*axes))


def fill(M, targets):
    """Assign one label from the distances to the already assigned words."""
    result = 0
    for p, e in factors(M):
        a = 0
        scale = 1
        for _ in range(e):
            next_scale = scale * p
            forced = set()
            forbidden = set()
            for label, g in targets:
                bit = (label // scale) % p
                if g % next_scale == 0:
                    forced.add(bit)
                elif g % scale == 0:
                    forbidden.add(bit)
            ensure(len(forced) <= 1, "incompatible prefixes")
            digit = next(iter(forced)) if forced else next(d for d in range(p) if d not in forbidden)
            ensure(digit not in forbidden, "no child")
            a += digit * scale
            scale = next_scale
        co = M // scale
        result += a * co * pow(co, -1, scale)
    result %= M
    ensure(all(gcd(result - v, M) == g for v, g in targets), "inconsistent lift")
    return result


@dataclass(frozen=True)
class Optimum:
    value: F
    labels: tuple
    width: int
    entries: int


def edge(n, i, j, m):
    ensure(all(type(x) is int for x in (i, j, m)) and 0 <= i < j < n and m >= 2, "pair or modulus")


def price(labels, terms, constant=0):
    return constant + sum(x for i, j, m, x in terms if (labels[i] - labels[j]) % m == 0)


def minimize(n, terms, constant=0):
    ensure(type(n) is int and n >= 1, "word count")
    basis = defaultdict(dict)
    M = 1
    for i, j, m, y in terms:
        edge(n, i, j, m)
        ensure(type(y) in (F, int), "only exact prices")
        if y:
            M = lcm(M, m)
            loc = basis[i, j]
            loc[m] = loc.get(m, 0) + y
    factors_now = []
    for (i, j), row in basis.items():
        costs = {state: sum(y for m, y in row.items() if state[0] % m == 0) for state in patterns(2, M)}
        factors_now.append(((i, j), costs))
    order = []
    width = 0
    entries = 0
    current = set(range(n))
    result = constant
    while current:
        graph = {u: set() for u in current}
        for vs, _ in factors_now:
            for i, j in pairs(vs):
                graph[i].add(j)
                graph[j].add(i)

        def score(i):
            return sum(b not in graph[a] for a, b in pairs(graph[i])), len(graph[i]), i

        x = min(current, key=score)
        current.remove(x)
        nbrs = tuple(sorted(graph[x]))
        if not nbrs:
            order.append((x, (), {(): ()}))
            continue
        width = max(width, len(nbrs))
        bag = (x,) + nbrs
        loc = {tuple(sorted(ij)): u for u, ij in enumerate(pairs(bag))}
        used = []
        keep = []
        for vs, vals in factors_now:
            if x in vs:
                used.append(([loc[a] for a in pairs(vs)], vals))
            else:
                keep.append((vs, vals))
        table = {}
        choice = {}
        keys = patterns(len(bag), M)
        entries += len(keys)
        for mat in keys:
            remaining = mat[len(nbrs) :]
            cost = sum(vals[tuple(mat[k] for k in indices)] for indices, vals in used)
            if remaining not in table or cost < table[remaining]:
                table[remaining] = cost
                choice[remaining] = mat[: len(nbrs)]
        if len(nbrs) == 1:
            result += table[()]
        else:
            keep.append((nbrs, table))
        factors_now = keep
        order.append((x, nbrs, choice))
    chosen = {}
    for i, vs, choices in reversed(order):
        w = tuple(chosen[j] for j in vs)
        chosen[i] = fill(M, list(zip(w, choices[key(w, M)])))
    labels = tuple(chosen[i] for i in range(n))
    ensure(price(labels, terms, constant) == result, "witness value")
    return Optimum(result, labels, width, entries)


def fit(n, edges):
    """Column-generation LP. An edge is (i,j,modulus,agreement probability)."""
    rows = []
    for i, j, m, p in edges:
        edge(n, i, j, m)
        ensure(type(p) in (int, str, F) and 0 <= F(p) <= 1, "rational probability")
        rows.append((i, j, m, F(p)))
    ensure(len(set((i, j, m) for i, j, m, p in rows)) == len(rows), "duplicate inputs")
    labels = [(0,) * n]
    while True:
        N = len(labels)
        limits = [(dict.fromkeys(range(N), 1), F(1))]
        for i, j, m, p in rows:
            yes = {k: 1 for k, w in enumerate(labels) if (w[i] - w[j]) % m == 0}
            no = {k: 1 for k in range(N) if k not in yes}
            limits.extend(((yes, p), (no, 1 - p)))
        v, x, y = solve_max([1] * N, limits)
        if v == 1:
            support = [(p, a) for p, a in zip(x, labels) if p]
            ensure(sum(p for p, a in support) == 1 and all(p > 0 for p, a in support), "law")
            for i, j, m, b in rows:
                ensure(sum(p for p, a in support if (a[i] - a[j]) % m == 0) == b, "bad atom law")
            return {"law": support, "columns": N}
        const = y[0] + sum(y[2::2]) - 1
        terms = [(i, j, m, a - b) for (i, j, m, _), a, b in zip(rows, y[1::2], y[2::2]) if a != b]
        target = {(i, j, m): p for i, j, m, p in rows}
        violation = const + sum(r * target[i, j, m] for i, j, m, r in terms)
        ensure(violation == v - 1 < 0, "dual normalization")
        best = minimize(n, terms, const)
        if best.value >= 0:
            return {
                "constant": const,
                "terms": terms,
                "value": violation,
                "minimum": best.value,
                "minimizer": best.labels,
                "columns": N,
            }
        ensure(best.labels not in labels, "column repeated")
        labels.append(best.labels)


def tests():
    rng = Random(4261)
    seen = 0
    for M in (2, 4, 6, 8, 12):
        ds = [d for d in range(2, M + 1) if M % d == 0]
        for n in (2, 3, 4):
            direct = [(0,) + x for x in product(range(M), repeat=n - 1)]
            ensure(set(patterns(n, M)) == {key(w, M) for w in direct}, "state orbit")
            for _ in range(9):
                terms = [
                    (i, j, m, F(rng.randrange(-8, 9), rng.randrange(1, 6)))
                    for i, j in pairs(range(n))
                    for m in ds
                    if rng.randrange(3)
                ]
                best = minimize(n, terms)
                ensure(best.value == min(price(w, terms) for w in direct), "direct minimum")
                seen += 1
    print("Checked against complete enumeration", seen)
    # A long chain with two moduli. There are far too many assignments
    # to list but only a few boundary patterns.
    n = 100
    terms = [(i, i + 1, m, a) for i in range(n - 1) for m, a in ((3, -1), (4, 2))]
    trial = minimize(n, terms)
    ensure(trial.value == 1 - n and trial.width == 1, "chain")
    print(
        "One hundred words, minimum", trial.value, "width", trial.width, "states visited", trial.entries
    )
    examples = Path(__file__).resolve().parents[1] / "examples"
    raw = json.loads((examples / "mod12.json").read_text())
    rows = [
        (i, j, int(m), p)
        for m, values in raw["agreement"].items()
        for (i, j), p in zip(pairs(range(4)), values)
    ]
    out = fit(4, rows)
    ensure("terms" in out and out["value"] < 0, "mixed separation")
    print("Rejected mod-12 joint law in", out["columns"], "columns, violation", out["value"])
    sample = json.loads((examples / "sparse.json").read_text())
    law = fit(sample["words"], sample["edges"])
    ensure("law" in law, "partial probability table")
    print("Partial agreement law with", len(law["law"]), "atoms")
    print("PASS elimination on common-prefix patterns and exact column generation")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("file", nargs="?", type=Path)
    args = p.parse_args()
    if not args.file:
        tests()
    else:
        spec = json.loads(args.file.read_text(encoding="utf-8"))
        if "edges" in spec:
            out = fit(spec["words"], spec["edges"])
        else:
            rows = [(i, j, d, F(w)) for i, j, d, w in spec["terms"] if type(w) in (str, int)]
            ensure(
                len(rows) == len(spec["terms"]) and type(spec.get("constant", 0)) in (str, int),
                "rational data",
            )
            out = vars(minimize(spec["words"], rows, F(spec.get("constant", 0))))
        print(json.dumps(out, default=str, indent=2))
