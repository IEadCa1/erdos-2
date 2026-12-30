"""Compile validated word inequalities for the signed certificate matrices.

Input format and scaling are in ORACLE.md. A proposed row must hold on all
true assignments. The families in ANCHOR.md and CLIQUES.md have direct tests.
"""

from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import lcm, gcd
from pathlib import Path
from argparse import ArgumentParser
import json

from triple_tree import ensure
from triple_facets import value, agreements
from word_oracle import minimize
from wide import parameters, target


@lru_cache(maxsize=2048)
def validate(size, length, constant, terms):
    """Change basis using g[t] = 2 A[t] - A[t-1], A[0]=1."""
    from anchor import recognize
    from full_levels import recognize as complete
    from word_oracle import Optimum
    from clique_levels import minimum_uniform
    from signed_tree import recognize as signed

    offset = constant
    prices = []
    for i, j, *row in terms:
        offset -= row[0]
        for t, a in enumerate(row):
            b = 2 * a - (row[t + 1] if t + 1 < length else 0)
            if b:
                prices.append((i, j, 2 << t, b))
    zeros = signed(size, length, constant, terms)
    if zeros is None:
        zeros = recognize(size, length, constant, terms)
    if zeros is None and complete(size, length, constant, terms):
        zeros = (0,) * size
    if zeros is not None:
        best = Optimum(F(0), zeros, 0, 0)
    else:
        uniform = minimum_uniform(size, length, constant, terms)
        if uniform is None:
            best = minimize(size, prices, offset)
        else:
            answer, labels = uniform
            best = Optimum(F(answer), labels, 0, 0)
    ensure(best.value >= 0, "invalid linear word inequality")
    # Verify the attaining tuple from its digits, before any lifting.
    score = constant
    for i, j, *row in terms:
        u = best.labels[i] ^ best.labels[j]
        for t, a in enumerate(row):
            if u % (1 << t) == 0:
                score += a * (-1 if (u >> t) & 1 else 1)
    ensure(score == best.value, "word minimizer")
    return best


def compile_rows(rows, depth, naux):
    """Return one total fee and a list of matrix contributions per digit."""
    ensure(type(rows) is list and 1 <= depth <= 7, "table or depth")
    cost = 0
    add = [[] for _ in range(depth)]
    for row in rows:
        ensure(
            type(row) is dict
            and set(row) == {"levels", "variables", "constant", "terms", "units"},
            "keys",
        )
        levels = row["levels"]
        ids = row["variables"]
        c, h = row["constant"], row["units"]
        ensure(
            type(levels) is list
            and levels
            and all(type(i) is int and 1 <= i <= depth for i in levels)
            and sorted(set(levels)) == levels,
            "digits",
        )
        ensure(
            type(ids) is list
            and len(ids) >= 2
            and all(type(i) is int and 0 <= i < naux for i in ids),
            "law index",
        )
        ensure(type(c) is int and c >= 0 and type(h) is int and h > 0, "price")
        ensure(type(row["terms"]) is list and row["terms"], "term list")
        for term in row["terms"]:
            ensure(
                type(term) is list
                and len(term) == 2 + len(levels)
                and all(type(v) is int for v in term)
                and 0 <= term[0] < term[1] < len(ids),
                "local pair",
            )
        terms = tuple(map(tuple, row["terms"]))
        validate(len(ids), len(levels), c, terms)
        for i, j, *coeff in terms:
            for t, b in zip(levels, coeff):
                if b:
                    den = 1 << t
                    ensure((h * b) % den == 0, "nonintegral pair price")
                    add[t - 1].append((ids[i], ids[j], -(b * h // den)))
        cost += c * h
    return cost, add


def from_file(path, depth, naux):
    if path.suffix == ".hgz":
        from signed_prices import read

        return read(path, depth, naux)
    if path.suffix == ".gz":
        import gzip

        with gzip.open(path, "rt", encoding="utf-8") as stream:
            rows = json.load(stream)
    else:
        rows = json.loads(path.read_text(encoding="utf-8"))
    return compile_rows(rows, depth, naux)


def wide_cut(n):
    _, pairs, m, _, _, _ = parameters(n)
    bound = (n * n - 1) // 2
    u = Counter()
    v = Counter()
    u[0, n] += bound
    for i in range(1, n):
        u[0, i] -= n - 1
    for j in range(1, m):
        u[n, n + j] -= 2
    for j, (a, b) in enumerate(pairs):
        v[a, n + j] -= 2
        v[b, n + j] += 2
    return {
        "levels": [1, 2],
        "variables": list(range(n + m)),
        "constant": bound + (n - 1) ** 2 + 2 * (m - 1),
        "terms": [[i, j, u[i, j], v[i, j]] for i, j in sorted(u.keys() | v.keys())],
        "units": 4,
    }


def triple_cut(depth, distinguished, choices):
    """Compile (3) in MEMORY.md into integer coefficients on the g rows."""
    test = ("test", depth, distinguished, tuple(choices))
    ensure(
        depth >= 1
        and len(choices) == max(0, depth - 2)
        and all(0 <= x <= 3 for x in [distinguished, *choices]),
        "choices",
    )
    raw = [[0] * 3 for _ in range(depth)]
    center = value(test, agreements(raw))
    rates = []
    for t in range(depth):
        for i in range(3):
            raw[t][i] = 1
            rates.append(value(test, agreements(raw)) - center)
            raw[t][i] = 0
    denom = lcm(*(v.denominator for v in [center] + rates))
    c, *nums = [int(v * denom) for v in [center] + rates]
    divisor = gcd(c, *nums)
    return {
        "levels": list(range(1, depth + 1)),
        "variables": [0, 1, 2],
        "constant": c // divisor,
        "units": 1 << depth,
        "terms": [
            [i, j, *[x // divisor for x in nums[k::3]]]
            for k, (i, j) in enumerate(combinations(range(3), 2))
        ],
    }


def tests():
    from quadruples import four_cuts, EDGES
    from triple_tree import SIGNS

    for r in (1, 2, 3):
        for t in range(4):
            sample = triple_cut(3, t, [r])
            sample["units"] = 2
            cost, stages = compile_rows([sample], 3, 3)
            ensure(cost == 10, "three-level cost")
            for s, level in enumerate(stages):
                signs = tuple(x for i, j, x in level)
                check = (
                    SIGNS[r]
                    if s == 0
                    else tuple(-x for x in SIGNS[r])
                    if s == 1
                    else tuple(-x for x in SIGNS[t])
                )
                ensure(signs == check, "three-level products")
    for l, r in ((1, 2), (1, 3), (2, 3)):
        for row in four_cuts():
            data = {
                "levels": [l, r],
                "variables": [0, 1, 2, 3],
                "constant": row[0],
                "units": 1 << r,
                "terms": [
                    [i, j, row[1 + k], row[7 + k]] for k, (i, j) in enumerate(EDGES)
                ],
            }
            fee, mat = compile_rows([data], 3, 4)
            ensure(fee == row[0] * (1 << r), "four-word cost")
            for t in range(1, 4):
                raw = (
                    {}
                    if t not in (l, r)
                    else {
                        (i, j): -row[(1 if t == l else 7) + k] * (1 << (r - t))
                        for k, (i, j) in enumerate(EDGES)
                    }
                )
                ensure(
                    {(i, j): x for i, j, x in mat[t - 1]}
                    == {e: a for e, a in raw.items() if a},
                    "four-word products",
                )
    print(
        "All 12 signed triple patterns and 272 four-word patterns on three digit pairs agree"
    )
    example = Path(__file__).resolve().parents[1] / "examples" / "extra-cuts.json"
    rows = json.loads(example.read_text())
    ensure(rows == [wide_cut(5), triple_cut(4, 1, [1, 2])], "reference prices")
    fee, mat = compile_rows(rows, 4, 15)
    a, b = target(5)
    agreements_by_pair = dict(zip(combinations(range(15), 2), zip(a, b)))
    result = F(rows[0]["constant"])
    for i, j, h, k in rows[0]["terms"]:
        p, q = agreements_by_pair[i, j]
        result += h * (2 * p - 1) + k * (2 * q - p)
    ensure(result == -F(1, 25), "wide example")
    print(
        "Two extra rows, integer fee",
        fee,
        "terms per digit",
        list(map(len, mat)),
        "doubled wide inequality on the infeasible example",
        result,
    )
    bad = wide_cut(5)
    bad["constant"] -= 1
    try:
        compile_rows([bad], 2, 15)
    except ArithmeticError as exc:
        ensure("invalid linear word inequality" in str(exc), "wrong rejection")
    else:
        raise ArithmeticError("invalid inequality accepted")
    print("PASS general linear word prices and rejection of a false cut")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("file", nargs="?", type=Path)
    p.add_argument("--depth", type=int, default=7)
    p.add_argument("--variables", type=int, default=20480)
    a = p.parse_args()
    if a.file is None:
        tests()
    else:
        fee, mat = from_file(a.file, a.depth, a.variables)
        print("Fee in integer units", fee, "terms", list(map(len, mat)))
        print("PASS all supplied linear word inequalities are valid")
