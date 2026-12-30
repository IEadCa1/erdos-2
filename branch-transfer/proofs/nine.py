"""A symmetric eight-label table at modulus 9 with denominator eleven.

Every one of the 56 entries is needed in either the agreement or the
ternary contrast coordinates. The supplied finite repair distributions
are checked on all the pairs, with no optimizer or polytope code.
"""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations
from math import lcm
from pathlib import Path
import json
from argparse import ArgumentParser


def ensure(v):
    if not v:
        raise ArithmeticError("modulus nine certificate")


EDGES = list(combinations(range(8), 2))
TYPES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (3, 3)]
DEN = 11
A = [3, 4, 4, 8, 6, 6, 7]
B = [3, 4, 4, 3, 2, 2, 3]
DATA = Path(__file__).resolve().parents[1] / "examples" / "nine-orbits.json"


def kind(i, j):
    return TYPES.index((min(i, 3), min(j, 3)))


def agreement(i, j):
    k = kind(i, j)
    return A[k], B[k]


def target():
    return [x for layer in zip(*(agreement(i, j) for i, j in EDGES)) for x in layer]


def coefficients():
    u = [25, 41, 33, -6, -4, -8, -6]
    v = [-39, -69, -54, 9, 6, 12, 9]
    return [row[kind(i, j)] for row in (u, v) for i, j in EDGES]


def evaluate(obs, den):
    return 84 * den + sum(h * v for h, v in zip(coefficients(), obs))


def complete_check():
    # Translate word 0 to zero. The five ordinary leaves can be sorted.
    values = {}
    for i, j in EDGES:
        k = kind(i, j)
        u, v = (
            coefficients()[EDGES.index((i, j))],
            coefficients()[28 + EDGES.index((i, j))],
        )
        values[k] = [u * int(t % 3 == 0) + v * int(t % 9 == 0) for t in range(-8, 9)]
    tests = [(i, j, values[kind(i, j)]) for i, j in EDGES]
    count = 0
    for suffix in combinations_with_replacement(range(9), 5):
        for z in range(9):
            for w in range(9):
                s = (0, z, w) + suffix
                ensure(84 + sum(prices[s[i] - s[j] + 8] for i, j, prices in tests) >= 0)
                count += 1
    ensure(count == 104247 and evaluate(target(), DEN) == -1)
    return count


def samples(bank, level, i, j):
    """Expand the witness for a signed entry by all ordinary-leaf permutations."""
    mark = [k for k in (i, j) if k >= 3]
    fixed = [0, 1, 2] + mark
    free = [k for k in range(3, 8) if k not in mark]
    a, b = [p if p < 3 else 3 + mark.index(p) for p in (i, j)]
    key = f"{level}{a}{b}"
    out = {}
    for n, rep in bank[key]:
        ensure(
            type(n) is int and n > 0 and len(rep) == 8 and set(rep) <= set("012345678")
        )
        for order in permutations(free):
            w = [0] * 8
            for k, x in zip(fixed + list(order), rep):
                w[k] = int(x)
            v = tuple(w)
            out[v] = out.get(v, 0) + n
    return {w: F(n, sum(out.values())) for w, n in out.items()}


def repair(bank, kind, level, i, j):
    ensure(0 <= i < j < 8 and level in (1, 2) and kind in ("agreement", "signed"))
    X = samples(bank, level, i, j)
    if level == 2 or kind == "signed":
        return X
    # Only the first agreement is omitted. Combine the two contrast
    # repairs so that the second agreement is restored exactly.
    e = EDGES.index((i, j))
    u, v = coefficients()[e], coefficients()[28 + e]
    a = F(3 * u + v, 3 * u)
    ensure(0 < a < 1)
    Y = samples(bank, 2, i, j)
    return {w: a * X.get(w, 0) + (1 - a) * Y.get(w, 0) for w in X.keys() | Y.keys()}


def check(law, kind, level, i, j):
    ensure(law and min(law.values()) > 0 and sum(law.values()) == 1)
    den = lcm(*(q.denominator for q in law.values()))
    rows = [(int(v * den), w) for w, v in law.items()]
    obs = [
        sum(n for n, w in rows if (w[a] - w[b]) % d == 0)
        for d in [3, 9]
        for a, b in EDGES
    ]
    ensure(evaluate(obs, den) == 0)
    diff = [DEN * x - den * y for x, y in zip(obs, target())]
    if kind == "signed":
        diff = [3 * x for x in diff[:28]] + [
            3 * y - x for x, y in zip(diff[:28], diff[28:])
        ]
    ensure(
        [k for k, z in enumerate(diff) if z] == [(level - 1) * 28 + EDGES.index((i, j))]
    )
    return {"denominator": den, "samples": sorted(rows)}


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--omit", nargs=4, metavar=("KIND", "LEVEL", "I", "J"))
    ap.add_argument("--input", type=Path, default=DATA)
    args = ap.parse_args()
    bank = json.loads(args.input.read_text(encoding="ascii"))
    ensure(len(bank) == 14)
    if args.omit:
        omitted = (args.omit[0], *map(int, args.omit[1:]))
        print(json.dumps(check(repair(bank, *omitted), *omitted)))
    else:
        print("Translated, sorted assignments checked", complete_check())
        print("Seven edge classes", TYPES)
        print("Common denominator", DEN, "first agreements", A, "second agreements", B)
        total = 0
        for mode in ["agreement", "signed"]:
            for d in (1, 2):
                for x, y in EDGES:
                    check(repair(bank, mode, d, x, y), mode, d, x, y)
                    total += 1
        ensure(total == 112)
        print("PASS modulus nine, violation -1/11, all 112 individual omissions")
