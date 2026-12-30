"""Exact agreement probabilities on several prime-power trees at once.

Input is a JSON table on divisors of a common modulus. Columns are in
lexicographic order of the pairs of words. Unspecified divisors are free.
For small groups, return a law on actual tuples or a separating inequality.
"""

from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache
from math import lcm
from pathlib import Path
from argparse import ArgumentParser
import json

from control_lp import solve_max
from prefix_lp import Law, Separator, parse, refine
from triple_tree import ensure


def factors(m):
    k = 2
    out = []
    while k * k <= m:
        e = 0
        while m % k == 0:
            e += 1
            m //= k
        if e:
            out.append((k, e))
        k += 1
    if m > 1:
        out.append((m, 1))
    return out


@lru_cache(None)
def representatives(n, p, e):
    """One tuple per path of equal-prefix partitions on one prime."""
    layer = [((0,) * n, (0,) * n)]
    size = 1
    for _ in range(e):
        out = []
        for old, words in layer:
            for new in refine(old, p):
                digits = {}
                w = list(words)
                for j, (g, v) in enumerate(zip(old, new)):
                    loc = digits.setdefault(g, {})
                    w[j] += size * loc.setdefault(v, len(loc))
                out.append((new, tuple(w)))
        layer = out
        size *= p
    return tuple(w for _, w in layer)


def row(n, divisors, words):
    return tuple(
        tuple(int((words[i] - words[j]) % m == 0) for i, j in combinations(range(n), 2))
        for m in divisors
    )


@lru_cache(None)
def vertices(n, divisors):
    mod = lcm(*divisors)
    pieces = []
    for p, e in factors(mod):
        # Ordinary CRT idempotents to name one integer representative.
        q = p**e
        step = mod // q
        unit = step * pow(step, -1, q)
        pieces.append(
            tuple(tuple((x * unit) % mod for x in words) for words in representatives(n, p, e))
        )
    result = {}
    for point in product(*pieces):
        words = tuple(sum(x) % mod for x in zip(*point))
        result.setdefault(row(n, divisors, words), words)
    return result


def check(n, divisors, data, out):
    if isinstance(out, Law):
        ensure(all(v > 0 for v, w in out.atoms) and sum(v for v, w in out.atoms) == 1, "probability law")
        for m, values in zip(divisors, data):
            for (i, j), b in zip(combinations(range(n), 2), values):
                ensure(sum(v for v, w in out.atoms if (w[i] - w[j]) % m == 0) == b, "agreement mismatch")
        return
    ensure(
        out.value(data) < 0 and min(out.value(w) for w in vertices(n, divisors)) >= 0,
        "invalid product cut",
    )


def separate(n, divisors, data):
    divisors = tuple(divisors)
    if (
        not divisors
        or any(type(m) is not int or m < 2 for m in divisors)
        or len(set(divisors)) != len(divisors)
    ):
        raise ValueError("distinct integer moduli above one required")
    rows = parse(n, divisors, data)
    width = n * (n - 1) // 2
    cols = vertices(n, divisors)
    constraints = [({j: 1 for j in range(len(cols))}, 1)]
    for u, v in enumerate(rows):
        for r, target in enumerate(v):
            for side in (0, 1):
                a = {j: 1 for j, w in enumerate(cols) if w[u][r] == side}
                constraints.append((a, target if side else 1 - target))
    opt, x, y = solve_max([1] * len(cols), constraints)
    if opt == 1:
        out = Law(tuple((v, w) for v, w in zip(x, cols.values()) if v))
    else:
        delta = [pos - neg for neg, pos in zip(y[1::2], y[2::2])]
        out = Separator(
            y[0] + sum(y[1::2]) - 1,
            tuple(tuple(delta[i : i + width]) for i in range(0, len(delta), width)),
        )
        ensure(out.value(rows) == opt - 1, "product duality")
    check(n, divisors, rows, out)
    return out


def load(path):
    obj = json.loads(Path(path).read_text(encoding="utf-8"))
    keys = sorted(map(int, obj["agreement"]))
    return obj["words"], tuple(keys), tuple(tuple(F(x) for x in obj["agreement"][str(m)]) for m in keys)


def pretty(n, divisors, rows):
    s = separate(n, divisors, rows)
    if isinstance(s, Law):
        return {"feasible": True, "atoms": [(str(x), t) for x, t in s.atoms]}
    return {
        "feasible": False,
        "constant": str(s.constant),
        "weights": {str(m): list(map(str, g)) for m, g in zip(divisors, s.weights)},
        "value_on_input": str(s.value(rows)),
        "minimum_on_words": str(min(s.value(w) for w in vertices(n, divisors))),
    }


def tests():
    path = Path(__file__).resolve().parents[1] / "examples" / "mod12.json"
    n, divisors, data = load(path)
    ensure((n, divisors) == (4, (2, 3, 4, 6, 12)), "example dimensions")
    edges = list(combinations(range(n), 2))
    v = vertices(n, divisors)
    # Translate all residues together so that the first is zero.
    brute = {row(n, divisors, (0,) + words) for words in product(range(12), repeat=3)}
    ensure(brute == set(v) and len(v) == 504, "independent enumeration")
    for triple in combinations(range(n), 3):
        idx = [edges.index(e) for e in combinations(triple, 2)]
        part = [tuple(v[k] for k in idx) for v in data]
        ensure(isinstance(separate(3, divisors, part), Law), "restricted triple")
    for chain in [(2, 4, 12), (2, 6, 12), (3, 6, 12)]:
        part = [data[divisors.index(m)] for m in chain]
        ensure(isinstance(separate(4, chain, part), Law), "maximal chain")
    result = separate(n, divisors, data)
    ensure(isinstance(result, Separator), "full product")
    # A short human-readable inequality, independent of the LP output.
    proof = Separator(
        F(2),
        (
            (-1, -1, 0, 0, 0, -1),
            (0, 1, 1, 1, 1, 0),
            (0, 1, 1, 1, 0, 0),
            (0, 0, 0, 0, 0, 0),
            (1, 0, 0, 0, 0, 1),
        ),
    )
    check(4, divisors, data, proof)
    ensure(proof.value(data) == -F(1, 4), "human-readable margin")
    # An example in the hull, on all five moduli simultaneously.
    alt = tuple(
        tuple(F(x + y, 2) for x, y in zip(a, b))
        for a, b in zip(row(4, divisors, (0, 1, 3, 6)), row(4, divisors, (3, 5, 9, 1)))
    )
    ensure(isinstance(separate(4, divisors, alt), Law), "product reconstruction")
    print("Deterministic vectors", len(v), "translated tuples", 12**3)
    print("All four triples and three maximal chains feasible, joint excess", -proof.value(data))
    print("PASS simultaneous agreement tests on divisors of 12")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("file", nargs="?")
    args = p.parse_args()
    if args.file:
        print(json.dumps(pretty(*load(args.file)), indent=2))
    else:
        tests()
