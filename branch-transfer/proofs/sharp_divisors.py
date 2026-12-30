"""Exact all-single-contrast repairs for one negative row, using congruence counts.

The file contains integer residues and strictly positive rational masses.
See DIVISOR_REPAIR.md. This checker uses no linear programming packages.
"""

import gzip
import json
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
from random import Random

from alphabet_ray import threshold
from contrast_space import check, contrast, degree, divisors, mobius

SOURCE = Path(__file__).resolve().parents[1] / "examples" / "divisor-atoms.json.gz"
MODULI = (4, 6, 8, 9, 10, 12, 14, 15, 16, 18, 20, 24, 30, 32, 36, 60, 210)


def limit(q):
    n = q // 2 + 2
    bound = threshold(n, 1, q)
    A = comb(n, 2) * (q - 1)
    return (1 + A * bound) / (1 + A)


def named(q, a, same, atoms):
    """Orbit types with the two distinguished entries placed first."""
    total = F()
    for first, neg, *raw in atoms:
        *R, weight = raw
        p = F(weight)
        check(p > 0 and type(weight) is str and len(R) == a - 1, "positive weight")
        check(
            all(type(v) is int and 0 <= v < q for v in (first, neg, *R)), "symbol range"
        )
        check(R == sorted(set(R)) and (same or first == neg), "unit signed counts")
        other = R + [neg]
        check(0 in other, "first row")
        other.remove(0)
        if same:
            check(first in other, "second positive row")
            other.remove(first)
        total += p
        yield first, neg, other, p
    check(total == 1, "total mass")


def verify_one(q, same, d, atoms):
    a = q // 2 + 1
    m = a - 1 - same
    b = 1 if same else -1
    lam = limit(q)
    ds = divisors(q)[1:]
    # Each entry of this list refers to the average over one class of
    # unordered pairs. The last class is all pairs of unnamed positives.
    pairs = [(1, b), (m, 1), (m, b)]
    if same:
        pairs.extend([(1, -1), (1, -1), (m, -1)])
    pairs.append((comb(m, 2), 1))
    check(sum(w for w, _ in pairs) == comb(a + 1, 2), "pair partition")
    totals = [[F()] * len(pairs) for e in ds]
    for first, neg, other, p in named(q, a, same, atoms):
        check(len(other) == m, "number of other positives")
        for row, e in zip(totals, ds):
            counts = Counter(x % e for x in other)
            v = [int(first % e == 0), counts[0], counts[first % e]]
            if same:
                v.extend(
                    [int(neg % e == 0), int((neg - first) % e == 0), counts[neg % e]]
                )
            v.append(sum(comb(x, 2) for x in counts.values()))
            for j, x in enumerate(v):
                row[j] += p * x
    # Recompute every observed contrast from the averaged probabilities.
    for row, e in zip(totals, ds):
        for j, (w, f) in enumerate(pairs):
            boost = f * (1 - lam) if j == 0 and e % d == 0 else 0
            check(
                e * row[j] == w * (1 - f * (e - 1) * lam + boost),
                ("agreement", q, same, d, e, j),
            )
            if not w:
                continue
            v = sum(
                mobius(e // z) * z * (F(1) if z == 1 else totals[ds.index(z)][j] / w)
                for z in divisors(e)
            )
            target = -f * degree(e) * lam
            if j == 0 and e == d:
                target += b * (1 - lam)
            check(v == target, "restored contrast")


def read(path=SOURCE):
    with gzip.open(path, "rt", encoding="ascii") as fp:
        data = json.load(fp)
    check(type(data) is list, "record list")
    result = {}
    for row in data:
        check(set(row) == {"q", "a", "same", "delete", "law"}, "record keys")
        q, s, d = row["q"], row["same"], row["delete"]
        check(
            all(type(x) is int for x in (q, s, d))
            and q in MODULI
            and s in (0, 1)
            and row["a"] == q // 2 + 1
            and d > 1
            and q % d == 0,
            "parameters",
        )
        key = q, s, d
        check(key not in result, "duplicate law")
        result[key] = row["law"]
    check(
        set(result)
        == {(q, s, d) for q in MODULI for s, d in product((0, 1), divisors(q)[1:])},
        "all cases",
    )
    return result


def sample(q, i, j, d, amount, seed):
    a = q // 2 + 1
    i, j = sorted((i, j))
    check(0 <= i < j <= a and d > 1 and q % d == 0, "deleted scalar")
    same = int(j < a)
    atoms = read()[q, same, d]
    verify_one(q, same, d, atoms)
    choices = list(named(q, a, same, atoms))
    rng = Random(seed)
    out = []
    for t in range(amount):
        rest = F(1)
        for first, neg, other, p in choices:
            v = p / rest
            if rng.randrange(v.denominator) < v.numerator:
                break
            rest -= p
        else:
            raise ArithmeticError("missing probability")
        names = list(other)
        rng.shuffle(names)
        word = [0 if r == i else first if r == j else names.pop() for r in range(a)] + [
            neg
        ]
        t = rng.randrange(q)
        out.append([(z + t) % q for z in word])
    return {
        "modulus": q,
        "positive": a,
        "negative": 1,
        "lambda": str(limit(q)),
        "deleted": [i, j, d],
        "words": out,
    }


def tests():
    reports = read()
    total = 0
    for q in MODULI:
        n = q // 2 + 2
        lam = limit(q)
        L = threshold(n, 1, q)
        check(L < lam < min(F(1, q - 1), F(1, n - 1)), "strict obstruction")
        check((lam - L) * comb(n, 2) * (q - 1) == 1 - lam, "matching upper bound")
        ds = divisors(q)[1:]
        check(
            any(contrast(e, e) == degree(e) > 0 for e in ds if e < q),
            "proper divisor obstruction",
        )
        count = 0
        for same, d in product((0, 1), ds):
            verify_one(q, same, d, reports[q, same, d])
            count += len(reports[q, same, d])
        size = comb(n, 2) * len(ds)
        total += size
        print(
            "Modulus",
            q,
            "rows",
            n,
            "full",
            L,
            "repair",
            lam,
            "entries",
            size,
            "orbits",
            count,
        )
    print(
        "Law lists",
        len(reports),
        "rational atoms",
        sum(map(len, reports.values())),
        "entry deletions",
        total,
    )
    print("PASS sharp all-coordinate repairs checked in probability and contrast bases")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--modulus", type=int, choices=MODULI)
    ap.add_argument("--delete", nargs=3, type=int, metavar=("I", "J", "D"))
    ap.add_argument("--samples", type=int, default=4)
    ap.add_argument("--seed", type=int, default=29)
    args = ap.parse_args()
    if args.modulus is None:
        tests()
    else:
        print(json.dumps(sample(args.modulus, *args.delete, args.samples, args.seed)))
