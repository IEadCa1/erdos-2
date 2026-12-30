"""Explicit tables which become realizable on deleting one entry.

Construct witnesses using only row operations over integers. A run checks
every reconstructed projection against actual tuples, including the scalar
contrasts at moduli eight and nine. See ENTRY.md and ROOTS.md.
"""

from pathlib import Path
from itertools import combinations
from math import gcd, lcm
from argparse import ArgumentParser
from fractions import Fraction as F
import json
from divisor_face import divisors, basis, integral, matrix_row
from triple_tree import ensure

BASE = Path(__file__).resolve().parents[1] / "examples"
CASES = {
    (6, 2): ([3], [0]),
    (8, 2): ([2, 4], []),
    (12, 2): ([2, 3], []),
    (9, 3): ([3], []),
    (12, 3): ([2, 4], []),
    (12, 4): ([3], []),
}


def filename(modulus, base):
    suffix = "" if base == 2 else f"-base{base}"
    return f"entry-{modulus}{suffix}.json"


def scaled_inverse(matrix):
    """Eliminate one column at a time, normalizing by the integer gcd."""
    n = len(matrix)
    M = [list(row) + [int(j == i) for j in range(n)] for i, row in enumerate(matrix)]
    for j in range(n):
        i = next((t for t in range(j, n) if abs(M[t][j]) == 1), None)
        if i is None:
            i = next(t for t in range(j, n) if M[t][j])
        M[i], M[j] = M[j], M[i]
        row = M[j]
        pivot = row[j]
        for t in range(n):
            v = M[t]
            q = v[j]
            if t == j or not q:
                continue
            h = gcd(q, pivot)
            a = pivot // h
            b = q // h
            if a == 1 and b == 1:
                v = [x - y for x, y in zip(v, row)]
            elif a == 1 and b == -1:
                v = [x + y for x, y in zip(v, row)]
            else:
                v = [x * a - y * b for x, y in zip(v, row)]
            h = gcd(*v)
            if h > 1:
                v = [x // h for x in v]
            M[t] = v
    den = lcm(*(row[j] for j, row in enumerate(M)))
    ensure(den > 0, "invertible simplex")
    U = []
    for j, row in enumerate(M):
        ensure(
            all(not v or i == j for i, v in enumerate(row[:n])), "diagonal elimination"
        )
        z = den // row[j]
        U.append([z * h for h in row[n:]])
    return den, U


def directions(ds, pairs, c):
    for j, v in enumerate(c):
        if v:
            a, b = pairs[j % len(pairs)]
            yield ("agreement", ds[j // len(pairs)], a, b), v, [(j, 1)]
    if ds in ((2, 4, 8), (3, 9)):
        p, D = ds[0], len(ds)
        for s in range(D):
            for j, (a, b) in enumerate(pairs):
                delta = [(t * len(pairs) + j, p ** (D - 1 - t)) for t in range(s, D)]
                # The increments give exactly one changed contrast.
                step = [0] * D
                for t, h in delta:
                    step[t // len(pairs)] = h
                prev = [0] + step[:-1]
                ensure(
                    [p * x - y for x, y in zip(step, prev)]
                    == [p ** (D - s) * int(t == s) for t in range(D)],
                    "contrast direction",
                )
                v = sum(q * c[i] for i, q in delta)
                ensure(v, "every signed coefficient is needed")
                yield ("signed", s + 1, a, b), v, delta


def prove(M, supplied=None, request=None, base=2):
    order, flips = CASES[M, base]
    b = M // base
    ensure(base * b == M and b >= 3, "suffix domain")
    n = 2 * b + 1
    ds = divisors(M)[1:]
    pairs = list(combinations(range(n + 1), 2))
    d = len(pairs) * len(ds)
    rule = integral(b, n, order, flips, base)
    data = {(i, j, r): x for i, j, r, x in rule["terms"]}
    c = [data.get((i, j, r), 0) for r in ds for i, j in pairs]
    if supplied is None:
        words = basis(b, n, order, flips, base=base)
    else:
        words = supplied["basis"]
    ensure(
        len(words) == d
        and all(
            len(row) == n + 1 and all(type(t) is int and 0 <= t < M for t in row)
            for row in words
        ),
        "basis labels",
    )
    H = [matrix_row(w, ds) for w in words]
    ensure(
        all(
            rule["constant"] + sum(x * y for x, y in zip(c, row[1:])) == 0 for row in H
        ),
        "tight basis",
    )
    dirs = list(directions(ds, pairs, c))
    _, first, slot = dirs[0]
    k = slot[0][0]
    keep = [0] + [i + 1 for i in range(d) if i != k]
    den, U = scaled_inverse([[row[i] for i in keep] for row in H])
    L = lcm(*(v for key, v, entries in dirs))
    scale = den * L
    offsets = []
    for key, v, entries in dirs:
        temp = [0] * d
        for i, a in entries:
            if i != k:
                r = a * (L // v)
                j = i + 1 if i < k else i
                temp = [z + r * y for z, y in zip(temp, U[j])]
        offsets.append(temp)
    m = [-min(col) for col in zip(*offsets)]
    W = sum(m)
    ensure(W > 0 and min(m) >= 0, "weights")
    counts = [sum(t * y for t, y in zip(col, m)) for col in zip(*H)]
    counts[k + 1] -= scale // first
    ensure(
        counts[0] == W and min(counts) >= 0 and max(counts) <= W, "table probabilities"
    )
    ensure(
        W * rule["constant"] + sum(x * y for x, y in zip(c, counts[1:])) == -scale,
        "strict separation",
    )
    # Every packed coordinate of a nonnegative sum with total multiplicity
    # W fits in this radix. Thus a single integer identity here is an exact
    # simultaneous test of all scalar counts.
    width = W.bit_length()

    def pack(row):
        return sum(z << (i * width) for i, z in enumerate(row))

    points = list(map(pack, H))
    reply = None
    for (key, v, entries), delta in zip(dirs, offsets):
        weights = [x + y for x, y in zip(delta, m)]
        ensure(min(weights) >= 0 and sum(weights) == W, "convex coefficients")
        target = counts.copy()
        for i, a in entries:
            target[i + 1] += (scale // v) * a
        ensure(min(target) >= 0 and max(target) <= W, "adjusted counts")
        ensure(
            sum(x * y for x, y in zip(weights, points) if x) == pack(target),
            "integer reconstruction on all columns",
        )
        if request and key == request:
            reply = {
                "omitted": key,
                "denominator": W,
                "samples": [[x, w] for x, w in zip(weights, words) if x],
            }
    ensure(
        {r for kind, r, i, j in (v[0] for v in dirs) if kind == "agreement"}
        == (set(ds) if flips else {t for t in ds if not t % base}),
        "affected moduli",
    )
    result = {
        "modulus": M,
        "order": order,
        "flips": flips,
        "denominator": W,
        "divisors": list(ds),
        "by_pair": [counts[k : k + len(pairs)] for k in range(1, d + 1, len(pairs))],
        "violation": str(F(-scale, W)),
        "basis": [list(w) for w in words],
    }
    if base != 2:
        result.update(base=base, words=n + 1)
        ensure(len(data) == (len(divisors(b)) * len(pairs)), "every incident pair")
    if supplied is not None:
        ensure(supplied == result, "supplied finite example")
    if request:
        ensure(reply, "omission outside the certified family")
        return reply
    return result, len(dirs)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--modulus", type=int, choices=sorted({m for m, r in CASES}))
    ap.add_argument(
        "--base", type=int, help="first divisor, defaults to 2 for even moduli"
    )
    ap.add_argument("--omit", nargs=4, metavar=("KIND", "ROW", "I", "J"))
    ap.add_argument("--generate", type=Path)
    args = ap.parse_args()
    ensure(
        args.modulus or not (args.omit or args.generate),
        "specify the modulus for a selected example",
    )
    which = (
        [
            (
                args.modulus,
                args.base if args.base is not None else (3 if args.modulus == 9 else 2),
            )
        ]
        if args.modulus
        else list(CASES)
    )
    if not args.modulus and args.base is not None:
        which = [key for key in which if key[1] == args.base]
    ensure(which and all(key in CASES for key in which), "unknown modulus and base")
    checked = 0
    for M, base in which:
        path = BASE / filename(M, base)
        info = None if args.generate else json.loads(path.read_text(encoding="ascii"))
        sel = None if not args.omit else (args.omit[0], *map(int, args.omit[1:]))
        if sel:
            print(json.dumps(prove(M, info, sel, base)))
        else:
            info, total = prove(M, info, base=base)
            checked += total
            if args.generate:
                with args.generate.open("x", encoding="ascii") as fp:
                    json.dump(info, fp, indent=None)
                    fp.write("\n")
            print(
                "Modulus",
                M,
                "base",
                base,
                "tight tuples",
                len(info["basis"]),
                "verified single deletions",
                total,
                "exact violating value",
                info["violation"],
                flush=True,
            )
    if not args.omit:
        if len(which) == len(CASES):
            ensure(checked == 1000, "total deletions")
        print("PASS one changed entry at a time on full divisor data", checked)
