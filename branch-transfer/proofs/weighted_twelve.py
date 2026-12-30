"""Exact joint price for four residues and a trit. Python 3.10+, no dependencies.

With no arguments, prove the price, its sharpness and the budget tradeoff.
With --weights, evaluate the rule directly on twelve nonnegative rational
entries. Index 3*i+j has residues i mod 4 and j mod 3.
"""

import json
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path

DATA = Path(__file__).with_suffix(".json")
TEMPLATES = (
    (0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 1),
    (0, 0, 1, 0, 1, 1, 0, 0, 1, 1, 1, 0, 1),
    (0, 0, 1, 1, 2, 1, 0, 0, 1, 2, 1, 1, 2),
    (0, 1, 1, 2, 0, 1, 0, 1, 1, 2, 1, 0, 2),
)
GROUP = tuple(
    tuple(3 * (i ^ a ^ (2 * (c if i % 2 else b))) + j for i in range(4) for j in order)
    for a, b, c in product(range(2), repeat=3)
    for order in permutations(range(3))
)


def check(ok, name):
    if not ok:
        raise ValueError(name)


def permute(v, p):
    return tuple(v[j] for j in p) + tuple(v[12:])


def orbit(v):
    return {permute(v, p) for p in GROUP}


PRICES = sorted(set().union(*(orbit(v) for v in TEMPLATES)))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def optimal(w):
    return min((F(dot(w, p[:12]), p[-1]), p) for p in PRICES)


def sequential(w):
    """First delete one parity per column, or first delete one trit per row."""
    parity = [min(w[j] + w[j + 6], w[j + 3] + w[j + 9]) for j in range(3)]
    trit = [sum(w[i : i + 3]) - max(w[i : i + 3]) for i in (0, 3, 6, 9)]
    return sum(parity) - max(parity), min(trit[0] + trit[2], trit[1] + trit[3])


def axis(parents):
    """parents[u] is a mask of all strict, nonroot ancestors of u."""
    states = []
    moves = []
    for x in range(1 << len(parents)):
        if any(x >> u & 1 and x & r != r for u, r in enumerate(parents)):
            continue
        states.append(x)
        outside = [
            1 << u for u, r in enumerate(parents) if not (x >> u & 1) and x & r == r
        ]
        moves.extend((x, x | u, x | v, x | u | v) for u, v in combinations(outside, 2))
    return states, moves


def geometry():
    left, d1 = axis((0, 0, 1, 2, 1, 2))
    right, d2 = axis((0, 0, 0))
    pairs = list(product(left, right))
    idx = {p: i for i, p in enumerate(pairs)}
    delta = [tuple(idx[u, v] for u in r) for v in right for r in d1]
    delta += [tuple(idx[u, v] for v in r) for u in left for r in d2]
    active = [idx[p] for p in product((5, 10, 17, 34), (1, 2, 4))]
    mass = [{0: 2, 3: 1, 63: 1}.get(x, 0) * {0: 2, 7: 1}.get(y, 0) for x, y in pairs]
    check(len(pairs) == 200 and len(delta) == 430 and sum(mass) == 12, "tree geometry")
    return delta, active, mass, pairs


DELTA, ACTIVE, MASS, PAIRS = geometry()


def dense(n, items, signed=False):
    row = [0] * n
    for i, x in items:
        check(type(i) is int and 0 <= i < n and row[i] == 0, "sparse index")
        check(type(x) is int and (x != 0 if signed else x > 0), "sparse coefficient")
        row[i] = x
    return row


def upper(records):
    """Construct N = -Q and R = -H on ideals for every saturation pattern."""
    check(tuple(tuple(p) for p, _ in records) == TEMPLATES, "price representatives")
    cases = 0
    for p, table in records:
        support = [j for j, x in enumerate(p[:12]) if x]
        stabilizer = [g for g in GROUP if permute(p, g) == tuple(p)]
        unseen = {
            sum(b << j for j, b in zip(support, bits))
            for bits in product((0, 1), repeat=len(support))
        }
        for mask, d, *items in table:
            check(
                type(mask) is int and mask in unseen and type(d) is int and d > 0,
                "saturation pattern",
            )
            unseen -= {
                sum(((mask >> g[j]) & 1) << j for j in support) for g in stabilizer
            }
            both = dense(400, items, True)
            H, Q = both[:200], both[200:]
            check(
                H[0] == d and min(H) >= 0 and all(h >= q for h, q in zip(H, Q)),
                "ordered pair",
            )
            check(all(not m or not q for m, q in zip(MASS, Q)), "complete depth cost")
            for J in (H, Q):
                check(
                    all(J[a] + J[e] <= J[b] + J[c] for a, b, c, e in DELTA),
                    "separate submodularity",
                )
            for j, i in enumerate(ACTIVE):
                check(
                    H[i] * p[-1] == p[j] * d and Q[i] == H[i] * (mask >> j & 1),
                    "path values",
                )
            cases += 1
        check(not unseen, "missing saturation case")
    print(
        "Equality witnesses",
        cases,
        "cover",
        sum(1 << sum(x > 0 for x in v[:12]) for v in PRICES),
        "price and mask pairs",
    )
    return cases


def lower(v, witness):
    d, *items = witness
    check(type(d) is int and d > 0, "dual denominator")
    mult = dense(2 * len(DELTA), items)
    # Check equality of the N coefficients. The slack is multiplied by D=N-R.
    a, c = v[-2:]
    left = [-d * a * m for m in MASS]
    slack = [0] * len(MASS)
    for j, r in enumerate(ACTIVE):
        left[r] += d * a
        slack[r] += d * v[j]
    slack[0] = -d * c
    for i, u in enumerate(mult):
        if not u:
            continue
        for j, s in zip(DELTA[i % len(DELTA)], (1, -1, -1, 1)):
            left[j] += u * s
            if i >= len(DELTA):
                slack[j] += u * s
    check(not any(left) and min(slack) >= 0, "coefficient identity")
    return len(items)


def label(i):
    x, y = PAIRS[i]
    row = "".join(str(j) for j in range(4) if x >> (2 + j) & 1)
    for j, m in enumerate((20, 40)):
        if x >> j & 1 and not x & m:
            row += "eo"[j]
    col = "".join(str(j) for j in range(3) if y >> j & 1)
    return (row or ".") + "/" + (col or ".")


def play(v, steps, show=False):
    """Every merge uses two available copies and leaves the other coordinate fixed."""
    a, c = v[-2:]
    index = {p: i for i, p in enumerate(PAIRS)}
    count = [0] * len(PAIRS)
    check(len(steps) == 2, "two sorting passes")
    for pass_id, batch in enumerate(steps):
        if show:
            print(("R", "N")[pass_id], "pass")
        for j, i in enumerate(ACTIVE):
            count[i] += v[j] if not pass_id else a - v[j]
        check(min(count) >= 0, "budget")
        for i, j, n in batch:
            check(
                all(type(t) is int for t in (i, j, n))
                and 0 <= i < 200
                and 0 <= j < 200
                and i != j
                and 0 < n <= min(count[i], count[j]),
                "copy count",
            )
            x, y = PAIRS[i]
            b, d = PAIRS[j]
            check(x == b or y == d, "one coordinate fixed")
            low, high = index[x & b, y & d], index[x | b, y | d]
            check(low not in (i, j), "strict merge")
            count[i] -= n
            count[j] -= n
            count[low] += n
            count[high] += n
            if show:
                print(
                    n, "x", label(i), "+", label(j), "->", label(low), "+", label(high)
                )
        if pass_id == 0:
            check(count[0] >= c, "empty copies retained")
            if show:
                print("Empty copies retained", count[0])
    check(count == [m * a for m in MASS], "complete product after sorting")
    return sum(map(len, steps))


def split(v, p, limit, target):
    d, *data = p
    check(
        len(data) == 24 and all(type(x) is int for x in p) and d > 0 and min(data) >= 0,
        "split data",
    )
    x, y = data[:12], data[12:]
    check(all(b + e <= a * d for b, e, a in zip(x, y, v)), "split weights")
    check(max(x) + max(y) <= limit * v[12] * d, "split budget")
    check(sequential(x)[0] + sequential(y)[1] >= target * v[13] * d, "split price")


def halfspaces():
    # Columns are w_0,...,w_11, a, c. The orthant is implicit.
    fees = [p[:12] + (0, -p[-1]) for p in PRICES]
    bounds = [tuple(-int(i == j) for i in range(12)) + (1, 0) for j in range(12)]
    return fees, bounds


def cut(rays, k, values):
    """Intersect a pointed cone with one halfspace by enumerating crossing edges."""
    dimension = 14
    pos = [i for i, x in enumerate(values) if x > 0]
    neg = [i for i, x in enumerate(values) if x < 0]
    results = [
        (v, t | (1 << k) if not x else t) for (v, t), x in zip(rays, values) if x >= 0
    ]
    if len(pos) < len(neg):
        pos, neg = neg, pos
    # Incidence is a list of bit sets indexed by the tight constraints.
    incidence = [0] * k
    for i, (_, m) in enumerate(rays):
        bit = 1 << i
        while m:
            r = m & -m
            incidence[r.bit_length() - 1] |= bit
            m -= r
    candidates = [(j, rays[j][1]) for j in pos]
    for i in neg:
        u, t = rays[i]
        for j, b in candidates:
            common = t & b
            if common.bit_count() < dimension - 2:
                continue
            # The common face must contain exactly these two old rays.
            rest = ~((1 << i) | (1 << j))
            mask = common
            while mask and rest:
                bit = mask & -mask
                rest &= incidence[bit.bit_length() - 1]
                mask -= bit
            if rest:
                continue
            x, y = abs(values[i]), abs(values[j])
            p = [a * y + z * x for a, z in zip(u, rays[j][0])]
            d = gcd(*p)
            results.append((tuple(v // d for v in p), common | (1 << k)))
    return results


def enumerate_rays():
    """Integer double description. The order within each block affects time only."""
    rays = [
        (tuple(int(i == j) for j in range(14)), (1 << 14) - 1 - (1 << i))
        for i in range(14)
    ]
    k = 14
    for rows in halfspaces():
        while rows:
            best = None
            for h in rows:
                data = [dot(v, h) for v, _ in rays]
                score = (
                    sum(x > 0 for x in data) * sum(x < 0 for x in data),
                    sum(x < 0 for x in data),
                )
                if best is None or score < best[0]:
                    best = score, h, data
            _, h, values = best
            rays = cut(rays, k, values)
            rows.remove(h)
            k += 1
    out = {v for v, t in rays}
    check(len(out) == len(rays) and k == 80, "halfspaces and deduplication")
    return out


def essential(rays):
    # One strictly positive weight exposing each orbit representative.
    for p in TEMPLATES:
        equal = [x for x in rays if dot(p[:12], x) == p[-1] * x[-1]]
        w = tuple(map(sum, zip(*equal)))[:12]
        price = dot(w, p[:12])
        check(
            min(w) > 0
            and all(p[-1] * dot(w, q[:12]) > q[-1] * price for q in PRICES if q != p),
            "exposing weights",
        )


def mixture_bound(w, c, orders, penalty, constant):
    """Two allowed deletion patterns in each order bound twice its total."""
    prices = []
    for i, (p, q) in enumerate(orders):
        for pat in (p, q):
            # Any allowed pattern costs at least its sequential minimum on
            # every input. Test membership by enumerating all patterns.
            if i == 0:
                family = {
                    frozenset(
                        (3 * r + j for j, b in zip(cols, sides) for r in (b, b + 2))
                    )
                    for cols in combinations(range(3), 2)
                    for sides in product(range(2), repeat=2)
                }
            else:
                family = {
                    frozenset(
                        (
                            3 * r + j
                            for r, z in zip((b, b + 2), omit)
                            for j in range(3)
                            if j != z
                        )
                    )
                    for b in range(2)
                    for omit in product(range(3), repeat=2)
                }
            check(frozenset(pat) in family, "deletion pattern")
        prices.append([int(j in p) + int(j in q) for j in range(12)])
    common = list(map(min, *prices))
    if penalty == 1:
        for i in (0, 3, 4, 9):
            common[i] += 1
    check(
        dot(w, common) == constant
        and all(
            sum(max(z - y, 0) for z, y in zip(x, common)) <= penalty for x in prices
        ),
        "split upper envelope",
    )
    check(optimal(w)[0] == c, "split reference")


def examples():
    w = (3, 4, 2, 2, 1, 0, 4, 4, 0, 0, 3, 4)
    check(sequential(w) == (4, 4) and optimal(w)[0] == 6, "first example")
    u = (0, 0, 0, 0, 0, 1, 0, 2, 2, 1, 2, 0)
    check(max(sequential(u)) == 1 and optimal(u)[0] == 2, "factor two")
    w1 = (0, 3, 3, 1, 1, 3, 0, 3, 3, 1, 3, 1)
    w2 = (0, 0, 1, 0, 1, 2, 2, 1, 2, 0, 2, 1)
    mixture_bound(
        w1, 6, (((0, 5, 6, 11), (3, 4, 9, 10)), ((3, 4, 9, 11), (0, 2, 6, 8))), 2, 4
    )
    mixture_bound(
        w2, 3, (((3, 5, 9, 11), (1, 3, 7, 9)), ((3, 4, 9, 11), (0, 1, 7, 8))), 1, 3
    )
    check(optimal((1,) * 12)[0] == 4, "uniform")
    print("Single-order sharp factor 2, common budget sharp factor 6/5")
    print("Relative guarantee min(t, 1/3+t/2, 1/2+t/3, 1)")


def lean_list(records):
    """Match the instructions in the two representations, without invoking Lean."""

    def encode(i):
        x, y = PAIRS[i]
        return 8 * x + y

    def batch(moves):
        return (
            "["
            + ",".join(
                f"({encode(i)},{encode(j)})" for i, j, n in moves for _ in range(n)
            )
            + "]"
        )

    source = DATA.parents[1] / "lean" / "WeightedTwelve.lean"
    text = source.read_text(encoding="utf-8")
    first = [0, 0, 1, 0, 1, 2, 2, 1, 2, 0, 2, 1, 2, 3]
    specs = sorted(records, key=lambda row: (row[0] != first, row[0]))
    spec = []
    names = []
    for j, (v, *_, steps) in enumerate(specs):
        name = f"t{j:03d}"
        names.append(name)
        spec.extend(
            [
                f"def {name} : Trial :=",
                "  ⟨[" + ",".join(map(str, v[:12])) + f"], {v[-2]}, {v[-1]},",
                "   " + batch(steps[0]) + ",",
                "   " + batch(steps[1]) + "⟩",
            ]
        )
    spec.extend(["", "def representatives : List Trial := [" + ", ".join(names) + "]"])
    check("\n".join(spec) in text, "Lean list mismatch")
    print("Lean data matched", len(names), "representatives")


def verify():
    check(
        len(set(GROUP)) == 48
        and [len(orbit(v)) for v in TEMPLATES] == [6, 24, 12, 12]
        and len(PRICES) == 54,
        "group action",
    )
    bank = json.loads(DATA.read_text(encoding="ascii"))
    check(upper(bank["upper"]) == 251, "equality list")
    check(len(bank["lower"]) == 119, "dual list")
    rays = set()
    moves = []
    terms = 0
    for v, proof, *splits, flows in bank["lower"]:
        check(
            len(v) == 14
            and all(type(x) is int for x in v)
            and min(v) >= 0
            and v[-1] > 0,
            "generating ray",
        )
        g = orbit(v)
        check(not rays & g, "repeated orbit")
        rays.update(g)
        moves.append(play(v, flows))
        terms += lower(v, proof)
        check(len(splits) == 3, "three breakpoints")
        for p, (t, y) in zip(splits, ((F(2, 3), F(2, 3)), (1, F(5, 6)), (F(3, 2), 1))):
            split(v, p, t, y)
    print(
        "Dual representatives",
        len(bank["lower"]),
        "rays",
        len(rays),
        "nonzero terms",
        terms,
    )
    print("Merge instructions", sum(moves), "maximum per representative", max(moves))
    zeros = {w + (1, 0) for w in product((0, 1), repeat=12)}
    print("Recomputing the cone in dimension 14", flush=True)
    check(enumerate_rays() == rays | zeros and len(rays) == 3540, "complete cone")
    print("All", len(rays | zeros), "rays matched")
    essential(rays | zeros)
    examples()
    lean_list(bank["lower"])
    print("PASS joint weighted rearrangement, 54 essential linear prices")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--weights", nargs=12, type=F, metavar="W")
    parser.add_argument("--budget", type=F)
    parser.add_argument(
        "--example", action="store_true", help="print the strict common-budget example"
    )
    args = parser.parse_args()
    if args.example:
        witness = (0, 0, 1, 0, 1, 2, 2, 1, 2, 0, 2, 1, 2, 3)
        bank = json.loads(DATA.read_text(encoding="ascii"))
        record = next(r for r in bank["lower"] if tuple(r[0]) == witness)
        play(witness, record[-1], True)
        return
    if args.weights is None:
        check(args.budget is None, "--budget requires --weights")
        verify()
        return
    a = max(args.weights) if args.budget is None else args.budget
    w = [min(a, x) for x in args.weights]
    check(min(w) >= 0, "nonnegative inputs required")
    best, v = optimal(w)
    print("Clipped weights", *w)
    print("Sequential totals", *sequential(w))
    print("Joint total", best, "mean coefficient", best / 12)
    print("Minimizing template with denominator", v[-1])
    for i in (0, 3, 6, 9):
        print(*v[i : i + 3])


if __name__ == "__main__":
    main()
