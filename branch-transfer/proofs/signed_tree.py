"""Signed counts on a hierarchy. See SIGNED.md.

The input --first and --last strings are signs. Use the = syntax if a
string starts with a minus sign. Output counts on residues 0,1,2,3.
"""

import json
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod


def require(x, why):
    if not x:
        raise ValueError(why)


def check_signs(b, c):
    require(len(b) == len(c) >= 2 and all(t in (-1, 1) for t in (*b, *c)), "signs")


def integral(arities, weights, total):
    """Test (2). Arity and weight lists are already restricted to active levels."""
    require(arities and len(weights) == len(arities) and len(weights[0]), "levels")
    n = len(weights[0])
    require(all(type(q) is int and q >= 2 for q in arities), "arities")
    require(
        type(total) is int
        and all(len(row) == n and all(type(a) is int for a in row) for row in weights),
        "integer profile",
    )
    suffix = prod(arities)
    if (total - sum(weights[0])) % suffix:
        return False
    for q, u, v in zip(arities, weights, weights[1:]):
        suffix //= q
        if any((a - b) % suffix for a, b in zip(u, v)):
            return False
    return True


def facet(radix, levels, signs):
    """Mixed signs only, using zero-based original levels."""
    n = len(signs)
    require(n >= 3 and set(signs) == {-1, 1}, "both signs and at least three rows")
    require(radix and all(type(q) is int and q >= 2 for q in radix), "radix")
    require(
        levels
        and list(levels) == sorted(set(levels))
        and 0 <= min(levels)
        and max(levels) < len(radix),
        "levels",
    )
    u, v = sorted((signs.count(1), signs.count(-1)), reverse=True)
    Q = prod(radix[t] for t in levels)
    r = (u - v) % Q
    if not r or (len(levels) >= 2 and r in (1, Q - 1)):
        return False
    suffix = Q
    for t, q in enumerate(radix):
        if t in levels:
            suffix //= q
        elif u < suffix:
            return False
    return not (len(levels) == 1 and levels[0] > 0 and u == Q >= 3 and v == 1)


def price(b, c, levels, units, ids=None):
    """A binary row in the generic signed-price format."""
    check_signs(b, c)
    n = len(b)
    if ids is None:
        ids = list(range(n))
    require(len(ids) == n and all(type(z) is int and z >= 0 for z in ids), "indices")
    require(
        levels and min(levels) >= 1 and list(levels) == sorted(set(levels)), "levels"
    )
    require(len(levels) > 1 or b == c, "one coefficient per row at one level")
    require(
        type(units) is int and units > 0 and units % (1 << levels[-1]) == 0, "units"
    )
    Q = 1 << len(levels)
    r = sum(b) % Q
    value = (Q - 1) * n - r * (Q - r)
    require(value >= 0 and value % 2 == 0, "constant")
    terms = []
    for i, j in combinations(range(n), 2):
        row = [i, j]
        for t in range(len(levels)):
            s = c if t == len(levels) - 1 else b
            row.append((1 << t) * s[i] * s[j])
        terms.append(row)
    return {
        "levels": list(levels),
        "variables": list(ids),
        "constant": value // 2,
        "terms": terms,
        "units": units,
    }


def recognize(n, length, constant, terms):
    """Return an attaining tuple only for an exact signed-unit pattern.

    Detect coefficients up to a common positive integer multiplier,
    then rebuild and compare the whole price, including the constant.
    """
    if n < 2 or length < 1 or len(terms) != n * (n - 1) // 2:
        return None
    scale = abs(terms[0][2])
    if not scale:
        return None
    rows = {(i, j): coef for i, j, *coef in terms}
    if len(rows) != len(terms) or any((0, i) not in rows for i in range(1, n)):
        return None

    def signs(t):
        return [1] + [1 if rows[0, i][t] > 0 else -1 for i in range(1, n)]

    b, c = signs(0), signs(length - 1)
    expected = price(b, c, list(range(1, length + 1)), 1 << length)
    if scale * expected["constant"] != constant:
        return None
    for i, j, *coef in expected["terms"]:
        if rows.get((i, j)) != [scale * a for a in coef]:
            return None
    # Cancel opposite signs. Surplus rows can be spread round-robin.
    plus = [i for i in range(n) if b[i] > 0]
    minus = [i for i in range(n) if b[i] < 0]
    if len(plus) < len(minus):
        plus, minus = minus, plus
    labels = [0] * n
    for t, i in enumerate(plus[len(minus) :]):
        labels[i] = t % (1 << length)
    for i in range(n):
        if c[i] != b[i]:
            labels[i] ^= 1 << (length - 1)
    return tuple(labels)


def array(b, c):
    check_signs(b, c)
    n = len(b)
    require(n >= 4 and n % 2 == 0, "two-level witness size")
    a1, a2 = [], []
    for i, j in combinations(range(n), 2):
        v = (1 - F(b[i] * b[j], n - 1)) / 2
        w = (v - F(c[i] * c[j], n - 1)) / 2
        require(0 <= w <= v <= 1, "two-row consistency")
        a1.append(str(v))
        a2.append(str(w))
    return {"words": n, "alphabets": [2, 2], "agreement": [a1, a2]}


def counts(a, b, u, v):
    # In each parity group the second signed sum is u or v.
    require(
        abs(u) <= a and abs(v) <= b and (a - u) % 2 == (b - v) % 2 == 0,
        "within-parity counts",
    )
    return ((a + u) // 2, (b + v) // 2, (a - u) // 2, (b - v) // 2)


def balanced(d):
    """Rational orbit law for d plus and d minus signs."""
    require(d > 0, "balanced block")
    denominator = comb(2 * d, d)
    lo = hi = F()
    for i in range(d + 1):
        p = F(comb(d, i) ** 2, denominator)
        lo += p * ((i % 2) + ((d - i) % 2))
        hi += p * (i * i + (d - i) ** 2)
    target = F(d * d, 2 * d - 1)
    require(lo <= target <= hi, "mixing interval")
    r = F() if lo == hi else (target - lo) / (hi - lo)
    out = Counter()
    for i in range(d + 1):
        p = F(comb(d, i) ** 2, denominator)
        j = d - i
        for x, y, f in ((i % 2, j % 2, 1 - r), (i, j, r)):
            for z in (-1, 1):
                if f:
                    out[counts(i, j, z * x, z * y), counts(i, j, -z * x, -z * y)] += (
                        p * f / 2
                    )
    return out


def orbit_law(b):
    """Generate full four-residue histograms. Permute each sign group uniformly.

    A final per-row flip is performed after sampling an orbit if c_i is -1.
    """
    n = len(b)
    require(
        n >= 2 and n % 2 == 0 and sum(b) % 4 == 0 and set(b) <= {1, -1},
        "feasible sign list",
    )
    swap = sum(b) < 0
    a, d = sorted((b.count(1), b.count(-1)), reverse=True)
    h = (a - d) // 4
    out = Counter()

    def keep(x, y, w):
        x = tuple(v + h for v in x)
        if w:
            out[(y, x) if swap else (x, y)] += w

    if not d:
        keep((0,) * 4, (0,) * 4, F(1))
    else:
        mix = F(2 * d - 1, n - 1)
        for (x, y), w in balanced(d).items():
            keep(x, y, mix * w)
        if mix < 1:
            for i in range(d + 1):
                for j in range(d - i + 1):
                    for k in range(d - i - j + 1):
                        l = d - i - j - k
                        w = F(comb(d, i) * comb(d - i, j) * comb(d - i - j, k), 4**d)
                        keep((i, j, k, l), (k, l, i, j), (1 - mix) * w)
    require(sum(out.values()) == 1, "orbit probability")
    return out


def verify_orbits(b, law):
    """Recompute the moments directly by counting pairs in each histogram."""
    n = len(b)
    sizes = (b.count(1), b.count(-1))
    require(sum(law.values()) == 1 and min(law.values()) >= 0, "orbit weights")
    for h in law:
        require(
            tuple(map(sum, h)) == sizes and all(len(l) == 4 and min(l) >= 0 for l in h),
            "orbit sizes",
        )
    for i, j in ((0, 0), (1, 1), (0, 1)):
        m = sizes[i] * (sizes[j] - (i == j))
        if not m:
            continue
        values = [F(), F()]
        for hist, w in law.items():
            for x, y in product(range(4), repeat=2):
                number = hist[i][x] * (hist[j][y] - (i == j and x == y))
                values[0] += w * number * (1 if (x - y) % 2 == 0 else -1)
                values[1] += w * number * (0 if (x - y) % 2 else 1 if x == y else -1)
        require(
            values == [F(m * (-1 if i == j else 1), n - 1), F(-m, n - 1)],
            "pair moments",
        )


def parse(text):
    require(text and set(text) <= {"+", "-"}, "sign string")
    return tuple(1 if s == "+" else -1 for s in text)


def report(b, c, omit=None):
    check_signs(b, c)
    n = len(b)
    require(n >= 4 and n % 2 == 0, "even number of rows")
    changed = list(b)
    if omit is not None:
        require(0 <= omit < n, "row to omit")
        if sum(b) % 4:
            changed[omit] *= -1
    if sum(changed) % 4:
        return {"realizable": False, "slack": -2, "cut": price(b, c, [1, 2], 4)}
    law = orbit_law(changed)
    verify_orbits(changed, law)
    return {
        "realizable": True,
        "omit_after_drawing": omit,
        "plus_rows": [i for i, t in enumerate(changed) if t == 1],
        "minus_rows": [i for i, t in enumerate(changed) if t == -1],
        "flip_second_digit": [i for i, t in enumerate(c) if t == -1],
        "histograms": [[x, y, str(p)] for (x, y), p in sorted(law.items())],
    }


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--first", default="++++--")
    ap.add_argument("--last")
    ap.add_argument("--omit", type=int)
    ap.add_argument("--output", choices=("law", "cut", "array"), default="law")
    args = ap.parse_args()
    b = parse(args.first)
    c = parse(args.last or "+" * len(b))
    if args.output == "law":
        obj = report(b, c, args.omit)
    elif args.output == "cut":
        obj = [price(b, c, [1, 2], 4)]
    else:
        obj = array(b, c)
    print(json.dumps(obj, indent=2))
