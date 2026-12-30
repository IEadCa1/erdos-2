"""A family of mod-four facets and a joint obstruction for every size.

The canonical terms correspond to four times F in ANCHOR.md.  The
recognizer permits independent sign changes on the second digits.
"""

from itertools import combinations, product
from fractions import Fraction as F
from math import comb
from argparse import ArgumentParser
import json

from triple_tree import ensure


def majority(a):
    n = len(a)
    if n < 3 or any(type(x) is not int for x in a):
        return False
    m = sorted(a)[n // 2]
    return sum(abs(x - m) for x in a) <= m


def coefficients(a, sign):
    n = len(a)
    h = sum(a)
    yield from ((0, i + 1, (n - 4) * x + h, -4 * ((n - 2) * x + h) * sign[i]) for i, x in enumerate(a))
    for i, j in combinations(range(n), 2):
        m = a[i] + a[j]
        yield i + 1, j + 1, -m, 4 * m * sign[i] * sign[j]


def cut(a, sign=None):
    n = len(a)
    if sign is None:
        sign = [1] * n
    ensure(
        majority(a) and sum(a) > 0 and len(sign) == n and all(t in (-1, 1) for t in sign), "weight cone"
    )
    return {
        "levels": [1, 2],
        "variables": list(range(n + 1)),
        "constant": (3 * n - 1) * sum(a),
        "terms": [list(row) for row in coefficients(a, sign)],
        "units": 4,
    }


def recognize(size, length, constant, terms):
    """Recognize the whole coefficient vector, without trusting its origin."""
    n = size - 1
    if n < 3 or length != 2 or len(terms) != n * (n + 1) // 2 or constant <= 0:
        return None
    h, rem = divmod(constant, 3 * n - 1)
    if rem:
        return None
    a = []
    signs = []
    for _, _, _, z in terms[:n]:
        q, r = divmod(abs(z) - 4 * h, 4 * (n - 2))
        if r:
            return None
        a.append(q)
        signs.append(1 if z < 0 else -1)
    if sum(a) != h or not majority(a) or tuple(coefficients(a, signs)) != terms:
        return None
    # After undoing the second-digit flips, all labels coincide.
    return (0,) + tuple(1 - s for s in signs)


def scores(w):
    u = {}
    v = {}
    for i, j in combinations(range(len(w)), 2):
        t = (w[i] - w[j]) % 4
        u[i, j] = 1 - 2 * (t % 2)
        v[i, j] = int(t == 0) - int(t == 2)
    return u, v


def components(n, u, v):
    """Return the n numbers L_i in the common supporting subspace."""
    acc = [F(1 - u[0, i], 2) for i in range(1, n + 1)]
    for i, j in combinations(range(1, n + 1), 2):
        r = F(1 - u[0, i] - u[0, j] + u[i, j], 4)
        p = 1 + v[i, j] - v[0, i] - v[0, j] - r
        acc[i - 1] += p
        acc[j - 1] += p
    return tuple(acc)


def separate(n, u, v):
    L = components(n, u, v)
    j = max(range(n), key=lambda i: abs(L[i]))
    sign = -1 if L[j] > 0 else 1
    return sum(L) - abs(L[j]), cut([1 + sign * int(i == j) for i in range(n)])


def check_family(n, b):
    """Exchangeable laws.  A pattern is a probability and a tuple of
    residue frequencies. The distinguished label, when present, is 0.
    """
    ensure(n >= b + 1 and b >= 2, "branch dimensions")
    theta = F(b - 1, n - 2)
    p = F(1, n)
    r = theta * p
    ua, ub = 1 - p, 1 - 2 * p + 2 * r
    va, vb = 1 - p, 1 - 2 * p + r

    def pair(law, N, d):
        ensure(sum(x for x, row in law) == 1, "probability")
        root = ordinary = F(0)
        for z, row in law:
            ensure(z >= 0 and sum(row) == N and min(row) >= 0, "population")
            cell = [sum(row[i::d]) for i in range(d)]
            root += z * F(cell[0], N)
            ordinary += z * F(sum(x * (x - 1) for x in cell), N * (N - 1))
        return root, ordinary

    # Delete one ordinary label.  Either zero or b are on the far side.
    mass = F(n - 1, n * b)
    row = [n - 1 - b] + [i % 2 for i in range(1, 2 * b)]
    small = [(1 - mass, [n - 1]), (mass, row)]
    ensure(
        pair(small, n - 1, 2) == (ua, ub) and pair(small, n - 1, 2 * b) == (va, vb), "one omitted leaf"
    )
    # Delete the distinguished label.
    rest = [(1 - theta, [n - 1, 1]), (theta / 2, [n - 1, 0, 1]), (theta / 2, [n])]
    ensure(pair(rest, n, 2)[1] == ub and pair(rest, n, 2 * b)[1] == vb, "omitted anchor")
    # Each full row separately is an agreement law.  The second contrast
    # separately is also a b-symbol contrast.  Every list needs two symbols.
    t = (1 - theta) / b
    h = theta / (b + 1)
    first = [(t, [n - b, b]), (h, [n - b - 1, b + 1]), (1 - t - h, [n])]
    ensure(pair(first, n, 2) == (ua, ub), "separate parity row")

    def mix(w, h):
        return [(w * v, row) for v, row in first] + [(h, [n - 1, 1]), (1 - w - h, [n])]

    ensure(pair(mix(F(1, 2), F(1, 2)), n, 2 * b) == (va, vb), "separate agreement row")
    c, d = pair(mix(F(b - 2, 2 * b), F(1, 2)), n, b)
    ensure(
        (b * c - 1) / (b - 1) == (b * va - ua) / (b - 1)
        and (b * d - 1) / (b - 1) == (b * vb - ub) / (b - 1),
        "separate second contrast",
    )
    lhs = comb(n, 2) * r - (b - 1) * n * p / 2
    ensure(lhs == F(b - 1, 2 * (n - 2)) > 0 and vb == 1 - 2 * p + r, "strict counting violation")
    if b == 2:
        u = {e: 2 * (ua if e[0] == 0 else ub) - 1 for e in combinations(range(n + 1), 2)}
        v = {e: 2 * (va if e[0] == 0 else vb) - (ua if e[0] == 0 else ub) for e in u}
        L = components(n, u, v)
        ensure(len(set(L)) == 1 and sum(L) == -2 * lhs, "anchor scores")
        worst, row = separate(n, u, v)
        ensure(
            worst < 0
            and 4 * worst
            == row["constant"] + sum(d * u[i, j] + h * v[i, j] for i, j, d, h in row["terms"]),
            "separated value",
        )
    return ua, ub, va, vb, lhs


def rank(rows):
    """A rank lower bound by reduction modulo 1009."""
    ensure(all(1009 % p for p in range(2, 32)), "prime pivot modulus")
    basis = {}
    for row in rows:
        r = list(row)
        for j in range(len(r)):
            if not r[j] % 1009:
                continue
            if j in basis:
                r = [(x - r[j] * y) % 1009 for x, y in zip(r, basis[j])]
            else:
                t = pow(r[j], -1, 1009)
                basis[j] = [t * x % 1009 for x in r]
                break
    return len(basis)


def equality_rows(n, special):
    """Some deterministic equalities, sufficient for exact facet ranks."""
    a = [special] + [1] * (n - 1)

    def row(w):
        return [1] + [
            int((w[i] - w[j]) % p == 0) for p in (2, 4) for i, j in combinations(range(n + 1), 2)
        ]

    yield row([0] * (n + 1))
    for i in range(1, n + 1):
        w = [0] * (n + 1)
        w[i] = 2
        yield row(w)
    for m in [1, 2, 3, 4]:
        for s in combinations(range(1, n + 1), m):
            for h in combinations(s, m // 2):
                if m == 2 * len(h) and s[0] in h:
                    continue
                if (m - 2 * len(h)) * (sum(a[i - 1] for i in s) - 2 * sum(a[i - 1] for i in h)):
                    continue
                w = [0] * (n + 1)
                for i in s:
                    w[i] = 1 if i in h else 3
                yield row(w)


def tests():
    from linear_prices import compile_rows
    from word_oracle import minimize

    branches = actual = 0
    for b in range(2, 25):
        for n in [b + 1, b + 2, b + 8, b + 35]:
            check_family(n, b)
            branches += 1
    for n in range(3, 7):
        for w in product(range(4), repeat=n):
            u, v = scores((0,) + w)
            L = components(n, u, v)
            x = [1 - 2 * int(b == 3) if b % 2 else 0 for b in w]
            k = sum(b % 2 for b in w)
            t = w.count(2)
            ensure(sum(L) >= max(map(abs, L)), "full supporting cone")
            for i, b in enumerate(w):
                d = (x[i] * sum(x) + 2 * t) if b % 2 else (2 * k + 4 * (t - 1) if b == 2 else 0)
                ensure(L[i] == d, "pointwise identity")
            actual += 1
        for z in [0, 1, 2]:
            a = [z] + [1] * (n - 1)
            row = cut(a, [-1] + [1] * (n - 1))
            c, add = compile_rows([row], 2, n + 1)
            ensure(c == 4 * row["constant"] and len(add) == 2, "committed fee")
            terms = [
                (i, j, d, v) for i, j, h, k in row["terms"] for d, v in [(2, 2 * h - k), (4, 2 * k)]
            ]
            best = minimize(n + 1, terms, row["constant"] - sum(t[2] for t in row["terms"]))
            ensure(best.value == 0, "independent minimization on true labels")
            bad = list(map(tuple, row["terms"]))
            bad[-1] = (*bad[-1][:-1], bad[-1][-1] + 1)
            ensure(recognize(n + 1, 2, row["constant"], tuple(bad)) is None, "changed coefficient")
    for n in range(4, 9):
        for z in (0, 2):
            if n == 4 and z == 2:
                continue
            ensure(rank(equality_rows(n, z)) == n * (n + 1), "facet rank")
    row = cut([2] + [1] * 99)
    compile_rows([row], 2, 101)
    print("Exchangeable count models", branches, "verified tuples with fixed origin", actual)
    print("Checked facet ranks at 5 through 9 labels and compiled a 101-label price")
    print("PASS root and leaf identities, all proper projections and joint obstruction")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--leaves", type=int, help="number of labels in addition to the anchor")
    p.add_argument("--children", type=int, default=2)
    p.add_argument(
        "--price", type=int, choices=(0, 1, 2), help="print a matrix price with this first weight"
    )
    args = p.parse_args()
    if args.leaves is None:
        tests()
    elif args.price is not None:
        ensure(args.children == 2, "binary price")
        print(json.dumps([cut([args.price] + [1] * (args.leaves - 1))]))
    else:
        a, z, c, d, e = check_family(args.leaves, args.children)
        print("Agreements at", 2, "anchor to other", a, "other pairs", z)
        print("Agreements at", 2 * args.children, "anchor to other", c, "other pairs", d)
        print("Gap above the necessary capacity", e)
        print("PASS separately realizable rows and contrasts with inconsistent joint data")
