"""A family of full-depth facets.  See FULL_LEVELS.md.

Vertices are ordered root 0, light leaf 1, heavy leaf 2, other leaves.
The calculations use the signed coordinates g_t = 2 A_t - A_{t-1}.
The subscript t in the mathematics starts at one.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import lcm, gcd
from random import Random
from argparse import ArgumentParser
import json

from triple_tree import ensure
from anchor import rank


def partial(bits):
    """X_1,...,X_D. A zero chooses the lower end, reading from digit two."""
    D = 2 + len(bits)
    ensure(D >= 3 and set(bits) <= set("01"), "binary endpoint choices")
    X = [F(0)] * D
    X[-1] = F(1)
    for r in range(D - 1, 1, -1):
        X[r - 1] = X[r] / 2 if bits[r - 2] == "1" else F(1, 4 ** (D - r))
    return tuple(X)


def allowable(X):
    D = len(X)
    return (
        D >= 3
        and X[0] == 0
        and X[-1] == 1
        and all(F(1, 4 ** (D - r)) <= X[r - 1] <= X[r] / 2 for r in range(2, D))
    )


def increments(X):
    return [v - u for u, v in zip(X, X[1:])]


def separate(values):
    """Minimize sum lambda_r B_r over all corners, fixing the special leaves."""
    D = len(values) + 1
    ensure(D >= 3, "at least three digits")
    g = list(map(F, values))
    choices = []
    for j in range(D - 2):
        c = g[j] - g[j + 1]
        choices.append("1" if c < 0 else "0")
        if c < 0:
            g[j + 1] += c / 2
    X = partial("".join(choices))
    return sum(u * v for u, v in zip(values, increments(X))), X


def coefficients(n, X):
    """Coefficients for 4 G_lambda, before any common scaling."""
    b = 1 << (len(X) - 1)
    c = F(b - 1, b)
    d = (0, -1, 1) + (0,) * (n - 2)
    lam = increments(X)
    for i, j in combinations(range(n + 1), 2):
        if i == 0:
            a = 2 * (n - 2) + (n - 4) * c * d[j]
            m = -2 * (n - 1)
            y = -(n - 2) * d[j]
        else:
            y = d[i] + d[j]
            a = -2 - c * y
            m = 2
        yield (i, j, a) + tuple(4 * u * m + F((1 << t) * y, b) for t, u in enumerate(lam, 2))


def priced(n, bits):
    X = partial(bits)
    depth = len(X)
    ensure(n >= 4 and depth <= 7, "matrix interface")
    entries = list(coefficients(n, X))
    den = lcm(*(x.denominator for row in entries for x in row[2:]))
    c = den * n * (3 * n - 1)
    vals = [(i, j, *[int(x * den) for x in col]) for i, j, *col in entries]
    factor = gcd(c, *(x for row in vals for x in row[2:]))
    return {
        "levels": list(range(1, depth + 1)),
        "variables": list(range(n + 1)),
        "constant": c // factor,
        "terms": [[i, j, *[x // factor for x in col]] for i, j, *col in vals],
        "units": 1 << depth,
    }


def recognize(size, length, constant, terms):
    """Recover and check the entire family including nonvertex combinations."""
    n = size - 1
    if n < 4 or not 3 <= length <= 7 or constant <= 0 or len(terms) != n * (n + 1) // 2:
        return False
    scale = F(constant, n * (3 * n - 1))
    ref = next((a for i, j, *a in terms if (i, j) == (3, 4)), None)
    if ref is None or len(ref) != length:
        return False
    X = [F(0)]
    for z in ref[1:]:
        X.append(X[-1] + z / (8 * scale))
    if not allowable(X):
        return False
    for given, (i, j, *row) in zip(terms, coefficients(n, X)):
        if given != (i, j, *[x * scale for x in row]):
            return False
    return True


def signed(x, y, t):
    u = x ^ y
    return int(u % (1 << (t - 1)) == 0) * (1 - 2 * ((u >> (t - 1)) & 1))


def observed(w, D):
    return [1] + [signed(a, b, t) for t in range(1, D + 1) for a, b in combinations(w, 2)]


def layer(w, t):
    """Return L_i at modulus 2^t from multiplicities of actual residual labels."""
    b = 1 << (t - 1)
    v = [(x - w[0]) % (2 * b) for x in w[1:]]
    k = sum(x % 2 for x in v)
    h = sum(bool(x) and not x % 2 for x in v)
    return [
        b * v.count(x) - k + b * h if x % 2 else (b * (k + h + v.count(x) - 2) if x else 0) for x in v
    ]


def components(w, D):
    U = 0
    B = []
    for t in range(2, D + 1):
        L = layer(w, t)
        v = sum(L)
        B.append(F(v - U, 1 << (t - 2)))
        U = v
    return B, L


def test_score(w, X):
    D = len(X)
    B, L = components(w, D)
    return sum(y * z for y, z in zip(B, increments(X))) + F(L[1] - L[0], 1 << (D - 1))


def split(i, j):
    return 1 + ((i ^ j) & -(i ^ j)).bit_length()


def graph(X):
    b = 1 << (len(X) - 1)
    return {(i, j): X[split(i, j) - 1] - 2 * X[split(i, j) - 2] for i, j in combinations(range(b), 2)}


def energy(weights, c):
    return sum(v * (c[i] - c[j]) ** 2 for (i, j), v in weights.items())


def equality_sample(n, bits, num):
    rng = Random(736690)
    D = len(bits) + 2
    X = partial(bits)
    b = 1 << (D - 1)
    yield observed([0] * (n + 1), D)
    for i in range(1, n + 1):
        for j in range(1, D):
            w = [0] * (n + 1)
            w[i] = 1 << j
            ensure(test_score(w, X) == 0, "even equality")
            yield observed(w, D)
    for j in range(num):
        leaves = list(range(1, n + 1))
        std = leaves[2:]
        rng.shuffle(std)
        rng.shuffle(leaves)
        bins = list(range(1, 2 * b, 2))
        rng.shuffle(bins)
        w = [0] * (n + 1)
        kind = j % 6
        if kind < 2:
            for i, z in zip(leaves, bins * (kind + 1)):
                w[i] = z
        elif kind == 2:
            for i, z in zip([1, std[0], 2] + std[1:], bins[:1] + bins):
                w[i] = z
        elif kind == 3:
            for i, z in zip([2, 1] + std, bins + bins[1:]):
                w[i] = z
        else:
            # Tight subtree cuts or tight split-edge tests.
            t = rng.randrange(2, D)
            one = bins[0]
            if bits[t - 2] == "0":
                extra = [z for z in bins if (z ^ one) % (1 << t) == 0]
                two = next(z for z in bins if z not in extra)
                layout = bins + extra
            else:
                two = next(z for z in bins if split(z >> 1, one >> 1) == t + 1)
                layout = bins * 2
                layout.remove(two)
                layout.append(one)
            w[1], w[2] = one, two
            layout.remove(one)
            layout.remove(two)
            rng.shuffle(layout)
            for i, z in zip(std, layout):
                w[i] = z
        ensure(test_score(w, X) == 0, "corner equality")
        yield observed(w, D)


def tests():
    from linear_prices import compile_rows

    rng = Random(143711)
    counts, levels, cut_count = 0, 0, 0
    for D in range(3, 8):
        b = 1 << (D - 1)
        points = [partial("".join(bits)) for bits in product("01", repeat=D - 2)]
        ensure(len(set(points)) == 1 << (D - 2) and all(map(allowable, points)), "corners")
        for X in points:
            W = graph(X)
            ensure(min(W.values()) >= 0 and sum(W.values()) == b // 2, "degree sum")
            ensure(
                all(sum(z for (i, j), z in W.items() if a in (i, j)) == 1 for a in range(b)),
                "unit degree",
            )
            if b <= 8:
                for mask in range(1, (1 << b) - 1):
                    c = [(mask >> i) & 1 for i in range(b)]
                    ensure(energy(W, c) >= 1, "cut lower bound")
                    cut_count += 1
        for _ in range(48):
            B = [rng.randint(-18, 18) for _ in range(D - 1)]
            v, X = separate(B)
            ensure(
                v == min(sum(x * y for x, y in zip(increments(h), B)) for h in points),
                "greedy separation",
            )
            n = rng.randrange(4, 13)
            w = [rng.randrange(b * 2) for _ in range(n + 1)]
            direct = n * (3 * n - 1) + sum(
                sum(signed(w[i], w[j], t) * x for t, x in enumerate(row, 1))
                for i, j, *row in coefficients(n, X)
            )
            exact = test_score(w, X)
            ensure(direct == 4 * exact >= 0, "agreement price expansion")
            levels += 1
    for n in (4, 5):
        for w in product(range(8), repeat=n):
            B, L = components((0,) + w, 3)
            check, _ = separate(B)
            ensure(4 * check + L[1] - L[0] >= 0, "both three-layer corners")
            counts += 1
    for bits in ["0", "1"]:
        n = 9
        ensure(rank(equality_sample(n, bits, 600)) == 3 * n * (n + 1) // 2, "facet rank")
        trial = priced(n, bits)
        compile_rows([trial], 3, n + 1)
        c = trial["constant"]
        ts = list(map(tuple, trial["terms"]))
        ensure(recognize(n + 1, 3, c, tuple(ts)), "recognized formula")
        ts[2] = (*ts[2][:-1], ts[2][-1] + 1)
        ensure(not recognize(n + 1, 3, c, tuple(ts)), "mismatched coefficient")
    n = 129
    large = priced(n, "00000")
    compile_rows([large], 7, n + 1)
    print(
        "Deterministic triples of levels",
        counts,
        "all nontrivial cuts",
        cut_count,
        "separation tests",
        levels,
    )
    print("Two rank-135 facets at ten words and one compiled seven-level price at 130 words")
    print("PASS full-depth weights, graph cuts, factorization and exposed ranks")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--leaves", type=int)
    parser.add_argument("--corner", default="0")
    args = parser.parse_args()
    if args.leaves is None:
        tests()
    else:
        print(json.dumps([priced(args.leaves, args.corner)]))
