"""Contact inequalities for several laws that share the same mod-12 labels.

All operations are exact. See COLLISION.md for the analytic proof.
"""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import gcd
from common import check
from functools import lru_cache


def matrix(X):
    t = tuple(tuple(row) for row in X)
    check(
        t
        and t[0]
        and all(
            len(row) == len(t[0]) and all(type(x) in (int, F) and x >= 0 for x in row)
            for row in t
        ),
        "nonnegative rational table",
    )
    return tuple(tuple(map(F, r)) for r in t)


def margins(x):
    return tuple(map(sum, x)), tuple(map(sum, zip(*x, strict=True)))


def sq(v):
    return sum(x * x for x in v)


def inner(a, b):
    return sum(
        x * y for r, s in zip(a, b, strict=True) for x, y in zip(r, s, strict=True)
    )


def weights(b, q, t):
    """Coefficients on rows, columns and the square of the total."""
    check(type(t) in (int, F) and t > 0 and b > 0 and q > 0, "positive parameter")
    t = F(t)
    a = 2 + 1 / t
    d = 1 + t
    line = t / ((2 * t + 1) * (t + 1) ** 2)
    return a, d, 1 / ((b + 2 * t * q) * line)


def envelope(x, t=F(1)):
    """Check the whole one-parameter inequality at a specified table."""
    x = matrix(x)
    r, c = margins(x)
    b = len(r)
    q = len(c)
    a, d, w = weights(b, q, t)
    t = F(t)
    A = t / ((2 * t + 1) * (t + 1) ** 2)
    B = 2 * t * A
    charged = F()
    for j, z in enumerate(c):
        if not z:
            continue
        excess = F()
        for i, row in enumerate(r):
            cell = x[i][j]
            if not cell:
                continue
            u = cell / row
            v = cell / z
            price = u * v / (a * v + d * u - u * v)
            g = price - A * u
            if v <= F(1, 2):
                check(g <= (t / (t + 1)) ** 2 * v / (d - v), "small cell")
            else:
                check(g <= v / (d + (a - 1) * v) - A, "large cell")
            excess += g
            charged += price
        check(excess <= B, "one-column budget")
    cost = a * sq(r) + d * sq(c) - inner(x, x)
    check(charged * w <= 1 and sum(r) ** 2 <= charged * cost, "matrix inequality")
    return a * sq(r) + d * sq(c) - w * sum(r) ** 2


def maximum_energy(r, c):
    """Exact convex maximum with given marginal totals, for small grids.
    Peel an edge incident to a leaf of a supporting forest and memoize
    the two unordered residual margins.
    """
    check(
        len(r) * len(c) > 0 and min(tuple(r) + tuple(c)) >= 0 and sum(r) == sum(c),
        "equal nonnegative totals",
    )

    def tidy(x):
        return tuple(sorted(k for k in x if k))

    @lru_cache(None)
    def run(a, b):
        if not a:
            return F()
        winners = []
        for i, x in enumerate(a):
            if i and x == a[i - 1]:
                continue
            for j, y in enumerate(b):
                if j and y == b[j - 1]:
                    continue
                z = min(x, y)
                p = tidy(a[:i] + (x - z,) + a[i + 1 :])
                q = tidy(b[:j] + (y - z,) + b[j + 1 :])
                winners.append(z * z + run(p, q))
        return max(winners)

    return run(tidy(map(F, r)), tidy(map(F, c)))


def marginal_price(r, c, t):
    a, d, w = weights(len(r), len(c), t)
    return a * sq(r) + d * sq(c) - w * sum(r) ** 2


def best_axis_bound(rows, columns, bits=40):
    """Enclose the infimum of the analytic single-table bound over t>0.

    Return (lower, upper, chosen parameter). At an open endpoint the
    parameter is "zero limit" or "infinite limit". Only the upper
    endpoint may be used to bound the energy in a price certificate.
    """
    r, c = tuple(map(F, rows)), tuple(map(F, columns))
    b, q = len(r), len(c)
    check(
        b * q
        and min(r + c) >= 0
        and sum(r) == sum(c)
        and type(bits) is int
        and bits >= 1,
        "equal nonnegative margins and precision",
    )
    mass = sum(r) ** 2
    R = sq(r) - mass / b
    C = sq(c) - mass / q
    gamma = mass * (b - q) * (b - 2 * q) ** 2 / (b * q)
    a = b * b - 3 * b * q + 4 * q * q
    d = b * b - 2 * b * q + 2 * q * q

    def base(t):
        return 2 * R + C + mass * (a * t + d) / (b * q * (b + 2 * q * t))

    if not R and C + gamma / b**2 >= 0:
        return base(F()), base(F()), "zero limit"
    if not C and gamma <= 4 * q * q * R:
        y = 2 * R + mass * a / (2 * b * q * q)
        return y, y, "infinite limit"

    def sign(t):
        return t * t * (C + gamma / (b + 2 * q * t) ** 2) - R

    lo = hi = F(1)
    while sign(lo) > 0:
        lo /= 2
    while sign(hi) < 0:
        hi *= 2
    while True:
        mid = (lo + hi) / 2
        upper = marginal_price(r, c, mid)
        lower = min(base(lo), base(hi)) + R / hi + C * lo
        check(
            upper == base(mid) + R / mid + C * mid and lower <= upper, "bound bracket"
        )
        if (upper - lower) * (1 << bits) <= mass:
            return lower, upper, mid
        if sign(mid) > 0:
            hi = mid
        else:
            lo = mid


def contact(tables):
    """A lower bound from the marginals and the actual contact."""
    X = list(map(matrix, tables))
    check(X and len({(len(x), len(x[0])) for x in X}) == 1, "common grid")
    b, q = len(X[0]), len(X[0][0])
    total = sum(sum(map(sum, x)) for x in X)
    price = (total**2 / (b * q) - sum(map(envelope, X))) / 2
    exact = sum(inner(x, y) for x, y in combinations(X, 2))
    check(exact >= price, "collision bound")
    return max(F(), price), exact


def projection_cut(
    pairs,
    diagonal,
    edges,
    balanced=False,
    parameters=(F(1),),
    exact=False,
    optimize=False,
):
    """A contact price using *only* row and column totals.

    The symmetric matrix with the supplied diagonal and off-diagonal
    edge weights must be positive semidefinite. Missing edges have price
    zero. Rational elimination is used for this small interface.
    """
    M = tuple((tuple(map(F, r)), tuple(map(F, c))) for r, c in pairs)
    n = len(M)
    check(n > 0 and len(diagonal) == n, "projection dimensions")
    b, q = len(M[0][0]), len(M[0][1])
    check(
        b * q > 0
        and all(
            len(r) == b and len(c) == q and min(r + c) >= 0 and sum(r) == sum(c)
            for r, c in M
        ),
        "marginal masses",
    )
    G = [[F() for _ in range(n)] for _ in range(n)]
    for i, h in enumerate(diagonal):
        check(type(h) in (int, F) and h >= 0, "Gram diagonal")
        G[i][i] = F(h)
    for (i, j), h in edges.items():
        check(0 <= i < j < n and type(h) in (int, F) and h >= 0, "contact edge")
        G[i][j] = G[j][i] = F(h)
    for i in range(n):
        pivot = G[i][i]
        check(pivot >= 0, "negative Gram pivot")
        if not pivot:
            check(not any(G[i][i + 1 :]), "nonzero row at null pivot")
            continue
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                G[j][k] -= G[j][i] * G[i][k] / pivot

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b, strict=True))

    cost = F()
    for (i, j), w in edges.items():
        r, c = M[i]
        u, v = M[j]
        cost += w * (dot(r, u) / q + dot(c, v) / b - sum(r) * sum(u) / (b * q))
    for h, (r, c) in zip(diagonal, M, strict=True):
        s = sum(r)
        explained = sq(r) / q + sq(c) / b - s * s / (b * q)
        cap = min(sq(r), sq(c))
        for parameter in parameters:
            cap = min(
                cap, marginal_price(r, c, parameter), marginal_price(c, r, parameter)
            )
        if optimize:
            cap = min(cap, best_axis_bound(r, c)[1], best_axis_bound(c, r)[1])
        if exact:
            cap = min(cap, maximum_energy(r, c))
        if balanced:
            check(
                (b, q) == (4, 3) and len(set(r)) == len(set(c)) == 1, "balanced regime"
            )
            cap = min(cap, 5 * s * s / 24)
        check(cap >= explained, "nonnegative orthogonal residual")
        cost -= h * (cap - explained) / 2
    return max(F(), cost)


def sharp(k):
    """Minimum sum of unordered pair agreements for k balanced laws."""
    check(type(k) is int and k >= 0, "number of laws")
    return F(0) if k < 3 else F(k * (2 * k - 5), 48) + (F(1, 48) if k == 5 else 0)


def integers():
    """All extreme 4-by-3 balanced matrices, scaled by a factor 12.

    An integer table of total 12 and these marginals is a vertex exactly
    when the support is a forest. No proper subset of rows can balance
    a subset of columns, so the support of every vertex is a tree.
    """
    rows = [v for v in product(range(4), repeat=3) if sum(v) == 3]
    for t in product(rows, repeat=4):
        if tuple(map(sum, zip(*t))) != (4, 4, 4):
            continue
        edges = tuple((i, j + 4) for i, r in enumerate(t) for j, x in enumerate(r) if x)
        if len(edges) != 6:
            continue
        comp = {0}
        for _ in range(6):
            for i, j in edges:
                if i in comp or j in comp:
                    comp.update((i, j))
        check(len(comp) == 7, "tree")
        yield t


def sharp_block(n):
    check(n in (1, 2, 3, 4, 5), "basic sizes")
    pair = [
        ((3, 0, 0), (0, 3, 0), (1, 0, 2), (0, 1, 2)),
        ((0, 1, 2), (1, 0, 2), (0, 3, 0), (3, 0, 0)),
    ]
    if n <= 2:
        return pair[:n]
    one = (1, 1, 1)

    def atom(j):
        return tuple(3 * int(i == j) for i in range(3))

    if n == 4:
        return [
            tuple(one if i == s else atom((i - s) % 4 - 1) for i in range(4))
            for s in range(4)
        ]
    tri = [tuple([atom((i + s) % 3) for i in range(3)] + [one]) for s in range(3)]
    if n == 3:
        return tri
    out = tri[1:]
    for j in range(3):
        r = [[0] * 3 for _ in range(4)]
        for i in (j, (j + 1) % 3):
            r[i][j] = 2
            r[i][(i + 1) % 3] = 1
        r[(j + 2) % 3][(j + 2) % 3] = 3
        r[3][(j + 1) % 3] = 3
        out.append(tuple(map(tuple, r)))
    return out


def family(k):
    check(type(k) is int and k >= 1, "family cardinality")
    out = []
    while k >= 6:
        if k == 8:
            out += sharp_block(4)
            k -= 4
        else:
            out += sharp_block(3)
            k -= 3
    return out + sharp_block(k)


def balanced_check(k, allowed):
    grid = family(k)
    check(len(grid) == k and all(x in allowed for x in grid), "balanced construction")
    total = sum(sum(x) ** 2 for x in zip(*(sum(t, ()) for t in grid)))
    score = F(total - sum(inner(x, x) for x in grid), 288)
    check(score == sharp(k), "attainment")
    return score


def demo():
    V = set(integers())
    a = sum(inner(x, x) == 30 for x in V)
    check(
        a == 24 and len(V) == 96 and all(inner(x, x) in (28, 30) for x in V),
        "vertex types",
    )
    print("Balanced vertices", len(V), "type A", a, "type B", len(V) - a)
    for k in range(1, 81):
        balanced_check(k, V)
    print("Balanced contact minima for k=2..8", *(str(sharp(k)) for k in range(2, 9)))
    A = list(V)
    costs = [[inner(x, y) for y in A] for x in A]
    pair = min(costs[i][j] for i, j in combinations_with_replacement(range(96), 2))
    trip = min(
        costs[i][j] + costs[i][l] + costs[j][l]
        for i, j, l in combinations_with_replacement(range(96), 3)
    )
    check(pair == 0 and trip == 9, "exhaustive pair and triple minima")
    x0, x1 = family(2)
    fixed = min(inner(x0, z) + inner(x1, z) for z in A)
    check(fixed == 16, "minimum after fixing the displayed disjoint pair")
    print("Keeping the exhibited disjoint pair, best triple contact", F(fixed, 144))
    bound, actual = contact([[[F(z, 12) for z in r] for r in t] for t in family(3)])
    check(bound == F(1, 20) and actual == F(1, 16), "three laws")
    args = (
        [([F(1, 4)] * 4, [F(1, 3)] * 3)] * 3,
        [1] * 3,
        {pair: 1 for pair in combinations(range(3), 2)},
    )
    check(
        projection_cut(*args) == bound
        and projection_cut(*args, balanced=True) == actual,
        "PSD transfer without cell data",
    )
    print("Three balanced laws, marginal quadratic lower", bound, "sharp", actual)
    X = ((3, 0, 0), (0, 3, 0), (0, 0, 2), (0, 0, 2))
    check(envelope(X) == inner(X, X), "sharp quadratic bound")
    print("Single 4-by-3 table constant 6/5 attained")
    check(maximum_energy([F(1, 4)] * 4, [F(1, 3)] * 3) == F(5, 24), "balanced energy")
    check(projection_cut(*args, exact=True) == actual, "forest maximum")
    check(projection_cut(*args, optimize=True) == actual, "optimal marginal parameter")
    for t in (F(1, 8), F(1, 2), F(1), F(3), F(17, 6)):
        a = 1 + 2 * t
        b = 1 + t
        y = ((a, 0, 0), (0, a, 0), (0, 0, b), (0, 0, b))
        check(envelope(y, t) == inner(y, y), "one-parameter equality")
    print("Parameter family and exact small-grid oracle agree on the sharp tests")
    bins = [[12 * p**e for e in range(5, 11)] for p in (5, 7, 11)]
    check(
        all(m >= 10001 for r in bins for m in r)
        and all(
            gcd(m, n) == 12 for v, w in combinations(bins, 2) for m in v for n in w
        ),
        "gcd class",
    )
    print(
        "Sample old groups have cross-gcd 12. No balance assumption on their real labels."
    )
    print("PASS contact lemma and balanced sharpness checks")


if __name__ == "__main__":
    demo()
