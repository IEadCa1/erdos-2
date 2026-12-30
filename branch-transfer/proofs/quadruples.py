"""The complete four-word mod-four projection, checked by integer rays.

Used to derive and to recheck the seven orbits in TRIPLES.md. The output
contains 316 irredundant linear tests for 12 pair correlations. No external
polyhedral package or search solver is required.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd, lcm
from triple_tree import violation, ensure

EDGES = tuple(combinations(range(4), 2))

# Constant, six parity coefficients, six second-digit coefficients.
# On second digits a disagreement of the parents contributes zero.
OLD = (
    (1, 1, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0),
    (1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 0),
    (1, 1, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0),
)
NEW = (
    (4, 1, 0, -1, -1, 0, 1, -2, 2, 0, 0, 2, 2),
    (4, -1, 1, 1, 0, 0, 1, 2, -2, 2, -2, 2, 0),
    (6, -1, -1, 0, 0, 1, 1, -2, -2, -4, 2, 4, 4),
    (4, 1, -1, 1, -1, 1, -1, -2, -2, -2, 2, 2, 2),
)


def dot(x, y):
    return sum(v * w for v, w in zip(x, y))


def points():
    result = set()
    for x in product(range(4), repeat=4):
        same = tuple(x[i] ^ x[j] for i, j in EDGES)
        u = tuple(-1 if z & 1 else 1 for z in same)
        v = tuple(0 if z & 1 else -1 if z & 2 else 1 for z in same)
        result.add((1,) + u + v)
    return sorted(result)


def primitive(row):
    q = lcm(*(x.denominator for x in row))
    a = [int(q * x) for x in row]
    g = gcd(*a)
    ensure(g > 0, "zero vector")
    return tuple(v // g for v in a)


def basis(points):
    # Find 13 independent evaluations. The returned dual vectors pair
    # diagonally with the selected evaluations.
    n = len(points[0])
    rows = [tuple(F(int(i == j)) for j in range(n)) for i in range(n)]
    pivots = []
    omitted = []
    for point in points:
        count = len(pivots)
        k = next((j for j in range(count, n) if dot(point, rows[j])), None)
        if k is None:
            omitted.append(point)
            continue
        rows[k], rows[count] = rows[count], rows[k]
        p = dot(point, rows[count])
        rows[count] = tuple(v / p for v in rows[count])
        for i in range(n):
            if i != count:
                h = dot(point, rows[i])
                rows[i] = tuple(v - h * w for v, w in zip(rows[i], rows[count]))
        pivots.append(point)
    ensure(
        len(pivots) == n
        and all(dot(v, w) == int(i == j) for i, v in enumerate(pivots) for j, w in enumerate(rows)),
        "initial simplex",
    )
    return pivots, omitted, [primitive(r) for r in rows]


def bits(mask):
    while mask:
        a = mask & -mask
        yield a.bit_length() - 1
        mask -= a


def rays(vertices):
    # The cone is pointed from the first 13 inequalities. Intersect one
    # half-space at a time. Each new extreme ray comes from a crossing edge.
    init, other, old = basis(vertices)
    used = len(init)
    tight = [((1 << used) - 1) ^ (1 << i) for i in range(used)]
    highest = len(old)
    for point in other:
        val = [dot(r, point) for r in old]
        up = [i for i, x in enumerate(val) if x > 0]
        down = [i for i, x in enumerate(val) if x < 0]
        eq = [i for i, x in enumerate(val) if not x]
        # For each earlier equality, which old rays lie on that face?
        where = [0] * used
        for i, s in enumerate(tight):
            for b in bits(s):
                where[b] |= 1 << i
        out = [old[i] for i in up + eq]
        masks = [tight[i] for i in up] + [tight[i] | (1 << used) for i in eq]
        all_ids = (1 << len(old)) - 1
        for i in up:
            for j in down:
                shared = tight[i] & tight[j]
                if shared.bit_count() < len(point) - 2:
                    continue
                live = all_ids
                for t in bits(shared):
                    live &= where[t]
                if live != (1 << i) | (1 << j):
                    continue
                ray = primitive(tuple(val[i] * y - val[j] * x for x, y in zip(old[i], old[j])))
                out.append(ray)
                masks.append(shared | (1 << used))
        used += 1
        ensure(len(out) == len(set(out)), "duplicate ray")
        highest = max(highest, len(out))
        old, tight = out, masks
    ensure(all(dot(v, r) >= 0 for v in vertices for r in old), "facet sign")
    return set(old), highest


def orbit(row):
    out = set()
    for order in permutations(range(4)):
        loc = [EDGES.index(tuple(sorted((order[i], order[j])))) for i, j in EDGES]
        for half in product((-1, 1), repeat=3):
            sign = (1,) + half
            first = tuple(row[1 + u] for u in loc)
            second = tuple(row[7 + u] * sign[i] * sign[j] for u, (i, j) in zip(loc, EDGES))
            out.add((row[0],) + first + second)
    return out


@lru_cache(None)
def four_cuts():
    # The price checker relies only on validity at all deterministic
    # vertices. The polar enumeration separately proves completeness.
    patterns = tuple(sorted(set.union(*(orbit(row) for row in NEW))))
    ensure(
        len(patterns) == 272 and all(dot(r, v) >= 0 for r in patterns for v in points()),
        "four-word inequality",
    )
    return patterns


def example():
    a = (0, 0, 1, 1, 0, 0)
    b = tuple(F(x, 2) for x in (1, -1, 0, 0, -1, -1))
    for triple in combinations(range(4), 3):
        indices = [EDGES.index(pair) for pair in combinations(triple, 2)]
        h = tuple(F(1 + a[i], 2) for i in indices)
        k = tuple(F(x + b[i], 2) for x, i in zip(h, indices))
        ensure(violation((2, 2), (h, k)) is None, "old triples")
    # Check positive semidefiniteness by all principal minors of both
    # matrices, including the diagonal of ones.
    for row in (a, b):

        def entry(i, j):
            return 1 if i == j else row[EDGES.index(tuple(sorted((i, j))))]

        def det(I, J):
            if not I:
                return F(1)
            return sum(
                (-1) ** k * entry(I[0], j) * det(I[1:], J[:k] + J[k + 1 :]) for k, j in enumerate(J)
            )

        for size in range(1, 5):
            ensure(all(det(I, I) >= 0 for I in combinations(range(4), size)), "principal minors")
    val = dot(NEW[0], (1,) + a + b)
    ensure(val == -2, "separation")
    return val


if __name__ == "__main__":
    vertices = points()
    all_rows, maximal = rays(vertices)
    # Flipping a first digit is not a symmetry. The first triangle orbit
    # therefore has four possible signs imposed explicitly.
    base = set()
    for x, y in product((-1, 1), repeat=2):
        base |= orbit((1, x, y, 0, x * y, 0, 0, 0, 0, 0, 0, 0, 0))
    families = [base] + [orbit(row) for row in OLD[1:] + NEW]
    counts = [len(x) for x in families]
    print("Deterministic vectors", len(vertices), "maximum intermediate ray count", maximal)
    print("Old and new families", counts, "total", len(all_rows))
    ensure(
        len(vertices) == 36 and len(all_rows) == sum(counts) == 316 and all_rows == set.union(*families),
        "family enumeration",
    )
    print("All triple and matrix tests pass in the example, four-word value", example())
    print("PASS exact enumeration and strict four-word separation")
