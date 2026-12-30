"""Verify the exact sharp constant for the superadditive relaxation.

The lower witness is on an abstract four-dimensional cone. It does not
itself give an ideal lattice counterexample. See TRIT_CONE.md.
"""

from fractions import Fraction as Q
from itertools import permutations
from random import Random

GOLD = (3, 3, 3, 2)
SINGLE = (
    (0, 0, 0, 3),
    (0, 0, 1, 2),
    (0, 1, 0, 2),
    (1, 0, 0, 2),
    (1, 0, 1, 1),
    (1, 1, 0, 1),
    (2, 0, 2, 0),
    (2, 2, 0, 0),
    (4, 2, 2, -2),
)
PAIR = (
    (3, 0, 0, 4),
    (3, 0, 2, 2),
    (3, 1, 2, 1),
    (3, 2, 0, 2),
    (3, 2, 1, 1),
    (3, 5, 6, -3),
    (3, 6, 5, -3),
    (4, 2, 2, 0),
    (4, 6, 6, -4),
)
A = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0))
B = tuple(a[:3] + (1,) for a in A)
# Each entry gives the two weighted sums of minorizing planes.
# Indices in the two lists start at zero.
TOP = (({1: 1}, {4: 3, 6: 1}),)
# G0 dominates F1+F2.
FROM_SINGLES = (
    ({2: 1}, {1: 1}),
    ({2: 1}, {6: 1}),
    ({5: 1}, {6: 1}),
    ({7: 1}, {1: 1}),
    ({7: 1}, {4: 1}),
    ({6: 1, 8: 1}, {8: 1}),
    ({8: 1}, {7: 1, 8: 1}),
    ({7: 1}, {6: 1}),
    ({8: 1}, {8: 1}),
)
# H+F0 dominates G1+G2.
FROM_PAIRS = (
    ({0: 1, 3: 1}, {1: 1}),
    ({1: 1, 3: 1}, {1: 1}),
    ({3: 1}, {1: 1, 3: 1}),
    ({3: 1}, {1: 1}),
    ({4: 1}, {1: 1}),
    ({3: 1}, {2: 1}),
    ({4: 3, 6: 1}, {1: 1}),
    ({3: 1}, {2: 3, 5: 1}),
    ({3: 3, 6: 2}, {1: 8, 2: 5, 5: 7}),
)


def check(ok):
    if not ok:
        raise ArithmeticError("invalid cone identity")


def add(*rows):
    return tuple(map(sum, zip(*rows, strict=True)))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def shift(planes, i):
    def put(z):
        v = list(z)
        v[i], v[0] = v[0], v[i]
        return tuple(v)

    return tuple(map(put, planes))


def mixture(planes, m):
    check(min(m.values()) > 0 and min(m) >= 0 and max(m) < len(planes))
    return tuple(
        sum(Q(w * planes[i][k], sum(m.values())) for i, w in m.items())
        for k in range(4)
    )


def dominate(target, left, right, proof):
    for z, (l, r) in zip(target, proof, strict=True):
        low = add(mixture(left, l), mixture(right, r))
        for v in A + B:
            check(dot(z, v) >= dot(low, v))


def planes():
    for family in SINGLE, PAIR:
        check(set(family) == {(x, z, y, k) for x, y, z, k in family})
        for f in family:
            for v in A + B:
                check(dot(f, v) >= 0)
    dominate((GOLD,), SINGLE, PAIR, TOP)
    dominate(PAIR, shift(SINGLE, 1), shift(SINGLE, 2), FROM_SINGLES)
    dominate(
        tuple(add(GOLD, f) for f in SINGLE), shift(PAIR, 1), shift(PAIR, 2), FROM_PAIRS
    )


def cost(planes, i, t):
    return min(dot(w, t) for w in shift(planes, i))


def verify(a, b):
    d = [add(b[i], a[j], a[k]) for i, j, k in ((0, 1, 2), (1, 0, 2), (2, 0, 1))]
    check(d[0] == d[1] == d[2])
    d = d[0]
    h = dot(GOLD, d)
    A0 = sum(dot(GOLD, z) for z in a)
    x = sum(cost(SINGLE, i, z) for i, z in enumerate(b))
    y = sum(cost(PAIR, i, z) for i, z in enumerate(a))
    z = p = p1 = 0
    for i, j, k in permutations(range(3)):
        u = add(a[j], b[k])
        v = add(u, b[i])
        check(add(u, a[i]) == d and add(d, b[i]) == add(v, a[i]))
        if j < k:
            z += cost(SINGLE, i, u)
            p += cost(SINGLE, i, d)
            p1 += cost(SINGLE, i, v)
    gaps = [
        A0 - y,
        z - (2 * (x + y) - 3 * h + A0),
        p - (2 * y + 4 * x - 3 * h),
        p1 - (x + z),
        6 * h - 2 * A0 - (p + x + y + 2 * p1),
    ]
    check(min(gaps) >= 0)
    check(dot(gaps, (4, 2, 1, 2, 1)) == 15 * h - 11 * (x + y))
    return x, y, h, gaps


def main():
    planes()
    x, y, h, gaps = verify(A, B)
    check((x, y, h) == (6, 9, 11) and gaps == [0] * 5)
    print("Linear pieces", len(SINGLE), len(PAIR), "comparisons on generators", 19 * 6)
    print("Singleton", x, "pair", y, "full", h, "ratio", Q(x + y, h))
    g = Random(119)
    # Apply the same algebra to many positive linear combinations. The
    # four generating coordinates need not be independent.
    for _ in range(1800):
        d = [tuple(g.randrange(10) for j in range(3)) for k in range(3)]
        v = [g.randrange(sum(t) + 1) for t in d]
        a = [(*t, s) for t, s in zip(d, v)]
        shift_v = g.randrange(-min(v), min(sum(t) - s for t, s in zip(d, v)) + 1)
        b = [(*t, s + shift_v) for t, s in zip(d, v)]
        verify(a, b)
    print("PASS 15/11 superadditive comparison, exact witness and 1800 tests")


if __name__ == "__main__":
    main()
