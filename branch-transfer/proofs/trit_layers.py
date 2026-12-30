"""Chain derivatives for a row tree and an actual three-letter digit.
Exercise the identities in TRIT_LAYERS.md on balanced integral mixtures.
"""

from fractions import Fraction as Q
from functools import lru_cache
from random import Random

COLORS = (1, 2, 4)


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def shape(radices):
    paths = [0]
    pre = [0]
    for q in radices:
        m = len(pre) - 1
        paths = [paths[i % len(paths)] | (1 << (m + i)) for i in range(len(paths) * q)]
        pre.extend(paths)
    return paths, pre


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length()
        x -= b


def vector(xs, n):
    y = [0] * n
    for x in xs:
        y[0] += 1
        for i in bits(x):
            y[i] += 1
    return tuple(y)


def add(*a):
    return tuple(map(sum, zip(*a, strict=True)))


def times(k, v):
    return tuple(k * x for x in v)


def scalar(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def tangent(f, order, n):
    result = [0] * n
    old = result[0] = f(0)
    a = 0
    for i in order:
        a |= 1 << (i - 1)
        new = f(a)
        result[i] = new - old
        old = new
    return tuple(result)


def evaluate(f, v, priority=None):
    if priority is None:
        priority = [0] * len(v)
    seq = sorted(range(1, len(v)), key=lambda i: (-priority[i], -v[i], i))
    return scalar(v, tangent(f, seq, len(v)))


def witness(x, y):
    if x == 0:
        return 0
    if x == 7:
        return y.bit_count()
    if x in COLORS:
        k = 7 ^ (4 // x)
        return int(k & y == k)
    return int(bool((7 ^ x) & y)) + int(x & y == x)


def mix(table, rng):
    cells = table.copy()
    for _ in range(3 * len(cells)):
        x = rng.randrange(len(cells))
        i = rng.randrange(2)
        choices = [
            j
            for j, t in enumerate(cells)
            if t[i] == cells[x][i]
            and (t[1 - i] & cells[x][1 - i]) not in (t[1 - i], cells[x][1 - i])
        ]
        if not choices:
            continue
        y = rng.choice(choices)
        a, b = cells[x], cells[y]
        cells[x] = (a[0] & b[0], a[1] & b[1])
        cells[y] = (a[0] | b[0], a[1] | b[1])
    return cells


def profile(radices, rng, repeat):
    paths, pre = shape(radices)
    chosen = rng.sample(paths, 3)
    # Pull back the obstruction on three terminal markers. Add
    # nonnegative containment terms and a separately modular shift.
    leaves = [p.bit_length() for p in chosen]
    base = []
    for _ in range(13):
        mask = sum({1 << rng.randrange(len(pre) - 1) for _ in range(rng.randint(1, 5))})
        base.append((mask, rng.randrange(8), rng.randrange(6)))

    @lru_cache(None)
    def f(x, y):
        z = sum(1 << i for i, v in enumerate(leaves) if x >> (v - 1) & 1)
        return (
            9 * witness(z, y)
            + sum(w for m, q, w in base if m & x == m and q & y == q)
            - 2 * x.bit_count() * (y.bit_count() + 1)
            + 7
        )

    S = [(x, y) for x in paths for y in COLORS] * repeat
    return paths * repeat, pre, S, mix(S, rng), f


def inspect(first, pre, raw, cells, f, k):
    n = len(pre)
    r = vector(first, n)
    order = sorted(range(1, n), key=lambda i: -r[i])
    M = {}
    for j in COLORS:
        M[j] = [f(0, j)] + [
            f(p, j) - f(p ^ (1 << (p.bit_length() - 1)), j) for p in pre[1:]
        ]
    base = tangent(lambda x: f(x, 0), order, n)
    top = tangent(lambda x: f(x, 7), order, n)
    cost = add(top, times(2, base), times(-1, add(*M.values())))

    def H(v):
        return scalar(cost, v)

    def normal(y, x):
        terms = [j for j in COLORS if j & y]

        def val(d):
            return d[0] + sum(d[i] for i in bits(x))

        return f(x, y) - sum(val(M[j]) for j in terms) + (len(terms) - 1) * val(base)

    def calc(y, v, layer=False):
        def val(x):
            return normal(y, x)

        answer = evaluate(val, v, r if layer else None)
        if layer:
            check(answer >= evaluate(val, v), "derivative dominates")
            if all(x <= z for x, z in zip(v, r)):
                # Scale by k.denominator before evaluating the exact shifted chain.
                a, b = k.numerator, k.denominator
                got = evaluate(val, add(times(b, r), times(a, v)))
                check(got == b * evaluate(val, r) + a * answer, "linear segment")
        return answer

    law = {y: vector((x for x, j in cells if j == y), n) for y in range(8)}
    A = {j: law[7 ^ j] for j in COLORS}
    B = {j: law[j] for j in COLORS}
    U = law[7]
    X = Y = Z = P = T = u = v = 0
    for i in COLORS:
        j, l = (z for z in COLORS if z != i)
        s = add(A[j], B[l])
        check(s == add(A[l], B[j]) and add(s, A[i], U) == r, "mixed counts")
        X += calc(i, B[i])
        Y += calc(7 ^ i, A[i])
        P += calc(i, r)
        T += calc(7 ^ i, r)
        Z += calc(i, s, True)
        for c in (j, l):
            v += Q(calc(i, B[c], True), 2)
            u += Q(calc(7 ^ i, B[c], True), 2)
    R = H(r)
    c = H(U)
    a = sum(map(H, A.values()))
    check(0 <= P <= R and 0 <= Y <= a, "modular upper bounds")
    s = T - 2 * P
    t = 3 * R + P - 2 * T
    check(s >= 0 and t >= 0 and 2 * s + t == 3 * (R - P), "color slack")
    z0 = 2 * (X + Y) - 3 * (R - c) + a
    off = sum(calc(i, B[j]) for i in COLORS for j in COLORS if i != j)
    check(Z >= z0 + off, "first comparison with all six terms")
    ordered = {
        j
        for j in COLORS
        if all(
            B[j][p] >= B[j][q] for p in range(1, n) for q in range(1, n) if r[p] > r[q]
        )
    }
    if len(ordered) >= 2:
        for i in COLORS:
            j = min(ordered - {i})
            check(calc(i, B[j]) == calc(i, B[j], True), "common ordering")
        check(
            P + off >= X + Z and 3 * (X + Y + c) <= 4 * R - (a - Y) - (R - P),
            "one exception",
        )
    check(Z >= 2 * Y + 2 * u - 3 * (R - c) + a - t / k, "second comparison")
    check(u >= v + X - s / k and P + v >= X + Z, "off diagonal")
    check(
        3 * (X + Y + c) <= 4 * R - (a - Y) - (1 - Q(3, 2) / k) * (R - P),
        "combined estimate",
    )
    old = sum(f(x, y) for x, y in raw)
    end = evaluate(lambda x: f(x, 7) + 2 * f(x, 0), r)
    amount = sum(f(x, y) for x, y in cells) - old
    check(R == end - old and amount <= X + Y + c, "normalization")
    check(11 * amount <= 15 * R and (k < Q(3, 2) or 3 * amount <= 4 * R), "conclusion")
    return ordered


def test():
    rng = Random(145)
    count = 0
    for rad, k in [
        ((3,), 2),
        ((7,), 2),
        ((2, 3), 2),
        ((2, 3, 3), 2),
        ((3, 5), 4),
        ((2, 2), 1),
        ((2, 2, 2), 1),
    ]:
        for _ in range(20):
            inspect(*profile(rad, rng, rng.randrange(1, 5)), Q(k))
            count += 1
    print("Chain identities", count, "balanced mixtures")
    paths, pre, raw, _, f = profile((2, 2), rng, 1)
    cells = raw.copy()
    for p, k in ((paths[0], 2), (paths[2], 4)):
        cells.remove((p, 1))
        cells.remove((p, k))
        cells.extend([(p, 0), (p, k | 1)])
    ordered = inspect(paths, pre, raw, cells, f, Q(1))
    check(ordered == {2, 4}, "one unordered singleton")
    print("One exception at modulus 4, colors respecting the order", sorted(ordered))
    # The two-by-two tree has a genuine switch at one in this direction.
    r = (4, 2, 2, 1, 1, 1, 1)
    v = (1, 0, 1, 0, 1, 0, 0)

    def gate(x):
        return int(x & 9 == 9)

    m = evaluate(gate, v, r)
    check(
        m == 1 and evaluate(gate, r) == 1 and evaluate(gate, add(r, v)) == 2,
        "binary interval",
    )
    check(evaluate(gate, add(times(2, r), times(3, v))) == 4 < 2 + 3 * m, "crossing")
    print("Binary derivative 1, switch at 1")
    print("PASS exact shifted estimates and layer ordering")


if __name__ == "__main__":
    test()
