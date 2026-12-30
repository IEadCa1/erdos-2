"""Finite checks for suffix interpolation, crossed contacts and relaxed links."""

from fractions import Fraction as F
from itertools import product
from random import Random


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def interpolate(u, b, r):
    return (u * b + (1 - u - b) * r) / (1 - b)


def suffix():
    n = edges = 0
    for q in range(2, 10):
        m = F(1, q)
        a = 4 * q
        for x, y in product(range(3), repeat=2):
            b = F(x + y, a)
            for k in range(a - x - y + 1):
                u = F(k, a)
                d = [interpolate(u, b, F(2 * z, a)) for z in (x, y)]
                check(sum(d) == 2 * b and min(d) >= 0, "conditional mean")
                for z, v in zip((x, y), d):
                    check(
                        u + v <= 1 and v <= m * (1 - u) + (1 - m) * b,
                        "two upper bounds",
                    )
                    check(k or z or v == 0, "pointwise support")
                    n += 1
                for j, z in enumerate((k, x, y)):
                    if not z:
                        continue
                    t = k - int(j == 0)
                    r = x - int(j == 1)
                    s = y - int(j == 2)
                    g = F(t, a)
                    for val, source in zip(d, (r, s)):
                        alt = interpolate(g, F(r + s, a), F(2 * source, a))
                        check(alt <= val + m * (u - g), "edge price")
                        edges += 1
    print("Conditional suffix tests", n, "deletion comparisons", edges)


def trits(x):
    return (x % 3 == 0) + (x % 9 == 0)


def zeroes(x, d):
    return d if not x else (x & -x).bit_length() - 1


def inspect(cols, first, h, threshold):
    # A column reads the indicated prefix lengths and has two nonnegative
    # entries. Test a threshold reward and a product with increasing differences.
    m, n = 1 << h, 9

    def cost(words):
        a = b = 0
        for *_, u, v in words:
            a += u
            b += v
        return max(0, a - threshold) ** 2 + 2 * a * b + max(0, b - 4)

    def hit(row, x, y, mode):
        l, i, k, j, _, _ = row
        yes = l <= zeroes(x, h) if mode else x % (1 << l) == i
        return yes and (k <= trits(y) if mode == 2 else y % (3**k) == j)

    def total(x, y, mode):
        return cost(u for u in cols if hit(u, x, y, mode))

    def box(y):
        # Nested second coordinate, real binary labels in the insertion densities.
        rows = [u for u in cols if u[2] <= trits(y)]
        start = [u for u in rows if not u[0]]
        old = cost(start)
        out = [0] * m
        for u in rows:
            if not u[0]:
                continue
            start.append(u)
            change = cost(start) - old
            old += change
            for x in range(m):
                if x % (1 << u[0]) == u[1]:
                    out[x] += change
        return out

    U = [
        cost(row for row in cols if not row[2] and x % (1 << row[0]) == row[1])
        for x in range(m)
    ]
    W = [
        cost(row for row in cols if not row[2] and row[0] <= zeroes(x, h))
        for x in range(m)
    ]
    A = [[total(x, y, 0) for y in range(n)] for x in range(m)]
    B = [[total(x, y, 1) for y in range(n)] for x in range(m)]
    real = sum(map(sum, A))
    loss = sum(total(x, y, 2) for x in range(m) for y in range(n)) - real
    lx = sum(map(sum, B)) - real
    s0 = m * (sum(total(1, y, 2) for y in range(n)) - sum(B[1]))
    defect = sum(W) - sum(U)
    check(min(s0, lx, defect) >= 0 and s0 + 2 * lx <= 2 * loss, "two-order budget")
    boxes = [box(y) for y in range(n)]
    Y = [sum(row[x] for row in boxes) - n * boxes[1][x] for x in range(m)]
    check(min(Y) >= 0, "positive marked law")
    if first is not None:
        check(
            all(a <= b for a, b in zip(Y, first[0])) and 2 * loss <= 3 * first[1],
            "common columns or cutoff",
        )
    tests = improved = 0
    for modulus in (3, 9):
        for color in range(modulus):
            select = list(range(color, n, modulus))
            z = sum(B[1][y] - W[1] for y in select) * m
            M = sum(B[x][y] - W[x] for y in select for x in range(m))
            for width in (2, 4):
                for s in range(width):
                    payment = width * sum(
                        A[x][y] - U[x] for y in select for x in range(s, m, width)
                    )
                    error = width * max(0, 3 - len(select)) * defect
                    opposite = width * sum(Y[x] for x in range(m) if x % width != s)
                    base = width * M - (width - 1) * z - opposite - error
                    check(
                        payment >= z
                        and payment >= base - width * lx - (width - 1) * s0,
                        "crossed contact",
                    )
                    corrected = base - 2 * (width - 1) * loss
                    check(payment >= corrected, "total loss payment")
                    improved += corrected > z
                    tests += 1
    return Y, loss, tests, improved


def crossed():
    rng = Random(234613)
    count = improvements = 0
    for _ in range(224):
        h = rng.choice([2, 3])
        threshold = rng.randrange(1, 12)
        rows = []
        for _ in range(rng.randrange(3, 20)):
            l, k = rng.randint(0, h), rng.randrange(3)
            rows.append(
                (
                    l,
                    rng.randrange(1 << l),
                    k,
                    rng.randrange(3**k),
                    rng.randrange(4),
                    rng.randrange(3),
                )
            )
        rows.sort(key=lambda z: z[0])
        a = inspect(rows, None, h, threshold)
        b = inspect([x for x in rows if x[2] <= 1], a, h, threshold)
        count += a[-2] + b[-2]
        improvements += a[-1] + b[-1]
    print(
        "Parity and mod-four contacts",
        count,
        "strict gains over binary-free amount",
        improvements,
    )
    check(improvements > 0, "need a strict example")


def dot3(u, v):
    return (3 * sum(a * b for a, b in zip(u, v)) - sum(u) * sum(v)) / 2


def links():
    grid = [
        tuple(F(x, 3) for x in q) for q in product(range(4), repeat=3) if sum(q) <= 3
    ]
    tests = negative = 0
    for x, y, r in product(grid, grid, (F(), F(1, 5), F(1, 2), F(4, 5), F(1))):
        signed = [u - r * v for u, v in zip(x, y)]
        delta = sum(max(0, -t) for t in signed)
        a, b = 1 - sum(x), 1 - sum(y)
        ceiling = (1 - r) ** 2 + (2 * r - r * r) * b - (1 - r) * a
        check(dot3(signed, signed) <= ceiling + 4 * delta, "signed norm bound")
        negative += delta > 0
        for k in grid:
            check(
                sum(signed) + 2 * dot3(signed, k) + 3 * delta >= 0,
                "signed overlap bound",
            )
            tests += 1
    print("Color link tests", tests, "signed rows with negative mass", negative)


if __name__ == "__main__":
    suffix()
    crossed()
    links()
    print("PASS conditional interpolation, crossed residues and signed excesses")
