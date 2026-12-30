"""Finite tests for the sharp reverse-order loss inequality.

All enumerations here are integer counts on complete products. The products
are separate from the large comparisons for the covering constant.
"""

from fractions import Fraction as F
from itertools import product
from random import Random


def require(condition, message):
    if not condition:
        raise ValueError(message)


def coefficient(b, weights):
    return max(sum(weights[j + 1 :]) + F(b, b - 1) * a for j, a in enumerate(weights))


def exact_instance(b, m, rows, depth, weights, hinge=False):
    """List columns (prefix depth, prefix, trit modulus, residue, coordinate)."""
    n = b**depth
    sizes = [b**j for j in range(depth + 1)]
    queries = list(range(m))
    rows = sorted(rows, key=lambda item: item[0])

    def cost(a):
        i, j = a
        if hinge:
            return max(i + j - 1, 0)
        return i * i + i * j + j * j + 7 * max(2 * i + 3 * j - 14, 0)

    # The four combinations of real and nested axes. Conditions on the
    # second axis include powers, zero columns, and different labels.
    def total(d, fixx, fixy, base=False):
        values = [[0, 0] for _ in range(n * m)]
        for k, r, v, y, z in rows:
            if k > d or (base and v != 1):
                continue
            for x in range(0 if fixx else r, n, sizes[k]):
                for a in range(0 if fixy else y, m, v):
                    values[x * m + a][z] += 1
        raw = list(map(cost, values))
        return [sum(raw[x * m : (x + 1) * m]) for x in range(n)]

    def assigned(d, base):
        # Order at the second axis, then place each nested insertion cost
        # back on the real prefix that caused it.
        ans = [0] * n
        for y in queries:
            previous = [0, 0]
            for k, r, v, a, z in rows:
                if k > d or (base and v != 1) or y % v:
                    continue
                v0 = cost(previous)
                previous[z] += 1
                gain = cost(previous) - v0
                for x in range(r, n, sizes[k]):
                    ans[x] += gain
        return ans

    losses = []
    u = []
    v = []
    trit = []
    ordered = []
    previous = 0
    for d in range(depth + 1):
        real = total(d, False, False)
        pre = total(d, True, False)
        both = total(d, True, True)
        first = sum(pre) - sum(real)
        u.append(first - previous)
        previous = first
        v.append(both[0] - pre[0])
        losses.append(sum(both) - sum(real))
        require(min(u) >= 0 and min(v) >= 0, "nonnegative losses")
        calc = (
            sum(u)
            + sum((n // sizes[j] - n // sizes[j + 1]) * v[j] for j in range(d))
            + n // sizes[d] * v[d]
        )
        require(losses[-1] == calc, "reverse decomposition")
        if b == 2:
            miss = total(d, False, False, True)
            new = assigned(d, False)
            deleted = assigned(d, True)
            require(sum(new) == sum(both), "ordered mass")
            require(all(t >= x for t, x in zip(deleted, miss)), "miss order")
            require(all(t >= x for t, x in zip(new, real)), "joint order")
            trit.append([a - c for a, c in zip(real, miss)])
            ordered.append([a - c for a, c in zip(new, deleted)])
            if d > 0:
                for data in (trit, ordered):
                    require(
                        all(x <= y for x, y in zip(data[-2], data[-1])),
                        "increasing trit prices",
                    )
    for w in weights:
        require(
            sum(x * t for x, t in zip(w, losses)) <= coefficient(b, w) * losses[-1],
            "overlapping truncations",
        )
    return losses, u, v, trit, ordered


def prove_samples():
    rng = Random(34127)
    amount = positive = cuts = cases = prefix_tests = tight = 0
    for b in range(2, 6):
        for d in (2, 3, 4) if b == 2 else (2, 3):
            w = list(product(range(3), repeat=d))
            for trial in range(26):
                rows = []
                for _ in range(19):
                    c = rng.randrange(d + 1)
                    a = rng.choice((1, 3, 9))
                    rows.append(
                        (c, rng.randrange(b**c), a, rng.randrange(a), rng.randrange(2))
                    )
                E, u, v, M, Y = exact_instance(b, 9, rows, d, w)
                amount += 1
                cuts += len(w)
                positive += int(E[-1] > 0)
                cases += b**d * 9
                if b == 2:
                    n = b**d
                    for e in range(d + 1):
                        for r in range(2**e):
                            # Test an extreme ray of nonnegative X. On the
                            # right X_e is uniform in the chosen prefix.
                            lhs = (n >> e) * min(M[-1][r :: 2**e])
                            rhs = sum(Y[e][r :: 2**e]) - E[e]
                            require(lhs >= rhs, "conditional price")
                            prefix_tests += 1
            for j in range(d):
                # One example per possible maximizing index.
                example = [(j, 0, 3, 0, 0), (j, 0, 3, 1, 0), (j + 1, 0, 1, 0, 0)]
                E, u, v, _, _ = exact_instance(b, 3, example, d, [], True)
                require(
                    sum(u) == 0 and sum(v) == v[j] == 1 and E[-1] > 0,
                    "one active level",
                )
                for a in w:
                    l = sum(x * y for x, y in zip(a, E))
                    r = coefficient(b, a) * E[-1]
                    require(l <= r, "coefficient")
                    if sum(a[j + 1 :]) + F(b, b - 1) * a[j] == coefficient(b, a):
                        require(l == r, "sharp constant")
                        tight += 1
    require(positive > 0 and prefix_tests > 0 and tight > 0, "test coverage")
    print("Complete products", amount, "points", cases, "positive losses", positive)
    print(
        "Weighted tests",
        cuts,
        "conditional prefix tests",
        prefix_tests,
        "cases of equality at a maximizer",
        tight,
    )


def several_axes():
    from math import prod

    # After the two incompatible demands on the last axis, each
    # correct extension adds a unit present for every last-axis value.
    for arities in ((2, 3), (2, 2, 3), (2, 3, 5), (3, 4, 5), (2, 3, 4, 5)):
        loss = 0
        for word in product(*(range(q) for q in arities)):
            n = word.count(0)
            for y in range(3):
                loss += max(n + 2 * (y == 0) - 1, 0) - max(
                    n + (y == 0) + (y == 1) - 1, 0
                )
        require(loss == prod(q - 1 for q in arities), "sharp product")
    print("Five products of truncation factors attain equality")


if __name__ == "__main__":
    prove_samples()
    several_axes()
    print("PASS reverse-order loss and sharp constant")
