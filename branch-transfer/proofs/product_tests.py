"""Small exact tests for simultaneous retention of actual prime coordinates."""

from itertools import product
from random import Random
from fractions import Fraction as F
from math import prod


def check(b):
    if not b:
        raise ArithmeticError("product comparison")


def all_subsets(group):
    return [frozenset(j for j in range(len(group)) if s >> j & 1) for s in range(1 << len(group))]


def mean(xs):
    vals = list(xs)
    return sum(vals, F(0)) / len(vals)


def conditional(cells, points, prefix):
    return mean(points[x] for x in cells if match(x, prefix))


def match(x, row):
    return all(x[i] % modulus == label for i, (modulus, label) in enumerate(row))


def model(primes, depths, rng):
    sizes = [p**k for p, k in zip(primes, depths)]
    cells = list(product(*(range(n) for n in sizes)))
    axes = all_subsets(primes)
    unit = tuple((1, 0) for _ in sizes)
    options = [[(p**e, r) for e in range(k + 1) for r in range(p**e)] for p, k in zip(primes, depths)]
    markers = [x for x in product(*options) if x != unit]

    def support(z):
        return frozenset(i for i, (p, r) in enumerate(z) if p > 1)

    def one():
        data = [(rng.choice(markers), rng.randrange(1, 6)) for _ in range(14)]
        threshold = rng.randrange(5, 18)

        def cost(t):
            return F(t * t + 9 * max(0, t - threshold), 210)

        # Each choice of H deletes all columns touching H.
        true = {}
        total = {}
        upper = {}
        for h in axes:
            cols = [(s, m) for s, m in data if not h & support(s)]
            true[h] = {x: cost(sum(m for s, m in cols if match(x, s))) for x in cells}
            total[h] = mean(
                cost(sum(m for s, m in cols if all(x[j] % a == 0 for j, (a, _) in enumerate(s))))
                for x in cells
            )
            for b in axes[-1] - h:
                # Rearrange every other axis. Price b in increasing depth,
                # retaining the true digit label and averaging the others.
                agg = [F(0)] * sizes[b]
                for x in cells:
                    if x[b]:
                        continue
                    active = [
                        (a[b], m)
                        for a, m in cols
                        if all(i == b or x[i] % q == 0 for i, (q, l) in enumerate(a))
                    ]
                    z = 0
                    for (q, l), m in sorted(active):
                        v = cost(z + m) - cost(z)
                        z += m
                        for e in range(l, sizes[b], q):
                            agg[e] += v
                vals = [v * F(sizes[b], len(cells)) for v in agg]
                check(mean(vals) == total[h])
                for e, v in enumerate(vals):
                    check(v >= mean(true[h][x] for x in cells if x[b] == e))
                upper[h, b] = vals
        actual = true[frozenset()]
        delta = total[frozenset()] - mean(actual.values())

        def pi(h):
            return prod((F(primes[i] - 1, primes[i]) for i in h), start=F(1))

        for h in axes:
            check(0 <= pi(h) * (total[h] - mean(true[h].values())) <= delta)
        terms = {}
        for z in markers:
            r = support(z)
            d = prod(a for a, l in z)

            def at(h, b):
                q, l = z[b]
                return mean(upper[h, b][l::q])

            A = (1 - len(r)) * total[r] + sum(at(r - {b}, b) for b in r)
            e = sum(z[b][0] / pi(r - {b}) for b in r)
            B = d * ((1 - len(r)) * total[frozenset()] + sum(at(frozenset(), b) / z[b][0] for b in r))
            v = conditional(cells, actual, z)
            check(A >= 0 and v >= A - e * delta and v >= B - d * delta)
            terms[z] = (A, e, B, d)
        return actual, total[frozenset()], terms

    comps = [one(), one()]
    old = [rng.choice(markers) for _ in range(10)]
    fields = [F(rng.randrange(1, 8), 15) for z in old]
    fractions = [F(rng.randrange(5), 4) for z in old]
    q = [v / prod(m for m, l in z) for z, v in zip(old, fields)]
    disjoint = [[rng.choice([0, 1]) for z in old] for _ in comps]
    price = []
    obj = F(0)
    for ix, (actual, cost, terms) in enumerate(comps):
        p = [v * flag for v, flag in zip(q, disjoint[ix])]
        raw = err = F(0)
        for z, w, h in zip(old, p, fractions):
            a, e, b, d = terms[z]
            raw += w * d
            err += w * (e * h + d * (1 - h))
        budget = max(F(1), raw, err)
        p = [w / budget for w in p]
        price.append(p)
        for z, w, h in zip(old, p, fractions):
            a, e, b, d = terms[z]
            obj += w * (h * a + (1 - h) * b)
    tails = []
    for x in cells:
        U = [cost * int(match(x, z)) for z, cost in zip(old, fields)]
        X = [v * F(rng.randrange(5), 4) for v in U]
        X = [v / max(1, sum(X)) for v in X]
        before = after = F(0)
        for ix, (actual, m, terms) in enumerate(comps):
            xdel = sum(v * b for v, b in zip(X, disjoint[ix]))
            charge = sum(w * terms[z][3] * int(match(x, z)) for w, z in zip(price[ix], old))
            check(charge <= 1)
            before += (1 - xdel) * actual[x]
            after += (1 - charge) * actual[x]
        tail = max(F(0), 1 - sum(X) - before)
        check(isinstance(after, F) and 1 <= sum(U) + after + tail)
        tails.append(tail)
    check(sum(q) + sum(c[1] for c in comps) + mean(tails) - 1 >= obj)
    return len(cells), len(axes) * len(comps), len(markers) * len(comps)


def example():
    # One family uses x and a fifth coordinate, the other uses y and the
    # same auxiliary coordinate at a different residue.
    grid = list(product(range(4), range(3)))
    old = [((4, x), (1, 0)) for x in range(4)] + [((1, 0), (3, y)) for y in range(3)]
    cost = F(9, 11)
    raw = [mean(F(int(match(a, z)), 5) for a in grid) for z in old]
    first = sum(raw[:4]) * cost
    second = sum(raw[4:]) * cost
    excess = sum(raw) + cost - 1
    check(first == second == F(9, 55) and excess == F(12, 55))
    check(max(first, second) <= excess < first + second)
    print(
        "4 by 3 example. Single charges", first, second, "joint charge", first + second, "excess", excess
    )


if __name__ == "__main__":
    example()
    seed = Random(12751)
    cases = [model((2, 3), (2, 1), seed) for _ in range(90)]
    cases.extend(model((2, 3, 5), (1, 1, 1), seed) for _ in range(45))
    print("Models", len(cases), "cells, forced-miss checks, tested cylinders", *map(sum, zip(*cases)))
    print("PASS simultaneous tests on retained coordinates")
