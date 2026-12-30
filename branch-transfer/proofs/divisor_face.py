"""Expose all facets through one face of the full divisor lattice.

All nontrivial divisor rows are allowed. The base defaults to two and
the full modulus is base times b.  Vertices of the normal slice are indexed by lists of orders
whose successive least common multiples grow strictly up to b.
"""

from itertools import combinations
from math import gcd, lcm, isqrt
from random import Random
from fractions import Fraction as F
from functools import lru_cache
from argparse import ArgumentParser
from collections import defaultdict
import json

from triple_tree import ensure


@lru_cache(None)
def divisors(n):
    low = [x for x in range(1, isqrt(n) + 1) if n % x == 0]
    return tuple(low + [n // x for x in low[::-1] if x * x != n])


@lru_cache(None)
def phi(n):
    return n - sum(phi(t) for t in divisors(n)[:-1])


def f(b, s):
    return F(1) if s == b else F(s - 1, s)


def valid(b, p):
    return (
        set(p) <= set(divisors(b)[1:])
        and min(p.values(), default=0) >= 0
        and sum(p.values()) == 1
        and all(sum(p.get(d, 0) for d in divisors(s)) <= f(b, s) for s in divisors(b))
    )


def vertex(b, orders):
    y = {}
    s = 1
    for h in orders:
        ensure(h > 1 and b % h == 0, "order must divide b")
        a = lcm(s, h)
        ensure(a > s, "no redundant step")
        y[h] = f(b, a) - f(b, s)
        s = a
    ensure(s == b and valid(b, y), "complete greedy vertex")
    return y


def count(b):
    """Count the order lists by dynamic programming on divisors."""
    ways = {1: 1}
    for u in divisors(b)[:-1]:
        for h in divisors(b)[1:]:
            v = lcm(u, h)
            if v > u:
                ways[v] = ways.get(v, 0) + ways[u]
    return ways[b]


def paths(b, s=1):
    if s == b:
        yield ()
    else:
        for h in divisors(b)[1:]:
            t = lcm(s, h)
            if t > s:
                for order in paths(b, t):
                    yield (h,) + order


def invert(b, p):
    """Linear inverse, including for a unit vector not satisfying all cuts."""
    q = {h: F(p.get(h, 0), phi(h)) for h in divisors(b)[1:]}
    beta = {}
    for d in divisors(b)[1:-1]:
        beta[d] = (q[b] - q[b // d] - sum(j * beta[j] for j in divisors(d)[1:-1])) / d
    beta[b] = q[b] - sum(beta.values())
    ensure(sum((d - 1) * v for d, v in beta.items()) == sum(p.values()), "degree")
    for h, u in q.items():
        ensure(
            sum(x * (1 - d * int((b // h) % d == 0)) for d, x in beta.items()) == u,
            "edge inverse",
        )
    return beta


def greedy(b, uniform):
    """Minimize sum beta_d U_d, with U_d supplied by the caller."""

    def cost(h):
        return sum(v * uniform[d] for d, v in invert(b, {h: 1}).items())

    s = 1
    used = []
    for h in sorted(divisors(b)[1:], key=cost):
        if s % h:
            s = lcm(s, h)
            used.append(h)
    y = vertex(b, used)
    return sum(x * cost(h) for h, x in y.items()), tuple(used)


def coefficients(b, n, orders, flipped=(), base=2):
    """Return the affine form on the actual, unscaled agreement entries."""
    ensure(n >= 3 and b >= 3 and base >= 2 and (not flipped or base == 2), "domain")
    beta = invert(b, vertex(b, orders))
    T = F(0)
    out = defaultdict(F)
    pairs = list(combinations(range(n + 1), 2))
    for d, u in beta.items():
        a = [F(0)] + [
            u + F((i == 2) - (i == 1), b) * int(d == b) for i in range(1, n + 1)
        ]
        total = sum(a)
        T += F((d - 1) * (n + 1), 2) * total
        for i, j in pairs:
            if i == 0:
                m = (n - 2) * a[j] + total
                out[i, j, 2] += F(d + 1, 2) * m - (d - 1) * a[j]
                out[i, j, 2 * d] -= d * m
            else:
                out[i, j, 2] -= F(d + 1, 2) * (a[i] + a[j])
                out[i, j, 2 * d] += d * (a[i] + a[j])
    if flipped:
        # At b odd, adding b to selected labels toggles parity
        # while preserving every odd-divisor agreement.
        ensure(b % 2 and set(flipped) <= set(range(n + 1)), "flip requires an odd half")
        for i, j in pairs:
            if (i in flipped) != (j in flipped):
                T += out[i, j, 2]
                out[i, j, 2] *= -1
                for d in divisors(b)[1:]:
                    x = out[i, j, 2 * d]
                    out[i, j, d] += x
                    out[i, j, 2 * d] = -x
    # Renaming the two-branch coordinates is valid by conditional merging.
    # The additional, nonmultiple coordinates receive zero price.
    return T, {
        (i, j, d if base == 2 else base * (d // 2)): v
        for (i, j, d), v in sorted(out.items())
        if v
    }


def integral(b, n, orders, flipped=(), base=2):
    c, terms = coefficients(b, n, orders, flipped, base)
    den = lcm(c.denominator, *(z.denominator for z in terms.values()))
    d = gcd(int(c * den), *(int(z * den) for z in terms.values()))
    return {
        "words": n + 1,
        "constant": int(c * den) // d,
        "terms": [[i, j, m, int(z * den) // d] for (i, j, m), z in terms.items()],
    }


def evaluate(b, n, orders, w):
    """Independent evaluation from counts in grouped bins."""
    beta = invert(b, vertex(b, orders))
    ans = F(0)
    for d, z in beta.items():
        v = [(i - w[0]) % (2 * d) for i in w[1:]]
        k = sum(t % 2 for t in v)
        h = sum(t > 0 and not t % 2 for t in v)
        L = [
            d * v.count(t) - k + d * h
            if t % 2
            else d * (k + h - 2 + v.count(t))
            if t
            else 0
            for t in v
        ]
        ans += z * sum(L)
        if d == b:
            ans += F(L[1] - L[0], b)
    return ans


def tight(b, n, orders, seed=8124, total=6000, flipped=()):
    """Some actual equality tuples for a rank check, with random ordinary labels."""
    ensure(n >= 2 * b + 1, "word count")
    p = vertex(b, orders)
    S = 1
    scenes = [("full", 1), ("full", 2), ("pair", 1), ("single", 1)]
    for h in orders:
        S = lcm(h, S)
        if S < b:
            scenes.append(("subgroup", S))
    scenes.extend(("edge", h) for h in divisors(b)[1:] if h not in p)

    def flip(w):
        return tuple(
            (z + (b if i in flipped else 0)) % (2 * b) for i, z in enumerate(w)
        )

    yield flip([0] * (n + 1))
    for j in range(1, n + 1):
        for u in range(1, b):
            v = [0] * (n + 1)
            v[j] = 2 * u
            yield flip(v)
    rng = Random(seed)
    for r in range(total):
        scene, k = scenes[r % len(scenes)]
        ordinary = list(range(3, n + 1))
        rng.shuffle(ordinary)
        labels = list(range(1, 2 * b, 2))
        rng.shuffle(labels)
        v = [0] * (n + 1)
        if scene == "full":
            ids = list(range(1, n + 1))
            rng.shuffle(ids)
            for i, x in zip(ids, labels * k):
                v[i] = x
        elif scene == "pair":
            for i, x in zip([1, ordinary[0], 2] + ordinary[1:], labels[:1] + labels):
                v[i] = x
        elif scene == "single":
            for i, x in zip([2, 1] + ordinary, labels + labels[1:]):
                v[i] = x
        else:
            a = (labels[0] - 1) // 2
            if scene == "subgroup":
                extra = [1 + 2 * ((a + j * (b // k)) % b) for j in range(k)]
                first = 2 * a + 1
                last = next(x for x in labels if x not in extra)
                pop = labels + extra
            else:
                first = 2 * a + 1
                last = rng.choice(
                    [x for x in labels if b // gcd((x - first) // 2, b) == k]
                )
                pop = labels * 2
                pop.remove(last)
                pop.append(first)
            v[1], v[2] = first, last
            pop.remove(first)
            pop.remove(last)
            rng.shuffle(pop)
            for i, x in zip(ordinary, pop):
                v[i] = x
        yield flip(v)


def matrix_row(w, ds):
    return [1] + [int((x - y) % d == 0) for d in ds for x, y in combinations(w, 2)]


def branched_tuples(base, raw):
    """Tight tuples using at most one branch besides that of the root."""
    if base == 2:
        yield from raw
        return
    for w in raw:
        for r in divisors(base)[:-1]:
            yield tuple(base * (x // 2) + (x % 2) * r for x in w)


def basis(b, n, orders, flipped=(), seed=8124, limit=5000, base=2):
    """Select independent homogeneous agreement rows modulo the prime 31.

    One 16-bit lane per coordinate, always in 0..30. After adding up to
    30 copies of another row each lane is at most 930. Twice folding at
    five bits gives at most 31, then replace exactly 31 by zero.
    """
    ds = divisors(base * b)[1:]
    d = len(ds) * n * (n + 1) // 2
    ones = ((1 << (16 * (d + 1))) - 1) // 65535
    low = 31 * ones

    def reduce31(v):
        v = (v & low) + ((v >> 5) & low)
        v = (v & low) + ((v >> 5) & low)
        hi = (v + ones) & (ones << 5)
        return v - (hi - (hi >> 5))

    bas = {}
    words = []
    price = integral(b, n, orders, flipped, base)
    raw = tight(b, n, orders, seed=seed, total=limit, flipped=flipped)
    for w in branched_tuples(base, raw):
        ensure(
            price["constant"]
            + sum(q for i, j, t, q in price["terms"] if (w[i] - w[j]) % t == 0)
            == 0,
            "equality tuple",
        )
        z = sum(t << (16 * k) for k, t in enumerate(matrix_row(w, ds)) if t)
        while z:
            col = ((z & -z).bit_length() - 1) // 16
            c = (z >> (16 * col)) & 65535
            if col not in bas:
                bas[col] = reduce31(z * pow(c, -1, 31))
                words.append(w)
                break
            z = reduce31(z + (31 - c) * bas[col])
        if len(bas) == d:
            return words
    raise ArithmeticError(("insufficient rank", b, n, orders, len(bas), d))


def tests():
    rng = Random(9385)
    checks = 0
    for b in range(3, 21):
        ways = list(paths(b))
        ensure(len(ways) == count(b), "path count")
        vertices = [vertex(b, z) for z in ways]
        ensure(
            len({tuple(sorted(p.items())) for p in vertices}) == len(vertices),
            "different vertices",
        )
        for _ in range(8):
            data = {d: F(rng.randrange(-23, 24), 7) for d in divisors(b)[1:]}
            v, o = greedy(b, data)
            ensure(
                v
                == min(
                    sum(x * data[t] for t, x in invert(b, p).items()) for p in vertices
                ),
                "cheapest order",
            )
            w = [rng.randrange(2 * b) for _ in range(19)]
            c, u = coefficients(b, len(w) - 1, o)
            score = c + sum(y for (i, j, d), y in u.items() if (w[i] - w[j]) % d == 0)
            ensure(score == evaluate(b, len(w) - 1, o, w) >= 0, "two price evaluations")
            checks += 1
    for b in range(3, 7):
        n = 2 * b + 1
        for order in paths(b):
            rows = basis(b, n, order)
            ensure(
                len(rows) == len(divisors(2 * b)[1:]) * n * (n + 1) // 2,
                "full facet rank",
            )
    for b in (3, 5, 15, 21, 35):
        n = 2 * b + 1
        _, z = coefficients(b, n, [b], [0])
        ensure(set(d for i, j, d in z) == set(divisors(2 * b)[1:]), "all divisor rows")
    ensure(
        count(6) == 5
        and invert(6, vertex(6, [2, 3])) == {2: F(-1, 8), 3: F(-1, 6), 6: F(7, 24)},
        "pentagon",
    )
    print(
        "Price and greedy checks",
        checks,
        "full rank at each incident facet up to modulus 12",
    )
    print(
        "Facets at modulus 12, 24, 30, 60, 120",
        *(count(b) for b in [6, 12, 15, 30, 60]),
    )
    print("PASS normal cone on divisors, both even and odd agreement rows")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--half", type=int)
    p.add_argument("--leaves", type=int)
    p.add_argument("--orders", type=int, nargs="+")
    p.add_argument("--flip", type=int, nargs="+")
    p.add_argument("--count", action="store_true")
    opt = p.parse_args()
    if opt.half is None:
        tests()
    elif opt.count:
        print(count(opt.half))
    else:
        print(
            json.dumps(
                integral(
                    opt.half,
                    opt.leaves or 2 * opt.half + 1,
                    opt.orders or [opt.half],
                    opt.flip or (),
                )
            )
        )
