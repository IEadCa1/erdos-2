"""Weights on the opposite parity with b positions per side.

Check the whole inequality on actual joint laws of residues modulo 2b.
If the weights fail, return an explicit violating tuple. See BRANCHES.md.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations, product
from random import Random

from anchor import majority, rank
from triple_tree import ensure


def evaluate(b, weights, word):
    """Compute the two rows of real agreements, then the proposed form."""
    a = weights
    n = len(a)
    ensure(b >= 2 and len(word) == n + 1, "dimensions")
    x = [(w - word[0]) % 2 for w in word[1:]]
    miss = [int(not q and (w - word[0]) % (2 * b) != 0) for w, q in zip(word[1:], x)]
    score = sum((b - 1) * h * q for h, q in zip(a, x))
    for i, j in combinations(range(n), 2):
        u = word[i + 1] - word[j + 1]
        pair = (
            b * (int(u % (2 * b) == 0) - (1 - x[i]) * (1 - x[j])) - x[i] * x[j] + b * (miss[i] + miss[j])
        )
        score += (a[i] + a[j]) * pair
    return score


def fixed_size(b, prefix, k):
    """Least cost on exactly k opposite leaves. Insert one unused block."""
    n = len(prefix) - 1
    width = min(k, b)
    # At layer r, state (s,flag) has used s active entries in r
    # nonempty bins. The flag records whether the blank block was used.
    layers = [{(0, False): (0, None, 0)}]
    best = None
    for r in range(width + 1):
        here = layers[r]
        for s in range(k + 1):
            first = here.get((s, False))
            if first is not None:
                old = here.get((s, True))
                if old is None or old[0] > first[0]:
                    here[s, True] = (first[0], (s, False), 0)
        if (k, True) in here:
            v = here[k, True][0]
            if best is None or v < best[0]:
                best = (v, r)
        if r == width:
            break
        nxt = {}
        for (s, f), (x, _, _) in here.items():
            offset = s + (n - k if f else 0)
            for size in range(1, k - s + 1):
                price = x + (b * size - k) * (prefix[offset + size] - prefix[offset])
                key = (s + size, f)
                if key not in nxt or nxt[key][0] > price:
                    nxt[key] = (price, (s, f), size)
        layers.append(nxt)
    val, r = best
    at = (k, True)
    labels = []
    while at != (0, False):
        _, prev, t = layers[r][at]
        if t:
            labels.extend([2 * r - 1] * t)
            r -= 1
        else:
            labels.extend([0] * (n - k))
        at = prev
    ensure(len(labels) == n and r == 0, "traceback")
    return val, labels[::-1]


def minimum(b, weights):
    """Return zero with a valid certificate, or a negative value and a tuple.

    On nonnegative weights the minimum is exact. If one weight is negative
    it is enough to return any violation.
    """
    ensure(type(b) is int and b >= 2 and weights, "test domain")
    n = len(weights)
    if min(weights) < 0:
        word = [0] * (n + 1)
        word[1 + weights.index(min(weights))] = 1
        return evaluate(b, weights, word), word
    order = sorted(range(n), key=weights.__getitem__)
    prefix = [0]
    for i in order:
        prefix.append(prefix[-1] + weights[i])
    ans = 0
    out = [0] * (n + 1)
    for k in range(1, n + 1):
        score, w = fixed_size(b, prefix, k)
        if score < ans:
            ans = score
            for i, x in zip(order, w):
                out[i + 1] = x
    ensure(evaluate(b, weights, out) == ans, "matching assignment")
    return ans, out


def shape_test(b, a, sizes):
    """The minimum when the specified counts on the opposite side are fixed."""
    n = len(a)
    k = sum(sizes)
    ensure(len(sizes) == b and k <= n and min(sizes) >= 0, "occupancy")
    z = [b * r - k for r in sizes for _ in range(r)] + [0] * (n - k)
    return sum(v * w for v, w in zip(sorted(a), sorted(z, reverse=True)))


def samples(n, b, typ):
    """Generate tight words showing rank at small arities. Root is index zero."""

    def install(bags):
        w = [0] * (n + 1)
        for j, group in enumerate(bags):
            for i in group:
                w[i] = 2 * j + 1
        return w

    yield [0] * (n + 1)
    for i in range(1, n + 1):
        w = [0] * (n + 1)
        w[i] = 2
        yield w

    def pairs(X):
        if len(X) == 0:
            yield []
            return
        for j in range(1, len(X)):
            for tail in pairs(X[1:j] + X[j + 1 :]):
                yield [(X[0], X[j])] + tail

    for q in combinations(range(1, n + 1), b):
        yield install([(v,) for v in q])
    for q in combinations(range(1, n + 1), 2 * b):
        for groups in pairs(q):
            yield install(groups)
    if typ == 0:
        yield install([(1,)])
        for i in range(2, n + 1):
            for others in combinations([j for j in range(2, n + 1) if i != j], b - 1):
                yield install([(1, i)] + [(v,) for v in others])
    if typ == 1:
        for rest in combinations(range(2, n + 1), 2 * b - 2):
            yield install([(1,)] + list(zip(rest[::2], rest[1::2])))
    if typ == 2:
        for i in range(3, n + 1):
            for others in combinations([j for j in range(3, n + 1) if i != j], b - 2):
                yield install([(1, i), (2,)] + [(v,) for v in others])
        for rest in combinations(range(3, n + 1), 2 * b - 3):
            a = (1,) + rest
            yield install([(2,)] + list(zip(a[::2], a[1::2])))


def rows(b, n, typ, a):
    for w in samples(n, b, typ):
        ensure(evaluate(b, a, w) == 0, "tight form")
        yield [1] + [
            int((w[i] - w[j]) % d == 0) for d in (2, 2 * b) for i, j in combinations(range(n + 1), 2)
        ]


def tests():
    rng = Random(402)
    total = 0
    for b in range(2, 6):
        for n in (3, 4, 5):
            for _ in range(5):
                a = [rng.randrange(11) for _ in range(n)]
                v, w = minimum(b, a)
                # Enumerate every odd placement with the unused words at zero.
                brute = min(
                    evaluate(b, a, (0,) + u) for u in product([0] + list(range(1, 2 * b, 2)), repeat=n)
                )
                ensure(v == brute and v == evaluate(b, a, w), "enumeration")
                total += 1
    for _ in range(120):
        a = [rng.randrange(26) for _ in range(rng.randrange(3, 14))]
        ensure(majority(a) == (minimum(2, a)[0] == 0), "binary reduction")
    for b in (3, 4):
        n = 2 * b + 1
        for typ, a in enumerate(
            ([0] + [1] * (n - 1), [2] + [1] * (n - 1), [1, 2 * b - 1] + [b] * (n - 2))
        ):
            ensure(minimum(b, a)[0] == 0, "facet inequality")
            ensure(rank(rows(b, n, typ, a)) == n * (n + 1), "facet span")
    a = [27] * 3 + [47] * 8 + [82]
    for k in range(13):
        q, r = divmod(k, 6)
        ensure(shape_test(6, a, [q + 1] * r + [q] * (6 - r)) >= 0, "adjacent sizes")
    ensure(shape_test(6, a, [1, 2, 2, 2, 2, 3]) == -6, "nonadjacent occupancy")
    score, w = minimum(6, a)
    ensure(score <= -6, "negative weight example")
    print("Exact enumerations", total, "binary comparisons", 120, "facet ranks", 6)
    print("Sample fails at", score, "on", w)
    print("PASS weighted branch inequalities and reconstruction")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--children", type=int, default=2)
    p.add_argument("--weights", type=F, nargs="+")
    opts = p.parse_args()
    if opts.weights is None:
        tests()
    else:
        val, word = minimum(opts.children, opts.weights)
        if val < 0:
            print("Invalid inequality, value", val, "on residues", word)
        else:
            print("PASS valid inequality with minimum zero")
