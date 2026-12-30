"""Exact threshold for a signed ray at any number of leaves. See RAY.md."""

import json
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from math import prod


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def threshold(n, d, q):
    check(n >= 3 and q >= 2 and 0 <= d <= n, "number of rows, minus signs or leaves")
    r = abs(n - 2 * d) % q
    return min(F(1, q - 1), (1 - F(r * (q - r), n * (q - 1))) / (n - 1))


def flat(n, d, q):
    """At most four weighted histograms at the exact upper endpoint.

    A key is a sorted list of (plus count, minus count, number of symbols).
    Neither time nor memory depends on enumerating all the symbols.
    """
    swap = d > n - d
    if swap:
        d = n - d
    a = n - d
    h, r = divmod(a - d, q)
    l = threshold(n, d, q)
    same = (1 - (q - 1) * l) / q
    result = Counter()

    def put(hist, p):
        check(p >= 0, "histogram weight")
        if not p:
            return
        key = tuple(
            sorted((y, x, z) if swap else (x, y, z) for (x, y), z in hist.items() if z)
        )
        result[key] += p

    if 2 * a < q:
        u = F(2 * a, q)
        put({(1, 1): d, (1, 0): a - d, (0, 0): q - a}, u)
        put({(1, 0): a, (0, 1): d, (0, 0): q - n}, 1 - u)
    else:

        def partition(on_high, extreme):
            v = Counter()
            for cells, count, offset in ((r, on_high, h + 1), (q - r, d - on_high, h)):
                if not cells:
                    check(count == 0, "empty group of symbols")
                elif extreme:
                    v[count + offset, count] += 1
                    v[offset, 0] += cells - 1
                else:
                    k, t = divmod(count, cells)
                    v[k + offset, k] += cells - t
                    v[k + offset + 1, k + 1] += t
            return v

        def sq(v):
            return sum(i * i * k for (_, i), k in v.items())

        chance = F(r * (n - q + r), q * n)
        expected = d * chance
        low = expected // 1
        f = expected - low
        first = partition(low, False)
        second = partition(low + int(f > 0), False)
        lowcost = (1 - f) * sq(first) + f * sq(second)
        cost = d + d * (d - 1) * same
        highcost = d * d
        check(
            0 <= chance <= 1 and lowcost <= cost <= highcost, "attainable second moment"
        )
        v = F() if lowcost == highcost else (cost - lowcost) / (highcost - lowcost)
        put(first, (1 - v) * (1 - f))
        put(second, (1 - v) * f)
        if v and chance:
            put(partition(d, True), v * chance)
        if v and chance < 1:
            put(partition(0, True), v * (1 - chance))
    return result


def validate(n, d, q, law):
    check(sum(law.values()) == 1 and 1 <= len(law) <= 4, "compact probability law")
    r = threshold(n, d, q)
    a = n - d
    actual = [F(), F(), F()]
    for pattern, p in law.items():
        check(min([p] + [v for row in pattern for v in row]) >= 0, "signs of counts")
        check(
            sum(t for u, v, t in pattern) == q
            and sum(t * u for u, v, t in pattern) == a
            and sum(t * v for u, v, t in pattern) == d,
            "counts sum",
        )
        for u, v, t in pattern:
            actual[0] += p * t * u * (u - 1)
            actual[1] += p * t * v * (v - 1)
            actual[2] += p * t * u * v
    same = (1 - (q - 1) * r) / q
    other = (1 + (q - 1) * r) / q
    check(
        actual == [a * (a - 1) * same, d * (d - 1) * same, a * d * other],
        "pair moments",
    )
    return same, other


def certificate(radix, n, d):
    check(radix and all(type(b) is int and b >= 2 for b in radix), "valid arities")
    q = prod(radix)
    law = flat(n, d, q)
    same, cross = validate(n, d, q, law)
    r = threshold(n, d, q)
    sizes = [prod(radix[: i + 1]) for i in range(len(radix))]
    tree = []
    for k in sizes:
        conditional = F(q // k - 1, q - 1)
        v = tuple(p + (1 - p) * conditional for p in (same, cross))
        check(
            v == ((1 - (k - 1) * r) / k, (1 + (k - 1) * r) / k),
            "permutation at preceding digit",
        )
        tree.append([k, *map(str, v)])
    return {
        "rows": n,
        "minus": d,
        "leaves": q,
        "maximum": str(r),
        "prefix_size_and_probabilities": tree,
        "histograms": [[list(key), str(w)] for key, w in sorted(law.items())],
    }


def test():
    count = closed = 0
    for n in range(3, 67):
        for d in range(n // 2 + 1):
            for q in (
                2,
                3,
                4,
                5,
                6,
                7,
                8,
                9,
                10,
                12,
                15,
                16,
                21,
                24,
                32,
                37,
                64,
                81,
                97,
                243,
            ):
                validate(n, d, q, flat(n, d, q))
                if n >= max(q, 4) and d:
                    sat = F(1, n - 1)
                    all_deleted = (
                        min(threshold(n - 1, d, q), threshold(n - 1, d - 1, q)) >= sat
                    )
                    obstruction = threshold(n, d, q) < sat
                    if all_deleted and obstruction:
                        closed += 1
                    if q >= 4:
                        check(
                            (all_deleted and obstruction)
                            == (q == 4 and (n - 2 * d) % 4 == 2),
                            "mixed signs at saturation",
                        )
                count += 1
    for args in [
        ([2, 2, 3], 30, 7),
        ([2, 3, 2, 5], 139, 95),
        ([3, 5], 4, 1),
        ([2] * 300, 10**120 + 9, 10**106 + 23),
    ]:
        certificate(*args)
    print("Signed endpoint histograms", count, "critical mixed restrictions", closed)
    print("PASS arbitrary radix signed correlations, counts and vertex deletions")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--radix", type=int, nargs="+", default=[2, 2])
    p.add_argument("--rows", type=int)
    p.add_argument("--minus", type=int, default=2)
    args = p.parse_args()
    if args.rows is None:
        test()
    else:
        print(json.dumps(certificate(args.radix, args.rows, args.minus), indent=2))
