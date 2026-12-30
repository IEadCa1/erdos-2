"""Finite checks for variable charges at five, surplus at seven, and
the cancellation in the normalized pair of profiles. See SIXTEEN.md."""

from fractions import Fraction as F
from itertools import product
from random import Random
from types import SimpleNamespace

from baseline import require
from paired_tests import Axes, model
from prefix import SupportTree
from variable_mark import at_pair, at_five


def binary_shifts(rng):
    """Use short compatible prefixes with nonuniform deeper labels.

    The density of an early hit is assigned as a fraction of the
    remaining pointwise mass. Its coefficient is constant on the
    indicated cylinder. A support deletion releases a whole density.
    """
    b = Axes()
    tr = SupportTree(b, 2)
    points = list(range(0, 1 << len(b.odd), 4))
    root = F(19, 20)
    n = 1 << 7
    x = [root] * n
    rows = []
    for d in (1, 2, 2, 3, 4, 4, 4, 5, 6, 7, 7, 7):
        m = 1 << d
        for _ in range(2):
            v = rng.choice(range(m))
            s = rng.choice(points)
            a = x[v] * F(rng.randrange(1, 8), 8)
            for i in range(v, n, m):
                require(x[i] == x[v] + (a if i != v else 0), "whole cylinder")
                x[i] -= a
            rows.append((s, d, v, a))
    require(min(x) >= 0, "disjoint assignments")
    count = active = 0
    for x in range(n):
        debit = {s: F() for s in points}
        incoming = debit.copy()
        sent = debit.copy()
        deep = debit.copy()
        for t, d, v, a in rows:
            if (x - v) % (1 << d):
                continue
            for s in points:
                if s & t:
                    continue
                debit[s] += a
                for j, bit, _ in tr.out(s):
                    if t & bit:
                        p = b.odd[bit.bit_length() - 1]
                        r = F(1) if d <= 3 else F(8 - d, 5)
                        incoming[j] += r * a
                        sent[s] += r * a / (p - 1)
                        if d > 3:
                            deep[j] += r * a
        for s in points:
            require(debit[s] + incoming[s] <= root, "incoming support disjoint")
            target = F()
            for j, bit, _ in tr.out(s):
                p = b.odd[bit.bit_length() - 1]
                require(incoming[j] <= debit[s] - debit[j], "released assignments")
                target += incoming[j] / (p - 1)
            require(target == sent[s], "each child used once")
            count += 1
            active += deep[s] > 0
    return count, active


def reduced_loads():
    # T+7 can only receive an incoming term, on sources that were
    # already present at T. Compare normalized maxima and rounding.
    count = improved = 0
    for a, b, num, x, y in product(
        range(1, 5), range(1, 5), range(6), range(4), range(6)
    ):
        s = F(a, 7)
        t = F(b, 7)
        rate = F(num, 5)
        old = F(2 * y, 3) / s
        first = max(old, F(2 * y, 3) * rate / t)
        diff = F(2 * y, 3) * rate * max(0, 1 / t - 1 / s)
        require(first <= old + diff, "joint upper envelope")
        data = SimpleNamespace(surcharge={0: [x], 4: [y * rate]})
        p, l = [97], [59]
        at_pair(data, 0, s, t, p, l)
        lower = diff + F(2 * x, 3) / s
        require(0 <= p[0] - 97 - lower < 1 and p[0] - l[0] == 38, "pair loads")
        improved += int(y * rate > 0 and diff < F(2 * y, 3) * rate / t)
        at_five(data, 0, p, l)
        require(p[0] - l[0] == 38 and p[0] - 97 >= lower + 2 * x, "fifth load")
        count += 1
    return count, improved


def absence():
    count = 0
    for weights in product(range(4), repeat=3):
        if list(weights) != sorted(weights, reverse=True):
            continue
        # Three retained levels, plus an unobserved tail of weight zero.
        for occ in product(range(4), repeat=4):
            q = (3, 3, 3, 3)
            paid = sum(a * t for a, t in zip(occ, weights))
            charge = sum(a * t for a, t in zip(q, weights))
            whole = sum(q) * weights[0]
            unused = 1 - F(sum(occ), sum(q))
            require(
                charge * (1 - unused) - (whole - charge) * unused <= paid,
                "nominal credit on a deep mask",
            )
            count += 1
    return count


def surplus():
    def pos(v):
        return max(F(), v)

    count = 0
    for j, k in product(range(21), range(31)):
        t, x = F(j, 20), F(k, 20)
        require(
            pos(pos(1 - x) ** 2 - (1 - t) ** 2) >= pos(t - x) ** 2,
            "quadratic profile for surplus",
        )
        count += 1
    return count


def main():
    rng = Random(31521)
    for p in (5, 7):
        trials = [model(rng, p, False, variable=True) for _ in range(85)]
        n, joint, used = map(sum, zip(*trials))
        require(joint > 0 and used > 0, "active payments")
        print(
            "Prime",
            p,
            "supports",
            n,
            "positive joint prices",
            joint,
            "error cases",
            used,
        )
    n, used = map(sum, zip(*(binary_shifts(rng) for _ in range(6))))
    require(0 < used < n, "active deep shifts")
    print("Binary points times supports", n, "nonzero deep density", used)
    n, savings = reduced_loads()
    require(0 < savings < n, "common slope used")
    print("Normalized maxima", n, "strict improvements", savings)
    print("Absence tests", absence(), "surplus profiles", surplus())
    print("PASS variable payments on cylinders, full load and surplus comparisons")


if __name__ == "__main__":
    main()
