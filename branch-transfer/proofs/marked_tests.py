"""Rational counterchecks for the support transfers in BOTH.md.

The examples keep three actual trit values and five actual fifth-prime
values until the corresponding averaging step.
"""

from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random

from baseline import require
from prefix import SupportTree


class Block:
    odd = (3, 5, 7, 11, 13)


def example(rng, short):
    block = Block()
    tree = SupportTree(block, 2)
    tree.check(block)
    masks = tuple(range(0, 32, 4))
    coin = {
        m: prod(
            (F(1, p) if (m >> j) & 1 else F(p - 1, p))
            for j, p in enumerate(block.odd)
            if j >= 2
        )
        for m in masks
    }

    def D(v):
        return {
            m: sum((a * (v[t] - v[m]) for t, _, a in tree.out(m)), F()) for m in masks
        }

    def weight(k):
        return [F(rng.randrange(k), 1000) for i in range(3)]

    def profile(v, x):
        return {
            s: v + sum((w for i, w in enumerate(x, 2) if s >> i & 1), F())
            for s in masks
        }

    # Scale occupancies to test both clipping regimes. A small B near
    # an early support can make the reduction indispensable.
    start = F(rng.randint(1, 6) if short else rng.randint(260, 500), 1000)
    B = profile(start, weight(115))
    eta = {s: t - start for s, t in B.items()}
    charge = D(eta)
    maximum = {s: sum((a * eta[t] for t, _, a in tree.out(s)), F()) for s in masks}
    hold = {s: start * F(rng.randrange(5), 10) for s in masks}
    Z = [{s: hold[s] * F(rng.randrange(11), 10) for s in masks} for _ in range(3)]
    # Make the subtracted row contribution decreasing in the support.
    for household in [*Z, hold]:
        for s in reversed(masks):
            household[s] = max(household[t] for t in masks if t & s == s)
    d = []
    for y in range(3):
        t = profile(start * F(rng.randrange(4), 10), weight(80))
        d.append({s: min(t[s], B[s] - Z[y][s]) for s in masks})
    Dd = list(map(D, d))
    avg = {s: sum(v[s] for v in d) / 3 for s in masks}
    R = {s: avg[s] + F(rng.randint(0, 10), 10) * (B[s] - avg[s]) for s in masks}
    c = {s: B[s] * F(rng.randint(1, 10), 10) for s in masks}
    columns = []
    for _ in range(36):
        s = rng.choice(masks)
        t = rng.choice((-1, -1, 0, 1, 2))
        z = rng.choice((-1, -1, 0, 1, 2, 3, 4))
        columns.append((s, t, z, rng.randrange(2)))

    def actual(s, y, z, nest3=False, nest5=False, restricted=False):
        u = [0, 0]
        for a, b, w, h in columns:
            if a & s != a or (restricted and b >= 0 and w >= 0):
                continue
            if b >= 0 and y != (0 if nest3 else b):
                continue
            if w >= 0 and z != (0 if nest5 else w):
                continue
            u[h] += 1
        v, w = u
        value = v * w + v * v + 2 * w * w + 12 * max(0, 2 * v + w - 9)
        return value * coin[s]

    def inc(s, y, nest5):
        return sum(actual(s, y, z, False, nest5) for z in range(5)) / 5 - actual(
            s, y, -1
        )

    value = F()
    expected = F()
    clip = positive = 0
    for s in masks:
        v0, y0 = inc(s, -1, False), inc(s, -1, True)
        e0 = y0 - v0
        require(e0 >= 0, "miss rearrangement")
        m, f = maximum[s], charge[s]
        l = min(m, max(0, B[s] - hold[s] - eta[s]))
        delta = m - l
        reduced = max(0, c[s] - hold[s] - eta[s] - m)
        require(0 <= f <= m and reduced + l <= B[s], "cap and sharing")
        clip += int(delta > 0)
        yloss = F()
        ordered = F()
        erased = F()
        joint_loss = F()
        for y in range(3):
            v = inc(s, y, False)
            Y = inc(s, y, True)
            g, e = Y - y0, Y - v
            joint = (
                actual(s, y, 0, False, True) - actual(s, y, 0, False, True, True)
            ) / 5
            require(0 <= joint <= g and 0 <= e <= e0 + g and v >= v0, "joint mark")
            for t, bit, a in tree.out(s):
                child = (
                    actual(t, y, 0, False, True) - actual(t, y, 0, False, True, True)
                ) / 5
                p = block.odd[bit.bit_length() - 1]
                require((p - 1) * child >= joint, "ordered insertion across supports")
            r = d[y][s]
            xi = B[s] - Z[y][s] - r
            u = min(eta[s], xi)
            prev = Dd[y][s]
            require(min(xi, prev) >= 0, "residuals")
            raw = {t: min(eta[t], B[t] - Z[y][t] - d[y][t]) for t in masks}
            require(min(prev, m) >= f - D(raw)[s], "price displacement")
            require(
                r >= 0 and min(r, l) + max(0, l - r) == l and u + max(0, l - r) <= xi,
                "disjoint use",
            )
            value += (r * e + xi * g + prev * (v - v0)) / 3
            for z in range(5):
                loss = actual(s, y, z, True, True) - actual(s, y, z, False, True)
                yloss += loss / 15
                if z == 0:
                    joint_loss += loss / 15
        ordered = actual(s, 0, 0, True, True) / 15
        erased = actual(s, 0, 0, True, True, True) / 15
        require(
            0 <= joint_loss <= yloss and 0 <= erased <= ordered, "joint upper envelopes"
        )
        positive += int(ordered > erased and f > 0)
        value += (R[s] - avg[s]) * e0 + reduced * yloss + l * joint_loss
        expected += (
            max(0, 2 * reduced / 3 - (B[s] - R[s])) * e0
            + f * (ordered - erased)
            - delta * ordered
        )
    require(value >= expected, ("mixed debit", value, expected))
    return clip, positive


def test():
    rng = Random(4578)
    # A cross difference of the hinge falls on introducing one background
    # column. In this example none of the two columns is marked.
    g = lambda m: max(0, m - 1)
    cross = [g(i + 2) - 2 * g(i + 1) + g(i) for i in range(2)]
    require(cross == [1, 0], "negative third difference")
    clip = positive = 0
    for j in range(120):
        x, y = example(rng, j % 3 == 0)
        clip += x
        positive += y
    require(clip > 30 and positive > 60, "clipped and positive tests")
    print(
        "Support instances", 120 * 8, "positive marks", positive, "clipped limits", clip
    )
    print("PASS marked columns on two real coordinates and adverse third differences")


if __name__ == "__main__":
    test()
