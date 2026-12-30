"""Finite product checks for the simultaneous payments at 15 and 21.

The unit functions below contain a mixed product and a hinge. The tests
have distinct columns, including columns using both old primes. All
assignments, conditional losses and holder costs use rational arithmetic.
"""

from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random

from baseline import require
from prefix import SupportTree


class Axes:
    odd = (3, 5, 7, 11, 13, 17)


def model(rng, p, small, variable=False):
    require(not (small and variable), "variable version needs the full reserve")
    b = Axes()
    i0 = b.odd.index(p) + 1
    tree = SupportTree(b, i0)
    tree.check(b)
    points = tuple(range(0, 1 << len(b.odd), 1 << i0))
    prob = {
        s: prod(
            F(1, q) if s >> j & 1 else F(q - 1, q)
            for j, q in enumerate(b.odd)
            if j >= i0
        )
        for s in points
    }

    def grow(floor, scale):
        w = [F(rng.randrange(1, scale + 1), 1000) for _ in b.odd]
        return {
            s: floor + sum(w[j] for j in range(i0, len(w)) if s >> j & 1)
            for s in points
        }

    H = grow(F(75 if small else 520, 1000), 65)
    eta = {s: (t - H[0]) / 2 if p == 5 else F() for s, t in H.items()}
    hold = {s: F(47 if small else 38, 1000) for s in points}
    Z = [{s: hold[s] * F(rng.randint(1, 9), 10) for s in points} for _ in range(3)]
    for z in Z:
        for s in reversed(points):
            z[s] = max(z[t] for t in points if s & t == s)
    assign = []
    for y in range(3):
        h = grow(F(rng.randint(0, 770), 1000), 115)
        assign.append({s: min(h[s], H[s] - Z[y][s]) for s in points})
    mean = {s: sum(u[s] for u in assign) / 3 for s in points}
    R = {s: t + (H[s] - t) * F(rng.randint(1, 9), 10) for s, t in mean.items()}

    def D(v, s):
        return sum((c * (v[t] - v[s]) for t, bit, c in tree.out(s)), F())

    z = {s: F() for s in points}
    extra = z.copy()
    for s in points:
        for t, bit, c in tree.out(s):
            q = b.odd[bit.bit_length() - 1]
            require(c * (q - 1) >= 1 and z[t] == 0, "unique incoming")
            z[t] = (H[t] - H[s]) / (2 if p == 5 else 1)
            if variable:
                z[t] *= F(rng.randint(1, 10), 10)
            extra[s] += z[t] / (q - 1)
    # Columns requiring the displayed support and zero, one or both
    # of the two real coordinates. The support is particularly sparse
    # on some trials, allowing positive interactions without joint rows.
    rows = [
        (rng.choice(points), rng.randint(-1, 2), rng.randrange(-1, p), rng.randrange(2))
        for _ in range(21)
    ]

    def value(s, y, v, ny=False, nv=False, omit=False):
        x = [0, 0]
        for t, yt, vt, j in rows:
            if (s & t) != t or (omit and yt >= 0 and vt >= 0):
                continue
            if yt >= 0 and y != (0 if ny else yt):
                continue
            if vt >= 0 and v != (0 if nv else vt):
                continue
            x[j] += 1
        a, c = x
        return prob[s] * (a * c + a * a + 3 * c * c + 15 * max(2 * a + c - 10, 0))

    def increase(s, y, ordered):
        return sum(value(s, y, v, nv=ordered) for v in range(p)) / p - value(s, y, -1)

    lhs = rhs = F()
    used = paid = 0
    for s in points:
        z0 = increase(s, -1, False)
        y0 = increase(s, -1, True)
        e0 = y0 - z0
        joint = (value(s, 0, 0, True, True) - value(s, 0, 0, True, True, True)) / (
            3 * p
        )
        S3 = F()
        hit = F()
        raw = F()
        amount = F()
        if p == 5:
            m = sum((c * eta[t] for t, bit, c in tree.out(s)), F())
            f = D(eta, s)
            good = not small
            l = (m + extra[s]) if good else min(m, max(0, H[s] - hold[s] - eta[s]))
            cap = min(H[s], F(rng.randint(1, 1000), 1000))
            short = max(0, m - l)
            reduced = max(0, cap - hold[s] - eta[s] - m - z[s] - extra[s])
            if variable:
                debit = cap * F(rng.randint(0, 6), 10)
                reduced = min(
                    cap - debit, H[s] - hold[s] - eta[s] - m - z[s] - extra[s]
                )
                require(0 <= reduced <= cap - debit, "separate expenses")
            a = reduced * F(rng.randint(0, 8), 10)
            if good:
                require(l + z[s] + hold[s] + eta[s] <= H[s], "good room")
            amount = f + (extra[s] if good else 0)
            rhs += amount * joint - short * value(s, 0, 0, True, True) / 15
            rhs += max(0, 2 * (reduced - a) / 3 - (H[s] - R[s])) * e0
        else:
            B = H[s] + F(rng.randint(0, 190), 1000)
            c0 = F(rng.randint(1, 10), 10)
            a = c0 * B
            w = hold[s] + z[s] + (H[s] / 25 if extra[s] else 0)
            if variable:
                w = hold[s] + z[s]
            reduced = c0 * max(0, H[s] - hold[s] - z[s] - B / 5)
            require(
                2 * reduced >= 3 * c0 * (R[s] - H[s] / 3 - 2 * B / 15 - 2 * w / 3),
                "seven reserves",
            )
            net = max(0, c0 * (R[s] - H[s] / 3 - 2 * B / 15 - 2 * w / 3))
            amount = min(extra[s], reduced / 25) if net else 0
            if variable:
                ordinary = net * F(rng.randint(0, 125), 100)
                amount = min(extra[s], 3 * max(0, net - ordinary) / 2)
                require(
                    amount <= reduced and 2 * amount <= 3 * max(0, net - ordinary),
                    "seventh surplus",
                )
                net = min(net, ordinary)
            rhs += amount * joint + net * e0
        used += int(amount > 0 and joint > 0)
        paid += int(e0 > 0 and reduced > 0)
        for y, ds in enumerate(assign):
            V = increase(s, y, False)
            Y = increase(s, y, True)
            E = Y - V
            G = Y - y0
            require(V >= z0 and G >= 0 and 0 <= E <= G + e0, "nonnegative sources")
            r = ds[s]
            xi = H[s] - Z[y][s] - r
            h = r if p == 5 else c0 * max(0, r - B / 5)
            raw += (h * E + xi * G + D(ds, s) * (V - z0)) / 3
            for v in range(p):
                d = (value(s, y, v, True, True) - value(s, y, v, False, True)) / (3 * p)
                S3 += d
                if v == 0:
                    hit += d
        lhs += raw + (R[s] - mean[s]) * e0
        if p == 5:
            lhs += (reduced - a) * S3 + l * hit
        else:
            lhs += 4 * a * S3 / 5
    require(lhs >= rhs, ("aggregate joint inequality", p, lhs, rhs))
    return len(points), used, paid


def parity_tests():
    count = 0
    for d, e in (
        (1, 0),
        (2, 0),
        (3, 0),
        (1, 1),
        (2, 1),
        (3, 1),
        (1, 2),
        (1, 3),
        (1, 4),
    ):
        n = 8 << max(d, e)
        for x, y in product(range(1 << d), range(1 << e)):
            good = [int(r % (1 << d) == x and r % (1 << e) == y) for r in range(n)]
            for order in (good, sorted(good, reverse=True)):
                for size in range(12):
                    before = 1 if not e else int((x - y) % 2 == 0) * 2
                    minimum = before * max(0, 1 - F(size, 8))
                    remaining = F(sum(order[size:]) * (1 << (d + e)), n)
                    require(remaining >= minimum, "parity averaging")
                    if order == sorted(good, reverse=True):
                        require(remaining == minimum, "worst set attained")
                    count += 1
    return count


if __name__ == "__main__":
    rng = Random(23)
    for p in (5, 7):
        trials = [model(rng, p, i % 4 == 0) for i in range(70)]
        n, active, errors = map(sum, zip(*trials))
        require(active > 0 and errors > 0, "positive cases")
        print(
            "Prime",
            p,
            "supports",
            n,
            "positive joint prices",
            active,
            "positive error cases",
            errors,
        )
    print("Binary product tests", parity_tests())
    print("PASS joint payments on the real coordinates at three, five and seven")
