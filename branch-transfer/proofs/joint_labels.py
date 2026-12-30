"""An additional price on a true joint binary and ternary agreement.

Independent CRT enumeration and marginal-law tests. See JOINT.md.
The additional price is not added to the main numerical bound.
"""

from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import prod
from random import Random

from mixed_tests import Box
from baseline import require, sub
from mixed_axes import coefficients, DEN
from prefix import SupportTree


def geom(p, r, stop):
    return F(1, p**r) * (F(p - 1, p) if r < stop else 1)


def increment(v, c):
    return v[0] + int(c == 0), v[1] + int(c == 1)


def score(v):
    a, b = v
    return a * a + a * b + 3 * b + 17 * max(0, a + 2 * b - 7)


def model(rng, stop2, stop3, powers, cutoff, aligned):
    ps = (2, 3, 5, 7)[: 2 + len(powers)]
    box = Box(ps, (stop2, stop3, *powers))
    W, Y, *Z = box.mods
    n = box.size
    cap = 1
    stages = list(product(*(range(k + 1) for k in box.powers)))

    def labels(exps):
        return tuple(0 if aligned else rng.randrange(p**e) for p, e in zip(ps, exps))

    def vector(exps):
        return tuple(p**j for p, j in zip(ps, exps))

    def active(point, row):
        mods, values = row
        return all(x % m == v for x, m, v in zip(point, mods, values))

    def support(es):
        return sum((1 << j) for j, a in enumerate(es) if a)

    # Put the odd rows avoiding 3 first, then all odd rows involving 3,
    # then the increasing list of binary depths.
    old = []
    allowances = [F(0)] * (2 * n)
    for es in stages:
        m = prod(vector(es))
        if m < cutoff:
            continue
        allowances[support(es)] += F(1, m)
        if rng.randrange(6):
            old.append((es, (vector(es), labels(es)), support(es), m))
    old.sort(key=lambda r: (r[0][0], r[0][1]))
    Q = [F(1)] * (2 * n)
    for s in range(1, 2 * n):
        bit = s & -s
        t = s ^ bit
        Q[s] = Q[t] - sum(allowances[a | bit] * Q[t ^ a] for a in sub(t))
    require(min(Q) > 0, "positive avoidance")
    weights = Q[::2][::-1]
    # Two different remaining moduli and all admitted old factors.
    base = sorted((c, z) for c in (0, 1) for z in product(*(range(a + 1) for a in powers)))
    copies = {}
    for c, z in base:
        for e, f in product(range(stop2 + 1), range(stop3 + 1)):
            es = (e, f, *z)
            copies[c, z, e, f] = (vector(es), labels(es))
    space = list(product(*(range(m) for m in box.mods)))
    hits = []
    for p in space:
        hits.append([i for i, (_, r, _, _) in enumerate(old) if active(p, r)])
    free = sum(not any(not old[i][0][0] for i in h) for h in hits)
    noaxes = sum(not any(not (old[i][2] & 3) for i in h) for h in hits)
    lam = weights[0] * len(space) / free
    theta = lam * noaxes / len(space) / weights[1]
    require(0 < theta <= 1, "normalization")
    cells = W * lam / len(space)
    actual = [F(0)] * W
    X = [[F(0)] * W for _ in old]
    w = [[[F(0)] * Y for _ in range(W)] for _ in range(n)]
    blocked = 0
    for point, hits0 in zip(space, hits):
        x, y = point[:2]
        if hits0:
            i = hits0[0]
            if old[i][2] & 3:
                X[i][x] += cells
            if old[i][2] & 2 and any(not old[h][2] & 2 for h in hits0):
                blocked += 1
        else:
            v = (0, 0)
            for (c, z, e, f), r in copies.items():
                if active(point, r):
                    v = increment(v, c)
            actual[x] += cells * score(v)
        for t in range(0, n, 2):
            if not any(not (old[i][2] & (t << 1)) for i in hits0):
                w[t][x][y] += cells * Y
    shallow = [F(0)] * n
    for i, (es, r, s, m) in enumerate(old):
        if 0 < es[0] <= cap:
            shallow[s >> 1] += weights[s >> 1] * F(2 ** es[0], m)
        if s & 3:
            require(sum(X[i]) / W <= weights[s >> 1] / m, "old allowance")
            require(max(X[i]) == sum(X[i]) * (1 << es[0]) / W, "binary uniformity")
    K, B = coefficients(box, weights, shallow, detail=False)
    C = [
        [
            K[t]
            - sum(
                F(B[t][s >> 1][es[0] > cap], DEN) * X[i][x]
                for i, (es, r, s, m) in enumerate(old)
                if es[0] and not t & (s >> 1)
            )
            for x in range(W)
        ]
        for t in range(n)
    ]
    tree = SupportTree(box, 1)
    tree.check(box)
    for t in range(0, n, 2):
        for x in range(W):
            floor = theta * weights[t | 1] - sum(
                X[i][x] for i, (es, r, s, m) in enumerate(old) if es[0] and not (t | 1) & (s >> 1)
            )
            for f in range(1, stop3 + 1):
                for y in range(3**f):
                    debit = sum(
                        X[i][x]
                        for i, (es, r, s, m) in enumerate(old)
                        if es[1] and (r[1][1] - y) % 3 ** min(f, es[1]) == 0 and not t & (s >> 1)
                    )
                    local = w[t][x][y :: 3**f]
                    require(sum(local) / len(local) + debit <= floor, "joint prefix bound")
    raw = [F(0)] * W
    gain = [F(0)] * W
    extra = [F(0)] * W
    deeper = F(0)
    pair_total = F(0)
    paid = Counter()
    laws = {}
    for z in product(*(range(v + 1) for v in powers)):
        t = support(z) << 1
        h = t | 1
        prob = prod(geom(a, v, u) for a, v, u in zip(ps[2:], z, powers))
        chosen = [(c, z0) for c, z0 in base if all(i <= j for i, j in zip(z0, z))]
        # Use one common order for the base law and all its lifts.
        v = (0, 0)
        price = {}
        for c, d in chosen:
            nxt = increment(v, c)
            price[c, d] = score(nxt) - score(v)
            v = nxt
        require(sum(price.values()) == score(v), "price sum")
        laws[z] = price
        # Insert all odd columns at the current ternary depth before
        # every even one. The base price is a lower bound for this
        # stronger price at every depth, including after copying at 2.
        odd = v
        marked = {}
        for f in range(1, stop3 + 1):
            for c, d in chosen:
                nxt = increment(odd, c)
                marked[c, d, f] = score(nxt) - score(odd)
                require(marked[c, d, f] >= price[c, d], "larger odd price")
                odd = nxt
        alpha = F(B[h][0][1], DEN)
        for x in range(W):
            incoming = sum(
                X[i][x] for i, (es, r, s, m) in enumerate(old) if es[0] and es[1] and not t & (s >> 1)
            )
            require(alpha * incoming <= C[h][x], "reserved common coefficient")
            actual_odd = (0, 0)
            for f in range(stop3 + 1):
                for e in range(stop2 + 1):
                    for c, d in chosen:
                        if x % (1 << e) != copies[c, d, e, f][1][0]:
                            continue
                        nxt = increment(actual_odd, c)
                        if f:
                            require(
                                score(nxt) - score(actual_odd) >= marked[c, d, f], "copy at binary depth"
                            )
                        actual_odd = nxt
        for j in range(stop3 + 1):
            p = prob * geom(3, j, stop3)
            for x in range(W):
                v = (0, 0)
                for c, d in chosen:
                    for e in range(stop2 + 1):
                        for f in range(j + 1):
                            if x % (1 << e) == copies[c, d, e, f][1][0]:
                                v = increment(v, c)
                raw[x] += p * C[h if j else t][x] * score(v)
        eligible = [
            (i, r, 1 + sum(a for u, bit, a in tree.out(t) if s >> 1 & bit))
            for i, (es, r, s, m) in enumerate(old)
            if es[1] and not (s >> 1) & t
        ]
        for (c, d), g in price.items():
            for e, f in product(range(stop2 + 1), range(1, stop3 + 1)):
                x0, y0 = copies[c, d, e, f][1][:2]
                w0 = prob * F(g, 3**f)
                for x in range(x0, W, 1 << e):
                    gain[x] += w0 * (
                        (1 - theta) * K[h]
                        + sum(
                            coef * X[i][x]
                            for i, r, coef in eligible
                            if (r[1][1] - y0) % 3 ** min(old[i][0][1], f) == 0
                        )
                    )
                    stronger = prob * F(marked[c, d, f] - g, 3**f) * alpha
                    extra[x] += stronger * sum(
                        X[i][x]
                        for i, r, coef in eligible
                        if old[i][0][0] and (r[1][1] - y0) % 3 ** min(old[i][0][1], f) == 0
                    )
                # An independent integrated evaluation using just the
                # two actual residue labels and the lesser depth.
                pair_total += w0 * (1 - theta) * K[h] / (1 << e)
                for i, r, coef in eligible:
                    k = min(old[i][0][0], e)
                    if (r[1][1] - y0) % 3 ** min(old[i][0][1], f) == 0 and r[1][0] % (1 << k) == x0 % (
                        1 << k
                    ):
                        amount = w0 * coef * sum(X[i]) / W / (1 << (e - k))
                        pair_total += amount
                        paid[2**k * 3 ** min(old[i][0][1], f)] += amount
                        if old[i][0][1] < f:
                            deeper += amount
        # A copied column is present in both nested marginal prices.
        # Compare their label measures, using a reversed tie order as a
        # check that the copy bounds do not rely on that order.
        for axis in (0, 1):
            p, q, ex, ey = (2, 3, stop2, stop3) if axis == 0 else (3, 2, stop3, stop2)
            revenue = Counter()
            audit = Counter()
            for k in range(ey + 1):
                v = (0, 0)
                for j in range(ex + 1):
                    for c, d in reversed(chosen):
                        for r in range(k, -1, -1):
                            e, f = (j, r) if axis == 0 else (r, j)
                            tag = copies[c, d, e, f][1][axis]
                            ident = (j, k > 0, tag)
                            nxt = increment(v, c)
                            if j:
                                m = geom(q, k, ey) * F(1, p**j)
                                revenue[ident] += m * (score(nxt) - score(v))
                                audit[ident] += m * price[c, d]
                            v = nxt
            require(all(revenue[k] >= a for k, a in audit.items()), "cross-axis inheritance")
    for z, prices in laws.items():
        for j, v in enumerate(z):
            if v:
                continue
            child = list(z)
            child[j] = 1
            revived = laws[tuple(child)]
            require(all(revived[i] >= w for i, w in prices.items()), "cross-support inheritance")
    require(pair_total == sum(gain) / W, "same payments in both computations")
    require(
        all(s + g + v <= t for s, g, v, t in zip(actual, gain, extra, raw)),
        "mixed bound with product payments",
    )
    return (
        len(space),
        blocked,
        int(sum(gain) > 0),
        int(paid[12] > 0),
        int(paid[36] > 0),
        int(deeper > 0),
        int(sum(extra) > 0),
    )


def example():
    # Finite allowed set. The sole old row is 0 mod 12, and the
    # continuation is the linear first-power cost at 13.
    for tag in (0, 4, 6):
        true = sum(F(1 + int(z == tag), 13) for z in range(1, 12)) / 12
        mixed = F(1, 13)
        payment = F(int(tag == 0), 12 * 13 * 3)
        require(true + payment <= mixed and (true < mixed) == bool(payment), "mod-12 example")
        print(
            "Later label mod 12", tag, "actual", true, "separate upper", mixed, "joint saving", payment
        )


if __name__ == "__main__":
    example()
    rng = Random(8824)
    results = []
    for shape in [(), (1,), (2,), (1, 1)]:
        for k in (19, 25, 32):
            for t in range(6):
                results.append(model(rng, 2 + t % 2, 2, shape, k, t % 3 == 0))
    count, blocked, strict, m12, m36, deeper, stronger = map(sum, zip(*results))
    print(
        "Finite CRT models", len(results), "points", count, "assignments blocked by a later row", blocked
    )
    print("Strict improvements", strict, "payments at 12", m12, "payments at 36", m36)
    print("Longer later ternary prefix", deeper, "strict repricing from the odd root", stronger)
    require(min(blocked, strict, m12, m36, deeper, stronger) > 0, "nontrivial product tests")
    print("PASS same-label binary and ternary payments with common marginal bounds")
