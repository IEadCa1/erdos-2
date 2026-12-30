"""Independent finite CRT checks with real labels on two of the axes."""

from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
from baseline import require, sub, S
from fifth import clipped_mean
from mixed_axes import coefficients, DEN
from prefix import SupportTree


class Box:
    def __init__(self, primes, powers):
        self.odd = primes[1:]
        self.size = 1 << len(self.odd)
        self.full = self.size - 1
        self.primes = primes
        self.powers = powers
        self.mods = tuple(p**e for p, e in zip(primes, powers))

    def zeta(self, v):
        return [sum(v[t] for t in sub(s)) for s in range(self.size)]


def trial(box, rng, cutoff, aligned):
    ps = box.primes
    n = box.size
    width = box.mods[0]
    level = 1
    depths = list(product(*(range(d + 1) for d in box.powers)))
    old = []
    later = []
    weight = [F(0)] * (2 * n)

    def row(es):
        mods = tuple(p**e for p, e in zip(ps, es))
        labels = tuple(0 if aligned else rng.randrange(m) for m in mods)
        num = prod(mods)
        mask = sum((1 << i) for i, e in enumerate(es) if e)
        return mods, labels, num, mask, es

    for es in depths:
        z = row(es)
        if z[2] >= cutoff:
            weight[z[3]] += F(1, z[2])
            if rng.randrange(7):
                old.append(z)
    old.sort(key=lambda z: z[0][0])
    Q = [F(1)] * (2 * n)
    for t in range(1, 2 * n):
        b = t & -t
        m = t ^ b
        Q[t] = Q[m] - sum(weight[b | s] * Q[m ^ s] for s in sub(m))
    require(min(Q) > 0, "old law")
    W = Q[::2][::-1]
    for i in range(40):
        es = tuple(rng.randrange(u + 1) if rng.randrange(3) else 0 for u in box.powers)
        later.append(row(es))
    # Convex with a slope change and nonconstant second differences.
    cut = rng.randrange(1, 14)

    def score(k):
        return k * k + 23 * max(k - cut, 0)

    def positions(r):
        return product(*(range(a, N, m) for a, m, N in zip(r[1], r[0], box.mods)))

    hit = {z: [] for z in product(*(range(m) for m in box.mods))}
    for i, r in enumerate(old):
        for z in positions(r):
            hit[z].append(i)
    costs = dict.fromkeys(hit, 0)
    for r in later:
        for z in positions(r):
            costs[z] += 1
    good = sum(not v or (old[v[0]][3] & 1) for v in hit.values())
    scale = W[0] * width / good
    actual = [F(0)] * width
    assignment = [[F(0)] * width for _ in old]
    for z, v in hit.items():
        x = z[0]
        if not v:
            actual[x] += scale * score(costs[z])
        elif old[v[0]][3] & 1:
            assignment[v[0]][x] += scale
    shallow = [F(0)] * n
    for v, r in zip(assignment, old):
        m = r[0][0]
        if m > 1:
            s = r[3] >> 1
            q = W[s] / r[2]
            require(sum(v) / width <= q and max(v) == sum(v) * m / width, "first hit")
            if r[4][0] <= level:
                shallow[s] += q * m
    K, B = coefficients(box, W, shallow, detail=False)
    # Evaluate A, all true depth increments, and an independent insertion
    # price at each support. Higher prime powers are genuinely nested here.
    oldroot = [F(0)] * n
    V = [[[F(0)] * width for t in range(n)] for _ in range(box.powers[0] + 1)]
    Y = [[[F(0)] * width for t in range(n)] for _ in range(box.powers[0] + 1)]
    for ds in product(*(range(h + 1) for h in box.powers[1:])):
        t = sum(1 << i for i, e in enumerate(ds) if e)
        prob = prod(
            F(1, p**e) * (F(p - 1, p) if e < h else 1) for e, p, h in zip(ds, box.odd, box.powers[1:])
        )
        rows = [r for r in later if all(m <= a for m, a in zip(r[4][1:], ds))]
        sizes = [sum(not r[4][0] for r in rows)] * width
        total = sizes[0]
        oldroot[t] += prob * score(total)
        for d in range(1, box.powers[0] + 1):
            R = [r for r in rows if r[4][0] == d]
            for r in R:
                price = score(total + 1) - score(total)
                total += 1
                for x in range(r[1][0], width, 1 << d):
                    Y[d][t][x] += prob * price
                    V[d][t][x] += prob * (score(sizes[x] + 1) - score(sizes[x]))
                    sizes[x] += 1
    C = [[F(0)] * width for t in range(n)]
    H = [[[F(0)] * width for _ in range(n)] for _ in V]
    neg = cuts = 0
    for t in range(n):
        used = [
            (i, r, F(B[t][r[3] >> 1][r[4][0] > level], DEN))
            for i, r in enumerate(old)
            if r[3] & 1 and not ((r[3] >> 1) & t)
        ]
        for x in range(width):
            C[t][x] = K[t] - sum(b * assignment[i][x] for i, r, b in used)
            if t & 1:
                require(C[t][x] >= 0, "pre-ternary sign")
            neg += int(C[t][x] < 0)
        for d in range(1, len(V)):
            # A different legal scaling from the main implementation.
            incidence = sum(b * W[r[3] >> 1] * (1 << min(r[4][0], d)) / r[2] for i, r, b in used)
            beta = min(F(1), K[t] / incidence) if incidence and not t & 1 else F(1)
            cuts += int(beta < 1)
            for x in range(width):
                seg = C[t][x % (1 << d) :: 1 << d]
                H[d][t][x] = K[t] * (1 - beta) + beta * sum(seg) / len(seg)
                require(H[d][t][x] >= 0, "post-averaging sign")
    # Independent real-density calculation of the additional saving at
    # 5. Choose its coefficient before averaging each binary prefix.
    fivetree = SupportTree(box, 2)
    extra = [F(0)] * width
    uses = noslack = linked = 0
    stricter = [0, 0]
    repriced = F(0)
    for t in range(0, n, 8):
        h, j, u = t | 1, t | 2, t | 3
        R = [
            [
                W[r] - sum(group[x] for group, row in zip(assignment, old) if not ((row[3] >> 1) & r))
                for x in range(width)
            ]
            for r in range(n)
        ]
        d0 = sum((coef * (W[r | 2] - W[j]) for r, bit, coef in fivetree.out(t)), F(0))
        load = [0] * len(V)
        for row in old:
            m, level0, support = row[2], row[4][0], row[3] >> 1
            if not level0 or support & t:
                continue
            b = B[h].get(support, (0, 0))[level0 > level]
            cost = (3 * DEN if support & 3 == 1 else 0) + max(2 * b, 2 * DEN if not (support & 3) else 0)
            load[level0 - 1] += cost * (-(-S * W[support] // m))
        s = min(W[j] - W[u] / 3, 2 * K[h] / 3 - W[u] + W[j])
        g = []
        for x in range(width):
            b = C[u][x]
            require(b == R[u][x] and b >= R[j][x] >= 0, "survival at a 5-hit")
            a = sum((coef * (R[r | 2][x] - R[j][x]) for r, bit, coef in fivetree.out(t)), F(0))
            require(a >= d0 >= 0, "5 increase")
            fifth_used = min(a, min(b, C[h][x]) * max(0, R[j][x] / b - F(1, 3))) if b else F(0)
            g.append(fifth_used)
            h0 = oldroot[j] + sum(v[j][x] for v in V)
            l0 = oldroot[t] + sum(v[t][x] for v in V)
            require(4 * h0 >= l0, "5 link")
            extra[x] += F(3, 2) * fifth_used * (h0 - l0 / 4)
            uses += int(fifth_used > 0)
            noslack += int(fifth_used < a)
        # Use full rational incidence here and include all old depths.
        # Check the conditional statement on every actual cell, including
        # cells coarser and finer than a contributing old assignment.
        weights = []
        top = F(0)
        for i, row in enumerate(old):
            depth = row[4][0]
            support = row[3] >> 1
            if not depth or support & j:
                continue
            rate = sum((coef for _, bit, coef in fivetree.out(t) if support & bit), F(0))
            if not rate:
                continue
            top += rate * W[support] * (1 << depth) / row[2]
            weights.append((i, depth, rate))
        beta = [clipped_mean(top, s - d0, load, e) / top if top else F(0) for e in range(len(V))]
        for e in range(len(V)):
            lo = clipped_mean(d0, s, load, e)
            gains = []
            for x in range(1 << e):
                high = sum(g[x :: 1 << e]) / (width >> e)
                inc = sum(
                    (
                        rate * beta[max(e, d)] * sum(assignment[i][x :: 1 << e]) / (width >> e)
                        for i, d, rate in weights
                    ),
                    F(0),
                )
                require(0 <= lo <= lo + inc <= high, "conditional fifth prices")
                linked += int(inc > 0)
                gains.append((lo + inc) * F(3, 2))
            # The direct capacity over the cells is a separate choice
            # from the support-only cap in the numerical verifier.
            if e:
                factor = min([F(1)] + [H[e][j][x] / a for x, a in enumerate(gains) if a])
            else:
                factor = F(1)
            for x in range(width):
                add = factor * gains[x % (1 << e)]
                if e:
                    require(H[e][j][x] >= add and Y[e][j][x] >= Y[e][t][x] / 4, "fifth sign")
                    change = add * (Y[e][j][x] - Y[e][t][x] / 4)
                else:
                    change = add * (oldroot[j] - oldroot[t] / 4)
                repriced += change
                stricter[int(e > 0)] += int(change > 0 and add > factor * lo * F(3, 2))
    price = upper = original = F(0)
    for x in range(width):
        z = sum(C[t][x] * oldroot[t] for t in range(n))
        raw = z + sum(C[t][x] * V[d][t][x] for t in range(n) for d in range(1, len(V)))
        safe = z + sum(K[t] * Y[d][t][x] for t in range(n) for d in range(1, len(V)))
        require(actual[x] + extra[x] <= raw <= safe, "pointwise mixed and fifth comparisons")
        original += raw
        price += z + sum(H[d][t][x] * Y[d][t][x] for t in range(n) for d in range(1, len(V)))
        upper += safe
    require(sum(actual) <= original <= price <= upper, "projected overlap price")
    require(sum(actual) <= price - repriced <= price, "fifth edge comparison")
    return len(hit), neg, cuts, int(price < upper), uses, noslack, linked, *stricter


if __name__ == "__main__":
    rng = Random(173077)
    out = []
    for p, e, starts in [
        ((2, 3, 5, 7), (3, 1, 1, 1), (10, 13, 19, 25)),
        ((2, 3, 5, 7), (3, 2, 2, 1), (20, 25, 32)),
        ((2, 3, 5, 7, 11), (3, 1, 1, 1, 1), (21, 26, 37)),
    ]:
        for K in starts:
            for j in range(10):
                out.append(trial(Box(p, e), rng, K, j % 3 == 0))
    for pp in [(5, 2, 1, 1), (6, 2, 1, 1), (5, 2, 1, 1, 1)]:
        # Dense aligned rows force the safety cap at the 5-step to bind.
        out.append(trial(Box((2, 3, 5, 7, 11)[: len(pp)], pp), Random(5060), 21, True))
    count, negative, clipped, strict, fifth, cap, linked, base, later = map(sum, zip(*out))
    print("Finite CRT systems", len(out), "real points", count)
    print("Negative binary coefficients", negative, "clipped supports", clipped, "strict tests", strict)
    require(min(count, negative, clipped, strict) > 0, "nontrivial trials")
    print("Positive 5 payments", fifth, "partial payments", cap)
    require(fifth > 0 and cap > 0, "fifth examples")
    print(
        "Additional prefix prices",
        linked,
        "strict contributions",
        base + later,
        "base",
        base,
        "later",
        later,
    )
    require(min(linked, base, later) > 0, "dynamic examples")
    print("PASS binary, ternary and 5 comparisons on real fibres")
