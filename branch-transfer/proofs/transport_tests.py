"""Finite CRT models for the signed odd-axis terms and their cancellation."""

from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
from baseline import require, sub

ODD = (3, 5, 7)
ALL = (1 << len(ODD)) - 1
N = 1 + ALL
WIDTH = 8
ODD_POINTS = list(product(*(range(p) for p in ODD)))


def mask_product(s):
    return prod(p for j, p in enumerate(ODD) if s >> j & 1)


def children(s):
    prob = F(1)
    for j, p in enumerate(ODD):
        if (s >> j) & 1:
            break
        prob *= F(p - 1, p)
        yield (s | (1 << j), p, F(1, p) / prob)


def instance(k, rng, concentrate=False, prefix_test=None):
    # Only one digit on each odd prime is needed for this test. All old
    # candidate rows contribute to Q, including the missing ones.
    w = [F(0)] * (2 * N)
    old = []
    for d in range(4):
        for s in range(N):
            m = (1 << d) * mask_product(s)
            if m < k:
                continue
            w[2 * s + (d > 0)] += F(1, m)
            if rng.randrange(6):
                b = 0 if concentrate else rng.randrange(1 << d)
                a = tuple(rng.randrange(p) if s >> j & 1 else None for j, p in enumerate(ODD))
                old.append((d, b, s, a))
    Q = [F(1)] * (2 * N)
    for mask in range(1, 2 * N):
        x = mask & -mask
        rest = mask ^ x
        Q[mask] = Q[rest] - sum(w[v | x] * Q[rest ^ v] for v in sub(rest))
    require(min(Q) > 0, "polynomial")
    W = Q[::2][::-1]
    prob = [
        F(1, mask_product(t)) * prod(F(r - 1, r) for j, r in enumerate(ODD) if not (t >> j & 1))
        for t in range(N)
    ]
    require(sum(prob) == 1, "odd root law")

    def hits(x, y, row):
        d, b, s, a = row
        return x % (1 << d) == b and all(t is None or t == v for t, v in zip(a, y))

    def mass(row):
        d, b, s, a = row
        return W[s] / ((1 << d) * mask_product(s))

    old_hits = [
        [tuple(i for i, row in enumerate(old) if hits(x, y, row)) for y in ODD_POINTS]
        for x in range(WIDTH)
    ]
    survivors = sum(not any(old[i][0] == 0 for i in h) for h in old_hits[0])
    factor = W[0] / survivors
    # Pick one genuine shallow family on which to amplify prices.
    cutoff = 1
    A = [
        sum((mass(row) * (1 << row[0]) for row in old if 0 < row[0] <= cutoff and not row[2] & t), F(0))
        for t in range(N)
    ]
    require(all(a < b for a, b in zip(A, W)), "shallow bound")
    alpha = [F(1)] * N
    rates = [{} for _ in W]
    for t in reversed(range(N)):
        costs = F(0)
        for u, p, c in children(t):
            rates[t][u] = alpha[u] / (p - 1)
            costs += rates[t][u] * (W[u] - W[t] + A[t] - A[u])
        if costs > 0:
            h = min(F(1), F(7, 8) * (W[t] - A[t]) / costs)
            alpha[t] = 1 - costs * h / (W[t] - A[t])
            for u in rates[t]:
                rates[t][u] *= h

    # A nonlinear function of the number of active columns. Each column
    # has one fixed binary word and one fixed list of odd labels.
    later = []
    for _ in range(36):
        d = rng.randrange(4)
        s = rng.randrange(N)
        b = rng.randrange(1 << d)
        a = tuple(rng.randrange(p) if s >> j & 1 else None for j, p in enumerate(ODD))
        later.append((d, b, s, a))
    threshold = rng.randrange(2, 11)

    def value(u):
        return u + max(u - threshold, 0) ** 2

    # Build the fixed-price labels independently of the real survivors.
    price = [[F(0)] * WIDTH for t in range(N)]
    layers = [[[F(0)] * WIDTH for t in range(N)] for _ in range(4)]
    base = []
    for t in range(N):
        n = 0
        for d in range(4):
            words = [b for h, b, s, a in later if h == d and not (s & ~t)]
            m = n + len(words)
            if d == 0:
                base.append(value(m))
            elif words:
                v = F(value(m) - value(n), len(words)) * prob[t]
                for b in words:
                    for x in range(b, WIDTH, 1 << d):
                        price[t][x] += v
                        layers[d][t][x] += v
            n = m
    # Use the odd-only base and also test the independent loss from the
    # ternary-dependent part of a 5-miss, with the binary factor still real.
    odd_bound = F(0)
    for t in range(N):
        v = 2 * (ALL ^ t) + 1
        wt = Q[v]
        for child, p, c in children(t):
            wt -= c * (Q[2 * (ALL ^ child) + 1] - Q[v])
        odd_bound += prob[t] * base[t] * wt
    tertiary = F(0)
    for t in (0, 4):
        w = Q[2 * (ALL ^ (t | 1)) + 1]
        w2 = Q[2 * (ALL ^ (t | 3)) + 1]
        # Here the geometric ternary exponent is truncated at 1.
        m = prob[t | 1] * (base[t | 1] - base[t])
        clip = F(0)
        for e in range(4):
            h = F(0)
            for d, b, s, a in old:
                if d <= e and s and not (s & (t | 1)):
                    h += F(4 + int(bool(s & 2)), 4 * mask_product(s))
            clip += max(h - 1, F(0)) / 2 ** min(e + 1, 3)
        tertiary += m * max(F(0), (w2 - w) / 4 - clip)
    true_sum = restricted = real_avoid = F(0)
    neg = 0
    extra = 0
    first = [[] for _ in old]
    survival = []
    for x, hit in enumerate(old_hits):
        s = [factor * sum(not any(not (old[i][2] & t) for i in h) for h in hit) for t in range(N)]
        survival.append(s)
        z = [v - y for v, y in zip(W, s)]
        counts = [0] * len(old)
        for h in hit:
            if h and old[h[0]][0]:
                counts[h[0]] += 1
        for j, (d, b, _, _) in enumerate(old):
            if d and x % (1 << d) == b:
                first[j].append(counts[j] * factor)
        X = [F(0)] * N
        L = [F(0)] * N
        for t in range(N):
            for j, row in enumerate(old):
                if not row[2] & t:
                    X[t] += counts[j] * factor
                    if row[0] <= cutoff:
                        L[t] += counts[j] * factor
            require(0 <= L[t] <= X[t] <= z[t] <= W[t] and L[t] <= A[t], "old support")
        real = factor * sum(
            value(sum(hits(x, y, row) for row in later)) for y, h in zip(ODD_POINTS, hit) if not h
        )
        real_avoid += s[0]
        true_sum += real
        direct = upper = baseline = old_cost = strong = simple = F(0)
        beta = F(1, 13)
        for t in range(N):
            V = value(sum(not (sup & ~t) and x % (1 << d) == b for d, b, sup, _ in later))
            Y = price[t][x]
            require(0 <= prob[t] * (V - base[t]) <= Y, "ordered insertion")
            coeff = s[t] - sum(c * (s[u] - s[t]) for u, p, c in children(t))
            neg += int(coeff < 0)
            loss = W[t] - max(F(0), coeff)
            direct += coeff * prob[t] * V
            restricted += coeff * prob[t] * (V - base[t])
            upper += coeff * prob[t] * base[t] + max(F(0), coeff) * Y
            old_cost += X[t] * Y
            baseline += loss * Y
            bonus = clip = F(0)
            for u, p, c in children(t):
                require(Y <= (p - 1) * price[u][x], "link")
                bonus += rates[t][u] * (W[u] - W[t] + L[t] - L[u])
                clip += (W[u] - W[t]) / (p - 1)
            strong += (L[t] + alpha[t] * (X[t] - L[t]) + bonus) * Y
            simple += (X[t] + min(beta * W[t], clip) - beta * z[t]) * Y
        require(real <= direct <= upper, "conditional signed rearrangement")
        require(max(old_cost, strong, simple) <= baseline, "tree cancellation")
        extra += int(strong > old_cost)
    for group, row in zip(first, old):
        if group:
            require(
                max(group) == min(group) and group[0] <= mass(row) * (1 << row[0]), "uniform first hit"
            )
    require(
        true_sum <= restricted + real_avoid * (odd_bound - tertiary) / Q[-1],
        "simultaneous ternary reduction",
    )
    if prefix_test is not None:
        return prefix_test(
            Q,
            W,
            prob,
            old,
            first,
            later,
            value,
            base,
            layers,
            survival,
            odd_bound,
            true_sum,
            restricted,
            real_avoid,
            tertiary,
        )
    return neg, extra, int(tertiary > 0)


if __name__ == "__main__":
    rng = Random(3725)
    results = [instance(k, rng, i % 3 == 0) for k in (10, 13, 19, 25) for i in range(24)]
    n, e, r = map(sum, zip(*results))
    require(n > 0 and e > 0 and r > 0, "strict examples")
    print(
        "CRT models",
        len(results),
        "retained cells",
        len(results) * WIDTH,
        "real points",
        len(results) * WIDTH * len(ODD_POINTS),
    )
    print("Negative signed coefficients", n, "cells with larger transported debit", e)
    print("Models with a strict additional ternary deduction", r)
    print("PASS finite rearrangement and clipping tests")
