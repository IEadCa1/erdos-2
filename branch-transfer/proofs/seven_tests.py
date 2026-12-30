"""Exact checks of the simultaneous 3, 5 and 7 accounting in SEVEN.md.

Real assignments and actual continuation values are recomputed in the full
CRT product. Each marked error source also has a separate equality check.
"""

from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
from collections import Counter
from baseline import require, sub, S
from mixed_tests import Box
from mixed_axes import coefficients, DEN
from prefix import SupportTree
from seven import loss_factor


def mean(seq):
    data = list(seq)
    return sum(data) / len(data)


def weights(p, h):
    return [F(p - 1, p ** (i + 1)) for i in range(h)] + [F(1, p**h)]


def price(a, b):
    return a * a + b * b + a * b + 7 * max(0, a + 2 * b - 6)


def test(box, rng, k, align, triadic=False):
    bases = box.primes
    powers = box.powers
    mods = box.mods
    n = box.size
    levels = list(product(*(range(e + 1) for e in powers)))

    def row(es):
        v = tuple(p**u for p, u in zip(bases, es))
        residues = tuple(0 if align else rng.randrange(m) for m in v)
        s = sum(1 << j for j, u in enumerate(es) if u)
        return v, residues, s, prod(v), es

    def hit(r, pt):
        return all(j % m == v for j, m, v in zip(pt, r[0], r[1]))

    allowed = [F(0)] * (n * 2)
    old = []
    for es in levels:
        r = row(es)
        if r[3] >= k:
            allowed[r[2]] += F(1, r[3])
            if rng.randrange(8):
                old.append(r)
    old.sort(key=lambda r: r[0][0])
    if triadic:
        old.sort(key=lambda r: (int(r[0][0] > 1), r[0][0] if r[0][0] > 1 else r[0][1]))
    Q = [F(1)] * (n * 2)
    for m in range(1, 2 * n):
        b = m & -m
        t = m ^ b
        Q[m] = Q[t] - sum(allowed[s | b] * Q[s ^ t] for s in sub(t))
    require(min(Q) > 0, "old comparison")
    W = Q[::2][::-1]
    shallow = [F(0)] * n
    for r in old:
        if r[4][0] == 1:
            s = r[2] >> 1
            shallow[s] += 2 * W[s] / r[3]
    K, B = coefficients(box, W, shallow, False)
    # Include some short later columns, some on every axis, and varying
    # labels among ties to force true unweighted rearrangement losses.
    later = [
        (
            row(
                tuple(
                    0 if rng.randrange(5) < 2 else rng.randrange(u + 1) for u in powers
                )
            ),
            j % 2,
        )
        for j in range(46)
    ]
    for i in range(1, 4):
        for j in range(4):
            later.append((row(tuple(int(l == i) for l in range(len(mods)))), j % 2))
    if len(bases) == 6:
        # A small 11-only bundle: the last transfer has genuine targets.
        for j in range(5):
            later.append((row((0, 0, 0, 0, 1, 0)), j % 2))
    cells = [list(product(*(range(v) for v in mods[: j + 1]))) for j in range(4)]
    trees = {j: SupportTree(box, j) for j in range(4)}
    supp = {j: range(0, n, 1 << j) for j in range(4)}
    survivor = {j: Counter() for j in range(4)}
    true = Counter()
    assigned = Counter()
    odd = 0
    only_A = 0
    conditional = Counter()
    surviving = Counter()
    universe = prod(mods)
    for pt in product(*(range(v) for v in mods)):
        hits = [i for i, r in enumerate(old) if hit(r, pt)]
        if triadic:
            only_A += int(all(old[i][2] & 3 for i in hits))
            surviving[pt[1] % 3] += int(not hits)
        if not hits or old[hits[0]][2] & 1:
            odd += 1
        if hits:
            assigned[hits[0], pt[0]] += 1
        else:
            active = [side for r, side in later if hit(r, pt)]
            true[pt[0]] += price(len(active) - sum(active), sum(active))
            if triadic:
                conditional[pt[1] % 3] += price(len(active) - sum(active), sum(active))
        for j in range(4):
            for t in supp[j]:
                if all((old[i][2] >> 1) & t for i in hits):
                    survivor[j][t, pt[: j + 1]] += 1
    lam = W[0] * universe / odd
    surv = {
        j: {
            (t, v): lam * survivor[j][t, v] * len(cells[j]) / universe
            for t in supp[j]
            for v in cells[j]
        }
        for j in range(4)
    }

    # Independent conditional summation, with suffix powers nested.
    def rootcost(j, v, es):
        state = [0, 0]
        for r, c in later:
            if hit(r, v) and all(a <= b for a, b in zip(r[4][j + 1 :], es)):
                state[c] += 1
        return price(*state)

    f = {}
    base = {}
    real = {}
    ordered = {}
    trans = {}
    signed = {}
    upper = {}
    slip = {}
    dist = [weights(p, h) for p, h in zip(bases, powers)]
    for j in reversed(range(4)):
        values = {(t, v): F(0) for t in supp[j] for v in cells[j]}
        histories = list(product(*(range(h + 1) for h in powers[j + 1 :])))
        for es in histories:
            t = sum(1 << (l + j) for l, u in enumerate(es) if u)
            weight = prod(dist[l + j + 1][u] for l, u in enumerate(es))
            for v in cells[j]:
                values[t, v] += weight * rootcost(j, v, es)
        f[j] = values
        signed[j] = {}
        for t in supp[j]:
            for v in cells[j]:
                s = surv[j][t, v]
                signed[j][t, v] = s - sum(
                    a * (surv[j][u, v] - s) for u, _, a in trees[j].out(t)
                )
        upper[j] = {
            x: sum(
                signed[j][t, v] * values[t, v]
                for t in supp[j]
                for v in cells[j]
                if v[0] == x
            )
            / prod(mods[1 : j + 1])
            for x in range(mods[0])
        }
    for j in range(1, 4):
        p = bases[j]
        bit = 1 << (j - 1)
        base[j] = {}
        real[j] = {}
        ordered[j] = {}
        trans[j] = {}
        slip[j] = {}
        for t in supp[j]:
            u = t | bit
            for v in cells[j - 1]:
                b = f[j - 1][t, v] * p / (p - 1)
                value = mean(f[j][t, v + (z,)] for z in range(mods[j])) - b
                y = f[j - 1][u, v] - b / p
                require(0 <= value <= y, "ordered increment")
                base[j][t, v] = b
                real[j][t, v] = value
                ordered[j][t, v] = y
                for z in range(mods[j]):
                    w = v + (z,)
                    g = f[j][t, w] - b
                    h = g * (1 + sum(a for _, _, a in trees[j].out(t)))
                    if t:
                        a = t & -t
                        r = t ^ a
                        amt = next(c for _, b0, c in trees[j].out(r) if b0 == a)
                        h -= amt * (f[j][r, w] - base[j][r, v])
                    require(h >= 0, "signed transpose")
                    trans[j][t, w] = h
                d = surv[j - 1][u, v]
                loss = mean(
                    (d - surv[j][t, v + (z,)]) * trans[j][t, v + (z,)]
                    for z in range(mods[j])
                )
                diff = sum(
                    (
                        a * (surv[j - 1][t1 | bit, v] - d)
                        for t1, _, a in trees[j].out(t)
                    ),
                    F(0),
                )
                require(loss >= 0 and diff >= 0, "survival and support losses")
                slip[j][t, v] = loss + d * (y - value) + diff * value
        for x in range(mods[0]):
            total = sum(
                slip[j][t, v] for t in supp[j] for v in cells[j - 1] if v[0] == x
            ) / prod(mods[1:j])
            require(total == upper[j - 1][x] - upper[j][x], "identity (1)")
    counts = Counter()
    counts["points"] = universe
    # Optional independent test with (2) of TRIADIC.md charged on every
    # support, including both intermediate rearrangements.
    cap3 = Counter()
    z3 = Counter()
    if triadic:
        from color_tests import check_old

        cap3, z3, stats = check_old(
            box,
            old,
            W,
            lam,
            assigned,
            only_A,
            conditional,
            surviving,
            f,
            base,
            trees[1],
            trans[1],
            rootcost,
            dist,
            universe,
            surv[1],
        )
        counts += stats
    for x in range(mods[0]):
        I = lam * true[x] * mods[0] / universe
        require(I <= upper[3][x], "first arrangement on the larger primes")
        X = [
            lam * mods[0] * assigned[i, x] / universe if r[2] & 1 else F(0)
            for i, r in enumerate(old)
        ]
        R = [
            W[t] - sum(v for v, r in zip(X, old) if not (r[2] >> 1) & t)
            for t in range(n)
        ]
        C = [
            K[t]
            - sum(
                F(B[t][r[2] >> 1][r[4][0] > 1], DEN) * v
                for v, r in zip(X, old)
                if r[2] & 1 and not (r[2] >> 1) & t
            )
            for t in range(n)
        ]
        require(all(R[t] >= surv[0][t, (x,)] for t in range(n)), "binary lift")
        mixed = sum(C[t] * f[0][t, (x,)] for t in range(n))
        extra = sum(
            z3[t, y % 3] * trans[1][t, (x, y)] / mods[1]
            for t in supp[1]
            for y in range(mods[1])
        )
        if triadic:
            counts["extra3"] += int(extra > 0)
        no5 = F(0)
        for t in supp[3]:
            j = t | 4

            def forced(allow):
                # Active odd axes of order at most allow. Intermediate
                # coordinates are deleted, the axis at 7 is real or nested.
                miss = prod(F(p - 1, p) for p in bases[allow + 1 : 3])
                result = {}
                for v in cells[allow]:
                    if v[0] != x:
                        continue
                    y = (f[allow][j, v] - f[allow][t, v] / 6) / miss
                    true7 = F(0)
                    for es in product(*(range(h + 1) for h in powers[4:])):
                        if sum(1 << (k0 + 3) for k0, a in enumerate(es) if a) != t:
                            continue
                        prob = prod(dist[k0 + 4][z] for k0, z in enumerate(es))
                        # Direct computation on true labels at 7.
                        for z in range(mods[3]):
                            state = [0, 0]
                            for row0, c in later:
                                if (
                                    hit(row0, v)
                                    and not any(row0[4][allow + 1 : 3])
                                    and z % row0[0][3] == row0[1][3]
                                    and all(a <= b for a, b in zip(row0[4][4:], es))
                                ):
                                    state[c] += 1
                            true7 += prob * price(*state) / mods[3]
                    true7 -= f[allow][t, v] * 7 / (6 * miss)
                    require(0 <= true7 <= y, "true seven gain")
                    result[v] = (y, true7)
                return result

            steps = [forced(a) for a in range(3)]
            y0, v0 = steps[0][(x,)]
            heads = []
            for s in [t, j]:
                b = R[s | 3]
                r = R[s | 2]
                c = min(b, C[s | 1])
                d = sum((a * (R[u | 2] - r) for u, _, a in trees[2].out(s)), F(0))
                e = F(2, 3) * (c - cap3[s | 2]) - (b - r)
                y5 = (f[0][s | 2, (x,)] - f[0][s, (x,)] / 4) * F(3, 2)
                # Vary the rate of retained 5 payment in the strict cases.
                h = min(d, max(F(0), e))
                if k % 3 == 0:
                    h /= 2
                extra += h * y5
                no5 += h * y5
                heads.append(max(F(0), F(3, 2) * (e - h)))
            a = min(heads)
            b = R[j | 3]
            h = R[j | 1]
            own = sum((m * (R[r | 4] - R[j]) for r, _, m in trees[3].out(t)), F(0))
            gain = (
                min(
                    own,
                    a / b * max(0, R[j] - h / 3 - 2 * b / 15 - 2 * cap3[j] * F(1, 3)),
                )
                if b
                else F(0)
            )
            extra += gain * y0
            counts["seventh"] += int(gain * y0 > 0)
            counts["partial"] += int(gain < own and y0 > 0)
            counts["reserve"] += int(a > 0)
            counts["error"] += int(y0 > v0)
            for r in (1, 2):
                for v, (yp, vp) in steps[r - 1].items():
                    eprev = yp - vp
                    allnext = [v + (z,) for z in range(mods[r])]
                    for w in allnext:
                        yc, vc = steps[r][w]
                        require(
                            yc >= yp and vc >= vp and trans[r][j, w] == yc - yp,
                            "loss assigned by minimum",
                        )
                    S0 = sum(ordered[r][s, v] - real[r][s, v] for s in (t, j))
                    if r == 1:
                        S0 *= F(5, 4)
                    require(
                        S0 + mean(steps[r][w][0] - steps[r][w][1] for w in allnext)
                        >= F(bases[r] - 1, bases[r]) * eprev,
                        "exchange (4)",
                    )
            # The survival and rearrangement sources allocated to the two
            # passes on E5, with no part of (3) included here.
            if b:
                E0 = y0 - v0
                s3 = sum(ordered[1][s, (x,)] - real[1][s, (x,)] for s in (t, j))
                paid = s3 * a
                for y in range(mods[1]):
                    p = (x, y)
                    yr, vr = steps[1][p]
                    r = surv[1][j, p]
                    D = surv[1][j | 2, p]
                    s5 = sum(ordered[2][s, p] - real[2][s, p] for s in (t, j))
                    terms = []
                    for z in range(mods[2]):
                        w = p + (z,)
                        yc, vc = steps[2][w]
                        d = surv[2][j, w]
                        terms.append(d * (yc - vc) + (D - d) * (yc - yr))
                    first = mean(terms) + s5 * a
                    require(
                        first >= a / b * max(0, r - b / 5) * (yr - vr), "move through 5"
                    )
                    paid += (first + (h - r - z3[j, y % 3]) * (yr - y0)) / mods[1]
                qbar = surv[0][j, (x,)]
                require(
                    paid
                    >= (a / b)
                    * (qbar - h / 3 - 2 * b / 15 - 2 * cap3[j] * F(1, 3))
                    * E0,
                    "move through 3",
                )
        require(I + extra <= mixed, "joint 5 and 7 transfer")
        require(
            upper[3][x] + extra <= mixed, "before arranging remaining larger primes"
        )
        counts["both"] += int(extra > no5 > 0)
        if len(bases) == 6:
            # Only T empty has a child above 11. The 13 miss occurs
            # with probability 12/13. Compute the true 11 gain anew.
            def actual11(point):
                state = [0, 0]
                for j0, c0 in later:
                    if x % j0[0][0] != j0[1][0] or j0[3] & 46:
                        continue
                    if j0[3] & 16 and (point < 0 or point != j0[1][4]):
                        continue
                    state[c0] += 1
                return price(*state)

            v11 = F(sum(actual11(y) - actual11(-1) for y in range(11)) * 12, 13 * 11)
            h11 = (R[24] - R[8]) / 12
            y11 = (f[0][8, (x,)] - f[0][0, (x,)] / 10) * F(35, 16)
            require(0 <= v11 <= y11 and h11 >= 0, "11 comparison")
            require(
                upper[3][x] + extra + (R[8] - surv[0][8, (x,)]) * y11 <= mixed,
                "base at 11 unused",
            )
            require(I + extra + h11 * v11 <= mixed, "simultaneous 5,7,11 transfer")
            counts["eleven"] += int(h11 * v11 > 0)
    return counts


def hinge():
    rng = Random(901)
    total = 0
    for _ in range(500):
        D = rng.randrange(2, 7)
        groups = [
            [F(rng.randrange(12), 2 ** (j + 4)) for i in range(2**j)]
            for j in range(1, D + 1)
        ]
        g = F(rng.randrange(1, 46), 13)
        d = F(rng.randrange(1, 25), 251)
        loads = [-(-sum(v) * S * DEN // (1 << j)) for j, v in enumerate(groups, 1)] + [
            0
        ]
        actual = [
            min(d, g * max(0, 1 - sum(v[i % len(v)] for v in groups)) ** 2)
            for i in range(1 << D)
        ]
        for e in range(D + 1):
            floor = loss_factor(d, g, loads, e) * d
            for x in range(1 << e):
                require(mean(actual[x :: 1 << e]) >= floor, "conditional squared bound")
                total += 1
    print("Verified conditional quadratic bounds", total)


if __name__ == "__main__":
    rng = Random(97631)
    total = Counter()
    trials = 0
    for shape, starts in [
        ((2, 1, 1, 1, 1), [9, 17, 24, 30]),
        ((1, 2, 1, 1, 1), [15, 28]),
        ((1, 1, 2, 1, 1), [13, 24]),
        ((1, 1, 1, 2, 1), [18, 31]),
        ((1, 1, 1, 1, 1, 1), [14, 29]),
    ]:
        for cutoff in starts:
            for aligned in (False, True):
                total += test(
                    Box((2, 3, 5, 7, 11, 13)[: len(shape)], shape), rng, cutoff, aligned
                )
                trials += 1
    print("Models", trials, "real CRT points", total["points"])
    print(
        "Positive payments",
        total["seventh"],
        "partial",
        total["partial"],
        "joint",
        total["both"],
    )
    print(
        "Positive reserves",
        total["reserve"],
        "positive errors before the two passes",
        total["error"],
    )
    require(
        min(total[k] for k in ("points", "seventh", "both", "reserve", "error")) > 0,
        "nontrivial checks",
    )
    print("Additional positive 11 transfers", total["eleven"])
    require(total["eleven"] > 0, "positive 11 trials")
    hinge()
    print(
        "PASS simultaneous transfers at 5, 7 and higher primes, with true intermediate errors"
    )
