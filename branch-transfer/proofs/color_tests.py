"""True ternary classes in small CRT products, and price calculations.

The tests use the same old and later assignments for the binary price,
the protected charges at 5 and 7, and the additional ternary terms.
Every comparison below uses integers or fractions.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random

from baseline import S, require
from mixed_tests import Box
from potentials import grouped, protected_value
from triadic import three_colors


def check_old(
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
    tree,
    trans,
    rootcost,
    dist,
    universe,
    actual_survival,
):
    sizes = box.mods
    n = box.size
    theta = lam * only_A / universe / W[1]
    require(W[0] / W[1] <= theta <= 1, "normalization")
    stat = Counter()
    mask = [r[2] >> 1 for r in old]
    c = [r[1][1] % 3 for r in old]
    anchor = [i for i, r in enumerate(old) if not r[2] & 1 and r[4][1] == 1]
    weights = [
        lam * sum(assigned[i, x] for x in range(sizes[0])) / universe
        for i in range(len(old))
    ]
    r3 = Counter()
    evenfree = F(0)
    for i, r in enumerate(old):
        if r[2] & 2:
            r3[c[i]] += weights[i]
        if r[2] & 1 and not r[2] & 2:
            evenfree += W[mask[i] | 1] / r[3]
    require(
        sum(weights[i] for i, r in enumerate(old) if r[2] & 3 == 2)
        == theta * W[1] - W[0],
        "odd assignment identity",
    )
    for j, r in enumerate(old):
        if not r[2] & 2:
            continue
        loss = W[mask[j]] - r[3] * weights[j]
        neighbor = sum(
            (
                weights[i]
                for i in anchor
                if i < j and c[j] == c[i] and not (mask[i] & mask[j] & ~1)
            ),
            F(),
        )
        if not r[2] & 1:
            require(loss >= 3 * neighbor, "odd first-power multiplier")
            stat["odd"] += int(neighbor > 0)
        else:
            prior = sum(
                (
                    weights[i] * p[0][0]
                    for i, p in enumerate(old[:j])
                    if p[2] & 1
                    and not mask[i] & mask[j]
                    and r[1][0] % p[0][0] == p[1][0]
                ),
                F(),
            )
            require(
                loss >= prior + neighbor, "earlier binary and odd projections together"
            )
            stat["even"] += int(neighbor > 0)
            stat["combined"] += int(neighbor > 0 and prior > 0)
    cap = Counter()
    z = Counter()
    for t in range(0, n, 2):
        cap[t] = 1 - theta + sum(weights[i] for i in anchor if not mask[i] & t)
        for cc in range(3):
            z[t, cc] = (1 - theta) * W[t | 1] + sum(
                weights[i] for i in anchor if c[i] == cc and not mask[i] & t
            )
            for x, y in product(range(sizes[0]), range(cc, sizes[1], 3)):
                R = W[t | 1] - sum(
                    lam * assigned[i, x] * sizes[0] / universe
                    for i, r in enumerate(old)
                    if r[2] & 1 and not mask[i] & (t | 1)
                )
                require(
                    0 <= z[t, cc] <= cap[t]
                    and z[t, cc] <= R - actual_survival[t, (x, y)],
                    "survival debit",
                )
                stat["caps"] += 1
    fully = Counter()
    for es in product(*(range(h + 1) for h in box.powers)):
        mask0 = sum(1 << i for i, e in enumerate(es[1:]) if e)
        fully[mask0] += rootcost(-1, (), es) * prod(arr[e] for arr, e in zip(dist, es))

    actual = Counter()
    clipped = Counter()
    mcap = Counter()
    rawbase = F(0)
    nestedbase = F(0)
    paid = F(0)
    charged = F(0)
    for t in range(0, n, 2):
        before = sum(f[0][t, (x,)] for x in range(sizes[0])) / sizes[0]
        require(before <= fully[t], "mixed order")
        rawbase += before / 2
        nestedbase += fully[t] / 2
        mcap[t] = fully[t | 1] - fully[t] / 2
        for x, y in product(range(sizes[0]), range(sizes[1])):
            v = f[1][t, (x, y)] - base[1][t, (x,)]
            require(v >= 0, "real contribution")
            actual[t, y % 3] += v / (sizes[0] * sizes[1])
            paid += z[t, y % 3] * trans[t, (x, y)] / (sizes[0] * sizes[1])
        raw = sum(actual[t, h] for h in range(3))
        require(raw <= fully[t | 1] - before / 2 and mcap[t] >= 0, "conditional upper")
        gap = max(F(0), raw - mcap[t])
        stat["clipped"] += int(gap > 0)
        for cc in range(3):
            # Greedy removal, deliberately nonuniform in the colors.
            drop = min(actual[t, cc], gap)
            clipped[t, cc] = actual[t, cc] - drop
            gap -= drop
            source = z[t, cc] - sum(
                a * (z[u, cc] - z[t, cc]) for u, _, a in tree.out(t)
            )
            require(source >= 0, "positive transformed charge")
            charged += actual[t, cc] * source
    require(paid == charged, "one transpose across the first ternary label")
    for cc in range(3):
        require(
            lam * surviving[cc] / universe >= (theta * W[1] - evenfree) / 3 - r3[cc],
            "actual survivor pressure",
        )
        require(
            lam * conditional[cc] / universe
            <= rawbase + sum(actual[t, cc] for t in range(0, n, 2))
            <= nestedbase + sum(clipped[t, cc] for t in range(0, n, 2)),
            "per-color truncation",
        )
        stat["pressure"] += 1
    # Alternate pressure bound. Keep the miss coefficient on the
    # integrated test but the hit coefficient on each real color.
    baseline = F()
    weighted = [F() for _ in range(3)]
    for t in range(0, n, 2):
        hit = W[t | 1] - sum(a * (W[u | 1] - W[t | 1]) for u, _, a in tree.out(t))
        miss = W[t] - sum(a * (W[u] - W[t]) for u, _, a in tree.out(t))
        require(0 < hit <= 1 and 0 < 3 * miss - hit <= 2, "two signed coefficients")
        baseline += 3 * miss * fully[t] / 2 + hit * sum(clipped[t, r] for r in range(3))
        for cc in range(3):
            weighted[cc] += hit * (fully[t] / 2 + clipped[t, cc])
        for j, p in enumerate(box.odd):
            if j == 0 or (1 << j) & t:
                continue
            for cc in range(3):
                require(
                    (p - 1) * actual[t | (1 << j), cc] >= actual[t, cc],
                    "color monotonicity on every parent",
                )
                stat["parents"] += 1
    require(
        all(lam * conditional[c] / universe <= weighted[c] for c in range(3)),
        "weighted per-color cap",
    )
    require(
        lam * sum(conditional.values()) / universe <= baseline <= sum(weighted),
        "integrated coefficient and clipped increments",
    )
    free_assigned = sum(weights[i] for i, r in enumerate(old) if r[2] & 3 == 1)
    require(
        lam * sum(surviving.values()) / universe + sum(r3.values())
        == theta * W[1] - free_assigned,
        "aggregate free mass identity",
    )
    stat["aggregate"] += 1
    return cap, z, stat


def palettes():
    from seven_tests import test

    rng = Random(10211)
    counts = Counter()
    for shape, choices in [
        ((2, 1, 1, 1, 1), (9, 15, 20)),
        ((1, 2, 1, 1, 1), (10, 17)),
        ((1, 1, 2, 1, 1), (11, 24)),
        ((1, 1, 1, 2, 1), (18, 31)),
        ((1, 1, 1, 1, 1, 1), (14, 29)),
    ]:
        box = Box((2, 3, 5, 7, 11, 13)[: len(shape)], shape)
        for k in choices:
            for align in (True, False):
                counts += test(box, rng, k, align, triadic=True)
    require(
        min(
            counts[x]
            for x in ("odd", "even", "combined", "extra3", "seventh", "eleven")
        )
        > 0,
        "need active anchor and prime payments",
    )
    print(
        "Aggregate pressure comparisons",
        counts["aggregate"],
        "colored parent tests",
        counts["parents"],
    )
    print(
        "Ternary CRT points",
        counts["points"],
        "pressure checks",
        counts["pressure"],
        "active anchors",
        counts["extra3"],
    )
    print(
        "Occurring odd, even, combined projections",
        counts["odd"],
        counts["even"],
        counts["combined"],
        "positive seven and eleven transfers",
        counts["seventh"],
        counts["eleven"],
    )


def product_test():
    rng = Random(675)
    cases = 0
    for n in (1, 2, 4, 8, 16):
        for _ in range(17):
            colors = [[rng.randrange(1, 10) for t in range(n)] for c in range(3)]
            bins = [rng.randrange(5) for t in range(n)]
            qty = [sum(s) for s in colors]
            m = min(qty)
            # Enforce two common upper demands exactly.
            for c in sorted(range(3), key=lambda c: qty[c])[1:]:
                colors[c][0] += max(qty) - qty[c]
            L = F(max(qty), 256)
            M = F(m, 256)
            d = [sum(v) * (S // 256) for v in zip(*colors)]
            w = [rng.randrange(1, 5) * (S // 256) for _ in range(n)]
            exact = F()
            for i in range(n):
                candidates = [
                    F(sum(y for t, y in enumerate(c) if not i & t), 256) for c in colors
                ]
                exact += F(w[i], S) * min(F(1, 10), *candidates)
            val, _, weight = three_colors(d, w, L * L * M, L)
            item, loss = protected_value(d, weight, L, M, bins, F(1, 800))
            require(max(val, item - loss) <= exact, "two ternary lower bounds")
            check = grouped(d, bins)
            enumerated = Counter()
            active = Counter()
            for i, j, k in product(range(n), repeat=3):
                e = i | j | k
                s = bins[i] + bins[j] + bins[k]
                enumerated[s, e] += d[i] * d[j] * d[k]
                active[s, e] += (
                    colors[0][i] * colors[1][j] * colors[2][k] * (S // 256) ** 3
                )
            for s, row in enumerate(check):
                for t, v in enumerate(row):
                    require(
                        v == enumerated[s, t] and v >= 6 * active[s, t],
                        "ordered color union",
                    )
            cases += 1
    print("Product-price tests", cases)


if __name__ == "__main__":
    palettes()
    product_test()
    print("PASS real ternary charges, simultaneous primes and both union estimates")
