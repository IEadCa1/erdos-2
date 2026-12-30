"""Pay only from the amount remaining above the unmarked transfer at 7."""

from fractions import Fraction as F
from math import isqrt

from baseline import S, fmt, require, sub
from mixed_axes import DEN, up
from prefix import SupportTree
from seven import load_arrays, loss_factor


def at_seven(block, tables, delta, W, hold, k, limit, model):
    # On a child replace the full shift by a single incoming shift.
    # This permits a nonnegative coefficient on every actual binary cell.
    require(
        block.last == 43 and k in (12376, 12377, 12384, 12385, 12389),
        "second pair profile",
    )
    tree = SupportTree(block, 3)
    tree.check(block)
    t5 = SupportTree(block, 2)
    t5.check(block)
    n = block.size
    qp = [[up(S * x * w) for x, w in zip(row, W)] for row in block.masses(k, 16)[1:]]
    reach = {i: F() for i in range(0, n, 8)}
    prices = reach.copy()
    w = hold.copy()
    for s in reach:
        for v, bit, a in tree.out(s):
            p = block.odd[bit.bit_length() - 1]
            amount = (1 - limit) * (W[v + 5] - W[s + 5])
            require(a * (p - 1) >= 1 and amount >= 0 and not reach[v], "seventh edge")
            reach[v] = amount
            prices[s] += amount / (p - 1)
    (_, unit, slope, E, _), hi = tables[2]
    lo = tables[3][1]
    means = block.moments()
    out = [F()] * 17
    natural = F()
    deficit = F()
    qp[:3] + [[sum(v) for v in zip(*qp[3:])]]

    uniform = getattr(model, "full_inheritance", False)

    def pair(t, i):
        first = (3000 if uniform else 3096) * DEN // 1000 if i & 3 == 1 else 0
        flat = 2 * DEN if not i & 3 else 0
        return [first + max(flat, 2 * y) for y in model.B[t | 1].get(i, (0, 0))]

    for s, charge in prices.items():
        j = s + 4
        u = s + 5
        w[j >> 1] += reach[s]
        if not charge:
            continue
        plain = sum((a * (W[v + 4] - W[j]) for v, bit, a in tree.out(s)), F())
        s1 = load_arrays(model, W, qp, 3, t5, s)
        s2 = load_arrays(model, W, qp, 3, t5, j)
        if not uniform:
            from carried import improve

            s1 += improve(model, W, s, hold) - 2 * hold[(s + 2) >> 1] / 3
            s2 += improve(model, W, j, hold) - 2 * hold[(j + 2) >> 1] / 3
        z = W[j] - W[u] / 3 - 2 * W[j + 3] / 15
        marked = W[u] - W[j + 3] / 5 - w[j >> 1]
        if min(s1, s2, z, marked) <= 0:
            continue
        from many import theta

        g = theta(model) * F(3, 2) * min(s1, s2) * z / W[j + 3]
        require(plain >= 0, "ordinary transfer cost")
        tilt = 1 - F(isqrt(up(DEN * DEN * plain / g)) + 1, DEN)
        if tilt <= 0:
            continue
        require((1 - tilt) ** 2 * g >= plain, "common order threshold")
        fees = [0] * 17
        coefficients = {}
        for i in sub(block.full ^ s):
            a, b = pair(s, i)
            short = F(a, 3) / s1
            deep = F(b, 3) / s1
            if not i & 4:
                x, y = pair(j, i)
                v = F(DEN * (15 - 5 * (not i & 1) - 2 * (not i & 3)), 15) / z
                yv = F(DEN * (1 if i & 1 else (5 if i & 2 else 4)), 5) / marked
                if uniform:
                    from full_inheritance import marked_load

                    yv = marked_load(i, model) / marked
                v = max(yv, v)
                short = max(short, F(x, 3) / s2, v)
                deep = max(deep, F(y, 3) / s2, v)
            if i in model.B[u]:
                coefficients[i] = [up(up(x) / tilt) for x in (short, deep)]
            for r, bucket in enumerate(qp):
                fees[r] += bucket[i] * up(short if r < 3 else deep)
        from carried import at_pair

        at_pair(model, s, s1, s2, fees)
        scaled = [up(v / tilt) for v in fees]
        co = min(F(3, 2) * g * tilt**2, g * marked / z)
        h = [charge * loss_factor(charge, co, scaled, e) for e in range(17)] + [F()]
        require(all(h[i] >= h[i + 1] >= 0 for i in range(17)), "decreasing prices")
        from fifth import clipped_mean

        h0 = h.copy()
        for later in range(1, 4):
            powers = [8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768]
            shadow = {den: scaled.copy() for den in powers}
            for i, (a, c) in model.B[u].items():
                for old in range(4):
                    raw = c if old == 3 else a
                    # At these 3-hit masks the 5 graph is absent, 7 is present,
                    # and there is no positive-depth shift.
                    require(model.grid[later][u] == (DEN, DEN), "unscaled hit")
                    free = raw * DEN - model.early_usage.keep(
                        i, u, old, later, raw * DEN
                    )
                    if not free:
                        continue
                    for den in powers:
                        change = min(
                            coefficients[i][int(old == 3)], free * 4 * den // (5 * DEN)
                        )
                        for m in range(3, 17) if old == 3 else [old]:
                            shadow[den][m] -= change * qp[m][i]
            for e in range(4, 17) if later == 3 else [later + 1]:
                for den, cost in shadow.items():
                    rate0 = 1 - 1 / (4 * den * co)
                    require(min(cost) >= 0, "nonnegative fees after lifting")
                    if rate0 > 0:
                        h[e] = max(
                            h[e],
                            clipped_mean(charge * den, rate0, [3 * x for x in cost], e)
                            / den,
                        )
        for e in range(17):
            r = (h[e] - h[e + 1] / 2) / (1 << e)
            upper = (means[u] * (e + 1) * slope - hi[u][E + 1 + e] - delta[u][e]) / unit
            require(upper >= 0, "restricted word price")
            bottom = max(0, F(lo[u][e], unit) - upper)
            natural += F(5, 4) * (h0[e] - h0[e + 1] / 2) * bottom / (1 << e)
            markedupper = (
                means[u] * (e + 1) * slope
                - hi[u][E + 1 + e]
                - model.restricted[1][u][e]
            ) / unit
            require(markedupper >= bottom, "joint upper")
            out[e] += F(5, 4) * r * (bottom if r >= 0 else markedupper)
            deficit = max(deficit, F(5, 4) * (h[e + 1] - 2 * h[e]))
    debit = deficit * F(145, 1000000)
    print(
        "Seventh unrestricted",
        fmt(natural, False),
        "extra after extension",
        fmt(sum(out) - debit - natural, False),
        "variation charge",
        fmt(debit),
    )
    print(
        "Seventh mark before changes at 5 and 7",
        fmt(sum(out), False),
        "first rates",
        *[fmt(x, False) for x in out[:4]],
    )
    return max(natural, sum(out) - debit), w
