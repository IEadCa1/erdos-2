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
    require(block.last == 43 and k in (12391, 12394), "second pair profile")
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

    def pair(t, i):
        first = 3 * DEN if i & 3 == 1 else 0
        flat = 2 * DEN if not i & 3 else 0
        return [first + max(flat, 2 * y) for y in model.B[t | 1].get(i, (0, 0))]

    for s, charge in prices.items():
        j = s + 4
        u = s + 5
        w[j >> 1] += reach[s]
        if not charge:
            continue
        plain = sum((a * (W[v + 4] - W[j]) for v, bit, a in tree.out(s)), F())
        s1 = load_arrays(model, W, qp, 3, t5, s) - 2 * hold[(s + 2) >> 1] / 3
        s2 = load_arrays(model, W, qp, 3, t5, j) - 2 * hold[(j + 2) >> 1] / 3
        from variable_mark import improve

        s1 += improve(model, W, s, hold)
        s2 += improve(model, W, j, hold)
        z = W[j] - W[u] / 3 - 2 * W[j + 3] / 15 - 2 * w[j >> 1] / 3
        if min(s1, s2, z) <= 0:
            continue
        g = F(3, 2) * min(s1, s2) * z / W[j + 3]
        require(plain >= 0, "ordinary transfer cost")
        tilt = 1 - F(isqrt(up(DEN * DEN * plain / g)) + 1, DEN)
        if tilt <= 0:
            continue
        require((1 - tilt) ** 2 * g >= plain, "common order threshold")
        fees = [0] * 17
        for i in sub(block.full ^ s):
            a, b = pair(s, i)
            short = F(a, 3) / s1
            deep = F(b, 3) / s1
            if not i & 4:
                x, y = pair(j, i)
                v = F(DEN * (15 - 5 * (not i & 1) - 2 * (not i & 3)), 15) / z
                short = max(short, F(x, 3) / s2, v)
                deep = max(deep, F(y, 3) / s2, v)
            for r, bucket in enumerate(qp):
                fees[r] += bucket[i] * up(short if r < 3 else deep)
        from variable_mark import at_pair

        at_pair(model, s, s1, s2, fees)
        scaled = [up(v / tilt) for v in fees]
        co = F(3, 2) * g * tilt**2
        h = [charge * loss_factor(charge, co, scaled, e) for e in range(17)] + [F()]
        require(all(h[i] >= h[i + 1] >= 0 for i in range(17)), "decreasing prices")
        for e in range(17):
            r = (h[e] - h[e + 1] / 2) / (1 << e)
            upper = (means[u] * (e + 1) * slope - hi[u][E + 1 + e] - delta[u][e]) / unit
            require(upper >= 0, "restricted word price")
            out[e] += F(5, 4) * r * max(0, F(lo[u][e], unit) - upper)
    print(
        "Seventh mark before changes at 5 and 7",
        fmt(sum(out), False),
        "first rates",
        *[fmt(x, False) for x in out[:4]],
    )
    return sum(out), w
