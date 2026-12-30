"""Use the sum of assigned densities, uniformly over all binary points.

At one endpoint the incoming densities and the densities subtracted
from B have disjoint masks. One common binary depth can therefore pass
a fractional part of the remaining charge without any exceptional set.
"""

from fractions import Fraction as F

from baseline import S, fmt, require, sub
from mixed_axes import DEN, up
from prefix import SupportTree


def extended_shifts(block, tables, delta, W, offsets, k, model):
    require(
        k in (12376, 12377, 12384, 12385, 12389) and block.last == 43 and block.pool,
        "variable shifts",
    )
    n = block.size
    tr = SupportTree(block, 2)
    tr.check(block)
    scale = S * DEN
    D = 16
    weight = (
        F(4, 5) if k in (12376, 12377) else F(9, 10) if k == 12384 else F(976, 1000)
    )
    epsilon = F(154, 100000) if k in (12376, 12377, 12384) else F(123, 100000)
    X = block.masses(k, D)[1:]
    q = [[up(S * a * w) for a, w in zip(row, W)] for row in X]
    lo = [[int(a * w * S) for a, w in zip(row, W)] for row in X]
    sums = [block.zeta(v)[::-1] for v in q]
    # Shift and incoming costs as increments in the affine profiles.
    charges = {t: [0] * (D + 1) for t in range(0, n, 4)}
    gamma = [F(1), F(), F()]
    require(len(gamma) == 3 and all(0 <= x <= 1 for x in gamma), "propagated shares")
    outcharges = {key: [0] * (D + 1) for key in charges}
    fractions = {}
    peak = F()
    for t, inrow in charges.items():
        u = t + 3
        room = W[u] - W[0] - offsets[(t + 2) // 2]
        require(room >= 0, "room from old mass")
        require(
            W[u]
            - W[0]
            - offsets[(t + 2) // 2]
            + sum(
                (c * (1 - epsilon) * (W[v + 3] - W[3]) for v, bit, c in tr.out(t)),
                F(),
            )
            <= F(61, 1000),
            "uniform 5 error exposure",
        )
        peak = max(peak, room)
        edges = [(j, block.odd[bit.bit_length() - 1] - 1) for j, bit, c in tr.out(t)]
        inv = list(tr.out(t))
        width0 = sum((a for _, _, a in inv), F())
        for r in range(D):
            totals = [sums[r][u] - sums[r][j + 3] for j, _ in edges]
            require(all(x >= 0 for x in totals), "incoming levels")
            whole = sum(
                (F(h << (r + 1), S * b) for h, (j, b) in zip(totals, edges)), F()
            )
            carry = gamma[r] if r < 3 else F()
            if carry:
                x = sums[r][3] - sums[r][u]
                require(x >= 0, "cumulative incoming assignments")
                inrow[r] += up(DEN * carry * x * (1 + width0))
                more = sum((a * h for (j, bit, a), h in zip(inv, totals)), F())
                whole = whole * (1 - carry) + carry * F(2 << r, S) * (more + width0 * x)
            if k in (12376, 12377):
                # Every charge here carries alpha, including the cumulative
                # potential at the parent. The affine loads can still use one.
                whole *= weight
            rate = DEN if not whole else min(DEN, int(DEN * room / whole))
            require(rate >= 0 and (r >= 3 or rate == DEN), "first digits fit")
            if not rate:
                break
            require(r == 0 or rate <= fractions[t, r - 1], "nonincreasing depth shares")
            fractions[t, r] = rate
            room -= whole * rate / DEN
            for h, (j, b) in zip(totals, edges):
                if r >= 3:
                    inrow[r] += up(F(h * rate, b))
                    outcharges[t][r] += up(F(h * rate, b))
                charges[j][r] += up(h * rate * (1 - carry))
        require(room >= 0, "whole charge")
    # For the first three source depths the coefficient already
    # present on the 5-miss dominates the additional slope on its hit.
    for t in charges:
        for i, (a, d) in model.B[t | 1].items():
            if i & 2:
                continue
            add = sum(
                (rate for v, bit, rate in tr.out(t) if bit & i),
                F(),
            )
            require(a >= DEN * (1 + add), "unpriced outgoing allowance on the miss")
    model.outward = outcharges
    model.surcharge = charges
    model.prepayment = offsets.copy()
    model.reverse_spent = [F()] * len(offsets)

    (_, unit, slope, E, _), hi = tables[2]
    low = tables[3][1]
    m = block.moments()

    def top(i, d):
        return (m[i] * slope * (d + 1) - hi[i][E + 1 + d]) / unit

    def bot(i, d):
        return F(low[i][d], unit)

    width = block.width
    bonus = [0] * (4 * width)
    old_total = [up(S * x * w) for x, w in zip(block.masses(k, 3)[-1], W)]
    penalty = [0] * (4 * width)
    req = []
    exposure = 0
    pure = [0] * D
    for t in range(0, n, 8):
        u = t + 3

        def lower(d, u=u):
            return max(F(), bot(u, d) - top(u, d) + F(delta[u][d], unit))

        def upper(d, u=u, t=t):
            return min(
                top(u, d) - bot(t + 2, d) / 2 - bot(t + 1, d) / 4 + top(t, d) / 8,
                top(u, d) - F(model.restricted[0][u][d], unit),
            )

        base = int(lower(0) * S)
        one = int(max(0, lower(1) - upper(0)) * S / 2)
        # Add the positive-depth prices of lengths 2 through 24 before
        # enclosing either endpoint. Only length one needs an upper bound.
        series = (
            sum((lower(e) / (2 << e) for e in range(2, 24)), F())
            + lower(24) / (1 << 24)
            - upper(1) / 4
        )
        total = int(max(F(), series) * S)
        cost = [[0] * 4 for j in block.pool.old]
        for v, bit, a in tr.out(t):
            p = block.odd[bit.bit_length() - 1]
            require(a * (p - 1) >= 1, "child")
            for i in sub(block.full ^ (v + 3)):
                j = block.pool.address[0][i | bit]
                if j < width - 1:
                    for r, share in enumerate(gamma + [F()]):
                        cost[j][r] += int(
                            weight * DEN * ((1 - share) / (p - 1) + share * a)
                        )
        old = 0
        for j, rates in enumerate(cost):
            if not any(rates):
                continue
            i = block.pool.old[j]
            new = 0
            for r in range(D):
                if (t, r) not in fractions:
                    break
                node = j + min(r, 3) * width
                c = rates[min(r, 3)]
                z = lo[r][i] * c
                level = fractions[t, r]
                h = z * level * base // (S * DEN**2)
                bonus[node] += h
                pure[r] += h
                if r >= 3:
                    new += h
                    continue
                old += z
                h = z * one // (2 * S * DEN)
                if h:
                    req.append((node, t // 8, h))
                if not r:
                    h = z * total // (2 * S * DEN)
                    if h:
                        req.append((node, 1024 + t // 8, h))
            # Use the largest deep rate on the whole deficit of
            # this deep mask. A tail of entirely absent rows is allowed.
            if new:
                loss = up(F(old_total[i] * c * fractions[t, 3] * base, S * DEN**2))
                require(loss >= new, "absence")
                penalty[j + 3 * width] += loss - new
        exposure = max(exposure, old)
    horizon = 2 * F(exposure, scale) * F(145, 10**6)
    print(
        "Early marked base lower",
        fmt(F(sum(pure[:3]), S), False),
        "later base lower",
        fmt(F(sum(pure[3:]), S), False),
        "absence reserve",
        fmt(F(sum(penalty), S)),
        "largest room",
        fmt(peak),
    )
    print("Charges per binary depth", *[fmt(F(x, S), False) for x in pure])
    print(
        "Extra parity requests",
        len(req),
        "constant lower",
        fmt(F(2 * sum(z for i, j, z in req), S), False),
        "extension correction upper",
        fmt(horizon),
        flush=True,
    )
    return bonus, penalty, req, horizon


def at_five(model, t, v, light):
    extra = getattr(model, "outward", None)
    if extra is not None:
        require(len(extra[t]) == len(v) == len(light), "load dimensions")
        for d, x in enumerate(extra[t]):
            v[d] += 2 * x
            light[d] += 2 * x


def at_pair(model, t, alpha, beta, weights, light=None):
    extra = getattr(model, "surcharge", None)
    if extra is not None:
        require(len(extra[t]) == len(weights), "load dimensions")
        require(t % 8 == 0 and alpha > 0 and beta > 0, "incoming seven surcharge")
        for d, (x, y) in enumerate(zip(extra[t], extra[t + 4])):
            # At t+7 the surcharge is entirely incoming. Its sources
            # avoid 3 and 5 and t and meet 7. The normalized envelope
            # at t already spends at least two thirds / alpha on them.
            z = up(F(2, 3) * (x / alpha + y * max(F(), 1 / beta - 1 / alpha)))
            weights[d] += z
            if light is not None:
                light[d] += z


def improve(model, W, t, hold):
    h = t + 1
    j = t + 2
    u = t + 3
    a = W[j] - W[u] / 3
    b = 2 * model.K[h] / 3 - W[u] + W[j]
    k = j >> 1
    x = model.prepayment[k]
    y = model.reverse_spent[k]
    require(hold[k] == x + y, "two separate debits")
    result = min(a - 2 * x / 3, b - 2 * y / 3) - (min(a, b) - 2 * (x + y) / 3)
    require(result >= 0, "sharper fifth profile")
    return result
