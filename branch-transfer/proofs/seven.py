"""One more odd coordinate before the binary price is taken.

This scalar payment uses the unused real rearrangements at 3 and 5.
It does not change the graph of the five-edges method. See SEVEN.md.
"""

from math import isqrt

from baseline import F, S, fmt, require, sub
from prefix import SupportTree
from propagate import DEN


def loss_factor(cap, multiplier, v, e):
    """Loads are in units (S * DEN)^-1. Pointwise cap and a squared profile."""
    require(min(v) >= 0 and 0 <= e < len(v), "load domain")
    if not 0 < cap <= multiplier:
        return F(0)
    maximum = 0
    after = sum(v)
    best = F(1)
    U = S * DEN
    for r, b in enumerate(v):
        if r >= e and maximum < U:
            distance = U - maximum
            disc = distance**2 - cap * U**2 / multiplier
            if disc >= 0:
                # eta = distance + sqrt(disc), rounded down
                den = distance + isqrt(int(disc))
                best = min(best, F(after << (e + 1), den))
        maximum += b << (r + 1)
        after -= b
    require(0 <= best <= 1, "squared profile")
    return 1 - best


def up(x):
    return -(-x // 1)


def load_arrays(model, W, qp, D, tr5, t):
    """Return pointwise headroom intercept at 5, with the price already used at 5 removed."""
    h, j, u = t | 1, t | 2, t | 3
    s = min(W[j] - W[u] / 3, 2 * model.K[h] / 3 - W[u] + W[j])
    rows = list(tr5.out(t))
    d = sum((c * (W[r | 2] - W[j]) for r, bit, c in rows), F(0))
    for i in sub(model.size - 1 - j):
        m = sum(int(c * DEN) for r, bit, c in rows if i & bit)
        d += F(m * sum(qp[r][i] << (r + 1) for r in range(D)), S * DEN)
    from many import theta

    if getattr(model, "full_inheritance", False):
        from full_inheritance import fifth_intercept

        return fifth_intercept(model, W, t, d, theta(model))
    return s - d / theta(model) if hasattr(model, "reorder") else s - d


def seven_credit(
    k, tables, block, model, detail=True, *, deep=False, spare=None, hold=None
):
    from fifth import FiveEdges

    require(
        isinstance(model, FiveEdges) and hasattr(model, "overlay"),
        "requires 5 price with edges",
    )
    W = block.law(k)[0][::2][::-1]
    K = model.K
    D, n = model.depth, block.size
    require(block.odd[:3] == (3, 5, 7), "block order")
    t5 = SupportTree(block, 2)
    tr = SupportTree(block, 3)
    tr.check(block)
    L = max(16, D)
    qp = [[up(S * x * w) for x, w in zip(row, W)] for row in block.masses(k, L)[1:]]
    qg = qp[:D] + [[sum(y) for y in zip(*qp[D:])]]
    (_, unit, slope, levels, _), hi = tables[2]
    low = tables[3][1]
    means = block.moments()

    def lower(t, e):
        if not e:
            return F(low[t][0], unit)
        return F(tables[0][3][t][e], 10**12 << e)

    def upper(t, e):
        head = (means[t] * slope * (e + 1) - hi[t][levels + 1 + e]) / unit
        if not e:
            return head
        return (head - F(low[t][e - 1], unit)) / (1 << e)

    subtotal = [F(0)] * (L + 1)
    additional = F(0)
    more = F()
    layered = k in (12376, 12377, 12384, 12385, 12389) and hold is not None
    from slopes import profiles, value

    def charges(t, i):
        first = (
            (
                (
                    3096
                    if layered and not getattr(model, "full_inheritance", False)
                    else 3000
                )
                * DEN
                // 1000
            )
            if i & 3 == 1
            else 0
        )
        flat = 2 * DEN if not i & 3 else 0
        return [first + max(flat, 2 * b) for b in model.B[t | 1].get(i, (0, 0))]

    for t in range(0, n, 16):
        j = t | 4
        rows = list(tr.out(t))
        d = sum((c * (W[r | 4] - W[j]) for r, bit, c in rows), F(0))
        if d == 0:
            continue
        require(d > 0, "positive coefficient")
        s = load_arrays(model, W, qp, D, t5, t)
        sj = load_arrays(model, W, qp, D, t5, j)
        z = W[j] - W[j | 1] / 3 - 2 * W[j | 3] / 15
        if hold is not None and not getattr(model, "full_inheritance", False):
            s -= 2 * hold[(t | 2) >> 1] / 3
            sj -= 2 * hold[(j | 2) >> 1] / 3
            if hasattr(model, "surcharge"):
                if layered:
                    from carried import improve
                else:
                    from variable_mark import improve
                s += improve(model, W, t, hold)
                sj += improve(model, W, j, hold)
            if not layered:
                z -= 2 * hold[j >> 1] / 3
        if min(s, sj, z) <= 0:
            continue
        from many import theta

        g = (theta(model) if layered else 1) * 3 * min(s, sj) * z / (2 * W[j | 3])
        v = [0] * (L + 1)
        lighter = [0] * (L + 1)
        coefficients = {}
        # Upper Lipschitz constant for the capped quadratic, in units of 1/DEN.
        lip = isqrt(int(4 * d * g * DEN**2)) + 1
        require(lip * lip >= 4 * d * g * DEN**2, "derivative bound")
        # The last profile is R_j-R_(j+3)/3-2R_(j+3+5)/15.
        # The two earlier profiles hold back the ENTIRE amount that is
        # eligible at 5, including the old-dependent part before clipping.
        rs = F(1, 3) / s
        rsj = F(1, 3) / sj
        rz = F(DEN, 15) / z
        for i in sub(block.full ^ t):
            a, b = charges(t, i)
            if i & 4:
                x, y = up(a * rs), up(b * rs)
            else:
                c, f = charges(j, i)
                r = up(rz * (15 - 5 * (not i & 1) - 2 * (not i & 3)))
                x, y = max(up(a * rs), up(c * rsj), r), max(up(b * rs), up(f * rsj), r)
            if spare:
                coefficients[i] = (x, y)
            raw = model.B[j].get(i, (0, 0))[1]
            change = min(y, 8 * raw * DEN // (15 * lip)) if deep else 0
            require(15 * lip * change <= 8 * raw * DEN, "unused depth price at 7")
            for e in range(L + 1):
                v[e] += qp[e][i] * (x if e < D else y)
                lighter[e] += qp[e][i] * (x if e < D else y - change)
        if layered:
            from carried import at_pair
        else:
            from variable_mark import at_pair
        at_pair(model, t, s, sj, v, lighter)
        allocation = (
            spare.loads(model, j, qp, qg, coefficients, v, 7, lip) if spare else {}
        )
        if layered:
            views = profiles(spare, model, j, qp, qg, coefficients, v, 7)
        # The price is subtracted only at j, which has no 5 transfer.
        # The sign check uses full masks, including the supports pooled later.
        for e in range(L + 1):
            gain = loss_factor(d, g, lighter if e > D else v, e) * d
            height = max(F(0), lower(j, e) - upper(t, e) / 6)
            if e:
                first, last = model.grid[min(e, D + 1) - 1][j]
                spent = sum(
                    sum(qg[r][i] << min(e, r + 1) for r in range(D)) * a * first
                    + ((qg[D][i] << e) * b * last if e <= D else 0)
                    for i, (a, b) in model.B[j].items()
                )
                room = K[j] - F(spent, S * DEN**2)
                require(room >= 0, "available sign")
                gain = min(gain, room * F(8, 15))
            if spare and e >= 2:
                light, space = allocation[min(e - 1, D)]
                improved = min(loss_factor(d, g, light, e) * d, gain + space * F(8, 15))
                if improved > gain:
                    additional += (improved - gain) * height * F(15, 8)
                    gain = improved
            if e and layered:
                (inc, _idx) = value(views[min(3, e - 1)], e, d, g, 7)
                fresh = min(inc, (views[min(3, e - 1)][1] + room) * F(8, 15))
                if fresh > gain:
                    step = (fresh - gain) * height * F(15, 8)
                    more += step
                    gain = fresh
            subtotal[e] += gain * height * F(15, 8)
    total = sum(subtotal)
    if detail:
        if spare:
            print("Unused prices at 7 lower", fmt(additional, False))
        print("7-miss transfer by depth", *[fmt(x, False) for x in subtotal])
        print("7-miss extra deduction lower", fmt(total, False))
    if layered:
        print("Additional slope payment at 7 lower", fmt(more, False), flush=True)
    return total
