"""Price the binary base and two parity measures of the ordered increment
from columns containing both 3 and 5. Use only edges with lesser depth one.
"""

from fractions import Fraction as F

from baseline import S, fmt, require, sub
from mixed_axes import DEN, up
from prefix import SupportTree


def calculate(block, tables, discount, W, offsets, k, last=3):
    n = block.size
    tree = SupportTree(block, 2)
    tree.check(block)
    require(
        k in (12397, 12398) and last in (1, 2, 3) and block.last == 43 and block.pool,
        "frontier",
    )
    masses = block.masses(k, 20)[1:]
    upper = [[up(x * w * S) for x, w in zip(row, W)] for row in masses]
    eligible = [sum(v[::4]) for v in upper]
    step = [
        sum(upper[d - 1][i] << d for d in range(1, last + 1)) if i % 4 == 0 else 0
        for i in range(n)
    ]
    cum = block.zeta(step)[::-1]
    (_, unit, slope, E, _), hi = tables[2]
    lo = tables[3][1]
    m = block.moments()
    extra = [F() for _ in offsets]
    for s in range(0, n, 4):
        u = s + 3
        for v, bit, a in tree.out(s):
            p = block.odd[bit.bit_length() - 1]
            require(a * (p - 1) >= 1, "transfer rate")
            amount = F(cum[u] - cum[v + 3], S)
            require(amount >= 0, "incoming candidates")
            extra[(s + 2) // 2] += amount / (p - 1)
            extra[(v + 2) // 2] += amount
    hold = [x + y for x, y in zip(offsets, extra)]
    limit = S * (W[3] - max(hold))
    require(limit > 0, "common room")
    loss = F(1)
    peak = 0
    for j, val in enumerate(eligible[:-1], 1):
        peak += val << j
        if peak >= limit:
            break
        if j >= last:
            loss = min(loss, F(sum(eligible[j:])) / (limit - peak))

    def avail(d):
        return max(F(), 1 - (1 << d) * loss)

    def top(i, d):
        return (m[i] * slope * (d + 1) - hi[i][E + 1 + d]) / unit

    def bot(i, d):
        return F(lo[i][d], unit)

    width = block.width
    bonus = [0] * (4 * width)
    req = []
    exposure = 0
    # A selected price can be thinned uniformly at every old-law draw.
    f0 = [int(avail(d) * S) for d in range(1, 5)]
    q = [[int(S * W[i] * masses[d][i]) for i in block.pool.old] for d in range(last)]
    for s in range(0, n, 8):
        u = s + 3

        def lower(d, u=u):
            return max(F(), bot(u, d) - top(u, d) + F(discount[u][d], unit))

        def upper(d, u=u, s=s):
            return top(u, d) - bot(s + 2, d) / 2 - bot(s + 1, d) / 4 + top(s, d) / 8

        base = lower(0)
        one = max(0, lower(1) - upper(0)) / 2
        total = F()
        for e in range(2, 13):
            total += avail(e) * max(0, lower(e) - upper(e - 1)) / (1 << e)
        layer = [int(base * S), int(one * S), int(total * S)]
        w = [0] * len(block.pool.old)
        for v, bit, a in tree.out(s):
            p = block.odd[bit.bit_length() - 1]
            amt = DEN // (p - 1)
            for i in sub(block.full ^ (v + 3)):
                j = block.pool.address[0][i | bit]
                if j < width - 1:
                    w[j] += amt
        room = 0
        for j, cost in enumerate(w):
            if not cost:
                continue
            for d in range(last):
                node = j + d * width
                z = q[d][j] * cost
                room += z
                bonus[node] += z * f0[d] * layer[0] // (S * S * DEN)
                h = z * f0[d] * layer[1] // (2 * S * S * DEN)
                if h:
                    req.append((node, s // 8, h))
                if d == 0:
                    h = z * layer[2] // (2 * S * DEN)
                    if h:
                        req.append((node, 1024 + s // 8, h))
        exposure = max(exposure, room)
    horizon = 2 * F(exposure, S * DEN) * F(145, 10**6)
    print(
        "Early marked base lower",
        fmt(F(sum(bonus), S), False),
        "conditional loss upper",
        fmt(loss),
        "largest combined protection",
        fmt(max(hold)),
    )
    print(
        "Extra parity requests",
        len(req),
        "constant lower",
        fmt(F(2 * sum(z for i, j, z in req), S), False),
        "extension correction upper",
        fmt(horizon),
        flush=True,
    )
    return bonus, req, horizon, hold
