"""Keep the odd-axis miss deductions on the actual binary coordinate.

The extra debit is derived in TRANSPORT.md. The standard option keeps all
pair capacities unchanged. The weighted option improves the price of selected
old-later pairs, at the cost of a smaller price on the deepest old group.
"""

from baseline import F, S, fmt, require
from initial import STANDARD

DEN = 10**9


def children(block, t):
    """Each nonempty support is a child exactly once."""
    for j, p in enumerate(block.odd):
        if (t >> j) & 1:
            break
        yield t | (1 << j), j, p


def constants(k, block):
    w = block.law(k)[0][::2][::-1]
    gain = [
        sum(((w[u] - w[t]) / (p - 1) for u, j, p in children(block, t)), F(0)) for t in range(block.size)
    ]
    require(all(0 <= v <= a for v, a in zip(gain, w)), "odd miss charges")
    return w, gain


def plain(k, tables, block=STANDARD, detail=True):
    """Choose the most profitable clipping cap among exact rational knots."""
    gap, _, _, tab = tables[0]
    require(gap >= 0, "negative initial excess")
    w, gain = constants(k, block)
    # B_i is a lower bound on the complete unweighted increment on support i.
    masses = [F(v[0], 10**12) for v in tab]
    items = sorted([(v / a, a * m) for v, a, m in zip(gain, w, masses)], reverse=True)
    active = F(0)
    for beta, y in items:
        active += y
        if active >= gap:
            break
    else:
        beta = F(0)
    total = sum(min(v, beta * a) * m for v, a, m in zip(gain, w, masses))
    net = total - beta * gap
    require(net >= 0, "negative extra debit")
    if detail:
        print("Clipping coefficient upper", fmt(beta), "clipped constant lower", fmt(total, False))
        print("Odd miss deduction lower", fmt(net, False))
    return net


class Transfer:
    def __init__(self, k, depth, tables, block=STANDARD, detail=True, penalty=0):
        N = block.size
        self.bound = depth * N
        self.size = N
        w = block.law(k)[0][::2][::-1]
        a = block.masses(k, depth)
        A = block.zeta([w[i] * sum((1 << d) * a[d][i] for d in range(1, depth + 1)) for i in range(N)])[
            ::-1
        ]
        require(all(0 <= v < u for v, u in zip(A, w)), "shallow assignments")
        require(isinstance(penalty, int) and 0 <= penalty < DEN, "penalty range")
        beta = F(penalty, DEN)
        self.keep = [DEN] * N
        self.add = [[] for _ in range(N)]
        raw = F(0)
        for t in reversed(range(N)):
            c = F(0)
            mark = {}
            for u, j, p in children(block, t):
                b = self.keep[u] // (p - 1)
                cost = w[u] - w[t] + A[t] - A[u]
                require(cost >= 0, "complement order")
                c += F(b, DEN) * cost
                mark[u] = (j, p, b, cost)
            room = w[t] - A[t]
            funded = room + beta * w[t]
            fraction = min(F(1), (room + beta * A[t]) / c) if c else F(1)
            c = d0 = F(0)
            for u, (j, p, b, cost) in mark.items():
                rate = int(b * fraction)
                require(0 <= rate * (p - 1) <= self.keep[u], "shared label budget")
                self.add[t].append((1 << j, rate))
                c += F(rate, DEN) * cost
                d0 += F(rate, DEN) * (w[u] - w[t])
            self.keep[t] = min(DEN, int((funded - c) * DEN / room))
            require(
                penalty <= self.keep[t] <= DEN and c <= beta * w[t] + F(DEN - self.keep[t], DEN) * room,
                "clipping budget",
            )
            raw += d0 * F(tables[0][3][t][0], 10**12)
        self.credit = raw - beta * tables[0][0]
        require(self.credit >= 0 and tables[0][0] >= 0, "gain")
        if detail:
            print(
                "Shallow assignment maximum upper",
                fmt(max(A)),
                "minimum transported fraction",
                fmt(F(min(self.keep), DEN), False),
            )
            print("Odd miss constant lower", fmt(raw, False), "clipping coefficient", fmt(beta))
            print("Odd miss deduction lower", fmt(self.credit, False))

    def price(self, i, j, amount):
        t = j % self.size
        if i >= self.bound:
            factor = self.keep[t]
        else:
            mask = i % self.size
            factor = DEN + sum(x for bit, x in self.add[t] if bit & mask)
        return amount * factor // DEN


def ternary(k, tables, block=STANDARD, detail=True):
    """A separate loss in the ternary insertion, paid by the 5-miss.

    Only the part of the 5-miss depending on the ternary coordinate is used.
    Lower powers of 2 were already accounted for in the binary certificate.
    """
    from contrast import baseline_increments

    require(block.odd[:2] == (3, 5), "order for the ternary term")
    q = block.law(k)[0]
    low, _ = baseline_increments(tables, block)
    depth = 16
    mass = block.masses(k, depth)
    full = block.full
    # U is the incidence upper bound after removal of 3 and T.
    # X restricts those rows further to ones containing the prime 5.
    # The conditional contribution of a row of depth d is 2**d / m.
    # Round the nonnegative row sums up on the same grid at all masks.
    rounded = [[-(-x * S // 1) for x in row] for row in mass]
    tablesU = [block.zeta([x if i else 0 for i, x in enumerate(row)]) for row in rounded]
    tablesX = [block.zeta([x if i & 2 else 0 for i, x in enumerate(row)]) for row in rounded]
    total = F(0)
    used = 0
    for t in range(0, block.size, 4):
        v = full ^ (t | 1)
        price = q[2 * (v ^ 2) + 1] - q[2 * v + 1]
        require(price >= 0, "ternary deletion")
        largest = 0
        # Units are 1/(4*S). First integrate the price through the last
        # retained prefix. Higher powers are added at their full mean.
        clip = F(0)
        for d in range(depth + 1):
            largest += (4 * tablesU[d][v] + tablesX[d][v]) << d
            clip += F(max(0, largest - 4 * S), 4 * S * (1 << min(d + 1, depth)))
        clip += F(4 * tablesU[-1][v] + tablesX[-1][v], 4 * S)
        if price > 4 * clip:
            used += 1
            total += low[t | 1] * (price / 4 - clip)
    if detail:
        print("Ternary insertion lower", fmt(total, False), "support pairs", used)
    return total


class LocalRates:
    """Different available deficit coefficients at different old supports."""

    def __init__(self, k, depth, tables, block=STANDARD, detail=True, fractions=None):
        from contrast import baseline_increments
        from baseline import sub

        q = block.law(k)[0]
        w = q[::2][::-1]
        low, high = baseline_increments(tables, block)
        # Retain enough of the original Q-ratio bound to pay for the
        # ternary term. Choosing to retain it when unused is also valid.
        local = []
        pool = tables[-1]
        for t, b in enumerate(high):
            if fractions is not None:
                keep = fractions[t]
                require(0 <= keep <= 1, "base mixing fraction")
            elif t & 3 == 3:
                keep = min(F(1), high[t ^ 2] / (4 * low[t])) if low[t] else F(1)
            else:
                keep = F(0)
            pool += keep * b * q[2 * (block.full ^ t) + 1]
            local.append(-(-S * (1 - keep) * b // 1))
        used = block.zeta(local)[::-1]
        ceiling = int((1 - pool / q[-1]) * S)
        self.ceiling = [ceiling - v for v in used] * (depth + 1)
        require(0 <= min(self.ceiling) <= max(self.ceiling) <= S, "local old rates")
        wu = [-(-x * S // 1) for x in w]
        wl = [int(x * S) for x in w]
        mass = block.masses(k, 0)[1]
        loss = F(0)
        for i, m in enumerate(mass):
            x = sum(local[t] * (wu[i | t] - wl[i]) for t in sub(block.full ^ i))
            require(x >= 0, "extra support allowance")
            loss += m * F(x, S * S)
        self.cost = loss
        if detail:
            print(
                "Minimum local coefficient lower",
                fmt(F(min(self.ceiling), S), False),
                "additional fee upper",
                fmt(loss),
            )
