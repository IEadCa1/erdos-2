"""Price one actual binary depth at a time, before replacing by upper labels.

The cancellation below uses the nonnegative support increments of an
actual marginal. Its uniform law is only needed on that marginal's first e
bits. The proof and the separate ternary term are in PREFIX.md.
"""

from baseline import F, S, fmt, require
from propagate import DEN
from contrast import baseline_increments
from initial import STANDARD


class SupportTree:
    """Weights a_p for an ordered suffix of the odd primes."""

    def __init__(self, block, skip=0):
        prob = F(1)
        self.rows = []
        for i, p in enumerate(block.odd):
            if i < skip:
                continue
            prob *= F(p - 1, p)
            self.rows.append((1 << i, 1 / (p * prob)))

    def out(self, t):
        for bit, c in self.rows:
            if t & bit:
                break
            yield t | bit, bit, c

    def check(self, block):
        for bit, c in self.rows:
            p = block.odd[bit.bit_length() - 1]
            mult = 1 + sum(a for _, _, a in self.out(bit))
            require(c * (p - 1) == mult, "telescoping factor")


class PrefixPrices:
    def __init__(self, k, depth, tables, block=STANDARD, detail=True):
        self.size = n = block.size
        self.depth = depth
        tree = SupportTree(block)
        tree.check(block)
        W = block.law(k)[0][::2][::-1]
        self.factors = [[] for _ in W]
        # The full miss coefficient is exact. Multipliers on the old
        # labels will be rounded down only after verifying sufficient room.
        cost = []
        for t in range(n):
            delta = F(0)
            for u, bit, c in tree.out(t):
                require(W[u] >= W[t], "support containment")
                delta += c * (W[u] - W[t])
                self.factors[t].append((bit, int(c * DEN)))
            require(0 <= delta < W[t], "signed miss price")
            cost.append(delta)
        self.credit = sum(d * F(row[0], 10**12) for d, row in zip(cost, tables[0][3]))
        m = block.masses(k, depth)
        self.grid = []
        for e in range(1, depth + 2):
            # At e>D the later group still prices old d<=D, and no other
            # old rows. At e<=D the pooled d>D rows have factor 2**e.
            shallow = block.zeta(
                [W[i] * sum((1 << min(e, d)) * m[d][i] for d in range(1, depth + 1)) for i in range(n)]
            )[::-1]
            deep = block.zeta([(W[i] * (1 << e) * m[-1][i] if e <= depth else F(0)) for i in range(n)])[
                ::-1
            ]

            def totals(v, t):
                return v[t] + sum(c * (v[t] - v[u]) for u, bit, c in tree.out(t))

            rates = []
            for t in range(n):
                limit = W[t] - cost[t]
                small = totals(shallow, t)
                large = totals(deep, t)
                require(min(small, large) >= 0, "assignment costs")
                first = min(DEN, int(DEN * limit / small)) if small else DEN
                rest = limit - F(first, DEN) * small
                last = min(DEN, int(DEN * rest / large)) if large else DEN
                require(
                    0 <= first <= DEN
                    and 0 <= last <= DEN
                    and first * small + last * large <= DEN * limit,
                    "prefix capacity",
                )
                rates.append((first, last))
            self.grid.append(rates)
            if detail:
                print("Later group", e, "restricted supports", sum(min(x) < DEN for x in rates), "of", n)
        if detail:
            print("Full binary miss deduction lower", fmt(self.credit, False))

    def price(self, i, j, amount):
        d, s = divmod(i, self.size)
        e, t = divmod(j, self.size)
        require(d < self.depth or e < self.depth, "unpriced pair")
        amp = DEN + sum(v for bit, v in self.factors[t] if bit & s)
        scale = self.grid[e][t][d == self.depth]
        return amount * amp * scale // (DEN * DEN)


def ternary_tree(k, tables, block=STANDARD, detail=True):
    """Recover the ternary part of every higher miss.

    Returns a signed saving (which can be discarded if negative) and
    the fractions of the odd-only bounds required to pay for it.
    """
    require(block.odd[0] == 3, "retained ternary prime")
    q = block.law(k)[0]
    n = block.size
    tree = SupportTree(block, 1)
    tree.check(block)
    low, high = baseline_increments(tables, block)
    keep = [F(0)] * n
    b = [q[2 * (block.full ^ (t | 1)) + 1] for t in range(n)]
    depth = 16
    # The same upward-rounded integer table is used for a support and
    # its deletions. A difference therefore sums the desired positive rows.
    loads = [
        block.zeta([(-(-x * S // 1) if i else 0) for i, x in enumerate(row)])
        for row in block.masses(k, depth)
    ]
    value = F(0)
    for t in range(0, n, 2):
        out = list(tree.out(t))
        if t:
            pbit = t & -t
            prev = t ^ pbit
            coef = next(c for u, g, c in tree.out(prev) if g == pbit)
            active = sum((c for u, g, c in out), F(0))
            # Alternatively keep the entire base inequality, justified
            # by the monotone link even if a lower endpoint is zero.
            hi = coef * high[prev | 1]
            keep[t | 1] = min(F(1), max(F(0), hi / low[t | 1] - active)) if low[t | 1] else F(1)
        if not out:
            continue
        delta = sum(c * (b[u] - b[t]) for u, bit, c in out)
        require(delta >= 0, "ternary base")
        mask = block.full ^ (t | 1)

        def load(row):
            return row[mask] + sum(c * (row[mask] - row[mask ^ bit]) for u, bit, c in out)

        run = clip = F(0)
        for d, row in enumerate(loads[:-1]):
            run += load(row) * (1 << d)
            clip += max(F(0), run - S) / (1 << min(d + 1, depth))
        clip += load(loads[-1])
        gain = delta - clip / S
        value += gain * (low[t | 1] if gain >= 0 else high[t | 1])
    if detail:
        print("Full ternary miss deduction lower", fmt(max(F(0), value), False))
    return max(F(0), value), keep
