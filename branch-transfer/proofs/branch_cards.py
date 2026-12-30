from collections import defaultdict

from baseline import F, fmt, require
from mixed_axes import DEN, up
from prefix import SupportTree
from triadic import root_intervals

FACTOR = (650, 48, 200, 48)


def factor(t):
    return FACTOR[t & 3]


LATER = (1, 5, 6, 7)


def levels(tables, b, pair, k, weights, y):
    low, hi = root_intervals(tables, b)
    (_n, scale, slope, e, _flag), above = tables[2]
    lower = tables[3][1]
    (head, one) = pair
    require(
        (list(head) == list(tables[3][0])) and len(one) == 8192 and e == 28,
        "first ternary slice",
    )
    m = b.moments()
    for t in range(4096):
        u = 2 * t + 1
        require(
            len(one[u]) == 29 and all(0 <= x <= z for x, z in zip(one[u], lower[u])),
            "slice",
        )
        base_0 = F(lower[u][0], 2 * scale)
        base_1 = (m[u] * slope - above[u][e + 1]) / (2 * scale)
        miss = F(lower[u - 1][0], 2 * scale)
        first = F(3 * one[u][0], 4 * scale)
        second = (
            F(3 * sum(x << (e - j) for j, x in enumerate(one[u])), scale << (e + 2))
            - first
        )
        rows = [
            (base_0, base_1, miss, first, 1, 5),
            (low[u] - base_0, hi[u] - base_1, low[u - 1] - miss, second, 6, 7),
        ]
        for left, right, absent, c, a, d in rows:
            require(
                right >= left >= 0 and absent >= 0 and 0 <= c <= right,
                "two binary slices",
            )
            y[a, t] = weights[t] * (right - c)
            y[d, t] = weights[t] * (c + 3 * (right - left) / 2 - absent / 2)
            require(min(y[a, t], y[d, t]) >= 0, "color slice signs")
    print(
        "Nominal eight-type caps",
        *(fmt(sum(y[d, t] for t in range(4096))) for d in range(8)),
        flush=True,
    )


class Split:
    def __init__(self, b, weights, old):
        rate = factor
        if getattr(old, "full_inheritance", False):
            from full_inheritance import trit_profile

            def rate(t):
                return trit_profile(old)[t & 3]

        tr = SupportTree(b, 1)
        tr.check(b)
        self.unit_rate = None
        if getattr(old, "full_first_power", False):
            self.unit_rate = [
                [(bit // 2, int(a * DEN)) for _, bit, a in tr.out(2 * t)]
                for t in range(4096)
            ]
        self.base = []
        self.coeff = []
        for t in range(4096):
            f = rate(t)
            c = F(f, 1000)
            row = []
            for v, bit, a in tr.out(2 * t):
                other = rate(v // 2)
                require(other <= f, "ordered fraction")
                c += a * (f - other) / 1000
                row.append((bit // 2, int(DEN * a * other / 1000)))
            self.base.append(int(DEN * c))
            self.coeff.append(row)
        self.ceil = [up(x * DEN) for x in weights]
        self.old = old
        self.money = [defaultdict(int) for j in range(4096)]

    def rate(self, g, h, s, t):
        if h not in LATER and g not in LATER:
            return self.old.rate(g, h, s, t)
        if g in LATER:
            require((g, h) == (1, 3), "reversed trit pair")
            g, h, s, t = h, g, t, s
        require(
            (g == 2 and h in (5, 7)) or (g == 3 and h in (1, 5)) or (g == 4 and h == 5),
            "common trit",
        )
        val = self.base[t] + sum(c for bit, c in self.coeff[t] if bit & s)
        if g == 3 and self.unit_rate is not None:
            # On a first-power even row only the deep suffix component
            # needs attenuation. This group uses no such component.
            val = DEN + sum(c for bit, c in self.unit_rate[t] if bit & s)
        return (val if g == 2 else 2 * val), self.ceil[t]

    def pay(self, kind, i, t, amount, slot):
        if kind in (0, 2):
            x = up(F(3 * DEN * amount, slot))
            self.money[t][i] = max(self.money[t][i], x)

    def reserves(self, labels, kappa):
        return [
            F(sum(v * (2 if labels[i][0] == 0 else 3) for i, v in r.items()), 2 * DEN)
            * c
            for r, c in zip(self.money, kappa)
        ]


def protect(model, reserved):
    return [x + F(factor(j), 3000) if j & 3 else x for j, x in enumerate(reserved)]
