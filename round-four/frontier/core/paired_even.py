"""Old even rows participating in both the binary and trit comparisons."""

from fractions import Fraction as F
from collections import Counter
from math import prod
import gzip
from baseline import S, HERE, fmt, require
from mixed_axes import up

OLD = (3, 4, 8, 9)


def split_caps(block, cutoff, W, upper, new):
    # Both valuations equal one, before excluding the short moduli.
    w = [
        F(1, 6 * prod(p - 1 for j, p in enumerate(block.odd[1:]) if i >> j & 1))
        for i in range(4096)
    ]
    for n in range(6, cutoff, 6):
        r = n // 6
        if r % 2 == 0 or r % 3 == 0:
            continue
        mask = 0
        for k, p in enumerate(block.odd[1:]):
            if r % p == 0:
                mask |= 1 << k
                while r % p == 0:
                    r //= p
        if r == 1:
            w[mask] -= F(1, n)
    require(min(w) >= 0 and W[0] > 0, "valuations one")
    exact = block.masses(cutoff, 3)[1]
    for kind, t in sorted(new):
        m = 2 * t + 1
        require(kind in (8, 9) and m in block.pool.old, "new old vertex")
        amount = W[m] * (w[t] if kind == 8 else exact[m] - w[t])
        require(0 <= amount <= upper[kind - 5, t], "old class split")
        upper[kind, t] = amount
        upper[kind - 5, t] -= amount


def ordinary(kind, s, other, t):
    a = kind - 5 if kind in (8, 9) else kind
    b = other - 5 if other in (8, 9) else other
    return (a, b, s, t) if a <= b else (b, a, t, s)


def pair(s, t, g, h):
    require(0 <= s < 4096 and 0 <= t < 4096 and s != t and not s & t, "two old masks")
    require((g, h) in ((0, 0), (0, 1), (1, 0)), "one shallow binary depth")
    return (s, t, g, h) if s < t else (t, s, h, g)


class Pairs:
    def __init__(self, block, cutoff, W, filename, rates):
        require(
            block.last == 43 and block.pool and cutoff == 12375 and min(rates) >= 800,
            "paired scope",
        )
        self.block, self.cutoff, self.W = block, cutoff, W
        self.items = {}
        with gzip.open(HERE / filename, "rt", encoding="ascii") as f:
            tag, n, d, v = f.readline().split()
            n, d, v = map(int, (n, d, v))
            require(
                tag == "C90-two-old-1"
                and 0 <= n <= 1000000
                and 0 <= d <= 50000
                and v in (0, 1),
                "contact header",
            )
            self.share = d
            self.credit = v
            for _ in range(n):
                s, t, g, h, units = map(int, f.readline().split())
                key = pair(s, t, g, h)
                # Depth one precedes every larger binary depth. At a tie
                # the rate must fit either orientation on distinct masks.
                limit = rates[s] if g else rates[t] if h else min(rates[s], rates[t])
                require(key not in self.items and 0 < units <= 1000, "pair request")
                units = min(units, limit)
                self.items[key] = units
            require(not f.read().strip(), "contact file")
        self.retained = set(block.pool.old)
        self.cross = Counter()
        self.extra = 0

    def prepare(self, labels, cap, upper):
        self.new = set((a, t) for a, t in labels if a in (8, 9))
        # A missing member of a split is still charged as omitted mass.
        for s, t, g, h in self.items:
            self.new.update(((8, s), (8, t), (9, s), (9, t)))
        split_caps(self.block, self.cutoff, self.W, upper, self.new)
        self.top = [int(upper[v] * S) for v in labels]
        self.prices = {}
        self.rho = F(4, 1000)
        print(
            "Additional shallow vertices",
            len(self.new),
            "old-pair requests",
            len(self.items),
            "vacancy units",
            self.share,
            flush=True,
        )

    def tariff(self, a, b):
        i, s = a
        j, t = b
        require(
            i in OLD and j in OLD and (i in (3, 8) or j in (3, 8)), "one shallow trit"
        )
        require(
            (i if i >= 8 else i + 5, s) in self.new
            and (j if j >= 8 else j + 5, t) in self.new,
            "two split trit vertices",
        )
        key = pair(s, t, int(i < 8), int(j < 8))
        require(key in self.items, "qualifying binary contact")
        return 2 * self.items[key], 1000, key

    def use(self, i, j, key, h, cap):
        a, b = cap[i], cap[j]
        # Smallest sufficient cross price, rounded up in units 1/S.
        upper = -(-(3 * h * S * S) // (2 * a * b))
        require(0 <= upper <= up(F(self.items[key] * S, 1000)), "paired price ceiling")
        self.cross[key] = max(self.cross[key], upper)
        if self.credit:
            actual = min(a, self.top[i]) * min(b, self.top[j])
            self.extra += -(-h * (a * b - actual) // (a * b))

    def arrange(self, block, q, form):
        require(block is self.block and len(q) == 4 * block.width, "binary vertex list")
        spent = 0
        count = 0

        def ids(s, g):
            i = block.pool.address[0][2 * s + 1]
            require(i < block.width - 1, "retained contact")
            return [i] if not g else [i + block.width * j for j in (1, 2, 3)]

        for (s, t, g, h), u in self.cross.items():
            if not u:
                continue
            # Every term is nonpositive after subtracting its constant.
            for i in ids(s, g):
                for j in ids(t, h):
                    cost = -(-u * (q[i] + 1) * (q[j] + 1) // (2 * S * S))
                    form[min(i, j), max(i, j)] += cost
                    spent += 2 * cost
                    count += 1
        print(
            "Old parity contacts",
            count,
            "gross upper",
            fmt(F(spent, S)),
            "color rebate",
            self.credit,
            flush=True,
        )
        return spent

    def tax(self, j, v, coef, cap):
        k, t = v
        if k not in OLD or 2 * t + 1 not in self.retained:
            return F()
        # The clipped vacancy (cap-x)_+ has a signed unit cost.
        # Use either cap excess or capacity omitted, according to its sign.
        rate = max(-self.rho, min(F(self.share, 10**6), F(coef, cap)))
        self.prices[v] = rate
        if rate > 0:
            self.extra += up(rate * max(0, cap - self.top[j]))
        elif rate < 0:
            self.extra += up((-rate) * max(0, self.top[j] + 1 - cap))
        return rate

    def adjust(self, q, slack):
        out = slack.copy()
        width = self.block.width
        spent = 0
        rebate = 0
        for i, x in enumerate(q):
            if i % width + 1 < width and self.block.pool.old[i % width] % 2:
                t = self.block.pool.old[i % width] // 2
                r = max(
                    self.prices.get(
                        (k + 5 if (i < width and (k + 5, t) in self.new) else k, t), F()
                    )
                    for k in (3, 4)
                )
                charge = -(-(r.numerator * (x + (r > 0))) // r.denominator)
                out[i] -= charge
                spent += max(0, charge)
                rebate += max(0, -charge)
        print(
            "Potential vacancy charges",
            fmt(F(spent, S)),
            "rebates",
            fmt(F(rebate, S), False),
            flush=True,
        )
        return out
