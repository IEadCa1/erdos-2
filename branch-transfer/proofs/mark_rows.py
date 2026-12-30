"""Parity laws for the initial list, a list with multiples of 15 removed,
and their ordered difference. Every term uses the same nominal horizon.
"""

from baseline import F, S, fmt, require
from mixed_axes import up


def rows(block, tables, mark, restricted):
    n = block.size
    base = block.width
    (_, unit, slope, E, _flag), hi = tables[2]
    lo = tables[3][1]
    moments = block.moments()
    latest = tables[0][3]
    current = block.pool.address[1]
    require(
        n == 8192 and base == 2048 and len(mark) == len(restricted) == n and E == 28,
        "marked dimensions",
    )

    def top(i, e):
        return (moments[i] * slope * (e + 1) - hi[i][E + 1 + e]) / unit

    def bot(i, e):
        return F(lo[i][e], unit)

    # The entries used on one side of a signed combination are rounded
    # in the direction making the resulting measure larger.
    def ordinary(i, j, positive):
        if current[i] >= base - 1:
            return []
        v = [F(latest[i][d], 10**12 << d) for d in (1, 2, 3)]
        v.append(max(F(), F(latest[i][0], 10**12) - sum(v)))
        upper = [(top(i, e) - bot(i, e - 1)) / (1 << e) for e in (1, 2, 3)]
        upper.append(tables[1][n + i] - v[1] - v[2])
        require(all(0 <= a <= b for a, b in zip(v, upper)), "binary boxes")
        raw = upper if positive else v
        return [
            ((4 + d) * base + current[i], raw[d]) for d in ([0] if not j else [1, 2, 3])
        ]

    def marked(t):
        u = t + 3

        def lower(d):
            return max(F(), bot(u, d) - top(u, d) + F(mark[u][d], unit))

        def upper(d):
            return min(
                top(u, d) - F(restricted[u][d], unit),
                top(u, d) - bot(t + 2, d) / 2 - bot(t + 1, d) / 4 + top(t, d) / 8,
            )

        a, z = lower(0), upper(0)
        b, y = lower(1), upper(1)
        amin = max(F(), (b - z) / 2)
        bmin = max(
            F(),
            sum((lower(e) / (2 << e) for e in range(2, 24)), F())
            + lower(24) / (1 << 24)
            - y / 4,
        )
        amax = (y - a) / 2
        bmax = (
            sum((upper(e) / (2 << e) for e in range(2, E + 1)), F())
            + moments[u] * slope * (E + 3) / (unit * (2 << E))
            - b / 4
        )
        require(0 <= amin <= amax and 0 <= bmin <= bmax, "marked bounds")
        return ((amin, amax), (bmin, bmax))

    # Store both signed orientations for the difference law.
    bounds = {}
    out = {}
    for t in range(0, n, 8):
        if current[t + 3] == base - 1:
            continue
        limits = marked(t)
        for j in (0, 1):
            w = 8 * base + 1024 * j + t // 8
            low, high = limits[j]
            v = ordinary(t + 3, j, True) + [(w, -low)]
            r = ordinary(t + 3, j, False) + [(w, -high)]
            bounds[j, t] = v, r

    def add(key, data):
        q = {}
        for x, a in data:
            q[x] = q.get(x, F()) + a
        nums = [(x, up(a * S)) for x, a in sorted(q.items()) if a]
        size = sum(z for x, z in nums)
        require(
            size >= 0 and key not in out and all(8192 <= x < 18432 for x, a in nums),
            "signed mark law",
        )
        if size > 0:
            out[key] = nums, size

    for (j, t), (v, r) in bounds.items():
        add((j, t, 0), v)
        for mode, i, mul in [(1, t + 2, 2), (2, t + 1, 4)]:
            p = ordinary(i, j, False)
            if p:
                add((j, t, mode), v + [(x, -k / mul) for x, k in p])
        for b, p in enumerate(block.odd):
            if t >> b & 1 and (j, t ^ (1 << b)) in bounds:
                a = bounds[j, t ^ (1 << b)][1]
                add((j, t, 3 + b), v + [(x, -k / (p - 1)) for x, k in a])
    print("Parity laws after a joint deletion", len(out), flush=True)
    return out


class Payments:
    """Each request pays for the norm of a verified nonnegative residual."""

    def __init__(self, filename, block, tables, mark, restricted):
        import gzip

        from baseline import HERE

        lookup = rows(block, tables, mark, restricted)
        self.bills = []
        with gzip.open(HERE / filename, "rt", encoding="ascii") as stream:
            require(
                stream.readline().strip() == "C90-joint-parity-1", "signed mark input"
            )
            for _ in range(2):
                count = int(stream.readline())
                require(0 < count <= len(lookup), "nonempty parity list")
                items = {}
                for _ in range(count):
                    j, s, mode, w = map(int, stream.readline().split())
                    key = j, s, mode
                    require(
                        key not in items and key in lookup and 0 < w < 1 << 49,
                        "permitted parity residual",
                    )
                    items[key] = w
                self.bills.append([(lookup[k], w) for k, w in items.items()])
            require(not stream.read().strip(), "end of signed prices")

    def insert(self, j, diagonal):
        from collections import Counter

        from haar import outer

        record = Counter()
        cost = 0
        for basis, h in self.bills[j]:
            outer(record, diagonal, h, basis, basis, False)
            cost += h
        print(
            "Paid marked signs", j + 1, len(self.bills[j]), "fee upper", fmt(F(cost, S))
        )
        return record, F(cost, S)
