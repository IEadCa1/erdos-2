"""Two real marked primes with unassigned pure rows.

Each LP round solves a finite relaxation and then computes the most
expensive admissible histogram by a count DP. A complete certificate
consists of the primal plan, the cuts used, and the LP dual prices.
"""

from dataclasses import dataclass
from fractions import Fraction as F

from adaptive import exact, optimizer, probabilities, require


@dataclass(frozen=True)
class Cell:
    at_p: int
    at_q: int
    at_both: int
    number: int = 1


@dataclass(frozen=True)
class Problem:
    p: int
    q: int
    first: F
    second: F
    groups: tuple[tuple[Cell, ...], ...]
    q_price: F
    full_price: F
    common: F = F()
    p_price: F = F()
    root: tuple[F, ...] = ()


@dataclass(frozen=True)
class Exposure:
    row: int
    g: int
    live: tuple[int, ...]
    peak: tuple[bool, ...]


@dataclass(frozen=True)
class Proof:
    value: F
    cuts: tuple[Exposure, ...]
    point: tuple[F, ...]
    dual: tuple[F, ...]


def validate(p):
    require(
        type(p.p) == type(p.q) == int and p.p >= 2 and p.q >= 2 and p.p != p.q,
        "block sizes",
    )
    require(1 <= exact(p.first) < p.p and 1 <= exact(p.second) < p.q, "rate caps")
    require(
        all(exact(x) >= 0 for x in (p.q_price, p.full_price, p.common, p.p_price)),
        "offer weights",
    )
    require(p.groups and all(p.groups), "nonempty root groups")
    if p.root:
        probabilities(p.root, len(p.groups))
    for cells in p.groups:
        for c in cells:
            require(
                type(c.number) == int
                and c.number > 0
                and all(type(x) == int and x >= 0 for x in (c.at_p, c.at_q, c.at_both)),
                "row counts",
            )
    return p


def cost(p, c, l):
    return max(0, p.q - c.at_q - l)


def term(p, l):
    if not l:
        return F(), F(1)
    return p.q_price - (1 - p.common) * l, min(p.second, F(p.q, l))


def separate(p, c, g, t, T, index):
    """Maximize the continuation excess over counts and the two linear pieces."""
    # A state stores the best value and one attaining histogram.
    limit = min(c.at_both, g * max(0, p.q - c.at_q))
    offers = {}
    for l in range(p.q + 1):
        k = cost(p, c, l)
        if k > limit:
            continue
        a, h = term(p, l)
        flag = a < 0 and T < h * t
        v = a * (1 if a >= 0 else h) * t if not flag else a * T
        if k not in offers or offers[k][0] < v:
            offers[k] = (v, l, flag)
    dp = {0: (F(), (), ())}
    for _ in range(g):
        nxt = {}
        for old, (val, digits, flags) in dp.items():
            for n, (v, l, flag) in offers.items():
                k = old + n
                if k <= limit and (k not in nxt or val + v > nxt[k][0]):
                    nxt[k] = (val + v, digits + (l,), flags + (flag,))
        dp = nxt
    value, digits, flags = max(dp.values(), key=lambda row: row[0])
    return value + (p.p_price * p.q * t if g else F()), Exposure(
        index, g, digits, flags
    )


def dot(row, x):
    return sum((v * x[j] for j, v in row.items()), F())


class Model:
    def __init__(self, p):
        self.p = validate(p)
        n = p.p * p.q
        self.bonus = 1 + n * (1 + p.q_price + p.p_price + p.full_price + p.common)
        nr = 1 if p.root else len(p.groups)
        self.obj = [self.bonus] * nr
        self.rows = [({i: F(1) for i in range(nr)}, F(1))]
        self.peak = len(self.obj)
        self.obj.append(-p.full_price)
        self.units = []
        for k, group in enumerate(p.groups):
            size = sum(c.number for c in group)
            j, w = (0, exact(p.root[k]) / size) if p.root else (k, F(1, size))
            for c in group:
                u = len(self.obj)
                self.obj.append(F(-c.number))
                choices = {}
                for g in range(max(0, p.p - c.at_p), p.p + 1):
                    if not g:
                        choices[g] = None
                        continue
                    t = len(self.obj)
                    choices[g] = t
                    self.obj.append(F())
                    h = min(p.first, F(p.p, g))
                    self.rows.extend(
                        [
                            ({t: F(-1), j: w}, F()),
                            ({t: F(1), j: -w * h}, F()),
                            ({t: F(1), self.peak: F(-1)}, F()),
                        ]
                    )
                self.units.append((c, j, w, u, choices))

    def price_cut(self, z):
        p = self.p
        require(type(z.row) == int and 0 <= z.row < len(self.units), "cell index")
        c, j, w, u, choices = self.units[z.row]
        require(
            type(z.g) == int and z.g in choices and len(z.live) == len(z.peak) == z.g,
            "live p-digits",
        )
        require(all(type(l) == int and 0 <= l <= p.q for l in z.live), "live q-digits")
        require(sum(cost(p, c, l) for l in z.live) <= c.at_both, "pure allocation")
        row = {j: p.p * p.q * w, u: F(-1)}
        if z.g:
            t = choices[z.g]
            row[t] = p.p_price * p.q
            row[self.peak] = F()
            for l, peak in zip(z.live, z.peak, strict=True):
                a, h = term(p, l)
                require(type(peak) == bool and (not peak or a < 0), "supporting plane")
                if peak:
                    row[self.peak] += a
                else:
                    row[t] += a if a >= 0 else a * h
        return row, F()

    def missing(self, x):
        p = self.p
        violated = []
        for i, (c, j, w, u, choices) in enumerate(self.units):
            bound = x[u] - p.p * p.q * w * x[j]
            for g, t in choices.items():
                value, z = separate(p, c, g, x[t] if g else F(), x[self.peak], i)
                row, _ = self.price_cut(z)
                require(dot(row, x) == value - bound, "DP agrees with cut")
                if value > bound:
                    violated.append(z)
        return violated

    def score(self, value):
        return (self.bonus - value) / (self.p.p * self.p.q)


def verify(p, cert):
    m = Model(p)
    x = cert.point
    y = cert.dual
    rows = m.rows + [m.price_cut(c) for c in cert.cuts]
    require(
        len(x) == len(m.obj)
        and len(y) == len(rows)
        and all(exact(v) >= 0 for v in (*x, *y)),
        "nonnegative LP variables",
    )
    require(
        dot(rows[0][0], x) == 1 and all(dot(a, x) <= b for a, b in rows),
        "primal constraints",
    )
    require(not m.missing(x), "unpriced occupancy histogram")
    agg = [F()] * len(x)
    rhs = F()
    for (a, b), t in zip(rows, y, strict=True):
        rhs += b * t
        for j, u in a.items():
            agg[j] += u * t
    require(all(a >= b for a, b in zip(agg, m.obj, strict=True)), "dual constraints")
    require(sum(xi * t for xi, t in zip(x, m.obj, strict=True)) == rhs, "duality gap")
    require(exact(cert.value) == m.score(rhs), "objective")
    return cert.value


def solve(p):
    m = Model(p)
    cuts = []
    simplex = optimizer()
    while True:
        val, x, y = simplex(m.obj, m.rows)
        new = m.missing(x)
        if not new:
            break
        for z in new:
            require(z not in cuts, "violated plane already included")
            cuts.append(z)
            m.rows.append(m.price_cut(z))
    cert = Proof(m.score(val), tuple(cuts), x, y)
    verify(p, cert)
    return cert


def example(sizes, free):
    def group(a):
        raw = (Cell(3, 0, 9, a), Cell(4, 0, 6, 3 - a))
        return tuple(x for x in raw if x.number)

    return Problem(
        5,
        7,
        F(5, 2),
        F(7, 3),
        tuple(map(group, sizes)),
        F(32, 13),
        F(7, 13),
        root=() if free else (F(1, len(sizes)),) * len(sizes),
    )


def demo():
    from itertools import combinations_with_replacement

    histograms = [z for z in combinations_with_replacement(range(4), 4) if sum(z) == 6]
    for free in (False, True):
        scores = []
        for z in histograms:
            p = example(z, free)
            cert = solve(p)
            scores.append(cert.value)
            print(
                "Weights",
                "free" if free else "fixed",
                "light counts",
                *z,
                "upper",
                cert.value,
                "cuts",
                len(cert.cuts),
            )
        expected = F(773, 780) if free else F(32759, 32760)
        require(max(scores) == expected, "robust game")
    print("PASS finite placement cuts, exact count DP and LP dual")


if __name__ == "__main__":
    demo()
