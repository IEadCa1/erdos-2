"""Initial CRT blocks, with 31 through 47 as the last small prime."""

from functools import lru_cache
from baseline import F, O, prod, require, sub, law, root_mass


class Initial:
    def __init__(self, last, selection=None):
        require(last in (31, 37, 41, 43, 47), "unknown block")
        self.last = last
        self.odd = tuple(O) + tuple(t for t in (37, 41, 43, 47) if t <= last)
        self.primes = (2,) + self.odd
        self.size = 1 << len(self.odd)
        self.full = self.size - 1
        self.pool = None
        if selection is not None:
            from pooling import Pool

            self.pool = Pool(selection, self)

    @property
    def width(self):
        return self.pool.width if self.pool else self.size

    def zeta(self, values):
        require(len(values) == self.size, "zeta dimensions")
        v = values.copy()
        for j in range(len(self.odd)):
            for i in range(self.size):
                if i >> j & 1:
                    v[i] += v[i ^ (1 << j)]
        return v

    @lru_cache(None)
    def masses(self, k, depth):
        if self.last == 31:
            return root_mass(k, depth)
        base = [
            F(1, prod(p - 1 for j, p in enumerate(self.odd) if i >> j & 1)) for i in range(self.size)
        ]
        mass = [[x / (1 << e) for x in base] for e in range(depth + 1)]
        mass.append([x / (1 << depth) for x in base])
        for m in range(1, k):
            e = (m & -m).bit_length() - 1
            r = m >> e
            mask = 0
            for j, p in enumerate(self.odd):
                if r % p == 0:
                    mask |= 1 << j
                    while r % p == 0:
                        r //= p
            if r == 1:
                mass[min(e, depth + 1)][mask] -= F(1, m)
        require(min(map(min, mass)) >= 0 and not mass[0][0], "reciprocal mass")
        return mass

    @lru_cache(None)
    def law(self, k):
        if self.last == 31:
            return law(k)
        empty, active = self.masses(k, 0)
        w = [a for ab in zip(empty, active) for a in ab]
        n = len(w)
        q = [F(1)] * n
        for m in range(1, n):
            bit = m & -m
            a = m ^ bit
            q[m] = q[a] - sum(w[v | bit] * q[a ^ v] for v in sub(a))
        require(min(q) > 0, "avoidance")
        weights = []
        for v in range(n):
            u = n - 1 - v
            x = q[u]
            probability = F(1)
            for j, p in enumerate(self.primes):
                if v >> j & 1:
                    break
                probability *= F(p - 1, p)
                x -= (q[u ^ (1 << j)] - q[u]) / (p * probability)
            weights.append(x)
        require(0 < min(weights) <= max(weights) <= 1, "weights")
        return q, weights

    def moments(self):
        return [
            prod(
                (
                    F(2 * p - 1, p * (p - 1)) if mask >> j & 1 else F(p - 1, p)
                    for j, p in enumerate(self.odd)
                ),
                start=F(1),
            )
            for mask in range(self.size)
        ]

    def tables(self, k, top, bot, tail):
        q, w = self.law(k)
        (count, unit, lam, e, flag), hi = top
        (count2, unit2, lo_lam, e2, flag2), lo = bot
        require(
            (count, unit, e, flag, flag2) == (count2, unit2, e2, 0, 1)
            and 0 < lo_lam <= lam
            and (unit, e) == (10**11, 28),
            "headers",
        )
        require(len(hi) == len(lo) == self.size, "dimensions")
        J = base = m0 = low = F(0)
        margins = []
        bounds = [[], []]
        for i, (u, v, mean) in enumerate(zip(hi, lo, self.moments())):
            require(
                len(u) == 2 * e + 2
                and len(v) == e + 1
                and min(u) >= 0
                and all(0 <= a <= b for a, b in zip(v, u)),
                "price table",
            )
            sup = [((r + 1) * mean * lam - u[e + 1 + r]) / unit for r in range(e + 1)]
            require(all(a <= b * unit for a, b in zip(v, sup)), "root intervals")
            large = sum(sup[r] / (2 << r) for r in range(2, e + 1)) + mean * lam * (e + 3) / (
                unit * (2 << e)
            )
            bounds[0].append((sup[1] - F(v[0], unit)) / 2)
            bounds[1].append(large - F(v[1], 4 * unit))
            J += w[2 * i] * sup[0] / 2 + w[2 * i + 1] * (sup[1] / 4 + large)
            base += (w[2 * i] + w[2 * i + 1]) * sup[0] / 2
            m0 += F(v[0], unit)
            low += sum(w[2 * i + int(r > 0)] * F(v[r], unit * (2 << r)) for r in range(e + 1))
            vals = [max(0, v[r] - u[r - 1]) * 10 for r in range(1, e + 1)]
            margins.append([sum(x // (2 << j) for j, x in enumerate(vals))] + vals)
        from baseline import fmt

        print("Odd roots", count, "slope upper", fmt(F(lam, unit)))
        print("Q lower", fmt(q[-1], False), "odd survival lower", fmt(q[-2], False))
        print("Finite interval", fmt(low, False), fmt(J))
        print("Odd baseline with tail upper", fmt(base + tail))
        print("Available coefficient lower", fmt(1 - (base + tail) / q[-1], False))
        print("Gap upper", fmt(J + tail - q[-1]), flush=True)
        return (J + tail - q[-1], base + tail, m0, margins), bounds[0] + bounds[1], top, bot, tail


STANDARD = Initial(31)
LARGER = Initial(37)
