"""Small integer and rational tests of the four-cutoff and secant calculations.
All tests here are separate from the full matrix constraints.
"""

from fractions import Fraction as F
from itertools import product
from random import Random

from baseline import require
from prefix_shift import DEN as D
from prefix_shift import choose
from secant_profiles import S


def fronts():
    n = win = 0
    for rates in product(range(6), repeat=3):
        for u in range(4):
            total = 5
            a, b, c = [max(rates[i:]) for i in range(3)]
            masses = [total - a, a - b, b - c, c + u]
            require(min(masses) >= 0 and sum(masses) == 5 + u, "partition")
            for i, r in enumerate(rates, 1):
                require(sum(masses[i:]) >= r + u, "restoration")
            charges = [
                (mass << (i + 1))
                + sum(other << j for j, other in enumerate(masses) if j > i)
                for i, mass in enumerate(masses)
            ]
            expected = [
                2 * total + 2 * b + 4 * c + 8 * u,
                4 * a + 4 * c + 8 * u,
                8 * b + 8 * u,
                16 * c + 16 * u,
            ]
            require(
                charges == expected
                and max(charges) >= 4 * max(a + u, 2 * (b + u), 4 * (c + u)),
                "prefix payments",
            )
            win += max(charges) < 16 * sum(masses)
            n += 1
    print("Four-level decompositions", n, "strict reductions", win)


def slopes():
    rng = Random(17391)
    n = clipped = 0
    for h in range(600):
        u = {}
        entries = []
        mass = []
        for i in range(11):
            u[0, i] = tuple(rng.randint(0, 10**6) for j in range(3))
            entries.append((i, i, rng.randint(1, D)))
            mass.append(S * rng.randint(1, 4000) // 10**6)
        v = sum(F(mass[i] * c, S * D) for i, j, c in entries)
        beta = F(sum(mass), S)
        free = 16 * beta + F(rng.randint(11, 900), 1000)
        hit = F(rng.randint(0, 80), 1000)
        leave = F(rng.randint(2, 350), 1000)
        alpha = rng.randint(D // 23, D)
        r, e, h0, share = choose(hit, free, leave, alpha, beta, v, entries, 0, mass, u)
        require(
            r >= 0 and h0 >= share >= 0 and 0 <= e <= alpha and r <= hit + free * e / D,
            "headroom",
        )
        out = [F() for _ in range(4)]
        for i, j, c in entries:
            x = F(mass[i] * c, S * D)
            t = (
                [F(h0, D)]
                + [F(share * max(u[0, i][a:]), D * 10**6) for a in range(3)]
                + [F()]
            )
            for a in range(4):
                out[a] += (t[a] - t[a + 1]) * x
        out[3] += beta * e / D
        for j, v0 in enumerate(out):
            require(
                v0 >= 0
                and (2 << j) * v0
                + sum(x * (1 << k) for k, x in enumerate(out) if k > j)
                <= r,
                "recomputed reserve",
            )
            if j:
                require(
                    r + (1 << (j - 1)) * sum(out[j:]) <= leave, "recomputed second sign"
                )
        n += 1
        clipped += int(share < D)
    require(0 < clipped < n, "both regimes")
    print("Repriced supports", n, "partial rates", clipped)


def tests():
    # H and A denote the two unscaled half-entry components in the
    # price. Compare a contact and the separated quadratic condition.
    rng = Random(131)
    count = n = active = 0
    for _ in range(150):
        N = 6
        a = [F(rng.randrange(13), 12) for _ in range(N)]
        s = [x * F(rng.randrange(-16, 17), 16) for x in a]
        h = [(i, j, rng.randint(1, 1999)) for i in range(N) for j in range(i + 1, N)]
        available = [rng.randint(0, 22000) for i in range(N)]
        z = F(rng.randint(0, 16000))
        cap = (
            z
            + sum(2 * b * (a[i] * a[j] + s[i] * s[j]) for i, j, b in h)
            + sum(v * (1 - t) for v, t in zip(available, a))
        )
        for rho in (F(0), F(3, 512), F(13, 1024), F(9, 13)):
            moved = [(i, j, int(b * rho)) for i, j, b in h]
            value = sum(2 * b * s[i] * s[j] for i, j, b in moved)
            total = sum(2 * b for i, j, b in moved)
            debit = sum(
                max(
                    0,
                    sum(2 * b for i, j, b in moved if r in (i, j)) - rho * available[r],
                )
                for r in range(N)
            )
            require(value <= rho * (cap - z) - total + debit, "scaled pressure")
            active += debit > 0
            count += 1
    for h in range(1, 13):
        for l in range(h):
            for a, rho in (
                (F(9, 8), F(13, 1024)),
                (F(19, 16), F(3, 512)),
                (F(1), F(0)),
            ):
                p = max((a * t) ** 2 - rho * t for t in (l, h))
                for j in range(21):
                    z = F((20 - j) * l + j * h, 20)
                    require((a * z) ** 2 - rho * z <= p, "endpoint")
                    n += 1
    print("Pressure inequalities", count, "nonzero debits", active, "secant tests", n)


if __name__ == "__main__":
    fronts()
    slopes()
    tests()
    print("PASS four-cutoff, retention and common-order interval estimates")
