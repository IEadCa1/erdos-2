"""Small checks for scalar deletion, binary embedding and true label quotas."""

from fractions import Fraction as F
from collections import Counter
from math import gcd, prod
from random import Random
from baseline import require
from spread import factors


def embedding():
    checked = 0
    failed = None
    for p in [3, 5, 7, 11, 13, 17, 31]:
        for a in range(1, 7):
            for e in range(a, a + 7):
                for j in range(1, 9):
                    values = sorted(
                        (1 << k) * p**h for k in range(e + 1) for h in range(j + 1) if h == 0 or k < a
                    )
                    require(len(values) == e + 1 + a * j, "number of kept factors")
                    if p <= 1 << a:
                        require(
                            all(y <= 2 * x for x, y in zip(values, values[1:]))
                            and all(t <= 1 << k for k, t in enumerate(values)),
                            "embedding",
                        )
                        checked += 1
                    elif not failed and any(t > 1 << k for k, t in enumerate(values)):
                        failed = (p, a, e, j)
    require(failed is not None, "embedding negative control")
    print("Valid binary embeddings", checked, "failed unguarded example", failed)


def hinges(rng):
    strict = 0
    for _ in range(5000):
        t = rng.randrange(1, 20)
        u = rng.randrange(t)
        ell = rng.randrange(7)
        m = prod(rng.randrange(2, 5) for j in range(ell))
        x = t * (1 << ell) - rng.randrange(t + 1)
        y = u * (1 << ell) - rng.randrange(u + 1)
        y = min(x, y)
        rate = F(rng.randrange(0, 300), 10)
        delta = m - (1 << ell)
        gain = min(max(0, x + t * delta - rate), y + u * delta)
        lower = max(0, x - rate) - max(0, x - y - rate) + int(x > rate) * u * delta
        require(0 <= lower <= gain, "extra powers")
        strict += int(gain > lower > 0)
    require(strict > 0, "extra-power samples")
    print("Extra-power bounds", 5000, "strict and positive", strict)


def distribution():
    # A direct clamped geometric law. Its first moment uses the actual
    # conditional mean of the clamped multiplier.
    states = {(): F(1)}
    mass = [F(1)] + [F(0)] * 4
    excess = [F(0)] * 5
    for p, c in [(5, F(6, 5)), (7, F(4, 3)), (11, F(5, 4)), (13, F(9, 8))]:
        hit = c / p
        ps = [1 - hit] + [c * F(p - 1, p ** (i + 1)) for i in range(1, 4)] + [c / p**4]
        states = {m + (e,): w * q for m, w in states.items() for e, q in enumerate(ps)}
        extra = sum(F(1, p**r) for r in range(1, 4))
        for j in range(4, 0, -1):
            excess[j] = (1 - hit) * excess[j] + hit * (
                (2 + extra) * excess[j - 1] + (1 << (j - 1)) * extra * mass[j - 1]
            )
            mass[j] = (1 - hit) * mass[j] + hit * mass[j - 1]
        mass[0] *= 1 - hit
        for j in range(5):
            rows = [(m, w) for m, w in states.items() if sum(x > 0 for x in m) == j]
            require(
                sum(w for m, w in rows) == mass[j]
                and sum(w * (prod(a + 1 for a in m) - (1 << j)) for m, w in rows) == excess[j],
                "first moment",
            )
    print("Marked histories checked at final stage", len(states))


def exact_grid(rng):
    # A cover modulo 12 with extra later rows. The residual distribution
    # below is built directly on the two actual later prime fibres.
    period = 360
    p = 7
    c = F(5, 4)
    core = [(2, 0), (3, 0), (4, 1), (6, 5), (12, 7)]
    require(all(any(i % m == a for m, a in core) for i in range(12)), "base cover")
    attempts = 0
    positive = 0
    for z in range(6):
        rows = core.copy()
        for m in range(2, period * p + 1):
            if (period * p) % m or any(d == m for d, _ in core) or rng.randrange(7) > 1:
                continue
            rows.append((m, rng.randrange(m)))
        for code in [2, 3, 4, 5, 6, 8, 9, 12, 15, 18, 24, 36, -6, -12, -18, -24, -30, -36]:
            b = abs(code)
            fs = factors(b)
            u = prod(r for r in [2, 3, 5] if b % r == 0) if code < 0 or len(fs) == 1 else 1
            g = b // u

            def removed(m):
                return m % b == 0 if code > 0 else any(m % d == 0 for d in fs)

            deleted = [(m, a) for m, a in rows if removed(m)]
            kept = [(m, a) for m, a in rows if not removed(m)]
            mass = Counter()
            for i in range(period):
                bad = [any((i + period * j) % m == a for m, a in kept if m % p == 0) for j in range(p)]
                if any(i % m == a for m, a in kept if m % p):
                    continue
                count = sum(bad)
                if count == p:
                    continue
                # The density of each good point is min(c,1/(1-x)).
                scale = min(c, F(p, p - count))
                for j, marked in enumerate(bad):
                    if marked:
                        continue
                    x = i + period * j
                    require(any(x % m == a for m, a in deleted), "witness for every residual point")
                    mass[i % b] += scale / (p * period)
            for parent in range(g):
                require(len({mass[i] for i in range(parent, b, g)}) == 1, "last digits invariant")
            price = [(c if m % p == 0 else F(1)) / m * gcd(m, b) / b for m, a in deleted]
            hits = []
            for i in range(b):
                active = [j for j, (m, a) in enumerate(deleted) if (i - a) % gcd(b, m) == 0]
                require(mass[i] <= sum(price[j] for j in active), "one cell upper")
                hits.append(len(active))
            totals = sorted([min(hits[i::g]) for i in range(g)], reverse=True)
            caps = sorted(price, reverse=True)
            for r, level in enumerate(totals):
                floor = (sum(mass.values()) - F(r, g)) / u
                cost = (g - r) * sum(caps[:level]) if code < 0 else sum(caps[: (g - r) * level])
                require(floor <= cost, "sorted quotas")
                positive += int(floor > 0)
                attempts += 1
    require(positive > 0, "non-vacuous quotas")
    print("Real cells and group rankings", attempts, "positive tests", positive)


if __name__ == "__main__":
    source = Random(43217)
    embedding()
    hinges(source)
    distribution()
    exact_grid(source)
    print("PASS pressure tests on real residues and exact moments")
