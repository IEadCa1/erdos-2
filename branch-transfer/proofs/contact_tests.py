"""Independent tests for contact prices, cylinders and the earlier bit caps."""

from fractions import Fraction as F
from itertools import combinations
from math import gcd, lcm
from random import Random

from baseline import require
from incidence_iter import after_deletions


def check_signs():
    rand = Random(61624)
    examined = switched = 0
    for _ in range(140):
        levels = [1, 1, 1, 1, 2, 2, 3, 3]
        odds = [3, 5, 7, 15, 3, 7, 5, 15]
        m = [u << d for u, d in zip(odds, levels)]
        mod = lcm(*m)
        q = [F(1, v) for v in m]
        pos = [rand.randrange(v) for v in m]
        keep = [rand.randrange(6) > 0 for i in m]
        c = [F(rand.randint(80, 96), 100) for i in m]
        b = [F(rand.randrange(10), 50) for i in m]
        inc = [F(rand.randrange(8), 100) for i in m]
        actual = [x + t * F(rand.randrange(9), 8) for x, t in zip(b, inc)]
        key = [x - y for x, y in zip(c, actual)]
        order = sorted(range(len(m)), key=lambda i: (levels[i], key[i]))
        old = [
            set(range(r, mod, u)) if present else set()
            for r, u, present in zip(pos, m, keep)
        ]
        taken = set()
        x = [F()] * len(m)
        for i in order:
            x[i] = F(len(old[i] - taken), mod)
            taken |= old[i]
        a = [u / v for u, v in zip(x, q)]
        y = [1 - z for z in a]
        s = [(-1) ** r * z for r, z in zip(pos, a)]
        low = [z - i for z, i in zip(c, [v + d for v, d in zip(b, inc)])]
        high = [z - i for z, i in zip(c, b)]
        auxiliary = [F(rand.randrange(70), 100) for i in m]
        pairs = []
        for i, j in combinations(range(len(m)), 2):
            if levels[i] != 1 or gcd(odds[i], odds[j]) > 1:
                continue
            if levels[j] > 1 or low[j] > high[i]:
                h = auxiliary[j]
            elif low[i] > high[j]:
                h = auxiliary[i]
            else:
                h = min(auxiliary[i], auxiliary[j])
                switched += 1
            pairs.append((i, j, h * q[i] * q[j]))
        claimed = sum(h * (a[i] * a[j] + s[i] * s[j]) for i, j, h in pairs)
        reserve = sum(u * v * w for u, v, w in zip(auxiliary, q, y))
        require(reserve >= claimed, "orientation across interval endpoints")

        shifts = [F(rand.randrange(-12, 13), 12) for j in range(5)]
        edges = [
            (i, j, q[i] * F(rand.randint(0, 8), 300))
            for i in range(len(m))
            for j in range(5)
        ]
        L = [sum(v for i, j, v in edges if i == k) for k in range(len(m))]
        total = sum(v * (a[i] + s[i] * shifts[j]) for i, j, v in edges)
        sig = sum(v * (s[i] + a[i] * shifts[j]) for i, j, v in edges)
        absent = sum(t * u for t, u in zip(L, y))
        nominal = sum(v * (s[i] + shifts[j]) for i, j, v in edges)
        require(abs(nominal - sig) <= absent, "first contrast transfer")
        raw = F(rand.randint(-20, 20), 100)
        cap = (
            abs(raw - sig)
            + total
            + sum(t * w for t, w in zip(c, [u * v for u, v in zip(q, y)]))
        )
        adjusted = raw - nominal
        require(
            abs(adjusted)
            + total
            + sum((C * u - l) * v for C, u, l, v in zip(c, q, L, y))
            <= cap,
            "full transfer",
        )
        eta = [F(rand.randrange(11), 10) for i in m]
        chosen = pairs + [(i, len(m) + j, eta[i] * v) for i, j, v in edges]
        mean = s + shifts
        H = [F() for v in mean]
        for i, j, h in chosen:
            H[i] += h
            H[j] += h
        remaining = [(C - r) * u - l for C, r, u, l in zip(c, auxiliary, q, L)]
        direct = sum(h * (1 + mean[i] * mean[j]) for i, j, h in chosen)
        direct += sum((z - k) * v for z, k, v in zip(remaining, H, y))
        require(abs(adjusted) + direct <= cap, "contact and vacancy formula")
        d = [v / 2 for v in H]
        loss = sum(max(0, z - u - v) for z, u, v in zip(H, remaining, d))
        positive = sum(h * (mean[i] + mean[j]) ** 2 / 2 for i, j, h in chosen)
        residual = (
            positive
            - loss
            + sum(d0 * (1 - t * t) for t, d0 in zip(shifts, d[len(m) :]))
        )
        require(direct >= residual, "diagonal fee")
        examined += mod
    print(
        "First-hit and signed tests",
        examined,
        "CRT points",
        switched,
        "indeterminate tie directions",
    )


def cylinders():
    rand = Random(447)
    steps = 0
    for p in [3, 5, 7]:
        period = 60
        for _ in range(50):
            Fset = {x for x in range(period) if rand.randrange(5)}
            labels = [[] for b in range(p)]
            # One permitted cylinder (mod 1) covers every point initially.
            for group in labels:
                group.append((1, 0))
                for j in range(rand.randrange(5)):
                    m = rand.choice([2, 3, 4, 5, 6, 10, 12, 15, 20, 30, 60])
                    group.append((m, rand.randrange(m)))
            for d in (1, 2, 3, 4, 5, 10, 12, 20, 30):
                for tag in range(d):
                    a = {x for x in Fset if x % d == tag}
                    observed = []
                    for group in labels:
                        for m, v in group:
                            z = sum(x % m == v for x in a)
                            require(
                                z <= period // lcm(m, d), "intersection denominator"
                            )
                            observed.append(z)
                    require(
                        after_deletions(sorted(observed, reverse=True), p) >= len(a),
                        "first digit deletion",
                    )
                    steps += 1
    print("Cylinder checks", steps)


def early():
    # Nonnegative old subtractions may be tested on a shallower cell
    # exactly when the cost is constant there. Check the zero sum on all
    # parents and demonstrate failure one level later.
    tested = 0
    for t in range(2, 7):
        n = 2**t
        for a in range(1, t):
            for b in range(1, t):
                for s in range(1 << a):
                    for r in range(1 << b):
                        charges = [
                            int(i % (1 << a) == s and i % (1 << b) == r)
                            for i in range(n)
                        ]
                        require(
                            charges[: n // 2] == charges[n // 2 :], "shallow payment"
                        )
                        tested += 1
        require(
            sum((1 if i < n // 2 else -1) * int(i % (1 << t) == 0) for i in range(n))
            == 1,
            "depth boundary",
        )
    print("Uniform payments on sibling tests", tested)


if __name__ == "__main__":
    check_signs()
    cylinders()
    early()
    print("PASS first-bit cap and incidence tests")
