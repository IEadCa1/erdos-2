"""Small independent checks of the two-coordinate debit and archived ledgers."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
import re

HOME = Path(__file__).resolve().parent


def demand(ok, message):
    if not ok:
        raise ValueError(message)


def trit_dot(a, b):
    return F(3 * sum(u * v for u, v in zip(a, b, strict=True)) - sum(a) * sum(b), 2)


def marginals(table, upper, cap):
    # Row indices are binary depth groups. The next index is the ternary
    # depth class. The six cells retain BOTH the parity and the color.
    parity = []
    for row in table:
        parity.append(sum(sum(c[:3]) - sum(c[3:]) for c in row))
    q = [sum(x) for x in upper]
    r = [sum(x) for x in zip(*upper, strict=True)]
    trit = []
    for i, d in enumerate(cap):
        gross = [sum(x[i][j] + x[i][j + 3] for x in table) for j in range(3)]
        trit.append([F(t, max(d, sum(gross))) for t in gross])
    return q, r, parity, trit


def joint_trials():
    rng = Random(700474)
    count = equal = 0

    def data(n):
        table = [
            [[rng.randrange(5) for _ in range(6)] for _ in range(2)] for _ in range(n)
        ]
        upper = [[sum(x) + rng.randrange(6) for x in row] for row in table]
        cap = [max(1, sum(col) + rng.randrange(-16, 17)) for col in zip(*upper)]
        return table, cap, marginals(table, upper, cap)

    for _ in range(1200):
        left, C, (Q, R, p, z) = data(1)
        right, D, (T, U, v, y) = data(rng.randint(1, 3))
        loss = fee = gross = real = F()
        chosen = []
        for i, j in product(range(2), repeat=2):
            if i == j == 1:
                continue
            h = F(rng.randint(0, 500), 1000) * C[i] * D[j]
            rate = F(3 * h, 2 * C[i] * D[j])
            chosen.append(rate)
            gross += h * (1 + 2 * trit_dot(z[i], y[j]))
            fee += h * (1 - F(min(C[i], R[i]) * min(D[j], U[j]), C[i] * D[j]))
            real += (
                2
                * rate
                * sum(
                    row[i][d] * col[j][d]
                    for row in left
                    for col in right
                    for d in range(6)
                )
            )
        loss = max(chosen) * sum(
            Q[i] * T[j] - p[i] * v[j] for i in range(len(Q)) for j in range(len(T))
        )
        demand(gross - fee - loss <= real, "coupled old pair")
        equal += int(gross - fee - loss == real)
        count += 1
    # Identical marginals can have zero overlap. The product of the two
    # marginal agreement probabilities would be strictly positive.
    x = (1, 0, 0, 0, 1, 0)
    y = (0, 1, 0, 1, 0, 0)
    demand(
        sum(a * b for a, b in zip(x, y)) == 0
        and sum(x[:3]) == sum(y[:3]) == 1
        and [x[i] + x[i + 3] for i in range(3)] == [y[i] + y[i + 3] for i in range(3)],
        "false independence",
    )
    print("Joint label arrays", count, "false product test passed")


def vacancy_trials():
    count = tight = 0
    for q, c, x in product(range(6), range(1, 7), range(6)):
        if x > q:
            continue
        t = F(max(0, c - x), c)
        for a, b in product(range(-5, 6), range(-4, 5)):
            e = F(a, 3)
            r = F(b, 7)
            total = (
                max(0, e - r * c)
                + r * (q - x)
                + max(r, 0) * max(c - q, 0)
                + max(-r, 0) * max(q - c, 0)
            )
            demand(e * t <= total, "signed vacancy")
            tight += int(e * t == total)
            count += 1
    print("Signed vacancy inequalities", count, "equalities", tight)


def archive():
    for path in sorted((HOME / "logs").glob("*.log")):
        t = path.read_text()

        def one(pattern):
            a = re.findall(pattern, t, flags=re.M)
            demand(len(a) == 1, pattern)
            return a[0]

        k, route = one(r"^Unrestricted cutoff (\d+) route (\w+)$")
        g, p = map(F, one(r"^Charged gap upper (\S+) deduction lower (\S+)$"))
        endpoint = F(one(r"^Final endpoint upper (\S+)$"))
        margin = F(one(r"^Final separation lower (\S+)$"))
        demand(
            0 < margin == 1 - endpoint and 0 <= 1 + g - p - endpoint <= F(2, 10**16),
            "ledger",
        )
        pivots = list(map(int, re.findall(r"positive integer lower pivots (\d+),", t)))
        demand(
            pivots == [16163, 16384, 18433, 16384, 16384, 18433], "six positive forms"
        )
        cutoff, limit = map(
            int,
            one(r"^PASS paired old assignments, cutoff (\d+) candidate C90 <= (\d+)$"),
        )
        demand(cutoff == int(k) == limit + 1, "claimed cutoff")
        print(path.name, "cutoff", k, route, "checked")
    print("The archive check does not run the large arithmetic.")


if __name__ == "__main__":
    joint_trials()
    vacancy_trials()
    archive()
    print("PASS local checks")
