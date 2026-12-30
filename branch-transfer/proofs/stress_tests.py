"""Small controls for ternary prices, clipping and the enlarged column list.

The oracle for the divisor profiles enumerates the prime exponents directly.
The price oracle evaluates three physical color masses, with no matrices.
No part of either oracle is needed to run a full bound.
"""

from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from gzip import open as open_gzip
from io import StringIO
from itertools import product
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from baseline import S, require
from impulses import LAW_SCALE, profile
from initial import Initial
from palette import ANCHOR_CAP, MISS, read, scalar_fee


def law(ops, div, square, limit):
    # Do not use the divisor-list recurrence of impulses.py. At the end,
    # test each candidate short divisor directly by ordinary division.
    result = Counter()

    def walk(j, n, h, a):
        if j == len(ops):
            if n % div == 0:
                k = sum(n % u == 0 for u in range(1, div))
                t = sum(n % u == 0 for u in range(1, square + 1))
                result[h, k, t] += a
            return
        p, cost = ops[j]
        for e in range(limit // h):
            prob = 1 - cost / p if not e else (p - 1) * cost / p ** (e + 1)
            walk(j + 1, n * p**e, h * (e + 1), a * prob)

    walk(0, 1, 1, F(1))
    return result


def histories():
    # Forced factors include powers and factors at tilted stages.
    ops = [(2, F(1)), (3, F(1)), (5, F(1)), (7, F(5, 3)), (11, F(20, 13))]
    bins = cases = 0
    for div in (1, 2, 3, 4, 5, 6, 7, 8, 11, 14, 15, 21, 35, 49, 77):
        for square in sorted({0, div // 2, div - 1}):
            direct = law(ops, div, square, 32)
            approx = profile(ops, div, square, 32)
            require(set(approx) <= set(direct), "no spurious bins")
            # The two rarest 11-adic outcomes may have mass below 2^-104.
            require(
                all(direct[k] * LAW_SCALE < 1 for k in set(direct) - set(approx)),
                "only subunit bins can be lost in these examples",
            )
            for state, value in direct.items():
                diff = value * LAW_SCALE - approx.get(state, 0)
                require(0 <= diff < 1000000, "probability rounded down")
            bins += len(direct)
            cases += 1
    print("Small divisor-law comparisons", cases, "exact bins", bins)

    prime = [
        p for p in range(2, 12465) if all(p % d for d in range(2, 112) if d * d <= p)
    ]
    late = []
    for m in range(12464, 12441, -1):
        p = max(q for q in prime if m % q == 0)
        if m == 12464:
            require(p == 41, "only deleted old modulus")
            continue
        div = m // p
        require(p > 43 and m % (p * p) and p**3 > m, "single final prime")
        for n in (div, 2 * div, 6 * div, 30 * div, 210 * div):
            # Larger prime factors are inadmissible in this history.
            if any(n % q == 0 for q in prime if q >= p and q <= n):
                continue
            ds = [d for d in range(1, n + 1) if n % d == 0]
            raw = sum(F(1, p**v) for d in ds for v in (1, 2) if d * p**v > m)
            raw += F(len(ds), p**2 * (p - 1))
            before = F(len(ds), p - 1) - F(1 + sum(d < div for d in ds), p)
            before -= F(sum(d <= (m - 1) // p**2 for d in ds), p**2)
            require(raw == before, "pure counts including earlier insertions")
        late.extend((m, q) for q in prime if q > 43 and div % q == 0)
    require(late == [(12455, 47), (12449, 59)], "two additional tilted factors")
    print("Checked 23 moduli including deletion, two tilted factors", late)


def damaged_records():
    # In the two good cases an oversized request is clipped. The price
    # depends on the child at prime 5, which is earlier than prime 7.
    block = Initial(43)
    coef = [75] * 4096
    size = 1 << 52
    head = "C90-colors-1 3 2 1\n"
    top = f"0 1 {size} 50\n1 2 {size} 40\n2 4 {size} 60\n"
    body = f"0 1 {1 << 46}\n0 2 {1 << 46}\n"
    end = "0 1 2 12\n"
    clean = head + top + body + end
    bad = [
        clean.replace("0 1 2 12", "0 1 2 11"),
        clean.replace("0 1 2 12", "0 1 0 12"),
        clean.replace("0 1 2 12", "0 1 -2 12"),
        clean.replace("0 2 ", "0 1 "),
        clean.replace("1 2 " + str(size), "1 1 " + str(size)),
        clean.replace("1 2 " + str(size), "0 1 " + str(size)),
        clean.replace("0 1 " + str(size), "1 1 " + str(size)),
        clean.replace("2 4 " + str(size), "2 4096 " + str(size)),
        clean.replace(str(size) + " 40", str(size) + " 0"),
        clean + "0\n",
    ]
    with TemporaryDirectory(prefix="c90-negative-") as tmp:
        name = Path(tmp) / "colors.gz"

        def attempt(data):
            with open_gzip(name, "wt", encoding="ascii") as f:
                f.write(data)
            with redirect_stdout(StringIO()):
                return read(name, block, coef)

        for data in bad:
            try:
                attempt(data)
            except ArithmeticError:
                continue
            raise AssertionError("malformed price input accepted")
        h = 5 * size**2 // (12 * S)
        g = size**2 // (4 * S)
        for final, pairs in [
            (end, {(0, 1): h - 6, (0, 2): g + 6, (1, 2): 6}),
            ("0 1 -1 12\n", {(0, 1): h - 12, (0, 2): g}),
        ]:
            _, _, _, incident, gross, fee, matrix = attempt(head + top + body + final)
            require(
                gross == h + g
                and incident == [h + g, h, g]
                and fee == 12
                and matrix == pairs,
                "two exact cut signs and upper clipping",
            )
    print("Price file mutations rejected", len(bad), "valid controls", 2)


def vectors():
    # A diagonal-dominant matrix yields an elementary example of (5).
    # Its diagonal may be large. This is a validity test of all fees,
    # not an optimization of the net price.
    rng = Random(763501)
    tags = [(0, 1), (0, 2), (1, 4), (2, 8), (2, 16)]
    checks = 0
    for _ in range(175):
        c = [rng.randrange(1, 100) * (S // 1024) for _ in tags[:-1]]
        color = [[0] * 3 for _ in tags]
        for j in range(3):
            for _ in range(124):
                color[rng.randrange(len(tags))][j] += 1
        u = [sum(row) for row in color]
        upper = {t: F(x + rng.randrange(8), 1024) for t, x in zip(tags, u)}
        actual = ANCHOR_CAP * sum(
            upper[t] - F(u[i], 1024) for i, t in enumerate(tags[:2])
        )
        gross = 0
        incident = [0] * len(c)
        for i, j, rate in [(0, 1, F(1)), (1, 2, F(6, 5)), (0, 3, F(3, 4))]:
            h = int(c[i] * c[j] * rate / (3 * S))
            gross += h
            incident[i] += h
            incident[j] += h
            actual += rate * F(sum(a * b for a, b in zip(color[i], color[j])), 1024**2)
        with redirect_stdout(StringIO()):
            price = scalar_fee(
                tags[:-1], c, incident, incident, gross, 0, upper, F(124, 1024)
            )
        require(price <= actual, "vacancies and clipped colors")
        # Direct scalar ledger, this time allowing arbitrary diagonals so
        # the positive-part correction at a non-anchor can be nonzero.
        # No PSD conclusion is drawn from these deliberately arbitrary data.
        diag = [rng.randrange(h + 1) for h in incident]
        p = {t: F(y, S) for t, y in zip(tags, c)}
        dropped = sum(upper[t] - min(p.get(t, 0), upper[t]) for t in tags)
        vs = sum(p.values()) + dropped - F(372, 1024)
        baseline = F(gross - sum(diag), S) - dropped**2 / 8 - MISS * vs
        for i, tag in enumerate(tags[:-1]):
            rate = ANCHOR_CAP if tag[0] == 0 else 0
            baseline -= rate * max(0, p[tag] - upper[tag])
            h = F(incident[i] - diag[i], S)
            baseline += min(0, (MISS + rate) * p[tag] - h)
        with redirect_stdout(StringIO()):
            audit = scalar_fee(
                tags[:-1], c, diag, incident, gross, 0, upper, F(124, 1024)
            )
        require(audit == baseline, "fee signs including omitted vertex")
        checks += 1

    # Test the two cut inequalities for probability vectors, including
    # partially filled vertices whose residual mass is divided equally.
    def dot(x, y):
        return F(3 * sum(a * b for a, b in zip(x, y)) - sum(x) * sum(y), 2 * 5**2)

    states = [v for v in product(range(6), repeat=3) if sum(v) <= 5]
    table = [[dot(x, y) for x in states] for y in states]
    for i, x in enumerate(states):
        require(table[i][i] <= F(sum(x), 5) ** 2, "squared norm")
        for j, y in enumerate(states):
            require(1 + 2 * table[i][j] >= 0, "pair")
            for k in range(len(states)):
                require(1 + table[i][j] >= table[i][k] + table[j][k], "triangle")
    print("Clipping ledgers", checks, "simplex triples", len(states) ** 3)


if __name__ == "__main__":
    histories()
    damaged_records()
    vectors()
    print("PASS malformed prices, two cut types, partial colors and column histories")
