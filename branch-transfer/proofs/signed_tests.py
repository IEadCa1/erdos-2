"""Fraction-free face ranks, assignment laws and divisibility tests in SIGNED.md."""

import json
from itertools import combinations, product
from math import prod
from pathlib import Path
from random import Random

from clique_tests import Basis, canonical, rows_for, supports
from linear_prices import compile_rows
from signed_tree import (
    array,
    facet,
    integral,
    orbit_law,
    price,
    recognize,
    report,
    require,
    verify_orbits,
)

EX = Path(__file__).resolve().parents[1] / "examples"


def check_integrality():
    count = accepted = 0
    rng = Random(41058)
    for radix in [(2,), (2, 2), (2, 3), (3, 2), (2, 2, 2), (2, 3, 2)]:
        Q = prod(radix)
        for k in range(170):
            w = [[rng.randrange(-8, 9) for i in range(3)] for q in radix]
            if k % 3 == 0:
                for j in range(1, len(w)):
                    v = prod(radix[j:])
                    w[j] = [x + v * rng.randrange(-2, 3) for x in w[j - 1]]
            B = sum(w[0]) + (0 if k % 2 == 0 else rng.randrange(-Q, Q + 1))
            # Each position meets a fixed output word in all possible
            # common prefix lengths, independently of the other rows.
            basis = []
            for i in range(3):
                u = 0
                p = 1
                inc = []
                for l, q in enumerate(radix):
                    inc.append(u - p * w[l][i])
                    u += p * (q - 1) * w[l][i]
                    p *= q
                basis.append(inc + [u])
            ok = all((B + sum(v)) % Q == 0 for v in product(*basis))
            require(integral(radix, w, B) == ok, "integer characterization")
            count += 1
            accepted += int(ok)
            if ok:
                words = [rng.randrange(Q) for _ in range(3)]
                row = [B] * Q
                p = 1
                norm = 0
                for l, q in enumerate(radix):

                    def g(i, j, p=p, q=q):
                        return q * int((i - j) % (p * q) == 0) - int((i - j) % p == 0)

                    for z in range(Q):
                        row[z] += p * sum(
                            w[l][i] * g(x, z) for i, x in enumerate(words)
                        )
                    norm += p * sum(
                        w[l][i] * w[l][j] * g(x, y)
                        for i, x in enumerate(words)
                        for j, y in enumerate(words)
                    )
                    p *= q
                require(
                    all(x % Q == 0 for x in row) and sum(row) == Q * B, "leaf counts"
                )
                require(
                    Q * sum((x // Q) ** 2 for x in row) == B**2 + norm, "norm identity"
                )
                r = B % Q
                require(norm >= r * (Q - r), "integer lower bound")
    print("Integral tests", count, "accepted", accepted)


def rank_case(n, radix, indicators=False):
    pairs = list(combinations(range(n), 2))
    e = len(pairs)
    q = prod(radix)
    dim = e * len(radix) + (n * (q - 1) if indicators else 0)
    targets = []
    for v in range(1, n // 2 + 1):
        b = [1] * (n - v) + [-1] * v
        for levels in supports(len(radix)):
            c = prod(radix[t] for t in levels)
            r = sum(b) % c
            A = [[0] * e for _ in radix]
            p = 1
            for t in levels:
                for l, (i, j) in enumerate(pairs):
                    A[t][l] = p * b[i] * b[j]
                p *= radix[t]
            coeff = tuple(x for row in A for x in row)
            bound = (r * (c - r) - n * (c - 1)) // 2
            targets.append((v, levels, coeff, bound, Basis(), facet(radix, levels, b)))
    source = product(range(q), repeat=n) if indicators else canonical(n, radix)
    colorings = 0
    for word in source:
        colorings += 1
        prefix = tuple(rows_for(n, radix, word))
        data = tuple(
            r * x - y
            for r, a, c in zip(radix, prefix, ((1,) * e,) + prefix)
            for x, y in zip(a, c)
        )
        vtx = (
            tuple(int(x == p) for x in word for p in range(1, q)) if indicators else ()
        )
        line = (1,) + data + vtx
        for v, levels, cf, bound, span, ok in targets:
            if span.rank() >= dim:
                continue
            paid = sum(x * y for x, y in zip(cf, data))
            require(paid >= bound, "deterministic price")
            if paid == bound:
                span.take(line)
    for v, levels, cf, bound, span, ok in targets:
        require(
            span.rank() > 0 and (span.rank() == dim) == ok,
            ("face rank", radix, n, v, levels, dim, span.rank(), ok, indicators),
        )
    return len(targets), sum(x[-1] for x in targets), colorings


def check_ranks():
    count = positive = visits = 0
    for radix, last in [
        ((2,), 7),
        ((3,), 7),
        ((2, 2), 7),
        ((2, 3), 6),
        ((3, 2), 6),
        ((3, 3), 5),
        ((2, 2, 2), 6),
        ((2, 3, 2), 5),
        ((3, 2, 3), 5),
        ((2, 2, 2, 2), 5),
    ]:
        for n in range(3, last + 1):
            a, b, c = rank_case(n, radix)
            count += a
            positive += b
            visits += c
    for n, radix in [(3, (2, 2)), (4, (2, 2)), (4, (2, 3)), (4, (3, 2)), (5, (2, 2))]:
        a, b, c = rank_case(n, radix, True)
        count += a
        positive += b
        visits += c
    print(
        "Face tests",
        count,
        "facets",
        positive,
        "assignments or orbit representatives",
        visits,
    )


def check_tables():
    cases = projections = 0
    for n in range(4, 28, 2):
        for m in range(n + 1):
            b = [1] * (n - m) + [-1] * m
            if sum(b) % 4 == 0:
                verify_orbits(b, orbit_law(b))
                cases += 1
            else:
                for i in {0, n - 1}:
                    back = b.copy()
                    back[i] *= -1
                    verify_orbits(back, orbit_law(back))
                    require(
                        all(
                            back[h] * back[j] == b[h] * b[j]
                            for h, j in combinations(range(n), 2)
                            if i not in (h, j)
                        ),
                        "restriction",
                    )
                    projections += 1
    print("Verified histogram families", cases, "deletion laws", projections)
    # All normal vectors for six rows, including arbitrary second signs.
    signs = [(1, *p) for p in product((-1, 1), repeat=5)]
    admissible = [p for p in signs if sum(p) % 4 == 2]
    patterns = [(p, q) for p in admissible for q in signs]
    require(len(patterns) == 512, "family size")

    def dot(u, v):
        return sum(x * y for x, y in zip(u, v))

    for b, c in patterns:
        for a, d in patterns:
            norm = 3 * 36 - dot(b, a) ** 2 - 2 * dot(c, d) ** 2
            require((norm < 20) == ((b, c) == (a, d)), "unique violation")
    main = (1, 1, 1, 1, -1, -1)
    last = (1,) * 6
    require(
        json.loads((EX / "signed-six.json").read_text()) == array(main, last),
        "probability data",
    )
    require(report(main, last)["slack"] == -2, "separation")
    rows = json.loads((EX / "signed-six-price.json").read_text())
    require(rows == [price(main, last, [1, 2], 4)], "price data")
    fee, mat = compile_rows(rows, 2, 6)
    require(fee == 28 and list(map(len, mat)) == [15, 15], "integer conversion")
    for b, c in patterns[::13]:
        raw = price(b, c, [1, 3], 8)
        compile_rows([raw], 3, 6)
        terms = tuple(tuple(row) for row in raw["terms"])
        require(
            recognize(6, 2, raw["constant"] - 1, terms) is None, "reject altered fee"
        )
        require(
            recognize(6, 2, raw["constant"], terms[:-1]) is None, "reject lost pair"
        )
    print("Six-row directions", len(patterns), "slacks", len(patterns) ** 2)


if __name__ == "__main__":
    check_integrality()
    check_ranks()
    check_tables()
    print("PASS signed tree prices, facet tests and two-digit orbit laws")
