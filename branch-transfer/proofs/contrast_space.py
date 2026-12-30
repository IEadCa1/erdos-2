"""Integer counts and codimensions on the complete divisor table.

The basis of primitive contrasts C_d is related to probabilities A_e
by d A_d = sum_{e|d} C_e with C_1 = 1. See SIGNED_DIVISORS.md.
"""

import json
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt


def check(value, why):
    if not value:
        raise ArithmeticError(why)


@lru_cache(maxsize=1024)
def divisors(q):
    check(type(q) is int and q >= 1, "positive integer")
    lo = [d for d in range(1, isqrt(q) + 1) if q % d == 0]
    return tuple(lo + [q // d for d in reversed(lo) if d * d < q])


@lru_cache(maxsize=4096)
def mobius(q):
    if q == 1:
        return 1
    return -sum(mobius(d) for d in divisors(q)[:-1])


@lru_cache(maxsize=8192)
def at_gcd(d, common):
    return sum(e * mobius(d // e) for e in divisors(common))


def contrast(d, difference):
    return at_gcd(d, gcd(d, difference))


def degree(d):
    return contrast(d, 0)


def check_dimensions(q, vectors):
    ds = divisors(q)[1:]
    check(ds and vectors and all(len(row) == len(ds) for row in vectors), "profile")
    check(all(type(x) is int for row in vectors for x in row), "integral entries")
    return ds


def integral(q, vectors, total):
    ds = check_dimensions(q, vectors)
    check(type(total) is int, "integral total")
    if (
        total + sum(sum(mobius(d) * v for d, v in zip(ds, row)) for row in vectors)
    ) % q:
        return False
    for row in vectors:
        for e in ds:
            v = sum(mobius(d // e) * x for d, x in zip(ds, row) if d % e == 0)
            if v % (q // e):
                return False
    return True


def sign_profile(q, signs, shifts=()):
    """A change of the last binary digit is translation by q/2."""
    if not shifts:
        shifts = (0,) * len(signs)
    check(len(signs) == len(shifts) and all(v in (-1, 1) for v in signs), "signs")
    check(all(t in (0, 1) and not (q % 2 and t) for t in shifts), "translations")
    return [
        [b * (-1 if t and (q // d) % 2 else 1) for d in divisors(q)[1:]]
        for b, t in zip(signs, shifts)
    ]


def price(q, vectors, total):
    check(integral(q, vectors, total), "leaf counts need not be integers")
    ds = divisors(q)[1:]
    r = total % q
    c = sum(x * x * degree(d) for row in vectors for d, x in zip(ds, row))
    rows = []
    for (i, u), (j, v) in combinations(enumerate(vectors), 2):
        rows.append([i, j, *[2 * a * b for a, b in zip(u, v)]])
    return {
        "modulus": q,
        "divisors": list(ds),
        "constant": c - r * (q - r),
        "terms": rows,
    }


def codimension(q, signs):
    check(q >= 2 and len(signs) >= 3 and set(signs) == {-1, 1}, "mixed signs")
    r = sum(signs) % q
    k = len(divisors(q)) - 1
    if r == 0:
        return len(signs) * k
    return k if r in (1, q - 1) else 1


def score(rule, words):
    return rule["constant"] + sum(
        sum(c * contrast(d, words[i] - words[j]) for c, d in zip(a, rule["divisors"]))
        for i, j, *a in rule["terms"]
    )


def leaves(q, vectors, total, words):
    ds = check_dimensions(q, vectors)
    check(len(words) == len(vectors), "row count")
    amounts = []
    for z in range(q):
        x = total + sum(
            sum(v * contrast(d, u - z) for v, d in zip(row, ds))
            for u, row in zip(words, vectors)
        )
        check(x % q == 0, "nonintegral symbol")
        amounts.append(x // q)
    return amounts


def modular_rank(rows, prime=1009):
    """A lower bound on rank over Q. The proof supplies the matching upper bound."""
    basis = {}
    for raw in rows:
        a = [x % prime for x in raw]
        for i in sorted(basis):
            if a[i]:
                t = a[i]
                for j, v in basis[i]:
                    a[j] = (a[j] - t * v) % prime
        k = next((i for i, v in enumerate(a) if v), None)
        if k is not None:
            mul = pow(a[k], -1, prime)
            basis[k] = [(j, v * mul % prime) for j, v in enumerate(a) if v]
    return len(basis)


def rank_check(q, n, minus):
    signs = [1] * (n - minus) + [-1] * minus
    pairs = list(combinations(range(n), 2))
    width = len(pairs) * (len(divisors(q)) - 1)
    c = codimension(q, signs)

    def rows():
        for tail in product(range(q), repeat=n - 1):
            word = (0,) + tail
            counts = [0] * q
            for b, x in zip(signs, word):
                counts[x] += b
            if max(counts) - min(counts) <= 1:
                yield [1] + [
                    contrast(d, word[i] - word[j])
                    for i, j in pairs
                    for d in divisors(q)[1:]
                ]

    rank = modular_rank(rows())
    check(rank == width + 1 - c, ("tight rank", q, n, minus, rank, width, c))
    return c


def tests():
    # On each row compare the direct residue differences with the congruences.
    cases = 0
    for q in range(2, 61):
        ds = divisors(q)[1:]
        check(sum(map(degree, ds)) == q - 1, "dimension sum")
        for d in ds:
            for e in ds:
                for h in (0, 1, q // 2):
                    v = sum(contrast(d, i) * contrast(e, h - i) for i in range(q))
                    check(v == (q * contrast(d, h) if d == e else 0), "projection")
        if len(ds) <= 10:
            valid = set()
            for row in product((-1, 1), repeat=len(ds)):
                raw = [
                    sum(a * contrast(d, i) for a, d in zip(row, ds)) for i in range(q)
                ]
                total = -raw[1]
                ok = len({v % q for v in raw}) == 1
                check(ok == integral(q, [row], total), "congruence equivalence")
                if ok:
                    valid.add(row)
                cases += 1
            check(
                valid
                == {
                    tuple(sign_profile(q, [b], [t])[0])
                    for b in (-1, 1)
                    for t in range(1 + (q % 2 == 0))
                },
                "unit classification",
            )
    print("Unit patterns", cases, "and exact projection identities through 60")
    hist = Counter()
    for q in (2, 3, 4, 5, 6, 8, 9, 12):
        for n in range(3, 9):
            if q ** (n - 1) > 36000:
                continue
            for minus in range(1, n // 2 + 1):
                hist[rank_check(q, n, minus)] += 1
    print(
        "Tight affine codimensions",
        sorted(hist.items()),
        "instances",
        sum(hist.values()),
    )
    for q in (4, 6, 8, 9, 12):
        signs = [1, 1, 1, -1]
        vectors = sign_profile(q, signs, [int(q % 2 == 0), 0, 0, 0])
        # One non-unit row, still satisfying all the integrality tests.
        vectors[1][-1] += q
        total = sum(signs)
        rule = price(q, vectors, total)
        for tail in product(range(q), repeat=3):
            w = (0,) + tail
            a = leaves(q, vectors, total, w)
            r = total % q
            diff = q * sum(v * v for v in a) - total * total - r * (q - r)
            check(sum(a) == total and score(rule, w) == diff >= 0, "weighted form")
    print("PASS divisor contrasts, signed integral prices and tight ranks")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--modulus", type=int)
    parser.add_argument("--signs", type=str, help="a string of plus and minus signs")
    parser.add_argument(
        "--shifts", type=str, help="binary string indicating half-turns"
    )
    parser.add_argument("--profile", type=str, help="JSON containing vectors and total")
    args = parser.parse_args()
    if not args.modulus:
        tests()
    elif args.profile:
        from pathlib import Path

        data = json.loads(Path(args.profile).read_text())
        print(json.dumps(price(args.modulus, data["vectors"], data["total"])))
    else:
        check(args.signs and set(args.signs) <= {"+", "-"}, "sign string")
        b = [1 if t == "+" else -1 for t in args.signs]
        a = sign_profile(args.modulus, b, list(map(int, args.shifts or "")))
        report = price(args.modulus, a, sum(b))
        if set(b) == {-1, 1} and len(b) >= 3:
            report["codimension"] = codimension(args.modulus, b)
        print(json.dumps(report))
