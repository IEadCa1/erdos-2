"""Change the first divisor, merge branches and test full coefficient support.

See ROOTS.md for the argument for every m >= 2 and b >= 3. The bounded
experiments here are cross-checks on the formulas, not an induction step.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product, combinations, permutations
import json
from math import prod
from random import Random

from divisor_face import (
    basis,
    coefficients,
    divisors,
    integral,
    invert,
    paths,
    vertex,
    phi,
)
from separate_lifts import load, scan
from triple_tree import ensure


def factors(b):
    z = {}
    for p in divisors(b)[1:]:
        if len(divisors(p)) == 2:
            t = b
            while not t % p:
                z[p] = z.get(p, 0) + 1
                t //= p
    ensure(prod(p**k for p, k in z.items()) == b, "prime powers")
    return z


def whole(b):
    """An order list using every entry at m*d (d|b), or None when impossible."""
    ensure(b >= 3, "suffix size")
    fac = factors(b)
    powers = sorted(((e, p) for p, e in fac.items() if e > 1), reverse=True)
    if not powers:
        return (2, 3) if b == 6 else (b,)
    a, p = powers[0]
    if len(powers) == 1:
        r = b // p**a
        return tuple(r * p**j for j in range(0 if r > 1 else 1, a + 1))
    if len(fac) == 2 and powers[1][0] == 2:
        q = powers[1][1]
        return tuple(p**j * q ** (1 + (a - j) % 2) for j in range(a + 1))
    return None


def mu(d):
    exps = factors(d)
    return 0 if max(exps.values(), default=0) > 1 else (-1) ** len(exps)


def support(b, order):
    masses = vertex(b, order)
    beta = invert(b, masses)
    q = {h: F(v, phi(h)) for h, v in masses.items()}
    q[1] = -1
    for d, x in beta.items():
        ensure(
            d * x == -sum(mu(s) * q.get(b * s // d, 0) for s in divisors(d)),
            "Mobius formula",
        )
    return all(beta.values()) and 2 * b * beta[b] > 1


def possible(b, order):
    """Necessary divisor support only. Does not assume that the sum is nonzero."""
    for d in divisors(b)[1:-1]:
        if not any((h * d) % b == 0 and mu(h * d // b) for h in order):
            return False
    return True


def price(form, w):
    t, terms = form
    return t + sum(y for (i, j, d), y in terms.items() if (w[i] - w[j]) % d == 0)


def merge_test(m, b, order, w):
    n = len(w) - 1
    v = [(t - w[0]) % (m * b) for t in w]
    used = sorted({t % m for t in v} - {0})
    full = price(coefficients(b, n, order, base=m), w)
    collapsed = coefficients(b, n, order)
    avg = F(0)
    for shifts in product(range(b), repeat=len(used)):
        delta = {0: 0, **dict(zip(used, shifts))}
        y = [2 * ((i // m + delta[i % m]) % b) + int(i % m > 0) for i in v]
        value = price(collapsed, y)
        ensure(value >= 0, "two-branch point")
        avg += value
    eta = [0, -1, 1] + [0] * (n - 2)
    cross = sum(
        1 + F((b - 1) * (eta[i] + eta[j]), 2 * b)
        for i, j in combinations(range(1, n + 1), 2)
        if v[i] % m and v[j] % m and (v[i] - v[j]) % m
    )
    ensure(full == avg / b ** len(used) + cross, "cost of merging")
    ensure(full >= 0 and (full or len(used) <= 1), "equality support")


def brute(n, M, A, m, r, flip):
    leaves = [i for i in range(n + 1) if i != r]
    best = None
    for order in paths(M // m):
        form = coefficients(M // m, n, order, [0] if flip else [], m)
        for z, w in permutations(leaves, 2):
            v = [r, z, w] + [i for i in leaves if i != z and i != w]
            c, terms = form
            val = c + sum(x * A[v[i], v[j], d] for (i, j, d), x in terms.items())
            best = val if best is None else min(best, val)
    return best


def tests():
    rng = Random(4321)
    count = 0
    for m, b in [(3, 3), (3, 4), (4, 3), (4, 4), (6, 3), (5, 3), (3, 6)]:
        for order in paths(b):
            for _ in range(9):
                w = [rng.randrange(m * b) for i in range(8)]
                merge_test(m, b, order, w)
                count += 1
    print("Exact averages over independent suffix translations", count)
    dims = []
    for m, b in [(3, 3), (4, 3), (6, 3), (3, 4), (4, 4)]:
        n = 2 * b + 1
        for order in paths(b):
            bank = basis(b, n, order, base=m)
            dim = len(divisors(m * b)[1:]) * n * (n + 1) // 2
            ensure(len(bank) == dim, "facet using the full divisor table")
            dims.append((m, b, order, dim))
    print("Full rank under additional divisor observations", dims)
    checked = 0
    for m, b, flip in [
        (2, 3, True),
        (2, 6, False),
        (4, 3, False),
        (3, 4, False),
        (3, 6, False),
        (6, 3, False),
    ]:
        M = m * b
        ds = divisors(M)[1:]
        data = {
            "modulus": M,
            "divisors": ds,
            "words": 6,
            "denominator": 42,
            "by_pair": [[rng.randrange(43) for _ in range(15)] for d in ds],
        }
        n, _, A, R = load(data)
        vals = scan(
            n, M, A, R, {d: sum(z) for d, z in R.items()}, m, range(n + 1), flip
        )
        for x, _, r, *_ in vals:
            ensure(x == brute(n, M, A, m, r, flip), "joint root and leaf separation")
            checked += 1
    print(
        "Comparison with enumeration over every choice of both special leaves", checked
    )
    exceptions = []
    for b in range(3, 513):
        v = whole(b)
        if v is None:
            exceptions.append(b)
        else:
            ensure(support(b, v), "dense coefficient list")
            if b <= 20:
                n = 2 * b + 1
                _, u = coefficients(b, n, v, base=3)
                ensure(
                    len(u) == n * (n + 1) // 2 * len(divisors(b)), "every scalar occurs"
                )
    ensure(exceptions[:2] == [180, 216], "first missing supports")
    print("Suffix sizes through 512 with no such facet in this family", exceptions)
    for b in (180, 216):
        total = 0
        for steps in paths(b):
            ensure(not possible(b, steps), "missing row forced without cancellation")
            total += 1
        print("Every order list at suffix size", b, "loses a row,", total, "lists")
    print("PASS branch merging, additional rows, full support and separation")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--base", type=int, default=2)
    ap.add_argument("--suffix", type=int)
    ap.add_argument(
        "--emit", action="store_true", help="print all integer coefficients"
    )
    ap.add_argument("--leaves", type=int)
    args = ap.parse_args()
    if args.suffix is None:
        tests()
    else:
        b, m = args.suffix, args.base
        ensure(m >= 2 and b >= 3, "modulus factorization")
        path = whole(b)
        data = {"modulus": m * b, "base": m, "suffix": b, "orders": path}
        if path is not None:
            ensure(support(b, path), "full branch support")
            if args.emit:
                data["integer_form"] = integral(
                    b, args.leaves or 2 * b + 1, path, base=m
                )
        print(json.dumps(data))
