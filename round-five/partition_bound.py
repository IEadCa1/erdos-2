"""Unconditional old first-assignment loss by random support partitions.

Use k=b+1 colors for a b-cell projection. Averaging the *same* real
contacts cancels the color multipliers before going back to the deficit.
See PARTITIONS.md. No earlier binary deduction is added to this test.
"""

from math import factorial, prod
from fractions import Fraction as F
from argparse import ArgumentParser
from common import library, text, check

UNIT = 1 << 70


def census(n, k):
    s = [1] + [0] * k
    for _ in range(n):
        s = [0] + [s[i - 1] + i * s[i] for i in range(1, k + 1)]
    return s[k]


def cuts(weights, k):
    """Sum the product of the two least block masses on set partitions.
    The sizes equal to k have a unique partition into singletons.
    The one-block case simply closes the current population.
    """
    m = len(weights) - 1
    n = m.bit_length()
    check(
        (1 << n) == m + 1 and 2 <= k <= n and weights[0] == 0 and min(weights) >= 0,
        "partition shape",
    )
    infinity = weights[m] + 1
    costs = 0
    hits = 0

    def visit(left, r, low, second):
        nonlocal costs, hits
        if r == 1:
            costs += low * min(second, weights[left])
            hits += 1
            return
        if left.bit_count() == r:
            while left:
                bit = left & -left
                x = weights[bit]
                if x < low:
                    low, second = x, low
                elif x < second:
                    second = x
                left ^= bit
            hits += 1
            costs += low * second
            return
        first = left & -left
        others = left ^ first
        rest = others
        # The least remaining prime belongs to the next block.
        while rest:
            if rest.bit_count() >= r - 1:
                x = weights[left ^ rest]
                if x < low:
                    visit(rest, r - 1, x, low)
                elif x < second:
                    visit(rest, r - 1, low, x)
                else:
                    visit(rest, r - 1, low, second)
            rest = (rest - 1) & others

    visit(m, k, infinity, infinity)
    check(hits == census(n, k), "incomplete enumeration")
    return hits, costs


def masses(odd, W, K, b, tail=False):
    base = next((j for j in range(len(odd)) if b % odd[j] == 0), None)
    maskbase = 0 if base is None else 1 << base
    check(sum(b % p == 0 for p in odd) <= 1, "base primes")
    q = [
        F(1, b * prod(p - 1 for j, p in enumerate(odd) if i >> j & 1))
        for i in range(1 << len(odd))
    ]
    for m in range(b, K, b):
        x = m // b
        if tail:
            if x % 2:
                continue
            while x % 2 == 0:
                x //= 2
        mask = 0
        for i, p in enumerate(odd):
            if x % p == 0:
                mask |= 1 << i
                while x % p == 0:
                    x //= p
        if x == 1:
            q[mask] -= F(1, m)
    check(
        (tail or q[0] == 0) and min(q) >= 0 and min(q[1:]) > 0, "all nonempty supports"
    )
    q[0] = F()
    return [x * W[maskbase | i] for i, x in enumerate(q)]


def color_price(block, W, K, b):
    k = b + 1
    q = masses(block.odd, W, K, b)
    weights = block.zeta(
        [int(x * UNIT * k ** max(0, i.bit_count() - 1)) for i, x in enumerate(q)]
    )
    hits, total = cuts(weights, k)
    raw = F(total * factorial(k) * k, (k - 1) * k ** len(block.odd) * UNIT**2)
    print(
        "Base",
        b,
        "classes",
        k,
        "partitions",
        hits,
        "raw contact lower",
        text(raw),
        flush=True,
    )
    return raw, sum(q)


def experiment(K):
    Initial, _ = library()
    b = Initial(43)
    W = b.law(K)[0][::2][::-1]
    check(len(W) == 8192 and min(W) > 0 and max(W) <= 1 and K > 12, "initial weights")
    total = F()
    elementary = F()
    for r, gs in ((2, (1, 3, 5)), (4, (1, 3)), (8, (1,))):
        terms = [color_price(b, W, K, r * g) for g in gs]
        raw = sum(x for x, y in terms)
        T = terms[0][1]
        weighted = r * raw / (1 + T)
        # The single prime-free family (g=1) uses no other edges.
        basic = r * terms[0][0] / (1 + T)
        check(0 < basic <= weighted, "weighted value")
        print(
            "Binary modulus",
            r,
            "nominal upper",
            text(T, True),
            "forced deficit lower",
            text(weighted),
        )
        total += weighted
        elementary += basic
    print(
        "Minimum",
        K,
        "binary only lower",
        text(elementary),
        "all bases lower",
        text(total),
    )
    print("PASS necessary even deficit. This budget overlaps earlier contact tests.")
    return total


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--minimum", type=int, choices=(10001, 12370), default=10001)
    experiment(p.parse_args().minimum)
