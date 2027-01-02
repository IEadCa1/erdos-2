"""A support partition inequality with a free choice of the deeper labels."""

from fractions import Fraction as F
from math import factorial
from argparse import ArgumentParser

from common import library, text, check
from partition_bound import masses, census, UNIT


def cost(L, H):
    """k=b+1 primary loads, k freely placed deeper loads. Same color
    and deep-deep comparisons are omitted. Only b cells are available."""
    k = len(L)
    check(k == len(H) and k >= 3 and min(L + H) >= 0, "load dimensions")
    a, b, c, *rest = sorted(L)
    # A double occupancy plus k-2 singletons; charge every deeper
    # block its least available cross-color load.
    h = [t * (b if s == a else a) for s, t in zip(L, H)]
    best = a * b + a * c + b * c
    if rest:
        best = min(best, a * rest[0] + b * c)
    for i in range(1, k):
        u, d = L[i], h[i]
        for j in range(i):
            t = u * L[j] + d + h[j]
            if t < best:
                best = t
    return best


def sweep(Q, V, n):
    total = count = 0
    m = len(Q) - 1
    check(len(V) == len(Q) and m == (1 << m.bit_length()) - 1, "power set")

    def visit(left, k, blocks):
        nonlocal total, count
        if k == 1 or left.bit_count() == k:
            if k == 1:
                groups = blocks + [left]
            else:
                groups = blocks.copy()
                while left:
                    groups.append(left & -left)
                    left &= left - 1
            total += cost([Q[i] for i in groups], [V[i] for i in groups])
            count += 1
            return
        rest = left ^ (left & -left)
        sub = rest
        while sub:
            if sub.bit_count() >= k - 1:
                visit(sub, k - 1, blocks + [left ^ sub])
            sub = (sub - 1) & rest

    visit(m, n, [])
    check(count == census(m.bit_length(), n), "partition census")
    return total, count


def experiment(K):
    Initial, _ = library()
    block = Initial(43)
    law = block.law(K)[0]
    W = law[::2][::-1]
    old = law[-2] - law[-1]
    check(min(W) > 0 and max(W) <= 1 and 0 < old < 1, "old block")
    contact = F()
    for b in (2, 4, 6, 8, 10, 12):
        r = b & -b
        k = b + 1

        def weight(tail):
            q = masses(block.odd, W, K, b, tail)
            return block.zeta(
                [
                    int(x * UNIT * k ** max(0, i.bit_count() - 1))
                    for i, x in enumerate(q)
                ]
            )

        amount, count = sweep(weight(False), weight(True), k)
        value = F(amount * factorial(k) * k, (k - 1) * k ** len(block.odd) * UNIT**2)
        print("Base", b, "partitions", count, "raw contact lower", text(value))
        contact += r * value
        print("Cumulative deficit lower", text(contact / (1 + old)), flush=True)
    print(
        "Minimum",
        K,
        "old nominal upper",
        text(old, True),
        "forced even deficit lower",
        text(contact / (1 + old)),
    )
    print(
        "PASS actual first-assignment constraint. No independent credit on the binary ledger."
    )
    return contact / (1 + old)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--minimum", type=int, choices=[10001, 12370], default=10001)
    experiment(cli.parse_args().minimum)
