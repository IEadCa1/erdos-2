"""Consistent adversarial completion of nonminimal missing divisors.

Compute stronger original-row counts. Every test uses only the one budget
for its own prefix. See COUNT_CUTS.md, Section 9 onward.
"""

from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline import F, fmt, require
from count_cuts import (
    BUDGET,
    UNIT,
    TOP,
    DEPTH,
    coefficients,
    lower_count,
    offers,
    suffix,
    Initial,
)

FIRST = 12401


def remove_one(n):
    if n <= 1:
        return 0
    i = 2
    while i * i <= n:
        if n % i == 0:
            return n // i
        i += 1
    return 1


@lru_cache(maxsize=8)
def structure(n):
    """Odd divisors and their largest strict divisors."""
    divisors = [1]
    p = 3
    k = n
    while p * p <= k:
        power = 1
        size = len(divisors)
        while k % p == 0:
            power *= p
            k //= p
            divisors.extend([power * d for d in divisors[:size]])
        p += 2
    if k > 1:
        divisors.extend([k * d for d in divisors[:]])
    return sorted(divisors), sorted(remove_one(d) for d in divisors)


def properties(n, odd, exponent, p, j, first):
    ds, predecessors = structure(odd)
    cutoff = (first - 1) // (p << j)
    extra = exponent - j
    # At each higher layer, a node is nonminimal precisely when halving
    # it stays eligible. Count those by shifting down one layer.
    last = len(ds) - bisect_right(ds, cutoff >> extra)
    core = n - last + len(ds) - bisect_right(predecessors, cutoff)
    require(1 <= core < n, "core size")
    length = doubles = 0
    current = odd << extra
    while (smaller := remove_one(current)) > cutoff:
        length += 1
        if smaller * 2 == current:
            doubles += 1
        current = smaller
    # The chain from the top to just above a minimal node has length
    # 'length'. Include a last odd core element on a doubling chain.
    return core, length, min(length, 1 + doubles)


def discount(w, n, j):
    # One exceptional outcome when all other members are independently
    # assigned. This is a floor, including when the discount is <1 unit.
    return w - 1 - ((w - 1) >> (j * (n - 1)))


def solve(block, costs, probes, j):
    bound = BUDGET[FIRST] * UNIT
    require(bound.denominator == 1 and bound > 0, "integer budget")
    B = int(bound)
    slots = Counter()
    counts = [Counter(), Counter(), Counter()]
    funds = mass = total = 0
    for w, _, n, odd, exponent, p in offers(block, costs, probes, FIRST, j):
        d = discount(w, n, j)
        require(0 <= d <= w and n >= 2, "discount")
        funds += d
        slots[(d + n - 2) // (n - 1)] += n - 1
        total += 1
        mass += w
        for table, h in zip(counts, properties(n, odd, exponent, p, j, FIRST)):
            table[h, w] += 1
    pairs = lower_count(slots, funds - B)
    print(
        "Modulus",
        1 << j,
        "events",
        total,
        "mass lower",
        fmt(F(mass, UNIT), False),
        "discounted lower",
        fmt(F(funds, UNIT), False),
        "proper pairs",
        pairs,
        flush=True,
    )
    result = []
    for tag, table, levels in zip(
        ("core", "chain", "doubling"),
        counts,
        ((1, 2, 3, 5, 8, 10, 15, 20, 25, 30, 40, 50), range(1, 13), range(1, 13)),
    ):
        weight = Counter()
        for (h, w), n in table.items():
            weight[h] += n * w
        running = 0
        cutoff = 0
        for h in sorted(weight, reverse=True):
            running += weight[h]
            if running > B:
                cutoff = h
                break
        rows = []
        for l in levels:
            if l > cutoff:
                break
            usable = Counter()
            for (h, w), n in table.items():
                if h >= l:
                    usable[w] += n
            need = lower_count(usable, sum(w * v for w, v in usable.items()) - B)
            require(need > 0, "positive count")
            rows.append((l, need))
        print("Size", tag, cutoff, "at least", rows, flush=True)
        result.append((cutoff, dict(rows)))
    require(
        result[0][1][1] == result[1][1][1] == result[2][1][1] > 0,
        "same starting set",
    )
    return pairs, result


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--alternate", action="store_true")
    args = p.parse_args()
    require(DEPTH == 12 and TOP == 10**6 and BUDGET[FIRST] == F(6, 10000), "profile")
    block = Initial(43)
    costs = coefficients(block)
    with TemporaryDirectory(prefix="c90-core-") as path:
        probes = suffix(Path(path), args.alternate)
    a, _ = solve(block, costs, probes, 1)
    b, _ = solve(block, costs, probes, 2)
    require(a > 106722 and b > 9503, "stronger pair bounds")
    print("PASS simultaneous original interiors and conditional pair counts")


if __name__ == "__main__":
    main()
