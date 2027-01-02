"""Necessary inequalities for old-row populations with indivisible labels."""

from argparse import ArgumentParser
from dataclasses import dataclass
from heapq import heappop, heappush
from math import prod
from common import F, UNIT, check, library, marked_means, text


@dataclass(frozen=True)
class Cut:
    count: int
    share: F
    capacity: F
    loss: F


def leading(primes, binary, k, count, tail=False):
    """The least allowed moduli with given support and binary exponent.

    Extra prime factors are appended in nondecreasing order. In the
    last class all powers of two starting at 'binary' are permitted.
    """
    check(
        min(binary, k, count) > 0
        and list(primes) == sorted(set(primes))
        and all(p >= 3 for p in primes),
        "leading atom parameters",
    )
    start = (1 << binary) * prod(primes)
    factors = ((2,) if tail else ()) + tuple(primes)
    queue = [(start, 0)]
    out = []
    while queue and len(out) < count:
        m, s = heappop(queue)
        if m >= k:
            check(not out or m > out[-1], "uniqueness")
            out.append(m)
        for j in range(s, len(factors)):
            heappush(queue, (m * factors[j], j))
    return tuple(out)


def prefix_loss(total, atoms, shares):
    """Minimum loss forced by top-k inequalities for a prescribed shape.

    The input shares are conditional on the surviving mass. No assignment
    probability is assumed when that mass is zero.
    """
    check(
        total >= 0 and sum(atoms) <= total and min(atoms, default=0) >= 0, "capacities"
    )
    check(sum(shares) == 1 and min(shares) >= 0, "probability vector")
    best = Cut(0, F(), F(), F())
    q = p = F()
    for j, (x, u) in enumerate(
        zip(sorted(atoms, reverse=True), sorted(shares, reverse=True)), 1
    ):
        q += x
        p += u
        if p == 1:
            break
        value = (q - p * total) / (1 - p)
        if value > best.loss:
            best = Cut(j, p, q, value)
    return best


def normalized_shape(symbols, theta):
    check(0 <= theta <= 1 and symbols > 0 and symbols % 2 == 0, "shape")
    return (F(1 + theta, symbols),) * (symbols // 2) + (F(1 - theta, symbols),) * (
        symbols // 2
    )


def supports(block, s):
    return tuple(p for i, p in enumerate(block.odd) if s >> i & 1)


def theta_for(means, s, r):
    k = (s & -s).bit_length()
    return means[k - 1] if k and k <= r else F()


def actual(k=10001, maxbits=4, limit=None, record=None):
    Initial, _ = library()
    block = Initial(43)
    W = block.law(k)[0][::2][::-1]
    means = marked_means(block, W, k)
    check(1 <= maxbits <= 8, "depth parameter")
    masks = set(range(block.size))
    if limit == "retained":
        from common import PROOFS

        masks = set(
            map(int, (PROOFS / "support43.txt").read_text().splitlines()[0].split())
        )
        check(len(masks) == 2047, "support pool")
    rows = block.masses(k, maxbits - 1)[1:]
    overall = 0
    stats = []
    for idx, layer in enumerate(rows):
        d = idx + 1
        tail = d == maxbits
        by_level = 0
        active = 0
        positive = 0
        peak = 0
        for s in sorted(masks):
            total = layer[s]
            if not total:
                continue
            active += 1
            theta = theta_for(means, s, d)
            if theta == 1 and d == 1:
                continue
            g = 1 << d
            ds = leading(supports(block, s), d, k, g - 1, tail)
            atoms = tuple(F(1, z) for z in ds)
            u = normalized_shape(g, theta)
            v = prefix_loss(total, atoms, u)
            if v.loss:
                positive += 1
                units = int(v.loss * W[s] * UNIT)
                by_level += units
                peak = max(peak, units)
                if record is not None:
                    print(d, s, v.count, units, ds[0], sep=",", file=record)
        print(
            "Binary depth",
            str(d) + ("+" if tail else ""),
            "active",
            active,
            "violated",
            positive,
            "loss lower",
            text(F(by_level, UNIT)),
            "largest",
            text(F(peak, UNIT)),
            flush=True,
        )
        stats.append((active, positive, by_level))
        overall += by_level
    print(
        "All violations",
        sum(j for i, j, t in stats),
        "conditional shape loss lower",
        text(F(overall, UNIT)),
    )
    return F(overall, UNIT)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--bits", type=int, default=4)
    p.add_argument("--retained", action="store_true")
    p.add_argument("--export")
    a = p.parse_args()
    f = open(a.export, "x", encoding="ascii") if a.export else None
    if f:
        print("depth,odd_mask,k,loss_units_2^-64,first_modulus", file=f)
    try:
        value = actual(
            maxbits=a.bits, limit="retained" if a.retained else None, record=f
        )
    finally:
        if f:
            f.close()
    check(value > 0, "no separating coordinate")
    print("PASS indivisible old labels versus the specified conditional shapes only.")
