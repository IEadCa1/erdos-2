"""Uniform obstruction even with the enlarged, ordered price budgets.

The initial and later order is increasing in the weight formulas, and
the retained coordinate is 2. See Section 7 of LIMIT.md.
"""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline import HERE, build, fmt, require
from initial import STANDARD, LARGER
from propagate import children
from obstruction import K, lower


def ordered_weights(block):
    q, w = block.law(K)
    n = block.size
    old = block.masses(K, 0)[1]
    odd = q[::2][::-1]
    H = block.zeta([v * m for v, m in zip(odd, old)])[::-1]
    edge = sum(v * u for v, u in zip(old, block.zeta(old)[::-1])) / 2
    coeff = w.copy()
    for t in range(n):
        amount = H[t]
        for h, j, p in children(block, t):
            bonus = odd[h] - odd[t] + H[t] - H[h]
            require(bonus >= 0, "edge order")
            amount += bonus / (p - 1)
        coeff[2 * t + 1] -= amount
        coeff[2 * t] += amount
    # Allow the entire (unclipped) 3,5 correction.
    for t in range(0, n, 4):
        m = 2 * (block.full ^ (t | 1)) + 1
        power = q[m ^ 4] - q[m]
        require(power >= 0, "5-miss allowance")
        coeff[2 * t + 2] -= power / 2
        coeff[2 * t] += power / 4
    require(min(coeff) > 0, "positive prices")
    return q[-1], edge, coeff


def run(serial, large):
    block = LARGER if large else STANDARD
    q, edge, weights = ordered_weights(block)
    print("Initial primes", block.primes, "retained prime 2, increasing order")
    print("Q upper", fmt(q), "minimum weight lower", fmt(min(weights), False), flush=True)
    with TemporaryDirectory(prefix="c90-enlarged-") as folder:
        tmp = Path(folder)
        ref = (HERE / "reference37.txt").read_text(encoding="ascii").split()
        if not large:
            ref = [(HERE / "reference.txt").read_text(encoding="ascii").split()[0]] + ref
        require(len(ref) == 6482 - int(large), "reference")
        (tmp / "reference.txt").write_text(" ".join(ref), encoding="ascii")
        flags = ["-DINCLUDE_37" if large else "-DLONG_31"]
        if not serial:
            flags += ["-fopenmp"]
        exe = build(tmp, "bound", HERE / "reciprocal.cpp", flags)
        price = lower(tmp, exe, weights, block)
    gap = price - q - edge
    print("Price after old-later and transported allowances lower", fmt(price, False))
    print("Old-old allowance upper", fmt(edge))
    print("Enlarged budget residual lower", fmt(gap, False))
    require(gap > 0, "positive margin needed")
    print("PASS for the stated method only. This gives no lower bound on C90.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--include-37", action="store_true")
    parser.add_argument("--serial", action="store_true")
    args = parser.parse_args()
    run(args.serial, args.include_37)
