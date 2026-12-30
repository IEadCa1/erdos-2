"""Upper limit of the single-prime pair method, for every initial order.

The number proved positive here is a residual in a specified comparison
model. This calculation makes no assertion of existence of a covering.
"""

from argparse import ArgumentParser
from math import prod
from pathlib import Path
from fractions import Fraction as F
from tempfile import TemporaryDirectory
import os
import re
import subprocess

from baseline import HERE, S, sub, require, fmt
from initial import STANDARD, LARGER

K = 10001


def prices(block=STANDARD):
    P = block.primes
    FULL = (1 << len(P)) - 1
    # All sums here are exact rationals. Use the interleaved support masks
    # (presence of 2 is the low bit) to check the initial masses a second way.
    Q, _ = block.law(K)
    mass = [F(1, prod(p - 1 for j, p in enumerate(P) if v >> j & 1)) for v in range(FULL + 1)]
    for n in range(1, K):
        x = n
        mask = 0
        for j, p in enumerate(P):
            while x % p == 0:
                mask |= 1 << j
                x //= p
        if x == 1:
            mass[mask] -= F(1, n)
    by_depth = block.masses(K, 1)
    require(
        mass[0] == 0
        and min(mass) >= 0
        and mass[::2] == by_depth[0]
        and mass[1::2] == [v + w for v, w in zip(*by_depth[1:])],
        "support sums",
    )
    all_weights = {}
    all_edges = {}
    for j, p in enumerate(P):
        bit = 1 << j
        # pressure[R|bit] will contain sum of q_i for S_i contained in R.
        pressure = [Q[FULL ^ m] * mass[m] if m & bit else F(0) for m in range(FULL + 1)]
        for b in range(len(P)):
            if b == j:
                continue
            for m in range(FULL + 1):
                if m >> b & 1:
                    pressure[m] += pressure[m ^ (1 << b)]
        other = FULL ^ bit
        old = sum(mass[x | bit] * sum(mass[y | bit] for y in sub(other ^ x)) for x in sub(other)) / 2
        all_edges[p] = old
        effective = []
        for v in range(FULL + 1):
            m = FULL ^ v
            if v & bit:
                weight = Q[m] - pressure[m | bit]
                require(weight >= Q[m | bit] > 0, "positive retained weight")
            else:
                # Worst absent-prime prefix after the retained axis.
                rest = sorted(
                    (Q[m ^ (1 << a)] - Q[m], r) for a, r in enumerate(P) if a != j and m >> a & 1
                )
                weight = Q[m]
                factor = F(1)
                for diff, r in [(Q[m ^ bit] - Q[m], p)] + rest:
                    require(diff >= 0, "support order")
                    weight -= factor * diff / (r - 1)
                    factor *= F(r, r - 1)
                require(weight > 0, "positive initial weight")
                weight += pressure[m] / (p - 1)
            effective.append(weight)
        all_weights[p] = effective
    return Q[-1], all_edges, all_weights


def lower(tmp, exe, coeff, block=STANDARD):
    P = block.primes
    eta = prod(F(p - 1, p) for p in P)
    scaled = [int(x * S * eta) for x in coeff]
    require(len(scaled) == 1 << len(P) and 0 < min(scaled) <= max(scaled) < S, "weight scale")
    (tmp / "barW.txt").write_text(" ".join(map(str, scaled)), encoding="ascii")
    report = subprocess.check_output([str(exe)], cwd=tmp, text=True)
    print(report.strip(), flush=True)
    nums = re.findall(r"^uniform lower numerator = ([0-9]+)$", report, flags=re.M)
    require(len(nums) == 1, "lower certificate")
    return F(int(nums[0]), S)


def run(serial, pooled, large=False):
    block = LARGER if large else STANDARD
    P = list(block.primes)
    q, pairs, weights = prices(block)
    print("Initial block", P, flush=True)
    print("Q upper", fmt(q))
    groups = [P] if pooled else [P[:1], P[1:]]
    with TemporaryDirectory(prefix="c90-reciprocal-") as path:
        tmp = Path(path)
        ref = (HERE / ("reference37.txt" if large else "reference.txt")).read_text(encoding="ascii")
        require(len(ref.split()) == (6481 if large else 3234), "reference size")
        (tmp / "reference.txt").write_text(ref, encoding="ascii")
        exe = tmp / ("bound.exe" if os.name == "nt" else "bound")
        flags = ["-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror", "-ftrapv", "-D_GLIBCXX_ASSERTIONS"]
        if large:
            flags.append("-DINCLUDE_37")
        if not serial:
            flags.append("-fopenmp")
        subprocess.run(
            [os.environ.get("CXX", "g++"), *flags, str(HERE / "reciprocal.cpp"), "-o", str(exe)],
            cwd=tmp,
            check=True,
        )
        residuals = []
        for group in groups:
            print("Retained prime in", group, flush=True)
            coeff = list(map(min, zip(*(weights[p] for p in group))))
            price = lower(tmp, exe, coeff, block)
            edge = max(pairs[p] for p in group)
            gap = price - q - edge
            require(gap > 0, "separation failed")
            print("Old pair ceiling upper", fmt(edge))
            print("Price after all old-later edges lower", fmt(price, False))
            print("Margin over Q after both classes of edges", fmt(gap, False))
            residuals.append(gap)
    goal = F(0) if large else (F(7, 10000) if pooled else F(24, 10000))
    require(min(residuals) > goal, "uniform lower target failed")
    print(f"All {len(P)}! orders. Uniform residual lower", fmt(min(residuals), False))
    print("PASS for the specified method only. No lower bound on C90 follows.")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--serial", action="store_true", help="compile without OpenMP")
    ap.add_argument("--pooled", action="store_true", help="one weaker certificate for all axes")
    ap.add_argument(
        "--include-37", action="store_true", help="test the larger initial block through 64997"
    )
    args = ap.parse_args()
    run(args.serial, args.pooled, args.include_37)
