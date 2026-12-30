"""Extend the finite-prime test to six windows with an unrestricted tail.

The same comparison and price file work for all six projections at 10001.
See PRIME_WINDOWS.md for the charging and compression arguments.
"""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from alphabet import consequences, leading, primes
from baseline import HERE, build, fmt, require
from continuation import check_coefficients, parse
from haar import build_checker, forms, pivots, read
from initial import Initial
from palette import RANK_EXT, Palette
from rank import LAST, K, table

# If every original modulus is at least 10001, the prime spectrum must
# meet each (a,b] even after compressing the primes no larger than b.
WINDOWS = (
    (4493, 75000),
    (4507, 85000),
    (4513, 100000),
    (4517, 120000),
    (4519, 160000),
    (4523, 400000),
)


def bounds(tmp, block, alt, rates):
    require(block.last == 43 and K == 10001 and LAST == 4493, "rank profile")
    beginning = primes(LAST)
    require(
        len(beginning) == 610 and tuple(beginning[:14]) == block.primes,
        "rank prime list",
    )
    nums = list(map(int, rates.read_text(encoding="ascii").split()))
    require(
        len(nums) == len(beginning) - 14 and all(0 < v <= 700000 for v in nums),
        "rate list for first 596 stages",
    )
    check_coefficients(block, cutoff=K)
    exe = build(tmp, "spectrum", HERE / "suffix.cpp", ["-DPRIME_WINDOWS"])
    width, base = (2048, 256) if alt else (4096, 512)
    print("Window grid", width, base, flush=True)
    for j, (p, B) in enumerate(WINDOWS):
        ps = primes(p)
        require(ps[-1] == p and len(ps) == 610 + j and p < B, "consecutive horizon")
        output = check_output(
            [str(exe), str(rates), str(width), str(base), str(p), str(B)],
            cwd=tmp,
            text=True,
        )
        value, error, grid = parse(output, height=True)
        require(not grid and value > 0 and error > 0, "window output")
        print(
            "Omitted interval",
            p,
            B,
            "total upper",
            fmt(value + error),
            "cap",
            fmt(RANK_EXT),
            flush=True,
        )
        require(value + error < RANK_EXT, "window charge")
    print("PASS all supplementary prime ranges")
    return RANK_EXT


def run(tmp, alt, dense, only=False):
    block = Initial(43, HERE / "support43.txt")
    rates = HERE / "rank4493.txt"
    extra = bounds(tmp, block, alt, rates)
    if only:
        return
    data = table(tmp, alt, LAST, block, rates)
    cert = read(HERE / "rank4493.txt.gz", block)
    require(cert[:2] == (K, 3), "finite comparison")
    check = build_checker(tmp, block, dense, True)
    colors = Palette(tmp, check, dense)
    score, gap = forms(
        tmp,
        data,
        cert,
        compatible=alt,
        block=block,
        transport="all-odd",
        equilibrate=not dense,
        uncovered=extra,
        first_three=True,
        palette=colors,
    )
    require(colors.valid, "rank palette")
    del cert
    print("Charged window comparison gap upper", fmt(gap), flush=True)
    pivots(tmp, check, 3, block)
    print("Final deduction lower", fmt(score, False))
    print("Final endpoint upper", fmt(1 + gap - score))
    print("Final separation lower", fmt(score - gap, False))
    require(score > gap, "rank comparison")
    for j, (p, B) in enumerate(WINDOWS):
        count, bound, size = consequences(p)
        require(count == 611 + j and p < bound <= B, "rank consequences")
        factor, exponent = leading(2 * size)
        print(
            "Through",
            B,
            "different primes",
            count,
            "above 100",
            count - 25,
            "above 600",
            count - 109,
            "last at least",
            bound,
            "product with seventh bit above",
            f"{factor}e{exponent}",
        )
    print("PASS under the window comparison, at least 616 LCM primes through 400000")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--alternate", action="store_true")
    ap.add_argument("--dense", action="store_true")
    ap.add_argument(
        "--only-cost", action="store_true", help="verify the six range costs alone"
    )
    a = ap.parse_args()
    with TemporaryDirectory(prefix="c90-windows-") as tmp:
        run(Path(tmp), a.alternate, a.dense, a.only_cost)
