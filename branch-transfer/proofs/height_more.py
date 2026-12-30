"""Recheck the missing-bit argument using the continuation and branch prices.

The restricted comparison stops reading binary digits after the sixth.
See HEIGHT.md, CONTINUATION.md and PARTNERS.md.
"""

from argparse import ArgumentParser
from bisect import bisect_left
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import check_output
from fractions import Fraction as F

from baseline import HERE, require, build, fmt
from haar import forms, pivots, build_checker, read
from height import Limited, K, CAP, evaluate
from continuation import check_coefficients, parse
from branch_prices import report as single
from side_prices import report
from scalar import initial, S


LOSS = F(163, 100000)
UPPER = F(1043, 1000000)


def weighted(text, block):
    """Use the checked W bounds on each individual odd support."""
    top, tab, *rest = text.splitlines()
    label, raw_slope, size = tab.split()
    unit = 1 << 54
    hlim = int(raw_slope)
    require(
        label == "Rough" and len(rest) == int(size) + 1 and 0 < hlim < 256 * unit,
        "initial heights",
    )
    values = [tuple(map(int, row.split())) for row in rest[:-1]]
    require(all(len(row) == 2 for row in values), "two columns")
    h, x = zip(*values)
    require(
        h[0] == 1
        and all(a < b for a, b in zip(h, h[1:]))
        and all(0 <= q <= hlim * r for r, q in values),
        "Knot order",
    )
    plain, cubic, grid = parse(top + "\n" + rest[-1], height=True)
    require(not grid, "restricted end")
    W = block.law(K)[0][::2][::-1]
    mean, _, mass = initial(list(block.odd), W)
    total = 0
    for e in range(7):
        discount = 0
        for a, v in mass.items():
            t = a * (e + 1)
            i = bisect_left(h, t)
            if i < len(h):
                discount += v * max(0, hlim * t - x[i])
        # In the last place combine all exponents at least six.
        total += (hlim * mean * (e + 1) - discount) * (1 << max(0, 5 - e))
    val = F(total, unit * S * 64)
    require(val > 0, "initial integration")
    print("Support weighted horizon upper", fmt(val))
    return min(plain, val) + cubic


def run(tmp, dense):
    block = Limited()
    rates = HERE / "height128.txt"
    check_coefficients(block, height=True)
    prog = build(tmp, "suffix", HERE / "suffix.cpp", ["-DSHORT_BINARY"])
    width, base = (2048, 256) if dense else (2048, 512)
    print("Restricted grid", width, base, flush=True)
    out = check_output(
        [str(prog), str(rates), str(width), str(base)], cwd=tmp, text=True
    )
    updated = weighted(out, block)
    require(0 < updated < UPPER, "new restricted allowance")
    print(
        "Restricted total charge upper",
        fmt(updated),
        "common cap",
        UPPER,
        flush=True,
    )
    cert = read(HERE / "height128.txt.gz", block)
    require(cert[:2] == (K, 3) and CAP == 6, "fixed restricted comparison")
    print(
        "Cutoff",
        K,
        "restrict v2 at most",
        CAP,
        "permitted scaled uncovered mass",
        LOSS,
        flush=True,
    )
    table, previous, params, rows = evaluate(tmp, block, rates)
    score, gap = forms(
        tmp, table, cert, block=block, transport="allocated", uncovered=LOSS
    )
    require(UPPER < table[-1] and previous < table[-1], "replace the whole tail")
    gain = table[-1] - UPPER
    print("Full replacement credit lower", fmt(gain, False))
    score += gain
    D = cert[1]
    del cert
    pivots(tmp, build_checker(tmp, block, dense), D, block)
    print("Deduction lower", fmt(score, False), "required excess upper", fmt(gap))
    print("Endpoint upper", fmt(1 + gap - score))
    require(score > gap, "no restricted separation")
    first = single(params, rows, LOSS, HERE / "branch_prices.txt")
    require(first == 27, "one-list estimate")
    count = report(params, rows, LOSS)
    print(
        "PASS under the continuation reduction, at least",
        count,
        "original moduli divisible by 128",
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--dense", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-bit-seven-") as folder:
        run(Path(folder), args.dense)
