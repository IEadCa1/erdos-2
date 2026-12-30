"""Full exclusion at minimum 12442, including first-ternary-digit prices.

The earlier program advance.py uses the unmodified payments at 5 and 7.
Here they are reduced before the joint payment is applied. See TRIADIC.md and COLORS.md.
"""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

from allowance import allowance
from baseline import HERE, F, fmt, require
from continuation import STANDARD_RATES, K, supplementary
from extended import evaluate_extended
from haar import build_checker, forms, pivots, read
from impulses import extra_columns
from initial import Initial
from palette import EXTENSION, Palette


def run(tmp, alternate, dense):
    block = Initial(43, HERE / "support43.txt")
    cap = supplementary(tmp, block, coarser=alternate)
    more = extra_columns(tmp, block, coarser=alternate)
    # The unweighted cubic remainder within cap is below 1/10^6.
    require(cap + more + F(1, 10**6) < EXTENSION, "aggregate extension")
    cert = read(HERE / "haar12465.txt.gz", block)
    require(cert[:2] == (K, 3), "three binary levels")
    check = build_checker(tmp, block, dense, True)
    tables = evaluate_extended(tmp, K, alternate, block, STANDARD_RATES)
    E = allowance(K, 12464, block, STANDARD_RATES)
    require(0 < E <= F(1, 12464), "missing old row")
    require(0 < cap < tables[-1], "fits preliminary tail")
    print("First allowed with ternary test", 12442)
    colors = Palette(tmp, check, dense)
    score, gap = forms(
        tmp,
        tables,
        cert,
        compatible=alternate,
        block=block,
        transport="all-odd",
        equilibrate=not dense,
        uncovered=E + more,
        first_three=True,
        palette=colors,
    )
    require(colors.valid, "ternary payment used")
    print("Combined supplementary charge in excess upper", fmt(E + more))
    print("Replacement of the original tail lower", fmt(tables[-1] - cap, False))
    print("Charged comparison gap upper", fmt(gap), flush=True)
    score += tables[-1] - cap
    depth = cert[1]
    del cert
    pivots(tmp, check, depth, block)
    print("Final deduction lower", fmt(score, False))
    print("Final endpoint upper", fmt(1 + gap - score))
    print("Final separation lower", fmt(score - gap, False))
    require(score > gap, "no ternary separation")
    print("PASS under the three-color matrix comparison, C90 <= 12441")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--alternate", action="store_true")
    ap.add_argument("--dense", action="store_true")
    flags = ap.parse_args()
    with TemporaryDirectory(prefix="c90-ternary-") as folder:
        run(Path(folder), flags.alternate, flags.dense)
