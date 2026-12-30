"""Exclusion at minimum 12433 using colored support inheritance.

The full comparison is applied to the larger function before passing to
bounds on changed ordered prices. Only the second upper table is new.
"""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline import HERE, F, fmt, require
from continuation import STANDARD_RATES, K
from extended import evaluate_extended
from haar import build_checker, forms, pivots, read
from inheritance import Inherited
from initial import Initial
from two_tables import ENLARGEMENT, FIRST, delete, extend, new_table


def run(tmp, alternate, dense):
    block = Initial(43, HERE / "support43.txt")
    rest = extend(tmp, block, alternate)
    tables = evaluate_extended(tmp, K, alternate, block, STANDARD_RATES)
    top = new_table(tmp, alternate, block)
    cert = read(HERE / "haar12465.txt.gz", block)
    require(cert[:2] == (K, 3) and FIRST == 12433, "cutoffs and depth")
    E = delete(block)
    require(
        0 < E <= F(1, 12441) + F(1, 12464) and 0 < rest < tables[-1],
        "deletions and horizon",
    )
    check = build_checker(tmp, block, dense, True)
    print("First allowed with inherited prices", FIRST, flush=True)
    colors = Inherited(tmp, check, dense, top)
    score, gap = forms(
        tmp,
        tables,
        cert,
        compatible=alternate,
        block=block,
        transport="all-odd",
        equilibrate=not dense,
        uncovered=E + ENLARGEMENT,
        first_three=True,
        palette=colors,
    )
    require(colors.valid, "inheritance proof")
    print("Charged comparison gap upper", fmt(gap))
    print("Recovery in the integrated estimate lower", fmt(colors.recovery, False))
    print(
        "Replacement of original tail lower", fmt(tables[-1] - rest, False), flush=True
    )
    score += tables[-1] - rest + colors.recovery
    del cert
    pivots(tmp, check, 3, block)
    print("Final deduction lower", fmt(score, False))
    print("Final endpoint upper", fmt(1 + gap - score))
    print("Final separation lower", fmt(score - gap, False))
    require(score > gap, "full comparison")
    print("PASS under the inherited color comparison, C90 <= 12432")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--dense", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-inherited-") as path:
        run(Path(path), args.alternate, args.dense)
