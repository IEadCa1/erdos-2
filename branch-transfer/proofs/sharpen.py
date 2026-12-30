"""Test all moduli >= 12428 with three simultaneous contrast bounds."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline import HERE, F, fmt, require
from continuation import STANDARD_RATES, K
from contrast_budget import Contrast
from extended import evaluate_extended
from haar import build_checker, forms, pivots, read
from initial import Initial
from split_budget import TESTS
from total_demand import Total
from two_tables import delete, extend, new_table

FIRST = 12428


def run(tmp, alternate, dense):
    block = Initial(43, HERE / "support43.txt")
    rest = extend(tmp, block, alternate, F(1436, 10**7))
    tables = evaluate_extended(tmp, K, alternate, block, STANDARD_RATES)
    top = new_table(tmp, alternate, block, FIRST)
    cert = read(HERE / "haar12465.txt.gz", block)
    p = TESTS[FIRST]
    E = delete(block, FIRST)
    require(
        cert[:2] == (K, 3)
        and p.k == K == 12465
        and FIRST == 12428
        and 0 < E <= p.old_drop
        and 0 < rest < tables[-1],
        "simultaneous test configuration",
    )
    check = build_checker(tmp, block, dense, True)
    print("Minimum under examination", FIRST, flush=True)
    colors = Total(tmp, check, dense, p, top)
    bundle = Contrast(tmp, check, dense)
    score, gap = forms(
        tmp,
        tables,
        cert,
        compatible=alternate,
        block=block,
        transport="all-odd",
        equilibrate=not dense,
        uncovered=E + p.enlargement,
        first_three=True,
        palette=colors,
        contrast_proof=bundle,
    )
    require(colors.valid and bundle.done, "all auxiliary payments")
    score += tables[-1] - rest + colors.recovery
    print(
        "Charged gap upper", fmt(gap), "deduction lower", fmt(score, False), flush=True
    )
    del cert
    bundle.validate(block)
    print("Checking the three main binary forms", flush=True)
    pivots(tmp, check, 3, block)
    print("Final endpoint upper", fmt(1 + gap - score))
    print("Final separation lower", fmt(score - gap, False))
    require(score > gap, "simultaneous full comparison")
    print("PASS under the strengthened contrast comparison, C90 <= 12427")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--dense", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-contrast-") as path:
        run(Path(path), args.alternate, args.dense)
