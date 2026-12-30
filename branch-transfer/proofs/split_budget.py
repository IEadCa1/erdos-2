"""Residual budgets for common binary labels at two near-extremal cutoffs.

No exclusion follows just from the positive excesses here. See COUNT_CUTS.md.
The two comparisons reuse the ordinary cutoff, the proposed prices and rates.
Only the enlarged upper tables, old deletions and scalar budgets change.
"""

from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline import HERE, F, fmt, require
from continuation import STANDARD_RATES, K
from extended import evaluate_extended
from haar import build_checker, forms, pivots, read
from initial import Initial
from total_demand import GENERAL, Total
from two_tables import delete, extend, new_table

TESTS = {
    12428: replace(
        GENERAL,
        floor=F(21855, 100000),
        enlargement=F(45, 100000),
        extension=F(60, 100000),
    ),
    12401: replace(
        GENERAL,
        floor=F(21799, 100000),
        enlargement=F(83, 100000),
        extension=F(98, 100000),
        old_drop=GENERAL.old_drop + F(1, 12420) + F(1, 12427),
    ),
}
BUDGET = {12428: F(47, 10**6), 12401: F(600, 10**6)}


def identical(a, b):
    with a.open("rb") as u, b.open("rb") as v:
        while True:
            x = u.read(1 << 20)
            if x != v.read(1 << 20):
                return False
            if not x:
                return True


def run(tmp, alternate, dense):
    block = Initial(43, HERE / "support43.txt")
    rest = extend(tmp, block, alternate, F(1436, 10**7))
    tables = evaluate_extended(tmp, K, alternate, block, STANDARD_RATES)
    check = build_checker(tmp, block, dense, True)
    cert = read(HERE / "haar12465.txt.gz", block)
    require(cert[:2] == (12465, 3) and K == 12465 and 0 < rest < tables[-1], "profile")
    saved = None
    for first, p in TESTS.items():
        print("Minimum under examination", first, flush=True)
        top = new_table(tmp, alternate, block, first)
        E = delete(block, first)
        require(0 < E <= p.old_drop, "upper cost of the omitted initial moduli")
        work = tmp / str(first)
        work.mkdir()
        colors = Total(work, check, dense, p, top)
        score, gap = forms(
            work,
            tables,
            cert,
            compatible=alternate,
            block=block,
            transport="all-odd",
            equilibrate=not dense,
            uncovered=E + p.enlargement,
            first_three=True,
            palette=colors,
        )
        require(colors.valid, "color check")
        score += tables[-1] - rest + colors.recovery
        print("Charged gap upper", fmt(gap), "deduction lower", fmt(score, False))
        print(
            "Split budget at",
            first,
            "upper",
            fmt(gap - score),
            "cap",
            fmt(BUDGET[first]),
            flush=True,
        )
        require(0 < gap - score < BUDGET[first], "residual budget")
        if saved is not None:
            for name in ("digit1.txt", "digit2.txt", "digit3.txt", "demand.txt"):
                require(
                    identical(saved / name, work / name), "different matrix " + name
                )
            print("Identical binary and color matrix files", flush=True)
        else:
            saved = work
    del cert
    pivots(saved, check, 3, block)
    print("PASS under the enlarged comparison, upper bounds on the split prices")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--dense", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-branches-") as path:
        run(Path(path), args.alternate, args.dense)
