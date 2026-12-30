"""Full comparison from the actual cutoff 12427, with seven integer forms.

Retain the earlier request lists and replace the free binary diagonals.
Clip every request on the rebuilt tables, under both rounding conventions.
"""

import gzip
from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline import HERE, F, fmt, require
from continuation import STANDARD_RATES
from contrast_budget import Contrast
from extended import evaluate_extended
from haar import build_checker, forms, pivots, read
from initial import Initial
from total_demand import GENERAL, Total
from two_tables import extend

BASE = 12427
PROFILE = replace(
    GENERAL,
    k=BASE,
    old_drop=F(),
    enlargement=F(),
    extension=F(145, 10**6),
    floor=F(21868, 100000),
)


def proposals(block):
    raw = read(HERE / "haar12465.txt.gz", block)
    require(raw[:2] == (12465, 3), "format of the common requests")
    n = 2 * len(raw[2])
    require(n == 16384, "number of original coordinates")
    with gzip.open(HERE / "local12427.gz", "rt", encoding="ascii") as stream:
        for weights, _ in raw[5]:
            d = list(map(int, stream.readline().split()))
            require(
                len(d) == n and all(0 < x < 1 << 49 for x in d), "new ordinary diagonal"
            )
            weights[:n] = d
        require(not stream.read().strip(), "trailing data")
    return (BASE,) + raw[1:]


def run(tmp, alternate, dense):
    block = Initial(43, HERE / "support43.txt")
    require(
        BASE == 12427
        and PROFILE.k == BASE
        and not PROFILE.enlargement
        and not PROFILE.old_drop,
        "single cutoff",
    )
    rest = extend(tmp, block, alternate, F(1436, 10**7), BASE)
    data = evaluate_extended(tmp, BASE, alternate, block, STANDARD_RATES)
    require(rest < data[-1] and rest + F(1, 10**6) < PROFILE.extension, "horizon")
    cert = proposals(block)
    exe = build_checker(tmp, block, dense, True)
    colors = Total(tmp, exe, dense, PROFILE)
    bonus = Contrast(tmp, exe, dense, "contrast12427.txt.gz")
    score, gap = forms(
        tmp,
        data,
        cert,
        block=block,
        uncovered=F(),
        first_three=True,
        palette=colors,
        transport="all-odd",
        compatible=True,
        contrast_proof=bonus,
        equilibrate=not dense,
    )
    require(colors.valid and bonus.done, "auxiliary payments")
    del cert
    print("Replacement of original tail lower", fmt(data[-1] - rest, False))
    score += data[-1] - rest
    print(
        "Charged gap upper", fmt(gap), "deduction lower", fmt(score, False), flush=True
    )
    bonus.validate(block)
    print("Checking the three main binary forms", flush=True)
    pivots(tmp, exe, 3, block)
    print("Final endpoint upper", fmt(1 + gap - score))
    print("Final separation lower", fmt(score - gap, False))
    require(score > gap, "comparison at the new cutoff")
    print("PASS under the one-table comparison, C90 <= 12426")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--dense", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-one-table-") as folder:
        run(Path(folder), args.alternate, args.dense)
