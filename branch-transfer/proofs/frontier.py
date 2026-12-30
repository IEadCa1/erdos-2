"""Test joint payments and shared binary errors at the selected cutoff."""

import gzip
from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline import HERE, F, build, fmt, require
from continuation import STANDARD_RATES
from contrast_budget import Contrast
from coupled_levels import prices
from deeper import Deeper
from extended import evaluate_extended
from haar import build_checker, forms, pivots
from initial import Initial
from ordered_bound import AUXILIARY, COLORS, HORIZON
from two_tables import extend

PROFILES = {
    12391: (F(21904, 100000), F(680, 100000)),
    12394: (F(21911, 100000), F(673, 100000)),
    12398: (F(21913, 100000), F(675, 100000)),
    12397: (F(219125, 1000000), F(672, 100000)),
}
SMALL = F(11, 10000)


def proposal(block, k, *, revised=False):
    """Keep the earlier residual prices, replace only ordinary diagonals."""
    price = prices(block, True, revised=revised)
    n = 8 * block.width
    file = "coherent.txt.gz" if k in (12391, 12394) else "paired-diag.txt.gz"
    with gzip.open(HERE / file, "rt", encoding="ascii") as stream:
        require(stream.readline().strip() == "C90-coupled-1", "profile header")
        diag = [list(map(int, stream.readline().split())) for i in range(7)]
        require(not stream.read().strip(), "excess data")
    require(
        n == 16384
        and [len(a) for a in diag] == [n] * 3 + [2048] + [n] * 3
        and all(0 < x < 1 << 49 for a in diag for x in a),
        "ordinary prices",
    )
    for (x, unused), row in zip(price[5], diag[:3]):
        require(len(x) >= n, "replacement domain")
        x[:n] = row
    return (k, *price[1:]), diag[3], diag[4:]


def compute(tmp, k, alternate=False):
    require(k in PROFILES, "joint threshold")
    block = Initial(43, HERE / "support43.txt")
    rest = extend(tmp, block, alternate, HORIZON, k)
    tables, d15, d21 = evaluate_extended(
        tmp, k, alternate, block, STANDARD_RATES, joint_tables=True
    )
    require(rest < tables[-1] and rest + F(1, 10**6) < F(145, 10**6), "horizon")
    return block, k, rest, tables, d15, d21


def check(tmp, data, dense=False, panel=False):
    block, k, rest, tables, d15, d21 = data
    floor, extra = PROFILES[k]
    require(not (panel and dense), "one integer check")
    exe = (
        build(tmp, "panel", HERE / "block_check.cpp")
        if panel
        else build_checker(tmp, block, dense, True)
    )
    plain = dense or panel
    cert, add, aux_diag = proposal(block, k)
    demand = Deeper(tmp, exe, plain, k, COLORS, floor=floor, extra=extra)
    demand.params = replace(demand.params, limit=SMALL)
    demand.mark = d15
    demand.second = d21
    demand.reinforce = True
    aux = Contrast(tmp, exe, plain, AUXILIARY)
    aux.replacement = aux_diag
    price, gap = forms(
        tmp,
        tables,
        cert,
        block=block,
        uncovered=F(),
        first_three=True,
        palette=demand,
        transport="all-odd",
        compatible=True,
        contrast_proof=aux,
        word_prices=HERE / "aligned-signed-levels.hgz",
        equilibrate=not plain,
        additional=add,
    )
    require(demand.valid and aux.done and demand.parity, "components")
    print("Replacement of original tail lower", fmt(tables[-1] - rest, False))
    price += tables[-1] - rest
    print(
        "Charged gap upper", fmt(gap), "deduction lower", fmt(price, False), flush=True
    )
    aux.validate(block)
    print("Checking the three main binary forms", flush=True)
    pivots(tmp, exe, 3, block, first_extra=len(add) + int(k in (12391, 12394)))
    if k == 12391:
        demand.secants.verify_other(tmp, exe)
    print("Final endpoint upper", fmt(1 + gap - price))
    print("Final separation lower", fmt(price - gap, False))
    require(price > gap, "joint parity prices")
    if k == 12397:
        from margin_band import premises

        require(cert[3] == [0, 3, 5], "reserve exponents")
        premises(block, price - gap, *aux.statistics, demand.exposure)
    if k == 12391:
        print("PASS under a common order and two parity intervals, C90 <=", k - 1)
    else:
        print("PASS under joint parity prices, C90 <=", k - 1)


def run(
    tmp,
    alternate=False,
    dense=False,
    reverse=False,
    shared=False,
    panel=False,
    intervals=False,
):
    require(sum((shared, reverse, intervals)) <= 1, "one cutoff per call")
    k = 12391 if intervals else 12394 if shared else 12397 if reverse else 12398
    check(tmp, compute(tmp, k, alternate), dense, panel)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--alternate", action="store_true")
    p.add_argument("--dense", action="store_true")
    p.add_argument(
        "--reverse",
        action="store_true",
        help="include the binary-free recovery at minimum 12397",
    )
    p.add_argument(
        "--shared",
        action="store_true",
        help="the shared rank calculation at minimum 12394",
    )
    p.add_argument(
        "--panel", action="store_true", help="use the bounded integer panel update"
    )
    p.add_argument(
        "--intervals", action="store_true", help="the joint two-cutoff test at 12391"
    )
    args = p.parse_args()
    with TemporaryDirectory(prefix="c90-parity-") as tmp:
        run(
            Path(tmp),
            args.alternate,
            args.dense,
            args.reverse,
            args.shared,
            args.panel,
            args.intervals,
        )
