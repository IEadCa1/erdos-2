"""Recompute the untrimmed color comparison and the retuned binary prices.

One cutoff is used for the odd polynomials, ordinary price boxes,
the two lists with joint divisors removed, and the extended horizon.
"""

import gzip
from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline import HERE, F, build, fmt, require
from contrast_budget import Contrast
from deeper import Deeper
from extended import evaluate_extended
from frontier import proposal
from haar import build_checker, forms, pivots
from initial import Initial
from ordered_bound import AUXILIARY, HORIZON
from two_tables import STANDARD_RATES, extend

MINIMUM = 12376
CUTOFFS = (12376, 12377, 12384)


def collect(tmp, k, alternate=False):
    require(k in CUTOFFS, "joint cutoff")
    block = Initial(43, HERE / "support43.txt")
    rest = extend(tmp, block, alternate, HORIZON, k)
    tables, first, second, restricted, one = evaluate_extended(
        tmp, k, alternate, block, STANDARD_RATES, joint_tables=True, families=True
    )
    require(rest < tables[-1] and rest + F(1, 10**6) < F(145, 10**6), "horizon")
    return block, k, rest, tables, first, second, restricted, one


def set_links(cert, filename):
    # Only the residual-law diagonal entries are replaced here. Ordinary
    # diagonals and the two parity intervals are checked by Secants.
    with gzip.open(HERE / filename, "rt", encoding="ascii") as stream:
        require(stream.readline().strip() == "C90-inherited-price-1", "link header")
        for vector, cuts in cert[5]:
            entries = [int(x) for x in stream.readline().split()]
            require(
                not cuts
                and len(vector) == 16384 + len(entries)
                and all(0 <= x < 1 << 49 for x in entries),
                "link costs",
            )
            vector[16384:] = entries
        require(not stream.read().strip(), "no extra links")


def check(tmp, data, dense=False):
    block, k, rest, tables, first, second, restricted, one = data
    require(k in CUTOFFS and block.last == 43, "common prefix")
    exe = (
        build_checker(tmp, block, True, True)
        if dense
        else build(tmp, "panel", HERE / "block_check.cpp")
    )
    # The older request file supplies edge offers and auxiliary prices only.
    proposal0, add, aux_diag = proposal(block, 12391, revised=k == 12376)
    cert = (k, *proposal0[1:])
    expanded = k in (12376, 12377)
    tag = "coupled" if k == 12376 else "conditional" if expanded else "retuned"
    set_links(cert, tag + "-links.gz")
    demand = Deeper(
        tmp,
        exe,
        True,
        k,
        "conditional-colors.gz" if expanded else "uncapped-colors.gz",
        floor=F(21900 if k == 12376 else 21904 if expanded else 21905, 100000),
        extra=F(665 if expanded else 672, 100000),
    )
    demand.params = replace(demand.params, limit=F(154, 100000))
    demand.mark = first
    demand.second = second
    demand.restricted = restricted
    demand.onlyone = one
    demand.intervals = tag + "-intervals.gz"
    demand.link_prices = tag + "-marks.gz"
    demand.inside = tag
    demand.reinforce = True
    aux = Contrast(tmp, exe, True, AUXILIARY)
    aux.replacement = aux_diag
    value, gap = forms(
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
        word_prices=HERE / (tag + "-signs.hgz"),
        equilibrate=False,
        additional=add,
    )
    require(demand.valid and aux.done and demand.parity, "checked components")
    print("Replacement of original tail lower", fmt(tables[-1] - rest, False))
    value += tables[-1] - rest
    print(
        "Charged gap upper", fmt(gap), "deduction lower", fmt(value, False), flush=True
    )
    aux.validate(block)
    print("Checking the three main binary forms", flush=True)
    pivots(tmp, exe, 3, block, first_extra=len(add) + 1)
    demand.secants.verify_other(tmp, exe)
    print("Final endpoint upper", fmt(1 + gap - value))
    print("Final separation lower", fmt(value - gap, False))
    require(value > gap, "strict separation")
    print("PASS full inheritance and retuned levels, C90 <=", k - 1)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--alternate", action="store_true", help="complementary recurrence"
    )
    parser.add_argument(
        "--dense", action="store_true", help="explicit congruence elimination"
    )
    parser.add_argument("--cutoff", type=int, choices=CUTOFFS, default=MINIMUM)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-renewal-") as folder:
        tmp = Path(folder)
        check(tmp, collect(tmp, args.cutoff, args.alternate), args.dense)


if __name__ == "__main__":
    main()
