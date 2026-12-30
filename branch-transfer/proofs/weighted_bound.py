"""The weighted rearrangement bound with eight ternary types.

One cutoff is used for the odd polynomials, ordinary price boxes,
the two lists with joint divisors removed, and the extended horizon.
"""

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

PROFILES = {12385: "stair.gz", 12389: "multi.gz"}
MINIMUM = min(PROFILES)


def collect(tmp, k, alternate=False):
    require(k in PROFILES, "joint cutoff")
    block = Initial(43, HERE / "support43.txt")
    rest = extend(tmp, block, alternate, HORIZON, k)
    tables, first, second, restricted, one = evaluate_extended(
        tmp, k, alternate, block, STANDARD_RATES, joint_tables=True, families=True
    )
    require(rest < tables[-1] and rest + F(1, 10**6) < F(145, 10**6), "horizon")
    return block, k, rest, tables, first, second, restricted, one


def check(tmp, data, dense=False):
    block, k, rest, tables, first, second, restricted, one = data
    require(k in PROFILES and block.last == 43, "common prefix")
    exe = (
        build_checker(tmp, block, True, True)
        if dense
        else build(tmp, "panel", HERE / "block_check.cpp")
    )
    # The older request file supplies edge offers and auxiliary prices only.
    proposal0, add, aux_diag = proposal(block, 12391)
    cert = (k, *proposal0[1:])
    demand = Deeper(
        tmp, exe, True, k, PROFILES[k], floor=F(21909, 100000), extra=F(670, 100000)
    )
    demand.params = replace(demand.params, limit=F(123, 100000))
    demand.mark = first
    demand.second = second
    demand.restricted = restricted
    demand.onlyone = one
    demand.intervals = "matched-intervals.gz"
    demand.link_prices = "mark-contacts.gz"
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
        word_prices=HERE / "aligned-signed-levels.hgz",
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
    print("PASS weighted rearrangement and shared marked laws, C90 <=", k - 1)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--alternate", action="store_true", help="complementary recurrence"
    )
    parser.add_argument(
        "--dense", action="store_true", help="explicit congruence elimination"
    )
    parser.add_argument("--cutoff", type=int, choices=sorted(PROFILES), default=MINIMUM)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-weighted-") as folder:
        tmp = Path(folder)
        check(tmp, collect(tmp, args.cutoff, args.alternate), args.dense)


if __name__ == "__main__":
    main()
