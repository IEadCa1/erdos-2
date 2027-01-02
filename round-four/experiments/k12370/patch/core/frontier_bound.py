"""Evaluate the two old-row projections on the same first assignments."""

from dataclasses import replace
from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline import HERE, F, fmt, build, require
from contrast_budget import Contrast
from deeper import Deeper
from extended import evaluate_extended
from frontier import proposal
from haar import build_checker, forms, pivots
from initial import Initial
from joint_renewal import set_links
from ordered_bound import AUXILIARY, HORIZON
from two_tables import STANDARD_RATES, extend

K = 12375


def collect(tmp, alt):
    block = Initial(43, HERE / "support43.txt")
    require(
        block.primes == (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43),
        "prime block",
    )
    rest = extend(tmp, block, alt, HORIZON, K)
    parts = evaluate_extended(
        tmp, K, alt, block, STANDARD_RATES, joint_tables=True, families=True
    )
    require(
        rest < parts[0][-1] and rest + F(1, 10**6) < F(145, 10**6),
        "enlargement allowance",
    )
    return (block, K, rest, *parts)


def calculate(tmp, state, dense=False):
    block, k, rest, tables, first, second, restricted, one = state
    require(k == K and block.last == 43, "cutoff")
    exe = (
        build_checker(tmp, block, True, True)
        if dense
        else build(tmp, "panel", HERE / "block_check.cpp")
    )
    raw, additional, aux_diag = proposal(block, 12391, revised=True)
    cert = (k, *raw[1:])
    if k == 12370:
        from redirect import move

        move(cert)
    set_links(cert, "coupled-links.gz")
    policy = Deeper(
        tmp,
        exe,
        True,
        k,
        "fused-colors.gz",
        floor=F(219040, 10**6),
        extra=F(665, 100000),
    )
    policy.params = replace(
        policy.params,
        limit=F(154, 100000),
        vacancy=F(426407, 10**8),
        power=3,
        anchor=F(130, 1000),
    )
    policy.paired_file = "fused-pairs.gz"
    policy.boosted = True
    policy.mark = first
    policy.second = second
    policy.restricted = restricted
    policy.onlyone = one
    policy.intervals = "revised.gz" if k == 12370 else "coupled-intervals.gz"
    policy.link_prices = "coupled-marks.gz"
    policy.inside = "coupled"
    policy.reinforce = True
    aux = Contrast(tmp, exe, True, AUXILIARY)
    aux.replacement = aux_diag
    value, gap = forms(
        tmp,
        tables,
        cert,
        block=block,
        uncovered=F(),
        first_three=True,
        palette=policy,
        transport="all-odd",
        compatible=True,
        contrast_proof=aux,
        word_prices=HERE / "coupled-signs.hgz",
        equilibrate=False,
        additional=additional,
    )
    require(
        policy.valid and aux.done and aux.first_only and policy.parity and policy.pairs,
        "common prices",
    )
    value += tables[-1] - rest
    print("Replacement of original tail lower", fmt(tables[-1] - rest, False))
    print(
        "Charged gap upper", fmt(gap), "deduction lower", fmt(value, False), flush=True
    )
    aux.validate(block)
    pivots(tmp, exe, 3, block, first_extra=len(additional) + 1)
    policy.secants.verify_other(tmp, exe)
    print("Final endpoint upper", fmt(1 + gap - value))
    if value <= gap:
        print("No exclusion. Remaining excess upper", fmt(gap - value), flush=True)
        raise ValueError("positive separation required")
    print("Final separation lower", fmt(value - gap, False))
    print(
        "PASS paired old assignments, cutoff", k, "candidate C90 <=", k - 1, flush=True
    )
    return value - gap


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--alternate", action="store_true")
    cli.add_argument("--dense", action="store_true")
    cli.add_argument("--keep", type=Path)
    opt = cli.parse_args()
    with TemporaryDirectory(prefix="c90-old-") as base:
        tmp = opt.keep.resolve() if opt.keep else Path(base) / "output"
        tmp.mkdir(parents=True, exist_ok=False)
        print(
            "Unrestricted cutoff",
            K,
            "route",
            "alternate" if opt.alternate else "direct",
            flush=True,
        )
        calculate(tmp, collect(tmp, opt.alternate), opt.dense)
