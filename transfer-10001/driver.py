"""Single-cutoff transfer of the c90-v3 comparison.

Called by verify.py in a fresh process, with an isolated copy of the
audited v3 sources and the changes visible in transfer.patch. The only
extra numerical inputs are the six ordinary diagonal vectors per route.
"""

import argparse
import gzip
import sys
from dataclasses import replace
from pathlib import Path

K = 10001
SIZES = (18432, 16384, 16384, 18432, 16384, 15330)
HERE = Path(__file__).resolve().parent
TITLE = "C90-transfer-10001-v1"


def demand(ok, detail):
    if not ok:
        raise ValueError(detail)


class Transfer:
    def __init__(self, prices, route, folder):
        self.preparing = prices is None
        self.folder = folder
        self.route = route
        self.active = []
        if self.preparing:
            return
        with gzip.open(prices, "rt", encoding="ascii") as src:
            demand(src.readline().split() == [TITLE, route], "diagonal header")
            for n in SIZES:
                row = [int(x) for x in src.readline().split()]
                demand(
                    len(row) == n and 0 < min(row) <= max(row) < 1 << 49,
                    "diagonal range",
                )
                self.active.append(row)
            demand(not src.read().strip(), "trailing diagonal data")

    def intervals(self, secants):
        if not self.preparing:
            secants.replacements = [self.active[0], self.active[3]]
            secants.deep = self.active[1:3]
            secants.common = list(map(min, zip(*secants.replacements, strict=True)))

    def trit(self, raw):
        demand(len(raw) == SIZES[5], "trit order")
        return raw if self.preparing else self.active[5]

    def auxiliary(self, raw):
        demand(len(raw) == 3 and len(raw[0]) == SIZES[4], "auxiliary order")
        return raw if self.preparing else [self.active[4], *raw[1:]]

    def record(self, floor):
        if self.preparing:
            (self.folder / "floor.txt").write_text(
                " ".join(map(str, floor)) + "\n", encoding="ascii"
            )


def calculate(tmp, state, profile, dense):
    from baseline import HERE as data
    from baseline import F, build, fmt, require
    from contrast_budget import Contrast
    from deeper import Deeper
    from frontier import proposal
    from haar import build_checker, forms, pivots
    from joint_renewal import set_links
    from ordered_bound import AUXILIARY

    block, k, rest, tables, first, second, restricted, one = state
    require(
        k == K and block.primes == (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43),
        "single threshold",
    )
    require(0 < rest < tables[-1] and rest + F(1, 10**6) < F(145, 10**6), "horizon")
    exe = (
        build_checker(tmp, block, True, True)
        if dense
        else build(tmp, "panel", data / "block_check.cpp")
    )
    # The number 12391 selects the archived offer file format only.
    initial, add, auxdiag = proposal(block, 12391, revised=True)
    cert = (k, *initial[1:])
    set_links(cert, "coupled-links.gz")
    colors = Deeper(
        tmp,
        exe,
        True,
        k,
        "conditional-colors.gz",
        floor=F(2118, 10000),
        extra=F(665, 100000),
    )
    colors.params = replace(colors.params, limit=F(154, 100000))
    colors.mark = first
    colors.second = second
    colors.restricted = restricted
    colors.onlyone = one
    colors.intervals = "coupled-intervals.gz"
    colors.link_prices = "coupled-marks.gz"
    colors.inside = "coupled"
    colors.reinforce = True
    colors.transfer = profile
    aux = Contrast(tmp, exe, True, AUXILIARY)
    aux.replacement = profile.auxiliary(auxdiag)
    value, gap = forms(
        tmp,
        tables,
        cert,
        block=block,
        uncovered=F(),
        first_three=True,
        palette=colors,
        transport="all-odd",
        compatible=True,
        contrast_proof=aux,
        word_prices=data / "coupled-signs.hgz",
        equilibrate=False,
        additional=add,
    )
    if profile.preparing:
        print(
            "PREPARATION ONLY. Provisional matrices written without a positivity claim."
        )
        return
    require(
        colors.valid and aux.done and colors.parity and colors.full_minimum > 0,
        "checked components",
    )
    require(len(profile.active) == 6 and aux.first_only, "six forms")
    aux.validate(block)
    print("Checking the three main binary forms", flush=True)
    pivots(tmp, exe, 3, block, first_extra=len(add) + 1)
    colors.secants.verify_other(tmp, exe)
    raw = tables[0][0]
    replacement = tables[-1] - rest
    paid = value + replacement
    endpoint = 1 + gap - paid
    require(
        0 < gap <= raw and 0 < paid and 0 < endpoint, "positive, improved comparison"
    )
    print(
        "Cutoff",
        k,
        "route",
        profile.route,
        "integer checker",
        "dense" if dense else "panel",
    )
    print("Unrestricted comparison. No bound on the number of rows or prime factors.")
    print("Basic endpoint upper", fmt(1 + raw))
    print("Mixed endpoint upper", fmt(1 + gap))
    print("Mixed excess upper", fmt(gap))
    print("Charges before horizon replacement lower", fmt(value, False))
    print("Horizon replacement lower", fmt(replacement, False))
    print("Combined deduction lower", fmt(paid, False))
    print("Final endpoint upper", fmt(endpoint))
    print("Remaining excess upper", fmt(endpoint - 1))
    # The old endpoint is for comparison only. It is never used in the proof.
    old = F("1.0569583381808958")
    print(
        "Reduction from displayed round-two endpoint lower", fmt(old - endpoint, False)
    )
    print("Strictly below one", "YES" if endpoint < 1 else "NO")
    if endpoint >= 1:
        print("No exclusion at 10001. This upper estimate does not construct a cover.")
    print("PASS integer transfer at K=10001, six forms checked", flush=True)


def main():
    cfg = argparse.ArgumentParser(description=__doc__)
    cfg.add_argument("proofs", type=Path)
    cfg.add_argument("temp", type=Path)
    cfg.add_argument("--alternate", action="store_true")
    cfg.add_argument("--dense", action="store_true")
    cfg.add_argument("--prepare", action="store_true")
    args = cfg.parse_args()
    repo = args.proofs.resolve()
    sys.path.insert(0, str(repo))
    from baseline import HERE as where
    from extended import evaluate_extended
    from initial import Initial
    from ordered_bound import HORIZON
    from two_tables import STANDARD_RATES, extend

    demand(where == repo, "wrong verifier path")
    mode = "alternate" if args.alternate else "direct"
    tmp = args.temp.resolve()
    prices = None if args.prepare else HERE / "prices" / (mode + ".txt.gz")
    profile = Transfer(prices, mode, tmp)
    block = Initial(43, repo / "support43.txt")
    rest = extend(tmp, block, args.alternate, HORIZON, K)
    parts = evaluate_extended(
        tmp, K, args.alternate, block, STANDARD_RATES, joint_tables=True, families=True
    )
    calculate(tmp, (block, K, rest, *parts), profile, args.dense)


if __name__ == "__main__":
    main()
