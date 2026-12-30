"""Jointly priced signed level sets and an upper table below 12421."""

import gzip
from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline import HERE, F, S, fmt, require
from continuation import STANDARD_RATES
from contrast_budget import Contrast
from deeper import Deeper
from extended import evaluate_extended
from haar import build_checker, forms, pivots, read
from initial import Initial
from ordered_bound import AUXILIARY, COLORS, FIRST, HORIZON, profile
from two_tables import extend, new_table

MINIMUM = 12414
INCREASE = F(85, 10**6)
SINGLE = F(21880, 100000)
SURPLUS = F(608, 100000)


def costs(block, minimum=MINIMUM):
    require(12401 <= minimum < FIRST == 12421 and block.last == 43, "window")
    old = {}
    W = block.law(FIRST)[0][::2][::-1]
    for m in range(minimum, FIRST):
        mask = 0
        a = m
        for i, p in enumerate(block.primes):
            if a % p == 0:
                mask |= 1 << i
                while a % p == 0:
                    a //= p
        if a == 1:
            old[m] = W[mask >> 1] / m
    require(set(old) == {12420} and 0 < old[12420] <= F(1, 12420), "smooth row")
    print("Allowed minimum", minimum, "old charge upper", fmt(old[12420]))
    return old[12420]


def prices(block, advanced=False, *, revised=False):
    tag = "aligned-" if advanced else ""
    k, depth, reserve, _, edges, previous, joint = read(
        HERE / "haar12465.txt.gz", block
    )
    require(k == 12465 and depth == 3, "shared requests")
    n = len(previous[0][0])
    exps, diags = profile(HERE / (tag + "grouped.txt.gz"), n)
    require(exps == [0, 3, 5], "rank fees")
    shared = [v for v in joint if len(v) > 5]
    if revised:
        require(advanced, "coupled multiplier profile")
        tag = "coupled-"
    if advanced:
        # Keep all the checked words and directions. Each multiplier is
        # supplied again, with zero denoting a discarded request.
        with gzip.open(HERE / (tag + "joint.gz"), "rt", encoding="ascii") as stream:
            name, a, b = stream.readline().split()
            rows = [list(map(int, stream.readline().split())) for _ in range(2)]
            require(
                name == "C90-joint-prices-1"
                and [len(row) for row in rows]
                == [int(a), int(b)]
                == [sum(len(item) == r for item in shared) for r in (7, 8)]
                and not stream.read().strip(),
                "replacement joint prices",
            )
        values = rows[0] + rows[1]
        require(
            all(0 <= v < S for v in values)
            and all(
                len(item) == (7 if i < int(a) else 8) for i, item in enumerate(shared)
            ),
            "joint price ranges",
        )
        shared = [(*entry[:-1], v) for entry, v in zip(shared, values) if v]
        print("Joint templates retained", len(shared), "of", len(values))
    used = set()
    with gzip.open(
        HERE / (tag + "sibling-updates.txt.gz"), "rt", encoding="ascii"
    ) as f:
        num = int(f.readline())
        require(0 <= num <= 3000000, "sibling count")
        for _ in range(num):
            i, j, t, s, h = map(int, f.readline().split())
            key = i, j, t, s
            require(
                0 <= i <= j < n
                and 1 <= t <= 2
                and abs(s) == 1
                and (i != j or s == -1)
                and 0 < h < S
                and key not in used,
                "sibling price",
            )
            used.add(key)
            shared.append((*key, h))
        require(not f.read().strip(), "excess siblings")
    # Any increases apply to requests only. The real table clips every
    # amount, including edges for which the original request was zero.
    with gzip.open(HERE / (tag + "extra-edges.gz"), "rt", encoding="ascii") as f:
        num = int(f.readline())
        require(0 <= num <= 3000000, "new requests")
        seen = set()
        total = 0
        for _ in range(num):
            t, i, j, h = map(int, f.readline().split())
            require(
                1 <= t <= 2
                and 0 <= i < j < 2 * len(reserve)
                and 0 < h < S
                and (t, i, j) not in seen,
                "extra edge",
            )
            seen.add((t, i, j))
            v = edges[t].get((i, j), 0) + h
            require(0 < v < S, "increased request")
            edges[t][i, j] = v
            total += 2 * h
        require(not f.read().strip(), "excess requests")
        print("Additional edge requests", num, "nominal upper", fmt(F(total, S)))
    return FIRST, depth, reserve, exps, edges, diags, shared


def run(tmp, alternate, dense, advanced=False):
    if advanced:
        minimum = 12401
        increase = F(308, 10**6)
        single = F(21908, 100000)
        surplus = F(677, 100000)
    else:
        minimum, increase, single, surplus = MINIMUM, INCREASE, SINGLE, SURPLUS
    block = Initial(43, HERE / "support43.txt")
    charge = costs(block, minimum)
    rest = extend(tmp, block, alternate, HORIZON, FIRST)
    tables = evaluate_extended(tmp, FIRST, alternate, block, STANDARD_RATES)
    require(rest < tables[-1] and rest + F(1, 10**6) < F(145, 10**6), "horizon")
    if advanced:
        upper, mark = new_table(tmp, alternate, block, minimum, marked=True)
    else:
        upper = new_table(tmp, alternate, block, minimum)
        mark = None
    exe = build_checker(tmp, block, dense, True)
    demand = Deeper(tmp, exe, dense, FIRST, COLORS, floor=single, extra=surplus)
    demand.new = upper
    demand.reinforce = advanced
    demand.mark = mark
    demand.params = replace(
        demand.params,
        old_drop=F(1, 12420),
        limit=F(11, 10000) if advanced else demand.params.limit,
        enlargement=increase,
        extension=F(145, 10**6) + increase,
    )
    extra = Contrast(tmp, exe, dense, AUXILIARY)
    score, gap = forms(
        tmp,
        tables,
        prices(block, advanced),
        block=block,
        uncovered=charge + increase,
        first_three=True,
        palette=demand,
        transport="all-odd",
        compatible=True,
        contrast_proof=extra,
        word_prices=HERE
        / ("aligned-signed-levels.hgz" if advanced else "signed-levels.hgz"),
        equilibrate=not dense,
    )
    require(demand.valid and extra.done, "all payments")
    print("Replacement of original tail lower", fmt(tables[-1] - rest, False))
    print("Recovery in the integrated estimate lower", fmt(demand.recovery, False))
    score += tables[-1] - rest + demand.recovery
    print(
        "Charged gap upper", fmt(gap), "deduction lower", fmt(score, False), flush=True
    )
    extra.validate(block)
    print("Checking the three main binary forms", flush=True)
    pivots(tmp, exe, 3, block)
    print("Final endpoint upper", fmt(1 + gap - score))
    print("Final separation lower", fmt(score - gap, False))
    require(score > gap, "joint price margin")
    print("PASS under joint signed level prices, C90 <=", minimum - 1)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--dense", action="store_true")
    parser.add_argument("--advanced", action="store_true")
    a = parser.parse_args()
    with TemporaryDirectory(prefix="c90-levels-") as tmp:
        run(Path(tmp), a.alternate, a.dense, a.advanced)
