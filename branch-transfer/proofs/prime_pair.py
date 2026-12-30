"""A comparison omitting 73, with two shorter alphabets tested by projection.

The missing-mass allowance pays only for projections falling below 10001.
All probabilities, tables and assignments use the retained rows.
See AXES.md, Sections 5 and 6.
"""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

from allowance import exposure
from axis_prices import K, compile_omission, table
from baseline import (
    HERE,
    S,
    c,
    elementary_checks,
    fmt,
    mid_tail,
    prod,
    require,
    schedule,
)
from haar import build_checker, forms, pivots, read
from initial import STANDARD

LARGE = 73
BUDGET = F(883, 1000000)


def trials(p):
    """Return all images p^e*d of a single offending prime power."""
    require(p in (67, 71) and LARGE == 73 and K == 10001, "projection profile")
    a, b = p, LARGE
    bad = []
    while a < K:
        for d in range((K - 1) // b + 1, (K - 1) // a + 1):
            if d % p and d % LARGE:
                require(a * d < K <= b * d, "crossing")
                bad.append(a * d)
        a *= p
        b *= LARGE
    require(len(set(bad)) == len(bad), "different images")
    return bad


def check_projection(rows):
    prices = [(p, F(den, den - num)) for p, num, den in rows if p < K and p != LARGE]
    W = STANDARD.law(K)[0][::2][::-1]
    for p in [67, 71]:
        bad = trials(p)
        costs = sorted((exposure(m, STANDARD.odd, prices, W), m) for m in bad)
        keep = costs[: max(0, len(costs) - (LARGE - p))]
        charge = sum((x for x, _ in keep), F(0))
        print(
            "Projection to",
            p,
            "possible exceptions",
            len(bad),
            "charged",
            len(keep),
            "mass upper",
            fmt(charge),
            "budget",
            fmt(BUDGET),
            flush=True,
        )
        require(charge <= BUDGET, "offending classes")
        if p == 71:
            from incidence import PROJECTION

            require(
                PROJECTION <= F(645, 10**6)
                and charge + F(645, 10**6) < BUDGET
                and sum(x for x, _ in costs) < BUDGET,
                "room to bound the common cylinder",
            )
            print(
                "All exceptions at 71 upper",
                fmt(sum(x for x, _ in costs)),
                "reserve for one common cylinder",
                fmt(PROJECTION),
            )


def run(folder, alternate, dense):
    values = list(map(int, (HERE / "omit73.txt").read_text(encoding="ascii").split()))
    require(
        len(values) == 21210 and all(0 < v < 500000 for v in values), "tuned profile"
    )
    params = dict(c, deltas_num=values)
    rows = list(schedule(params))
    elementary_checks(rows)
    require(
        list(STANDARD.primes) == c["P0"]
        and c["P_R"] == 239999
        and [p for p, _, _ in rows[:10]] == [37, 41, 43, 47, 53, 59, 61, 67, 71, 73],
        "initial and later primes",
    )
    check_projection(rows)
    (folder / "deltas.txt").write_text(" ".join(map(str, values)), encoding="ascii")
    density = int(S * prod(F(p - 1, p) for p in STANDARD.odd))
    (folder / "density.txt").write_text(str(density), encoding="ascii")
    _, weights = STANDARD.law(K)
    shortened = [r for r in rows if r[0] != LARGE]
    require(len(shortened) + 1 == len(rows), "one omission")

    def layer(upper):
        exe = compile_omission(folder, alternate, upper)
        return table(folder, exe, LARGE, alternate, upper)

    with ThreadPoolExecutor(2) as jobs:
        hi = jobs.submit(layer, True)
        low = jobs.submit(layer, False)
        _, a, b = mid_tail(params, weights, shortened)
        print("Tail after omitting 73 upper", fmt(a + b), flush=True)
        data = STANDARD.tables(K, hi.result(), low.result(), a + b)
    cert = read(HERE / "omit73.txt.gz", STANDARD)
    require(cert[:2] == (K, 3), "price header")
    score, gap = forms(
        folder,
        data,
        cert,
        compatible=alternate,
        block=STANDARD,
        transport="all-odd",
        uncovered=BUDGET,
        equilibrate=not dense,
    )
    print("Charged comparison gap upper", fmt(gap), flush=True)
    del cert
    pivots(folder, build_checker(folder, STANDARD, dense), 3, STANDARD)
    print("Final deduction lower", fmt(score, False))
    print("Final endpoint upper", fmt(1 + gap - score))
    print("Final separation lower", fmt(score - gap, False))
    require(score > gap, "no separation")
    print("PASS under the omitted-prime comparison, 67, 71 and 73 each required")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--dense", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-no-73-") as temp:
        run(Path(temp), args.alternate, args.dense)
