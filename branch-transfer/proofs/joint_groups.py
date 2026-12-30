"""Count rough parts admitting a common small smooth multiple.

All priced original moduli have the form d*r.  At a required multiplicity
m one rough part contributes at most one, even if several smooth roots
each contain m or more different admissible d's.
"""

from fractions import Fraction as F
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, S, build, fmt, require
from census import prepare, profile
from extended import COUNT, LIMIT, evaluate_extended
from initial import STANDARD
from joint_count import ceiling, upper
from three_active import check_matrix, issue, lower

THRESHOLDS = (
    1,
    2,
    3,
    4,
    5,
    8,
    9,
    16,
    17,
    32,
    33,
    49,
    64,
    65,
    80,
    81,
    86,
    88,
    90,
    91,
    92,
    93,
    94,
    95,
    96,
    100,
)
POWERS = range(56, 177)


def analyze(report, base, detail=True):
    items = report.splitlines()
    require(
        items[:2]
        == [
            "Terminal stages 114144 last 1499977 bands 1073",
            "Smooth roots 4326835 classes 418 price cells 3091108",
        ],
        "same root classes",
    )
    for msg in items[:2]:
        print(msg)
    rows = iter(items[2:])
    data = {}
    for n in THRESHOLDS:
        for mode in [0, 1]:
            for k in POWERS:
                for j in (4, 3):
                    line = tuple(map(int, next(rows).split()))
                    require(
                        line[:4] == (n, mode, k, j) and len(line) == 6,
                        "complete price list",
                    )
                    a, b = line[4:]
                    require(0 <= min(a, b) <= max(a, b) < S, "nonnegative group prices")

                    def check_order(pair, cond, a=a, b=b):
                        require(
                            all(cond(x, y) for x, y in zip((a, b), pair)),
                            "same price ranges",
                        )

                    if mode:
                        check_order(data[n, 0, k, j], lambda x, y: x >= y)
                    if j == 3:
                        check_order(data[n, mode, k, 4], lambda x, y: x >= y)
                    if k > POWERS.start:
                        check_order(data[n, mode, k - 1, j], lambda x, y: x <= y)
                    data[n, mode, k, j] = a, b
    require(next(rows, None) is None, "trailing price data")
    result = {}
    for mode in (0, 1):
        for square in (0, 1):
            for d in (3, 4):
                out = []
                for m in THRESHOLDS:
                    options = []
                    for k in POWERS:
                        a, b = data[m, mode, k, d]
                        cost = a + square * b
                        diff = F(cost, S) - base
                        if diff > 0:
                            options.append((ceiling(diff, k), k, cost))
                    if options:
                        count, k, cost = max(options)
                        out.append((m, count))
                        if detail:
                            print(
                                "Range",
                                mode,
                                "square",
                                square,
                                "degree",
                                d,
                                "multiplicity",
                                m,
                                "power",
                                k,
                                "numerator",
                                cost,
                                "count",
                                count,
                            )
                    else:
                        count = 0
                    result[mode, square, d, m] = count
                if out:
                    print(
                        "Highest detected multiplicity",
                        *out[-1],
                        "range",
                        mode,
                        "square",
                        square,
                        "degree",
                        d,
                    )
    return result


def run(folder):
    params, rows = profile()
    rates = folder / "control.txt"
    rates.write_text(" ".join(map(str, params["deltas_num"])), encoding="ascii")
    table = evaluate_extended(folder, 10001, False, STANDARD, rates)
    p, eps, b, w = issue(folder, table)
    check_matrix(folder)
    base = upper(table, w) - lower(p, eps, b)
    print("Joint allowance upper", fmt(base), flush=True)
    n, last = prepare(folder, rows, [min(x, 1) for x in w], LIMIT)
    require((n, last) == (COUNT, 1499977), "terminal stages")
    exe = build(folder, "groups", HERE / "joint_groups.cpp")
    report = check_output([str(exe)], text=True, cwd=folder)
    result = analyze(report, base)
    first = result[0, 0, 3, 1]
    families = result[1, 1, 3, 1]
    heavy = result[1, 1, 3, 81]
    require(
        first >= 8 * 10**9 and families >= 17 * 10**9 and heavy >= 80_000,
        "group thresholds",
    )
    print("Squarefree rough parts in original range", first)
    print("Extended rough parts with one allowed square", families)
    print("Extended rough parts at multiplicity 81", heavy)
    print("PASS distinct rough parts with many common smooth divisors")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="c90-multiplicity-") as tmp:
        run(Path(tmp))
