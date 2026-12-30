"""Additional room after extending the prime-73 omission through two billion.

This module verifies the change and the upper prices on projected exceptions.
The finite comparison itself is the one in prime_pair.py.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, build, fmt, mid_tail, require
from continuation import check_coefficients, parse
from extended import change
from incidence import profile
from initial import STANDARD
from prime_pair import BUDGET, LARGE, check_projection

NEW = F(1029, 10**6)
LOW = F(790, 10**6)


def source():
    return change(
        (HERE / "suffix.cpp").read_text(),
        [
            ("constexpr L OLD = 43;", "constexpr L OLD = 31;", 1),
            ("constexpr L CUT = 1500000;", "constexpr L CUT = 239999;", 1),
            (
                "constexpr bool EXTRA_TEST = CAPPED;",
                "constexpr bool EXTRA_TEST = true;",
                1,
            ),
            ("if (!CAPPED) run(sel,true);", "", 1),
            (
                "if (p <= CUT && p > OLD) ++through;",
                "if (p == 73) continue;\n            if (p <= CUT && p > OLD) ++through;",
                1,
            ),
            ("old == 14 && through == 114141", "old == 11 && through == 21209", 1),
            ("steps[old].p == 47 && steps[old+12].p == 103", "steps[old].p == 37", 1),
        ],
    )


def run(folder, alternate):
    params, rows = profile()
    require(
        LARGE == 73
        and BUDGET == F(883, 10**6)
        and rows[9][0] == 73
        and len(params["deltas_num"]) == 21210,
        "prime profile",
    )
    check_projection(rows)
    require(LOW + (BUDGET - F(645, 10**6)) < NEW, "projection allowance")
    check_coefficients(STANDARD, height=True)
    _, weights = STANDARD.law(10001)
    _, middle, far = mid_tail(params, weights, [x for x in rows if x[0] != 73])
    old = middle + far
    src = folder / "with-gap.cpp"
    src.write_text(source(), encoding="ascii")
    exe = build(folder, "continued", src)
    width, base = (2048, 256) if alternate else (4096, 512)
    raw = check_output(
        [str(exe), str(HERE / "omit73.txt"), str(width), str(base)], text=True
    )
    x, z, table = parse(raw, height=True)
    require(
        not table and 0 < x and 0 < z < old and NEW + x + z < old + BUDGET,
        "full replacement cost",
    )
    print("Old tail lower", fmt(old, False), "new tail upper", fmt(x + z))
    print(
        "Old aggregate lower",
        fmt(old + BUDGET, False),
        "new aggregate upper",
        fmt(NEW + x + z),
    )
    print("New allowances on 73 and 71", fmt(NEW), fmt(LOW))
    print("PASS increased omission pressure given the finite test of prime_pair.py")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--alternate", action="store_true")
    args = ap.parse_args()
    with TemporaryDirectory(prefix="c90-omit-extension-") as td:
        run(Path(td), args.alternate)
