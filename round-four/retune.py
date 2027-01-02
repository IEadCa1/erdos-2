"""Exact 10001 evaluation with a changed schedule and independent rank prices.

The changes are made only after the v3 source verification, on a fresh
copy. --shared retains the old rank multipliers on the new schedule.
"""

from fractions import Fraction as F
from pathlib import Path
from argparse import ArgumentParser
from tempfile import TemporaryDirectory
from shutil import copyfile
from importlib.util import module_from_spec, spec_from_file_location
import sys

from capture import TRANSFER, verify, HERE
from observe import require, replace

DATA = HERE / "tuned"
# Rank coordinates. The coefficients outside the second and third forms
# are 2 and 4. Before those multiplications the powers are 3 and 5.
LATE_PARITY = F(31, 64)
DEEP = (F(11, 16), F(21, 32))
BORDER = F(151, 256)
TOTAL = DEEP[0] ** 2 / 4 + DEEP[1] ** 2 / 8


def schedule(path):
    v = list(map(int, path.read_text(encoding="ascii").split()))
    a = list(map(int, (DATA / "early.txt").read_text(encoding="ascii").split()))
    require(
        len(v) == 21210 and len(a) == 655 and all(0 < t < 500000 for t in a),
        "schedule dimensions",
    )
    count = sum(t != s for t, s in zip(a, v[3:658], strict=True))
    v[3:658] = a
    path.write_text(" ".join(map(str, v)) + "\n", encoding="ascii")
    print(
        "Early schedule, primes 47 through 4999, entries",
        len(a),
        "changes",
        count,
        flush=True,
    )


def horizon(d, driver):
    # The actual two-billion bound must pass first. Retain 10^(-6)
    # inside the larger extension allowance for the auxiliary transfers.
    for name in (
        "carried",
        "carry_seven",
        "deeper",
        "joint_mark",
        "joint_parity",
        "variable_mark",
        "ordered_bound",
    ):
        p = d / (name + ".py")
        src = p.read_text()
        x = (
            src.replace("F(145, 10**6)", "F(147, 10**6)")
            .replace("F(145, 1000000)", "F(147, 1000000)")
            .replace("F(1436, 10**7)", "F(1456, 10**7)")
        )
        require(src != x, "horizon inputs in " + name)
        p.write_text(x)
    replace(driver, "F(145, 10**6)", "F(147, 10**6)")


def coefficients():
    a, b = DEEP
    t = TOTAL
    r = BORDER
    require(0 < a and 0 < b and r > 0 and r * r > 2 * t, "positive Schur margin")
    return t / 2, 2 * t * r * r / (r * r - 2 * t)


def rank(d, driver):
    factor, negative = coefficients()
    print(
        "Interval 2 rank rate",
        LATE_PARITY,
        "higher rates",
        *DEEP,
        "border",
        BORDER,
        "total",
        TOTAL,
    )
    print(
        "Variation coefficient",
        factor,
        "negative-part coefficient",
        negative,
        flush=True,
    )
    replace(
        driver,
        "    def intervals(self, secants):",
        "    def intervals(self, secants):\n        from fractions import Fraction as F\n"
        "        demand(secants.weights[1]==(F(9,8),F(13,1024)), 'second interval')\n"
        f"        secants.weights[1]=(F({str(LATE_PARITY)!r}),F(13,1024))",
    )
    p = d / "haar.py"

    def frac(x):
        return f"F({str(x)!r})"

    replace(
        p, "            other_rate = F(1)", "            other_rate = " + frac(BORDER)
    )
    replace(
        p,
        "                and other_rate == 1",
        "                and other_rate == " + frac(BORDER),
    )
    replace(
        p,
        "w, rank_exponent, first_rate if not t else other_rate",
        f"w, rank_exponent, (first_rate, {frac(DEEP[0])}, {frac(DEEP[1])})[t]",
    )
    replace(
        d / "common_error.py",
        """    charge = a * a * first * first + c * c * (
        3 * cap * cap / 16 + 3 * inflated * inflated
    )""",
        f"""    require(c=={frac(BORDER)}, "new border price")
    charge = a*a*first*first + {frac(factor)}*cap*cap + {frac(negative)}*inflated*inflated""",
    )
    replace(d / "variation_rebate.py", "FACTOR = F(3, 16)", "FACTOR = " + frac(factor))


def install(tmp, shared):
    src = verify.stage(tmp)
    schedule(src / "schedule12465.txt")
    driver = src / "retuned_driver.py"
    copyfile(TRANSFER / "driver.py", driver)
    horizon(src, driver)
    if not shared:
        rank(src, driver)
    return src, driver


def read_driver(path, shared):
    spec = spec_from_file_location("retuned_driver", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    module.HERE = DATA
    original = module.Transfer

    class Transfer(original):
        def __init__(self, prices, route, folder):
            target = DATA / ("shared" if shared else "price") / (route + ".txt.gz")
            super().__init__(target if prices else None, route, folder)

    module.Transfer = Transfer
    return module


def replay(output, alt=False, shared=False, dense=False, hook=None):
    with TemporaryDirectory(prefix="c90-tuned-") as temp:
        src, path = install(Path(temp), shared)
        if hook:
            hook(src)
        module = read_driver(path, shared)
        output = output.resolve()
        output.mkdir(parents=True, exist_ok=False)
        args = sys.argv[:]
        try:
            sys.argv = (
                [str(path), str(src), str(output)]
                + (["--alternate"] if alt else [])
                + (["--dense"] if dense else [])
            )
            module.main()
        finally:
            sys.argv = args
        print("PASS new schedule,", "shared" if shared else "separate", "rank prices")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--alternate", action="store_true")
    ap.add_argument("--shared", action="store_true")
    ap.add_argument("--dense", action="store_true")
    ap.add_argument("--keep", type=Path)
    ap.add_argument("--sources", type=Path, help="write the isolated verifier and exit")
    opt = ap.parse_args()
    if opt.sources:
        opt.sources.mkdir(parents=True, exist_ok=False)
        install(opt.sources, opt.shared)
    else:
        with TemporaryDirectory(prefix="c90-new-") as d:
            replay(opt.keep or Path(d) / "run", opt.alternate, opt.shared, opt.dense)
