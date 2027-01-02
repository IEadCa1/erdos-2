"""Boundary and integrity checks for the fixed K=10001 transfer."""

import gzip
import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from subprocess import PIPE, STDOUT, run
from tempfile import TemporaryDirectory

from driver import SIZES, Transfer
from verify import COSTS, HOME, check, checked, inspect_transcript, stage


def must_fail(fn, *args):
    try:
        fn(*args)
    except (ValueError, ArithmeticError):
        return
    raise ValueError("accepted a known bad input")


def prices(tmp):
    for mode, h in COSTS.items():
        src = HOME / "prices" / (mode + ".txt.gz")
        checked(src, h)
        a = Transfer(src, mode, None)
        check(tuple(map(len, a.active)) == SIZES, "six diagonals")
        # The integer checks precede use of any of these values.
        b = Transfer(None, mode, tmp)
        cost = list(range(SIZES[-1]))
        check(
            b.trit(cost) == cost and a.trit(cost) == a.active[5],
            "separate preparation mode",
        )
        must_fail(Transfer, src, "wrong-direction", None)
        with gzip.open(src, "rt", encoding="ascii") as f:
            lines = f.readlines()
        wrong = tmp / "bad.gz"
        for trial in [
            lines[:-1],
            lines + ["1\n"],
            [lines[0], "0 " + lines[1].split(" ", 1)[1], *lines[2:]],
            [lines[0], str(1 << 49) + " " + lines[1].split(" ", 1)[1], *lines[2:]],
        ]:
            with gzip.open(wrong, "wt", encoding="ascii") as z:
                z.writelines(trial)
            must_fail(Transfer, wrong, mode, None)
    print(
        "Two direction headers, lengths and diagonal ranges. Rejected 10 corruptions."
    )


def parameters():
    # Necessary conditions for the old residual search and low-branch masks.
    k = 10001
    check(
        47**3 > k - 1 and (k - 1) // 47 == 212 and (k - 1) // 47**2 == 4, "short list"
    )
    check(113**2 > k - 1 and 3**8 > (k - 1) // 47, "marker and exponent bounds")
    check(F(890, 1000) - F(3, 10**4) > F(889, 1000), "variation room")
    check(F(60, 890) * F(890, 1000) == F(60, 1000), "preliminary deficit")
    check(F(1436, 10**7) + F(1, 10**6) < F(145, 10**6), "tail guard")
    check(3 * F(21180, 10**5) + F(665, 10**5) == F(64205, 10**5), "combined floor")
    print("Cutoff, variation, deficit, horizon and trit threshold identities checked.")


def test_transcript():
    for label in ("direct", "alternate"):
        rows = (HOME / "logs" / (label + ".log")).read_text().splitlines()
        check(
            not inspect_transcript(rows),
            "the published transfer has a positive residual",
        )
        check(
            f"Cutoff 10001 route {label} integer checker panel" in rows, "source route"
        )
        check("Retained requests clipped to zero 0 0 1886" in rows, "joint repricing")
        check("Verified v3 inputs 328 isolated changes 17" in rows, "source inventory")
        check(
            any(
                x.startswith(
                    "Combined coefficients through prime 43 upper 1.0000000000000000"
                )
                for x in rows
            ),
            "common allowance",
        )

        def number(s, rows=rows):
            (v,) = [r[len(s) :] for r in rows if r.startswith(s)]
            return F(v)

        endpoint = number("Final endpoint upper ")
        check(1 < endpoint < F("1.0569583381808958"), "improvement without exclusion")
        check(
            0
            <= number("Combined deduction lower ")
            - number("Charges before horizon replacement lower ")
            - number("Horizon replacement lower ")
            <= F(1, 10**16),
            "directed deduction",
        )
        check(
            number("Reduction from displayed round-two endpoint lower ")
            == F("1.0569583381808958") - endpoint,
            "round-two comparison",
        )

        def delta(test, sub, rows=rows):
            return [sub if r.startswith(test) else r for r in rows]

        for bad in (
            rows[:-1],
            [r for r in rows if not r.startswith("split trit matrix ")],
            delta("Strictly below one NO", "Strictly below one YES"),
            delta("Remaining excess upper ", "Remaining excess upper 0"),
            delta("Final endpoint upper ", "Final endpoint upper 0.999"),
        ):
            must_fail(inspect_transcript, bad)
        print(
            "Accounting and six pivot counts checked for",
            label,
            "rejected 5 damaged summaries",
        )


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument(
        "--transcripts", action="store_true", help="also check the two supplied records"
    )
    cfg = p.parse_args()
    parameters()
    with TemporaryDirectory(prefix="k10001-check-") as folder:
        out = Path(folder)
        pr = stage(out)
        prices(out)
        for name in (
            "first_power_tests",
            "common_error",
            "variation_tests",
            "interval_tests",
            "panel_tests",
        ):
            job = run(
                [sys.executable, "-B", str(pr / (name + ".py"))],
                cwd=pr,
                check=False,
                text=True,
                stdout=PIPE,
                stderr=STDOUT,
            )
            print(job.stdout, end="")
            check(
                not job.returncode
                and any(s.startswith("PASS ") for s in job.stdout.splitlines()),
                name,
            )
    if cfg.transcripts:
        test_transcript()
    print("PASS local transfer checks. No full matrix replay in this command.")


if __name__ == "__main__":
    main()
