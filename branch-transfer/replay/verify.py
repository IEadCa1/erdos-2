"""Reproduce just the six-form calculation beginning at 12376."""

import argparse
import os
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BASE = ROOT / "branch-transfer"


def manifest():
    rows = (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines()
    names = set()
    for row in rows:
        h, f = row.split("  ", 1)
        p = ROOT / f
        if (
            f in names
            or not p.is_file()
            or p.is_symlink()
            or not p.resolve().is_relative_to(ROOT)
            or sha256(p.read_bytes()).hexdigest() != h
        ):
            raise RuntimeError("Changed entry " + f)
        names.add(f)
    for sub in (BASE / "proofs", ROOT / "dyadic" / "proofs"):
        for file in sub.iterdir():
            if (
                file.suffix in (".py", ".cpp", ".hpp")
                and file.relative_to(ROOT).as_posix() not in names
            ):
                raise RuntimeError("Unlisted program " + file.name)
    if (
        not {"verify.py", "README.md", "branch-transfer/proofs/joint_renewal.py"}
        <= names
    ):
        raise RuntimeError("Incomplete manifest")
    print("PASS", len(names), "archive checksums", flush=True)


def replay(command, full=False):
    print("Running", *command, flush=True)
    env = dict(os.environ)
    env.setdefault("C90_MATRIX_JOBS", "1")
    env.setdefault("C90_GRID_JOBS", "1")
    args = [sys.executable, "-Bu"] + command
    with subprocess.Popen(
        args, stdout=subprocess.PIPE, cwd=BASE, text=True, env=env
    ) as job:
        lines = []
        for line in job.stdout:
            print(line, end="", flush=True)
            lines.append(line.rstrip())
    if job.returncode or not lines or not lines[-1].startswith("PASS "):
        raise RuntimeError("Failed command " + str(command))
    if full:
        if not lines[-1].endswith("C90 <= 12375"):
            raise RuntimeError("Unexpected cutoff")
        piv = [
            int(line.split("positive integer lower pivots ")[1].split(",")[0])
            for line in lines
            if "positive integer lower pivots " in line
        ]
        if piv != [15330, 16384, 18433, 16384, 16384, 18433]:
            raise RuntimeError("Incomplete pivot sequence")
        from fractions import Fraction

        result = [
            Fraction(v.split()[-1])
            for v in lines
            if v.startswith("Final endpoint upper ")
        ]
        if len(result) != 1 or not 0 < result[0] < 1:
            raise RuntimeError("Missing strict inequality")
        if "--dense" not in command:
            stamp = (
                "variation12376"
                + ("-alt" if "--alternate" in command else "")
                + "-panel.log"
            )
            if (
                lines
                != (BASE / "logs" / stamp).read_text(encoding="utf-8").splitlines()
            ):
                raise RuntimeError("Output differs from " + stamp)


def main():
    if sys.version_info < (3, 10):  # noqa: UP036 - explain the requirement on older Python
        raise SystemExit("Python 3.10 or newer required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--quick", action="store_true", help="checksums and small examples only"
    )
    cli.add_argument(
        "--alternate", action="store_true", help="complementary finite recurrence"
    )
    cli.add_argument(
        "--dense", action="store_true", help="explicit congruence elimination"
    )
    args = cli.parse_args()
    if not (BASE / "proofs").is_dir():
        cli.error("Use this wrapper in the extracted archive. For the full checkout run branch-transfer/verify_all.py main.")
    manifest()
    if args.quick:
        for name in (
            "paired_tests",
            "variable_tests",
            "common_error",
            "panel_tests",
            "interval_tests",
            "weighted_tests",
            "weighted_twelve",
            "path_prices",
            "prefix_closure",
            "conditional_tests",
            "first_power_tests",
            "variation_tests",
            "layer_tests",
            "ideal_tests",
            "swap_tests",
        ):
            replay(["proofs/" + name + ".py"])
        print("PASS short tests. Run without --quick for the full calculation.")
        return
    command = ["proofs/joint_renewal.py"]
    if args.alternate:
        command.append("--alternate")
    if args.dense:
        command.append("--dense")
    replay(command, True)
    print("PASS full numerical test, C90 <= 12375")


if __name__ == "__main__":
    main()
