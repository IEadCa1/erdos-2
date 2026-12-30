"""Run just the independent rearrangement tests. No third-party Python packages."""

import sys
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from subprocess import check_output

HOME = Path(__file__).resolve().parent
TESTS = [
    "reverse_tests",
    "loss_profiles",
    "ideal_system",
    "chain_and_trit",
    "grid_rays",
    "four_flags",
    "flag_rays",
]
FORMAL = ["ReverseOrder", "LossGrid", "FourFlags"]


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument(
        "--lean", action="store_true", help="also check the local Lean files"
    )
    p.add_argument(
        "--enumerate",
        action="store_true",
        help="compile the integer mod-420 enumeration",
    )
    a = p.parse_args()
    if sys.version_info < (3, 10):  # noqa: UP036 - standalone download
        raise SystemExit("Python 3.10 or newer required")
    manifest = HOME / "LOSS_SHA256SUMS"
    if manifest.exists():
        for row in manifest.read_text(encoding="ascii").splitlines():
            digest, filename = row.split("  ", 1)
            if sha256((HOME / filename).read_bytes()).hexdigest() != digest:
                raise ValueError("changed file " + filename)
        print("PASS loss archive checksums")
    for label in TESTS:
        data = check_output(
            [sys.executable, "-B", "proofs/" + label + ".py"]
            + (["--enumerate"] if a.enumerate and label == "flag_rays" else []),
            cwd=HOME,
            text=True,
        )
        print(data, end="", flush=True)
        if not data.strip().splitlines()[-1].startswith("PASS "):
            raise ValueError(label + " did not pass")
    if a.lean:
        for label in FORMAL:
            out = check_output(
                ["lean", "-DwarningAsError=true", "lean/" + label + ".lean"],
                cwd=HOME,
                text=True,
            )
            print(out, end="", flush=True)
            if out.count("axioms") != 6 or "sorryAx" in out:
                raise ValueError("local proofs " + label)
    print("PASS independent loss checks")


if __name__ == "__main__":
    main()
