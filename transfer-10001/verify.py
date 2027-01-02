"""Replay the c90-v3 comparison at K=10001.

A successful replay checks the estimate, not whether it is below one.
Use --assert-below-one for a nonzero exit code if it is not below one.
"""

import os
import re
import sys
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from subprocess import PIPE, STDOUT, Popen
from tempfile import TemporaryDirectory

HOME = Path(__file__).resolve().parent
BASE = HOME.parent
FILES = "9e9b80dbc09b2e98516f19f407fd6040e592173bd439aef9a7f38d73e3134815"
PATCH = "16ae59273fe51d95cc3013795ce3e2d908063df60395b6e7beada03c9b9dfd7e"
PIVOTS = [15330, 16384, 18433, 16384, 16384, 18433]
COSTS = {
    "direct": "96c6338e10a6d74921939c73cf5ffb1c8becc49cdbcda428371603bafb72bc8a",
    "alternate": "af0c85d966334f06ed87db0b70fbebb4e92e4bcaf098c2799469eb54903de6ea",
}


def check(p, why):
    if not p:
        raise ValueError(why)


def checked(path, digest):
    check(path.is_file() and not path.is_symlink(), f"Missing or linked input {path}")
    data = path.read_bytes()
    check(sha256(data).hexdigest() == digest, f"Changed input {path}")
    return data


def inputs():
    names = {}
    for row in checked(HOME / "inputs.sha256", FILES).decode("ascii").splitlines():
        digest, name = row.split("  ", 1)
        check(
            re.fullmatch(r"(dyadic|branch-transfer)/proofs/[-a-zA-Z0-9._]+", name)
            and name not in names
            and ".." not in name,
            "input path",
        )
        names[name] = digest
    return names


def apply_changes(root, allowed):
    """Apply only the exact context of this unified diff, without a fuzzy match."""
    lines = checked(HOME / "transfer.patch", PATCH).decode().splitlines(keepends=True)
    index = 0
    changed = set()
    while index < len(lines):
        head = lines[index].rstrip("\n")
        check(head.startswith("--- a/"), "patch header")
        name = head[6:]
        check(
            name in allowed
            and name not in changed
            and name.startswith("branch-transfer/proofs/")
            and lines[index + 1] == "+++ b/" + name + "\n",
            "patch path",
        )
        changed.add(name)
        path = root / name
        source = path.read_text(encoding="utf8").splitlines(keepends=True)
        out = []
        at = 0
        index += 2
        while index < len(lines) and lines[index].startswith("@@ "):
            m = re.fullmatch(
                r"@@ -(\d+)(?:,(\d+))? \+(\d+)(?:,(\d+))? @@\n", lines[index]
            )
            check(m, "patch location")
            a, n, b, k = (int(v) if v is not None else 1 for v in m.groups())
            start = a - int(n != 0)
            check(at <= start <= len(source), "hunk order")
            out.extend(source[at:start])
            at = start
            check(len(out) == b - int(k != 0), "output location")
            index += 1
            left = right = 0
            while left < n or right < k:
                line = lines[index]
                index += 1
                sign, body = line[0], line[1:]
                check(sign in " +-", "patch instruction")
                if sign != "+":
                    check(at < len(source) and source[at] == body, "unmatched hunk")
                    at += 1
                    left += 1
                if sign != "-":
                    out.append(body)
                    right += 1
            check((left, right) == (n, k), "hunk length")
        out.extend(source[at:])
        path.write_bytes("".join(out).encode())
    check(len(changed) == 17, "transfer sources")
    return changed


def stage(root):
    names = inputs()
    for name, digest in names.items():
        target = root / name
        target.parent.mkdir(exist_ok=True, parents=True)
        target.write_bytes(checked(BASE / name, digest))
    changed = apply_changes(root, names)
    print(
        "Verified v3 inputs", len(names), "isolated changes", len(changed), flush=True
    )
    return root / "branch-transfer" / "proofs"


def inspect_transcript(lines):
    sizes = [
        int(x)
        for row in lines
        for x in re.findall(r"positive integer lower pivots (\d+),", row)
    ]
    check(sizes == PIVOTS, "complete pivot sequence")

    def quantity(label):
        (x,) = [line[len(label) :] for line in lines if line.startswith(label)]
        return Fraction(x)

    end = quantity("Final endpoint upper ")
    gap = quantity("Mixed excess upper ")
    pay = quantity("Combined deduction lower ")
    hit = quantity("Remaining excess upper ")
    # The decimal gap and deduction are rounded independently, outwards.
    check(
        0 <= 1 + gap - pay - end <= Fraction(2, 10**16) and hit == end - 1,
        "terminal accounting",
    )
    check(
        "Strictly below one YES" in lines or "Strictly below one NO" in lines,
        "strict indicator",
    )
    check(
        not (end > 1 and "Strictly below one YES" in lines)
        and not (end < 1 and "Strictly below one NO" in lines),
        "bound direction",
    )
    check(
        lines[-1] == "PASS integer transfer at K=10001, six forms checked",
        "incomplete replay",
    )
    return "Strictly below one YES" in lines


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--alternate", action="store_true", help="complementary recurrence")
    p.add_argument("--dense", action="store_true", help="use dense integer elimination")
    p.add_argument(
        "--assert-below-one",
        action="store_true",
        help="require a strict exclusion as well",
    )
    modes = p.add_mutually_exclusive_group()
    modes.add_argument(
        "--quick",
        action="store_true",
        help="check source digests and price file dimensions only",
    )
    modes.add_argument(
        "--sources",
        type=Path,
        help="write the overlaid sources to a new directory and stop",
    )
    modes.add_argument(
        "--prepare",
        type=Path,
        help="emit unverified inputs for diagonal fitting in a new directory",
    )
    args = p.parse_args()
    if args.assert_below_one and (args.quick or args.sources or args.prepare):
        p.error("A bound requires a full replay.")
    if args.prepare and args.dense:
        p.error("Prepare the unscaled forms in the default mode.")
    if args.sources:
        d = args.sources.resolve()
        d.mkdir(parents=True, exist_ok=False)
        stage(d)
        return
    with TemporaryDirectory(prefix="c90-transfer-10001-") as location:
        root = Path(location)
        sources = stage(root)
        if not args.prepare:
            from driver import Transfer

            for route, digest in COSTS.items():
                f = HOME / "prices" / (route + ".txt.gz")
                checked(f, digest)
                transfer = Transfer(f, route, None)
                check(len(transfer.active) == 6, "price count")
        if args.quick:
            print(
                "PASS source digests and two diagonal files only. No numerical conclusion."
            )
            return
        out = args.prepare.resolve() if args.prepare else root / "calculation"
        out.mkdir(parents=True, exist_ok=False)
        command = [
            sys.executable,
            "-Bu",
            str(HOME / "driver.py"),
            str(sources),
            str(out),
        ]
        if args.alternate:
            command.append("--alternate")
        if args.dense:
            command.append("--dense")
        if args.prepare:
            command.append("--prepare")
        env = dict(os.environ)
        env.setdefault("C90_GRID_JOBS", "2")
        env.setdefault("C90_MATRIX_JOBS", "1")
        lines = []
        with Popen(
            command, cwd=root, env=env, text=True, stdout=PIPE, stderr=STDOUT
        ) as job:
            try:
                for line in job.stdout:
                    print(line, end="", flush=True)
                    lines.append(line.rstrip())
            except BaseException:
                job.terminate()
                raise
        check(job.returncode == 0, "failed construction")
        if args.prepare:
            check(lines[-1].startswith("PREPARATION ONLY."), "unexpected output")
            return
        below = inspect_transcript(lines)
        if args.assert_below_one and not below:
            raise SystemExit(
                "Bound not established. The upper estimate reaches or exceeds one."
            )


if __name__ == "__main__":
    main()
