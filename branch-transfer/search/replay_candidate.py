"""Use one new price file in a private copy of the complete verifier.

No installed price file, log or hash is changed. The executable and the
independent scalar checks are the ordinary ones from ../proofs. This driver
does not alter the cutoff, the allowance, or the proof programs.
"""

import shutil
import subprocess
import sys
from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

BASE = Path(__file__).resolve().parents[1]
FILES = {
    "main": ("exact_cut.py", "joint-total.txt.gz"),
    "ordinary": ("exact_cut.py", "local12427.gz"),
    "contrast": ("exact_cut.py", "contrast12427.txt.gz"),
    "sharp": ("sharpen.py", "contrast12428.txt.gz"),
    "total": ("total_bound.py", "joint-total.txt.gz"),
    "near-window": ("rank_contrast.py", "rank-total.txt.gz"),
    "rank-contrast": ("rank_contrast.py", "contrast-rank.txt.gz"),
    "branches": ("even_branches.py", "even-branches.txt.gz"),
    "linked": ("linked_bound.py", "inherit.txt.gz"),
    "joint": ("joint_bound.py", "colors.txt.gz"),
    "long-windows": ("rank_total.py", "rank-total.txt.gz"),
    "windows": ("rank_more.py", "prime-colors.txt.gz"),
    "triadic": ("three.py", "unions.txt"),
}


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("kind", choices=FILES)
    p.add_argument("proposal", type=Path)
    p.add_argument("--alternate", action="store_true")
    p.add_argument("--dense", action="store_true")
    args = p.parse_args()
    if not args.proposal.is_file():
        p.error("a proposed price file is required")
    script, filename = FILES[args.kind]
    options = []
    if args.alternate:
        options.append("--alternate")
    if args.dense:
        options.append("--dense")
    with TemporaryDirectory(prefix="c90-trial-") as folder:
        root = Path(folder)
        copy = root / "branch-transfer"
        ignore = shutil.ignore_patterns("__pycache__", "*.pyc")
        shutil.copytree(BASE / "proofs", copy / "proofs", ignore=ignore)
        shutil.copytree(
            BASE.parent / "dyadic" / "proofs", root / "dyadic" / "proofs", ignore=ignore
        )
        shutil.copyfile(args.proposal, copy / "proofs" / filename)
        print("Trial input", args.proposal.absolute(), "as", filename, flush=True)
        subprocess.run(
            [sys.executable, "-B", "proofs/" + script, *options], cwd=copy, check=True
        )


if __name__ == "__main__":
    main()
