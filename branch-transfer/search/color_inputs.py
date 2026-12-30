"""Regenerate all 3 x 4096 capacities, without using an optimizer or cached tables.

This produces a search input only. A complete replay calculates the quantities
independently and checks every price against its own table. See SEARCH.md.
"""

import gzip
import json
import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

PROOFS = Path(__file__).resolve().parents[1] / "proofs"
sys.path.insert(0, str(PROOFS))

from baseline import S, require
from continuation import STANDARD_RATES
from extended import evaluate_extended
from initial import Initial
from palette import FLOOR, RANK_FLOOR, fractions
from rank import LAST, table
from triadic import initial_data, root_intervals


def prepare(windows, alternate):
    block = Initial(43, PROOFS / "support43.txt")
    with TemporaryDirectory(prefix="c90-colors-") as folder:
        tmp = Path(folder)
        if windows:
            k, goal, seed = 10001, RANK_FLOOR, "rank4493.txt.gz"
            data = table(tmp, alternate, LAST, block, PROOFS / "rank4493.txt")
        else:
            k, goal, seed = 12465, FLOOR, "haar12465.txt.gz"
            data = evaluate_extended(tmp, k, alternate, block, STANDARD_RATES)
    W, anchors, odd, even, _ = initial_data(k, block)
    lo, hi = root_intervals(data, block)
    upper = [a - b / 2 for a, b in zip(hi[1::2], lo[::2])]
    # A lower approximation to the proposed capacities was used in
    # one early search. Allow this option without changing any legal limit.
    low = [max(F(), a - b / 2) for a, b in zip(lo[1::2], lo[::2])]
    other = [o + e - a for o, e, a in zip(odd, even, anchors)]
    with gzip.open(PROOFS / seed, "rt", encoding="ascii") as f:
        version, level, depth = f.readline().split()
        require(
            version.startswith("C90-Haar-") and int(level) == k and int(depth) == 3,
            "profile",
        )
        budget = list(map(int, f.readline().split()))
    rates, _ = fractions(block, budget, W, 3)
    cap = [anchors, upper, other]
    require(
        all(len(row) == 4096 and min(row) >= 0 for row in [*cap, low]), "input shape"
    )
    return {
        "version": 1,
        "threshold": k,
        "alternate": alternate,
        "goal": str(goal),
        "primes": block.odd[1:],
        "upper": [[str(x) for x in row] for row in cap],
        "even": [str(x) for x in even],
        "approximate": [str(x) for x in low],
        "rates": rates,
        "scale": S,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--windows", action="store_true", help="generate the prime-window data at 10001"
    )
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--output", type=Path, required=True, help="new .json.gz file")
    args = parser.parse_args()
    if args.output.exists() or not args.output.name.endswith(".json.gz"):
        parser.error("select a new name ending in .json.gz")
    data = prepare(args.windows, args.alternate)
    args.output.parent.mkdir(exist_ok=True, parents=True)
    with args.output.open("xb") as f:
        f.write(
            gzip.compress(
                json.dumps(data, separators=(",", ":")).encode("ascii"), mtime=0
            )
        )
    print("Wrote search input", args.output, "threshold", data["threshold"])


if __name__ == "__main__":
    main()
