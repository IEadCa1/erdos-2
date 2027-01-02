"""Rebuild the K=10001 conditional count using paired smooth divisors."""

import sys
from pathlib import Path
from argparse import ArgumentParser
from tempfile import TemporaryDirectory

HOME = Path(__file__).resolve().parent
PROOFS = HOME.parent / "branch-transfer" / "proofs"
sys.path.insert(0, str(PROOFS))
import joint_count as base


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--keep", type=Path)
    args = parser.parse_args()
    # Only the driver's local path is changed. All imported functions
    # retain their original paths for their data and checker sources.
    base.HERE = HOME / "counting"
    base.require((base.HERE / "joint_count.cpp").is_file(), "pairing source")
    print("Smooth divisor pairs at K=10001, switch at 32", flush=True)
    with TemporaryDirectory(prefix="count-") as folder:
        path = args.keep.resolve() if args.keep else Path(folder) / "run"
        path.mkdir(parents=True, exist_ok=False)
        base.run(path, args.alternate)
    print("PASS paired prices, no restriction on rows outside the counted family")


if __name__ == "__main__":
    main()
