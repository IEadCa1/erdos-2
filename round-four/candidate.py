"""Replay K=10001 using the vacancy-aware auxiliary price."""

from argparse import ArgumentParser
from tempfile import TemporaryDirectory
from pathlib import Path
import gzip
import sys

from capture import HERE, TRANSFER, verify, driver
from observe import require


def price(alt):
    with gzip.open(
        HERE / "witness" / f"floor{1 + int(alt)}.gz", "rt", encoding="ascii"
    ) as f:
        row = list(map(int, f.read().split()))
    require(len(row) == 16384 and 0 < min(row) <= max(row) < 1 << 49, "auxiliary price")
    return row


def run(folder, alt, dense=False, hook=None):
    route = "alternate" if alt else "direct"
    folder = folder.resolve()
    folder.mkdir(parents=True, exist_ok=False)
    src = TRANSFER / "prices" / (route + ".txt.gz")
    verify.checked(src, verify.COSTS[route])
    with TemporaryDirectory(prefix="c90-candidate-") as temp:
        source = verify.stage(Path(temp))
        if hook:
            hook(source)
        original = driver.Transfer

        class New(original):
            def __init__(self, *a, **kw):
                super().__init__(*a, **kw)
                require(not self.preparing and self.route == route, "fresh price")
                self.active[4] = price(alt)

        args = sys.argv[:]
        try:
            driver.Transfer = New
            sys.argv = (
                ["driver.py", str(source), str(folder)]
                + (["--alternate"] if alt else [])
                + (["--dense"] if dense else [])
            )
            driver.main()
        finally:
            sys.argv = args
            driver.Transfer = original
    print("PASS vacancy-aware auxiliary price,", route)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--alternate", action="store_true")
    ap.add_argument("--dense", action="store_true")
    ap.add_argument("--keep", type=Path)
    opt = ap.parse_args()
    with TemporaryDirectory(prefix="c90-candidate-") as d:
        run(opt.keep or Path(d) / "fresh", opt.alternate, opt.dense)
