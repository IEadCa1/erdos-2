"""Run the unrestricted K=10001 transfer with adaptive trit selection."""

from pathlib import Path
from tempfile import TemporaryDirectory
from argparse import ArgumentParser
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "round-four"))
import retune
from observe import replace


def install(src):
    replace(
        src / "inheritance.py",
        '    require(small - dropped >= floor, "price after trimming")',
        """    require(small - dropped >= floor, "price after trimming")
    require(deep is not None, "five classes at 10001")
    deep.dropped = dropped""",
    )
    replace(
        src / "deeper.py",
        "        return min(value, large) + missing, reserved",
        """        from trit_hull import gain
        require(layered and p.k==10001 and p.limit==F(154,100000) and DELTA==F(32,1000)
                and p.floor==F(2118,10000) and allowed>=DELTA and not self.transfer.preparing,
                "adaptive trit scope")
        credit=gain(Q_A=W[1],old=old,small=small,total=total,
                    dropped=rates.dropped,p=p,cap=cap,even=DELTA,odd=F(533,1000),
                    value=value,large=large)
        return min(value, large) + missing + credit, reserved""",
    )


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--direct", action="store_true")
    ap.add_argument("--dense", action="store_true")
    ap.add_argument("--keep", type=Path)
    ap.add_argument("--sources", type=Path)
    opt = ap.parse_args()
    if opt.sources:
        opt.sources.mkdir(parents=True, exist_ok=False)
        src, _ = retune.install(opt.sources, False)
        install(src)
        for name in ["trit_hull.py", "trit_reserve.py"]:
            (src / name).write_bytes((HERE / name).read_bytes())
        print("PASS inputs and source assembly only")
        return
    with TemporaryDirectory(prefix="adaptive-trit-") as d:
        retune.replay(
            opt.keep or Path(d) / "outputs", not opt.direct, False, opt.dense, install
        )
    print("PASS normalization-dependent selection, K=10001")


if __name__ == "__main__":
    main()
