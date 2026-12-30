"""Full exclusion at minimum 12463 using the tables built at 12465.

One possible old row is paid by ALLOWANCE.md. The new later row and the
longer range of primes use CONTINUATION.md. Both replays use all integer
prices from the same original input. No saved output is an input here.
"""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline import HERE, require, fmt, F
from continuation import K, STANDARD_RATES, supplementary
from extended import evaluate_extended
from initial import Initial
from haar import read, verify, build_checker


def run(tmp, alternate, dense):
    block = Initial(43, HERE / "support43.txt")
    cap = supplementary(tmp, block, coarser=alternate)
    cert = read(HERE / "haar12465.txt.gz", block)
    require(cert[:2] == (K, 3), "fixed three-digit comparison")
    check = build_checker(tmp, block, dense, True)
    earlier = []
    tables = evaluate_extended(
        tmp, K, alternate, block, STANDARD_RATES, savings=earlier, extend=True
    )
    require(len(earlier) == 1, "intermediate tail")
    score, gap = verify(
        tmp,
        tables,
        cert,
        check,
        compatible=alternate,
        block=block,
        transport="all-odd",
        tail_credit=earlier[0],
        equilibrate=not dense,
        start=12464,
        rates=STANDARD_RATES,
        release=True,
    )
    # The old computation has already counted the saving beyond ten million.
    # Undo that saving first. The new price replaces the entire old tail.
    original = tables[-1]
    require(F(0) < cap < original, "new price must fit the previous branch allowance")
    net = score - earlier[0] + (original - cap)
    print("First allowed after continuation", 12463)
    print("Previous last-term saving removed, upper", fmt(earlier[0]))
    print("Original tail less common cap, lower", fmt(original - cap, False))
    print("Final deduction lower", fmt(net, False))
    print("Final endpoint upper", fmt(1 + gap - net))
    print("Final separation lower", fmt(net - gap, False))
    require(net > gap, "the final bound does not separate")
    print("PASS under the continuation reduction, C90 <= 12462")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--dense", action="store_true")
    flags = parser.parse_args()
    with TemporaryDirectory(prefix="c90-extension-") as folder:
        run(Path(folder), flags.alternate, flags.dense)
