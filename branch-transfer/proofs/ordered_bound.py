"""A single-cutoff comparison with deeper odd payments and odd sets of signs.

The directions and all diagonal and cut prices below replace the single-level
multipliers from the earlier rehearsal. The higher-level shared cut list,
support masks and funding requests for edges remain the common proposals.
"""

import gzip
from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline import HERE, F, S, fmt, require
from continuation import STANDARD_RATES
from contrast_budget import Contrast
from deeper import Deeper, FLOOR
from extended import evaluate_extended
from haar import build_checker, forms, pivots, read
from initial import Initial
from two_tables import extend

FIRST = 12421
HORIZON = F(1436, 10**7)
COLORS = "families.txt.gz"
SIGNS = "signs.txt.gz"
WORDS = "pentads.json.gz"
AUXILIARY = "early.txt.gz"


def profile(path, width):
    """Read the three replacement form inputs. Each triple tests one level."""
    with gzip.open(path, "rt", encoding="ascii") as f:
        require(f.readline().strip() == "C90-signed-1", "price version")
        exps = list(map(int, f.readline().split()))
        require(len(exps) == 3 and all(0 <= r <= 16 for r in exps), "rank factors")
        data = []
        for j in range(3):
            d = list(map(int, f.readline().split()))
            require(
                len(d) == width and all(0 <= h < S for h in d),
                "signed diagonal prices",
            )
            count = int(f.readline())
            require(0 <= count <= 10**6, "signed price count")
            rows = []
            for _ in range(count):
                u, v, w, a, b, h = map(int, f.readline().split())
                require(
                    0 <= u < v < w < width and abs(a) == abs(b) == 1 and 0 < h < S,
                    "signed cut",
                )
                rows.append((u, v, w, a, b, h))
            data.append((d, rows))
        require(not f.read().strip(), "excess single-level data")
    return exps, data


def proposals(block):
    k, depth, reserve, _, edges, previous, joint = read(
        HERE / "haar12465.txt.gz", block
    )
    require(k == 12465 and depth == 3, "shared request profile")
    exps, prices = profile(HERE / SIGNS, len(previous[0][0]))
    return FIRST, depth, reserve, exps, edges, prices, joint


def run(tmp, alternate, dense):
    block = Initial(43, HERE / "support43.txt")
    rest = extend(tmp, block, alternate, HORIZON, FIRST)
    tables = evaluate_extended(tmp, FIRST, alternate, block, STANDARD_RATES)
    require(rest < tables[-1] and rest + F(1, 10**6) < F(145, 10**6), "horizon")
    exe = build_checker(tmp, block, dense, True)
    colors = Deeper(tmp, exe, dense, FIRST, COLORS, floor=FLOOR)
    aux = Contrast(tmp, exe, dense, AUXILIARY)
    price, gap = forms(
        tmp,
        tables,
        proposals(block),
        block=block,
        uncovered=F(),
        first_three=True,
        palette=colors,
        transport="all-odd",
        compatible=True,
        contrast_proof=aux,
        word_prices=HERE / WORDS,
        equilibrate=not dense,
    )
    require(colors.valid and aux.done, "trit and contrast payments")
    print("Replacement of original tail lower", fmt(tables[-1] - rest, False))
    price += tables[-1] - rest
    print(
        "Charged gap upper", fmt(gap), "deduction lower", fmt(price, False), flush=True
    )
    aux.validate(block)
    print("Checking the three main binary forms", flush=True)
    pivots(tmp, exe, 3, block)
    print("Final endpoint upper", fmt(1 + gap - price))
    print("Final separation lower", fmt(price - gap, False))
    require(price > gap, "comparison separation")
    print("PASS under the five-type comparison, C90 <=", FIRST - 1)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--dense", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-five-types-") as folder:
        run(Path(folder), args.alternate, args.dense)
