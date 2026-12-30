"""Generate a trial control table for proofs/haar.py. This is not a proof.

The C++ search uses the unmodified cost beyond the chosen prefix as a
boundary value. State compression inside the search is heuristic.
"""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import os
import sys

SRC = Path(__file__).resolve().parent
sys.path.insert(0, str(SRC.parent / "proofs"))
from initial import Initial
from baseline import F, require, schedule, c, elementary_checks
from extended import compile_grid, COUNT
from mixed_axes import coefficients, DEN


def profile(block, cutoff, amount):
    q, ordinary = block.law(cutoff)
    if amount is None:
        return ordinary
    # For estimating the value of an adjusted comparison, charge a
    # fraction of the available old-later weights. The real prices are
    # separately constrained by labels, forms and degree budgets.
    require(0 <= amount <= 1, "ratio interval")
    n = block.size
    m = block.masses(cutoff, 3)
    W = q[::2][::-1]
    K, B = coefficients(
        block, W, [v * sum((1 << d) * m[d][i] for d in range(1, 4)) for i, v in enumerate(W)], False
    )
    out = []
    for t in range(n):
        h = sum(
            W[i] * (a * (m[1][i] + m[2][i] + m[3][i]) + r * m[4][i]) / DEN for i, (a, r) in B[t].items()
        )
        out += [K[t] - (2 - amount) * h, K[t] - amount * h]
    require(min(out) > 0 and max(out) <= 1, "proxy weight bounds")
    return out


def fit(tmp, args):
    block = Initial(args.old_prime)
    k = args.cutoff
    skip = len(block.primes) - 11
    require(10001 <= k <= 13000 and 360 <= args.through < k, "cutoff or stage limit")
    require(1 <= args.passes <= 100 and 1 <= args.roots <= 10**15, "passes or root limit")
    base = c.copy()
    if args.seed is not None:
        data = list(map(int, args.seed.read_text(encoding="ascii").split()))
        require(len(data) == 21210 and all(0 < x < 500000 for x in data), "seed schedule")
        base["deltas_num"] = data
    rows = list(schedule(base))
    elementary_checks(rows)
    old = [int(x) for x in base["deltas_num"][:skip]]
    expanded = [a * (10**6 // b) for p, a, b in rows[skip:COUNT]]
    require(all(10**6 % b == 0 for p, a, b in rows[skip:COUNT]), "rate denominator")
    weights = profile(block, k, args.proxy)
    (tmp / "W.txt").write_text(" ".join(format(float(x), ".17g") for x in weights))
    (tmp / "deltas.txt").write_text(" ".join(map(str, expanded)))
    compile_grid(tmp, False, True, block)
    exe = tmp / ("adjust.exe" if os.name == "nt" else "adjust")
    run(
        [
            os.environ.get("CXX", "g++"),
            "-std=c++17",
            "-O3",
            "-I",
            str(tmp),
            "-DOLD_COUNT=" + str(len(block.primes)),
            "-DLAST_OLD=" + str(block.last),
            "-Wno-return-type",
            str(SRC / "rates.cpp"),
            "-o",
            str(exe),
        ],
        cwd=tmp,
        check=True,
    )
    run([str(exe), str(k), str(args.through), str(args.passes), str(args.roots)], cwd=tmp, check=True)
    suggested = list(map(int, (tmp / "proposed.txt").read_text().split()))
    require(len(suggested) == len(expanded), "output size")
    for (p, a, b), before, after in zip(rows[skip:COUNT], expanded, suggested):
        require(0 < after < 500000 and (p <= args.through or after == before), "frozen suffix")
    result = old + suggested[: 21210 - skip]
    require(len(result) == 21210, "final size")
    path = args.output.resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="ascii") as f:
        f.write(" ".join(map(str, result)) + "\n")
    print("Trial schedule written to", path)
    print("Rebuild the integer comparison and all matrix prices before using it.")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--cutoff", type=int, required=True)
    p.add_argument("--old-prime", type=int, choices=(31, 37, 41, 43), default=41)
    p.add_argument("--through", type=int, default=9000)
    p.add_argument("--passes", type=int, default=8)
    p.add_argument("--roots", type=int, default=100000000000)
    p.add_argument("--seed", type=Path)
    p.add_argument("--proxy", type=F, help="use a fraction in [0,1] of the old-later allowance")
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    require(not args.output.exists(), "choose a new output path")
    with TemporaryDirectory(prefix="c90-search-") as tmp:
        fit(Path(tmp), args)
