"""Optional search for the three supplemental first-digit inequalities.

Run from branch-transfer, writing to a fresh *.txt.gz path. The routines
here only propose parameters. Integer verification is in contrast_budget.py.
"""

import gzip
import os
import sys
from argparse import ArgumentParser
from array import array
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

for name in (
    "VECLIB_MAXIMUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
):
    os.environ[name] = "1"
import numpy as np
from refine_diagonal import candidate
from scipy.sparse import coo_matrix

HOME = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HOME / "proofs"))
from baseline import HERE, S, require
from continuation import STANDARD_RATES
from contrast_budget import ORDER, POWER, RATE, early
from extended import evaluate_extended
from haar import forms, read
from initial import Initial
from palette import fractions
from rank import LAST, table
from total_demand import GENERAL, WINDOW, amounts
from exact_cut import PROFILE, proposals


class Survey:
    """Only determine the guard and transfer parameters used before pivots."""

    def check(self, tables, block, k, model, budget):
        p = WINDOW if k == 10001 else PROFILE if k == PROFILE.k else GENERAL
        W, _, _, _, _, _, reserve = amounts(tables, block, model, p)
        _, self.guard = fractions(block, budget, W, 3)
        return F(), reserve


class Capture:
    def __init__(self, path):
        self.path = path

    def check(
        self,
        k,
        tables,
        block,
        u,
        q,
        limits,
        budget,
        new,
        z,
        adjusted,
        prices,
        cap,
        first,
        exps,
    ):
        # No matrix conclusion is made on this pass. Save only arrays.
        W, B, f = early(block, tables, k)
        width = block.width
        M = len(q)
        i, j, v, ordinary = array("i"), array("i"), array("q"), array("q")
        for (a, b), h in prices.items():
            i.append(a)
            j.append(b)
            v.append(h)
            base = 0
            if b >= M and max(a, b - M) < 2 * width:
                r = block.pool.later[b % width]
                t = block.pool.old[a % width]
                base = q[a] * f[b - M] * B[r][t][0] // (2 * S * 10**9)
            ordinary.append(base)
        lo = []
        hi = []
        for a, t in enumerate(block.pool.old):
            lo.append(int(F(limits[a] - new[a], S) / W[t] * 10**12))
            hi.append(-(-F(limits[a] - budget[a], S) / W[t] * 10**12 // 1))
        lo.append(0)
        hi.append(0)
        np.savez(
            self.path,
            i=i,
            j=j,
            h=v,
            base=ordinary,
            width=width,
            q=q,
            u=u,
            limits=limits,
            orderlo=lo,
            orderhi=hi,
            z=adjusted,
        )
        return F()


def extract(path, window, exact=False):
    with TemporaryDirectory(prefix="contrast-search-") as name:
        tmp = Path(name)
        block = Initial(43, HERE / "support43.txt")
        if window:
            tables = table(tmp, False, LAST, block, HERE / "rank4493.txt")
            cert = read(HERE / "rank4493.txt.gz", block)
        elif exact:
            tables = evaluate_extended(tmp, PROFILE.k, False, block, STANDARD_RATES)
            cert = proposals(block)
        else:
            tables = evaluate_extended(tmp, 12465, False, block, STANDARD_RATES)
            cert = read(HERE / "haar12465.txt.gz", block)
        forms(
            tmp,
            tables,
            cert,
            block=block,
            transport="all-odd",
            first_three=True,
            compatible=exact,
            palette=Survey(),
            contrast_proof=Capture(path),
        )


def model(raw, t, seed):
    n = len(raw["q"])
    width = int(raw["width"])
    q = raw["q"].astype(float) / S
    u = raw["u"].astype(float) / S
    safe = raw["limits"].astype(float) / S - 0.0003
    z = raw["z"].astype(float) / S
    i = raw["i"]
    j = raw["j"]
    use = j >= n
    if t > 1:
        use &= (i < (t - 1) * width) & (j < n + (t - 1) * width)
    a, b = i[use], j[use]
    w = raw["h" if t == 1 else "base"][use].astype(float) * (2 / S)
    left = np.bincount(a, w, n)
    transfer = left if t == 1 else np.zeros(n)
    extra = 0 if seed is None else 0.97 * seed[:n]
    y = j < n
    l, r = i[y], j[y]
    low, high = raw["orderlo"], raw["orderhi"]
    pad = int(ORDER * 10**12)
    take_right = (r >= width) | (low[r % width] > high[l] + pad)
    take_left = ~take_right & (low[l] > high[r % width] + pad)

    def directed(rates):
        f = q[l] * u[r] * rates[r]
        g = q[r] * u[l] * rates[l]
        return np.where(take_right, f, np.where(take_left, g, np.minimum(f, g)))

    qq = np.maximum(q, 1e-15)
    rates = np.clip(safe - (transfer + left - extra) / qq - 0.001, 0, 0.89)
    for _ in range(17):
        cost = directed(rates)
        degree = np.bincount(l, cost, n) + np.bincount(r, cost, n)
        rates = 0.28 * rates + 0.72 * np.clip(
            safe - (transfer + left + degree - extra) / qq - 0.001, 0, 0.89
        )
    cost = directed(rates)
    degree = np.bincount(l, cost, n) + np.bincount(r, cost, n)
    eta = np.clip(
        (q * (safe - rates) - transfer - degree + extra) / np.maximum(left, 1e-24), 0, 1
    )
    missed = transfer + left * eta + degree + q * (rates - safe)
    A = coo_matrix(
        (np.r_[w * eta[a], cost] * 0.5, (np.r_[a, l], np.r_[b, r])),
        shape=(2 * n, 2 * n),
    )
    return (A + A.T).tocsr(), z, rates, eta, missed


def fit(raw, t, args):
    old = None
    rng = np.random.default_rng(args.seed + t)
    tau = 0 if t == 2 else 2.0 ** (-POWER)
    for r in range(args.passes):
        A, w, b, eta, missed = model(raw, t, old)
        if old is None:
            old = np.maximum(2e-10, np.asarray(A.sum(axis=1)).ravel())
            X = rng.normal(size=(len(w), args.dimension))
        diag, X = candidate(A, w, tau, old, X, rng, args.steps, 0, 10)
        value = A.sum() - diag.sum() - np.maximum(0, missed - diag[: len(b)]).sum()
        print("Trial", t, r + 1, "before rank", value, flush=True)
        old = diag
    return (
        [int(x * RATE) for x in b],
        [int(x * RATE) for x in eta],
        [int(np.ceil(S * (x * (1 + args.pad) + 1.5e-10))) for x in diag],
    )


def demo():
    # One support per depth. There are four old and four later vertices.
    v = [int(x * S) for x in (0.012, 0.02, 0.01, 0.014)]
    raw = {
        "i": np.array([0, 0, 0, 0, 1, 2, 3], dtype=int),
        "j": np.array([1, 2, 4, 5, 4, 4, 4], dtype=int),
        "h": np.array([S // 5000] * 7),
        "base": np.array([S // 8000] * 7),
        "width": 1,
        "q": np.array(v),
        "u": np.array(v),
        "limits": np.array([int(0.95 * S)] * 4),
        "orderlo": np.array([0]),
        "orderhi": np.array([0]),
        "z": np.array(v + v),
    }
    for t in range(1, 4):
        M, w, b, e, r = model(raw, t, None)
        require(
            M.shape == (8, 8)
            and (M - M.T).nnz == 0
            and min(b) >= 0
            and min(e) >= 0
            and len(w) == 8
            and len(r) == 4,
            "toy dimensions",
        )
    print("PASS small contrast search models")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    profile = ap.add_mutually_exclusive_group()
    profile.add_argument("--window", action="store_true")
    profile.add_argument("--exact", action="store_true")
    ap.add_argument("--output", type=Path)
    ap.add_argument("--demo", action="store_true")
    ap.add_argument("--seed", type=int, default=124)
    ap.add_argument("--dimension", type=int, default=6)
    ap.add_argument("--steps", type=int, default=360)
    ap.add_argument("--passes", type=int, default=2)
    ap.add_argument("--pad", type=float, default=0.011)
    args = ap.parse_args()
    if args.demo:
        demo()
    else:
        if (
            not args.output
            or args.output.exists()
            or not args.output.name.endswith(".txt.gz")
        ):
            ap.error("use a fresh path ending in .txt.gz")
        if min(args.passes, args.dimension) < 1 or args.steps < 3 or args.pad < 0:
            ap.error("invalid search settings")
        with TemporaryDirectory(prefix="contrast-inputs-") as td:
            dest = Path(td) / "profile.npz"
            extract(dest, args.window, args.exact)
            with np.load(dest, allow_pickle=False) as raw:
                parts = [fit(raw, t, args) for t in (1, 2, 3)]
        with gzip.open(args.output, "xt", encoding="ascii", compresslevel=8) as f:
            print("C90-branches-1", file=f)
            for part in parts:
                for row in part:
                    print(*row, file=f)
        print("Proposed input", args.output)
