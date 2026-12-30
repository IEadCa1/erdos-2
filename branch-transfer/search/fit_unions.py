"""Find one bin per support for the shorter first-digit proof.

Price inputs are in steps of 1/500. The relaxation splits a mask between
two adjacent bins. An inverse subset transform and its transpose give
the cost and its derivative. Only the rounded trial table leaves this tool.
"""

import gzip
import json
import os
import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path

for name in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy.optimize import minimize

PROOFS = Path(__file__).resolve().parents[1] / "proofs"
sys.path.insert(0, str(PROOFS))
from baseline import S, require
from mixed_axes import up
from potentials import protected_value
from triadic import EVEN, FLOOR, ODD, three_colors

STEP = F(1, 500)


def quantities(path):
    with gzip.open(path, "rt", encoding="ascii") as f:
        data = json.load(f)
    require(
        data["threshold"] == 12465 and data["scale"] == S and data["version"] == 1,
        "union input",
    )
    w, mu, other = [list(map(F, row)) for row in data["upper"]]
    even = list(map(F, data["even"]))
    require(all(len(v) == 4096 for v in (w, mu, other, even)), "full masks")
    capacity = [
        up(S * (y + ODD * x + t - (1 - EVEN) * e))
        for x, y, t, e in zip(w, mu, other, even)
    ]
    m = FLOOR - (1 - ODD) * sum(w) - (1 - EVEN) * sum(even)
    basic, _, g = three_colors(capacity, [int(S * x) for x in w], m * FLOOR**2, FLOOR)
    print("Reported fixed-price estimate", float(basic))
    return capacity, g, FLOOR, m


def zeta(a, inverse=False):
    out = a.copy()
    n = a.shape[-1]
    for i in range(n.bit_length() - 1):
        v = out.reshape(*out.shape[:-1], -1, 2, 1 << i)
        if inverse:
            v[..., 1, :] -= v[..., 0, :]
        else:
            v[..., 1, :] += v[..., 0, :]
    return out


def transpose(a, inverse=False):
    return zeta(a[..., ::-1], inverse)[..., ::-1]


def cheapest(prices, d, low, high):
    """Subgradient of two cheapest-volume integrals, divided by d."""
    ix = np.argsort(prices)
    cumulative = np.cumsum(d[ix])

    def used(t):
        at = np.searchsorted(cumulative, t)
        result = np.zeros_like(prices)
        result[ix[:at]] = 1
        result[ix[at]] = 1 - (cumulative[at] - t) / d[ix[at]]
        return result

    subtotal = high * ((high - low) * used(low) + low * used(low + 2 * high))
    return np.sum(prices * (subtotal * d)), subtotal


def objective(capacity, g, high, low, k):
    d = np.maximum(np.array(capacity, dtype=float) / S, 1e-23)
    values = np.array(g, dtype=float) / S
    step = float(STEP)
    index = np.arange(len(d))
    penalty = np.maximum(np.arange(3 * k + 1)[:, None] * step - values, 0.0)
    adj = transpose(penalty, True)
    root = np.sqrt(d)

    def evaluate(params):
        choice = np.clip(params / root, 0, k)
        lower, sub = cheapest(choice * step, d, float(low), float(high))
        left = np.minimum(np.floor(choice).astype(int), k - 1)
        u = choice - left
        bins = np.zeros((k + 1, len(d)))
        bins[left, index] = (1 - u) * d
        bins[left + 1, index] = u * d
        values = zeta(bins)
        square = np.zeros((2 * k + 1, len(d)))
        for i, row in enumerate(values):
            square[i : i + k + 1] += row * values
        marginal = np.zeros_like(values)
        for i in range(k + 1):
            marginal[i] = np.einsum("ij,ij->j", square, adj[i : i + 2 * k + 1])
        cost = (values * marginal).sum() / 6
        derivative = transpose(marginal) / 2
        grad = sub * step + derivative[left, index] - derivative[left + 1, index]
        return 1e5 * (cost - lower), -1e5 * grad * root

    return evaluate, root


def report(data, bins):
    low, loss = protected_value(*data, list(map(int, bins)), STEP)
    return low - loss


def tests():
    rng = np.random.default_rng(39)
    data = ([S // 32] * 8, [i * (S // 173) for i in range(8)], F(1, 16), F(3, 80))
    score, root = objective(*data, 9)
    for _ in range(24):
        bins = rng.integers(0, 10, len(root))
        got = -score(root * bins)[0] / 1e5
        want = float(report(data, bins))
        require(abs(got - want) < 2e-16, "subset-transform value")
        x = root * rng.uniform(0.2, 8.8, len(root))
        v = rng.normal(size=len(root))
        eps = 1e-8
        dx = (score(x + eps * v)[0] - score(x - eps * v)[0]) / (2 * eps)
        require(
            np.isclose(dx, score(x)[1] @ v, rtol=1e-5, atol=1e-7), "subset gradient"
        )
    print("PASS 24 objectives against integer convolution and 24 gradient checks")


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path)
    p.add_argument("--output", type=Path)
    p.add_argument(
        "--start", type=Path, help="optional previous table, such as proofs/unions.txt"
    )
    p.add_argument("--max-bin", type=int, default=20)
    p.add_argument("--iterations", type=int, default=55)
    p.add_argument("--test", action="store_true")
    args = p.parse_args()
    if args.test:
        tests()
        return
    if not args.input or not args.output or args.output.exists():
        p.error("specify a capacity input and a fresh output path")
    if not 1 <= args.max_bin <= 32 or args.iterations <= 0:
        p.error("choose 1..32 bins and a positive iteration count")
    data = quantities(args.input)
    score, root = objective(*data, args.max_bin)
    if args.start:
        start = np.array(list(map(int, args.start.read_text(encoding="ascii").split())))
        require(
            start.shape == (4096,) and 0 <= start.min() <= start.max() <= args.max_bin,
            "initial bins",
        )
    else:
        length = np.array([sum(i >> t & 1 for t in range(12)) for i in range(4096)])
        start = np.clip(14 - 2.5 * length, 0, args.max_bin)
    result = minimize(
        score,
        start * root,
        jac=True,
        method="L-BFGS-B",
        bounds=[(0, x * args.max_bin) for x in root],
        options={"maxiter": args.iterations, "ftol": 1e-13, "gtol": 1e-10, "maxcor": 8},
    )
    require(np.isfinite(result.fun), "optimizer overflow")
    choices = [
        np.rint(x).astype(int)
        for x in (start, np.clip(result.x / root, 0, args.max_bin))
    ]
    prices = [report(data, x) for x in choices]
    selected = int(prices[1] >= prices[0])
    bins = choices[selected]
    require(
        abs(-score(root * bins)[0] / 1e5 - float(prices[selected])) < 1e-12,
        "rounded score",
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="ascii") as f:
        for x in bins:
            print(x, file=f)
    print(
        "Optimizer iterations", result.nit, "trial table score", float(prices[selected])
    )
    print("Wrote unverified proposal", args.output)


if __name__ == "__main__":
    main()
