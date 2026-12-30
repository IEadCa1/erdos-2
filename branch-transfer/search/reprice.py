"""Transfer a signed price certificate to a new set of comparison tables.

This is a numerical search utility. Only the result of the integer verifier
is a proof. A rejected proposal is left available for further optimization.
"""

import os

# Use one BLAS worker, as these matrices mainly involve sparse products.
for name in (
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[name] = "1"

import argparse
from contextlib import redirect_stdout
import gzip
from io import StringIO
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import LinearOperator, eigsh, ArpackNoConvergence

PROOFS = Path(__file__).resolve().parents[1] / "proofs"
sys.path.insert(0, str(PROOFS))
from baseline import S, require
from extended import evaluate_extended
from haar import (
    geometry,
    read,
    forms,
    verify,
    build_checker,
    options,
    profile,
)


def write(path, cert):
    k, depth, budgets, exps, retained, proofs, siblings = cert
    with (
        path.open("wb") as file,
        gzip.GzipFile(fileobj=file, filename="", mode="wb", mtime=0) as f,
    ):

        def line(*xs):
            f.write((" ".join(map(str, xs)) + "\n").encode("ascii"))

        pairs = [row for row in siblings if len(row) == 5]
        extra = [row for row in siblings if len(row) == 7]
        quads = [row for row in siblings if len(row) == 8]
        require(len(pairs) + len(extra) + len(quads) == len(siblings), "record size")
        v3 = bool(extra or quads) or any(i == j for i, j, *tail in pairs)
        line("C90-Haar-4" if quads else "C90-Haar-3" if v3 else "C90-Haar-2", k, depth)
        line(*budgets)
        line(*exps)
        for d in range(1, depth):
            line(len(retained[d]))
            for (i, j), price in retained[d].items():
                line(i, j, price)
        for weights, cuts in proofs:
            line(*weights)
            line(len(cuts))
            for entry in cuts:
                line(*entry)
        line(len(pairs))
        for entry in pairs:
            line(*entry)
        if v3:
            line(len(extra))
            for entry in extra:
                line(*entry)
        if quads:
            line(len(quads))
            for entry in quads:
                line(*entry)


def retarget(seed, block, tables, k, rule):
    """Carry over index prices. No claims about efficacy transfer."""
    _, depth, budgets, exps, old, proofs, siblings = seed
    _, _, _, q, budgets, links, _, _, _, _, prices = geometry(
        k, depth, tables, budgets, block, rule, False, True
    )
    n = 2 * len(q)
    require(
        all(len(d) == n + len(links) for d, _ in proofs),
        "use a seed with the same link dimensions",
    )
    kept = [{} for _ in range(depth)]
    for level, i, j, h in prices:
        if level:
            w = min(h, old[level].get((i, j), 0))
            if w:
                kept[level][i, j] = w
    return k, depth, budgets, exps, kept, proofs, siblings


def dot(x, y):
    return np.sum(x * y, axis=-1)


def diagonal(matrix, u, tau, proposed, rng, rank, steps, seed=None, pad=1e-10):
    """Low rank Gram optimization plus a trial shift from a smallest eigenvalue."""
    n = len(u)
    require(rank >= 1 and steps > 0, "search parameters")
    row_sum = np.asarray(abs(matrix).sum(axis=1)).ravel()
    weights = np.maximum(row_sum + tau * u**2, 1e-10)
    s = 1 / np.sqrt(weights)
    d = np.asarray(proposed, dtype=float).copy()
    if seed is None:
        seed = rng.standard_normal((n, rank))
        seed /= np.maximum(1e-30, np.linalg.norm(seed, axis=1, keepdims=True))
    else:
        seed = np.column_stack([seed, 0.03 * rng.standard_normal((n, 2))])
        rank = seed.shape[1]

    def action(y):
        return matrix @ y + tau * u[:, None] * (u @ y)

    def objective(values):
        y = values.reshape(n, rank) * s[:, None]
        h = action(y)
        new = np.maximum(0, d + rho * (dot(y, y) - 1))
        loss = (h * y).sum() + 0.5 * (((new - d) * (new + d)) / rho).sum()
        grad = 2 * s[:, None] * (h + new[:, None] * y)
        return 1e4 * loss, 1e4 * grad.ravel()

    x = seed
    for step in range(steps):
        rho = weights * (1 + 0.45 * step)
        ans = minimize(
            objective,
            (x / s[:, None]).ravel(),
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": 300, "maxcor": 6, "gtol": 1e-7, "ftol": 1e-15},
        )
        require(np.isfinite(ans.fun), "non-finite optimization")
        x = ans.x.reshape(n, rank) * s[:, None]
        d = np.maximum(0, d + rho * (dot(x, x) - 1))
    d = np.maximum(0, -dot(action(x), x) / np.maximum(dot(x, x), 1e-10))
    correction = np.maximum(1.0e-10, abs(d + matrix.diagonal()) + 0.03 * weights)
    scale = 1 / np.sqrt(correction)

    def mv(v):
        z = scale * v
        return scale * (matrix @ z + d * z + tau * u * (u @ z)) - 2 * v

    for _ in range(9):
        op = LinearOperator((n, n), matvec=mv, dtype=float)
        try:
            vals, vecs = eigsh(
                op,
                k=1,
                which="SA",
                tol=4e-5,
                maxiter=450,
                ncv=min(n, 80),
                v0=rng.standard_normal(n),
            )
        except ArpackNoConvergence:
            # An unsuccessful eigenvalue estimate has no verification status.
            print("Spectral iteration did not converge, using a trial pad", flush=True)
            eigenvalue = -0.0008
            break
        eigenvalue = vals[0] + 2
        if eigenvalue > -0.003:
            break
        w = np.abs(vecs[:, 0] / scale)
        d += 1.05 * (-eigenvalue) * w * w.sum()
    d += max(0.0003, -1.05 * eigenvalue + 0.0002) * correction + pad
    require(np.all(np.isfinite(d)) and np.all(d > 0), "invalid price")
    return d


def trial_matrix(path, free):
    """Read the official rounded form, subtracting the trial free diagonal."""
    with path.open(encoding="ascii") as f:
        n, m, r = map(int, f.readline().split())
        diag = (
            np.asarray(
                [a - b for a, b in zip(map(int, f.readline().split()), free)],
                dtype=float,
            )
            / S
        )
        u = np.asarray(f.readline().split(), dtype=float) / S
        entries = np.loadtxt(f, dtype=np.int64, ndmin=2)
    require(len(diag) == n and len(u) == n and entries.shape == (m, 3), "matrix dimensions")
    i, j, a = entries.T
    h = coo_matrix((a.astype(float) / S, (i, j)), shape=(n, n)).tocsr()
    return h + h.T + diags(diag), u, 2.0 ** (-r)


def improve(tmp, tables, cert, block, rule, three, args, seed=None):
    # A small temporary shift lets the matrix builder handle a changed set
    # of residual ratios. It is removed before fitting the new diagonals.
    n = 2 * (cert[1] + 1) * block.width
    shift = S // 10**8
    warm = []
    for d, _ in cert[5]:
        warm.append(np.asarray(d[:n], dtype=float) / S)
        for i in range(n):
            d[i] += shift
    with redirect_stdout(StringIO()):
        forms(tmp, tables, cert, block=block, transport=rule, with_three=three)
    rng = np.random.default_rng(args.random_seed)
    for j, (d, _) in enumerate(cert[5]):
        h, u, tau = trial_matrix(tmp / f"digit{j + 1}.txt", d[:n])
        costs = diagonal(
            h,
            u,
            tau,
            warm[j],
            rng,
            args.rank,
            args.rounds,
            seed=None if seed is None else seed[j],
            pad=args.pad,
        )
        print(
            "Level",
            j + 1,
            "old free fee",
            warm[j].sum(),
            "new",
            costs.sum(),
            flush=True,
        )
        d[:n] = [int(x * S) for x in costs]
    return cert


def submit(tmp, tables, cert, block, rule, three, args):
    dest = args.output.resolve()
    require(not dest.exists(), "output exists, choose a new filename")
    dest.parent.mkdir(parents=True, exist_ok=True)
    write(dest, cert)
    print("Checking the new candidate", dest, flush=True)
    del cert
    candidate = read(dest, block)
    require(candidate[0] == args.cutoff, "target cutoff")
    checker = build_checker(tmp, block)
    return verify(tmp, tables, candidate, checker, False, block, rule, three)


def arguments(parser):
    options(parser, search=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--rank", type=int, default=20)
    parser.add_argument("--random-seed", type=int, default=697)
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument(
        "--pad",
        type=float,
        default=1e-10,
        help="small nonnegative adjustment to each fitted diagonal",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    arguments(parser)
    parser.add_argument("--seed", type=Path, required=True)
    args = parser.parse_args()
    block, rule, three, rates = profile(args)
    require(args.pad >= 0 and args.rounds >= 0, "numerical options")
    require(not args.output.exists(), "choose a fresh output file")
    seed = read(args.seed, block)
    with TemporaryDirectory(prefix="c90-shift-") as folder:
        tmp = Path(folder)
        data = evaluate_extended(tmp, args.cutoff, False, block, rates)
        candidate = retarget(seed, block, data, args.cutoff, rule)
        if args.rounds:
            improve(tmp, data, candidate, block, rule, three, args)
        submit(tmp, data, candidate, block, rule, three, args)
