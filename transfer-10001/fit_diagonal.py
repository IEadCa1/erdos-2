"""Optional numerical transfer of the six ordinary diagonals.

Inputs are provisional matrix files from the 10001 construction. No claim
depends on this code, its numerics, or its convergence. Only the replays
of the rounded integers count. Requires NumPy and SciPy.
"""

import os

for key in (
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[key] = "1"

import gzip
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, eigsh

S = 2**60
BASE = Path(__file__).resolve().parents[1] / "branch-transfer" / "proofs"
FILENAMES = (
    "digit1.txt",
    "digit2.txt",
    "digit3.txt",
    "upper.txt",
    "contrast/digit1.txt",
    "split-trit.txt",
)
ORDERS = (18433, 16384, 16384, 18433, 16384, 15330)


def old(idx):
    """Free part of the diagonal before the migration."""
    if idx < 4:
        with gzip.open(BASE / "coupled-intervals.gz", "rt") as f:
            v = [int(x) for x in f.readlines()[(6, 3, 4, 8)[idx]].split()]
    elif idx == 4:
        with gzip.open(BASE / "coherent.txt.gz", "rt") as f:
            v = [int(x) for x in f.readlines()[5].split()]
    else:
        with gzip.open(BASE / "conditional-colors.gz", "rt") as f:
            n = int(f.readline().split()[1])
            v = [int(f.readline().split()[3]) for _ in range(n)]
    return np.array(v, dtype=np.int64)


def load_form(folder, idx):
    prior = old(idx)
    with (folder / FILENAMES[idx]).open("rt", encoding="ascii") as f:
        n, nnz, power = map(int, f.readline().split())
        diag = np.fromstring(f.readline(), sep=" ", dtype=np.int64)
        u = np.fromstring(f.readline(), sep=" ", dtype=np.int64).astype(float) / S
        edges = np.loadtxt(f, dtype=np.int64, ndmin=2)
    if n != ORDERS[idx] or len(diag) != n or len(u) != n or edges.shape != (nnz, 3):
        raise ValueError("form dimensions")
    h = len(prior)
    i, j, z = edges.T
    v = np.zeros(h)
    if idx in (0, 3):
        if not (n == h + 1 and diag[h] == S // 16384 and u[h] == 0):
            raise ValueError("Schur border")
        use = j == h
        v[i[use]] = 128.0 * z[use] / S
        i, j, z = i[~use], j[~use], z[~use]
    elif n != h:
        raise ValueError("unbordered form")
    floor = np.zeros(h)
    if idx == 5:
        floor = np.loadtxt(folder / "floor.txt", dtype=np.int64) / S
    mat = coo_matrix((z.astype(float) / S, (i, j)), shape=(h, h)).tocsr()
    fixed = (diag[:h] - prior) / S + floor
    A = (mat + mat.T + diags(fixed)).tocsr()
    A.eliminate_zeros()
    A.sort_indices()
    return A, u[:h] * 2.0 ** (-0.5 * power), v, prior / S, floor


def transfer(folder, idx, rank, steps, output):
    rng = np.random.default_rng(17011 + idx)
    begin = monotonic()
    A, u, v, prior, floor = load_form(folder, idx)
    n = len(u)
    X = rng.standard_normal((n, rank)) / np.sqrt(rank)

    def mv(x):
        return (
            A @ x
            + u[:, None] * np.einsum("i,ij->j", u, x)
            - v[:, None] * np.einsum("i,ij->j", v, x)
        )

    base = A.diagonal() + u * u - v * v
    scale = np.maximum(3.0e-13, base + np.maximum(0.0, prior - floor))
    print(
        "Provisional ordinary diagonal",
        idx,
        n,
        prior.sum(),
        floor.sum(),
        A.nnz,
        flush=True,
    )

    def loss(raw):
        a = raw.reshape(n, -1)
        norms = np.linalg.norm(a, axis=1)[:, None]
        y = a / norms
        H = y[:, :-1]
        w = mv(H)
        pro = np.einsum("ij,ij->i", H, w)
        grad = (np.c_[w, np.zeros(n)] - pro[:, None] * y) / norms
        if not np.isfinite(grad).all():
            raise ValueError("nonfinite gradient")
        return 1.0e5 * pro.sum(), 2.0e5 * grad.ravel()

    for j in range(3):
        X = X / np.maximum(1.0, np.linalg.norm(X, axis=1))[:, None]
        extra = np.sqrt(
            np.maximum(1.0e-4 if j == 0 else 2.0e-6, 1.0 - np.einsum("ij,ij->i", X, X))
        )
        seed = (np.c_[X, extra] * np.sqrt(scale)[:, None]).ravel()
        sol = minimize(
            loss,
            seed,
            jac=True,
            method="L-BFGS-B",
            options={
                "maxiter": steps // 3,
                "ftol": 2.0e-15,
                "gtol": 2.0e-8,
                "maxcor": 9,
            },
        )
        raw = sol.x.reshape(n, -1)
        X = (raw / np.linalg.norm(raw, axis=1)[:, None])[:, :-1].copy()
        val = np.einsum("ij,ij->i", mv(X), X)
        d = np.maximum(0.0, -val / np.maximum(1.0e-5, np.einsum("ij,ij->i", X, X)))
        scale = np.maximum(3.0e-13, base + d)
        print(
            "Fit",
            idx,
            j,
            sol.nit,
            "trial",
            d.sum() + floor.sum(),
            "dual",
            floor.sum() - val.sum(),
            "seconds",
            int(monotonic() - begin),
            flush=True,
        )
    np.savez(output / f"work-{idx}.npz", d=d, x=X, scale=scale)
    trial = d + 4.0e-13
    w = np.maximum(2.0e-12, scale)
    c = 1.0 / np.sqrt(w)
    best = None
    for j in range(4):

        def action(z, trial=trial):
            r = c * z
            return (
                c
                * (
                    A @ r
                    + trial * r
                    + u * np.einsum("i,i->", u, r)
                    - v * np.einsum("i,i->", v, r)
                )
                - 2 * z
            )

        op = LinearOperator(A.shape, matvec=action, dtype=float)
        try:
            y, Z = eigsh(
                op,
                k=1,
                which="SA",
                v0=rng.normal(size=n),
                ncv=52,
                tol=2.0e-5,
                maxiter=300,
            )
        except ArpackNoConvergence:
            if best is None:
                raise
            break
        if not np.isfinite(y).all() or not np.isfinite(Z).all():
            raise ValueError("nonfinite correction")
        bound = float(y[0]) + 2
        correction = max(2.0e-5, -1.15 * bound + 6.0e-5)
        attempt = trial + correction * w
        if best is None or attempt.sum() < best.sum():
            best = attempt
        print(
            "Spectral estimate",
            idx,
            j,
            bound,
            "fixed",
            best.sum() + floor.sum(),
            "seconds",
            int(monotonic() - begin),
            flush=True,
        )
        if bound >= -2.0e-5:
            break
        z = np.abs(Z[:, 0] / c)
        trial += correction * z * z.sum()
        if trial.sum() >= best.sum():
            break
    charged = np.ceil(((floor + best) * 1.00015 + 1.8e-12) * S).astype(np.int64)
    if len(charged) != n or not (0 < charged.min() <= charged.max() < 2**49):
        raise ValueError("diagonal range")
    (output / f"prices-{idx}.txt").write_text(
        " ".join(map(str, charged)) + "\n", encoding="ascii"
    )
    print(
        "Proposed payment",
        idx,
        float(charged.sum() / S),
        "change",
        float(charged.sum() / S - prior.sum()),
        "pending integer replay",
        flush=True,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("index", type=int, choices=range(6))
    parser.add_argument("--rank", type=int, default=32)
    parser.add_argument("--steps", type=int, default=900)
    cfg = parser.parse_args()
    cfg.output.mkdir(exist_ok=True, parents=True)
    transfer(cfg.folder, cfg.index, cfg.rank, cfg.steps, cfg.output)
