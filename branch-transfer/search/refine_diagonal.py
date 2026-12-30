"""Optimize the ordinary diagonals while all other prices are fixed.

Only the exported integers are evidence for the main verifier.  Rerun
the full integer checks with every comparison used by the candidate.
"""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
import os

os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from reprice import (
    np,
    diags,
    LinearOperator,
    eigsh,
    ArpackNoConvergence,
    minimize,
    trial_matrix,
    read,
    forms,
    options,
    profile,
    evaluate_extended,
    write,
    require,
    S,
)
from baseline import HERE


def unit_loss(raw, w, action):
    """Minimize the fixed form on product balls using one slack coordinate."""
    n = len(w)
    aux = raw.reshape(n, -1)
    radius = np.linalg.norm(aux, axis=1)
    require((radius > 0).all(), "singular chart")
    X = aux / radius[:, None]
    Y = X[:, :-1]
    v = action(Y)
    local = np.einsum("ij,ij->i", Y, v)
    g = np.c_[v, np.zeros(n)] - local[:, None] * X
    return float(local.sum()), 2 * (g / radius[:, None]).ravel()


def candidate(A, u, tau, old, X, rng, steps, ppm=0, repairs=12):
    n = len(u)
    u = (tau**0.5) * u

    def action(y):
        return A @ y + u[:, None] * (u @ y)

    base = A.diagonal() + u * u
    scales = np.maximum(2.0e-13, base + old - 1.0e-10)
    require(len(old) == n == len(X) and steps >= 3 and ppm >= 0, "fit input")
    for i in range(3):
        X = X / np.maximum(1.0, np.linalg.norm(X, axis=1))[:, None]
        R = np.sqrt(np.maximum(0.00016 if i == 0 else 0.000012, 1 - np.einsum("ij,ij->i", X, X)))
        x0 = (np.c_[X, R] * np.sqrt(scales)[:, None]).ravel()

        def objective(z):
            value, grad = unit_loss(z, scales, action)
            return 1.0e5 * value, 1.0e5 * grad

        solve = minimize(
            objective,
            x0,
            method="L-BFGS-B",
            jac=True,
            options={"maxiter": steps // 3, "ftol": 1.0e-15, "gtol": 1.0e-8, "maxcor": 8},
        )
        Y = solve.x.reshape(n, -1)
        X = (Y / np.linalg.norm(Y, axis=1)[:, None])[:, :-1].copy()
        mul = -np.einsum("ij,ij->i", action(X), X) / np.maximum(1.0e-6, np.einsum("ij,ij->i", X, X))
        raw = np.maximum(0.0, mul)
        scales = np.maximum(2.0e-13, base + raw)
        print(
            "Unverified round", i + 1, "iterations", solve.nit, "trial sum", float(raw.sum()), flush=True
        )

    require(np.isfinite(raw).all() and np.isfinite(X).all(), "nonfinite search output")
    trial = raw + 3.0e-13
    if ppm:
        return trial + scales * ppm / 1.0e6, X
    wt = np.maximum(2.0e-12, scales)
    scale = 1 / np.sqrt(wt)
    best = None
    for j in range(repairs):
        H = A + diags(trial)

        def product(y):
            v = scale * y
            return scale * (H @ v + u * (u @ v)) - 2 * y

        op = LinearOperator((n, n), matvec=product, dtype=float)
        try:
            vals, vec = eigsh(
                op, 1, which="SA", v0=rng.normal(size=n), ncv=min(n, 48), maxiter=1800, tol=3.0e-7
            )
        except ArpackNoConvergence:
            if best is not None:
                break
            raise
        eigen = float(vals[0]) + 2
        y = vec[:, 0]
        require(np.isfinite(eigen) and np.isfinite(y).all(), "eigenvector")
        delta = max(0.0, -eigen * 1.12 + 2.0e-6)
        uniform = trial + delta * wt
        if best is None or uniform.sum() < best.sum():
            best = uniform
        print(
            "Unverified diagonal pass",
            j,
            "lowest estimate",
            eigen,
            "cost",
            float(best.sum()),
            flush=True,
        )
        if eigen >= -4.0e-6:
            break
        # This diagonal dominates one rank-one update.  A subsequent
        # iteration inspects the remaining directions.
        y = np.abs(y / scale)
        trial += delta * y * y.sum()
        if trial.sum() >= best.sum():
            break
    return best, X


def main():
    ap = ArgumentParser(description=__doc__)
    options(ap, search=True)
    ap.add_argument("--rank-last", type=int)
    ap.add_argument("--seed", type=Path, required=True)
    ap.add_argument("--level", type=int, required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--warm", type=Path, help="npz with an x array, per level or in a stack")
    ap.add_argument("--keep", type=Path, help="write current x to a fresh npz file")
    ap.add_argument("--dimension", type=int, default=27)
    ap.add_argument("--steps", type=int, default=690)
    ap.add_argument("--fixed-ppm", type=int, default=0)
    ap.add_argument("--rng", type=int, default=8256)
    args = ap.parse_args()
    require(args.dimension >= 1 and args.steps >= 3 and not args.output.exists(), "fresh destination")
    if args.keep:
        require(args.keep != args.output and not args.keep.exists(), "fresh warm destination")
    if args.rank_last:
        from rank import PROFILES, table

        old, rule = PROFILES.get(args.rank_last, (43, "all-odd"))
        args.old_prime = args.old_prime or old
        args.transport = args.transport or rule
        args.cutoff = 10001
        args.rates = args.rates or HERE / f"rank{args.rank_last}.txt"
    block, rule, three, rates = profile(args)
    cert = read(args.seed, block)
    require(args.cutoff == cert[0] and 1 <= args.level <= cert[1], "level and threshold")
    with TemporaryDirectory(prefix="c90-diagonal-") as td:
        tmp = Path(td)
        if args.rank_last:
            base = table(tmp, False, args.rank_last, block, rates)
        else:
            base = evaluate_extended(tmp, args.cutoff, False, block, rates)
        forms(tmp, base, cert, block=block, transport=rule, with_three=three)
        free = cert[5][args.level - 1][0]
        n = 2 * block.width * (cert[1] + 1)
        A, u, tau = trial_matrix(tmp / f"digit{args.level}.txt", free[:n])
    rng = np.random.default_rng(args.rng)
    if args.warm:
        with np.load(args.warm, allow_pickle=False) as z:
            X = z["x"]
            if X.ndim == 3:
                X = X[args.level - 1]
        require(X.ndim == 2 and len(X) == n, "warm dimensions")
        if args.dimension > X.shape[1]:
            X = np.c_[X, 0.003 * rng.normal(size=(n, args.dimension - X.shape[1]))]
        else:
            X = X[:, : args.dimension].copy()
    else:
        X = rng.normal(size=(n, args.dimension))
    old = np.array(free[:n], float) / S
    new, X = candidate(A, u, tau, old, X, rng, args.steps, args.fixed_ppm)
    require(np.isfinite(new).all() and min(new) >= 0 and max(new) < 1, "new diagonal")
    change = -sum(free[:n])
    free[:n] = [int(np.ceil(z * S)) for z in new]
    change += sum(free[:n])
    print("Change of paid diagonal at this level", float((change << (args.level - 1)) / S))
    write(args.output, cert)
    read(args.output, block)
    if args.keep:
        with args.keep.open("xb") as f:
            np.savez(f, x=X)
    print("Unverified candidate", args.output)


if __name__ == "__main__":
    main()
