"""Propose mask prices for the ternary matrix. This is an optional search.

Start with color_inputs.py, or run --demo to check both gradients and the
end-to-end export on a tiny instance. None of the numerical scores here
are rigorous lower bounds. See SEARCH.md and COLORS.md for the proof path.
"""

import ctypes as ct
import gzip
import json
import os
import subprocess
import sys
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

for name in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, eigsh

HERE = Path(__file__).resolve().parent
PROOFS = HERE.parent / "proofs"
S = 1 << 60
RHO, TAU, MISS = 0.1, 0.125, 0.0015
PRIMES = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)


@dataclass
class Profile:
    labels: list
    c: np.ndarray
    fee: float
    debit: np.ndarray
    i: np.ndarray
    j: np.ndarray
    cap: np.ndarray

    def incident(self, h):
        n = len(self.c)
        return np.bincount(self.i, h, n) + np.bincount(self.j, h, n)


def capacities(path):
    with gzip.open(path, "rt", encoding="ascii") as f:
        data = json.load(f)
    if (data["version"], data["scale"], tuple(data["primes"])) != (1, S, PRIMES):
        raise ValueError("profile version or prime order")
    upper = np.array([[float(F(x)) for x in row] for row in data["upper"]])
    approx = np.array([float(F(x)) for x in data["approximate"]])
    rates = np.array(data["rates"]) / 100
    if upper.shape != (3, 4096) or rates.shape != (4096,) or approx.shape != (4096,):
        raise ValueError("profile dimensions")
    return upper, approx, rates, float(F(data["goal"]))


def from_seed(path):
    with gzip.open(path, "rt", encoding="ascii") as f:
        version, n, _m, _q = f.readline().split()
        if version != "C90-colors-1" or not 0 < int(n) <= 12288:
            raise ValueError("price header")
        vertices = [tuple(map(int, f.readline().split())) for _ in range(int(n))]
        labels = [(u, v) for u, v, _, _ in vertices]
        if labels != sorted(set(labels)) or any(
            not (0 <= u < 3 and 0 <= v < 4096) for u, v in labels
        ):
            raise ValueError("price labels")
        return labels


def graph(upper, proposed, rates, goal, cutoff, template=None):
    if template is None:
        labels = [(a, b) for a, b in zip(*np.nonzero(proposed >= cutoff))]
    else:
        labels = from_seed(template)
    if any(proposed[label] <= 0 for label in labels):
        raise ValueError("a requested mask has zero proposed capacity")
    masks = [
        np.array([t for a, t in labels if a == kind], dtype=np.int32)
        for kind in range(3)
    ]
    first, later, other = masks
    if any(len(g) == 0 for g in masks):
        raise ValueError("threshold removes a whole type")
    c = np.array([proposed[x] for x in labels])
    a, b = len(first), len(first) + len(later)
    # Legal prices, including the full transpose coefficient at type 1.
    i0, j0 = np.nonzero((first[:, None] & first) == 0)
    keep = i0 < j0
    i0, j0 = i0[keep], j0[keep]
    i1, j1 = np.nonzero((first[:, None] & later) == 0)
    i2, j2 = np.nonzero((first[:, None] & other) == 0)
    k = np.ones(len(i1))
    prob = 1.0
    for bit, p in enumerate(PRIMES):
        prob *= 1 - 1 / p
        k += (((first[i1] >> bit) & 1) * ((later[j1] % (2 << (bit))) == 0)) / (p * prob)
    i = np.asarray(np.r_[i0, i1, i2], dtype=np.int32)
    j = np.asarray(np.r_[j0, j1 + a, j2 + b], dtype=np.int32)
    cap = c[i] * c[j] * np.r_[np.ones(len(i0)), k, rates[other[j2]]] / 3
    dropped = upper.sum() - sum(min(upper[x], v) for x, v in zip(labels, c))
    excess = sum(max(0.0, v - upper[x]) for x, v in zip(labels[:a], c[:a]))
    fee = TAU * dropped**2 + RHO * excess + MISS * (c.sum() - 3 * goal + dropped)
    debit = MISS * c
    debit[:a] += RHO * c[:a]
    if not (
        0 < len(i) < 2**31 and (i < j).all() and j.max() < len(c) and cap.min() > 0
    ):
        raise ValueError("edge range")
    print(
        "Vertices by type",
        list(map(len, masks)),
        "eligible pairs",
        len(i),
        "clipping and vacancy fee",
        f"{fee:.10f}",
        flush=True,
    )
    return Profile(labels, c, fee, debit, i, j, cap)


def example():
    upper = np.zeros((3, 4096))
    for group, masks in enumerate(((1, 2, 4, 8), (0, 1, 2, 4, 8, 16), (0, 2, 4, 8))):
        for i, mask in enumerate(masks):
            upper[group, mask] = 0.003 / (1 + i / 5)
    return graph(upper, upper, np.full(4096, 0.8), upper.sum() * 0.31, 1e-6)


def load_kernel(tmp):
    out = tmp / ("color.dylib" if sys.platform == "darwin" else "color.so")
    shared = "-dynamiclib" if sys.platform == "darwin" else "-shared"
    subprocess.run(
        [
            os.environ.get("CXX", "g++"),
            "-std=c++17",
            "-O3",
            "-fPIC",
            shared,
            str(HERE / "color_kernel.cpp"),
            "-o",
            str(out),
        ],
        check=True,
    )
    fn = ct.CDLL(str(out)).update
    fn.restype = ct.c_double
    f64 = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    i32 = np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags="C_CONTIGUOUS")
    fn.argtypes = [ct.c_int, ct.c_int, i32, i32] + [f64] * 5 + [ct.c_double, f64, f64]
    return fn


def inequalities(x, previous, scale, rng, samples):
    """Sample high-weight pairs and triples, retaining previously paid cuts."""
    cuts = {k: v for k, v in previous.items() if v > 1e-14}
    n = len(scale)
    prob = scale**0.52
    a, b, c = rng.choice(n, (3, samples), p=prob / prob.sum())

    def dot(i, j):
        return np.einsum("ij,ij->i", x[i], x[j])

    ab, bc, ac = dot(a, b), dot(b, c), dot(a, c)

    def add(i, j, k, violation, limit):
        weight = np.minimum(prob[i], prob[j])
        if k is not None:
            weight = np.minimum(weight, prob[k])
        for t in np.argsort(-violation * weight)[:limit]:
            if violation[t] < 0.0004:
                continue
            u, v = sorted((int(i[t]), int(j[t])))
            w = -1 if k is None else int(k[t])
            if u != v and w not in (u, v):
                cuts.setdefault((u, v, w), 0.0)

    add(a, b, None, -1 - 2 * ab, 11000)
    add(a, c, b, ab + bc - ac - 1, 4000)
    if not cuts:
        cuts[0, 1, -1] = 0.0
    indices = np.array(list(cuts), dtype=np.int32)
    i, j, k = indices.T
    ix = np.arange(len(indices))
    triple = k >= 0
    vals = np.r_[np.ones(len(i) * 2), -np.ones(int(triple.sum()))]
    mat = coo_matrix(
        (vals, (np.r_[ix, ix, ix[triple]], np.r_[i, j, k[triple]])), shape=(len(i), n)
    ).tocsr()
    square = mat.power(2)
    rate = np.where(triple, 0.5, 1.0)
    count = np.asarray(square.sum(axis=0)).ravel()
    step = np.where(triple, 11.0, 1.5) / (square @ ((count + 6.0) / scale))
    return indices, np.array(list(cuts.values())), mat, square, rate, step


def objective(
    kernel, g, d, w, cuts, penalty, speed, move, rank, scale, rules=None, tau=TAU
):
    """Smooth a price maximization around the current box-constrained prices."""
    n = len(d)
    _, mu, mat, square, rate, _ = cuts

    def cost(t):
        x = t[: n * rank].reshape(n, rank) * scale[:, None]
        missing = t[n * rank :] * scale
        norm = np.sum(x * x, axis=1)
        dn = np.maximum(0, d + penalty * (norm - 1 + missing))
        h = np.einsum("ij,i->j", x, g.c)
        grad = dn[:, None] * x + tau * g.c[:, None] * h
        ds = g.debit + dn
        value = (
            tau * (np.sum(h * h))
            + 0.5 * np.sum((dn - d) * (dn + d) / penalty)
            + np.sum(g.debit * missing)
        )
        v = mat @ x
        residual = 1 + rate * (np.einsum("ij,ij->i", v, v) - square @ norm)
        if rules is not None:
            residual -= rules.adjust @ missing
        multipliers = np.maximum(0, mu - move * residual)
        value += 0.5 * np.sum((multipliers - mu) * ((multipliers + mu) / move))
        r = multipliers * rate
        grad += (square.T @ r)[:, None] * x - mat.T @ (r[:, None] * v)
        if rules is not None:
            ds += rules.adjust.T @ multipliers
            value += rules.evaluate(x, missing, grad, ds)
        wn = np.empty_like(w)
        value += kernel(
            rank, len(w), g.i, g.j, g.cap, w, x, grad, wn, speed, missing, ds
        )
        gradient = np.r_[(2e5 * grad * scale[:, None]).ravel(), 1e5 * ds * scale]
        return value * 1e5, gradient, (dn, wn, multipliers)

    return cost


def iterate(g, kernel, args, steps, rank, warm, start=None):
    rng = np.random.default_rng(args.seed)
    n = len(g.c)
    diagonal = np.maximum(2e-11, g.incident(g.cap)) + TAU * g.c**2
    d, w = diagonal.copy(), g.cap.copy()
    x = rng.standard_normal((n, rank))
    x /= np.linalg.norm(x, axis=1, keepdims=True)
    active = {}
    if start is not None:
        w, d, last, indices, mu = start
        old = last.shape[1]
        if old > rank:
            raise ValueError("rank must increase during refinement")
        x[:, :old] = 0.98 * last
        x[:, old:] *= 0.05
        active = dict(zip(map(tuple, indices), mu))
    missing = np.zeros(n)
    avg = None
    take = 1 if warm else min(25, steps)
    for t in range(steps):
        if t == 0 or (
            t % 5 == 0
            and t < steps - max(take, 16 if warm else 26)
            and (warm or t < 51)
        ):
            samples = args.samples if args.samples else (460000 if warm else 130000)
            cuts = inequalities(x, active, diagonal, rng, samples)
        indices, mu, _, square, rate, delta = cuts
        if warm:
            speed = 1.25 if steps - t <= 9 else min(4.0, 0.28 * 1.15**t)
            move = delta * min(4.0, 1 + t / 12)
            penalty = 2.5 * diagonal
        else:
            speed = 0.12 if steps - t <= 15 else min(0.22, 0.055 * 1.14**t)
            move = delta * min(0.55, 0.28 + t / 30)
            penalty = 1.7 * diagonal
        scale = 1 / np.sqrt(
            (1 + speed) * diagonal + penalty + square.T @ (move * rate**2)
        )
        cost = objective(kernel, g, d, w, cuts, penalty, speed, move, rank, scale)
        if args.demo and t == 0:
            check_gradient(cost, rng, n, rank, scale)
        initial = np.r_[(x / scale[:, None]).ravel(), missing / scale]
        bounds = [(None, None)] * (n * rank) + list(zip(np.zeros(n), 1 / scale))
        result = minimize(
            lambda y, cost=cost: cost(y)[:2],
            initial,
            method="L-BFGS-B",
            jac=True,
            bounds=bounds,
            options={
                "maxiter": min(60, args.iterations) if warm else args.iterations,
                "ftol": 1e-13,
                "gtol": 2e-8,
                "maxcor": 8,
            },
        )
        if not np.isfinite(result.fun):
            raise ArithmeticError("non-finite objective")
        x = result.x[: n * rank].reshape(n, rank) * scale[:, None]
        missing = result.x[n * rank :] * scale
        _, _, (d, w, new_mu) = cost(result.x)
        mu[:] = new_mu
        active = dict(zip(map(tuple, indices), mu))
        nominal = w.sum() - mu.sum() - d.sum() - g.fee
        nominal -= np.maximum(g.incident(w) - d - g.debit, 0).sum()
        print(
            "warm" if warm else "fit",
            t + 1,
            "cuts",
            len(mu),
            "unrepaired",
            f"{nominal:.10f}",
            flush=True,
        )
        if t >= steps - take:
            if avg is None:
                avg = [np.zeros_like(z) for z in (w, d, mu)]
            for y, z in zip(avg, (w, d, mu)):
                y += z / take
    return avg[0], avg[1], x, indices, avg[2]


def check_gradient(cost, rng, n, rank, scale):
    # Fixed random interior points and a symmetric finite difference.
    for _ in range(6):
        x = rng.normal(0, 0.42, (n, rank))
        y = rng.uniform(0.1, 0.9, n)
        a = np.r_[(x / scale[:, None]).ravel(), y / scale]
        direction = rng.normal(size=len(a))
        direction /= np.linalg.norm(direction)
        eps = 2e-8
        direct = cost(a)[1] @ direction
        observed = (cost(a + eps * direction)[0] - cost(a - eps * direction)[0]) / (
            2 * eps
        )
        if not np.isclose(direct, observed, rtol=1e-6, atol=1e-6):
            raise ArithmeticError((direct, observed))
    print("Six gradient checks passed")


def polish(g, state, args, rules=None, tau=TAU):
    """Optimize the diagonal using low-rank test vectors and a spectral repair."""
    w, d, cells, indices, mu = state
    n = len(d)
    a, b, k = indices.T
    keep = k >= 0
    f = mu[keep] / 2
    i = np.r_[g.i, a, a[keep], b[keep]]
    j = np.r_[g.j, b, k[keep], k[keep]]
    h = np.r_[w, np.where(keep, -mu / 2, -mu), f, f]
    mat = coo_matrix((h, (i, j)), shape=(n, n)).tocsr()
    mat = mat + mat.T
    r = g.c * np.sqrt(tau)
    incident = g.incident(w) - g.debit
    budget = w.sum() - mu.sum() - g.fee
    if rules is not None:
        mat += rules.extra_matrix()
        incident -= rules.debit(mu)
        budget -= rules.fees()
    mat.eliminate_zeros()
    floor = np.maximum(incident, 0.0)
    diagonal = np.maximum(floor, d)
    row_weight = np.array(abs(mat).sum(axis=1)).ravel() * 0.08
    rng = np.random.default_rng(args.seed + 50)

    def op(v):
        return mat @ v + r[:, None] * np.einsum("i,ij->j", r, v)

    def sphere(y):
        z = y.reshape(n, -1)
        norm = np.linalg.norm(z, axis=1, keepdims=True)
        z = z / norm
        x = z[:, :-1]
        u = op(x) + floor[:, None] * x
        p = np.sum(u * x, axis=1)
        gradient = (np.c_[u, np.zeros(n)] - p[:, None] * z) / norm
        return 1e5 * p.sum(), 2e5 * gradient.ravel()

    best_value, best = -np.inf, None
    for rep in range(args.rounds + 1):
        weight = np.maximum(1e-13, np.maximum(row_weight, diagonal + r * r))
        sc = 1.0 / np.sqrt(weight)

        def mv(y, sc=sc, diag=diagonal):
            z = y * sc
            return sc * (mat @ z + diag * z + np.sum(r * z) * r) - 1.25 * y

        operator = LinearOperator((n, n), matvec=mv, dtype=np.float64)
        try:
            vals, modes = eigsh(
                operator,
                k=4,
                which="SA",
                ncv=min(50, n),
                maxiter=1500,
                tol=2e-7,
                v0=rng.standard_normal(n),
            )
        except ArpackNoConvergence:
            if best is None:
                raise
            print("Spectral test stalled. Keeping previous diagonal.")
            break
        smallest = vals.min() + 1.25
        repair = 1.02 * max(0.0, -smallest) + 1e-5
        proposed = diagonal + weight * repair
        value = budget - proposed.sum()
        print(
            "round",
            rep,
            "estimated eigenvalue",
            f"{smallest:.7g}",
            "repaired estimate",
            f"{value:.10f}",
            flush=True,
        )
        if value > best_value:
            best_value, best = value, proposed
        if rep == args.rounds:
            break
        if rep:
            extra = modes * sc[:, None]
            cells = np.c_[cells, extra / np.max(abs(extra), axis=0) / 8]
        slack = np.sqrt(np.maximum(2e-5, 1 - np.sum(cells * cells, axis=1)))
        initial = (np.c_[cells, slack] * np.sqrt(weight)[:, None]).ravel()
        if args.demo:
            direction = rng.standard_normal(initial.shape)
            direction /= np.linalg.norm(direction)
            eps = 2e-8
            delta = (
                sphere(initial + eps * direction)[0]
                - sphere(initial - eps * direction)[0]
            ) / (2 * eps)
            if not np.isclose(
                sphere(initial)[1] @ direction, delta, rtol=1e-6, atol=1e-6
            ):
                raise ArithmeticError("sphere derivative")
        outcome = minimize(
            sphere,
            initial,
            method="L-BFGS-B",
            jac=True,
            options={
                "maxiter": args.polish_steps,
                "ftol": 1e-15,
                "gtol": 1e-7,
                "maxcor": 10,
            },
        )
        y = outcome.x.reshape(n, -1)
        cells = (y / np.linalg.norm(y, axis=1, keepdims=True))[:, :-1]
        raw = -np.sum(cells * op(cells), axis=1)
        diagonal = (
            np.maximum(floor, raw / np.maximum(0.95, np.sum(cells * cells, axis=1)))
            + 2e-13
        )
    return best


def save(path, g, state, diagonal, rules=None):
    """Write a new integer request list. The proof clips edge requests again."""
    w, _, _, cuts, mu = state
    c = np.floor(g.c * S).astype(np.int64)
    d = np.ceil(S * (diagonal * 1.00035 + 1.5e-11)).astype(np.int64)
    h = np.maximum(0, np.floor(S * w).astype(np.int64) - 2)
    f = 2 * np.floor(S * mu / 2).astype(np.int64)
    if not (
        0 < c.min() <= c.max() < S
        and d.min() > 0
        and min(h.min(), f.min()) >= 0
        and max(d.max(), h.max(), f.max()) < 1 << 49
    ):
        raise ValueError("integer output outside price range")
    pick = np.flatnonzero(h)
    use = np.flatnonzero(f)
    path.parent.mkdir(parents=True, exist_ok=True)
    with (
        path.open("xb") as file,
        gzip.GzipFile(
            filename="", mode="wb", fileobj=file, mtime=0, compresslevel=6
        ) as out,
    ):

        def emit(*row):
            out.write((" ".join(map(str, row)) + "\n").encode("ascii"))

        if rules is None:
            emit("C90-colors-1", len(d), len(pick), len(use))
        else:
            emit("C90-inherit-1", len(d), len(pick), len(use), *rules.counts())
        for (kind, t), cap, diag in zip(g.labels, c, d):
            emit(kind, t, cap, diag)
        for e in pick:
            emit(g.i[e], g.j[e], h[e])
        for e in use:
            emit(*cuts[e], f[e])
        if rules is not None:
            rules.export(emit)
    print("Wrote unverified proposal", path, "edges", len(pick), "cuts", len(use))


def demo_check(path):
    """Read the exported example through the real parser and check its 14 pivots."""
    sys.path.insert(0, str(PROOFS))
    from baseline import require
    from haar import build_checker
    from initial import Initial
    from palette import read, save_form

    block = Initial(43, PROOFS / "support43.txt")
    labels, c, d, _, _, _, mat = read(path, block, [80] * 4096)
    with TemporaryDirectory(prefix="check-color-example-") as folder:
        tmp = Path(folder)
        file = tmp / "test.txt"
        for dense in (False, True):
            save_form(file, c, d, mat, dense)
            check = build_checker(tmp, block, dense, True)
            answer = subprocess.check_output([str(check), str(file)], text=True)
            require(
                f"positive integer lower pivots {len(labels)}," in answer,
                "small example",
            )
    print(
        "PASS toy gradients, file round trip and two matrix checks. No covering bound tested."
    )


def main():
    parser = ArgumentParser(description=__doc__)
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--input", type=Path, help="capacities from color_inputs.py")
    src.add_argument(
        "--demo", action="store_true", help="14-vertex fixture with derivative tests"
    )
    parser.add_argument(
        "--template",
        type=Path,
        help="take only type and mask pairs from a previous certificate",
    )
    parser.add_argument(
        "--approximate",
        action="store_true",
        help="use lower table values for trial capacities",
    )
    parser.add_argument(
        "--cutoff",
        type=float,
        default=8e-9,
        help="discard smaller vertices when no template is specified",
    )
    parser.add_argument("--output", type=Path, help="new price file ending in .txt.gz")
    parser.add_argument("--rank", type=int, default=44)
    parser.add_argument("--warm-steps", type=int, default=72)
    parser.add_argument("--steps", type=int, default=76)
    parser.add_argument("--samples", type=int, help="samples per cut search")
    parser.add_argument("--iterations", type=int, default=85)
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--polish-steps", type=int, default=90)
    parser.add_argument("--seed", type=int, default=3)
    args = parser.parse_args()
    if not args.demo and args.output is None:
        parser.error("choose an output path")
    if args.output and (
        args.output.exists() or not args.output.name.endswith(".txt.gz")
    ):
        parser.error("choose a new file ending in .txt.gz")
    if (
        not 1 <= args.rank <= 256
        or args.cutoff <= 0
        or args.steps < 1
        or args.warm_steps < 0
        or args.rounds < 0
        or args.iterations < 1
        or args.polish_steps < 1
        or (args.samples is not None and args.samples < 1)
    ):
        parser.error("invalid search dimensions")
    if args.demo:
        g = example()
        args.warm_steps, args.steps, args.rank, args.rounds, args.samples = (
            4,
            5,
            6,
            2,
            500,
        )
    else:
        upper, approx, rates, goal = capacities(args.input)
        proposed = upper.copy()
        if args.approximate:
            proposed[1] = approx
        g = graph(upper, proposed, rates, goal, args.cutoff, args.template)
    if len(g.c) < 6:
        parser.error("keep at least six vertices")
    with TemporaryDirectory(prefix="fit-ternary-") as folder:
        tmp = Path(folder)
        kernel = load_kernel(tmp)
        state = None
        if args.warm_steps:
            state = iterate(g, kernel, args, args.warm_steps, min(16, args.rank), True)
        state = iterate(g, kernel, args, args.steps, args.rank, False, state)
        d = polish(g, state, args)
        target = args.output or tmp / "example.txt.gz"
        save(target, g, state, d)
        if args.demo:
            demo_check(target)


if __name__ == "__main__":
    main()
