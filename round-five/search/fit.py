"""Optional proximal search on the high-parity interval.

This tool proposes prices only. A proposal is tested with reprice.py.
Dependencies are NumPy and SciPy. Replay and integer tests do not
import either package. See SEARCH.md.
"""

import os

for key in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[key] = "1"

from argparse import ArgumentParser
from pathlib import Path
import gzip
import json

import numpy as np
from scipy.sparse import coo_matrix, diags, eye
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.optimize import minimize

S = 1 << 60
HERE = Path(__file__).resolve().parents[1]
N = 18432
BASE = 16384
LINKS = 52472


def check(ok, why):
    if not ok:
        raise ValueError(why)


def norms(y):
    return np.einsum("ij,ij->i", y, y)


def inner(a, b):
    # Explicit contraction keeps the price vectors one-dimensional.
    return np.einsum("i,i->", a, b)


def dot(a, b):
    return np.einsum("ij,ij->", a, b)


def load_file(d, name):
    with gzip.open(d / name, "rt", encoding="ascii") as f:
        return f.read().splitlines()


def write(d, name, lines):
    raw = ("\n".join(lines) + "\n").encode("ascii")
    (d / name).write_bytes(gzip.compress(raw, mtime=0))


def row(v):
    return " ".join(map(str, v))


class Family:
    """The residual rows B, signed incidences C and original prices p,h."""

    def __init__(self, B, C, p, h, c):
        check(
            B.shape[0] == len(p) and C.shape == (len(h), len(p)) and len(c) == len(h),
            "dimensions",
        )
        self.B = B.tocsr()
        self.C = C.tocsr()
        self.absolute = abs(self.C)
        self.p = p
        self.h = h
        self.constant = c

    def gaps(self, Y):
        Z = self.B @ Y
        q = norms(Z)
        return 1 - q, self.constant + 0.5 * (norms(self.C @ Z) - self.absolute @ q)

    def correction(self, p, h):
        """Change of the paid matrix in real units."""
        a, b = p - self.p, h - self.h
        return (
            self.B.T
            @ (
                diags(a + 0.5 * (self.absolute.T @ b))
                - 0.5 * self.C.T @ diags(b) @ self.C
            )
            @ self.B
        ).tocsr()

    def change(self, p, h):
        return (p - self.p).sum() + inner(h - self.h, self.constant)

    def evaluate(self, Y, p0, h0, sp, sh):
        """Return the regularized change in dual energy and HALF its gradient.

        Positive step scales may be different on every constraint.
        A zero scale freezes the corresponding multiplier at the anchor.
        """
        Z = self.B @ Y
        q = norms(Z)
        W = self.C @ Z
        a = 1 - q
        b = self.constant + 0.5 * (norms(W) - self.absolute @ q)
        dp = -np.minimum(p0, sp * a)
        dh = -np.minimum(h0, sh * b)
        p, h = p0 + dp, h0 + dh
        u, v = p - self.p, h - self.h
        penalty = 0.5 * (
            (dp * dp / np.maximum(1.0e-30, sp)).sum()
            + (dh * dh / np.maximum(1.0e-30, sh)).sum()
        )
        grad = (u + 0.5 * (self.absolute.T @ v))[:, None] * Z - 0.5 * (
            self.C.T @ (v[:, None] * W)
        )
        return -inner(u, a) - inner(v, b) - penalty, self.B.T @ grad, p, h


def triples(Y, budget, seed):
    """Select the least slack orientation of each sampled triple."""
    rng = np.random.default_rng(seed)
    idx = rng.integers(len(Y), size=(budget, 3))
    idx.sort(axis=1)
    idx = idx[(idx[:, 0] < idx[:, 1]) & (idx[:, 1] < idx[:, 2])]
    picked = []
    for chunk in np.array_split(idx, len(idx) // 8000 + 1):
        if not len(chunk):
            continue
        x, y, z = [Y[i] for i in chunk.T]
        a, b, c = [np.einsum("ij,ij->i", l, r) for l, r in ((x, y), (x, z), (y, z))]
        val = 1 + np.vstack([a + b + c, a - b - c, -a + b - c, -a - b + c])
        sig = val.argmin(axis=0)
        for i in np.flatnonzero(val.min(axis=0) < -0.05):
            picked.append(
                (float(val[sig[i], i]), tuple(map(int, chunk[i])), (0, 4, 2, 6)[sig[i]])
            )
    return [(q, k) for _, q, k in sorted(set(picked))[: budget // 12]]


def incidence(patterns, n):
    i, j, z = [], [], []
    for r, (ids, sign) in enumerate(patterns):
        check(
            len(ids) in (3, 5)
            and min(ids) >= 0
            and max(ids) < n
            and len(set(ids)) == len(ids),
            "odd set",
        )
        i.extend([r] * len(ids))
        j.extend(ids)
        z.extend(1.0 - 2.0 * ((sign >> a) & 1) for a in range(len(ids)))
    return coo_matrix((z, (i, j)), shape=(len(patterns), n)).tocsr()


def inputs(folder, prices, route):
    ptable = load_file(prices, route + ".gz")
    check(ptable[0] == "C90-parity-five " + route, "route")
    prior = np.fromstring(ptable[1], dtype=np.int64, sep=" ")
    with (folder / "upper.txt").open() as f:
        n, nz, power = map(int, f.readline().split())
        diag = np.fromstring(f.readline(), dtype=np.int64, sep=" ")
        raw = np.fromstring(f.readline(), dtype=np.int64, sep=" ")
        edges = np.loadtxt(f, dtype=np.int64)
    check(
        n == N + 1
        and len(prior) == N
        and len(raw) == n
        and diag[N] == S >> 14
        and edges.shape == (nz, 3)
        and raw[N] == 0,
        "parity file",
    )
    i, j, w = edges.T
    aux = j == N
    v = np.zeros(N)
    v[i[aux]] = 128.0 * w[aux] / S
    M = coo_matrix((w[~aux] / S, (i[~aux], j[~aux])), shape=(N, N)).tocsr()
    M = (M + M.T + diags((diag[:N] - prior) / S)).tocsr()
    u = raw[:N] / S * 2.0 ** (-0.5 * power)
    laws, bills = json.loads((folder / "laws.json").read_text())
    check(len(laws) == LINKS, "support tables")
    a, b, c = [], [], []
    for k, (items, size) in enumerate(laws + [x for x, y in bills]):
        for i, x in items:
            a.append(k)
            b.append(i)
            c.append(x / size)
    B = coo_matrix((c, (a, b)), shape=(LINKS + len(bills), N)).tocsr()
    link = load_file(prices, "coupled-right.gz")
    link_price = np.fromstring(link[1], dtype=np.float64, sep=" ") / S
    p = np.r_[np.zeros(BASE), link_price, [h / S for x, h in bills]]
    rows = load_file(prices, "coupled-right.hgz")
    patterns = []
    h = []
    for line in rows[1:]:
        mask, l, r, t, *ids = map(int, line.split())
        check(mask == 1 and l == r, "one-level signs")
        patterns.append((tuple(ids), l))
        h.append(8 * t / S)
    return M, u, v, prior / S, B, p, patterns, np.array(h)


def audit(folder, prices, route):
    """Check the loading and the sparse lifting against the vector formula."""
    M, u, v, prior, B, p, patterns, h = inputs(folder, prices, route)
    C = incidence(patterns, len(p))
    f = Family(B, C, p, h, np.array([len(t) // 2 for t, k in patterns], float))
    X = np.random.default_rng(334).normal(size=(N, 5))
    X /= np.sqrt(norms(X))[:, None]
    d, Z, p1, h1 = f.evaluate(X, p, h, 0.002 * p, 0.003 * h)
    D = f.correction(p1, h1)
    a, b = f.gaps(X)
    check(np.allclose(D @ X, Z, rtol=1e-8, atol=2e-13), "sparse derivative")
    check(
        abs(dot(D @ X, X) - f.change(p1, h1) + inner(p1 - p, a) + inner(h1 - h, b))
        < 1.0e-12,
        "fee identity",
    )
    check(
        np.isfinite(d)
        and np.isfinite(M.data).all()
        and len(v) == len(u) == len(prior) == N,
        "inputs",
    )
    print(
        "Loaded sign records",
        len(patterns),
        "residual and ordinary rows",
        len(p),
        "matrix entries",
        M.nnz,
    )
    print("PASS numerical interface and derivative check only")


def proposal(folder, prices, route, output, rank, steps, draws):
    M, u, v, prior, B, p, patterns, h = inputs(folder, prices, route)
    rng = np.random.default_rng(83)
    X = rng.normal(size=(N, rank))
    X /= np.sqrt(norms(X))[:, None]

    def mv(y):
        return (
            M @ y
            + u[:, None] * np.einsum("i,ij->j", u, y)
            - v[:, None] * np.einsum("i,ij->j", v, y)
        )

    scale = np.maximum(3.0e-13, M.diagonal() + prior + u * u - v * v)
    p0, h0 = p.copy(), h.copy()

    def model():
        return Family(
            B,
            incidence(patterns, len(p)),
            p,
            h,
            np.array([len(t) // 2 for t, k in patterns], float),
        )

    fam = model()
    for turn, step in enumerate((0.0, 0.15, 0.45, 1.0, 2.0, 4.0, 4.0, 0.0)):
        if turn == 1 and draws:
            new = triples((B @ X)[:LINKS], draws, 2947)
            print("New signed triples", len(new))
            patterns.extend(new)
            h = np.r_[h, np.zeros(len(new))]
            h0 = h.copy()
            fam = model()
        strength = np.asarray(abs(B).sum(axis=1)).ravel() ** 2
        sp = step * np.maximum(p, 0.4 * p0) / np.maximum(1.0, strength / 30.0)
        sh = (
            step
            * np.maximum(h, 0.4 * h0)
            / np.maximum(1.0, (fam.absolute @ strength) / 60.0)
        )
        if step:
            sh[h == 0] = (
                step * 3.0e-8 / np.maximum(1.0, (fam.absolute @ strength)[h == 0] / 8.0)
            )

        def fun(raw):
            w = raw.reshape(N, -1)
            factors = np.sqrt(norms(w))[:, None]
            unit = w / factors
            Y = np.ascontiguousarray(unit[:, :-1])
            v0 = mv(Y)
            delta, g, _, _ = fam.evaluate(Y, p0, h0, sp, sh)
            H = v0 + g
            pro = np.einsum("ij,ij->i", Y, H)
            grad = (np.c_[H, np.zeros(N)] - unit * pro[:, None]) / factors
            return 1.0e5 * (dot(v0, Y) + delta), 2.0e5 * grad.ravel()

        seed = (
            np.c_[X, np.sqrt(np.maximum(2.0e-6, 1 - norms(X)))]
            * np.sqrt(scale)[:, None]
        )
        res = minimize(
            fun,
            seed.ravel(),
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": steps, "ftol": 2.0e-15, "gtol": 1.0e-8, "maxcor": 11},
        )
        y = res.x.reshape(N, -1)
        X = np.ascontiguousarray((y / np.sqrt(norms(y))[:, None])[:, :-1])
        _, g, p0, h0 = fam.evaluate(X, p0, h0, sp, sh)
        diag = np.maximum(
            0.0, -np.einsum("ij,ij->i", X, mv(X) + g) / np.maximum(1.0e-5, norms(X))
        )
        adj = fam.correction(p0, h0)
        scale = np.maximum(
            3.0e-13, M.diagonal() + diag + u * u - v * v + adj.diagonal()
        )
        print(
            "Search cycle",
            turn,
            "diagonal plus fee change",
            diag.sum() + fam.change(p0, h0),
            flush=True,
        )
    # Approximate regularization only. The independent integer panel decides.
    payable = diag + 4.0e-13
    sc = np.maximum(scale, 2.0e-12)
    root = 1 / np.sqrt(sc)

    def op(z):
        a = root * z
        return (
            root * (M @ a + adj @ a + payable * a + u * inner(u, a) - v * inner(v, a))
            - 2 * z
        )

    spec = LinearOperator((N, N), matvec=op, dtype=float)
    eig = (
        eigsh(
            spec,
            k=1,
            tol=2.0e-5,
            ncv=52,
            maxiter=200,
            which="SA",
            return_eigenvectors=False,
            v0=rng.normal(size=N),
        )[0]
        + 2
    )
    diag_int = np.ceil(
        ((payable + max(0.00005, -1.12 * eig + 0.00006) * sc) * 1.00015 + 2.0e-12) * S
    ).astype(np.int64)
    check(
        np.isfinite(eig) and np.all((diag_int > 0) & (diag_int < 1 << 49)),
        "diagonal range",
    )
    save(output, prices, route, patterns, diag_int, p0, h0)
    print(
        "Proposed interval saving",
        prior.sum() - diag_int.sum() / S - fam.change(p0, h0),
    )
    print(
        "UNVERIFIED proposal. Replay the full comparison with --prices before using a number."
    )


def save(output, prices, route, patterns, diag, p, h):
    link = np.rint(p * S).astype(np.int64)
    units = np.rint(h * (S // 8)).astype(np.int64)
    check(
        min(link) >= 0
        and max(link) < 1 << 49
        and min(units) >= 0
        and max(units) < 1 << 47,
        "prices",
    )
    entries = [row([1, k, k, z, *cells]) for (cells, k), z in zip(patterns, units) if z]
    marks = load_file(prices, "coupled-marks.gz")
    split = int(marks[1]) + 2
    used = marks[split + 1 :]
    check(len(used) == len(link) - LINKS, "marks")
    chosen = [row(r.split()[:3] + [v]) for r, v in zip(used, link[LINKS:]) if v]
    check(chosen, "no remaining marks")
    output.mkdir(parents=True, exist_ok=False)
    write(output, route + ".gz", ["C90-parity-five " + route, row(diag)])
    write(output, "coupled-right.gz", ["C90-local-parity-1", row(link[BASE:LINKS])])
    write(output, "coupled-marks.gz", marks[:split] + [str(len(chosen))] + chosen)
    write(
        output,
        "coupled-right.hgz",
        [row(["C90-sign-sums-1", 3, LINKS, len(entries)])] + entries,
    )


def demo():
    # Unit rows forming an equilateral triangle violate the true sign inequality.
    B = eye(3, format="csr")
    C = incidence([((0, 1, 2), 0)], 3)
    fam = Family(B, C, np.zeros(3), np.zeros(1), np.ones(1))
    X = np.array([[1.0, 0.0], [-0.5, np.sqrt(0.75)], [-0.5, -np.sqrt(0.75)]])
    p, h = fam.p, fam.h
    one, two = fam.gaps(X)
    check(np.max(abs(one)) < 1.0e-12 and abs(two[0] + 0.5) < 1.0e-12, "triangle slack")
    val, g, pc, hc = fam.evaluate(X, p, h, p, np.array([2.0]))
    check(
        abs(hc[0] - 1) < 1.0e-12 and np.allclose(g, fam.correction(pc, hc) @ X),
        "price gradient",
    )
    test = np.random.default_rng(29).normal(size=X.shape)

    def step(t):
        return fam.evaluate(X + t * test, p, h, p, np.array([2.0]))[0]

    check(
        abs((step(1.0e-6) - step(-1.0e-6)) / 2.0e-6 - 2 * dot(g, test)) < 1.0e-7,
        "finite difference",
    )
    print("Relaxed triangle slack", two[0], "new multiplier", hc[0])
    print("Three unit signs have sum of pair products at least -1.")
    print("PASS proximal price direction and exact small inequality")


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--folder", type=Path)
    cli.add_argument("--prices", type=Path, default=HERE / "prices")
    cli.add_argument("--output", type=Path)
    cli.add_argument("--direct", action="store_true")
    cli.add_argument(
        "--audit", action="store_true", help="test the large numerical interface only"
    )
    cli.add_argument("--rank", type=int, default=20)
    cli.add_argument("--steps", type=int, default=230)
    cli.add_argument("--draws", type=int, default=500000)
    opt = cli.parse_args()
    if not opt.folder:
        demo()
    elif opt.audit:
        audit(opt.folder, opt.prices, "direct" if opt.direct else "alternate")
    else:
        if not opt.output or opt.rank < 2 or opt.steps < 1 or opt.draws < 0:
            cli.error("provide valid search options")
        proposal(
            opt.folder,
            opt.prices,
            "direct" if opt.direct else "alternate",
            opt.output,
            opt.rank,
            opt.steps,
            opt.draws,
        )
