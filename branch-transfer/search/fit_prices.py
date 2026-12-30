"""Heuristic joint price search for the binary certificates.

The optimizer is independent of the verifier. It minimizes a low-rank
Gram-factor relaxation and uses nonnegative dual multipliers to generate a
trial price list. It then calls the directed integer verification procedure.
"""

import argparse
import ctypes as ct
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from reprice import (
    arguments,
    dot,
    improve,
    profile,
    submit,
    evaluate_extended,
    geometry,
    read,
    require,
    np,
    minimize,
    S,
)
from baseline import T
from haar import parity_vector
from word_prices import WordCuts, sample as sample_words
from scipy.sparse import coo_matrix, csr_matrix, eye, vstack


def native(tmp):
    src = Path(__file__).resolve().with_name("kernels.cpp")
    suffix = ".dylib" if sys.platform == "darwin" else ".so"
    path = tmp / ("kernels" + suffix)
    cmd = [
        os.environ.get("CXX", "g++"),
        "-std=c++17",
        "-O3",
        "-fPIC",
        "-shared",
        "-ffast-math",
        "-Wall",
        "-Wextra",
        "-Werror",
        str(src),
        "-o",
        str(path),
    ]
    subprocess.run(cmd, check=True)
    obj = ct.CDLL(str(path))
    obj.edges.argtypes = [ct.c_int] * 4 + [ct.c_void_p] * 7 + [ct.c_double]
    obj.siblings.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 6
    obj.word_cuts.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 8
    obj.edges.restype = obj.siblings.restype = obj.word_cuts.restype = ct.c_double
    return obj


def args_for(*arrays):
    for v in arrays:
        require(v.flags.c_contiguous and v.dtype in (np.float64, np.int32), "kernel array")
        yield v.ctypes.data


class EdgeList:
    def __init__(self, table, initial, level, n, lib):
        self.level = level
        self.table = table
        self.n = n
        self.lib = lib
        ids = np.array(list(table), dtype=np.int32).reshape(-1, 2)
        self.i, self.j = [np.ascontiguousarray(u) for u in ids.T]
        require(not len(ids) or (0 <= ids.min() and ids.max() < n), "edge indices")
        self.cap = 2 * np.asarray(list(table.values()), float) / S
        self.price = (
            2 * np.array([min(h, initial.get(key, 0)) for key, h in table.items()], float) / S
            if level
            else self.cap.copy()
        )
        self.next = np.zeros_like(self.price)

    def matrix(self):
        m = coo_matrix((self.price * 0.5, (self.i, self.j)), shape=(self.n, self.n)).tocsr()
        return m + m.T

    def row_total(self):
        return 0.5 * (
            np.bincount(self.i, self.cap, minlength=self.n)
            + np.bincount(self.j, self.cap, minlength=self.n)
        )

    def penalty(self, x, grad, step):
        require(
            self.level < x.shape[0] and x.shape[1] == self.n and x.shape == grad.shape,
            "edge tensor",
        )
        return self.lib.edges(
            x.shape[2],
            len(self.i),
            self.level + 1,
            self.n,
            *args_for(self.i, self.j, self.cap, self.price, x, grad, self.next),
            step,
        )

    def export(self):
        pairs = {}
        for key, x in zip(self.table, self.price):
            amt = min(self.table[key], int(x * S / 2))
            if amt > 0:
                pairs[key] = amt
        return pairs


def sample_triples(v, weights, cost, rng, num=12000):
    """Violated signed triangles from random pairs and a pool of third vertices."""
    n = len(weights)
    p = weights / weights.sum()
    i, j = rng.choice(n, size=(2, num), p=p)
    sign = 2 * rng.integers(0, 2, len(i)) - 1
    good = (i != j) & (dot(v[i], v[j]) * sign < 0.38)
    i, j, sign = i[good], j[good], sign[good]
    q = (weights / (1 + cost / np.maximum(weights, 1.0e-12))) ** 0.55
    k = rng.choice(n, min(n, 600), replace=False, p=q / q.sum())
    corr = np.einsum("ia,ja->ij", v[i] + sign[:, None] * v[j], v[k])
    require(np.isfinite(corr).all(), "nonfinite sampled correlations")
    place = np.argmax(abs(corr), axis=1)
    a = k[place]
    y = corr[np.arange(len(i)), place]
    b = -np.sign(y).astype(int)
    slack = 1 + dot(v[i], v[j]) * sign - abs(y)
    take = np.flatnonzero((slack < -0.02) & (i != a) & (j != a) & (b != 0))
    size = 1 / (1 / weights[i] + 1 / weights[j] + 1 / weights[a])
    take = take[np.argsort(slack[take] * size[take] ** 0.5)]
    for h in take[:2100]:
        seq = sorted([(i[h], 1), (j[h], sign[h]), (a[h], b[h])])
        yield tuple(
            int(x)
            for x in (
                seq[0][0],
                seq[1][0],
                seq[2][0],
                seq[0][1] * seq[1][1],
                seq[0][1] * seq[2][1],
            )
        )


def sample_siblings(x, weights, depth, rng, count=90000):
    """Find pairs whose proposed last contrast is too large for the parents."""
    for last in range(1, len(x)):
        rate = np.maximum(weights[last], 0.12 * weights[0]) ** 0.75 * (depth >= last)
        i, j = rng.choice(len(rate), (2, count), p=rate / rate.sum())
        margin = np.ones(count)
        for t in range(last):
            margin += dot(x[t, i], x[t, j]) * (1 << t)
        top = dot(x[last, i], x[last, j]) * (1 << last)
        margin -= abs(top)
        good = np.flatnonzero((i != j) & (margin < -0.025))
        size = np.minimum(weights[last, i[good]], weights[last, j[good]]) ** 0.55
        for at in good[np.argsort(margin[good] * size)[:4000]]:
            yield (
                int(min(i[at], j[at])),
                int(max(i[at], j[at])),
                last,
                1 if top[at] < 0 else -1,
            )


class Triples:
    def __init__(self, pairs, n):
        self.pool = {tuple(row[:5]): row[5] * 2 / S for row in pairs}
        self.n = n

    def rebuild(self, weights):
        self.records = np.array(list(self.pool), dtype=np.int64).reshape(-1, 5)
        i, j, k, s, b = self.records.T
        r = np.arange(len(i))
        self.D = csr_matrix(
            (np.r_[np.ones(len(r)), s, b], (np.tile(r, 3), np.r_[i, j, k])),
            shape=(len(r), self.n),
        )
        self.M = self.D.power(2)
        freq = np.ravel(self.M.sum(axis=0))
        self.factor = 1 / (freq[i] / weights[i] + freq[j] / weights[j] + freq[k] / weights[k])
        self.cur = np.array(list(self.pool.values()), dtype=float)

    def update(self):
        self.cur = self.next
        self.pool = dict(zip(self.pool, self.cur))

    def export(self):
        return [(*map(int, rec), int(v * S / 2)) for rec, v in self.pool.items() if v >= 2 / S]


class Siblings:
    def __init__(self, rows, lib):
        self.pool = {tuple(r[:4]): r[4] * 2 / S for r in rows}
        self.lib = lib

    def rebuild(self, prices):
        self.ids = np.asarray(list(self.pool), dtype=np.int32).reshape(-1, 4)
        i, j, last, sign = self.ids.T
        depth, n = prices.shape
        if len(i):
            require(
                0 <= min(i)
                and max(j) < n
                and min(last) >= 1
                and max(last) < depth
                and np.all(i <= j)
                and np.all(abs(sign) == 1),
                "sibling index",
            )
        freq = np.bincount(np.r_[i, j], minlength=n)
        self.factor = 1 / (freq[i] / prices[last, i] + freq[j] / prices[last, j])
        self.cur = np.array(list(self.pool.values()), float)
        self.next = np.zeros_like(self.cur)

    def scale(self, t, penalty, n):
        i, j, last, sign = self.ids.T
        a = np.where(last >= t, penalty, 0.0)
        return (1 << t) * (np.bincount(i, a, minlength=n) + np.bincount(j, a, minlength=n))

    def value(self, z, grad, penalty):
        require(z.shape == grad.shape, "sibling tensor")
        return self.lib.siblings(
            z.shape[2],
            len(self.ids),
            z.shape[1],
            *args_for(self.ids, z, grad, self.cur, penalty, self.next),
        )

    def update(self):
        self.cur[:] = self.next
        self.pool = dict(zip(self.pool, self.cur))

    def export(self):
        return [(*map(int, rec), int(v * S / 2)) for rec, v in self.pool.items() if v >= 2 / S]


class Model:
    def __init__(self, block, tables, rule, seed, args, tmp):
        k = args.cutoff
        D = seed[1] if seed else args.depth
        n = 2 * (D + 1) * block.width
        require(1 <= D <= 7 and n <= (20480 if block.pool else 16384), "depth and dimension")
        reserve = seed[2] if seed else None
        _, local, _, q, budgets, links, z, bound, _, _, prices = geometry(
            k, D, tables, reserve, block, rule, False, True
        )
        if seed:
            _, _, _, exp, retained, proofs, siblings = seed
        else:
            retained = [{} for _ in range(D)]
            exp = [3 + max(0, i - 1) for i in range(D)]
            proofs = [([0] * (n + len(links)), []) for _ in range(D)]
            siblings = []
        self.k, self.n, self.D, self.budgets, self.exp = k, n, D, budgets, exp
        exponents = getattr(args, "exponents", None)
        if exponents is not None:
            exp = list(map(int, exponents.split(",")))
            require(len(exp) == D and all(0 <= r <= 16 for r in exp), "balance exponents")
            self.exp = exp
        self.tau = np.exp2(-np.array(exp, dtype=float))
        self.mult = np.exp2(np.arange(D))
        self.lib = native(tmp)
        self.rng = np.random.default_rng(args.random_seed)
        M = n // 2
        self.u = np.tile(np.asarray(z, float) / S, (D, 1))
        for t in range(D):
            self.u[t, : t * block.width] = 0
            self.u[t, M : M + t * block.width] = 0
        ed = [{} for _ in range(D)]
        for t, i, j, h in prices:
            ed[t][i, j] = h
        if rule in ("balanced", "five", "five-edges", "seven", "seven-deep", "allocated", "all-odd"):
            self.u[0] = np.asarray(parity_vector(k, block, tables, local, q, z, ed[0]), float) / S
        self.edges = [EdgeList(prices, retained[j], j, n, self.lib) for j, prices in enumerate(ed)]
        self.C = self.edges[0].matrix()
        self.nf = n + len(links)
        require(all(len(d) == self.nf for d, _ in proofs), "link count of seed")
        i, j, rat = np.asarray(links, dtype=np.int64).reshape(-1, 3).T
        r = rat / T
        z = np.arange(len(i))
        P = csr_matrix(
            (np.r_[-r / (1 - r), 1 / (1 - r)], (np.tile(z, 2), np.r_[i, j])),
            shape=(len(i), n),
        )
        self.A = vstack([eye(n, format="csr"), P]).tocsr()
        self.At = self.A.T
        self.square = self.A.power(2).T
        self.depth = np.r_[np.arange(n), j] % M // block.width
        self.row = np.zeros_like(self.u)
        for t, e in enumerate(self.edges):
            self.row[: t + 1] += e.row_total()
        self.base = np.maximum(1e-11, 0.5 * self.row) + self.tau[:, None] * self.u**2 * 0.1
        self.prices = np.column_stack(
            [self.base, np.maximum(2e-12, self.base[:, j] * 0.3 * (1 - r) ** 2)]
        )
        self.prices *= np.where(self.depth >= np.arange(D)[:, None], 1, 1e-5)
        self.dual = np.array([d for d, cuts in proofs], dtype=float) / S
        self.triples = [Triples(cuts, self.nf) for d, cuts in proofs]
        self.siblings = Siblings([r for r in siblings if len(r) == 5], self.lib)
        self.joint = WordCuts([r for r in siblings if len(r) > 5], self.lib)
        self.R = float(bound)
        self.rank = args.rank
        x = self.rng.standard_normal((D, n, self.rank))
        self.x = x / np.maximum(1e-20, np.linalg.norm(x, axis=2, keepdims=True))
        self.x[self.u == 0] = 0

    def extend(self, iteration, args):
        labels = np.stack([self.A @ v for v in self.x])
        if iteration >= args.warmup and iteration < args.iterations - 8:
            for j, tri in enumerate(self.triples):
                for key in sample_triples(labels[j], self.prices[j], self.dual[j], self.rng):
                    tri.pool.setdefault(key, 0.0)
            for key in sample_siblings(labels, self.prices, self.depth, self.rng):
                self.siblings.pool.setdefault(key, 0.0)
            if not getattr(args, "basic", False):
                for key in sample_words(
                    labels, self.prices, self.depth, self.rng, getattr(args, "samples", 60000)
                ):
                    self.joint.pool.setdefault(key, 0.0)
                for t in range(1, self.D):
                    for v in np.flatnonzero((self.depth >= t) & (self.dual[t] > 1e-13)):
                        self.siblings.pool.setdefault((int(v), int(v), t, -1), 0.0)
        for i, tri in enumerate(self.triples):
            tri.rebuild(self.prices[i])
        self.siblings.rebuild(self.prices)
        self.joint.rebuild(self.prices)

    def iteration(self, index, args):
        if index % 5 == 0:
            self.extend(index, args)
        level = min(2.5, 1 + index / 16)
        speed = min(2.0, 0.12 * 2 ** (index // 9))
        cd = self.prices * level
        cm = [tri.factor * level * 2.8 for tri in self.triples]
        cp = self.siblings.factor * level * 1.65
        wp = self.joint.factor * level
        ws = self.joint.scales(wp, self.nf, self.D)
        precond = self.base + self.row * speed * 2 + self.tau[:, None] * self.u**2
        for t, tri in enumerate(self.triples):
            term = cd[t] + ws[t] + tri.M.T @ cm[t] + self.siblings.scale(t, cp, self.nf)
            precond[t] += self.square @ term
        mult = self.mult[:, None, None]
        scale = (1 / np.sqrt(precond * self.mult[:, None]))[:, :, None]

        def objective(v):
            x = v.reshape(self.x.shape) * scale
            grad = np.empty_like(x)
            z = np.ascontiguousarray(np.stack([self.A @ y for y in x]))
            dz = np.empty_like(z)
            length = dot(z, z)
            d1 = np.maximum(0, self.dual + cd * (length - 1))
            loss = 0.0
            for t, tri in enumerate(self.triples):
                w = self.u[t]
                g = self.tau[t] * w[:, None] * (w @ x[t])
                if t == 0:
                    g += self.C @ x[t]
                y = tri.D @ z[t]
                h = tri.cur
                h1 = np.maximum(0, h + cm[t] * ((tri.M @ length[t] - dot(y, y)) * 0.5 - 1))
                tri.next = h1
                d = d1[t]
                loss += self.mult[t] * (
                    (x[t] * g).sum()
                    + 0.5
                    * (
                        ((d - self.dual[t]) * (d + self.dual[t]) / cd[t]).sum()
                        + ((h1 - h) * (h1 + h) / cm[t]).sum()
                    )
                )
                dz[t] = (d + 0.5 * (tri.M.T @ h1))[:, None] * z[t] - 0.5 * (tri.D.T @ (h1[:, None] * y))
                grad[t] = g
            loss += self.siblings.value(z, dz, cp)
            loss += self.joint.value(z, dz, wp)
            for t in range(self.D):
                grad[t] += self.At @ dz[t]
            grad *= 2 * mult
            for t, edge in enumerate(self.edges[1:], 1):
                loss += edge.penalty(x, grad, speed / (1 << (t - 1)))
            return 1e4 * loss, 1e4 * (grad * scale).ravel()

        result = minimize(
            objective,
            (self.x / scale).ravel(),
            method="L-BFGS-B",
            jac=True,
            options={"maxiter": args.inner, "maxcor": 6, "ftol": 1e-14, "gtol": 1e-7},
        )
        require(np.isfinite(result.fun), "optimizer failure")
        objective(result.x)
        self.x = result.x.reshape(self.x.shape) * scale
        z = np.stack([self.A @ y for y in self.x])
        self.dual = np.maximum(0, self.dual + cd * (dot(z, z) - 1))
        for edge in self.edges[1:]:
            edge.price[:] = edge.next
        for tri in self.triples:
            tri.update()
        self.siblings.update()
        self.joint.update()
        fees = self.mult @ np.array(
            [t.cur.sum() + self.dual[j].sum() for j, t in enumerate(self.triples)]
        )
        raw = (
            sum(p.price.sum() for p in self.edges)
            - fees
            - self.siblings.cur.sum()
            - self.joint.current.sum()
            - self.R**2 * (self.mult @ self.tau)
        )
        print(
            "Iteration",
            index + 1,
            "unverified objective",
            raw,
            "triples",
            sum(len(t.pool) for t in self.triples),
            "sibling cuts",
            len(self.siblings.pool),
            "word cuts",
            len(self.joint.pool),
            flush=True,
        )

    def solve(self, options):
        if options.iterations == 0:
            self.extend(0, options)
        for j in range(options.iterations):
            self.iteration(j, options)
        if getattr(options, "polish", 0):
            from polish import optimize

            for t in reversed(range(self.D)):
                optimize(self, options, sample_triples, t)
        retained = [{}] + [p.export() for p in self.edges[1:]]
        proofs = [
            ([int(v * S) for v in self.dual[t]], triples.export())
            for t, triples in enumerate(self.triples)
        ]
        return (
            self.k,
            self.D,
            self.budgets,
            self.exp,
            retained,
            proofs,
            self.siblings.export() + self.joint.export(),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    arguments(parser)
    parser.add_argument("--seed", type=Path, help="optional previous price list of the same shape")
    parser.add_argument("--depth", type=int, default=3, help="binary levels, ignored for a seed")
    parser.add_argument("--iterations", type=int, default=80)
    parser.add_argument(
        "--polish",
        type=int,
        default=0,
        help="additional independent passes per layer at fixed shared prices",
    )
    parser.add_argument("--inner", type=int, default=110)
    parser.add_argument("--warmup", type=int, default=15, help="delay before sampling new cuts")
    parser.add_argument("--exponents", help="comma-separated rank-one exponents, e.g. 1,3,5")
    parser.add_argument("--basic", action="store_true", help="do not generate new multi-word cuts")
    parser.add_argument("--samples", type=int, default=60000, help="candidate tuples per layer pair")
    args = parser.parse_args()
    block, rule, three, rates = profile(args)
    require(not args.output.exists(), "choose a fresh destination")
    require(
        0 < args.rank <= 128
        and 0 < args.inner
        and 0 <= args.samples <= 2000000
        and args.rounds > 0
        and 0 <= args.warmup
        and 0 <= args.iterations <= 500
        and 0 <= args.polish <= 500
        and (args.iterations > 0 or (args.seed and args.polish > 0))
        and args.pad >= 0,
        "options",
    )
    seed = read(args.seed, block) if args.seed else None
    with TemporaryDirectory(prefix="c90-fit-") as folder:
        tmp = Path(folder)
        tables = evaluate_extended(tmp, args.cutoff, False, block, rates)
        model = Model(block, tables, rule, seed, args, tmp)
        cert = model.solve(args)
        x = model.x
        del seed, model
        improve(tmp, tables, cert, block, rule, three, args, seed=x)
        submit(tmp, tables, cert, block, rule, three, args)


if __name__ == "__main__":
    main()
