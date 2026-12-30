"""Search for ternary prices with simultaneous inheritance on the support lattice.

Run --demo before the large search. The integer comparison rebuilds the
support probabilities and the matrix from the exported request list.
"""

import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

import fit_colors as fc
import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix

sys.path.insert(0, str(fc.PROOFS))
from baseline import S
from initial import Initial
from prefix import SupportTree

GRID = 1000


def coefficients(k=12465):
    block = Initial(43)
    W = block.law(k)[0][::2][::-1]
    tree = SupportTree(block, 1)
    tree.check(block)
    out = []
    for t in range(1, block.size, 2):
        out.append(float(W[t] - sum(a * (W[u] - W[t]) for u, _, a in tree.out(t))))
    return np.array(out)


def sparse(values, i, j, rows, cols):
    return coo_matrix((values, (i, j)), shape=(rows, cols)).tocsr()


def links(labels, capacities):
    """Constrain just the three largest fractions into a later mask."""
    pos = {t: i for i, (g, t) in enumerate(labels) if g == 1}
    targets = []
    sources = []
    num = []
    for t, i in pos.items():
        parents = []
        for b, p in enumerate(fc.PRIMES):
            j = pos.get(t ^ (1 << b))
            if t & (1 << b) and j is not None:
                parents.append((j, capacities[j] / ((p - 1) * capacities[i])))
        limit = max(1.0, sum(sorted((v for j, v in parents), reverse=True)[:3]))
        for j, x in parents:
            r = int((GRID - 0.1) * x / limit)
            if r > 0:
                targets.append(i)
                sources.append(j)
                num.append(r)
    if not num:
        raise ValueError("choose a vertex list with at least one inheritance link")
    return np.array(targets), np.array(sources), np.array(num)


class Rules:
    """Sparse inequalities of INHERITANCE.md (7) and their transposes."""

    def __init__(self, g, unweighted, base):
        self.n = n = len(g.c)
        self.child, self.parent, self.r = links(g.labels, unweighted)
        i, j = self.child, self.parent
        a = self.r / GRID
        t = np.arange(len(a))
        self.H = sparse(np.r_[np.ones(len(a)), -a], np.r_[t, t], np.r_[i, j], len(a), n)
        self.square = self.H.power(2)
        self.A = sparse(np.r_[1 - a, -a * (2 - a)], np.r_[t, t], np.r_[i, j], len(a), n)
        self.constant = (1 - a) ** 2
        w = (self.square.T @ np.ones(len(a)) + 0.1) / base
        self.scale = 1 / (w[i] + (a * a) * w[j])
        self.dual = np.zeros(len(a))
        self.bonds = {}
        self.nanchor = sum(group == 0 for group, _ in g.labels)

    def update(self, edges, x, t, base, samples, rng):
        i, j, k = edges.T
        pair = k < 0
        ix = np.arange(len(i))
        rows = np.r_[ix[pair], ix[pair], ix[~pair]]
        cols = np.r_[i[pair], j[pair], k[~pair]]
        self.adjust = sparse(np.full(len(rows), 0.5), rows, cols, len(i), self.n)
        keep = {key: v for key, v in self.bonds.items() if v > 2e-14}
        w = base**0.52
        prob = w[self.child]
        # The second pass always tests a partner of type zero.
        for end in (self.n, self.nanchor):
            selection = rng.choice(len(prob), samples, p=prob / prob.sum())
            partner = rng.choice(end, samples, p=w[:end] / w[:end].sum())
            left, right = self.child[selection], self.parent[selection]
            a = self.r[selection] / GRID
            diff = x[left] - a[:, None] * x[right]
            price = (
                1
                - t[left]
                - a * (1 - t[right])
                + 2 * np.einsum("ij,ij->i", diff, x[partner])
            )
            score = price * np.minimum(w[left], w[partner])
            for entry in np.argsort(score)[:18000]:
                if price[entry] < -0.0005 and partner[entry] not in (
                    left[entry],
                    right[entry],
                ):
                    keep.setdefault((int(selection[entry]), int(partner[entry])), 0.0)
        if not keep:
            keep[0, 0] = 0.0
        self.ids, self.partner = np.array(list(keep)).T
        self.transfer = np.array(list(keep.values()))
        m = len(keep)
        self.src = self.H[self.ids]
        self.neighbor = sparse(np.ones(m), np.arange(m), self.partner, m, self.n)
        self.weights = self.src.power(2) + self.neighbor
        count = self.weights.T @ np.ones(m)
        self.speed = 1.05 / (self.weights @ ((count + 10) / base))
        self.offset = 1 - self.r[self.ids] / GRID
        print("Links", len(self.child), "residual pairs", m, flush=True)

    def scaling(self, step):
        self.delta = self.scale * min(2.0, 0.6 + step / 13)
        return self.square.T @ self.delta + self.weights.T @ self.speed

    def evaluate(self, x, t, half_gradient, gradient):
        d = self.H @ x
        penalty = np.einsum("ij,ij->i", d, d) - self.constant + self.A @ t
        z = self.proposed = np.maximum(0, self.dual + self.delta * penalty)
        value = 0.5 * np.sum((z - self.dual) * (z + self.dual) / self.delta)
        half_gradient += self.H.T @ (z[:, None] * d)
        gradient += self.A.T @ z
        u = self.src @ x
        v = self.neighbor @ x
        residual = self.offset - self.src @ t + 2 * np.einsum("ij,ij->i", u, v)
        f = self.pending = np.maximum(0, self.transfer - self.speed * residual)
        value += 0.5 * np.sum((f - self.transfer) * (f + self.transfer) / self.speed)
        half_gradient -= self.src.T @ (f[:, None] * v) + self.neighbor.T @ (
            f[:, None] * u
        )
        gradient += self.src.T @ f
        return value

    def commit(self):
        self.dual = self.proposed.copy()
        self.transfer = self.pending.copy()
        self.bonds = dict(zip(zip(self.ids, self.partner), self.transfer))

    def fees(self):
        return np.sum(self.dual * self.constant) + np.sum(self.transfer * self.offset)

    def debit(self, mu):
        return self.adjust.T @ mu + self.A.T @ self.dual + self.src.T @ self.transfer

    def extra_matrix(self):
        h = self.H.T @ self.H.multiply(self.dual[:, None])
        t = self.src.T @ self.neighbor.multiply(self.transfer[:, None])
        return h - t - t.T

    def counts(self):
        self.f = GRID**2 * np.ceil(self.dual * S / GRID**2).astype(np.int64)
        self.b = GRID * np.floor(self.transfer * S / GRID).astype(np.int64)
        if (
            min(self.f.min(), self.b.min()) < 0
            or max(self.f.max(), self.b.max()) >= 1 << 49
        ):
            raise ValueError("auxiliary price outside the integer range")
        return len(self.f), np.count_nonzero(self.b)

    def export(self, emit):
        for row in zip(self.child, self.parent, self.r, self.f):
            emit(*row)
        for k in np.flatnonzero(self.b):
            emit(self.ids[k], self.partner[k], self.b[k])


def solve(args, kernel, g, rules, state, tau):
    rng = np.random.default_rng(args.seed)
    n = len(g.c)
    rank = args.rank
    w, d, seed, old_indices, old_mu = state
    x = 0.98 * seed.copy()
    t = np.zeros(n)
    base = np.maximum(2e-11, g.incident(g.cap)) + tau * g.c**2
    active = dict(zip(map(tuple, old_indices), old_mu))
    count = min(args.steps, 25)
    average = None
    for step in range(args.steps):
        if step == 0 or (
            step % 5 == 0 and step < args.steps - max(count, 26) and step < 51
        ):
            cuts = fc.inequalities(x, active, base, rng, args.samples)
            rules.update(cuts[0], x, t, base, args.partners, rng)
        indices, mu, _, sq, rate, delta = cuts
        speed = 0.12 if args.steps - step <= 15 else min(0.22, 0.055 * 1.14**step)
        move = delta * min(0.55, 0.28 + step / 30)
        penalty = 1.7 * base
        scale = 1 / np.sqrt(
            (1 + speed) * base + penalty + sq.T @ (move * rate**2) + rules.scaling(step)
        )
        cost = fc.objective(
            kernel, g, d, w, cuts, penalty, speed, move, rank, scale, rules, tau
        )
        if args.demo and step == 0:
            fc.check_gradient(cost, rng, n, rank, scale)
        y0 = np.r_[(x / scale[:, None]).ravel(), t / scale]
        bounds = [(None, None)] * (n * rank) + list(zip(np.zeros(n), 1 / scale))
        outcome = minimize(
            lambda y, cost=cost: cost(y)[:2],
            y0,
            method="L-BFGS-B",
            jac=True,
            bounds=bounds,
            options={
                "maxiter": args.iterations,
                "ftol": 1e-13,
                "gtol": 2e-8,
                "maxcor": 8,
            },
        )
        if not np.isfinite(outcome.fun):
            raise ArithmeticError("non-finite relaxation")
        x = outcome.x[: n * rank].reshape(n, rank) * scale[:, None]
        t = outcome.x[n * rank :] * scale
        _, _, (d, w, v) = cost(outcome.x)
        rules.commit()
        mu[:] = v
        active = dict(zip(map(tuple, indices), mu))
        excess = np.maximum(0, g.incident(w) - d - g.debit - rules.debit(mu))
        current = w.sum() - d.sum() - mu.sum() - rules.fees() - g.fee - excess.sum()
        print("link iteration", step + 1, "unrepaired", f"{current:.10f}", flush=True)
        if step >= args.steps - count:
            terms = (w, d, mu, rules.dual, rules.transfer)
            if average is None:
                average = [np.zeros_like(q) for q in terms]
            for z, v in zip(average, terms):
                z += v / count
    w, d, mu, rules.dual, rules.transfer = average
    return w, d, x, indices, mu


def prepare(args):
    if args.demo:
        raw = fc.example()
        factors = np.ones(4096)
        total = raw.c.sum() * 0.95
    else:
        upper, approx, rates, _ = fc.capacities(args.input)
        proposed = upper.copy()
        if args.approximate:
            proposed[1] = approx
        raw = fc.graph(upper, proposed, rates, args.level, args.cutoff, args.template)
        factors = coefficients(args.threshold)
        total = 3 * args.level
    # The effective edge cap is unchanged: the later vertex size is
    # multiplied by k_T, and its eligible rate is divided by k_T.
    c = raw.c * np.array([factors[t] if a == 1 else 1.0 for a, t in raw.labels])
    debit = c * np.array(
        [args.vacancy + (args.anchor if a == 0 else 0.0) for a, _ in raw.labels]
    )
    fee = args.vacancy * (c.sum() - total)
    g = fc.Profile(raw.labels, c, fee, debit, raw.i, raw.j, raw.cap)
    base = np.maximum(2e-11, g.incident(g.cap)) + args.tau * g.c**2
    rules = Rules(g, raw.c, base)
    return raw, g, rules


def check(path):
    from contextlib import redirect_stdout
    from io import StringIO
    from subprocess import check_output

    from haar import build_checker
    from inheritance import read
    from palette import save_form

    block = Initial(43, fc.PROOFS / "support43.txt")
    import gzip

    with gzip.open(path, "rt", encoding="ascii") as stream:
        n = int(stream.readline().split()[1])
        upper = {}
        for _ in range(n):
            a, t, c, _ = map(int, stream.readline().split())
            upper[a, t] = F(c, S)
    # The fixture has small capacities. Supply its own mass parameters.
    import inheritance

    saved = inheritance.FLOOR
    try:
        inheritance.FLOOR = sum(upper.values()) / 4
        with redirect_stdout(StringIO()):
            _, cap, d, m = read(path, block, [80] * 4096, [F(1)] * 4096, upper, F(1))
    finally:
        inheritance.FLOOR = saved
    with TemporaryDirectory(prefix="check-inherited-example-") as folder:
        tmp = Path(folder)
        for dense in (False, True):
            file = tmp / "shape.txt"
            save_form(file, cap, d, m, dense)
            prog = build_checker(tmp, block, dense, True)
            out = check_output([str(prog), str(file)], text=True)
            if f"positive integer lower pivots {n}," not in out:
                raise ArithmeticError("test matrix failed")
    print("PASS inherited trial gradients, round trip and both integer pivot tests")


def main():
    p = ArgumentParser(description=__doc__)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--input", type=Path)
    src.add_argument("--demo", action="store_true")
    p.add_argument("--template", type=Path)
    p.add_argument("--approximate", action="store_true")
    p.add_argument("--cutoff", type=float, default=8e-9)
    p.add_argument("--seed", type=int, default=3)
    p.add_argument("--rank", type=int, default=44)
    p.add_argument("--warm-steps", type=int, default=72)
    p.add_argument("--base-steps", type=int, default=76)
    p.add_argument("--steps", type=int, default=90)
    p.add_argument("--iterations", type=int, default=85)
    p.add_argument("--samples", type=int, default=130000)
    p.add_argument("--partners", type=int, default=220000)
    p.add_argument("--rounds", type=int, default=4)
    p.add_argument("--polish-steps", type=int, default=90)
    p.add_argument("--threshold", type=int, choices=(12465, 10001), default=12465)
    p.add_argument("--level", type=float, default=0.2186)
    p.add_argument("--vacancy", type=float, default=0.0025)
    p.add_argument("--anchor", type=float, default=0.1)
    p.add_argument("--tau", type=float, default=0.125)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    if not args.demo and not args.output:
        p.error("provide a fresh output name")
    if args.output and (
        args.output.exists() or not args.output.name.endswith(".txt.gz")
    ):
        p.error("select a fresh path ending in .txt.gz")
    if args.demo:
        args.warm_steps, args.base_steps, args.steps, args.iterations = 3, 4, 7, 40
        args.rank, args.rounds, args.samples, args.partners = 6, 3, 500, 900
    if (
        min(
            args.warm_steps,
            args.base_steps,
            args.steps,
            args.iterations,
            args.samples,
            args.partners,
            args.polish_steps,
            args.cutoff,
            args.tau,
            args.vacancy,
        )
        <= 0
        or args.rounds < 0
        or not 1 <= args.rank <= 256
    ):
        p.error("invalid dimensions or solver parameter")
    with TemporaryDirectory(prefix="fit-links-") as folder:
        tmp = Path(folder)
        raw, g, rules = prepare(args)
        kernel = fc.load_kernel(tmp)
        state = fc.iterate(raw, kernel, args, args.warm_steps, min(16, args.rank), True)
        state = fc.iterate(raw, kernel, args, args.base_steps, args.rank, False, state)
        state = solve(args, kernel, g, rules, state, args.tau)
        diag = fc.polish(g, state, args, rules, args.tau)
        output = args.output or tmp / "example.txt.gz"
        fc.save(output, g, state, diag, rules)
        if args.demo:
            check(output)


if __name__ == "__main__":
    main()
