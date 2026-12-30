"""Exercise the optional solver, including its three compiled gradients."""

from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from fit_prices import native, EdgeList, Siblings, Model
from reprice import S, read, write, retarget, require, np, improve
from initial import Initial
from baseline import F
from haar import forms


def numerical_gradient(func, z, rng):
    val, g = func(z)
    require(np.isfinite(val) and np.all(np.isfinite(g)), "objective")
    for _ in range(12):
        delta = rng.normal(size=z.shape)
        h = 1e-6
        slope = (func(z + h * delta)[0] - func(z - h * delta)[0]) / (2 * h)
        require(abs((delta * g).sum() - slope) < 1.0e-7, "finite difference")


def kernels(tmp):
    lib = native(tmp)
    rng = np.random.default_rng(114)
    n = 8
    edges = EdgeList(
        {(0, 1): S // 5, (2, 3): S // 7, (2, 4): S // 9},
        {(0, 1): S // 11, (2, 3): S // 12},
        2,
        n,
        lib,
    )
    x = rng.standard_normal((3, n, 4)) * 0.4

    def edge(z):
        g = np.zeros_like(z)
        obj = edges.penalty(z, g, 0.3)
        return obj, g

    numerical_gradient(edge, x, rng)
    cuts = Siblings([(0, 1, 1, -1, S // 7), (1, 5, 2, 1, S // 8), (3, 7, 2, -1, S // 20)], lib)
    cuts.rebuild(np.full((3, n), 0.5))

    def sibling(z):
        g = np.zeros_like(z)
        obj = cuts.value(z, g, cuts.factor * 0.4)
        return obj, g * np.array([2.0, 4.0, 8.0])[:, None, None]

    numerical_gradient(sibling, x, rng)
    from word_prices import WordCuts

    rows = [
        (0, 2, 3, 2, 1, -1, S // 8),
        (0, 2, 4, 5, 0, 2, 235, S // 200),
        (1, 3, 4, 5, 0, 1, 89, S // 120),
    ]
    extra = WordCuts(rows, lib)
    extra.rebuild(np.full((3, n), 0.5))

    def joint(z):
        g = np.zeros_like(z)
        obj = extra.value(z, g, extra.factor * 0.4)
        return obj, g * np.array([2.0, 4.0, 8.0])[:, None, None]

    numerical_gradient(joint, x, rng)
    from refine_diagonal import unit_loss, candidate
    from scipy.sparse import csr_matrix

    H = rng.normal(size=(n, n)) * 1.0e-4
    H = csr_matrix(H + H.T)
    q = rng.normal(size=n) * 0.004

    def chart(z):
        return unit_loss(z, q, lambda y: H @ y + q[:, None] * (q @ y))

    numerical_gradient(chart, rng.normal(size=(n, 5)).ravel(), rng)
    paid, _ = candidate(H, q, 1.0, np.full(n, 0.002), rng.normal(size=(n, 4)), rng, 60, repairs=3)
    require(len(paid) == n and min(paid) > 0 and np.all(np.isfinite(paid)), "sphere diagonal")
    print("Four gradient checks passed with 12 directions each.")


def experiment(tmp):
    block = Initial(37)
    block.odd = (3, 5)
    block.primes = (2, 3, 5)
    block.size = 4
    block.full = 3
    unit = 10**11
    slope = unit * 8 // 10
    # Synthetic root table proportional to the first moments. The test
    # is only about solver state, and makes no covering claim.
    values = [unit // 12] + [unit * (72 + 15 * i) // 100 for i in range(1, 29)]
    top = []
    bot = []
    for m in block.moments():
        v = [int(x * m) for x in values]
        h = [int((x + 1) * slope * m) - a for x, a in enumerate(v)]
        top.append(v + h)
        bot.append(v)
    data = block.tables(10001, ([10, unit, slope, 28, 0], top), ([10, unit, slope, 28, 1], bot), F(0))
    args = SimpleNamespace(
        depth=3,
        samples=10000,
        cutoff=10001,
        iterations=11,
        polish=3,
        inner=8,
        rank=4,
        random_seed=1744,
        warmup=0,
        rounds=2,
        pad=1.0e-10,
    )
    solver = Model(block, data, None, None, args, tmp)
    cert = solver.solve(args)
    path = tmp / "test.txt.gz"
    write(path, cert)
    cert2 = read(path, block)
    require(cert2 == cert, "round trip")
    cert3 = retarget(cert2, block, data, 10001, None)
    require(cert3 == cert, "unchanged caps")
    improve(tmp, data, cert3, block, None, False, args, seed=solver.x)
    credit, gap = forms(tmp, data, cert3, block=block)
    require(isinstance(credit, F) and isinstance(gap, F), "exact test")
    print("Solver, price format, retargeting and fixed-point export passed.")


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        k = Path(folder)
        kernels(k)
        experiment(k)
    print("PASS exploratory search routines")
