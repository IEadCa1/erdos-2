"""Two simultaneous quadratic inequalities on the four residues.
All multipliers are untrusted nonnegative integers. Only the replay is needed.
"""

from collections import Counter
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
import argparse
import gzip
import subprocess

from baseline import HERE, N, S, T, F, Path, build, evaluate, fmt, require, law
from contrast import refine
from triangles import graph

SIZE = 6 * N


def read_certificate(path):
    with gzip.open(path, "rt", encoding="ascii") as f:

        def line(k=None):
            a = list(map(int, f.readline().split()))
            require(k is None or len(a) == k, "certificate shape")
            return a

        def vector(k):
            a = line(k)
            require(all(0 <= x < S for x in a), "multiplier domain")
            return a

        k, r, r2, nb, nt, links = line(6)
        require(
            10001 <= k <= 13000
            and 0 <= r <= 16
            and 0 <= r2 <= 16
            and 0 <= nb <= 2000000
            and 0 <= nt <= 2000000
            and 0 <= links <= 20000,
            "header",
        )
        budget = vector(3 * N)
        d, e = vector(SIZE), vector(SIZE)
        first, second = vector(links), vector(links)
        retain = {}
        for _ in range(nb):
            i, j, h = line(3)
            require(0 <= i < j < SIZE and (i, j) not in retain and 0 < h < S, "bad retained price")
            retain[i, j] = h
        cuts = []
        for _ in range(nt):
            i, j, l, a, b, h = line(6)
            require(0 <= i < j < l < SIZE and abs(a) == abs(b) == 1 and 0 < h < S, "bad signed triple")
            cuts.append((i, j, l, a, b, h))
        require(not f.read().strip(), "trailing certificate data")
    return k, r, r2, budget, d, e, first, second, retain, cuts


def add_links(mat, diag, comparisons, multipliers):
    # Round the added rank-one matrix downward in quadratic form order.
    # A one-unit diagonal reduction on each side absorbs the cross rounding.
    fee = 0
    require(len(comparisons) == len(multipliers), "link count")
    for (i, j, u), h in zip(comparisons, multipliers):
        if h:
            diag[i] += (h * u * u) // (T * T) - 1
            diag[j] += h - 1
            mat[i, j] -= h * u // T
            fee += h * (T - u) ** 2
    return F(fee, S * T * T)


def write(path, matrix, diag, z, r):
    nonzero = [(i, j, x) for (i, j), x in matrix.items() if x]
    require(len(z) == len(diag) == SIZE and all(0 < v < 1 << 49 for v in diag), "diagonal range")
    with path.open("w", encoding="ascii") as out:
        print(SIZE, len(nonzero), r, file=out)
        print(*diag, file=out)
        print(*z, file=out)
        for i, j, x in nonzero:
            require(0 <= i < j < SIZE and abs(x) < 1 << 49, "coefficient range")
            print(i, j, x, file=out)


def rebudget(k, tables, q, b, old_edges, retain, debt):
    """Cover an old-vertex shortfall with unused reserve, at its full cost."""
    ceiling = int(F(int((1 - tables[0][1] / law(k)[0][-1]) * 10000), 10000) * S)
    new = [min(ceiling, x + (h * S + y - 1) // y) if y else x for x, y, h in zip(b, q, debt)]
    residual = sum(max(0, h - (y * n // S - y * x // S)) for h, y, x, n in zip(debt, q, b, new))
    reduced, raw, *_ = graph(k, tables, new)
    # Changing b only affects old-old capacities. When a price falls below
    # the one used in the form, pay the entire lost coincidence coefficient.
    residual += 4 * sum(
        max(0, w - reduced.get((i, j), 0)) for (i, j), w in old_edges.items() if j < 3 * N
    )
    residual += sum(max(0, 8 * w - raw.get((i, j), 0)) for (i, j), w in retain.items() if j < 3 * N)
    return min(sum(debt), residual)


def matrices(tmp, tables, cert):
    k, r, r2, budget, d, e, first, second, retain, cuts = cert
    data = graph(k, tables, budget)
    data = refine(k, tables, data)
    a, raw, later, u, ls, cap, q, b, gap = data
    direct = a.copy()
    # The full coincidence probability is (a_i a_j + z_i z_j + v_i.v_j)/4.
    # An undivided four-residue price therefore contributes 1/8 per position.
    for (i, j), h in retain.items():
        require(8 * h <= (raw if j < 3 * N else later).get((i, j), 0), "four-residue overdraw")
        a[i, j] += h
    slack = [x * y // S for x, y in zip(q, b)]
    for (i, j), h in a.items():
        if i < 3 * N:
            slack[i] -= 2 * h
        if j < 3 * N:
            slack[j] -= 2 * h
    debt = [max(0, -v - d[i] - 2 * e[i]) for i, v in enumerate(slack)]
    loss = rebudget(k, tables, q, b, direct, retain, debt)
    constant = 2 * sum(a.values())
    score = F(constant - sum(d) - 2 * sum(e) - loss, S)
    print("Four-residue edges", len(retain), "cost before diagonal payments", fmt(F(constant, S), False))
    print("Mass shortfall upper", fmt(F(loss, S)), "branch imbalance upper", fmt(cap))
    # For x,y,z in [-1,1], 1+xy+xz+yz >= 0 even for absent labels.
    # Subtract a nonnegative multiple, with the signs in the certificate.
    cut_fee = 0
    for i, j, l, x, y, h in cuts:
        a[i, j] -= h * x
        a[i, l] -= h * y
        a[j, l] -= h * x * y
        cut_fee += 2 * h
    score -= F(cut_fee, S)
    mat = Counter(retain)
    d0, e0 = d.copy(), e.copy()
    fee = add_links(a, d0, ls, first) + 2 * add_links(mat, e0, ls, second)
    score -= fee
    score -= cap**2 * (F(1, 1 << r) + F(2, 1 << r2))
    print("Signed triples", len(cuts), "price upper", fmt(F(cut_fee, S)))
    print("Link fees upper", fmt(fee), "diagonal cost upper", fmt(F(sum(d) + 2 * sum(e), S)))
    v = [x if i // N not in (0, 3) else 0 for i, x in enumerate(u)]
    for label, data in (("first", (a, d0, u, r)), ("second", (mat, e0, v, r2))):
        write(tmp / (label + ".txt"), *data)
    return score, gap


def run_matrices(tmp, checker):
    def test(label):
        data = subprocess.check_output([str(checker), str(tmp / (label + ".txt"))], cwd=tmp, text=True)
        require("positive integer lower pivots " + str(SIZE) in data, "matrix test")
        return label + " " + data.strip()

    with ThreadPoolExecutor(2) as pool:
        for line in pool.map(test, ["first", "second"]):
            print(line, flush=True)


def verify(tmp, tables, cert, checker):
    score, gap = matrices(tmp, tables, cert)
    run_matrices(tmp, checker)
    print("Deduction lower", fmt(score, False))
    print("Upper endpoint", fmt(1 + gap - score))
    print("Separation lower", fmt(score - gap, False))
    require(score > gap, "no separation")
    print("PASS under the analytic reduction, C90 <=", cert[0] - 1)
    return score, gap


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dense", action="store_true")
    parser.add_argument("--cutoff", type=int, default=12780)
    args = parser.parse_args()
    k = args.cutoff
    with TemporaryDirectory(prefix="c90-coupled-") as directory:
        tmp = Path(directory)
        cert = read_certificate(HERE / f"coupled{k}.txt.gz")
        require(k == cert[0], "cutoff mismatch")
        checker = build(tmp, "check", "psd.cpp" if args.dense else "sparse.cpp")
        tables = evaluate(tmp, k, HERE / f"schedule{k}.txt")
        verify(tmp, tables, cert, checker)
