"""Diagnose a rejected signed form. No floating-point test certifies PSD.

Example: python3 -B search/diagnose.py --seed trials/test.gz --level 2
         --ray-out trials/direction.txt --diagonal-ppm 0,1500,0
         --output trials/changed.gz
The original trial stays untouched. Use the same profile on a full replay.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
from contextlib import redirect_stdout
from io import StringIO

PROOFS = Path(__file__).resolve().parents[1] / "proofs"
sys.path.insert(0, str(PROOFS))
from baseline import require, S, fmt, HERE
from haar import forms, options, profile, read
from extended import evaluate_extended


def rayscore(matrix, ray):
    """Return exact x'Ax and x'diag(A)x in a common integer scale.
    The rank-one term is excluded from the reference diagonal only.
    """
    with matrix.open(encoding="ascii") as fp:
        n, m, r = map(int, fp.readline().split())
        d = list(map(int, fp.readline().split()))
        w = list(map(int, fp.readline().split()))
        require(len(ray) == len(d) == len(w) == n and 0 <= r <= 16, "form data")
        require(any(ray) and all(type(x) is int for x in ray), "nonzero integer direction")
        base = sum(a * x * x for a, x in zip(d, ray))
        dot = sum(u * x for u, x in zip(w, ray))
        score = base
        for _ in range(m):
            i, j, h = map(int, fp.readline().split())
            require(0 <= i < j < n, "pair")
            score += 2 * h * ray[i] * ray[j]
        require(not fp.read().strip() and base > 0, "matrix length or diagonal")
    den = S << r
    return score * den + dot * dot, base * den


def add_margin(tmp, cert, ppm):
    """Increase just the ordinary diagonals, with integer ceilings."""
    require(
        len(ppm) == cert[1] and all(type(p) is int and 0 <= p <= 10**6 for p in ppm),
        "supply one nonnegative ppm amount up to a million per level",
    )
    total = 0
    for t, (values, _) in enumerate(cert[5]):
        with (tmp / f"digit{t + 1}.txt").open(encoding="ascii") as fp:
            n, _, _ = map(int, fp.readline().split())
            d = list(map(int, fp.readline().split()))
        require(n == len(d) <= len(values) and min(d) > 0, "diagonal dimension")
        for i, diagonal in enumerate(d):
            change = -(-ppm[t] * diagonal // 10**6)
            values[i] += change
            total += change << t
    return total


def propose(matrix):
    from reprice import trial_matrix, np, LinearOperator, eigsh

    with matrix.open(encoding="ascii") as fp:
        n = int(fp.readline().split()[0])
    A, u, tau = trial_matrix(matrix, [0] * n)
    z = 1 / np.sqrt(A.diagonal())
    w = u * z

    def mv(x):
        return z * (A @ (z * x)) + tau * w * np.dot(w, x)

    obj = LinearOperator((n, n), matvec=mv, dtype=float)
    vals, vec = eigsh(
        obj,
        1,
        which="SA",
        tol=1.0e-7,
        ncv=min(90, n),
        maxiter=800,
        v0=np.random.default_rng(51).standard_normal(n),
    )
    require(np.isfinite(vals[0]) and np.all(np.isfinite(vec)), "nonfinite trial vector")
    v = vec[:, 0] * z
    return [int(round(x)) for x in v * (10**7 / np.max(abs(v)))]


def main():
    parser = ArgumentParser(description=__doc__)
    options(parser, search=True)
    parser.add_argument("--seed", type=Path, required=True)
    parser.add_argument("--level", type=int)
    parser.add_argument("--rank-last", type=int, help="finite-horizon rank check instead of main proof")
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--ray-in", type=Path)
    parser.add_argument("--ray-out", type=Path)
    parser.add_argument("--diagonal-ppm", help="comma-separated increases per million, in digit order")
    parser.add_argument("--output", type=Path)
    a = parser.parse_args()
    require(a.level or a.diagonal_ppm, "choose a direction test or an adjustment")
    require(bool(a.diagonal_ppm) == bool(a.output), "an adjustment needs a new output path")
    require(not (a.ray_in or a.ray_out) or a.level, "a ray needs a level")
    for p in (a.output, a.ray_out):
        if p:
            require(not p.exists(), "choose fresh outputs")
    if a.rank_last:
        from rank import PROFILES, table

        old, default = PROFILES.get(a.rank_last, (43, "allocated"))
        a.old_prime = a.old_prime or old
        a.transport = a.transport or default
        a.cutoff = 10001
        a.rates = a.rates or HERE / f"rank{a.rank_last}.txt"
    block, rule, three, rates = profile(a)
    cert = read(a.seed, block)
    require(cert[0] == a.cutoff and (a.level is None or 1 <= a.level <= cert[1]), "threshold or level")
    with TemporaryDirectory(prefix="c90-examine-") as folder:
        tmp = Path(folder)
        tables = (
            table(tmp, a.alternate, a.rank_last, block, rates)
            if a.rank_last
            else evaluate_extended(tmp, a.cutoff, a.alternate, block, rates)
        )

        def value():
            with redirect_stdout(StringIO()):
                score, gap = forms(
                    tmp,
                    tables,
                    cert,
                    compatible=a.alternate,
                    block=block,
                    transport=rule,
                    with_three=three,
                )
            return score - gap

        before = value()
        print("Unverified separation before diagonal change", fmt(before, False), flush=True)
        if a.level:
            matrix = tmp / f"digit{a.level}.txt"
            ray = (
                list(map(int, a.ray_in.read_text(encoding="ascii").split()))
                if a.ray_in
                else propose(matrix)
            )
            v, d = rayscore(matrix, ray)
            print("Integer form value after clearing denominators", v)
            print("Relative to the diagonal", F(v, d))
            if v < 0:
                print("The submitted rounded form has a strictly negative direction.")
            else:
                print(
                    "This one direction does not disprove positivity. The full pivot test is still required."
                )
            if a.ray_out:
                a.ray_out.parent.mkdir(exist_ok=True, parents=True)
                with a.ray_out.open("x", encoding="ascii") as fp:
                    print(*ray, file=fp)
        if a.output:
            from reprice import write

            extra = add_margin(tmp, cert, list(map(int, a.diagonal_ppm.split(","))))
            print("Added fee upper", fmt(F(extra, S)))
            after = value()
            print("New unverified separation including recomputed reserve", fmt(after, False))
            a.output.parent.mkdir(parents=True, exist_ok=True)
            require(not a.output.exists(), "output already present")
            write(a.output, cert)
            print("Proposed certificate", a.output, "requires both integer replays.")


if __name__ == "__main__":
    main()
