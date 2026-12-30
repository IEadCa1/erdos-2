"""A bound on the cost of adding one modulus and a longer prime range.

This file checks the supplementary price alone. For the entire derivation
use advance.py, which recomputes the original matrix estimates as well.
"""

from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, F, c, require, schedule, fmt, build, elementary_checks
from initial import Initial
from mixed_axes import coefficients
from prefix import SupportTree


K = 12465
STANDARD_RATES = HERE / "schedule12465.txt"
CAP = F(1, 6000)


def check_coefficients(block, height=False, cutoff=K):
    """Dominate changes in every ordered price by its unweighted value."""
    require(
        block.last == (31 if height else 43) and block.odd[:3] == (3, 5, 7),
        "initial primes",
    )
    W = block.law(10001 if height else cutoff)[0][::2][::-1]
    # The coefficients K_J are independent of the shallow caps. Only
    # K_J is read here. Both one-sided arrays for assignments are unused.
    weights, _ = coefficients(block, W, [F(0)] * block.size, False)
    old = list(weights)
    for idx, bit, coeff in ((2, 2, F(3, 8)), (3, 4, F(5, 16))):
        tree = SupportTree(block, idx)
        tree.check(block)
        for t in range(0, block.size, bit * 2):
            d = sum((a * (W[u | bit] - W[t | bit]) for u, mark, a in tree.out(t)), F(0))
            require(d >= 0, "nonnegative extra cost")
            weights[t] += coeff * d
    require(
        all(0 < x <= z <= y <= 1 for x, z, y in zip(old, weights, W)),
        "upper coefficient",
    )
    print(
        "Checked support coefficients",
        len(weights),
        "maximum",
        fmt(max(weights)),
        flush=True,
    )


def history_law(ops):
    """Exact law through 101 on 121|n, restricted to tau(n)<=54."""
    block = defaultdict(F)

    def gen(i, h, D, w):
        if i == len(ops):
            block[h, len(D)] += w
            return
        q, u = ops[i]
        gen(i + 1, h, D, w * (1 - u / q))
        f = 2
        power = q
        mass = w * u * (q - 1) / (q * q)
        current = D
        while f * h <= 54:
            current = current + [z * power for z in D if z * power <= 120]
            gen(i + 1, h * f, current, mass)
            f += 1
            power *= q
            mass /= q

    # The multiplier of 11 is d when its exponent is d-1.
    for d in range(3, 55):
        gen(0, d, [1, 11], F(10, 11**d))
    omitted = F(1, 121) - sum(block.values())
    require(0 <= omitted < 1 and min(block.values()) > 0, "history truncation")
    return block, omitted


def marginal(table, block, rows):
    ops = [(q, F(1)) for q in block.primes if q != 11] + [
        (q, F(d, d - a)) for q, a, d in rows if 43 < q < 103
    ]
    p, a, d = next(row for row in rows if row[0] == 103)
    require(len(ops) == 25 and all(1 <= u < q for q, u in ops), "early law")
    require(
        12463 == 11**2 * p and (K - 1) // p == 121 and (K - 1) // (p * p) == 1,
        "the unique new column",
    )
    delta = F(a, d)
    cc = 1 / (1 - delta)
    history, omitted = history_law(ops)
    val = omitted * cc / p
    hlim, *grid = table
    require(
        0 < hlim < 256
        and len(grid) == 108
        and all(0 <= x <= hlim * i for i, x in enumerate(grid, 1)),
        "scalar envelope",
    )
    for (h, k), mass in history.items():
        # k counts divisors <=120. At the original cutoff also remove
        # 121 in the first power and the unit divisor in the second.
        base = F(h, p - 1) - F(k + 1, p) - F(1, p * p)
        require(base >= 0, "baseline")
        B = grid[2 * h - 1] * F(p - 1, p * p) + hlim * h * F(
            3 * (p - 1) + 1, (p - 1) * p * p
        )

        def charge(x):
            return max(B / (1 - min(x, delta)), cc * (x + B - delta))

        change = charge(base + F(1, p)) - charge(base)
        require(0 <= change <= cc / p, "one-step bound")
        val += mass * change
    print("Small history classes", len(history), "remaining mass upper", fmt(omitted))
    print("Modulus 12463 contribution upper", fmt(val))
    return val


def parse(text, height=False):
    rows = [u.split() for u in text.splitlines()]
    if height:
        require(len(rows) == 2, "restricted suffix output")
        rows.append(["Scalar"])
    a, b, cost = rows
    require(
        a[0] == "Sieve"
        and len(a) == 8
        and b[0::2] == ["Extra", "moment", "slope"]
        and cost[0] == "Scalar",
        "suffix output",
    )
    S = int(a[-1])
    N = int(a[1])
    require(S == 1 << 54 and N == 98222287 and int(a[2]) == 2833551430, "sieve check")
    extra = F(int(b[1]), S)
    cubic = F(int(b[3]), S)
    table = [F(int(u), S) for u in cost[1:]]
    require(0 < extra < 1 and cubic > 0, "positive moments")
    delta = F(511, 1000)
    cc = 1 / (1 - delta)
    term = (
        4
        * cc
        * cubic
        / (27 * delta * delta * 17 * 17 * (34 - F(7001, 1000) * cc) * N * N)
    )
    print("Sieve prime count", N, "bit sum", a[2], "blocks", a[4])
    print("Horizon change upper", fmt(extra))
    print("Cubic moment numerator", b[3], "denominator", S)
    print("Remainder beyond two billion upper", fmt(term))
    require(term < F(1, 10**6), "cubic remainder below one millionth")
    return extra, term, table


def supplementary(tmp, block, coarser=False):
    params = dict(
        c, deltas_num=list(map(int, STANDARD_RATES.read_text(encoding="ascii").split()))
    )
    require(
        len(params["deltas_num"]) == 21210
        and params["P_R"] == 239999
        and params["mid_breaks"][:2] == [500000, 1500000]
        and params["mid_deltas_num"][:2] == [4500, 4288]
        and params["mid_deltas_den"] == 10000,
        "shared finite schedule",
    )
    rows = list(schedule(params))
    elementary_checks(rows)
    check_coefficients(block)
    prog = build(tmp, "suffix", HERE / "suffix.cpp")
    width, base = (2048, 256) if coarser else (4096, 512)
    print("Block width denominator", width, "octave grid", base, flush=True)
    out = check_output(
        [str(prog), str(STANDARD_RATES), str(width), str(base)], cwd=tmp, text=True
    )
    extra, term, table = parse(out)
    value = marginal(table, block, rows) + extra + term
    print("New total charge upper", fmt(value), "common cap", CAP)
    require(value < CAP, "auxiliary separation")
    print("PASS supplementary charge under the continuation comparison", flush=True)
    return CAP


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--coarser", action="store_true")
    a = ap.parse_args()
    with TemporaryDirectory(prefix="c90-continuation-") as path:
        supplementary(Path(path), Initial(43, HERE / "support43.txt"), a.coarser)
