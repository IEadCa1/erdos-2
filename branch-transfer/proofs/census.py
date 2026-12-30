"""A size bound at K=10001. All verification arithmetic is integral or rational."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from math import isqrt
from os import environ
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from baseline import HERE, F, Path, P, c, elementary_checks, fmt, prod, require, schedule
from count_base import mass_table, scalar
from extended import LIMIT

S = 1 << 60
K = 10001
DEN = 10**6
R = 128
C = 32
COFACTOR_BINS = [
    1,
    2,
    3,
    4,
    5,
    6,
    7,
    8,
    9,
    10,
    11,
    12,
    14,
    15,
    16,
    18,
    20,
    21,
    22,
    24,
    26,
    28,
    30,
    32,
    36,
    40,
    42,
    45,
    48,
    54,
    60,
    64,
    72,
    80,
    90,
    96,
    108,
    120,
    144,
    168,
    192,
    240,
    288,
    360,
    480,
    600,
    768,
    1024,
    1536,
    2048,
    3072,
    4800,
    8000,
    12000,
    30000,
]


def profile():
    params = c.copy()
    table = []
    for p, delta, den in schedule(c):
        if p > c["P_R"]:
            break
        require(den == DEN, "unexpected schedule scale")
        add = (
            15000
            if p <= 100
            else 25000
            if p <= 250
            else 45000
            if p <= 500
            else 65000
            if p <= 1500
            else 110000
            if p <= 30000
            else 0
        )
        table.append(min(499999, delta + add))
    params["deltas_num"] = table
    rows = list(schedule(params))
    elementary_checks(rows)
    require(all(2 * a < b for p, a, b in rows), "density bound")
    return params, rows


def grid(i, r, upper=False):
    # floor or ceiling of S * 2^(i/r), with r a power of two
    n = (S**r) << i
    x = n
    k = r
    while k > 1:
        x = isqrt(x)
        k //= 2
    require(x**r <= n < (x + 1) ** r, "power grid")
    return x + int(upper and x**r != n)


def prepare(folder, rows, weights, limit):
    eta = prod(F(p - 1, p) for p in P)
    a = [(p, v * (DEN // b)) for p, v, b in rows if p <= limit and DEN % b == 0]
    require(len(a) == sum(p <= limit for p, _, _ in rows), "prime count")
    with (folder / "census.txt").open("w", encoding="ascii") as f:
        print(len(a), int(eta * S), grid(R - 1, R) // 2, file=f)
        print(*(int(eta * x * S) for x in weights), file=f)
        print(*(grid(i, C, True) for i in range(C + 1)), file=f)
        print(*(grid(i, R) for i in range(R + 1)), file=f)
        require(len(COFACTOR_BINS) == 55 and COFACTOR_BINS == sorted(set(COFACTOR_BINS)), "bin list")
        print(*COFACTOR_BINS, file=f)
        d = DEN**R
        for p, v in a:
            n = (p * (DEN - v)) ** R
            b = (n // d).bit_length() - 1
            require((d << b) <= n < (d << (b + 1)), "rough logarithm")
            print(p, v, b, file=f)
    return len(a), a[-1][0]


def census(folder, rows, weights, limit):
    expected, last = prepare(folder, rows, weights, limit)
    prog = folder / "price"
    run(
        [
            environ.get("CXX", "g++"),
            "-std=c++17",
            "-O3",
            "-ftrapv",
            "-D_GLIBCXX_ASSERTIONS",
            "-Wall",
            "-Wextra",
            "-Werror",
            str(HERE / "census.cpp"),
            "-o",
            str(prog),
        ],
        check=True,
        cwd=folder,
    )
    raw = check_output([str(prog)], cwd=folder, text=True).splitlines()
    print(*raw[:2], sep="\n", flush=True)
    require(raw[1].startswith(f"Layers {expected} end {last} bands "), "layers")
    parts = [tuple(map(int, line.split())) for line in raw[2:]]
    require([d for d, v, s in parts] == list(range(19, 2, -1)), "price dimensions")
    total = 0
    for d, v, s in parts:
        total += v
        require(v >= 0 and s == total, "price sum")
        print("Rough factors", d, "credit units", v, "cumulative", s)
    return {d: F(s, S) for d, v, s in parts}


def evaluate(gap, sums, goal=5 * 10**12):
    lam = F(1, 1 << 49)
    print("Gap after joint saving upper", fmt(gap))
    for d in (5, 4, 3):
        print(
            "Discount at degree >=",
            d,
            fmt(sums[d], False),
            "rows required at least",
            max(0, -(-(sums[d] - gap) // lam)),
        )
    print("Upper endpoint with", goal, "rows", fmt(1 + gap - sums[3] + goal * lam))
    require(sums[3] > gap + goal * lam, "count target not reached")
    print("PASS under the analytic reduction, more than", goal, "eligible rows")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=750000)
    args = parser.parse_args()
    require(37 <= args.limit <= LIMIT, "prime limit")
    params, rows = profile()
    Q, _, weights, _ = mass_table()
    with TemporaryDirectory(prefix="c90-census-") as name, ThreadPoolExecutor(1) as pool:
        folder = Path(name)
        job = pool.submit(census, folder, rows, weights, args.limit)
        J = scalar(folder, params, rows, Q, weights)
        print("Q lower", fmt(Q[-1], False), "scalar upper", fmt(J), flush=True)
        sums = job.result()
        from residual import saving

        print("Scalar gap upper", fmt(J - Q[-1]))
        bonus = saving(folder, rows, weights, False, args.limit)
        evaluate(J - Q[-1] - bonus, sums)


if __name__ == "__main__":
    main()
