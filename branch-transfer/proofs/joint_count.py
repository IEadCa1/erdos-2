"""Replay the joint difference argument for actual rows at minimum 10,001.

The verifier reconstructs the complete joint value, three binary
matrices, the smooth classes, every prime band and the source bounds.
Only integer arithmetic and fractions enter the proof.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, P, S, build, fmt, require
from census import prepare, profile
from extended import COUNT, LIMIT, evaluate_extended
from initial import STANDARD
from three_active import D, N, check_matrix, issue, lower


def upper(tables, weights):
    (_, unit, slope, depth, side), values = tables[2]
    require(
        side == 0
        and depth == 28
        and slope > 0
        and unit > 0
        and len(values) == N
        and len(weights) == (D + 2) * N
        and min(weights) > 0,
        "weighted upper table",
    )
    amount = F()
    for j, (moment, entry) in enumerate(zip(STANDARD.moments(), values, strict=True)):
        require(len(entry) == 2 * (depth + 1), "upper depth")
        for i in range(depth + 1):
            y = moment * slope * (i + 1) - entry[depth + 1 + i]
            require(y >= 0, "upper root value")
            amount += weights[j + min(i, D + 1) * N] * F(y, unit << (i + 1))
        amount += weights[j + (D + 1) * N] * F(
            moment * slope * (depth + 3), unit << (depth + 1)
        )
    q = STANDARD.law(10001)[0][-1]
    print(
        "Joint finite weighted upper",
        fmt(amount),
        "tail upper",
        fmt(tables[-1]),
        "avoidance lower",
        fmt(q, False),
    )
    return amount + tables[-1] - q


def ceiling(excess, k):
    """Exact ceiling of 2^(k/4) times a positive rational."""
    require(type(k) is int and k >= 0 and excess > 0, "fourth-root domain")
    x = excess**4 * (1 << k)
    a = isqrt(isqrt(int(x)))
    n = a + int(a**4 < x)
    require((n - 1) ** 4 < x <= n**4, "adjacent integers")
    return n


def endpoint(deficit, k, n):
    grid = 10**19
    floor = isqrt(isqrt((n**4 * grid**4) >> k))
    v = floor + int(floor**4 * (1 << k) < (n * grid) ** 4)
    require(
        (v - 1) ** 4 * (1 << k) < (n * grid) ** 4 <= v**4 * (1 << k), "upper row cost"
    )
    return 1 - deficit + F(v, grid)


def price(folder, rows, weights):
    require(
        list(STANDARD.primes) == P and STANDARD.last == 31 and D == 3 and N == 1024,
        "initial axes",
    )
    n, last = prepare(folder, rows, [min(1, v) for v in weights], LIMIT)
    require((n, last) == (COUNT, 1499977), "terminal stages")
    exe = build(folder, "joint-count", HERE / "joint_count.cpp")
    txt = check_output([str(exe)], cwd=folder, text=True).splitlines()
    for r in txt[:2]:
        print(r, flush=True)
    require(
        txt[:2]
        == [
            "Terminal stages 114144 last 1499977 bands 1073",
            "Smooth roots 4326835 classes 418 price cells 3091108",
        ],
        "band and root census",
    )
    result = {}
    lines = iter(txt[2:])
    for mode in (0, 1):
        for k in range(212, 207, -1):
            total = 0
            for j in range(19, 2, -1):
                group, power, d, x, y, z = map(int, next(lines).split())
                require(
                    (group, power, d) == (mode, k, j)
                    and min(x, y) >= 0
                    and total + x + y == z,
                    "degree table",
                )
                if mode:
                    a, b, _ = result[0, k, j]
                    require(x >= a and y >= b, "nested ranges")
                if k < 212:
                    a, b, _ = result[mode, k + 1, j]
                    require(x >= a and y >= b, "increasing unit cap")
                result[mode, k, j] = x, y, z
                total = z
    require(next(lines, None) is None, "no extra rows")
    return result


def finish(result, gap):
    for mode in (0, 1):
        name = ("Original range", "Extended range")[mode]
        for j in (3, 4):
            scores = []
            for power in range(208, 213):
                credit = result[mode, power, j][2]
                gain = F(credit, S) - gap
                if gain <= 0:
                    print(
                        name,
                        "minimum degree",
                        j,
                        "four times exponent",
                        power,
                        "numerator",
                        credit,
                        "no count",
                    )
                    continue
                n = ceiling(gain, power)
                print(
                    name,
                    "minimum degree",
                    j,
                    "four times exponent",
                    power,
                    "numerator",
                    credit,
                    "required",
                    n,
                    flush=True,
                )
                scores.append((n, power))
            require(scores, "positive count")
            count, k = max(scores)
            print("Chosen", mode, j, k, "count", count)
            u = v = 0
            for d in range(19, j - 1, -1):
                a, b, w = result[mode, k, d]
                u += a
                v += b
                require(u + v == w, "channel totals")
                print("Detail", mode, j, d, "squarefree", a, "square", b, "sum", w)
            print(name, "minimum degree", j, "total by channel", u, v)
            delta = F(u + v, S) - gap
            print(
                name,
                "minimum degree",
                j,
                "separation lower",
                fmt(delta, False),
                "actual rows",
                count,
            )
            if j == 3:
                limit = 10**12 * (count // 10**12)
                bound = endpoint(delta, k, limit)
                require(limit >= 30 * 10**12 and bound < 1, "rounded milestone")
                print(name, "at", limit, "endpoint upper", fmt(bound))
    print("PASS joint comparison of actual rows at minimum 10001")


def run(folder, alternate=False):
    params, rows = profile()
    file = folder / "control.txt"
    file.write_text(" ".join(map(str, params["deltas_num"])), encoding="ascii")
    tables = evaluate_extended(folder, 10001, alternate, STANDARD, file)
    p, eps, b, w = issue(folder, tables)
    check_matrix(folder)
    y = lower(p, eps, b)
    base = upper(tables, w) - y
    print(
        "Active deduction lower",
        fmt(y, False),
        "joint allowance upper",
        fmt(base),
        flush=True,
    )
    finish(price(folder, rows, w), base)


if __name__ == "__main__":
    config = ArgumentParser(description=__doc__)
    config.add_argument("--alternate", action="store_true")
    args = config.parse_args()
    with TemporaryDirectory(prefix="c90-joint-count-") as temp:
        run(Path(temp), args.alternate)
