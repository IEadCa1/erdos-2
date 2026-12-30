"""Actual label prices with variable occupancy at minimum 10001.

This verifier requires no stored smooth-root or phase tables. Both the
joint and scalar upper bounds are recomputed under the counting schedule.
"""

from fractions import Fraction as F
from math import isqrt, prod
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, P, S, build, fmt, require
from census import prepare, profile
from extended import compile_grid, evaluate_extended
from initial import STANDARD
from repeated_count import data
from three_active import D, N, check_matrix, issue, lower

STOP = 750000
POWER = 101


def scalar_table(tmp, tail, w):
    # Evaluate the scalar function with the transformed weights.
    exe = compile_grid(tmp, False, True, STANDARD, scalar=True)
    s = check_output([str(exe), "10001"], cwd=tmp, text=True).splitlines()
    cnt, unit, lam, e, flag = map(int, s[0].split())
    require(
        (cnt, unit, e, flag) == (2098581, 10**11, 28, 0)
        and lam > 0
        and len(s) == N + 1,
        "scalar grid",
    )
    upper = F()
    for j, (r, b) in enumerate(zip(s[1:], STANDARD.moments())):
        v = list(map(int, r.split()))
        require(len(v) == 2 * (e + 1) and min(v) >= 0, "scalar terms")
        for t in range(e + 1):
            z = ((t + 1) * b * lam - v[e + 1 + t]) / unit
            require(z >= 0, "scalar upper price")
            upper += w[j + N * min(t, D + 1)] * z / (2 << t)
        upper += w[j + N * (D + 1)] * b * lam * (e + 3) / (unit * (2 << e))
    Q = STANDARD.law(10001)[0][-1]
    print(
        "Active scalar upper",
        fmt(upper),
        "tail upper",
        fmt(tail),
        "avoidance lower",
        fmt(Q, False),
        flush=True,
    )
    return upper + tail - Q


def credits(folder, rows, w):
    require(len(w) == 5 * N and min(w) > 0 and max(w) <= 1, "ticket weights")
    count, last = prepare(folder, rows, w, STOP)
    prog = build(folder, "active-count", HERE / "active_census.cpp")
    raw = check_output([str(prog)], cwd=folder, text=True).splitlines()
    require(
        raw[0] == "Smooth roots 4326835 divisor counts 809"
        and raw[1].startswith(f"Layers {count} end {last} bands "),
        "ticket coverage",
    )
    print(*raw[:2], sep="\n", flush=True)
    layers = [tuple(map(int, row.split())) for row in raw[2:]]
    require([d for d, x, y in layers] == list(range(19, 2, -1)), "rough degrees")
    total = 0
    value = {}
    for d, x, y in layers:
        total += x
        require(x >= 0 and y == total, "monotone credit sum")
        value[d] = F(y, S)
        print("Rough degree", d, "integer", x, "cumulative", y, flush=True)
    return value


def improvement(folder, prog, bands, w, j):
    unit = 11586
    require((unit - 1) ** 2 < 1 << (128 - POWER) <= unit**2, "upper marked fraction")
    eta = prod(F(p - 1, p) for p in P)
    filename = folder / "marked-input.txt"
    with filename.open("w", encoding="ascii") as f:
        print(len(bands), 0, unit, j, file=f)
        print(*(int(eta * x * S) for x in w), file=f)
        for row in bands:
            print(*row, file=f)
    with filename.open("r", encoding="ascii") as f:
        values = check_output([str(prog)], cwd=folder, stdin=f, text=True)
    *stats, answer = map(int, values.split())
    require(
        stats == [48366, 114144, 1499977, 135, 391] and 0 < answer < S,
        "marked scalar comparison",
    )
    print(
        "Net active saving units", answer, "lower", fmt(F(answer, S), False), flush=True
    )
    return F(answer, S)


def ceil_root(y):
    require(y > 0, "positive square root")
    a = isqrt(int(y))
    x = a + int(a * a < y)
    require((x - 1) ** 2 < y <= x * x, "directed square root")
    return x


def run(tmp):
    params, rows = profile()
    file = tmp / "control.txt"
    file.write_text(" ".join(map(str, params["deltas_num"])), encoding="ascii")
    t = evaluate_extended(tmp, 10001, False, STANDARD, file)
    P0, eps, plus, w = issue(tmp, t)
    check_matrix(tmp)
    y = lower(P0, eps, plus)
    require(min(w) > 0 and max(w) <= 2, "weight range")
    cost = scalar_table(tmp, t[-1], w)
    base = cost - y
    print(
        "Reweighted gap lower",
        fmt(y, False),
        "upper before credits",
        fmt(cost),
        "remaining upper",
        fmt(base),
        flush=True,
    )
    # Truncate only in the two nonnegative lower bounds.
    w = [min(F(1), v) for v in w]
    price = credits(tmp, rows, w)
    prog = build(tmp, "active-save", HERE / "active_savings.cpp")
    bands = data(rows, False)
    for j in (2, 3):
        income = improvement(tmp, prog, bands, w, j)
        margin = price[j + 1] + income - base
        bound = ceil_root((1 << POWER) * margin**2)
        require(margin > 0, "positive count")
        print(
            "Actual row condition at degree",
            j + 1,
            "price lower",
            fmt(price[j + 1], False),
            "required moduli at least",
            bound,
            flush=True,
        )
        if j == 2:
            n = 10**13
            expense = F(ceil_root(F((n * 10**24) ** 2, 1 << POWER)), 10**24)
            print(
                "Endpoint upper at ten trillion", fmt(1 - margin + expense), flush=True
            )
            require(bound > n and margin > expense, "ten trillion")
    print("PASS actual occupancy and three binary levels at minimum 10001")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="c90-actual-") as folder:
        run(Path(folder))
