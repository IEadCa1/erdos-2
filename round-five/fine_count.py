"""The divisor-pair sweep at finer resolution with a terminal-power rebate."""

from pathlib import Path
from tempfile import TemporaryDirectory
from argparse import ArgumentParser
from math import isqrt
from subprocess import check_output
from count import HOME, base

F = base.F
S = base.S
check = base.require
fmt = base.fmt


def config(step):
    check(step in (8, 16), "supported dyadic subdivisions")
    if step == 8:
        return (421, 420, 419), 320, "-DC90_FINE"
    return (840, 836), 720, "-DC90_SIXTEENTH"


def integer_bound(gain, k, rows=None, step=8):
    """Exact integer-root rounding for the number of rows or their total price."""
    if rows is None:
        z = gain**step * (1 << k)
    else:
        z = F((rows * 10**20) ** step, 1 << k)
    check(z > 0, "root domain")
    check(step in (8, 16), "root index")
    a = int(z)
    for _ in range(step.bit_length() - 1):
        a = isqrt(a)
    ceiling = a + int(a**step < z)
    check((ceiling - 1) ** step < z <= ceiling**step, "root rounding")
    return ceiling if rows is None else 1 - gain + F(ceiling, 10**20)


def swept(folder, rows, weights, step):
    n, last = base.prepare(folder, rows, [min(F(1), v) for v in weights], base.LIMIT)
    check((n, last) == (base.COUNT, 1499977), "prime schedule")
    path = base.build(
        folder,
        "fine",
        HOME / "counting" / "joint_count.cpp",
        ["-pthread", config(step)[2]],
    )
    report = check_output([str(path)], cwd=folder, text=True)
    (folder / "sweep.txt").write_text(report, encoding="ascii")
    return verify_report(report, rows, step)


def verify_report(report, rows, step=8):
    powers, freq, _ = config(step)
    raw = iter(report.splitlines())
    a = next(raw)
    b = next(raw)
    p0 = 0
    nband = 0
    for p, x, y in rows:
        if p > base.LIMIT:
            break
        if p <= 31:
            continue
        if p0 == 0:
            nband += 1
            p0 = p
        if p <= 270 or freq * p >= (freq + 1) * p0 or p == 749993:
            p0 = 0
    check(a == f"Terminal stages 114144 last 1499977 bands {nband}", "band count")
    h = b.split()
    check(
        len(h) == 8
        and h[:7] == ["Smooth", "roots", "4326835", "classes", "418", "price", "cells"]
        and 1000000 <= int(h[7]) <= 10000000,
        "smooth census",
    )
    print(a, flush=True)
    print(b, flush=True)
    data = {}
    for scope in (0, 1):
        for k in powers:
            cumulative = 0
            for j in range(19, 2, -1):
                case, power, deg, u, v, z = map(int, next(raw).split())
                check(
                    (case, power, deg) == (scope, k, j)
                    and min(u, v) >= 0
                    and z == u + v + cumulative,
                    "degree ledger",
                )
                if scope:
                    low = data[0, k, j]
                    check(u >= low[0] and v >= low[1], "prefix")
                if k < max(powers):
                    low = data[scope, powers[powers.index(k) - 1], j]
                    check(u >= low[0] and v >= low[1], "price monotonicity")
                data[scope, k, j] = u, v, z
                cumulative = z
    check(next(raw, None) is None, "trailing prices")
    return data


def summarize(data, gap, step=8):
    powers, _, _ = config(step)
    for scope in (0, 1):
        for j in (3, 4):
            best = []
            for k in powers:
                allowed = data[scope, k, j][2]
                gain = F(allowed, S) - gap
                if gain > 0:
                    n = integer_bound(gain, k, step=step)
                    best.append((n, k, gain))
                    print("Test", scope, j, k, "numerator", allowed, "rows", n)
            check(best, "no positive price")
            n, k, gain = max(best)
            arms = [
                sum(data[scope, k, deg][side] for deg in range(j, 20))
                for side in (0, 1)
            ]
            check(sum(arms) == data[scope, k, j][2], "price sum")
            print(
                "Chosen",
                scope,
                j,
                k,
                "ordinary",
                arms[0],
                "marked",
                arms[1],
                "count",
                n,
            )
            if j == 3:
                lim = (n - 1) // 10**12 * 10**12
                endpoint = integer_bound(gain, k, lim, step=step)
                check(endpoint < 1, "rounded count")
                print("At", lim, "endpoint upper", fmt(endpoint), flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--keep", type=Path)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--step", type=int, choices=(8, 16), default=8)
    opt = parser.parse_args()
    with TemporaryDirectory(prefix="fine-count-") as d:
        folder = opt.keep.resolve() if opt.keep else Path(d) / "output"
        folder.mkdir(exist_ok=False, parents=True)
        params, rows = base.profile()
        f = folder / "control.txt"
        f.write_text(" ".join(map(str, params["deltas_num"])), encoding="ascii")
        tables = base.evaluate_extended(folder, 10001, opt.alternate, base.STANDARD, f)
        p, eps, b, w = base.issue(folder, tables)
        base.check_matrix(folder)
        g0 = base.lower(p, eps, b)
        gap = base.upper(tables, w) - g0
        print(
            "Active deduction lower",
            fmt(g0, False),
            "joint allowance upper",
            fmt(gap),
            flush=True,
        )
        data = swept(folder, rows, w, opt.step)
        summarize(data, gap, opt.step)
        print("PASS finer divisor-pair comparison of original rows, K=10001")


if __name__ == "__main__":
    main()
