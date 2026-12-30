"""Count original rows with at most one squared nonterminal rough factor.

This is a complete arithmetic replay on the actual list at minimum
10,001. No prior log, cost table or optimization package is used.
"""

from fractions import Fraction as F
from math import prod
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from active_count import scalar_table
from baseline import HERE, P, S, build, fmt, require
from census import prepare, profile
from extended import evaluate_extended
from initial import STANDARD
from repeated_count import data
from three_active import N, check_matrix, issue, lower

R = 128
DEN = 10**6
LIMIT = 750000
POWER = 51


def catalog(folder, rows, weights):
    w = [min(1, x) for x in weights]
    require(len(w) == 5 * N and min(w) > 0, "history weights")
    n, last = prepare(folder, rows, w, LIMIT)
    source = (folder / "census.txt").read_text(encoding="ascii").splitlines()
    require((len(source), n, last) == (60232, 60227, 749993), "prime stages")
    with (folder / "repeats.txt").open("w", encoding="ascii") as f:
        for h in source[:5]:
            print(h, file=f)
        divisor = DEN**R
        for line in source[5:]:
            p, a, logarithm = map(int, line.split())
            x = (p * p * (DEN - a)) ** R
            b = (x // divisor).bit_length() - 1
            require(
                2 * logarithm <= b < R * POWER
                and divisor << b <= x < divisor << (b + 1),
                "second power logarithm",
            )
            print(p, a, logarithm, b, file=f)
    exe = build(folder, "credits", HERE / "square_census.cpp")
    out = check_output([str(exe)], cwd=folder, text=True).splitlines()
    require(
        out[:2]
        == [
            "Smooth roots 4326835 divisor counts 809",
            "Layers 60227 end 749993 bands 1126",
        ],
        "inventory",
    )
    for h in out[:2]:
        print(h, flush=True)
    credit = {}
    prior = 0
    totals = [0, 0]
    for line, j in zip(out[2:], range(19, 2, -1), strict=True):
        rank, plain, square, u = map(int, line.split())
        require(
            j == rank and min(plain, square) >= 0 and prior + plain + square == u,
            "two-channel total",
        )
        prior = u
        totals[0] += plain
        totals[1] += square
        print(
            "Degree",
            rank,
            "squarefree",
            plain,
            "one square",
            square,
            "total through degree",
            u,
        )
        credit[j] = F(u, S)
    print("All priced degrees by channel", *totals, flush=True)
    return credit


def saving(folder, exe, w, bands, start):
    q = prod(F(p - 1, p) for p in P)
    ticket = (S * 16) >> POWER
    require(
        ticket == 8192 and len(w) == 5120 and 0 < min(w) <= max(w) <= 2, "payment cap"
    )
    name = folder / "input.txt"
    with name.open("w", encoding="ascii") as out:
        print(len(bands), 0, ticket, start, file=out)
        print(*(int(q * x * S) for x in w), file=out)
        for row in bands:
            print(*row, file=out)
    with name.open("r", encoding="ascii") as inp:
        response = check_output([str(exe)], cwd=folder, stdin=inp, text=True)
    *stats, total = map(int, response.split())
    require(
        stats == [48366, 114144, 1499977, 135, 391] and 0 < total < S,
        "marked suffix classes",
    )
    print(
        "Net saving for degree",
        start + 1,
        "integer",
        total,
        "lower",
        fmt(F(total, S), False),
        flush=True,
    )
    return F(total, S)


def run(folder):
    params, rows = profile()
    rates = folder / "control.txt"
    rates.write_text(" ".join(map(str, params["deltas_num"])), encoding="ascii")
    t = evaluate_extended(folder, 10001, False, STANDARD, rates)
    p, eps, b, w = issue(folder, t)
    check_matrix(folder)
    y = lower(p, eps, b)
    pre = scalar_table(folder, t[-1], w)
    base = pre - y
    print(
        "Active weighted gap lower",
        fmt(y, False),
        "upper before credits",
        fmt(base),
        flush=True,
    )
    credits = catalog(folder, rows, w)
    exe = build(folder, "savings", HERE / "square_savings.cpp")
    bands = data(rows, False)
    for j in (2, 3):
        profit = saving(folder, exe, w, bands, j)
        excess = credits[j + 1] + profit - base
        require(excess > 0, "nonzero count")
        n = -(-(excess * (1 << POWER)) // 1)
        require(F(n - 1, 1 << POWER) < excess <= F(n, 1 << POWER), "rounded count")
        print("Actual count from degree", j + 1, "through 19 at least", n, flush=True)
        if j == 2:
            endpoint = 1 - excess + F(2 * 10**13, 1 << POWER)
            print("Endpoint at twenty trillion upper", fmt(endpoint), flush=True)
            require(endpoint < 1, "twenty trillion")
    print("PASS actual row count allowing one squared rough prime")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="c90-one-square-") as temp:
        run(Path(temp))
