"""Terminal prime counts for rectangles, chains and multiplicative cubes.

Use a group of complete rough primes at a time in the propagation of the
difference of joint recurrences. Count each largest prime just once in
each test, even when more than one of the indicated patterns occurs.
"""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, S, build, fmt, require
from census import prepare, profile
from extended import COUNT, LIMIT, evaluate_extended
from initial import STANDARD
from joint_count import upper
from three_active import check_matrix, issue, lower

CASES = {"Divisors": 21, "Grid": 154, "Chain": 9, "Steps": 9, "Cube": 4}


def parse(out, limit):
    rows = out.splitlines()
    require(
        rows[0] == "Smooth 4326835 classes 418 bands 1492 rectangles 154",
        "root and band counts",
    )
    print(rows[0])
    table = {}
    for row in rows[1:]:
        tag, *v = row.split()
        a, b, c, value, n, above, below = map(int, v)
        require(
            tag in CASES
            and (tag, a, b, c) not in table
            and 1 <= a <= 225
            and 0 <= b <= 48
            and 0 <= c <= 3
            and 0 <= n <= COUNT
            and 0 <= below <= above <= value <= S
            and below <= limit,
            "receipt shape",
        )
        if n:
            require(
                above > limit and below < above and (n > 1 or value == above),
                "strict removal",
            )
            require(n * (above - below) <= value - below, "descending prices")
            name = (tag, a, b, c)
            print(
                *name,
                "units",
                value,
                "terminals",
                n,
                "one fewer leaves",
                above,
                "last",
                below,
            )
        else:
            require(above == below == value, "empty removal")
        table[tag, a, b, c] = n
    require(Counter(x[0] for x in table) == CASES, "shape counts")
    for name in ["Chain", "Steps", "Cube"]:
        z = [v for (tag, a, b, c), v in table.items() if name == tag]
        require(z == sorted(z, reverse=True), "nested shapes")
    for a in range(2, 11):
        require(table["Chain", a, 0, 0] >= table["Steps", a, 0, 0], "chain inclusion")
    grid = {(a, b): v for (tag, a, b, _), v in table.items() if tag == "Grid"}
    require(
        all(
            x >= y
            for (a, b), x in grid.items()
            for (s, t), y in grid.items()
            if a <= s and b <= t
        ),
        "rectangle inclusion",
    )
    print("Positive terminal tests", sum(v > 0 for v in table.values()))
    return table


def run(folder):
    params, rows = profile()
    rates = folder / "control.txt"
    rates.write_text(" ".join(map(str, params["deltas_num"])), encoding="ascii")
    tables = evaluate_extended(folder, 10001, False, STANDARD, rates)
    p, eps, e, w = issue(folder, tables)
    check_matrix(folder)
    base = upper(tables, w) - lower(p, eps, e)
    limit = -(-S * base // 1)
    require(F(limit - 1, S) < base <= F(limit, S), "rounded allowance")
    print("Joint allowance upper", fmt(base), "integer ceiling", limit, flush=True)
    (folder / "joint-limit.txt").write_text(str(limit), encoding="ascii")
    n, last = prepare(folder, rows, [min(1, v) for v in w], LIMIT)
    require((n, last) == (COUNT, 1499977), "full range")
    prog = build(folder, "terminal", HERE / "terminal_shapes.cpp")
    results = parse(check_output([str(prog)], cwd=folder, text=True), limit)
    require(
        results["Cube", 3, 0, 0] >= 100
        and results["Steps", 5, 0, 0] >= 30
        and results["Chain", 8, 0, 0] >= 40
        and results["Grid", 40, 4, 0] >= 70,
        "terminal claims",
    )
    print("PASS distinct terminal primes for original rectangles, chains and cubes")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="c90-shapes-") as temp:
        run(Path(temp))
