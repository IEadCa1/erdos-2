"""Force a repeated residue modulo the entire smooth part of a row.

For each requested multiplicity L, count different smooth d >= 2 for
which at least L original moduli d*r use the same residue modulo d.
"""

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from subprocess import PIPE
from subprocess import run as execute
from tempfile import TemporaryDirectory

from baseline import HERE, S, build, fmt, require
from census import prepare, profile
from extended import COUNT, LIMIT, evaluate_extended
from initial import STANDARD
from joint_count import upper
from shared_products import LOW, TRIALS, H
from three_active import check_matrix, issue, lower


def tests():
    high = (
        1,
        10,
        100,
        1000,
        3000,
        5000,
        10000,
        30000,
        50000,
        100000,
        200000,
        500000,
        1000000,
        2000000,
        4000000,
        6000000,
        9000000,
        10000000,
        10200000,
        10500000,
        11000000,
        11500000,
        12000000,
    )
    lines = {(m, max(m, 2), b) for m in (1, 2, 3, 4, 6, 8, 12) for b in high}
    for d in (4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048):
        for m in (1, 4):
            for b in (
                1,
                10,
                50,
                100,
                200,
                500,
                1000,
                2000,
                5000,
                10000,
                25000,
                50000,
                100000,
                500000,
                1000000,
            ):
                lines.add((m, d, b))
    return sorted(lines)


def price_rates():
    low = LOW[H::-1]
    require(
        all(y**4 << j <= S**4 < (y + 1) ** 4 << j for j, y in enumerate(low)),
        "gross roots",
    )
    q = [isqrt(S**2 >> (k // 2)) for k in TRIALS]
    high = [v + int((v**4 << k) < S**4) for k, v in zip(TRIALS, q)]
    require(
        all((y - 1) ** 4 << k < S**4 <= y**4 << k for k, y in zip(TRIALS, high)),
        "debit roots",
    )
    return low, high


def verify(folder, program, limit):
    low, high = price_rates()
    cases = tests()

    def line(vals):
        return " ".join(map(str, vals)) + "\n"

    inputs = (
        str(limit)
        + "\n"
        + line(low)
        + line(high)
        + str(len(cases))
        + "\n"
        + "".join(map(line, cases))
    )
    response = execute(
        [str(program)], cwd=folder, text=True, input=inputs, stdout=PIPE, check=True
    )
    output = response.stdout.splitlines()
    require(
        output[:2]
        == [
            "Terminal stages 114144 last 1499977 bands 1073",
            "Smooth roots 4326835 classes 418 price cells 3091108",
        ],
        "trial data",
    )
    for z in output[:2]:
        print(z, flush=True)
    values = {}
    require(len(output) == len(cases) + 2, "all requested lower tests")
    print("Smooth candidates", 6948, "multiplicity tests", len(cases))
    for query, row in zip(cases, output[2:], strict=True):
        m, d, b, n, score, left, right = map(int, row.split())
        require(
            (m, d, b) == query
            and 0 <= n <= 6947
            and 0 <= right <= limit * S
            and (
                (n == 0 and left == 0 and right == score)
                or (n > 0 and right < left <= score and left > limit * S)
            ),
            "strict remaining income",
        )
        values[query] = n
        if n:
            print(
                "Divisor",
                m,
                "lower",
                d,
                "copies",
                b,
                "families",
                n,
                "one fewer leaves",
                left,
                "remaining",
                right,
            )
    require(
        values[1, 2, 10**7] >= 1
        and values[1, 2, 10**6] >= 16
        and values[1, 2, 10**5] >= 54
        and values[4, 4, 10**4] >= 1
        and values[4, 4, 1000] >= 11
        and values[4, 128, 100] >= 5
        and values[12, 12, 10] >= 2,
        "full smooth residue thresholds",
    )


def run(folder):
    params, rows = profile()
    rates = folder / "control.txt"
    rates.write_text(" ".join(map(str, params["deltas_num"])), encoding="ascii")
    tables = evaluate_extended(folder, 10001, False, STANDARD, rates)
    p, eps, e, w = issue(folder, tables)
    check_matrix(folder)
    base = upper(tables, w) - lower(p, eps, e)
    limit = -(-S * base // 1)
    require(F(limit - 1, S) < base <= F(limit, S), "common upper grid")
    print("Joint allowance upper", fmt(base), "integer ceiling", limit, flush=True)
    n, last = prepare(folder, rows, [min(1, v) for v in w], LIMIT)
    require((n, last) == (COUNT, 1499977), "terminal choices")
    program = build(folder, "fullrows", HERE / "full_rows.cpp")
    verify(folder, program, limit)
    print("PASS identical labels on the full smooth part at minimum 10001")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="c90-smooth-families-") as tmp:
        run(Path(tmp))
