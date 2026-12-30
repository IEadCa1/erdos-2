"""Uniform perturbation after the comparison at 12397.

Verify the additional column costs in a fresh directory. This step is
conditional on the seven-form premises checked by frontier.py --reverse.
It reads neither the main logs nor a cached table.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import prod
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, build, c, elementary_checks, fmt, require, schedule
from continuation import STANDARD_RATES
from extended import change
from initial import Initial
from new_columns import UNIT, height_law, histories
from triadic import initial_data

FIRST = 12397
LOW = 12351
# Each row is a minimum, a charge ceiling in millionths, and a residual
# budget rounded up to whole millionths. Verify the middle entry in
# margin_band.py on the full set of candidate moduli.
COSTS = (
    (12394, 40, 35),
    (12391, 121, 128),
    (12385, 223, 245),
    (12377, 368, 412),
    (12372, 541, 612),
    (12362, 928, 1060),
)
TOL = F(1, 1000)
BASE = F(14, 10**6)
RANK = F(69, 10**6)
CAP = F(1134, 100000)
BOUNDS = [F(x, 10**6) for x in (5730, 679, 1720)]


def premises(block, certified, cap, bounds, rank, extra):
    require(
        block.last == 43 and certified >= BASE, "positive room at the starting point"
    )
    require(0 <= cap <= CAP and RANK <= rank and len(bounds) == 3, "balance premises")
    require(
        all(x >= y for x, y in zip(bounds, BOUNDS)) and 0 <= extra <= F(2, 100),
        "auxiliary and marked premises",
    )
    print(
        "Checked starting separation",
        fmt(certified, False),
        "reserve required",
        fmt(BASE),
        "preliminary cap",
        fmt(cap),
        "rank",
        fmt(rank, False),
    )
    print(
        "Auxiliary lower bounds",
        *[fmt(x, False) for x in bounds],
        "exposure upper",
        fmt(extra),
        flush=True,
    )


def robustness(block):
    W, _, odd, even, _ = initial_data(FIRST, block)
    floor = F(219125, 10**6) - F(101, 100) * TOL
    reserve = F(672, 10**5)
    old = sum(odd) + sum(even)
    h = (F(112, 10**4) + TOL) / F(895, 1000)
    delta = F(64, 1000)
    require(
        floor > old
        and min(W[1::2]) >= F(96, 100)
        and F(8, 10) * F(96, 100) * (sum(even) - h) >= delta
        and 3 * floor + reserve - old + delta >= F(59, 100) * W[1],
        "trit imbalance and old allowances",
    )
    require(
        3 * floor + reserve - old > 0 and 3 * F(219125, 10**6) - old < W[1],
        "scaled color totals",
    )
    require(
        block.law(FIRST)[0][-1] > F(74, 100) and h < F(14, 1000), "tail normalization"
    )
    t = F(11, 10000)
    require(
        1 + t < F(101, 100)
        and F(3, 2) + F(1000, 895) + 3 * t * (1 + t) < 3 * F(101, 100),
        "color loss rates",
    )
    print(
        "Tested tolerance",
        fmt(TOL),
        "lowest floor",
        fmt(floor, False),
        "old deficits upper",
        fmt(h),
    )


def residual(a, details=False):
    require(0 <= a <= TOL, "outside the certified radius")
    cap = CAP + 2 * a
    first = cap
    for _ in range(4):
        first = cap - BOUNDS[0] + first**2 / 4
    second = cap - BOUNDS[1]
    third = cap - BOUNDS[2] + first**2 / 4
    require(0 < first < cap and 0 < second < cap and 0 < third < cap, "new caps")
    charge = first**2 + second**2 / 4 + third**2 / 8
    trit = max(3 * F(11, 10000), 3 * F(101, 100) * F(38, 10000))
    marked = F(7, 100) + F(2, 100)
    loss = a * (1 + trit + marked + F(1, 128)) + charge - RANK
    if details:
        print(
            "Perturbed rank charge upper", fmt(charge), "excess upper", fmt(loss - BASE)
        )
    return loss - BASE


def split(m, block, rates):
    left = m
    old = []
    for p in block.primes:
        while left % p == 0:
            left //= p
            old.append(p)
    if left == 1:
        return "delete", F(1, m)
    if left in rates:
        require(
            m == prod(old) * left and (FIRST - 1) // left == prod(old) and left > 43,
            "one new terminal modulus",
        )
        return "insert", (left, old)
    remain = left
    cost = F(1, m)
    for p, (a, b) in rates.items():
        if remain % p == 0:
            cost *= F(b, b - a)
            while remain % p == 0:
                remain //= p
    require(remain == 1, "extra rough charges")
    return "delete", cost


def insertion(block, rows, b, rates, envelope):
    p, factors = b
    ops = [(q, F(1)) for q in block.primes] + [
        (q, F(v, v - a)) for q, a, v in rows if 43 < q < p
    ]
    require(
        47 <= p and p**3 >= FIRST and all(1 <= x < q for q, x in ops), "preceding rates"
    )
    a, v = rates[p]
    d = F(a, v)
    c0 = 1 / (1 - d)
    div = prod(factors)
    if p <= 111:
        ops.sort(key=lambda t: t[0] not in factors)
        supply = histories(ops, factors)
    else:
        require(p * p > FIRST, "second power")
        supply = height_law(ops, factors)
    lam, *grid = envelope
    require(
        0 < lam < 256
        and len(grid) == 2048
        and all(0 <= x <= lam * h for h, x in enumerate(grid, 1)),
        "scalar continuation",
    )
    remaining = F(1, div) - sum(supply.values())
    require(remaining >= 0 and min(supply.values()) > 0, "residual height probability")
    result = remaining * c0 / p
    # Only guaranteed divisors of the forced cofactor are subtracted
    # in the second-power term. They need not exhaust the exclusions.
    sq = sum(div % k == 0 for k in range(1, (FIRST - 1) // (p * p) + 1))
    for (h, before), mass in supply.items():
        x = F(h, p - 1) - F(1 + before, p) - F(sq, p * p)
        require(x >= 0, "load bound")
        B = grid[2 * h - 1] * F(p - 1, p * p) + lam * h * F(3 * p - 2, (p - 1) * p * p)

        def value(y, B=B):
            return max(B / (1 - min(d, y)), c0 * (y + B - d))

        gain = value(x + F(1, p)) - value(x)
        require(0 <= gain <= c0 / p, "single increment")
        result += mass * gain
    return result


def probes(tmp, targets, alternate):
    targets = sorted(targets, reverse=True)
    require(
        targets and len(set(targets)) == len(targets) and min(targets) >= 47,
        "distinct later stages",
    )
    source = change(
        (HERE / "suffix.cpp").read_text(encoding="ascii"),
        [
            (
                "p == 67 || p == 89 || p == 733 || p == 4153 || p == 6229 || p == 12457",
                " || ".join(f"p == {p}" for p in targets),
                1,
            ),
            ("p < 100 ? 108 : 2048", "2048", 1),
            ("if (p == 67) return;", f"if (p == {targets[-1]}) return;", 1),
        ],
    )
    path = tmp / "portions.cpp"
    path.write_text(source, encoding="ascii")
    exe = build(tmp, "portions", path, ["-DEXTRA_COLUMNS"])
    width, grid = (2048, 256) if alternate else (4096, 512)
    output = check_output(
        [str(exe), str(STANDARD_RATES), str(width), str(grid)], cwd=tmp, text=True
    )
    header, *values = [z.split() for z in output.splitlines()]
    require(
        header[0] == "Sieve"
        and header[1:3] == ["98222287", "2833551430"]
        and int(header[-1]) == UNIT
        and len(values) == len(targets),
        "probe sieve",
    )
    tables = {}
    for p, v in zip(targets, values):
        require(v[:2] == ["Probe", str(p)], "probe order")
        tables[p] = [F(int(x), UNIT) for x in v[2:]]
    return tables


def run(tmp, alternate=False):
    block = Initial(43, HERE / "support43.txt")
    params = dict(c, deltas_num=list(map(int, STANDARD_RATES.read_text().split())))
    rows = list(schedule(params))
    elementary_checks(rows)
    require(
        params["P_R"] == 239999
        and params["mid_breaks"][:2] == [500000, 1500000]
        and params["mid_deltas_num"][:2] == [4500, 4288]
        and params["mid_deltas_den"] == 10000,
        "same finite controls",
    )
    rates = {p: (a, b) for p, a, b in rows if 43 < p < FIRST}
    offers = {m: split(m, block, rates) for m in range(FIRST - 1, LOW - 1, -1)}
    targets = [v[0] for kind, v in offers.values() if kind == "insert"]
    print(
        "Band at 12397",
        len(offers),
        "moduli",
        len(targets),
        "individual probes",
        flush=True,
    )
    fitted = probes(tmp, targets, alternate)
    robustness(block)
    cost = {}
    all_cost = F()
    for m, (kind, v) in offers.items():
        price = (
            v if kind == "delete" else insertion(block, rows, v, rates, fitted[v[0]])
        )
        # Round every proposed price up before any comparisons.
        a = F(-(-price * 10**15 // 1), 10**15)
        cost[m] = a
        all_cost += a
        print(
            "Boundary",
            m,
            kind,
            "upper",
            fmt(a),
            "cumulative",
            fmt(all_cost),
            "residual",
            fmt(residual(all_cost)) if all_cost <= TOL else "outside",
            flush=True,
        )
    require(
        cost[12396] + cost[12394] <= F(2, 10**6) and residual(F(2, 10**6), True) < 0,
        "the column at 67 is necessary",
    )
    require(sum(cost[m] for m in range(12394, FIRST)) <= F(4, 10**5), "three columns")
    for k, v, w in COSTS:
        require(
            sum(cost[m] for m in range(k, FIRST)) <= F(v, 10**6)
            and residual(F(v, 10**6)) < F(w, 10**6),
            "nearby packet budget",
        )
    print("PASS column estimates conditional on the seven-form premises at 12397")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-insert-") as path:
        run(Path(path), args.alternate)
