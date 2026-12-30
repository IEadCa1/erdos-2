"""Complete rectangles in the set of original moduli at minimum 10001.

The columns have different rough parts. The same smooth row factors
are used throughout a rectangle. Each row factor divides one common
smooth integer <= 10^13. The counts refer to the original list.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, isqrt
from pathlib import Path
from subprocess import PIPE, Popen
from tempfile import TemporaryDirectory

from baseline import HERE, S, build, fmt, require
from census import prepare, profile
from extended import COUNT, LIMIT, evaluate_extended
from initial import STANDARD
from joint_count import upper
from three_active import check_matrix, issue, lower

H = 212
P = 1 << 120
SIZES = (
    1,
    2,
    3,
    4,
    5,
    6,
    8,
    10,
    12,
    15,
    16,
    20,
    24,
    25,
    30,
    32,
    36,
    38,
    39,
    40,
    41,
    42,
    43,
    44,
    45,
    48,
    50,
    52,
    56,
    60,
    64,
)
TRIALS = range(0, H + 1, 2)


def fourth(x):
    y = isqrt(isqrt(x))
    require(y**4 <= x < (y + 1) ** 4, "lower fourth root")
    return y


def upper_rate(k):
    n = P**4 >> k
    a = fourth(n)
    u = a + int(a**4 < n)
    require((u - 1) ** 4 << k < P**4 <= u**4 << k, "upper rate")
    return u


LOW = tuple(fourth(1 << (240 + w)) for w in range(-H, H + 1))
HIGH = tuple(upper_rate(k) for k in TRIALS)


@lru_cache(maxsize=1800)
def tariff(n, s):
    """Compute the lower price as min of n+1 affine functions.

    The minimizing occupancy can only decrease as the price increases.
    Adjacent differences use Pascal's identity and are nondecreasing.
    """
    require(1 <= s <= n <= 28000, "tariff dimensions")
    q = comb(n, s)
    row = []
    j = n
    for x in LOW:
        if x * s <= S:
            a = n
        else:
            l, r = s - 1, j
            while l < r:
                i = (l + r) // 2
                if x * n * comb(i, s - 1) < S * q:
                    l = i + 1
                else:
                    r = i
            j = a = l
        value = (S * (n - a) * q + x * n * comb(a, s)) // (n * q)
        require(
            0 <= value <= S
            and (not row or value >= row[-1])
            and (a == n or x * n * comb(a, s - 1) >= S * q)
            and (a == 0 or x * n * comb(a - 1, s - 1) <= S * q),
            "minimum at adjacent integers",
        )
        row.append(value)
    return tuple(row)


def hull(values, w):
    """Keep an upper envelope of trial lines. Every kept line is valid."""
    points = []
    for j, y in reversed(list(enumerate(values))):
        if not y:
            continue
        candidate = (HIGH[j] * w, y * P)
        if points and candidate[1] <= points[-1][1]:
            continue
        while len(points) >= 2:
            x, z = points[-2:]
            if (candidate[1] - z[1]) * (z[0] - x[0]) < (z[1] - x[1]) * (
                candidate[0] - z[0]
            ):
                break
            points.pop()
        points.append(candidate)
    return points


def compute(folder, prog):
    tables = defaultdict(list)
    with Popen([str(prog)], cwd=folder, stdin=PIPE, stdout=PIPE, text=True) as proc:
        try:
            src, dest = proc.stdout, proc.stdin
            for expected in (
                "Terminal stages 114144 last 1499977 bands 1073",
                "Smooth roots 4326835 classes 418 price cells 3091108",
            ):
                msg = src.readline().strip()
                require(msg == expected, "same exposure classes")
                print(msg, flush=True)
            last = -1
            total = 0
            for _ in range(418):
                label, g, t, w = src.readline().split()
                g, t, w = map(int, (g, t, w))
                require(
                    label == "Group" and g > last and 1 <= t <= 28000 and 0 < w <= S,
                    "ordered class",
                )
                last = g
                total += w
                print(len(SIZES), file=dest)
                for s in SIZES:
                    if s > t:
                        print(s, file=dest)
                        continue
                    print(s, *tariff(t, s), file=dest, flush=True)
                    amounts = []
                    for mode in range(4):
                        size, index, *prices = map(int, src.readline().split())
                        require(
                            size == s
                            and index == mode
                            and len(prices) == len(TRIALS)
                            and prices == sorted(prices, reverse=True)
                            and 0 <= prices[-1] <= prices[0] <= S,
                            "full decreasing trial vector",
                        )
                        if mode & 1:
                            require(
                                all(x >= y for x, y in zip(prices, amounts[mode - 1])),
                                "square contribution",
                            )
                        if mode & 2:
                            require(
                                all(x <= y for x, y in zip(prices, amounts[mode - 2])),
                                "degree restriction",
                            )
                        amounts.append(prices)
                        data = hull(prices, w)
                        if data:
                            tables[s, mode].append(data)
                dest.flush()
            dest.close()
            require(0 < total < 7 * S, "smooth first moment")
            require(
                src.readline().strip() == "Done 32 212" and not src.read().strip(),
                "end of listings",
            )
            require(proc.wait() == 0, "terminal kernel")
        except BaseException:
            if proc.poll() is None:
                proc.kill()
            raise
    return tables


def assess(classes, limit):
    def test(b):
        return (
            sum(max(0, max(y - b * x for x, y in opts)) for opts in classes) - limit * P
        )

    if test(0) <= 0:
        return 0, 0
    lo, hi = 0, 1
    while test(hi) > 0:
        hi *= 2
    while lo + 1 < hi:
        k = (lo + hi) // 2
        if test(k) > 0:
            lo = k
        else:
            hi = k
    margin = test(lo)
    require(lo + 1 == hi and margin > 0 >= test(hi), "strict comparison on trials")
    return hi, margin


def run(folder):
    params, rows = profile()
    rates = folder / "control.txt"
    rates.write_text(" ".join(map(str, params["deltas_num"])), encoding="ascii")
    tables = evaluate_extended(folder, 10001, False, STANDARD, rates)
    p, eps, e, w = issue(folder, tables)
    check_matrix(folder)
    base = upper(tables, w) - lower(p, eps, e)
    limit = -(-S * base // 1)
    require(F(limit - 1, S) < base <= F(limit, S), "allowance rounding")
    print("Joint allowance upper", fmt(base), "integer ceiling", limit, flush=True)
    n, last = prepare(folder, rows, [min(1, v) for v in w], LIMIT)
    require((n, last) == (COUNT, 1499977), "all terminal primes")
    prog = build(folder, "products", HERE / "shared_products.cpp")
    answer = compute(folder, prog)
    bounds = {}
    for mode in (1, 0, 3, 2):
        previous = None
        for s in SIZES:
            count, gap = assess(answer[s, mode], limit)
            require(previous is None or count <= previous, "nested row trials")
            previous = count
            bounds[s, mode] = count
            if count:
                print(
                    "Degree",
                    3 + (mode >> 1),
                    "square",
                    mode & 1,
                    "rows",
                    s,
                    "columns",
                    count,
                    "strict units",
                    gap,
                )
    require(
        bounds[8, 1] >= 150 * 10**6
        and bounds[20, 1] >= 10**6
        and bounds[42, 1] >= 42
        and bounds[40, 0] >= 40,
        "rectangle thresholds",
    )
    print("PASS full products with common smooth row factors at minimum 10001")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="c90-product-rows-") as work:
        run(Path(work))
