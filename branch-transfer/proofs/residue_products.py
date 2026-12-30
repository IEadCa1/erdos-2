"""Require the same residue modulo m in a complete product of original moduli.

Each column has 3 through 19 rough prime factors. The eligible row factors
are multiples of m. Exact trials also count products with different agreed
residues in different rows.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
from subprocess import PIPE, Popen
from tempfile import TemporaryDirectory

from baseline import HERE, S, build, fmt, require
from census import prepare, profile
from extended import COUNT, LIMIT, evaluate_extended
from initial import STANDARD
from joint_count import upper
from shared_products import LOW, TRIALS, P, assess, hull, tariff
from three_active import check_matrix, issue, lower

SIZES = {2: 18, 3: 11, 4: 9, 5: 6, 6: 5, 7: 3, 8: 3, 9: 2, 10: 2, 12: 2, 15: 2}
VECTORS = {2: 16, 3: 12, 4: 11, 5: 8, 6: 8, 7: 6, 8: 6, 9: 5, 10: 5, 12: 5, 15: 4}


def mono(a, r, s):
    b, k = divmod(a, r)
    return r * comb(b, s) + k * comb(b, s - 1)


@lru_cache(maxsize=2400)
def grid(n, r, s):
    require(1 <= s <= n <= 28000 and r >= 1 and (s - 1) * r < n, "color occupancy")
    if s == 1:
        return tuple(min(S, x) for x in LOW)
    if r == 1:
        return tariff(n, s)
    q = comb(n, s)

    def nonnegative(i, t):
        return t * n * comb(i // r, s - 1) >= S * q

    # Check the minimizing integer by both adjacent differences.
    points = []
    j = n
    for t in LOW:
        if not nonnegative(n - 1, t):
            a = n
        else:
            l, h = r * (s - 1), j
            while l < h:
                i = (l + h) // 2
                if nonnegative(i, t):
                    h = i
                else:
                    l = i + 1
            j = a = l
        y = (S * (n - a) * q + t * n * mono(a, r, s)) // (n * q)
        require(
            0 <= y <= S
            and (not points or points[-1] <= y)
            and (a == n or nonnegative(a, t))
            and (
                a == 0
                or not nonnegative(a - 1, t)
                or n * t * comb((a - 1) // r, s - 1) == S * q
            ),
            "color minimum",
        )
        points.append(y)
    return tuple(points)


def trials(m, n):
    for r, cap in [(m, SIZES[m]), (1, VECTORS[m])]:
        for s in range(1 if r > 1 else 2, cap + 1):
            if (s - 1) * r >= n:
                break
            yield r, s


def compute(folder, program):
    books = defaultdict(list)
    with Popen([str(program)], cwd=folder, stdin=PIPE, stdout=PIPE, text=True) as proc:
        try:
            src, dest = proc.stdout, proc.stdin
            for line in (
                "Terminal stages 114144 last 1499977 bands 1073",
                "Smooth roots 4326835 classes 418 price cells 3091108",
            ):
                row = src.readline().strip()
                require(row == line, "full joint grid")
                print(row, flush=True)
            last = -1
            total = 0
            count = 0
            billing = 0
            for _ in range(418):
                key, g, pieces, W = src.readline().split()
                g, pieces, W = map(int, (g, pieces, W))
                require(
                    key == "Group"
                    and last < g
                    and 0 <= pieces <= 12 * len(SIZES)
                    and 0 < W <= S,
                    "class",
                )
                last = g
                total += W
                sums = Counter()
                before = (0, 0)
                for _part in range(pieces):
                    word, m, a, n, w = src.readline().split()
                    m, a, n, w = map(int, (m, a, n, w))
                    require(
                        word == "Slice"
                        and m in SIZES
                        and 1 <= a <= 12
                        and 1 <= n <= 28000
                        and 0 < w <= W
                        and before < (m, a),
                        "subclass",
                    )
                    before = m, a
                    count += 1
                    sums[m] += w
                    pairs = list(trials(m, n))
                    print(len(pairs), file=dest, flush=True)
                    for r, s in pairs:
                        billing += 1
                        print(r, s, *grid(n, r, s), file=dest, flush=True)
                        r0, s0, *rev = map(int, src.readline().split())
                        require(
                            (r, s) == (r0, s0)
                            and len(rev) == len(TRIALS)
                            and 0 <= rev[-1] <= rev[0] <= S
                            and rev == sorted(rev, reverse=True),
                            "color price trials",
                        )
                        lines = hull(rev, w)
                        if lines:
                            books[m, r, s].append(lines)
                require(all(x <= W for x in sums.values()), "eligible weights")
            dest.close()
            require(
                0 < total < 7 * S
                and src.readline().strip() == "Completed 12 212"
                and not src.read().strip()
                and proc.wait() == 0,
                "complete incidence kernel",
            )
            print("Subclasses", count, "tariff tables", billing, flush=True)
        except BaseException:
            if proc.poll() is None:
                proc.kill()
            raise
    return books


def evaluate(books, limit):
    results = {}
    for m, ceiling in SIZES.items():
        for r in (m, 1):
            for s in range(1, ceiling + 1 if r == m else VECTORS[m] + 1):
                if r == 1 and s == 1:
                    continue
                classes = books[m, r, s]
                # First find the greatest integral debit multiplier
                # still proving a strict comparison. Divide by the
                # number of possible colors or vectors at the very end.
                z, _ = assess(classes, limit)
                ways = m if r == m else m**s
                width = (z + ways - 1) // ways
                if not width:
                    continue
                debit = ways * (width - 1)
                gap = (
                    sum(max(0, max(y - debit * x for x, y in t)) for t in classes)
                    - limit * P
                )
                require(gap > 0, "strict color price")
                mode = "Uniform" if r == m else "By-row"
                print(
                    mode, "modulus", m, "rows", s, "columns", width, "strict units", gap
                )
                results[m, r, s] = width
    require(
        results[4, 4, 4] >= 1000
        and results[4, 4, 5] >= 50
        and results[2, 2, 8] >= 7000
        and results[3, 3, 5] >= 4000,
        "residue product thresholds",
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
    require(F(limit - 1, S) < base <= F(limit, S), "allowance rounding")
    print("Joint allowance upper", fmt(base), "integer ceiling", limit, flush=True)
    n, last = prepare(folder, rows, [min(1, v) for v in w], LIMIT)
    require((n, last) == (COUNT, 1499977), "all terminal stages")
    program = build(folder, "colored", HERE / "residue_products.cpp")
    evaluate(compute(folder, program), limit)
    print("PASS complete products with prescribed residue agreement at minimum 10001")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="c90-colored-products-") as tmp:
        run(Path(tmp))
