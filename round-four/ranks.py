"""A second, continuous method limit. See DIAGONALS.md.

The early schedule, auxiliary and trit tests and all non-rank prices
are fixed. The deeper rank rates, the two interval rank rates, the
return of the raw parity, and all four main diagonals may move.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
from math import isqrt
import gzip

from adaptive import optimizer
from capture import Copy, HERE, driver
from observe import S, require
from diagonals import show, compile_check, trace, FORMS
from retune import DEEP, BORDER, LATE_PARITY, DATA, replay
import sys

EPS = F(1, 10**16)
LIMIT = 256
RHO = F(13, 1024)
CUT = F(17, 4000)


def line(text, title):
    rows = [l[len(title) :].strip() for l in text.splitlines() if l.startswith(title)]
    require(len(rows) == 1, title)
    return rows[0].split()


def original(log, prices):
    # Every fmt in the five displayed upper bounds uses the ceiling.
    final = F(line(log, "Final endpoint upper")[0])
    loss = F(line(log, "Deficit adjustment upper")[0])
    b, r, r1 = map(F, line(log, "New simultaneous contrast caps upper"))
    a = F(line(log, "Common signed measure, negative")[-1])
    require(r == r1 and CUT < b - EPS <= b <= r - EPS < 1, "balance boxes")
    low = F(line(log, "Interval 1 endpoints")[-1])
    high = F(line(log, "Interval 2 endpoints")[-1])
    require(high - EPS > low, "which interval is charged")
    # Remove the placeholder parity square from the combined rank cost.
    price = a - (F(9, 8) * (b - EPS)) ** 2
    price += max((LATE_PARITY * t) ** 2 + RHO * (r - t) for t in (CUT, b))
    price += F(sum(sum(prices[j]) * u for j, u in ((1, 2), (2, 4), (3, 1))), S)
    require(0 <= loss < price < 1, "reference price")
    return final - EPS - loss - price, r - EPS, b - EPS, final


def witness(exe, folder, prices, f):
    rows = []
    for j in (1, 2, 3):
        k, size = map(int, f.readline().split())
        require(k == j and 1 <= size <= 10, "candidate group")
        rate = DEEP[j - 1] if j < 3 else LATE_PARITY
        d = prices[j]
        for pos in range(size):
            h, n, b = map(int, f.readline().split())
            require(
                h == len(d) and 1 <= n <= 128 and 1 <= b < 1 << 19,
                "candidate directions",
            )
            body = b"".join(islice(f, h))
            require(body.count(b"\n") == h, "witness length")
            raw, _, positive, negative, (dim, _, power) = trace(
                exe, folder / FORMS[j], body, d, [0] * h, (h, n, b)
            )
            require(dim == h + int(j == 3), "rank shape")
            intercept = F(raw, S * b * b)
            slope = F(sum(x * x for x in positive), (S * S * b * b) << power) / rate**2
            back = F()
            if j == 3:
                # Compare two downward roundings of each original integer.
                num = BORDER.numerator
                require(
                    all(x % num == 0 for x in negative) and BORDER.denominator <= LIMIT,
                    "border units",
                )
                v = [x // num * 256 * BORDER.denominator for x in negative]
                margin = max(0, isqrt(sum(x * x for x in v)) - h * 256 * LIMIT * b)
                back = F(margin**2, 4 * S * S * b * b)
            require(
                intercept - rate**2 * slope + BORDER**2 * back <= F(sum(d), S),
                "weak duality",
            )
            print(
                "Form",
                j,
                "witness",
                pos + 1,
                "constant",
                show(intercept),
                "rank coefficient",
                show(-slope),
                "return coefficient",
                show(back),
            )
            rows.append((j, intercept, slope, back))
    require(not f.read().strip(), "spurious directions")
    return rows


def combine(rows, r, b):
    # Use only the second parity interval. The first may have arbitrary
    # nonnegative cost since the larger of the two totals is charged.
    top = len(rows)
    scale = {1: 2, 2: 4, 3: 1}
    objective = [scale[j] * a for j, a, e, z in rows] + [-RHO * (b - CUT)]
    A = [({i: 1 for i, (j, *_) in enumerate(rows) if j == k}, F(1)) for k in (1, 2, 3)]
    A.append(({top: F(1)}, F(1)))
    row = {i: e for i, (j, a, e, z) in enumerate(rows) if j == 3}
    row[top] = CUT**2 - b**2
    A.append((row, CUT**2))
    for k in (1, 2):
        row = {
            i: scale[j] * e if j == k else -z / (1 << k)
            for i, (j, a, e, z) in enumerate(rows)
            if j == k or j == 3
        }
        A.append((row, r * r / (1 << (k + 2))))
    val, x, _ = optimizer()(objective, A)
    # We need feasibility and the achieved value only.
    require(
        len(x) == top + 1
        and min(x) >= 0
        and all(sum(a * x[j] for j, a in row.items()) <= v for row, v in A),
        "mixture",
    )
    require(
        sum(a * v for a, v in zip(objective, x, strict=True)) == val, "mixture value"
    )
    print(
        "Positive mixture terms",
        sum(t > 0 for t in x[:-1]),
        "upper endpoint weight",
        show(x[-1]),
    )
    return RHO * (r - CUT) + val


def analyze(folder, log, archive, tmp, alt):
    name = "alternate" if alt else "direct"
    require(
        log == (HERE / "logs" / ("ranks-" + name + ".log")).read_text(),
        "archived replay link",
    )
    prices = driver.Transfer(DATA / "price" / (name + ".txt.gz"), name, folder).active
    base, r, b, end = original(log, prices)
    exe = compile_check(tmp)
    with gzip.open(archive, "rb") as inp:
        rows = witness(exe, folder, prices, inp)
    result = base + combine(rows, r, b)
    require(1 < result <= end, "consistency")
    print("Retuned endpoint upper", show(end, True))
    print("Continuous rank and diagonal family lower", show(result))
    print("Further savings at most", show(end - result, True))
    print("PASS", name, "rank-price obstruction in the specified family")
    return result


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--direct", action="store_true")
    p.add_argument("--reuse", type=Path)
    p.add_argument("--archive", type=Path)
    opt = p.parse_args()
    alt = not opt.direct
    route = "alternate" if alt else "direct"
    archive = opt.archive or HERE / "witness" / "rank-both.gz"
    with TemporaryDirectory(prefix="c90-rank-test-") as name:
        tmp = Path(name)
        folder = opt.reuse or tmp / "fresh"
        if not opt.reuse:
            out = Copy(sys.stdout)
            with redirect_stdout(out):
                replay(folder, alt)
            log = "".join(out.rows)
        else:
            log = (HERE / "logs" / ("ranks-" + route + ".log")).read_text()
        analyze(folder, log, archive, tmp, alt)
