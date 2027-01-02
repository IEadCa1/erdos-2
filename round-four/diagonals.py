"""Two-sided certificates for the diagonal-only optimization problem.

A run with --reuse checks the witnesses against files from an earlier
capture. Without --reuse the original six integer form checks run first.
"""

from pathlib import Path
from fractions import Fraction as F
from subprocess import run, PIPE
from tempfile import TemporaryDirectory
from argparse import ArgumentParser
from itertools import islice
from os import environ
import gzip

import observe
from observe import require, S
from capture import TRANSFER, driver, verify, capture

HERE = Path(__file__).resolve().parent
KINDS = ("first", "second", "third", "other", "auxiliary", "trit")
FORMS = (
    "digit1.txt",
    "digit2.txt",
    "digit3.txt",
    "upper.txt",
    "contrast/digit1.txt",
    "split-trit.txt",
)


def show(x, up=False, scale=10**16):
    v = -(-x * scale // 1) if up else x * scale // 1
    a, b = divmod(abs(v), scale)
    return ("-" if v < 0 else "") + str(a) + "." + str(b).zfill(len(str(scale)) - 1)


def compile_check(path):
    binary = path / "gram"
    run(
        [
            environ.get("CXX", "g++"),
            "-O3",
            "-std=c++17",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-ftrapv",
            str(HERE / "gram.cpp"),
            "-o",
            str(binary),
        ],
        check=True,
    )
    return binary


def trace(exe, path, body, d, floor, headers):
    h, r, b = headers
    require(len(d) == len(floor) == h and all(x >= 0 for x in floor), "input counts")
    head = "C90-gram-v1 %d %d %d\n" % headers
    text = head + "".join(f"{x} {y}\n" for x, y in zip(d, floor, strict=True))
    out = run(
        [str(exe), str(path)],
        input=text.encode("ascii") + body,
        stdout=PIPE,
        check=True,
    ).stdout.decode("ascii")
    header, amounts, a, z = out.splitlines()
    tag, *v = header.split()
    n, nn, power, dim, rank, scale = map(int, v)
    require(
        tag == "C90-trace-v1" and n in (h, h + 1) and (dim, rank, scale) == headers,
        "trace record",
    )
    raw, credit = map(int, amounts.split())
    pos, neg = [list(map(int, line.split())) for line in (a, z)]
    require(len(pos) == len(neg) == r and (h < n or not any(neg)), "border dimensions")
    return raw, credit, pos, neg, (n, nn, power)


def energy(exe, path, body, d, floor, headers):
    raw, credit, pos, neg, (n, nn, power) = trace(exe, path, body, d, floor, headers)
    b = headers[2]
    val = (
        F(raw + credit)
        - F(sum(x * x for x in pos), S << power)
        + F(sum(x * x for x in neg), S // 16384)
    )
    return max(F(0), F(val, b * b * S), F(sum(floor), S)), (n, nn, power)


def forms(exe, folder, f, prices, info):
    n, rank, b = 0, 0, 0
    results = []
    for j, (d, name, kind) in enumerate(zip(prices, FORMS, KINDS, strict=True)):
        n, rank, b = map(int, f.readline().split())
        require(n == len(d) and 0 < rank <= 128 and 0 < b < 1 << 19, "witness size")
        floor = (
            info["aux_floor"] if j == 4 else info["trit_floor"] if j == 5 else [0] * n
        )
        body = b"".join(islice(f, n))
        require(body.count(b"\n") == n, "missing witness rows")
        lo, shape = energy(exe, folder / name, body, d, floor, (n, rank, b))
        current = F(sum(d), S)
        if j == 4:
            current += F(info["aux_loss"], S)
        if j == 5:
            current += F(info["trit_loss"], S)
        require(0 <= lo <= current, "dual cannot exceed certificate price")
        results.append((current, lo))
        print(
            "Form",
            kind,
            *shape,
            "current upper",
            show(current, True),
            "minimum lower",
            show(lo),
            "potential saving upper",
            show(current - lo, True),
            flush=True,
        )
    require(not f.read().strip(), "excess trace data")
    return results


def recurrence(cap, first, credit):
    x = first
    for _ in range(4):
        x = max(F(), min(x, cap - credit + x * x / 4))
    return x


def bound(info, R):
    x = info
    pay = (
        F(x["main"] - x["fee"] - x["loss"], S)
        - x["Rcost"]
        + x["extra"]
        + x["replacement"]
    )
    baseline = 1 + x["gap"] - pay
    require(x["loss"] >= 0 and x["aux_loss"] >= 0, "existing rebates")
    require(
        sum(x["by_depth"]) + sum(x["net_delta"]) + x["extra_labels"] == x["main"],
        "reconcile contacts",
    )
    require(
        all(0 <= a <= b for a, b in zip(x["by_depth"], x["unthinned"], strict=True)),
        "offer ceiling",
    )
    full = F(x["aux_total"], S)
    cap = x["cap"]
    b = x["adjusted"]
    cut = x["cut"]
    require(
        b == recurrence(cap, x["first_cap"], full - R[4][0]), "first-contrast replay"
    )
    bmin = max(cut, recurrence(cap, x["first_cap"], full - R[4][1]))
    require(0 <= cut <= bmin <= b <= cap, "reduced contact allowance")

    def cost(j, upper, ordinary):
        a, rho = x["pressure_weights"][j]
        ends = (F(), cut) if j == 0 else (cut, upper)
        require(a > 0 and rho >= 0, "convex endpoint")
        fixed = x["pressure_fees"][j] - R[3 * j][0] + F(x["common"], S)
        return fixed + ordinary + max((a * t) ** 2 + rho * (cap - t) for t in ends)

    now = max(cost(i, b, R[3 * i][0]) for i in (0, 1))
    most = max(cost(i, bmin, R[3 * i][1]) for i in (0, 1))
    require(now >= most, "secant direction")
    price_trit = min(x["emergency"], x["trit"])
    increase = min(x["emergency"], x["trit"] + R[5][0] - R[5][1]) - price_trit
    later = sum(2**i * (R[i][0] - R[i][1]) for i in (1, 2))
    budget = now - most + later + increase + F(x["loss"], S)
    print("Original endpoint upper", show(baseline, True))
    print("First contrast lower on all candidate caps", show(bmin))
    print(
        "Maximum savings: parity cases",
        show(now - most, True),
        "two upper levels",
        show(later, True),
        "trit",
        show(increase, True),
        "old deficits",
        show(F(x["loss"], S), True),
    )
    print("All six diagonals, improvement at most", show(budget, True))
    print("Certified lower endpoint for diagonal-only family", show(baseline - budget))
    return baseline, budget


def analyze(folder, alt, tmp):
    route = "alternate" if alt else "direct"
    x = observe.load(folder)
    require(x["route_code"] == int(alt), "route")
    log = (folder / "confirmed.log").read_text()
    require(log == (TRANSFER / "logs" / (route + ".log")).read_text(), "transcript")
    src = TRANSFER / "prices" / (route + ".txt.gz")
    verify.checked(src, verify.COSTS[route])
    prices = driver.Transfer(src, route, folder).active
    exe = compile_check(tmp)
    with gzip.open(HERE / "witness" / f"gram{1 + int(alt)}.gz", "rb") as f:
        R = forms(exe, folder, f, prices, x)
    endpoint, budget = bound(x, R)
    require(
        ("Final endpoint upper " + show(endpoint, True)) in log.splitlines(),
        "accounting link",
    )
    require(endpoint - budget > 1, "insufficient obstruction")
    print("PASS", route, "diagonal obstruction at K=10001 (method limit only)")
    return endpoint, budget


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--reuse", type=Path)
    cli.add_argument("--alternate", action="store_true")
    args = cli.parse_args()
    with TemporaryDirectory(prefix="c90-dual-") as scratch:
        tmp = Path(scratch)
        folder = args.reuse or capture(tmp / "fresh", args.alternate)
        analyze(folder, args.alternate, tmp)
