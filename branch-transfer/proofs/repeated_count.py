"""Integer count via a marked prime, repeated powers and compatible old rows.

Rebuild all prices at minimum 10001. No logs or prior numerical bounds are read.
The table over individual moduli can take about 4.1 GB of memory.
"""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, F, S, P, fmt, require, prod, build
from census import profile, census
from count_base import mass_table, scalar
from extended import LIMIT, COUNT
from old_packets import FLOOR, certificate
from rough import parts

STOP = 750000


def data(rows, group):
    """Match the price ranges in census.cpp or rough.cpp, then append the free suffix."""
    span = 400 if group else 200
    intervals = []
    holding = []
    for p, a, b in rows:
        if p > LIMIT:
            break
        require(10**6 % b == 0 and 0 < 2 * a < b, "rate grid")
        v = a * (10**6 // b)
        if p > STOP:
            require(not holding, "price list ended")
            intervals.append((p, v, 0))
            continue
        charge = p * v + 10**6 * (10000 // p + int(p <= 100))
        holding.append((p, v, charge))
        if p * span >= (span + 1) * holding[0][0] or p == 749993:
            hi = max(t for _, _, t in holding)
            intervals.extend((x, y, hi) for x, y, _ in holding)
            holding.clear()
    require(
        not holding
        and len(intervals) == COUNT == 114144
        and intervals[60226][0] == 749993
        and intervals[60227][0] > STOP
        and intervals[-1][0] == 1499977,
        "full comparison horizon",
    )
    return intervals


def gain(folder, exe, weights, bands, group, j):
    cost = (2 if group else 16) * (S >> (38 if group else 49))
    eta = prod((F(p - 1, p) for p in P), start=F(1))
    filename = folder / "savings.txt"
    with filename.open("w", encoding="ascii") as output:
        print(len(bands), int(group), cost, j, file=output)
        print(*(int(eta * w * S) for w in weights), file=output)
        for row in bands:
            print(*row, file=output)
    with filename.open("r", encoding="ascii") as source:
        raw = check_output([str(exe)], cwd=folder, stdin=source, text=True)
    *stats, v = map(int, raw.split())
    require(stats == [48366, 114144, 1499977, 135, 391] and 0 < v < S, "marked savings")
    print("Smooth roots, stages, last prime and suffix classes", stats)
    print("Net gain units", v, "lower", fmt(F(v, S), False), flush=True)
    return F(v, S)


def run(folder, objects):
    cfg, rows = profile()
    Q, _, weights, _ = mass_table()
    gap = scalar(folder, cfg, rows, Q, weights, deficit_floor=FLOOR) - Q[-1]
    print("Recomputed gap upper", fmt(gap))
    binary, _ = certificate()
    exe = build(folder, "gain", HERE / "marked_savings.cpp")
    for g in objects:
        name = "parts" if g else "rows"
        headers = data(rows, g)
        sums = (parts if g else census)(folder, rows, weights, STOP)
        scale = 1 << (38 if g else 49)
        for j in (2, 3):
            print(
                "Test",
                name,
                "degree",
                j + 1,
                "full price lower",
                fmt(sums[j + 1], False),
                flush=True,
            )
            delta = gain(folder, exe, weights, headers, g, j)
            margin = sums[j + 1] + delta + binary - gap
            need = -(-margin * scale // 1)
            print("Required", name, "at degree", j + 1, "at least", need, flush=True)
            require(
                need > 0 and F(need - 1, scale) < margin <= F(need, scale),
                "last integer",
            )
            if not g and j == 2:
                bound = 1 - margin + F(7 * 10**12, scale)
                print("Endpoint upper at seven trillion", fmt(bound), flush=True)
                require(bound < 1, "seven trillion")
    print("PASS marked repeated-power counts at minimum 10001")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--only", choices=["parts", "rows"])
    a = p.parse_args()
    with TemporaryDirectory(prefix="c90-marked-") as tmp:
        run(Path(tmp), [a.only == "parts"] if a.only else [True, False])
