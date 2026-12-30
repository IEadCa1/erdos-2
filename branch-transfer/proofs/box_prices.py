"""Conditional original divisor boxes on all supports in the band below 12397."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, F, build, prod, require
from count_cuts import UNIT, D, Initial, suffix, thresholds
from margin_band import COSTS, FIRST, residual
from mixed_axes import DEN, coefficients, up
from prefix import SupportTree

BOXES = (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 15, 16, 18, 20, 24, 30, 36, 60)


def prices(b):
    W = b.law(FIRST)[0][::2][::-1]
    q = [
        [up(DEN * W[i] * v) for i, v in enumerate(row)]
        for row in b.masses(FIRST, 3)[1:]
    ]
    old = [2 * a + 4 * c + 8 * d for a, c, d in zip(*q[:3])]
    true = b.masses(FIRST, 3)[1:]
    short = [
        W[i] * (2 * a + 4 * c + 8 * d) for i, (a, c, d) in enumerate(zip(*true[:3]))
    ]
    K, B = coefficients(b, W, short, False)
    tree = SupportTree(b, 2)
    tree.check(b)
    t7 = SupportTree(b, 3)
    t7.check(b)
    z = b.zeta(old)[::-1]
    out = []
    nested = F(1)
    for t in range(b.size):
        # On 3-hits the maximum marked price at 15 is bounded by
        # the constant support shift plus the three old levels.
        if t & 1:
            if t & 2:
                j = t ^ 3
                extra = sum(
                    (
                        a * (W[v | 3] - W[t])
                        + F(z[t] - z[v | 3], DEN * (b.odd[bit.bit_length() - 1] - 1))
                        for v, bit, a in tree.out(j)
                    ),
                    F(),
                )
            else:
                # The reverse-order cost is <= .01. The 7 transfer
                # on U has coefficient <= .04, including the 5-miss.
                extra = F(1, 100) + (F(1, 25) if t & 4 else 0)
        elif t & 2:
            j = t ^ 2
            extra = F(3, 2) * sum(
                (
                    a * (W[v | 2] - W[t] + F(z[t] - z[v | 2], DEN))
                    for v, bit, a in tree.out(j)
                ),
                F(),
            )
        else:
            extra = F(1, 100)
            if t & 4:
                extra += F(15, 8) * sum(
                    (a * (W[v | 4] - W[t]) for v, bit, a in t7.out(t ^ 4)), F()
                )
        require(0 <= extra <= F(1, 4), "coefficient shifted at odd axes")
        row = []
        for depth in (1, 2, 3, 4):
            if depth < 4:
                spent = sum(
                    a * (2 * q[0][i] + (q[1][i] << min(depth, 2)) + (q[2][i] << depth))
                    + d * (q[3][i] << depth)
                    for i, (a, d) in B[t].items()
                )
            else:
                spent = sum(a * old[i] for i, (a, d) in B[t].items())
            v = K[t] - extra - F(spent, DEN * DEN)
            row.append(max(0, int(v * D)))
            if t & 1:
                nested = min(nested, v)
        out.append(row)
    require(nested > 0 and len(out) == 8192, "hit floors")
    print(
        "Positive floors",
        *[sum(v > 0 for v in row) for row in zip(*out)],
        "of",
        len(out),
    )
    return out


def run(folder, alternate):
    b = Initial(43)
    probe = suffix(folder, alternate)
    costs = prices(b)
    d = thresholds(FIRST, probe, prod(F(p - 1, p) for p in b.odd))
    fees = []
    for k, a, y in COSTS:
        require(residual(F(a, D)) < F(y, D), "band estimate")
        fees.append(y * (UNIT // D))
    require(
        UNIT == 10**18 and D == 10**6 and FIRST == 12397 and COSTS[-1][0] == 12362,
        "shared truncation",
    )
    path = folder / "rows.txt"
    with path.open("w", encoding="ascii") as f:
        print(*fees, file=f)
        for row in costs:
            print(*row, file=f)
        for p, z in zip(probe, d):
            require(p[0] == z[0] and len(z[1]) == 106, "data")
            print(p[0], p[1], *z[1], file=f)
    prog = build(folder, "boxes", HERE / "box_counts.cpp")
    with path.open() as f:
        raw = check_output([str(prog)], stdin=f, cwd=folder, text=True)
    head, *rows = raw.strip().splitlines()
    require(tuple(map(int, head.split()[2:])) == BOXES and len(rows) == 70, "size")
    print(head)
    table = {}
    for j in range(10):
        info = rows[7 * j]
        fields = info.split()
        require(
            fields[:2] == ["Prefix", str(2 << j)] and int(fields[-1]) > 0,
            "positive prefix",
        )
        print(info)
        for h, ((k, _, _), cost) in enumerate(zip(COSTS, fees)):
            a, amount, count, *boxes = map(int, rows[7 * j + h + 1].split())
            require(
                a == 2 << j
                and amount == cost
                and count >= 0
                and len(boxes) == len(BOXES)
                and all(0 <= v <= boxes[0] for v in boxes),
                "structural conclusion",
            )
            table[k, a] = count, boxes
            print("Minimum", k, "agreement", a, "pairs", count, "boxes", *boxes)
    require(table[12394, 4][0] > 0, "nonzero joint applications")
    print("PASS conditional counts using the frontier and column band premises")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--alternate", action="store_true")
    with TemporaryDirectory(prefix="c90-mask-box-") as tmp:
        run(Path(tmp), p.parse_args().alternate)
