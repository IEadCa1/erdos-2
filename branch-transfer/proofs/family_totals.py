"""Deduce simultaneous lower bounds on the order statistics of family sizes."""

from argparse import ArgumentParser
from math import comb
from pathlib import Path

from baseline import S, require
from full_rows import tests

LIMIT = 81450123175714708 * S


def curve(records, m):
    counts = sorted(
        ((c, b) for (p, _d, b), c in records.items() if p % m == 0), reverse=True
    )
    pos = 0
    floor = 0
    for n in range(counts[0][0], 0, -1):
        while pos < len(counts) and counts[pos][0] >= n:
            floor = max(floor, counts[pos][1])
            pos += 1
        yield floor


def analyze(lines):
    good = set(tests())
    out = {}
    for line in lines:
        if not line.startswith("Divisor "):
            continue
        parts = line.split()
        require(
            len(parts) == 14
            and parts[2:7:2] == ["lower", "copies", "families"]
            and parts[8:11] == ["one", "fewer", "leaves"]
            and parts[12] == "remaining",
            "family row",
        )
        m, d, b, c = map(int, parts[1:8:2])
        left = int(parts[11])
        right = int(parts[13])
        require(
            (m, d, b) in good
            and (m, d, b) not in out
            and c > 0
            and 0 <= right <= LIMIT < left,
            "threshold record",
        )
        out[m, d, b] = c
    require(lines[-1].startswith("PASS identical labels"), "missing full check")
    return out


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument(
        "file",
        nargs="?",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "logs" / "full-rows.log",
    )
    args = p.parse_args()
    table = analyze(args.file.read_text().splitlines())
    for d in (1, 2, 3, 4, 6, 8, 12):
        values = list(curve(table, d))
        require(values == sorted(values), "order statistic")
        a = sum(values)
        b = sum(comb(i, 2) for i in values)
        print(
            "Multiple",
            d,
            "families",
            len(values),
            "largest",
            values[-1],
            "members",
            a,
            "pairs",
            b,
        )
        if d == 1:
            require(a >= 56992134 and b >= 118544216109325, "all smooth parts")
        if d == 4:
            require(a >= 40622 and b >= 90983565, "multiples of four")
    print("PASS simultaneous consequences of the repeated-residue counts")


if __name__ == "__main__":
    main()
