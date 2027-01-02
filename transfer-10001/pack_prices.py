"""Convert the six diagonal files to one input for the integer replay."""

import argparse
import gzip
from pathlib import Path

from driver import SIZES, TITLE, demand


def pack(source, route, target):
    raw = [TITLE + " " + route + "\n"]
    for i, n in enumerate(SIZES):
        seq = list(
            map(int, (source / f"prices-{i}.txt").read_text(encoding="ascii").split())
        )
        demand(len(seq) == n and 0 < min(seq) <= max(seq) < 1 << 49, "diagonal range")
        raw.append(" ".join(map(str, seq)) + "\n")
    target.mkdir(parents=True, exist_ok=True)
    with (
        (target / (route + ".txt.gz")).open("xb") as f,
        gzip.GzipFile(
            filename="", fileobj=f, mode="wb", mtime=0, compresslevel=6
        ) as out,
    ):
        out.write("".join(raw).encode("ascii"))
    print("Packed", route, len(SIZES), "ordinary vectors", sum(SIZES), "integers")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("route", choices=("direct", "alternate"))
    p.add_argument("target", type=Path)
    a = p.parse_args()
    pack(a.source, a.route, a.target)
