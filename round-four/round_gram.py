"""Optional: archive row directions from transfer-10001/fit_diagonal.py.

The integer checker reads the output as arbitrary suggestions.
"""

import argparse
from pathlib import Path
import gzip
import numpy as np


def encode(x, b):
    if x.ndim != 2 or not np.isfinite(x).all() or not (1 <= b < 2**19):
        raise ValueError("source")
    norms = np.linalg.norm(x, axis=1)
    normal = x / np.maximum(1.0, norms[:, None])
    y = np.rint(normal * b).astype(np.int64)
    # Inward rounding on the largest coordinate suffices; use integer
    # comparisons to check the resulting Euclidean ball.
    for row in y:
        while int(row @ row) > b * b:
            j = np.argmax(abs(row))
            row[j] -= int(np.sign(row[j]))
    return (
        " ".join(map(str, (*y.shape, b)))
        + "\n"
        + "\n".join(" ".join(map(str, row)) for row in y)
        + "\n"
    )


def pack(folder, out, scale):
    with (
        out.open("xb") as target,
        gzip.GzipFile(
            filename="", mode="wb", fileobj=target, mtime=0, compresslevel=6
        ) as f,
    ):
        for i in range(6):
            with np.load(folder / f"work-{i}.npz", allow_pickle=False) as data:
                f.write(encode(data["x"], scale).encode("ascii"))
    print(out, out.stat().st_size)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--scale", default=65535, type=int)
    args = p.parse_args()
    pack(args.source, args.output, args.scale)
