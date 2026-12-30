"""Find sparse rational laws for PAIR_REPAIR.md. The verifier does not import SciPy."""

import gzip
import json
import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "proofs"))
from pair_repair import moment, read, rest, shapes, target, verify


@lru_cache(maxsize=32)
def vertices(a, b, u, v):
    rows = []
    for x, y in ((1, 1), (1, -1), (-1, 1)):
        for i in range(a + 1):
            for j in range(b + 1):
                S = u + v * x + 2 * i - a - 2 * j + b
                if abs(S) > 2:
                    continue
                for U in range(-i, i + 1, 2):
                    for V in range(-j, j + 1, 2):
                        if abs(1 + (x == 1) * y + U + V) != (S == 0):
                            continue
                        for W in range(-(a - i), a - i + 1, 2):
                            for Z in range(-(b - j), b - j + 1, 2):
                                if abs((x == -1) + W + Z) != (S == 0):
                                    continue
                                pattern = x, y, i, j, U, V, W, Z
                                rows.append((pattern, moment(a, b, pattern)))
    return rows


def coefficients(key):
    a, b = key[:2]
    mat = np.array(
        [[6, 0, 0, 0], [-11, 18, -9, 2], [6, -15, 12, -3], [-1, 3, -3, 1]],
        dtype=np.int64,
    )
    raw = np.zeros((4, 4, 17), dtype=np.int64)
    for i in range(4 if a >= 4 else 1):
        for j in range(4 if b >= 4 else 1):
            raw[i, j] = np.subtract(target(key, 4 * i, 4 * j), rest(key, 4 * i, 4 * j))
    if a < 4:
        raw[:, :, :] = raw[0:1, :, :]
    if b < 4:
        raw[:, :, :] = raw[:, 0:1, :]
    coeff = np.einsum("ij,kl,jlt->ikt", mat, mat, raw)
    for i in range(4):
        for j in range(4):
            c = coeff[i, j]
            if c.any():
                den = 36 * 4 ** (i + j)
                if i + j > 3 or (c % den).any() or c[0] <= 0:
                    raise ValueError("unexpected interpolation")
                yield i, j, (c // den).tolist()


def rational(values, rhs):
    width = len(values)
    a = [[F(v) for v in row] for row in zip(*values, rhs)]
    for k in range(width):
        i = next(i for i in range(k, len(a)) if a[i][k])
        a[i], a[k] = a[k], a[i]
        s = a[k][k]
        a[k] = [x / s for x in a[k]]
        for i in range(len(a)):
            if i != k and a[i][k]:
                s = a[i][k]
                a[i] = [x - s * y for x, y in zip(a[i], a[k])]
    if any(row[-1] for row in a[width:]) or min(row[-1] for row in a[:width]) <= 0:
        raise ArithmeticError("unsupported linear-programming basis")
    return [row[-1] for row in a[:width]]


def find(rows, rhs):
    data = np.array([row for _, row in rows]).T
    rng = np.random.default_rng(42)
    for attempt in range(8):
        C = np.arange(len(rows)) if attempt == 0 else rng.random(len(rows))
        out = linprog(C, A_eq=data, b_eq=rhs, bounds=(0, None), method="highs")
        if not out.success:
            raise ArithmeticError(out.message)
        basis = np.flatnonzero(out.x > 1.0e-8)
        try:
            coeff = rational([rows[i][1] for i in basis], rhs)
        except (ArithmeticError, StopIteration):
            continue
        return [[*rows[i][0], p.numerator, p.denominator] for i, p in zip(basis, coeff)]
    raise ArithmeticError("no exact positive basis found")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    path = parser.parse_args().output
    if path.exists() or path.suffix != ".gz":
        parser.error("choose a fresh .json.gz output")
    points = []
    for key in shapes():
        for i, j, rhs in coefficients(key):
            cell = find(vertices(*key[:4]), rhs)
            points.append([*key, i, j, cell])
    with (
        path.open("xb") as raw,
        gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0) as stream,
    ):
        stream.write(
            json.dumps(
                {"version": "signed-entries-1", "blocks": points}, separators=(",", ":")
            ).encode()
        )
    print("Verified blocks, atoms, grids", *verify(read(path)))


if __name__ == "__main__":
    main()
