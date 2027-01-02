"""Small helpers for exact local tests and the archived K = 10001 data."""

from fractions import Fraction as F
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FOUR = ROOT / "round-four"
PROOFS = ROOT / "branch-transfer" / "proofs"
UNIT = 1 << 64


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def text(x, up=False, n=16):
    q = F(x)
    scale = 10**n
    a = -(-q * scale // 1) if up else q * scale // 1
    return (
        ("-" if a < 0 else "")
        + str(abs(a) // scale)
        + "."
        + str(abs(a) % scale).zfill(n)
    )


def library():
    for p in (FOUR, PROOFS):
        if str(p) not in sys.path:
            sys.path.insert(0, str(p))
    from initial import Initial
    from supports import sign_bounds

    return Initial, sign_bounds


def marked_means(block, w, k):
    # All thirteen parameters are those in the round-four obstruction.
    check(k == 10001 and block.last == 43, "marker specification")
    _, bounds = library()
    odd, even = block.masses(k, 0)
    q = block.law(k)[0][-1]
    discount = sum(a * b for a, b in zip(even, block.zeta(even)[::-1])) / 2
    a0 = sum(a * b for a, b in zip(even[1::2], w[1::2]))
    low = ((q + discount) / 2 - a0) / 2
    means = [F(1)]
    for j, p in enumerate(block.odd[1:], 1):
        bag = block.masses(k, j)[-1]
        mark = sum(w[i] * bag[i] for i in range(1 << j, len(w), 2 << j))
        take, _, low = bounds(p, low, mark)
        means.append(take)
    return tuple(means)
