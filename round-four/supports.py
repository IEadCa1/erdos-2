"""Extra balanced binary digits for the all-control obstruction.

The reference proof through 43 used only the parity. The new witness
selects old populations by their LEAST odd prime and a minimum depth.
"""

from fractions import Fraction as F
from math import prod
from pathlib import Path
import sys

from observe import require

PROOFS = Path(__file__).resolve().parents[1] / "branch-transfer" / "proofs"
sys.path.insert(0, str(PROOFS))
from mixed_limit import Initial, SupportTree, setup, complete_weights

CUTOFF = 10001
BLOCK = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)
UNIT = 1 << 53


def transformed(block, x):
    # D in LIMIT.md, section 8.2. The same expansion on both sides of 3.
    tree = SupportTree(block, 1)
    tree.check(block)
    y = [v + sum(c * (v - x[u]) for u, bit, c in tree.out(t)) for t, v in enumerate(x)]
    for t in range(0, len(y), 2):
        y[t] = (3 * y[t] - y[t + 1]) / 2
    return y


def sign_bounds(p, lower, mass):
    """Exact admissible old mean and later bias at a single depth."""
    require(p >= 5 and lower > 0 and mass > 0, "positive depth budget")
    take = min(F(1), F(p + 1, p * p) * lower / mass)
    bias = F(1, p - 1)
    ratio = F(2 * p - 1, (p - 1) ** 2)
    link = 1 / ((p - 1) * ratio)
    share = ratio / (1 + ratio)
    zlo = -take * mass / (share * lower)
    zhi = bias / ratio
    require(
        -1 <= zlo <= zhi <= 1
        and 1 + zlo >= link * (1 - bias)
        and 1 - zhi >= link * (1 + bias),
        "two child signs",
    )
    return take, bias, (lower - take * mass) / 2


def increments(block, levels, q, edge):
    n, Q, W, old, _, allowance, K, R, H = setup(block)
    require(block.primes == BLOCK and 1 <= levels <= len(block.odd), "marker sequence")
    require((Q[-1], allowance) == (q, edge), "identical old budget")
    require(
        all(K[i] <= K[i | 1 << j] for j in range(len(block.odd)) for i in range(n)),
        "K monotonicity",
    )
    a0 = sum(old[1::2])
    left = (q + edge) / 2
    require(F(5, 9) * left * F(4, 5) > a0, "first two bias cases")
    lower = (left - a0) / 2
    sums = H.copy()
    changed = [[F()] * n for _ in range(levels + 1)]
    for j, p in enumerate(block.odd[1:levels], 1):
        bit = 1 << j
        raw = block.masses(CUTOFF, j)[-1]  # e>=j+1
        bag = [
            w * value if i & (-i) == bit else F()
            for i, (w, value) in enumerate(zip(W, raw, strict=True))
        ]
        require(
            all(x <= y for x, y in zip(bag, old, strict=True)), "old contribution cap"
        )
        mass = sum(bag)
        take, bias, following = sign_bounds(p, lower, mass)
        coeff = transformed(block, block.zeta(bag)[::-1])
        require(
            min(coeff) >= 0 and all(not x for i, x in enumerate(coeff) if i & bit),
            "nonnegative projected marker",
        )
        for i, v in enumerate(coeff):
            sums[i] += v
            price = take * bias * v
            changed[j][i] -= price
            for e in range(j + 1, levels + 1):
                changed[e][i] += price
        print(
            "Digit",
            j + 1,
            "prime",
            p,
            "old mean lower in millionths",
            int(take * 10**6),
            "prefix allowance lower in trillionths",
            int(lower * 10**12),
        )
        lower = following
    require(
        lower > 0 and all(r + y <= k for r, y, k in zip(R, sums, K, strict=True)),
        "no circular use of the full coefficient",
    )
    return changed


def cases(levels=13):
    b = Initial(43)
    q, edge, raw = complete_weights(b)
    change = increments(b, levels, q, edge)
    eta = prod(F(p - 1, p) for p in BLOCK)
    for d, lam, base, offset in raw:

        def weight(e, i):
            return int((base[2 * i + int(e > 0)] + change[e][i]) * eta * UNIT)

        rows = [[weight(e, i) for i in range(b.size)] for e in range(levels + 1)]
        require(
            all(0 < min(row) <= max(row) < UNIT for row in rows),
            "strictly positive starting coefficients",
        )
        yield d, lam, q + edge - offset, rows


def write_inputs(target, rows):
    require(
        len(rows) >= 2 and all(len(z) == 8192 for z in rows), "initial weight table"
    )
    with (target / "weights.txt").open("w", encoding="ascii") as dst:
        print(len(rows) - 1, len(rows[0]), file=dst)
        for row in rows:
            print(*row, file=dst)
    data = (PROOFS / "reference41.txt").read_text(encoding="ascii").split()
    require(len(data) == 16329, "reference through 179999")
    (target / "reference.txt").write_text(" ".join(data[1:]) + "\n", encoding="ascii")
