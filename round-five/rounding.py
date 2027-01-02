"""An indivisible old-row obstruction for the fixed round-three offers.

This tests the relaxation in ROUNDING.md. It neither realizes first
assignments by an actual cover nor restricts all possible methods.
"""

from argparse import ArgumentParser
from pathlib import Path
from math import prod
from tempfile import TemporaryDirectory
import sys, json, subprocess
from common import FOUR, PROOFS, F, check, text, library

sys.path.insert(0, str(FOUR))
from lowbits import analyze, labels, dot, observe, M

S = 1 << 60
K = 10001
BOX = 1 << 100
L1 = F(54, 1000)
MOVE = F(25, 1000)
ROUND = F(1, 10**18)


def moments(b, W):
    """Untruncated dyadic depth, crossed with the first trit."""
    retained = set(b.pool.old)
    entries = []
    for mask in range(b.size):
        odd = F(1, prod(p * p - 1 for j, p in enumerate(b.odd) if mask >> j & 1))
        locked = bool(mask & 1) or mask not in retained
        mean = 1 + int(locked)
        trit = 3 if mask & 1 else 1
        # Sum 4^-d and 2^-d over all d>=1, then take away short moduli.
        entries.append(
            [
                odd / 3,
                odd * (2 - mean) / 3,
                odd * (3 * trit - mean) / 3,
                odd * mean * (F(11, 12) * trit - F(mean, 3)),
            ]
        )
    for m in range(2, K, 2):
        twos = m & -m
        a = m // twos
        mask = 0
        for j, p in enumerate(b.odd):
            if not a % p:
                mask |= 1 << j
                while not a % p:
                    a //= p
        if a != 1:
            continue
        mean = 1 + int(bool(mask & 1) or mask not in retained)
        trit = 3 if mask & 1 else 1
        for j, n in enumerate(
            (1, 2 - mean, twos * trit - mean, mean * (min(twos, 8) * trit - mean))
        ):
            entries[mask][j] -= F(n, m * m)
    check(all(min(row) >= 0 for row in entries), "moment signs")
    return [
        F(sum(-(-v * w * w * BOX // 1) for v, w in zip(row, W, strict=True)), BOX)
        for row in zip(*entries, strict=True)
    ]


def tail(x):
    """Rational upper bound on exp(-x) for x>=0."""
    check(x >= 0, "tail argument")
    v = s = F(1)
    for k in range(1, 91):
        v *= x / k
        s += v
    return 1 / s


def prove_tails(b, W):
    q, parity, tree, v24 = moments(b, W)
    print(
        "Square sums upper",
        text(q, True),
        text(parity, True),
        "joint second moment upper",
        text(tree, True),
    )
    root = F(273, 10000)
    check(tree <= root**2 and L1 > root, "mean deviation")
    exp_joint = (L1 - root) ** 2 / (2 * q)
    exp_first = MOVE**2 / (2 * parity)
    check(exp_joint >= 57 and exp_first >= 109, "constant probability margins")
    risk = tail(F(57)) + 2 * tail(F(109))
    check(0 < risk < F(1, 10**24), "exceptional probability")
    print(
        "Whole binary tree and first trit, L1 ceiling",
        L1,
        "adjusted parity tolerance",
        MOVE,
    )
    # Additionally control the actual density of the old slots
    # on each of 24 cells, using the full nominal weights for that test.
    nominal = b.law(K)[0][-2] - b.law(K)[0][-1]
    check(nominal < F(1, 5) and W[0] > F(3, 4), "old capacity")
    check(2 * (F(3, 4) - 2 * nominal) ** 2 / (24**2 * q) >= 68, "old cells")
    risk += 24 * tail(F(68))
    check(risk < F(1, 10**24), "occupancy failure")
    print("Old nominal density on each of 24 cells at most 3/4")
    print("Total failure probability below 10^-24")
    # A separate selection imposes a lower bound on every raw cell
    # as well. The centered lower-tail summand is at most 2/K.
    t = F(58, 1000)
    check(t**2 / (2 * (v24 + F(2, K) * t / 3)) >= 16, "one-sided Bernstein exponent")
    fine = risk + 24 * tail(F(16))
    print(
        "Raw cell variance upper",
        text(v24, True),
        "with lower bounds on all 24 cells failure below",
        text(fine, True),
    )
    return risk, fine


def check_weights(b, W, older, later, z, first, q):
    check(
        older == b.pool.old and later == b.pool.later and len(q) == M, "pool and order"
    )
    mass = [F() for _ in range(M)]
    for t, row in enumerate(b.masses(K, 3)[1:]):
        for s, a in enumerate(row):
            i = b.pool.address[0][s] + t * b.width
            mass[i] += a * W[s]
    for i, budget in enumerate(mass):
        check(0 <= first[i] <= z[i] and F(z[i], S) <= budget, "old weight domination")
        if i % b.width == b.width - 1:
            check(q[i] == 0 and first[i] == z[i], "pool sign")
        else:
            check(q[i] == int(S * budget), "raw allowance")


def proof(folder, alt, b, W):
    bounds = analyze(folder, alt)
    x = observe.load(folder)
    older, later, q, z, first, *_ = json.loads((folder / "laws.json").read_text())
    check_weights(b, W, older, later, z, first, q)
    risk, fine = prove_tails(b, W)
    den, y = labels(older, later, z)
    adjusted = abs(dot(first, y, den))
    extras = (
        x["extra"] + x["replacement"] + x["emergency"] - min(x["emergency"], x["trit"])
    )
    base = 1 + x["gap"] - extras
    E = base - bounds[1]
    check(
        0 < E < 1 and 0 < risk < ROUND / (E + ROUND),
        "simultaneous positive probability",
    )
    check(
        x["cap"] >= L1
        and adjusted + MOVE <= x["adjusted"]
        and E + ROUND + adjusted + MOVE < x["cap"],
        "pressure",
    )
    check(bounds[1] - ROUND > F(1026, 1000), "method obstruction")
    print("Binary allowance upper after selection", text(E + ROUND, True))
    print(
        "Allowance plus adjusted parity upper",
        text(E + ROUND + adjusted + MOVE, True),
        "cap lower",
        text(x["cap"]),
    )
    print(
        "Relaxed endpoint lower with one label per old modulus", text(bounds[1] - ROUND)
    )
    other = F(1, 5 * 10**6)
    check(
        fine < other / (E + other)
        and x["cap"] >= F(58, 1000)
        and E + other + adjusted + MOVE < x["cap"],
        "strong selection",
    )
    print(
        "With every raw cell density at least its mean minus .058, endpoint lower",
        text(bounds[1] - other),
    )
    print(
        "PASS full nominal old weights, variable conditional shapes and flat later trits"
    )
    print(
        "Later words are fractional. Disjoint first assignments have not been imposed."
    )


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--direct", action="store_true")
    ap.add_argument("--reuse", type=Path, help="use locally captured round-four tables")
    ap.add_argument("--moments", action="store_true")
    opt = ap.parse_args()
    I, _ = library()
    b = I(43, PROOFS / "support43.txt")
    W = b.law(K)[0][::2][::-1]
    if opt.moments:
        prove_tails(b, W)
        return
    with TemporaryDirectory(prefix="whole-labels-") as d:
        f = opt.reuse or Path(d) / "captured"
        if not opt.reuse:
            cmd = [sys.executable, "-B", str(FOUR / "capture.py"), str(f)]
            if not opt.direct:
                cmd.append("--alternate")
            subprocess.run(cmd, check=True)
        proof(f, not opt.direct, b, W)


if __name__ == "__main__":
    main()
