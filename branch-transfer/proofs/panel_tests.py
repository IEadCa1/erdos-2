"""Independent tests for the bounded integer panel checker.

The reference does immediate rank-one updates using unbounded Python
integers. It keeps neither the implementation's panel layout nor its
permutation assumptions.
"""

from math import isqrt
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from baseline import HERE, S, build, require

RATE = 65536
LIMIT = 1 << 61


def reference(d, u, r, edges):
    n = len(d)
    den = S << r
    factors = []
    for x, h in zip(d, u):
        f = 1
        while (x + (h * h + den - 1) // den) * (2 * f) ** 2 <= LIMIT:
            f *= 2
        factors.append(f)
    w = [v * f // (1 << (r // 2)) for v, f in zip(u, factors)]
    A = [[w[i] * w[j] // (S << (r % 2)) for j in range(i + 1)] for i in range(n)]
    for i, x in enumerate(d):
        A[i][i] += x * factors[i] ** 2 - 5 * n
    for i, j, x in edges:
        A[j][i] += x * factors[i] * factors[j]
    if max(abs(v) for row in A for v in row) > LIMIT:
        return None
    piv = []
    for k in reversed(range(n)):
        entry = A[k][k]
        if entry <= 0:
            return None
        piv.append(entry)
        if not k:
            continue
        root = isqrt(entry * RATE // (RATE + 1))
        if not root:
            return None
        z = []
        for v in A[k][:k]:
            # Minimize the distance to the chosen multiple. At a
            # midpoint choose the one farther away from zero.
            q, rem = divmod(abs(v), root)
            x = (q + (2 * rem >= root)) * (1 if v > 0 else -1)
            require(2 * abs(v - x * root) <= root, "nearest multiple")
            z.append(x)
        for i in range(k):
            for j in range(i + 1):
                A[i][j] -= z[i] * z[j]
            A[i][i] -= k * RATE // 4
            if A[i][i] <= 0:
                return None
    return min(piv), sum(piv) % (1 << 64)


def encode(d, u, r, edges):
    rows = [(len(d), len(edges), r), d, u, *edges]
    return "\n".join(" ".join(map(str, q)) for q in rows) + "\n"


def sample(n, rng):
    r = rng.randrange(17)
    scale = [1 << rng.randrange(2, 17) for _ in range(n)]
    entries = []
    d = [rng.randint(20, 60) * k * k for k in scale]
    u = [
        k * rng.randrange(1 << 13, 1 << 34) if rng.randrange(4) > 0 else 0
        for k in scale
    ]
    # Off-diagonal signs of both kinds, not just nonnegative contacts.
    for i in range(n):
        for j in range(i):
            if rng.randrange(4) == 0:
                continue
            v = scale[i] * scale[j] * (1 if rng.randrange(2) else -1)
            entries.append((j, i, v))
            d[i] += scale[i] ** 2
            d[j] += scale[j] ** 2
    require(max(d) < 1 << 52, "test range")
    return d, u, r, entries


def verify(tmp):
    source = HERE / "block_check.cpp"
    progs = [
        build(tmp, "panel", source),
        build(tmp, "portable", source, ["-DC90_PORTABLE"]),
    ]
    path = tmp / "form.txt"

    def run_checks(data, expected):
        path.write_text(data, encoding="ascii")
        for p in progs:
            answer = run([str(p), str(path)], check=False, capture_output=True, text=True, cwd=tmp)
            if expected is None:
                require(
                    answer.returncode == 1 and "positive integer" not in answer.stdout,
                    "bad form accepted",
                )
            else:
                low, residue = expected
                require(
                    answer.returncode == 0
                    and f"smallest {low}," in answer.stdout
                    and answer.stdout.endswith(f"pivot sum mod 2^64 {residue}\n"),
                    ("different pivots", answer.stdout, answer.stderr, expected),
                )

    rng = Random(508)
    accepted = rejected = 0
    for n in (
        1,
        2,
        5,
        17,
        31,
        63,
        64,
        65,
        67,
        72,
        79,
        113,
        127,
        128,
        129,
        137,
        162,
        191,
        192,
        193,
        205,
        261,
    ):
        instance = sample(n, rng)
        pivots = reference(*instance)
        require(pivots is not None, "sample should pass")
        run_checks(encode(*instance), pivots)
        accepted += 1
        if n > 1:
            # Last and first index span the tile boundary. Rank is
            # switched off to make the negative principal minor explicit.
            d = [1 << 35] * n
            bad = (d, [0] * n, 0, [(0, n - 1, (1 << 35) + 1)])
            require(reference(*bad) is None, "negative minor")
            run_checks(encode(*bad), None)
            rejected += 1
    # A rank-one addition repairs the negative direction along (1,1).
    fixes = ([10, 10], [8 << 30, 8 << 30], 0, [(0, 1, -11)])
    require(reference(*fixes) is not None, "positive after rank update")
    run_checks(encode(*fixes), reference(*fixes))
    accepted += 1
    for trial in (
        encode([5, 5], [0, 0], 0, [(0, 1, 5)]),
        encode([5, 5], [0, 0], 0, [(0, 1, -6)]),
        encode([5, 5], [0, 0], 0, [(0, 1, 1), (0, 1, -1)]),
        encode([5], [0], 0, [(0, 0, 1)]),
        encode([1], [S], 0, []),
        encode([1], [-1], 3, []),
        encode([1], [0], 17, []),
        encode([0], [0], 0, []),
        encode([1], [0], 0, []) + "junk\n",
        "20481 0 1\n",
    ):
        run_checks(trial, None)
        rejected += 1
    print(
        "Two panel implementations, accepted",
        accepted,
        "rejected",
        rejected,
        "maximum dimension in samples",
        261,
    )
    print("PASS direct unbounded-integer updates, tile boundaries and negative checks")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="c90-panel-tests-") as directory:
        verify(Path(directory))
