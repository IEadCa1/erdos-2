"""Extra retained edges and a simultaneous decrease of preliminary reserves."""

from fractions import Fraction as F
import gzip
from struct import Struct
from baseline import HERE, S, fmt, require

N = 2048
M = 4 * N
edge = Struct("<HHQ")
steps = None


def move(cert):
    global steps
    k, depth, budget, exponents, prices, proofs, shared = cert
    require(
        steps is None and depth == 3 and len(prices) == 3 and not prices[0],
        "one offer table",
    )
    # Keep all original old-to-later offers unless explicitly overridden.
    for t in (1, 2):
        for pair in [p for p in prices[t] if p[1] < M]:
            del prices[t][pair]
    kept = changed = 0
    with gzip.open(HERE / "moves.gz", "rb") as stream:
        tag, n = stream.readline().split()
        n = int(n)
        require(tag == b"C90-redirect-1" and 0 <= n <= 10000000, "table version")
        steps = list(map(int, stream.readline().split()))
        require(
            len(steps) == len(budget) == M
            and all(0 <= v <= b for v, b in zip(steps, budget)),
            "available reserve",
        )
        prev = (-1, -1)
        while n:
            take = min(n, 30000)
            data = stream.read(take * edge.size)
            require(len(data) == take * edge.size, "edge block")
            for i, j, w in edge.iter_unpack(data):
                require(
                    prev < (i, j) and 0 <= i < j < M * 2 and i < M and w < 1 << 49,
                    "ordered offers",
                )
                prev = (i, j)
                t = min(i // N, (j % M) // N)
                require(t in (1, 2) and max(i % N, j % N) < N - 1, "unpooled offer")
                if j >= M:
                    changed += 1
                else:
                    kept += 1
                if w:
                    prices[t][i, j] = w
                else:
                    require(j >= M and (i, j) in prices[t], "existing offer to drop")
                    del prices[t][i, j]
            n -= take
        require(not stream.read(), "excess offers")
    print(
        "Replaced old pairs",
        kept,
        "old-later changes",
        changed,
        "new totals",
        len(prices[1]),
        len(prices[2]),
        flush=True,
    )


def release(budget):
    require(steps is not None and len(budget) == len(steps) == M, "reserve count")
    updated = [b - v for b, v in zip(budget, steps, strict=True)]
    require(
        all(0 <= b <= a for b, a in zip(updated, budget, strict=True)),
        "nonnegative reserves",
    )
    print(
        "Old reserve reductions",
        sum(x > 0 for x in steps),
        "largest upper",
        fmt(F(max(steps), S)),
    )
    return updated
