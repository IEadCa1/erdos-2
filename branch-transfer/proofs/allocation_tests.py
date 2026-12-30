"""Check pooling, retained prices and the restored sign test directly."""

from fractions import Fraction as F
from types import SimpleNamespace
from random import Random
from baseline import S, require
from allocation import Unused, DEN
from math import isqrt


def model(rng, prime, pooled):
    D = 3
    n = 16
    j = 2 if prime == 5 else 4
    lip = isqrt(4 * (DEN // 40) * (DEN // 8)) + 1 if prime == 7 else DEN
    w = n
    pool = None
    if pooled:
        w = 12
        address = []
        for _ in range(2):
            kept = sorted(rng.sample(range(n), w - 1))
            address.append([kept.index(i) if i in kept else w - 1 for i in range(n)])
        pool = SimpleNamespace(address=address)
    block = SimpleNamespace(pool=pool, width=w, size=n)
    full = {i: (rng.randrange(DEN, 2 * DEN), rng.randrange(1, DEN)) for i in range(n) if not i & j}
    grid = [
        [(rng.randrange(DEN // 2, DEN + 1), rng.randrange(DEN // 3, DEN + 1)) for _ in range(n)]
        for _ in range(D + 1)
    ]
    if rng.randrange(2):
        grid = [[(DEN, DEN)] * n for _ in range(D + 1)]
    price = SimpleNamespace(B={j: full}, grid=grid)
    m = [[F(rng.randrange(1, 2000), 700003) for i in range(n)] for _ in range(6)]
    qp = [[-(-a * S // 1) for a in row] for row in m]
    qg = qp[:D] + [[sum(row[i] for row in qp[D:]) for i in range(n)]]
    q = [int(x * S) for row in m[:D] for x in row] + [
        int(S * sum(row[i] for row in m[D:])) for i in range(n)
    ]
    f = [rng.randrange(10**7, 10**15) for _ in q]
    retain = [{} for _ in range(D)]
    weights = {i: (rng.randrange(DEN, 2 * DEN), rng.randrange(1, 2 * DEN)) for i in full}
    v = [sum(weights[i][r >= D] * qp[r][i] for i in full) for r in range(len(qp))]
    requests = []
    for e in range(1, D + 1):
        for i, raw in full.items():
            for r in range(D + 1):
                s = q[n * r + i] * f[n * e + j] // (2 * S)
                c = 0 if r == e == D else raw[r == D] * grid[e][j][r == D]
                w0 = rng.randrange(DEN**2 // 3) if prime == 5 and max(r, e) < D else 0
                cap = s * (c + w0) // DEN**2
                i0, j0 = (i, j) if not pooled else (address[0][i], address[1][j])
                tag = (r * w + i0, (D + 1 + e) * w + j0)
                unused = pooled and w - 1 in (i0, j0)
                if unused or not cap:
                    h = 0
                elif not r:
                    h = cap
                else:
                    h = rng.choice([0, cap, cap // 7, cap // 3, cap + 712])
                    if h:
                        retain[min(r, e)][tag] = h
                requests.append((e, i, r, s, c, w0, min(h, cap)))
    plan = Unused(block, D, q, f, retain)
    modified = plan.loads(price, j, qp, qg, weights, v, prime, lip)
    strict = 0
    for e, (profile, released) in modified.items():
        delta = F(0)
        recomputed = [0] * len(qp)
        for a, i, r, s, c, overlay, h in requests:
            if a != e:
                continue
            z = plan.keep(i, j, r, e, c)
            require(s * (z + overlay) // DEN**2 >= h, "sufficient after price reduction")
            delta += F((c - z) * qg[r][i] * (2 << min(e, r)), DEN**2 * S)
            b = full[i][r == D] * DEN
            cost = F(weights[i][r == D], (3 if prime == 5 else 1) * DEN)
            k = F(3, 2) if prime == 5 else F(15, 8)
            drop = min(cost, F(b - z, DEN**2) / k / F(lip, DEN))
            unit = (3 if prime == 5 else 1) * DEN
            take = int(drop * unit)
            require(F(take, unit) * k * F(lip, DEN) <= F(b - z, DEN**2), "Lipschitz payment")
            if take:
                strict += 1
            for r0 in [r] if r < D else range(D, len(qp)):
                recomputed[r0] += (weights[i][r == D] - take) * qp[r0][i]
        require(delta == released and recomputed == profile, "independent load and capacity")
    return strict, len(requests)


if __name__ == "__main__":
    rng = Random(24771)
    rows = [model(rng, p, flag) for p in (5, 7) for flag in (True, False) for _ in range(40)]
    a, b = map(sum, zip(*rows))
    print("Rational coefficient tests", b, "positive allocations", a)
    require(0 < a < b and len(rows) == 160, "nontrivial profiles")
    print("PASS unused nominal rates, two depth groups and pricing after pooling")
