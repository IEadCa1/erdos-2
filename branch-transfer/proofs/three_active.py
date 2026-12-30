"""Retain old and actual later contacts through three binary digits.

The completed tables give only the capacities at the later vertices.
Each vertex also has a variable occupancy. Its charge changes the weight
on the corresponding smooth histories. See ACTIVE_PRICES.md.
"""

import gzip
from fractions import Fraction as F
from subprocess import check_output

from baseline import HERE, S, build, fmt, require
from haar import group_tables
from initial import STANDARD
from mixed_axes import DEN, Mixed, up

D = 3
N = 1024
M = (D + 1) * N
C = F(865, 1000)
POWERS = (0, 3, 5)
PRICE = F(11, 8)


def vector(src, n, lo, hi):
    a = list(map(int, src.readline().split()))
    require(len(a) == n and lo <= min(a) <= max(a) <= hi, "active price vector")
    return a


def regular(tables):
    block = STANDARD
    _, u, q, low, *_ = group_tables(10001, D, tables, block)
    model = Mixed(10001, D, tables, block, q, low, False)
    require(block.size == N and min(model.ceiling) * 1000 >= 865 * S, "deficit slope")
    _, b, top, bot, tail = tables
    (_, unit, slope, e, _), hi = top
    moments = block.moments()
    base = [(a * slope - r[e + 1]) / unit for a, r in zip(moments, hi)]
    require(min(base) > 0 and min(model.K) > 0, "upper base")
    caps = []
    for depth in range(1, 4):
        caps.extend(
            [
                up(
                    S
                    * (m * slope * (depth + 1) - h[e + 1 + depth] - v[depth - 1])
                    / (unit << depth)
                )
                for m, h, v in zip(moments, hi, bot[1])
            ]
        )
    caps.extend([up(S * t) - low[N + i] - low[2 * N + i] for i, t in enumerate(b[N:])])
    require(len(caps) == M and min(caps) > 0 and max(caps) < S, "later boxes")
    W = block.law(10001)[0][::2][::-1]
    exact = [v * w for row in block.masses(10001, 3)[1:] for v, w in zip(row, W)]
    qhuge = [up(S * v) for v in exact]
    require(all(0 <= a - b <= 1 for a, b in zip(qhuge, q)), "old endpoints")
    g = [0] * (2 * N)
    H = []
    for t, row in enumerate(model.B):
        A = up(S * base[t])
        v = 0
        for i, (a, c) in row.items():
            g[i] += a * A
            g[N + i] += c * A
            v += a * (q[i] + q[N + i] + q[2 * N + i]) + c * q[3 * N + i]
        # Round this particular subtraction down.
        H.append(F(v, S * DEN))
    gs = g[:N] * 3 + g[N:]
    weights = [int(a * (1 - F(b, 2 * S * DEN))) for a, b in zip(q, gs)]
    weights += [int(v * model.K[i % N]) for i, v in enumerate(caps)]
    eps = tail + F(sum(a * b for a, b in zip(qhuge, gs)), 2 * S * S * DEN) + F(4 * M, S)
    require(
        max(weights) < S and min(weights) >= 0 and max(gs) < S * DEN, "signed weights"
    )
    return u, q, caps, weights, model, eps, H


def price_cap(i, j, beta, q, u, caps, model):
    a, s = divmod(i, N)
    old = j < M
    b, t = divmod(j if old else j - M, N)
    require(
        0 <= i < M and i < j < 2 * M and not s & t and min(a, b) < 3, "eligible contact"
    )
    if old:
        require(a <= b, "depth order")
        z = q[i] * u[j] * beta[j]
        if b == a:
            z = max(z, q[j] * u[i] * beta[i])
        return z // (2 * S * DEN)
    c = int(a == 3)
    return (
        q[i] * caps[j - M] * model.B[t][s][c] * model.grid[b][t][c] // (2 * S * DEN**2)
    )


def issue(folder, tables, name="three-active.gz"):
    u, q, caps, z, model, eps, H = regular(tables)
    used = [0] * (2 * M)
    rows = [[] for _ in POWERS]
    gross = changed = 0
    seen = set()
    with gzip.open(HERE / name, "rt", encoding="ascii") as records:
        key, size = records.readline().split()
        require(key == "C90-active-3" and 0 < int(size) <= 2000000, "contact list")
        beta = vector(records, M, 0, int(C * DEN))
        diag = [vector(records, 2 * M, 1, (1 << 49) - 1) for _ in POWERS]
        for _ in range(int(size)):
            i, j, req = map(int, records.readline().split())
            cap = price_cap(i, j, beta, q, u, caps, model)
            addr = i * (2 * M) + j
            require(0 < req < 1 << 49 and addr not in seen, "one entry per pair")
            seen.add(addr)
            h = min(req, cap)
            changed += int(req > cap)
            if not h:
                continue
            used[i] += 2 * h
            used[j] += 2 * h
            if j < M:
                gross += 2 * h
            level = min(i // N, (j % M) // N)
            rows[level].append(f"{i} {j} {h}\n")
        require(not records.read().strip(), "end of contact data")
    del seen
    d = [sum(cost << j for j, cost in enumerate(column)) for column in zip(*diag)]
    require(
        sum(F(1 << j, 1 << r) for j, r in enumerate(POWERS)) == PRICE, "rank prices"
    )
    for level, power in enumerate(POWERS):
        with (folder / f"active-{level}.txt").open("w", encoding="ascii") as out:
            print(2 * M, sum(map(len, rows[level:])), power, file=out)
            print(*diag[level], file=out)
            print(*(w if i % M // N >= level else 0 for i, w in enumerate(z)), file=out)
            for a in rows[level:]:
                out.writelines(a)
    left = [int((C - F(rate, DEN)) * v) for rate, v in zip(beta, q)]
    loss = sum(max(0, h - v - price) for h, v, price in zip(used, left, d))
    P = F(gross - sum(d[:M]) - loss, S)
    rates = [F(h - price, v) for h, price, v in zip(used[M:], d[M:], caps)]
    extra = F(sum(max(0, h - price) for h, price in zip(used[M:], d[M:])), S)
    new = []
    for depth in range(5):
        for t, k in enumerate(model.K):
            old = H[t] if depth == 0 else rates[(depth - 1) * N + t]
            next_rate = rates[min(depth, 3) * N + t]
            new.append(k - 2 * old + next_rate)
    require(len(new) == 5 * N and min(new) > 0, "transformed masses")
    scale = max(F(1), max(new))
    print("Active labels", 2 * M, "contacts", list(map(len, rows)), "clipped", changed)
    print("Constant lower", fmt(P, False), "absence correction upper", fmt(F(loss, S)))
    print(
        "Mass-weighted expansion upper",
        fmt(extra),
        "error upper",
        fmt(eps),
        "scale",
        fmt(scale),
        flush=True,
    )
    return P, eps, extra, new


def lower(P, eps, extra):
    unit = 10**16
    l = -int(unit * extra)
    h = unit

    def value(j):
        y = F(j, unit)
        return y + PRICE * (y + extra + eps) ** 2

    while l + 1 < h:
        m = (l + h) // 2
        if value(m) < P:
            l = m
        else:
            h = m
    x = F(l, unit)
    require(x >= -extra and value(l) < P <= value(h), "quadratic lower bound")
    return x


def check_matrix(tmp):
    exe = build(tmp, "active", HERE / "block_check.cpp")
    for j in range(3):
        res = check_output([str(exe), str(tmp / f"active-{j}.txt")], text=True)
        require("positive integer lower pivots 8192," in res, "finite matrix")
        print("Actual digit", j + 1, res.strip(), flush=True)
