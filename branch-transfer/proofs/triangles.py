"""Pair capacities for the short, two-level practice certificate."""

from collections import Counter
from baseline import N, S, Z, F, law, links, prices, require, root_mass, sub


def graph(cutoff, tables, custom):
    (gap, base, lower, _), *_ = tables
    Q = law(cutoff)[0]
    W = Q[::2][::-1]
    eta = F(880, 1000)
    c = F(int((1 - base / Q[-1]) * 10000), 10000)
    require(0 < c <= 1 - base / Q[-1] and 1 - lower <= eta <= 2 * c, "branch multipliers")
    masses = root_mass(cutoff, 2)[1:]
    low, high = prices(tables)
    u = [int(v * S) for row in masses for v in row]
    q = [int(v * x * S) for row in masses for v, x in zip(row, W)]
    f = [int(v * S) for v in low]
    w = [int(W[i % N] * v) for i, v in enumerate(f)]
    z = [int(v * eta) for v in q] + w
    cap = eta * Q[-1] + 2 * gap - F(sum(w), S) + F(2 * len(z), S)
    require(
        cap >= 0 and min(q + u + f + w) >= 0 and 0 <= Q[-2] - Q[-1] - F(sum(q), S) < F(3 * N, S),
        "mass checks",
    )
    a = int(c * S)
    b = custom
    require(len(b) == 3 * N and all(0 <= x <= a for x in b), "invalid reserves")
    edges = Counter()

    def put(i, j, h):
        if h:
            require(0 <= i < j < 6 * N and 0 < h < S, "edge")
            edges[i, j] += h

    raw, later = {}, {}
    # Direct parity coefficients are divided by four for a symmetric
    # quadratic form. The two dictionaries hold undivided mod-four prices.
    for i in range(N):
        for j in sub(Z ^ i):
            if i < j:
                put(i, j, (q[i] * u[j] * (a - b[j]) + q[j] * u[i] * (a - b[i])) // (4 * S * S))
            for l in (j + N, j + 2 * N):
                put(i, l, q[i] * u[l] * (a - b[l]) // (2 * S * S))
                t = i + N
                if l > t:
                    h = 4 * q[t] * u[l] * (a - b[l]) // (S * S)
                    if l < 2 * N:
                        h = (h + 4 * q[l] * u[t] * (a - b[t]) // (S * S)) // 2
                    if h:
                        raw[t, l] = h
            for t in (i, i + N, i + 2 * N):
                for v in (j, j + N, j + 2 * N):
                    l = v + 3 * N
                    if t < N or v < N:
                        put(t, l, q[t] * f[v] // (2 * S))
                    elif t < 2 * N or v < 2 * N:
                        h = 4 * q[t] * f[v] // S
                        if h:
                            later[t, l] = h
    return edges, raw, later, z, links(low, high), cap, q, b, gap
