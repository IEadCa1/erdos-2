"""Balance with a different coefficient on each odd support.

The price of an old assignment in the odd-only baseline is subtracted before
forming the contrasts. This works simultaneously for every balanced test.
"""

from baseline import S, F, prod, prices, sub, fmt, require
from initial import STANDARD


def baseline_increments(tables, block=STANDARD):
    N, O = block.size, block.odd
    (_, _, _, _), _, top, bottom, _ = tables
    (_, unit, slope, depth, _), hi = top
    lo = bottom[1]
    low = [F(row[0], unit) for row in lo]
    high = []
    for m, row in enumerate(hi):
        mean = prod(
            (F(2 * p - 1, p * (p - 1)) if m >> j & 1 else F(p - 1, p) for j, p in enumerate(O)),
            start=F(1),
        )
        high.append((mean * slope - row[depth + 1]) / unit)
    lower, upper = [], []
    for m in range(N):
        hit = m & -m
        j = hit.bit_length() - 1 if m else len(O)
        mult = prod(F(p, p - 1) for p in O[:j])
        a = low[m]
        b = high[m]
        if m:
            a -= high[m ^ hit] / (O[j] - 1)
            b -= low[m ^ hit] / (O[j] - 1)
        require(b >= max(0, a), "odd-only coefficient")
        lower.append(max(F(0), a * mult))
        upper.append(b * mult)
    return lower, upper


def refine(cutoff, tables, arrays, detail=True, block=STANDARD):
    N, Z = block.size, block.full
    edges, raw, later, oldvec, ls, _, q, b, gap = arrays
    (_, base, _, _), _, _, _, tail = tables
    Q = block.law(cutoff)[0]
    w = Q[::2][::-1]
    require(w == [Q[2 * (Z ^ i)] for i in range(N)], "mask")
    low, high = baseline_increments(tables, block)
    # Rounding the upper coefficients independently is allowed in both sums.
    lf = [int(x * S) for x in low]
    uf = [-(-x * S // 1) for x in high]
    g = block.zeta(lf)[::-1]
    M = F(sum(uf), S)
    # Future mass not kept in the (thinned) label measures.
    if block.last == 31 and len(q) == 3 * N:
        f, _ = prices(tables)
        kept = sum(w[i % N] * F(int(x * S), S) for i, x in enumerate(f))
    else:
        kept = F(sum(oldvec[len(q) :]), S)
    # The restriction at V=empty has coefficient F(1), not E[1_{N=1}F].
    require(M + tail / Q[-1] <= 1 - base / Q[-1] and M < 1, "residual coefficient")
    own = block.masses(cutoff, 2)[1:]
    u = [sum(row[i] for row in own) for i in range(N)]
    # D_i^V <= q_i^V - q_i + ell_i, on each complement V.
    wu = [-(-x * S // 1) for x in w]
    wl = [int(x * S) for x in w]
    excess = 0
    for i in range(N):
        if not u[i]:
            continue
        part = 0
        for v in sub(Z ^ i):
            require(wu[i | v] >= wl[i], "capacity order")
            part += uf[v] * (wu[i | v] - wl[i])
        excess += u[i] * F(part, S * S)
    # Z_all + all future + tail <= Q + G in the normalized formula.
    # The unweighted odd-only expression J_odd is bracketed with the
    # nonnegative b_V coefficients, using only their lower bounds.
    oddlo = sum(F(lf[t], S) * Q[2 * (Z ^ t) + 1] for t in range(N))
    missed = Q[-1] + gap - tail - oddlo - kept
    require(0 <= missed, "thinning")
    errors = F(sum(uf) - sum(lf), S) * sum(u)
    z = [(S - g[i % N]) * v // S for i, v in enumerate(q)] + oldvec[len(q) :]
    cap = gap + tail + excess + missed + errors + F(2 * len(z), S)
    require(0 <= cap and min(z) >= 0, "contrast sign")
    if detail:
        print("Odd-only total upper", fmt(M), "extra capacity upper", fmt(excess))
        print(
            "Discarded later weight upper",
            fmt(missed),
            "contrast rounding upper",
            fmt(errors + F(2 * len(z), S)),
        )
        print("Refined balance upper", fmt(cap))
    return edges, raw, later, z, ls, cap, q, b, gap
