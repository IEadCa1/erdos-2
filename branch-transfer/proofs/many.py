"""Repeated weighted ordering across smaller old prime axes. See WEIGHTED_REARRANGEMENT.md."""

from collections import Counter
from math import prod

from baseline import F, S, fmt, require, sub
from fifth import clipped_mean
from mixed_axes import DEN, up
from prefix import SupportTree

RATE = F(3, 20)


def theta(model):
    return 1 - RATE if hasattr(model, "surcharge") else F(1)


def charge(k, t, b, model, q, detail=True, uncovered=0):
    require(not uncovered and hasattr(model, "surcharge"), "overall reserve")
    spare = model.early_usage
    from layered_prefix import selection

    shifts = selection(b)
    tr3 = SupportTree(b, 1)
    W = b.law(k)[0][::2][::-1]
    a = b.masses(k, 16)[1:]
    q0 = [[up(S * z * w) for z, w in zip(row, W)] for row in a]
    qg = q0[:3] + [[sum(v) for v in zip(*q0[3:])]]
    (_, unit, slope, d, _fl), hi = t[2]
    lo = t[3][1]
    m = b.moments()

    def low(s, e):
        if not e:
            return F(lo[s][0], unit)
        return F(t[0][3][s][e], 10**12 << e)

    def top(s, e):
        a = (m[s] * slope * (e + 1) - hi[s][d + 1 + e]) / unit
        return (a - (F(lo[s][e - 1], unit) if e else F())) / (1 << e)

    h = [sum(x) for x in q0]
    piold = {
        j: [
            prod(F(p - 1, p) for t, p in enumerate(b.odd[:j]) if not (i >> t) & 1)
            for i in range(b.size)
        ]
        for j in range(3, 12)
    }
    odd = b.masses(k, 0)[0]
    # Bound the coefficients of the increments when passing from the
    # long horizon to the nominal one. A positive correction on a hit
    # may increase the coefficient at its paired miss.
    cap_finite = model.K.copy()
    for j in (1, 2):
        bit = 1 << j
        p = b.odd[j]
        tr = SupportTree(b, j + 1)
        pi = prod(F(z - 1, z) for z in b.odd[:j])
        for s in range(0, b.size, 4 * bit):
            cap_finite[s] += sum(
                (c * (W[u + bit] - W[s + bit]) for u, _, c in tr.out(s)), F()
            ) / (pi * (p - 1))
    rows = []
    for j in range(3, 12):
        bit = 1 << j
        p = b.odd[j]
        tr = SupportTree(b, j + 1)
        tr.check(b)
        pi = prod(F(z - 1, z) for z in b.odd[:j])
        for s in range(0, b.size, 4 * bit):
            l = s | bit
            d0 = sum((c * (W[u + bit] - W[l]) for u, _, c in tr.out(s)), F())
            require(d0 >= 0, "support difference")
            if not d0:
                continue
            cap_finite[s] += d0 / (pi * (p - 1))
            a1, a2 = [
                model.K[c + 1] - model.reverse_spent[(c + 2) // 2] for c in (s, l)
            ]
            # lmax cap for marks at 5
            L = F(61, 1000)
            w = piold[j]
            z = (
                W[l]
                - (1 - pi) * W[l + bit - 1]
                - sum(odd[i | bit] * w[i] for i in sub(b.full ^ l))
                - F(8, 15) * L
            )
            require(z > 0 and min(a1, a2) > 0, "intercept")
            intercept = min(a1, a2) * z
            heights = [
                max(F(), low(l, e) - top(s, e) / (p - 1)) / pi for e in range(17)
            ]
            v = [0 for x in h]
            coeff = {}

            for i in sub(b.full ^ s):
                price = (w[i] / W[i] if i & bit else F(1) if i & (bit - 1) else pi) / z
                c = [
                    max(up(price * DEN), up(F(w) / a1))
                    for w in model.B[s + 1].get(i, (0, 0))
                ]
                if i & bit == 0:
                    c = [
                        max(c[new], up(F(w) / a2))
                        for new, w in enumerate(model.B[l + 1].get(i, (0, 0)))
                    ]
                    coeff[i] = c
                for r, v0 in enumerate(q0):
                    v[r] += v0[i] * c[int(r >= 3)]
            require(min(v) > 0, "loads")
            # effective table for the variable slopes
            offer = {}
            grid = [1, 3, 8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512]
            for e in range(4):
                rates = model.grid[e][l]
                edges = [(bit, int(co * DEN)) for child, bit, co in tr3.out(l)]
                offers = [v.copy() for _ in grid]
                spent = 0
                for i, (a, c) in model.B[l].items():
                    for r in range(4):
                        b0 = qg[r][i]
                        if not b0:
                            continue
                        inc = int(r == 3)
                        rate = c if inc else a
                        cap = 0 if r == e == 3 else rate * rates[inc]
                        paid = spare.keep(i, l, r, e, cap)
                        spent += (b0 << (min(e, r) + 1)) * paid
                        free = rate * DEN - paid
                        require(0 <= paid <= cap <= rate * DEN, "available price")
                        if inc and e < 3 and i % 2 == 0:
                            uplift = (
                                DEN
                                + sum(y for u, y in edges if u & i)
                                - model.B[l + 1][i][1]
                            )
                            claim = shifts.get((l, i), (0, 0, 0))[e]
                            require(uplift >= 0, "raised price")
                            free = max(0, free - up(F(uplift * claim * DEN, 2 * 10**6)))
                        if free:
                            for u, stats in zip(grid, offers):
                                adj = min(
                                    coeff[i][inc],
                                    free * u * pi.numerator // (DEN * pi.denominator),
                                )
                                if r < 3:
                                    stats[r] -= b0 * adj
                                else:
                                    for m0 in range(3, 17):
                                        stats[m0] -= q0[m0][i] * adj
                room = model.K[l] - F(spent, S * DEN**2)
                room -= F(5, 4) * model.reverse_spent[(l + 2) // 2]
                require(room >= 0, "ordering reserve")
                require(all(min(r) >= 0 for r in offers), "nonnegative loads")
                offer[e] = list(zip(grid, offers)), room * pi
            rows.append((s, l, p, j, pi, d0, intercept, heights, v, offer))
    require(max(cap_finite) <= 1, "coefficient at longer horizon")
    print("Combined coefficients through prime 43 upper", fmt(max(cap_finite)))
    # For a fixed earlier support, at most one occurrence of each q.
    paid = Counter()
    caps = Counter()
    for s, l, p, j, pi, d0, intercept, heights, v, offer in rows:
        caps[p] = max(caps[p], d0)
    leads = {
        p: (220 if p == 11 else 154 if p == 13 else 105 if p <= 19 else 30)
        for p in caps
    }
    total = sum(caps[p] * leads[p] for p in caps)
    hist = Counter()
    for s, l, p, j, pi, d0, intercept, heights, v, offer in rows:
        beta = RATE * leads[p] * d0 * pi * F(15, 8) / total
        h = intercept * beta
        hist[s] += beta * 8 / (15 * pi)
        hist[l] += beta * 8 / (15 * pi)
        if h <= 0:
            continue
        for e, w in enumerate(heights):
            best = F()
            steps, room = (
                offer[min(e - 1, 3)]
                if e
                else ([(i, v) for i in (12, 24, 48, 96, 192, 384, 768)], d0)
            )
            for u, x in steps:
                cut = 1 - 1 / (4 * h * u)
                if cut > 0:
                    val = clipped_mean(d0 * u, cut, [z * 3 for z in x], e) / u
                    best = max(best, val)
            paid[p] += min(best, room) * w
    require(max(hist.values()) <= RATE < 1, "fraction on each lower support")
    print(
        "Further odd prime allowances", *((p, fmt(a, False)) for p, a in paid.items())
    )
    print("Further odd total", fmt(sum(paid.values()), False), flush=True)
    return sum(paid.values())
