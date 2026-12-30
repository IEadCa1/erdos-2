from baseline import F, S, require
from fifth import clipped_mean
from mixed_axes import DEN


def profiles(spare, model, j, qp, qg, coeff, v, p):
    D = model.depth
    require(D == 3 and p in (5, 7), "slope parameters")
    k = 2 if p == 5 else 8
    r = 1 if p == 5 else 15
    indexes = [128, 64, 32, 16, 8, 4, 2, 1]
    if p == 7:
        indexes.append(256)
    result = {}
    for e in range(D + 1):
        rates = model.grid[e][j]
        amounts = [v.copy() for u in indexes]
        saved = 0
        for i, (g, h) in model.B[j].items():
            asmall, abig = coeff[i]
            # each slope is 1/u
            for d, mon in enumerate(qg):
                if not mon[i]:
                    continue
                large = d == D
                w = abig if large else asmall
                fee = h if large else g
                cap = 0 if large and e == D else fee * rates[large]
                paid = spare.keep(i, j, d, e, cap)
                require(0 <= paid <= cap <= fee * DEN, "slope ceiling")
                saved += (cap - paid) * (mon[i] << (1 + min(e, d)))
                rest = (fee * DEN - paid) * k
                if not rest:
                    continue
                if large:
                    for u, b in zip(indexes, amounts):
                        change = min(w, rest * u // (r * DEN))
                        for m in range(D, len(v)):
                            b[m] -= qp[m][i] * change
                else:
                    for u, b in zip(indexes, amounts):
                        change = min(w, rest * u // (r * DEN))
                        b[d] -= mon[i] * change
        require(min(map(min, amounts)) >= 0, "slope loads")
        result[e] = list(zip(indexes, amounts)), F(saved, S * DEN * DEN)
    return result


def value(offer, e, d, s, p):
    values, _room = offer
    best = F()
    idx = 0
    for u, x in values:
        cap = s if p == 5 else 1 - 1 / (4 * s * u)
        if cap <= 0:
            continue
        y = clipped_mean(d * u, cap, x if p == 5 else [3 * z for z in x], e) / u
        if y > best:
            best, idx = y, u
    return best, idx
