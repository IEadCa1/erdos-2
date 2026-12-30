"""Lower the scalar cost of the counting proof after reserving every ticket."""

from subprocess import check_output
from baseline import HERE, F, S, fmt, require, prod, P, build


def saving(tmp, rows, weights, parts, limit):
    if limit < 2000:
        return F(0)
    divisor = 400 if parts else 200
    exponent = 38 if parts else 49
    # Source fractions at q<=2000 are bounded by 2*lambda_1 times
    # the activation denominator, or 16*lambda_0 for individual rows.
    ticket = (2 if parts else 16) * (S >> exponent)
    require(ticket > 0, "exact binary price")
    eta = prod((F(p - 1, p) for p in P), start=F(1))
    early = []
    band = []

    def close():
        high = max(x[-1] for x in band)
        early.extend((p, r, high) for p, r, _ in band if p <= 2000)
        band.clear()

    for p, a, b in rows:
        if p > limit:
            break
        require(10**6 % b == 0, "residual scale")
        value = a * (10**6 // b)
        band.append((p, value, p * value + 10**6 * (10000 // p + int(p <= 100))))
        if p * divisor >= (divisor + 1) * band[0][0]:
            close()
        if p > 2000 and not band:
            break
    if band:
        close()
    require(len(early) == 292 and early[-1][0] == 1999, "residual stages")
    with (tmp / "residual.txt").open("w", encoding="ascii") as f:
        print(len(early), int(parts), ticket, file=f)
        print(*(int(eta * w * S) for w in weights), file=f)
        for row in early:
            print(*row, file=f)
    exe = build(tmp, "residual", HERE / "residual.cpp")
    report = check_output([str(exe)], cwd=tmp, text=True)
    n, m, p, *data = map(int, report.split())
    require(
        (n, m, p) == (48366, len(early), 1999) and len(data) == 6 and min(data) >= 0, "residual data"
    )
    print("First-power prefix contributions over 2^60", data, flush=True)
    print("Joint saving lower", fmt(F(sum(data), S), False), flush=True)
    return F(sum(data), S)
