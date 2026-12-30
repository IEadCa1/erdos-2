"""Use the two-coordinate comparison on actual columns before counting.

Sums of active deficits and old/new pairs can all be dropped here. Only
the effective positive weights and the cost on the actual list remain.
"""

from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor
from subprocess import check_output
from baseline import F, fmt, require
from initial import STANDARD
from mixed_axes import coefficients, DEN
from extended import COUNT, LIMIT, direct_tail, compile_grid


@lru_cache(None)
def mass_table():
    block = STANDARD
    k = 10001
    Q, W = block.law(k)
    w = Q[::2][::-1]
    m = block.masses(k, 3)
    shallow = [v * sum((1 << d) * m[d][i] for d in range(1, 4)) for i, v in enumerate(w)]
    K, prices = coefficients(block, w, shallow, detail=False)
    out = []
    for t, table in enumerate(prices):
        # H is the price on the old assignments in the odd-only term.
        H = sum(
            w[i] * (x * (m[1][i] + m[2][i] + m[3][i]) + y * m[4][i]) / DEN for i, (x, y) in table.items()
        )
        out.extend((K[t] - 2 * H, K[t]))
    require(0 < min(out) <= max(out) <= 1, "effective scalar weights")
    return Q, W, out, prices


def scalar(folder, params, rows, Q, weights, *, deficit_floor=F(0), record=None):
    block = STANDARD
    q, original, adjusted, prices = mass_table()
    require(Q == q and weights == adjusted, "count profile")
    # The unbounded scalar tail uses the original weights, including its
    # original h/Q coefficient. All paid columns are within the finite sum.
    data = [a * (10**6 // b) for p, a, b in rows if p <= LIMIT]
    require(
        len(data) == COUNT and all(10**6 % b == 0 and 0 < 2 * a < b for p, a, b in rows[:COUNT]),
        "scalar rates",
    )
    (folder / "deltas.txt").write_text(" ".join(map(str, data)), encoding="ascii")

    def evaluate():
        exe = compile_grid(folder, False, True, block, scalar=True)
        return check_output([str(exe), "10001"], cwd=folder, text=True).splitlines()

    with ThreadPoolExecutor(1) as jobs:
        task = jobs.submit(evaluate)
        tail = direct_tail(params, original, rows)
        lines = task.result()
    cnt, unit, lam, e, flag = map(int, lines[0].split())
    n = block.size
    require(
        (cnt, unit, e, flag) == (2098581, 10**11, 28, 0) and len(lines) == n + 1 and lam > 0,
        "scalar table",
    )
    upper = F(0)
    cost = [F(0)] * n
    for t, (line, mean) in enumerate(zip(lines[1:], block.moments())):
        v = list(map(int, line.split()))
        require(len(v) == 2 * (e + 1) and min(v) >= 0, "root output")
        high = [((d + 1) * mean * lam - v[e + 1 + d]) / unit for d in range(e + 1)]
        require(min(high) >= 0, "upper values")
        pos = sum(high[d] / (2 << d) for d in range(1, e + 1)) + mean * lam * (e + 3) / (unit * (2 << e))
        upper += weights[2 * t] * high[0] / 2 + weights[2 * t + 1] * pos
        for i, (x, y) in prices[t].items():
            cost[i] += max(x, y) * high[0] / DEN
    require(
        0 <= deficit_floor and max(cost) + tail / Q[-1] + deficit_floor <= 1, "certified deficit floor"
    )
    print("Smallest counting weight lower", fmt(min(weights), False))
    print("Maximum old base rate upper", fmt(max(cost)))
    print("Finite scalar upper", fmt(upper), "remainder upper", fmt(tail))
    if record is not None:
        record.update(finite=upper, tail=tail, max_rate=max(cost))
    return upper + tail
