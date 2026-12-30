"""Recover part of the clipped 3-increase on even assignments beyond bit three.

The later columns with 2 absent have a price independent of the real binary
point. Their trit ordering error is paid on the miss in the reverse order.
"""

from baseline import F, S, fmt, require
from mixed_axes import DEN, up
from prefix import SupportTree


def credit(block, tables, W, k, model, hold):
    require(
        block.last == 43 and k in (12394, 12397) and model.depth == 3,
        "reverse order scope",
    )
    tr = SupportTree(block, 1)
    tr.check(block)
    tr7 = SupportTree(block, 3)
    tr7.check(block)
    width = block.width
    n = block.size
    upper = [[up(S * v * w) for v, w in zip(row, W)] for row in block.masses(k, 3)[1:]]
    lower = [int(S * v * w) for v, w in zip(block.masses(k, 3)[-1], W)]
    require(all(0 <= a <= b <= a + 1 for a, b in zip(lower, upper[-1])), "old fees")
    sh = [2 * a + 4 * b + 8 * c for a, b, c in zip(*upper[:3])]
    (_, unit, slope, depth, _), high = tables[2]
    low = tables[3][1]
    means = block.moments()
    bonus = [0] * (4 * width)
    reserved = hold.copy()
    plain = total = largest = count = 0
    for t in range(0, n, 4):
        h = t + 1
        edges = [(bit, int(a * DEN)) for v, bit, a in tr.out(t)]
        entries = []
        whole = debit = 0
        alpha = model.B[h][0][1]
        for i, (short, long) in model.B[h].items():
            q = DEN + sum(a for bit, a in edges if i & bit)
            require(long == alpha and 0 <= long <= short <= q, "trit coefficient")
            debit += (short - alpha) * sh[i]
            j = block.pool.address[0][i]
            if q > alpha and j < width - 1:
                entries.append((i, 3 * width + j, q - alpha))
                whole += upper[-1][i] * (q - alpha)
        if not whole:
            continue
        # The unused part of the coefficient on the trit hit, uniformly
        # in the actual binary point. No average is used on this side.
        hit = model.K[h] - W[0] * F(alpha, DEN) - F(debit, S * DEN)
        # Before making the substitution in the binary comparison every
        # positive-depth increment is constant on its own cell. A single
        # upper bound handles all depths. Pairs with both depths beyond
        # three contribute zero after the earlier load corrections.
        miss = model.K[t] - F(
            sum(a * sh[i] + 8 * b * upper[-1][i] for i, (a, b) in model.B[t].items()),
            S * DEN,
        )
        if t & 4:
            base = t ^ 4
            v = sum((a * (W[u | 4] - W[t]) for u, bit, a in tr7.out(base)), F())
            require(v >= 0, "seven hit cost")
            miss -= F(15, 8) * v
        # At other masks the 5- and 7-miss expressions can only increase
        # the room. If either room test fails keep just the direct copies.
        price = F(whole, S * DEN)
        r = max(F(), min(2 * price, hit, miss))
        reserved[(t | 2) >> 1] += r
        if k == 12394:
            model.reverse_spent[(t | 2) >> 1] = r
        # The trit-only base on a hit, with 1/3 of the common base
        # removed. Beyond this horizon the insertion difference increases.
        miss_hi = (slope * means[t] - high[t][depth + 1]) / unit
        direct = F(3 * low[t][0], 4 * unit)
        marked = max(direct, F(low[h][0], unit) - miss_hi / 2)
        cap = int(S * (direct + (marked - direct) * r / (2 * price)))
        copy = int(S * direct)
        require(0 <= copy <= cap, "binary-free prices")
        for i, j, coefficient in entries:
            m = lower[i] * coefficient
            x = m * cap // (S * DEN)
            bonus[j] += x
            total += x
            plain += m * copy // (S * DEN)
        largest = max(largest, r)
        count += r > 0 and marked > direct
    print("Reverse-order supports", count, "largest reserve", fmt(largest))
    print("Without reordering, copy price lower", fmt(F(plain, S), False))
    print("Deep binary-free price lower", fmt(F(total, S), False), flush=True)
    require(0 < largest <= F(1, 100), "reserve for the binary split")
    require(0 < plain < total == sum(bonus), "reverse-order credit")
    return bonus, reserved
