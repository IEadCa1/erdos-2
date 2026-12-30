"""Use the joint binary truncation losses to recover deeper charges.

A comparison through two digits can share its rearrangement cost with
one through three digits. On each support both retain the same labels
as the original prices. The early balance forms have their own ledger.
"""

import gzip

from baseline import HERE, F, S, fmt, require
from mixed_axes import DEN, up
from prefix import SupportTree

MAXIMUM = F(138, 1000)


def selection(block):
    # This file contains only proposals to retain some or all of the
    # first three incremental prices. Unused proposals have no effect.
    use = {}
    with gzip.open(HERE / "prefix-shares.gz", "rt", encoding="ascii") as records:
        n = int(records.readline())
        require(0 <= n <= 500000, "prefix proposal count")
        for k in range(n):
            t, i, *rates = map(int, records.readline().split())
            require(
                t in range(0, block.size, 8)
                and i in range(0, block.size, 2)
                and not t & i
                and len(rates) == 3
                and 0 <= min(rates) <= max(rates) <= 10**6
                and (t, i) not in use,
                "prefix proposal",
            )
            use[t, i] = rates
        require(not records.read().strip(), "prefix proposal end")
    return use


def free_sign(model, t, high):
    """Reserve from the actual earlier prices, not all possible edges."""
    use = model.early_usage
    require(t % 2 == 0 and use.D == 3, "miss at both five and seven")
    charge = [0] * 4
    for i, prices in model.B[t].items():
        for e in range(4):
            scale = model.grid[e][t]
            for d, group in enumerate(high):
                if not group[i] or min(e, d) == 3:
                    continue
                cap = prices[int(d == 3)] * scale[int(d == 3)]
                paid = use.keep(i, t, d, e, cap)
                require(0 <= paid <= cap, "original retained fraction")
                charge[e] += (group[i] << (min(d, e) + 1)) * paid
    room = model.K[t] - F(max(charge), S * DEN**2)
    require(room >= 0, "retained reserve")
    return room


def choose(hit, free, leave, alpha, beta, volume, entries, t, upper, use):
    """Extend only the portion needed by a selected contact. Check the
    exact maximum over all four possible starting levels."""
    require(free > 16 * beta and leave >= 0 and volume > 0, "room for shifting")
    tails = [0, 0, 0]
    for i, j, c in entries:
        w = upper[i] * c
        ratios = use.get((t, i), (0, 0, 0))
        for e in range(3):
            tails[e] += w * max(ratios[e:])
    a, b, c = [F(x, S * DEN * 10**6) for x in tails]
    require(0 <= c <= b <= a <= volume, "nested portions")
    cost = [2 * volume + 2 * b + 4 * c, 4 * a + 4 * c, 8 * b, 16 * c]
    slopes = [8 * beta] * 3 + [16 * beta]
    moved = max(0, max(up(DEN * (x - hit) / (free - y)) for x, y in zip(cost, slopes)))
    r = max(x + y * moved / DEN for x, y in zip(cost, slopes))
    if moved > alpha or r > MAXIMUM or 5 * r > 4 * leave:
        # Use a smaller common share only on the active positive depths.
        r = max(F(), min(MAXIMUM, hit + alpha * free / DEN, 4 * leave / 5))
        moved = max(0, up(DEN * (r - hit) / free))
        room = [r - y * moved / DEN for y in slopes]
        if min(room) < 0:
            return F(), 0, 0, 0
        first = min(DEN, int(DEN * room[0] / (2 * volume)))
        spare = room[0] - 2 * volume * first / DEN
        if first < DEN:
            require(
                0 <= moved <= alpha
                and hit + moved * free / DEN >= r
                and r + 4 * beta * moved / DEN <= leave
                and room[0] >= 2 * volume * first / DEN,
                "restoration and zero cutoff",
            )
            return r, moved, first, 0
        factor = min(
            [DEN]
            + [
                int(DEN * z / x)
                for x, z in zip((cost[0] - 2 * volume, *cost[1:]), (spare, *room[1:]))
                if x
            ]
        )
    else:
        first = factor = DEN
    base = first * volume / DEN
    d = F(factor, DEN)
    v = moved * beta / DEN
    mass = [base - d * a, d * (a - b), d * (b - c), d * c + v]
    require(min(mass) >= 0 and sum(mass) == base + v, "portions")
    check = max(
        sum(mass[e] * (1 << e) for e in range(j + 1, 4)) + mass[j] * (2 << j)
        for j in range(4)
    )
    require(
        0 <= moved <= alpha
        and hit + moved * free / DEN >= r
        and check <= r
        and r + max(d * a + v, 2 * (d * b + v), 4 * (d * c + v)) <= leave,
        "four cutoffs",
    )
    return r, moved, first, factor


def apply(model, t, entries, shares, use):
    """Return signed price changes on the original early contacts.

    The extra increments have the same columns and the same tie orders.
    Restore the nominal prices through digit three before inserting
    these changes. Full-mask sign tests already reserve their cost.
    """
    spare = model.early_usage
    block = spare.block
    width = block.width
    n = block.size
    for i, j, coefficient in entries:
        rates = use.get((t, i), (0, 0, 0))
        for e, share in enumerate(shares):
            if not rates[e] or not share:
                continue
            u = share * coefficient
            for extra in (0, 1):
                k = t + extra
                w = block.pool.address[1][k]
                x = 3 * width + j
                y = (4 + e) * width + w
                require(
                    0 <= j < width - 1
                    and 0 <= w < width - 1
                    and t % 8 == 0
                    and i & k == 0
                    and i % 2 == 0,
                    "live prefix pair",
                )
                scale = spare.q[3 * n + i] * spare.f[e * n + k] // (2 * S)
                b = model.B[k][i][1]
                price = scale * b * model.grid[e][k][1] // (DEN**2)
                raw = price if not e else min(price, spare.retain[e].get((x, y), 0))
                if extra:
                    require(model.grid[e][k][1] == DEN, "unaltered trit hit")
                    new = raw + scale * u // DEN**2
                    require(new * DEN**2 <= scale * (DEN * b + u), "hit price")
                else:
                    require(2 * DEN * b >= u, "miss sign")
                    new = min(raw, scale * (2 * DEN * b - u) // (2 * DEN**2))
                    require(
                        2 * new * DEN**2 <= scale * (2 * DEN * b - u), "miss payment"
                    )
                change = (new - raw) * rates[e] // 10**6
                if change:
                    model.prefix_edges[e].append((x, y, change))


def credit(block, tables, W, k, model, hold):
    require(
        block.last == 43
        and k in (12376, 12377, 12384, 12385, 12389)
        and model.depth == 3,
        "prefix comparison",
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
    kept = selection(block)
    model.prefix_edges = [[], [], []]
    plain = total = largest = count = 0
    erode = active = shared = 0
    worst = (F(10), 0)
    for t in range(2, n, 4):
        rel = model.reorder[t // 2]
        if rel:
            require(rel <= hold[t // 2], "joint protection at five")
            if t & 4:
                a = free_sign(model, t, upper)
                require(a >= rel, "5+7 miss reserve")
                worst = min(worst, (a - rel, t))
    print("5+7 reserve slack", worst[1], fmt(worst[0], False), flush=True)
    for t in range(0, n, 4):
        h = t + 1
        edges = [(bit, int(a * DEN)) for v, bit, a in tr.out(t)]
        entries = []
        whole = debit = upper_deep = upper_shallow = 0
        alpha = model.B[h][0][1]
        for i, (short, long) in model.B[h].items():
            q = DEN + sum(a for bit, a in edges if i & bit)
            require(long == alpha and 0 <= long <= short <= q, "trit coefficient")
            debit += (short - alpha) * sh[i]
            upper_deep += upper[-1][i]
            upper_shallow += sh[i]
            j = block.pool.address[0][i]
            if q > alpha and j < width - 1:
                entries.append((i, j, q - alpha))
                whole += upper[-1][i] * (q - alpha)
        side = model.reorder[t // 2]
        whole = max(1, whole)
        hit = model.K[h] - W[0] * F(alpha, DEN) - F(debit, S * DEN)
        price = F(whole, S * DEN)
        if not t & 4 and max(block.pool.address[1][t : h + 1]) < width - 1:
            leave = free_sign(model, t, upper)
            free = W[0] - F(upper_shallow, S)
            beta = F(upper_deep, S)
            r, moved, first, last = choose(
                hit - side,
                free,
                leave - side,
                alpha,
                beta,
                price,
                entries,
                t,
                upper[-1],
                kept,
            )
            erode += moved > 0
            active += first > 0
            shared += first == DEN and last == DEN
            shares = (last, last, last)
            base_fraction = F(first, DEN)
            apply(model, t, entries, shares, kept)
        else:
            miss = model.K[t] - F(
                sum(
                    a * sh[i] + 8 * b * upper[-1][i] for i, (a, b) in model.B[t].items()
                ),
                S * DEN,
            )
            if t & 4:
                base = t ^ 4
                v = sum((a * (W[u | 4] - W[t]) for u, bit, a in tr7.out(base)), F())
                require(v >= 0, "seven-hit cost")
                miss -= F(15, 8) * v
            bound = free_sign(model, t, upper)
            if t & 4:
                bound -= F(15, 8) * v
            free = W[0] - F(upper_shallow, S)
            beta = F(upper_deep, S)
            require(bound >= side, "room above alternate order")
            r, moved, first, last = choose(
                hit - side,
                free,
                bound - side,
                alpha,
                beta,
                price,
                entries,
                t,
                upper[-1],
                {},
            )
            base_fraction = F(first, DEN)
        require(hit + moved * free / DEN >= r + side, "order funds combined")
        r += side
        require(0 <= base_fraction <= 1, "marked base share")
        reserved[(t | 2) >> 1] += r
        model.reverse_spent[(t | 2) >> 1] = r
        miss_hi = (slope * means[t] - high[t][depth + 1]) / unit
        direct = F(3 * low[t][0], 4 * unit)
        marked = max(direct, F(low[h][0], unit) - miss_hi / 2)
        cap = int(S * (direct + (marked - direct) * base_fraction))
        copy = int(S * direct)
        require(0 <= copy <= cap, "binary-free prices")
        for i, j, coefficient in entries:
            amount = lower[i] * coefficient
            x = amount * cap // (S * DEN)
            bonus[j] += x
            total += x
            plain += amount * copy // (S * DEN)
        largest = max(largest, r)
        count += r > 0 and marked > direct
    print("Reverse-order supports", count, "largest reserve", fmt(largest))
    print("Without reordering, copy price lower", fmt(F(plain, S), False))
    print("Deep binary-free price lower", fmt(F(total, S), False))
    print("Four possible cutoffs", active, "full", shared, "moved", erode)
    print("Prefix price changes", *[len(v) for v in model.prefix_edges])
    print(
        "Prefix constant changes",
        *[fmt(F(2 * sum(k for i, j, k in v), S), False) for v in model.prefix_edges],
        flush=True,
    )
    require(
        0 < largest <= max(F(1, 100), MAXIMUM) and total == sum(bonus) > plain,
        "nontrivial shift",
    )
    return bonus, reserved
