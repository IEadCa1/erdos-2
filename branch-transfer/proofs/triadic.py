"""A simultaneous lower bound on overlaps using the actual first ternary label.

The three measures of Section 4 of TRIADIC.md are combined by a product
on the union of supports. No assumed independence of actual assignments
or color counts enters this artificial product. All estimates are one-sided.
"""

from copy import copy
from math import prod

from baseline import F, S, fmt, require
from mixed_axes import DEN, up

# Cut the loss from the initial normalization here, even if it is larger.
LIMIT = F(1, 2500)
# Lower target per color after deleting the excess over individual capacities.
FLOOR = F(2184, 10000)
# Bound the possible cost of replacing one missing first-level assignment.
ANCHOR_CAP = F(1, 10)
# The protected fraction of an even target's original allowance.
EVEN = F(7, 10)
ODD = F(1, 2)
# This includes the two-billion extension, all seven additional later columns and the final tail with its small multiplicative error.
EXTENSION = F(3, 10000)


def subset_sum(values):
    """Exact subset sums. The input is indexed by masks on primes 5 to 43."""
    z = values.copy()
    size = len(z)
    require(size > 0 and not size & (size - 1), "power-of-two table")
    step = 1
    while step < size:
        for a in range(0, size, 2 * step):
            for i in range(a, a + step):
                z[i + step] += z[i]
        step *= 2
    return z


def cubes(values):
    """Total weight for each exact union of three (possibly equal) masks."""
    z = [x**3 for x in subset_sum(values)]
    size = len(z)
    step = 1
    while step < size:
        for a in range(0, size, step * 2):
            for i in range(a, a + step):
                z[i + step] -= z[i]
        step *= 2
    require(min(z) >= 0 and sum(z) == sum(values) ** 3, "cubic convolution")
    return z


def three_colors(capacities, anchors, volume, price_limit, rate=ANCHOR_CAP):
    """Return the lower integral of the weighted minimum over the three colors.

    All capacities are upper integers in units 1/S. The first-power
    allowances in anchors are lower integers in the same units.
    """
    require(
        len(capacities) == len(anchors)
        and min(anchors) >= 0
        and min(capacities) >= 0
        and rate > 0
        and price_limit > 0
        and volume > 0,
        "triadic parameters",
    )
    off = subset_sum(capacities)[::-1]
    z = []
    for amount, bound in zip(anchors, off):
        if amount == 0:
            z.append(0)
            continue
        d = F(bound, S)
        h = max(min(price_limit, d / 2) ** 2, min(price_limit, d / 3) ** 3 / rate)
        require(h > 0, "eligible volume")
        # Floor the lower numerator of (amount/S)/h at scale S.
        z.append(int(amount / h))
    weight = subset_sum(z)[::-1]
    mass = cubes(capacities)
    # A triple in three prescribed distinct colors can use at most a
    # sixth of the ordered union budget. The six permutations are disjoint.
    target = int(6 * volume * S**3)
    require(target > 0, "positive triple mass")
    remaining = target
    value = 0
    last = 0
    for v, u in sorted(zip(weight, mass)):
        take = min(remaining, u)
        value += v * take
        last = v
        remaining -= take
        if not remaining:
            break
    require(remaining == 0, "triple capacity")
    # The dual threshold eliminates any dependence on a proposed primal
    # assignment. The integer expression below is identical to the sum.
    dual = last * target - sum(max(0, last - v) * u for v, u in zip(weight, mass))
    require(dual == value and value >= 0, "triple dual")
    return F(value, 6 * S**4), F(last, S), weight


def initial_data(k, block):
    """Allowances by support, with just the first power of 3 isolated."""
    require(
        (k in (10001, 12465) or 12376 <= k <= 12427)
        and block.last == 43
        and block.odd[0] == 3,
        "current old block",
    )
    W = block.law(k)[0][::2][::-1]
    odd, even = block.masses(k, 0)
    n = len(W) // 2
    primes = block.odd[1:]
    a = [
        F(1, 3 * prod(p - 1 for j, p in enumerate(primes) if t >> j & 1))
        for t in range(n)
    ]
    for m in range(1, (k - 1) // 3 + 1, 2):
        if m % 3 == 0:
            continue
        x = m
        t = 0
        for j, p in enumerate(primes):
            if x % p == 0:
                t |= 1 << j
                while x % p == 0:
                    x //= p
        if x == 1:
            a[t] -= F(1, 3 * m)
    w = [x * z for x, z in zip(a, W[1::2])]
    old = [x * z for x, z in zip(odd[1::2], W[1::2])]
    ev = [x * z for x, z in zip(even[1::2], W[1::2])]
    free = sum(x * z for x, z in zip(even[::2], W[1::2]))
    require(
        sum(old) == W[1] - W[0] and all(0 <= x <= z for x, z in zip(w, old)),
        "old first-power masses",
    )
    require(sum(ev) + free < block.law(k)[0][-1], "initial deficit bound")
    return W, w, old, ev, free


def root_intervals(tables, block):
    (_, unit, slope, e, _), hi = tables[2]
    low = tables[3][1]
    means = block.moments()
    require(
        e == 28 and len(means) == len(hi) == len(low) == block.size,
        "root interval size",
    )
    down = []
    upper = []
    for m, a, b in zip(means, hi, low):
        # Evaluate the total by summing root values with geometric weights.
        l = sum(v << (e - j) for j, v in enumerate(b))
        u = (
            m * slope * (1 << (e + 2))
        )  # mean multiplier of an unrestricted binary exponent is 2
        u -= sum(v << (e - j) for j, v in enumerate(a[e + 1 :]))
        scale = unit << (e + 1)
        require(0 <= l <= u, "root interval")
        down.append(F(l, scale))
        upper.append(u / scale)
    return down, upper


def check(tables, block, k, model):
    W, w, odd, ev, free = initial_data(k, block)
    lo, hi = root_intervals(tables, block)

    # The conditional pressure on one residue of 3 after cutting the
    # overhang on every later support. The missing old row is charged once.
    def lower(theta):
        return (theta * W[1] - free) / 3 - sum(hi[::2]) / 2 - EXTENSION - F(1, 12464)

    all_old = sum(odd) + sum(ev)
    small = lower(1 - LIMIT)
    large = lower(W[0] / W[1])
    require(small >= FLOOR and min(model.K[1::2]) >= F(86, 100), "ternary pressure")
    require(
        F(86, 100) * (3 * FLOOR - all_old) >= W[1] * (ANCHOR_CAP + 2 * ODD / 3),
        "reserve for replacing missing assignments and odd pairs",
    )
    worst = LIMIT * F(86, 100) * (3 * large - all_old)
    u = []
    for t, (x, y) in enumerate(zip(odd, ev)):
        allowance = hi[2 * t + 1] - lo[2 * t] / 2
        require(allowance >= 0, "later increment")
        u.append(up(S * (allowance + ODD * w[t] + (x - w[t]) + EVEN * y)))
    missing = (1 - ODD) * sum(w) + (1 - EVEN) * sum(ev)
    require(missing < FLOOR, "positive color targets")
    volume = FLOOR**2 * (FLOOR - missing)
    val, threshold, weight = three_colors(u, [int(S * t) for t in w], volume, FLOOR)
    import potentials

    alternative = potentials.gain(u, weight, FLOOR, FLOOR - missing)
    print("Constant triple certificate lower", fmt(val, False))
    gain = min(max(val, alternative), worst)
    require(gain > 0, "rainbow lower bound")
    print(
        "First ternary anchors", fmt(sum(w)), "odd", fmt(sum(odd)), "even", fmt(sum(ev))
    )
    print(
        "After clipping per color lower",
        fmt(small, False),
        "combined loss upper",
        fmt(missing),
    )
    print(
        "Triple volume lower",
        fmt(volume, False),
        "union threshold",
        fmt(threshold, False),
    )
    print("Large normalization loss credit lower", fmt(worst, False))
    print("Three-color credit lower", fmt(gain, False), flush=True)
    # For each support T the pointwise debit on the real survival
    # difference at 3 is at most this amount. Include every T here.
    reserved = [LIMIT + F(v, S) for v in subset_sum([up(S * t) for t in w])[::-1]]
    require(max(reserved) < F(21, 1000), "ternary reserve")
    return gain, reserved


def improve(
    k, tables, block, model, old, f, spare, original, palette=None, budget=None
):
    """Redo the affected 5 and 7 allowances after retaining the ternary debit.

    The original, larger proof still applies to the balance caps. In the
    integrated proof pay only the decrease of overlay on each 5-hit edge.
    """
    from fifth import five_credit
    from seven import seven_credit

    require(
        model.depth == 3 and spare and len(old) == len(f) == 4 * block.size,
        "triadic comparison",
    )
    require(10 * min(model.ceiling) >= 7 * S, "unpriced ternary targets")
    if palette is None:
        gain, reserved = check(tables, block, k, model)
    else:
        if k in (12376, 12377, 12384, 12385, 12389, 12391):
            model.early_usage = spare
        gain, reserved = palette.check(tables, block, k, model, budget)
    smaller = copy(model)
    # This copy will use the new profile in five_credit. The old
    # (more expensive) coefficient is kept for the deficit proof.
    smaller.ceiling = [a + b for a, b in zip(model.ceiling, model.base5_dec)]
    q5 = five_credit(
        k, tables, block, smaller, False, old, deep=True, spare=spare, hold=reserved
    )
    q7 = seven_credit(
        k, tables, block, smaller, False, deep=True, spare=spare, hold=reserved
    )
    require(set(smaller.overlay) == set(model.overlay), "same fifth supports")
    diff = [0] * 3
    n = block.size
    for t, (prices, previous) in model.overlay.items():
        new, table = smaller.overlay[t]
        require(prices == new, "same fifth directions")
        column = [sum(old[r * n + i] * x for i, x in prices.items()) for r in range(3)]
        for e, (x, y) in enumerate(zip(previous, table)):
            for r, (a, b) in enumerate(zip(x, y)):
                if a > b:
                    diff[e] += (
                        (column[r] << min(r + 1, e + 1)) * (a - b) * f[e * n + t + 2]
                    )
    loss = F(3 * sum(diff), 2 * S * S * DEN * DEN)
    require(
        all(a <= b for a, b in zip(model.ceiling, smaller.ceiling)), "deficit baseline"
    )
    print(
        "Fifth credit with protection lower", fmt(q5, False), "seventh", fmt(q7, False)
    )
    print("Nominal transfers less protected transfers upper", fmt(original - q5 - q7))
    if k in (12376, 12377, 12384, 12385, 12389, 12391, 12394, 12397, 12398):
        # A single smaller factor on both sides of the fifth-prime
        # transfer. All signed prices are rebuilt from these factors.
        require(palette is not None and palette.second is not None, "matched factors")
        for t, (prices, earlier) in list(model.overlay.items()):
            later = smaller.overlay[t][1]
            model.overlay[t] = (
                prices,
                [[min(u, v) for u, v in zip(x, y)] for x, y in zip(earlier, later)],
            )
        print("Previous upper charge avoided by repricing", fmt(loss))
        loss = F()
    print("Fifth overlay replacement upper", fmt(loss))
    net = gain + q5 + q7 - original - loss
    print("Net ternary gain lower", fmt(net, False), flush=True)
    return net
