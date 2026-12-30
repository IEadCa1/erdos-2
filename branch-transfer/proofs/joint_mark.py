"""A fifth-prime loss on columns containing both 3 and 5.

The two offsets on the support tree are fixed before seeing any
residues. The conditional comparison clips only a small reserve.
"""

from baseline import F, S, fmt, require
from fifth import clipped_mean
from mixed_axes import DEN, up
from prefix import SupportTree
from triadic import root_intervals


def payment(block, tables, top, delta, weights, hold, minimum, epsilon, model=None):
    n = block.size
    require(
        n == 8192
        and block.last == 43
        and minimum
        in (12376, 12377, 12384, 12385, 12389, 12391, 12394, 12397, 12398, 12421)
        and block.odd[:3] == (3, 5, 7),
        "pair of adjacent old axes",
    )
    tree = SupportTree(block, 2)
    tree.check(block)
    scale = 3 * DEN * S
    # The support mask keeps the same weight at the substitute chain.
    (_, unit, slope, e, _), full = top
    require(e == 28 and len(delta) == n and unit == 10**11, "joint counts horizon")
    base = tables[3][1]
    old = root_intervals(tables, block)[0]
    means = block.moments()
    masses = block.masses(minimum, 20)[1:]
    fees = [
        block.zeta([up(S * a * w) for a, w in zip(row, weights)])[::-1]
        for row in masses
    ]
    out = hold.copy()
    nodes = {s: (1 - epsilon) * (weights[s + 3] - weights[3]) for s in range(0, n, 4)}
    require(min(nodes.values()) >= 0 and max(nodes.values()) < F(2, 100), "node shifts")
    gross = F()
    lost = [F() for _ in range(4)]
    max_loss = F()
    subtotal = [F(), F()]
    layered = minimum in (12376, 12377, 12384, 12385, 12389)
    if layered:
        model.fifth_ceil = {}
    for s, eta in nodes.items():
        j = s | 2
        u = s | 3
        edges = list(tree.out(s))
        price = sum((a * (nodes[v] - eta) for v, _, a in edges), F())
        limit = sum((a * nodes[v] for v, _, a in edges), F())
        require(
            0 <= price <= limit and all(nodes[v] >= eta for v, _, a in edges),
            "support drift",
        )
        if layered:
            model.fifth_ceil[s] = limit
        pos = j >> 1
        ceiling = weights[u] - hold[pos] - eta
        out[pos] += eta + limit
        if not limit:
            continue
        if model is not None:
            require(
                model.K[u] == weights[u]
                and all(pair == (DEN, DEN) for pair in model.B[u].values()),
                "unchanged hit funds",
            )
        # On cells of depth greater than three all deeper assignment
        # pairs on this support were left unused in the binary forms.
        loads = [z[u] * (3 * DEN) for z in fees]
        require(
            scale * (ceiling - limit)
            >= sum((v << r) for r, v in enumerate(loads[:3], 1)),
            "drop all deeper unused amounts",
        )
        lower = [limit - clipped_mean(limit, ceiling, loads, d) for d in range(4)]
        require(0 <= min(lower) <= max(lower) <= limit, "conditional loss")
        max_loss = max(max_loss, max(lower))
        pay = full[u][e + 1 :]
        require(len(pay) == len(delta[u]) == e + 1, "root dimensions")
        restricted = (
            means[u] * slope * 2
            - sum(F(a + b, 2 << k) for k, (a, b) in enumerate(zip(pay, delta[u])))
        ) / unit
        require(restricted >= 0 and price >= 0, "restricted height")
        gain = max(F(), old[u] - restricted)
        gross += price * gain
        subtotal[0] += price * old[u]
        subtotal[1] += price * restricted
        for d in range(4):
            amount = means[u] * slope * (d + 1) - pay[d] - (base[u][d - 1] if d else 0)
            require(amount >= 0, "upper joint increment")
            lost[d] += lower[d] * amount / (unit << d)
    penalty = max_loss * F(145, 10**6)
    if minimum in (12376, 12377, 12384, 12385, 12389, 12391, 12394):
        require(
            all(weights[s + 3] - weights[0] >= out[(s + 2) // 2] for s in nodes),
            "uniform support room",
        )
        net = gross
        print("The total old assignment bound eliminates the clip at 15")
    else:
        net = gross - sum(lost) - penalty
        require(net < gross, "subtracted clipping costs")
    require(
        0 < net
        and max(out)
        < (
            F(40, 100)
            if minimum in (12376, 12377)
            else F(25, 100)
            if minimum == 12384
            else F(15, 100)
            if layered
            else F(7, 100)
        ),
        "net joint pressure",
    )
    print(
        "Common table weighted lower",
        fmt(subtotal[0], False),
        "proxy upper",
        fmt(subtotal[1]),
    )
    print("Mixed 3 and 5 gross lower", fmt(gross, False))
    if minimum not in (12376, 12377, 12384, 12385, 12389, 12391, 12394):
        print("Four depth corrections upper", *[fmt(y) for y in lost])
        print("Extension correction upper", fmt(penalty), "largest hold", fmt(max(out)))
    print("Joint column payment lower", fmt(net, False), flush=True)
    return net, out
