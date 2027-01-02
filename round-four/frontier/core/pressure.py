"""Extra three-class demand from the base with neither 2 nor 3 exposed.

Two first-hit orderings enter different inequalities. The assignments
on terms that survive the preliminary comparisons are never changed.
"""

from baseline import F, fmt, require
from prefix import SupportTree
from triadic import subset_sum


def prices(tables, block):
    """Compute a lower g_i for each possible incidence above three."""
    tree = SupportTree(block, 1)
    tree.check(block)
    (_, unit, _, e, flag), lo = tables[3]
    require(flag == 1 and e == 28 and block.size == len(lo) == 8192, "base source")
    scale = 10**9
    p = [0] * 4096
    for s in range(4096):
        i = s * 2
        amount = lo[i][0]
        require(amount >= 0, "old base")
        p[s] += scale * amount
        for u, bit, a in tree.out(i):
            x = int(a * scale) * amount
            p[s] += x
            p[u // 2] -= x
    g = [F(x, scale * unit) for x in subset_sum(p)[::-1]]
    require(min(g) >= 0 and max(g) * 3 <= 2, "deficit slopes")
    return g


def improve(tables, block, p, W, small, total, base, free, old):
    require(
        p.k in (12375, 12377, 12384, 12385, 12389, 12391, 12394, 12397, 12398, 12421)
        and p.limit
        == (
            F(154, 100000)
            if p.k in (12375, 12377, 12384)
            else F(123, 100000)
            if p.k in (12375, 12377, 12384, 12385, 12389)
            else F(11, 10000)
        )
        and small > old,
        "sharpened three-class budget",
    )
    # First comparison. Assign only even rows avoiding three until
    # their union has been measured. Their old weights use W[t+3].
    g = prices(tables, block)
    v = block.masses(p.k, 0)[1]
    front = sum(a * w * x for a, w, x in zip(g, W[1::2], v[::2])) / 2
    # In a small-loss case the measured weighted later mass in a color
    # is at least small - old before trimming. The sum version uses
    # three such lower bounds with a single old allowance.
    t = 1 - p.limit
    slope = free / 3 + base + small - old
    add = min(front + p.limit * W[1] / 3, t * front + p.limit * slope)
    small += add
    # Second comparison. Keep the original even assignments. Every
    # deficit at a no-three target has coefficient one to spend.
    # Loss at the other targets is covered by the preliminary gap divided by .895.
    nominal = sum(
        h * (w0 * x0 + w1 * x1)
        for h, w0, w1, x0, x1 in zip(g, W[::2], W[1::2], v[::2], v[1::2])
    )
    extra = F(3, 2) * (
        nominal
        - F(
            116
            if p.k == 12375
            else 115
            if p.k == 12377
            else 114
            if p.k == 12384
            else 113
            if p.k <= 12391
            else 112
            if p.k in (12394, 12397)
            else 111,
            8950,
        )
        * max(g)
    )
    require(extra > 0 and 0 < 3 * small - old <= W[1], "combined correction")
    # The cost before normalization contains theta * sum k M.
    # Its unused fraction improves the combined demand.
    total += extra + p.limit * (3 * small - old)
    print("Base payment for a single trit lower", fmt(front, False))
    print("Single trit with normalization lower", fmt(add, False))
    print("Base payment on the combined demand lower", fmt(extra, False))
    print("Combined normalization gain lower", fmt(p.limit * (3 * small - old), False))
    return small, total
