"""An additional payment at 5 from unused rearrangement on the real 3-axis.

This calculation uses the prime 5 after retaining 2 and 3.
The scalar version leaves the earlier pair capacities unchanged. The
optional edge version uses the dependence on the old assignments as well.
See FIFTH.md for the derivation and for the one-sided rounding.
"""

from baseline import F, S, fmt, require, sub
from mixed_axes import Mixed
from prefix import SupportTree
from propagate import DEN


def clipped_mean(base, slope, loads, depth):
    """Lower the mean of min(base,(slope-load)_+) on any cell of depth e.

    loads[r-1] bounds the total mean of nonnegative terms belonging to
    binary depth r. The last entry collects all powers above the last
    exact depth. Loads are in units of 1/(3*DEN*S).
    """
    d = len(loads) - 1
    require(0 <= depth <= d and min(loads) >= 0 and base >= 0, "hinge table")
    if not base or slope <= 0:
        return F(0)
    scale = 3 * DEN * S
    heights = [0]
    for r, v in enumerate(loads[:-1], 1):
        heights.append(heights[-1] + (v << r))
    # For r in [0,slope-base], the shortfall is at most
    # base/(slope-r) times (load-r)_+. At r equal to the height
    # of the first k exact levels, only deeper terms need be paid.
    k0 = depth
    deficit = F(0)
    base = min(base, slope)
    first = min(heights[k0], int((slope - base) * scale))
    tail = sum(loads[k0:]) << k0
    deficit = F(heights[k0] - first + tail, scale) / (slope - F(first, scale))
    for j in range(k0 + 1, d + 1):
        if heights[j] > (slope - base) * scale:
            break
        tail = sum(loads[j:]) << k0
        deficit = min(deficit, F(tail, scale) / (slope - F(heights[j], scale)))
    return base * max(0, 1 - deficit)


def five_credit(
    k, tables, block, model, detail=True, old=None, *, deep=False, spare=None, hold=None
):
    """Use a scalar per binary depth, optionally repricing old-later pairs.

    With old group allowances, the second part of the payment is spent on
    the odd-only base and on pairs separately. All ceilings are changed
    before computing reserves or the order within an old depth.
    """
    from many import theta

    fraction = (
        theta(model)
        if k in (12376, 12377, 12384, 12385, 12389) and hold is not None
        else F(1)
    )
    linked = old is not None
    require(not deep or linked, "deep correction needs full assignment prices")
    W = block.law(k)[0][::2][::-1]
    K = model.K
    D, n = model.depth, block.size
    require(
        block.odd[:3] == (3, 5, 7)
        and (not linked or (len(old) == (D + 1) * n and isinstance(model, FiveEdges))),
        "order or allowances",
    )
    tree = SupportTree(block, 2)
    tree.check(block)

    def up(x):
        return -(-x // 1)

    L = max(16, D)
    masses = block.masses(k, L)[1:]
    qp = [[up(S * x * w) for x, w in zip(row, W)] for row in masses]
    qg = qp[:D] + [[sum(y) for y in zip(*qp[D:])]]
    (_, unit, slope, levels, _), hi = tables[2]
    low = tables[3][1]
    means = block.moments()

    def lower(t, e):
        if not e:
            return F(low[t][0], unit)
        return F(tables[0][3][t][e], 10**12 << e)

    def upper(t, e):
        head = (means[t] * slope * (e + 1) - hi[t][levels + 1 + e]) / unit
        if not e:
            return head
        return (head - F(low[t][e - 1], unit)) / (1 << e)

    end = L if linked else D
    subtotal = [F(0)] * (end + 1)
    profit = [0] * ((D + 1) * n)
    pairs = {}
    enhanced = [0] * D
    additional = F(0)
    more = F()
    layered = k in (12376, 12377, 12384, 12385, 12389) and hold is not None
    from slopes import profiles, value

    # Supports containing 7 have no children here. A nonzero
    # contribution needs 3, 5 and 7 absent from the starting support.
    for t in range(0, block.size, 8):
        h, j, u = t | 1, t | 2, t | 3
        rows = list(tree.out(t))
        d = sum((c * (W[r | 2] - W[j]) for r, bit, c in rows), F(0))
        require(d >= 0 and K[u] == W[u], "fifth support")
        if not d:
            continue
        s = min(W[j] - W[u] / 3, 2 * K[h] / 3 - W[u] + W[j])
        if hold is not None:
            # A portion of the real survival difference at support j
            # is now charged against the first ternary digit.
            if layered:
                current = model.fifth_ceil[t] + model.reorder[j // 2]
                earlier = model.reverse_spent[j // 2]
                require(current <= model.prepayment[j // 2], "higher ceiling")
                s = min(
                    W[j] - W[u] / 3 - 2 * current / 3,
                    2 * (K[h] - earlier) / 3 - W[u] + W[j],
                )
            else:
                s -= 2 * hold[j >> 1] / 3
                if hasattr(model, "surcharge"):
                    from variable_mark import improve

                    s += improve(model, W, t, hold)
            require(s > 0, "positive protected intercept at 5")
        if s <= 0:
            continue
        v = [0] * (L + 1)
        lighter = [0] * (L + 1)
        coefficients = {}
        for i in sub(block.full ^ t):
            inc = 3 * DEN if i & 3 == 1 else 0
            flat = 2 * DEN if not i & 3 else 0
            short, long = model.B[h].get(i, (0, 0))
            if i & 3 == 0:
                require(model.B[u][i] == (DEN, DEN), "5-hit coefficient")
            a = inc + max(flat, 2 * short)
            b = inc + max(flat, 2 * long)
            if spare:
                coefficients[i] = (a, b)
            # When both depths exceed D their edge has been omitted.
            # Before clipping on the later cylinder the entire deep B
            # at j can pay the cost of raising this hinge. See DEEP.md.
            net = max(0, b - 2 * model.B[j].get(i, (0, 0))[1]) if deep else b
            for e in range(L + 1):
                v[e] += qp[e][i] * (a if e < D else b)
                lighter[e] += qp[e][i] * (a if e < D else net)
        if layered:
            from carried import at_five
        else:
            from variable_mark import at_five
        at_five(model, t, v, lighter)
        # The first slice costs d. On the remainder, each X_i earns
        # the increment of the support price in the direction of i.
        if linked:
            rate = {
                i: sum(int(c * DEN) for r, bit, c in rows if i & bit)
                for i in sub(block.full ^ j)
            }
            raised = [sum(qg[r][i] * z for i, z in rate.items()) for r in range(D)]
            top = F(sum(w << (r + 1) for r, w in enumerate(raised)), S * DEN)
            beta = [
                int(
                    DEN
                    * clipped_mean(top / fraction, s - d / fraction, v, r)
                    * fraction
                    / top
                )
                if top
                else 0
                for r in range(D + 1)
            ]
            height = max(0, lower(j, 0) - upper(t, 0) / 4)
            each = [int(height * F(3 * a * S, 2 * DEN)) for a in beta[1:]]
            # The saving per unit of x_i reduces the usable deficit
            # coefficient by the same amount. Round down to scale S later.
            for i, z in rate.items():
                if z:
                    for r, w in enumerate(each):
                        profit[r * n + i] += w * z
            use = [None] * D
        allocation = spare.loads(model, j, qp, qg, coefficients, v, 5) if spare else {}
        if layered:
            views = profiles(spare, model, j, qp, qg, coefficients, v, 5)
        for e in range(end + 1):
            gain = fraction * clipped_mean(d / fraction, s, lighter if e > D else v, e)
            used = 0
            if e:
                first, last = model.grid[min(e, D + 1) - 1][j]
                spent = sum(
                    sum((qg[r][i] << min(e, r + 1)) for r in range(D)) * a * first
                    + ((qg[D][i] << e) * b * last if e <= D else 0)
                    for i, (a, b) in model.B[j].items()
                )
                room = K[j] - F(spent, S * DEN * DEN)
                extra = F()
                if layered:
                    extra = views[min(e - 1, 3)][1]
                    room += extra - model.reorder[j // 2]
                require(room >= 0, "fifth room")
                gain = min(gain, room * 2 / 3)
                if linked and e <= D:
                    choice = [beta[max(r + 1, e)] for r in range(D)]
                    charge = sum(
                        (w << min(e, r + 1)) * a
                        for r, (w, a) in enumerate(zip(raised, choice))
                    )
                    limit = int((room * F(2, 3) - gain) * (S * DEN**2))
                    if charge > limit:
                        choice = [a * limit // charge for a in choice]
                    used = sum(
                        (w << min(e, r + 1)) * a
                        for r, (w, a) in enumerate(zip(raised, choice))
                    )
                    require(0 <= used <= limit and min(choice) >= 0, "fifth extra room")
                    # At t the old penalty decreases. It must remain
                    # nonnegative even on edges that are later omitted.
                    small = model.grid[e - 1][t][0]
                    require(
                        all(
                            8 * model.B[t][i][0] * small >= 3 * w * max(choice)
                            for i, w in rate.items()
                        ),
                        "fifth price at the miss support",
                    )
                    use[e - 1] = choice
                    enhanced[e - 1] += int(max(choice) > 0 and top > 0)
            height = max(F(0), lower(j, e) - upper(t, e) / 4)
            if spare and e >= 2:
                light, space = allocation[min(e - 1, D)]
                improved = min(
                    fraction * clipped_mean(d / fraction, s, light, e),
                    gain + (space - extra) * F(2, 3),
                )
                if improved > gain:
                    additional += (improved - gain) * height * F(3, 2)
                    gain = improved
            require(0 <= gain <= d, "fifth amount")
            if e and layered:
                (inc, _idx) = value(views[min(3, e - 1)], e, d / fraction, s, 5)
                inc *= fraction
                fresh = min(
                    inc,
                    (views[min(3, e - 1)][1] - extra + room) * F(2, 3)
                    - F(used, S * DEN**2),
                )
                if fresh > gain:
                    step = (fresh - gain) * height * F(3, 2)
                    more += step
                    gain = fresh
            subtotal[e] += gain * height * F(3, 2)
        if linked:
            pairs[t] = rate, use
    total = sum(subtotal)
    if detail:
        if spare:
            print("Unused prices at 5 lower", fmt(additional, False))
        if deep:
            print("Deep old and later payments applied at 5")
        print("5-miss transfer by depth", *[fmt(x, False) for x in subtotal])
    if linked:
        dec = [a // DEN for a in profit]
        bonus = F(sum(x * y for x, y in zip(dec, old)), S * S)
        model.base5_dec = dec
        model.ceiling = [x - y for x, y in zip(model.ceiling, dec)]
        model.overlay = pairs
        require(
            min(model.ceiling) >= S * tables[-1] / block.law(k)[0][-1],
            "tightened deficit",
        )
        if detail:
            print(
                "5-miss old base lower",
                fmt(bonus, False),
                "supports repriced",
                enhanced,
            )
        total += bonus
    if detail:
        print("5-miss extra deduction lower", fmt(total, False))
    if layered:
        print("Additional slope payment at 5 lower", fmt(more, False), flush=True)
    return total


class FiveEdges(Mixed):
    """The hit gains 3/2 times a common coefficient, the miss loses 3/8."""

    def price(self, i, j, amount):
        d, s = divmod(i, self.size)
        e, t = divmod(j, self.size)
        high = d == self.depth
        require(not high or e < self.depth, "ineligible mixed price")
        w = 8 * self.B[t][s][high] * self.grid[e][t][high]
        if not high and e < self.depth and t & 5 == 0 and s & 2 == 0:
            data = self.overlay.get(t & ~2)
            if data:
                rate, use = data
                w += (12 if t & 2 else -3) * rate[s] * use[e][d]
                require(w >= 0, "negative fifth edge")
        return amount * w // (8 * DEN * DEN)
