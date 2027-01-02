"""Signed pressure balances and secants in the order-independent even deficit.

This file is used in the unrestricted minimum-10001 computation.
Only the integer certificate checks rely on it. See PARITY.md.
"""

from fractions import Fraction as F
from trit_reserve import S, require, outward


def collect(secants, rho, incidents, available, lengths, q):
    """Move the signed absence correction to the shared ledger.

    A larger interval diagonal also saves at least its difference
    times the missing fraction. Do not use the Schur coordinate here.
    """
    m = len(q)
    require(m == 8192 and len(lengths) == 18432 and min(lengths) >= 0, "prices")
    if not hasattr(secants, "missing_prices"):
        secants.missing_prices = []
    pay = []
    left = F()
    for g, s, d, x in zip(incidents, available, lengths[:m], q, strict=True):
        raw = g - rho * s
        if x:
            pay.append(-(-raw // 1) - d)
        else:
            left += max(0, raw)
            pay.append(0)
    secants.missing_prices.append(pay)
    print(
        "Provisional absence fee upper",
        outward(
            sum(
                max(F(), g - rho * s) for g, s in zip(incidents, available, strict=True)
            )
            / S,
            True,
        ),
        "after deferral upper",
        outward(left / S, True),
        flush=True,
    )
    return left


def reconcile(secants, block, cap, q, slack, diagonal, room, raises, incident):
    from variation_rebate import price, FACTOR, RATE
    from occupancy import loss

    require(
        len(secants.missing_prices) == 2
        and RATE == F(889, 1000)
        and FACTOR == F(1409, 16384)
        and 0 <= cap < 1,
        "common pressure regime",
    )
    shared = [
        s - max(a, b) for s, a, b in zip(slack, *secants.missing_prices, strict=True)
    ]
    linked = price(cap, q, shared, diagonal, room, raises, incident)
    start = F(linked, S)
    # Recompute the actual unpriced allowance, not the total mass of
    # all groups on which the prices happen to be small.
    law = block.law(10001)[0]
    missing = law[-2] - law[-1] - F(sum(q), S)
    ceiling = F(60, 890)
    require(0 <= missing <= ceiling and 0 <= min(q) <= max(q) <= S, "pooled nominal")
    # h does not depend on the tie order. The interpolations found
    # by loss() can differ between slices, never between parity cases.
    breaks = [F(i, 1000) for i in (0, 1, 2, 3, 4, 6, 9, 14, 25, 40)] + [ceiling]
    data = list(zip(q, shared, diagonal, room, raises, incident, strict=True))

    def bound(x, y):
        lo = max(F(), x - missing)
        hi = y
        rate = FACTOR * RATE * (2 * cap - RATE * (lo + hi))
        fixed = FACTOR * RATE**2 * lo * hi
        lower = []
        for tax in (F(), F(1, 200), F(1, 50)):
            z = rate - tax
            debit = sum(
                loss(-s - d - (a * z.numerator // z.denominator), c - d, r, p)
                for a, s, d, c, r, p in data
            )
            lower.append(F(debit, S) - fixed - tax * lo)
        return min(lower)

    values = [bound(x, y) for x, y in zip(breaks, breaks[1:])]
    result = min(start, max(values))
    print(
        "Shared variation loss upper",
        outward(start, True),
        "unpriced mass upper",
        outward(missing, True),
    )
    print(
        "Order-independent slices",
        len(values),
        "maximum loss upper",
        outward(max(values), True),
        "saving lower",
        outward(start - result),
        flush=True,
    )
    # Return an upward-rounded integer in the original units.
    return -(-result * S // 1)
