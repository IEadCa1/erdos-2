"""Retain the decrease in the signed mass when pricing old deficiencies.

The two deeper rank coefficients in physical units are 1/4 and 1/8.
The returned loss already incorporates their shared quadratic saving.
"""

from fractions import Fraction as F

from baseline import S, require
from occupancy import loss

RATE = F(894, 1000)
FACTOR = F(3, 16)


def rates(cap, allowances):
    require(
        0 <= cap < 1 and min(allowances) >= 0 and sum(allowances) <= S,
        "variation budget",
    )
    # Slopes are rounded down. Squared penalties are rounded up.
    l = 2 * FACTOR * cap * RATE
    b = FACTOR * RATE**2 * sum(allowances) / S
    return (
        [x * l.numerator // l.denominator for x in allowances],
        [-(-x * b.numerator // b.denominator) for x in allowances],
    )


def price(cap, q, slack, diagonal, room, raises, incident):
    linear, quadratic = rates(cap, q)
    debit = 0
    # Retest every vertex. Even if its old linear balance is positive
    # the added curvature has to be accounted for.
    for s, d, c, r, p, h, b in zip(
        slack, diagonal, room, raises, incident, linear, quadratic, strict=True
    ):
        require(0 <= r <= c and min(p, d, h, b) >= 0, "variation coefficients")
        debit += loss(-s - d - h, c - d - b, r, p)
    return debit
