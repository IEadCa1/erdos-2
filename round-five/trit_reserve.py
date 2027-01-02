"""A signed-reserve test and a normalization-dependent trit demand.

The two bounds use the same *total* even deficit. The exposure prices,
link matrices and trit matrix all stay fixed. See DEFICIT.md.
"""

from dataclasses import dataclass
from fractions import Fraction as F

S = 1 << 60
TAX = F(1, 100)
SPLIT = F(1, 125)
RAISE = F(29, 200)
ODD = F(616, 1000)


def require(test, why):
    if not test:
        raise ValueError(why)


def outward(x, up=False):
    a = -(-x * 10**16 // 1) if up else x * 10**16 // 1
    sign = "-" if a < 0 else ""
    return sign + str(abs(a) // 10**16) + "." + str(abs(a) % 10**16).zfill(16)


@dataclass(frozen=True)
class Allowances:
    trit: F
    normalization: F
    large: F


def color_rule(
    *,
    Q_A,
    old,
    small,
    limit,
    floor,
    surplus,
    miss,
    cap,
    value,
    large,
    even_at_zero,
    even_max,
    prior,
):
    require(
        prior == F(116, 8950) and limit == F(154, 100000) and 0 < Q_A <= 1,
        "normalization regime",
    )
    require(
        floor == F(21904, 100000)
        and surplus == F(665, 100000)
        and miss == F(426407, 10**8),
        "fixed color prices",
    )
    require(
        even_at_zero - prior * even_max >= F(787, 10000) and 0 < even_max <= 1,
        "protected rate",
    )
    # Both single-colour and combined bounds are affine lower lines in
    # limit - (1-theta). Their intercepts were checked before this call.
    require(
        old >= RAISE and 3 * small >= old and Q_A - (3 * small - old) >= 3 * RAISE,
        "two slopes",
    )
    require(
        floor > old and 3 * (floor + RAISE * limit) + surplus <= F(sum(cap), S),
        "nonnegative total vacancy",
    )
    # Raising the common trit floor reduces the vacancy. Holding the
    # surplus unchanged preserves the rank-square payment.
    trit = 3 * miss * RAISE * limit
    normalization = limit * (
        3 * floor + surplus - old + even_at_zero - even_max * SPLIT - ODD * Q_A
    )
    require(large >= value and normalization >= 0, "branch payments")
    print(
        "Single slope lower",
        outward(old),
        "combined slope lower",
        outward(Q_A - (3 * small - old)),
    )
    print(
        "Color branch endpoints lower",
        outward(trit),
        outward(normalization),
        "large alternative gap lower",
        outward(large - value),
    )
    return Allowances(trit, normalization, large - value)


def reserve_shift(price, cap, q, slack, diagonal, room, raises, incident, loss):
    require(
        loss == price(cap, q, slack, diagonal, room, raises, incident),
        "unshifted variation charge",
    )
    modified = [
        s - (-(-x * TAX.numerator // TAX.denominator))
        for x, s in zip(q, slack, strict=True)
    ]
    high = price(cap, q, modified, diagonal, room, raises, incident)
    require(high >= loss and all(x >= 0 for x in q), "reserve direction")
    return F(high - loss, S)


def settle(*, Q, q, cost, profile, defect):
    # defect is G-P for the original complete ledger with the verified
    # horizon replacement. This is a diagnostic even when it is negative.
    missing = Q[-2] - Q[-1] - F(sum(q), S)
    require(
        0 <= missing <= Q[-2] - Q[-1] and 0 < SPLIT < F(116, 8950), "unretained mass"
    )
    forced = missing + (defect + cost) / TAX
    high = TAX * (SPLIT - missing) - cost
    benefit = min(high, profile.trit, profile.normalization, profile.large)
    require(benefit > 0, "no uniform reserve improvement")
    print(
        "Unretained nominal upper",
        outward(missing, True),
        "extra reserve loss upper",
        outward(cost, True),
    )
    print("Conditional total even deficit upper", outward(forced, True))
    print("Deficit above split, compulsory payment lower", outward(high))
    print(
        "Original endpoint upper",
        outward(1 + defect, True),
        "uniform extra deduction lower",
        outward(benefit),
    )
    return benefit
