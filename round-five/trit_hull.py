"""Two feasible selections in the (individual, combined) trit demand region.

For small loss s, interpolate both selections. The cost of the unbalanced
surplus is convex, so its chord gives a valid upper bound. See DEFICIT.md.
"""

from fractions import Fraction as F
from dataclasses import dataclass
from trit_reserve import S, require, outward


@dataclass(frozen=True)
class Selection:
    single: F
    extra: F
    total: F
    vacancy_gain: F
    unused: F

    @property
    def net(self):
        return self.vacancy_gain + self.unused


def select(s, *, Q_A, old, small, total, dropped, p, capacity, even, odd):
    limit, rate, floor, surplus = p.limit, p.vacancy, p.floor, p.surplus
    rank = F(1, 1 << p.power)
    require(0 <= s <= limit and 0 < old < floor and 3 * small > old, "trit interval")
    require(
        0 <= even <= 1 and 0 < odd < 1 and 0 < rate < 1 and 0 <= dropped,
        "payment directions",
    )
    d = limit - s
    single = small - dropped + d * old
    aggregate = total - dropped + d * (Q_A - 3 * small + old)
    require(3 * floor + surplus <= aggregate and floor <= single, "baseline")
    require(3 * floor + surplus - old + even >= odd * Q_A, "initial normalization")
    # For fixed combined mass the largest feasible common minimum is
    # optimal. For fixed minimum the best imbalance is min(room,rate/(2*rank)).
    single = min(single, aggregate / 3, capacity / 3)
    extra = min(rate / (2 * rank), aggregate - 3 * single, capacity - 3 * single)
    actual = 3 * single + extra
    require(
        single >= floor
        and extra >= 0
        and 3 * floor + surplus <= actual <= min(aggregate, capacity),
        "interpolated trim",
    )
    vacancy_gain = rate * (actual - 3 * floor - surplus) - rank * (
        extra**2 - surplus**2
    )
    # Use the same bound at all s inside the factor multiplied by s.
    unused = s * (3 * floor + surplus - old + even - odd * Q_A)
    require(vacancy_gain >= 0 and unused >= 0, "nonnegative credits")
    return Selection(single, extra, actual, vacancy_gain, unused)


def gain(
    *, Q_A, old, small, total, dropped, p, cap, even, odd, value, large, tighten=False
):
    require(
        0 < Q_A <= 1
        and Q_A >= 3 * small - old
        and p.extension > 0
        and p.old_drop == 0
        and p.enlargement == 0,
        "no old deletions",
    )
    common = dict(
        Q_A=Q_A,
        old=old,
        small=small,
        total=total,
        dropped=dropped,
        p=p,
        capacity=F(sum(cap), S),
        even=even,
        odd=odd,
    )
    takes = []
    choices = [select(s, **common) for s in (0, p.limit)]
    margin = min(item.total for item in choices) - (3 * p.floor + p.surplus)
    require(margin >= 0, "selected mass")
    for s, choice in zip((0, p.limit), choices, strict=True):
        if tighten:
            choice = Selection(
                choice.single,
                choice.extra,
                choice.total,
                choice.vacancy_gain,
                choice.unused + s * margin,
            )
        print(
            "Loss",
            s,
            "single floor lower",
            outward(choice.single),
            "surplus upper",
            outward(choice.extra, True),
            "total lower",
            outward(choice.total),
        )
        print(
            "Vacancy gain lower",
            outward(choice.vacancy_gain),
            "unused normalization lower",
            outward(choice.unused),
            "combined additional charge lower",
            outward(choice.net),
            flush=True,
        )
        takes.append(choice.net)
    credit = min(*takes, large - value)
    require(credit > 0, "large alternative or chord failed")
    print(
        "Alternative branch gap lower",
        outward(large - value),
        "uniform extra deduction lower",
        outward(credit),
        flush=True,
    )
    return credit
