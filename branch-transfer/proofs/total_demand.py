"""Use a total demand inequality in addition to three individual ones.

Trim later masses to a fixed total, allowing a small imbalance between
the colors. The fee for that imbalance is included in the matrix test.
"""

from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path
from subprocess import check_output

from baseline import HERE, S, fmt, require
from inheritance import read
from mixed_axes import up
from palette import fractions, save_form
from triadic import initial_data, root_intervals, subset_sum
from two_tables import ENLARGEMENT, HORIZON, compare


@dataclass(frozen=True)
class Parameters:
    k: int
    limit: F
    floor: F
    extension: F
    old_drop: F
    anchor: F
    vacancy: F
    surplus: F
    power: int
    filename: str
    enlargement: F = ENLARGEMENT


GENERAL = Parameters(
    12465,
    F(12, 10000),
    F(21859, 100000),
    F(56, 100000),
    F(1, 12464) + F(1, 12441) + F(1, 12432),
    F(19, 100),
    F(37, 10000),
    F(67, 10000),
    2,
    "joint-total.txt.gz",
)
WINDOW = Parameters(
    10001,
    F(14, 10000),
    F(2164, 10000),
    F(54, 100000),
    F(0),
    F(17, 100),
    F(32, 10000),
    F(67, 10000),
    3,
    "rank-total.txt.gz",
)


def amounts(tables, block, model, p, *, reinforce=False):
    require(
        (p.k in (12465, 10001) or 12376 <= p.k <= 12427)
        and len(model.K) == 8192
        and all(0 < v <= 1 for v in model.K),
        "rearranged coefficients",
    )
    W, anchor, odd, even, free = initial_data(p.k, block)
    lo, hi = root_intervals(tables, block)
    hit = model.K[1::2]
    # L acts on the primes above 3. The coefficient on 3F/2 in the
    # integrated test is K_T + K_(T+3)/2 before the hit subtraction.
    base = sum(x * y for x, y in zip(hit, hi[::2])) / 2
    full = sum((x + y / 2) * v for x, y, v in zip(model.K[::2], hit, hi[::2]))

    def single(theta):
        return (theta * W[1] - free) / 3 - base - p.extension - p.old_drop

    Q = block.law(p.k)[0][-1]
    free_even = W[0] - Q - sum(even)
    require(0 <= free_even <= free, "even rows avoiding three")
    small = single(1 - p.limit)
    total = (1 - p.limit) * W[1] - free_even - full - p.old_drop - 3 * p.extension / 2
    all_old = sum(odd) + sum(even)
    large = p.limit * (3 * single(W[0] / W[1]) - all_old)
    if reinforce:
        from pressure import improve

        small, total = improve(tables, block, p, W, small, total, base, free, all_old)
    require(
        small > p.floor > all_old
        and large > 0
        and 3 * p.floor + p.surplus - all_old >= W[1] * (p.anchor + F(1, 3)),
        "old assignment terms",
    )
    target = {}
    for t, v in enumerate(anchor):
        target[0, t] = v
        target[1, t] = hit[t] * (hi[2 * t + 1] - lo[2 * t] / 2)
        target[2, t] = odd[t] - v + even[t]
    require(min(target.values()) >= 0, "capacities")
    reserved = [
        p.limit + F(v, S) for v in subset_sum([up(x * S) for x in anchor])[::-1]
    ]
    require(max(reserved) < F(24, 1000), "protection at 5 and 7")
    print(
        "Weighted color requirement lower", fmt(small, False), "threshold", fmt(p.floor)
    )
    print(
        "Total requirement lower",
        fmt(total, False),
        "target",
        fmt(3 * p.floor + p.surplus),
    )
    print("Large-loss price lower", fmt(large, False), flush=True)
    return W, hit, target, small, total, large, reserved


class Total:
    def __init__(self, folder, exe, dense, params, new=None):
        self.path = Path(folder) / "demand.txt"
        self.exe = exe
        self.dense = dense
        self.params = params
        self.new = new
        self.valid = False
        self.recovery = F()

    def check(self, tables, block, k, model, budget):
        p = self.params
        require(p.k == k, "cutoff of the color table")
        if p.k == 12427:
            require(self.new is None and p.extension >= F(145, 10**6), "exact profile")
        elif p.k == GENERAL.k:
            require(
                self.new is not None
                and 0 < p.enlargement < p.extension - HORIZON - F(1, 10**6),
                "enlargement",
            )
            self.recovery = compare(tables, block, self.new, model, p.enlargement)
        elif self.new is not None:
            require(
                k == 10001 and 0 < p.enlargement < p.extension and not tables[-1],
                "new window",
            )
            self.recovery = compare(tables, block, self.new, model, p.enlargement, k)
        else:
            require(
                p == WINDOW and self.new is None and not tables[-1], "finite baseline"
            )
        W, weights, upper, small, total, large, reserved = amounts(
            tables, block, model, p
        )
        coef, self.guard = fractions(block, budget, W, 3)
        require(
            min(model.ceiling) * 1000 >= 895 * S
            and max(self.guard) < min(model.ceiling),
            "reserve baseline",
        )
        value, c, d, m = read(
            HERE / p.filename,
            block,
            coef,
            weights,
            upper,
            small,
            floor=p.floor,
            old=p.anchor,
            miss=p.vacancy,
            aggregate=total,
            reserve=p.surplus,
            power=p.power,
        )
        save_form(self.path, c, d, m, self.dense, p.power)
        del m
        line = check_output([str(self.exe), str(self.path)], text=True).strip()
        require(
            "positive integer lower pivots " + str(len(c)) + "," in line, "color pivots"
        )
        print("demand matrix", line, flush=True)
        self.valid = True
        return min(value, large), reserved
