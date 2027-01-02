"""Old first assignments with the trit read on the shallower side.

A deep odd row preceding an even row of ternary depth one has a price
even when it reads many trits. Keep three distinct classes for the old
targets. Only the original odd first-power assignments are reserved on
the real later increments. See DEEPER.md.
"""

from dataclasses import replace
from math import prod
from pathlib import Path
from subprocess import check_output

from baseline import HERE, F, S, fmt, require
from inheritance import read
from mixed_axes import DEN, up
from palette import save_form
from total_demand import GENERAL, amounts

ODD_RATE = F(59, 100)
DEEP_RESERVE = F(55, 1000)
RESERVE = F(152, 1000)
VACANCY = F(38, 10000)
DELTA = F(665, 10000)
FLOOR = F(21892, 100000)
EXTRA = F(59, 10000)


def old_even_one(k, block, W):
    """Reciprocal sum of old 2^e * 3 * d, e>=1 and gcd(6,d)=1."""
    res = [
        F(1, 3 * prod(p - 1 for j, p in enumerate(block.odd[1:]) if s >> j & 1))
        for s in range(4096)
    ]
    for m in range(6, k, 6):
        if m % 9 == 0:
            continue
        x = m // 3
        while x % 2 == 0:
            x //= 2
        s = 0
        for j, p in enumerate(block.odd[1:]):
            if x % p == 0:
                s += 1 << j
                while x % p == 0:
                    x //= p
        if x == 1:
            res[s] -= F(1, m)
    return [v * w for v, w in zip(res, W[1::2])]


class Rates:
    """Lower per-mass prices in the small-normalization-loss branch."""

    reserve = DEEP_RESERVE

    def __init__(self, block, W, budget, model, layered=False, boosted=False):
        self.layered = layered
        self.boosted = boosted
        self.high = []
        self.shield = []
        odd_price = F(616, 1000) if boosted else F(601, 1000) if layered else ODD_RATE
        self.reserve = F(35, 1000) if boosted else DEEP_RESERVE
        self.anchor = F(130, 1000) if boosted else RESERVE
        full = block.pool.expand(budget, 3)
        self.first = []
        self.deep = []
        self.even = []
        self.guard = []
        require(
            model.depth == 3 and len(full) == len(model.ceiling) == 32768,
            "all old groups before pooling",
        )
        for t, v in enumerate(W[1::2]):
            # Price the earlier odd pair whichever vertex was later.
            self.first.append(int(3 * DEN * (odd_price - self.anchor) / v))
            self.deep.append(int(3 * DEN * (odd_price - self.reserve) / v))
            s = 2 * t + 1
            kept = block.pool.address[0][s] < block.pool.width - 1
            available = min(
                model.ceiling[i] - full[i] for i in range(s, len(full), block.size)
            )
            if not kept:
                # Absent from the binary matrices, with zero reserve.
                require(available >= F(895, 1000) * S, "pooled old price")
                available = 895 * S // 1000
            rate = min(995, int(1000 * (F(available, S) / v - F(1, 5000))))
            need = up(F(rate, 1000) * v * S)
            require(800 <= rate <= 995 and need <= available, "protected target price")
            self.even.append(rate)
            self.guard.append(need)
            if boosted:
                left = min(
                    model.ceiling[i] - full[i]
                    for i in range(s + block.size, len(full), block.size)
                )
                extra = (
                    max(rate, int(1000 * (F(left, S) / v - F(1, 5000))))
                    if kept
                    else rate
                )
                cover = up(F(extra, 1000) * v * S)
                require(
                    800 <= extra <= 1050 and need <= cover <= left,
                    "second protected price",
                )
                self.high.append(extra)
                self.shield.append(cover)
        require(min(self.first) > 0 and min(self.deep) > 0, "odd pair price")

    def rate(self, kind, other, s, t):
        if other == 0:
            require(kind == 0, "first-power pair")
            choose = max if self.layered else min
            return choose(self.first[s], self.first[t]), DEN
        if other == 2:
            require(kind == 0, "first and deep pair")
            return self.deep[t], DEN
        require(
            (kind, other) in ((0, 3), (0, 4), (2, 3)),
            "shallow common trit required",
        )
        return self.even[t], 1000


class Deeper:
    def __init__(self, tmp, exe, dense, k, filename, floor=FLOOR, extra=EXTRA):
        self.path = Path(tmp) / "split-trit.txt"
        self.exe, self.dense, self.valid = exe, dense, False
        self.reinforce = False
        self.second = None
        self.parity = None
        self.penalty = None
        self.mark = None
        self.new = None
        self.recovery = F()
        self.params = replace(
            GENERAL,
            k=k,
            limit=F(16, 10000),
            floor=floor,
            surplus=extra,
            anchor=RESERVE,
            vacancy=VACANCY,
            extension=F(145, 1000000),
            old_drop=F(),
            enlargement=F(),
            filename=filename,
        )

    def check(self, tables, block, k, model, budget):
        p = self.params
        layered = k in (12375, 12377, 12384, 12385, 12389)
        if layered:
            require(
                self.reinforce
                and self.mark is not None
                and self.second is not None
                and self.new is None,
                "joint family input",
            )
            model.restricted = self.restricted
        require(
            12375 <= k == p.k <= 12426
            and block.last == 43
            and p.extension == F(145, 1000000) + p.enlargement,
            "finite trit comparison",
        )
        if self.new is None:
            require(p.old_drop == p.enlargement == 0, "single cutoff")
        else:
            from two_tables import compare

            require(
                k == 12421 and p.old_drop == F(1, 12420) and p.enlargement > 0,
                "one removed modulus",
            )
            self.recovery = compare(tables, block, self.new, model, p.enlargement, k)
        W, hit, y, small, total, large, reserved = amounts(
            tables, block, model, p, reinforce=self.reinforce
        )
        # The old third type previously combined deep odd and all even rows.
        q = block.masses(k, 0)[1][1::2]
        even = [u * v for u, v in zip(q, W[1::2])]
        shallow = old_even_one(k, block, W)
        for t in range(4096):
            y[2, t] -= even[t]
            y[3, t] = shallow[t]
            y[4, t] = even[t] - shallow[t]
        require(min(y.values()) >= 0, "old classes")
        boosted = getattr(self, "boosted", False)
        if boosted:
            require(
                k == 12375 and self.paired_file and p.anchor == F(130, 1000), "boosted"
            )
        rates = Rates(block, W, budget, model, layered, boosted)
        rates.full_inheritance = k in (12375, 12377, 12384)
        model.full_first_power = rates.full_first_power = k in (12375, 12377)
        self.guard = rates.guard
        self.full_minimum = min(model.ceiling)
        # From the preliminary integrated inequality before spending any
        # deficit, sum of even deficits is at most gap/min(c).
        require(
            min(model.ceiling) * 1000 >= 895 * S
            and 0
            <= model.gap + p.enlargement + p.old_drop
            <= (
                F(
                    116
                    if k in (12375, 12377)
                    else 114
                    if k == 12384
                    else 113
                    if k <= 12391
                    else 112
                    if k in (12394, 12397)
                    else 111,
                    10000,
                )
                if self.reinforce
                else F(11, 1000)
            ),
            "preliminary deficit",
        )
        h = (
            F(
                116
                if k in (12375, 12377)
                else 114
                if k == 12384
                else 113
                if k <= 12391
                else 112
                if k in (12394, 12397)
                else 111,
                8950,
            )
            if self.reinforce
            else F(11, 895)
        )
        require(min(W[1::2]) >= F(96, 100), "weights at three")
        allowed = F(8, 10) * F(96, 100) * (sum(even) - h)
        old = sum(u for (a, t), u in y.items() if a != 1)
        payment = DELTA
        if boosted:
            q0 = [v * x / 1000 for v, x in zip(W[1::2], rates.even, strict=True)]
            require(0 <= min(q0) <= max(q0) <= 1, "normalized rates")
            allowed = sum(a * b for a, b in zip(even, q0, strict=True)) - h * max(q0)
            payment = F(787, 10000)
        require(
            allowed >= payment
            and 3 * p.floor + p.surplus - old + payment
            >= (F(616, 1000) if boosted else F(601, 1000) if layered else ODD_RATE)
            * W[1],
            "additional normalization payment",
        )
        print(
            "Old even normalization lower",
            fmt(allowed, False),
            "reserved",
            fmt(payment),
            "even rate in thousandths",
            min(rates.even),
        )
        large += p.limit * payment
        print("New large-loss lower", fmt(large, False), flush=True)
        if layered:
            from branch_cards import levels

            levels(tables, block, self.onlyone, k, hit, y)
        self.pairs = None
        if getattr(self, "paired_file", None):
            from paired_even import Pairs

            self.pairs = rates.pairs = Pairs(block, k, W, self.paired_file, rates.even)
        value, cap, d, m = read(
            HERE / p.filename,
            block,
            rates.even,
            hit,
            y,
            small,
            floor=p.floor,
            old=p.anchor,
            miss=p.vacancy,
            aggregate=total,
            reserve=p.surplus,
            power=p.power,
            deep=rates,
        )
        if self.pairs:
            large -= self.pairs.rho * h
            print(
                "Large loss after signed vacancy guard", fmt(large, False), flush=True
            )
        self.shield = None
        if boosted:
            self.shield = [
                (
                    rates.shield[t]
                    if (8, t) in self.pairs.new or (9, t) in self.pairs.new
                    else rates.guard[t]
                )
                for t in range(4096)
            ]
        if layered:
            model.reorder = [
                price + p.vacancy * max(F(), kappa - u)
                for price, kappa, u in zip(
                    rates.reorder, hit, model.K[::2], strict=True
                )
            ]
        save_form(self.path, cap, d, m, self.dense, p.power)
        del m
        line = check_output([str(self.exe), str(self.path)], text=True).strip()
        require(
            "positive integer lower pivots " + str(len(cap)) + "," in line,
            "color classes",
        )
        print("split trit matrix", line, flush=True)
        self.valid = True
        missing = F()
        if self.second is not None:
            from joint_mark import payment
            from joint_parity import calculate
            from second_pair import at_seven

            require(
                k in (12375, 12377, 12384, 12385, 12389, 12391, 12394, 12397, 12398)
                and self.reinforce
                and self.new is None
                and self.mark is not None,
                "two separate support transfers",
            )
            if layered:
                from branch_cards import protect

                if rates.full_inheritance:
                    from full_inheritance import protect as guarded

                    reserved = guarded(model, reserved, W, y, p.limit)
                else:
                    reserved = protect(model, reserved)
            missing, reserved = payment(
                block, tables, tables[2], self.mark, W, reserved, k, p.limit, model
            )
            if layered:
                from carried import extended_shifts
                from carry_seven import at_seven as next_seven

                base, self.penalty, entries, cost = extended_shifts(
                    block, tables, self.mark, W, reserved, k, model
                )
            elif k in (12391, 12394):
                from improved_seven import at_seven as next_seven
                from variable_mark import extended_shifts

                base, self.penalty, entries, cost = extended_shifts(
                    block, tables, self.mark, W, reserved, k, model
                )
            else:
                base, entries, cost, reserved = calculate(
                    block, tables, self.mark, W, reserved, k
                )
                next_seven = at_seven
            if k in (12375, 12377, 12384, 12385, 12389, 12391, 12394, 12397):
                if layered:
                    from layered_prefix import credit
                elif k == 12391:
                    from prefix_shift import credit
                else:
                    from reverse_order import credit

                self.exposure = cost / F(145, 10**6)
                other, reserved = credit(block, tables, W, k, model, reserved)
                base = [a + b for a, b in zip(base, other)]
                if k <= 12391:
                    self.layers = model.prefix_edges
            self.parity = base, entries
            gain, reserved = next_seven(
                block, tables, self.second, W, reserved, k, p.limit, model
            )
            missing += gain - cost
        elif self.mark is not None:
            from joint_mark import payment

            require(self.reinforce and self.new is not None, "two-column increment")
            missing, reserved = payment(
                block, tables, self.new, self.mark, W, reserved, k, p.limit, model
            )
        return min(value, large) + missing, reserved
