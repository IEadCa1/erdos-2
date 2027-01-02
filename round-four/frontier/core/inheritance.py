"""Weighted color demands with links between adjacent odd supports.

The nonlinear search is not imported. The verifier works throughout
with integers and exact fractions. See INHERITANCE.md.
"""

import gzip
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
from subprocess import check_output

from baseline import HERE, S, fmt, require
from mixed_axes import DEN, up
from palette import fractions, save_form
from prefix import SupportTree
from triadic import initial_data, root_intervals, subset_sum
from two_tables import ENLARGEMENT, HORIZON, compare

LIMIT = F(12, 10000)
FLOOR = F(2186, 10000)
EXTENSION = F(56, 100000)
OLD = F(1, 10)
MISS = F(1, 400)
GRID = 1000


def pressure(tables, block, k, model):
    require(
        k == 12465 and HORIZON + ENLARGEMENT + F(1, 10**6) < EXTENSION,
        "extension payment",
    )
    W, anchor, odd, even, free = initial_data(k, block)
    lo, hi = root_intervals(tables, block)
    factors = model.K[1::2]
    require(
        len(factors) == 4096 and min(factors) > 0 and max(factors) <= 1,
        "weighted increments",
    )
    base = sum(x * y for x, y in zip(factors, hi[::2])) / 2

    def lower(theta):
        return (theta * W[1] - free) / 3 - base - EXTENSION - F(1, 12464) - F(1, 12441)

    small = lower(1 - LIMIT)
    all_old = sum(odd) + sum(even)
    large = LIMIT * (3 * lower(W[0] / W[1]) - all_old)
    require(
        small > FLOOR > all_old
        and 3 * FLOOR - all_old >= W[1] * (OLD + F(1, 3))
        and large > 0,
        "price of the odd assignments",
    )
    target = {}
    for t, v in enumerate(anchor):
        target[0, t] = v
        target[1, t] = factors[t] * (hi[2 * t + 1] - lo[2 * t] / 2)
        target[2, t] = odd[t] - v + even[t]
    require(min(target.values()) >= 0, "upper capacities")
    reserved = [LIMIT + F(v, S) for v in subset_sum([up(S * x) for x in anchor])[::-1]]
    require(max(reserved) < F(24, 1000), "same protection at 5 and 7")
    print(
        "Weighted color requirement lower", fmt(small, False), "threshold", fmt(FLOOR)
    )
    print("Large-loss price lower", fmt(large, False))
    return W, factors, target, small, large, reserved


def costs(
    upper, labels, cap, floor, small, old, miss, aggregate, reserve, power, deep=None
):
    used = set(labels)
    dropped = sum((x for pos, x in upper.items() if pos not in used), F(0))
    over = F(0)
    over_deep = F(0)
    for key, cc in zip(labels, cap):
        gap = upper[key] - F(cc, S)
        dropped += max(0, gap)
        if key[0] == 0:
            over += max(0, -gap)
        if deep is not None and key[0] == 2:
            over_deep += max(0, -gap)
    require(small - dropped >= floor, "price after trimming")
    if aggregate is None:
        require(reserve == 0, "no joint surplus")
    else:
        require(
            aggregate - dropped >= 3 * floor + reserve and reserve >= 0,
            "total after trimming",
        )
        print(
            "Total after capacity cuts lower",
            fmt(aggregate - dropped, False),
            "extra retained",
            fmt(reserve),
        )
    vacancy = F(sum(cap), S) - 3 * floor - reserve
    require(over >= 0 and vacancy >= 0 and dropped >= 0, "vacancy")
    print(
        "Clipping loss per color upper",
        fmt(dropped),
        "available lower",
        fmt(small - dropped, False),
    )
    print("Vacancy upper", fmt(vacancy), "extra anchor capacity upper", fmt(over))
    fee = old * over + miss * vacancy + reserve * reserve / (1 << power)
    if deep is not None:
        fee += deep.reserve * over_deep
        print("Excess deep anchor capacity upper", fmt(over_deep))
    return fee


def read(
    path,
    block,
    coef,
    weights,
    upper,
    small,
    *,
    floor=None,
    old=OLD,
    miss=MISS,
    aggregate=None,
    reserve=F(0),
    power=3,
    deep=None,
):
    if floor is None:
        floor = FLOOR
    require(0 <= power <= 16 and 0 <= old and miss >= 0, "color constants")
    # Use multipliers divisible by GRID or GRID^2 so edge and
    # diagonal entries have the usual unit 1/S.
    with gzip.open(path, "rt", encoding="ascii") as stream:

        def row(size):
            data = list(map(int, stream.readline().split()))
            require(len(data) == size, "record width")
            return data

        name, *counts = stream.readline().split()
        layered = getattr(deep, "layered", False)
        cross = getattr(deep, "pairs", None)
        if cross:
            from paired_even import OLD, ordinary

            require(layered and getattr(deep, "full_inheritance", False), "paired mode")
        wanted = "C90-deeper-1" if deep is not None else "C90-inherit-1"
        if layered:
            wanted = "C90-inherit-1"
        require(name == wanted and len(counts) == 5, "file header")
        n, e, ct, l, b = map(int, counts)
        require(
            1 <= n <= (16384 if layered else 12288)
            and 0 <= e <= n * (n - 1) // 2
            and 0 <= ct <= 4000000
            and 0 <= l <= (120000 if layered else 24576)
            and 0 <= b <= 4000000,
            "file counts",
        )
        labels = []
        cap = []
        diag = []
        for _ in range(n):
            kind, t, c, d = row(4)
            require(
                0
                <= kind
                < (10 if cross else 8 if layered else 5 if deep is not None else 3)
                and 0 <= t < 4096
                and 0 < c < S
                and 0 < d < 1 << 49,
                "vertex",
            )
            labels.append((kind, t))
            cap.append(c)
            diag.append(d)
        require(labels == sorted(set(labels)), "unique vertices")
        if cross:
            cross.prepare(labels, cap, upper)
        expanded = getattr(deep, "full_inheritance", False)
        if expanded:
            from full_inheritance import cover

            spill = cover(block, weights, upper, labels, cap)
            exposure = [0] * n
        static = costs(
            upper, labels, cap, floor, small, old, miss, aggregate, reserve, power, deep
        )
        tree = SupportTree(block, 1)
        tree.check(block)
        coeff = [
            [(bit >> 1, int(a * DEN)) for _, bit, a in tree.out(2 * t)]
            for t in range(4096)
        ]
        ceilings = [up(k * DEN) for k in weights]
        matrix = Counter()
        if layered:
            from branch_cards import LATER, Split

            split = Split(block, weights, deep)
        incident = [0] * n
        gross = clipped = 0
        for _ in range(e):
            i, j, v = row(3)
            require(
                0 <= i < j < n and (i, j) not in matrix and 0 < v < 1 << 49,
                "eligible edge",
            )
            kind, s = labels[i]
            other, t = labels[j]
            simultaneous = None
            if layered:
                require(not s & t, "disjoint masks")
                if kind == 0 and other in LATER:
                    num = DEN + sum(x for bit, x in coeff[t] if s & bit)
                    den = ceilings[t]
                else:
                    if cross and kind in OLD and other in OLD:
                        num, den, simultaneous = cross.tariff(labels[i], labels[j])
                    elif (
                        cross
                        and getattr(deep, "boosted", False)
                        and kind in (0, 2)
                        and other in (3, 4)
                        and (other + 5, t) in cross.new
                    ):
                        require(kind == 0 or other == 3, "enhanced rate")
                        num, den = deep.high[t], 1000
                    elif cross:
                        num, den = split.rate(*ordinary(kind, s, other, t))
                    else:
                        num, den = split.rate(kind, other, s, t)
            else:
                require(
                    (kind == 0 or (deep is not None and (kind, other) == (2, 3)))
                    and not s & t,
                    "anchor pair",
                )
                if other == 1:
                    num = DEN + sum(x for bit, x in coeff[t] if s & bit)
                    den = ceilings[t]
                elif deep is not None:
                    num, den = deep.rate(kind, other, s, t)
                elif other == 2:
                    num, den = coef[t], 100
                else:
                    num, den = 1, 1
            value = min(v, cap[i] * cap[j] * num // (3 * S * den))
            require(
                0 <= 3 * value * den * S <= cap[i] * cap[j] * num,
                "weight-adjusted rate",
            )
            if layered and other in LATER:
                split.pay(kind, i, t, value, cap[j])
            gross += value
            clipped += v - value
            matrix[i, j] = value
            if simultaneous is not None:
                cross.use(i, j, simultaneous, value, cap)
            if simultaneous is None or not cross.credit:
                incident[i] += value
                incident[j] += value
        print(
            "Weighted vertices",
            n,
            "requests",
            e,
            "effective price lower",
            fmt(F(gross, S), False),
        )
        print("Request clipping upper", fmt(F(clipped, S)), flush=True)
        if layered:
            deep.reorder = split.reserves(labels, weights)
            print(
                "Ordering by support",
                *(fmt(max(deep.reorder[i::4])) for i in range(4)),
                flush=True,
            )
            del split
        adjustment = [0] * n
        actualdiag = diag.copy()
        pairs = fee = 0
        for _ in range(ct):
            i, j, k, f = row(4)
            require(
                0 <= i < j < n
                and -1 <= k < n
                and k not in (i, j)
                and 0 < f < 1 << 49
                and f % 2 == 0,
                "color cut",
            )
            fee += f
            if k == -1:
                matrix[i, j] -= f
                adjustment[i] += f // 2
                adjustment[j] += f // 2
                pairs += 1
            else:
                matrix[i, j] -= f // 2
                matrix[min(i, k), max(i, k)] += f // 2
                matrix[min(j, k), max(j, k)] += f // 2
                adjustment[k] += f // 2
        print("Local pairs", pairs, "triples", ct - pairs, "fees upper", fmt(F(fee, S)))
        # Each link uses a later child i and a later parent j. If at
        # most three fractions fit together, all three colors can be
        # retained simultaneously by processing the masks by size.
        links = []
        subrows = defaultdict(list)
        fee_norm = 0
        for _ in range(l):
            i, j, r, v = row(4)
            require(
                0 <= j < i < n
                and 0 < r <= GRID
                and 0 <= v < 1 << 49
                and v % (GRID**2) == 0,
                "link price",
            )
            child, t = labels[i]
            parent, s = labels[j]
            bit = t ^ s
            if layered:
                if child == parent:
                    require(
                        child in LATER and bit > 0 and bit & t and not bit & (bit - 1),
                        "mask link",
                    )
                    p = block.odd[bit.bit_length()]
                else:
                    require(
                        (parent, child) in ((1, 6), (5, 7)) and s == t,
                        "vertical inheritance",
                    )
                    p = 2
            else:
                require(
                    child == parent == 1
                    and bit > 0
                    and bit & t
                    and bit & (bit - 1) == 0,
                    "one prime extension",
                )
                p = block.odd[bit.bit_length()]
            require(
                r * (p - 1) * cap[i] * weights[s] <= GRID * cap[j] * weights[t],
                "true parent fraction",
            )
            subrows[i].append(r)
            links.append((i, j, r))
            # Exact norm charge, including the change of effective vacancy.
            a = v // GRID**2
            fee_norm += a * (GRID - r) ** 2
            if expanded:
                exposure[i] += 4 * v
            actualdiag[i] += v
            actualdiag[j] += a * r * r
            matrix[j, i] -= a * r * GRID
            adjustment[i] += a * (GRID - r) * GRID
            adjustment[j] -= a * r * (2 * GRID - r)
        worst = max(
            (sum(sorted(xs, reverse=True)[:3]) for xs in subrows.values()), default=0
        )
        require(
            (expanded or worst <= GRID) and len({(i, j) for i, j, _ in links}) == l,
            "three-parent budget",
        )
        print(
            "Inherited links",
            l,
            "maximum three",
            worst,
            "before excess charge, grid" if expanded else "of",
            GRID,
            "fee upper",
            fmt(F(fee_norm, S)),
        )
        fee_linear = 0
        for _ in range(b):
            q, k, v = row(3)
            require(
                0 <= q < l and 0 <= k < n and 0 < v < 1 << 49 and v % GRID == 0,
                "residual pair",
            )
            i, j, r = links[q]
            require(k not in (i, j), "distinct residual endpoints")
            h = v // GRID
            matrix[min(i, k), max(i, k)] -= v
            matrix[min(j, k), max(j, k)] += h * r
            adjustment[i] += v
            adjustment[j] -= h * r
            fee_linear += h * (GRID - r)
            if expanded:
                exposure[i] += 3 * v
        require(not stream.read().strip(), "trailing data")
    print("Residual pairs", b, "fee upper", fmt(F(fee_linear, S)))
    fee += fee_norm + fee_linear
    if expanded:
        paid = sum(up(x * v) for x, v in zip(spill, exposure, strict=True))
        require(paid >= 0, "excess fee")
        print("Excess fee upper", fmt(F(paid, S)))
        fee += paid
    vacancy = F()
    for j, (kind, t) in enumerate(labels):
        cost = miss + (old if kind == 0 else 0)
        if deep is not None and kind == 2:
            cost += deep.reserve
        coef = incident[j] - diag[j] - adjustment[j] - cost * cap[j]
        if cross:
            coef -= cross.tax(j, labels[j], coef, cap[j]) * cap[j]
        vacancy += max(0, coef)
    if cross:
        print("Rounding on old mass upper", fmt(F(cross.extra, S)))
        fee += cross.extra
    deduction = F(gross - fee - sum(diag), S) - static - vacancy / S
    print("Unaugmented diagonal upper", fmt(F(sum(diag), S)))
    print("Static fee upper", fmt(static), "vacancy excess upper", fmt(vacancy / S))
    print(
        "Inherited color price before pivots lower", fmt(deduction, False), flush=True
    )
    return deduction, cap, actualdiag, matrix


class Inherited:
    def __init__(self, tmp, exe, dense, new):
        self.file = Path(tmp) / "inherit.txt"
        self.exe = exe
        self.dense = dense
        self.new = new
        self.valid = False

    def check(self, tables, block, k, model, budget):
        self.recovery = compare(tables, block, self.new, model)
        W, weights, upper, small, large, reserved = pressure(tables, block, k, model)
        coef, self.guard = fractions(block, budget, W, 3)
        require(
            min(model.ceiling) * 1000 >= 895 * S
            and max(self.guard) < min(model.ceiling),
            "reserve baseline",
        )
        value, cap, d, m = read(
            HERE / "inherit.txt.gz", block, coef, weights, upper, small
        )
        save_form(self.file, cap, d, m, self.dense)
        del m
        line = check_output([str(self.exe), str(self.file)], text=True).strip()
        require(
            "positive integer lower pivots " + str(len(d)) + "," in line,
            "color matrix proof",
        )
        print("weighted ternary", line, flush=True)
        self.valid = True
        return min(large, value), reserved
