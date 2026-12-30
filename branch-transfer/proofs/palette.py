"""One joint matrix for all three colors, with a complete price ledger.

The powers of two used for positive diagonal congruence affect only
the matrix test. All charges use the original integers. See COLORS.md.
"""

import gzip
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from subprocess import check_output

from baseline import HERE, S, fmt, require
from mixed_axes import up
from prefix import SupportTree
from triadic import ANCHOR_CAP, initial_data, root_intervals, subset_sum

LIMIT = F(12, 10000)
FLOOR = F(21775, 100000)
EXTENSION = F(55, 100000)
MISS = F(3, 2000)
POWER = 3
RANK_EXT = F(4, 10**4)
RANK_FLOOR = F(21575, 100000)


def fractions(block, budget, W, depth):
    """One common minimum across depths, for every off-three support mask."""
    full = block.pool.expand(budget, depth)
    coeff = []
    guard = []
    for s in range(1, block.size, 2):
        b = max(full[s :: block.size])
        c = min(88, int(100 * ((F(895, 1000) - F(b, S)) / W[s] - F(3, 1000))))
        require(70 <= c <= 88, "target fraction")
        coeff.append(c)
        guard.append(up(F(c, 100) * W[s] * S))
    return coeff, guard


def pressure(tables, block, k, model):
    require(k in (10001, 12465), "covered parameters")
    floor = FLOOR if k == 12465 else RANK_FLOOR
    expenses = EXTENSION + F(1, 12464) if k == 12465 else RANK_EXT
    W, w, odd, ev, free = initial_data(k, block)
    lo, hi = root_intervals(tables, block)

    def lower(theta):
        return (theta * W[1] - free) / 3 - sum(hi[::2]) / 2 - expenses

    all_old = sum(odd) + sum(ev)
    small = lower(1 - LIMIT)
    large = lower(W[0] / W[1])
    require(
        small >= floor > all_old and min(model.K[1::2]) >= F(86, 100),
        "three label pressure",
    )
    require(
        F(86, 100) * (3 * floor - all_old) >= W[1] * (ANCHOR_CAP + F(1, 3)),
        "missing anchors and odd pairs",
    )
    emergency = LIMIT * F(86, 100) * (3 * large - all_old)
    require(emergency > 0, "large normalization loss")
    # Each support has up to three vertices. The first and third
    # populations are old rows. The middle consists of later increments.
    target = {}
    for t, m in enumerate(w):
        target[0, t] = m
        target[1, t] = hi[2 * t + 1] - lo[2 * t] / 2
        target[2, t] = odd[t] - m + ev[t]
    require(min(target.values()) >= 0, "capacity")
    reserved = [LIMIT + F(v, S) for v in subset_sum([up(S * a) for a in w])[::-1]]
    require(max(reserved) < F(24, 1000), "reserved label amount")
    print(
        "Protected anchor sum upper",
        fmt(sum(w)),
        "small-case color lower",
        fmt(small, False),
    )
    print("Large-case ternary credit lower", fmt(emergency, False), flush=True)
    return W, target, emergency, reserved


def scalar_fee(labels, cap, diagonal, incident, total, corrections, upper, floor):
    """Allow missing mass at each vertex and clip each capacity separately."""
    used = set(labels)
    unused = sum(
        (
            max(F(0), x - F(cap[i], S))
            for i, x in enumerate(upper[key] for key in labels)
        ),
        F(0),
    )
    unused += sum((v for key, v in upper.items() if key not in used), F(0))
    over = sum(
        (
            max(F(0), F(cap[i], S) - upper[key])
            for i, key in enumerate(labels)
            if key[0] == 0
        ),
        F(0),
    )
    vacant = F(sum(cap), S) - 3 * floor + unused
    require(vacant >= 0 and unused >= 0 and over >= 0, "capacity differences")
    extra = F(0)
    for i, (kind, t) in enumerate(labels):
        available = MISS + (ANCHOR_CAP if kind == 0 else 0)
        extra += max(F(0), incident[i] - diagonal[i] - available * cap[i])
    fee = MISS * vacant + ANCHOR_CAP * over + extra / S
    balance = unused * unused / (1 << POWER)
    bound = F(total - corrections - sum(diagonal), S) - fee - balance
    print(
        "Ternary price lower",
        fmt(F(total, S), False),
        "diagonal upper",
        fmt(F(sum(diagonal), S)),
        "pair and triangle fee upper",
        fmt(F(corrections, S)),
    )
    print(
        "Clipped demand upper",
        fmt(unused),
        "unfilled capacity upper",
        fmt(vacant),
        "first-power excess upper",
        fmt(over),
    )
    print("Missing mass fee upper", fmt(fee), "ternary balance fee upper", fmt(balance))
    print("Ternary matrix lower conditional on pivots", fmt(bound, False), flush=True)
    return bound


def read(path, block, coef):
    with gzip.open(path, "rt", encoding="ascii") as f:
        head = f.readline().split()
        require(len(head) == 4 and head[0] == "C90-colors-1", "ternary file header")
        n, e, ct = map(int, head[1:])
        require(
            1 <= n <= 12288 and 0 <= e <= n * (n - 1) // 2 and 0 <= ct <= 4_000_000,
            "file counts",
        )
        labels = []
        sizes = []
        diag = []
        for _ in range(n):
            kind, mask, c, d = map(int, f.readline().split())
            require(
                kind in (0, 1, 2)
                and 0 <= mask < 4096
                and 0 < c < S
                and 0 < d < 1 << 49,
                "ternary vertex",
            )
            labels.append((kind, mask))
            sizes.append(c)
            diag.append(d)
        require(labels == sorted(set(labels)), "single use of each support and type")
        tree = SupportTree(block, 1)
        tree.check(block)
        rows = [[(bit >> 1, a) for _, bit, a in tree.out(t << 1)] for t in range(4096)]
        incident = [0] * n
        matrix = Counter()
        gross = lost = 0
        for _ in range(e):
            i, j, v = map(int, f.readline().split())
            require(
                0 <= i < j < n and (i, j) not in matrix and 0 < v < 1 << 49,
                "eligible edge",
            )
            u, p = labels[i]
            kind, t = labels[j]
            require(u == 0 and not (p & t), "first-power anchor and disjoint support")
            # On two anchors add the two half prices. At later
            # supports use the entire transpose coefficient.
            if kind == 1:
                num = F(1) + sum(a for bit, a in rows[t] if p & bit)
                top, den = num.numerator, num.denominator
            elif kind == 2:
                top, den = coef[t], 100
            else:
                top, den = 1, 1
            price = min(v, sizes[i] * sizes[j] * top // (3 * S * den))
            require(
                0 <= 3 * price * S * den <= sizes[i] * sizes[j] * top, "edge allowance"
            )
            lost += v - price
            matrix[i, j] = price
            gross += price
            incident[i] += price
            incident[j] += price
        fee = pairs = 0
        for _ in range(ct):
            i, j, k, h = map(int, f.readline().split())
            require(
                0 <= i < j < n and -1 <= k < n and k not in (i, j) and 0 < h < 1 << 49,
                "ternary inequality",
            )
            fee += h
            if k == -1:
                pairs += 1
                matrix[i, j] -= h
            else:
                require(h % 2 == 0, "triangle scale")
                matrix[i, j] -= h // 2
                matrix[min(i, k), max(i, k)] += h // 2
                matrix[min(j, k), max(j, k)] += h // 2
        require(not f.read().strip(), "trailing price material")
    print(
        "Ternary vertices",
        n,
        "positive requests",
        e,
        "edge clipping upper",
        fmt(F(lost, S)),
        "pair cuts",
        pairs,
        "triangle cuts",
        ct - pairs,
        flush=True,
    )
    return labels, sizes, diag, incident, gross, fee, matrix


def save_form(destination, cap, diag, edges, dense, power=POWER):
    from haar import powers_of_two

    n = len(cap)
    scale = [1] * n if dense else powers_of_two(diag, cap, power)
    d = [v * a * a for v, a in zip(diag, scale)]
    c = [v * a for v, a in zip(cap, scale)]
    require(
        0 < min(d) and max(d) < 1 << 49 and 0 < min(c) and max(c) < S,
        "rescaled vertex range",
    )
    with destination.open("w", encoding="ascii") as f:
        print(n, sum(x != 0 for x in edges.values()), power, file=f)
        print(*d, file=f)
        print(*c, file=f)
        for (i, j), x in edges.items():
            if x:
                value = x * scale[i] * scale[j]
                require(abs(value) < 1 << 49 and i < j, "rescaled edge range")
                print(i, j, value, file=f)


class Palette:
    def __init__(self, tmp, checker, dense):
        self.destination = Path(tmp) / "colors.txt"
        self.exe = checker
        self.dense = dense
        self.valid = False

    def check(self, tables, block, k, model, budget):
        W, upper, large, reserved = pressure(tables, block, k, model)
        coef, self.guard = fractions(block, budget, W, 3)
        require(
            min(model.ceiling) * 1000 >= 895 * S
            and max(self.guard) < min(model.ceiling),
            "unpriced targets",
        )
        file = "colors.txt.gz" if k == 12465 else "prime-colors.txt.gz"
        labels, c, d, h, gross, fee, matrix = read(HERE / file, block, coef)
        price = scalar_fee(
            labels, c, d, h, gross, fee, upper, FLOOR if k == 12465 else RANK_FLOOR
        )
        save_form(self.destination, c, d, matrix, self.dense)
        del matrix
        line = check_output([str(self.exe), str(self.destination)], text=True).strip()
        require(
            "positive integer lower pivots " + str(len(d)) in line, "ternary positivity"
        )
        print("ternary", line, flush=True)
        self.valid = True
        return min(price, large), reserved
