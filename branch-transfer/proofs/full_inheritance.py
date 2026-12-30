"""Uniform bounds before shortening the later color measures.

The analytic comparisons use the untrimmed later measures in the
enlarged comparison. Only a common last scaling within each color is
needed. No sum of fractions into a vertex enters this test.
"""

from baseline import F, S, fmt, require
from mixed_axes import DEN
from triadic import subset_sum

CUBIC = F(5, 10**9)


def trit_profile(model):
    if getattr(model, "full_first_power", False):
        return (1000, 600, 780, 600)
    return (1000, 300, 480, 300)


LIMIT = F(154, 100000)


def suffix_rows(text):
    rows = text.splitlines()
    name, lin, count = rows[1].split()
    n = int(count)
    require(
        name == "Rough" and n == len(rows) - 3 and n > 1024, "preliminary height knots"
    )
    unit = 1 << 54
    previous = 0
    largest = F()
    at = 0
    for line in rows[2 : 2 + n]:
        h, x = map(int, line.split())
        require(previous < h and x >= 0, "ordered height knots")
        t = F(x, unit * (previous + 1) ** 3)
        if t > largest:
            largest = t
            at = previous + 1
        previous = h
    slope = F(int(lin), unit * (previous + 1) ** 2)
    require(0 <= slope <= CUBIC and 0 < largest <= CUBIC, "third power envelope")
    print(
        "Third power coefficient upper",
        fmt(max(slope, largest)),
        "finite maximum at height",
        at,
        "knots",
        n,
        flush=True,
    )
    return rows[0] + "\n" + rows[-1] + "\n"


def cubic_pairs(block):
    require(block.primes[:2] == (2, 3) and block.last == 43, "prefix for third powers")

    def parts(p):
        m = F(p - 1, p)
        total = F(p * (p * p + 4 * p + 1), (p - 1) ** 3)
        return m, total - m

    # The event at 3 is a hit. All larger odd coordinates split into
    # miss and hit independently, with 5 the least significant bit.
    table = [parts(3)[1]]
    for p in block.odd[1:]:
        table = [z * x for x in parts(p) for z in table]
    return [[x * z for z in table] for x in parts(2)]


def cover(block, kappa, target, labels, cap):
    m = cubic_pairs(block)
    count = 0
    money = F()
    slack = F(1)
    spills = [F() for _ in labels]
    for j, ((kind, t), c) in enumerate(zip(labels, cap, strict=True)):
        if kind not in (1, 5, 6, 7):
            continue
        margin = kappa[t] * CUBIC * m[int(kind in (6, 7))][t]
        value = F(c, S) - target[kind, t] - margin
        if value < 0:
            spills[j] = min(F(1), -value * S / c)
        count += 1
        money += margin
        slack = min(slack, value)
    require(count > 0 and money > 0, "later capacity test")
    print(
        "Later capacities checked",
        count,
        "cubic buffer upper",
        fmt(money),
        "least slack lower",
        fmt(slack, False),
        "possible excesses",
        sum(x > 0 for x in spills),
        flush=True,
    )
    return spills


def protect(model, reserved, W, y, epsilon):
    require(epsilon == LIMIT, "same trit threshold")

    def scale(kind):
        return subset_sum([y[kind, j] for j in range(4096)])[::-1]

    a, d = scale(0), scale(2)
    new = []
    model.full_inheritance = True
    model.raw_constant = []
    for t in range(4096):
        sigma = F(trit_profile(model)[t & 3], 1000)
        alpha = 1 - sigma / 3
        beta = 2 * sigma / 3
        require(0 <= beta <= alpha <= 1 and 0 <= sigma <= 1, "full conditional price")
        budget = epsilon + alpha * a[t] + beta * d[t] + sigma / 3
        model.raw_constant.append(budget)
        if t & 1:
            budget = max(model.reorder[t], budget - sigma * W[0] / 3)
        new.append(budget if t & 3 else reserved[t])
    return new


def fifth_intercept(model, W, t, d, theta):
    h = t + 1
    j = t + 2
    u = t + 3
    pos = j // 2
    charge = trit_profile(model)[pos & 3]
    require(
        charge == (600 if model.full_first_power else 300),
        "uniform fifth-prime surcharge",
    )
    x = model.fifth_ceil[t] + model.reorder[pos]
    y = model.reverse_spent[pos]
    # The protected part needs the absolute debit, even when disjointness
    # improves the uniform room for the edge test.
    small = model.prepayment[pos] + F(charge, 3000) * W[0]
    require(small >= model.raw_constant[pos] + model.fifth_ceil[t], "protected shift")
    a = (
        min(W[j] - W[u] / 3 - 2 * x / 3, 2 * (model.K[h] - y) / 3 - W[u] + W[j])
        - d / theta
    )
    return min(a, F(2, 3) * (W[u] - small))


def marked_load(i, model):
    sigma = F(trit_profile(model)[2], 1000)
    if model.full_first_power:
        return DEN * (1 - sigma / 3 - (0 if i & 3 else F(1, 5)))
    return DEN * (2 * sigma / 3 if i & 1 else 1 - sigma / 3 - (0 if i & 2 else F(1, 5)))
