"""A robust mod-4 example with two genuinely varying controls.

Construction, count-only upper certificates, labelled lower certificates,
and the failure test for nesting before choosing the control.
"""

from fractions import Fraction as F
from itertools import product
from math import prod

from adaptive import Certificate, Strategy, tree, require, dual, verify, optimize

AXES = (4, 3, 5, 7)
CAPS = (F(1), F(5, 2), F(7, 3))
OFFERS = ((7, F(32, 13)), (420, F(7, 13)))
FLAT = (F(1, 4),) * 4
LIGHT = {(0, 0), (0, 1), (1, 1), (1, 2), (2, 2), (3, 0)}


def crt(x):
    m = prod(AXES[: len(x)])
    a = sum(t * (m // n) * pow(m // n, -1, n) for t, n in zip(x, AXES)) % m
    return m, a


def instance():
    # In each light cell keep p=5 digits 0,1, then 3 and 2 children.
    # In each heavy cell keep only (0,0).
    rows = []
    for i, j in product(range(4), range(3)):
        sizes = (3, 2) if (i, j) in LIGHT else (1,)
        for x in range(len(sizes), 5):
            rows.append(crt((i, j, x)))
        for x, s in enumerate(sizes):
            for y in range(s, 7):
                rows.append(crt((i, j, x, y)))
    return rows


def lifted(rows):
    # Explicit distinct original moduli, checked after restriction to the
    # all-zero 17-adic fibre. The future labels used here are just a sample.
    priced = [(91, 7 * i) for i in range(32)] + [(5460, 420 * i) for i in range(7)]
    src = rows + priced
    out = []
    for e, (m, a) in enumerate(src, 4):
        r = 17**e
        d = m * r
        b = r * (a * pow(r, -1, m) % m)
        require(0 <= b < d and b % r == 0 and b % m == a % m, "CRT lift")
        out.append((d, b))
    require(
        len(out) == len(set(m for m, a in out)) and min(m for m, a in out) > 10000,
        "distinct lifts",
    )
    return out


def opposing(p, free):
    # Put the price of all q-only columns at digit zero. The columns
    # using the full prefix split one price among selected leaves.
    choices = {
        i
        for i, (a, b, x, y) in enumerate(p.leaves)
        if (a, b) in LIGHT and x == y == 0 and (not free or a < 2)
    }
    amounts = []
    for j, b in enumerate(p.bundles):
        if j == 0:
            amounts.append(
                tuple(F(int(all(p.leaves[i][-1] == 0 for i in A))) for A in b.choices)
            )
        else:
            require(all(len(A) == 1 for A in b.choices), "singleton columns")
            amounts.append(
                tuple(F(int(A[0] in choices), len(choices)) for A in b.choices)
            )
    return tuple(amounts)


def policy(p, free):
    root = (F(1, 2), F(1, 2), F(0), F(0)) if free else FLAT
    rates = {v: F(1) for v in p.children}
    for i, j in LIGHT:
        rates[i, j] = F(5, 2)
        rates[i, j, 0] = F(7, 3)
    return Strategy(root, rates)


def robust():
    # Use the actual good counts. Repeated residues can only give
    # more good digits. No good digit is deleted to improve the test.
    A = F(32, 13)
    D = F(7, 13)

    def stage(n):
        if not n:
            return F(), F(1)
        r = min(F(7, 3), F(7, n)) if n > A else F(1)
        return (A - n) * r, r

    light = []
    for a, b in product(range(8), repeat=2):
        if a + b < 5:
            continue
        score, ra = stage(a)
        other, rb = stage(b)
        require(max(ra, rb) <= F(7, 3), "singleton propagation")
        light.append(F(5, 2) * (score + other))
    L = max(light)
    H = max(stage(n)[0] for n in range(1, 8))
    require(L == F(-155, 78) and H == F(19, 13), "two budget types")
    # Check the count implication even if labels are repeated, or some
    # rows at 7 are lost on 5-covered cells.
    checks = 0
    for a, b in product(range(10), repeat=2):
        if a + b > 9:
            continue
        for i in range(max(0, 7 - a), 8):
            for j in range(max(0, 7 - b), 8):
                require(i + j >= 5, "uncovered pair")
                checks += 1
    # With more surviving 5-digits than the minimum, take every rate
    # on that cell equal to one. The two budgets suffice directly.
    for first, count, bound in [(2, 9, L), (1, 6, H)]:
        for g in range(first + 1, 6):
            require(g * A - (7 * g - count) <= bound, "extra 5-digits")
    flat = 1 + (6 * (L + H) + D * F(5, 2) * F(7, 3)) / 420
    options = []
    for counts in product(range(4), repeat=4):
        if sum(counts) != 6:
            continue
        active = sum(sorted(counts)[-2:])
        require(active >= 4, "top two binary cells")
        options.append(
            1 + (active * L + (6 - active) * H + D * F(5, 2) * F(7, 3)) / 210
        )
    free = max(options)
    require(flat == F(32759, 32760) and free == F(773, 780), "worst-case upper values")
    return flat, free, checks, len(options)


def false_transfer():
    # 31 real cells, m=18 common rows on 37 and 19 specific rows per cell.
    r, p = 31, 37
    m = (p - 1) // 2
    rows = [(p, i) for i in range(m)]
    for i, j in product(range(r), range(m, p)):
        rows.append((p * r, i + r * ((j - i) * pow(r, -1, p) % p)))
    require(
        len(rows) == 607
        and all(sum(n % d == a for d, a in rows) == 1 for n in range(p * r)),
        "genuine partition",
    )
    game = tree((r, p), (F(2),), rows, (), (F(1, r),) * r)
    require(
        not game.leaves and optimize(game).value == 1, "covered fibres stay covered"
    )

    def wrong(a):
        return min(a, max(F(), 2 * a - 1))

    aligned = ((r - 1) * wrong(F(m, p)) + wrong(F(m + r * (p - m), p))) / r
    require(aligned == F(607, 1147) < 1, "unsafe switch detected")
    return aligned


def demo():
    rows = instance()
    require(len(rows) == 132 and sum(m == 60 for m, a in rows) == 42, "projected rows")
    lifted_rows = lifted(rows)
    flat, free, checks, profiles = robust()
    print(
        "Projected rows",
        len(lifted_rows),
        "lifted moduli distinct, smallest",
        min(d for d, a in lifted_rows),
    )
    print("All occupancy checks", checks, "all root-count profiles", profiles)
    for arbitrary in (False, True):
        p = tree(AXES, CAPS, rows, OFFERS, () if arbitrary else FLAT)
        require(len(p.leaves) == 36, "actual survivors")
        value = free if arbitrary else flat
        cert = Certificate(value, policy(p, arbitrary), opposing(p, arbitrary))
        verify(p, cert)
        s = optimize(p)
        require(s.value == value, "LP agrees with independent proof")
        print(
            "Initial weights",
            "free" if arbitrary else "uniform",
            "robust minimax",
            value,
            "surviving leaves",
            len(p.leaves),
        )
        for layer in ((2,), (3,), (2, 3)):
            lo = dual(p, cert.adversary, layer)
            require(lo > 1, "one shared rate loses strict separation")
            print("Shared cap at", *(AXES[j] for j in layer), "lower", lo)
    print(
        "False transfer regression, true 1 and illegal nested minimum", false_transfer()
    )
    print("PASS two adaptive layers on a local projected family only")


if __name__ == "__main__":
    demo()
