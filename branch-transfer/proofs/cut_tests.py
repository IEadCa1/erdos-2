"""Direct tests of the price lost on splitting original column labels."""

from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod
from random import Random

from baseline import require
from continuation_tests import phi
from count_cuts import max_unlike

PS = (3, 5, 7)
COEF = (F(3, 2), F(2), F(7, 4))


@cache
def joint(v, j=0):
    if j == len(PS):
        return F(0)
    p = PS[j]
    z = v[::2]
    a = F(v[1], p)
    y = tuple(x + b for x, b in zip(z, v[1::2]))
    base = joint(z, j + 1)
    return base + phi(a, (joint(y, j + 1) - base) / p, COEF[j])


def plus(vectors):
    return tuple(map(sum, zip(*vectors)))


def trace(base, parts):
    total = F()
    miss = F(1)
    for pos, (p, c) in enumerate(zip(PS, COEF)):
        small = base[::2]
        high = plus([small, base[1::2]])
        B = (joint(high, pos + 1) - joint(small, pos + 1)) / p
        jump = c * max(0, 1 - c * B)
        loads = [F(z[1], p) for z in parts]
        t = max(0, 1 - 1 / c - F(base[1], p))
        loss = sum(min(x, t) for x in loads) - min(t, sum(loads))
        total += miss * jump * loss
        miss *= 1 - c / p
        base = small
        parts = [z[::2] for z in parts]
    return total


def packet_columns(rows):
    return tuple([0] + [rows.count(j) for j in range(1, 8)])


def finite():
    # Evaluate the actual bit-by-bit process on each point and compare it
    # to two different lower bounds on the loss. All supports are explicit.
    rng = Random(20261228)
    count = nonzero = 0
    for _ in range(90):
        d = 4
        rows = [
            (rng.randint(1, 7), e, rng.randrange(1 << e))
            for e in range(d + 1)
            for rep in range(rng.randrange(4, 13))
        ]
        unif = [packet_columns([m for m, l, r in rows if l <= e]) for e in range(d + 1)]
        real = [F() for _ in range(d + 1)]
        for x in range(1 << d):
            for e in range(d + 1):
                v = packet_columns(
                    [m for m, l, r in rows if l <= e and x % (1 << l) == r]
                )
                real[e] += joint(v) / (1 << d)
        loss = [F()] + [
            (joint(unif[e]) - joint(unif[e - 1])) / (1 << e) - real[e] + real[e - 1]
            for e in range(1, d + 1)
        ]
        require(min(loss) >= 0, "ordered depth price")
        for j in range(1, d + 1):
            base = unif[j - 1]
            c = sorted(
                (F(rng.randrange(1, 24), 24) for _ in range(d - j + 1)), reverse=True
            ) + [F()]
            paid = raw = hinge = F()
            last = F()
            for e in range(j, d + 1):
                packets = [
                    packet_columns(
                        [m for m, l, r in rows if j <= l <= e and r % (1 << j) == i]
                    )
                    for i in range(1 << j)
                ]
                gap = (
                    joint(unif[e])
                    - joint(base)
                    - sum(joint(plus([base, v])) - joint(base) for v in packets)
                )
                require(loss[e] * (1 << e) >= gap - last, "prefix restriction")
                last = gap
                charge = trace(base, packets)
                require(gap >= charge >= 0, "immediate and descendant prices")
                u = e - j
                a = (c[u] - c[u + 1] / 2) / (1 << e)
                paid += c[u] * loss[e]
                raw += a * gap
                hinge += a * charge
                count += 1
                nonzero += int(charge > 0)
            require(paid >= raw >= hinge, "weighted depth sum")
    require(nonzero > 0, "positive test")
    print("Full joint packet checks", count, "with positive propagated loss", nonzero)


def formulas():
    rng = Random(47)
    total = omission = 0
    for colors in [2, 3, 4]:
        for n in range(2, 7):
            f = [0]
            for a in sorted(rng.randint(-4, 11) for i in range(n)):
                f.append(f[-1] + a)
            for tags in product(range(colors), repeat=n):
                z = [tags.count(j) for j in range(colors)]
                actual = f[n] - sum(f[t] for t in z)
                formula = sum(
                    (f[t + 1] - 2 * f[t] + f[t - 1]) * (sum(min(t, k) for k in z) - t)
                    for t in range(1, n)
                )
                require(actual == formula >= 0, "hinge identity")
                r = sum(a != b for i, a in enumerate(tags) for b in tags[:i])
                require(
                    r <= max_unlike(n, colors) and r <= (n - 1) * (n - max(z)),
                    "pair bound",
                )
                W = F(n, 5) + F(1, 25)
                t = F(rng.randrange(1, n * 5 + 1), 25)
                masses = [F(k, 5) for k in z]
                masses[rng.randrange(colors)] += F(1, 25)
                v = min(t, W - t)
                pay = sum(min(t, a) for a in masses) - t
                require(pay >= min(F(1, 5), v) * int(r > 0), "higher power")
                require(
                    pay >= r * min(v / max_unlike(n, colors), F(1, 5 * (n - 1))),
                    "price per pair",
                )
                if colors == 2:
                    a, b = masses
                    cut = min(a, b, t, W - t)
                    opt = min(
                        a * (1 - l) + b * s + v * l * (1 - s)
                        for l, s in product((0, 1), repeat=2)
                    )
                    require(pay == cut == opt, "two auxiliaries")
                total += 1
            for fixed in range(n):
                for known in product(range(colors), repeat=fixed):
                    options = colors ** (n - fixed)
                    good = 0
                    for new in product(range(colors), repeat=n - fixed):
                        good += int(len(set(known + new)) == 1)
                    require(good * colors <= options, "missing row averaging")
                    omission += 1
    print("Hinge and pair tests", total, "completion checks", omission)


def weights():
    # The likelihood-ratio shortcut needs a fixed product law.
    a = [F(5, 4), F(3, 2), F(2)]
    b = [F(1), F(7, 4), F(10, 3)]

    def mass(e, p, c):
        if e == 0:
            return 1 - c / p
        return c * F(p - 1, p ** (e + 1)) if e < 3 else c / p**3

    totals = [F(), F()]
    for v in product(range(4), repeat=3):
        old, new = [prod(mass(e, p, c) for e, p, c in zip(v, PS, cs)) for cs in (a, b)]
        ratio = prod(
            z / y if e else (p - z) / (p - y) for e, p, y, z in zip(v, PS, a, b)
        )
        require(old * ratio == new, "common positive-depth factor")
        totals[0] += old
        totals[1] += new
    require(totals == [1, 1], "probability")
    print("Reweighted product histories", 64)


if __name__ == "__main__":
    formulas()
    finite()
    weights()
    print("PASS split prices, propagated hinges and probability changes")
