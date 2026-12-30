"""Use the total variation on the two parity classes for all deeper ranks.

The signed mass in the extra Schur complement is the original parity,
before subtracting first-digit contacts. Never use the adjusted vector
at that coordinate. See COMMON_ERROR.md.
"""

from fractions import Fraction as F
from itertools import product

from baseline import S, fmt, require


def scaled(w, exponent, rate):
    r = rate.denominator.bit_length() - 1
    require(
        rate > 0 and rate.denominator == 1 << r and exponent + 2 * r <= 16,
        "exact rank scale",
    )
    return [v * rate.numerator for v in w], exponent + 2 * r


def augment(form, diag, w, raw, rate):
    """Add a positive pivot with no charge and no sign-law interpretation."""
    n = len(diag)
    require(
        n == len(w) and n >= len(raw) and rate > 0 and S % (1 << 14) == 0,
        "common rank size",
    )
    for i, v in enumerate(raw):
        require(0 <= v < S, "unadjusted first weight")
        entry = rate.numerator * (v // (256 * rate.denominator))
        if entry:
            require((i, n) not in form, "auxiliary entry")
            form[i, n] = entry
    return diag + [S // 16384], w + [0]


def cost(cap, gap, tail, Q, first, n, a, c):
    """Return a full allowance. The raw parity square remains in the form."""
    require(
        0 <= gap <= cap < 1
        and Q > 0
        and 0 <= tail < Q
        and 0 <= first <= cap
        and a > 0
        and c > 0,
        "rank regime",
    )
    h = gap / F(895, 1000)
    negative = cap - gap + tail * h / Q
    inflated = negative + F(128 * n * c.denominator, S)
    charge = a * a * first * first + c * c * (
        3 * cap * cap / 16 + 3 * inflated * inflated
    )
    print(
        "Common signed measure, negative part upper",
        fmt(negative),
        "raw parity multiplier",
        str(c * c / 4),
        "combined rank upper",
        fmt(charge),
        flush=True,
    )
    return charge


def energy(m, t):
    width = 1 << (t - 1)
    return sum(
        (sum(m[i :: 2 * width]) - sum(m[i + width :: 2 * width])) ** 2
        for i in range(width)
    )


def test():
    count = tight = 0
    for m in product((-1, 0, 1, 2), repeat=8):
        raw = sum(m[::2]) - sum(m[1::2])
        cap = sum(map(abs, m))
        low = sum(-min(0, x) for x in m)
        a = sum(map(abs, m[::2]))
        b = cap - a
        x = energy(m, 2)
        y = energy(m, 3)
        bound = a * a + b * b
        require(
            max(x, y) <= bound and 2 * bound <= cap**2 + (abs(raw) + 2 * low) ** 2,
            "parity parent",
        )
        require(
            4 * x + 2 * y <= 3 * cap**2 + 48 * low**2 + 4 * raw**2, "common rank charge"
        )
        count += 1
        tight += int(x == y and 2 * x == cap * cap + raw * raw and low == 0)
    units = [0, 1, (S >> 6) + 143, S // 41 + 777, 3 * 10**8]
    squares = 0
    for mult in (F(1), F(5, 4), F(9, 8), F(3, 2)):
        form = {}
        d, w = augment(form, [1] * len(units), units, units, mult)
        us = [256 * mult.denominator * (u // (256 * mult.denominator)) for u in units]
        scaled_w, ex = scaled(units, 3, mult)
        require(w[-1] == 0 and len(d) == len(w) == len(units) + 1, "augmented size")
        for y in product((-1, 0, 1), repeat=len(units)):
            s = sum(i * j for i, j in zip(units, y))
            r = sum(i * j for i, j in zip(us, y))
            t = sum(i * j for i, j in zip(scaled_w, y))
            z = sum(v * y[i] for (i, j), v in form.items())
            require(F(t * t, 1 << ex) == mult * mult * F(s * s, 8), "rank congruence")
            require(
                F(z * z, S * d[-1]) == mult * mult * F(r * r, 4 * S * S),
                "bordered cancellation",
            )
            require(
                abs(s - r) <= 256 * mult.denominator * len(units), "parity rounding"
            )
            squares += 1
    print(
        "Signed arrays",
        count,
        "simultaneous equalities",
        tight,
        "rank identities",
        squares,
    )
    print("PASS common variation, sharp parity bound and positive pivot")


if __name__ == "__main__":
    test()
