"""An elementary post-sieve prime bound for the remaining cubic tail.

The original weight calculations can be kept intact. The difference
between the two valid upper estimates is then a separate deduction.
"""

from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from baseline import fmt, require

FIRST = 10**7
COUNT = 664579
LAST = 10**8


def odd_primes(n):
    """Segmented sieve on odd numbers. Each segment has 2**19 odd candidates."""
    limit = isqrt(n)
    small = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if small[p]:
            small[p * p :: p] = bytes(1 + (limit - p * p) // p)
    ps = [p for p in range(3, limit + 1, 2) if small[p]]
    width = 1 << 19
    for start in range(3, n + 1, 2 * width):
        size = min(width, 1 + (n - start) // 2)
        live = bytearray([1]) * size
        for p in ps:
            if p * p > start + 2 * size - 2:
                break
            k = max(p * p, ((start + p - 1) // p) * p)
            if not k & 1:
                k += p
            off = (k - start) // 2
            if off < size:
                live[off::p] = bytes(1 + (size - 1 - off) // p)
        for i, a in enumerate(live):
            if a:
                yield start + 2 * i


@lru_cache(None)
def check_prime_line():
    count = 1
    logs = 1
    smallest = None
    before = None
    for p in odd_primes(LAST):
        if p > FIRST and before is None:
            before = count
            require((count, logs) == (COUNT, 14094680), "first sieve count")
        count += 1
        logs += p.bit_length() - 1
        if before:
            v = p - 1 - 15 * count
            smallest = v if smallest is None else min(smallest, v)
    require(before == COUNT and count == 5761455 and smallest >= 0, "finite prime line")
    require(693 * logs > 1110 * (15 * count + 1), "start larger prime line")
    require(1 << 26 < LAST and 26 * 693 > 15 * 1110, "continuation of prime line")
    return count, logs, smallest


@lru_cache(None)
def longer_product():
    """Continue the normalized cubic bound through four hundred million."""
    end = 400000000
    unit = 1 << 112
    mult = unit
    total = 0
    j = logs = 1
    for p in odd_primes(end):
        j += 1
        logs += p.bit_length() - 1
        if j <= COUNT:
            require(p <= FIRST, "first range")
            continue
        require(p > FIRST, "tail start")
        cube = (p - 1) ** 3
        total += -(-mult // cube)
        mult += -(-(mult * 1000 * (7 * p * p - 2 * p + 1)) // (489 * cube))
    require(j == 21336326 and logs == 566892726, "second endpoint")
    require(
        2 * 693 * logs > 1110 * (33 * j + 2) and end > 1 << 28 and 2 * 28 * 693 > 1110 * 33,
        "prime line beyond four hundred million",
    )
    a = F(33, 2)
    m = F(7001, 489)
    rem = F(mult, unit) / (a * a * (2 * a - m) * j * j)
    return j, logs, F(total, unit), rem


def sharpen(tail, cc, show=True, extend=False):
    """Only the upper bound beyond the 664579th prime changes."""
    if extend:
        require(cc == F(1000, 489) and tail >= 0, "post-sieve domain")
        count, logs, first, last = longer_product()
        ratio = (first + last) * 169 * (26 - F(7001, 489)) * COUNT**2
        require(0 < ratio < F(23, 50), "longer upper ratio")
        if show:
            print(
                "Extended product count",
                count,
                "bit sum",
                logs,
                "relative coefficient upper",
                fmt(ratio),
            )
            print(
                "After ten million, upper",
                fmt(tail * ratio),
                "tail credit lower",
                fmt(tail * (1 - ratio), False),
            )
        return tail * (1 - ratio)
    count, logs, margin = check_prime_line()
    require(cc == F(1000, 489) and tail >= 0, "tail control")
    m = F(7001, 1000) * cc
    improved = tail * 169 * (26 - m) / (225 * (30 - m))
    require(0 <= improved <= tail, "post-sieve improvement")
    if show:
        print("Extended sieve count", count, "bit sum", logs, "least slack on 15j", margin)
        print(
            "After ten million, upper", fmt(improved), "tail credit lower", fmt(tail - improved, False)
        )
    return tail - improved


if __name__ == "__main__":
    trial = sharpen(F(1), F(1000, 489))
    require(F(2, 5) < trial < F(1, 2), "scale comparison")
    print("PASS prime bound in the stated cubic tail")
