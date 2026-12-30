"""Pass from a threshold to a short lower interval by allowing missing mass.

All prices here use the law of the retained list.  Each removed modulus
can occur at most once.  See ALLOWANCE.md.
"""

from fractions import Fraction as F
from math import prod
from baseline import c, require, schedule, fmt


def exposure(m, old_odd, rates, W):
    n = m
    while n % 2 == 0:
        n //= 2
    s = 0
    for j, p in enumerate(old_odd):
        if n % p == 0:
            s |= 1 << j
            while n % p == 0:
                n //= p
    z = W[s] / m
    for p, k in rates:
        if n == 1:
            break
        if n % p == 0:
            z *= k
            while n % p == 0:
                n //= p
    require(n == 1 and 0 < z <= 1, "unaccounted prime or mass")
    return z


def allowance(k, start, block, path):
    require(10001 <= start <= k <= 13000, "interval")
    if start == k:
        return F(0)
    params = c.copy()
    data = list(map(int, path.read_text(encoding="ascii").split()))
    require(len(data) == 21210 and min(data) > 0 and max(data) < 500000, "fixed rates")
    params["deltas_num"] = data
    rates = []
    for p, a, b in schedule(params):
        if p >= k:
            break
        if p > block.last:
            rates.append((p, F(b, b - a)))
    W = block.law(k)[0][::2][::-1]
    value = sum(exposure(m, block.odd, rates, W) for m in range(start, k))
    require(0 < value < 1, "omitted mass bound")
    print(
        "First allowed modulus",
        start,
        "number restored",
        k - start,
        "additional upper",
        fmt(value),
        flush=True,
    )
    return value


def tests():
    W = [F(2 + t, 10) for t in range(8)]
    extra = [(11, F(13, 12)), (13, F(9, 8))]
    total = 0
    for a in range(4):
        for t in range(3**3):
            digits = [t // 3**j % 3 for j in range(3)]
            s = sum(1 << j for j, v in enumerate(digits) if v)
            m = (2**a) * prod(p**v for p, v in zip([3, 5, 7], digits))
            for d, g in [(1, F(1)), (121, F(13, 12)), (143, F(13, 12) * F(9, 8))]:
                require(exposure(m * d, (3, 5, 7), extra, W) == W[s] * g / (m * d), "one rate per prime")
                total += 1
    print("Row price checks", total)
    print("PASS initial masks, repeated powers and distinct rates")


if __name__ == "__main__":
    tests()
