"""A K=10001 cut separating two single-axis prefix tests from mod 12.

All tolerances are rational. The two tests differ only at dyadic depth
two on supports containing 3. See ATOMS.md for the precise relaxation.
"""

from fractions import Fraction as F
from math import lcm
from common import check, library, text
from concentration import H, K, smallest, support_groups

S = 1 << 90
DEPTH = 7
DENSITY = F(341, 64)
MOD12 = tuple(F(x, 12) for x in (0, 3, 6, 9, 10, 11, 12))


def profiles(d, trit):
    n = 1 << d
    b = F(1, 4) if d == 2 else min(F(1), DENSITY / n)
    step = min(b, F(1, 3)) if trit else b
    end = -(-1 // step)
    a = tuple(min(F(1), step * i) for i in range(end + 1))
    return a, MOD12 if trit and d == 2 else a


def encoded(p):
    check(
        p[0] == 0 and p[-1] == 1 and all(x < y for x, y in zip(p, p[1:])), "prefix caps"
    )
    t = lcm(*(a.denominator for a in p))
    return t, tuple(int(t * x) for x in p[1:-1])


def bounds(num, denoms, total, weight):
    d, w = num
    lo = hi = u = best = 0
    size = int(total * S)
    maxsize = -(-total * S // 1)
    for j, (m, x) in enumerate(zip(denoms, w), 1):
        u += S // m
        loss = (d * u - x * maxsize) // (d - x)
        if loss > lo:
            best = j
            lo = loss
        # j units cover the rounding of all j atoms.
        hi = max(hi, -(-(d * (u + j) - x * size) // (d - x)))
    return int(lo * weight), -(-hi * weight // 1), best


def run():
    Initial, _ = library()
    block = Initial(43)
    W = block.law(K)[0][::2][::-1]
    encoded_profiles = {
        (d, z): tuple(map(encoded, profiles(d, z)))
        for d in range(1, DEPTH + 1)
        for z in (0, 1)
    }
    single_lo = single_hi = both_lo = both_hi = 0
    count = separated = 0
    low = F(1)
    for d, mask, primes, total in support_groups(block.odd, DEPTH, K):
        count += 1
        one, two = encoded_profiles[d, mask & 1]
        needed = len(two[1])
        if not needed:
            continue
        denoms = smallest(primes, d, d == DEPTH, K, needed)
        check(
            len(denoms) >= needed
            and denoms[0] >= K
            and all(x < y for x, y in zip(denoms, denoms[1:])),
            "leading denominators",
        )
        a, b, _ = bounds(one, denoms, total, W[mask])
        x, y, k = bounds(two, denoms, total, W[mask])
        check(
            0 <= a <= b and a <= x <= y and (x <= b or (mask & 1 and d == 2)),
            "only joint trit cut",
        )
        single_lo += a
        single_hi += b
        both_lo += x
        both_hi += y
        if x > b:
            check(
                (d, mask, k) == (2, 1, 5)
                and tuple(denoms[:5]) == tuple(4 * 3**j for j in range(8, 13)),
                "strict mod 12 family",
            )
            group = W[mask] * total
            check(
                total == F(1, 17496)
                and a <= S * group * F(23, 27) <= b
                and x <= S * group * F(77, 81) <= y,
                "geometric witness",
            )
            print(
                "Strict group", d, mask, "joint index", k, "first moduli", *denoms[:5]
            )
        separated += x > b
        if k:
            v, w = two
            low = min(low, F(v - w[k - 1], v))
    l0, h0, l1, h1 = (F(i, S) for i in (single_lo, single_hi, both_lo, both_hi))
    print("Preliminary total even deficit upper", H)
    print("Groups", count, "strictly improved mod 12 groups", separated)
    print("Separate prefix relaxation minimum", text(l0), text(h0, True))
    print("With only the shared mod 12 change", text(l1), text(h1, True))
    print("Joint minus separate lower", text(l1 - h0))
    print(
        "Least selected deficit slope",
        low,
        "aggregate excess lower",
        text(low * (l1 - H)),
    )
    check(h0 < H < l1 and low > 0 and separated == 1, "strict separation")
    print("PASS separation of two prefix relaxations. No exclusion of a covering.")
    return h0, l1, low


if __name__ == "__main__":
    run()
