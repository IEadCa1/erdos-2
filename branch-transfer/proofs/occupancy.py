"""A quadratic bound on the loss of an old-row reserve.

For a proposed reserve interpolation this computes a separate maximum on
each old group. The maximum is an exact rational. See OCCUPANCY.md.
"""

from fractions import Fraction as F
from random import Random


def loss_at(m, a, r, p, share):
    """Maximum of share*p + (m-share*(r+p))*y - (a-share*r)*y^2."""
    if not (0 <= share <= 1 and r >= 0 and p >= 0):
        raise ValueError("invalid reserve interpolation")
    constant = share * p
    linear = m - share * (r + p)
    square = a - share * r
    if square > 0 and 0 < linear < 2 * square:
        return constant + F(linear * linear, 4 * square)
    return max(constant, m - a)


def loss(m, a, r, p):
    """Try endpoints and the stationary equal-cost choice on [0,1]."""
    if r < 0 or p < 0:
        raise ValueError("negative reserve change")
    best = min(loss_at(m, a, r, p, 0), loss_at(m, a, r, p, 1))
    if 0 <= p < r:
        t = F(m * r - 2 * a * p, r * (r - p))
        if 0 < t < 1:
            best = min(best, loss_at(m, a, r, p, t))
    if best < 0:
        raise ArithmeticError("negative loss")
    return -(-best // 1)


def total(slack, diagonal, room, raised, lost):
    n = len(slack)
    if any(len(row) != n for row in (diagonal, room, raised, lost)):
        raise ValueError("reserve dimensions")
    cost = 0
    for s, d, c, r, p in zip(slack, diagonal, room, raised, lost):
        if not (d >= 0 and 0 <= r <= c and p >= 0):
            raise ValueError("reserve data")
        # The earlier linear diagonal allowance already contains d.
        if s < 0:
            cost += loss(-s - d, c - d, r, p)
    return cost


def tests():
    rng = Random(315)
    cases = 0
    strict = 0
    for _ in range(720):
        d = rng.randrange(600)
        c = rng.randrange(1000)
        r = rng.randrange(c + 1)
        p = rng.randrange(c + 100)
        m = rng.randrange(1000)
        # Check the direct maximum on the interval by dense rational
        # sampling, and compare the optimized bound with the earlier one.
        old = max(m - r, F(m * p, p + r) if p + r else m)
        value = loss(m - d, c - d, r, p)
        if value > -(-old // 1):
            raise ArithmeticError("linear bound")
        strict += int(value < old)
        share = F(rng.randrange(17), 16)
        fee = loss_at(m - d, c - d, r, p, share)
        for h in range(33):
            a = F(h, 32)
            y = 1 - a
            direct = (m - share * r) * y + share * p * a - d * a * y - (c - share * r) * y * y
            if direct > fee:
                raise ArithmeticError("quadratic envelope")
            cases += 1
    if strict < 300:
        raise ArithmeticError("strict comparisons")
    # The gain from the target itself, with nonconstant deficits within
    # a group. The earlier exposure can be paid in addition to this gain.
    for _ in range(150):
        q = [rng.randint(1, 50) for _ in range(12)]
        a = [F(rng.randrange(21), 20) for _ in q]
        hit = [(1 - x) * F(rng.randrange(31), 30) for x in a]
        x = sum(w * y for w, y in zip(q, a)) / sum(q)
        available = sum(w * (1 - y - y * h) for w, y, h in zip(q, a, hit))
        if available < sum(q) * (1 - x) ** 2:
            raise ArithmeticError("group averaging")
    print("Reserve comparison cases", cases, "strict estimates", strict)
    print("PASS quadratic reserve envelope and averaging of first hits")


if __name__ == "__main__":
    tests()
