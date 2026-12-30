"""Simultaneous mark payments at every remaining old odd prime above 7.

The coefficient at an old assignment only needs the copies of binary
depth zero. The constant part can sum over all binary depths. See HIGHER.md.
"""

from fractions import Fraction as F
from random import Random
from collections import Counter
from baseline import require, sub, S, fmt
from prefix import SupportTree


def charge(k, tables, block, model, q, detail=True, uncovered=F(0)):
    n = block.size
    require(block.odd[:3] == (3, 5, 7) and len(model.ceiling) == len(q), "support order")
    require(not hasattr(block, "binary_cap"), "uncapped completion")
    W = block.law(k)[0][::2][::-1]
    (_, unit, _, _, _), data = tables[3]
    price = [0] * n
    total = F(0)
    rows = []
    misses = F(1)
    for j, p in enumerate(block.odd):
        misses *= F(p - 1, p)
        if p <= 7:
            continue
        tree = SupportTree(block, j + 1)
        tree.check(block)
        bit = 1 << j
        current = F(0)
        # To earn anything here the next old prime must also be absent.
        for t in range(0, n, 4 * bit):
            base = F(data[t][0], unit) / misses / (p - 1)
            hit = t + bit
            for u, marker, a in tree.out(t):
                diff = W[u | bit] - W[hit]
                require(diff >= 0, "upper support difference")
                current += 2 * a * base * diff
                b = int(S * a * base)
                if b:
                    for s in sub(block.full ^ (hit | marker)):
                        price[s | marker] += b
        rows.append(current)
        total += current
    # Use the unrefined excess to bound the absent part, independently of
    # all later uses of the same deficit. This leaves the matrices intact.
    require(min(model.ceiling) >= 0 and min(price) >= 0, "nonnegative marked rates")
    excess = max(F(0), model.gap + uncovered)
    best = F(0)
    for power in range(7, 39):
        den = 1 << power
        gross = sum(m * min(den * price[i % n], model.ceiling[i]) for i, m in enumerate(q))
        best = max(best, F(gross, S * S * den) - excess / den)
    if detail:
        print("Higher transfers at the successive old primes", *[fmt(u, False) for u in rows])
        print("Higher assignment credit lower", fmt(best, False))
        print("Higher total deduction lower", fmt(total + best, False))
    return total + best


def tests():
    rng = Random(50057)
    paid = 0
    for p in [5, 7, 11, 13]:
        for _ in range(12):
            base = [rng.randrange(2) for _ in range(9)]

            def cost(v):
                a, b = v[0], v[1]
                return a * a + 2 * b + a * b + 3 * max(0, a + b - 5)

            rho = cost(Counter(base))
            extra = Counter(rng.randrange(2) for _ in range(3))
            copies = [
                (c, e, power, rng.randrange(1 << e), rng.randrange(p**power))
                for c in base
                for e in range(4)
                for power in range(1, 3)
            ]
            actual = F(0)
            for x in range(8):
                start = Counter(base) + extra
                start.update(c for c, e, m, i, j in copies if m == 1 and x % (1 << e) == i and e > 0)
                v = 0
                for y in range(p * p):
                    nxt = start.copy()
                    nxt.update(c for c, e, m, i, j in copies if x % (1 << e) == i and y % (p**m) == j)
                    v += cost(nxt) - cost(start)
                require(v >= rho * (p + 1), "binary-independent marked price")
                actual += F(v, 8 * p * p)
            lower = rho * F(15, 8) * F(p + 1, p * p)
            require(actual >= lower, "mean of every marked copy")
            paid += int(actual > lower)
    print("Rational higher-prime tests", 48, "strict", paid)
    require(paid > 0, "positive higher comparison")
    print("PASS simultaneous lower prices for copies at larger primes")


if __name__ == "__main__":
    tests()
