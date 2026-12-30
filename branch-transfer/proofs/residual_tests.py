"""Independent finite check of the joint correction to the counting bound.

Each example enumerates three histories at each rough prime (miss, first
power, second power). Every missing modulus keeps one status across the tree.
The lower calculation never reads residual.cpp or its rounded output.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from random import Random

from baseline import require


PRIMES = (37, 41, 59, 73, 113)
N0 = 10000


def positive(x):
    return max(F(0), x)


def subsets(values, k):
    return combinations(values, k)


def allocation(l, j, t, T):
    if j > l:
        return F(0)
    whole = sum(comb(l, r) for r in range(j + 1))
    return min(F(1), positive((whole - T / t) / comb(l, j)))


def trial(N, rates, rng, mode):
    ds = [x for x in range(1, N + 1) if N % x == 0]
    t = len(ds)
    tags = {}
    strict = discounts = 0

    def label(d, primes):
        # The ticket uses all primes listed here, including its last one.
        m = d * prod(primes)
        if m not in tags:
            missing = rng.randrange(5) != 0
            j = len(primes) - 1
            cap = 1 - F(1, 1 << (j - 1))
            price = cap * F(rng.randrange(11), 10)
            if mode == 1:
                missing, price = True, cap
            if mode == 2:
                missing = False
            tags[m] = (missing, price)
        return tags[m]

    def visits(digits):
        nonlocal strict, discounts
        k = len(digits)
        if k == len(PRIMES):
            return F(0), F(0), F(0), F(0)
        p = PRIMES[k]
        delta = rates[k]
        c = 1 / (1 - delta)
        rough = [r for r, a in zip(PRIMES, digits) if a]
        l = len(rough)
        divisors = ds[:]
        for q, a in zip(PRIMES, digits):
            divisors = [x * q**b for x in divisors for b in range(a + 1)]
        # First two powers by direct enumeration, every higher one eligible.
        nx = sum(F(1, p**b) for d in divisors for b in (1, 2) if d * p**b > N0)
        x = nx + F(len(divisors), p * p * (p - 1))
        T = p * delta + N0 // p + int(p <= 100)
        paid = F(0)
        holes = 0
        for j in range(2, l + 1):
            frac = allocation(l, j, t, T)
            for item in subsets(rough, j):
                for d in ds:
                    absent, w = label(d, (*item, p))
                    holes += absent
                    if absent:
                        paid += w * frac
        discounts += int(paid > 0)
        y = x - F(holes, p)
        require(0 <= paid <= p * (positive(x - delta) - positive(y - delta)), "local upper")
        kids = [visits(digits + (a,)) for a in (0, 1, 2)]

        def value(i):
            v, w, z = (row[i] for row in kids)
            return v, ((p - 1) * w / p + z / p - v) / p

        u, B = value(0)
        b, V = value(1)
        f, H = value(2)
        # Joint value of the actual columns. S denotes the scalar value
        # after removing only the tickets of missing columns.
        true = max(c * positive(y - delta) + u + B / (1 - min(y, delta)), 1 + c * (y + B - 1) + u)
        scalar = c * positive(x - delta) + b + c * V - c * paid / p
        full = c * positive(x - delta) + f + c * H
        require(V >= 0 and scalar >= true and full >= scalar, "scalar domination")
        # Compute the lower estimate for B by direct enumeration of the
        # later subsets, separately from all four continuation values.
        expected = F(0)
        for qix in range(k + 1, len(PRIMES)):
            q = PRIMES[qix]
            r = rates[qix]
            A = q * r + N0 // q + int(q <= 100)
            for flags in product((0, 1), repeat=qix - k - 1):
                pr = F(1)
                for i, hit in enumerate(flags, k + 1):
                    z = 1 / (1 - rates[i]) / PRIMES[i]
                    pr *= z if hit else 1 - z
                m = l + sum(flags)
                h = t * (1 << m)
                e = min(t, N0 // (q * 37))
                v = sum(b * q <= N0 for b in ds)
                v2 = sum(b * q * q <= N0 for b in ds)
                low = positive(F(h, q - 1) - F(v + m * e, q) - F(v2, q * q))
                inc = positive(h - e - q * positive(r - low))
                cost = F(0)
                for j in range(2, m + 2):

                    def units(s):
                        return t * comb(s, j) * allocation(s, j, t, A)

                    increase = units(m + 1) - units(m)
                    require(increase >= 0, "degree increments")
                    cost += (1 - F(1, 1 << (j - 1))) * increase
                frac = F(1, 1 << m)
                ratio = 0 if not m else (1 - frac) * h / (h - e)
                expected += pr * max(inc - cost, inc * (1 - ratio)) / q / (1 - r)
        require(0 <= expected / p <= V, "future loss from adding one rough prime")
        saved = (c - 1 / (1 - min(x, delta))) * min(expected / p, positive(1 - x))
        downstream = (1 - c / p) * kids[0][3] + F(p - 1, p * p) * kids[1][3]
        need = saved + downstream
        require(true + need <= scalar, "joint saving after missing tickets")
        strict += int(saved > 0)
        return true, scalar, full, need

    v, s, f, b = visits(())
    return strict, discounts, int(v < s < f and b > 0)


def run():
    rng = Random(9109)
    result = []
    for n in (16, 30, 60, 84, 120, 180, 240, 315, 360, 420, 840, 1260, 2520, 5040):
        for mode in range(3):
            rates = [F(rng.randint(8, 42), 100) for p in PRIMES]
            result.append(trial(n, rates, rng, mode))
    strict, charges, together = map(sum, zip(*result))
    require(min(strict, charges, together) > 0, "nontrivial joint tests")
    print("Finite product examples", len(result), "strict local savings", strict)
    print("Positive missing tickets", charges, "strict both ways at the root", together)
    print("PASS independent scalar and joint comparisons with missing tickets")


if __name__ == "__main__":
    run()
