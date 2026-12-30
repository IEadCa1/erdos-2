"""Rational checks for JOINT_DIFFERENCE.md on independent small instances."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from random import Random

from baseline import require
from joint_count import ceiling, endpoint


def rate(x, d):
    return 1 / (1 - min(F(x), F(d)))


def joint(x, b, d):
    c = rate(d, d)
    return max(c * max(0, x - d) + rate(x, d) * b, 1 + c * (x + b - 1))


def local():
    count = tight = gained = 0
    for d in (F(1, 10), F(1, 3), F(1, 2), F(3, 4)):
        c = rate(d, d)
        for a, y in combinations(range(20), 2):
            small, x = F(a, 12), F(y, 12)
            bill = c * (max(0, x - d) - max(0, small - d))
            for j in (0, 1, 5, 10, 17):
                b = F(j, 10)
                for h in (0, 1, 3, 15):
                    B = b + F(h, 7)
                    price = joint(x, B, d) - joint(small, b, d)
                    r = rate(x, d)
                    if x < d and B:
                        r = max(r, c - c * (d - x) / B)
                    cap = bill + r * (B - b)
                    require(price >= cap, "propagation")
                    tight += price == cap
                    gained += r > rate(x, d)
                    count += 1
    print("Paired branches", count, "tight", tight, "larger secants", gained)


def fraction(l, j, t, T, r):
    # Take differences of positive parts, independently of the clipped expression.
    def term(i):
        raw = (t << l if r else 0) + t * sum(comb(l - r, b) for b in range(i + 1 - r))
        return max(F(0), raw - T)

    return (term(j) - term(j - 1)) / (t * comb(l - r, j - r))


def allocations():
    history = prices = 0
    for l in range(2, 6):
        for row in product(range(1, 4), repeat=l):
            for t, T in product(
                [1, 7], (F(), F(7, 4), F(9), F(21), F(55), F(140), F(333))
            ):
                total = F()
                for j in range(2, l + 1):
                    for r in (0, 1):
                        q = fraction(l, j, t, T, r)
                        require(0 <= q <= 1, "individual amount")
                        subsets = sum(
                            sum(row[v] >= 2 for v in z) if r else 1
                            for z in combinations(range(l), j)
                        )
                        total += subsets * t * q
                        prices += subsets
                require(
                    total <= max(0, t * prod(x + 1 for x in row) - T), "repeated hits"
                )
                history += 1
    # Additional disjoint classes can specify several positions at once.
    for _ in range(900):
        x = RNG.randint(1, 80)
        t = RNG.randint(1, 300)
        extra = [RNG.randint(0, x) for i in range(RNG.randint(1, 9))]
        s = max(0, x - t)
        taken = s + sum(max(0, x + y - t) - s for y in extra)
        require(taken <= max(0, x + sum(extra) - t), "several extra powers")
    print("Histories", history, "allocations", prices, "extra-power trials", 900)


def direct(primes, initial):
    # flags 0 and 1 represent ordinary choices. Flag 2 counts a mark.
    done, bill = defaultdict(F), defaultdict(F)
    for end in range(len(primes) + 1):
        out = bill if end < len(primes) else done
        for word in product((0, 1, 2), repeat=end):
            z = F(1)
            n = word.count(1) + word.count(2)
            if n > 2:
                continue
            for (p, u), a in zip(primes, word):
                z *= ((1 - u / p), u * (p - 1) / (p * p), u / (p * p))[a]
            if end < len(primes):
                p, _ = primes[end]
                z *= F(3, 2 * p)
            flag = initial if initial else int(2 in word)
            out[flag, n] += z
            if initial != 2:
                for _ in range(word.count(2)):
                    out[2, n] += z
    return done, bill


def compiled(primes, initial):
    cur = defaultdict(F, {(initial, 0): F(1)})
    bill = defaultdict(F)
    for p, u in primes:
        nxt = defaultdict(F)
        for (r, m), v in cur.items():
            bill[r, m] += v * F(3, 2 * p)
            nxt[r, m] += v * (1 - u / p)
            if m == 2:
                continue
            nxt[r, m + 1] += v * u * (p - 1) / (p * p)
            nxt[max(r, 1), m + 1] += v * u / (p * p)
            if r < 2:
                nxt[2, m + 1] += v * u / (p * p)
        cur = nxt
    return cur, bill


def bands():
    tally = 0
    for n in range(1, 7):
        for _ in range(12):
            primes = list(
                zip(
                    (5, 7, 11, 13, 17, 19)[:n],
                    (F(RNG.randint(10, 15), 10) for i in range(n)),
                )
            )
            for initial in range(3):
                fast = compiled(primes, initial)
                exact = direct(primes, initial)
                require(fast == exact, "within-band polynomial")
                tally += 1
    print("Independent band expansions", tally)


def change_of_measure():
    # Enumerate capped exponents exactly. The kernel depends on the actual
    # earlier hits and repetitions, even on primes that are not forced.
    P = (5, 7, 11, 13, 17)

    def hit(i, path):
        return F(10 + min(7, sum(path) + i % 2), 10 * P[i])

    def prob(path):
        w = F(1)
        ratios = []
        for i, p in enumerate(P):
            z = hit(i, path[:i])
            ratios.append(z)
            w *= (1 - z, z * (1 - F(1, p)), z / p)[path[i]]
        return w, ratios

    paths = [(x, *prob(x)) for x in product(range(3), repeat=len(P))]
    require(sum(v for x, v, f in paths) == 1, "probability")
    keys = 0
    for forced in product(range(3), repeat=len(P)):
        j = sum(v != 0 for v in forced)
        if j < 2 or forced.count(2) > 1:
            continue
        shape = int(2 in forced)
        obj = cost = avg = F(0)
        cap = F(1, 2700)
        extra = []
        for word, w, f in paths:
            if any(x < y for x, y in zip(word, forced)):
                continue
            ratio = prod(P[i] ** (y - 1) / f[i] for i, y in enumerate(forced) if y)
            q = fraction(sum(bool(x) for x in word), j, 2, F(49, 2), shape)
            obj += ratio * w
            avg += ratio * w * q
            extra.append((q, ratio, w))
        require(obj == 1, "normalization under conditioning")
        if avg:
            cost = sum(w * q * min(1, cap * r / avg) for q, r, w in extra)
        require(cost <= cap, "whole object cap")
        keys += 1
    print("Forced assignments", keys, "including earlier exponent flags")


def cdf():
    # Lower cumulative laws for a count process with an increasing rate.
    cases = 0
    for _ in range(600):
        size = RNG.randint(2, 9)
        exact = [F(1)]
        comp = [F(1)]
        for n in range(size):
            inc = sorted(F(RNG.randint(1, 19), 20) for _ in range(n + 1))
            actual = [v * F(RNG.randint(0, 20), 20) for v in inc]

            def update(w, v):
                dst = [F(0)] * (len(w) + 1)
                for j, z in enumerate(w):
                    dst[j] += z * (1 - v[j])
                    dst[j + 1] += z * v[j]
                return dst

            exact, comp = update(exact, actual), update(comp, inc)
        j = RNG.randint(2, 4)
        t = RNG.randint(1, 5)
        T = F(RNG.randint(5, 200), 2)
        r = RNG.randint(0, 1)
        psi = [1 - fraction(i + j, j, t, T, r) for i in range(size + 1)] + [F()]
        h = RNG.randint(1, size + 1)
        psi[h:] = [F(0)] * (len(psi) - h)
        fee = sum((psi[i] - psi[i + 1]) * sum(comp[: i + 1]) for i in range(h))
        expect = sum(w * x for w, x in zip(comp, psi))
        require(
            fee == expect <= sum(w * x for w, x in zip(exact, psi)),
            "cumulative comparison",
        )
        cases += 1
    print("Adaptive count checks", cases)


def interpolation():
    for _ in range(600):
        f = F(RNG.randint(1, 29), RNG.randint(1, 18))
        parts = [
            (F(RNG.randint(1, 40), 10), F(RNG.randint(0, 10), 10)) for i in range(3)
        ]
        avg = F(0)
        for x in product((0, 1), repeat=3):
            y = prod(a + u for (a, p), u in zip(parts, x))
            w = prod(p if u else 1 - p for (a, p), u in zip(parts, x))
            avg += w * min(1, y * f)
        require(avg <= min(1, f * prod(a + p for a, p in parts)), "grid interpolation")
        k = RNG.randint(208, 212)
        b = F(RNG.randint(10, 2**40), 2**46)
        n = ceiling(b, k)
        require(
            endpoint(b, k, n) >= 1 and (1 << k) * b**4 > (n - 1) ** 4, "fourth root"
        )
    print("Product and fourth-root checks", 600)


RNG = Random(770041)
if __name__ == "__main__":
    local()
    allocations()
    bands()
    change_of_measure()
    cdf()
    interpolation()
    print("PASS joint differences, multiple repeated hits and per-object bounds")
