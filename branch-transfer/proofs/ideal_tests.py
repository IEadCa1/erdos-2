"""Cross-check an ideal of divisors against explicit products of the old
divisors and prior rough prime powers. No signature compression is used
in the reference counts.
"""

from bisect import bisect_right
from fractions import Fraction as F
from itertools import product

from baseline import require


def factor_list(ps, exps):
    out = [1]
    for p, e in zip(ps, exps, strict=True):
        out = [x * p**i for x in out for i in range(e + 1)]
    return sorted(out)


def direct(family, trials, hits, q, k):
    n = 0
    a = b = 0
    v = k // q
    w = v // q
    for t in factor_list(trials, hits):
        n += len(family)
        # Test the full products, independently of the number of hits.
        for u in family:
            if u * t > v:
                break
            a += 1
            b += u * t <= w
            require(u * t * q**3 > k, "third exclusion")
    result = F(n, q - 1) - F(a, q) - F(b, q * q)
    return n, a, b, result


def shape(local, other, ordinary, trials, hits, q, k, size):
    def count(y):
        return sum(bisect_right(ordinary, y // z) for z in local)

    u, v = k // q, k // (q * q)
    n = size
    a = count(u)
    b = count(v)
    for p, e in zip(trials, hits, strict=True):
        n *= e + 1
        if e:
            a += count(u // p)
            b += count(v // p)
    require(n == size * other, "geometric multiplier")
    num = n * q * q - (a * q + b) * (q - 1)
    return n, a, b, F(num, q * q * (q - 1))


def audit():
    rough = (47, 53, 59)
    cases = all_hits = two = 0
    for b, powers in product((5, 7), product(range(5), range(1, 4), range(1, 4))):
        e, u, v = powers
        f = factor_list((2, 3, b, 13), (e, u, v, 1))
        keep = [z for z in f if z % (3 * b)]
        ordinary = factor_list((2, 13), (e, 1))
        local = [3**i for i in range(u + 1)] + [b**i for i in range(1, v + 1)]
        size = (e + 1) * 2 * (u + v + 1)
        require(size == len(keep), "union of two axes")
        require(keep == sorted(a * c for a in ordinary for c in local), "actual set")
        for q in (47, 53, 59, 61, 109, 127, 263):
            past = tuple(x for x in rough if x < q)
            for exps in product(range(3), repeat=len(past)):
                g = 1
                for t in exps:
                    g *= t + 1
                for k in (12384, 12388, 12464):
                    left = direct(keep, past, exps, q, k)
                    right = shape(local, g, ordinary, past, exps, q, k, size)
                    require(left == right, "short counts")
                    cases += 1
                    two += left[2] > 0
                    all_hits += len(past) == 3 and min(exps) > 0
    print(
        "Exact inventory comparisons",
        cases,
        "second exclusions",
        two,
        "three earlier hits",
        all_hits,
    )


def order():
    # An auxiliary coordinate may be attached to every old divisor.
    # After a simultaneous deletion it is enough to keep the first
    # differences of the costs on two *separately* increasing lists.
    tests = 0
    for k in (12384, 12388, 12464):
        for p in (5, 7):
            for a, b in product(range(1, 6), range(1, 5)):
                ds = factor_list((3, p, 11), (a, b, 1))
                large = small = 0
                for t in range(9):
                    cost = sum(47 * d * (1 << t) > k for d in ds)
                    less = sum(47 * d * (1 << t) > k for d in ds if d % (3 * p))
                    for h in range(5, 45):
                        x = max(0, large + cost - h) ** 2 - max(0, large - h) ** 2
                        y = max(0, small + less - h) ** 2 - max(0, small - h) ** 2
                        require(0 <= y <= x, "same order, allowed subset")
                        tests += 1
                    large += cost
                    small += less
    print("Monotone marked increments", tests)


if __name__ == "__main__":
    audit()
    order()
    print("PASS restricted divisor counts and common ordering")
