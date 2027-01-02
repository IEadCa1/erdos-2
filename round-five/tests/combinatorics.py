"""Independent finite tests of the two coloring and divisor-pair arguments."""

from fractions import Fraction as F
from itertools import product, combinations
from math import comb, factorial
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import check
from partition_bound import cuts
from depth_partitions import cost, sweep
from fine_count import integer_bound


def brute(U, V):
    # Enumerate the shallow labels. Each deeper label can choose
    # its least expensive cell independently given those labels.
    k = len(U)
    pairs = list(combinations(range(k), 2))
    answer = None
    for tags in product(range(k - 1), repeat=k):
        loads = [sum(U[i] for i, s in enumerate(tags) if s == v) for v in range(k - 1)]
        now = sum(U[i] * U[j] for i, j in pairs if tags[i] == tags[j])
        now += sum(
            V[i] * min(load - U[i] * (tag == v) for v, load in enumerate(loads))
            for i, tag in enumerate(tags)
        )
        if answer is None or now < answer:
            answer = now
    return answer


def partitions():
    rng = Random(31814)
    for k, N in ((3, 100), (4, 45), (5, 18)):
        for _ in range(N):
            x = [rng.randrange(12) for i in range(k)]
            y = [rng.randrange(12) for i in range(k)]
            check(cost(x, y) == brute(x, y), "missed coloring")
    for n, k in ((5, 3), (5, 4), (6, 5)):
        w = [0] + [rng.randrange(17) for i in range(1, (1 << n))]
        t = [0] + [rng.randrange(17) for i in range(1, (1 << n))]

        def zeta(x):
            return [
                sum(
                    a * k ** max(0, s.bit_count() - 1)
                    for s, a in enumerate(x)
                    if s & r == s
                )
                for r in range(1 << n)
            ]

        a = zeta(w)
        b = zeta(t)
        base = joint = pair = 0
        for labels in product(range(k), repeat=n):
            blocks = [
                sum(1 << i for i, h in enumerate(labels) if h == g) for g in range(k)
            ]
            u = [a[s] for s in blocks]
            v = [b[s] for s in blocks]
            first, second = sorted(u)[:2]
            base += first * second
            joint += cost(u, v)
            pair += sum(
                u[i] * u[j] + u[i] * v[j] + u[j] * v[i]
                for i, j in combinations(range(k), 2)
            )
        check(base == factorial(k) * cuts(a, k)[1], "grouping color permutations")
        check(joint == factorial(k) * sweep(a, b, k)[0], "primary and deep grouping")
        raw = sum(
            w[i] * w[j] + w[i] * t[j] + w[j] * t[i]
            for i, j in combinations(range(1, 1 << n), 2)
            if not i & j
        )
        check(pair * k == k**n * (k - 1) * raw, "cancellation of support weights")
    print("Primary and deep minimum tests", 163, "exact support identities", 3)


def clip(x):
    return min(F(1), max(F(), x))


def allocation():
    n = 0
    for l in range(2, 12):
        for mark in (0, 1):
            block = [comb(l - mark, j - mark) for j in range(mark, l + 1)]
            for offset in [F(0), F(1, 5), F(65, 7), F(353, 5), F(3501, 8)]:
                prev = F(1 << l) if mark else F()
                used = F()
                for q in block:
                    r = prev + q
                    p = clip((r - offset) / q)
                    upper = clip((2 * r - 2 * offset) / q)
                    lower = max(F(), 2 * p - 1)
                    check(
                        upper + lower == 2 * p and lower <= p <= upper,
                        "two monotone shares",
                    )
                    used += q * p
                    for lo in [F(1, 5), F(1, 2), F(4, 5)]:
                        hi = 1 - lo
                        m = min(p, 1 - p)
                        check(
                            (p - m) * (lo + hi) + 2 * m * hi == lower * lo + upper * hi,
                            "allocation identity",
                        )
                    prev = r
                    n += 1
                check(
                    used
                    == max(0, prev - offset) - max(0, (1 << l if mark else 0) - offset),
                    "telescoping",
                )
    print("Split hinge identities", n)


def terminal():
    tests = 0
    for p, delta, t in product(
        (37, 47, 83, 97, 101, 229, 997, 10009, 1499977),
        (1, 35000, 320000, 499999),
        range(0, 401, 2),
    ):
        k = 10000 // p
        upper = F(p * delta, 10**6) + k + F(k // p, p)
        threshold = -(-upper * (p - 1) * 10**6 // p)
        allowed = max(0, F(t) - F(threshold, 10**6))
        actual = max(0, F(p * t, p - 1) - upper)
        check(allowed <= actual, "terminal price")
        tests += 1
    for step in (8, 16):
        for j in range(51 * step, 53 * step + 1):
            val = F(23, 3859)
            N = integer_bound(val, j, step=step)
            check((N - 1) ** step < val**step * 2**j <= N**step, "root")
            check(integer_bound(val, j, N, step) >= 1, "critical price")
    print("Terminal-power bounds", tests, "both fractional price resolutions")


if __name__ == "__main__":
    partitions()
    allocation()
    terminal()
    print("PASS common colors, normalized divisor pairs, terminal and root bounds")
