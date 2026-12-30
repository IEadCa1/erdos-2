"""Small independent calculations for the active three-level comparison."""

from fractions import Fraction as F
from itertools import product
from random import Random

from active_count import POWER, ceil_root
from baseline import require
from three_active import PRICE, lower


def levels(law):
    # Prefix words are numbered by their low digits, not in lexical order.
    words = list(law)
    out = []
    while len(words) > 1:
        n = len(words) // 2
        out.append([x - y for x, y in zip(words, words[n:])])
        words = [x + y for x, y in zip(words, words[n:])]
    return words[0], out[::-1]


def dot(v, w):
    return sum(x * y for x, y in zip(v, w))


def contacts():
    count = 0
    for size in [2, 4, 8]:
        # Twice each mass is integral, total mass at most one.
        choices = []
        for a in range(-1, size):
            for b in range(a, size):
                law = tuple(int(i == a) + int(i == b) for i in range(size))
                choices.append((law, *levels(law)))
        for (law, x, u), (other, y, v) in product(choices, repeat=2):
            require(all(dot(z, z) <= 2 * x for z in u), "diagonal")
            energy = sum(dot(t, s) << r for r, (t, s) in enumerate(zip(u, v)))
            require(size * dot(law, other) == x * y + energy, "weighted contacts")
            require(
                x * y >= 2 * (x + y - 2) and x * y >= 2 * y - 2 * (2 - x),
                "charge with missing mass",
            )
            count += 1
    return count


def weights():
    # Extend a finite nondecreasing list by its last value.
    # Compute the two expressions without any root table.
    count = 0
    K = F(11, 12)
    for changes in product(range(2), repeat=6):
        levels0 = [1]
        for a in changes:
            levels0.append(levels0[-1] + a)
        for rates in product((F(-1, 6), F(1, 5)), repeat=5):
            left = (K - rates[0]) * levels0[0]
            right = F()
            for j, v in enumerate(levels0):
                a = rates[min(j, 4)]
                b = rates[min(j + 1, 4)]
                if j:
                    left += (K - a) * (v - levels0[j - 1]) / (1 << j)
                right += (K - 2 * a + b) * v / (2 << j)
            right += (K - rates[4]) * levels0[-1] / (1 << len(levels0))
            # With the last index j, the mass beyond it is 1/2^(j+1).
            require(left == right, "history identity")
            count += 1
    return count


def bounds():
    r = Random(312)
    step = F(1, 10**16)
    for _ in range(400):
        # Set P at a rational value of g above the lower endpoint.
        b, e = (F(r.randint(1, 999), 10**5) for _ in range(2))
        g = F(r.randint(1, 1000), 9999) - b
        p = g + F(11, 8) * (g + b + e) ** 2
        x = lower(p, e, b)
        require(PRICE == F(11, 8) and x < g <= x + step, "quadratic")
        n = r.randint(1, 2 * 10**13)
        for d in [-1, 0, 1]:
            y = F(n**2 * 10 + d, 10) / (1 << POWER)
            require(ceil_root((1 << POWER) * y) == n + (d > 0), "count endpoint")
    return 400


if __name__ == "__main__":
    print("Independent subprobability pairs", contacts())
    print("History identities with mixed signs", weights())
    print("Rational root and integer boundary tests", bounds())
    print("PASS actual occupancy arithmetic")
