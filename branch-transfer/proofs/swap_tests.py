"""Check the geometric coupling by explicit insertion at small common roots."""

from fractions import Fraction as F
from itertools import combinations, product
from random import Random

from baseline import require


def variation(x):
    return sum(abs(a) for a in x)


def transfer(p, q, j, common, first, second, root):
    """Use a finite lower sum and the actual two weighted measures."""
    a = F(p - 1, q - 1) * F(p, q) ** (j - 1)
    h = a / (p - 1) - F(1, q - 1)
    total = 0
    for depth, v in enumerate(common, 1):
        w = a / (p**depth) if depth < j else F(1, q**depth)
        total += w * sum(v)
        u = min(a * F(p, (p - 1) * p**depth), F(q, (q - 1) * q**depth))
        t = min(a * F(1, (p - 1) * p**depth), F(1, (q - 1) * q**depth))
        require(w == u - t, "geometric tails")
    result = []
    for retain in [False, True]:
        r = h if retain else F()
        bound = a * sum(first) + sum(second) - 2 * total - abs(r) * sum(root)
        signed = [a * x - y - r * z for x, y, z in zip(first, second, root)]
        mass = variation(signed)
        price = a * sum(first) + sum(second) - abs(r) * sum(root)
        require(0 <= mass <= bound <= price, "comparison of siblings")
        result.append((mass, bound))
        for width in (2, 4, 8):
            folded = [sum(signed[i::width]) for i in range(width)]
            t0 = width // 2
            signed_bit = [folded[b] - folded[b + t0] for b in range(t0)]
            require(variation(signed_bit) <= mass, "same row at each digit")
    return result


def example():
    p, q = 3, 5
    # Pair of infinite series with a free first insertion.
    f = [F(0)] * 8
    g = f.copy()
    f[1] = F(1, p - 1)
    g[1] = F(1, q - 1)
    f[0] = F(1, (p - 1) ** 2)
    g[2] = F(1, (q - 1) ** 2)
    dist = variation([x / 2 - y for x, y in zip(f, g)])
    full = sum(f) / 2 + sum(g)
    require(full == F(11, 16) and dist == F(3, 16), "mod-four gap")
    print("Free parent", full, "common last insertion", dist)


def geometries():
    """With unrestricted powers, retain a constant continuation beyond R.

    Each extra private column stops at a bounded power. Its activating root
    may be arbitrarily deep. All inserted vectors have genuine low words.
    """
    rng = Random(51943)
    tests = strict = 0
    for p, q in combinations([3, 5, 7, 11, 13], 2):
        for _ in range(48):
            R = 5
            native = []
            lower = [rng.randint(0, 4), rng.randint(0, 4)]
            z = rng.randint(1, 5)
            t = rng.randint(1, 7)
            for r in range(R + 1):
                # Middle row is an eligibility threshold on the cofactor.
                for _ in range(rng.randint(1, 4)):
                    native.append(
                        (r, rng.randint(1, 200), rng.randint(0, 1), rng.randrange(8))
                    )

            def table(
                base,
                depth,
                z=z,
                t=t,
                native=native,
                lower=lower,
            ):
                def value(x, y):
                    return max(0, x - z) ** 2 + max(0, x + y - t) ** 2 + x * y

                x, y = lower
                # Lower binary depths are put in before the current word.
                x += min(depth, 2)
                y += depth
                tot = [0] * 8
                keep = [0] * 8
                for private in [True, False]:
                    for d, threshold, direction, label in native:
                        if d > depth or (d > 0) != private or 74 * base**d < threshold:
                            continue
                        a = value(x, y)
                        x += direction
                        y += 1 - direction
                        increase = value(x, y) - a
                        tot[label] += increase
                        if not d:
                            keep[label] += increase
                return tot, keep

            def law(s, R=R, table=table):
                return [
                    sum(F(u, s**i) for i, u in enumerate(row, 1))
                    + F(row[-1], (s - 1) * s**R)
                    for row in zip(*(table(s, e)[0] for e in range(1, R + 1)))
                ]

            root = table(p, 0)[0]
            common = [table(p, j)[1] for j in range(1, R + 1)]
            prev = root
            for j, c in enumerate(common, 1):
                other = table(q, j)[1]
                require(all(x <= y <= b for x, y, b in zip(prev, c, other)), "order")
                prev = c
            u, v = law(p), law(q)
            for j in range(1, 6):
                ans = transfer(p, q, j, common, u, v, root)
                tests += 1
                strict += ans[1][1] < ans[0][1]
    require(strict, "parent correction")
    print("Child comparisons", tests, "strict parent refunds", strict)


def chain():
    # Three consecutive flag primes, two levels of common prices, two labels.
    primes = [3, 5, 7]
    count = 0
    for pattern in product([0, 1], repeat=6):
        total = []
        for j in range(3):
            total.append(
                [
                    sum(
                        F(1, primes[j] ** (r + 1))
                        for r in range(2)
                        for i in range(j + 1)
                        if pattern[3 * r + i] == z
                    )
                    for z in range(2)
                ]
            )
        for signs in product([-1, 1], repeat=3):
            signed = [sum(z * law[i] for law, z in zip(total, signs)) for i in range(2)]
            full = sum(map(sum, total))
            saving = 0
            for r in [1, 2]:
                tail = [F(z, p**r) for z, p in zip(signs, primes)]
                costs = [variation(tail[i:]) - abs(sum(tail[i:])) for i in range(4)]
                require(costs == sorted(costs, reverse=True), "suffix price")
                saving += sum(costs)
            require(variation(signed) <= full - saving, "three children")
            count += 1
    print("Chains sharing common columns", count)


if __name__ == "__main__":
    example()
    geometries()
    chain()
    print("PASS priority and common columns")
