"""Independent checks of the suffix interpolation, shared contacts and releases."""

from fractions import Fraction as F
from itertools import product
from random import Random

from baseline import require


def transfer(a, s, b, r, scheme):
    if scheme == 0:
        t = max(0, 1 - 3 * a / 2)
    else:
        t = 1 - a - s
    return (1 - t) * b + t * r


def suffixes():
    # At a fixed external point the first digit has three choices.
    # Each of two suffixes has two independent copies of that experiment.
    # For the matching first digit, at each cell choose absence, a shallow
    # assignment or a deep one. All other cells can be assigned to a row
    # ignoring the trit. Test every subfamily by its four resulting counts.
    values = []
    for a, s, b0, b1 in product(range(13), range(5), range(3), range(3)):
        if a + s + b0 + b1 <= 12 and s + b0 + b1 <= 4:
            values.append((a, s, b0, b1))
    tests = edges = increases = 0
    for scheme, sigma, price in [(0, F(1), F(1, 2)), (1, F(3, 4), F(1, 3))]:
        table = {}
        for item in values:
            a, s, b0, b1 = [F(x, 12) for x in item]
            b = b0 + b1
            x = [transfer(a, s, b, 2 * v, scheme) for v in [b0, b1]]
            require(sum(x) == 2 * b and 0 <= min(x) <= max(x) <= F(1, 3), "mean")
            for v, z in zip([b0, b1], x):
                require(
                    a + s + sigma * z <= 1 and (a or s or v or z == 0),
                    "overwrite and support",
                )
                if scheme:
                    require(z <= b + (1 - a - s) / 3, "absolute bound")
                tests += 1
            table[item] = x
        for item, x in table.items():
            for i, n in enumerate(item):
                if not n:
                    continue
                small = list(item)
                small[i] -= 1
                y = table[tuple(small)]
                for z, v in zip(x, y):
                    change = v - z
                    cap = price / 12 if i == 0 or (scheme and i == 1) else 0
                    require(change <= cap, "one deletion")
                    increases += change > 0
                    edges += 1
    print("Suffix comparisons", tests, "deletions", edges, "positive changes", increases)


def local_price(n, prior):
    u, v = prior
    return u * v + max(0, u + v - n) ** 2 + u * u


def activation():
    rng = Random(150021)
    seen = positive = 0
    for _ in range(150):
        rows = [
            (rng.randint(0, 1), rng.randint(0, 1), rng.randrange(2), rng.randrange(4))
            for _ in range(21)
        ]
        for n in range(1, 7):
            # Two old flags, one of two remaining coordinates and a word.
            # Keep one fixed order on the four lists.
            a = [[0] * 4 for j in range(5)]
            for k in range(5):
                prior = [0, 0]
                for p, q, c, w in rows:
                    if (
                        (k == 0 and (p or q))
                        or (k == 1 and q)
                        or (k == 2 and p)
                        or (k == 3 and p and q)
                    ):
                        continue
                    before = local_price(n, prior)
                    prior[c] += 1
                    a[k][w] += local_price(n, prior) - before
            # Here common probabilities have been factored out.
            for parent in [0, 1, 2]:
                diff = [x - z for x, z in zip(a[4], a[3])]
                residual = [x - y - z for x, y, z in zip(a[4], diff, a[parent])]
                require(min(diff) >= 0 and min(residual) >= 0, "joint omission")
                positive += sum(residual) > 0
                seen += 1
    print("Ordered subtractions", seen, "nonzero", positive)


def reserves():
    count = 0
    # Scale by twelve. The loss variables can depend on the trit.
    # Use independent pointwise checks of the identities behind the
    # two-function lemma's protected split.
    for b in range(13):
        for a in range(b + 1):
            for d in range(14):
                for after, before in product(range(5), repeat=2):
                    g = max(0, after - before)
                    lhs = d * after + max(0, a - d) * g
                    target = (
                        a * after
                        + max(0, min(b, d) - a) * after
                        - max(0, a - d) * before
                    )
                    require(lhs >= target, "loss split")
                    require(
                        max(0, min(b, d) - a) - max(0, a - d) == min(b, d) - a,
                        "net budget",
                    )
                    count += 1
    print("Protected local splits", count)


if __name__ == "__main__":
    suffixes()
    activation()
    reserves()
    print("PASS trit suffixes, joint deletion and simultaneous reserves")
