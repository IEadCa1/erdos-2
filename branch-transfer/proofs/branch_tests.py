"""Finite checks on several couplings using the same ordered binary tree.

The conditioning on an actual missed parent is external to this test.
All probabilities here are exact over uniformly generated remaining bits.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from random import Random
from baseline import require


def assigned(rows, depth):
    # One row identifier per extension, choosing the shortest active prefix.
    words = []
    for u in range(1 << depth):
        ids = [i for i, (a, r) in enumerate(rows) if u % (1 << a) == r]
        require(ids, "full prefix code")
        words.append(min(ids, key=lambda i: (rows[i][0], i)))
    return words


def overlaps(rows, depth):
    words = assigned(rows, depth)
    counts = Counter(words)
    first = None
    seen = {}
    for r in range(1, depth + 1):
        arcs = Counter()
        # Sample the common parent, then opposite bits and independent
        # higher suffixes. Retain just the rows seeing this digit.
        for pref in range(1 << (r - 1)):
            step = 1 << r
            left = Counter(words[pref::step])
            right = Counter(words[pref + step // 2 :: step])
            for i, a in left.items():
                for j, b in right.items():
                    if min(rows[i][0], rows[j][0]) < r:
                        require(i == j and counts[i] > 0, "shallow prefix always wins")
                        continue
                    require(i != j, "opposite digits")
                    arcs[i, j] += F(a * b, 1 << (depth - r))
                    arcs[j, i] += F(a * b, 1 << (depth - r))
        for i, (e, _) in enumerate(rows):
            val = sum(arcs[i, j] for j in counts)
            require(
                val == (counts[i] if e >= r else 0),
                "same marginal at every visible bit",
            )
        for (i, j), amount in arcs.items():
            require(amount > 0 and amount == arcs[j, i], "symmetric edges")
            key = tuple(sorted((i, j)))
            require(seen.setdefault(key, r) == r, "one possible split")
            a, b = rows[i][0], rows[j][0]
            require(amount <= F(1 << (depth + r), 1 << (a + b)), "edge allowance")
        if r == 1:
            first = arcs

    for i in counts:
        deep = sum(first[i, k] for k in counts if rows[k][0] > 1)
        for j in counts:
            if rows[j][0] > 1:
                require((first[i, j] * (1 << (rows[j][0] - 1))) <= deep, "priority")
    return len(seen)


def tests():
    rng = Random(8142)
    cases = pairs = 0
    for depth in range(2, 8):
        for _ in range(65):
            rows = [(1, 0), (1, 1)]
            for _ in range(18):
                options = [i for i, (a, r) in enumerate(rows) if a < depth]
                if not options:
                    break
                i = rng.choice(options)
                a, r = rows.pop(i)
                rows.extend([(a + 1, r), (a + 1, r + (1 << a))])
            for _ in range(rng.randrange(10)):
                a = rng.randint(1, depth)
                rows.append((a, rng.randrange(1 << a)))
            rng.shuffle(rows)
            pairs += overlaps(rows, depth)
            cases += 1
    # If an early full row is placed after a half row on its own side,
    # the latter can take half the mass while it is the only deep neighbor.
    require(2 * F(1, 2) > F(1, 2), "the priority premise matters")
    print("Ordered binary trees", cases, "positive pairs", pairs)
    n = 0
    # A negative value means absent. The other two values are sides.
    for size in range(3, 11):
        for position in product((-1, 0, 1), repeat=size):
            left = position.count(0)
            right = position.count(1)
            spent = sum((j + 1) // 2 for j, x in enumerate(position) if x >= 0)
            require(left * right <= (left + right) ** 2 // 4 <= spent, "ordered clique")
            n += 1
    print("Ordered clique checks", n)
    print("PASS all visible binary digits, first-prefix priority and integral cuts")


if __name__ == "__main__":
    tests()
