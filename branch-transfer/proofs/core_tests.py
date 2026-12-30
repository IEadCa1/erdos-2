"""Small exact checks for upward closure of a split under completion."""

from itertools import product
from fractions import Fraction as F

from baseline import require
from core_cuts import properties, discount


def height(items, step):
    h = {}
    for i in sorted(items):
        h[i] = 1 + max(
            (h[k] for k in h if (2 * k == i if step else i % k == 0)), default=0
        )
    return max(h.values(), default=0)


def check_shape():
    count = 0
    for odd in range(1, 260, 2):
        for extra in range(6):
            n = odd << extra
            for small in (1, 2, 4, 6, 13, 24, 37, 65):
                t = [i for i in range(small, n + 1) if n % i == 0]
                if len(t) < 2:
                    continue
                core = [i for i in t if any(j < i and i % j == 0 for j in t)]
                expect = len(core), height(core, False), height(core, True)
                got = properties(len(t), odd, 1 + extra, 47, 1, 94 * small)
                require(got == expect, "greedy height and recurrence")
                count += 1
    return count


def check_word(rows, j):
    k = 1 << j
    pred = {i: [d for d in rows if d < i and i % d == 0] for i in rows}
    events = {i: [*q, i] for i, q in pred.items() if q}
    tested = 0
    for data in product(range(-1, k), repeat=len(rows)):
        original = dict(zip(rows, data))
        free = [i for i in rows if not pred[i] and original[i] < 0]
        bad = {i: 0 for i in events}
        for word in product(range(k), repeat=len(free)):
            colors = dict(original)
            colors.update(zip(free, word))
            for a, items in events.items():
                if original[a] < 0:
                    colors[a] = (colors[items[0]] + 1) % k
                split = len({colors[b] for b in items}) > 1
                bad[a] += int(split)
                if not split:
                    require(
                        all(original[b] == colors[a] for b in items if pred[b]),
                        "missing or incompatible core",
                    )
        for a, items in events.items():
            n = len(items)
            r = sum(original[b] == original[a] >= 0 for b in pred[a])
            probability = F(bad[a], k ** len(free))
            lower = 1 - F(1, k ** (n - 1 - r))
            chord = (1 - F(1, k ** (n - 1))) * (1 - F(r, n - 1))
            require(probability >= lower >= chord, "two point bound")
        tested += 1
    return tested


if __name__ == "__main__":
    n = check_shape()
    t = check_word([2, 3, 4, 6, 8, 12, 24], 1) + check_word([2, 3, 4, 6, 12], 2)
    for w, n0, j in product((1, 2, 3, 10, 100, 10**18), range(2, 55), range(1, 6)):
        exact = (1 - F(1, 1 << (j * (n0 - 1)))) * w
        require(discount(w, n0, j) == int(exact), "downward weight")
    print("Event shapes", n, "partial lists", t)
    print("PASS core completion, chord and divisibility heights")
