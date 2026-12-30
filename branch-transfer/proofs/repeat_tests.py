"""Small exact controls for marked counts, powers, and short exclusions."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from random import Random

from baseline import S, c, schedule, require
from density import transitions
from short_history import small_states


def short_cases():
    rows = list(schedule(c))[:9]
    checked = outcomes = 0
    for n, (q, a, b) in enumerate(rows):
        earlier = rows[:n]
        law = [transitions(*row) for row in earlier]
        masses = [Counter() for _ in range(3)]
        for path in product((0, 1, 2), repeat=n):
            v = prod((w[t] for w, t in zip(law, path)), start=F(1))
            ranks = sorted(
                [10000 // (q * p) for (p, _, _), t in zip(earlier, path) if t] + [0, 0],
                reverse=True,
            )
            idx = path.count(1), path.count(2), *ranks[:2]
            masses[0][idx] += v
            for p, k in zip((p for p, _, _ in earlier), path):
                if k:
                    masses[k][idx] += v / (p - 1)
            outcomes += 1
        close = small_states(earlier, q)
        require(set(close) == set(masses[0]), "history classes")
        for key, values in close.items():
            for x, w in zip(values, masses):
                require(0 <= S * w[key] - x < 10000, "lower history moments")
                checked += 1
    print("Marked outcomes", outcomes, "probability and moment checks", checked)


def charges():
    rng = Random(8519)
    cases = positive = 0
    for l in range(1, 10):
        for _ in range(100):
            floor = F(rng.randrange(0, 10000), 100)
            t = rng.randint(1, 12)
            # All old subsets have the same per-subset fraction before
            # thinning. The presence choices are shared across stages.
            total = F()
            bound = F()
            for j in range(2, l + 2):

                def amount(n):
                    m = sum(comb(n, i) for i in range(j))
                    return max(0, t * (m + comb(n, j)) - floor) - max(0, t * m - floor)

                old = F(amount(l))
                new = F(amount(l + 1))
                now = new * F(j, l + 1)
                remain = new - now - old
                require(min(now, remain) >= 0, "two types of change")
                cap = F(rng.randint(1, 64), 64)
                special = cap * F(rng.randint(0, 64), 64)
                bound += cap * (new - old) - (cap - special) * new * j / (l + 1)
                for A in combinations(range(l + 1), j):
                    price = special if l in A else cap
                    if rng.randrange(4) == 0:
                        continue
                    before = 0 if l in A else old / comb(l, j)
                    total += price * (new / comb(l + 1, j) - before)
            require(
                type(total) is F and 0 <= total <= bound <= t * (1 << l),
                "marked subset total",
            )
            cases += 1
            positive += int(total > 0)
    require(positive > 100, "nonzero histories")
    print("Marked subset checks", cases, "positive", positive)


def offers():
    rng = Random(5084)
    cases = extra = 0
    for l in range(1, 8):
        for high in range(l + 1):
            for repeat in range(l):
                label = int(repeat < high)
                group = high if label else l - high
                amount = Counter()
                used = Counter()
                rates = {
                    (i, j): F(rng.randint(0, 100), 100)
                    for i in range(l + 1)
                    for j in range(l + 1)
                }
                for digits in product((0, 1), repeat=l):
                    j = sum(digits[:high])
                    i = sum(digits[high:])
                    amount[i, j] += rates[i, j]
                    if digits[repeat]:
                        used[i, j] += rates[i, j]
                expected = sum(
                    p * (j if label else i) / group for (i, j), p in amount.items()
                )
                require(expected == sum(used.values()), "squared marked hit")
                a = sum(amount.values())
                G = 1 << (l - 1)
                require(0 <= expected <= G, "payment on the extra copies")
                for copies in range(1, 6):
                    for room in (-G * 2, F(-G, 2), F(0), F(1, 3), a / 2, 3 * G):
                        for more in (0, F(1, 2)):
                            old = min(a + more, max(0, room))
                            cost = expected * copies
                            if room > 0:
                                reserve = min(max(0, a - room), G - expected)
                                old += cost
                            else:
                                reserve = min(a + expected, max(0, room + G))
                            full = min(a + more + cost, max(0, room + G * copies))
                            require(
                                0 <= reserve and old + reserve <= full,
                                "one-axis recovery",
                            )
                            cases += 1
                            extra += int(reserve > 0)
    require(extra > 1000, "strict room")
    print("Hinge tests", cases, "positive corrections", extra)


def order():
    rng = Random(2243)
    tests = 0
    rates = list(schedule(c))[:40]
    for _ in range(85):
        q = rng.choice((59, 73, 101, 127, 167))
        earlier = [p for p, a, b in rates if p < q]
        l = rng.randrange(1, min(5, len(earlier)) + 1)
        high = rng.randrange(l + 1)
        costs = [(0, 0)]
        for d in range(1, 8):
            x = rng.randrange(0, 7)
            y = rng.randrange(x, 9)
            costs.append((costs[-1][0] + x, costs[-1][1] + y))

        def pay(ps, marked):
            return sum(
                costs[10000 // (p * q)][int(i in marked)] for i, p in enumerate(ps)
            )

        largest = pay(earlier[:l], set(range(high)))
        smallest = pay(earlier[-l:][::-1], set(range(high)))
        for _ in range(100):
            primes = rng.sample(earlier, l)
            v = pay(primes, set(rng.sample(range(l), high)))
            require(smallest <= v <= largest, "ordered exclusion interval")
            tests += 1
    print("Sorted bound comparisons", tests)


if __name__ == "__main__":
    short_cases()
    charges()
    offers()
    order()
    print("PASS repeated powers and marked subset arithmetic")
