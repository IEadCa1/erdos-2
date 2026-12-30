"""A common vertex for each full modulus in a collection of priced sets.

The kernel is independent of the arithmetic producing the nonnegative
integer prices. An attaining split and equal feasible flow are checked.
"""

from collections import defaultdict, deque
from itertools import product
from random import Random


def check(b, text):
    if not b:
        raise ArithmeticError(text)


def loss(events, side):
    return sum(w for ids, w in events if len({side[i] for i in ids}) >= 2)


def optimize(events, left, right):
    """Minimum price of a split with two pinned classes. Return a split."""
    grouped = defaultdict(int)
    for ids, w in events:
        key = tuple(sorted(set(ids)))
        check(type(w) is int and w >= 0, "integer weights")
        if len(key) >= 2 and w:
            grouped[key] += w
    events = list(grouped.items())
    total = sum(grouped.values())
    inf = total + 1
    rows = sorted({i for ids, w in events for i in ids} | set(left) | set(right))
    check(not set(left) & set(right), "inconsistent pins")
    index = {r: j + 2 for j, r in enumerate(rows)}
    cap = defaultdict(int)
    for i in left:
        cap[0, index[i]] += inf
    for i in right:
        cap[index[i], 1] += inf
    for j, (ids, w) in enumerate(events):
        l = 2 + len(rows) + 2 * j
        r = l + 1
        cap[l, r] += w
        for i in ids:
            cap[index[i], l] += inf
            cap[r, index[i]] += inf
    adj = defaultdict(set)
    for a, b in cap:
        adj[a].add(b)
        adj[b].add(a)
    flow = defaultdict(int)
    value = 0
    while True:
        seen = {0: None}
        Q = deque([0])
        while Q and 1 not in seen:
            a = Q.popleft()
            for b in adj[a]:
                if b not in seen and flow[a, b] < cap.get((a, b), 0):
                    seen[b] = a
                    Q.append(b)
        if 1 not in seen:
            break
        trail = []
        b = 1
        while b:
            a = seen[b]
            trail.append((a, b))
            b = a
        step = min(cap.get((a, b), 0) - flow[a, b] for a, b in trail)
        check(step > 0, "positive augmentation")
        for a, b in trail:
            flow[a, b] += step
            flow[b, a] -= step
        value += step
    # Recheck the two witnesses. No conclusion depends on optimality
    # of the augmenting paths chosen above.
    for a, edges in adj.items():
        net = 0
        for b in edges:
            check(
                flow[a, b] == -flow[b, a] and flow[a, b] <= cap.get((a, b), 0),
                "capacity",
            )
            net += flow[a, b]
        check(net == (value if a == 0 else -value if a == 1 else 0), "conservation")
    assigned = {i: int(index[i] not in seen) for i in rows}
    check(
        all(assigned[i] == 0 for i in left) and all(assigned[i] == 1 for i in right),
        "pins",
    )
    check(value == loss(events, assigned), "flow and explicit assignment")
    return value, assigned


def tests():
    rng = Random(47053)
    count = strict = 0
    for n in range(3, 10):
        for case in range(16):
            events = [
                (
                    tuple(i for i in range(n) if rng.randrange(4) == 0),
                    rng.randrange(1, 20),
                )
                for j in range(24)
            ]
            value, _chosen = optimize(events, [0], [1])
            best = min(
                loss(events, (0, 1) + word) for word in product(range(2), repeat=n - 2)
            )
            independent = sum(w for ids, w in events if 0 in ids and 1 in ids)
            check(best == value >= independent, "exhaustive split")
            strict += int(value > independent)
            count += 1 << (n - 2)
    check(strict > 0, "positive shared gain")
    print("Pinned binary assignments", count, "strict improvements", strict)
    print("PASS common-row cuts with equal flow and split certificates")


if __name__ == "__main__":
    tests()
