"""Pack incompatible binary cylinders among the original even rows.

See OLD_PACKETS.md. Exact integers for all edges, exact fractions for
the missing-row calculation. The greedy order need not be optimal.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product

from baseline import S, fmt, require, sub
from initial import STANDARD

FLOOR = F(865, 1000)
RATES = (F(805, 1000), F(810, 1000), F(835, 1000), FLOOR)
FEE = F(33, 500)


def allowed(depths):
    """A prefix obstruction. Agreement through the shorter depth is a hit."""
    t = max(depths[:-1])
    return sum(1 << (t - min(t, d)) for d in depths) > 1 << t


def certificate(detail=True):
    block = STANDARD
    n = block.size
    require(n == 1024 and block.last == 31, "counting profile")
    W = block.law(10001)[0][::2][::-1]
    odd, *rows = block.masses(10001, 3)
    weights = [x for row in rows for x in row]
    q = [int(x * w * S) for x, w in zip(weights, W * 4)]
    cost = [int(RATES[j // n] * v * S) for j, v in enumerate(weights)]
    room = [int((FLOOR - RATES[j // n]) * x) for j, x in enumerate(q)]
    U = sum(odd)
    exposed = sum(
        (2 << r) * sum(x * w for x, w in zip(row, W)) for r, row in enumerate(rows[:3])
    )
    require(
        min(RATES) * min(W) / (1 + U) >= FEE + FLOOR * exposed,
        "absent targets pay both prices",
    )
    if detail:
        print(
            "Earlier density upper",
            fmt(exposed),
            "old ratio denominator upper",
            fmt(1 + U),
        )

    # Earlier and later vertices in the same group do not receive an
    # internal edge. The group order is depth first and then mask.
    capacity = {}
    for i in range(3 * n):
        if not q[i]:
            continue
        for s in sub((n - 1) ^ (i % n)):
            for j in range((i // n) * n + s, 4 * n, n):
                if i < j and q[j]:
                    v = (q[i] * cost[j] << (i // n + 1)) // S
                    if v:
                        capacity[i, j] = v

    # Supply the largest eligible groups first at each lower depth,
    # then choose a deeper vertex as the last member of the packet.
    rank = {}
    for j in range(4):
        order = sorted(
            (i for i in range(j * n, (j + 1) * n) if q[i]), key=lambda i: -q[i]
        )
        rank.update((v, i) for i, v in enumerate(order))

    @lru_cache(None)
    def choices(layer, mask):
        return sorted(
            (h for s in sub(mask) if (h := s + layer * n) in rank), key=rank.__getitem__
        )

    used = [0] * (4 * n)
    count = [0] * 3
    profit = [0] * 3

    def assign(d, pair, prior, mask):
        i, j = pair
        r = len(prior)
        if r < d:
            for u in choices(r, mask):
                if not capacity[pair] or used[i] >= room[i] or used[j] >= room[j]:
                    return
                if (
                    room[u] <= used[u]
                    or not capacity.get((u, i), 0)
                    or not capacity.get((u, j), 0)
                    or any(not capacity.get((v, u), 0) for v in prior)
                ):
                    continue
                assign(d, pair, prior + (u,), mask ^ (u % n))
            return
        vertices = prior + pair
        pairs = list(combinations(vertices, 2))
        if any(used[u] >= room[u] for u in vertices) or not min(
            capacity[e] for e in pairs
        ):
            return
        for layer in range(3, d, -1):
            for v in choices(layer, mask):
                edges = pairs + [(u, v) for u in vertices]
                h = min(capacity.get(e, 0) for e in edges)
                if not h:
                    continue
                h = min(h, min(room[u] - used[u] for u in vertices))
                if h:
                    nodes = vertices + (v,)
                    require(
                        h > 0
                        and tuple(sorted(set(nodes))) == nodes
                        and len(edges) == len(nodes) * (len(nodes) - 1) // 2
                        and allowed([u // n + 1 for u in nodes]),
                        "packet coverage",
                    )
                    for e in edges:
                        capacity[e] -= h
                    for u in vertices:
                        used[u] += h
                    count[d] += 1
                    profit[d] += h
                if not min(capacity[e] for e in pairs) or any(
                    used[u] >= room[u] for u in vertices
                ):
                    return

    for r in range(3):
        initial = sorted(
            (p for p in capacity if p[0] // n == p[1] // n == r),
            key=lambda p: -capacity[p],
        )
        for i, j in initial:
            assign(r, (i, j), (), (n - 1) ^ ((i | j) % n))
    require(
        min(capacity.values()) >= 0 and all(0 <= x <= y for x, y in zip(used, room)),
        "all budgets",
    )
    require(
        sum(used) == sum((j + 2) * v for j, v in enumerate(profit)), "vacancy count"
    )
    rate = [FLOOR - (F(x, y) if y else 0) for x, y in zip(used, q)]
    require(
        all(RATES[i // n] <= v <= FLOOR for i, v in enumerate(rate)), "loss reserve"
    )
    earned = F(sum(profit), S)
    # These old-row credits are used only when all original moduli
    # contribute to the reciprocal sum on the other side.
    off = block.zeta(
        [
            sum(row[i] * rate[r * n + i] for r, row in enumerate(rows)) * w
            for i, w in enumerate(W)
        ]
    )[::-1]
    price = sum(weights) * FEE + sum(
        min(FEE, (off[0] - v) / (1 + U)) * x for x, v in zip(odd, off)
    )
    if detail:
        print("Packed triples, quadruples and quintuples", count)
        print("Amounts over 2^60", profit)
        print("Binary payment lower", fmt(earned, False))
        print("Old reciprocal credit lower", fmt(price, False))
    return earned, price


def tests():
    cases = 0
    for depths in ((1, 1, 2), (1, 2, 2, 3), (1, 2, 3, 3, 4)):
        require(allowed(depths), "enough leaves")
        # The deepest entry is only read up to the preceding maximum.
        for labels in product(*(range(1 << min(j, depths[-2])) for j in depths)):
            hits = [
                (i, j)
                for i, j in combinations(range(len(depths)), 2)
                if (labels[i] - labels[j]) % (1 << depths[i]) == 0
            ]
            require(hits, "two overlapping cylinders")
            # If the only missing status is at the last vertex, a
            # payment into that vertex continues to be permitted.
            require(any(i < len(labels) - 1 for i, j in hits), "earlier witness")
            cases += 1
    require(not allowed((1, 2, 3, 3)), "a partition can fit exactly")
    print("Binary packet assignments", cases)


if __name__ == "__main__":
    tests()
    earned, price = certificate()
    require(earned > F(342, 10**6) and price > F(12418, 10**6), "old contributions")
    print("PASS disjoint old supports and mixed binary depths")
