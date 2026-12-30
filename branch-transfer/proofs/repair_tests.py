"""Exact tests for the two negative correlation parameters of PAIR_REPAIR.md."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb

from pair_repair import (
    SOURCE,
    boundary,
    combination,
    minimum,
    mix,
    read,
    recipe,
    verify,
)
from signed_tree import require


def possible(n, split, x, y):
    if min(x, y) < 0 or max(x, y) * (n - 1) > 1:
        return False
    delta = (4 - 3 * n + n * (n - 1) * (x + 2 * y)) / 2
    if split:
        return delta <= 1 + x - 2 * y and (n > 4 or 2 * x + 9 * y <= 3)
    return delta <= min(1 + x, 1 - x + 2 * y)


def first(n, split, T, l, q):
    x, y = F(l, T), F(q, T)
    if n * (n - 1) * (x + 2 * y) <= 3 * n - 4 or not possible(n, split, x, y):
        return False
    # Both signs of c_i c_j impose the same divisibility condition.
    probs = []
    for e in (1, -1) if split else (1,):
        A = (1 - e * x) / 2
        probs.extend([A, (A - y) / 2, (A + y) / 2])
    return all((T * z).denominator == 1 for z in probs)


def denominators():
    cases = 0
    for n in range(4, 82, 2):
        for split in [False, True] if n % 4 == 2 else [True]:
            T, l, q = minimum(n, split)
            require(first(n, split, T, l, q), "displayed example")
            for t in range(1, T):
                for a, b in product(range(1, t // (n - 1) + 1), repeat=2):
                    require(not first(n, split, t, a, b), ("smaller input", n, t, a, b))
                    cases += 1
            require(possible(n, split, F(1, n), F(1, n)), "signed minimum")
            require(
                not possible(n, split, F(1, n - 1), F(1, n - 1)), "smaller signed input"
            )
    print("Strictly smaller ordinary candidates checked", cases)


def four():
    a = (0, 1, -1, 1, -1, 0)
    b = (2, 4, 2, 4, 2, 4)
    low = 10
    for x in product(range(4), repeat=4):
        v = 6
        for (i, j), r, t in zip(combinations(range(4), 2), a, b):
            d = x[i] ^ x[j]
            v += r * (-1 if d & 1 else 1) + t * (0 if d & 1 else 1 if d == 0 else -1)
        low = min(low, v)
    require(low == 0 and a[-1] == 0, "four-row boundary")
    require(not possible(4, True, F(1, 8), F(5, 16)), "extra four-row cut")
    print("Four-row assignments", 256, "attained minimum", low)


def cells():
    queries = 0
    for n in range(4, 42, 2):
        for split in [False, True] if n % 4 == 2 else [True]:
            # Sample near the small nontrivial corner of the square.
            for i, j in product(range(-2, 16), repeat=2):
                x = F(5 * n - i, 5 * n * (n - 1))
                y = F(5 * n - j, 5 * n * (n - 1))
                require(
                    (mix(n, split, x, y) is not None) == possible(n, split, x, y),
                    "polygon",
                )
                queries += 1
            for x, y, _ in boundary(n, split):
                require(possible(n, split, x, y), "admissible vertex")
            # A direct combinatorial mean for the first extremal construction.
            for d in range(1, n // 2 + 1):
                if (n - 2 * d) % 4 != 2:
                    continue
                J = K = F()
                for r in range(d + 1):
                    w = F(comb(d, r) * comb(n - d, n // 2 - r), comb(n, n // 2))
                    J += w * (r % 2 + (d - r) % 2)
                    K += w * (r * r + (d - r) ** 2)
                D = d - F(n - 2, n * (n - 1)) * d * (d - 1)
                require(F(2 * d, n) <= J <= D <= K, "full endpoint mixture")
    print("Barycentric tests", queries)


def direct(cat, n, b, c, edge, level, corner):
    # Verify each individual pair by explicitly drawing two positions
    # without replacement from the recipe, independently of the 17-vector
    # calculation. This check uses small groups without a growing part.
    plan = recipe(cat, b, c, edge, level, corner)
    require(
        plan["matched_fours"] == 0 and not any(plan["extra_uniform_fours"]),
        "small groups",
    )
    first, second = plan["marked"]
    h = tuple(plan["plus"])
    m = tuple(plan["minus"])
    cls = {first: 0, second: 1, **{k: 2 for k in h}, **{k: 3 for k in m}}
    get = lambda v: tuple(int(i == v) for i in range(4))
    matrix = {pair: [F(), F()] for pair in combinations(range(n), 2)}
    for v, A, B, w in plan["states"]:
        cnt = (get(0), get(v), A, B)
        for (i, j), obs in matrix.items():
            l, r = cls[i], cls[j]
            denom = sum(cnt[l]) * (sum(cnt[r]) - (l == r))
            u = z = 0
            for a, d in product(range(4), repeat=2):
                count = cnt[l][a] * (cnt[r][d] - (l == r and a == d))
                dist = (a ^ (2 if c[i] < 0 else 0)) ^ (d ^ (2 if c[j] < 0 else 0))
                u += count * (-1 if dist & 1 else 1)
                z += count * (0 if dist & 1 else -1 if dist & 2 else 1)
            obs[0] += F(w) * u / denom
            obs[1] += F(w) * z / denom
    x, y = F(plan["lambda_value"]), F(plan["mu_value"])
    step = F(plan["correction"])
    for (i, j), obs in matrix.items():
        a = int({i, j} == set(edge))
        expect = [
            b[i] * b[j] * (-x + a * step * (level == 1)),
            c[i] * c[j] * (-y + a * step * (level == 2)),
        ]
        require(obs == expect, ("direct pair", edge, i, j, obs, expect))


def examples(cat):
    jobs = 0
    for n in (4, 6, 8):
        for d in range(n // 2 + 1):
            if (n - 2 * d) % 4 != 2:
                continue
            b = [1] * (n - d) + [-1] * d
            c = [1 if i % 3 == 0 else -1 for i in range(n)]
            for edge in combinations(range(n), 2):
                for level in (1, 2):
                    for j in [1, 2] if d else [1, 2, 3]:
                        direct(cat, n, b, c, edge, level, j)
                        jobs += 1
    for n, d in [(44, 11), (46, 12), (106, 0), (100004, 5)]:
        b = [1] * (n - d) + [-1] * d
        c = [1] * n
        T, l, q = minimum(n, bool(d))
        for level in (1, 2):
            v = combination(cat, b, c, [0, n - 1], level, F(l, T), F(q, T))
            require(v["repairable"] and not v["realizable"], "large sample")
            require(sum(F(w) for w, _ in v["mixture"]) == 1, "normalization")
    print("Individual deletion laws for 4, 6 and 8 rows", jobs)


if __name__ == "__main__":
    full = read(SOURCE)
    verify(full)
    four()
    denominators()
    cells()
    examples(full)
    print(
        "PASS repair polygon, ordinary and signed denominators and explicit deletions"
    )
