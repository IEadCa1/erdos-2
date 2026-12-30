"""Check the shape savings directly on small arrays and short histories."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from math import comb, prod
from random import Random

from baseline import require


def max_edges(left, right, s, k):
    if left < s or right < k:
        return left * right

    # Try every possible total. The main verifier uses a binary search.
    def valid(m):
        d, j = divmod(m, left)
        return left * comb(d, k) + j * comb(d, k - 1) <= (s - 1) * comb(right, k)

    return max(m for m in range(1 + left * right) if valid(m))


def graphs():
    count = strict = 0
    for t, b in ((3, 3), (3, 4), (4, 3)):
        best = {}
        for s, k in product(range(1, t + 1), range(1, b + 1)):
            best[s, k] = min(max_edges(t, b, s, k), max_edges(b, t, k, s))
        for bits in range(1 << (t * b)):
            rows = [(bits >> j * b) & ((1 << b) - 1) for j in range(t)]
            used = sum(x.bit_count() for x in rows)
            for s in range(1, t + 1):
                hi = 0
                for selected in combinations(rows, s):
                    mask = (1 << b) - 1
                    for x in selected:
                        mask &= x
                    hi = max(hi, mask.bit_count())
                for k in range(hi + 1, b + 1):
                    require(used <= best[s, k], "complete graph restriction")
                    count += 1
                    strict += best[s, k] < t * b - 1
    print(
        "Exhaustive missing rectangle comparisons",
        count,
        "at least two missing",
        strict,
    )


def extend(path, width):
    # Route the outer chain first, then shrink the remaining rectangle.
    i = 0
    while i < len(path) and i < width:
        yield [path[j] + (i,) for j in range(len(path) - i)] + [
            path[-1 - i] + (j,) for j in range(i + 1, width)
        ]
        i += 1


def chains():
    seen = paths = 0
    for dim in range(1, 5):
        for shape in product(range(1, 6), repeat=dim):
            data = [[()]]
            for k in shape:
                data = [new for path in data for new in extend(path, k)]
            expected = prod(shape)
            flat = [v for path in data for v in path]
            require(len(flat) == len(set(flat)) == expected, "chain partition")
            rank = Counter(map(sum, flat))
            start = Counter()
            degree = sum(shape) - len(shape)
            for path in data:
                require(sum(path[0]) + sum(path[-1]) == degree, "symmetric chain")
                for a, b in pairwise(path):
                    require(
                        sum(b) == sum(a) + 1 and all(x <= y for x, y in zip(a, b)),
                        "prime step",
                    )
                start[sum(path[0])] += 1
                paths += 1
            require(
                all(start[i] == rank[i] - rank[i - 1] for i in range(degree // 2 + 1)),
                "rank formula",
            )
            seen += 1
    print("Symmetric chain products", seen, "chains", paths)


def cubes():
    checked = 0
    for n in range(2, 6):
        # Complement whole coordinates to arrange the first row as zero.
        universe = range(1, 1 << (n - 1))
        best = 1
        for size in range(2, 6):
            if any(
                all((a & b) and (a & ~b) and (b & ~a) for a, b in combinations(v, 2))
                for v in combinations(universe, size)
            ):
                best = size
        require(
            best == (1 if n <= 3 else 3 if n == 4 else 4), "two-column covering maximum"
        )
        checked += 1
    seen = 0
    for n, r, threshold in ((3, 1, 4), (3, 2, 2), (4, 2, 5), (4, 3, 2)):
        faces = [
            {u for u in range(1 << n) if u & mask == target}
            for mask in range(1 << n)
            if mask.bit_count() == n - r
            for target in range(1 << n)
            if target & mask == target
        ]
        least = min(
            sum((s >> v) & 1 for v in range(1 << n))
            for s in range(1 << (1 << n))
            if all(any((s >> x) & 1 for x in face) for face in faces)
        )
        require(least >= threshold, "hit each parallel face")
        seen += len(faces)
    print("Small covering arrays", checked, "faces in exact hitting tests", seen)


def history():
    rng = Random(39073)
    primes = [37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107]
    tests = 0
    for _ in range(380):
        base = prod(rng.choice([1, p, p * p]) for p in (2, 3, 5, 7, 11))
        index = rng.randrange(len(primes))
        q = primes[index]
        pre = rng.sample(primes[:index], min(index, rng.randrange(6)))
        earlier = prod(p ** rng.randrange(1, 4) for p in pre)
        N = base * earlier
        h = 1
        for p in [2, 3, 5, 7, 11] + pre:
            x = N
            a = 1
            while x % p == 0:
                x //= p
                a += 1
            h *= a
        k = 10000 // q

        def M(n, base=base):
            return sum(int(base % d == 0) for d in range(1, n + 1))

        d1 = min(k, M(k) + sum(M(k // p) for p in primes[: len(pre)]))
        d2 = M(k // q)
        cuts = [sum(N % d == 0 for d in range(1, 10000 // (q**a) + 1)) for a in (1, 2)]
        x = F(h, q - 1) - F(cuts[0], q) - F(cuts[1], q * q)
        require(x * q >= h + F(h, q - 1) - d1 - F(d2, q), "uniform short exclusions")
        tests += 1
    for n in range(1, 6):
        for v in (F(1, 317), F(2, 853), F(1, 1000)):
            last = 311
            p = [277, 281, 283, 293, 311][:n]
            mark = sum((1 - v) ** j * v * F(1, q) * F(q, last) for j, q in enumerate(p))
            require(mark == (1 - (1 - v) ** n) / last, "one marked hit")
            tests += 1
    print("History and thinning tests", tests)


if __name__ == "__main__":
    graphs()
    chains()
    cubes()
    history()
    print("PASS terminal shapes on small independent examples")
