"""A sharp fractional projection bound for compatible old rows.

Run without arguments for the exact examples and CRT tests. Or provide
an odd target part and rational masses using
    python3 -B proofs/projection.py --modulus 15 --mass 3=1/33 5=32/2145
The reported sharpness concerns the local relaxation in PROJECTION.md.
"""

from argparse import ArgumentParser
from collections import Counter, deque
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, lcm, prod
from random import Random
from baseline import require
from product_lp import factors


@lru_cache(maxsize=256)
def cells(m):
    require(type(m) is int and m >= 1, "positive modulus")
    primes = tuple(factors(m))

    def count(z):
        original = z
        for p, _ in primes:
            if original % p == 0:
                z = z // p * (p - 1)
        return F(z, m)

    divs = sorted(prod(v) for v in product(*[[p**j for j in range(e + 1)] for p, e in primes]))
    masses = {h: count(m // h) for h in divs}
    require(sum(masses.values()) == 1, "totient partition")
    return masses


@dataclass(frozen=True)
class Result:
    bound: F
    upset: tuple
    transport: dict
    passes: int

    def check(self, m, weights):
        sizes = cells(m)
        U = set(self.upset)
        require(
            U and U.issubset(sizes) and all(h in U for g in U for h in sizes if h % g == 0), "upper set"
        )
        left = Counter()
        right = Counter()
        for (g, h), f in self.transport.items():
            require(g in weights and h in sizes and h % g == 0 and f >= 0, "certificate arc")
            left[g] += f
            right[h] += f
        require(self.bound >= 0 and all(left[g] == x for g, x in weights.items()), "assigned mass")
        require(all(right[h] <= self.bound * v for h, v in sizes.items()), "cell capacities")
        require(
            sum(weights.get(h, 0) for h in U) == self.bound * sum(sizes[h] for h in U),
            "attained lower bound",
        )


def solve(m, loads):
    sizes = cells(m)
    weights = {g: F(w) for g, w in loads.items()}
    require(all(g in sizes and w >= 0 for g, w in weights.items()), "invalid demand")
    total = sum(weights.values(), F(0))
    support = [g for g, w in weights.items() if w]
    bound = total
    upset = tuple(sizes)
    passes = 0
    # Nonnegative IDs are supply nodes, negative ones are cells.
    # The two terminals are represented by 0 and m+1.
    end = m + 1
    while True:
        passes += 1
        capacity = {}
        adj = {}

        def edge(a, b, val):
            capacity[a, b] = val
            capacity[b, a] = F(0)
            adj.setdefault(a, []).append(b)
            adj.setdefault(b, []).append(a)

        for g in support:
            edge(0, g, weights[g])
            for h in sizes:
                if h % g == 0:
                    edge(g, -h, 2 * total)
        for h, w in sizes.items():
            edge(-h, end, bound * w)
        while True:
            pred = {0: None}
            todo = deque([0])
            while todo and end not in pred:
                a = todo.popleft()
                for b in adj.get(a, ()):
                    if b not in pred and capacity[a, b] > 0:
                        pred[b] = a
                        todo.append(b)
            if end not in pred:
                break
            more = total
            b = end
            while b:
                a = pred[b]
                more = min(more, capacity[a, b])
                b = a
            b = end
            while b:
                a = pred[b]
                capacity[a, b] -= more
                capacity[b, a] += more
                b = a
        if all(not capacity[0, g] for g in support):
            transport = {
                (g, h): capacity[-h, g] for g in support for h in sizes if h % g == 0 and capacity[-h, g]
            }
            res = Result(bound, upset, transport, passes)
            res.check(m, weights)
            return res
        # A failed flow exposes a better upper set. This update strictly
        # increases a rational number in a finite set, with no tolerance.
        upset = tuple(h for h in sizes if -h in pred)
        ratio = sum(weights.get(h, 0) for h in upset) / sum(sizes[h] for h in upset)
        require(ratio > bound, "strictly stronger projection")
        bound = ratio


def binary(m):
    return m & -m


def crude_force(m, loads):
    divs = list(cells(m))
    best = F(0)
    for mask in range(1, 1 << len(divs)):
        U = [h for i, h in enumerate(divs) if (mask >> i) & 1]
        # Allow any generating subset, with overlaps in its neighborhood.
        a = sum(loads.get(h, 0) for h in U)
        b = sum(w for h, w in cells(m).items() if any(h % g == 0 for g in U))
        best = max(best, a / b)
    return best


def direct(rows):
    """Actual first assignments. Tiny products discussed in PROJECTION.md."""
    rows = sorted(rows, key=lambda r: binary(r[0]))
    L = lcm(*(v for v, r in rows))
    require(L < 500000, "test size")
    if len(set(m for m, _ in rows)) != len(rows):
        raise ValueError("repeated test modulus")
    owner = [None] * L
    assigned = []
    for j, (m, r) in enumerate(rows):
        seen = 0
        for z in range(r, L, m):
            if owner[z] is None:
                owner[z] = j
                seen += 1
        assigned.append(F(seen, L))
    results = []
    for j, (m, r) in enumerate(rows):
        loads = Counter()
        M = m // binary(m)
        for i, (n, v) in enumerate(rows[:j]):
            if (v - r) % gcd(n, m) == 0:
                loads[gcd(n, M)] += assigned[i] * binary(n)
        cert = solve(M, loads)
        lost = 1 - m * assigned[j]
        require(lost >= cert.bound, "real target deficit")
        results.append((loads, cert, lost))
    return results


def tests():
    pairs = [(66, 0), (130, 0), (60, 0)]
    w, res, lost = direct(pairs)[-1]
    require(w == {3: F(1, 33), 5: F(32, 2145)}, "example assignments")
    require(res.bound == F(15, 7) * sum(w.values()) > max(g * b for g, b in w.items()), "strict union")
    print("Targets 66,130 before 60, all labels zero. Compatible masses", *[str(x) for x in w.values()])
    print("One divisor", max(g * b for g, b in w.items()), "union", res.bound, "true loss", lost)
    print("Maximizing upper set", *res.upset, "transport arcs", len(res.transport))
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
    require(all(all(x % q for q in range(2, x)) for x in primes), "example prime list")
    bound = min(F(1, 12 * a * b) for a in primes for b in primes if a != b)
    require(bound == F(1, 24252), "13-row sharp separation")
    print("Thirteen moduli 12p, exact minimal total old deficit", bound)
    rng = Random(145733)
    ncases = multi = strict = 0
    for m in [1, 3, 5, 9, 15, 27, 45, 63, 105, 225]:
        sizes = cells(m)
        for h, w in sizes.items():
            require(F(sum(gcd(i, m) == h for i in range(m)), m) == w, "actual digit frequencies")
        for _ in range(12):
            weights = {g: F(rng.randrange(12), rng.randrange(1, 17)) for g in sizes}
            r = solve(m, weights)
            require(crude_force(m, weights) == r.bound, "all subset test")
            multi += int(r.passes > 1)
            ncases += 1
    print("Exact flow problems", ncases, "strict ratio updates", multi)
    targets = 0
    for m in [180, 360, 1260, 2100, 3780, 13860]:
        even = [x for x in cells(m) if x % 2 == 0]
        for aligned in range(14):
            rows = [
                (x, rng.randrange(x) if aligned % 3 else 0) for x in rng.sample(even, min(len(even), 16))
            ]
            for w, r, cost in direct(rows):
                targets += 1
                strict += int(r.bound > w[1])
    require(multi > 0 and strict > 0, "nontrivial examples")
    print("Real targets", targets, "strict beyond disjoint odd supports", strict)
    print("PASS upper-set projections and fractional transport witnesses")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--modulus", type=int)
    ap.add_argument("--mass", nargs="+")
    args = ap.parse_args()
    if args.modulus is None and not args.mass:
        tests()
    else:
        require(args.modulus and args.mass, "provide modulus and loads")
        weights = Counter()
        for value in args.mass:
            g, x = value.split("=")
            weights[int(g)] += F(x)
        res = solve(args.modulus, weights)
        print("Optimal projection", res.bound, "upper set", *res.upset)
        for (g, h), v in sorted(res.transport.items()):
            print("demand", g, "cell", h, "mass", v)
        print("PASS both directions")
