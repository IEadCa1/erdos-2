"""Check the mixed-radix clique formula and the two-level exception.

Integer rank computations include the assignments in the original
formulation as well as its projection to edge variables. See CLIQUES.md.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd
from pathlib import Path
from random import Random
import json

from clique_levels import (
    best_subset,
    cap,
    contrasts,
    dot,
    maximum,
    minimum_uniform,
    mixture,
    price,
    row,
    separate,
    support_facet,
)
from linear_prices import compile_rows
from triple_tree import ensure


class Basis:
    """Fraction-free rank with positive gcd reduction of each new pivot."""

    def __init__(self):
        self.vectors = {}

    def take(self, values):
        v = list(values)
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in self.vectors:
                g = gcd(*v)
                self.vectors[i] = [x // g for x in v]
                return
            p = self.vectors[i]
            x, y = p[i], v[i]
            for j in range(i, len(v)):
                v[j] = x * v[j] - y * p[j]

    def rank(self):
        return len(self.vectors)


def rows_for(n, radix, labels):
    pairs = list(combinations(range(n), 2))
    p = 1
    for q in radix:
        p *= q
        yield tuple(int((labels[i] - labels[j]) % p == 0) for i, j in pairs)


def four_labels():
    # Four vertices, two parent colors, three children per parent.
    # Order of edges: 01,02,03,12,13,23.
    bases = [Basis() for _ in range(4)]
    tight = 0
    all_words = 0
    for w in product(range(6), repeat=4):
        all_words += 1
        y, z = rows_for(4, (2, 3), w)
        x = tuple(int(t == c) for t in w for c in range(6))
        slack = 3 - sum(y) + 3 * sum(z)
        ensure(slack >= 0, "clique inequality")
        bases[0].take((1, *y, *z))
        bases[2].take((1, *x, *y, *z))
        if slack:
            continue
        tight += 1
        ensure(y[0] + y[5] == y[1] + y[4] == y[2] + y[3], "matching sums")
        bases[1].take((1, *y, *z))
        bases[3].take((1, *x, *y, *z))
    dims = [u.rank() - 1 for u in bases]
    ensure(dims == [12, 9, 32, 29], "unexpected affine dimensions")
    print("2L-PP 4 vertices 2 by 3 colors", all_words, "assignments", tight, "tight")
    print("Affine dimensions y,z and x,y,z", *dims, "codimension 3 in both")


def canonical(n, radix):
    """Visit partitions by refining each parent into canonically numbered children."""

    def refine(level, parents, labels, place):
        if level == len(radix):
            yield tuple(labels)
            return
        used = {}
        new = []

        def choose(i):
            if i == n:
                vals = [labels[j] + place * new[j] for j in range(n)]
                yield from refine(level + 1, vals, vals, place * radix[level])
                return
            u = parents[i]
            count = used.get(u, 0)
            for v in range(min(count + 1, radix[level])):
                used[u] = max(count, v + 1)
                new.append(v)
                yield from choose(i + 1)
                new.pop()
            used[u] = count

        yield from choose(0)

    yield from refine(0, [0] * n, [0] * n, 1)


def supports(d):
    return [tuple(i for i in range(d) if z >> i & 1) for z in range(1, 1 << d)]


def rank_test(n, radix, rng):
    d = len(radix)
    pairs = comb(n, 2)
    all_dim = 1 + pairs * d
    full = Basis()
    records = []
    for mask in supports(d):
        w, p = row(radix, mask)
        records.append((mask, w, cap(n, p), Basis()))
    unique = set()
    visits = 0
    for labels in canonical(n, radix):
        visits += 1
        data = list(rows_for(n, radix, labels))
        cnt = tuple(map(sum, data))
        unique.add(cnt)
        vec = (1, *(t for level in data for t in level))
        if full.rank() < all_dim:
            full.take(vec)
        s = contrasts(n, radix, cnt)
        for mask, w, M, span in records:
            price = sum(w[t] * s[t] for t in mask)
            ensure(price <= M, "enumerated violation")
            if price == M and span.rank() < all_dim - 1:
                span.take(vec)
    ensure(full.rank() == all_dim, "pair hull dimension")
    facets = 0
    for mask, w, M, span in records:
        result = support_facet(n, radix, mask)
        codim = full.rank() - span.rank()
        ensure(
            result == (codim == 1),
            f"facet mismatch {n} {radix} {mask}, codimension {codim}",
        )
        if len(mask) == 1 and mask[0] > 0 and n == radix[mask[0]] + 1:
            ensure(codim == 1 + mask[0] * n * (n - 3) // 2, "exceptional dimension")
        facets += result
    for _ in range(16):
        cost = tuple(rng.randrange(-8, 9) for _ in radix)
        best = maximum(n, radix, cost)
        ensure(
            best.counts in unique and best.value == max(dot(cost, v) for v in unique),
            "maximum over the enumerated partitions",
        )
        best.words(n, radix)
    return visits, len(records), facets


def ranks():
    rng = Random(43)
    visits = count = facets = 0
    cases = []
    for r in (
        (2,),
        (3,),
        (4,),
        (2, 2),
        (2, 3),
        (3, 2),
        (2, 4),
        (3, 3),
        (2, 2, 2),
        (3, 2, 2),
        (2, 3, 2),
        (2, 2, 3),
        (2, 2, 2, 2),
    ):
        end = 8 if len(r) == 1 else 7 if len(r) == 2 else 6 if len(r) == 3 else 5
        for n in range(3, end + 1):
            cases.append((n, r))
    for n, r in cases:
        u, v, f = rank_test(n, r, rng)
        visits += u
        count += v
        facets += f
    print(
        "Clique cases",
        len(cases),
        "canonical assignments",
        visits,
        "exact ranks",
        count,
        "facets",
        facets,
        "objective comparisons",
        16 * len(cases),
    )


def priorities():
    rng = Random(737011)
    samples = 0
    for r in ((2, 3, 5, 2, 2), (2,) * 8, (2, 3, 4, 2, 3, 2), (5, 7, 11)):
        d = len(r)
        subsets = supports(d)
        for _ in range(75):
            n = rng.randrange(3, 231)
            c = [F(rng.randrange(-17, 18), rng.randrange(1, 17)) for _ in r]
            best = maximum(n, r, c)
            best.words(n, r)
            s = [F(rng.randrange(-200, 100), rng.randrange(1, 20)) for _ in r]
            expected = F()
            for seq in subsets:
                w, p = row(r, seq)
                expected = max(expected, sum(w[t] * s[t] for t in seq) - cap(n, p))
            observed, _ = best_subset(n, r, s)
            ensure(observed == expected, "worst cut")
            samples += 1
    n = 10**50 + 1234567
    r = (2,) * 128
    best = maximum(n, r, [(v % 19) - 10 for v in range(128)])
    ensure(separate(n, r, best.counts) is None, "sizable case")
    print(
        "Signed objective and separator comparisons",
        samples,
        "large test 128 binary levels",
    )
    # A nonconsecutive cut missed by all interval selections.
    n = 6
    r = (2, 2, 2)
    h = (F(6), F(6), F(3, 2))
    bad = separate(n, r, h)
    ensure(bad["levels"] == [1, 3] and bad["excess"] == 2, "gap levels")
    s = contrasts(n, r, h)
    for i in range(3):
        for j in range(i, 3):
            w, p = row(r, range(i, j + 1))
            ensure(
                sum(a * s[t] for t, a in w.items()) <= cap(n, p),
                "an interval cut fails",
            )
    print("Three binary levels", bad)
    trial = 0
    for r in [(2, 2, 2), (3, 4, 2), (2, 5, 2, 3), (2,) * 6]:
        for _ in range(4):
            n = rng.randrange(3, 100)
            weights = [rng.randrange(1, 34) for _ in range(6)]
            values = [
                maximum(n, r, [rng.randrange(-8, 9) for _ in r]).counts for _ in weights
            ]
            q = sum(weights) * comb(n, 2)
            t = [F(dot(row, weights), q) for row in zip(*values)]
            result = mixture(n, r, t)
            ensure(all(v > 0 for v, _, _ in result), "constructed mixture")
            trial += 1
    print("Verified exact uniform mixtures", trial)


def pricing():
    example = Path(__file__).resolve().parents[1] / "examples" / "clique-12.json"
    ex = json.loads(example.read_text())
    ensure(ex == [price(12, [1, 3, 4])], "format example")
    fee, terms = compile_rows(ex, 4, 12)
    ensure(fee == 544 and list(map(len, terms)) == [66, 0, 66, 66], "symmetric price")
    n = 101
    sample = price(n, [1, 3, 4, 7])
    for i, t in enumerate(sample["terms"]):
        if (t[0] + t[1]) % 2:
            t[-1] *= -1
    compile_rows([sample], 7, n)
    sample["constant"] -= 1
    try:
        compile_rows([sample], 7, n)
    except ArithmeticError as e:
        ensure("invalid linear word inequality" in str(e), "wrong rejection")
    else:
        raise ArithmeticError("one unit missing")
    checked = 0
    for n in (2, 3, 4):
        r = (2,) * 3
        pairs = list(combinations(range(n), 2))
        patterns = [tuple(rows_for(n, r, w)) for w in product(range(8), repeat=n)]
        for z in ((1, 1, 1), (-1, -2, 1), (1, -2, 0), (-1, 3, -3)):
            last = max(t for t, x in enumerate(z) if x)
            terms = tuple(
                (
                    i,
                    j,
                    *(
                        v if t != last or (i + j) % 2 == 0 else -v
                        for t, v in enumerate(z)
                    ),
                )
                for i, j in pairs
            )
            v, ww = minimum_uniform(n, 3, 5, terms)

            def score(A):
                return 5 + sum(
                    u * (2 * A[t][ix] - (A[t - 1][ix] if t else 1))
                    for ix, (_, _, *row) in enumerate(terms)
                    for t, u in enumerate(row)
                )

            ensure(
                v == min(map(score, patterns)) == score(list(rows_for(n, r, ww))),
                "signed recognizer",
            )
            checked += 1
    print("Price format, flips, negative control and", checked, "complete comparisons")


if __name__ == "__main__":
    four_labels()
    ranks()
    priorities()
    pricing()
    print("PASS clique projection, facet conditions and three-level counterexample")
