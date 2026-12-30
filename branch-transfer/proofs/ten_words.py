"""A rational witness on ten labels at depth three.

Check each supplied orbit of actual tuples over all ordinary-label pairs.
No optimization or polyhedral library is used.  Also check the conditional
sign construction from Section 12e of Agreement laws.
"""

from fractions import Fraction as F
from itertools import combinations, permutations
from pathlib import Path
import json
from full_levels import signed, priced
from linear_prices import compile_rows
from triple_tree import ensure

HOME = Path(__file__).resolve().parents[1] / "examples"
KINDS = ("01", "02", "0X", "12", "1X", "2X", "XX")


def decode(key):
    return "X" if key >= 3 else str(key)


def check_projections(db):
    n = db["leaves"]
    ensure(n == 9, "ten words")
    G = [[F(x) for x in row] for row in db["rows"]]
    ensure(len(G) == 3 and all(len(row) == 7 for row in G), "observations")

    def target(t, i, j):
        return G[t - 1][KINDS.index(decode(i) + decode(j))]

    # A projected law is symmetric in the ordinary labels.  For every
    # named deletion and every ordinary deletion, check each pair separately.
    done = set()
    checks = 0
    for sample in db["projections"]:
        keys = sample["labels"]
        levels = sample["levels"]
        probs = [(tuple(map(int, w)), F(z)) for w, z in sample["atoms"]]
        ensure(
            sum(z for w, z in probs) == 1
            and all(
                z >= 0 and len(w) == len(keys) and all(0 <= x < 1 << len(levels) for x in w)
                for w, z in probs
            ),
            "actual residues",
        )
        for missing in range(-1, 10):
            ix = [i for i in range(10) if i != missing]
            if "".join(map(decode, ix)) != keys:
                continue
            ensure(levels == sorted(set(levels)) and set(levels) <= {1, 2, 3}, "selected levels")
            for i, j in combinations(ix, 2):
                pairs = [
                    (a, b)
                    for a, b in permutations(range(len(keys)), 2)
                    if keys[a] == decode(i) and keys[b] == decode(j)
                ]
                ensure(pairs, "pair has images")
                for u, t in enumerate(levels, 1):
                    v = sum(p * sum(signed(row[a], row[b], u) for a, b in pairs) for row, p in probs)
                    ensure(v == len(pairs) * target(t, i, j), "projected entry")
                    checks += 1
            done.add((missing, tuple(levels)))
    expected = {(-1, t) for t in combinations((1, 2, 3), 2)} | {(i, (1, 2, 3)) for i in range(10)}
    ensure(done == expected, "every single deletion")
    # The signed rows define monotone agreement probabilities on each pair.
    for i, j in combinations(range(10), 2):
        current = F(1)
        for t in (1, 2, 3):
            nxt = (current + target(t, i, j)) / 2
            ensure(0 <= nxt <= current, "single edge history")
            current = nxt
    values = []
    for b in ["0", "1"]:
        cut = priced(n, b)
        if b == "0":
            ensure(json.loads((HOME / "ten-price.json").read_text()) == [cut], "price file")
        compile_rows([cut], 3, n + 1)
        total = F(cut["constant"])
        for i, j, *coef in cut["terms"]:
            total += sum(target(t, i, j) * x for t, x in enumerate(coef, 1))
        val = total * F(n * (3 * n - 1), 4 * cut["constant"])
        ensure(val == F(-1, 3), "strict separation by a full facet")
        values.append(val)
    print("One-word and one-level deletions", len(done), "individual rational entries checked", checks)
    print("Normalized values of the two three-level tests", *values)


def rare():
    for d in range(2, 6):
        n = 1 << d
        # Conditional signs on the n rare samples. The remaining n^2-n
        # samples have all residues zero.
        words = [[1 + 2 * ((i & j).bit_count() % 2) for j in range(n)] for i in range(n)]
        for a, b in combinations(words, 2):
            ensure(sum(x == y for x, y in zip(a, b)) == n // 2, "conditional orthogonality")
        for i, j in combinations(range(n + 1), 2):
            k = 4 * n
            par = sum((int(i == 0 and x < 4) == int(j == 0 and x < 4)) for x in range(k))
            full = sum(
                (x >= n and x < n + 3 if i == 0 else x == i - 1) == (x == j - 1) for x in range(k)
            )
            s = sum(1 - 2 * ((x == i) ^ (x == j)) for x in range(k))
            ensure(
                par == k - (4 if not i else 0)
                and full == k - (4 if not i else 2)
                and s == 2 * full - par,
                "three separate laws",
            )
    print("Rare-event sample sizes", *(n * n for n in [4, 8, 16, 32]))


if __name__ == "__main__":
    check_projections(json.loads((HOME / "ten-labels.json").read_text()))
    rare()
    print("PASS every proper signed level and word restriction works, the full table fails")
